#include "gsheet3d/app/io/probe_writer.hpp"
#include "gsheet3d/utilities/sheet_strain.hpp"
#include <iomanip>

#include <array>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

#include "mfem.hpp"

namespace gsheet3d::app
{
namespace
{

constexpr int kStrainComponents = 6;

std::filesystem::path OutputDirectory(const SimulationContext& ctx)
{
  if (ctx.config.outputs.directory.empty())
  {
    return std::filesystem::path("outputs") / ctx.config.name;
  }

  return std::filesystem::path(ctx.config.outputs.directory);
}

class BoxIndicatorCoefficient : public mfem::Coefficient
{
public:
  BoxIndicatorCoefficient(const std::array<double, 3>& min,
                          const std::array<double, 3>& max)
    : min_(min)
    , max_(max)
  {
  }

  double Eval(mfem::ElementTransformation& trans,
              const mfem::IntegrationPoint& ip) override
  {
    mfem::Vector x;
    trans.Transform(ip, x);

    const int dim = x.Size();
    for (int d = 0; d < dim; ++d)
    {
      if (x(d) < min_[static_cast<std::size_t>(d)] ||
          x(d) > max_[static_cast<std::size_t>(d)])
      {
        return 0.0;
      }
    }

    return 1.0;
  }

private:
  std::array<double, 3> min_;
  std::array<double, 3> max_;
};

struct ProbeResult
{
  int selected_qpts = 0;
  double measure = 0.0;
  std::array<double, kStrainComponents> value =
      {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
};

const mfem::IntegrationRule& ElementIntegrationRule(
    const mfem::FiniteElement& fe,
    int extra_order = 2)
{
  const int order = 2 * fe.GetOrder() + extra_order;
  return mfem::IntRules.Get(fe.GetGeomType(), order);
}

ProbeResult AverageBulkTemperature(const SimulationContext& ctx,
                                   const ProbeConfig& probe)
{
  const auto& T_const = ctx.fields.GetScalar("bulk_temperature").X();

  // MFEM's evaluation methods are not consistently const-clean.
  auto& T = const_cast<mfem::GridFunction&>(T_const);

  mfem::FiniteElementSpace* fes = T.FESpace();
  if (fes == nullptr)
  {
    throw std::runtime_error("bulk_temperature has null FESpace.");
  }

  mfem::Mesh* mesh = fes->GetMesh();
  if (mesh == nullptr)
  {
    throw std::runtime_error("bulk_temperature FESpace has null mesh.");
  }

  BoxIndicatorCoefficient indicator(probe.box.min, probe.box.max);

  ProbeResult result;
  double numerator = 0.0;
  double denominator = 0.0;

  for (int e = 0; e < mesh->GetNE(); ++e)
  {
    const mfem::FiniteElement* fe = fes->GetFE(e);
    if (fe == nullptr)
    {
      throw std::runtime_error("Null finite element in temperature probe.");
    }

    mfem::ElementTransformation* trans = mesh->GetElementTransformation(e);
    if (trans == nullptr)
    {
      throw std::runtime_error("Null element transformation in temperature probe.");
    }

    const mfem::IntegrationRule& ir = ElementIntegrationRule(*fe);

    for (int q = 0; q < ir.GetNPoints(); ++q)
    {
      const mfem::IntegrationPoint& ip = ir.IntPoint(q);
      trans->SetIntPoint(&ip);

      const double w = indicator.Eval(*trans, ip);
      if (w == 0.0)
      {
        continue;
      }

      const double JxW = trans->Weight() * ip.weight;
      const double Tval = T.GetValue(*trans, ip);

      numerator += w * Tval * JxW;
      denominator += w * JxW;
      result.selected_qpts += 1;
    }
  }

  if (denominator == 0.0)
  {
    throw std::runtime_error("Probe '" + probe.id +
                             "' selected zero volume for temperature average.");
  }

  result.measure = denominator;
  result.value[0] = numerator / denominator;
  return result;
}

ProbeResult AverageBulkStrain(const SimulationContext& ctx,
                              const ProbeConfig& probe)
{
  const auto& u_const = ctx.fields.GetVector("bulk_displacement").X();

  // MFEM's evaluation methods are not consistently const-clean.
  auto& u = const_cast<mfem::GridFunction&>(u_const);

  mfem::FiniteElementSpace* fes = u.FESpace();
  if (fes == nullptr)
  {
    throw std::runtime_error("bulk_displacement has null FESpace.");
  }

  mfem::Mesh* mesh = fes->GetMesh();
  if (mesh == nullptr)
  {
    throw std::runtime_error("bulk_displacement FESpace has null mesh.");
  }

  const int dim = mesh->Dimension();
  if (dim != 3)
  {
    throw std::runtime_error(
        "Bulk strain probes currently require a 3D mesh.");
  }

  BoxIndicatorCoefficient indicator(probe.box.min, probe.box.max);

  ProbeResult result;
  std::array<double, kStrainComponents> numerator =
      {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  double denominator = 0.0;

  mfem::DenseMatrix grad_u(dim);

  for (int e = 0; e < mesh->GetNE(); ++e)
  {
    const mfem::FiniteElement* fe = fes->GetFE(e);
    if (fe == nullptr)
    {
      throw std::runtime_error("Null finite element in strain probe.");
    }

    mfem::ElementTransformation* trans = mesh->GetElementTransformation(e);
    if (trans == nullptr)
    {
      throw std::runtime_error("Null element transformation in strain probe.");
    }

    const mfem::IntegrationRule& ir = ElementIntegrationRule(*fe);

    for (int q = 0; q < ir.GetNPoints(); ++q)
    {
      const mfem::IntegrationPoint& ip = ir.IntPoint(q);
      trans->SetIntPoint(&ip);

      const double w = indicator.Eval(*trans, ip);
      if (w == 0.0)
      {
        continue;
      }

      const double JxW = trans->Weight() * ip.weight;

      u.GetVectorGradient(*trans, grad_u);

      const double exx = grad_u(0, 0);
      const double eyy = grad_u(1, 1);
      const double ezz = grad_u(2, 2);
      const double exy = 0.5 * (grad_u(0, 1) + grad_u(1, 0));
      const double eyz = 0.5 * (grad_u(1, 2) + grad_u(2, 1));
      const double ezx = 0.5 * (grad_u(2, 0) + grad_u(0, 2));

      numerator[0] += w * exx * JxW;
      numerator[1] += w * eyy * JxW;
      numerator[2] += w * ezz * JxW;
      numerator[3] += w * exy * JxW;
      numerator[4] += w * eyz * JxW;
      numerator[5] += w * ezx * JxW;

      denominator += w * JxW;
      result.selected_qpts += 1;
    }
  }

  if (denominator == 0.0)
  {
    throw std::runtime_error("Probe '" + probe.id +
                             "' selected zero volume for strain average.");
  }

  result.measure = denominator;
  for (int i = 0; i < kStrainComponents; ++i)
  {
    result.value[static_cast<std::size_t>(i)] =
        numerator[static_cast<std::size_t>(i)] / denominator;
  }

  return result;
}

ProbeResult AverageSheetStrain(const SimulationContext& ctx,
                              const ProbeConfig& probe)
{
  const auto& u = ctx.fields.GetVector(probe.domain + "_displacement").X();
  const auto* fes = u.FESpace();
  auto* mesh = fes->GetMesh();
  BoxIndicatorCoefficient indicator(probe.box.min, probe.box.max);
  ProbeResult result;
  for (int e = 0; e < mesh->GetNE(); ++e)
  {
    auto* trans = mesh->GetElementTransformation(e);
    const auto& ir = ElementIntegrationRule(*fes->GetFE(e));
    for (int q = 0; q < ir.GetNPoints(); ++q)
    {
      const auto& ip = ir.IntPoint(q);
      trans->SetIntPoint(&ip);
      if (indicator.Eval(*trans, ip) == 0.0) continue;
      const auto eps = gsheet3d::EvaluateSheetStrain(u, e, *trans, ip);
      const double w = ip.weight * trans->Weight();
      result.measure += w;
      ++result.selected_qpts;
      for (int i = 0; i < kStrainComponents; ++i)
        result.value[i] += w * eps[i];
    }
  }
  if (!(result.measure > 0.0))
    throw std::runtime_error("Probe '" + probe.id + "' selected zero sheet area.");
  for (double& x : result.value) x /= result.measure;
  return result;
}

ProbeResult EvaluateProbe(const SimulationContext& ctx,
                          const ProbeConfig& probe)
{
  if (probe.domain != "bulk")
  {
    for (const auto& sheet : ctx.config.structure.sheets)
      if (sheet.id == probe.domain && probe.quantity == "strain")
        return AverageSheetStrain(ctx, probe);
    throw std::runtime_error("Unsupported sheet strain probe '" + probe.id + "'.");
  }

  if (probe.quantity == "temperature")
  {
    return AverageBulkTemperature(ctx, probe);
  }

  if (probe.quantity == "strain")
  {
    return AverageBulkStrain(ctx, probe);
  }

  throw std::runtime_error("Probe '" + probe.id +
                           "' has unsupported quantity '" + probe.quantity +
                           "'. Currently supported: temperature, strain.");
}

void WriteCSVHeader(std::ofstream& out)
{
  out << "id,domain,quantity,measure,n_selected_qpts,spatial_measure,"
      << "value_0,value_1,value_2,value_3,value_4,value_5\n";
}

void WriteCSVRow(std::ofstream& out,
                 const ProbeConfig& probe,
                 const ProbeResult& result)
{
  out << probe.id << ","
      << probe.domain << ","
      << probe.quantity << ","
      << (probe.domain == "bulk" ? "volume_average" : "area_average") << ","
      << result.selected_qpts << ","
      << result.measure;

  for (double x : result.value)
  {
    out << "," << x;
  }

  out << "\n";
}

} // namespace

void ProbeWriter::Write(const SimulationContext& ctx)
{
  if (ctx.config.outputs.probes.empty())
  {
    return;
  }

  const auto out_dir = OutputDirectory(ctx);
  std::filesystem::create_directories(out_dir);

  const auto filename = out_dir / "probes.csv";

  std::ofstream out(filename);
  if (!out)
  {
    throw std::runtime_error("Failed to open probe output file '" +
                             filename.string() + "'.");
  }

  out << std::setprecision(17);
  WriteCSVHeader(out);

  for (const auto& probe : ctx.config.outputs.probes)
  {
    const ProbeResult result = EvaluateProbe(ctx, probe);
    WriteCSVRow(out, probe, result);
  }
}

} // namespace gsheet3d::app