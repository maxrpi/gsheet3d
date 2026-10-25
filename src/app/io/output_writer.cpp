#include "gsheet3d/app/io/output_writer.hpp"
#include "gsheet3d/app/io/probe_writer.hpp"
#include "gsheet3d/utilities/sheet_strain.hpp"

#include "gsheet3d/utilities/interface_diagnostics.hpp"
#include "gsheet3d/mesh/trace_transfer.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

#include "mfem.hpp"

namespace gsheet3d::app
{
namespace
{

std::filesystem::path OutputDirectory(const SimulationContext& ctx)
{
  if (ctx.config.outputs.directory.empty())
  {
    return std::filesystem::path("outputs") / ctx.config.name;
  }

  return std::filesystem::path(ctx.config.outputs.directory);
}

std::string SanitizeVTKName(const std::string& name)
{
  std::string clean = name;

  for (char& c : clean)
  {
    if (c == ':' || c == '/' || c == '\\' || c == ' ')
    {
      c = '_';
    }
  }

  return clean;
}

void WriteGridFunctionVTK(const mfem::GridFunction& gf_const,
                          const std::filesystem::path& filename,
                          const std::string& field_name)
{
  // MFEM's legacy VTK writers are non-const even though this is output-only.
  auto& gf = const_cast<mfem::GridFunction&>(gf_const);

  mfem::FiniteElementSpace* fes = gf.FESpace();
  if (fes == nullptr)
  {
    throw std::runtime_error("Cannot write field '" + field_name +
                             "': GridFunction has null FESpace.");
  }

  mfem::Mesh* mesh = fes->GetMesh();
  if (mesh == nullptr)
  {
    throw std::runtime_error("Cannot write field '" + field_name +
                             "': FESpace has null mesh.");
  }

  std::ofstream out(filename);
  if (!out)
  {
    throw std::runtime_error("Failed to open output file '" +
                             filename.string() + "'.");
  }

  constexpr int ref = 1;

  mesh->PrintVTK(out, ref);
  gf.SaveVTK(out, field_name, ref);
}

bool TryWriteVectorField(const SimulationContext& ctx,
                         const std::string& field_name,
                         const std::filesystem::path& filename)
{
  try
  {
    const auto& field = ctx.fields.GetVector(field_name);
    WriteGridFunctionVTK(field.X(), filename, field_name);
    return true;
  }
  catch (const std::exception&)
  {
    return false;
  }
}

bool TryWriteScalarField(const SimulationContext& ctx,
                         const std::string& field_name,
                         const std::filesystem::path& filename)
{
  try
  {
    const auto& field = ctx.fields.GetScalar(field_name);
    WriteGridFunctionVTK(field.X(), filename, field_name);
    return true;
  }
  catch (const std::exception&)
  {
    return false;
  }
}

double LookupBulkThermalConductivity(const SimulationContext& ctx,
                                     const std::string& material_name)
{
  return ctx.materials.GetBulkThermalConductivity(material_name);
}


std::map<int, double> BuildBulkAttributeToKappaMap(const SimulationContext& ctx)
{
  std::map<int, double> attr_to_kappa;

  for (const auto& bulk : ctx.config.structure.bulk_layers)
  {
    const double kappa =
        LookupBulkThermalConductivity(ctx, bulk.material);

    if (bulk.region_attributes.empty())
    {
      throw std::runtime_error(
          "Cannot write bulk_kappa for bulk layer '" + bulk.id +
          "' because it has no region_attributes.");
    }

    for (const int attr : bulk.region_attributes)
    {
      attr_to_kappa[attr] = kappa;
    }
  }

  return attr_to_kappa;
}

void WriteBulkKappaVTK(const SimulationContext& ctx,
                       const std::filesystem::path& out_dir)
{
  mfem::Mesh& mesh =
    const_cast<mfem::Mesh&>(ctx.RequireBulkMesh());

  constexpr int order = 0;
  const int dim = mesh.Dimension();

  mfem::L2_FECollection fec(order, dim);
  mfem::FiniteElementSpace fes(&mesh, &fec);
  mfem::GridFunction kappa(&fes);
  kappa = 0.0;

  const auto attr_to_kappa = BuildBulkAttributeToKappaMap(ctx);

  for (int e = 0; e < mesh.GetNE(); ++e)
  {
    const int attr = mesh.GetAttribute(e);

    const auto it = attr_to_kappa.find(attr);
    if (it == attr_to_kappa.end())
    {
      throw std::runtime_error(
          "No thermal conductivity is defined for bulk element attribute " +
          std::to_string(attr) + ".");
    }

    mfem::Array<int> vdofs;
    fes.GetElementVDofs(e, vdofs);

    MFEM_VERIFY(vdofs.Size() == 1,
                "Expected DG0 scalar kappa field to have one dof per element.");

    mfem::Vector value(1);
    value(0) = it->second;
    kappa.SetSubVector(vdofs, value);
  }

  WriteGridFunctionVTK(kappa,
                       out_dir / "bulk_kappa.vtk",
                       "bulk_kappa");
}

void WriteBulkStrainVTK(const SimulationContext& ctx,
                        const std::filesystem::path& out_dir)
{
  const auto& bulk_u = ctx.fields.GetVector("bulk_displacement").X();

  const mfem::FiniteElementSpace* u_fes = bulk_u.FESpace();
  if (u_fes == nullptr)
  {
    throw std::runtime_error(
        "Cannot write bulk_strain: bulk_displacement has null FESpace.");
  }

  mfem::Mesh* mesh = u_fes->GetMesh();
  if (mesh == nullptr)
  {
    throw std::runtime_error(
        "Cannot write bulk_strain: bulk_displacement FESpace has null mesh.");
  }

  const int dim = mesh->Dimension();
  if (dim != 3)
  {
    throw std::runtime_error(
        "bulk_strain output currently expects a 3D bulk mesh.");
  }

  constexpr int order = 0;
  constexpr int strain_components = 6;

  mfem::L2_FECollection strain_fec(order, dim);
  mfem::FiniteElementSpace strain_fes(mesh, &strain_fec, strain_components);
  mfem::GridFunction strain(&strain_fes);
  strain = 0.0;

  mfem::DenseMatrix grad_u(dim);

  for (int e = 0; e < mesh->GetNE(); ++e)
  {
    const mfem::FiniteElement* fe = u_fes->GetFE(e);
    if (fe == nullptr)
    {
      throw std::runtime_error(
          "Cannot write bulk_strain: null finite element encountered.");
    }

    mfem::ElementTransformation* trans = mesh->GetElementTransformation(e);
    if (trans == nullptr)
    {
      throw std::runtime_error(
          "Cannot write bulk_strain: null element transformation encountered.");
    }

    const mfem::IntegrationRule* ir =
        &mfem::IntRules.Get(fe->GetGeomType(), 0);

    const mfem::IntegrationPoint& ip = ir->IntPoint(0);
    trans->SetIntPoint(&ip);

    bulk_u.GetVectorGradient(*trans, grad_u);

    const double exx = grad_u(0, 0);
    const double eyy = grad_u(1, 1);
    const double ezz = grad_u(2, 2);
    const double exy = 0.5 * (grad_u(0, 1) + grad_u(1, 0));
    const double eyz = 0.5 * (grad_u(1, 2) + grad_u(2, 1));
    const double ezx = 0.5 * (grad_u(2, 0) + grad_u(0, 2));

    mfem::Vector strain_value(strain_components);
    strain_value(0) = exx;
    strain_value(1) = eyy;
    strain_value(2) = ezz;
    strain_value(3) = exy;
    strain_value(4) = eyz;
    strain_value(5) = ezx;

    mfem::Array<int> vdofs;
    strain_fes.GetElementVDofs(e, vdofs);

    MFEM_VERIFY(vdofs.Size() == strain_components,
                "Expected DG0 vector strain field to have six dofs per element.");

    strain.SetSubVector(vdofs, strain_value);
  }

  WriteGridFunctionVTK(strain,
                       out_dir / "bulk_strain.vtk",
                       "bulk_strain");
}

void WriteSheetStrainVTK(const SimulationContext& ctx,
                         const std::string& sheet_id,
                         const std::filesystem::path& out_dir)
{
  const auto& u = ctx.fields.GetVector(sheet_id + "_displacement").X();
  const auto* ufes = u.FESpace();
  auto* mesh = ufes->GetMesh();
  mfem::L2_FECollection fec(0, mesh->Dimension());
  mfem::FiniteElementSpace fes(mesh, &fec, 6);
  mfem::GridFunction strain(&fes);
  strain = 0.0;
  for (int e = 0; e < mesh->GetNE(); ++e)
  {
    auto* trans = mesh->GetElementTransformation(e);
    const auto* fe = ufes->GetFE(e);
    const auto& ir = mfem::IntRules.Get(fe->GetGeomType(),
                                       2*fe->GetOrder()+trans->OrderW());
    mfem::Vector value(6);
    value = 0.0;
    double area = 0.0;
    for (int q = 0; q < ir.GetNPoints(); ++q)
    {
      const auto& ip = ir.IntPoint(q);
      const auto eps = gsheet3d::EvaluateSheetStrain(u, e, *trans, ip);
      const double w = ip.weight * trans->Weight();
      area += w;
      for (int i = 0; i < 6; ++i) value(i) += w * eps[i];
    }
    if (!(area > 0.0)) throw std::runtime_error("Degenerate sheet element.");
    value /= area;
    mfem::Array<int> vdofs;
    fes.GetElementVDofs(e, vdofs);
    strain.SetSubVector(vdofs, value);
  }
  const auto name = SanitizeVTKName(sheet_id + "_strain");
  WriteGridFunctionVTK(strain, out_dir / (name + ".vtk"), name);
}

void WriteInterfaceDiagnosticsVTK(const SimulationContext& ctx,
                                  const std::string& sheet_id,
                                  const std::filesystem::path& out_dir)
{
  const auto& sheet = ctx.RequireBoundarySheet(sheet_id);
  const auto& u = ctx.fields.GetVector(sheet_id + "_displacement").X();
  const auto& bulk_u = ctx.fields.GetVector("bulk_displacement").X();
  auto* ufes = const_cast<mfem::FiniteElementSpace*>(u.FESpace());
  auto* mesh = ufes->GetMesh();
  if (mesh->Dimension() != 2 || mesh->SpaceDimension() != 3 ||
      ufes->GetVDim() != 3)
  {
    throw std::runtime_error("Interface diagnostics require a surface in 3D.");
  }

  double kt = 0.0, kn = 0.0;
  int matches = 0;
  for (const auto& coupling : ctx.config.couplings.mechanical)
  {
    if (coupling.sheet != sheet_id) continue;
    if (coupling.model != CouplingModel::PenaltyDisplacementContinuity)
      throw std::runtime_error("Unsupported interface diagnostic model.");
    const auto& p = coupling.parameters;
    if (p.count("stiffness"))
    {
      kt += p.at("stiffness");
      kn += p.at("stiffness");
    }
    else
    {
      kt += p.at("tangential_stiffness");
      kn += p.at("normal_stiffness");
    }
    ++matches;
  }
  if (matches != 1)
    throw std::runtime_error("Interface diagnostics require exactly one mechanical coupling for '" + sheet_id + "'.");

  mfem::GridFunction jump(ufes);
  UpdateBoundarySubMeshFieldFromParentDofs(sheet, bulk_u, jump);
  jump -= u;

  mfem::L2_FECollection fec(0, mesh->Dimension());
  mfem::FiniteElementSpace scalar_fes(mesh, &fec);
  mfem::FiniteElementSpace vector_fes(mesh, &fec, 3);
  mfem::GridFunction traction(&vector_fes);
  mfem::GridFunction normal_jump(&scalar_fes), tangential_jump(&scalar_fes);
  mfem::GridFunction normal_traction(&scalar_fes), tangential_traction(&scalar_fes);
  mfem::GridFunction energy(&scalar_fes);
  for (int e = 0; e < mesh->GetNE(); ++e)
  {
    auto* trans = mesh->GetElementTransformation(e);
    const auto* fe = ufes->GetFE(e);
    const auto& ir = mfem::IntRules.Get(fe->GetGeomType(),
                                       2*fe->GetOrder()+trans->OrderW());
    mfem::Vector t(3), delta(3), n(3);
    t = 0.0;
    double area = 0.0, dn = 0.0, dt = 0.0, tn = 0.0, tt = 0.0, en = 0.0;
    for (int q = 0; q < ir.GetNPoints(); ++q)
    {
      const auto& ip = ir.IntPoint(q);
      trans->SetIntPoint(&ip);
      jump.GetVectorValue(e, ip, delta);
      trans->SetIntPoint(&ip);
      mfem::CalcOrtho(trans->Jacobian(), n);
      const auto d = gsheet3d::EvaluateInterfaceDiagnostics(delta, n, kt, kn);
      const double w = ip.weight * trans->Weight();
      area += w;
      t.Add(w, d.traction);
      dn += w * d.normal_jump;
      dt += w * d.tangential_jump;
      tn += w * d.normal_traction;
      tt += w * d.tangential_traction;
      en += w * d.energy_density;
    }
    if (!(area > 0.0)) throw std::runtime_error("Degenerate interface element.");
    mfem::Array<int> vdofs, dofs;
    vector_fes.GetElementVDofs(e, vdofs);
    scalar_fes.GetElementDofs(e, dofs);
    MFEM_VERIFY(dofs.Size() == 1, "Expected one DG0 scalar DOF.");
    t /= area;
    traction.SetSubVector(vdofs, t);
    normal_jump(dofs[0]) = dn / area;
    tangential_jump(dofs[0]) = dt / area;
    normal_traction(dofs[0]) = tn / area;
    tangential_traction(dofs[0]) = tt / area;
    energy(dofs[0]) = en / area;
  }

  const auto write = [&](const mfem::GridFunction& gf, const std::string& suffix)
  {
    const auto name = SanitizeVTKName(sheet_id + "_interface_" + suffix);
    WriteGridFunctionVTK(gf, out_dir / (name + ".vtk"), name);
  };
  write(jump, "jump");
  write(traction, "traction");
  write(normal_jump, "normal_jump");
  write(tangential_jump, "tangential_jump");
  write(normal_traction, "normal_traction");
  write(tangential_traction, "tangential_traction");
  write(energy, "energy_density");
}

void WriteDerivedField(const SimulationContext& ctx,
                       const std::string& derived_name,
                       const std::filesystem::path& out_dir)
{
  if (derived_name == "bulk_kappa")
  {
    WriteBulkKappaVTK(ctx, out_dir);
    return;
  }

  if (derived_name == "bulk_strain")
  {
    WriteBulkStrainVTK(ctx, out_dir);
    return;
  }

  for (const auto& sheet : ctx.config.structure.sheets)
  {
    if (derived_name == sheet.id + "_interface_diagnostics")
    {
      WriteInterfaceDiagnosticsVTK(ctx, sheet.id, out_dir);
      return;
    }
    if (derived_name == sheet.id + "_strain")
    {
      WriteSheetStrainVTK(ctx, sheet.id, out_dir);
      return;
    }
  }

  std::cerr << "Warning: derived output '" << derived_name
            << "' is not implemented yet.\n";
}

} // namespace

void OutputWriter::Write(const SimulationContext& ctx)
{
  WriteRequestedFields(ctx);
  WriteDerivedFields(ctx);
  ProbeWriter::Write(ctx);
}

void OutputWriter::WriteRequestedFields(const SimulationContext& ctx)
{
  const auto out_dir = OutputDirectory(ctx);
  std::filesystem::create_directories(out_dir);

  for (const auto& field_name : ctx.config.outputs.fields)
  {
    const auto filename =
        out_dir / (SanitizeVTKName(field_name) + ".vtk");

    if (TryWriteVectorField(ctx, field_name, filename))
    {
      continue;
    }

    if (TryWriteScalarField(ctx, field_name, filename))
    {
      continue;
    }

    throw std::runtime_error("Requested output field '" + field_name +
                             "' was not found as either a vector or scalar field.");
  }
}

void OutputWriter::WriteDerivedFields(const SimulationContext& ctx)
{
  const auto out_dir = OutputDirectory(ctx);
  std::filesystem::create_directories(out_dir);

  for (const auto& derived_name : ctx.config.outputs.derived)
  {
    WriteDerivedField(ctx, derived_name, out_dir);
  }
}

} // namespace gsheet3d::app