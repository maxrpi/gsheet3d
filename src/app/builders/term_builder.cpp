#include "gsheet3d/app/builders/term_builder.hpp"

#include <memory>
#include <stdexcept>
#include <string>

#include "gsheet3d/terms/bulk_elasticity_term.hpp"
#include "gsheet3d/terms/bulk_sheet_penalty_term.hpp"
#include "gsheet3d/terms/bulk_thermal_strain_term.hpp"
#include "gsheet3d/terms/membrane_elasticity_term.hpp"
#include "gsheet3d/terms/membrane_thermal_strain_term.hpp"

namespace gsheet3d::app
{
namespace
{

const BulkLayerConfig& RequireSingleBulkLayer(const ProblemConfig& cfg)
{
  if (cfg.structure.bulk_layers.size() != 1)
  {
    throw std::runtime_error(
        "Current TermBuilder supports exactly one bulk layer.");
  }

  return cfg.structure.bulk_layers.front();
}

const SheetConfig& RequireSingleSheet(const ProblemConfig& cfg)
{
  if (cfg.structure.sheets.size() != 1)
  {
    throw std::runtime_error(
        "Current TermBuilder supports exactly one sheet.");
  }

  return cfg.structure.sheets.front();
}

double RequireReferenceTemperature(const ProblemConfig& cfg)
{
  if (cfg.temperature.initializer == TemperatureInitializerType::None)
  {
    throw std::runtime_error(
        "Thermoelastic terms require problem.temperature.reference_temperature.");
  }

  return cfg.temperature.reference_temperature;
}

double RequireParameter(const std::map<std::string, double>& parameters,
                        const std::string& parameter_name,
                        const std::string& context)
{
  auto it = parameters.find(parameter_name);
  if (it == parameters.end())
  {
    throw std::runtime_error(context + " is missing '" + parameter_name + "'.");
  }

  return it->second;
}

} // namespace

void TermBuilder::Build(SimulationContext& ctx)
{
  Build(ctx, Options{});
}

void TermBuilder::Build(SimulationContext& ctx, const Options& opts)
{
  BuildBulkTerms(ctx, opts);
  BuildSheetTerms(ctx, opts);
  BuildCouplingTerms(ctx, opts);
}

void TermBuilder::BuildBulkTerms(SimulationContext& ctx, const Options& opts)
{
  const auto& bulk = RequireSingleBulkLayer(ctx.config);

  if (opts.build_bulk_mechanics)
  {
    mfem::Coefficient& lambda =
        ctx.materials.MakeBulkLambdaCoefficient(bulk.material);
    mfem::Coefficient& mu =
        ctx.materials.MakeBulkMuCoefficient(bulk.material);

    ctx.terms.AddVectorLinear(
        "bulk_elasticity",
        std::make_unique<gsheet3d::BulkElasticityTerm>(lambda, mu));
  }

  if (opts.build_bulk_thermal_strain)
  {
    mfem::Coefficient& lambda =
        ctx.materials.MakeBulkLambdaCoefficient(bulk.material);
    mfem::Coefficient& mu =
        ctx.materials.MakeBulkMuCoefficient(bulk.material);
    mfem::Coefficient& alpha =
        ctx.materials.MakeBulkAlphaCoefficient(bulk.material);

    const double T_ref = RequireReferenceTemperature(ctx.config);

    ctx.terms.AddVectorLinear(
        "bulk_thermal_strain",
        std::make_unique<gsheet3d::BulkThermalStrainTerm>(
            lambda,
            mu,
            alpha,
            ctx.fields.GetScalar("bulk_temperature"),
            T_ref));
  }
}

void TermBuilder::BuildSheetTerms(SimulationContext& ctx, const Options& opts)
{
  const auto& sheet = RequireSingleSheet(ctx.config);

  const double E = ctx.materials.GetSheetYoungsModulus(sheet.material);
  const double nu = ctx.materials.GetSheetPoissonsRatio(sheet.material);
  const double thickness = ctx.materials.GetSheetThickness(sheet.material);

  const double lambda_val =
      thickness * (E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)));
  const double mu_val =
      thickness * (E / (2.0 * (1.0 + nu)));

  if (opts.build_sheet_mechanics)
  {
    mfem::Coefficient& lambda_t =
        ctx.materials.MakeScalarCoefficient(lambda_val);
    mfem::Coefficient& mu_t =
        ctx.materials.MakeScalarCoefficient(mu_val);

    ctx.terms.AddVectorLinear(
        "sheet_elasticity",
        std::make_unique<gsheet3d::MembraneElasticityTerm>(
            lambda_t,
            mu_t));
  }

  if (opts.build_sheet_thermal_strain)
  {
    mfem::Coefficient& lambda_t =
        ctx.materials.MakeScalarCoefficient(lambda_val);
    mfem::Coefficient& mu_t =
        ctx.materials.MakeScalarCoefficient(mu_val);
    mfem::Coefficient& alpha =
        ctx.materials.MakeSheetAlphaCoefficient(sheet.material);

    const double T_ref = RequireReferenceTemperature(ctx.config);

    const std::string sheet_temp_name = sheet.id + "_temperature";

    ctx.terms.AddVectorLinear(
        "sheet_thermal_strain",
        std::make_unique<gsheet3d::MembraneThermalStrainTerm>(
            lambda_t,
            mu_t,
            alpha,
            ctx.fields.GetScalar(sheet_temp_name).X(),
            T_ref));
  }
}

void TermBuilder::BuildCouplingTerms(SimulationContext& ctx, const Options& opts)
{
  if (!opts.build_mechanical_coupling)
  {
    return;
  }

  if (ctx.config.couplings.mechanical.empty())
  {
    return;
  }

  if (ctx.config.couplings.mechanical.size() != 1)
  {
    throw std::runtime_error(
        "Current TermBuilder supports exactly one mechanical coupling entry.");
  }

  const auto& coupling = ctx.config.couplings.mechanical.front();

  const double stiffness =
      RequireParameter(coupling.parameters,
                       "stiffness",
                       "Mechanical coupling entry for sheet '" +
                           coupling.sheet + "'");

  BoundarySheet& sheet = ctx.RequireBoundarySheet(coupling.sheet);

  ctx.terms.AddBlockCoupling(
      "bulk_sheet_penalty",
      std::make_unique<gsheet3d::BulkSheetPenaltyTerm>(
          sheet,
          stiffness));
}

} // namespace gsheet3d::app