#include "gsheet3d/app/builders/term_builder.hpp"

#include <map>
#include <memory>
#include <stdexcept>
#include <string>

#include "gsheet3d/core/mfem_array_utils.hpp"
#include "gsheet3d/terms/bulk_elasticity_term.hpp"
#include "gsheet3d/terms/bulk_sheet_penalty_term.hpp"
#include "gsheet3d/terms/bulk_thermal_strain_term.hpp"
#include "gsheet3d/terms/membrane_elasticity_term.hpp"
#include "gsheet3d/terms/membrane_thermal_strain_term.hpp"

namespace gsheet3d::app
{
namespace
{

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

std::string TermName(const std::string& base,
                     const std::string& id,
                     bool use_suffix)
{
  if (!use_suffix)
  {
    return base;
  }

  return base + ":" + id;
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
  const bool multiple_bulk_layers = ctx.config.structure.bulk_layers.size() > 1;
  const double T_ref = RequireReferenceTemperature(ctx.config);

  for (const auto& bulk : ctx.config.structure.bulk_layers)
  {
    if (bulk.material.empty())
    {
      throw std::runtime_error("Bulk layer '" + bulk.id +
                               "' is missing material.");
    }

    const bool has_region_attrs = !bulk.region_attributes.empty();

    mfem::Array<int> domain_attrs;
    if (has_region_attrs)
    {
      domain_attrs = gsheet3d::make_mfem_array(bulk.region_attributes);
    }

    if (opts.build_bulk_mechanics)
    {
      mfem::Coefficient& lambda =
          ctx.materials.MakeBulkLambdaCoefficient(bulk.material);
      mfem::Coefficient& mu =
          ctx.materials.MakeBulkMuCoefficient(bulk.material);

      if (has_region_attrs)
      {
        ctx.terms.AddVectorLinear(
            TermName("bulk_elasticity", bulk.id, multiple_bulk_layers),
            std::make_unique<gsheet3d::BulkElasticityTerm>(
                lambda,
                mu,
                domain_attrs));
      }
      else
      {
        ctx.terms.AddVectorLinear(
            TermName("bulk_elasticity", bulk.id, multiple_bulk_layers),
            std::make_unique<gsheet3d::BulkElasticityTerm>(
                lambda,
                mu));
      }
    }

    if (opts.build_bulk_thermal_strain)
    {
      mfem::Coefficient& lambda =
          ctx.materials.MakeBulkLambdaCoefficient(bulk.material);
      mfem::Coefficient& mu =
          ctx.materials.MakeBulkMuCoefficient(bulk.material);
      mfem::Coefficient& alpha =
          ctx.materials.MakeBulkAlphaCoefficient(bulk.material);

      if (has_region_attrs)
      {
        ctx.terms.AddVectorLinear(
            TermName("bulk_thermal_strain", bulk.id, multiple_bulk_layers),
            std::make_unique<gsheet3d::BulkThermalStrainTerm>(
                lambda,
                mu,
                alpha,
                ctx.fields.GetScalar("bulk_temperature"),
                T_ref,
                domain_attrs));
      }
      else
      {
        ctx.terms.AddVectorLinear(
            TermName("bulk_thermal_strain", bulk.id, multiple_bulk_layers),
            std::make_unique<gsheet3d::BulkThermalStrainTerm>(
                lambda,
                mu,
                alpha,
                ctx.fields.GetScalar("bulk_temperature"),
                T_ref));
      }
    }
  }
}

void TermBuilder::BuildSheetTerms(SimulationContext& ctx, const Options& opts)
{
  const bool multiple_sheets = ctx.config.structure.sheets.size() > 1;
  const double T_ref = RequireReferenceTemperature(ctx.config);

  for (const auto& sheet : ctx.config.structure.sheets)
  {
    if (sheet.material.empty())
    {
      throw std::runtime_error("Sheet '" + sheet.id +
                               "' is missing material.");
    }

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
          TermName("sheet_elasticity", sheet.id, multiple_sheets),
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

      const std::string sheet_temp_name = sheet.id + "_temperature";

      ctx.terms.AddVectorLinear(
          TermName("sheet_thermal_strain", sheet.id, multiple_sheets),
          std::make_unique<gsheet3d::MembraneThermalStrainTerm>(
              lambda_t,
              mu_t,
              alpha,
              ctx.fields.GetScalar(sheet_temp_name).X(),
              T_ref));
    }
  }
}

void TermBuilder::BuildCouplingTerms(SimulationContext& ctx, const Options& opts)
{
  if (!opts.build_mechanical_coupling)
  {
    return;
  }

  for (const auto& coupling : ctx.config.couplings.mechanical)
  {
    if (coupling.model != CouplingModel::PenaltyDisplacementContinuity)
    {
      throw std::runtime_error(
          "Current TermBuilder only supports penalty displacement continuity.");
    }

    BoundarySheet& sheet = ctx.RequireBoundarySheet(coupling.sheet);

    const std::string name =
        ctx.config.couplings.mechanical.size() == 1
            ? "bulk_sheet_penalty"
            : "bulk_sheet_penalty:" + coupling.sheet;

    const std::string context =
        "Mechanical coupling entry for sheet '" + coupling.sheet + "'";
    if (coupling.parameters.count("stiffness"))
    {
      ctx.terms.AddBlockCoupling(
          name, std::make_unique<gsheet3d::BulkSheetPenaltyTerm>(
                    sheet, RequireParameter(coupling.parameters, "stiffness", context)));
    }
    else
    {
      ctx.terms.AddBlockCoupling(
          name, std::make_unique<gsheet3d::BulkSheetPenaltyTerm>(
                    sheet,
                    RequireParameter(coupling.parameters, "tangential_stiffness", context),
                    RequireParameter(coupling.parameters, "normal_stiffness", context)));
    }
  }
}

} // namespace gsheet3d::app