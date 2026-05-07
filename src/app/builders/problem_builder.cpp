#include "gsheet3d/app/builders/problem_builder.hpp"
#include "gsheet3d/terms/bulk_diffusion_term.hpp"
#include "gsheet3d/problems/steady_linear_scalar_problem.hpp"
#include "gsheet3d/core/mfem_array_utils.hpp"
#include "gsheet3d/bc/bc.hpp"

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace gsheet3d::app
{
namespace
{

constexpr int kBulkDisplacementField = 0;
constexpr int kSheetDisplacementField = 1;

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

mfem::Array<int> ToMfemArray(const std::vector<int>& values)
{
  mfem::Array<int> result;
  result.SetSize(static_cast<int>(values.size()));

  for (int i = 0; i < result.Size(); ++i)
  {
    result[i] = values[static_cast<std::size_t>(i)];
  }

  return result;
}

mfem::Array<int> BoundaryAttrsForRegion(const SimulationContext& ctx,
                                        const RegionConfig& region)
{
  if (!region.boundary_attributes.empty())
  {
    return gsheet3d::make_mfem_array(region.boundary_attributes);
  }

  if (region.face)
  {
    const std::string& face = *region.face;

    if (face == "xmin") { return ctx.bulk_boundary_attrs.xmin; }
    if (face == "xmax") { return ctx.bulk_boundary_attrs.xmax; }
    if (face == "ymin") { return ctx.bulk_boundary_attrs.ymin; }
    if (face == "ymax") { return ctx.bulk_boundary_attrs.ymax; }
    if (face == "zmin") { return ctx.bulk_boundary_attrs.zmin; }
    if (face == "zmax") { return ctx.bulk_boundary_attrs.zmax; }

    throw std::runtime_error("Unsupported boundary face name '" + face + "'.");
  }

  throw std::runtime_error(
      "Boundary condition region must specify boundary_attributes or face.");
}

mfem::Vector MakeVectorValue(const MechanicalBoundaryConditionConfig& bc,
                             int vdim)
{
  mfem::Vector value(vdim);
  value = 0.0;

  if (bc.components.size() != bc.value.size())
  {
    throw std::runtime_error(
        "Mechanical BC components and value vectors must have same length.");
  }

  for (std::size_t i = 0; i < bc.components.size(); ++i)
  {
    const auto& c = bc.components[i];

    int idx = -1;
    if (c == "x" || c == "0")
    {
      idx = 0;
    }
    else if (c == "y" || c == "1")
    {
      idx = 1;
    }
    else if (c == "z" || c == "2")
    {
      idx = 2;
    }
    else
    {
      throw std::runtime_error("Unsupported mechanical BC component '" + c + "'.");
    }

    if (idx >= vdim)
    {
      throw std::runtime_error("Mechanical BC component index exceeds field vdim.");
    }

    value(idx) = bc.value[i];
  }

  return value;
}

double RequireScalarBCValue(const ThermalBoundaryConditionConfig& bc,
                            const std::string& context)
{
  if (!bc.value)
  {
    throw std::runtime_error(context + " must specify value.");
  }

  return *bc.value;
}

} // namespace

void ProblemBuilder::BuildSteadyThermalProblem(SimulationContext& ctx)
{
  auto& T = ctx.fields.GetScalar("bulk_temperature");

  ctx.steady_thermal_problem =
      std::make_unique<SteadyLinearScalarProblem>(T);

  SetSolverOptions(ctx, *ctx.steady_thermal_problem);
  AddThermalTerms(ctx, *ctx.steady_thermal_problem);
  AddThermalBCs(ctx, *ctx.steady_thermal_problem);
}

void ProblemBuilder::BuildSteadyThermoelasticProblem(SimulationContext& ctx)
{
  std::vector<VectorField*> fields;
  AddFields(ctx, fields);

  ctx.steady_block_vector_problem =
      std::make_unique<SteadyBlockVectorProblem>(fields);

  SetSolverOptions(ctx, *ctx.steady_block_vector_problem);
  AddTerms(ctx, *ctx.steady_block_vector_problem);
  AddEssentialBCs(ctx, *ctx.steady_block_vector_problem);
}

void ProblemBuilder::AddFields(SimulationContext& ctx,
                               std::vector<VectorField*>& fields)
{
  if (ctx.config.structure.sheets.size() != 1)
  {
    throw std::runtime_error(
        "ProblemBuilder currently supports exactly one sheet.");
  }

  const auto& sheet = ctx.config.structure.sheets.front();

  fields.clear();
  fields.push_back(&ctx.fields.GetVector("bulk_displacement"));
  fields.push_back(&ctx.fields.GetVector(sheet.id + "_displacement"));
}

void ProblemBuilder::AddTerms(SimulationContext& ctx,
                              SteadyBlockVectorProblem& problem)
{
  const bool multiple_bulk_layers = ctx.config.structure.bulk_layers.size() > 1;

  for (const auto& bulk : ctx.config.structure.bulk_layers)
  {
    const std::string elasticity_name =
        TermName("bulk_elasticity", bulk.id, multiple_bulk_layers);
    const std::string thermal_name =
        TermName("bulk_thermal_strain", bulk.id, multiple_bulk_layers);

    problem.AddTerm(kBulkDisplacementField,
                    ctx.terms.GetVectorLinear(elasticity_name));
    problem.AddTerm(kBulkDisplacementField,
                    ctx.terms.GetVectorLinear(thermal_name));
  }

  const bool multiple_sheets = ctx.config.structure.sheets.size() > 1;

  for (const auto& sheet : ctx.config.structure.sheets)
  {
    const std::string elasticity_name =
        TermName("sheet_elasticity", sheet.id, multiple_sheets);
    const std::string thermal_name =
        TermName("sheet_thermal_strain", sheet.id, multiple_sheets);

    problem.AddTerm(kSheetDisplacementField,
                    ctx.terms.GetVectorLinear(elasticity_name));
    problem.AddTerm(kSheetDisplacementField,
                    ctx.terms.GetVectorLinear(thermal_name));
  }

  for (const auto* term : ctx.terms.AllBlockCoupling())
  {
    problem.AddBlockTerm(*term);
  }
}

void ProblemBuilder::AddEssentialBCs(SimulationContext& ctx,
                                     SteadyBlockVectorProblem& problem)
{
  for (const auto& bc_cfg : ctx.config.boundary_conditions.mechanical)
  {
    if (bc_cfg.type != BoundaryConditionType::Essential)
    {
      continue;
    }

    if (bc_cfg.region.sheet)
    {
      throw std::runtime_error(
          "Sheet mechanical essential BCs are not wired in ProblemBuilder yet.");
    }

    const mfem::Array<int> attrs =
        BoundaryAttrsForRegion(ctx, bc_cfg.region);

    const int vdim =
        ctx.fields.GetVector("bulk_displacement").FESpace().GetVDim();

    mfem::Vector value = MakeVectorValue(bc_cfg, vdim);

    auto coeff =
        std::make_unique<mfem::VectorConstantCoefficient>(value);

    auto bc =
        std::make_unique<VectorEssentialBC>(
            ctx.RequireBulkMesh(),
            attrs,
            coeff.get());

    VectorEssentialBC& bc_ref = *bc;

    ctx.owned_vector_coefficients.push_back(std::move(coeff));
    ctx.owned_vector_essential_bcs.push_back(std::move(bc));

    problem.AddEssentialBC(kBulkDisplacementField, bc_ref);
  }
}

void ProblemBuilder::AddThermalBCs(SimulationContext& ctx,
                                   SteadyLinearScalarProblem& problem)
{
  for (const auto& bc_cfg : ctx.config.boundary_conditions.thermal)
  {
    if (bc_cfg.region.sheet)
    {
      throw std::runtime_error(
          "Sheet thermal BCs are not wired in ProblemBuilder yet.");
    }

    const mfem::Array<int> attrs =
        BoundaryAttrsForRegion(ctx, bc_cfg.region);

    if (bc_cfg.type == BoundaryConditionType::Essential)
    {
      const double value =
          RequireScalarBCValue(bc_cfg, "Thermal boundary condition");

      auto coeff =
          std::make_unique<mfem::ConstantCoefficient>(value);

      auto bc =
          std::make_unique<ScalarEssentialBC>(
              ctx.RequireBulkMesh(),
              attrs,
              coeff.get());

      ScalarEssentialBC& bc_ref = *bc;

      ctx.owned_scalar_coefficients.push_back(std::move(coeff));
      ctx.owned_scalar_essential_bcs.push_back(std::move(bc));

      problem.AddEssentialBC(bc_ref);
    }
    else if (bc_cfg.type == BoundaryConditionType::Natural)
    {
      const double value =
          RequireScalarBCValue(bc_cfg, "Thermal natural boundary condition");

      auto coeff =
          std::make_unique<mfem::ConstantCoefficient>(value);

      auto bc =
          std::make_unique<ScalarNaturalBC>(
              ctx.RequireBulkMesh(),
              attrs,
              coeff.get());

      ScalarNaturalBC& bc_ref = *bc;

      ctx.owned_scalar_coefficients.push_back(std::move(coeff));
      ctx.owned_scalar_natural_bcs.push_back(std::move(bc));

      problem.AddNaturalBC(bc_ref);
    }
    else
    {
      throw std::runtime_error(
          "Unsupported thermal boundary condition type in steady thermal problem.");
    }
  }
}

void ProblemBuilder::AddThermalTerms(SimulationContext& ctx,
                                     SteadyLinearScalarProblem& problem)
{
  const bool multiple_bulk_layers =
      ctx.config.structure.bulk_layers.size() > 1;

  for (const auto& bulk : ctx.config.structure.bulk_layers)
  {
    mfem::Coefficient& kappa =
        ctx.materials.MakeBulkThermalConductivityCoefficient(bulk.material);

    const std::string name =
        TermName("bulk_diffusion", bulk.id, multiple_bulk_layers);

    std::unique_ptr<ScalarLinearTerm> term;

    if (!bulk.region_attributes.empty())
    {
      mfem::Array<int> domain_attrs = ToMfemArray(bulk.region_attributes);

      term = std::make_unique<BulkDiffusionTerm>(
          kappa,
          domain_attrs);
    }
    else
    {
      term = std::make_unique<BulkDiffusionTerm>(kappa);
    }

    ScalarLinearTerm& term_ref = *term;
    ctx.owned_scalar_terms.push_back(std::move(term));

    problem.AddTerm(term_ref);
  }
}


void ProblemBuilder::SetSolverOptions(SimulationContext& ctx,
                                      SteadyBlockVectorProblem& problem)
{
  SteadyBlockVectorProblem::SolverOptions opts;

  opts.rel_tol = ctx.config.solver.linear.relative_tolerance;
  opts.abs_tol = ctx.config.solver.linear.absolute_tolerance;
  opts.max_iter = ctx.config.solver.linear.max_iterations;
  opts.print_level = ctx.config.solver.linear.print_level;

  problem.SetSolverOptions(opts);
}


void ProblemBuilder::SetSolverOptions(SimulationContext& ctx,
                                      SteadyLinearScalarProblem& problem)
{
  SteadyLinearScalarProblem::SolverOptions opts;

  opts.rel_tol = ctx.config.solver.linear.relative_tolerance;
  opts.abs_tol = ctx.config.solver.linear.absolute_tolerance;
  opts.max_iter = ctx.config.solver.linear.max_iterations;
  opts.print_level = ctx.config.solver.linear.print_level;

  problem.SetSolverOptions(opts);
}

} // namespace gsheet3d::app