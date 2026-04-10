#include <cmath>
#include <memory>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include "mfem.hpp"

#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/trace_transfer.hpp"
#include "gsheet3d/problems/steady_block_vector_problem.hpp"
#include "gsheet3d/terms/bulk_elasticity_term.hpp"
#include "gsheet3d/terms/bulk_sheet_penalty_term.hpp"
#include "gsheet3d/terms/bulk_thermal_strain_term.hpp"
#include "gsheet3d/terms/membrane_elasticity_term.hpp"

namespace
{

struct SweepResult
{
  double sheet_norm = 0.0;
  double trace_norm = 0.0;
  double mismatch_norm = 0.0;
  double delta_T = 0.0;
  double alpha = 0.0;
};

SweepResult RunHeatedSubstrateCase(double sheet_E, const double gamma = 1.0e8)
{
  auto mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(4, 4, 2,
                                  mfem::Element::HEXAHEDRON,
                                  1.0, 1.0, 0.2));

  constexpr int order = 2;
  constexpr int vdim  = 3;
  constexpr double current_temperature = 100.0;

  auto planes = gsheet3d::find_cartesian_boundary_planes(*mesh, 1.0e-6);
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(*mesh, planes.zmax.attrs);
  REQUIRE(sheet);

  gsheet3d::VectorField u_bulk("u_bulk", *mesh, order, vdim);
  gsheet3d::VectorField u_sheet("u_sheet", sheet->Mesh(), order, vdim);
  gsheet3d::ScalarField T("T", *mesh, order);

  mfem::ConstantCoefficient T_coeff(current_temperature);
  T.X().ProjectCoefficient(T_coeff);

  // Bulk material
  const double bulk_E    = 1000.0;
  const double bulk_nu   = 0.25;
  const double alpha_val = 1.0e-6;
  const double T_ref     = 0.0;

  mfem::ConstantCoefficient bulk_lambda(
      bulk_E * bulk_nu / ((1.0 + bulk_nu) * (1.0 - 2.0 * bulk_nu)));
  mfem::ConstantCoefficient bulk_mu(
      bulk_E / (2.0 * (1.0 + bulk_nu)));

  // Sheet material
  const double sheet_nu = 0.25;
  mfem::ConstantCoefficient sheet_lambda(
      sheet_E * sheet_nu / ((1.0 + sheet_nu) * (1.0 - 2.0 * sheet_nu)));
  mfem::ConstantCoefficient sheet_mu(
      sheet_E / (2.0 * (1.0 + sheet_nu)));

  mfem::ConstantCoefficient alpha(alpha_val);

  gsheet3d::BulkElasticityTerm bulk_elasticity(bulk_lambda, bulk_mu);
  gsheet3d::BulkThermalStrainTerm bulk_thermal(
      bulk_lambda, bulk_mu, alpha, T, T_ref);
  gsheet3d::MembraneElasticityTerm sheet_elasticity(sheet_lambda, sheet_mu);
  gsheet3d::BulkSheetPenaltyTerm coupling(*sheet, 0, 1, gamma);

  gsheet3d::SteadyBlockVectorProblem problem({&u_bulk, &u_sheet});
  problem.AddTerm(0, bulk_elasticity);
  problem.AddTerm(0, bulk_thermal);
  problem.AddTerm(1, sheet_elasticity);
  problem.AddBlockTerm(coupling);

  mfem::Vector zero_vec(vdim);
  zero_vec = 0.0;
  mfem::VectorConstantCoefficient zero_coeff(zero_vec);
  gsheet3d::VectorEssentialBC bottom_bc(u_bulk.Mesh(), planes.zmin.attrs, &zero_coeff);
  problem.AddEssentialBC(0, bottom_bc);

  gsheet3d::SteadyBlockVectorProblem::SolverOptions opts;
  opts.max_iter = 1000;
  opts.rel_tol = 1.0e-12;
  opts.abs_tol = 1.0e-20;
  opts.print_level = 0;
  opts.use_gmres = false;

  problem.SetSolverOptions(opts);
  problem.Assemble();
  problem.Solve();

  mfem::GridFunction u_bulk_trace(&u_sheet.FESpace());
  gsheet3d::TransferParentToBoundarySubMesh(*sheet, u_bulk.X(), u_bulk_trace);

  mfem::GridFunction diff(&u_sheet.FESpace());
  diff = u_bulk_trace;
  diff -= u_sheet.X();

  SweepResult result;
  result.sheet_norm    = u_sheet.X().Norml2();
  result.trace_norm    = u_bulk_trace.Norml2();
  result.mismatch_norm = diff.Norml2();
  result.alpha         = alpha_val;
  result.delta_T       = current_temperature - T_ref;

  CAPTURE(current_temperature - T_ref);
  CAPTURE(sheet_E);
  CAPTURE(result.sheet_norm);
  CAPTURE(result.trace_norm);
  CAPTURE(result.mismatch_norm);

  REQUIRE(std::isfinite(result.sheet_norm));
  REQUIRE(std::isfinite(result.trace_norm));
  REQUIRE(std::isfinite(result.mismatch_norm));

  REQUIRE(result.sheet_norm > 0.0);
  REQUIRE(result.trace_norm > 0.0);

  return result;
}

} // namespace

TEST_CASE("Heated substrate response varies sensibly with sheet stiffness",
          "[thermoelastic][sheet][substrate][stiffness]")
{
  const SweepResult soft   = RunHeatedSubstrateCase(1.0, 1.0e9);
  const SweepResult medium = RunHeatedSubstrateCase(1000.0, 1.0e9);
  const SweepResult stiff  = RunHeatedSubstrateCase(1.0e6, 1.0e9);

  INFO("soft.sheet_norm   = " << soft.sheet_norm);
  INFO("medium.sheet_norm = " << medium.sheet_norm);
  INFO("stiff.sheet_norm  = " << stiff.sheet_norm);

  INFO("soft.mismatch_norm   = " << soft.mismatch_norm);
  INFO("medium.mismatch_norm = " << medium.mismatch_norm);
  INFO("stiff.mismatch_norm  = " << stiff.mismatch_norm);

  INFO("delta_T =" << soft.delta_T);
  INFO("alpha =" << soft.alpha);

  // With fixed penalty, a stiffer sheet should resist the substrate more.
  CHECK(soft.mismatch_norm <= medium.mismatch_norm);
  CHECK(medium.mismatch_norm <= stiff.mismatch_norm);

  // The sheet displacement should not grow as the sheet becomes much stiffer.
  CHECK(stiff.sheet_norm <= medium.sheet_norm);
  CHECK(medium.sheet_norm <= soft.sheet_norm);

}