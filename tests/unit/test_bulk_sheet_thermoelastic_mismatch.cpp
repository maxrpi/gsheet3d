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
#include "gsheet3d/terms/membrane_thermal_strain_term.hpp"

namespace
{

struct CaseResult
{
  double bulk_norm = 0.0;
  double sheet_norm = 0.0;
  double trace_norm = 0.0;
  double mismatch_norm = 0.0;
};

CaseResult RunFilmSubstrateCase(double alpha_bulk_val,
                                double alpha_sheet_val,
                                double delta_T,
                                double gamma)
{
  auto mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(4, 4, 2,
                                  mfem::Element::HEXAHEDRON,
                                  1.0, 1.0, 0.2));

  constexpr int order = 2;
  constexpr int vdim  = 3;
  constexpr double T_ref = 0.0;

  auto planes = gsheet3d::find_cartesian_boundary_planes(*mesh, 1.0e-6);
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(*mesh, planes.zmax.attrs);
  REQUIRE(sheet);

  // Fields
  gsheet3d::VectorField u_bulk("u_bulk", *mesh, order, vdim);
  gsheet3d::VectorField u_sheet("u_sheet", sheet->Mesh(), order, vdim);
  gsheet3d::ScalarField T_bulk("T_bulk", *mesh, order);
  gsheet3d::ScalarField T_sheet("T_sheet", sheet->Mesh(), order);

  mfem::ConstantCoefficient T_coeff(delta_T);
  T_bulk.X().ProjectCoefficient(T_coeff);
  T_sheet.X().ProjectCoefficient(T_coeff);

  // Material
  const double bulk_E    = 1000.0;
  const double bulk_nu   = 0.25;
  const double sheet_E   = 1000.0;
  const double sheet_nu  = 0.25;

  mfem::ConstantCoefficient bulk_lambda(
      bulk_E * bulk_nu / ((1.0 + bulk_nu) * (1.0 - 2.0 * bulk_nu)));
  mfem::ConstantCoefficient bulk_mu(
      bulk_E / (2.0 * (1.0 + bulk_nu)));

  mfem::ConstantCoefficient sheet_lambda(
      sheet_E * sheet_nu / ((1.0 + sheet_nu) * (1.0 - 2.0 * sheet_nu)));
  mfem::ConstantCoefficient sheet_mu(
      sheet_E / (2.0 * (1.0 + sheet_nu)));

  mfem::ConstantCoefficient alpha_bulk(alpha_bulk_val);
  mfem::ConstantCoefficient alpha_sheet(alpha_sheet_val);

  // Terms
  gsheet3d::BulkElasticityTerm bulk_elasticity(bulk_lambda, bulk_mu);
  gsheet3d::BulkThermalStrainTerm bulk_thermal(
      bulk_lambda, bulk_mu, alpha_bulk, T_bulk, T_ref);

  gsheet3d::MembraneElasticityTerm sheet_elasticity(sheet_lambda, sheet_mu);
  gsheet3d::MembraneThermalStrainTerm sheet_thermal(
      sheet_lambda, sheet_mu, alpha_sheet, T_sheet.X(), T_ref);

  gsheet3d::BulkSheetPenaltyTerm coupling(*sheet, 0, 1, gamma);

  gsheet3d::SteadyBlockVectorProblem problem({&u_bulk, &u_sheet});
  problem.AddTerm(0, bulk_elasticity);
  problem.AddTerm(0, bulk_thermal);
  problem.AddTerm(1, sheet_elasticity);
  problem.AddTerm(1, sheet_thermal);
  problem.AddBlockTerm(coupling);

  // Clamp bottom of substrate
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

  CaseResult result;
  result.bulk_norm = u_bulk.X().Norml2();
  result.sheet_norm = u_sheet.X().Norml2();
  result.trace_norm = u_bulk_trace.Norml2();
  result.mismatch_norm = diff.Norml2();

  REQUIRE(std::isfinite(result.bulk_norm));
  REQUIRE(std::isfinite(result.sheet_norm));
  REQUIRE(std::isfinite(result.trace_norm));
  REQUIRE(std::isfinite(result.mismatch_norm));

  REQUIRE(result.bulk_norm > 0.0);
  REQUIRE(result.sheet_norm > 0.0);
  REQUIRE(result.trace_norm > 0.0);

  return result;
}

} // namespace

TEST_CASE("Coupled film-substrate thermoelastic response reflects sheet thermal expansion",
          "[thermoelastic][sheet][substrate][mismatch]")
{
  const double delta_T = 100.0;
  const double gamma   = 1.0e8;
  const double alpha0  = 1.0e-3;

  SECTION("matched bulk and sheet thermal expansion gives small interface mismatch")
  {
    const CaseResult matched =
        RunFilmSubstrateCase(alpha0, alpha0, delta_T, gamma);

    CAPTURE(matched.bulk_norm,
            matched.sheet_norm,
            matched.trace_norm,
            matched.mismatch_norm);

    CHECK(matched.mismatch_norm < 1.0e-2);
    CHECK(matched.mismatch_norm < 1.0e-2 * matched.trace_norm + 1.0e-10);
  }

  SECTION("CTE mismatch increases interface mismatch relative to matched case")
  {
    const CaseResult matched =
        RunFilmSubstrateCase(alpha0, alpha0, delta_T, gamma);

    const CaseResult mismatched =
        RunFilmSubstrateCase(alpha0, 2.0 * alpha0, delta_T, gamma);

    CAPTURE(matched.bulk_norm,
            matched.sheet_norm,
            matched.trace_norm,
            matched.mismatch_norm);

    CAPTURE(mismatched.bulk_norm,
            mismatched.sheet_norm,
            mismatched.trace_norm,
            mismatched.mismatch_norm);

    CHECK(matched.mismatch_norm < 1.0e-2);

    CHECK(mismatched.mismatch_norm > matched.mismatch_norm);
    CHECK(mismatched.sheet_norm > 0.0);
    CHECK(mismatched.trace_norm > 0.0);
  }

  SECTION("zero sheet CTE differs from matched-expansion baseline")
  {
    const CaseResult matched =
        RunFilmSubstrateCase(alpha0, alpha0, delta_T, gamma);

    const CaseResult passive_sheet =
        RunFilmSubstrateCase(alpha0, 0.0, delta_T, gamma);

    CAPTURE(matched.bulk_norm,
            matched.sheet_norm,
            matched.trace_norm,
            matched.mismatch_norm);

    CAPTURE(passive_sheet.bulk_norm,
            passive_sheet.sheet_norm,
            passive_sheet.trace_norm,
            passive_sheet.mismatch_norm);

    CHECK(passive_sheet.mismatch_norm > matched.mismatch_norm);
  }
}