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

double MaxAbs(const mfem::Vector& v)
{
  double m = 0.0;
  for (int i = 0; i < v.Size(); ++i)
  {
    m = std::max(m, std::abs(v(i)));
  }
  return m;
}

} // namespace

TEST_CASE("Heated substrate drives coupled sheet displacement",
          "[thermoelastic][sheet][substrate][block]")
{
  auto mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(4, 4, 2,
                                  mfem::Element::HEXAHEDRON,
                                  1.0, 1.0, 0.2));

  constexpr int order = 2;
  constexpr int vdim  = 3;
  const double gamma  = 1.0e8;

  auto planes = gsheet3d::find_cartesian_boundary_planes(*mesh, 1.0e-6);
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(*mesh, planes.zmax.attrs);
  REQUIRE(sheet);

  // --------------------------------------------------------------------------
  // Fields
  // --------------------------------------------------------------------------
  gsheet3d::VectorField u_bulk("u_bulk", *mesh, order, vdim);
  gsheet3d::VectorField u_sheet("u_sheet", sheet->Mesh(), order, vdim);
  gsheet3d::ScalarField T("T", *mesh, order);

  // Constant temperature rise in the bulk.
  mfem::ConstantCoefficient T_coeff(100.0);
  T.X().ProjectCoefficient(T_coeff);

  // --------------------------------------------------------------------------
  // Material / terms
  // --------------------------------------------------------------------------
  const double E        = 1000.0;
  const double nu       = 0.25;
  const double alpha_v  = 1.0e-3;
  const double T_ref    = 0.0;

  mfem::ConstantCoefficient lambda(E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)));
  mfem::ConstantCoefficient mu(E / (2.0 * (1.0 + nu)));
  mfem::ConstantCoefficient alpha(alpha_v);

  gsheet3d::BulkElasticityTerm bulk_elasticity(lambda, mu);
  gsheet3d::BulkThermalStrainTerm bulk_thermal(lambda, mu, alpha, T, T_ref);
  gsheet3d::MembraneElasticityTerm sheet_elasticity(lambda, mu);
  gsheet3d::BulkSheetPenaltyTerm coupling(*sheet, 0, 1, gamma);

  // --------------------------------------------------------------------------
  // Problem
  // --------------------------------------------------------------------------
  gsheet3d::SteadyBlockVectorProblem problem({&u_bulk, &u_sheet});

  problem.AddTerm(0, bulk_elasticity);
  problem.AddTerm(0, bulk_thermal);
  problem.AddTerm(1, sheet_elasticity);
  problem.AddBlockTerm(coupling);

  // Clamp the bottom of the substrate.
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

  // --------------------------------------------------------------------------
  // Basic sanity checks
  // --------------------------------------------------------------------------
  const double bulk_norm  = u_bulk.X().Norml2();
  const double sheet_norm = u_sheet.X().Norml2();

  INFO("bulk_norm  = " << bulk_norm);
  INFO("sheet_norm = " << sheet_norm);

  REQUIRE(std::isfinite(bulk_norm));
  REQUIRE(std::isfinite(sheet_norm));
  REQUIRE(bulk_norm > 0.0);
  REQUIRE(sheet_norm > 0.0);

  // --------------------------------------------------------------------------
  // Coupling check: sheet displacement should track the bulk trace
  // --------------------------------------------------------------------------
  mfem::GridFunction u_bulk_trace(&u_sheet.FESpace());
  gsheet3d::TransferParentToBoundarySubMesh(*sheet, u_bulk.X(), u_bulk_trace);

  mfem::GridFunction diff(&u_sheet.FESpace());
  diff = u_bulk_trace;
  diff -= u_sheet.X();

  const double trace_mismatch = diff.Norml2();
  INFO("trace_mismatch = " << trace_mismatch);

  REQUIRE(std::isfinite(trace_mismatch));

  // Penalty coupling is approximate, not exact. Start loose.
  REQUIRE(trace_mismatch < 1.0e-2);

  // Optional extra check: the traced bulk field itself is nontrivial.
  const double trace_norm = u_bulk_trace.Norml2();
  INFO("trace_norm = " << trace_norm);
  REQUIRE(trace_norm > 0.0);
}