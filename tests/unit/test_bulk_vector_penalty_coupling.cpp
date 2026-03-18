#include <catch2/catch_test_macros.hpp>

#include "mfem.hpp"

#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/problems/steady_block_vector_problem.hpp"
#include "gsheet3d/terms/bulk_elasticity_term.hpp"
#include "gsheet3d/terms/bulk_vector_mass_term.hpp"
#include "gsheet3d/terms/bulk_vector_mass_mixed_term.hpp"
#include "gsheet3d/utilities/data_utils.hpp"

using namespace gsheet3d;

TEST_CASE("SteadyBlockVectorProblem couples two bulk vector fields with volume penalty",
          "[block][vector][coupling]")
{
  // --------------------------------------------------
  // mesh
  // --------------------------------------------------
  const int nx = 5;
  const int ny = 5;
  const int nz = 5;

  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
      nx, ny, nz,
      mfem::Element::HEXAHEDRON,
      1.0, 1.0, 1.0);

  const int order = 2;

  // --------------------------------------------------
  // fields
  // --------------------------------------------------
  VectorField u1("u1", mesh, order);
  VectorField u2("u2", mesh, order);

  // --------------------------------------------------
  // material
  // --------------------------------------------------
  const double E  = 1000.0;
  const double nu = 0.25;

  mfem::ConstantCoefficient lambda(E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)));
  mfem::ConstantCoefficient mu(E / (2.0 * (1.0 + nu)));

  BulkElasticityTerm elasticity(lambda, mu);

  // penalty strength
  const double eta = 1.0e9;
  mfem::ConstantCoefficient plus_eta( eta);
  mfem::ConstantCoefficient minus_eta(-eta);

  BulkVectorMassTerm      diag_penalty(plus_eta);
  BulkVectorMassMixedTerm offdiag_penalty(minus_eta);

  // --------------------------------------------------
  // exact affine field
  // --------------------------------------------------
  auto u_exact = [](const mfem::Vector& x, mfem::Vector& u)
  {
    u.SetSize(3);
    u(0) = 1.0 + 2.0 * x(0);
    u(1) = -3.0 + 1.0 * x(1);
    u(2) = 4.0 - 1.0 * x(2);
  };

  mfem::VectorFunctionCoefficient u_exact_coeff(3, u_exact);

  // --------------------------------------------------
  // boundary sets
  // --------------------------------------------------
  auto planes = gsheet3d::find_cartesian_boundary_planes(mesh, 1.0e-10);

  mfem::Array<int> all_boundaries = gsheet3d::UnionArrays({
      planes.xmin.attrs, planes.xmax.attrs,
      planes.ymin.attrs, planes.ymax.attrs,
      planes.zmin.attrs, planes.zmax.attrs
  });

  // minimal pin set for u2: enough to kill rigid modes without fully prescribing it
  mfem::Array<int> pin_boundaries = gsheet3d::UnionArrays({
      planes.xmin.attrs, 
      planes.ymin.attrs, 
      planes.zmin.attrs
  });

  // --------------------------------------------------
  // problem
  // --------------------------------------------------
  SteadyBlockVectorProblem problem({&u1, &u2});

  // elasticity on both fields
  problem.AddTerm(0, elasticity);
  problem.AddTerm(1, elasticity);

  // +eta * (u1,v1) and +eta * (u2,v2)
  problem.AddTerm(0, diag_penalty);
  problem.AddTerm(1, diag_penalty);

  // -eta * (u2,v1) and -eta * (u1,v2)
  problem.AddOffDiagonalTerm(0, 1, offdiag_penalty); // test v1, trial u2
  problem.AddOffDiagonalTerm(1, 0, offdiag_penalty); // test v2, trial u1

  // u1 fully constrained to exact affine displacement
  VectorEssentialBC dbc1(mesh, all_boundaries, &u_exact_coeff);
  problem.AddEssentialBC(0, dbc1);

  // u2 only minimally pinned, to remove rigid body motion
  VectorEssentialBC dbc2(mesh, pin_boundaries, &u_exact_coeff);
  problem.AddEssentialBC(1, dbc2);

  SteadyBlockVectorProblem::SolverOptions opts;
  opts.max_iter = 1000;
  opts.rel_tol = 0.0;
  opts.abs_tol = 1.0e-20;
  opts.print_level = 3;
  opts.use_gmres = false;

  problem.SetSolverOptions(opts);
  problem.Assemble();
  problem.Solve();

  // --------------------------------------------------
  // checks
  // --------------------------------------------------
  mfem::VectorFunctionCoefficient exact(3, u_exact);

  const double err1 = u1.X().ComputeL2Error(exact);
  const double err2 = u2.X().ComputeL2Error(exact);

  // direct difference check between fields
  mfem::GridFunction diff(&u1.FESpace());
  diff = u1.X();
  diff -= u2.X();
  const double diff_norm = diff.Norml2();
  INFO("diff_norm = " << diff_norm);

  // u1 should be exact up to FE/solver tolerance
  REQUIRE(err1 < 1e-4);

  // u2 should be strongly dragged onto u1 by the large penalty
  REQUIRE(err2 < 1e-4);


  REQUIRE(diff_norm < 1e-3);
}