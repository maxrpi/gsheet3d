#include <catch2/catch_test_macros.hpp>

#include "mfem.hpp"

#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/core/mfem_array_utils.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/problems/steady_linear_scalar_problem.hpp"
#include "gsheet3d/terms/bulk_diffusion_term.hpp"
#include "gsheet3d/utilities/io_utils.hpp"

namespace
{

double exact_linear_temperature(const mfem::Vector& x)
{
  return x[0];
}

} // namespace

TEST_CASE("SteadyLinearScalarProblem solves 1D linear conduction with Dirichlet BCs",
          "[steady_thermal][1d][dirichlet]")
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian1D(10, 1.0);

  REQUIRE(mesh.Dimension() == 1);
  REQUIRE(mesh.bdr_attributes.Size() >= 2);

  gsheet3d::ScalarField T("T", mesh, 1);

  mfem::ConstantCoefficient kappa(1.0);
  gsheet3d::BulkDiffusionTerm diffusion(kappa);

  mfem::ConstantCoefficient T_left(0.0);
  mfem::ConstantCoefficient T_right(1.0);

  gsheet3d::SteadyLinearScalarProblem problem(T);
  problem.SetRelTol(1e-13);
  problem.SetMaxIter(500);

  problem.AddTerm(diffusion);
  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(mesh, gsheet3d::make_mfem_array({1}), &T_left));
  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(mesh, gsheet3d::make_mfem_array({2}), &T_right));

  REQUIRE_NOTHROW(problem.Solve());

  mfem::FunctionCoefficient exact(exact_linear_temperature);
  const double l2_error = T.X().ComputeL2Error(exact);

  INFO("L2 error = " << l2_error);
  REQUIRE(l2_error < 1e-8);
}


namespace
{

double exact_linear_x(const mfem::Vector& x)
{
  return x[0];
}

} // namespace

TEST_CASE("SteadyLinearScalarProblem solves 2D linear conduction with Dirichlet BCs",
          "[steady_thermal][2d][dirichlet]")
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
      10, 10, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);

  REQUIRE(mesh.Dimension() == 2);
  REQUIRE(mesh.bdr_attributes.Size() >= 4);

  gsheet3d::ScalarField T("T", mesh, 1);

  mfem::ConstantCoefficient kappa(1.0);
  gsheet3d::BulkDiffusionTerm diffusion(kappa);

  mfem::ConstantCoefficient T_left(0.0);
  mfem::ConstantCoefficient T_right(1.0);

  gsheet3d::SteadyLinearScalarProblem problem(T);
  problem.SetRelTol(1e-16);
  problem.SetMaxIter(1000);

  problem.AddTerm(diffusion);

  // For MFEM Cartesian 2D meshes, boundary attributes are typically:
  // 1 = bottom, 2 = right, 3 = top, 4 = left
  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(mesh, gsheet3d::make_mfem_array({4}), &T_left));
  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(mesh, gsheet3d::make_mfem_array({2}), &T_right));

  REQUIRE_NOTHROW(problem.Solve());

  mfem::FunctionCoefficient exact(exact_linear_x);
  const double l2_error = T.X().ComputeL2Error(exact);

  INFO("2D L2 error = " << l2_error);
  REQUIRE(l2_error < 1e-8);
}

TEST_CASE("SteadyLinearScalarProblem solves 3D linear conduction with Dirichlet BCs",
          "[steady_thermal][3d][dirichlet]")
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
      6, 4, 3, mfem::Element::HEXAHEDRON, 1.0, 1.0, 1.0);

  REQUIRE(mesh.Dimension() == 3);
  REQUIRE(mesh.bdr_attributes.Size() >= 6);

  gsheet3d::ScalarField T("T", mesh, 1);

  mfem::ConstantCoefficient kappa(1.0);
  gsheet3d::BulkDiffusionTerm diffusion(kappa);

  mfem::ConstantCoefficient T_xmin(0.0);
  mfem::ConstantCoefficient T_xmax(1.0);

  gsheet3d::SteadyLinearScalarProblem problem(T);
  problem.SetRelTol(1e-16);
  problem.SetMaxIter(1000);

  problem.AddTerm(diffusion);

  auto planes = gsheet3d::find_cartesian_boundary_planes(mesh, 1.0e-10);

  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(mesh, planes.xmin.attrs, &T_xmin));
  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(mesh, planes.xmax.attrs, &T_xmax));

  REQUIRE_NOTHROW(problem.Solve());

  mfem::FunctionCoefficient exact(exact_linear_x);
  const double l2_error = T.X().ComputeL2Error(exact);

  INFO("3D L2 error = " << l2_error);
  REQUIRE(l2_error < 1e-8);
}

TEST_CASE("SteadyLinearScalarProblem solves 3D linear conduction with Dirichlet and Neumann BCs",
          "[steady_linear_scalar][3d][neumann]")
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
      6, 4, 3, mfem::Element::HEXAHEDRON, 1.0, 1.0, 1.0);

  REQUIRE(mesh.Dimension() == 3);
  REQUIRE(mesh.bdr_attributes.Size() >= 6);

  gsheet3d::ScalarField T("T", mesh, 1);

  mfem::ConstantCoefficient kappa(1.0);
  gsheet3d::BulkDiffusionTerm diffusion(kappa);


  // Sign convention for BC is positive values increase the field in the domain.
  // + == stuff go in. - == stuff come out.
  mfem::ConstantCoefficient q_xmax(1.0);
  mfem::ConstantCoefficient T_xmin(0.0);

  gsheet3d::SteadyLinearScalarProblem problem(T);
  problem.SetRelTol(1e-16);
  problem.SetMaxIter(1000);

  problem.AddTerm(diffusion);

  auto planes = gsheet3d::find_cartesian_boundary_planes(mesh, 1.0e-10);

  problem.AddNaturalBC(gsheet3d::ScalarNaturalBC(mesh, planes.xmax.attrs, &q_xmax));
  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(mesh, planes.xmin.attrs, &T_xmin));

  REQUIRE_NOTHROW(problem.Solve());
  gsheet3d::dump_cartesian_nodal_xline_csv(T.X(), 6, 4, 3, 2, 1, "debug_xline.csv");

  mfem::FunctionCoefficient exact(exact_linear_x);
  const double l2_error = T.X().ComputeL2Error(exact);

  INFO("3D mixed Dirichlet/Neumann L2 error = " << l2_error);
  REQUIRE(l2_error < 1e-8);
}


TEST_CASE("SteadyLinearScalarProblem solves 3D linear conduction with Dirichlet and convective BCs",
          "[steady_linear_scalar][3d][convective]")
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
      6, 4, 3, mfem::Element::HEXAHEDRON, 1.0, 1.0, 1.0);

  REQUIRE(mesh.Dimension() == 3);
  REQUIRE(mesh.bdr_attributes.Size() >= 6);

  gsheet3d::ScalarField T("T", mesh, 1);

  mfem::ConstantCoefficient kappa(1.0);
  gsheet3d::BulkDiffusionTerm diffusion(kappa);

  mfem::ConstantCoefficient T_xmin(0.0);

  // Convective BC at x = 1:
  //   k grad(T)·n = h (T_inf - T)
  // With k = 1, h = 1, T_inf = 2, and T(0)=0,
  // the exact solution is T(x) = x.
  mfem::ConstantCoefficient h(1.0);
  mfem::ConstantCoefficient T_inf(2.0);

  gsheet3d::SteadyLinearScalarProblem problem(T);
  problem.SetRelTol(1e-16);
  problem.SetMaxIter(1000);

  problem.AddTerm(diffusion);

  auto planes = gsheet3d::find_cartesian_boundary_planes(mesh, 1.0e-10);

  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(mesh, planes.xmin.attrs, &T_xmin));
  problem.AddConvectiveBC(gsheet3d::ScalarConvectiveBC(mesh, planes.xmax.attrs, &h, &T_inf));

  REQUIRE_NOTHROW(problem.Solve());

  gsheet3d::dump_cartesian_nodal_xline_csv(T.X(), 6, 4, 3, 2, 1, "debug_xline_convective.csv");

  mfem::FunctionCoefficient exact(exact_linear_x);
  const double l2_error = T.X().ComputeL2Error(exact);

  INFO("3D mixed Dirichlet/convective L2 error = " << l2_error);
  REQUIRE(l2_error < 1e-8);
}