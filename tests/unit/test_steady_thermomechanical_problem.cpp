#include <catch2/catch_test_macros.hpp>

#include "mfem.hpp"

#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/core/mfem_array_utils.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/problems/steady_linear_vector_problem.hpp"
#include "gsheet3d/terms/bulk_elasticity_term.hpp"
#include "gsheet3d/terms/bulk_thermal_strain_term.hpp"
#include "gsheet3d/utilities/io_utils.hpp"

namespace
{
void exact_u_affine(const mfem::Vector& x, mfem::Vector& u)
{
  u.SetSize(3);
  u(0) =  0.01 * x(0);
  u(1) = -0.02 * x(1);
  u(2) =  0.03 * x(2);
}

void exact_u_thermal_uniform(const mfem::Vector& x, mfem::Vector& u)
{
  const double alpha = 2.0e-5;
  const double deltaT = 50.0;

  u.SetSize(3);
  u(0) = alpha * deltaT * x(0);
  u(1) = alpha * deltaT * x(1);
  u(2) = alpha * deltaT * x(2);
}
} // namespace

TEST_CASE("SteadyLinearVectorProblem solves 3D linear elasticity patch test",
          "[steady_linear_vector][3d][elasticity]")
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
      4, 3, 2, mfem::Element::HEXAHEDRON, 1.0, 1.0, 1.0);

  REQUIRE(mesh.Dimension() == 3);
  REQUIRE(mesh.bdr_attributes.Size() >= 6);

  gsheet3d::VectorField u("u", mesh, 1, 3);

  const double E = 100.0;
  const double nu = 0.25;

  mfem::ConstantCoefficient lambda(E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)));
  mfem::ConstantCoefficient mu(E / (2.0 * (1.0 + nu)));

  gsheet3d::BulkElasticityTerm elasticity(lambda, mu);

  mfem::VectorFunctionCoefficient u_exact_coeff(3, exact_u_affine);

  gsheet3d::SteadyLinearVectorProblem problem(u);
  problem.SetRelTol(1e-16);
  problem.SetMaxIter(1000);

  problem.AddTerm(elasticity);

  auto planes = gsheet3d::find_cartesian_boundary_planes(mesh, 1.0e-10);

  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.xmin.attrs, &u_exact_coeff));
  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.xmax.attrs, &u_exact_coeff));
  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.ymin.attrs, &u_exact_coeff));
  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.ymax.attrs, &u_exact_coeff));
  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.zmin.attrs, &u_exact_coeff));
  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.zmax.attrs, &u_exact_coeff));

  REQUIRE_NOTHROW(problem.Solve());

  const double l2_error = u.X().ComputeL2Error(u_exact_coeff);
  INFO("3D elasticity patch-test L2 error = " << l2_error);
  REQUIRE(l2_error < 1e-10);
}

TEST_CASE("SteadyLinearVectorProblem solves 3D thermoelastic uniform expansion test",
          "[steady_linear_vector][3d][thermoelastic]")
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
      4, 3, 2, mfem::Element::HEXAHEDRON, 1.0, 1.0, 1.0);

  REQUIRE(mesh.Dimension() == 3);
  REQUIRE(mesh.bdr_attributes.Size() >= 6);

  gsheet3d::VectorField u("u", mesh, 1, 3);
  gsheet3d::ScalarField T("T", mesh, 1);

  const double E = 100.0;
  const double nu = 0.25;
  const double alpha_val = 2.0e-5;
  const double T_ref = 300.0;
  const double T_uniform = 350.0;

  mfem::ConstantCoefficient lambda(E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)));
  mfem::ConstantCoefficient mu(E / (2.0 * (1.0 + nu)));
  mfem::ConstantCoefficient alpha(alpha_val);
  mfem::ConstantCoefficient Tconst(T_uniform);

  T.X().ProjectCoefficient(Tconst);

  gsheet3d::BulkElasticityTerm elasticity(lambda, mu);
  gsheet3d::BulkThermalStrainTerm thermal_strain(lambda, mu, alpha, T, T_ref);

  mfem::VectorFunctionCoefficient u_exact_coeff(3, exact_u_thermal_uniform);

  gsheet3d::SteadyLinearVectorProblem problem(u);
  problem.SetRelTol(1e-16);
  problem.SetMaxIter(1000);

  problem.AddTerm(elasticity);
  problem.AddTerm(thermal_strain);

  auto planes = gsheet3d::find_cartesian_boundary_planes(mesh, 1.0e-10);

  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.xmin.attrs, &u_exact_coeff));
  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.xmax.attrs, &u_exact_coeff));
  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.ymin.attrs, &u_exact_coeff));
  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.ymax.attrs, &u_exact_coeff));
  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.zmin.attrs, &u_exact_coeff));
  problem.AddEssentialBC(gsheet3d::VectorEssentialBC(mesh, planes.zmax.attrs, &u_exact_coeff));

  REQUIRE_NOTHROW(problem.Solve());

  const double l2_error = u.X().ComputeL2Error(u_exact_coeff);
  INFO("3D thermoelastic uniform-expansion L2 error = " << l2_error);
  REQUIRE(l2_error < 1e-10);
}