#include <memory>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "mfem.hpp"

#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/core/mfem_array_utils.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/mesh/from_pumi_files.hpp"
#include "gsheet3d/problems/steady_linear_scalar_problem.hpp"
#include "gsheet3d/terms/bulk_diffusion_term.hpp"

namespace
{

double exact_z_component(const mfem::Vector& x)
{
  return x[2];
}

} // namespace

TEST_CASE("SteadyLinearScalarProblem solves linear conduction on imported PUMI split_cube mesh",
          "[steady_thermal][pumi][3d][dirichlet]")
{
  const std::string base =
      "/users/bloomm2/develop/gsheet3d/data/pumi_meshes/split_cube/";
  const std::string model_file = base + "split_cube.dmg";
  const std::string mesh_file  = base + "split_cube.smb";

  std::unique_ptr<mfem::Mesh> mesh_ptr(
      gsheet3d::from_pumi_files(model_file, mesh_file));
  REQUIRE(mesh_ptr != nullptr);

  mfem::Mesh& mesh = *mesh_ptr;

  REQUIRE(mesh.Dimension() == 3);
  REQUIRE(mesh.bdr_attributes.Size() >= 2);

  gsheet3d::ScalarField T("T", mesh, 1);

  mfem::ConstantCoefficient kappa(1.0);
  gsheet3d::BulkDiffusionTerm diffusion(kappa);

  mfem::ConstantCoefficient T_bottom(0.0); // F3, z = 0
  mfem::ConstantCoefficient T_top(1.0);    // F9, z = 1

  gsheet3d::SteadyLinearScalarProblem problem(T);
  problem.SetRelTol(1e-16);
  problem.SetMaxIter(1000);

  problem.AddTerm(diffusion);
  problem.AddEssentialBC(
      gsheet3d::ScalarEssentialBC(mesh, gsheet3d::make_mfem_array({3}), &T_bottom));
  problem.AddEssentialBC(
      gsheet3d::ScalarEssentialBC(mesh, gsheet3d::make_mfem_array({9}), &T_top));

  REQUIRE_NOTHROW(problem.Solve());

  mfem::FunctionCoefficient exact(exact_z_component);
  const double l2_error = T.X().ComputeL2Error(exact);

  INFO("PUMI split_cube L2 error = " << l2_error);
  REQUIRE(l2_error < 1e-8);
}