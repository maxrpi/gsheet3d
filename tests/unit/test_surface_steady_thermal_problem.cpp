// tests/integration/test_surface_steady_thermal_problem.cpp

#include "catch2/catch_test_macros.hpp"

#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/problems/steady_linear_scalar_problem.hpp"
#include "gsheet3d/terms/surface_diffusion_term.hpp"
#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/bc/bc.hpp"

#include "mfem.hpp"

namespace
{

double affine_field(const mfem::Vector& x)
{
  return x[0] + 2.0 * x[1];
}

} // namespace

TEST_CASE("Steady linear scalar problem solves on embedded surface submesh",
          "[surface][thermal][steady]")
{
  constexpr int nx = 15;
  constexpr int ny = 15;
  constexpr int nz = 3;
  constexpr double lx = 1.0;
  constexpr double ly = 2.0;
  constexpr double lz = 3.0;

  constexpr int order = 1;
  constexpr double kappa_val = 1.0;

  mfem::Mesh bulk_mesh =
      mfem::Mesh::MakeCartesian3D(nx, ny, nz,
                                  mfem::Element::HEXAHEDRON,
                                  lx, ly, lz);

  auto cart_bdr = gsheet3d::find_cartesian_boundary_planes(bulk_mesh);
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(bulk_mesh, cart_bdr.zmax.attrs);

  REQUIRE(sheet);
  REQUIRE(sheet->Mesh().Dimension() == 2);

  gsheet3d::ScalarField T_sheet("T_sheet", sheet->Mesh(), order);

  mfem::ConstantCoefficient kappa(kappa_val);
  gsheet3d::SurfaceDiffusionTerm diffusion(kappa);

  mfem::FunctionCoefficient T_desired(affine_field);

  gsheet3d::SteadyLinearScalarProblem problem(T_sheet);
  problem.SetRelTol(1e-16);
  problem.SetMaxIter(1000);
  problem.AddTerm(diffusion);

  auto edges = gsheet3d::find_cartesian_boundary_planes(sheet->Mesh(), 1.0e-10);
  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(sheet->Mesh(), edges.xmin.attrs, &T_desired));
  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(sheet->Mesh(), edges.xmax.attrs, &T_desired));
  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(sheet->Mesh(), edges.ymin.attrs, &T_desired));
  problem.AddEssentialBC(gsheet3d::ScalarEssentialBC(sheet->Mesh(), edges.ymax.attrs, &T_desired));

  problem.Solve();

  //mfem::FunctionCoefficient exact_coeff(affine_field);
  const double l2_error = T_sheet.X().ComputeL2Error(T_desired);

  INFO("2D embedded sheet thermal patch-test L2 error = " << l2_error);
  REQUIRE(l2_error < 1e-8);
}