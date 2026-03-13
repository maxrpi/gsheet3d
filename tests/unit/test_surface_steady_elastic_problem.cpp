// tests/unit/test_surface_steady_linear_vector_problem.cpp

#include "catch2/catch_test_macros.hpp"

#include "mfem.hpp"

#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/problems/steady_linear_vector_problem.hpp"
#include "gsheet3d/problems/steady_linear_scalar_problem.hpp"
#include "gsheet3d/terms/surface_diffusion_term.hpp"
#include "gsheet3d/terms/membrane_elasticity_term.hpp"
#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/utilities/io_utils.hpp"

namespace
{

void affine_membrane_displacement_3D(const mfem::Vector& x, mfem::Vector &u)
{
  u.SetSize(3);
  u[0] = 0.10 * x[0] + 0.20 * x[1];
  u[1] = -0.05 * x[0] + 0.15 * x[1];
  u[2] = 0.0;
}

} // namespace

TEST_CASE("Steady linear vector problem solves membrane elasticity in planar constrained embedded surface submesh",
          "[surface][membrane][steady][membrane]")
{
  constexpr int nx = 15;
  constexpr int ny = 15;
  constexpr int nz = 3;
  constexpr double lx = 1.0;
  constexpr double ly = 2.0;
  constexpr double lz = 1.0;

  constexpr int order = 1;

  // units are force / length.
  constexpr double E2D = 10.0;
  constexpr double nu  = 0.25;


  mfem::Mesh bulk_mesh =
      mfem::Mesh::MakeCartesian3D(nx, ny, nz,
                                  mfem::Element::HEXAHEDRON,
                                  lx, ly, lz);

  auto cart_bdr = gsheet3d::find_cartesian_boundary_planes(bulk_mesh);
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(bulk_mesh, cart_bdr.zmax.attrs);

  REQUIRE(sheet);
  REQUIRE(sheet->Mesh().Dimension() == 2);

  gsheet3d::VectorField u_sheet("u_sheet", sheet->Mesh(), order, 3);

  mfem::ConstantCoefficient lambda(E2D * nu / (1.0 - nu * nu));
  mfem::ConstantCoefficient mu(E2D / (2.0 * (1.0 + nu)));

  gsheet3d::MembraneElasticityTerm membrane(lambda, mu);

  mfem::VectorFunctionCoefficient u_desired(3, affine_membrane_displacement_3D);

  gsheet3d::SteadyLinearVectorProblem mechanical_problem(u_sheet);
  mechanical_problem.SetRelTol(1e-16);
  mechanical_problem.SetMaxIter(1000);
  mechanical_problem.AddTerm(membrane);

  auto edges = gsheet3d::find_cartesian_boundary_planes(sheet->Mesh(), 1.0e-10);
  mechanical_problem.AddEssentialBC(gsheet3d::VectorEssentialBC(sheet->Mesh(), edges.xmin.attrs, &u_desired));
  mechanical_problem.AddEssentialBC(gsheet3d::VectorEssentialBC(sheet->Mesh(), edges.xmax.attrs, &u_desired));
  mechanical_problem.AddEssentialBC(gsheet3d::VectorEssentialBC(sheet->Mesh(), edges.ymin.attrs, &u_desired));
  mechanical_problem.AddEssentialBC(gsheet3d::VectorEssentialBC(sheet->Mesh(), edges.ymax.attrs, &u_desired));

  mechanical_problem.Solve();
  const double l2_error_u = u_sheet.X().ComputeL2Error(u_desired);

  mfem::GridFunction u_exact_gf(&u_sheet.FESpace());
  u_exact_gf.ProjectCoefficient(u_desired);

  mfem::GridFunction u_error(&u_sheet.FESpace());
  u_error = u_sheet.X();
  u_error -= u_exact_gf;

  INFO("2D embedded sheet membrane patch-test L2 error = " << l2_error_u);
  REQUIRE(l2_error_u < 1e-8);
}