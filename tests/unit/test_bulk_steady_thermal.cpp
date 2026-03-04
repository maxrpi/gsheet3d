#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <mfem.hpp>

#include "gsheet3d/physics/thermal/bulk_steady_thermal.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"


using namespace gsheet3d;

TEST_CASE("Bulk steady thermal diffusion matches linear analytic solution (order=1)")
{
  const int nx = 6, ny = 5, nz = 7;
  const double Lx = 1.0, Ly = 2.0, Lz = 3.0;

  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
      nx, ny, nz, mfem::Element::HEXAHEDRON, Lx, Ly, Lz);

  thermal::BulkSteadyThermalConfig cfg;
  cfg.order = 1;   // critical for vertex-DOF check
  cfg.k = 10.0;
  cfg.T0 = 300.0;
  cfg.T1 = 350.0;

  auto zattrs = gsheet3d::find_zmin_zmax_boundary_attributes(mesh, 1e-12);
  auto res = thermal::solve_bulk_steady_thermal(mesh, cfg, zattrs.zmin, zattrs.zmax);

  mfem::GridFunction& T = res.T;
  mfem::FiniteElementSpace* fes = res.fes;

  // For H1 order=1, each vertex has exactly one scalar DOF.
  mfem::Array<int> vdofs;
  for (int vi = 0; vi < mesh.GetNV(); ++vi)
  {
    const double* v = mesh.GetVertex(vi);
    const double z = v[2];
    const double Ta = cfg.T0 + (cfg.T1 - cfg.T0) * (z / Lz);

    fes->GetVertexDofs(vi, vdofs);
    REQUIRE(vdofs.Size() == 1);

    // vdofs may be signed for vector spaces / orientation; abs() is safe here.
    const int dof = std::abs(vdofs[0]);

    REQUIRE(T(dof) == Catch::Approx(Ta).margin(1e-10));
  }
}