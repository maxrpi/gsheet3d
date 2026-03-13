// tests/unit/test_submesh_trace_map.cpp

#include "catch2/catch_test_macros.hpp"
#include "catch2/catch_approx.hpp"

#include "mfem.hpp"

#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/submesh_trace_map.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"

TEST_CASE("Boundary SubMesh preserves parent vertex coordinates",
          "[mesh][submesh][trace]")
{
  constexpr int nx = 4;
  constexpr int ny = 5;
  constexpr int nz = 3;
  constexpr double lx = 1.0;
  constexpr double ly = 2.0;
  constexpr double lz = 3.0;
  constexpr double tol = 1e-12;

  mfem::Mesh bulk_mesh =
      mfem::Mesh::MakeCartesian3D(nx, ny, nz,
                                  mfem::Element::HEXAHEDRON,
                                  lx, ly, lz);

  auto cart_bdr = gsheet3d::find_cartesian_boundary_planes(bulk_mesh);
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(bulk_mesh, cart_bdr.zmax.attrs);

  REQUIRE(sheet);
  REQUIRE(sheet->Mesh().Dimension() == 2);
  REQUIRE(sheet->Mesh().GetParent() == &bulk_mesh);

  const mfem::Array<int>& parent_vertex_map = sheet->Mesh().GetParentVertexIDMap();

  REQUIRE(parent_vertex_map.Size() == sheet->Mesh().GetNV());

  for (int sv = 0; sv < sheet->Mesh().GetNV(); ++sv)
  {
    const int pv = parent_vertex_map[sv];

    INFO("sheet vertex " << sv << " maps to parent vertex " << pv);

    REQUIRE(pv >= 0);
    REQUIRE(pv < bulk_mesh.GetNV());

    const double* xs = sheet->Mesh().GetVertex(sv);
    const double* xp = bulk_mesh.GetVertex(pv);

    for (int d = 0; d < 3; ++d)
    {
      INFO("component " << d << ": xs=" << xs[d] << ", xp=" << xp[d]);
      REQUIRE(xs[d] == Catch::Approx(xp[d]).margin(tol));
    }
  }
}
