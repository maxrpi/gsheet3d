#include <catch2/catch_test_macros.hpp>

#include "mfem.hpp"

#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/submesh_trace_map.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"

TEST_CASE("Boundary SubMesh builds sheet-vdof to parent-vdof map",
          "[mesh][submesh][trace][vdof]")
{
  constexpr int nx = 4;
  constexpr int ny = 5;
  constexpr int nz = 3;
  constexpr int order = 2;

  mfem::Mesh bulk_mesh =
      mfem::Mesh::MakeCartesian3D(nx, ny, nz,
                                  mfem::Element::HEXAHEDRON,
                                  1.0, 1.0, 1.0);

  auto cart_bdr = gsheet3d::find_cartesian_boundary_planes(bulk_mesh);
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(bulk_mesh, cart_bdr.zmax.attrs);

  REQUIRE(sheet);

  mfem::H1_FECollection bulk_fec(order, bulk_mesh.Dimension());
  mfem::FiniteElementSpace bulk_fes(&bulk_mesh, &bulk_fec, 3, mfem::Ordering::byNODES);

  mfem::H1_FECollection sheet_fec(order, sheet->Mesh().Dimension());
  mfem::FiniteElementSpace sheet_fes(&sheet->Mesh(), &sheet_fec, 3, mfem::Ordering::byNODES);

  gsheet3d::SubMeshTraceMap trace_map(*sheet);

  mfem::Array<int> sheet_to_parent;
  trace_map.BuildSheetVdofToParentVdofMap(sheet_fes, bulk_fes, sheet_to_parent);

  REQUIRE(sheet_to_parent.Size() == sheet_fes.GetVSize());

  for (int i = 0; i < sheet_to_parent.Size(); ++i)
  {
    double s = 1.0;
    const int j = mfem::FiniteElementSpace::DecodeDof(sheet_to_parent[i], s);

    INFO("sheet vdof " << i << " -> parent vdof " << j << " sign " << s);

    REQUIRE(j >= 0);
    REQUIRE(j < bulk_fes.GetVSize());
    REQUIRE((s == 1.0 || s == -1.0));
  }
}