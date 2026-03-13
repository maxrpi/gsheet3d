#include "catch2/catch_test_macros.hpp"
#include "catch2/catch_approx.hpp"

#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"

#include "mfem.hpp"

TEST_CASE("EmbeddedSheet extracts top boundary as 2D submesh", "[mesh][embedded_sheet]")
{
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
      2, 3, 4, mfem::Element::HEXAHEDRON, 1.0, 2.0, 3.0);

  auto boundaries = gsheet3d::find_cartesian_boundary_planes(mesh);
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(mesh, boundaries.zmax.attrs);

  REQUIRE(sheet);
  CHECK(&sheet->ParentMesh() == &mesh);
  CHECK(sheet->ParentMesh().Dimension() == 3);
  CHECK(sheet->Mesh().Dimension() == 2);
  CHECK(sheet->Mesh().GetNE() > 0);

  REQUIRE(sheet->ParentBoundaryAttributes().Size() == boundaries.zmax.attrs.Size());
  for (int i = 0; i < boundaries.zmax.attrs.Size(); ++i)
  {
    CHECK(sheet->ParentBoundaryAttributes()[i] == boundaries.zmax.attrs[i]);
  }

  const double z_expected = 3.0;
  const double tol = 1e-12;

  for (int i = 0; i < sheet->Mesh().GetNV(); ++i)
  {
    const double *v = sheet->Mesh().GetVertex(i);
    CHECK(v[2] == Catch::Approx(z_expected).margin(tol));
  }
}