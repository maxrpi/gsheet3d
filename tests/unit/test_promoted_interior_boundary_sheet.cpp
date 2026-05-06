#include "gsheet3d/mesh/boundary_sheet.hpp"
#include "gsheet3d/mesh/from_pumi_files.hpp"
#include "gsheet3d/mesh/interior_face_boundary.hpp"
#include "gsheet3d/mesh/tagged_mesh.hpp"
#include "gsheet3d/terms/bulk_sheet_penalty_term.hpp"

#include "mfem.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <memory>
#include <string>

namespace
{

double ComputeArea(mfem::Mesh& mesh)
{
  REQUIRE(mesh.Dimension() == 2);

  double area = 0.0;

  for (int e = 0; e < mesh.GetNE(); ++e)
  {
    mfem::ElementTransformation* trans = mesh.GetElementTransformation(e);
    REQUIRE(trans != nullptr);

    const mfem::IntegrationRule& ir =
        mfem::IntRules.Get(mesh.GetElementGeometry(e), 2 * trans->OrderW());

    for (int q = 0; q < ir.GetNPoints(); ++q)
    {
      const mfem::IntegrationPoint& ip = ir.IntPoint(q);
      trans->SetIntPoint(&ip);
      area += ip.weight * trans->Weight();
    }
  }

  return area;
}

} // namespace

TEST_CASE("Promoted interior face attribute creates boundary submesh sheet",
          "[mesh][pumi][interior_boundary][boundary_sheet][sandwich]")
{
  auto tagged_mesh =
      gsheet3d::tagged_mesh_from_pumi_files("data/sandwich.dmg",
                                            "data/sandwich.smb");

  REQUIRE(tagged_mesh != nullptr);

  mfem::Array<int> attrs;
  attrs.Append(7);

  const int promoted =
      gsheet3d::PromoteInteriorFacesToBoundaryElements(
          tagged_mesh->Mesh(),
          tagged_mesh->FaceAttributes(),
          attrs);

  REQUIRE(promoted > 0);

  auto sheet = gsheet3d::MakeBoundarySheet(tagged_mesh->Mesh(), attrs);

  REQUIRE(sheet != nullptr);
  REQUIRE(&sheet->ParentMesh() == &tagged_mesh->Mesh());
  REQUIRE(sheet->Mesh().Dimension() == 2);
  REQUIRE(sheet->Mesh().SpaceDimension() == 3);
  REQUIRE(sheet->Mesh().GetNE() > 0);

  const double area = ComputeArea(sheet->Mesh());
  REQUIRE(area == Catch::Approx(16.0).margin(1.0e-10));
}

TEST_CASE("Promoted interior boundary sheet lies on graphene plane",
          "[mesh][pumi][interior_boundary][boundary_sheet][sandwich]")
{
  auto tagged_mesh =
      gsheet3d::tagged_mesh_from_pumi_files("data/sandwich.dmg",
                                            "data/sandwich.smb");

  mfem::Array<int> attrs;
  attrs.Append(7);

  gsheet3d::PromoteInteriorFacesToBoundaryElements(
      tagged_mesh->Mesh(),
      tagged_mesh->FaceAttributes(),
      attrs);

  auto sheet = gsheet3d::MakeBoundarySheet(tagged_mesh->Mesh(), attrs);

  for (int v = 0; v < sheet->Mesh().GetNV(); ++v)
  {
    const double* x = sheet->Mesh().GetVertex(v);
    REQUIRE(x != nullptr);

    REQUIRE(x[0] >= -2.0 - 1.0e-12);
    REQUIRE(x[0] <=  2.0 + 1.0e-12);

    REQUIRE(x[1] >= -2.0 - 1.0e-12);
    REQUIRE(x[1] <=  2.0 + 1.0e-12);

    REQUIRE(x[2] == Catch::Approx(3.0).margin(1.0e-12));
  }
}

TEST_CASE("BulkSheetPenaltyTerm accepts promoted interior boundary sheet",
          "[mesh][pumi][interior_boundary][boundary_sheet][penalty][sandwich]")
{
  auto tagged_mesh =
      gsheet3d::tagged_mesh_from_pumi_files("data/sandwich.dmg",
                                            "data/sandwich.smb");

  mfem::Array<int> attrs;
  attrs.Append(7);

  gsheet3d::PromoteInteriorFacesToBoundaryElements(
      tagged_mesh->Mesh(),
      tagged_mesh->FaceAttributes(),
      attrs);

  auto sheet = gsheet3d::MakeBoundarySheet(tagged_mesh->Mesh(), attrs);

  REQUIRE_NOTHROW(
      gsheet3d::BulkSheetPenaltyTerm(*sheet, 1.0e8));
}