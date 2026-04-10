#include <set>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <mfem.hpp>

#include "gsheet3d/mesh/from_pumi_files.hpp"

namespace
{

std::set<int> CollectElementAttributes(const mfem::Mesh& mesh)
{
  std::set<int> attrs;
  for (int i = 0; i < mesh.GetNE(); ++i)
  {
    attrs.insert(mesh.GetAttribute(i));
  }
  return attrs;
}

std::set<int> CollectBoundaryAttributes(const mfem::Mesh& mesh)
{
  std::set<int> attrs;
  for (int i = 0; i < mesh.GetNBE(); ++i)
  {
    attrs.insert(mesh.GetBdrAttribute(i));
  }
  return attrs;
}

} // namespace

TEST_CASE("PUMI split_cube imports with expected domain and exterior boundary attributes",
          "[pumi][mesh][import]")
{
  const std::string base =
      "/users/bloomm2/develop/gsheet3d/data/pumi_meshes/split_cube/";
  const std::string model_file = base + "split_cube.dmg";
  const std::string mesh_file  = base + "split_cube.smb";

  std::unique_ptr<mfem::Mesh> mesh(
      gsheet3d::from_pumi_files(model_file, mesh_file));

  REQUIRE(mesh != nullptr);

  SECTION("basic mesh sanity")
  {
    CHECK(mesh->Dimension() == 3);
    CHECK(mesh->SpaceDimension() == 3);
    CHECK(mesh->GetNE() > 0);
    CHECK(mesh->GetNBE() > 0);
    CHECK(mesh->GetNV() > 0);
  }

  SECTION("domain attributes match the two slab regions")
  {
    const std::set<int> expected_domain_attrs = {1, 2};
    CHECK(CollectElementAttributes(*mesh) == expected_domain_attrs);

    REQUIRE(mesh->attributes.Size() == 2);
    CHECK(mesh->attributes[0] == 1);
    CHECK(mesh->attributes[1] == 2);
  }

  SECTION("exterior boundary attributes match the tagged outer faces")
  {
    const std::set<int> expected_bdr_attrs = {2, 3, 4, 5, 6, 7, 8, 9, 10, 11};
    const std::set<int> actual_bdr_attrs = CollectBoundaryAttributes(*mesh);

    CHECK(actual_bdr_attrs == expected_bdr_attrs);

    REQUIRE(mesh->bdr_attributes.Size() == static_cast<int>(expected_bdr_attrs.size()));
    CHECK(std::find(mesh->bdr_attributes.begin(), mesh->bdr_attributes.end(), 1) ==
          mesh->bdr_attributes.end());
  }

  SECTION("internal interface face tag F1 does not appear as an MFEM boundary attribute")
  {
    const std::set<int> actual_bdr_attrs = CollectBoundaryAttributes(*mesh);
    CHECK(actual_bdr_attrs.count(1) == 0);
  }

  SECTION("both slabs retain distinct side-face tags rather than merging by geometry")
  {
    const std::set<int> actual_bdr_attrs = CollectBoundaryAttributes(*mesh);

    CHECK(actual_bdr_attrs.count(6) == 1);   // R1 -x
    CHECK(actual_bdr_attrs.count(10) == 1);  // R2 -x

    CHECK(actual_bdr_attrs.count(2) == 1);   // R1 +x
    CHECK(actual_bdr_attrs.count(8) == 1);   // R2 +x

    CHECK(actual_bdr_attrs.count(5) == 1);   // R1 -y
    CHECK(actual_bdr_attrs.count(11) == 1);  // R2 -y

    CHECK(actual_bdr_attrs.count(4) == 1);   // R1 +y
    CHECK(actual_bdr_attrs.count(7) == 1);   // R2 +y

    CHECK(actual_bdr_attrs.count(3) == 1);   // bottom of R1
    CHECK(actual_bdr_attrs.count(9) == 1);   // top of R2
  }
}