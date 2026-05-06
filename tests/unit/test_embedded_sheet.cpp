#include "gsheet3d/mesh/embedded_sheet.hpp"

#include "mfem.hpp"

#include <catch2/catch_test_macros.hpp>

#include <memory>
#include <vector>

namespace
{

std::unique_ptr<mfem::Mesh> MakeSingleQuadSheetMesh()
{
  auto mesh = std::make_unique<mfem::Mesh>(
      2,  // topological dimension
      4,  // vertices
      1,  // elements
      0,  // boundary elements
      3); // space dimension

  const double v0[3] = {0.0, 0.0, 0.5};
  const double v1[3] = {1.0, 0.0, 0.5};
  const double v2[3] = {1.0, 1.0, 0.5};
  const double v3[3] = {0.0, 1.0, 0.5};

  mesh->AddVertex(v0);
  mesh->AddVertex(v1);
  mesh->AddVertex(v2);
  mesh->AddVertex(v3);

  mesh->AddQuad(0, 1, 2, 3, 1);

  mesh->FinalizeTopology();

  return mesh;
}

} // namespace

TEST_CASE("EmbeddedSheet stores parent mesh, sheet mesh, and adjacency",
          "[embedded_sheet]")
{
  auto parent_mesh = mfem::Mesh::MakeCartesian3D(
      1, 1, 1,
      mfem::Element::HEXAHEDRON,
      1.0, 1.0, 1.0);

  auto sheet_mesh = MakeSingleQuadSheetMesh();

  std::vector<gsheet3d::EmbeddedSheetAdjacency> adjacency(1);
  adjacency[0].parent_face = 0;
  adjacency[0].parent_elem_1 = 0;
  adjacency[0].parent_elem_2 = 1;
  adjacency[0].parent_attr_1 = 1;
  adjacency[0].parent_attr_2 = 2;

  gsheet3d::EmbeddedSheet sheet(parent_mesh,
                                std::move(sheet_mesh),
                                adjacency);

  REQUIRE(&sheet.ParentMesh() == &parent_mesh);
  REQUIRE(sheet.Mesh().Dimension() == 2);
  REQUIRE(sheet.Mesh().SpaceDimension() == 3);
  REQUIRE(sheet.NumSheetElements() == 1);

  REQUIRE(sheet.Adjacency().size() == 1);
  REQUIRE(sheet.Adjacency()[0].parent_face == 0);
  REQUIRE(sheet.Adjacency()[0].parent_elem_1 == 0);
  REQUIRE(sheet.Adjacency()[0].parent_elem_2 == 1);
  REQUIRE(sheet.Adjacency()[0].parent_attr_1 == 1);
  REQUIRE(sheet.Adjacency()[0].parent_attr_2 == 2);
}

TEST_CASE("EmbeddedSheet rejects null sheet mesh",
          "[embedded_sheet]")
{
  auto parent_mesh = mfem::Mesh::MakeCartesian3D(
      1, 1, 1,
      mfem::Element::HEXAHEDRON,
      1.0, 1.0, 1.0);

  std::vector<gsheet3d::EmbeddedSheetAdjacency> adjacency;

  REQUIRE_THROWS(gsheet3d::EmbeddedSheet(parent_mesh,
                                         nullptr,
                                         adjacency));
}

TEST_CASE("EmbeddedSheet rejects adjacency size mismatch",
          "[embedded_sheet]")
{
  auto parent_mesh = mfem::Mesh::MakeCartesian3D(
      1, 1, 1,
      mfem::Element::HEXAHEDRON,
      1.0, 1.0, 1.0);

  auto sheet_mesh = MakeSingleQuadSheetMesh();

  std::vector<gsheet3d::EmbeddedSheetAdjacency> adjacency;

  REQUIRE_THROWS(gsheet3d::EmbeddedSheet(parent_mesh,
                                         std::move(sheet_mesh),
                                         adjacency));
}

TEST_CASE("MakeEmbeddedSheetFromRegionPair validates region attributes",
          "[embedded_sheet]")
{
  auto parent_mesh = mfem::Mesh::MakeCartesian3D(
      1, 1, 1,
      mfem::Element::HEXAHEDRON,
      1.0, 1.0, 1.0);

  REQUIRE_THROWS(gsheet3d::MakeEmbeddedSheetFromRegionPair(parent_mesh, 0, 2));
  REQUIRE_THROWS(gsheet3d::MakeEmbeddedSheetFromRegionPair(parent_mesh, 1, 0));
  REQUIRE_THROWS(gsheet3d::MakeEmbeddedSheetFromRegionPair(parent_mesh, 1, 1));
}

TEST_CASE("MakeEmbeddedSheetFromRegionPair is not implemented yet",
          "[embedded_sheet]")
{
  auto parent_mesh = mfem::Mesh::MakeCartesian3D(
      1, 1, 1,
      mfem::Element::HEXAHEDRON,
      1.0, 1.0, 1.0);

  REQUIRE_THROWS(gsheet3d::MakeEmbeddedSheetFromRegionPair(parent_mesh, 1, 2));
}