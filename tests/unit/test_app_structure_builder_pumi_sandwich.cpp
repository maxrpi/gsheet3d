#include "gsheet3d/app/builders/structure_builder.hpp"
#include "gsheet3d/app/io/yaml_reader.hpp"
#include "gsheet3d/app/model/simulation_context.hpp"

#include "mfem.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cstddef>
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

bool IsPair(int a, int b, int x, int y)
{
  return (a == x && b == y) || (a == y && b == x);
}

} // namespace

TEST_CASE("StructureBuilder loads PUMI sandwich mesh and extracts graphene sheet",
          "[app][structure_builder][pumi][embedded_sheet][sandwich]")
{
  const auto cfg =
      gsheet3d::app::YAMLReader::ReadFile("data/sandwich.yaml");

  gsheet3d::app::SimulationContext ctx(cfg);

  gsheet3d::app::StructureBuilder::Build(ctx);

  REQUIRE(ctx.tagged_bulk_mesh != nullptr);
  REQUIRE(ctx.tagged_bulk_mesh->Mesh().Dimension() == 3);
  REQUIRE(ctx.tagged_bulk_mesh->Mesh().SpaceDimension() == 3);
  REQUIRE(ctx.tagged_bulk_mesh->Mesh().GetNE() > 0);

  auto& sheet = ctx.RequireEmbeddedSheet("graphene_sheet");

  REQUIRE(&sheet.ParentMesh() == &ctx.tagged_bulk_mesh->Mesh());
  REQUIRE(sheet.Mesh().Dimension() == 2);
  REQUIRE(sheet.Mesh().SpaceDimension() == 3);
  REQUIRE(sheet.NumSheetElements() > 0);

  REQUIRE(sheet.Adjacency().size() ==
          static_cast<std::size_t>(sheet.NumSheetElements()));

  for (const auto& adj : sheet.Adjacency())
  {
    REQUIRE(adj.face_attr == 7);
    REQUIRE(IsPair(adj.parent_attr_1, adj.parent_attr_2, 1, 2));
  }

  const double area = ComputeArea(sheet.Mesh());
  REQUIRE(area == Catch::Approx(16.0).margin(1.0e-10));
}

TEST_CASE("StructureBuilder extracted graphene sheet lies on z equals 3",
          "[app][structure_builder][pumi][embedded_sheet][sandwich]")
{
  const auto cfg =
      gsheet3d::app::YAMLReader::ReadFile("data/sandwich.yaml");

  gsheet3d::app::SimulationContext ctx(cfg);

  gsheet3d::app::StructureBuilder::Build(ctx);

  const auto& sheet = ctx.RequireEmbeddedSheet("graphene_sheet");

  for (int v = 0; v < sheet.Mesh().GetNV(); ++v)
  {
    const double* x = sheet.Mesh().GetVertex(v);

    REQUIRE(x != nullptr);

    REQUIRE(x[0] >= -2.0 - 1.0e-12);
    REQUIRE(x[0] <=  2.0 + 1.0e-12);

    REQUIRE(x[1] >= -2.0 - 1.0e-12);
    REQUIRE(x[1] <=  2.0 + 1.0e-12);

    REQUIRE(x[2] == Catch::Approx(3.0).margin(1.0e-12));
  }
}