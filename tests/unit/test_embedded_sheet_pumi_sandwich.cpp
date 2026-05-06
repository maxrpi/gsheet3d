#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/from_pumi_files.hpp"

#include "mfem.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <memory>
#include <string>

namespace
{

std::unique_ptr<mfem::Mesh> LoadSandwichMesh()
{
  const std::string model_file = "data/sandwich.dmg";
  const std::string mesh_file = "data/sandwich.smb";

  // Adjust this line only if your PUMI loader returns std::unique_ptr<mfem::Mesh>
  // rather than raw mfem::Mesh*.
  auto ptr = std::unique_ptr<mfem::Mesh>(
      gsheet3d::from_pumi_files(model_file, mesh_file));
  if(ptr != nullptr){
    std::cerr << "Managed to Load pumi\n";
    std::cout << "Managed to Load pumi\n";
  }
  return ptr;
}

double ComputeMeshArea(mfem::Mesh& mesh)
{
  MFEM_VERIFY(mesh.Dimension() == 2,
              "ComputeMeshArea expects a 2D mesh.");

  double area = 0.0;

  for (int e = 0; e < mesh.GetNE(); ++e)
  {
    mfem::ElementTransformation* trans = mesh.GetElementTransformation(e);
    REQUIRE(trans != nullptr);

    const mfem::IntegrationRule* ir =
        &mfem::IntRules.Get(mesh.GetElementGeometry(e), 2 * trans->OrderW());

    for (int q = 0; q < ir->GetNPoints(); ++q)
    {
      const mfem::IntegrationPoint& ip = ir->IntPoint(q);
      trans->SetIntPoint(&ip);
      area += ip.weight * trans->Weight();
    }
  }

  return area;
}

bool IsAttrPair(int a, int b, int attr1, int attr2)
{
  return (a == attr1 && b == attr2) ||
         (a == attr2 && b == attr1);
}

} // namespace

TEST_CASE("PUMI sandwich mesh loads for embedded sheet test",
          "[embedded_sheet][pumi][sandwich]")
{
  auto mesh = LoadSandwichMesh();

  REQUIRE(mesh != nullptr);
  REQUIRE(mesh->Dimension() == 3);
  REQUIRE(mesh->SpaceDimension() == 3);
  REQUIRE(mesh->GetNE() > 0);
  REQUIRE(mesh->GetNumFaces() > 0);
}

TEST_CASE("EmbeddedSheet extracts graphene interface between SiO2 and BN",
          "[embedded_sheet][pumi][sandwich]")
{
  auto parent_mesh = LoadSandwichMesh();

  auto sheet = gsheet3d::MakeEmbeddedSheetFromRegionPair(*parent_mesh, 1, 2);

  REQUIRE(sheet != nullptr);
  REQUIRE(&sheet->ParentMesh() == parent_mesh.get());

  REQUIRE(sheet->Mesh().Dimension() == 2);
  REQUIRE(sheet->Mesh().SpaceDimension() == 3);
  REQUIRE(sheet->Mesh().GetNE() > 0);

  REQUIRE(sheet->Adjacency().size() ==
          static_cast<std::size_t>(sheet->Mesh().GetNE()));

  for (const auto& adj : sheet->Adjacency())
  {
    REQUIRE(adj.parent_face >= 0);
    REQUIRE(adj.parent_elem_1 >= 0);
    REQUIRE(adj.parent_elem_2 >= 0);

    REQUIRE(IsAttrPair(adj.parent_attr_1, adj.parent_attr_2, 1, 2));

    int elem1 = -1;
    int elem2 = -1;
    parent_mesh->GetFaceElements(adj.parent_face, &elem1, &elem2);

    REQUIRE(elem1 == adj.parent_elem_1);
    REQUIRE(elem2 == adj.parent_elem_2);

    REQUIRE(parent_mesh->GetAttribute(elem1) == adj.parent_attr_1);
    REQUIRE(parent_mesh->GetAttribute(elem2) == adj.parent_attr_2);
  }
}

TEST_CASE("EmbeddedSheet sandwich interface has expected area",
          "[embedded_sheet][pumi][sandwich]")
{
  auto parent_mesh = LoadSandwichMesh();

  auto sheet = gsheet3d::MakeEmbeddedSheetFromRegionPair(*parent_mesh, 1, 2);

  const double area = ComputeMeshArea(sheet->Mesh());

  // Graphene interface footprint is 4 x 4.
  REQUIRE(area == Catch::Approx(16.0).margin(1.0e-10));
}

TEST_CASE("EmbeddedSheet sandwich interface vertices lie on z equals 3 plane",
          "[embedded_sheet][pumi][sandwich]")
{
  auto parent_mesh = LoadSandwichMesh();

  auto sheet = gsheet3d::MakeEmbeddedSheetFromRegionPair(*parent_mesh, 1, 2);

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