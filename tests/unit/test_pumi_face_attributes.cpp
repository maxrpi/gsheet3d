#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/from_pumi_files.hpp"
#include "gsheet3d/mesh/mesh_face_attributes.hpp"

#include "mfem.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace
{

struct LoadedSandwich
{
  std::unique_ptr<mfem::Mesh> mesh;
  std::vector<int> raw_face_attributes;
};

LoadedSandwich LoadSandwich()
{
  LoadedSandwich loaded;

  const std::string model_file = "data/sandwich.dmg";
  const std::string mesh_file = "data/sandwich.smb";

  loaded.mesh.reset(gsheet3d::from_pumi_files(model_file,
                                              mesh_file,
                                              &loaded.raw_face_attributes));

  std::cerr << "managed to load sandwich\n";
  return loaded;
}

gsheet3d::MeshFaceAttributes
MakeFaceAttributes(const mfem::Mesh& mesh,
                   const std::vector<int>& raw_face_attributes)
{
  REQUIRE(raw_face_attributes.size() ==
          static_cast<std::size_t>(mesh.GetNumFaces()));

  gsheet3d::MeshFaceAttributes face_attributes(mesh);

  for (int f = 0; f < mesh.GetNumFaces(); ++f)
  {
    face_attributes.SetAttribute(
        f, raw_face_attributes[static_cast<std::size_t>(f)]);
  }

  return face_attributes;
}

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

TEST_CASE("from_pumi_files can populate raw MFEM face attributes",
          "[pumi][face_attributes][sandwich]")
{
  auto loaded = LoadSandwich();

  REQUIRE(loaded.mesh != nullptr);
  REQUIRE(loaded.mesh->Dimension() == 3);
  REQUIRE(loaded.mesh->SpaceDimension() == 3);

  REQUIRE(loaded.raw_face_attributes.size() ==
          static_cast<std::size_t>(loaded.mesh->GetNumFaces()));

  int num_tag_7_faces = 0;
  int num_nonzero_faces = 0;

  for (int attr : loaded.raw_face_attributes)
  {
    if (attr != 0)
    {
      ++num_nonzero_faces;
    }

    if (attr == 7)
    {
      ++num_tag_7_faces;
    }
  }

  REQUIRE(num_nonzero_faces > 0);
  REQUIRE(num_tag_7_faces > 0);
}

TEST_CASE("PUMI face attribute 7 extracts graphene embedded sheet",
          "[pumi][face_attributes][embedded_sheet][sandwich]")
{
  auto loaded = LoadSandwich();

  auto face_attributes =
      MakeFaceAttributes(*loaded.mesh, loaded.raw_face_attributes);

  mfem::Array<int> selected_attributes;
  selected_attributes.Append(7);

  auto sheet =
      gsheet3d::MakeEmbeddedSheetFromFaceAttributes(*loaded.mesh,
                                                    face_attributes,
                                                    selected_attributes);
  

  REQUIRE(sheet != nullptr);
  REQUIRE(&sheet->ParentMesh() == loaded.mesh.get());

  REQUIRE(sheet->Mesh().Dimension() == 2);
  REQUIRE(sheet->Mesh().SpaceDimension() == 3);
  REQUIRE(sheet->Mesh().GetNE() > 0);

  REQUIRE(sheet->Adjacency().size() ==
          static_cast<std::size_t>(sheet->Mesh().GetNE()));

  for (const auto& adj : sheet->Adjacency())
  {
    REQUIRE(adj.face_attr == 7);

    REQUIRE(adj.parent_face >= 0);
    REQUIRE(adj.parent_elem_1 >= 0);
    REQUIRE(adj.parent_elem_2 >= 0);

    REQUIRE(IsPair(adj.parent_attr_1, adj.parent_attr_2, 1, 2));

    int elem_1 = -1;
    int elem_2 = -1;
    loaded.mesh->GetFaceElements(adj.parent_face, &elem_1, &elem_2);

    REQUIRE(elem_1 == adj.parent_elem_1);
    REQUIRE(elem_2 == adj.parent_elem_2);
    REQUIRE(loaded.mesh->GetAttribute(elem_1) == adj.parent_attr_1);
    REQUIRE(loaded.mesh->GetAttribute(elem_2) == adj.parent_attr_2);
  }
}

TEST_CASE("PUMI face attribute 7 graphene sheet has expected area",
          "[pumi][face_attributes][embedded_sheet][sandwich]")
{
  auto loaded = LoadSandwich();

  auto face_attributes =
      MakeFaceAttributes(*loaded.mesh, loaded.raw_face_attributes);

  mfem::Array<int> selected_attributes;
  selected_attributes.Append(7);

  auto sheet =
      gsheet3d::MakeEmbeddedSheetFromFaceAttributes(*loaded.mesh,
                                                    face_attributes,
                                                    selected_attributes);

  const double area = ComputeArea(sheet->Mesh());

  REQUIRE(area == Catch::Approx(16.0).margin(1.0e-10));
}

TEST_CASE("PUMI face attribute 7 graphene sheet lies on z equals 3",
          "[pumi][face_attributes][embedded_sheet][sandwich]")
{
  auto loaded = LoadSandwich();

  auto face_attributes =
      MakeFaceAttributes(*loaded.mesh, loaded.raw_face_attributes);

  mfem::Array<int> selected_attributes;
  selected_attributes.Append(7);

  for (int f = 0; f < loaded.mesh->GetNumFaces(); ++f)
  {
    if (loaded.raw_face_attributes[static_cast<std::size_t>(f)] != 7)
    {
      continue;
    }

    int e1 = -1;
    int e2 = -1;
    loaded.mesh->GetFaceElements(f, &e1, &e2);

    mfem::Array<int> verts;
    loaded.mesh->GetFaceVertices(f, verts);

    double zavg = 0.0;
    for (int i = 0; i < verts.Size(); ++i)
    {
      const double* x = loaded.mesh->GetVertex(verts[i]);
      zavg += x[2];
    }
    zavg /= verts.Size();

    std::cout << "tag7 face " << f
              << " e1=" << e1
              << " e2=" << e2;

    if (e1 >= 0) { std::cout << " attr1=" << loaded.mesh->GetAttribute(e1); }
    if (e2 >= 0) { std::cout << " attr2=" << loaded.mesh->GetAttribute(e2); }

    std::cout << " nverts=" << verts.Size()
              << " zavg=" << zavg
              << std::endl;
  }

  auto sheet =
      gsheet3d::MakeEmbeddedSheetFromFaceAttributes(*loaded.mesh,
                                                    face_attributes,
                                                    selected_attributes);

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