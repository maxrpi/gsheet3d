#include "gsheet3d/mesh/embedded_sheet.hpp"

#include <map>
#include <set>
#include <utility>

namespace gsheet3d
{

namespace
{

bool ContainsAttribute(const mfem::Array<int>& attributes, int attr)
{
  for (int i = 0; i < attributes.Size(); ++i)
  {
    if (attributes[i] == attr)
    {
      return true;
    }
  }

  return false;
}

bool MatchesRegionPair(int a, int b, int region_attr_1, int region_attr_2)
{
  return (a == region_attr_1 && b == region_attr_2) ||
         (a == region_attr_2 && b == region_attr_1);
}

struct SelectedParentFace
{
  int parent_face = -1;

  int parent_elem_1 = -1;
  int parent_elem_2 = -1;

  int parent_attr_1 = -1;
  int parent_attr_2 = -1;

  int face_attr = 0;
};

std::unique_ptr<mfem::Mesh>
BuildSurfaceMeshFromParentFaces(const mfem::Mesh& parent_mesh,
                                const std::vector<SelectedParentFace>& selected_faces)
{
  MFEM_VERIFY(!selected_faces.empty(),
              "BuildSurfaceMeshFromParentFaces requires at least one selected face.");

  const int sheet_dim = parent_mesh.Dimension() - 1;
  const int space_dim = parent_mesh.SpaceDimension();
  
  std::set<int> unique_parent_vertices;

  for (const auto& selected : selected_faces)
  {
    mfem::Array<int> parent_face_vertices;
    parent_mesh.GetFaceVertices(selected.parent_face, parent_face_vertices);

    for (int i = 0; i < parent_face_vertices.Size(); ++i)
    {
      unique_parent_vertices.insert(parent_face_vertices[i]);
    }
  }

  auto sheet_mesh = std::make_unique<mfem::Mesh>(
      sheet_dim,
      static_cast<int>(unique_parent_vertices.size()),
      static_cast<int>(selected_faces.size()),
      0,
      space_dim);

  std::map<int, int> parent_vertex_to_sheet_vertex;

  auto get_or_add_sheet_vertex = [&](int parent_vertex) -> int
  {
    auto it = parent_vertex_to_sheet_vertex.find(parent_vertex);
    if (it != parent_vertex_to_sheet_vertex.end())
    {
      return it->second;
    }

    const int sheet_vertex =
        static_cast<int>(parent_vertex_to_sheet_vertex.size());

    const double* x = parent_mesh.GetVertex(parent_vertex);
    sheet_mesh->AddVertex(x);

    parent_vertex_to_sheet_vertex[parent_vertex] = sheet_vertex;

    return sheet_vertex;
  };

  for (const auto& selected : selected_faces)
  {
    mfem::Array<int> parent_face_vertices;
    parent_mesh.GetFaceVertices(selected.parent_face, parent_face_vertices);

    MFEM_VERIFY(parent_face_vertices.Size() >= 3,
                "EmbeddedSheet extraction found a face with fewer than three vertices.");

    std::vector<int> sheet_vertices(
        static_cast<std::size_t>(parent_face_vertices.Size()));

    for (int i = 0; i < parent_face_vertices.Size(); ++i)
    {
      sheet_vertices[static_cast<std::size_t>(i)] =
          get_or_add_sheet_vertex(parent_face_vertices[i]);
    }

    const mfem::Geometry::Type geom =
        parent_mesh.GetFaceGeometry(selected.parent_face);

    if (geom == mfem::Geometry::TRIANGLE)
    {
      MFEM_VERIFY(sheet_vertices.size() == 3,
                  "Triangle face geometry did not have three vertices.");

      sheet_mesh->AddTriangle(sheet_vertices[0],
                              sheet_vertices[1],
                              sheet_vertices[2],
                              selected.face_attr);
    }
    else if (geom == mfem::Geometry::SQUARE)
    {
      MFEM_VERIFY(sheet_vertices.size() == 4,
                  "Quadrilateral face geometry did not have four vertices.");

      sheet_mesh->AddQuad(sheet_vertices[0],
                          sheet_vertices[1],
                          sheet_vertices[2],
                          sheet_vertices[3],
                          selected.face_attr);
    }
    else
    {
      MFEM_ABORT("EmbeddedSheet extraction only supports triangle and quadrilateral faces.");
    }
  }

  sheet_mesh->FinalizeTopology();
  sheet_mesh->SetAttributes();
  sheet_mesh->Finalize();

  return sheet_mesh;
}

std::unique_ptr<EmbeddedSheet>
MakeEmbeddedSheetFromSelectedFaces(mfem::Mesh& parent_mesh,
                                   const std::vector<SelectedParentFace>& selected_faces)
{
  MFEM_VERIFY(!selected_faces.empty(),
              "EmbeddedSheet construction requires at least one selected parent face.");

  auto sheet_mesh = BuildSurfaceMeshFromParentFaces(parent_mesh, selected_faces);

  std::vector<EmbeddedSheetAdjacency> adjacency;
  adjacency.reserve(selected_faces.size());

  for (const auto& selected : selected_faces)
  {
    EmbeddedSheetAdjacency adj;
    adj.parent_face = selected.parent_face;
    adj.parent_elem_1 = selected.parent_elem_1;
    adj.parent_elem_2 = selected.parent_elem_2;
    adj.parent_attr_1 = selected.parent_attr_1;
    adj.parent_attr_2 = selected.parent_attr_2;
    adj.face_attr = selected.face_attr;

    adjacency.push_back(adj);
  }

  return std::make_unique<EmbeddedSheet>(parent_mesh,
                                         std::move(sheet_mesh),
                                         std::move(adjacency));
}

} // namespace

EmbeddedSheet::EmbeddedSheet(mfem::Mesh& parent_mesh,
                             std::unique_ptr<mfem::Mesh> sheet_mesh,
                             std::vector<EmbeddedSheetAdjacency> adjacency)
  : parent_mesh_(parent_mesh),
    sheet_mesh_(std::move(sheet_mesh)),
    adjacency_(std::move(adjacency))
{
  MFEM_VERIFY(sheet_mesh_, "EmbeddedSheet requires a non-null sheet mesh.");
  MFEM_VERIFY(sheet_mesh_->Dimension() == parent_mesh_.Dimension() - 1,
              "EmbeddedSheet must be codimension-1 relative to the parent mesh.");
  MFEM_VERIFY(sheet_mesh_->SpaceDimension() == parent_mesh_.SpaceDimension(),
              "EmbeddedSheet and parent mesh must have the same space dimension.");
  MFEM_VERIFY(adjacency_.size() == static_cast<std::size_t>(sheet_mesh_->GetNE()),
              "EmbeddedSheet adjacency size must match sheet element count.");

  for (const auto& adj : adjacency_)
  {
    MFEM_VERIFY(adj.parent_face >= 0,
                "EmbeddedSheet adjacency contains invalid parent face id.");
    MFEM_VERIFY(adj.parent_elem_1 >= 0,
                "EmbeddedSheet adjacency contains invalid first parent element id.");
    MFEM_VERIFY(adj.parent_elem_2 >= 0,
                "EmbeddedSheet adjacency contains invalid second parent element id.");
    MFEM_VERIFY(adj.parent_attr_1 > 0,
                "EmbeddedSheet adjacency contains invalid first parent attribute.");
    MFEM_VERIFY(adj.parent_attr_2 > 0,
                "EmbeddedSheet adjacency contains invalid second parent attribute.");
    MFEM_VERIFY(adj.face_attr >= 0,
                "EmbeddedSheet adjacency contains invalid face attribute.");
  }
}

mfem::Mesh& EmbeddedSheet::ParentMesh()
{
  return parent_mesh_;
}

const mfem::Mesh& EmbeddedSheet::ParentMesh() const
{
  return parent_mesh_;
}

mfem::Mesh& EmbeddedSheet::Mesh()
{
  return *sheet_mesh_;
}

const mfem::Mesh& EmbeddedSheet::Mesh() const
{
  return *sheet_mesh_;
}

const std::vector<EmbeddedSheetAdjacency>& EmbeddedSheet::Adjacency() const
{
  return adjacency_;
}

int EmbeddedSheet::NumSheetElements() const
{
  return sheet_mesh_->GetNE();
}

std::unique_ptr<EmbeddedSheet>
MakeEmbeddedSheetFromFaceAttributes(mfem::Mesh& parent_mesh,
                                    const MeshFaceAttributes& face_attributes,
                                    const mfem::Array<int>& selected_attributes)
{
  MFEM_VERIFY(parent_mesh.Dimension() >= 2,
              "EmbeddedSheet requires parent mesh dimension >= 2.");
  MFEM_VERIFY(face_attributes.Size() == parent_mesh.GetNumFaces(),
              "MeshFaceAttributes size must match parent mesh face count.");
  MFEM_VERIFY(selected_attributes.Size() > 0,
              "MakeEmbeddedSheetFromFaceAttributes requires at least one selected face attribute.");

  std::vector<SelectedParentFace> selected_faces;

  for (int face = 0; face < parent_mesh.GetNumFaces(); ++face)
  {
    const int face_attr = face_attributes.Attribute(face);

    if (!ContainsAttribute(selected_attributes, face_attr))
    {
      continue;
    }

    int elem_1 = -1;
    int elem_2 = -1;
    parent_mesh.GetFaceElements(face, &elem_1, &elem_2);

    MFEM_VERIFY(elem_1 >= 0 && elem_2 >= 0,
                "EmbeddedSheet face attributes must identify interior faces with two adjacent elements.");

    SelectedParentFace selected;
    selected.parent_face = face;
    selected.parent_elem_1 = elem_1;
    selected.parent_elem_2 = elem_2;
    selected.parent_attr_1 = parent_mesh.GetAttribute(elem_1);
    selected.parent_attr_2 = parent_mesh.GetAttribute(elem_2);
    selected.face_attr = face_attr;

    selected_faces.push_back(selected);
  }

  MFEM_VERIFY(!selected_faces.empty(),
              "MakeEmbeddedSheetFromFaceAttributes found no parent faces with the selected attributes.");

  return MakeEmbeddedSheetFromSelectedFaces(parent_mesh, selected_faces);
}

std::unique_ptr<EmbeddedSheet>
MakeEmbeddedSheetFromRegionPair(mfem::Mesh& parent_mesh,
                                int region_attr_1,
                                int region_attr_2)
{
  MFEM_VERIFY(parent_mesh.Dimension() >= 2,
              "EmbeddedSheet requires parent mesh dimension >= 2.");
  MFEM_VERIFY(region_attr_1 > 0,
              "MakeEmbeddedSheetFromRegionPair requires positive first region attribute.");
  MFEM_VERIFY(region_attr_2 > 0,
              "MakeEmbeddedSheetFromRegionPair requires positive second region attribute.");
  MFEM_VERIFY(region_attr_1 != region_attr_2,
              "MakeEmbeddedSheetFromRegionPair requires distinct region attributes.");

  std::vector<SelectedParentFace> selected_faces;

  for (int face = 0; face < parent_mesh.GetNumFaces(); ++face)
  {
    int elem_1 = -1;
    int elem_2 = -1;
    parent_mesh.GetFaceElements(face, &elem_1, &elem_2);

    if (elem_1 < 0 || elem_2 < 0)
    {
      continue;
    }

    const int attr_1 = parent_mesh.GetAttribute(elem_1);
    const int attr_2 = parent_mesh.GetAttribute(elem_2);

    if (!MatchesRegionPair(attr_1, attr_2, region_attr_1, region_attr_2))
    {
      continue;
    }

    SelectedParentFace selected;
    selected.parent_face = face;
    selected.parent_elem_1 = elem_1;
    selected.parent_elem_2 = elem_2;
    selected.parent_attr_1 = attr_1;
    selected.parent_attr_2 = attr_2;
    selected.face_attr = 1;

    selected_faces.push_back(selected);
  }

  MFEM_VERIFY(!selected_faces.empty(),
              "MakeEmbeddedSheetFromRegionPair found no interface faces between the requested region attributes.");

  return MakeEmbeddedSheetFromSelectedFaces(parent_mesh, selected_faces);
}

} // namespace gsheet3d
