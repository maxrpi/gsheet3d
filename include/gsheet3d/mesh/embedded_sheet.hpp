#pragma once

#include "mfem.hpp"

#include "gsheet3d/mesh/mesh_face_attributes.hpp"

#include <memory>
#include <vector>

namespace gsheet3d
{

struct EmbeddedSheetAdjacency
{
  int parent_face = -1;

  int parent_elem_1 = -1;
  int parent_elem_2 = -1;

  int parent_attr_1 = -1;
  int parent_attr_2 = -1;

  int face_attr = 0;
};

class EmbeddedSheet
{
public:
  EmbeddedSheet(mfem::Mesh& parent_mesh,
                std::unique_ptr<mfem::Mesh> sheet_mesh,
                std::vector<EmbeddedSheetAdjacency> adjacency);

  mfem::Mesh& ParentMesh();
  const mfem::Mesh& ParentMesh() const;

  mfem::Mesh& Mesh();
  const mfem::Mesh& Mesh() const;

  const std::vector<EmbeddedSheetAdjacency>& Adjacency() const;

  int NumSheetElements() const;

private:
  mfem::Mesh& parent_mesh_;
  std::unique_ptr<mfem::Mesh> sheet_mesh_;
  std::vector<EmbeddedSheetAdjacency> adjacency_;
};

std::unique_ptr<EmbeddedSheet>
MakeEmbeddedSheetFromFaceAttributes(mfem::Mesh& parent_mesh,
                                    const MeshFaceAttributes& face_attributes,
                                    const mfem::Array<int>& selected_attributes);

std::unique_ptr<EmbeddedSheet>
MakeEmbeddedSheetFromRegionPair(mfem::Mesh& parent_mesh,
                                int region_attr_1,
                                int region_attr_2);

} // namespace gsheet3d