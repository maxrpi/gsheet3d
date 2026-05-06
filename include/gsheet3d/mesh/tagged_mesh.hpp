#pragma once

#include "mfem.hpp"

#include "gsheet3d/mesh/mesh_face_attributes.hpp"

#include <memory>
#include <vector>

namespace gsheet3d
{

class TaggedMesh
{
public:
  explicit TaggedMesh(std::unique_ptr<mfem::Mesh> mesh);

  TaggedMesh(std::unique_ptr<mfem::Mesh> mesh,
             const std::vector<int>& face_attributes);

  mfem::Mesh& Mesh();
  const mfem::Mesh& Mesh() const;

  MeshFaceAttributes& FaceAttributes();
  const MeshFaceAttributes& FaceAttributes() const;

private:
  std::unique_ptr<mfem::Mesh> mesh_;
  MeshFaceAttributes face_attributes_;
};

} // namespace gsheet3d