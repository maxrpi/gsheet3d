#include "gsheet3d/mesh/tagged_mesh.hpp"

#include <cstddef>

namespace gsheet3d
{

TaggedMesh::TaggedMesh(std::unique_ptr<mfem::Mesh> mesh)
  : mesh_(std::move(mesh)),
    face_attributes_(*mesh_)
{
  MFEM_VERIFY(mesh_, "TaggedMesh requires a non-null mesh.");
}

TaggedMesh::TaggedMesh(std::unique_ptr<mfem::Mesh> mesh,
                       const std::vector<int>& face_attributes)
  : mesh_(std::move(mesh)),
    face_attributes_(*mesh_)
{
  MFEM_VERIFY(mesh_, "TaggedMesh requires a non-null mesh.");
  MFEM_VERIFY(face_attributes.size() ==
                  static_cast<std::size_t>(mesh_->GetNumFaces()),
              "TaggedMesh face attribute vector size must match mesh face count.");

  for (int f = 0; f < mesh_->GetNumFaces(); ++f)
  {
    face_attributes_.SetAttribute(
        f, face_attributes[static_cast<std::size_t>(f)]);
  }
}

mfem::Mesh& TaggedMesh::Mesh()
{
  return *mesh_;
}

const mfem::Mesh& TaggedMesh::Mesh() const
{
  return *mesh_;
}

MeshFaceAttributes& TaggedMesh::FaceAttributes()
{
  return face_attributes_;
}

const MeshFaceAttributes& TaggedMesh::FaceAttributes() const
{
  return face_attributes_;
}

} // namespace gsheet3d