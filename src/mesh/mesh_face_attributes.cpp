#include "gsheet3d/mesh/mesh_face_attributes.hpp"

namespace gsheet3d
{

MeshFaceAttributes::MeshFaceAttributes(const mfem::Mesh& mesh)
  : mesh_(&mesh),
    attributes_(static_cast<std::size_t>(mesh.GetNumFaces()), 0)
{
}

int MeshFaceAttributes::Size() const
{
  return static_cast<int>(attributes_.size());
}

int MeshFaceAttributes::Attribute(int face_id) const
{
  MFEM_VERIFY(face_id >= 0 && face_id < Size(),
              "MeshFaceAttributes::Attribute received invalid face id.");
  return attributes_[static_cast<std::size_t>(face_id)];
}

void MeshFaceAttributes::SetAttribute(int face_id, int attr)
{
  MFEM_VERIFY(face_id >= 0 && face_id < Size(),
              "MeshFaceAttributes::SetAttribute received invalid face id.");
  MFEM_VERIFY(attr >= 0,
              "MeshFaceAttributes requires nonnegative face attributes.");

  attributes_[static_cast<std::size_t>(face_id)] = attr;
}

bool MeshFaceAttributes::HasAttribute(int face_id) const
{
  return Attribute(face_id) > 0;
}

const std::vector<int>& MeshFaceAttributes::Data() const
{
  return attributes_;
}

} // namespace gsheet3d