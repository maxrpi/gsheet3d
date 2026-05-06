#pragma once

#include "mfem.hpp"

#include <vector>

namespace gsheet3d
{

class MeshFaceAttributes
{
public:
  explicit MeshFaceAttributes(const mfem::Mesh& mesh);

  int Size() const;

  int Attribute(int face_id) const;
  void SetAttribute(int face_id, int attr);

  bool HasAttribute(int face_id) const;

  const std::vector<int>& Data() const;

private:
  const mfem::Mesh* mesh_ = nullptr;
  std::vector<int> attributes_;
};

} // namespace gsheet3d