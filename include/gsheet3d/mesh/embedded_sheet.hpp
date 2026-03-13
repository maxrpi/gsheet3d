#pragma once

#include "mfem.hpp"
#include <memory>

namespace gsheet3d
{

class EmbeddedSheet
{
public:
  EmbeddedSheet(mfem::Mesh& parent_mesh,
                std::unique_ptr<mfem::SubMesh> sheet_mesh,
                const mfem::Array<int>& parent_boundary_attributes);

  mfem::Mesh& ParentMesh();
  const mfem::Mesh& ParentMesh() const;

  mfem::SubMesh& Mesh();
  const mfem::SubMesh& Mesh() const;

  const mfem::Array<int>& ParentBoundaryAttributes() const;

private:
  std::unique_ptr<mfem::SubMesh> sheet_mesh_;
  mfem::Mesh& parent_mesh_;
  mfem::Array<int> parent_boundary_attributes_;
};

std::unique_ptr<EmbeddedSheet>
MakeBoundaryEmbeddedSheet(mfem::Mesh& parent_mesh,
                          const mfem::Array<int>& boundary_attributes);

} // namespace gsheet3d