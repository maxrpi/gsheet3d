#include "gsheet3d/mesh/embedded_sheet.hpp"

#include <stdexcept>

namespace gsheet3d
{

EmbeddedSheet::EmbeddedSheet(mfem::Mesh& parent_mesh,
                             std::unique_ptr<mfem::SubMesh> sheet_mesh,
                             const mfem::Array<int>& parent_boundary_attributes)
  : sheet_mesh_(std::move(sheet_mesh)),
    parent_mesh_(parent_mesh),
    parent_boundary_attributes_(parent_boundary_attributes)
{
  MFEM_VERIFY(sheet_mesh_, "EmbeddedSheet requires a non-null sheet submesh.");
  MFEM_VERIFY(parent_boundary_attributes_.Size() > 0,
              "EmbeddedSheet requires at least one parent boundary attribute.");
  MFEM_VERIFY(sheet_mesh_->Dimension() == parent_mesh_.Dimension() - 1,
              "EmbeddedSheet must be codimension-1 relative to the parent mesh.");
}

mfem::Mesh& EmbeddedSheet::ParentMesh()
{
  return parent_mesh_;
}

const mfem::Mesh& EmbeddedSheet::ParentMesh() const
{
  return parent_mesh_;
}

mfem::SubMesh& EmbeddedSheet::Mesh()
{
  return *sheet_mesh_;
}

const mfem::SubMesh& EmbeddedSheet::Mesh() const
{
  return *sheet_mesh_;
}

const mfem::Array<int>& EmbeddedSheet::ParentBoundaryAttributes() const
{
  return parent_boundary_attributes_;
}

std::unique_ptr<EmbeddedSheet>
MakeBoundaryEmbeddedSheet(mfem::Mesh& parent_mesh,
                          const mfem::Array<int>& boundary_attributes)
{
  MFEM_VERIFY(parent_mesh.Dimension() >= 2,
              "Boundary embedded sheets require parent mesh dimension >= 2.");
  MFEM_VERIFY(boundary_attributes.Size() > 0,
              "MakeBoundaryEmbeddedSheet requires at least one boundary attribute.");

  auto sheet_mesh =
      std::make_unique<mfem::SubMesh>(
          mfem::SubMesh::CreateFromBoundary(parent_mesh, boundary_attributes));

  MFEM_VERIFY(sheet_mesh, "Failed to create boundary submesh for EmbeddedSheet.");

  return std::make_unique<EmbeddedSheet>(parent_mesh,
                                         std::move(sheet_mesh),
                                         boundary_attributes);
}

} // namespace gsheet3d