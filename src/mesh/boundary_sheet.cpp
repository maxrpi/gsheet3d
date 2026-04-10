#include "gsheet3d/mesh/boundary_sheet.hpp"

#include <stdexcept>

namespace gsheet3d
{

BoundarySheet::BoundarySheet(mfem::Mesh& parent_mesh,
                             std::unique_ptr<mfem::SubMesh> sheet_mesh,
                             const mfem::Array<int>& parent_boundary_attributes)
  : sheet_mesh_(std::move(sheet_mesh)),
    parent_mesh_(parent_mesh),
    parent_boundary_attributes_(parent_boundary_attributes)
{
  MFEM_VERIFY(sheet_mesh_, "BoundarySheet requires a non-null sheet submesh.");
  MFEM_VERIFY(parent_boundary_attributes_.Size() > 0,
              "BoundarySheet requires at least one parent boundary attribute.");
  MFEM_VERIFY(sheet_mesh_->Dimension() == parent_mesh_.Dimension() - 1,
              "BoundarySheet must be codimension-1 relative to the parent mesh.");
}

mfem::Mesh& BoundarySheet::ParentMesh()
{
  return parent_mesh_;
}

const mfem::Mesh& BoundarySheet::ParentMesh() const
{
  return parent_mesh_;
}

mfem::SubMesh& BoundarySheet::Mesh()
{
  return *sheet_mesh_;
}

const mfem::SubMesh& BoundarySheet::Mesh() const
{
  return *sheet_mesh_;
}

const mfem::Array<int>& BoundarySheet::ParentBoundaryAttributes() const
{
  return parent_boundary_attributes_;
}

std::unique_ptr<BoundarySheet>
MakeBoundarySheet(mfem::Mesh& parent_mesh,
                          const mfem::Array<int>& boundary_attributes)
{
  MFEM_VERIFY(parent_mesh.Dimension() >= 2,
              "Boundary sheets require parent mesh dimension >= 2.");
  MFEM_VERIFY(boundary_attributes.Size() > 0,
              "MakeBoundarySheet requires at least one boundary attribute.");

  auto sheet_mesh =
      std::make_unique<mfem::SubMesh>(
          mfem::SubMesh::CreateFromBoundary(parent_mesh, boundary_attributes));

  MFEM_VERIFY(sheet_mesh, "Failed to create boundary submesh for BoundarySheet.");

  return std::make_unique<BoundarySheet>(parent_mesh,
                                         std::move(sheet_mesh),
                                         boundary_attributes);
}

} // namespace gsheet3d