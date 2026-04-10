#pragma once

#include "mfem.hpp"
#include "gsheet3d/mesh/boundary_sheet.hpp"

namespace gsheet3d
{

// Use MFEM's built-in parent <-> submesh transfer.
void TransferParentToBoundarySubMesh(const BoundarySheet& sheet,
                                     const mfem::GridFunction& parent_gf,
                                     mfem::GridFunction& sheet_gf);

// Explicitly update the sheet GridFunction from parent DOFs using the
// sheet-vdof -> parent-vdof map constructed by SubMeshTraceMap.
void UpdateBoundarySubMeshFieldFromParentDofs(const BoundarySheet& sheet,
                                              const mfem::GridFunction& parent_gf,
                                              mfem::GridFunction& sheet_gf);

} // namespace gsheet3d