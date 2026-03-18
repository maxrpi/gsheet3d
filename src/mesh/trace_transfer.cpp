#include "gsheet3d/mesh/trace_transfer.hpp"

#include <cmath>

#include "gsheet3d/mesh/submesh_trace_map.hpp"

namespace gsheet3d
{

void TransferParentToBoundarySubMesh(const EmbeddedSheet& sheet,
                                     const mfem::GridFunction& parent_gf,
                                     mfem::GridFunction& sheet_gf)
{
  MFEM_VERIFY(sheet.Mesh().GetFrom() == mfem::SubMesh::From::Boundary,
              "TransferParentToBoundarySubMesh requires a boundary-created SubMesh.");

  MFEM_VERIFY(parent_gf.FESpace() != nullptr, "parent_gf has null FESpace.");
  MFEM_VERIFY(sheet_gf.FESpace() != nullptr, "sheet_gf has null FESpace.");

  MFEM_VERIFY(parent_gf.FESpace()->GetMesh() == &sheet.ParentMesh(),
              "parent_gf is not defined on the EmbeddedSheet parent mesh.");
  MFEM_VERIFY(sheet_gf.FESpace()->GetMesh() == &sheet.Mesh(),
              "sheet_gf is not defined on the EmbeddedSheet mesh.");

  mfem::SubMesh::Transfer(parent_gf, sheet_gf);
}

void UpdateBoundarySubMeshFieldFromParentDofs(const EmbeddedSheet& sheet,
                                              const mfem::GridFunction& parent_gf,
                                              mfem::GridFunction& sheet_gf)
{
  const auto* parent_fes = parent_gf.FESpace();
  const auto* sheet_fes  = sheet_gf.FESpace();

  MFEM_VERIFY(parent_fes != nullptr, "parent_gf has null FESpace.");
  MFEM_VERIFY(sheet_fes  != nullptr, "sheet_gf has null FESpace.");

  MFEM_VERIFY(parent_fes->GetMesh() == &sheet.ParentMesh(),
              "parent_gf is not defined on the EmbeddedSheet parent mesh.");
  MFEM_VERIFY(sheet_fes->GetMesh() == &sheet.Mesh(),
              "sheet_gf is not defined on the EmbeddedSheet mesh.");

  MFEM_VERIFY(sheet.Mesh().GetFrom() == mfem::SubMesh::From::Boundary,
              "UpdateBoundarySubMeshFieldFromParentDofs requires a boundary-created SubMesh.");

  MFEM_VERIFY(parent_fes->GetVDim() == sheet_fes->GetVDim(),
              "VDim mismatch between parent and sheet spaces.");
  MFEM_VERIFY(parent_fes->GetOrdering() == sheet_fes->GetOrdering(),
              "Ordering mismatch between parent and sheet spaces.");
  MFEM_VERIFY(parent_fes->GetVSize() > 0, "parent space is empty.");
  MFEM_VERIFY(sheet_fes->GetVSize() > 0, "sheet space is empty.");

  SubMeshTraceMap trace_map(sheet);

  mfem::Array<int> sheet_to_parent_vdof;
  trace_map.BuildSheetVdofToParentVdofMap(*sheet_fes, *parent_fes,
                                          sheet_to_parent_vdof);

  MFEM_VERIFY(sheet_to_parent_vdof.Size() == sheet_fes->GetVSize(),
              "sheet->parent vdof map size mismatch.");

  sheet_gf = 0.0;

  for (int sv = 0; sv < sheet_to_parent_vdof.Size(); ++sv)
  {
    double sign = 1.0;
    const int pv =
        mfem::FiniteElementSpace::DecodeDof(sheet_to_parent_vdof[sv], sign);

    MFEM_VERIFY(pv >= 0 && pv < parent_gf.Size(),
                "Mapped parent vdof out of range.");

    sheet_gf(sv) = sign * parent_gf(pv);
  }
}

} // namespace gsheet3d