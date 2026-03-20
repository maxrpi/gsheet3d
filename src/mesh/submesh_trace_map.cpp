#include "gsheet3d/mesh/submesh_trace_map.hpp"

namespace gsheet3d
{

SubMeshTraceMap::SubMeshTraceMap(const EmbeddedSheet& sheet)
  : sheet_(sheet)
{
  MFEM_VERIFY(sheet_.Mesh().GetFrom() == mfem::SubMesh::From::Boundary,
              "SubMeshTraceMap currently requires a boundary-created SubMesh.");
  MFEM_VERIFY(sheet_.Mesh().GetParent() == &sheet_.ParentMesh(),
              "EmbeddedSheet parent mesh and SubMesh parent pointer are inconsistent.");
}

int SubMeshTraceMap::NumSheetElements() const
{
  return sheet_.Mesh().GetNE();
}

mfem::ElementTransformation*
SubMeshTraceMap::GetParentBdrElementTransformation(int parent_bdr_elem_id) const
{
  return const_cast<mfem::Mesh&>(sheet_.ParentMesh())
      .GetBdrElementTransformation(parent_bdr_elem_id);
}

int SubMeshTraceMap::SheetElementToParentBoundaryElement(int sheet_elem_id) const
{
  MFEM_VERIFY(sheet_elem_id >= 0 && sheet_elem_id < sheet_.Mesh().GetNE(),
              "Sheet element index out of range.");

  const auto& map = sheet_.Mesh().GetParentElementIDMap();
  MFEM_VERIFY(sheet_elem_id < map.Size(),
              "Parent boundary element map size mismatch.");

  return map[sheet_elem_id];
}

int SubMeshTraceMap::SheetElementToParentFace(int sheet_elem_id) const
{
  MFEM_VERIFY(sheet_elem_id >= 0 && sheet_elem_id < sheet_.Mesh().GetNE(),
              "Sheet element index out of range.");

  const auto& map = sheet_.Mesh().GetParentFaceIDMap();
  MFEM_VERIFY(sheet_elem_id < map.Size(),
              "Parent face map size mismatch.");

  return map[sheet_elem_id];
}

int SubMeshTraceMap::SheetElementToParentFaceOrientation(int sheet_elem_id) const
{
  MFEM_VERIFY(sheet_elem_id >= 0 && sheet_elem_id < sheet_.Mesh().GetNE(),
              "Sheet element index out of range.");

  const auto& map = sheet_.Mesh().GetParentFaceOrientations();
  MFEM_VERIFY(sheet_elem_id < map.Size(),
              "Parent face orientation map size mismatch.");

  return map[sheet_elem_id];
}

void SubMeshTraceMap::GetParentVDofsForSheetElement(
    const mfem::FiniteElementSpace& sheet_fes,
    const mfem::FiniteElementSpace& parent_fes,
    int sheet_el_id,
    mfem::Array<int>& parent_vdofs) const
{
  MFEM_VERIFY(sheet_fes.GetMesh() == &sheet_.Mesh(),
              "sheet_fes must live on the sheet mesh.");
  MFEM_VERIFY(parent_fes.GetMesh() == &sheet_.ParentMesh(),
              "parent_fes must live on the parent mesh.");
  MFEM_VERIFY(sheet_el_id >= 0 && sheet_el_id < sheet_.Mesh().GetNE(),
              "Sheet element index out of range.");
  MFEM_VERIFY(!parent_fes.IsDGSpace(),
              "This helper currently assumes a continuous parent FE space.");

  const int parent_bdr_el = SheetElementToParentBoundaryElement(sheet_el_id);

  mfem::Array<int> sub_vdofs;
  sheet_fes.GetElementVDofs(sheet_el_id, sub_vdofs);

  parent_fes.GetBdrElementVDofs(parent_bdr_el, parent_vdofs);

  MFEM_VERIFY(parent_vdofs.Size() == sub_vdofs.Size(),
              "Sheet element vdofs and parent boundary element vdofs size mismatch.");
}

void SubMeshTraceMap::BuildSheetVdofToParentVdofMap(
    const mfem::FiniteElementSpace& sheet_fes,
    const mfem::FiniteElementSpace& parent_fes,
    mfem::Array<int>& sheet_to_parent_vdof) const
{
  MFEM_VERIFY(sheet_fes.GetMesh() == &sheet_.Mesh(),
              "sheet_fes must live on the sheet mesh.");
  MFEM_VERIFY(parent_fes.GetMesh() == &sheet_.ParentMesh(),
              "parent_fes must live on the parent mesh.");
  MFEM_VERIFY(sheet_fes.GetVDim() == parent_fes.GetVDim(),
              "sheet_fes and parent_fes must have same vector dimension.");
  MFEM_VERIFY(sheet_fes.GetOrdering() == parent_fes.GetOrdering(),
              "sheet_fes and parent_fes must have same ordering.");
  MFEM_VERIFY(!parent_fes.IsDGSpace(),
              "This helper currently assumes a continuous parent FE space.");

  sheet_to_parent_vdof.SetSize(sheet_fes.GetVSize());
  sheet_to_parent_vdof = -999999;

  for (int se = 0; se < sheet_.Mesh().GetNE(); ++se)
  {
    mfem::Array<int> sub_vdofs;
    mfem::Array<int> parent_vdofs;

    sheet_fes.GetElementVDofs(se, sub_vdofs);
    GetParentVDofsForSheetElement(sheet_fes, parent_fes, se, parent_vdofs);

    MFEM_VERIFY(sub_vdofs.Size() == parent_vdofs.Size(),
                "Local vdof count mismatch while building sheet->parent map.");

    for (int j = 0; j < sub_vdofs.Size(); ++j)
    {
      double sub_sign = 1.0;
      const int sub_vdof = mfem::FiniteElementSpace::DecodeDof(sub_vdofs[j], sub_sign);

      double parent_sign = 1.0;
      const int parent_vdof =
          mfem::FiniteElementSpace::DecodeDof(parent_vdofs[j], parent_sign);

      const int encoded_parent =
          (sub_sign * parent_sign > 0.0) ? parent_vdof : (-1 - parent_vdof);

      if (sheet_to_parent_vdof[sub_vdof] == -999999)
      {
        sheet_to_parent_vdof[sub_vdof] = encoded_parent;
      }
      else
      {
        MFEM_VERIFY(sheet_to_parent_vdof[sub_vdof] == encoded_parent,
                    "Inconsistent sheet->parent vdof mapping encountered.");
      }
    }
  }

  for (int i = 0; i < sheet_to_parent_vdof.Size(); ++i)
  {
    MFEM_VERIFY(sheet_to_parent_vdof[i] != -999999,
                "Unassigned entry in sheet->parent vdof map.");
  }
}

} // namespace gsheet3d