#pragma once

#include "mfem.hpp"
#include "gsheet3d/mesh/boundary_sheet.hpp"

namespace gsheet3d
{

class SubMeshTraceMap
{
public:
  explicit SubMeshTraceMap(const BoundarySheet& sheet);

  const BoundarySheet& Sheet() const { return sheet_; }

  const mfem::SubMesh& SubMesh() const { return sheet_.Mesh(); }
  const mfem::Mesh& ParentMesh() const { return sheet_.ParentMesh(); }
  mfem::ElementTransformation* GetParentBdrElementTransformation(int parent_bdr_elem_id) const;

  int NumSheetElements() const;

  int SheetElementToParentBoundaryElement(int sheet_elem_id) const;
  int SheetElementToParentFace(int sheet_elem_id) const;
  int SheetElementToParentFaceOrientation(int sheet_elem_id) const;

  void GetParentVDofsForSheetElement(const mfem::FiniteElementSpace& sheet_fes,
                                     const mfem::FiniteElementSpace& parent_fes,
                                     int sheet_el_id,
                                     mfem::Array<int>& parent_vdofs) const;

  void BuildSheetVdofToParentVdofMap(const mfem::FiniteElementSpace& sheet_fes,
                                     const mfem::FiniteElementSpace& parent_fes,
                                     mfem::Array<int>& sheet_to_parent_vdof) const;

private:
  const BoundarySheet& sheet_;
};

} // namespace gsheet3d