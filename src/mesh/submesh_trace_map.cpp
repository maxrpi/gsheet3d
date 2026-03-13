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

} // namespace gsheet3d