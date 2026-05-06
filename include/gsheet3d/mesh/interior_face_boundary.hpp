#pragma once

#include "mfem.hpp"

#include "gsheet3d/mesh/mesh_face_attributes.hpp"

namespace gsheet3d
{

/**
 * @brief Promote selected interior mesh faces to MFEM boundary elements.
 *
 * This is intended for interior material interfaces that should be usable
 * through MFEM's boundary-submesh machinery.
 *
 * The selected faces are identified by GSheet3D MeshFaceAttributes, not by
 * native MFEM boundary attributes. Each selected interior face is added to the
 * parent mesh as a boundary element with the same attribute value.
 *
 * Returns the number of promoted faces.
 */
int PromoteInteriorFacesToBoundaryElements(
    mfem::Mesh& mesh,
    const MeshFaceAttributes& face_attributes,
    const mfem::Array<int>& selected_attributes);

} // namespace gsheet3d