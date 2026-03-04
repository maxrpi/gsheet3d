#pragma once
#include <vector>
#include "mfem.hpp"

namespace gsheet3d {

struct ZBoundaryAttrs
{
  mfem::Array<int> zmin; // attributes on z = min plane
  mfem::Array<int> zmax; // attributes on z = max plane
};

// Find boundary attributes whose boundary element centroids lie on z=min or z=max
// within tolerance. Works for Cartesian meshes and most straight-sided meshes.
ZBoundaryAttrs find_zmin_zmax_boundary_attributes(const mfem::Mesh& mesh, double tol = 1e-12);

} // namespace gsheet3d