#pragma once

#include "mfem.hpp"
#include "gsheet3d/core/boundary_enums.hpp"

namespace gsheet3d {

struct BoundaryAttributes
{
  mfem::Array<int> attrs;
};

struct CartesianBoundaries
{
  BoundaryAttributes xmin, xmax;
  BoundaryAttributes ymin, ymax;
  BoundaryAttributes zmin, zmax;
};

CartesianBoundaries
find_cartesian_boundary_planes(const mfem::Mesh& mesh,
                               double tol = 1e-12);

} // namespace gsheet3d