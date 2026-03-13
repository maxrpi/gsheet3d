// src/mesh/boundary_discovery.cpp

#include "gsheet3d/mesh/boundary_discovery.hpp"

#include <unordered_set>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace gsheet3d {

CartesianBoundaries
find_cartesian_boundary_planes(const mfem::Mesh& mesh, double tol)
{
  if (mesh.SpaceDimension() != 3) {
    throw std::runtime_error("find_cartesian_boundary_planes: expected mesh in 3D space.");
  }

  const double infinity = std::numeric_limits<double>::infinity();
  double meshmin[3] = {  infinity,  infinity,  infinity };
  double meshmax[3] = { -infinity, -infinity, -infinity };

  for (int vi = 0; vi < mesh.GetNV(); ++vi)
  {
    const double* vert = mesh.GetVertex(vi);
    for (int a = 0; a < 3; ++a)
    {
      meshmin[a] = std::min(meshmin[a], vert[a]);
      meshmax[a] = std::max(meshmax[a], vert[a]);
    }
  }

  std::unordered_set<int> xmin, xmax, ymin, ymax, zmin, zmax;

  for (int be = 0; be < mesh.GetNBE(); ++be)
  {
    const mfem::Element* e = mesh.GetBdrElement(be);
    const int attr = e->GetAttribute();
    const int nv = e->GetNVertices();
    const int* vids = e->GetVertices();

    auto all_vertices_on_plane = [&](int a, double coord){
      for (int i = 0; i < nv; ++i) {
        const double* vert = mesh.GetVertex(vids[i]);
        if (std::abs(vert[a] - coord) > tol) return false;
      }
      return true;
    };

    if (all_vertices_on_plane(0, meshmin[0])) xmin.insert(attr);
    if (all_vertices_on_plane(0, meshmax[0])) xmax.insert(attr);
    if (all_vertices_on_plane(1, meshmin[1])) ymin.insert(attr);
    if (all_vertices_on_plane(1, meshmax[1])) ymax.insert(attr);
    if (all_vertices_on_plane(2, meshmin[2])) zmin.insert(attr);
    if (all_vertices_on_plane(2, meshmax[2])) zmax.insert(attr);
  }

  auto to_array = [](const std::unordered_set<int>& s) {
    // Might want to sort for determinism for testing? Nah, do it at the test.
    mfem::Array<int> a(static_cast<int>(s.size()));
    int i = 0;
    for (int v : s) a[i++] = v;
    return a;
  };

  CartesianBoundaries out;
  out.xmin.attrs = to_array(xmin);
  out.xmax.attrs = to_array(xmax);
  out.ymin.attrs = to_array(ymin);
  out.ymax.attrs = to_array(ymax);
  out.zmin.attrs = to_array(zmin);
  out.zmax.attrs = to_array(zmax);

  if (out.xmin.attrs.Size() == 0 || out.xmax.attrs.Size() == 0 ||
      out.ymin.attrs.Size() == 0 || out.ymax.attrs.Size() == 0 ||
      out.zmin.attrs.Size() == 0 || out.zmax.attrs.Size() == 0)
  {
    throw std::runtime_error("find_cartesian_boundary_planes: failed to detect all boundary planes.");
  }

  return out;
}

} // namespace gsheet3d