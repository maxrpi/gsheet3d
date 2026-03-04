#include "gsheet3d/mesh/boundary_discovery.hpp"

#include <set>
#include <stdexcept>
#include <cmath>

namespace gsheet3d {

static mfem::Vector bdr_centroid(const mfem::Mesh& m, int be)
{
  const mfem::Element* e = m.GetBdrElement(be);
  if (!e) { throw std::runtime_error("Null boundary element."); }

  const int nv = e->GetNVertices();
  const int* vids = e->GetVertices();
  if (!vids || nv <= 0) { throw std::runtime_error("Boundary element has no vertices."); }

  mfem::Vector c(3);
  c = 0.0;
  for (int i = 0; i < nv; ++i)
  {
    const double* v = m.GetVertex(vids[i]);
    c[0] += v[0];
    c[1] += v[1];
    c[2] += v[2];
  }
  c /= static_cast<double>(nv);
  return c;
}

ZBoundaryAttrs find_zmin_zmax_boundary_attributes(const mfem::Mesh& mesh, double tol)
{
  if (mesh.Dimension() != 3)
    throw std::runtime_error("find_zmin_zmax_boundary_attributes: expected 3D mesh.");

  double zmin =  std::numeric_limits<double>::infinity();
  double zmax = -std::numeric_limits<double>::infinity();

  for (int vi = 0; vi < mesh.GetNV(); ++vi)
  {
    const double* v = mesh.GetVertex(vi);
    zmin = std::min(zmin, v[2]);
    zmax = std::max(zmax, v[2]);
  }

  std::set<int> attrs_min, attrs_max;

  for (int be = 0; be < mesh.GetNBE(); ++be)
  {
    const int attr = mesh.GetBdrElement(be)->GetAttribute();
    const mfem::Vector c = bdr_centroid(mesh, be);
    const double z = c[2];

    if (std::abs(z - zmin) <= tol) attrs_min.insert(attr);
    if (std::abs(z - zmax) <= tol) attrs_max.insert(attr);
  }

  ZBoundaryAttrs out;
  out.zmin.SetSize((int)attrs_min.size());
  out.zmax.SetSize((int)attrs_max.size());

  int i = 0;
  for (int a : attrs_min) out.zmin[i++] = a;
  i = 0;
  for (int a : attrs_max) out.zmax[i++] = a;

  if (out.zmin.Size() == 0 || out.zmax.Size() == 0)
    throw std::runtime_error("Could not identify zmin/zmax boundary attributes.");

  return out;
}

} // namespace gsheet3d