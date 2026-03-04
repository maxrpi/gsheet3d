#include "gsheet3d/mesh/interface_extractor.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace gsheet3d {

namespace {

double plane_signed_distance(const Plane& p, const mfem::Vector& x)
{
  // distance = (n·x - d)/||n||
  const double nn = p.n.Norml2();
  if (nn <= 0.0) { throw std::runtime_error("Plane normal has zero length."); }
  return (p.n * x - p.d) / nn;
}

mfem::Vector bdr_element_centroid(const mfem::Mesh& m, int be)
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
    const double* v = m.GetVertex(vids[i]); // pointer to size=dim coordinates
    // Submeshes of 3D domains still have vertex coords in 3D.
    c[0] += v[0];
    c[1] += v[1];
    c[2] += v[2];
  }

  c /= static_cast<double>(nv);
  return c;
}

int max_bdr_attribute(const mfem::Mesh& m)
{
  int max_attr = 0;
  for (int i = 0; i < m.GetNBE(); ++i)
  {
    const mfem::Element* e = m.GetBdrElement(i);
    if (!e) { continue; }
    max_attr = std::max(max_attr, e->GetAttribute());
  }
  return max_attr;
}

int retag_interface_faces_on_plane(mfem::Mesh& sub, const Plane& plane, double tol)
{
  if (sub.Dimension() != 3)
  {
    throw std::runtime_error("retag_interface_faces_on_plane: expected 3D submesh.");
  }

  const int new_attr = max_bdr_attribute(sub) + 1;

  int hits = 0;
  for (int be = 0; be < sub.GetNBE(); ++be)
  {
    mfem::Vector c = bdr_element_centroid(sub, be);
    const double dist = std::abs(plane_signed_distance(plane, c));
    if (dist <= tol)
    {
      sub.GetBdrElement(be)->SetAttribute(new_attr);
      ++hits;
    }
  }

  if (hits == 0)
  {
    throw std::runtime_error("No boundary faces matched the interface plane on this submesh.");
  }

  return new_attr;
}

} // namespace

InterfaceExtraction
extract_planar_interface_from_subdomains(mfem::Mesh& parent,
                                        int attrA,
                                        int attrB,
                                        const Plane& plane,
                                        double tol)
{
  if (parent.Dimension() != 3)
  {
    throw std::runtime_error("extract_planar_interface_from_subdomains: parent mesh must be 3D.");
  }
  if (plane.n.Size() != 3)
  {
    throw std::runtime_error("extract_planar_interface_from_subdomains: plane.n must be size 3.");
  }

  // --- Build submeshes from domain attributes ---
  mfem::Array<int> a_attrs(1);
  a_attrs[0] = attrA;
  mfem::Array<int> b_attrs(1);
  b_attrs[0] = attrB;

  auto subA = std::make_unique<mfem::SubMesh>(mfem::SubMesh::CreateFromDomain(parent, a_attrs));
  auto subB = std::make_unique<mfem::SubMesh>(mfem::SubMesh::CreateFromDomain(parent, b_attrs));

  if (!subA || !subB)
  {
    throw std::runtime_error("Failed to create SubMesh from domain attributes.");
  }

  // --- Retag boundary faces that lie on the interface plane ---
  const int ifaceA = retag_interface_faces_on_plane(*subA, plane, tol);
  const int ifaceB = retag_interface_faces_on_plane(*subB, plane, tol);

  // --- Extract 2D interface meshes (as boundary submeshes) ---
  mfem::Array<int> ifaceA_list(1);
  ifaceA_list[0] = ifaceA;
  mfem::Array<int> ifaceB_list(1);
  ifaceB_list[0] = ifaceB;

  // SubMesh derives from Mesh; store as Mesh pointers.
  auto iface_mesh_A = std::make_unique<mfem::SubMesh>(mfem::SubMesh::CreateFromBoundary(*subA, ifaceA_list));
  auto iface_mesh_B = std::make_unique<mfem::SubMesh>(mfem::SubMesh::CreateFromBoundary(*subB, ifaceB_list));

  if (!iface_mesh_A || !iface_mesh_B)
  {
    throw std::runtime_error("Failed to create interface boundary submeshes.");
  }

  InterfaceExtraction out;
  out.subA = std::move(subA);
  out.subB = std::move(subB);
  out.iface_battr_A = ifaceA;
  out.iface_battr_B = ifaceB;
  out.iface_mesh_A = std::move(iface_mesh_A);
  out.iface_mesh_B = std::move(iface_mesh_B);
  return out;
}

} // namespace gsheet3d