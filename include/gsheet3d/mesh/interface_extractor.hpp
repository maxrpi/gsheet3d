#pragma once

#include <memory>

#include "mfem.hpp"

namespace gsheet3d {

struct InterfaceExtraction
{
  // Subdomain meshes (3D) extracted from the parent mesh by element attribute.
  std::unique_ptr<mfem::SubMesh> subA;
  std::unique_ptr<mfem::SubMesh> subB;

  // Boundary attribute numbers (on subA/subB) corresponding to the shared interface.
  // These live in the *submesh boundary-attribute space*, not the parent mesh.
  int iface_battr_A = -1;
  int iface_battr_B = -1;

  // Boundary-only meshes (2D) for the interface, extracted from each side.
  // Stored as SubMesh because MFEM's CreateFromBoundary may return SubMesh-by-value.
  std::unique_ptr<mfem::SubMesh> iface_mesh_A;
  std::unique_ptr<mfem::SubMesh> iface_mesh_B;
};

struct Plane
{
  // Plane defined by: n · x = d
  // Requirements for this first implementation:
  // - n is size 3
  // - parent mesh is 3D
  mfem::Vector n; // size 3
  double d = 0.0;
};

// Extract the shared interface between two tagged subdomains by selecting the
// boundary faces of each submesh that lie on a plane (within tolerance).
//
// Requirements (for this first implementation):
// - parent mesh is 3D
// - elements are tagged with attributes attrA and attrB
// - the interface is planar and aligned with element faces
InterfaceExtraction
extract_planar_interface_from_subdomains(mfem::Mesh& parent,
                                        int attrA,
                                        int attrB,
                                        const Plane& plane,
                                        double tol = 1e-12);

} // namespace gsheet3d