#include "gsheet3d/mesh/interior_face_boundary.hpp"

namespace gsheet3d
{
namespace
{

bool ContainsAttribute(const mfem::Array<int>& attributes, int attr)
{
  for (int i = 0; i < attributes.Size(); ++i)
  {
    if (attributes[i] == attr)
    {
      return true;
    }
  }

  return false;
}

void AddBoundaryElementForFace(mfem::Mesh& mesh,
                               int face_id,
                               int boundary_attr)
{
  mfem::Array<int> verts;
  mesh.GetFaceVertices(face_id, verts);

  const mfem::Geometry::Type geom = mesh.GetFaceGeometry(face_id);

  if (geom == mfem::Geometry::TRIANGLE)
  {
    MFEM_VERIFY(verts.Size() == 3,
                "Triangle face did not have three vertices.");

    mesh.AddBdrTriangle(verts[0], verts[1], verts[2], boundary_attr);
    return;
  }

  if (geom == mfem::Geometry::SQUARE)
  {
    MFEM_VERIFY(verts.Size() == 4,
                "Quadrilateral face did not have four vertices.");

    mesh.AddBdrQuad(verts[0], verts[1], verts[2], verts[3], boundary_attr);
    return;
  }

  MFEM_ABORT("Promoting interior faces currently supports only triangle and quadrilateral faces.");
}

} // namespace

int PromoteInteriorFacesToBoundaryElements(
    mfem::Mesh& mesh,
    const MeshFaceAttributes& face_attributes,
    const mfem::Array<int>& selected_attributes)
{
  MFEM_VERIFY(mesh.Dimension() >= 2,
              "PromoteInteriorFacesToBoundaryElements requires mesh dimension >= 2.");
  MFEM_VERIFY(face_attributes.Size() == mesh.GetNumFaces(),
              "MeshFaceAttributes size must match mesh face count.");
  MFEM_VERIFY(selected_attributes.Size() > 0,
              "PromoteInteriorFacesToBoundaryElements requires at least one selected attribute.");

  int promoted = 0;

  for (int face = 0; face < mesh.GetNumFaces(); ++face)
  {
    const int attr = face_attributes.Attribute(face);

    if (!ContainsAttribute(selected_attributes, attr))
    {
      continue;
    }

    int elem_1 = -1;
    int elem_2 = -1;
    mesh.GetFaceElements(face, &elem_1, &elem_2);

    MFEM_VERIFY(elem_1 >= 0 && elem_2 >= 0,
                "Selected face attribute refers to a non-interior face.");

    AddBoundaryElementForFace(mesh, face, attr);
    ++promoted;
  }

  MFEM_VERIFY(promoted > 0,
              "No interior faces were promoted to boundary elements.");

  // Rebuild topology/attribute metadata after appending boundary elements.
  //
  // generate_bdr=false is intentional: we already added the desired boundary
  // elements explicitly and do not want MFEM to regenerate exterior boundary
  // elements from scratch.
  mesh.FinalizeTopology(false);
  mesh.SetAttributes();
  mesh.Finalize();

  return promoted;
}

} // namespace gsheet3d