#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <mfem.hpp>

#include "gsheet3d/mesh/interface_extractor.hpp"

using namespace gsheet3d;

TEST_CASE("Planar interface extraction on split Cartesian box")
{
  const int nx = 4;
  const int ny = 3;
  const int nz = 6;

  const double Lx = 1.0;
  const double Ly = 2.0;
  const double Lz = 3.0;

  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
      nx, ny, nz,
      mfem::Element::HEXAHEDRON,
      Lx, Ly, Lz);

  REQUIRE(mesh.Dimension() == 3);

  const double z_split = 0.5 * Lz;

  // Tag elements by centroid z
  for (int i = 0; i < mesh.GetNE(); ++i)
  {
    mfem::Element* el = mesh.GetElement(i);

    mfem::Vector c(3);
    mesh.GetElementCenter(i, c);

    if (c[2] < z_split)
      el->SetAttribute(1);
    else
      el->SetAttribute(2);
  }

  Plane plane;
  plane.n.SetSize(3);
  plane.n = 0.0;
  plane.n[2] = 1.0;   // z-direction
  plane.d = z_split;  // z = z_split

  auto result = extract_planar_interface_from_subdomains(
      mesh, 1, 2, plane, 1e-12);

  REQUIRE(result.subA);
  REQUIRE(result.subB);
  REQUIRE(result.iface_mesh_A);
  REQUIRE(result.iface_mesh_B);

  REQUIRE(result.subA->Dimension() == 3);
  REQUIRE(result.subB->Dimension() == 3);

  REQUIRE(result.iface_mesh_A->Dimension() == 2);
  REQUIRE(result.iface_mesh_B->Dimension() == 2);

  // For a clean Cartesian split, interface should be nx * ny quads
  const int expected_faces = nx * ny;

  REQUIRE(result.iface_mesh_A->GetNE() == expected_faces);
  REQUIRE(result.iface_mesh_B->GetNE() == expected_faces);

  // Optional: check area ~ Lx * Ly
  double area = 0.0;
  for (int i = 0; i < result.iface_mesh_A->GetNE(); ++i)
  {
    area += result.iface_mesh_A->GetElementVolume(i);
  }

  REQUIRE(area == Catch::Approx(Lx * Ly).margin(1e-10));
}