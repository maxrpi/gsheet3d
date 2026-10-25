#include <catch2/catch_test_macros.hpp>
#include <cmath>

#include "mfem.hpp"

#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/mesh/boundary_sheet.hpp"
#include "gsheet3d/terms/bulk_sheet_penalty_term.hpp"
#include "gsheet3d/mesh/trace_transfer.hpp"

#include "gsheet3d/utilities/interface_diagnostics.hpp"

using namespace gsheet3d;

TEST_CASE("Interface diagnostics resolve rotated normal and tangential jump",
          "[terms][bulk-sheet][diagnostics]")
{
  mfem::Vector jump(3), normal(3);
  jump(0) = 3.0; jump(1) = 1.0; jump(2) = 2.0;
  normal(0) = 1.0; normal(1) = 1.0; normal(2) = 0.0;
  const auto d = EvaluateInterfaceDiagnostics(jump, normal, 2.0, 7.0);
  CHECK(std::abs(d.normal_jump - 2.0*std::sqrt(2.0)) < 1.0e-12);
  CHECK(std::abs(d.tangential_jump - std::sqrt(6.0)) < 1.0e-12);
  CHECK(std::abs(d.traction(0) - 16.0) < 1.0e-12);
  CHECK(std::abs(d.traction(1) - 12.0) < 1.0e-12);
  CHECK(std::abs(d.traction(2) - 4.0) < 1.0e-12);
  CHECK(std::abs(d.energy_density - 34.0) < 1.0e-12);
  normal *= -1.0;
  const auto reversed = EvaluateInterfaceDiagnostics(jump, normal, 2.0, 7.0);
  CHECK(std::abs(reversed.normal_jump + d.normal_jump) < 1.0e-12);
  CHECK(std::abs(reversed.normal_traction + d.normal_traction) < 1.0e-12);
  CHECK(std::abs(reversed.energy_density - d.energy_density) < 1.0e-12);
  for (int i = 0; i < 3; ++i)
    CHECK(std::abs(reversed.traction(i) - d.traction(i)) < 1.0e-12);
}

namespace
{

double FrobeniusNormDiffTranspose(const mfem::SparseMatrix& A,
                                  const mfem::SparseMatrix& B)
{
  MFEM_VERIFY(A.Height() == B.Width(), "Dimension mismatch.");
  MFEM_VERIFY(A.Width()  == B.Height(), "Dimension mismatch.");

  double sum = 0.0;

  for (int i = 0; i < A.Height(); ++i)
  {
    for (int j = 0; j < A.Width(); ++j)
    {
      const double dij = A(i, j) - B(j, i);
      sum += dij * dij;
    }
  }

  return std::sqrt(sum);
}

} // namespace

TEST_CASE("BulkSheetPenaltyTerm assembles symmetric coupled blocks",
          "[terms][bulk-sheet][penalty][assembly]")
{
  constexpr int nx = 3;
  constexpr int ny = 4;
  constexpr int nz = 2;
  constexpr int order = 2;
  constexpr double penalty = 10.0;

  mfem::Mesh bulk_mesh =
      mfem::Mesh::MakeCartesian3D(nx, ny, nz,
                                  mfem::Element::HEXAHEDRON,
                                  1.0, 1.0, 1.0);

  auto planes = find_cartesian_boundary_planes(bulk_mesh);
  auto sheet = MakeBoundarySheet(bulk_mesh, planes.zmax.attrs);

  REQUIRE(sheet);
  REQUIRE(sheet->Mesh().Dimension() == 2);

  VectorField u_bulk("u_bulk", bulk_mesh, order);
  VectorField u_sheet("u_sheet", sheet->Mesh(), order);

  mfem::SparseMatrix A_bb(u_bulk.FESpace().GetVSize(),
                          u_bulk.FESpace().GetVSize());
  mfem::SparseMatrix A_bs(u_bulk.FESpace().GetVSize(),
                          u_sheet.FESpace().GetVSize());
  mfem::SparseMatrix A_sb(u_sheet.FESpace().GetVSize(),
                          u_bulk.FESpace().GetVSize());
  mfem::SparseMatrix A_ss(u_sheet.FESpace().GetVSize(),
                          u_sheet.FESpace().GetVSize());

  BulkSheetPenaltyTerm term(*sheet, penalty);
  term.Assemble(u_bulk.FESpace(), u_sheet.FESpace(),
                A_bb, A_bs, A_sb, A_ss);

  A_bb.Finalize();
  A_bs.Finalize();
  A_sb.Finalize();
  A_ss.Finalize();

  REQUIRE(A_bb.NumNonZeroElems() > 0);
  REQUIRE(A_bs.NumNonZeroElems() > 0);
  REQUIRE(A_sb.NumNonZeroElems() > 0);
  REQUIRE(A_ss.NumNonZeroElems() > 0);

  REQUIRE(A_bs.Height() == A_sb.Width());
  REQUIRE(A_bs.Width()  == A_sb.Height());

  const double asym = FrobeniusNormDiffTranspose(A_bs, A_sb);
  INFO("||A_bs - A_sb^T||_F = " << asym);

  REQUIRE(asym < 1.0e-12);
}


namespace
{

double QuadForm(const mfem::SparseMatrix& A, const mfem::Vector& x)
{
  mfem::Vector y(A.Height());
  A.Mult(x, y);
  return x * y;
}

} // namespace

TEST_CASE("BulkSheetPenaltyTerm has zero energy for zero displacement jump",
          "[terms][bulk-sheet][penalty][energy]")
{
  constexpr int nx = 3;
  constexpr int ny = 4;
  constexpr int nz = 2;
  constexpr int order = 2;
  constexpr double penalty = 50.0;

  mfem::Mesh bulk_mesh =
      mfem::Mesh::MakeCartesian3D(nx, ny, nz,
                                  mfem::Element::HEXAHEDRON,
                                  1.0, 1.0, 1.0);

  auto planes = find_cartesian_boundary_planes(bulk_mesh);
  auto sheet = MakeBoundarySheet(bulk_mesh, planes.zmax.attrs);

  REQUIRE(sheet);

  VectorField u_bulk("u_bulk", bulk_mesh, order);
  VectorField u_sheet("u_sheet", sheet->Mesh(), order);

  auto u_exact = [](const mfem::Vector& x, mfem::Vector& u)
  {
    u.SetSize(3);
    u(0) = 1.0 + 2.0 * x(0);
    u(1) = -3.0 + 1.0 * x(1);
    u(2) = 4.0 - 1.0 * x(2);
  };

  mfem::VectorFunctionCoefficient u_exact_coeff(3, u_exact);

  u_bulk.X().ProjectCoefficient(u_exact_coeff);
  TransferParentToBoundarySubMesh(*sheet, u_bulk.X(), u_sheet.X());

  mfem::SparseMatrix A_bb(u_bulk.FESpace().GetVSize(),
                          u_bulk.FESpace().GetVSize());
  mfem::SparseMatrix A_bs(u_bulk.FESpace().GetVSize(),
                          u_sheet.FESpace().GetVSize());
  mfem::SparseMatrix A_sb(u_sheet.FESpace().GetVSize(),
                          u_bulk.FESpace().GetVSize());
  mfem::SparseMatrix A_ss(u_sheet.FESpace().GetVSize(),
                          u_sheet.FESpace().GetVSize());

  BulkSheetPenaltyTerm term(*sheet, penalty);
  term.Assemble(u_bulk.FESpace(), u_sheet.FESpace(),
                A_bb, A_bs, A_sb, A_ss);

  A_bb.Finalize();
  A_bs.Finalize();
  A_sb.Finalize();
  A_ss.Finalize();

  mfem::Vector x_bulk(u_bulk.X().Size());
  mfem::Vector x_sheet(u_sheet.X().Size());

  x_bulk = u_bulk.X();
  x_sheet = u_sheet.X();

  const double E_bb = QuadForm(A_bb, x_bulk);
  const double E_ss = QuadForm(A_ss, x_sheet);

  mfem::Vector y_bs(A_bs.Height());
  A_bs.Mult(x_sheet, y_bs);
  const double E_bs = x_bulk * y_bs;

  mfem::Vector y_sb(A_sb.Height());
  A_sb.Mult(x_bulk, y_sb);
  const double E_sb = x_sheet * y_sb;

  const double E_total = E_bb + E_bs + E_sb + E_ss;

  INFO("E_bb    = " << E_bb);
  INFO("E_bs    = " << E_bs);
  INFO("E_sb    = " << E_sb);
  INFO("E_ss    = " << E_ss);
  INFO("E_total = " << E_total);

  REQUIRE(std::abs(E_total) < 1.0e-10);
}

TEST_CASE("BulkSheetPenaltyTerm gives positive energy for nonzero displacement jump",
          "[terms][bulk-sheet][penalty][energy]")
{
  constexpr int nx = 3;
  constexpr int ny = 4;
  constexpr int nz = 2;
  constexpr int order = 2;
  constexpr double penalty = 50.0;

  mfem::Mesh bulk_mesh =
      mfem::Mesh::MakeCartesian3D(nx, ny, nz,
                                  mfem::Element::HEXAHEDRON,
                                  1.0, 1.0, 1.0);

  auto planes = find_cartesian_boundary_planes(bulk_mesh);
  auto sheet = MakeBoundarySheet(bulk_mesh, planes.zmax.attrs);

  REQUIRE(sheet);

  VectorField u_bulk("u_bulk", bulk_mesh, order);
  VectorField u_sheet("u_sheet", sheet->Mesh(), order);

  auto u_exact = [](const mfem::Vector& x, mfem::Vector& u)
  {
    u.SetSize(3);
    u(0) = 1.0 + 2.0 * x(0);
    u(1) = -3.0 + 1.0 * x(1);
    u(2) = 4.0 - 1.0 * x(2);
  };

  mfem::VectorFunctionCoefficient u_exact_coeff(3, u_exact);

  u_bulk.X().ProjectCoefficient(u_exact_coeff);
  TransferParentToBoundarySubMesh(*sheet, u_bulk.X(), u_sheet.X());

  // Introduce a jump.
  for (int i = 0; i < u_sheet.X().Size(); i += 3)
  {
    u_sheet.X()(i) += 0.1;
  }

  mfem::SparseMatrix A_bb(u_bulk.FESpace().GetVSize(),
                          u_bulk.FESpace().GetVSize());
  mfem::SparseMatrix A_bs(u_bulk.FESpace().GetVSize(),
                          u_sheet.FESpace().GetVSize());
  mfem::SparseMatrix A_sb(u_sheet.FESpace().GetVSize(),
                          u_bulk.FESpace().GetVSize());
  mfem::SparseMatrix A_ss(u_sheet.FESpace().GetVSize(),
                          u_sheet.FESpace().GetVSize());

  BulkSheetPenaltyTerm term(*sheet, penalty);
  term.Assemble(u_bulk.FESpace(), u_sheet.FESpace(),
                A_bb, A_bs, A_sb, A_ss);

  A_bb.Finalize();
  A_bs.Finalize();
  A_sb.Finalize();
  A_ss.Finalize();

  mfem::Vector x_bulk(u_bulk.X().Size());
  mfem::Vector x_sheet(u_sheet.X().Size());

  x_bulk = u_bulk.X();
  x_sheet = u_sheet.X();

  const double E_bb = QuadForm(A_bb, x_bulk);
  const double E_ss = QuadForm(A_ss, x_sheet);

  mfem::Vector y_bs(A_bs.Height());
  A_bs.Mult(x_sheet, y_bs);
  const double E_bs = x_bulk * y_bs;

  mfem::Vector y_sb(A_sb.Height());
  A_sb.Mult(x_bulk, y_sb);
  const double E_sb = x_sheet * y_sb;

  const double E_total = E_bb + E_bs + E_sb + E_ss;

  INFO("E_total = " << E_total);

  REQUIRE(E_total > 0.0);
}
TEST_CASE("BulkSheetPenaltyTerm resolves normal and tangential jump energy",
          "[terms][bulk-sheet][penalty][energy]")
{
  auto mesh = mfem::Mesh::MakeCartesian3D(2, 2, 1,
                                         mfem::Element::HEXAHEDRON,
                                         2.0, 3.0, 1.0);
  auto planes = find_cartesian_boundary_planes(mesh);
  auto sheet = MakeBoundarySheet(mesh, planes.zmax.attrs);
  REQUIRE(sheet);
  VectorField bulk("bulk", mesh, 1);
  VectorField film("film", sheet->Mesh(), 1);

  auto energy = [&](BulkSheetPenaltyTerm& term, int component)
  {
    const int nb = bulk.FESpace().GetVSize();
    const int ns = film.FESpace().GetVSize();
    mfem::SparseMatrix bb(nb, nb), bs(nb, ns), sb(ns, nb), ss(ns, ns);
    term.Assemble(bulk.FESpace(), film.FESpace(), bb, bs, sb, ss);
    bb.Finalize();
    bs.Finalize();
    sb.Finalize();
    ss.Finalize();
    mfem::VectorFunctionCoefficient jump(3, [component](const mfem::Vector&,
                                                        mfem::Vector& u)
    {
      u.SetSize(3);
      u = 0.0;
      u(component) = 1.0;
    });
    film.X().ProjectCoefficient(jump);
    return QuadForm(ss, film.X());
  };

  BulkSheetPenaltyTerm directional(*sheet, 2.0, 7.0);
  BulkSheetPenaltyTerm isotropic(*sheet, 2.0);
  BulkSheetPenaltyTerm equal(*sheet, 2.0, 2.0);
  CHECK(std::abs(energy(directional, 0) - 12.0) < 1.0e-10);
  CHECK(std::abs(energy(directional, 1) - 12.0) < 1.0e-10);
  CHECK(std::abs(energy(directional, 2) - 42.0) < 1.0e-10);
  for (int c = 0; c < 3; ++c)
  {
    CHECK(std::abs(energy(equal, c) - energy(isotropic, c)) < 1.0e-10);
  }
}