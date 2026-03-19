#include <catch2/catch_test_macros.hpp>

#include "mfem.hpp"

#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/problems/steady_linear_vector_problem.hpp"
#include "gsheet3d/terms/bulk_elasticity_term.hpp"
#include "gsheet3d/terms/bulk_sheet_penalty_term.hpp"
#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/trace_transfer.hpp"
#include "gsheet3d/utilities/data_utils.hpp"

using namespace gsheet3d;

TEST_CASE("BulkSheetPenaltyTerm enforces traced bulk displacement on sheet in solve",
          "[terms][bulk-sheet][penalty][solve]")
{
  const int nx = 4;
  const int ny = 5;
  const int nz = 3;
  const int order = 2;
  const double penalty = 100.0;

  mfem::Mesh bulk_mesh = mfem::Mesh::MakeCartesian3D(
      nx, ny, nz,
      mfem::Element::HEXAHEDRON,
      1.0, 1.0, 1.0);

  // --------------------------------------------------
  // bulk field: solve exact affine elasticity problem
  // --------------------------------------------------
  VectorField u_bulk("u_bulk", bulk_mesh, order);

  const double E  = 1000.0;
  const double nu = 0.25;

  mfem::ConstantCoefficient lambda(E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)));
  mfem::ConstantCoefficient mu(E / (2.0 * (1.0 + nu)));

  BulkElasticityTerm elasticity(lambda, mu);

  auto u_exact = [](const mfem::Vector& x, mfem::Vector& u)
  {
    u.SetSize(3);
    u(0) = 1.0 + 2.0 * x(0);
    u(1) = -3.0 + 1.0 * x(1);
    u(2) = 4.0 - 1.0 * x(2);
  };

  mfem::VectorFunctionCoefficient u_exact_coeff(3, u_exact);

  auto planes = gsheet3d::find_cartesian_boundary_planes(bulk_mesh, 1.0e-10);
  mfem::Array<int> all_boundaries = gsheet3d::UnionArrays({
      planes.xmin.attrs, planes.xmax.attrs,
      planes.ymin.attrs, planes.ymax.attrs,
      planes.zmin.attrs, planes.zmax.attrs
  });

  VectorEssentialBC dbc_bulk(bulk_mesh, all_boundaries, &u_exact_coeff);

  SteadyLinearVectorProblem bulk_problem(u_bulk);
  bulk_problem.AddTerm(elasticity);
  bulk_problem.AddEssentialBC(dbc_bulk);
  bulk_problem.Assemble();
  bulk_problem.SetRelTol(1e-20);
  bulk_problem.SetMaxIter(2000);
  bulk_problem.SetPrintLevel(3);
  bulk_problem.Solve();

  const double bulk_err = u_bulk.X().ComputeL2Error(u_exact_coeff);
  INFO("bulk_err = " << bulk_err);
  REQUIRE(bulk_err < 1e-8);

  // --------------------------------------------------
  // sheet extraction + exact traced reference field
  // --------------------------------------------------
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(bulk_mesh, planes.zmax.attrs);
  REQUIRE(sheet);
  REQUIRE(sheet->Mesh().Dimension() == 2);

  VectorField u_sheet("u_sheet", sheet->Mesh(), order);
  VectorField u_sheet_ref("u_sheet_ref", sheet->Mesh(), order);

  TransferParentToBoundarySubMesh(*sheet, u_bulk.X(), u_sheet_ref.X());

  // --------------------------------------------------
  // assemble penalty blocks
  // --------------------------------------------------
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

  // --------------------------------------------------
  // solve sheet-only system:
  //
  //   A_ss u_s = -A_sb u_b
  //
  // With penalty-only coupling this should reproduce the traced bulk field.
  // --------------------------------------------------
  mfem::Vector rhs(u_sheet.FESpace().GetVSize());
  mfem::Vector ub(u_bulk.FESpace().GetVSize());

  ub = u_bulk.X();

  A_sb.Mult(ub, rhs);
  rhs *= -1.0;

  u_sheet.X() = 0.0;

  mfem::GSSmoother M(A_ss);
  mfem::PCG(A_ss, M, rhs, u_sheet.X(), 3, 500, 1.0e-20, 0.0);

  // --------------------------------------------------
  // compare solved sheet field to traced reference
  // --------------------------------------------------
  mfem::Vector diff(u_sheet.X().Size());
  diff = u_sheet.X();
  diff -= u_sheet_ref.X();

  const double diff_norm = diff.Norml2();
  INFO("||u_sheet - u_sheet_ref||_2 = " << diff_norm);

  REQUIRE(diff_norm < 1.0e-8);

  // --------------------------------------------------
  // optional exact restriction check
  // --------------------------------------------------
  mfem::VectorFunctionCoefficient u_exact_sheet(3, u_exact);

  const double sheet_err = u_sheet.X().ComputeL2Error(u_exact_sheet);
  INFO("sheet_err = " << sheet_err);

  REQUIRE(sheet_err < 1e-8);
}