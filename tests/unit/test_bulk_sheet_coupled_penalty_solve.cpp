#include <catch2/catch_test_macros.hpp>

#include "mfem.hpp"

#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/problems/steady_linear_vector_problem.hpp"
#include "gsheet3d/terms/bulk_elasticity_term.hpp"
#include "gsheet3d/terms/membrane_elasticity_term.hpp"
#include "gsheet3d/terms/bulk_sheet_penalty_term.hpp"
#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/trace_transfer.hpp"
#include "gsheet3d/utilities/data_utils.hpp"

using namespace gsheet3d;

namespace
{

void AccumulateSparseMatrix(const mfem::SparseMatrix& src,
                            mfem::SparseMatrix& dst,
                            double scale = 1.0)
{
  for (int i = 0; i < src.Height(); ++i)
  {
    for (mfem::SparseMatrix::RowIterator it = src.BeginRow(i);
         it != src.EndRow(i); ++it)
    {
      dst.Add(i, it.Column(), scale * it.Value());
    }
  }
}

mfem::SparseMatrix MakeSum(const mfem::SparseMatrix& A,
                           const mfem::SparseMatrix& B)
{
  MFEM_VERIFY(A.Height() == B.Height(), "Matrix height mismatch in MakeSum.");
  MFEM_VERIFY(A.Width()  == B.Width(),  "Matrix width mismatch in MakeSum.");

  mfem::SparseMatrix C(A.Height(), A.Width());
  AccumulateSparseMatrix(A, C, 1.0);
  AccumulateSparseMatrix(B, C, 1.0);
  C.Finalize();
  return C;
}

} // namespace

TEST_CASE("Coupled bulk-sheet solve reproduces affine trace with bulk eliminated",
          "[terms][bulk-sheet][penalty][coupled][solve]")
{
  const int nx = 4;
  const int ny = 5;
  const int nz = 3;
  const int order = 2;
  const double penalty = 1.0e4;

  mfem::Mesh bulk_mesh = mfem::Mesh::MakeCartesian3D(
      nx, ny, nz,
      mfem::Element::HEXAHEDRON,
      1.0, 1.0, 1.0);

  // --------------------------------------------------
  // exact affine displacement
  // --------------------------------------------------
  auto u_exact = [](const mfem::Vector& x, mfem::Vector& u)
  {
    u.SetSize(3);
    u(0) = 1.0 + 2.0 * x(0);
    u(1) = -3.0 + 1.0 * x(1);
    u(2) = 4.0 - 1.0 * x(2);
  };

  mfem::VectorFunctionCoefficient u_exact_coeff(3, u_exact);

  auto planes = gsheet3d::find_cartesian_boundary_planes(bulk_mesh, 1.0e-10);
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(bulk_mesh, planes.zmax.attrs);

  REQUIRE(sheet);
  REQUIRE(sheet->Mesh().Dimension() == 2);

  // --------------------------------------------------
  // fields
  // --------------------------------------------------
  VectorField u_bulk("u_bulk", bulk_mesh, order);
  VectorField u_sheet("u_sheet", sheet->Mesh(), order);
  VectorField u_sheet_ref("u_sheet_ref", sheet->Mesh(), order);

  // --------------------------------------------------
  // bulk solve using existing problem infrastructure
  // --------------------------------------------------
  const double E_bulk  = 1000.0;
  const double nu_bulk = 0.25;

  mfem::ConstantCoefficient lambda_bulk(
      E_bulk * nu_bulk / ((1.0 + nu_bulk) * (1.0 - 2.0 * nu_bulk)));
  mfem::ConstantCoefficient mu_bulk(
      E_bulk / (2.0 * (1.0 + nu_bulk)));

  BulkElasticityTerm bulk_elasticity(lambda_bulk, mu_bulk);

  mfem::Array<int> all_bulk_boundaries = gsheet3d::UnionArrays({
      planes.xmin.attrs, planes.xmax.attrs,
      planes.ymin.attrs, planes.ymax.attrs,
      planes.zmin.attrs, planes.zmax.attrs
  });

  VectorEssentialBC dbc_bulk(bulk_mesh, all_bulk_boundaries, &u_exact_coeff);

  SteadyLinearVectorProblem bulk_problem(u_bulk);
  bulk_problem.AddTerm(bulk_elasticity);
  bulk_problem.AddEssentialBC(dbc_bulk);
  bulk_problem.Assemble();
  bulk_problem.SetRelTol(1e-20);
  bulk_problem.SetMaxIter(2000);
  bulk_problem.Solve();

  const double bulk_err = u_bulk.X().ComputeL2Error(u_exact_coeff);
  INFO("bulk_err = " << bulk_err);
  REQUIRE(bulk_err < 1e-8);

  // exact traced reference for later comparison
  TransferParentToBoundarySubMesh(*sheet, u_bulk.X(), u_sheet_ref.X());

  // --------------------------------------------------
  // sheet operator: membrane elasticity
  // --------------------------------------------------
  const double E_sheet  = 1000.0;
  const double nu_sheet = 0.25;

  mfem::ConstantCoefficient lambda_sheet(
      E_sheet * nu_sheet / ((1.0 + nu_sheet) * (1.0 - 2.0 * nu_sheet)));
  mfem::ConstantCoefficient mu_sheet(
      E_sheet / (2.0 * (1.0 + nu_sheet)));

  MembraneElasticityTerm sheet_elasticity(lambda_sheet, mu_sheet);

  mfem::BilinearForm a_sheet(&u_sheet.FESpace());
  sheet_elasticity.AddToBilinearForm(a_sheet); // adapt if your API name differs
  a_sheet.Assemble();
  a_sheet.Finalize();

  mfem::SparseMatrix K_sheet(a_sheet.SpMat());

  // --------------------------------------------------
  // penalty coupling blocks
  // --------------------------------------------------
  mfem::SparseMatrix C_bb(u_bulk.FESpace().GetVSize(),
                          u_bulk.FESpace().GetVSize());
  mfem::SparseMatrix C_bs(u_bulk.FESpace().GetVSize(),
                          u_sheet.FESpace().GetVSize());
  mfem::SparseMatrix C_sb(u_sheet.FESpace().GetVSize(),
                          u_bulk.FESpace().GetVSize());
  mfem::SparseMatrix C_ss(u_sheet.FESpace().GetVSize(),
                          u_sheet.FESpace().GetVSize());

  BulkSheetPenaltyTerm penalty_term(*sheet, penalty);
  penalty_term.Assemble(u_bulk.FESpace(), u_sheet.FESpace(),
                        C_bb, C_bs, C_sb, C_ss);

  C_bb.Finalize();
  C_bs.Finalize();
  C_sb.Finalize();
  C_ss.Finalize();

  // --------------------------------------------------
  // bulk-eliminated coupled sheet solve:
  //
  //   (K_sheet + C_ss) u_sheet = - C_sb u_bulk
  //
  // This is the coupled problem with the bulk unknowns prescribed/eliminated.
  // --------------------------------------------------
  mfem::SparseMatrix A_sheet = MakeSum(K_sheet, C_ss);

  mfem::Vector rhs(u_sheet.FESpace().GetVSize());
  rhs = 0.0;

  mfem::Vector ub(u_bulk.X().Size());
  ub = u_bulk.X();

  mfem::Vector coupling_rhs(rhs.Size());
  C_sb.Mult(ub, coupling_rhs);
  coupling_rhs *= -1.0;
  rhs += coupling_rhs;

  u_sheet.X() = 0.0;

  mfem::GSSmoother M(A_sheet);
  mfem::CGSolver cg;
  cg.SetRelTol(1e-12);
  cg.SetAbsTol(1e-14);
  cg.SetMaxIter(2000);
  cg.SetPrintLevel(0);
  cg.SetOperator(A_sheet);
  cg.SetPreconditioner(M);
  cg.Mult(rhs, u_sheet.X());

  // --------------------------------------------------
  // diagnostics
  // --------------------------------------------------
  mfem::Vector residual(rhs.Size());
  A_sheet.Mult(u_sheet.X(), residual);
  residual -= rhs;

  const double residual_norm = residual.Norml2();

  mfem::Vector diff(u_sheet.X().Size());
  diff = u_sheet.X();
  diff -= u_sheet_ref.X();

  const double trace_diff = diff.Norml2();

  mfem::VectorFunctionCoefficient u_exact_sheet(3, u_exact);
  const double sheet_err = u_sheet.X().ComputeL2Error(u_exact_sheet);

  INFO("residual_norm = " << residual_norm);
  INFO("trace_diff    = " << trace_diff);
  INFO("sheet_err     = " << sheet_err);

  REQUIRE(residual_norm < 1e-8);
  REQUIRE(trace_diff    < 1e-6);
  REQUIRE(sheet_err     < 1e-6);
}