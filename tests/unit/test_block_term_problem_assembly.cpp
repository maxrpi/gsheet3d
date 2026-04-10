#include <memory>
#include <vector>
#include <cmath>

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include "mfem.hpp"

#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/problems/steady_block_vector_problem.hpp"
#include "gsheet3d/terms/bulk_sheet_penalty_term.hpp"
#include "gsheet3d/terms/bulk_elasticity_term.hpp"
#include "gsheet3d/terms/membrane_elasticity_term.hpp"

namespace
{

double MaxAbsEntry(const mfem::DenseMatrix& M)
{
  double max_abs = 0.0;
  for (int i = 0; i < M.Height(); ++i)
  {
    for (int j = 0; j < M.Width(); ++j)
    {
      max_abs = std::max(max_abs, std::abs(M(i, j)));
    }
  }
  return max_abs;
}

double MaxAbsDifference(const mfem::DenseMatrix& A, const mfem::DenseMatrix& B)
{
  REQUIRE(A.Height() == B.Height());
  REQUIRE(A.Width() == B.Width());

  double max_abs = 0.0;
  for (int i = 0; i < A.Height(); ++i)
  {
    for (int j = 0; j < A.Width(); ++j)
    {
      max_abs = std::max(max_abs, std::abs(A(i, j) - B(i, j)));
    }
  }
  return max_abs;
}

double MaxAbsDifference(const mfem::Vector& a, const mfem::Vector& b)
{
  REQUIRE(a.Size() == b.Size());

  double max_abs = 0.0;
  for (int i = 0; i < a.Size(); ++i)
  {
    max_abs = std::max(max_abs, std::abs(a(i) - b(i)));
  }
  return max_abs;
}

mfem::DenseMatrix SparseToDense(const mfem::SparseMatrix& A)
{
  mfem::DenseMatrix M;
  A.ToDenseMatrix(M);
  return M;
}

mfem::Array<int> MakeOffsets(int n0, int n1)
{
  mfem::Array<int> offsets(3);
  offsets[0] = 0;
  offsets[1] = n0;
  offsets[2] = n0 + n1;
  return offsets;
}

void EliminateEssentialTDofsFromMonolithicMatrix(
    mfem::SparseMatrix& A,
    mfem::Vector& B,
    gsheet3d::VectorField& field,
    const mfem::Array<int>& ess_tdofs,
    int offset)
{
  mfem::Vector x_true;
  field.X().GetTrueDofs(x_true);

  for (int i = 0; i < ess_tdofs.Size(); ++i)
  {
    const int tdof = ess_tdofs[i];
    const int gdof = offset + tdof;
    A.EliminateRowCol(gdof, x_true(tdof), B);
  }
}

} // namespace

TEST_CASE("SteadyBlockVectorProblem block term reproduces standalone BulkSheetPenaltyTerm assembly",
          "[block][penalty][sheet][problem]")
{
  auto mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(2, 2, 1,
                                  mfem::Element::HEXAHEDRON,
                                  1.0, 1.0, 0.2));

  constexpr int order = 1;
  constexpr int vdim  = 3;
  const double gamma = 7.5;

  auto planes = gsheet3d::find_cartesian_boundary_planes(*mesh, 1.0e-6);
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(*mesh, planes.zmax.attrs);

  REQUIRE(sheet);

  gsheet3d::VectorField bulk_u("bulk_u", *mesh, order, vdim);
  gsheet3d::VectorField sheet_u("sheet_u", sheet->Mesh(), order, vdim);

  SECTION("assembled monolithic operator matches direct four-block assembly")
  {
    gsheet3d::BulkSheetPenaltyTerm direct_penalty(*sheet, gamma);

    const int nb = bulk_u.FESpace().GetVSize();
    const int ns = sheet_u.FESpace().GetVSize();

    auto A_bb = std::make_unique<mfem::SparseMatrix>(nb, nb);
    auto A_bs = std::make_unique<mfem::SparseMatrix>(nb, ns);
    auto A_sb = std::make_unique<mfem::SparseMatrix>(ns, nb);
    auto A_ss = std::make_unique<mfem::SparseMatrix>(ns, ns);

    direct_penalty.Assemble(bulk_u.FESpace(),
                            sheet_u.FESpace(),
                            *A_bb, *A_bs, *A_sb, *A_ss);

    A_bb->Finalize();
    A_bs->Finalize();
    A_sb->Finalize();
    A_ss->Finalize();

    mfem::Array<int> direct_offsets = MakeOffsets(nb, ns);
    mfem::BlockMatrix direct_block_A(direct_offsets);
    direct_block_A.SetBlock(0, 0, A_bb.get());
    direct_block_A.SetBlock(0, 1, A_bs.get());
    direct_block_A.SetBlock(1, 0, A_sb.get());
    direct_block_A.SetBlock(1, 1, A_ss.get());

    std::unique_ptr<mfem::SparseMatrix> A_direct(direct_block_A.CreateMonolithic());

    std::vector<gsheet3d::VectorField*> fields{&bulk_u, &sheet_u};
    gsheet3d::SteadyBlockVectorProblem problem(fields);

    gsheet3d::BulkSheetPenaltyTerm problem_penalty(*sheet, 0, 1, gamma);
    problem.AddBlockTerm(problem_penalty);
    problem.Assemble();

    const mfem::SparseMatrix& A_problem = problem.Matrix();

    REQUIRE(A_problem.Height() == A_direct->Height());
    REQUIRE(A_problem.Width()  == A_direct->Width());

    const mfem::DenseMatrix Md = SparseToDense(*A_direct);
    const mfem::DenseMatrix Mp = SparseToDense(A_problem);

    CHECK(MaxAbsEntry(Md) > 0.0);
    CHECK(MaxAbsEntry(Mp) > 0.0);

    CHECK(MaxAbsDifference(Md, Mp) == Catch::Approx(0.0).margin(1e-12));
  }

  SECTION("assembled monolithic operator is symmetric")
  {
    std::vector<gsheet3d::VectorField*> fields{&bulk_u, &sheet_u};
    gsheet3d::SteadyBlockVectorProblem problem(fields);

    gsheet3d::BulkSheetPenaltyTerm problem_penalty(*sheet, 0, 1, gamma);
    problem.AddBlockTerm(problem_penalty);
    problem.Assemble();

    const mfem::SparseMatrix& A_problem = problem.Matrix();
    const mfem::DenseMatrix M = SparseToDense(A_problem);

    REQUIRE(M.Height() == M.Width());

    double max_asym = 0.0;
    for (int i = 0; i < M.Height(); ++i)
    {
      for (int j = 0; j < M.Width(); ++j)
      {
        max_asym = std::max(max_asym, std::abs(M(i, j) - M(j, i)));
      }
    }

    CHECK(max_asym == Catch::Approx(0.0).margin(1e-12));
  }

  SECTION("essential BC on bulk field produces correct reduced matrix and RHS")
  {
    std::vector<gsheet3d::VectorField*> fields{&bulk_u, &sheet_u};
    gsheet3d::SteadyBlockVectorProblem problem(fields);

    gsheet3d::BulkSheetPenaltyTerm problem_penalty(*sheet, 0, 1, gamma);
    problem.AddBlockTerm(problem_penalty);

    mfem::Vector bulk_bc_vec(vdim);
    bulk_bc_vec = 0.0;
    bulk_bc_vec(0) = 1.25;

    mfem::VectorConstantCoefficient bulk_bc_coeff(bulk_bc_vec);
    gsheet3d::VectorEssentialBC bulk_bc(bulk_u.Mesh(), planes.zmax.attrs, &bulk_bc_coeff);

    problem.AddEssentialBC(0, bulk_bc);
    problem.Assemble();

    const mfem::SparseMatrix& A_problem = problem.Matrix();
    const mfem::Vector& B_problem = problem.RHS();

    // Direct reference assembly in true-dof space
    bulk_u.X().ProjectBdrCoefficient(bulk_bc_coeff, bulk_bc.marker);

    gsheet3d::BulkSheetPenaltyTerm direct_penalty(*sheet, gamma);

    const int nb = bulk_u.FESpace().GetTrueVSize();
    const int ns = sheet_u.FESpace().GetTrueVSize();

    auto A_bb = std::make_unique<mfem::SparseMatrix>(nb, nb);
    auto A_bs = std::make_unique<mfem::SparseMatrix>(nb, ns);
    auto A_sb = std::make_unique<mfem::SparseMatrix>(ns, nb);
    auto A_ss = std::make_unique<mfem::SparseMatrix>(ns, ns);

    direct_penalty.Assemble(bulk_u.FESpace(),
                            sheet_u.FESpace(),
                            *A_bb, *A_bs, *A_sb, *A_ss);

    A_bb->Finalize();
    A_bs->Finalize();
    A_sb->Finalize();
    A_ss->Finalize();

    mfem::Array<int> offsets = MakeOffsets(nb, ns);
    mfem::BlockMatrix direct_block_A(offsets);
    direct_block_A.SetBlock(0, 0, A_bb.get());
    direct_block_A.SetBlock(0, 1, A_bs.get());
    direct_block_A.SetBlock(1, 0, A_sb.get());
    direct_block_A.SetBlock(1, 1, A_ss.get());

    std::unique_ptr<mfem::SparseMatrix> A_direct(direct_block_A.CreateMonolithic());

    mfem::Vector B_direct(nb + ns);
    B_direct = 0.0;

    mfem::Array<int> bulk_ess_tdofs;
    bulk_u.FESpace().GetEssentialTrueDofs(bulk_bc.marker, bulk_ess_tdofs);

    EliminateEssentialTDofsFromMonolithicMatrix(*A_direct, B_direct, bulk_u, bulk_ess_tdofs, 0);

    REQUIRE(A_problem.Height() == A_direct->Height());
    REQUIRE(A_problem.Width()  == A_direct->Width());
    REQUIRE(B_problem.Size()   == B_direct.Size());

    const mfem::DenseMatrix Md = SparseToDense(*A_direct);
    const mfem::DenseMatrix Mp = SparseToDense(A_problem);

    CHECK(MaxAbsDifference(Md, Mp) == Catch::Approx(0.0).margin(1e-12));
    CHECK(MaxAbsDifference(B_direct, B_problem) == Catch::Approx(0.0).margin(1e-12));
  }

    SECTION("solve with bulk essential BC and block penalty produces finite nontrivial fields")
    {
      std::vector<gsheet3d::VectorField*> fields{&bulk_u, &sheet_u};
      gsheet3d::SteadyBlockVectorProblem problem(fields);

      const double E  = 1000.0;
      const double nu = 0.25;

      mfem::ConstantCoefficient lambda(E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)));
      mfem::ConstantCoefficient mu(E / (2.0 * (1.0 + nu)));
      gsheet3d::BulkElasticityTerm bulk_elasticity(lambda, mu);
      gsheet3d::MembraneElasticityTerm sheet_elasticity(lambda, mu);

      problem.AddTerm(0, bulk_elasticity);
      problem.AddTerm(1, sheet_elasticity);

      gsheet3d::BulkSheetPenaltyTerm problem_penalty(*sheet, 0, 1, gamma);
      problem.AddBlockTerm(problem_penalty);

      mfem::Vector bulk_bc_vec(vdim);
      bulk_bc_vec = 0.0;
      bulk_bc_vec(0) = 0.25;
      bulk_bc_vec(1) = -0.10;
      bulk_bc_vec(2) = 0.05;

      mfem::VectorConstantCoefficient bulk_bc_coeff(bulk_bc_vec);
      gsheet3d::VectorEssentialBC bulk_bc(bulk_u.Mesh(), planes.zmax.attrs, &bulk_bc_coeff);
      problem.AddEssentialBC(0, bulk_bc);

      gsheet3d::SteadyBlockVectorProblem::SolverOptions opts;
      opts.max_iter = 500;
      opts.rel_tol = 1.0e-12;
      opts.abs_tol = 1.0e-20;
      opts.print_level = 0;
      opts.use_gmres = false;

      problem.SetSolverOptions(opts);
      problem.Assemble();
      problem.Solve();

      const double bulk_norm  = bulk_u.X().Norml2();
      const double sheet_norm = sheet_u.X().Norml2();

      INFO("bulk_norm = " << bulk_norm);
      INFO("sheet_norm = " << sheet_norm);

      REQUIRE(std::isfinite(bulk_norm));
      REQUIRE(std::isfinite(sheet_norm));

      REQUIRE(bulk_norm > 0.0);
      REQUIRE(sheet_norm > 0.0);
  }
}