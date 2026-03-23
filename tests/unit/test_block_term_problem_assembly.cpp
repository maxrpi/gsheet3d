#include <memory>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include "mfem.hpp"

#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/problems/steady_block_vector_problem.hpp"
#include "gsheet3d/terms/bulk_sheet_penalty_term.hpp"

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

} // namespace

TEST_CASE("SteadyBlockVectorProblem block term reproduces standalone BulkSheetPenaltyTerm assembly",
          "[block][penalty][sheet][problem]")
{
  // Simple bulk mesh with a top boundary sheet.
  //
  // Adjust the EmbeddedSheet construction below if your constructor signature
  // differs. The intent is:
  //   - parent mesh = 3D bulk mesh
  //   - sheet mesh  = extracted top boundary submesh
  //
  auto mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(2, 2, 1,
                                  mfem::Element::HEXAHEDRON,
                                  1.0, 1.0, 0.2));

  constexpr int order = 1;
  constexpr int vdim  = 3;
  double gamma = 7.5;

  // In MFEM's default Cartesian 3D boundary numbering, top is usually one of
  // the six boundary attributes. If your test mesh uses a different attribute
  // layout, change this accordingly.
  mfem::Array<int> top_attr(1);
  top_attr[0] = 6;

  
  auto planes = gsheet3d::find_cartesian_boundary_planes(*mesh, 1.0e-6);
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(*mesh, planes.zmax.attrs);

  REQUIRE(sheet);


  gsheet3d::VectorField bulk_u("bulk_u", *mesh, order, vdim);
  gsheet3d::VectorField sheet_u("sheet_u", sheet->Mesh(), order, vdim);

  SECTION("assembled monolithic operator matches direct four-block assembly")
  {
    // -------------------------------------------------------------------------
    // Path A: standalone direct assembly into the four blocks
    // -------------------------------------------------------------------------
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

    // -------------------------------------------------------------------------
    // Path B: problem assembly through AddBlockTerm(...)
    // -------------------------------------------------------------------------
    std::vector<gsheet3d::VectorField*> fields{&bulk_u, &sheet_u};
    gsheet3d::SteadyBlockVectorProblem problem(fields);

    gsheet3d::BulkSheetPenaltyTerm problem_penalty(*sheet, 0, 1, gamma);
    problem.AddBlockTerm(problem_penalty);
    problem.Assemble();

    // Requires a const accessor on the problem:
    //
    //   const mfem::SparseMatrix& Matrix() const;
    //
    // returning the assembled monolithic operator.
    const mfem::SparseMatrix& A_problem = problem.Matrix();

    // -------------------------------------------------------------------------
    // Compare
    // -------------------------------------------------------------------------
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
}