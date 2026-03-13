#include "gsheet3d/problems/steady_block_vector_problem.hpp"

namespace gsheet3d
{

SteadyBlockVectorProblem::SteadyBlockVectorProblem(VectorField& u0, VectorField& u1)
  : u0_(u0), u1_(u1)
{
}

void SteadyBlockVectorProblem::AddTerm(const BlockVectorTerm& term)
{
  terms_.push_back(&term);
}

void SteadyBlockVectorProblem::AddEssentialBC0(const VectorEssentialBC& bc)
{
  essential_bcs_0_.push_back(bc);
}

void SteadyBlockVectorProblem::AddEssentialBC1(const VectorEssentialBC& bc)
{
  essential_bcs_1_.push_back(bc);
}

void SteadyBlockVectorProblem::Assemble()
{
  BuildBlockOffsets();
  AssembleForms();
  BuildEssentialTrueDofs();
  FormLinearSystem();
}

void SteadyBlockVectorProblem::Solve()
{
  Assemble();

  mfem::BlockDiagonalPreconditioner M(block_offsets_);
  mfem::GSSmoother M0(*A00_);
  mfem::GSSmoother M1(*A11_);
  M.SetDiagonalBlock(0, &M0);
  M.SetDiagonalBlock(1, &M1);

  mfem::GMRESSolver solver;
  solver.SetOperator(*A_);
  solver.SetPreconditioner(M);
  solver.SetRelTol(rel_tol_);
  solver.SetAbsTol(abs_tol_);
  solver.SetMaxIter(max_iter_);
  solver.SetPrintLevel(print_level_);

  solver.Mult(*B_, *X_);

  u0_.X().SetFromTrueDofs(X_->GetBlock(0));
  u1_.X().SetFromTrueDofs(X_->GetBlock(1));
}

void SteadyBlockVectorProblem::BuildBlockOffsets()
{
  block_offsets_.SetSize(3);
  block_offsets_[0] = 0;
  block_offsets_[1] = u0_.FESpace().GetTrueVSize();
  block_offsets_[2] = u1_.FESpace().GetTrueVSize();
  block_offsets_.PartialSum();
}

void SteadyBlockVectorProblem::AssembleForms()
{
  a00_ = std::make_unique<mfem::BilinearForm>(&u0_.FESpace());
  a11_ = std::make_unique<mfem::BilinearForm>(&u1_.FESpace());

  a01_ = std::make_unique<mfem::MixedBilinearForm>(&u1_.FESpace(), &u0_.FESpace());
  a10_ = std::make_unique<mfem::MixedBilinearForm>(&u0_.FESpace(), &u1_.FESpace());

  for (const auto* term : terms_)
  {
    term->AddDiagonalIntegrators(*a00_, *a11_);
    term->AddOffDiagonalIntegrators(*a01_, *a10_);
  }

  a00_->Assemble();
  a11_->Assemble();
  a01_->Assemble();
  a10_->Assemble();

  a00_->Finalize();
  a11_->Finalize();
  a01_->Finalize();
  a10_->Finalize();
}

void SteadyBlockVectorProblem::BuildEssentialTrueDofs()
{
  ess_tdof_list_0_.SetSize(0);
  ess_tdof_list_1_.SetSize(0);

  for (const auto& bc : essential_bcs_0_)
  {
    mfem::Array<int> tdofs;
    u0_.FESpace().GetEssentialTrueDofs(bc.marker, tdofs);
    ess_tdof_list_0_.Append(tdofs);
  }

  for (const auto& bc : essential_bcs_1_)
  {
    mfem::Array<int> tdofs;
    u1_.FESpace().GetEssentialTrueDofs(bc.marker, tdofs);
    ess_tdof_list_1_.Append(tdofs);
  }

  ess_tdof_list_0_.Sort();
  ess_tdof_list_0_.Unique();

  ess_tdof_list_1_.Sort();
  ess_tdof_list_1_.Unique();
}

void SteadyBlockVectorProblem::FormLinearSystem()
{
  mfem::Vector x0, b0, x1, b1;
  x0.SetSize(u0_.FESpace().GetTrueVSize());
  b0.SetSize(u0_.FESpace().GetTrueVSize());
  x1.SetSize(u1_.FESpace().GetTrueVSize());
  b1.SetSize(u1_.FESpace().GetTrueVSize());

  u0_.X().GetTrueDofs(x0);
  u1_.X().GetTrueDofs(x1);
  b0 = 0.0;
  b1 = 0.0;

  A00_ = std::make_unique<mfem::SparseMatrix>();
  A11_ = std::make_unique<mfem::SparseMatrix>();
  A01_ = std::make_unique<mfem::SparseMatrix>();
  A10_ = std::make_unique<mfem::SparseMatrix>();

  a00_->FormSystemMatrix(ess_tdof_list_0_, *A00_);
  a11_->FormSystemMatrix(ess_tdof_list_1_, *A11_);

  // Off-diagonal blocks do not eliminate essential rows/cols automatically.
  *A01_ = a01_->SpMat();
  *A10_ = a10_->SpMat();

  // Zero rows in off-diagonal blocks corresponding to constrained test-space dofs.
  for (int i = 0; i < ess_tdof_list_0_.Size(); ++i)
  {
    A01_->EliminateRow(ess_tdof_list_0_[i]);
  }
  for (int i = 0; i < ess_tdof_list_1_.Size(); ++i)
  {
    A10_->EliminateRow(ess_tdof_list_1_[i]);
  }

  A_ = std::make_unique<mfem::BlockOperator>(block_offsets_);
  A_->SetBlock(0, 0, A00_.get());
  A_->SetBlock(0, 1, A01_.get());
  A_->SetBlock(1, 0, A10_.get());
  A_->SetBlock(1, 1, A11_.get());

  X_ = std::make_unique<mfem::BlockVector>(block_offsets_);
  B_ = std::make_unique<mfem::BlockVector>(block_offsets_);

  X_->GetBlock(0) = x0;
  X_->GetBlock(1) = x1;
  B_->GetBlock(0) = b0;
  B_->GetBlock(1) = b1;

  // Enforce essential true dofs strongly in RHS.
  for (int i = 0; i < ess_tdof_list_0_.Size(); ++i)
  {
    const int tdof = ess_tdof_list_0_[i];
    B_->GetBlock(0)[tdof] = x0[tdof];
  }
  for (int i = 0; i < ess_tdof_list_1_.Size(); ++i)
  {
    const int tdof = ess_tdof_list_1_[i];
    B_->GetBlock(1)[tdof] = x1[tdof];
  }
}

} // namespace gsheet3d