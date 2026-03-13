#include <memory>

#include "gsheet3d/problems/steady_linear_vector_problem.hpp"

namespace gsheet3d
{

SteadyLinearVectorProblem::SteadyLinearVectorProblem(VectorField& displacement)
  : u_(displacement)
{
}

void SteadyLinearVectorProblem::AddTerm(const VectorLinearTerm& term)
{
  terms_.push_back(&term);
  InvalidateAssembledForms();
}

void SteadyLinearVectorProblem::AddEssentialBC(const VectorEssentialBC& bc)
{
  essential_bcs_.push_back(bc);
  InvalidateAssembledForms();
}

void SteadyLinearVectorProblem::Assemble()
{
  AssembleForms();
  BuildEssentialTrueDofs();
}

void SteadyLinearVectorProblem::InvalidateAssembledForms(){
  a_.reset();
  b_.reset();
  ess_tdof_list_.SetSize(0);
}

void SteadyLinearVectorProblem::AssembleForms()
{
  a_ = std::make_unique<mfem::BilinearForm>(&u_.FESpace());
  b_ = std::make_unique<mfem::LinearForm>(&u_.FESpace());

  for (auto* term : terms_)
  {
    term->AddBilinearFormIntegrators(*a_);
    term->AddLinearFormIntegrators(*b_);
  }

  a_->Assemble();
  b_->Assemble();
}

void SteadyLinearVectorProblem::BuildEssentialTrueDofs()
{
  mfem::Array<int> ess_bdr(u_.Mesh().bdr_attributes.Max());
  ess_bdr = 0;

  for (const auto& bc : essential_bcs_)
  {
    for (int i = 0; i < ess_bdr.Size(); ++i)
    {
      ess_bdr[i] = ess_bdr[i] || bc.marker[i];
    }
  }

  u_.FESpace().GetEssentialTrueDofs(ess_bdr, ess_tdof_list_);
}

void SteadyLinearVectorProblem::Solve()
{
  if (!a_ || !b_)
  {
    Assemble();
  }

  for (const auto& bc : essential_bcs_)
  {
    MFEM_VERIFY(bc.value != nullptr, "VectorEssentialBC.value must not be null.");
    u_.X().ProjectBdrCoefficient(*bc.value, bc.marker);
  }

  mfem::OperatorPtr A;
  mfem::Vector X, B;

  a_->FormLinearSystem(ess_tdof_list_, u_.X(), *b_, A, X, B);

  auto& A_spmat = dynamic_cast<mfem::SparseMatrix&>(*A);
  mfem::GSSmoother M(A_spmat);
  mfem::PCG(*A, M, B, X, print_level_, max_iter_, rel_tol_, abs_tol_);

  a_->RecoverFEMSolution(X, *b_, u_.X());
}

} // namespace gsheet3d