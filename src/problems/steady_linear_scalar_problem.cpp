#include <memory>
#include "gsheet3d/problems/steady_linear_scalar_problem.hpp"
#include "gsheet3d/bc/marker_utils.hpp"

namespace gsheet3d
{

SteadyLinearScalarProblem::SteadyLinearScalarProblem(ScalarField& temperature)
  : T_(temperature)
{
}

void SteadyLinearScalarProblem::SetSolverOptions(const SteadyLinearScalarProblem::SolverOptions& opts)
{
  solver_opts_ = opts;
}

void SteadyLinearScalarProblem::AddTerm(const ScalarLinearTerm& term)
{
  terms_.push_back(&term);
  InvalidateAssembledForms();
}

void SteadyLinearScalarProblem::AddEssentialBC(const ScalarEssentialBC& bc)
{
  essential_bcs_.push_back(bc);
  InvalidateAssembledForms();
}

void SteadyLinearScalarProblem::AddNaturalBC(const ScalarNaturalBC& bc)
{
  natural_bcs_.push_back(bc);
  InvalidateAssembledForms();
}

void SteadyLinearScalarProblem::AddConvectiveBC(ScalarConvectiveBC&& bc)
{
  convective_bcs_.push_back(std::move(bc));
  InvalidateAssembledForms();
}

void SteadyLinearScalarProblem::Assemble()
{
  AssembleForms();
  BuildEssentialTrueDofs();
}

void SteadyLinearScalarProblem::AssembleForms()
{
  a_ = std::make_unique<mfem::BilinearForm>(&T_.FESpace());
  b_ = std::make_unique<mfem::LinearForm>(&T_.FESpace());

  for (auto* term : terms_)
  {
    term->AddBilinearFormIntegrators(*a_);
    term->AddLinearFormIntegrators(*b_);
  }

  for (auto& bc : natural_bcs_)
  {
    MFEM_VERIFY(bc.value != nullptr, "ScalarNaturalBC.value must not be null.");
    b_->AddBoundaryIntegrator(new mfem::BoundaryLFIntegrator(*(bc.value)), bc.marker);
  }

  for (auto& bc : convective_bcs_)
  {
    MFEM_VERIFY(bc.h != nullptr, "ScalarConvectiveBC.h must not be null.");
    MFEM_VERIFY(bc.T_inf != nullptr, "ScalarConvectiveBC.T_inf must not be null.");

    a_->AddBoundaryIntegrator(new mfem::MassIntegrator(*bc.h), bc.marker);
    b_->AddBoundaryIntegrator(new mfem::BoundaryLFIntegrator(*bc.h_Tinf), bc.marker);
  }

  a_->Assemble();
  b_->Assemble();
}

void SteadyLinearScalarProblem::BuildEssentialTrueDofs()
{
  mfem::Array<int> ess_bdr(T_.Mesh().bdr_attributes.Max());
  ess_bdr = 0;

  for (const auto& bc : essential_bcs_)
  {
    for (int i = 0; i < ess_bdr.Size(); ++i) {
      ess_bdr[i] = ess_bdr[i] || bc.marker[i];
    }
  }

  T_.FESpace().GetEssentialTrueDofs(ess_bdr, ess_tdof_list_);
}

void SteadyLinearScalarProblem::InvalidateAssembledForms(){
  a_.reset();
  b_.reset();
  ess_tdof_list_.SetSize(0);
}

void SteadyLinearScalarProblem::Solve()
{
  if (!a_ || !b_)
  {
    Assemble();
  }

  for (const auto& bc : essential_bcs_)
  {
    MFEM_VERIFY(bc.value != nullptr, "ScalarEssentialBC.value must not be null.");
    T_.X().ProjectBdrCoefficient(*bc.value, bc.marker);
  }

  mfem::OperatorPtr A;
  mfem::Vector X, B;

  a_->FormLinearSystem(ess_tdof_list_, T_.X(), *b_, A, X, B);
  auto &A_spmat = dynamic_cast<mfem::SparseMatrix &>(*A);
  mfem::GSSmoother M(A_spmat);
  mfem::PCG(*A, M, B, X, print_level_, max_iter_, rel_tol_, abs_tol_);


  a_->RecoverFEMSolution(X, *b_, T_.X());
}

} // namespace gsheet3d