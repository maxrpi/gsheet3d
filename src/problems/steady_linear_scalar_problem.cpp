#include <memory>
#include "gsheet3d/problems/steady_linear_scalar_problem.hpp"
#include "gsheet3d/bc/marker_utils.hpp"

namespace gsheet3d
{

SteadyLinearScalarProblem::SteadyLinearScalarProblem(ScalarField& temperature)
  : T_(temperature)
{
}

void SteadyLinearScalarProblem::AddTerm(const BulkDiffusionTerm& term)
{
  terms_.push_back(&term);
}

void SteadyLinearScalarProblem::AddEssentialBC(const ScalarEssentialBC& bc)
{
  essential_bcs_.push_back(bc);
}

void SteadyLinearScalarProblem::AddNaturalBC(const ScalarNaturalBC& bc)
{
  natural_bcs_.push_back(bc);
}

void SteadyLinearScalarProblem::AddConvectiveBC(const ScalarConvectiveBC& bc)
{
  convective_bcs_.push_back(bc);
}

void SteadyLinearScalarProblem::Assemble()
{
  AssembleForms();
  BuildEssentialTrueDofs();
}

void SteadyLinearScalarProblem::AssembleForms()
{
  assembly_coefficients_.clear(); // In case of multiple calls to AssembleForms()

  a_ = std::make_unique<mfem::BilinearForm>(&T_.FESpace());
  b_ = std::make_unique<mfem::LinearForm>(&T_.FESpace());

  for (const auto* term : terms_)
  {
    term->AddBilinearFormIntegrators(*a_);
    term->AddLinearFormIntegrators(*b_);
  }

  for (const auto& bc : natural_bcs_)
  {
    MFEM_VERIFY(bc.value != nullptr, "ScalarNaturalBC.value must not be null.");
    auto marker = std::make_unique<mfem::Array<int>(MakeBoundaryMarker(T_.Mesh(), bc.attributes));
    assembly_markers_.push_back(std::move(marker));
    b_->AddBoundaryIntegrator(new mfem::BoundaryLFIntegrator(*bc.value), marker);
  }

  for (const auto& bc : convective_bcs_)
  {
    MFEM_VERIFY(bc.h != nullptr, "ScalarConvectiveBC.h must not be null.");
    MFEM_VERIFY(bc.T_inf != nullptr, "ScalarConvectiveBC.T_inf must not be null.");

    auto marker = std::make_unique<mfem::Array<int>(MakeBoundaryMarker(T_.Mesh(), bc.attributes));
    assembly_markers_.push_back(std::move(marker));
    a_->AddBoundaryIntegrator(new mfem::MassIntegrator(*bc.h), marker);
    auto h_Tinf = std::make_unique<mfem::ProductCoefficient>(*bc.h, *bc.T_inf);
    b_->AddBoundaryIntegrator(new mfem::BoundaryLFIntegrator(*h_Tinf), marker);
    assembly_coefficients_.push_back(std::move(h_Tinf));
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
    mfem::Array<int> marker = MakeBoundaryMarker(T_.Mesh(), bc.attributes);
    for (int i = 0; i < ess_bdr.Size(); ++i) {
      ess_bdr[i] = ess_bdr[i] || marker[i];
    }
  }

  T_.FESpace().GetEssentialTrueDofs(ess_bdr, ess_tdof_list_);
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
    mfem::Array<int> marker = MakeBoundaryMarker(T_.Mesh(), bc.attributes);
    T_.X().ProjectBdrCoefficient(*bc.value, marker);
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