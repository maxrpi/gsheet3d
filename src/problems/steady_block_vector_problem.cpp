#include "gsheet3d/problems/steady_block_vector_problem.hpp"
#include "gsheet3d/bc/marker_utils.hpp"

#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace gsheet3d
{

SteadyBlockVectorProblem::SteadyBlockVectorProblem(
    const std::vector<VectorField*>& fields)
  : fields_(fields)
{
  if (fields_.empty())
  {
    throw std::runtime_error("SteadyBlockVectorProblem requires at least one field.");
  }

  for (std::size_t i = 0; i < fields_.size(); ++i)
  {
    if (fields_[i] == nullptr)
    {
      std::ostringstream oss;
      oss << "Null VectorField* at index " << i << ".";
      throw std::runtime_error(oss.str());
    }
  }
}

void SteadyBlockVectorProblem::SetSolverOptions(const SolverOptions& opts)
{
  solver_opts_ = opts;
}

void SteadyBlockVectorProblem::ValidateFieldIndex(int field_idx) const
{
  if (field_idx < 0 || field_idx >= static_cast<int>(fields_.size()))
  {
    std::ostringstream oss;
    oss << "Field index " << field_idx
        << " out of range for " << fields_.size() << " fields.";
    throw std::out_of_range(oss.str());
  }
}

void SteadyBlockVectorProblem::AddTerm(int field_idx, const VectorLinearTerm& term)
{
  ValidateFieldIndex(field_idx);
  diagonal_terms_.push_back({field_idx, &term});
}

void SteadyBlockVectorProblem::AddOffDiagonalTerm(int test_field_idx, int trial_field_idx, const VectorMixedLinearTerm& mixed_term)
{
  ValidateFieldIndex(test_field_idx);
  ValidateFieldIndex(trial_field_idx);
  off_diagonal_terms_.push_back({test_field_idx, trial_field_idx, &mixed_term});
}

void SteadyBlockVectorProblem::AddBlockTerm(const BlockCouplingTerm& term)
{
  block_terms_.push_back({&term});
}

void SteadyBlockVectorProblem::AddEssentialBC(int field_idx, const VectorEssentialBC& bc)
{
  ValidateFieldIndex(field_idx);
  essential_bcs_.push_back({field_idx, &bc});
}

void SteadyBlockVectorProblem::AddNaturalBC(int field_idx, const VectorNaturalBC& bc)
{
  ValidateFieldIndex(field_idx);
  natural_bcs_.push_back({field_idx, &bc});
}

void SteadyBlockVectorProblem::InitializeBlockTermBlocks()
{
  const int n = static_cast<int>(fields_.size());

  block_term_blocks_.clear();
  block_term_blocks_.resize(n);
  for (int i = 0; i < n; ++i)
  {
    block_term_blocks_[i].resize(n);
  }

  for (int test = 0; test < n; ++test)
  {
    const int test_size = system_Bs_[test]->Size();

    for (int trial = 0; trial < n; ++trial)
    {
      const int trial_size = system_Xs_[trial]->Size();
      block_term_blocks_[test][trial] =
          std::make_unique<mfem::SparseMatrix>(test_size, trial_size);
    }
  }
}

void SteadyBlockVectorProblem::ApplyEssentialEliminationToBlockTermMatrix(
    mfem::SparseMatrix& A_bt,
    mfem::Vector& B_bt) const
{
  B_bt.SetSize(true_offsets_.Last());
  B_bt = 0.0;

  for (int field = 0; field < static_cast<int>(fields_.size()); ++field)
  {
    mfem::Vector x_true;
    fields_[field]->X().GetTrueDofs(x_true);

    MFEM_VERIFY(x_true.Size() == fields_[field]->FESpace().GetTrueVSize(),
                "True dof vector has unexpected size.");

    for (int k = 0; k < ess_tdof_lists_[field].Size(); ++k)
    {
      const int tdof = ess_tdof_lists_[field][k];
      const int global_tdof = true_offsets_[field] + tdof;

      MFEM_VERIFY(tdof >= 0 && tdof < x_true.Size(),
                  "Essential tdof index out of range.");

      // Zero row/column contribution from this block-term matrix and push the
      // prescribed-value contribution into B_bt. We keep diagonal contribution
      // at zero here because the main field systems already carry the BC
      // enforcement structure.
      A_bt.EliminateRowCol(global_tdof, x_true(tdof), B_bt);
    }
  }
}


void SteadyBlockVectorProblem::BuildTrueOffsets()
{
  true_offsets_.SetSize(static_cast<int>(fields_.size()) + 1);
  true_offsets_[0] = 0;

  for (int i = 0; i < static_cast<int>(fields_.size()); ++i)
  {
    MFEM_VERIFY(system_Xs_[i] != nullptr, "Field system has not been formed.");

    const int true_size = fields_[i]->FESpace().GetTrueVSize();
    MFEM_VERIFY(system_Xs_[i]->Size() == true_size,
                "Reduced system size does not match field true size.");

    true_offsets_[i + 1] = true_offsets_[i] + true_size;
  }
}

void SteadyBlockVectorProblem::BuildFieldForms()
{
  const int n = static_cast<int>(fields_.size());

  bilinear_forms_.clear();
  mixed_forms_.clear();
  linear_forms_.clear();
  mixed_mats_.clear();
  ess_tdof_lists_.clear();

  system_mats_.clear();
  system_Xs_.clear();
  system_Bs_.clear();

  bilinear_forms_.resize(n);
  linear_forms_.resize(n);
  ess_tdof_lists_.resize(n);
  mixed_mats_.resize(n);
  mixed_forms_.resize(n);
  for (int i = 0; i < n; ++i){
    mixed_forms_[i].resize(n);
    mixed_mats_[i].resize(n);
  }

  system_mats_.resize(n);
  system_Xs_.resize(n);
  system_Bs_.resize(n);

  for (int i = 0; i < n; ++i)
  {
    bilinear_forms_[i] = std::make_unique<mfem::BilinearForm>(&fields_[i]->FESpace());
    linear_forms_[i]   = std::make_unique<mfem::LinearForm>(&fields_[i]->FESpace());
  }
}

void SteadyBlockVectorProblem::AssembleForms()
{
  BuildFieldForms();

  for (const auto& entry : diagonal_terms_)
  {
    entry.term->AddBilinearFormIntegrators(*bilinear_forms_[entry.field_idx]);
    entry.term->AddLinearFormIntegrators(*linear_forms_[entry.field_idx]);
  }

  for (const auto& entry : natural_bcs_)
  {
    auto marker = gsheet3d::MakeBoundaryMarker(fields_[entry.field_idx]->Mesh(),
                                               entry.bc->attributes);

    linear_forms_[entry.field_idx]->AddBoundaryIntegrator(
        new mfem::VectorBoundaryLFIntegrator(*entry.bc->value),
        marker);
  }

  for (auto& a : bilinear_forms_)
  {
    a->Assemble();
  }
  for (auto& b : linear_forms_)
  {
    b->Assemble();
  }


  for (const auto& entry : off_diagonal_terms_)
  {
    const int test_idx  = entry.test_field_idx;
    const int trial_idx = entry.trial_field_idx;

    if (!mixed_forms_[test_idx][trial_idx])
    {
      mixed_forms_[test_idx][trial_idx] =
        std::make_unique<mfem::MixedBilinearForm>(
          &fields_[trial_idx]->FESpace(),
          &fields_[test_idx]->FESpace());
    }

    entry.term->AddMixedBilinearFormIntegrators(*mixed_forms_[test_idx][trial_idx]);
  }
  
  /**/ 
  int n = static_cast<int>(fields_.size());
  for (int test = 0; test < n; ++test)
    for (int trial = 0; trial < n; ++trial)
      if (mixed_forms_[test][trial])
        mixed_forms_[test][trial]->Assemble();
  /**/
  /*
   for (const auto& entry : off_diagonal_terms_)
    mixed_forms_[entry.test_field_idx][entry.trial_field_idx]->Assemble();
  */

  for (const auto& entry : essential_bcs_)
  {
    auto marker = gsheet3d::MakeBoundaryMarker(fields_[entry.field_idx]->Mesh(),
                                               entry.bc->attributes);

    mfem::Array<int> tdofs;
    fields_[entry.field_idx]->FESpace().GetEssentialTrueDofs(marker, tdofs);

    std::set<int> merged(ess_tdof_lists_[entry.field_idx].begin(),
                         ess_tdof_lists_[entry.field_idx].end());

    for (int i = 0; i < tdofs.Size(); ++i)
    {
      merged.insert(tdofs[i]);
    }

    ess_tdof_lists_[entry.field_idx].SetSize(static_cast<int>(merged.size()));
    int c = 0;
    for (int tdof : merged)
    {
      ess_tdof_lists_[entry.field_idx][c++] = tdof;
    }
  }
}

void SteadyBlockVectorProblem::AssembleBlockTerms()
{
  const int n = static_cast<int>(fields_.size());

  std::vector<std::vector<mfem::SparseMatrix*>> blocks(n);
  for (int i = 0; i < n; ++i)
  {
    blocks[i].resize(n, nullptr);
    for (int j = 0; j < n; ++j)
    {
      blocks[i][j] = block_term_blocks_[i][j].get();
    }
  }

  for (const auto& entry : block_terms_)
  {
    MFEM_VERIFY(entry.term != nullptr, "Null BlockCouplingTerm pointer.");
    entry.term->AssembleBlockSystem(fields_, blocks);
  }

  for (int i = 0; i < n; ++i)
  {
    for (int j = 0; j < n; ++j)
    {
      MFEM_VERIFY(block_term_blocks_[i][j] != nullptr, "Null block term block.");
      block_term_blocks_[i][j]->Finalize();
    }
  }
}

void SteadyBlockVectorProblem::FormOffDiagonalSystems()
{
  const int n = static_cast<int>(fields_.size());

  for (int test = 0; test < n; ++test)
  {
    for (int trial = 0; trial < n; ++trial)
    {
      if (!mixed_forms_[test][trial])
      {
        continue;
      }

      MFEM_VERIFY(system_Xs_[trial] != nullptr,
                  "Trial reduced vector must exist before forming mixed systems.");
      MFEM_VERIFY(system_Bs_[test] != nullptr,
                  "Test reduced RHS must exist before forming mixed systems.");

      mfem::Vector test_rhs_fes(fields_[test]->FESpace().GetVSize());
      test_rhs_fes = 0.0;

      mfem::Vector Btmp;

      mixed_forms_[test][trial]->FormRectangularLinearSystem(
          ess_tdof_lists_[trial],
          ess_tdof_lists_[test],
          fields_[trial]->X(),
          test_rhs_fes,
          mixed_mats_[test][trial], // this is the operator handle to fill
          *system_Xs_[trial],
          Btmp);

      MFEM_VERIFY(Btmp.Size() == system_Bs_[test]->Size(),
                  "Off-diagonal RHS contribution has wrong size.");
      (*system_Bs_[test]) += Btmp;
    }
  }
}

void SteadyBlockVectorProblem::BuildMonolithicSystem()
{
  const int n = static_cast<int>(fields_.size());

  // --------------------------------------------------------------------------
  // Main operator from diagonal + mixed terms
  // --------------------------------------------------------------------------
  mfem::BlockMatrix block_A(true_offsets_);

  for (int i = 0; i < n; ++i)
  {
    MFEM_VERIFY(system_mats_[i] != nullptr, "Field system matrix is null.");
    block_A.SetBlock(i, i, system_mats_[i].get());
  }

  for (int test = 0; test < n; ++test)
  {
    for (int trial = 0; trial < n; ++trial)
    {
      if (test == trial)
      {
        continue;
      }

      if (auto* sp = dynamic_cast<mfem::SparseMatrix*>(mixed_mats_[test][trial].Ptr()))
      {
        block_A.SetBlock(test, trial, sp);
      }
    }
  }

  std::unique_ptr<mfem::SparseMatrix> A_main(block_A.CreateMonolithic());

  mfem::Vector B_main(true_offsets_.Last());
  B_main = 0.0;

  for (int i = 0; i < n; ++i)
  {
    mfem::Vector bview(B_main.GetData() + true_offsets_[i],
                       true_offsets_[i + 1] - true_offsets_[i]);
    bview = *system_Bs_[i];
  }

  if (!block_terms_.empty())
  {
    InitializeBlockTermBlocks();
    AssembleBlockTerms();

    mfem::BlockMatrix block_term_A(true_offsets_);
    for (int test = 0; test < n; ++test)
    {
      for (int trial = 0; trial < n; ++trial)
      {
        block_term_A.SetBlock(test, trial, block_term_blocks_[test][trial].get());
      }
    }

    std::unique_ptr<mfem::SparseMatrix> A_bt(block_term_A.CreateMonolithic());

    mfem::Vector B_bt;
    ApplyEssentialEliminationToBlockTermMatrix(*A_bt, B_bt);

    mfem::SparseMatrix* A_sum = mfem::Add(1.0, *A_main, 1.0, *A_bt);
    A_.reset(A_sum);

    B_.SetSize(true_offsets_.Last());
    B_ = B_main;
    B_ += B_bt;
  }
  else
  {
    A_ = std::move(A_main);

    B_.SetSize(true_offsets_.Last());
    B_ = B_main;
  }

  X_.SetSize(true_offsets_.Last());
  X_ = 0.0;

  for (int i = 0; i < n; ++i)
  {
    mfem::Vector xview(X_.GetData() + true_offsets_[i],
                       true_offsets_[i + 1] - true_offsets_[i]);
    xview = *system_Xs_[i];
  }
}

void SteadyBlockVectorProblem::FormFieldSystems()
{
  const int n = static_cast<int>(fields_.size());

  for (const auto& entry : essential_bcs_)
  {
    auto marker = gsheet3d::MakeBoundaryMarker(fields_[entry.field_idx]->Mesh(),
                                               entry.bc->attributes);

    fields_[entry.field_idx]->X().ProjectBdrCoefficient(*entry.bc->value, marker);
  }

  for (int i = 0; i < n; ++i)
  {
    system_mats_[i] = std::make_unique<mfem::SparseMatrix>();
    system_Xs_[i]   = std::make_unique<mfem::Vector>();
    system_Bs_[i]   = std::make_unique<mfem::Vector>();

    bilinear_forms_[i]->FormLinearSystem(
        ess_tdof_lists_[i],
        fields_[i]->X(),
        *linear_forms_[i],
        *system_mats_[i],
        *system_Xs_[i],
        *system_Bs_[i]);
  }
}

void SteadyBlockVectorProblem::Assemble()
{
  AssembleForms();
  FormFieldSystems();
  FormOffDiagonalSystems();
  BuildTrueOffsets();
  BuildMonolithicSystem();
  assembled_ = true;
}


void SteadyBlockVectorProblem::RecoverFieldSolutions()
{
  for (int i = 0; i < static_cast<int>(fields_.size()); ++i)
  {
    mfem::Vector xview(X_.GetData() + true_offsets_[i],
                       true_offsets_[i + 1] - true_offsets_[i]);

    *system_Xs_[i] = xview;

    bilinear_forms_[i]->RecoverFEMSolution(
        *system_Xs_[i],
        *linear_forms_[i],
        fields_[i]->X());
  }
}


void SteadyBlockVectorProblem::Solve()
{
  if (!assembled_)
  {
    Assemble();
  }

  if (solver_opts_.use_gmres)
  {
    mfem::GSSmoother M(*A_);
    mfem::GMRESSolver solver;
    solver.SetOperator(*A_);
    solver.SetPreconditioner(M);
    solver.SetRelTol(solver_opts_.rel_tol);
    solver.SetAbsTol(solver_opts_.abs_tol);
    solver.SetMaxIter(solver_opts_.max_iter);
    solver.SetPrintLevel(solver_opts_.print_level);
    solver.Mult(B_, X_);
  }
  else
  {
    mfem::GSSmoother M(*A_);
    mfem::PCG(*A_, M, B_, X_,
              solver_opts_.print_level,
              solver_opts_.max_iter,
              solver_opts_.rel_tol,
              solver_opts_.abs_tol);
  }

  RecoverFieldSolutions();
}


} // namespace gsheet3d