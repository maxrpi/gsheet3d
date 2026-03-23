#pragma once

#include <memory>
#include <vector>

#include "mfem.hpp"

#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/problems/problem.hpp"
#include "gsheet3d/terms/linear_term.hpp"
#include "gsheet3d/terms/vector_mixed_linear_term.hpp"
#include "gsheet3d/terms/block_coupling_term.hpp"

namespace gsheet3d
{

class SteadyBlockVectorProblem : public Problem
{
public:
  struct SolverOptions
  {
    int max_iter = 500;
    double rel_tol = 1.0e-12;
    double abs_tol = 0.0;
    int print_level = 0;
    bool use_gmres = false;
  };

  explicit SteadyBlockVectorProblem(const std::vector<VectorField*>& fields);

  void AddTerm(int field_idx, const VectorLinearTerm& term);
  void AddOffDiagonalTerm(int test_field_idx,
                          int trial_field_idx,
                          const VectorMixedLinearTerm& term);
  void AddBlockTerm(const BlockCouplingTerm& term);

  void AddEssentialBC(int field_idx, const VectorEssentialBC& bc);
  void AddNaturalBC(int field_idx, const VectorNaturalBC& bc);

  void SetSolverOptions(const SolverOptions& opts);

  void Assemble() override;
  void Solve() override;

  [[nodiscard]] int NumFields() const { return static_cast<int>(fields_.size()); }
  [[nodiscard]] const mfem::Array<int>& TrueOffsets() const { return true_offsets_; }

  // Accessors
  [[nodiscard]] const mfem::SparseMatrix& Matrix() const
  {
    MFEM_VERIFY(A_ != nullptr, "Monolithic matrix has not been assembled.");
    return *A_;
  }
  [[nodiscard]] const mfem::Vector& RHS() const { return B_; }
  [[nodiscard]] const mfem::Vector& SolutionVector() const { return X_; }

private:
  struct TermEntry
  {
    int field_idx;
    const VectorLinearTerm* term;
  };

  struct BlockTermEntry { const BlockCouplingTerm* term = nullptr; };

  struct OffDiagonalTermEntry
  {
    int test_field_idx; // destination field
    int trial_field_idx; // Source field
    const VectorMixedLinearTerm* term;
  };

  struct EssentialBCEntry
  {
    int field_idx;
    const VectorEssentialBC* bc;
  };

  struct NaturalBCEntry
  {
    int field_idx;
    const VectorNaturalBC* bc;
  };

  void ValidateFieldIndex(int field_idx) const;
  void BuildTrueOffsets();
  void BuildFieldForms();
  void AssembleForms();
  void FormFieldSystems();
  void FormOffDiagonalSystems();
  void BuildMonolithicSystem();
  void RecoverFieldSolutions();


  std::vector<VectorField*> fields_;

  std::vector<TermEntry> diagonal_terms_;
  std::vector<OffDiagonalTermEntry> off_diagonal_terms_;
  std::vector<BlockTermEntry> block_terms_;
  std::vector<EssentialBCEntry> essential_bcs_;
  std::vector<NaturalBCEntry> natural_bcs_;

  SolverOptions solver_opts_;

  // Assembled FE forms on each field
  std::vector<std::unique_ptr<mfem::BilinearForm>> bilinear_forms_;
  std::vector<std::vector<std::unique_ptr<mfem::MixedBilinearForm>>> mixed_forms_;
  std::vector<std::unique_ptr<mfem::LinearForm>> linear_forms_;
  std::vector<mfem::Array<int>> ess_tdof_lists_;

  // True-dof linear systems formed from each field form
  std::vector<std::unique_ptr<mfem::SparseMatrix>> system_mats_;
  std::vector<std::unique_ptr<mfem::Vector>> system_Xs_;
  std::vector<std::unique_ptr<mfem::Vector>> system_Bs_;
  std::vector<std::vector<mfem::OperatorHandle>> mixed_mats_;
  std::vector<std::vector<std::unique_ptr<mfem::SparseMatrix>>> block_term_blocks_;

  // Monolithic packed system
  mfem::Array<int> true_offsets_;
  std::unique_ptr<mfem::SparseMatrix> A_;
  mfem::Vector X_;
  mfem::Vector B_;

  void InitializeBlockTermBlocks();
  void AssembleBlockTerms();
  void ApplyEssentialEliminationToBlockTermMatrix(mfem::SparseMatrix& A_bt,
                                                mfem::Vector& B_bt) const;
  bool assembled_ = false;
};

} // namespace gsheet3d