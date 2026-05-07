#pragma once

#include <memory>
#include <vector>

#include "mfem.hpp"

#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/problems/problem.hpp"
#include "gsheet3d/terms/linear_term.hpp"

namespace gsheet3d
{


class SteadyLinearScalarProblem : public Problem
{
public:
  explicit SteadyLinearScalarProblem(ScalarField& temperature);

  void AddTerm(const ScalarLinearTerm& term);

  void AddEssentialBC(const ScalarEssentialBC& bc);
  void AddNaturalBC(const ScalarNaturalBC& bc);
  void AddConvectiveBC(ScalarConvectiveBC&& bc); // ScalarConvectiveBC contains unique_ptr
  struct SolverOptions
  {
    int max_iter = 500;
    double rel_tol = 1.0e-12;
    double abs_tol = 0.0;
    int print_level = 0;
    bool use_gmres = false;
  };

  void SetSolverOptions(const SolverOptions& opts);
  void SetRelTol(double rtol) { rel_tol_ = rtol; }
  void SetAbsTol(double atol) { abs_tol_ = atol; }
  void SetMaxIter(int max_iter) { max_iter_ = max_iter; }
  void SetPrintLevel(int print_level) { print_level_ = print_level; }

  void Assemble() override;
  void Solve() override;

  const mfem::Array<int>& EssentialTrueDofs() const { return ess_tdof_list_; }

private:
  void AssembleForms();
  void BuildEssentialTrueDofs();
  void InvalidateAssembledForms();

  ScalarField& T_;

  std::vector<const ScalarLinearTerm*> terms_;
  std::vector<ScalarEssentialBC> essential_bcs_;
  std::vector<ScalarNaturalBC> natural_bcs_;
  std::vector<ScalarConvectiveBC> convective_bcs_;

  std::unique_ptr<mfem::BilinearForm> a_;
  std::unique_ptr<mfem::LinearForm> b_;

  mfem::Array<int> ess_tdof_list_;

  SolverOptions solver_opts_;
  double rel_tol_ = 1e-12;
  double abs_tol_ = 0.0;
  int max_iter_ = 500;
  int print_level_ = 0;
};

} // namespace gsheet3d