#pragma once

#include <memory>
#include <vector>

#include "mfem.hpp"

#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/problems/problem.hpp"
#include "gsheet3d/terms/bulk_diffusion_term.hpp"

namespace gsheet3d
{

class SteadyLinearScalarProblem : public Problem
{
public:
  explicit SteadyLinearScalarProblem(ScalarField& temperature);

  void AddTerm(const BulkDiffusionTerm& term);

  void AddEssentialBC(const ScalarEssentialBC& bc);
  void AddNaturalBC(const ScalarNaturalBC& bc);
  void AddConvectiveBC(const ScalarConvectiveBC& bc);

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

  ScalarField& T_;

  std::vector<const BulkDiffusionTerm*> terms_;
  std::vector<ScalarEssentialBC> essential_bcs_;
  std::vector<ScalarNaturalBC> natural_bcs_;
  std::vector<ScalarConvectiveBC> convective_bcs_;

  std::unique_ptr<mfem::BilinearForm> a_;
  std::unique_ptr<mfem::LinearForm> b_;
  std::vector<std::unique_ptr<mfem::Coefficient>> assembly_coefficients_;
  std::vector<std::unique_ptr<mfem::Coefficient>> assembly_markers_;

  mfem::Array<int> ess_tdof_list_;

  double rel_tol_ = 1e-12;
  double abs_tol_ = 0.0;
  int max_iter_ = 500;
  int print_level_ = 0;
};

} // namespace gsheet3d