#pragma once

#include <memory>
#include <vector>

#include "mfem.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/terms/linear_term.hpp"

namespace gsheet3d
{

class SteadyLinearVectorProblem
{
public:
  explicit SteadyLinearVectorProblem(VectorField& displacement);

  void AddTerm(const VectorLinearTerm& term);

  void AddEssentialBC(const VectorEssentialBC& bc);

  void Assemble();
  void AssembleForms();
  void BuildEssentialTrueDofs();
  void Solve();

  void SetPrintLevel(int print_level) { print_level_ = print_level; }
  void SetMaxIter(int max_iter) { max_iter_ = max_iter; }
  void SetRelTol(double rel_tol) { rel_tol_ = rel_tol; }
  void SetAbsTol(double abs_tol) { abs_tol_ = abs_tol; }

private:
  VectorField& u_;

  std::vector<const VectorLinearTerm*> terms_;
  std::vector<VectorEssentialBC> essential_bcs_;
  void InvalidateAssembledForms();

  std::unique_ptr<mfem::BilinearForm> a_;
  std::unique_ptr<mfem::LinearForm> b_;
  mfem::Array<int> ess_tdof_list_;

  int print_level_ = -1;
  int max_iter_ = 500;
  double rel_tol_ = 1e-12;
  double abs_tol_ = 0.0;
};

} // namespace gsheet3d