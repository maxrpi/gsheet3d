#pragma once

#include <memory>
#include <vector>

#include "mfem.hpp"

#include "gsheet3d/problems/problem.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/bc/bc.hpp"

namespace gsheet3d
{

struct BlockVectorTerm
{
  virtual ~BlockVectorTerm() = default;

  virtual void AddDiagonalIntegrators(mfem::BilinearForm& a00,
                                      mfem::BilinearForm& a11) const = 0;

  virtual void AddOffDiagonalIntegrators(mfem::MixedBilinearForm& a01,
                                         mfem::MixedBilinearForm& a10) const = 0;
};

class SteadyBlockVectorProblem : public Problem
{
public:
  SteadyBlockVectorProblem(VectorField& u0, VectorField& u1);

  void AddTerm(const BlockVectorTerm& term);

  void AddEssentialBC0(const VectorEssentialBC& bc);
  void AddEssentialBC1(const VectorEssentialBC& bc);

  void SetRelTol(double rtol) { rel_tol_ = rtol; }
  void SetAbsTol(double atol) { abs_tol_ = atol; }
  void SetMaxIter(int max_iter) { max_iter_ = max_iter; }
  void SetPrintLevel(int print_level) { print_level_ = print_level; }

  void Assemble() override;
  void Solve() override;

  const mfem::Array<int>& EssentialTrueDofs0() const { return ess_tdof_list_0_; }
  const mfem::Array<int>& EssentialTrueDofs1() const { return ess_tdof_list_1_; }

private:
  void BuildBlockOffsets();
  void AssembleForms();
  void BuildEssentialTrueDofs();
  void FormLinearSystem();

  VectorField& u0_;
  VectorField& u1_;

  std::vector<const BlockVectorTerm*> terms_;
  std::vector<VectorEssentialBC> essential_bcs_0_;
  std::vector<VectorEssentialBC> essential_bcs_1_;

  std::unique_ptr<mfem::BilinearForm> a00_;
  std::unique_ptr<mfem::BilinearForm> a11_;
  std::unique_ptr<mfem::MixedBilinearForm> a01_;
  std::unique_ptr<mfem::MixedBilinearForm> a10_;

  mfem::Array<int> ess_tdof_list_0_;
  mfem::Array<int> ess_tdof_list_1_;
  mfem::Array<int> block_offsets_;

  std::unique_ptr<mfem::SparseMatrix> A00_;
  std::unique_ptr<mfem::SparseMatrix> A11_;
  std::unique_ptr<mfem::SparseMatrix> A01_;
  std::unique_ptr<mfem::SparseMatrix> A10_;

  std::unique_ptr<mfem::BlockOperator> A_;
  std::unique_ptr<mfem::BlockVector> X_;
  std::unique_ptr<mfem::BlockVector> B_;

  double rel_tol_ = 1e-12;
  double abs_tol_ = 0.0;
  int max_iter_ = 500;
  int print_level_ = 0;
};

} // namespace gsheet3d