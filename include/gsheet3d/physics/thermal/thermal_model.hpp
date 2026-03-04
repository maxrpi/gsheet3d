#pragma once
#include "mfem.hpp"

namespace gsheet3d {

class BulkThermalModel
{
public:
  BulkThermalModel(mfem::Mesh& mesh, int order);

  void set_conductivity(double k);
  void set_dirichlet_bc(int boundary_attr, double value);

  void assemble();
  void solve();

  mfem::GridFunction& temperature();

private:
  mfem::Mesh& mesh_;
  int order_;

  std::unique_ptr<mfem::H1_FECollection> fec_;
  std::unique_ptr<mfem::FiniteElementSpace> fes_;
  std::unique_ptr<mfem::GridFunction> T_;

  std::unique_ptr<mfem::BilinearForm> a_;
  std::unique_ptr<mfem::LinearForm> b_;

  mfem::Array<int> ess_bdr_;
  double k_ = 1.0;
};

}