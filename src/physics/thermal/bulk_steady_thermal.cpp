#include "gsheet3d/physics/thermal/bulk_steady_thermal.hpp"

#include <stdexcept>

namespace gsheet3d::thermal {

BulkSteadyThermalResult
solve_bulk_steady_thermal(mfem::Mesh& mesh,
                          const BulkSteadyThermalConfig& cfg,
                          const mfem::Array<int>& bdr_z0,
                          const mfem::Array<int>& bdr_z1)
{
  if (mesh.Dimension() != 3)
    throw std::runtime_error("solve_bulk_steady_thermal: expected 3D mesh.");

  auto* fec = new mfem::H1_FECollection(cfg.order, mesh.Dimension());
  auto* fes = new mfem::FiniteElementSpace(&mesh, fec);

  mfem::GridFunction T(fes);
  T = 0.0;

  // Essential boundary markers
  const int nbdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> z0_marker(nbdr_attr_max);
  mfem::Array<int> z1_marker(nbdr_attr_max);
  mfem::Array<int> ess_bdr(nbdr_attr_max);
  z0_marker = 0; z1_marker = 0; ess_bdr = 0;

  for (int i = 0; i < bdr_z0.Size(); ++i) { z0_marker[bdr_z0[i]-1] = 1; ess_bdr[bdr_z0[i]-1] = 1; }
  for (int i = 0; i < bdr_z1.Size(); ++i) { z1_marker[bdr_z1[i]-1] = 1; ess_bdr[bdr_z1[i]-1] = 1; }

  mfem::Array<int> ess_tdof_list;
  fes->GetEssentialTrueDofs(ess_bdr, ess_tdof_list);

  // Bilinear form: ∫ k ∇T·∇v
  mfem::ConstantCoefficient kcoef(cfg.k);
  mfem::BilinearForm a(fes);
  a.AddDomainIntegrator(new mfem::DiffusionIntegrator(kcoef));
  a.Assemble();

  // RHS is zero
  mfem::LinearForm b(fes);
  b.Assemble();

  // Apply Dirichlet values/marker
  mfem::ConstantCoefficient T0(cfg.T0);
  mfem::ConstantCoefficient T1(cfg.T1);

  T.ProjectBdrCoefficient(T0, z0_marker);
  T.ProjectBdrCoefficient(T1, z1_marker);

  // Form linear system
  mfem::SparseMatrix A;
  mfem::Vector X, B;
  a.FormLinearSystem(ess_tdof_list, T, b, A, X, B);

  // Solve
  mfem::CGSolver cg;
  cg.SetRelTol(1e-12);
  cg.SetAbsTol(0.0);
  cg.SetMaxIter(500);
  cg.SetPrintLevel(0);

  mfem::GSSmoother M(A);
  cg.SetPreconditioner(M);
  cg.SetOperator(A);
  cg.Mult(B, X);

  // Recover solution
  a.RecoverFEMSolution(X, b, T);

  // Return result (note: fec/fes are leaked here; we’ll clean ownership next)
  BulkSteadyThermalResult out{std::move(T), fes};
  return out;
}

} // namespace gsheet3d::thermal
