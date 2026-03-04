#pragma once

#include "mfem.hpp"

namespace gsheet3d::thermal {

struct BulkSteadyThermalConfig
{
  int order = 1;
  double k = 1.0;     // W/(m K) for now; we'll unit-ize later
  double T0 = 300.0;  // Dirichlet at z=0
  double T1 = 310.0;  // Dirichlet at z=Lz
};

struct BulkSteadyThermalResult
{
  mfem::GridFunction T;   // owns vector, references fes
  mfem::FiniteElementSpace* fes = nullptr; // non-owning, for convenience
};

// Solve diffusion on `mesh` with Dirichlet on boundary attributes in `bdr_z0` and `bdr_z1`.
BulkSteadyThermalResult
solve_bulk_steady_thermal(mfem::Mesh& mesh,
                          const BulkSteadyThermalConfig& cfg,
                          const mfem::Array<int>& bdr_z0,
                          const mfem::Array<int>& bdr_z1);

} // namespace gsheet3d::thermal