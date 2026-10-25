#pragma once

#include <cmath>
#include <stdexcept>
#include "mfem.hpp"

namespace gsheet3d
{

struct InterfaceDiagnostics
{
  mfem::Vector jump = mfem::Vector(3);
  mfem::Vector traction = mfem::Vector(3);
  double normal_jump = 0.0;
  double tangential_jump = 0.0;
  double normal_traction = 0.0;
  double tangential_traction = 0.0;
  double energy_density = 0.0;
};

inline InterfaceDiagnostics EvaluateInterfaceDiagnostics(
    const mfem::Vector& jump, const mfem::Vector& normal,
    double kt, double kn)
{
  if (jump.Size() != 3 || normal.Size() != 3 ||
      !(normal.Norml2() > 0.0) ||
      !std::isfinite(kt) || !std::isfinite(kn) || kt <= 0.0 || kn <= 0.0)
  {
    throw std::runtime_error("Invalid interface diagnostic inputs.");
  }

  mfem::Vector n(normal);
  n /= n.Norml2();
  InterfaceDiagnostics result;
  result.jump = jump;
  result.normal_jump = jump * n;
  mfem::Vector tangent(jump);
  tangent.Add(-result.normal_jump, n);
  result.tangential_jump = tangent.Norml2();
  result.normal_traction = kn * result.normal_jump;
  result.tangential_traction = kt * result.tangential_jump;
  result.traction = tangent;
  result.traction *= kt;
  result.traction.Add(result.normal_traction, n);
  result.energy_density = 0.5 * (jump * result.traction);
  return result;
}

} // namespace gsheet3d
