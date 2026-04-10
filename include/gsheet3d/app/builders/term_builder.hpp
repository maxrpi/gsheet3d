#pragma once

#include "gsheet3d/app/model/simulation_context.hpp"

namespace gsheet3d::app
{

class TermBuilder
{
public:
  struct Options
  {
    bool build_bulk_mechanics = true;
    bool build_sheet_mechanics = true;
    bool build_bulk_thermal_strain = true;
    bool build_sheet_thermal_strain = true;
    bool build_mechanical_coupling = true;
  };

  static void Build(SimulationContext& ctx);
  static void Build(SimulationContext& ctx, const Options& opts);

private:
  static void BuildBulkTerms(SimulationContext& ctx, const Options& opts);
  static void BuildSheetTerms(SimulationContext& ctx, const Options& opts);
  static void BuildCouplingTerms(SimulationContext& ctx, const Options& opts);
};

} // namespace gsheet3d::app