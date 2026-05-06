#pragma once

#include "gsheet3d/app/model/simulation_context.hpp"

namespace gsheet3d::app
{

class StructureBuilder
{
public:
  static void Build(SimulationContext& ctx);

private:
  static void BuildBulkMesh(SimulationContext& ctx);
  static void BuildGeneratedCartesianBulkMesh(SimulationContext& ctx);
  static void BuildPumiBulkMesh(SimulationContext& ctx);

  static void BuildSheets(SimulationContext& ctx);
  static void BuildBoundarySheet(SimulationContext& ctx,
                                 const SheetConfig& sheet_cfg);
  static void BuildPromotedInteriorBoundarySheet(SimulationContext& ctx,
                                                 const SheetConfig& sheet_cfg);

  static double TotalThickness(const StructureConfig& structure);
  static void CheckConsistentInPlaneSize(const StructureConfig& structure);
};

} // namespace gsheet3d::app