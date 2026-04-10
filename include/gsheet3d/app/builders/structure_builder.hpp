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
  static void BuildSheets(SimulationContext& ctx);

  static double TotalThickness(const StructureConfig& structure);
  static void CheckConsistentInPlaneSize(const StructureConfig& structure);
};

} // namespace gsheet3d::app