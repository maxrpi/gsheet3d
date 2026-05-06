#pragma once

#include "gsheet3d/app/model/simulation_context.hpp"

namespace gsheet3d::app
{

class FieldBuilder
{
public:
  struct Options
  {
    int scalar_order = 2;
    int vector_order = 2;
    int displacement_vdim = 3;

    bool build_temperature_fields = true;
    bool build_displacement_fields = true;

    // For the current app slice, temperature is a prescribed uniform field.
    bool initialize_temperature_fields = true;
  };

  static void Build(SimulationContext& ctx);
  static void Build(SimulationContext& ctx, const Options& opts);

private:
  static void BuildBulkFields(SimulationContext& ctx, const Options& opts);
  static void BuildSheetFields(SimulationContext& ctx, const Options& opts);

  static double BulkInitialTemperature(const SimulationContext& ctx);
  static double SheetInitialTemperature(const SimulationContext& ctx,
                                        const SheetConfig& sheet_cfg);
};

} // namespace gsheet3d::app