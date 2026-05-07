#pragma once

#include "gsheet3d/app/model/simulation_context.hpp"

namespace gsheet3d::app
{

class OutputWriter
{
public:
  static void Write(const SimulationContext& ctx);

private:
  static void WriteRequestedFields(const SimulationContext& ctx);
  static void WriteDerivedFields(const SimulationContext& ctx);
};

} // namespace gsheet3d::app