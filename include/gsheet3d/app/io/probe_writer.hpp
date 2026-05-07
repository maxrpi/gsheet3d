#pragma once

#include "gsheet3d/app/model/simulation_context.hpp"

namespace gsheet3d::app
{

class ProbeWriter
{
public:
  static void Write(const SimulationContext& ctx);
};

} // namespace gsheet3d::app