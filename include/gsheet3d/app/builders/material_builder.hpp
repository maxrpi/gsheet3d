#pragma once

#include "gsheet3d/app/model/simulation_context.hpp"

namespace gsheet3d::app
{

class MaterialBuilder
{
public:
  static void Build(SimulationContext& ctx);
};

} // namespace gsheet3d::app