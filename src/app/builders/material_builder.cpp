#include "gsheet3d/app/builders/material_builder.hpp"

namespace gsheet3d::app
{

void MaterialBuilder::Build(SimulationContext& ctx)
{
  ctx.materials.Load(ctx.config.materials);
}

} // namespace gsheet3d::app