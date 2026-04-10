#include "gsheet3d/app/builders/field_builder.hpp"

namespace gsheet3d::app
{

void FieldBuilder::Build(SimulationContext& ctx)
{
  Build(ctx, Options{});
}

void FieldBuilder::Build(SimulationContext& ctx, const Options& opts)
{
  BuildBulkFields(ctx, opts);
  BuildSheetFields(ctx, opts);
}

void FieldBuilder::BuildBulkFields(SimulationContext& ctx, const Options& opts)
{
  mfem::Mesh& mesh = ctx.RequireBulkMesh();

  if (opts.build_displacement_fields && !ctx.fields.HasVector("bulk_displacement"))
  {
    auto field = std::make_unique<VectorField>(
        "bulk_displacement", mesh, opts.vector_order, opts.displacement_vdim);
    ctx.fields.AddVector(std::move(field));
  }

  if (opts.build_temperature_fields && !ctx.fields.HasScalar("bulk_temperature"))
  {
    auto field = std::make_unique<ScalarField>(
        "bulk_temperature", mesh, opts.scalar_order);
    ctx.fields.AddScalar(std::move(field));
  }
}

void FieldBuilder::BuildSheetFields(SimulationContext& ctx, const Options& opts)
{
  for (const auto& sheet_cfg : ctx.config.structure.sheets)
  {
    EmbeddedSheet& sheet = ctx.RequireSheet(sheet_cfg.id);

    const std::string disp_name = sheet_cfg.id + "_displacement";
    const std::string temp_name = sheet_cfg.id + "_temperature";

    if (opts.build_displacement_fields && !ctx.fields.HasVector(disp_name))
    {
      auto field = std::make_unique<VectorField>(
          disp_name, sheet.Mesh(), opts.vector_order, opts.displacement_vdim);
      ctx.fields.AddVector(std::move(field));
    }

    if (opts.build_temperature_fields && !ctx.fields.HasScalar(temp_name))
    {
      auto field = std::make_unique<ScalarField>(
          temp_name, sheet.Mesh(), opts.scalar_order);
      ctx.fields.AddScalar(std::move(field));
    }
  }
}

} // namespace gsheet3d::app