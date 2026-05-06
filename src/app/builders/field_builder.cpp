#include "gsheet3d/app/builders/field_builder.hpp"

#include <stdexcept>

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

  if (opts.build_displacement_fields &&
      !ctx.fields.HasVector("bulk_displacement"))
  {
    auto field = std::make_unique<VectorField>(
        "bulk_displacement", mesh, opts.vector_order, opts.displacement_vdim);
    ctx.fields.AddVector(std::move(field));
  }

  if (opts.build_temperature_fields &&
      !ctx.fields.HasScalar("bulk_temperature"))
  {
    auto field = std::make_unique<ScalarField>(
        "bulk_temperature", mesh, opts.scalar_order);

    if (opts.initialize_temperature_fields)
    {
      field->X() = BulkInitialTemperature(ctx);
    }

    ctx.fields.AddScalar(std::move(field));
  }
}

void FieldBuilder::BuildSheetFields(SimulationContext& ctx, const Options& opts)
{
  for (const auto& sheet_cfg : ctx.config.structure.sheets)
  {
    mfem::Mesh* sheet_mesh = nullptr;

    if (sheet_cfg.source.type == SheetSourceType::FaceAttributes ||
    sheet_cfg.source.type == SheetSourceType::BoundaryFace)
    {
      sheet_mesh = &ctx.RequireBoundarySheet(sheet_cfg.id).Mesh();
    }
    else
    {
      throw std::runtime_error("Unsupported sheet source type for sheet '" +
                              sheet_cfg.id + "'.");
    }

    const std::string disp_name = sheet_cfg.id + "_displacement";
    const std::string temp_name = sheet_cfg.id + "_temperature";

    if (opts.build_displacement_fields && !ctx.fields.HasVector(disp_name))
    {
      auto field = std::make_unique<VectorField>(
          disp_name, *sheet_mesh, opts.vector_order, opts.displacement_vdim);
      ctx.fields.AddVector(std::move(field));
    }

    if (opts.build_temperature_fields && !ctx.fields.HasScalar(temp_name))
    {
      auto field = std::make_unique<ScalarField>(
          temp_name, *sheet_mesh, opts.scalar_order);

      if (opts.initialize_temperature_fields)
      {
        field->X() = SheetInitialTemperature(ctx, sheet_cfg);
      }

      ctx.fields.AddScalar(std::move(field));
    }
  }
}

double FieldBuilder::BulkInitialTemperature(const SimulationContext& ctx)
{
  if (ctx.config.temperature.initializer == TemperatureInitializerType::Uniform)
  {
    return ctx.config.temperature.T;
  }

  return 0.0;
}

double FieldBuilder::SheetInitialTemperature(const SimulationContext& ctx,
                                             const SheetConfig&)
{
  return BulkInitialTemperature(ctx);
}

} // namespace gsheet3d::app
