#include "gsheet3d/app/builders/structure_builder.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/mesh/boundary_sheet.hpp"
#include "gsheet3d/mesh/from_pumi_files.hpp"
#include "gsheet3d/mesh/interior_face_boundary.hpp"
#include "gsheet3d/mesh/tagged_mesh.hpp"

namespace gsheet3d::app
{
namespace
{

mfem::Array<int> ToMfemArray(const std::vector<int>& values)
{
  mfem::Array<int> result;
  result.SetSize(static_cast<int>(values.size()));

  for (int i = 0; i < result.Size(); ++i)
  {
    result[i] = values[static_cast<std::size_t>(i)];
  }

  return result;
}

mfem::Array<int> GetFaceAttrs(const BoundaryPlaneAttrs& attrs,
                              const std::string& face)
{
  if (face == "xmin") { return attrs.xmin; }
  if (face == "xmax") { return attrs.xmax; }
  if (face == "ymin") { return attrs.ymin; }
  if (face == "ymax") { return attrs.ymax; }
  if (face == "zmin") { return attrs.zmin; }
  if (face == "zmax") { return attrs.zmax; }

  throw std::runtime_error("Unsupported boundary face name '" + face + "'.");
}

} // namespace

void StructureBuilder::Build(SimulationContext& ctx)
{
  BuildBulkMesh(ctx);
  BuildSheets(ctx);
}

void StructureBuilder::BuildBulkMesh(SimulationContext& ctx)
{
  if (ctx.config.mesh.source.type == MeshSourceType::Pumi)
  {
    BuildPumiBulkMesh(ctx);
    return;
  }

  BuildGeneratedCartesianBulkMesh(ctx);
}

void StructureBuilder::BuildPumiBulkMesh(SimulationContext& ctx)
{
  const auto& source = ctx.config.mesh.source;

  if (source.model_file.empty())
  {
    throw std::runtime_error("PUMI mesh source requires mesh.source.model_file.");
  }

  if (source.mesh_file.empty())
  {
    throw std::runtime_error("PUMI mesh source requires mesh.source.mesh_file.");
  }

  ctx.tagged_bulk_mesh =
      tagged_mesh_from_pumi_files(source.model_file, source.mesh_file);

  if (!ctx.tagged_bulk_mesh)
  {
    throw std::runtime_error("Failed to load tagged PUMI mesh.");
  }
}

void StructureBuilder::BuildGeneratedCartesianBulkMesh(SimulationContext& ctx)
{
  const auto& structure = ctx.config.structure;
  const auto& mesh_cfg = ctx.config.mesh;

  if (structure.bulk_layers.empty())
  {
    throw std::runtime_error("No bulk layers specified.");
  }

  CheckConsistentInPlaneSize(structure);

  const double lx = structure.bulk_layers.front().in_plane_size.x;
  const double ly = structure.bulk_layers.front().in_plane_size.y;
  const double lz = TotalThickness(structure);

  int nz_total = 0;
  for (const int nz : mesh_cfg.bulk.nz_per_layer)
  {
    nz_total += nz;
  }

  if (nz_total <= 0)
  {
    throw std::runtime_error(
        "Generated Cartesian bulk mesh requires positive total nz.");
  }

  auto mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(mesh_cfg.bulk.nx,
                                  mesh_cfg.bulk.ny,
                                  nz_total,
                                  mfem::Element::HEXAHEDRON,
                                  lx,
                                  ly,
                                  lz));

  ctx.tagged_bulk_mesh = std::make_unique<TaggedMesh>(std::move(mesh));

  const auto planes =
      gsheet3d::find_cartesian_boundary_planes(ctx.RequireBulkMesh(), 1.0e-6);

  ctx.bulk_boundary_attrs.xmin = planes.xmin.attrs;
  ctx.bulk_boundary_attrs.xmax = planes.xmax.attrs;
  ctx.bulk_boundary_attrs.ymin = planes.ymin.attrs;
  ctx.bulk_boundary_attrs.ymax = planes.ymax.attrs;
  ctx.bulk_boundary_attrs.zmin = planes.zmin.attrs;
  ctx.bulk_boundary_attrs.zmax = planes.zmax.attrs;
}

void StructureBuilder::BuildSheets(SimulationContext& ctx)
{
  ctx.owned_boundary_sheets.clear();
  ctx.boundary_sheets_by_id.clear();

  ctx.owned_embedded_sheets.clear();
  ctx.embedded_sheets_by_id.clear();

  for (const auto& sheet_cfg : ctx.config.structure.sheets)
  {
    if (sheet_cfg.source.type == SheetSourceType::BoundaryFace)
    {
      BuildBoundarySheet(ctx, sheet_cfg);
      continue;
    }

    if (sheet_cfg.source.type == SheetSourceType::FaceAttributes)
    {
      BuildPromotedInteriorBoundarySheet(ctx, sheet_cfg);
      continue;
    }

    throw std::runtime_error("Unsupported sheet source for sheet '" +
                             sheet_cfg.id + "'.");
  }
}

void StructureBuilder::BuildBoundarySheet(SimulationContext& ctx,
                                          const SheetConfig& sheet_cfg)
{
  if (!sheet_cfg.source.face)
  {
    throw std::runtime_error(
        "Boundary sheet '" + sheet_cfg.id + "' is missing source.face.");
  }

  const mfem::Array<int> attrs =
      GetFaceAttrs(ctx.bulk_boundary_attrs, *sheet_cfg.source.face);

  auto sheet = gsheet3d::MakeBoundarySheet(ctx.RequireBulkMesh(), attrs);

  if (!sheet)
  {
    throw std::runtime_error("Failed to create boundary sheet '" +
                             sheet_cfg.id + "'.");
  }

  BoundarySheet* raw = sheet.get();
  ctx.owned_boundary_sheets.push_back(std::move(sheet));
  ctx.boundary_sheets_by_id.emplace(sheet_cfg.id, raw);
}

void StructureBuilder::BuildPromotedInteriorBoundarySheet(
    SimulationContext& ctx,
    const SheetConfig& sheet_cfg)
{
  if (sheet_cfg.source.attributes.empty())
  {
    throw std::runtime_error(
        "Interior boundary sheet '" + sheet_cfg.id +
        "' requires at least one source.attributes entry.");
  }

  const mfem::Array<int> attrs = ToMfemArray(sheet_cfg.source.attributes);

  const int promoted =
      gsheet3d::PromoteInteriorFacesToBoundaryElements(
          ctx.RequireBulkMesh(),
          ctx.RequireBulkFaceAttributes(),
          attrs);

  if (promoted <= 0)
  {
    throw std::runtime_error("No faces were promoted for sheet '" +
                             sheet_cfg.id + "'.");
  }

  auto sheet = gsheet3d::MakeBoundarySheet(ctx.RequireBulkMesh(), attrs);

  if (!sheet)
  {
    throw std::runtime_error("Failed to create promoted interior sheet '" +
                             sheet_cfg.id + "'.");
  }

  BoundarySheet* raw = sheet.get();
  ctx.owned_boundary_sheets.push_back(std::move(sheet));
  ctx.boundary_sheets_by_id.emplace(sheet_cfg.id, raw);
}

double StructureBuilder::TotalThickness(const StructureConfig& structure)
{
  double total = 0.0;

  for (const auto& layer : structure.bulk_layers)
  {
    total += layer.thickness;
  }

  return total;
}

void StructureBuilder::CheckConsistentInPlaneSize(
    const StructureConfig& structure)
{
  const double lx = structure.bulk_layers.front().in_plane_size.x;
  const double ly = structure.bulk_layers.front().in_plane_size.y;

  for (const auto& layer : structure.bulk_layers)
  {
    if (std::abs(layer.in_plane_size.x - lx) > 1.0e-14 ||
        std::abs(layer.in_plane_size.y - ly) > 1.0e-14)
    {
      throw std::runtime_error(
          "Current StructureBuilder requires all generated bulk layers "
          "to share the same in-plane size.");
    }
  }
}

} // namespace gsheet3d::app