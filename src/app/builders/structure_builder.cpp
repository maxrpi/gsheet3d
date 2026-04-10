#include "gsheet3d/app/builders/structure_builder.hpp"

#include <cmath>
#include <stdexcept>

#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/mesh/embedded_sheet.hpp"

namespace gsheet3d::app
{
namespace
{

mfem::Array<int> GetFaceAttrs(const BoundaryPlaneAttrs& attrs, const std::string& face)
{
  if (face == "xmin") { return attrs.xmin; }
  if (face == "xmax") { return attrs.xmax; }
  if (face == "ymin") { return attrs.ymin; }
  if (face == "ymax") { return attrs.ymax; }
  if (face == "zmin") { return attrs.zmin; }
  if (face == "zmax") { return attrs.zmax; }

  throw std::runtime_error("Unsupported face '" + face + "'.");
}

} // namespace

void StructureBuilder::Build(SimulationContext& ctx)
{
  BuildBulkMesh(ctx);
  BuildSheets(ctx);
}

void StructureBuilder::BuildBulkMesh(SimulationContext& ctx)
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

  ctx.bulk_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(mesh_cfg.bulk.nx,
                                  mesh_cfg.bulk.ny,
                                  nz_total,
                                  mfem::Element::HEXAHEDRON,
                                  lx,
                                  ly,
                                  lz));

  const auto planes = gsheet3d::find_cartesian_boundary_planes(*ctx.bulk_mesh, 1.0e-6);
  ctx.bulk_boundary_attrs.xmin = planes.xmin.attrs;
  ctx.bulk_boundary_attrs.xmax = planes.xmax.attrs;
  ctx.bulk_boundary_attrs.ymin = planes.ymin.attrs;
  ctx.bulk_boundary_attrs.ymax = planes.ymax.attrs;
  ctx.bulk_boundary_attrs.zmin = planes.zmin.attrs;
  ctx.bulk_boundary_attrs.zmax = planes.zmax.attrs;
}

void StructureBuilder::BuildSheets(SimulationContext& ctx)
{
  ctx.owned_sheets.clear();
  ctx.sheets_by_id.clear();

  if (ctx.config.structure.type == StructureType::Sandwich)
  {
    throw std::runtime_error(
        "StructureBuilder does not yet support internal sandwich sheets. "
        "Boundary-attached toast-and-jam sheets are supported now.");
  }

  for (const auto& sheet_cfg : ctx.config.structure.sheets)
  {
    if (!sheet_cfg.placement.face)
    {
      throw std::runtime_error(
          "Boundary-attached sheet '" + sheet_cfg.id + "' is missing placement.face.");
    }

    const mfem::Array<int> attrs =
        GetFaceAttrs(ctx.bulk_boundary_attrs, *sheet_cfg.placement.face);

    auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(ctx.RequireBulkMesh(), attrs);
    if (!sheet)
    {
      throw std::runtime_error("Failed to create boundary sheet '" + sheet_cfg.id + "'.");
    }

    EmbeddedSheet* raw = sheet.get();
    ctx.owned_sheets.push_back(std::move(sheet));
    ctx.sheets_by_id.emplace(sheet_cfg.id, raw);
  }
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

void StructureBuilder::CheckConsistentInPlaneSize(const StructureConfig& structure)
{
  const double lx = structure.bulk_layers.front().in_plane_size.x;
  const double ly = structure.bulk_layers.front().in_plane_size.y;

  for (const auto& layer : structure.bulk_layers)
  {
    if (std::abs(layer.in_plane_size.x - lx) > 1.0e-14 ||
        std::abs(layer.in_plane_size.y - ly) > 1.0e-14)
    {
      throw std::runtime_error(
          "Current StructureBuilder requires all bulk layers to share the same in-plane size.");
    }
  }
}

} // namespace gsheet3d::app