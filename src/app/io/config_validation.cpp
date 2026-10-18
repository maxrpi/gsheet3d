#include "gsheet3d/app/io/config_validation.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>
#include <unordered_set>

namespace gsheet3d::app
{
namespace
{

bool IsPositive(double x)
{
  return x > 0.0;
}

bool IsNonNegative(double x)
{
  return x >= 0.0;
}

bool IsPositiveInt(int x)
{
  return x > 0;
}

bool Contains(const std::set<std::string>& values, const std::string& key)
{
  return values.find(key) != values.end();
}

std::string JoinErrors(const std::vector<std::string>& errors)
{
  std::ostringstream oss;
  oss << "Problem config validation failed:";
  for (const auto& err : errors)
  {
    oss << "\n  - " << err;
  }
  return oss.str();
}

} // namespace

void ConfigValidator::ValidateOrThrow(const ProblemConfig& config)
{
  std::vector<std::string> errors;

  if (config.name.empty())
  {
    errors.push_back("problem.name must not be empty.");
  }

  ValidateStructure(config, errors);
  ValidateMesh(config, errors);
  ValidateMaterials(config, errors);
  ValidateCouplings(config, errors);
  ValidateBoundaryConditions(config, errors);
  ValidateOutputs(config, errors);

  if (!errors.empty())
  {
    throw ConfigValidationError(JoinErrors(errors));
  }
}

void ConfigValidator::ValidateStructure(const ProblemConfig& config,
                                        std::vector<std::string>& errors)
{
  if (config.structure.bulk_layers.empty())
  {
    errors.push_back("structure.bulk_layers must contain at least one layer.");
  }

  std::set<std::string> bulk_ids;
  for (const auto& layer : config.structure.bulk_layers)
  {
    if (layer.id.empty())
    {
      errors.push_back("Each bulk layer must have a non-empty id.");
    }

    if (!IsPositive(layer.thickness))
    {
      errors.push_back("Bulk layer '" + layer.id + "' must have positive thickness.");
    }

    if (!IsPositive(layer.in_plane_size.x) || !IsPositive(layer.in_plane_size.y))
    {
      errors.push_back("Bulk layer '" + layer.id + "' must have positive in-plane size.");
    }

    if (layer.material.empty())
    {
      errors.push_back("Bulk layer '" + layer.id + "' must reference a material.");
    }

    if (!bulk_ids.insert(layer.id).second)
    {
      errors.push_back("Duplicate bulk layer id '" + layer.id + "'.");
    }
  }

  std::set<std::string> sheet_ids;
  for (const auto& sheet : config.structure.sheets)
  {
    if (sheet.id.empty())
    {
      errors.push_back("Each sheet must have a non-empty id.");
    }

    if (sheet.material.empty())
    {
      errors.push_back("Sheet '" + sheet.id + "' must reference a material.");
    }

    if (!sheet_ids.insert(sheet.id).second)
    {
      errors.push_back("Duplicate sheet id '" + sheet.id + "'.");
    }

    if (sheet.source.type == SheetSourceType::BoundaryFace)
    {
      if (!sheet.source.face || sheet.source.face->empty())
      {
        errors.push_back("Boundary sheet '" + sheet.id +
                         "' must specify source.face.");
      }

      if (!sheet.source.attributes.empty())
      {
        errors.push_back("Boundary sheet '" + sheet.id +
                         "' must not specify source.attributes.");
      }
    }
    else if (sheet.source.type == SheetSourceType::FaceAttributes)
    {
      if (sheet.source.attributes.empty())
      {
        errors.push_back("Embedded sheet '" + sheet.id +
                         "' must specify at least one source.attributes entry.");
      }

      if (sheet.source.face)
      {
        errors.push_back("Embedded sheet '" + sheet.id +
                         "' must not specify source.face.");
      }

      for (const int attr : sheet.source.attributes)
      {
        if (attr <= 0)
        {
          errors.push_back("Embedded sheet '" + sheet.id +
                           "' has nonpositive source attribute.");
        }
      }
    }
  }
}

void ConfigValidator::ValidateMesh(const ProblemConfig& config,
                                   std::vector<std::string>& errors)
{
  if (config.mesh.source.type == MeshSourceType::Pumi)
  {
    if (config.mesh.source.model_file.empty())
    {
      errors.push_back("PUMI mesh source requires mesh.model_file.");
    }

    if (config.mesh.source.mesh_file.empty())
    {
      errors.push_back("PUMI mesh source requires mesh.mesh_file.");
    }

    return;
  }

  if (!IsPositiveInt(config.mesh.bulk.nx) || !IsPositiveInt(config.mesh.bulk.ny))
  {
    errors.push_back("mesh.bulk.cells nx and ny must be positive.");
  }

  if (config.mesh.bulk.nz_per_layer.size() != config.structure.bulk_layers.size())
  {
    errors.push_back(
        "mesh.bulk.cells.nz_per_layer size must match number of bulk layers.");
  }

  for (std::size_t i = 0; i < config.mesh.bulk.nz_per_layer.size(); ++i)
  {
    if (!IsPositiveInt(config.mesh.bulk.nz_per_layer[i]))
    {
      errors.push_back("mesh.bulk.cells.nz_per_layer entries must be positive.");
    }
  }

  if (!IsPositiveInt(config.mesh.sheet_default.nx) ||
      !IsPositiveInt(config.mesh.sheet_default.ny))
  {
    errors.push_back("mesh.sheets.default.cells nx and ny must be positive.");
  }

  std::set<std::string> valid_sheet_ids;
  for (const auto& sheet : config.structure.sheets)
  {
    valid_sheet_ids.insert(sheet.id);
  }

  for (const auto& ov : config.mesh.sheet_overrides)
  {
    if (!Contains(valid_sheet_ids, ov.sheet_id))
    {
      errors.push_back("mesh.sheets.overrides references unknown sheet '" +
                       ov.sheet_id + "'.");
    }

    if (!IsPositiveInt(ov.nx) || !IsPositiveInt(ov.ny))
    {
      errors.push_back(
          "mesh.sheets.overrides for sheet '" + ov.sheet_id +
          "' must have positive nx and ny.");
    }
  }
}

void ConfigValidator::ValidateMaterials(const ProblemConfig& config,
                                        std::vector<std::string>& errors)
{
  std::set<std::string> required_materials;

  for (const auto& layer : config.structure.bulk_layers)
  {
    required_materials.insert(layer.material);
  }

  for (const auto& sheet : config.structure.sheets)
  {
    required_materials.insert(sheet.material);
  }

  for (const auto& mat_name : required_materials)
  {
    if (config.materials.find(mat_name) == config.materials.end())
    {
      errors.push_back("Referenced material '" + mat_name + "' is not defined.");
    }
  }
}

void ConfigValidator::ValidateCouplings(const ProblemConfig& config,
                                        std::vector<std::string>& errors)
{
  std::set<std::string> valid_sheet_ids;
  for (const auto& sheet : config.structure.sheets)
  {
    valid_sheet_ids.insert(sheet.id);
  }

  for (const auto& entry : config.couplings.thermal)
  {
    if (!Contains(valid_sheet_ids, entry.sheet))
    {
      errors.push_back(
          "Thermal coupling references unknown sheet '" + entry.sheet + "'.");
    }

    if (entry.model == CouplingModel::ThermalExchange)
    {
      if (entry.parameters.find("h") == entry.parameters.end())
      {
        errors.push_back(
            "Thermal coupling for sheet '" + entry.sheet +
            "' requires parameter 'h'.");
      }
      else if (!IsNonNegative(entry.parameters.at("h")))
      {
        errors.push_back(
            "Thermal coupling for sheet '" + entry.sheet +
            "' requires nonnegative parameter 'h'.");
      }
    }
  }

  for (const auto& entry : config.couplings.mechanical)
  {
    if (!Contains(valid_sheet_ids, entry.sheet))
    {
      errors.push_back(
          "Mechanical coupling references unknown sheet '" + entry.sheet + "'.");
    }

    if (entry.model == CouplingModel::PenaltyDisplacementContinuity)
    {
      const auto& p = entry.parameters;
      const bool scalar = p.count("stiffness") != 0;
      const bool tangent = p.count("tangential_stiffness") != 0;
      const bool normal = p.count("normal_stiffness") != 0;
      const std::string context = "Mechanical coupling for sheet '" + entry.sheet + "'";
      if (!(scalar && !tangent && !normal) && !(!scalar && tangent && normal))
      {
        errors.push_back(context + " requires stiffness or both tangential_stiffness and normal_stiffness.");
      }
      for (const char* key : {"stiffness", "tangential_stiffness", "normal_stiffness"})
      {
        const auto it = p.find(key);
        if (it != p.end() && (!std::isfinite(it->second) || !IsPositive(it->second)))
        {
          errors.push_back(context + " requires finite positive parameter '" + key + "'.");
        }
      }
    }
  }
}

void ConfigValidator::ValidateBoundaryConditions(const ProblemConfig& config,
                                                 std::vector<std::string>& errors)
{
  for (const auto& bc : config.boundary_conditions.thermal)
  {
    if (!bc.region.face && !bc.region.bulk && !bc.region.sheet && bc.region.boundary_attributes.empty())
    {
      errors.push_back(
          "Each thermal boundary condition must specify at least one region selector.");
    }
    for (const int attr : bc.region.boundary_attributes)
      if (attr <= 0)  errors.push_back("Boundary condition has nonpositive boundary attribute.");

    if (bc.type == BoundaryConditionType::Essential && !bc.value.has_value())
    {
      errors.push_back("Thermal essential BC must specify a scalar value.");
    }

    if (bc.type == BoundaryConditionType::Convective)
    {
      if (bc.parameters.find("h") == bc.parameters.end() ||
          bc.parameters.find("T_inf") == bc.parameters.end())
      {
        errors.push_back(
            "Thermal convective BC requires parameters 'h' and 'T_inf'.");
      }
    }
  }

  for (const auto& bc : config.boundary_conditions.mechanical)
  {
    if (!bc.region.face && !bc.region.bulk && !bc.region.sheet && bc.region.boundary_attributes.empty())
    {
      errors.push_back(
          "Each mechanical boundary condition must specify at least one region selector.");
    }

    for (const int attr : bc.region.boundary_attributes)
      if (attr <= 0)  errors.push_back("Boundary condition has nonpositive boundary attribute.");

    if (bc.type == BoundaryConditionType::Essential)
    {
      if (bc.components.empty())
      {
        errors.push_back(
            "Mechanical essential BC must specify at least one component.");
      }

      if (bc.value.empty())
      {
        errors.push_back(
            "Mechanical essential BC must specify a value vector.");
      }

      if (bc.components.size() != bc.value.size())
      {
        errors.push_back(
            "Mechanical essential BC components and value lengths must match.");
      }
    }
  }
}

void ConfigValidator::ValidateOutputs(const ProblemConfig& config,
                                      std::vector<std::string>& errors)
{
  if (config.outputs.directory.empty())
  {
    errors.push_back("outputs.directory must not be empty.");
  }

  if (config.outputs.format.mesh != OutputFormat::VTK ||
      config.outputs.format.fields != OutputFormat::VTK)
  {
    errors.push_back("Only VTK output is currently supported.");
  }
}

} // namespace gsheet3d::app