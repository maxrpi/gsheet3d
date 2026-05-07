#include "gsheet3d/app/io/yaml_reader.hpp"

#include <sstream>
#include <stdexcept>

#include "yaml-cpp/yaml.h"

namespace gsheet3d::app
{
namespace
{

YAML::Node RequireNode(const YAML::Node& node, const std::string& key)
{
  if (!node[key])
  {
    throw std::runtime_error("Missing required key: " + key);
  }

  return node[key];
}

template <typename T>
T RequireScalar(const YAML::Node& node, const std::string& key)
{
  if (!node[key])
  {
    throw std::runtime_error("Missing required key: " + key);
  }

  return node[key].as<T>();
}

template <typename T>
std::optional<T> OptionalScalar(const YAML::Node& node,
                                const std::string& key)
{
  if (!node[key])
  {
    return std::nullopt;
  }

  return node[key].as<T>();
}

std::map<std::string, double> ReadDoubleMap(const YAML::Node& node)
{
  std::map<std::string, double> result;

  if (!node)
  {
    return result;
  }

  for (const auto& it : node)
  {
    result[it.first.as<std::string>()] = it.second.as<double>();
  }

  return result;
}

std::vector<std::string> ReadStringVector(const YAML::Node& node)
{
  std::vector<std::string> values;

  if (!node)
  {
    return values;
  }

  for (const auto& entry : node)
  {
    values.push_back(entry.as<std::string>());
  }

  return values;
}

std::vector<int> ReadIntVector(const YAML::Node& node)
{
  std::vector<int> values;

  if (!node)
  {
    return values;
  }

  for (const auto& entry : node)
  {
    values.push_back(entry.as<int>());
  }

  return values;
}

std::vector<double> ReadDoubleVector(const YAML::Node& node)
{
  std::vector<double> values;

  if (!node)
  {
    return values;
  }

  for (const auto& entry : node)
  {
    values.push_back(entry.as<double>());
  }

  return values;
}

Vec2 ReadVec2(const YAML::Node& node)
{
  Vec2 v;

  if (node["lx"])
  {
    v.x = RequireScalar<double>(node, "lx");
  }
  else
  {
    v.x = RequireScalar<double>(node, "x");
  }

  if (node["ly"])
  {
    v.y = RequireScalar<double>(node, "ly");
  }
  else
  {
    v.y = RequireScalar<double>(node, "y");
  }

  return v;
}

std::array<double, 3> ReadDoubleArray3(const YAML::Node& node,
                                       const std::string& context)
{
  if (!node || !node.IsSequence() || node.size() != 3)
  {
    throw std::runtime_error(context + " must be a 3-entry sequence.");
  }

  return {
      node[0].as<double>(),
      node[1].as<double>(),
      node[2].as<double>()};
}

TimeConfig ReadTimeConfig(const YAML::Node& node)
{
  TimeConfig cfg;

  if (!node)
  {
    return cfg;
  }

  cfg.t0 = node["t0"] ? node["t0"].as<double>() : 0.0;
  cfg.t_end = node["t_end"] ? node["t_end"].as<double>() : 0.0;
  cfg.dt = node["dt"] ? node["dt"].as<double>() : 0.0;

  return cfg;
}

FormulationRegime ParseRegime(const std::string& s)
{
  if (s == "steady")
  {
    return FormulationRegime::Steady;
  }

  if (s == "transient")
  {
    return FormulationRegime::Transient;
  }

  throw std::runtime_error("Unsupported formulation.regime: " + s);
}

StructureType ParseStructureType(const std::string& s)
{
  if (s == "sandwich")
  {
    return StructureType::Sandwich;
  }

  if (s == "toast_and_jam")
  {
    return StructureType::ToastAndJam;
  }

  throw std::runtime_error("Unsupported structure.type: " + s);
}

MeshSourceType ParseMeshSourceType(const std::string& s)
{
  if (s == "generated_cartesian" || s == "cartesian")
  {
    return MeshSourceType::GeneratedCartesian;
  }

  if (s == "pumi")
  {
    return MeshSourceType::Pumi;
  }

  throw std::runtime_error("Unsupported mesh.source.type: " + s);
}

SheetSourceType ParseSheetSourceType(const std::string& s)
{
  if (s == "boundary_face")
  {
    return SheetSourceType::BoundaryFace;
  }

  if (s == "face_attributes")
  {
    return SheetSourceType::FaceAttributes;
  }

  throw std::runtime_error("Unsupported sheet.source.type: " + s);
}

TemperatureInitializerType ParseTemperatureInitializerType(
    const std::string& s)
{
  if (s == "none")
  {
    return TemperatureInitializerType::None;
  }

  if (s == "uniform")
  {
    return TemperatureInitializerType::Uniform;
  }

  throw std::runtime_error("Unsupported temperature.initializer: " + s);
}

BoundaryConditionType ParseBCType(const std::string& s)
{
  if (s == "essential")
  {
    return BoundaryConditionType::Essential;
  }

  if (s == "natural")
  {
    return BoundaryConditionType::Natural;
  }

  if (s == "convective")
  {
    return BoundaryConditionType::Convective;
  }

  throw std::runtime_error("Unsupported BC type: " + s);
}

CouplingModel ParseThermalCouplingModel(const std::string& s)
{
  if (s == "thermal_exchange")
  {
    return CouplingModel::ThermalExchange;
  }

  throw std::runtime_error("Unsupported thermal coupling model: " + s);
}

CouplingModel ParseMechanicalCouplingModel(const std::string& s)
{
  if (s == "penalty_displacement_continuity")
  {
    return CouplingModel::PenaltyDisplacementContinuity;
  }

  throw std::runtime_error("Unsupported mechanical coupling model: " + s);
}

LinearSolverType ParseLinearSolverType(const std::string& s)
{
  if (s == "direct")
  {
    return LinearSolverType::Direct;
  }

  if (s == "iterative")
  {
    return LinearSolverType::Iterative;
  }

  throw std::runtime_error("Unsupported linear solver type: " + s);
}

LinearSolverMethod ParseLinearSolverMethod(const std::string& s)
{
  if (s == "umfpack")
  {
    return LinearSolverMethod::UMFPACK;
  }

  if (s == "cg")
  {
    return LinearSolverMethod::CG;
  }

  if (s == "minres")
  {
    return LinearSolverMethod::MINRES;
  }

  if (s == "gmres")
  {
    return LinearSolverMethod::GMRES;
  }

  throw std::runtime_error("Unsupported linear solver method: " + s);
}

OutputFormat ParseOutputFormat(const std::string& s)
{
  if (s == "vtk")
  {
    return OutputFormat::VTK;
  }

  throw std::runtime_error("Unsupported output format: " + s);
}

ConstitutiveModelConfig ReadConstitutiveModelConfig(const YAML::Node& node)
{
  ConstitutiveModelConfig cfg;

  cfg.constitutive_model =
      RequireScalar<std::string>(node, "constitutive_model");
  cfg.parameters = ReadDoubleMap(node["parameters"]);

  return cfg;
}

MaterialConfig ReadMaterialConfig(const YAML::Node& node)
{
  MaterialConfig cfg;

  if (node["bulk_thermal"])
  {
    cfg.bulk_thermal = ReadConstitutiveModelConfig(node["bulk_thermal"]);
  }

  if (node["bulk_mechanical"])
  {
    cfg.bulk_mechanical = ReadConstitutiveModelConfig(node["bulk_mechanical"]);
  }

  if (node["bulk_thermoelastic"])
  {
    cfg.bulk_thermoelastic =
        ReadConstitutiveModelConfig(node["bulk_thermoelastic"]);
  }

  if (node["sheet_thermal"])
  {
    cfg.sheet_thermal = ReadConstitutiveModelConfig(node["sheet_thermal"]);
  }

  if (node["sheet_mechanical"])
  {
    cfg.sheet_mechanical =
        ReadConstitutiveModelConfig(node["sheet_mechanical"]);
  }

  if (node["sheet_thermoelastic"])
  {
    cfg.sheet_thermoelastic =
        ReadConstitutiveModelConfig(node["sheet_thermoelastic"]);
  }

  return cfg;
}

RegionConfig ReadRegionConfig(const YAML::Node& node)
{
  RegionConfig cfg;

  cfg.face = OptionalScalar<std::string>(node, "face");
  cfg.bulk = OptionalScalar<std::string>(node, "bulk");
  cfg.sheet = OptionalScalar<std::string>(node, "sheet");
  cfg.boundary_attributes = ReadIntVector(node["boundary_attributes"]);

  return cfg;
}

ThermalBoundaryConditionConfig ReadThermalBCConfig(const YAML::Node& node)
{
  ThermalBoundaryConditionConfig cfg;

  cfg.region = ReadRegionConfig(RequireNode(node, "region"));
  cfg.type = ParseBCType(RequireScalar<std::string>(node, "type"));
  cfg.value = OptionalScalar<double>(node, "value");
  cfg.parameters = ReadDoubleMap(node["parameters"]);

  return cfg;
}

MechanicalBoundaryConditionConfig ReadMechanicalBCConfig(
    const YAML::Node& node)
{
  MechanicalBoundaryConditionConfig cfg;

  cfg.region = ReadRegionConfig(RequireNode(node, "region"));
  cfg.type = ParseBCType(RequireScalar<std::string>(node, "type"));
  cfg.components = ReadStringVector(node["components"]);
  cfg.value = ReadDoubleVector(node["value"]);
  cfg.parameters = ReadDoubleMap(node["parameters"]);

  return cfg;
}

void ReadFormulationConfig(const YAML::Node& problem, ProblemConfig& cfg)
{
  if (!problem["formulation"])
  {
    return;
  }

  const YAML::Node formulation = problem["formulation"];

  cfg.formulation.regime =
      ParseRegime(RequireScalar<std::string>(formulation, "regime"));
  cfg.formulation.time = ReadTimeConfig(formulation["time"]);

  if (formulation["body_sources"] && formulation["body_sources"]["thermal"])
  {
    for (const auto& src_node : formulation["body_sources"]["thermal"])
    {
      ThermalBodySourceConfig src;
      src.region_id = RequireScalar<std::string>(src_node, "region_id");
      src.value = RequireScalar<double>(src_node, "value");
      cfg.formulation.thermal_body_sources.push_back(src);
    }
  }
}

void ReadTemperatureConfig(const YAML::Node& problem, ProblemConfig& cfg)
{
  if (!problem["temperature"])
  {
    return;
  }

  const YAML::Node temperature = problem["temperature"];

  cfg.temperature.initializer =
      ParseTemperatureInitializerType(
          RequireScalar<std::string>(temperature, "initializer"));

  cfg.temperature.reference_temperature =
      RequireScalar<double>(temperature, "reference_temperature");

  if (cfg.temperature.initializer == TemperatureInitializerType::Uniform)
  {
    cfg.temperature.T = RequireScalar<double>(temperature, "T");
  }
}

SheetSourceConfig ReadSheetSourceConfig(const YAML::Node& source)
{
  SheetSourceConfig cfg;

  cfg.type = ParseSheetSourceType(RequireScalar<std::string>(source, "type"));
  cfg.face = OptionalScalar<std::string>(source, "face");

  if (source["attributes"])
  {
    cfg.attributes = ReadIntVector(source["attributes"]);
  }
  else if (source["face_attributes"])
  {
    cfg.attributes = ReadIntVector(source["face_attributes"]);
  }

  return cfg;
}

void ReadStructureConfig(const YAML::Node& problem, ProblemConfig& cfg)
{
  const YAML::Node structure = RequireNode(problem, "structure");

  cfg.structure.type =
      ParseStructureType(RequireScalar<std::string>(structure, "type"));

  if (structure["bulk_layers"])
  {
    for (const auto& layer_node : structure["bulk_layers"])
    {
      BulkLayerConfig layer;

      layer.id = RequireScalar<std::string>(layer_node, "id");
      layer.thickness = RequireScalar<double>(layer_node, "thickness");
      layer.in_plane_size =
          ReadVec2(RequireNode(layer_node, "in_plane_size"));
      layer.material = RequireScalar<std::string>(layer_node, "material");
      layer.region_attributes = ReadIntVector(layer_node["region_attributes"]);

      cfg.structure.bulk_layers.push_back(layer);
    }
  }

  if (structure["sheets"])
  {
    for (const auto& sheet_node : structure["sheets"])
    {
      SheetConfig sheet;

      sheet.id = RequireScalar<std::string>(sheet_node, "id");
      sheet.material = RequireScalar<std::string>(sheet_node, "material");
      sheet.source = ReadSheetSourceConfig(RequireNode(sheet_node, "source"));

      cfg.structure.sheets.push_back(sheet);
    }
  }
}

void ReadMeshSourceConfig(const YAML::Node& mesh, ProblemConfig& cfg)
{
  if (mesh["source"])
  {
    const YAML::Node source = mesh["source"];

    cfg.mesh.source.type =
        ParseMeshSourceType(RequireScalar<std::string>(source, "type"));

    cfg.mesh.source.model_file =
        source["model_file"] ? source["model_file"].as<std::string>() : "";

    cfg.mesh.source.mesh_file =
        source["mesh_file"] ? source["mesh_file"].as<std::string>() : "";

    return;
  }

  // Shorthand form:
  //
  // mesh:
  //   type: pumi
  //   model_file: data/sandwich.dmg
  //   mesh_file: data/sandwich.smb
  if (mesh["type"])
  {
    cfg.mesh.source.type =
        ParseMeshSourceType(mesh["type"].as<std::string>());

    cfg.mesh.source.model_file =
        mesh["model_file"] ? mesh["model_file"].as<std::string>() : "";

    cfg.mesh.source.mesh_file =
        mesh["mesh_file"] ? mesh["mesh_file"].as<std::string>() : "";
  }
}

void ReadGeneratedBulkMeshConfig(const YAML::Node& mesh, ProblemConfig& cfg)
{
  if (!mesh["bulk"])
  {
    return;
  }

  const YAML::Node bulk = mesh["bulk"];
  const YAML::Node cells = RequireNode(bulk, "cells");

  cfg.mesh.bulk.nx = RequireScalar<int>(cells, "nx");
  cfg.mesh.bulk.ny = RequireScalar<int>(cells, "ny");

  if (cells["nz_per_layer"])
  {
    for (const auto& nz_node : cells["nz_per_layer"])
    {
      cfg.mesh.bulk.nz_per_layer.push_back(nz_node.as<int>());
    }
  }
  else if (cells["nz"])
  {
    cfg.mesh.bulk.nz_per_layer.push_back(cells["nz"].as<int>());
  }
}

void ReadSheetMeshConfig(const YAML::Node& mesh, ProblemConfig& cfg)
{
  if (mesh["sheets"] && mesh["sheets"]["default"] &&
      mesh["sheets"]["default"]["cells"])
  {
    const YAML::Node cells = mesh["sheets"]["default"]["cells"];
    cfg.mesh.sheet_default.nx = RequireScalar<int>(cells, "nx");
    cfg.mesh.sheet_default.ny = RequireScalar<int>(cells, "ny");
  }

  if (mesh["sheets"] && mesh["sheets"]["overrides"])
  {
    for (const auto& override_it : mesh["sheets"]["overrides"])
    {
      SheetMeshOverrideConfig ov;

      ov.sheet_id = override_it.first.as<std::string>();
      ov.nx = RequireScalar<int>(override_it.second["cells"], "nx");
      ov.ny = RequireScalar<int>(override_it.second["cells"], "ny");

      cfg.mesh.sheet_overrides.push_back(ov);
    }
  }
}

void ReadMeshConfig(const YAML::Node& problem, ProblemConfig& cfg)
{
  const YAML::Node mesh = RequireNode(problem, "mesh");

  ReadMeshSourceConfig(mesh, cfg);

  if (cfg.mesh.source.type == MeshSourceType::GeneratedCartesian)
  {
    ReadGeneratedBulkMeshConfig(mesh, cfg);
    ReadSheetMeshConfig(mesh, cfg);
  }
  else if (cfg.mesh.source.type == MeshSourceType::Pumi)
  {
    if (cfg.mesh.source.model_file.empty())
    {
      throw std::runtime_error("PUMI mesh source requires model_file.");
    }

    if (cfg.mesh.source.mesh_file.empty())
    {
      throw std::runtime_error("PUMI mesh source requires mesh_file.");
    }

    ReadSheetMeshConfig(mesh, cfg);
  }
}

void ReadMaterialsConfig(const YAML::Node& problem, ProblemConfig& cfg)
{
  const YAML::Node materials = RequireNode(problem, "materials");

  for (const auto& it : materials)
  {
    cfg.materials[it.first.as<std::string>()] =
        ReadMaterialConfig(it.second);
  }
}

void ReadCouplingsConfig(const YAML::Node& problem, ProblemConfig& cfg)
{
  if (!problem["couplings"])
  {
    return;
  }

  const YAML::Node couplings = problem["couplings"];

  if (couplings["thermal"])
  {
    for (const auto& node : couplings["thermal"])
    {
      ThermalCouplingEntry entry;

      entry.sheet = RequireScalar<std::string>(node, "sheet");
      entry.model = ParseThermalCouplingModel(
          RequireScalar<std::string>(node, "model"));
      entry.parameters = ReadDoubleMap(node["parameters"]);

      cfg.couplings.thermal.push_back(entry);
    }
  }

  if (couplings["mechanical"])
  {
    for (const auto& node : couplings["mechanical"])
    {
      MechanicalCouplingEntry entry;

      entry.sheet = RequireScalar<std::string>(node, "sheet");
      entry.model = ParseMechanicalCouplingModel(
          RequireScalar<std::string>(node, "model"));
      entry.parameters = ReadDoubleMap(node["parameters"]);

      cfg.couplings.mechanical.push_back(entry);
    }
  }
}

void ReadBoundaryConditionsConfig(const YAML::Node& problem,
                                  ProblemConfig& cfg)
{
  if (!problem["boundary_conditions"])
  {
    return;
  }

  const YAML::Node bcs = problem["boundary_conditions"];

  if (bcs["thermal"])
  {
    for (const auto& node : bcs["thermal"])
    {
      cfg.boundary_conditions.thermal.push_back(ReadThermalBCConfig(node));
    }
  }

  if (bcs["mechanical"])
  {
    for (const auto& node : bcs["mechanical"])
    {
      cfg.boundary_conditions.mechanical.push_back(
          ReadMechanicalBCConfig(node));
    }
  }
}

void ReadSolverConfig(const YAML::Node& problem, ProblemConfig& cfg)
{
  if (!problem["solver"] || !problem["solver"]["linear"])
  {
    return;
  }

  const YAML::Node linear = problem["solver"]["linear"];

  cfg.solver.linear.type = ParseLinearSolverType(
      RequireScalar<std::string>(linear, "type"));
  cfg.solver.linear.method = ParseLinearSolverMethod(
      RequireScalar<std::string>(linear, "method"));
  cfg.solver.linear.relative_tolerance =
      RequireScalar<double>(linear, "relative_tolerance");
  cfg.solver.linear.absolute_tolerance =
      RequireScalar<double>(linear, "absolute_tolerance");
  cfg.solver.linear.max_iterations =
      RequireScalar<int>(linear, "max_iterations");
  cfg.solver.linear.print_level =
      RequireScalar<int>(linear, "print_level");
}

void ReadOutputsConfig(const YAML::Node& problem, ProblemConfig& cfg)
{
  if (!problem["outputs"])
  {
    return;
  }

  const YAML::Node outputs = problem["outputs"];

  cfg.outputs.directory = RequireScalar<std::string>(outputs, "directory");
  cfg.outputs.fields = ReadStringVector(outputs["fields"]);
  cfg.outputs.derived = ReadStringVector(outputs["derived"]);

  if (outputs["format"])
  {
    cfg.outputs.format.mesh = ParseOutputFormat(
        RequireScalar<std::string>(outputs["format"], "mesh"));
    cfg.outputs.format.fields = ParseOutputFormat(
        RequireScalar<std::string>(outputs["format"], "fields"));
  }
  if (outputs["probes"])
  {
    for (const auto& probe_node : outputs["probes"])
    {
      ProbeConfig probe;

      if (!probe_node["id"])
      {
        throw std::runtime_error("Each output probe must specify id.");
      }

      if (!probe_node["domain"])
      {
        throw std::runtime_error("Output probe '" +
                                probe_node["id"].as<std::string>() +
                                "' must specify domain.");
      }

      if (!probe_node["quantity"])
      {
        throw std::runtime_error("Output probe '" +
                                probe_node["id"].as<std::string>() +
                                "' must specify quantity.");
      }

      probe.id = probe_node["id"].as<std::string>();
      probe.domain = probe_node["domain"].as<std::string>();
      probe.quantity = probe_node["quantity"].as<std::string>();

      const auto region_node = probe_node["region"];
      if (!region_node)
      {
        throw std::runtime_error("Output probe '" + probe.id +
                                "' must specify region.");
      }

      const std::string region_type =
          region_node["type"] ? region_node["type"].as<std::string>() : "";

      if (region_type != "box")
      {
        throw std::runtime_error("Output probe '" + probe.id +
                                "' currently supports only region.type: box.");
      }

      probe.box.min =
          ReadDoubleArray3(region_node["min"],
                          "Output probe '" + probe.id + "' region.min");

      probe.box.max =
          ReadDoubleArray3(region_node["max"],
                          "Output probe '" + probe.id + "' region.max");

      for (int d = 0; d < 3; ++d)
      {
        if (probe.box.max[d] <= probe.box.min[d])
        {
          throw std::runtime_error("Output probe '" + probe.id +
                                  "' has box max <= min.");
        }
      }

      cfg.outputs.probes.push_back(probe);
    }
  }
}

ProblemConfig ReadProblemConfig(const YAML::Node& root)
{
  if (!root["problem"])
  {
    throw std::runtime_error("Top-level key 'problem' not found.");
  }

  const YAML::Node problem = root["problem"];

  ProblemConfig cfg;
  cfg.name = RequireScalar<std::string>(problem, "name");

  ReadFormulationConfig(problem, cfg);
  ReadTemperatureConfig(problem, cfg);
  ReadStructureConfig(problem, cfg);
  ReadMeshConfig(problem, cfg);
  ReadMaterialsConfig(problem, cfg);
  ReadCouplingsConfig(problem, cfg);
  ReadBoundaryConditionsConfig(problem, cfg);
  ReadSolverConfig(problem, cfg);
  ReadOutputsConfig(problem, cfg);

  return cfg;
}

} // namespace

ProblemConfig YAMLReader::ReadFile(const std::string& path)
{
  try
  {
    const YAML::Node root = YAML::LoadFile(path);
    return ReadProblemConfig(root);
  }
  catch (const std::exception& e)
  {
    std::ostringstream oss;
    oss << "Failed to read YAML config from '" << path << "': " << e.what();
    throw std::runtime_error(oss.str());
  }
}

} // namespace gsheet3d::app