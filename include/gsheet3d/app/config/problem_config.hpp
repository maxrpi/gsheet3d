#pragma once

#include <map>
#include <optional>
#include <string>
#include <vector>
#include <array>

namespace gsheet3d::app
{

enum class StructureType
{
  Sandwich,
  ToastAndJam
};

enum class MeshSourceType
{
  GeneratedCartesian,
  Pumi
};

enum class SheetSourceType
{
  BoundaryFace,
  FaceAttributes
};

enum class TemperatureInitializerType
{
  None,
  Uniform
};

enum class FormulationRegime
{
  Steady,
  Transient
};

enum class LinearSolverType
{
  Direct,
  Iterative
};

enum class LinearSolverMethod
{
  UMFPACK,
  CG,
  MINRES,
  GMRES
};

enum class OutputFormat
{
  VTK
};

enum class BoundaryConditionType
{
  Essential,
  Natural,
  Convective
};

enum class CouplingModel
{
  ThermalExchange,
  PenaltyDisplacementContinuity
};

struct Vec3
{
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
};

struct Vec2
{
  double x = 0.0;
  double y = 0.0;
};

struct BulkCells
{
  int nx = 1;
  int ny = 1;
  int nz = 1;
};

struct SheetCells
{
  int nx = 1;
  int ny = 1;
};

struct TimeConfig
{
  double t0 = 0.0;
  double t_end = 0.0;
  double dt = 0.0;
};

struct ThermalBodySourceConfig
{
  std::string region_id;
  double value = 0.0;
};

struct FormulationConfig
{
  FormulationRegime regime = FormulationRegime::Steady;
  TimeConfig time;
  std::vector<ThermalBodySourceConfig> thermal_body_sources;
};

struct TemperatureConfig
{
  TemperatureInitializerType initializer = TemperatureInitializerType::None;

  // Stress-free/reference temperature used by thermal strain terms.
  double reference_temperature = 0.0;

  // Temperature field value for the currently supported uniform initializer.
  double T = 0.0;
};

struct BulkLayerConfig
{
  std::string id;
  double thickness = 0.0;
  Vec2 in_plane_size;
  std::string material;
  std::vector<int> region_attributes;
};

struct MeshSourceConfig
{
  MeshSourceType type = MeshSourceType::GeneratedCartesian;

  // Used when type == Pumi.
  std::string model_file;
  std::string mesh_file;
};

struct SheetSourceConfig
{
  SheetSourceType type = SheetSourceType::BoundaryFace;

  // BoundarySheet path, e.g. source: { type: boundary_face, face: zmax }
  std::optional<std::string> face;

  // EmbeddedSheet path, e.g. source: { type: face_attributes, attributes: [7] }
  std::vector<int> attributes;
};

struct SheetConfig
{
  std::string id;
  std::string material;
  SheetSourceConfig source;
};

struct StructureConfig
{
  StructureType type = StructureType::ToastAndJam;
  std::vector<BulkLayerConfig> bulk_layers;
  std::vector<SheetConfig> sheets;
};

struct BulkMeshConfig
{
  int nx = 1;
  int ny = 1;
  std::vector<int> nz_per_layer;
};

struct SheetMeshDefaultConfig
{
  int nx = 1;
  int ny = 1;
};

struct SheetMeshOverrideConfig
{
  std::string sheet_id;
  int nx = 1;
  int ny = 1;
};

struct MeshConfig
{
  MeshSourceConfig source;

  BulkMeshConfig bulk;
  SheetMeshDefaultConfig sheet_default;
  std::vector<SheetMeshOverrideConfig> sheet_overrides;
};

struct ConstitutiveModelConfig
{
  std::string constitutive_model;
  std::map<std::string, double> parameters;
};

struct MaterialConfig
{
  std::optional<ConstitutiveModelConfig> bulk_thermal;
  std::optional<ConstitutiveModelConfig> bulk_mechanical;
  std::optional<ConstitutiveModelConfig> bulk_thermoelastic;

  std::optional<ConstitutiveModelConfig> sheet_thermal;
  std::optional<ConstitutiveModelConfig> sheet_mechanical;
  std::optional<ConstitutiveModelConfig> sheet_thermoelastic;
};

struct ThermalCouplingEntry
{
  std::string sheet;
  CouplingModel model = CouplingModel::ThermalExchange;
  std::map<std::string, double> parameters;
};

struct MechanicalCouplingEntry
{
  std::string sheet;
  CouplingModel model = CouplingModel::PenaltyDisplacementContinuity;
  std::map<std::string, double> parameters;
};

struct CouplingConfig
{
  std::vector<ThermalCouplingEntry> thermal;
  std::vector<MechanicalCouplingEntry> mechanical;
};

struct RegionConfig
{
  std::optional<std::string> face;
  std::optional<std::string> bulk;
  std::optional<std::string> sheet;
  std::vector<int> boundary_attributes;
};

struct ThermalBoundaryConditionConfig
{
  RegionConfig region;
  BoundaryConditionType type = BoundaryConditionType::Essential;
  std::optional<double> value;
  std::map<std::string, double> parameters;
};

struct MechanicalBoundaryConditionConfig
{
  RegionConfig region;
  BoundaryConditionType type = BoundaryConditionType::Essential;
  std::vector<std::string> components;
  std::vector<double> value;
  std::map<std::string, double> parameters;
};

struct BoundaryConditionConfig
{
  std::vector<ThermalBoundaryConditionConfig> thermal;
  std::vector<MechanicalBoundaryConditionConfig> mechanical;
};

struct LinearSolverConfig
{
  LinearSolverType type = LinearSolverType::Iterative;
  LinearSolverMethod method = LinearSolverMethod::MINRES;
  double relative_tolerance = 1.0e-10;
  double absolute_tolerance = 1.0e-14;
  int max_iterations = 500;
  int print_level = 1;
};

struct SolverConfig
{
  LinearSolverConfig linear;
};

struct OutputFormatConfig
{
  OutputFormat mesh = OutputFormat::VTK;
  OutputFormat fields = OutputFormat::VTK;
};

struct BoxProbeRegionConfig
{
  std::array<double, 3> min = {0.0, 0.0, 0.0};
  std::array<double, 3> max = {0.0, 0.0, 0.0};
};


struct ProbeConfig
{
  std::string id;
  std::string domain;    // currently only "bulk"
  std::string quantity;  // currently "temperature" or "strain"
  BoxProbeRegionConfig box;
};

struct OutputConfig
{
  std::string directory = "outputs";
  std::vector<std::string> fields;
  OutputFormatConfig format;
  std::vector<std::string> derived;
  std::vector<ProbeConfig> probes;
};

struct ProblemConfig
{
  std::string name;
  FormulationConfig formulation;
  TemperatureConfig temperature;
  StructureConfig structure;
  MeshConfig mesh;
  std::map<std::string, MaterialConfig> materials;
  CouplingConfig couplings;
  BoundaryConditionConfig boundary_conditions;
  SolverConfig solver;
  OutputConfig outputs;
};

} // namespace gsheet3d::app