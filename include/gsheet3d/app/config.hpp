#pragma once

#include <map>
#include <optional>
#include <string>
#include <vector>

namespace gsheet3d::app
{

struct TimeConfig
{
  double t0 = 0.0;
  double t_end = 0.0;
  double dt = 0.0;
};

struct ThermalBodySourceConfig
{
  std::string id;
  std::string region;
  double value = 0.0;
};

struct FormulationConfig
{
  std::string regime = "steady";
  TimeConfig time;
  std::vector<ThermalBodySourceConfig> thermal_body_sources;
};

struct InPlaneSizeConfig
{
  double lx = 0.0;
  double ly = 0.0;
};

struct Origin3DConfig
{
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
};

struct BulkLayerConfig
{
  std::string id;
  double thickness = 0.0;
  InPlaneSizeConfig in_plane_size;
  Origin3DConfig origin;
  std::string material;
};

struct SheetConfig
{
  std::string id;
  std::string material;

  // For toast_and_jam
  std::optional<std::string> attached_to_bulk;
  std::optional<std::string> face;

  // For sandwich
  std::optional<std::string> lower_bulk;
  std::optional<std::string> upper_bulk;
};

struct StructureConfig
{
  std::string type; // sandwich | toast_and_jam
  int dimension = 3;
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
  BulkMeshConfig bulk;
  SheetMeshDefaultConfig sheet_default;
  std::vector<SheetMeshOverrideConfig> sheet_overrides;
};

struct ModelBlockConfig
{
  std::string constitutive_model;
  std::map<std::string, double> parameters;
};

struct MaterialConfig
{
  std::optional<ModelBlockConfig> bulk_thermal;
  std::optional<ModelBlockConfig> bulk_mechanical;
  std::optional<ModelBlockConfig> bulk_thermoelastic;

  std::optional<ModelBlockConfig> sheet_thermal;
  std::optional<ModelBlockConfig> sheet_mechanical;
  std::optional<ModelBlockConfig> sheet_thermoelastic;
};

struct ThermalCouplingConfig
{
  std::string id;
  std::string sheet;
  std::string model;
  std::map<std::string, double> parameters;
};

struct MechanicalCouplingConfig
{
  std::string id;
  std::string sheet;
  std::string model;
  std::map<std::string, double> parameters;
};

struct CouplingsConfig
{
  std::vector<ThermalCouplingConfig> thermal;
  std::vector<MechanicalCouplingConfig> mechanical;
};

struct RegionConfig
{
  std::optional<std::string> bulk;
  std::optional<std::string> face;
  std::optional<std::string> sheet;
};

struct ThermalBoundaryConditionConfig
{
  std::string field;
  RegionConfig region;
  std::string type; // essential | flux | convective
  std::optional<double> value;
  std::map<std::string, double> parameters;
};

struct MechanicalBoundaryConditionConfig
{
  std::string field;
  RegionConfig region;
  std::string type; // essential
  std::vector<std::string> components;
  std::vector<double> value;
};

struct BoundaryConditionsConfig
{
  std::vector<ThermalBoundaryConditionConfig> thermal;
  std::vector<MechanicalBoundaryConditionConfig> mechanical;
};

struct LinearSolverConfig
{
  std::string type = "iterative";      // iterative | direct
  std::string method = "minres";       // minres | gmres | cg | umfpack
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
  std::string mesh = "vtk";
  std::string fields = "vtk";
};

struct OutputConfig
{
  std::string directory = "outputs";
  std::vector<std::string> fields;
  OutputFormatConfig format;
  std::vector<std::string> derived;
};

struct ProblemConfig
{
  std::string name;
  FormulationConfig formulation;
  StructureConfig structure;
  MeshConfig mesh;
  std::map<std::string, MaterialConfig> materials;
  CouplingsConfig couplings;
  BoundaryConditionsConfig boundary_conditions;
  SolverConfig solver;
  OutputConfig outputs;
};

} // namespace gsheet3d::app