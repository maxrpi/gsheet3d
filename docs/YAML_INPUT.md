# GSheet3D YAML Input Reference

This document describes the YAML input format expected by the current GSheet3D application reader for the supported user workflow.

The supported workflow assumes a PUMI model and mesh input. Generated Cartesian meshes and other development/test-only paths are intentionally omitted from this user-facing specification.

The YAML file is the problem specification. It defines the simulation name, formulation, temperature setup, structure, PUMI mesh source, materials, couplings, boundary conditions, solver controls, output fields, and output probes.

This reference is aligned with the current `yaml_reader.cpp` implementation. It uses the names expected by the reader, even where those names differ from earlier design sketches.

---

## Command Line Use

Typical command signature:

```bash
gsheet3d run <input.yaml>
```

or, depending on how the executable is installed:

```bash
./gsheet3d <input.yaml>
```

The YAML file supplies the simulation definition. Output paths, solver settings, requested fields, and probes are specified in the YAML file.

---

## Top-Level Structure

The reader expects a top-level `problem` key. Most configuration sections live under `problem`.

```yaml
problem:
  name: example_case

  formulation:
    regime: steady

  temperature:
    initializer: uniform
    reference_temperature: 25.0
    T: 50.0

  structure:
    type: sandwich
    bulk_layers: []
    sheets: []

  mesh:
    type: pumi
    model_file: data/example.dmg
    mesh_file: data/example.smb

  materials: {}

  couplings:
    thermal: []
    mechanical: []

  boundary_conditions:
    thermal: []
    mechanical: []

  solver:
    linear:
      type: iterative
      method: cg
      relative_tolerance: 1.0e-12
      absolute_tolerance: 0.0
      max_iterations: 500
      print_level: 1

  outputs:
    directory: output/example_case
    fields: []
    derived: []
```

---

## Attribute Terminology

The YAML schema uses several different kinds of mesh labels. They are not interchangeable.

| YAML key | Meaning |
|---|---|
| `region_attributes` | Volume/domain element attributes, used for bulk material regions. |
| `boundary_attributes` | Boundary face/facet attributes, used for boundary conditions. |
| `face_attributes` | Tagged face attributes, used to identify sheet/interface faces. |
| `attributes` | Accepted shorthand inside `sheet.source` for face attributes. |
| `region` | Generic selector block used by boundary-condition entries. Despite the name, it usually selects boundary faces for BCs. |

For boundary conditions, use `boundary_attributes`.

For bulk material assignment, use `region_attributes`.

For sheet extraction from tagged faces, use `face_attributes` or `attributes` inside `source`.

---

## `problem`

The `problem` section is required and contains the full simulation definition.

```yaml
problem:
  name: pumi_sandwich_thermoelastic
```

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `name` | string | yes | Human-readable case name. Used for diagnostics and output naming. |

---

## `formulation`

The `formulation` section selects the time regime and optional body sources.

For the current supported workflow, use:

```yaml
formulation:
  regime: steady
```

### Fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `regime` | string | yes, if `formulation` is present | Time regime. Supported user-facing value: `steady`. |
| `body_sources.thermal` | list | no | Thermal body sources. |

Although the reader recognizes `transient`, transient simulations are not part of the supported user-facing PUMI workflow described here.

### Thermal body sources

```yaml
formulation:
  regime: steady
  body_sources:
    thermal:
      - region_id: substrate
        value: 1.0e6
```

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `region_id` | string | yes | User-facing bulk layer id. |
| `value` | number | yes | Volumetric heat-generation value in the chosen unit system. |

---

## `temperature`

The `temperature` section defines the reference temperature and optional initial or prescribed temperature field.

```yaml
temperature:
  initializer: uniform
  reference_temperature: 25.0
  T: 50.0
```

### Fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `initializer` | string | yes, if `temperature` is present | Supported values: `none`, `uniform`. |
| `reference_temperature` | number | yes | Stress-free/reference temperature used by thermal strain terms. |
| `T` | number | required when `initializer: uniform` | Uniform temperature value. |

For steady thermoelastic simulations, thermal strain is driven by the difference between `T` and `reference_temperature`.

---

## `structure`

The `structure` section is required. It defines the conceptual layered structure, material assignments, and sheet definitions.

For the current user-facing PUMI workflow, the important structure type is `sandwich`.

```yaml
structure:
  type: sandwich

  bulk_layers:
    - id: substrate
      thickness: 3.0
      in_plane_size:
        x: 10.0
        y: 10.0
      material: SiO2
      region_attributes: [1]

    - id: cap
      thickness: 0.5
      in_plane_size:
        x: 3.0
        y: 3.0
      material: BN
      region_attributes: [2]

  sheets:
    - id: graphene
      material: graphene
      source:
        type: face_attributes
        face_attributes: [7]
```

### Structure fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `type` | string | yes | Structure type. Supported user-facing value: `sandwich`. |
| `bulk_layers` | list | yes for bulk simulations | Bulk layer definitions. |
| `sheets` | list | yes for sheet-coupled simulations | Sheet/interface definitions. |

The reader also recognizes `toast_and_jam`, but that path is not documented here as a supported user-facing PUMI workflow.

### Bulk layer fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `id` | string | yes | User-facing layer id. |
| `thickness` | number | yes | Layer thickness. |
| `in_plane_size` | map | yes | Layer in-plane dimensions. |
| `in_plane_size.x` or `in_plane_size.lx` | number | yes | X extent. |
| `in_plane_size.y` or `in_plane_size.ly` | number | yes | Y extent. |
| `material` | string | yes | Material id from `materials`. |
| `region_attributes` | list[int] | no, but recommended for PUMI | Volume/domain attributes assigned to this layer. |

For PUMI meshes, `region_attributes` must match the volume/domain attributes present in the imported mesh.

### Sheet fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `id` | string | yes | User-facing sheet id. |
| `material` | string | yes | Material id from `materials`. |
| `source` | map | yes | Sheet source definition. |

---

## `sheet.source`

The sheet source controls how the sheet is identified or extracted.

For PUMI workflows, the expected path is usually face-attribute based:

```yaml
source:
  type: face_attributes
  face_attributes: [7]
```

The reader also accepts this shorthand:

```yaml
source:
  type: face_attributes
  attributes: [7]
```

### Fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `type` | string | yes | Supported user-facing value: `face_attributes`. |
| `face_attributes` | list[int] | yes, unless using `attributes` | Face-attribute list. |
| `attributes` | list[int] | yes, unless using `face_attributes` | Shorthand for face attributes. |

The reader also recognizes `boundary_face`, but this is not the preferred documented path for PUMI-driven user cases. Use tagged face attributes when possible.

Interior embedded sheets require the mesh/model to contain appropriate tagged or promoted interface faces and require corresponding support in the current build.

---

## `mesh`

The `mesh` section is required. For supported user-facing runs, it should specify a PUMI model and mesh.

### Preferred PUMI form

```yaml
mesh:
  type: pumi
  model_file: data/sandwich.dmg
  mesh_file: data/sandwich.smb
```

### Equivalent nested-source form

```yaml
mesh:
  source:
    type: pumi
    model_file: data/sandwich.dmg
    mesh_file: data/sandwich.smb
```

### Fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `type` | string | yes, unless using `source.type` | Must be `pumi`. |
| `model_file` | path | yes | PUMI/geometric model file. |
| `mesh_file` | path | yes | PUMI mesh file. |
| `source.type` | string | yes, if using nested form | Must be `pumi`. |
| `source.model_file` | path | yes, if using nested form | PUMI/geometric model file. |
| `source.mesh_file` | path | yes, if using nested form | PUMI mesh file. |

Generated Cartesian meshes are used in tests and development but are not part of the supported user-facing input specification.

### Optional sheet mesh controls

The reader accepts sheet mesh controls, but PUMI cases normally derive sheet geometry from the mesh/model data. Use these only if the current build path consumes them.

```yaml
mesh:
  type: pumi
  model_file: data/sandwich.dmg
  mesh_file: data/sandwich.smb

  sheets:
    default:
      cells:
        nx: 20
        ny: 20

    overrides:
      graphene:
        cells:
          nx: 40
          ny: 40
```

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `sheets.default.cells.nx` | integer | no | Default sheet x-cell count. |
| `sheets.default.cells.ny` | integer | no | Default sheet y-cell count. |
| `sheets.overrides.<sheet_id>.cells.nx` | integer | no | Sheet-specific x-cell count. |
| `sheets.overrides.<sheet_id>.cells.ny` | integer | no | Sheet-specific y-cell count. |

---

## `materials`

The `materials` section is required. It maps material names to one or more constitutive model blocks.

The current reader expects named constitutive sections such as `bulk_thermal`, `bulk_mechanical`, `bulk_thermoelastic`, `sheet_thermal`, `sheet_mechanical`, and `sheet_thermoelastic`.

```yaml
materials:
  SiO2:
    bulk_thermal:
      constitutive_model: isotropic
      parameters:
        kappa: 1.4

    bulk_mechanical:
      constitutive_model: isotropic_linear_elastic
      parameters:
        E: 7.0e10
        nu: 0.17

    bulk_thermoelastic:
      constitutive_model: isotropic_thermal_strain
      parameters:
        alpha: 5.0e-7

  graphene:
    sheet_mechanical:
      constitutive_model: isotropic_membrane
      parameters:
        E: 1.0e12
        nu: 0.16
        thickness: 3.5e-10

    sheet_thermoelastic:
      constitutive_model: isotropic_sheet_thermal_strain
      parameters:
        alpha: -6.0e-6
        thickness: 3.5e-10
```

### Material block shape

Each constitutive block has the same form:

```yaml
some_constitutive_block:
  constitutive_model: model_name
  parameters:
    parameter_name: value
```

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `constitutive_model` | string | yes | Model identifier consumed by the builders/material library. |
| `parameters` | map[string, number] | no | Numeric model parameters. |

### Supported material blocks

| Block | Intended use |
|---|---|
| `bulk_thermal` | Bulk thermal conductivity model. |
| `bulk_mechanical` | Bulk elastic model. |
| `bulk_thermoelastic` | Bulk thermal expansion / thermal strain model. |
| `sheet_thermal` | Sheet thermal model. |
| `sheet_mechanical` | Sheet membrane mechanical model. |
| `sheet_thermoelastic` | Sheet thermal expansion / thermal strain model. |

The YAML reader stores constitutive model names and parameter maps. Exact supported `constitutive_model` names and parameter keys are interpreted by the downstream material builders.

---

## `couplings`

The `couplings` section defines thermal and mechanical sheet couplings. The key is plural: `couplings`.

```yaml
couplings:
  mechanical:
    - sheet: graphene
      model: penalty_displacement_continuity
      parameters:
        stiffness: 1.0e12
```

Optional thermal coupling form:

```yaml
couplings:
  thermal:
    - sheet: graphene
      model: thermal_exchange
      parameters:
        conductance: 1.0e6
```

### Thermal coupling fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `sheet` | string | yes | Sheet id. |
| `model` | string | yes | Supported parsed value: `thermal_exchange`. |
| `parameters` | map[string, number] | no | Coupling parameters. |

### Mechanical coupling fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `sheet` | string | yes | Sheet id. |
| `model` | string | yes | Supported parsed value: `penalty_displacement_continuity`. |
| `parameters` | map[string, number] | no | Coupling parameters, such as penalty stiffness. |

The mechanical interface model is penalty-based. Specify either `stiffness` (isotropic) or both `tangential_stiffness` and `normal_stiffness`:

```yaml
couplings:
  mechanical:
    - sheet: graphene
      model: penalty_displacement_continuity
      parameters:
        tangential_stiffness: 1.0e10
        normal_stiffness: 1.0e12
```

All stiffnesses must be finite and strictly positive, in units of traction per displacement. The directional model uses the local sheet normal and is linear and reversible; it does not model friction, damage, or unilateral contact. Equal normal and tangential stiffnesses recover the isotropic model.

---

## `boundary_conditions`

The `boundary_conditions` section defines thermal and mechanical constraints.

The reader expects `thermal` and `mechanical` to be lists of boundary-condition entries. It does not expect nested groups such as `essential: [...]` under `thermal`.

Correct shape:

```yaml
boundary_conditions:
  thermal:
    - region:
        boundary_attributes: [5]
      type: essential
      value: 25.0

    - region:
        boundary_attributes: [10]
      type: natural
      value: 1.0

  mechanical:
    - region:
        boundary_attributes: [5]
      type: essential
      components: [x, y, z]
      value: [0.0, 0.0, 0.0]
```

### Boundary-condition `region` selector

Each boundary condition entry must contain a `region` block. In this context, `region` is a generic selector, not necessarily a 3D volume region.

For ordinary boundary conditions, the important selector is:

```yaml
region:
  boundary_attributes: [5]
```

This applies the condition to boundary faces/facets carrying boundary attribute `5`.

Multiple boundary attributes may be listed:

```yaml
region:
  boundary_attributes: [5, 6, 7]
```

This applies the same boundary condition to all selected boundary-face attribute sets.

The reader also accepts optional labels inside the `region` block:

```yaml
region:
  face: zmin
  bulk: substrate
  sheet: graphene
  boundary_attributes: [5]
```

### Region selector fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `face` | string | no | Named face label. |
| `bulk` | string | no | Bulk region id. |
| `sheet` | string | no | Sheet id. |
| `boundary_attributes` | list[int] | no, but normally required in practice | Boundary face/facet attributes. |

At present, `boundary_attributes` is the explicit way to identify boundary faces for BC application.

### Thermal BC fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `region` | map | yes | Region selector. |
| `type` | string | yes | Supported values: `essential`, `natural`, `convective`. |
| `value` | number | optional | Scalar BC value. |
| `parameters` | map[string, number] | optional | Parameters for BC models, such as `h` and `T_inf`. |

### Mechanical BC fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `region` | map | yes | Region selector. |
| `type` | string | yes | Supported values parsed by reader: `essential`, `natural`, `convective`. Mechanical use should generally be `essential` or `natural`. |
| `components` | list[string] | no | Component labels, such as `[x, y, z]`. |
| `value` | list[number] | no | Vector values. |
| `parameters` | map[string, number] | optional | Additional numeric BC parameters. |

### Boundary-condition type values

| Value | Meaning |
|---|---|
| `essential` | Prescribed value / Dirichlet-type condition. |
| `natural` | Natural flux or traction-type condition. |
| `convective` | Robin/convective thermal condition. |

For thermal convection, the intended form is:

```text
-n · (k grad T) = h (T - T_inf)
```

with `h` and `T_inf` supplied under `parameters`.

---

## `solver`

The `solver` section controls linear solver selection and tolerances.

```yaml
solver:
  linear:
    type: iterative
    method: cg
    relative_tolerance: 1.0e-12
    absolute_tolerance: 0.0
    max_iterations: 500
    print_level: 1
```

### Fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `linear.type` | string | yes | Supported values: `direct`, `iterative`. |
| `linear.method` | string | yes | Supported values: `umfpack`, `cg`, `minres`, `gmres`. |
| `linear.relative_tolerance` | number | yes | Relative convergence tolerance. |
| `linear.absolute_tolerance` | number | yes | Absolute convergence tolerance. |
| `linear.max_iterations` | integer | yes | Maximum solver iterations. |
| `linear.print_level` | integer | yes | Solver verbosity. |

---

## `outputs`

The `outputs` section controls primary fields, derived fields, output format, and probes.

```yaml
outputs:
  directory: output/pumi_sandwich
  fields:
    - bulk_temperature
    - bulk_displacement
    - sheet_displacement
  derived:
    - bulk_strain
  format:
    mesh: vtk
    fields: vtk
```

### Fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `directory` | path | yes, if `outputs` is present | Output directory. |
| `fields` | list[string] | no | Requested primary fields. |
| `derived` | list[string] | no | Requested derived fields. |
| `format.mesh` | string | no | Mesh output format. Supported parsed value: `vtk`. |
| `format.fields` | string | no | Field output format. Supported parsed value: `vtk`. |

---

## `outputs.probes`

Output probes are defined under `outputs`, not as a separate top-level `probes` section.

```yaml
outputs:
  directory: output/pumi_sandwich
  probes:
    - id: raman_spot_strain
      domain: bulk
      quantity: strain
      region:
        type: box
        min: [4.0, 4.0, 2.9]
        max: [6.0, 6.0, 3.1]
```

### Probe fields

| Key | Type | Required | Meaning |
|---|---:|---:|---|
| `id` | string | yes | Probe identifier. |
| `domain` | string | yes | Domain to evaluate, such as `bulk` or `sheet`. |
| `quantity` | string | yes | Quantity to evaluate, such as `temperature` or `strain`. |
| `region` | map | yes | Probe region. |
| `region.type` | string | yes | Current supported value: `box`. |
| `region.min` | list[number] | yes | Three-entry box minimum point. |
| `region.max` | list[number] | yes | Three-entry box maximum point. |

The reader currently supports only box-shaped probe regions. Each component of `region.max` must be greater than the corresponding component of `region.min`.

---

## Complete Example: PUMI Sandwich Thermoelastic Case

```yaml
problem:
  name: pumi_sandwich_thermoelastic

  formulation:
    regime: steady

  temperature:
    initializer: uniform
    reference_temperature: 25.0
    T: 50.0

  structure:
    type: sandwich

    bulk_layers:
      - id: substrate
        thickness: 3.0
        in_plane_size:
          x: 10.0
          y: 10.0
        material: SiO2
        region_attributes: [1]

      - id: cap
        thickness: 0.5
        in_plane_size:
          x: 3.0
          y: 3.0
        material: BN
        region_attributes: [2]

    sheets:
      - id: graphene
        material: graphene
        source:
          type: face_attributes
          face_attributes: [7]

  mesh:
    type: pumi
    model_file: data/sandwich.dmg
    mesh_file: data/sandwich.smb

  materials:
    SiO2:
      bulk_thermal:
        constitutive_model: isotropic
        parameters:
          kappa: 1.4

      bulk_mechanical:
        constitutive_model: isotropic_linear_elastic
        parameters:
          E: 7.0e10
          nu: 0.17

      bulk_thermoelastic:
        constitutive_model: isotropic_thermal_strain
        parameters:
          alpha: 5.0e-7

    BN:
      bulk_thermal:
        constitutive_model: isotropic
        parameters:
          kappa: 30.0

      bulk_mechanical:
        constitutive_model: isotropic_linear_elastic
        parameters:
          E: 8.0e10
          nu: 0.20

      bulk_thermoelastic:
        constitutive_model: isotropic_thermal_strain
        parameters:
          alpha: 1.0e-6

    graphene:
      sheet_mechanical:
        constitutive_model: isotropic_membrane
        parameters:
          E: 1.0e12
          nu: 0.16
          thickness: 3.5e-10

      sheet_thermoelastic:
        constitutive_model: isotropic_sheet_thermal_strain
        parameters:
          alpha: -6.0e-6
          thickness: 3.5e-10

  couplings:
    mechanical:
      - sheet: graphene
        model: penalty_displacement_continuity
        parameters:
          stiffness: 1.0e12

  boundary_conditions:
    mechanical:
      - region:
          boundary_attributes: [1]
        type: essential
        components: [x, y, z]
        value: [0.0, 0.0, 0.0]

  solver:
    linear:
      type: iterative
      method: cg
      relative_tolerance: 1.0e-12
      absolute_tolerance: 0.0
      max_iterations: 500
      print_level: 1

  outputs:
    directory: output/pumi_sandwich
    fields:
      - bulk_temperature
      - bulk_displacement
      - sheet_displacement
    derived:
      - bulk_strain
    format:
      mesh: vtk
      fields: vtk
    probes:
      - id: raman_spot_strain
        domain: bulk
        quantity: strain
        region:
          type: box
          min: [4.0, 4.0, 2.9]
          max: [6.0, 6.0, 3.1]
```

---

## Notes on Units

GSheet3D currently expects a consistent unit system. The YAML reader does not perform automatic unit conversion.

A common convention is:

- length: meters or microns, consistently
- temperature: Celsius or Kelvin differences, consistently
- Young's modulus: pressure units consistent with the chosen length/force system
- thermal conductivity: units consistent with the thermal equation scaling
- coefficient of thermal expansion: inverse temperature

The most important rule is consistency across geometry, material constants, boundary conditions, and coupling parameters.

---

## Current Limitations

The YAML schema reflects an incomplete but growing application layer.

Known limitations:

- Only the PUMI model/mesh input path is documented as supported here.
- Mechanical bulk-sheet coupling is currently penalty-based.
- Full traction-separation and cohesive interface laws are future work.
- Interior embedded sheets require appropriate face tagging and current-build support.
- Transient thermal and transient mechanical solve paths are not part of this supported user-facing workflow.
- PUMI examples depend on correct region, boundary, and face attributes being present in the mesh/model files.
- Constitutive model names and parameter names are interpreted by downstream builders, not by the YAML reader itself.

---

## Validation Checklist

Before running a case, verify:

1. The YAML has a top-level `problem` key.
2. `mesh.type` is `pumi`.
3. Mesh and model files exist.
4. `structure.bulk_layers[].region_attributes` match volume/domain attributes in the PUMI mesh.
5. Sheet `face_attributes` match tagged faces or promoted interface faces.
6. Every material referenced by `structure` exists in `materials`.
7. Every constitutive model name is supported by the current builders.
8. Boundary-condition `boundary_attributes` exist in the mesh boundary attribute set.
9. Mechanical problems have enough essential BCs to remove rigid body modes.
10. Output directory is writable.
11. Solver tolerances are appropriate for penalty stiffness and mesh size.
