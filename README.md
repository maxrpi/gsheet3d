# GSheet3D

GSheet3D is a finite element simulation framework for modeling coupled thermomechanical behavior in layered systems composed of 3D bulk materials and embedded 2D sheets. It is designed to support the analysis of thin-film stacks, interfacial mechanics, and Raman-observable strain in 2D heterostructures and microelectronic layered systems.

---

## Overview

- **Domains:** 3D bulk (elastic or thermoelastic) and 2D sheets (membrane-like)
- **Primary unknowns:**
  - Bulk: temperature \(T_b\), displacement \(u_b\)
  - Sheet: temperature \(T_s\), displacement \(u_s\)
- **Coupling:** Bulk and sheet interact through interface terms, including:
  - Displacement continuity / penalty enforcement
  - Linear interface compliance with independent normal and tangential stiffness
  - Extensible architecture for thermal exchange and cohesive interface models
- **Physics Assumptions:**
  - Small-strain linear elasticity
  - Quasi-static mechanical equilibrium
  - Steady or prescribed temperature
  - One-way thermal-to-mechanical coupling
  - Linear, reversible mechanical interface response

---

## Typical Use Cases

- Thin films or membranes on substrates
- Interfaces between heterogeneous materials
- Thermal expansion mismatch analysis
- Raman strain interpretation
- Interfacial compliance and relative displacement studies
- Interface traction and elastic energy analysis
- Multi-layered electronic or photonic stacks

**Simulation workflow:**

1. Load or generate meshes for bulk and sheet
2. Define material properties
3. Define fields
4. Apply thermal boundary conditions or prescribe temperature field
5. Assemble mechanical terms (elasticity + thermal strain)
6. Apply bulk-sheet coupling
7. Solve for displacement
8. Extract bulk and sheet strain for Raman comparison
9. Evaluate interface displacement, traction, and stored elastic energy

---

## Software Architecture

GSheet3D is organized into four conceptual layers:

### 1. Fields

- Represent unknown variables (e.g., temperature, displacement)
- Own mesh reference, finite element collection, finite element space, and MFEM `GridFunction`
- Types: `ScalarField`, `VectorField`
- Fields **do not** assemble operators; they define unknown locations

### 2. Boundary Conditions

- Objects associated with fields, specifying:
  - Boundary attributes (topological regions)
  - Values or coefficients
  - Derived quantities (e.g., `h*T_inf` for convective thermal BCs)
- Types: `ScalarEssentialBC`, `ScalarNaturalBC`, `ScalarConvectiveBC`, `VectorEssentialBC`, `VectorNaturalBC`

### 3. Terms

- Represent weak-form contributions
- Examples:
  - `BulkDiffusionTerm`
  - `SurfaceDiffusionTerm`
  - `BulkElasticityTerm`
  - `MembraneElasticityTerm`
  - `BulkThermalStrainTerm`
  - `MembraneThermalStrainTerm`
  - `BulkSheetPenaltyTerm` (isotropic or directional block-coupling)
- Assemble contributions to bilinear forms and block matrices, but **do not** solve systems

### 4. Problems

- Orchestrate the simulation workflow:
  1. Register fields, terms, and BCs
  2. Assemble forms
  3. Build linear/block systems
  4. Solve
  5. Recover solutions into fields
- Implemented types:
  - `SteadyLinearScalarProblem`
  - `SteadyLinearVectorProblem`
  - `SteadyBlockVectorProblem`

---

## Software Dependencies

- **MFEM:** Finite element discretization, assembly, and solvers
- **Catch2:** Unit and integration testing framework
- **yaml-cpp:** YAML-based simulation configuration
- **mp-units:** Physical units library
- Optional: PUMI/Simmetrix for unstructured or CAD-derived meshes

---

## Design Principles

- **Explicit geometry separation:** Bulk and sheet domains represented independently
- **Modular physics:** Small, composable term abstractions
- **MFEM integration:** Use MFEM conventions rather than replacing abstractions
- **Minimal hidden coupling:** Relationships between meshes are explicit
- **Field/term/problem separation:** Fields own unknowns, terms assemble contributions, problems orchestrate solves
- **Stable dual assembly pathways:** MFEM-native forms for single-mesh physics; block coupling for cross-mesh interactions

---

## Current Capabilities

- Steady-state bulk thermal diffusion
- Surface/sheet thermal diffusion
- 3D bulk elasticity
- 2D membrane elasticity
- Thermal strain contributions (bulk and sheet)
- Boundary-based sheet extraction
- Interior sheet extraction through promotion of tagged interface faces
- Parent-to-submesh trace mapping
- Block-penalty mechanical coupling
- Independent normal and tangential interface stiffness
- Geometry-aware interface coupling based on local surface orientation
- Bulk and sheet strain field output
- Volume-averaged bulk strain and area-averaged sheet strain over user-defined spatial regions
- Interface relative displacement, traction, and elastic energy density diagnostics
- YAML-based simulation configuration
- VTK field output and CSV probe output
- Scalar and vector problem infrastructure
- Unit testing coverage

### Interface Mechanics

Mechanical coupling supports both isotropic displacement penalty enforcement and directional interface compliance. Independent normal and tangential stiffness parameters allow the mechanical response of the interface to be distinguished in the normal and in-plane directions.

The directional formulation uses the local sheet surface normal and is independent of global coordinate orientation. Equal normal and tangential stiffnesses recover the isotropic penalty formulation.

The current interface model is linear and reversible.

### Strain Analysis and Diagnostics

Bulk and sheet strain tensors are available as spatially resolved VTK fields. Sheet strain is evaluated as the tangential infinitesimal strain tensor and expressed in global Cartesian coordinates.

Spatial probes support volume averaging of bulk strain and area averaging of sheet strain over user-defined box regions. These quantities provide a basis for comparison with spatially resolved Raman spectroscopy measurements.

Interface diagnostics include:

- Relative bulk-sheet displacement vector
- Normal relative displacement
- Tangential relative displacement magnitude
- Interface traction vector
- Normal traction
- Tangential traction magnitude
- Stored interface elastic energy per unit area

### Application Usage

Simulations can be configured using YAML input files and executed using:

```bash
gsheet3d run input.yaml
```

See [YAML Input Documentation](docs/YAML_INPUT.md) and [Sheet Strain Output](docs/SHEET_STRAIN.md) for configuration and output specifications.

---

## Incomplete / Growing Capabilities

- Bulk-sheet mechanical coupling via block terms (multi-sheet scaling)
- Transient thermal and mechanical solvers
- Thermal coupling between bulk and sheet
- General interior embedded sheet representations
- Frictional sliding and nonlinear contact mechanics
- Cohesive interface and traction-separation models
- Curved sheet mechanics
- Advanced diagnostics: energy partitioning, mismatch norms, and Raman-specific spatial weighting
- Higher-level application workflows and UI integration

---

## Immediate Development Priorities

- Extended testing of Neumann and convective BCs
- Extended sheet-bulk operator validation
- Multi-material diffusion tests
- Scalable term-level API for multiple sheets
- Quantitative validation of interface compliance models and Raman-comparable strain predictions

---

## Long-Term Goals

- Fully coupled thermomechanics with transient response
- Sheet mechanics and curved sheets
- Cohesive fracture and interface damage models
- Block solvers for large-scale HPC simulations
- Enhanced Raman-comparable diagnostics
- Multi-sheet and multi-physics extensions

---

## Testing and Validation

- Unit tests for fields, terms, and boundary conditions
- Integration tests for coupled bulk-sheet systems
- Matrix and energy comparisons for block vs. direct assembly
- Verification of essential BC elimination and solver stability
- Analytical verification of normal and tangential interface stiffness
- Analytical recovery of membrane strain from prescribed displacement fields
- Analytical verification of interface traction and stored elastic energy
- End-to-end thermomechanical simulation of embedded graphene sandwich structures


---

## Acknowledgements

This work was supported by the Empire State Development's Division of Science, Technology and Innovation (NYSTAR) Focus Center at RPI, C210117. Developed with the facilities and expertise from the Scientific Computation Research Center at RPI.

---

## Authorship

Created by Dr. Max Bloomfield, 2026. Offered under an MIT-style license for scientific and engineering use. Please cite use or development to Max Bloomfield ([https://chips.rpi.edu](https://chips.rpi.edu)) and acknowledge MFEM ([https://mfem.org](https://mfem.org)) and PUMI ([https://scorec.rpi.edu/software](https://scorec.rpi.edu/software)) where appropriate.