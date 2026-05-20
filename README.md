# GSheet3D

GSheet3D is a finite element simulation framework for modeling coupled thermomechanical behavior in layered systems composed of 3D bulk materials and embedded 2D sheets. It is designed to support the analysis of thin-film stacks, interfacial mechanics, and Raman-observable strain in 2D heterostructures and microelectronic layered systems.

---

## Overview

- **Domains:** 3D bulk (elastic or thermoelastic) and 2D sheets (membrane-like)  
- **Primary unknowns:**  
  - Bulk: temperature \(T_b\), displacement \(u_b\)  
  - Sheet: temperature \(T_s\), displacement \(u_s\)  
- **Coupling:** Bulk and sheet interact through mechanical and thermal interface terms, including:  
  - Displacement continuity / penalty enforcement  
  - Thermal exchange  
  - Potential for compliant or cohesive interface models  
- **Physics Assumptions:**  
  - Small-strain linear elasticity  
  - Quasi-static mechanical equilibrium  
  - Steady or prescribed temperature  
  - One-way thermal-to-mechanical coupling  

---

## Typical Use Cases

- Thin films or membranes on substrates  
- Interfaces between heterogeneous materials  
- Thermal expansion mismatch analysis  
- Raman strain interpretation  
- Interfacial compliance and slip studies  
- Multi-layered electronic or photonic stacks  

**Simulation workflow:**

1. Load or generate meshes for bulk and sheet  
2. Define material properties  
3. Define fields  
4. Apply thermal boundary conditions or solve temperature field  
5. Assemble mechanical terms (elasticity + thermal strain)  
6. Apply bulk-sheet coupling  
7. Solve for displacement  
8. Extract strain for Raman comparison or diagnostics  

---

## Software Architecture

GSheet3D is organized into four conceptual layers:

### 1. Fields
- Represent unknown variables (e.g., temperature, displacement)  
- Own mesh reference, finite element collection, finite element space, and MFEM `GridFunction`  
- Types: `ScalarField`, `VectorField`  
- Fields **do not** assemble operators; they define unknown locations  
- Transient states are managed at the problem level  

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
  - `BulkSheetPenaltyTerm` (block-coupling)  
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
  - `TransientScalarProblem`  
  - `SteadyThermomechanicalProblem`  

---

## Software Dependencies

- **MFEM:** Finite element discretization, assembly, and solvers  
- **Catch2:** Unit and integration testing framework  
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
- Parent-to-submesh trace mapping  
- Block-penalty mechanical coupling  
- Scalar and vector problem infrastructure  
- Unit testing coverage  

---

## Incomplete / Growing Capabilities

- Bulk-sheet mechanical coupling via block terms (multi-sheet scaling)  
- Transient thermal and mechanical solvers  
- Thermal coupling between bulk and sheet  
- Interior embedded sheets  
- Cohesive interface and traction-separation models  
- Curved sheet mechanics  
- Advanced diagnostics: interface traction, energy partitioning, mismatch norms  
- Higher-level application workflows and UI integration  

---

## Immediate Development Priorities

- Robust testing of Neumann and convective BCs  
- Interface-coupling prototype for multi-block assembly  
- Sheet-bulk operator validation  
- Multi-material diffusion tests  
- Scalable term-level API for multiple sheets  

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

- Unit tests for each field, term, and boundary condition  
- Integration tests for coupled bulk-sheet systems  
- Matrix and energy comparisons for block vs. direct assembly  
- Verification of essential BC elimination and solver stability  


---

## Acknowledgements

This work was supported by the Empire State Development's Division of Science, Technology and Innovation (NYSTAR) Focus Center at RPI, C210117. Developed with the facilities and expertise from the Scientific Computation Research Center at RPI.

---

## Authorship

Created by Dr. Max Bloomfield, 2026. Offered under an MIT-style license for scientific and engineering use. Please cite use or development to Max Bloomfield ([https://chips.rpi.edu](https://chips.rpi.edu)) and acknowledge MFEM ([https://mfem.org](https://mfem.org)) and PUMI ([https://scorec.rpi.edu/software](https://scorec.rpi.edu/software)) where appropriate.