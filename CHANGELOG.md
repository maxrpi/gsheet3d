# Changelog

GSheet3D v0.10.0 extends the steady thermomechanical simulation framework for embedded and supported two-dimensional materials, with enhanced interface mechanics and quantitative strain analysis capabilities.

### New capabilities

**Directional interface mechanics**

- Independent normal and tangential interface stiffness parameters for modeling mechanically compliant bulk–sheet interfaces.
- Geometry-aware interface coupling based on local surface orientation.
- Continued support for isotropic displacement penalty coupling.

**Sheet strain analysis**

- Spatially resolved membrane strain tensor output in VTK format.
- Area-averaged sheet strain evaluation over user-defined spatial regions.
- Quantitative strain extraction suitable for comparison with spatially resolved Raman spectroscopy measurements.
- Support for arbitrarily oriented sheet surfaces.

**Interface diagnostics**

- Relative bulk–sheet displacement.
- Normal and tangential relative displacement.
- Interface traction vectors and their normal and tangential components.
- Stored interface elastic energy density.

### Corrections and improvements

- Corrected local vector degree-of-freedom indexing in bulk–sheet penalty assembly.
- Corrected thermal conductivity retrieval from material constitutive models.
- Extended YAML configuration and parameter validation.
- Improved numerical precision of CSV probe output.
- Updated documentation and sandwich simulation example.

### Verification

All automated regression tests pass, including new analytical tests for directional interface stiffness, membrane strain recovery, and interface traction and energy evaluation.

### Compatibility and scope

Existing scalar interface stiffness specifications remain supported. The probe CSV column previously named `volume` is now named `spatial_measure` to accommodate both surface and volume integration.

Interface mechanics remain linear and reversible. Frictional sliding, irreversible debonding, and nonlinear contact mechanics are outside the scope of this release.