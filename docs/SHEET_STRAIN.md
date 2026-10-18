# Sheet strain output

Request `<sheet_id>_strain` in outputs.derived for element-area-averaged
VTK strain. For a box probe, use the sheet ID as domain and strain as quantity.

```yaml
outputs:
  directory: outputs/graphene_sheet_test
  derived: [graphene_sheet_strain]
  probes:
    - id: raman_spot
      domain: graphene_sheet
      quantity: strain
      region:
        type: box
        min: [4.0, 4.0, 2.9]
        max: [6.0, 6.0, 3.1]
```

The six components are xx, yy, zz, xy, yz, zx in global Cartesian
coordinates, with tensor shear (not engineering shear). They represent
total tangential infinitesimal strain, not thermal-eigenstrain-subtracted
elastic strain. For a horizontal sheet the biaxial mean is
(exx + eyy)/2; for any orientation it is half the trace.
For a planar sheet the two in-plane principal strains follow from the
eigenvalues of its tangential strain tensor.

The probe uses quadrature-point inclusion in the box, not exact geometric
clipping or optical weighting. CSV spatial_measure is area for sheet
probes and volume for bulk probes (formerly named volume).
