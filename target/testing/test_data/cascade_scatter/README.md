# Cascade-summing partner totals: CeeLo Monte-Carlo goldens

Used by `test_CascadeScatterModel.cpp`. This data checks `CascadeScatterModel`, which is the
held single-scatter correction of the cascade partners' total efficiency. It also checks the
production partner total `T + A` from `ShieldScatterAugment`, which the model corrects.

## Files

- `mc_partner_totals.csv`: one row per scene and energy. Columns:
  - `mode`, `case`, `material`, `energy_keV`, `distance_cm`, `front_ad_gcm2`
  - `ratio`, `ratio_unc`

  `ratio` is the scene's total (any-deposit) efficiency divided by that of a bare point at the
  same distance. `ratio_unc` is its one-sigma Monte-Carlo uncertainty.
- `detective_x_bare_total_10cm.csv`: the bare point's total efficiency at 10 cm, from the same Monte
  Carlo. Divided by the solid angle, it gives the intrinsic total that the test's detector model
  uses.

## How the data were made

The data were made on 2026-12-14, in the scratch study `scratch/20261214_cascade_scatter`.

- **Engine.** CeeLo `EfficiencyCalculator` full-physics Monte Carlo.
- **Detector.** The response in `../ceelo_drf/detective_x_response.xml`.
- **Statistics.** About 1% target precision, with up to 400 CPU-s per case.
- **Distance.** Measured from the detector face to the front of the shield or source.

The modes:

- **point**: a point at the centre of a solid sphere of `material`. The sphere's radial areal
  density is `front_ad_gcm2`.
- **shell**: the same, with the material moved out to a hollow shell. The shell's inner radius
  is given by the case, `rin<cm>`, and the inside is vacuum.
- **geom**: a point at the centre of a cylinder or box shield. The cases are:

  | case | shape | first | second | third |
  |---|---|---|---|---|
  | `cyl_endon_thickwall` | end-on cylinder | wall 4 cm | end 0.5 cm | — |
  | `cyl_endon_thickend` | end-on cylinder | wall 0.5 cm | end 4 cm | — |
  | `cyl_sideon_thickwall` | side-on cylinder | radius 0.5 cm | half-length 4 cm | — |
  | `cyl_endon_equal` | end-on cylinder | 2 cm | 2 cm | — |
  | `box_thinfront` | box | half-width 4 cm | half-height 4 cm | half-depth 0.5 cm |
  | `box_equal` | box | 2 cm | 2 cm | 2 cm |

  A point source sits in a 0.01 cm cavity. For Pb, `cyl_endon_thickwall` has a 2 cm wall and a
  0.3 cm end.
- **layers**: a point inside two concentric spherical shields, innermost first:
  - `Pb_then_water`: 0.3 cm Pb, then 6 cm water.
  - `water_then_Pb`: 6 cm water, then 0.3 cm Pb.
  - `Fe_then_Pb`: 1 cm Fe, then 0.4 cm Pb.
  - `Pb_then_Fe`: 0.4 cm Pb, then 1 cm Fe.
- **volume**: a uniformly distributed source in the material. The case names the shape, for
  example `cyl_end_r10_h10` is an end-on cylinder of radius 10 cm and height 10 cm. Three cases
  differ from that pattern:
  - `cyl_end_front_exp` is an exponential profile with a 0.3 cm relaxation length, measured
    from the face nearest the detector.
  - `cyl_end_thin` is 0.3 cm thick.
  - Cases ending in `_Fe1` or `_Pb03` have a shield of that thickness, in cm, wrapping the source.
  - `sph_r1p5_Fe03` and `sph_r1p5_Pb03` (materials `U+Fe`, `U+Pb`) are the 1.5 cm U sphere in a
    0.3 cm Fe or Pb can, the can's front 10 cm from the detector face: a dense source in a thin
    can. They were added on 2026-12-16 with a copy of the same harness, at about 0.4% precision
    (`scratch/20261215_thin_shield_offset/mc_thincan`, mode `thincan`).
- **volfep**: the same kind of sources, with each emission point weighted by the full-energy
  efficiency of the line named in the case. For example, `fepw1332` weights by the 1332 keV line.
  This is the weighting that summing-out of that line sees.

Rows whose ratio is below about 0.05 are skipped by the test, because there the partner is
absorbed and there is no summing-out left to get wrong.
