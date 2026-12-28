---
name: interspec-activity-fit
description: >-
  Determines radioactive source activities and shielding parameters from identified peaks
  using InterSpec MCP tools. Covers fitting modes, geometry configuration, shielding models,
  trace sources, age fitting, and result interpretation. Use when fitting source activity,
  determining shielding thickness, or estimating dose-relevant quantities.
metadata:
  author: InterSpec
  version: "0.1"
---

# Activity and Shielding Fitting Workflow

Determine the activity (Bq or Ci) and shielding parameters for identified radioactive sources.

## Prerequisites

Before fitting, verify:
1. **Detector efficiency loaded**: Call `detector_efficiency_function_info` (no args). If not loaded, use `available_detector_efficiency_functions` then `load_detector_efficiency_function`.
2. **Peaks assigned to nuclides**: Call `get_peaks` with `{"filter": "analysis"}` and verify peaks have source assignments.
3. **Peaks marked for fitting**: Check the `useForShieldingSourceFit` attribute on analysis peaks. Use `mark_peaks_for_activity_fit` or `edit_analysis_peak` with `useForShieldingSourceFit` to adjust.

## Detector Efficiency Types

The loaded DRF type fundamentally affects how fits are configured. Use `detector_efficiency_function_info` to check.

### Far-Field (FarField) DRFs
Characterize the detector's intrinsic or absolute efficiency as a function of energy, independent of source geometry. The source-to-detector distance and the detector's crystal diameter and setback are used to compute the geometric solid angle.

**Distance convention:** `distance` is always from the CENTER of the source (a sphere's or cylinder's center, not its surface) to the FACE of the detector (the front of its endcap). The detector response accounts for how far behind the face the crystal sits - never add the setback yourself, and never give a surface-to-face gap. E.g., a 5 cm radius sphere whose surface is 20 cm from the detector face is at `distance: "25 cm"`.

- **FarFieldIntrinsic**: Efficiency is the probability that a photon hitting the detector face produces a full-energy count. Requires `distance` and detector diameter (stored in the DRF) to compute activity.
- **FarFieldAbsolute**: Efficiency is measured at a specific characterization distance. Requires `distance` to scale.

With far-field DRFs, you **must specify distance** in the fit configuration. Fitted activity is in absolute units (Bq, Ci).  These DRFs are valid to be used at any distance, although very close up (less than ~10 cm), the far-field approximation breaks down, so accuracy is reduced.

### Fixed-Geometry (FixedGeom) DRFs
Characterize the detector for a specific, fixed measurement geometry (e.g., a sample sitting directly on the detector face in a specific container). The efficiency already accounts for the geometry, so no distance parameter is needed.

- **FixedGeomTotalAct**: Activity result is total activity in the sample.
- **FixedGeomActPerCm2**: Activity result is per unit area (Bq/cm2).
- **FixedGeomActPerM2**: Activity result is per unit area (Bq/m2).
- **FixedGeomActPerGram**: Activity result is per unit mass (Bq/g).

With fixed-geometry DRFs, **do not specify distance** (it is not meaningful). Shielding and geometry options are generally not applicable. The fit yields activity directly in the units implied by the DRF type.

### Impact on Fit Configuration
- **Far-field**: Specify distance, geometry, and shielding as needed. This is the most common case.
- **Fixed-geometry**: Omit distance. Use `activity_fit_one_off` with just `peak_energies` and `geometry: "Spherical"` (or use `activity_fit` from app state). The result activity units are determined by the DRF type.

## Fitting Modes

### `activity_fit` (from app state)
Uses the GUI configuration. Best when:
- User has set up the fit interactively
- You want results reflected in the GUI
- Iterating on an existing configuration

### `activity_fit_one_off` (custom)
Fully specified fit, does not modify GUI state. Best for:
- Quick exploratory fits
- "What-if" scenarios
- When you want full control over all parameters

## Configuration

### Default Assumptions
- **Geometry**: Spherical (point source) unless extended source is mentioned
- **Distance**: 100 cm (but return an error if not specified for non-fixed-geometry detectors)
- **Shielding**: None unless user mentions shielding
- **Age fitting**: OFF unless user mentions age or nuclide has rich progeny
- **Trace source activity type**: `per_cm3` unless specified otherwise

### Geometry Selection

| User describes... | Geometry |
|---|---|
| Point source, nothing specific | Spherical |
| Pipe, cylinder, rod | CylinderSideOn or CylinderEndOn |
| Plate between a point source and the detector | Spherical, with a layer of the plate's thickness (a point source in a cylinder is at its center, with only half of the innermost layer's length in front of it) |
| Source that is itself a box or plate | CylinderEndOn, with the same thickness and face area (these tools can not add layers to Rectangular; the user can, in the app) |
| Ground/surface contamination | CylinderEndOn (~1 cm Air shielding with trace source, large radius ~100m) |

### Shielding Configuration

Shielding layers are ordered from innermost (closest to source) to outermost:

```json
{
  "shielding": [
    {"material": "Fe", "radial_thickness": "0.5 cm"},
    {"material": "Pb", "fit_thickness": true}
  ]
}
```

- If `radial_thickness` is specified, it's fixed. If omitted, thickness is fit.
- Use `fit_thickness: true` to explicitly fit even when a starting value is provided.
- For the cylinder geometries give `radius` and `length` instead: the radius and full length of the innermost layer, but for the layers around it the thickness on the side, and at each end.
- Add `density_g_per_cm3` when the real object's density differs from the material's default (compacted powder, an alloy variant); the composition is unchanged.
- Material can be an element symbol (Fe, Pb) or a material name from `get_materials`.

### Trace Sources

For volumetric contamination distributed within a shielding layer:

```json
{
  "shielding": [{
    "material": "Al",
    "radial_thickness": "5 mm",
    "trace_sources": [{
      "nuclide": "Cs137",
      "activity": "1 Bq/cm3",
      "fit_activity": true
    }]
  }]
}
```

Activity types auto-detected from units: `Bq/cm3` -> per_cm3, `Bq/g` -> per_gram, `uCi` -> total_activity. For `exponential`, give `activity_type` and an activity per area (`20 Bq/m2`).

### Surface Contamination

Model surface or ground contamination as a thin disk of Air with a trace source, using CylinderEndOn geometry:

```json
{
  "peak_energies": [661.7],
  "distance": "100 cm",
  "geometry": "CylinderEndOn",
  "shielding": [{
    "material": "Air",
    "length": "1 cm",
    "radius": "100 m",
    "trace_sources": [{
      "nuclide": "Cs137",
      "activity": "1 Bq/cm3",
      "fit_activity": true
    }]
  }]
}
```

The thin length (1 cm) makes it effectively a surface source. The large radius (100 m) models a wide-area contamination. Adjust radius to match the actual contaminated area (if known), or make large enough that the entire contributing area is effectively captured.

## Peak Selection

### For `activity_fit_one_off`
Specify peak energies directly via `peak_energies`; they are used whether or not they are marked for fitting. Only include peaks of the isotopes of interest.

### For `activity_fit` (app state)
Needs no arguments (it does not accept `peak_energies`; `detail: "full"` gives more of the result), and uses the peaks with the `useForShieldingSourceFit` flag. To manage:
- `mark_peaks_for_activity_fit` - Batch mark/unmark by energy
- `edit_analysis_peak` with `useForShieldingSourceFit` - Individual peaks

**Important**: Only include peaks of nuclides whose activity you want to fit. Unmark NORM peaks (K-40, Ra-226, Th-232) if fitting non-NORM sources.

## Age Fitting

Enable age fitting when:
- User explicitly requests it
- Nuclide has >=2 progeny peaks (check `num_progeny_peaks` in `get_shielding_source_config`)
- The nuclide's age is potentially fittable (check `age_potentially_fittable` - not allowed for equilibrium-limited nuclides like Cs-137)

Isotopes of the same element typically share age (e.g., U-235 and U-238). Use `same_age_isotopes: true`.

## Summing Corrections

For sources close to the detector, or at high dead time, peak counts are affected by summing:

- **Cascade (true-coincidence) summing** - cascade emitters (Co-60, Ba-133, Eu-152, Na-22, ...) within ~15 cm. Enable with `set_fit_options` `correct_for_cascade_summing: true`; needs a detector efficiency function with total-efficiency information (a Monte-Carlo characterization).
- **Random (pile-up) summing** - when dead time is high (roughly 10% or more), or `sum_peak_check` finds random sums. Enable with `correct_for_random_summing: true`. The resolving time is fit from sum peaks used in the fit: mark each with `edit_analysis_peak`, passing `sum_peak_check`'s `userLabel` (e.g. `"Cs137 661.66+661.66 keV"`, `"Ba133 80.998+356.013 keV"`) as `source`. A sum peak whose two lines are a cascade of a fit nuclide also gets its cascade counts when `correct_for_cascade_summing` is on (otherwise a note says random summing is being fit to cascade counts). Every sum peak used sets the resolving time; `random_summing.notes` points out ones that disagree with the others or are mostly cascade summing - consider un-marking those. Without sum peaks, give `random_sum_time_us`. The result's `random_summing` reports the resolving time, the percent of counts lost, and each sum peak's random/cascade/line breakdown.

## Executing the Fit

### One-off Example

```json
{
  "peak_energies": [1173.2, 1332.5],
  "distance": "100 cm",
  "geometry": "Spherical",
  "shielding": [
    {"material": "Fe", "radial_thickness": "0.5 cm", "fit_thickness": true}
  ]
}
```

### App State Workflow

1. `get_shielding_source_config` - Review current configuration
2. `modify_shielding_source_config` - Adjust as needed (add shielding, set distance, etc.)
3. `mark_peaks_for_activity_fit` - Ensure correct peaks are marked
4. `activity_fit` - Execute the fit

## Interpreting Results

| Metric | Good | Acceptable | Poor |
|---|---|---|---|
| Chi2/DOF | ~1.0 | 0.5 - 2.0 | > 3.0 |
| Activity uncertainty | < 50% of value | < 100% | > 100% (weak constraint) |

Check per-peak observed over predicted (`solution_to_peak_comparison`; `"detail": "full"` adds the gamma lines and shield attenuations behind each peak). If low-energy peaks are over-predicted (observed over predicted below 1), the model needs more shielding; if they are under-predicted, less.

### Shielding Atomic-Number Check (`pull_trend_diagnostic`)

The fit result includes a `pull_trend_diagnostic` object that analyzes the trend of per-peak
residuals vs energy to judge the modeled shielding's effective atomic number (AN). Its
`atomic_number_status` field is **always present** and is one of:

| `atomic_number_status` | Meaning |
|---|---|
| `consistent` | The data **could** resolve an AN error of this size, and none was found → the shielding's effective AN is consistent with the data. |
| `too_low` | Residuals indicate the modeled shielding's effective AN is likely too low (true shielding is heavier). |
| `too_high` | Residuals indicate the modeled shielding's effective AN is likely too high (true shielding is lighter). |
| `not_determinable` | The data **lack the statistical power** to resolve the AN (e.g. no low-energy high-significance peaks, or no shielding in the model). This is inconclusive — **do NOT** treat it as "AN is correct". |

Key distinction: `consistent` vs `not_determinable` is about whether the data even *had power* to
judge AN. Only `consistent` supports the AN; `not_determinable` says nothing either way.

Other fields: `conclusion` (also flags `shielding_amount_too_low`/`shielding_amount_too_high` when
the *amount* rather than AN looks wrong, `model_lacks_shielding` when the model has no shielding but
the peaks want some, or `other_model_inconsistency`), `conclusion_message` (plain-English summary),
`conclusion_confidence`, `data_can_resolve_atomic_number`, `suggested_areal_density_g_cm2` (best-fit
total areal density behind an amount or lacks-shielding call), `suggested_atomic_number` (when the
data pin it), `possible_cascade_summing` (close source, summing correction off), and supporting stats
(`amount_sigma`, `atomic_number_sigma`, `other_trend_sigma`, `residual_scale`). When the conclusion
is about the amount (or lacking shielding), fix that first - e.g. fit the thickness - then re-check the
AN. When `available` is `false` the diagnostic could not run and `atomic_number_status` is
`not_determinable`.

## Report to User

Provide:
- Activity with uncertainty (e.g., "10.5 +/- 0.3 uCi" or "388 +/- 11 kBq")
- Age with uncertainty if fitted (e.g., "20 +/- 3 years")
- Shielding parameters if fitted (e.g., "0.5 +/- 0.1 cm Fe")
- Fit quality (chi2/DOF, number of peaks used)
- Shielding atomic-number check (from `pull_trend_diagnostic.atomic_number_status`): if `too_low`/`too_high`, tell the user the modeled shielding material's atomic number may be wrong (consider a different material); if `consistent`, note the effective atomic number is supported by the data; if `not_determinable`, do not make any claim about the AN.
- Any warnings or recommendations

## Common Scenarios

- **Simple point source**: `geometry: Spherical`, no shielding
- **Shielded source**: Add shielding layers, fit thickness if unknown
- **Contaminated pipe**: `CylinderSideOn` geometry with trace source in material
- **Ground contamination**: `CylinderEndOn`, ~1 cm Air layer with trace source, radius ~100 m
- **Multiple nuclides**: The fit supports multiple nuclides simultaneously

## Error Handling

**Hard errors** (fit won't run):
- No detector efficiency function loaded
- No distance specified for non-fixed-geometry detector
- Peak not found or no nuclide assigned

**Soft warnings** (fit runs with caveats):
- Large uncertainties indicate weak constraints
- Poor chi2/DOF suggests model mismatch
- Start simple (no shielding), add complexity only if needed
