---
name: interspec-drf
description: >-
  Characterizes a gamma detector's efficiency (creates a detector response function, DRF) from
  spectra of calibration sources of known activity, using the InterSpec MCP `drf_*` tools.
  Covers describing the detector geometry, adding source spectra with certificate values,
  fitting and judging the efficiency and FWHM curves, the optional Monte Carlo response,
  coincidence-summing caveats, and saving or reloading the work. Use when asked to make, check,
  or redo a detector efficiency calibration or DRF from point-source measurements.
metadata:
  author: InterSpec
  version: "0.1"
---

# Detector Efficiency (DRF) Characterization Workflow

Turn spectra of calibration sources at known distances into a detector response function: the
intrinsic full-energy-peak efficiency versus energy, the FWHM versus energy, and (with a full
geometry) the response at other distances and angles. This is the tool-driven counterpart of
InterSpec's "Make Detector Response" tool, and its saved file opens there.

The work lives in a **DRF workspace** that belongs to the session and is independent of what
spectrum is displayed: it survives loading the next file. `drf_list` shows it at any time.

## Rules that are not negotiable

- **Do not do decay arithmetic.** Give each source as its certificate does - activity, uncertainty,
  reference date - and the tool decays it to the start of the spectrum.
- **Do not invent detector internals.** Dead layers, endcap gaps, window materials, and bore sizes
  come from the user or a manufacturer's sheet. If they are not known, ask; or describe the
  detector by `detector_diameter` alone. Every geometry result marks each value `given`, `seeded`,
  or `assumed_default` - show the user what was assumed.
- **Say where numbers came from.** Put the certificate or serial number in each source's `note`,
  and state in your answer which values were read from a document and which the user supplied.
- **An uncertainty needs its coverage factor.** `coverage_factor` is the k the certificate states
  (1 for a "standard uncertainty", 2 for most "expanded" ones). If the document does not say, ask
  rather than assume.
- **Distances are from the front face of the detector** (its endcap), on its axis.

## Workflow

### 1. Describe the detector - `drf_set_detector_geometry`

- Full geometry (preferred when known): `crystal_material`, `shape` (cylinder, coaxial, box),
  dimensions with units (`"63.5 mm"`), `dead_layer`, `bore`, and `layers` from the crystal outward
  (a `vacuum` gap, then the endcap; a generic layer is `"AN=13, AD=0.27 g/cm2"`).
- Or only `detector_diameter` (and `setback`): the detector is then a flat disk. Points at
  different or close distances will not fall on one curve as well.
- `seed_from` starts from the current DRF, a library DRF, a detector file that describes a
  geometry (ANGLE .outx/.detx, GADRAS Detector.dat, an InterSpec DRF XML or N42), or the
  workspace's own description (`{"source": "workspace"}`, to change one part of it).
- Check the result's `problems`, `derived` (volumes, the diameter the DRF is quoted against - the
  active crystal's, less the side dead layer - the face-to-crystal and face-to-active-crystal
  distances) and `check` (what was assumed). `drf_geometry_image` draws it - look.

### 2. Add each calibration spectrum - `drf_add_foreground`

For each file: `load_spectrum_file` it as the Foreground (and its Background, if there is one),
then `drf_add_foreground` with its `sources`. By default the tool fits the declared sources'
peaks on the foreground if they have none; fit or fix them yourself first
(`add_analysis_peaks_for_source`, `edit_analysis_peak`, `get_spectrum_image`) when a spectrum
needs care. Background peaks at the source energies are fit and subtracted automatically.

Read the result: the decayed activity, each peak's `status` (`used`, or why it gives no point)
and efficiency. An activity or distance that is off shows up here as an efficiency that is off -
as does a spectrum that was taken with another source of the same nuclide than the certificate
you were given (an efficiency orders of magnitude from the others'): ask, do not adjust.
Re-adding the same spectrum replaces its entry; `drf_update_source` corrects a source without
reloading; `drf_remove` drops entries.

### 3. Peak shape - `drf_fit_peak_shape`

The peaks of a real detector have tails that a plain Gaussian fit leaves in the continuum - about
a percent of a peak's area, more at low energy. Once the spectra are added, fit one shape to all
their peaks together: the strong peaks set a shape that weak ones cannot determine themselves.

- First get the ROIs right. A ROI that stops close below a strong peak hides its tail; one that
  reaches far past the peak takes in continuum the peak's model does not describe (the fit
  worsens, and the area creeps up with the ROI's width). Aim for about 3.5 FWHM below a strong
  peak and 3 above, where no neighbour is in the way; a stepped continuum where the counts are
  clearly higher below the peak than above. Fix ROI bounds and continuum types on the displayed
  foreground (`edit_analysis_peak`, `set_peak_shape`), then `drf_add_foreground` again to take
  the peaks. Look at the strong peaks (`get_spectrum_image` with an `energy_range`); do not
  trust the automatic fit of a peak with a million counts unseen.
- Try two or three `skew_type`s (GaussExp first for HPGe) and keep the one with the lowest
  `mean_roi_chi2_per_dof` - the simpler one when they are close - by calling again with it.
  `GadrasGeneric` with `fit_all_skew_parameters: true` is worth a try when strong peaks span the
  energy range: the powers and extents, fit across it, describe how the tails change with energy;
  adding `fit_for_each_roi: ["Skew0", "Skew1"]` then lets each strong ROI fit its own tail
  amplitudes (count rate changes them) with the rest held. Judge by the strong peaks, spectrum by
  spectrum (`get_peaks` gives each ROI's chi2/dof).
- Every peak of every spectrum is refit with the shape held (the displayed foreground then shows
  its refit peaks). It is saved in the DRF's peak fit preferences, so peaks fit later with that
  DRF, and peaks fit for spectra added to the workspace afterwards, get it without being asked.
  Peaks a spectrum already had when it was added keep the shape they had: `drf_list` marks such
  an entry `own_peak_shape`.
- The shape depends on the count rate. Fit the detector's to the spectra taken at low dead time
  (`fit_entries`); a spectrum at more than a few percent dead time has longer tails, and can be
  given a shape of its own (`fit_entries` and `apply_to_entries` both just that entry), which
  the DRF does not record. At tens of percent dead time the peaks have wings no peak shape
  describes, and their areas depend on the ROI at the percent level: say so, and do not use such
  a spectrum where a percent matters.

### 4. Fit - `drf_fit`

Options not given keep their current values (the last fit's, or a loaded file's: `fit_options`
in the result); a list given replaces the current one, and an empty array clears it.
Look at:

- `chi2_per_dof`, and `points` (`residual_pct`, `pull`): large pulls from one source point at its
  activity, date, or distance; from one line, at a peak that is not what it is assigned to.
- `by_source`: `weighted_mean_measured_over_drf` near 1 for every source.
- `calibrated_energy_range_keV`: the curve is only supported between its lowest and highest point.
- `drf_chart_image`: the curve, the points, and their residuals. Look at it.

`fit_entries` / `exclude_entries` / `exclude_points` leave data out of the fit while still
comparing it with the curve: fitting the far spectra and seeing how the close ones are predicted
is the best check of the geometry there is.

Keep the number of terms modest (`efficiency_terms`; default leaves two degrees of freedom, and
is fewer if points share their energies, at most 7): a curve with as many terms as it can have chases scatter.

### 5. Coincidence summing - read this before trusting close-in points

**By default nothing corrects for true-coincidence (cascade) summing or random summing (pile-up);
`drf_fit` with `summing_correction: true` does.**

- Cascade emitters (Co-60, Eu-152, Ba-133, Na-22, Y-88, Cs-134, ...) lose counts from their peaks
  when the source is close to the detector: several percent at 10 cm from a large HPGe, more
  closer, and it differs line by line (some lines gain). Even at 20 cm it is 0.3-1% for a large
  HPGe, and their K x-rays lose about 0.5%. Single-gamma nuclides (Cs-137, Mn-54, Am-241, Cd-109,
  Co-57 mostly) are unaffected.
- High count rates lose peak counts to pile-up that live time does not account for: 0.1-0.3% at a
  few thousand counts per second, more at dead times above ~10%. `get_spectrum_info` gives live and
  real time.
- `summing_correction: true` divides each point by its summing factor (in the points table, with
  its cascade and pile-up parts). It needs the detector's total efficiency, which only a Monte Carlo
  response has: fit, `drf_generate_mc_response` (`quick` is enough), then `drf_fit` again with the
  correction - the factors use the response's total efficiency. Pile-up needs one resolving time for the detector: fit to the sum peaks the
  spectra have (`fit_resolving_time`, the default; `sum_peak_check` finds sum peaks, but they must be
  marked as sum peaks in the spectra), else the entered `resolving_time_us` - ask the user for it
  (often 0.5-2 us for HPGe electronics with pile-up rejection) rather than guess. The saved DRF
  carries the resolving time, which the Activity/Shielding fit then uses. Report the
  `summing_correction` block: the resolving time and where it came from, the factor range, notes.
- Corrected or not, fitting the curve to spectra taken far enough away (15-25 cm or more for a large
  detector) keeps the correction small; `fit_entries` shows how the close cascade points sit. A
  cascade nuclide that is low close in, while single-gamma nuclides at the same distance agree, is
  summing (or a summing correction that is off), not a geometry error.

Tell the user when the data you fit to is affected, and by roughly how much.

### 6. Optional: a Monte Carlo response - `drf_generate_mc_response`

Only with a full geometry, and only when asked for or needed: when the DRF will be used close to
the detector or off its axis, or to test the geometry against the measurements. Fit first: the
response is corrected to the measured points of the current fit. `method: "quick"` takes seconds
to a couple of minutes (precision, and the computer's cores); `"full"` several minutes to hours.
The call waits `wait_seconds`, then returns `status: "running"` - call again with no arguments to
keep waiting, `cancel: true` to stop. Called with no arguments when nothing is running, it says
what response the workspace has, and how the last run ended.

The result's `measured_over_uncorrected_model` says how far the geometry, as described, is from
the measurements: ratios within a few percent of 1 mean the description is good; much the same
offset at every energy points at the activities or distances, or the crystal's size; a trend at
low energy at a dead layer or the endcap; a trend at high energy at the crystal's size. Report
it; do not adjust the geometry to make it 1 without the user.

The correction allows for the lines scattering beyond their own uncertainties (emission
probabilities, peak areas): drf_fit's `monte_carlo_correction.line_scatter_percent`, estimated from
the points.  Near its 2.5% upper bound, or with `points_not_counted_for_scatter`, look at those
points - doublets, x-rays, weak lines - before trusting the DRF there.

### 7. Save - `drf_save`

Give the DRF a `name` that identifies the detector and a `description` of how it was made. Write
the `n42_path` (the complete record: spectra, peaks, sources as given, the DRF - it reloads with
`drf_workspace_load`, and opens in InterSpec's Make Detector Response tool), and as wanted the
`drf_xml_path` (what `load_detector_efficiency_function` reads) and `csv_path`. Each must have
its kind's extension (`.n42`/`.xml`, `.xml`, `.csv`). Files are not overwritten unless
`overwrite: true`, and then only files of the same kind that InterSpec wrote. `make_active` uses the DRF in this session;
`add_to_library` keeps it with the user's stored ones - do either only if asked.

After `drf_workspace_load`, `drf_fit` keeps the file's fit options (the load result's
`fit_options`) unless told otherwise.

## What to report

1. The detector as described: what was given, what was assumed.
2. Each source: certificate values and where they came from; its activity at the measurement.
3. The fit: number of points, terms, chi2/dof, energy range, relative efficiency if given; the
   peak shape used, and what was done to the ROIs.
4. How the data sat: sources or lines that disagree, and your reading of why.
5. Summing and dead time: whether the fitted data is affected, and whether it was corrected for
   (the resolving time used and where it came from, the factor range).
6. What was saved, and where.

These are analyses for a qualified person to review, not certifications.
