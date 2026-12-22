# GEM35-70 cascade-summing measurements

Certified point sources measured on the axis of a GEM35-70 p-type coaxial HPGe, at distances from the endcap
face to the source of 0.2 cm (on the endcap) to 24.8 cm. Used by `test_CascadeSummingMeasured.cpp`.

Each spectrum's peaks were fitted, and its activities fitted with the Activity/Shielding tool, using this DRF.
The fits included cascade-summing and random-summing corrections, decay during the count, and air attenuation.

| File | Contents |
|---|---|
| `gem35_70.drf.xml` | The detector response. Its efficiency is fitted to calibration spectra at 24.8 cm, with a full Monte Carlo response. The front vacuum gap and bullet radius are adjusted from the datasheet geometry (as in `det_eff/Angle-example-efficiency.outx`). The total efficiency includes the local scatter of the source holder. |
| `measurements.csv` | One row per measurement and fitted nuclide: distance (cm), live and real time (s), the certificate activity at the start of the count (Bq; empty for an impurity fitted as a separate source), and the activity the fit found (Bq). |
| `peaks.csv` | The peaks each fit used. Each row has: the assigned line energy and the fitted FWHM (keV); the net counts after background subtraction, and their uncertainty; the fit's random-summing loss factor and random sum-in counts; and the fit's predicted counts. The predicted counts are at the certificate activities, with impurities at their fitted activities. |
