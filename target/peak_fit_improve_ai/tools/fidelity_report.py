#!/usr/bin/env python3
"""Fidelity of fit_peaks_corpus_eval runs against the noise-free spectrum (PCF record 3) and the
per-cluster truth areas, side by side.  Inject runs only (needs per_roi_fidelity.tsv).

  fidelity_report.py RUN [RUN ...] [--common]

Per run:
  areas    truth-area pulls of the merged signal clusters with truth z >= 3, by band: median signed pull,
           MAD, % |pull| > 3.  "all" grades every cluster (x-ray ones too, which the scorer's own area
           grade skips); "no-xray" matches the scorer.  A missed cluster counts with zero area.
  rois     per delivered ROI: median shape chi2 against record 3 (~0 for a model as good as the data allow),
           % with |continuum bias| > 3 sigma, % with |total bias| > 3 sigma, median ROI width in FWHM.
  extras   significant extras, split: labelled background / on a record-3 feature (exp_excess_z >= 2) / other.
--common restricts the area statistics to (id, cluster) pairs graded in every run.
"""
import os
import sys
import csv
import argparse
import statistics
from collections import defaultdict


def rows( run, name ):
  path = os.path.join( run, name )
  if not os.path.exists( path ):
    return []
  with open( path ) as f:
    return list( csv.DictReader( f, delimiter = "\t" ) )


def band( e ):
  e = float( e )
  return "lt100" if e < 100 else ("100_300" if e < 300 else ("300_1000" if e < 1000 else "ge1000"))


BANDS = ["lt100", "100_300", "300_1000", "ge1000"]


def pull_stats( v ):
  if not v:
    return "   -     -     -  (0)"
  med = statistics.median( v )
  mad = statistics.median( [abs( x - med ) for x in v] )
  bad = 100.0 * sum( 1 for x in v if abs( x ) > 3 ) / len( v )
  return "%5.2f %5.2f %4.0f%% (%d)" % (med, mad, bad, len( v ))


def main():
  ap = argparse.ArgumentParser( description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter )
  ap.add_argument( "runs", nargs = "+" )
  ap.add_argument( "--common", action = "store_true" )
  ap.add_argument( "--min-z", type = float, default = 3.0 )
  a = ap.parse_args()

  areas = {}
  for run in a.runs:
    d = {}
    for r in rows( run, "per_truth_area.tsv" ):
      if float( r["truth_z"] ) < a.min_z or r["sigma"] == "":
        continue
      pull = (float( r["fit_area"] ) - float( r["truth_area"] )) / float( r["sigma"] )
      d[(r["id"], r["cluster"])] = (r["energy"], pull, r.get( "xray_affected", "0" ) == "1")
    areas[run] = d
  common = set.intersection( *[set( d ) for d in areas.values()] ) if a.common else None

  for run in a.runs:
    name = os.path.basename( run.rstrip( "/" ) )
    print( "== %s" % name )
    for label, keep_xray in (("all", True), ("no-xray", False)):
      byband = defaultdict( list )
      for key, (e, pull, xray) in areas[run].items():
        if common is not None and key not in common:
          continue
        if xray and not keep_xray:
          continue
        byband[band( e )].append( pull )
      print( "  areas %-8s %s" % (label, "  ".join( "%-8s %-24s" % (b, pull_stats( byband[b] )) for b in BANDS )) )

    fid = rows( run, "per_roi_fidelity.tsv" )
    if fid:
      shape = [float( r["shape_chi2_expected"] ) for r in fid]
      cont_bad = 100.0 * sum( 1 for r in fid if abs( float( r["cont_z"] ) ) > 3 ) / len( fid )
      tot_bad = 100.0 * sum( 1 for r in fid if abs( float( r["total_z"] ) ) > 3 ) / len( fid )
      peaks = rows( run, "per_peak.tsv" )
      widths = [float( p["roi_width_fwhm"] ) for p in peaks if p["set"] == "fitted" and p["roi_width_fwhm"] != ""]
      print( "  rois   n=%d  shape chi2/ch vs record 3: median %.3f  q90 %.3f   |cont bias|>3: %.0f%%   |total bias|>3: %.0f%%   "
             "width FWHM median %.1f q90 %.1f" % (len( fid ), statistics.median( shape ),
                                                 sorted( shape )[int( 0.9 * (len( shape ) - 1) )], cont_bad, tot_bad,
                                                 statistics.median( widths ) if widths else 0,
                                                 sorted( widths )[int( 0.9 * (len( widths ) - 1) )] if widths else 0) )
    peaks = rows( run, "per_peak.tsv" )
    extras = [p for p in peaks if p["set"] == "fitted" and p["verdict"] in ("extra", "extra_bkg")]
    bkg = sum( 1 for p in extras if p.get( "label", "" ) == "background" )
    feat = sum( 1 for p in extras if p.get( "label", "" ) != "background" and p.get( "exp_excess_z", "" ) not in ("",)
                and float( p["exp_excess_z"] ) >= 2.0 )
    print( "  extras %d: background-labelled %d, on a record-3 feature %d, other %d" % (len( extras ), bkg, feat,
                                                                                     len( extras ) - bkg - feat) )


if __name__ == "__main__":
  main()
