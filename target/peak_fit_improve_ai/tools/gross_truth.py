#!/usr/bin/env python3
"""Gross truth areas for the inject corpus: each scored signal photopeak plus the background lines under it.

The harness grades a fitted peak's area against the truth's NET signal area (InjectTruth::merged_signal).
A fit of the foreground without background subtraction delivers GROSS areas, which include any
background line under the source line.  The truth's background section cannot supply those lines: it
misses lines the recorded background has (the NGH's own Cs137, Bi214 609 keV).  So
`global_fit_study --experiment=gross` fits each problem's long background (PCF record 2, ten times the
foreground live time) and assigns every background line to the signal photopeak the scorer would pool a
peak at its energy into; this module adds those lines to per_truth_area.tsv.  The same gross truth grades
every fitter, so runs made before it existed can be rescored.

  gross_truth.py RUN_DIR      net vs gross summary of a run (needs $FPR_WORK/study/gross_<set>/)
"""
import os
import re
import csv
import math
import argparse
import collections

WORK = os.environ.get( "FPR_WORK", os.path.join( os.path.dirname( os.path.abspath( __file__ ) ), "..", "..", "..",
                                                 "scratch", "fit_peaks_work" ) )
REL_FLOOR = 0.03   # ScoreWeights::truth_area_rel_floor


def study_dir_for_run( run_dir ):
  """'.../runs/g27nb_r500_30s' -> $FPR_WORK/study/gross_r500_30s (the background is the same with or
  without --background=none: the truth does not depend on the fitter)."""
  name = os.path.basename( os.path.normpath( run_dir ) )
  m = re.match( r"^[A-Za-z0-9]+?(?:nb)?_([a-z0-9]+?(?:_(?:30|1800)s)?)$", name )
  if not m:
    raise ValueError( "cannot tell the detector set of run '%s'" % name )
  return os.path.join( WORK, "study", "gross_" + m.group( 1 ) )


_cache = {}


def background_under( study_dir ):
  """{(id, cluster): (cluster energy, summed background line area)} from a gross study."""
  if study_dir not in _cache:
    path = os.path.join( study_dir, "gross_lines.tsv" )
    if not os.path.exists( path ):
      raise FileNotFoundError( "no gross study at %s (run global_fit_study --experiment=gross)" % study_dir )
    acc = collections.defaultdict( lambda: [0.0, 0.0] )
    with open( path ) as f:
      for r in csv.DictReader( f, delimiter = "\t" ):
        if int( r["cluster"] ) < 0:
          continue   # a line under no signal photopeak
        a = acc[(r["id"], int( r["cluster"] ))]
        a[0] = float( r["cluster_energy"] )
        a[1] += float( r["area"] )
    _cache[study_dir] = dict( acc )
  return _cache[study_dir]


def gross_truth_rows( run_dir ):
  """The run's per_truth_area.tsv rows with 'gross_area', 'gross_sigma' and 'gross_pull' added (net
  columns kept).  The grading sigma is the scorer's, sqrt(area + continuum within 1 FWHM + (3 % area)^2),
  with the gross area; the continuum part is recovered from the net sigma."""
  under = background_under( study_dir_for_run( run_dir ) )
  with open( os.path.join( run_dir, "per_truth_area.tsv" ) ) as f:
    rows = list( csv.DictReader( f, delimiter = "\t" ) )
  for r in rows:
    net = float( r["truth_area"] )
    e, b = under.get( (r["id"], int( r["cluster"] )), (float( r["energy"] ), 0.0) )
    if abs( e - float( r["energy"] ) ) > 0.01:
      raise RuntimeError( "%s cluster %s: %s keV in the run, %.3f keV in the gross study" % (r["id"], r["cluster"], r["energy"], e) )
    gross = net + b
    r["gross_area"] = gross
    r["gross_sigma"] = r["gross_pull"] = float( "nan" )
    if r["sigma"] != "":
      cont = max( 0.0, float( r["sigma"] )**2 - (REL_FLOOR*net)**2 - net )
      r["gross_sigma"] = math.sqrt( max( 1.0, gross + cont ) + (REL_FLOOR*gross)**2 )
      r["gross_pull"] = (float( r["fit_area"] ) - gross)/r["gross_sigma"]
  return rows


# ScoreWeights: the charge for an unmatched fitted peak, by its significance, and the match window
EXTRA_COST = ((1.0, 0.1), (3.0, 0.5), (float( "inf" ), 1.5))
MATCH_NUM_FWHM, MATCH_MIN_KEV = 1.0, 0.5
CHARGED = ("ghost", "extra_weak", "extra", "extra_bkg")
_lines_cache = {}


def background_lines( study_dir, min_z = 3.0 ):
  """{id: [energy, ...]}: every line the long background's fit shows at z >= min_z, under a signal photopeak
  or not (needs a gross study that lists the latter, cluster -1)."""
  key = (study_dir, min_z)
  if key not in _lines_cache:
    out = collections.defaultdict( list )
    with open( os.path.join( study_dir, "gross_lines.tsv" ) ) as f:
      for r in csv.DictReader( f, delimiter = "\t" ):
        a, s = float( r["area"] ), float( r["area_sigma"] )
        if s > 0 and a/s >= min_z:
          out[r["id"]].append( float( r["line_energy"] ) )
    _lines_cache[key] = dict( out )
  return _lines_cache[key]


def has_background_spectrum( run_dir ):
  """False when the run's command line ended with --background=none (the last --background= wins)."""
  with open( os.path.join( run_dir, "run_meta.txt" ) ) as f:
    for line in f:
      if line.startswith( "command_line:" ):
        values = re.findall( r"--background=(\S+)", line )
        return not values or values[-1] != "none"
  return True


def free_background_peaks( run_dir ):
  """Peaks the scorer charged as extras that an analyst fitting a gross spectrum expects, on a real background
  line (the long background's fit, within the scorer's match window):
    - labelled background and sharing an ROI with a source peak (alone in its ROI it is still charged:
      nobody asked for it);
    - without a background spectrum, a requested source's peak: nothing tells its line from the background
      line under it, so it is credited with that peak (user, 2026-11-08: U232 at the Th-chain lines in
      uranium, Pb x-rays in shielded spectra).  With a background spectrum it is still charged.
  The same rule for every fitter.  Returns [(id, verdict, cost, label)]."""
  lines = background_lines( study_dir_for_run( run_dir ) )
  no_background = not has_background_spectrum( run_dir )
  with open( os.path.join( run_dir, "per_peak.tsv" ) ) as f:
    peaks = [r for r in csv.DictReader( f, delimiter = "\t" ) if r["set"] == "fitted"]
  source_rois = set( (r["id"], r["roi_index"]) for r in peaks if r["label"] != "background" )
  out = []
  for r in peaks:
    if r["verdict"] not in CHARGED:
      continue
    if r["label"] == "background":
      if (r["id"], r["roi_index"]) not in source_rois:
        continue
    elif not (no_background and r["source"]):
      continue
    e, fwhm = float( r["energy"] ), float( r["fwhm"] )
    window = max( MATCH_NUM_FWHM*fwhm, MATCH_MIN_KEV )
    if not any( abs( e - l ) <= window for l in lines.get( r["id"], () ) ):
      continue
    z = float( r["z_det"] )
    out.append( (r["id"], r["verdict"], next( cost for zmax, cost in EXTRA_COST if z < zmax ), r["label"]) )
  return out


def main():
  ap = argparse.ArgumentParser( description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter )
  ap.add_argument( "run" )
  a = ap.parse_args()
  rows = gross_truth_rows( a.run )
  graded = [r for r in rows if r["sigma"] != "" and float( r["truth_z"] ) >= 3]
  changed = [r for r in graded if r["gross_area"] > float( r["truth_area"] ) + 1e-9]
  net_bad = sum( 1 for r in graded if abs( float( r["fit_area"] ) - float( r["truth_area"] ) ) > 3*float( r["sigma"] ) )
  gross_bad = sum( 1 for r in graded if abs( r["gross_pull"] ) > 3 )
  print( "%d graded truth clusters (z >= 3), %d with background under them; |pull| > 3: net %d, gross %d"
         % (len( graded ), len( changed ), net_bad, gross_bad) )


if __name__ == "__main__":
  main()
