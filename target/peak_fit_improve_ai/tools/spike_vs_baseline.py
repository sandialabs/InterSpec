#!/usr/bin/env python3
"""Side-by-side table of a candidate fitter's runs against a baseline's, for the global-continuum
spike's go/no-go (inject runs).

  spike_vs_baseline.py BASE_PREFIX CAND_PREFIX [--sets r500,ngh,...] [--runs DIR]

For each set suffix S, compares RUNS/BASE_PREFIX_S with RUNS/CAND_PREFIX_S (e.g. b0_r500 vs g15_r500;
'nb_r500' gives b0nb_r500 vs g15nb_r500).  Columns:
  found   truth lines matched, strong (z>=8) / moderate (3-8) / weak, >= 20 keV, dont-care excluded
  extras  significant extras (extra + extra_bkg), and those not labelled "background"
  raw     summed raw cost
  pull3   % of truth clusters (z>=3, x-ray ones included) with |area pull| > 3, by band <100/100-300/300-1000/>=1000;
          with --gross against the gross truth (signal + the background lines under it, see gross_truth.py)
  shape   median and q90 of the delivered ROIs' shape chi2/channel against the noise-free spectrum
  time    p95 and max wall seconds per problem
"""
import os
import sys
import csv
import argparse
import statistics
import collections

import gross_truth

DEFAULT_SETS = "r500,ngh,sam,labr,czt,d3s,ifl,cube,nb_r500,nb_ngh,nb_sam,nb_labr,nb_czt,r500_30s,r500_1800s"


def rows( path ):
  if not os.path.exists( path ):
    return None
  with open( path ) as f:
    return list( csv.DictReader( f, delimiter = "\t" ) )


def band( e ):
  return 0 if e < 100 else (1 if e < 300 else (2 if e < 1000 else 3))


def stats( run, gross = False, bkg_rule = False, ids = None ):
  """bkg_rule: peaks on background lines an analyst expects are not extras (gross_truth.free_background_peaks).
  ids: only these problems (a sample several runs share)."""
  keep = (lambda r: True) if ids is None else (lambda r: r["id"] in ids)
  peaks = rows( os.path.join( run, "per_peak.tsv" ) )
  if peaks is None:
    return None
  peaks = [r for r in peaks if keep( r )]
  n = collections.Counter()
  m = collections.Counter()
  extras = extras_src = 0
  for r in peaks:
    if r["set"] == "truth" and r["dont_care"] != "1" and float( r["energy"] ) >= 20:
      z = float( r["z_det"] )
      c = "S" if z >= 8 else ("M" if z >= 3 else "W")
      n[c] += 1
      m[c] += r["verdict"].startswith( "matched" )
    elif r["set"] == "fitted" and r["verdict"] in ("extra", "extra_bkg"):
      extras += 1
      extras_src += r.get( "label", "" ) != "background"
  out = { "S": 100.0*m["S"]/max( n["S"], 1 ), "M": 100.0*m["M"]/max( n["M"], 1 ), "W": 100.0*m["W"]/max( n["W"], 1 ),
          "extras": extras, "extras_src": extras_src }

  problems = [r for r in (rows( os.path.join( run, "per_problem.tsv" ) ) or []) if keep( r )]
  out["raw"] = sum( float( p["raw_cost"] ) for p in problems )
  out["freed"] = 0
  if bkg_rule:
    freed = [f for f in gross_truth.free_background_peaks( run ) if (ids is None) or (f[0] in ids)]
    out["raw"] -= sum( cost for _, _, cost, _ in freed )
    out["freed"] = len( freed )
    significant = [label for _, verdict, _, label in freed if verdict in ("extra", "extra_bkg")]
    out["extras"] -= len( significant )
    out["extras_src"] -= sum( 1 for label in significant if label != "background" )
  times = sorted( float( p["wall_seconds"] ) for p in problems if p["wall_seconds"] != "" )
  out["t95"] = times[int( 0.95*(len( times ) - 1) )] if times else 0.0
  out["tmax"] = times[-1] if times else 0.0

  pulls = [[] for _ in range( 4 )]
  truth_rows = gross_truth.gross_truth_rows( run ) if gross else (rows( os.path.join( run, "per_truth_area.tsv" ) ) or [])
  for r in truth_rows:
    if (not keep( r )) or r["sigma"] == "" or float( r["truth_z"] ) < 3:
      continue
    pull = r["gross_pull"] if gross else (float( r["fit_area"] ) - float( r["truth_area"] )) / float( r["sigma"] )
    pulls[band( float( r["energy"] ) )].append( pull )
  out["pull3"] = [100.0*sum( 1 for x in v if abs( x ) > 3 )/len( v ) if v else float( "nan" ) for v in pulls]

  fid = [r for r in (rows( os.path.join( run, "per_roi_fidelity.tsv" ) ) or []) if keep( r )]
  shape = sorted( float( r["shape_chi2_expected"] ) for r in fid )
  out["shape_med"] = statistics.median( shape ) if shape else float( "nan" )
  out["shape_q90"] = shape[int( 0.9*(len( shape ) - 1) )] if shape else float( "nan" )
  return out


def main():
  ap = argparse.ArgumentParser( description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter )
  ap.add_argument( "base" )
  ap.add_argument( "cand" )
  ap.add_argument( "--sets", default = DEFAULT_SETS )
  ap.add_argument( "--gross", action = "store_true", help = "grade areas against the gross truth" )
  ap.add_argument( "--bkg-rule", action = "store_true", help = "don't charge peaks on background lines an analyst expects" )
  ap.add_argument( "--runs", default = os.path.join( os.environ.get( "FPR_WORK", "." ), "runs" ) )
  ap.add_argument( "--ids-dir", default = "", help = "only the problems in DIR/ids_<set>.txt (one id per line), e.g. a review sample" )
  a = ap.parse_args()

  print( "%-11s %-6s %-20s %-10s %-8s %-23s %-13s %s" % ("set", "run", "found S/M/W %", "extras", "raw",
                                                         "pull3 % <100/-300/-1k/1k+", "shape med/q90", "time p95/max") )
  for s in a.sets.split( "," ):
    for prefix in (a.base, a.cand):
      run = os.path.join( a.runs, (prefix + "nb_" + s[3:]) if s.startswith( "nb_" ) else (prefix + "_" + s) )
      ids = None
      if a.ids_dir:
        with open( os.path.join( a.ids_dir, "ids_%s.txt" % s ) ) as f:
          ids = set( line.strip() for line in f if line.strip() )
      st = stats( run, a.gross, a.bkg_rule, ids )
      if st is None:
        print( "%-11s %-6s -" % (s, prefix) )
        continue
      print( "%-11s %-6s %5.1f %5.1f %5.1f   %3d (%3d)  %7.1f  %3.0f %3.0f %3.0f %3.0f          %6.2f %6.1f  %5.2f %6.1f"
             % (s, prefix, st["S"], st["M"], st["W"], st["extras"], st["extras_src"], st["raw"],
                st["pull3"][0], st["pull3"][1], st["pull3"][2], st["pull3"][3], st["shape_med"], st["shape_q90"],
                st["t95"], st["tmax"]) )


if __name__ == "__main__":
  main()
