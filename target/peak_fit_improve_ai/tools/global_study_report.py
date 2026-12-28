#!/usr/bin/env python3
"""Summaries of global_fit_study outputs (the global-continuum spike's falsification experiments).

  global_study_report.py e1 STUDY_DIR [--max-energy 300]
      Per config: residual chi2 per channel (median), and the residual sites (|z| >= 3) per spectrum below
      --max-energy, split by sign and by class (turnon, at_line, below_line, edge, backscatter, other).
  global_study_report.py e2 STUDY_DIR [--baseline RUN_DIR]
      Per config and band: oracle area pulls of the merged signal clusters (median, MAD, % |pull| > 3),
      graded clusters only (z >= 3 or not, x-ray or not), and the same from a fitter run's
      per_truth_area.tsv for the same clusters when --baseline is given.
  global_study_report.py e3 STUDY_DIR
      Per config, band and injected z: detection rate at z_fit >= 3; z_target 0 is the false-positive rate.
"""
import os
import sys
import csv
import argparse
import statistics
from collections import defaultdict


def read_tsv( path ):
  with open( path ) as f:
    return list( csv.DictReader( f, delimiter = "\t" ) )


def median( v ):
  return statistics.median( v ) if v else float( "nan" )


def mad( v ):
  if not v:
    return float( "nan" )
  m = statistics.median( v )
  return statistics.median( [abs( x - m ) for x in v] )


def e1( a ):
  fits = read_tsv( os.path.join( a.study, "e1_fits.tsv" ) )
  sites = read_tsv( os.path.join( a.study, "e1_sites.tsv" ) )
  ids = sorted( set( r["id"] for r in fits ) )
  classes = ["turnon", "at_line", "below_line", "edge", "backscatter", "other"]
  per = defaultdict( lambda: defaultdict( lambda: defaultdict( int ) ) )   # config -> id -> key -> count
  for s in sites:
    if float( s["energy"] ) >= a.max_energy:
      continue
    sign = "pos" if float( s["z"] ) > 0 else "neg"
    per[s["config"]][s["id"]][sign] += 1
    per[s["config"]][s["id"]][sign + "_" + s["class"]] += 1
  chi = defaultdict( list )
  for f in fits:
    chi[f["config"]].append( float( f["chi2_per_channel"] ) )
  print( "E1: residual sites |z|>=3 below %g keV, median per spectrum (%d spectra); classes are positive-site counts summed" % (a.max_energy, len( ids )) )
  print( "%-24s %8s %6s %6s  %s" % ("config", "chi2/ch", "pos", "neg", "  ".join( "%-11s" % c for c in classes )) )
  for cfg in sorted( chi ):
    pos = [per[cfg][i]["pos"] for i in ids]
    neg = [per[cfg][i]["neg"] for i in ids]
    cls = [sum( per[cfg][i]["pos_" + c] for i in ids ) for c in classes]
    print( "%-24s %8.2f %6.1f %6.1f  %s" % (cfg, median( chi[cfg] ), median( pos ), median( neg ),
                                            "  ".join( "%-11d" % c for c in cls )) )


def e2( a ):
  rows = read_tsv( os.path.join( a.study, "e2_clusters.tsv" ) )
  bands = ["lt100", "100_300", "300_1000", "ge1000"]
  base = {}
  if a.baseline:
    for r in read_tsv( os.path.join( a.baseline, "per_truth_area.tsv" ) ):
      if r["fit_area"] == "":
        continue
      base[(r["id"], int( r["cluster"] ))] = r

  def summarize( pulls ):
    if not pulls:
      return "%5s %6s %6s %5s" % ("-", "-", "-", "0")
    bad = 100.0 * sum( 1 for p in pulls if abs( p ) > 3 ) / len( pulls )
    return "%5.2f %6.2f %5.0f%% %5d" % (median( pulls ), mad( pulls ), bad, len( pulls ))

  groups = defaultdict( list )
  base_groups = defaultdict( list )
  for r in rows:
    if r["replica"] != "0" or r["in_range"] != "1" or float( r["truth_z"] ) < a.min_z:
      continue
    if a.no_xray and r["xray"] == "1":
      continue
    key = (r["config"], r["band"])
    groups[key].append( float( r["pull"] ) )
    b = base.get( (r["id"].replace( "_truth", "" ), int( r["cluster"] )) )
    if b is not None and b["sigma"] != "":
      base_groups[key].append( (float( b["fit_area"] ) - float( b["truth_area"] )) / float( b["sigma"] ) )
  configs = sorted( set( k[0] for k in groups ) )
  print( "E2 oracle area pulls (truth z >= %g%s), per band: median, MAD, %%|pull|>3, n" % (a.min_z, ", no x-ray clusters" if a.no_xray else "") )
  print( "%-24s %s" % ("config", "  ".join( "%-28s" % b for b in bands )) )
  for cfg in configs:
    print( "%-24s %s" % (cfg, "  ".join( "%-28s" % summarize( groups[(cfg, b)] ) for b in bands )) )
    if a.baseline:
      print( "%-24s %s" % ("  baseline, same clusters", "  ".join( "%-28s" % summarize( base_groups[(cfg, b)] ) for b in bands )) )


def e3( a ):
  rows = read_tsv( os.path.join( a.study, "e3_sites.tsv" ) )
  stats = defaultdict( lambda: [0, 0] )
  for r in rows:
    key = (r["config"], r["band"], float( r["z_target"] ))
    stats[key][1] += 1
    if float( r["z_fit"] ) >= a.z_cut:
      stats[key][0] += 1
  configs = sorted( set( k[0] for k in stats ) )
  bands = ["lt100", "100_300", "300_1000", "ge1000"]
  zts = sorted( set( k[2] for k in stats ) )
  print( "E3: fraction with z_fit >= %g (z_target 0 = false positives), per band" % a.z_cut )
  for cfg in configs:
    print( cfg )
    for b in bands:
      cells = []
      for zt in zts:
        hit, n = stats.get( (cfg, b, zt), [0, 0] )
        cells.append( "z%g:%5.1f%%(%d)" % (zt, 100.0 * hit / n, n) if n else "z%g:   -   " % zt )
      print( "  %-9s %s" % (b, "  ".join( cells )) )


def main():
  ap = argparse.ArgumentParser( description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter )
  ap.add_argument( "experiment", choices = ["e1", "e2", "e3"] )
  ap.add_argument( "study" )
  ap.add_argument( "--max-energy", type = float, default = 300.0 )
  ap.add_argument( "--baseline", default = None )
  ap.add_argument( "--min-z", type = float, default = 3.0 )
  ap.add_argument( "--no-xray", action = "store_true" )
  ap.add_argument( "--z-cut", type = float, default = 3.0 )
  a = ap.parse_args()
  { "e1": e1, "e2": e2, "e3": e3 }[a.experiment]( a )


if __name__ == "__main__":
  main()
