#!/usr/bin/env python3
"""Random review sample for a before/after rubric review, stratified by source configuration.

  review_sample.py RUN_DIR N [--seed S] [--exclude id,id,...]

Prints N problem ids from RUN_DIR/per_problem.tsv (fitted ones, with or without warnings), drawn at random within the
unshielded / shielded / phantom strata in proportion to their sizes, so review tallies (BETTER vs
WORSE) estimate the whole set without being steered toward problems that changed.
"""
import os
import sys
import csv
import random
import argparse


def stratum( pid ):
  return "Phantom" if "Phantom" in pid else ("Sh" if "_Sh" in pid else "Unsh")


def main():
  ap = argparse.ArgumentParser( description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter )
  ap.add_argument( "run" )
  ap.add_argument( "n", type = int )
  ap.add_argument( "--seed", type = int, default = 20261107 )
  ap.add_argument( "--exclude", default = "" )
  a = ap.parse_args()

  exclude = set( x for x in a.exclude.split( "," ) if x )
  with open( os.path.join( a.run, "per_problem.tsv" ) ) as f:
    ids = [r["id"] for r in csv.DictReader( f, delimiter = "\t" ) if r["status"] in ("Success", "UsableWithWarnings") and r["id"] not in exclude]
  groups = {}
  for pid in sorted( ids ):
    groups.setdefault( stratum( pid ), [] ).append( pid )
  rng = random.Random( a.seed )
  total = len( ids )
  picked = []
  for name in sorted( groups ):
    members = groups[name]
    k = min( len( members ), max( 1, round( a.n * len( members ) / total ) ) )
    picked += rng.sample( members, k )
  print( "\n".join( sorted( picked[:a.n] ) ) )


if __name__ == "__main__":
  main()
