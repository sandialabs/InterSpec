#!/usr/bin/env python3
"""Plots a global_fit_study plot JSON (written with --plots): the target (E1: the true continuum; E2: the
measured data), the noise-free spectrum, the model and its components, on a log panel over the whole range
and linear panels over energy segments.

  plot_global.py JSON [JSON ...] [--out DIR] [--segments N]
"""
import os
import json
import argparse

import numpy as np
import matplotlib
matplotlib.use( "Agg" )
import matplotlib.pyplot as plt


def step( ax, x, v, **kw ):
  v = np.asarray( v, dtype = float )
  ax.step( x, np.append( v, v[-1] ), where = "post", **kw )


def panel( ax, d, lo, hi, log_y ):
  x = np.asarray( d["x"], dtype = float )
  i0 = max( 0, int( np.searchsorted( x, lo ) ) - 1 )
  i1 = min( len( x ) - 1, int( np.searchsorted( x, hi ) ) + 1 )
  xs = x[i0:i1 + 1]
  sl = slice( i0, i1 )
  target = np.asarray( d["target"], dtype = float )[sl]
  step( ax, xs, target, color = "black", lw = 0.8, label = "target" )
  step( ax, xs, np.asarray( d["expected"] )[sl], color = "#1a9641", lw = 0.6, alpha = 0.8, label = "noise-free" )
  step( ax, xs, np.asarray( d["true_cont"] )[sl], color = "#1a9641", lw = 0.9, ls = "--", label = "true continuum" )
  step( ax, xs, np.asarray( d["model"] )[sl], color = "#d62728", lw = 1.0, label = "model" )
  cont = np.asarray( d["spline"], dtype = float ) + np.asarray( d["physics"], dtype = float ) + np.asarray( d["bg"], dtype = float )
  if "offset" in d:
    cont = cont   # background lines are held as offset; the continuum excludes them
  step( ax, xs, cont[sl], color = "#d62728", lw = 0.9, ls = "--", label = "model continuum" )
  if np.any( np.asarray( d["physics"] ) > 0 ):
    step( ax, xs, np.asarray( d["physics"] )[sl], color = "#9467bd", lw = 0.7, label = "edges+backscatter" )
  if np.any( np.asarray( d["bg"] ) > 0 ):
    step( ax, xs, np.asarray( d["bg"] )[sl], color = "#6baed6", lw = 0.7, label = "bg template" )
  ymax = max( float( np.max( target ) ) if len( target ) else 1.0, 1.0 )
  ax.set_xlim( lo, hi )
  if log_y:
    ax.set_yscale( "log" )
    pos = target[target > 0]
    ax.set_ylim( max( 0.5, pos.min() * 0.5 ) if len( pos ) else 0.5, ymax * 3 )
  else:
    ax.set_ylim( 0, ymax * 1.15 )
  ax.tick_params( labelsize = 7 )
  ax.grid( axis = "x", alpha = 0.25, lw = 0.4 )


def render( path, out_dir, nseg ):
  with open( path ) as f:
    d = json.load( f )
  x = np.asarray( d["x"], dtype = float )
  lo, hi = float( x[0] ), float( x[-1] )
  # segments equal in log energy, so the low-energy structure gets room
  edges = np.exp( np.linspace( np.log( lo ), np.log( hi ), nseg + 1 ) )
  fig, axes = plt.subplots( nseg + 1, 1, figsize = (16, 3.0 * (nseg + 1)) )
  panel( axes[0], d, lo, hi, True )
  axes[0].legend( fontsize = 7, ncol = 7, loc = "upper right" )
  for k in range( nseg ):
    panel( axes[k + 1], d, edges[k], edges[k + 1], False )
  fig.suptitle( d.get( "title", "" ), fontsize = 10 )
  fig.tight_layout( rect = (0, 0, 1, 0.97) )
  os.makedirs( out_dir, exist_ok = True )
  out = os.path.join( out_dir, os.path.splitext( os.path.basename( path ) )[0] + ".png" )
  fig.savefig( out, dpi = 80 )
  plt.close( fig )
  print( "wrote", out )


def main():
  ap = argparse.ArgumentParser( description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter )
  ap.add_argument( "json", nargs = "+" )
  ap.add_argument( "--out", default = None )
  ap.add_argument( "--segments", type = int, default = 4 )
  a = ap.parse_args()
  for p in a.json:
    render( p, a.out or os.path.join( os.path.dirname( p ), "png" ), a.segments )


if __name__ == "__main__":
  main()
