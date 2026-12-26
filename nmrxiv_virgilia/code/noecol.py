"""The column of the deposited 2D NOESY at a proton, the symmetric counterpart of the row.
A 2D NOESY is symmetric, so row and column hold the same NOEs but different t1 noise and ridges."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nmr2 import *
import numpy as np
s=int(sys.argv[1]); ppm=float(sys.argv[2]); out=sys.argv[3]; hw=float(sys.argv[4]) if len(sys.argv)>4 else .03
f1,f2,z=two(s,16); k=np.flatnonzero(np.abs(f2-ppm)<=hw); y=z[:,k].sum(1)
np.savetxt(out,np.c_[f1,y],fmt='%.5f %.4g'); n=np.median(np.abs(y-np.median(y)))*1.4826
print(f'S{s} column, {len(k)} F2 points, noise {n:.3g}, strongest {np.abs(y).max()/n:.0f} x noise -> {out}')
