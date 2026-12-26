"""One row of a deposited 2D NOESY at an irradiated proton, as a stand-in for a selective 1D NOESY.
   python noerow.py <sample> <F1 ppm> <out.txt> [half width ppm]
Rows within the half width of the given shift are summed (the selective pulse excites that band),
the result is written as a two-column text spectrum (ppm, intensity) that real_sample.py add reads.
Sign: in a phase-sensitive NOESY of a small molecule the cross peaks are opposite to the diagonal, as a
selective 1D NOESY gives them, so the row is written as it stands."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nmr2 import *
import numpy as np
s=int(sys.argv[1]); ppm=float(sys.argv[2]); out=sys.argv[3]; hw=float(sys.argv[4]) if len(sys.argv)>4 else .03
f1,f2,z=two(s,16); k=np.flatnonzero(np.abs(f1-ppm)<=hw)
if not len(k): sys.exit(f'no F1 row within {hw} ppm of {ppm}')
y=z[k].sum(0); d=open(f'{root(s)}16/acqus',encoding='latin1').read()
import re; D=[float(x) for x in re.search(r'##\$D= \(0\.\.63\)\n([^#]*)',d).group(1).split()]
np.savetxt(out,np.c_[f2,y],fmt='%.5f %.4g')
n=np.median(np.abs(y-np.median(y)))*1.4826
print(f'sample S{s} rows {len(k)} at F1 {f1[k].min():.3f}-{f1[k].max():.3f} ppm, mixing time {D[8]*1000:.0f} ms, noise {n:.3g}, strongest |point| {np.abs(y).max()/n:.0f} x noise -> {out}')
