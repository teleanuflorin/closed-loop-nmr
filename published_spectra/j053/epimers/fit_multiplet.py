# joint fit: ether quartet + H7 multiplet (3 couplings) + baseline, both spectra
import numpy as np
from scipy.optimize import least_squares
from itertools import product
bf=500.3
def lor(f,c,w): return (w/2)/((f-c)**2+(w/2)**2)
for nJ in (3,2):
  for k in (0,1):
    z=np.load(f"/tmp/w/h{k}.npz"); f=z["f"]*bf; s=-z["s"]; r=(f>3.385*bf)&(f<3.515*bf); f=f[r][::4]; s=s[r][::4]; s=s/s.max()
    def model(p):
        ce,Jq,we,c,w=p[:5]; J=p[5:5+nJ]
        q=sum(a*lor(f,ce+b*Jq,we) for a,b in ((1,-1.5),(3,-.5),(3,.5),(1,1.5)))
        h=sum(lor(f,c+sum(e*j/2 for e,j in zip(t,J)),w) for t in product((-1,1),repeat=nJ))
        A=np.array([q,h,np.ones_like(f),f-f.mean(),(f-f.mean())**2]).T
        co,*_=np.linalg.lstsq(A,s,rcond=None); return A@co,co
    best=None
    for J0 in ([10,5,5],[4,3,5],[12,4,4],[8,8,4],[7,7,6]) :
        o=least_squares(lambda p:model(p)[0]-s,[3.4785*bf,7,.7,3.432*bf,3]+J0[:nJ],bounds=([3.47*bf,6.5,.3,3.42*bf,.5]+[0]*nJ,[3.485*bf,7.5,3,3.445*bf,8]+[18]*nJ))
        if best is None or o.cost<best.cost: best=o
    p=best.x; co=model(p)[1]; print(nJ,"spec",k,"rms",np.sqrt(2*best.cost/len(s)).round(4),"H7",(p[3]/bf).round(4),"lw",p[4].round(2),"J",np.sort(p[5:])[::-1].round(2),"sum",p[5:].sum().round(2),"ether/H7 area",(8*co[0]/(2**nJ*co[1])).round(2))
    # force equatorial-type: couplings to CH2 <=4.5 each, OH free
    if nJ==3:
        o=least_squares(lambda p:model(p)[0]-s,[3.4785*bf,7,.7,3.432*bf,3,3.5,3.5,5],bounds=([3.47*bf,6.5,.3,3.42*bf,.5,0,0,0],[3.485*bf,7.5,3,3.445*bf,8,4.5,4.5,8])); print("   equatorial-type rms",np.sqrt(2*o.cost/len(s)).round(4),o.x[4:].round(2))
