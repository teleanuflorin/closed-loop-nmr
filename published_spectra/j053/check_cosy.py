"""Check the fast COSY engine against spynach.cosy (P-type, order +1)."""
import numpy as np, spynach
import bayes_update as B
J=np.zeros((6,6)); J[0,2]=4; J[0,3]=3; J[1,2]=5; J[1,3]=10; J[2,3]=-17; J[1,4]=5; J[0,5]=-1.5
g=B.grid(); g=dict(g,n1=24,n2=32)
a=B.cosy_boxes(J,0,g,order=1,raw=True)
ss=spynach.create({"isotopes":["1H"]*6,"magnet":B.B0},{"zeeman":{"scalar":[B.PPM[k] for k in B.SPINS]},"coupling":{"scalar":J.tolist()}})
ss=spynach.basis(ss,{"formalism":"sphten-liouv","approximation":"none"})
r=np.asarray(spynach.liquid(ss,spynach.cosy,{"spins":["1H"],"offset":g["o1"],"sweep":g["sw"],"npoints":[24,32],"angle":np.pi/4},"nmr"))
r=r if r.shape==a.shape else r.T
k=np.vdot(a,r)/np.vdot(a,a); print("scale",k,"rel err",np.abs(k*a-r).max()/np.abs(r).max())
