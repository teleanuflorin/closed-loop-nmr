import sys; sys.path.insert(0,"/mnt/project-files/spynach_bayes_design/j053_realdata/")
from nmrproc import *; import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig,ax=plt.subplots(2,1,figsize=(11,8))
for k,d in enumerate(("series-01/01-1H","series-02/01-1H")):
    x,a,_=load(d); x=np.conj(undigital(x,a)); n=len(x); sw=float(a["SW_h"]); print(d,n,sw,sw/n)
    x[0]*=.5; s=np.fft.fftshift(np.fft.fft(x*np.exp(-np.pi*.2*np.arange(n)/sw),262144)); f=axis(a,262144)
    m=abs(f-7.28)<.06; c=f[m][np.argmax(abs(s[m]))]; f=f-c+7.26
    r=(f>3.25)&(f<3.56); 
    best=max((( (s[r]*np.exp(1j*p)).real.min()/(s[r]*np.exp(1j*p)).real.max()),p) for p in np.arange(-3.14,3.15,.02)); q=(s*np.exp(1j*best[1])).real; print(best,c)
    ax[k].plot(f[r],q[r],lw=.8); ax[k].set_xlim(3.56,3.25); ax[k].set_xticks(np.arange(3.26,3.56,.02))
    np.savez(f"/tmp/w/h{k}.npz",f=f[r],s=q[r])
plt.savefig("/tmp/w/one.png",dpi=80)
