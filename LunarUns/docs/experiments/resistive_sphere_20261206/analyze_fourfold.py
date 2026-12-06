from pathlib import Path
import sys
import numpy as np,json
from scipy.spatial import cKDTree,Delaunay
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path.cwd();ang=np.linspace(0,2*np.pi,256,endpoint=False);rows=[];fig,axs=plt.subplots(2,3,figsize=(14,7),layout='constrained')
for n in [4,8,12]:
 for f in [0,1]:
  for rot in [0,22.5]:
   name=f'full_n{n}_f{f}_a{rot}';files=list(root.glob(name+'_r*.csv'))
   if len(files)!=6:continue
   d=np.concatenate([np.loadtxt(p,delimiter=',',skiprows=1) for p in files]);d=d[np.argsort(d[:,0])];tree=cKDTree(d[:,1:4])
   for radius in [.55,.75]:
    pts=np.c_[radius*np.cos(ang),radius*np.sin(ang),np.zeros(len(ang))];_,near=tree.query(pts,k=64);vals=[]
    for p,ids in zip(pts,near):
     tri=Delaunay(d[ids,1:4]);s=tri.find_simplex(p);assert s>=0
     t=tri.transform[s];b=t[:3]@(p-t[3]);w=np.r_[b,1-b.sum()];idx=ids[tri.simplices[s]]
     vals.append(w@d[idx][:,[7,10]])
    v=np.array(vals);err=v[:,0]-v[:,1];c4=2*np.mean(err*np.exp(-4j*ang));raw=2*np.mean(v[:,0]*np.exp(-4j*ang))
    rows.append(dict(n=n,fixed=f,rotation=rot,radius=radius,C4_real=c4.real,C4_imag=c4.imag,A4=abs(c4),raw_A4=abs(raw),meanBz=np.mean(v[:,0]),rms_error=np.sqrt(np.mean(err**2))))
    if radius==.55:
     axs[f,[4,8,12].index(n)].plot(ang*180/np.pi,err,label=f'rotation {rot} deg');axs[f,[4,8,12].index(n)].set_title(f'{"Corrected" if f else "Legacy"}, n={n}')
for ax in axs.flat:ax.set_xlabel('azimuth [deg]');ax.set_ylabel('Bz error (same interpolant)');ax.grid(alpha=.3);ax.legend()
fig.suptitle('Pure induction sphere: axisymmetric analytic solution, r=0.55R; no plasma/Hall');fig.savefig(root/'fourfold_rotation.png',dpi=150)
(root/'fourfold.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
