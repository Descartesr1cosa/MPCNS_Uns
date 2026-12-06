from pathlib import Path
import sys
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np,json
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree,Delaunay
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path.cwd()
rt=np.array([.02,.1,.2,.3,.4,.5,.6,.7,.8,.85,.97]);st=np.array([.512869,.327821,.181145,.0846475,.0305182,.0115148,.004278,.00112251,7.95163e-5,7.95775e-8,0])
def reference(mode,N=2000,dt_factor=1):
 r=np.linspace(0,1,N+1);h=1/N;eta=np.ones(N+1)*.1;T=.2;dt=.0005
 if mode=='step_layered':
  sigma=np.exp(np.interp(r,rt[:10],np.log(st[:10])));sel=r>.85;sigma[sel]=np.interp(r[sel],[.85,.97],[st[-2],0]);eta=np.minimum(1000,1/(1.256637061e-6*4e5*1.7374e6*np.maximum(sigma,1e-300)));T=2;dt=.002
 dt*=dt_factor
 a=r.copy();lo=eta[1:-1]*(1/h**2-1/(r[1:-1]*h));up=eta[1:-1]*(1/h**2+1/(r[1:-1]*h));diag=eta[1:-1]*(-2/h**2-2/r[1:-1]**2)
 mat=diags([-dt*lo[1:],1-dt*diag,-dt*up[:-1]],[-1,0,1],format='csc')
 from scipy.sparse.linalg import factorized
 solve=factorized(mat)
 for t in np.arange(dt,T+dt/2,dt):
  end=.5*(2+10*min(t/.1,1));b=a[1:-1].copy();b[-1]+=dt*up[-1]*end;a[1:-1]=solve(b);a[-1]=end
 ap=np.gradient(a,r);return r,a,ap
rows=[];fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained')
for row,mode in enumerate(['step_uniform','step_layered']):
 rr,aa,ap=reference(mode);ys=np.linspace(.1,.85,100);ang=np.arange(256)*2*np.pi/256
 for n in [4,8,12]:
  for fix in [0,1]:
   for rot in [0,22.5]:
    tag=f'{mode}_n{n}_a{rot}_f{fix}_np6';prefix=tag
    if mode=='step_layered' and n==12 and rot==0 and fix==1:
     prefix='layered_n12_tight_restart80' if len(list(root.glob('layered_n12_tight_restart80_r*.csv')))==6 else 'layered_n12_restart80'
    files=list(root.glob(prefix+'_r*.csv'))
    if len(files)!=6:continue
    d=np.concatenate([np.loadtxt(p,delimiter=',',skiprows=1) for p in files]);tree=cKDTree(d[:,1:4]);points=np.vstack([np.c_[ys,np.zeros((len(ys),2))],np.c_[.65*np.cos(ang),.65*np.sin(ang),0*ang]])
    rad=np.linalg.norm(d[:,1:4],axis=1);ar=np.interp(rad,rr,aa);arp=np.interp(rad,rr,ap);cos=d[:,3]/rad
    bzref=(ar/rad+arp)*(1-cos*cos)+2*ar/rad*cos*cos
    vals=np.c_[d[:,7],bzref];_,near=tree.query(points,k=64);result=[]
    for p,ids in zip(points,near):
     tri=Delaunay(d[ids,1:4]);idx=tri.find_simplex(p);assert idx>=0,(tag,p.tolist())
     tf=tri.transform[idx];b=tf[:3]@(p-tf[3]);result.append(np.r_[b,1-b.sum()]@vals[ids[tri.simplices[idx]]])
    v=np.array(result);ring=v[len(ys):];c4=2*np.mean((ring[:,0]-ring[:,1])*np.exp(-4j*ang));rows.append(dict(case=tag,data_prefix=prefix,A4=abs(c4),phase=float(np.angle(c4)),ring_mean=float(ring[:,0].mean()),ring_rms=float(np.sqrt(np.mean((ring[:,0]-ring[:,1])**2)))))
    if rot==0:
     axs[row,0].plot(ys,v[:len(ys),0],label=f'n{n} {"fixed" if fix else "old"}')
     axs[row,1].plot(ang*180/np.pi,ring[:,0]-ring[:,1],label=f'n{n} {"fixed" if fix else "old"}')
 axs[row,0].plot(rr[1:],aa[1:]/rr[1:]+ap[1:],'k--',label='1D radial reference');axs[row,0].set(xlim=(.1,.95),xlabel='r/R',ylabel='Equatorial Bz [nT]',title=mode+' / imposed surface flux')
 axs[row,1].set(xlabel='azimuth [deg]',ylabel='Bz - sampled 1D [nT]',title='r=0.65R');
for ax in axs.flat:ax.legend();ax.grid(alpha=.3)
fig.savefig(root/'step_comparison.png',dpi=150);(root/'step_metrics.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
