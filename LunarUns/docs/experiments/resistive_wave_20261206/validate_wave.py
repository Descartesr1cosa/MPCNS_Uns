from pathlib import Path
import sys
import json,re,importlib.util
import numpy as np
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path.cwd();repo=root.parents[1]/'MPCNS_Uns';run=root/'wave_corrected'
spec=importlib.util.spec_from_file_location('slices',repo/'LunarUns/tools/lunar_slices.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
g=m.unsb(str(root.parent/'lunar_reproduction_20261206/baseline/01_Meshgen/geometry/global.unsb'))
x=g['x'];en=g['e2n.idx'].reshape(-1,2);es=g['e2n.sgn'].reshape(-1,2);en=np.take_along_axis(en,np.argsort(es,axis=1),axis=1)
edge_area=np.cross(x[en[:,0]],x[en[:,1]])/2
fp,fi,fs=[g['f2e.'+k] for k in ['ptr','idx','sgn']];cp,ci,cs=[g['c2f.'+k] for k in ['ptr','idx','sgn']]
areas=np.add.reduceat(fs[:,None]*edge_area[fi],fp[:-1]);background=2*areas[:,2];fluid=g['cell_material']==0
out=[]
for ts in [80,88,110,200,320]:
 f=m.unsb(str(run/f'DATA/fields_t{ts:09.3f}s.unsb'));assert all(np.isfinite(v).all() for v in f.values());assert abs(float(f['f._time'][0])*m.TU-ts)<1e-9
 u=f['f.U_H'].reshape(-1,5);b=f['f.B_cell'].reshape(-1,3);p=(1.6667-1)*(u[:,4]-np.sum(u[:,1:4]**2,axis=1)/(2*u[:,0]))
 assert (u[fluid,0]>0).all() and (p[fluid]>0).all()
 phi=f['f.B'][g['ent2.gid']]+background;den=np.add.reduceat(np.abs(phi[ci]),cp[:-1]);div=float(np.max(np.abs(np.add.reduceat(cs*phi[ci],cp[:-1]))/np.maximum(den,1e-30)));assert div<1e-10
 out.append(dict(time_s=ts,figure_time_s=ts-20,relative_divB=div,min_density=float(u[fluid,0].min()),min_raw_pressure=float(p[fluid].min()),max_B_nT=float(np.linalg.norm(b,axis=1).max())))
log=(run/'run.log').read_text();res=list(map(float,re.findall(r'gmres_res=([\deE.+-]+)',log)));assert max(res)<=1.0001e-4
result=dict(snapshots=out,max_reported_residual=max(res),finite_fields=True,positive_raw_pressure=True);(run/'validation.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
