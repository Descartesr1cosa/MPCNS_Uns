"""Read-only comparison of the resistive correction on the same coarse mesh.

Uses production volume centroids and a common 3-D linear interpolant. The PDF
reference is retained as a raster, calibrated with its lunar surface circle and
own colorbar. Raster estimates have pixel/colormap uncertainty, not field norms.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys
import importlib.util, json, hashlib, re
import numpy as np
from scipy.spatial import Delaunay, cKDTree
from scipy.optimize import least_squares
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

ROOT=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path.cwd()
DEV=ROOT.parents[1]; REPO=DEV/'MPCNS_Uns'; OUT=ROOT/'analysis'; OUT.mkdir(exist_ok=True)
BEFORE=ROOT.parent/'lunar_face_reconstruction_20261206/wave_fixed'
AFTER=ROOT/'wave_corrected'
GEO=ROOT.parent/'lunar_reproduction_20261206/baseline/01_Meshgen/geometry/global.unsb'
CENTERS=ROOT.parent/'lunar_mesh_audit_20261206/geometry_centers_coarse.csv'
REFERENCE=REPO/'LunarUns/docs/reference/lunar_target_figure2.png'
HISTORICAL=DEV/'Lunar/figures/imf_step_2to12nT.png'
TIMES=[80,88,110,200,320]
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
spec=importlib.util.spec_from_file_location('slices',REPO/'LunarUns/tools/lunar_slices.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
g=m.unsb(str(GEO)); gids=g['ent3.gid'].astype(int)
cent=np.loadtxt(CENTERS,delimiter=',',skiprows=1)
assert np.array_equal(cent[:,0],gids)
xyz,vol=cent[:,1:4],cent[:,4];fluid=g['cell_material']==0
tri=Delaunay(xyz)
def weights(points):
    shape=points.shape[:-1];p=points.reshape(-1,3);s=tri.find_simplex(p)
    assert np.all(s>=0),'Outside mesh centroid hull'
    tf=tri.transform[s];b=np.einsum('ijk,ik->ij',tf[:,:3],p-tf[:,3])
    return tri.simplices[s],np.c_[b,1-b.sum(1)],shape
def interp(v,stencil):
    ids,w,shape=stencil
    return np.einsum('ij,ijk->ik',w,v[ids]).reshape(*shape,v.shape[1])
gx,gy=np.meshgrid(np.linspace(-4,1.2,270),np.linspace(-2.5,2.5,260))
yy,zz=np.meshgrid(np.linspace(-2.5,2.5,240),np.linspace(-2.5,2.5,240))
stxy=weights(np.stack([gx,gy,gx*0],axis=-1));styz=weights(np.stack([yy*0-2,yy,zz],axis=-1))
yline=np.linspace(-2.2,2.2,177);stline=weights(np.c_[yline*0-2,yline,yline*0])
xfront=np.linspace(-3.5,1.1,921);stfront=weights(np.c_[xfront,xfront*0+2,xfront*0])
angles=np.linspace(0,2*np.pi,144,endpoint=False);radii=np.linspace(.01,.99,393)
rays=np.stack([radii[:,None]*np.cos(angles),radii[:,None]*np.sin(angles),np.zeros((len(radii),len(angles)))],axis=-1)
strays=weights(rays)
ringpts=np.c_[np.cos(angles)*.55,np.sin(angles)*.55,angles*0];string=weights(ringpts)
aqx,aqy=np.meshgrid(np.linspace(-3.8,1,20),np.linspace(-2.3,2.3,20));stJ=weights(np.stack([aqx,aqy,aqx*0],axis=-1))

# Exact raster samples, unchanged. Pixel bounds were visually inspected per panel.
im=np.array(Image.open(REFERENCE).convert('RGB'));assert im.shape==(1353,2200,3)
XY=[(54,46,443,427),(471,46,862,428),(889,46,1277,424),(1304,44,1693,426),(1721,46,2112,428)]
YZ=[(53,483,440,870),(475,483,864,870),(891,483,1280,870),(1310,483,1697,870),(1724,483,2112,872)]
NN=[(54,925,439,1314),(475,924,864,1312),(891,924,1281,1312),(1309,924,1700,1312),(1724,924,2114,1312)]
centers_pdf=[(353.33,236.48),(771.67,237.67),(1187,235),(1603.67,234.67),(2021.67,236.67)]
py,px=np.where(im[150:325,265:438].min(2)>160);px+=265;py+=150
sel=(px-353)**2+(py-237)**2>40**2;px=px[sel];py=py[sel]
fit=least_squares(lambda p:((px-p[0])/p[2])**2+((py-p[1])/p[3])**2-1,[353,237,76,76]).x
sx0,sy0=fit[2:]

# Remove dark colorbar tick lines, then interpolate the remaining original colors.
def colorbar(x,top,bottom,vmax):
    rows=np.arange(top,bottom+1);rgb=im[rows,x].astype(float)
    good=rgb.max(1)>240
    rgb=np.c_[*[np.interp(rows,rows[good],rgb[good,c]) for c in range(3)]]
    values=np.linspace(vmax,0,len(rows))
    return ListedColormap(rgb[::-1]/255),cKDTree(rgb),values,rgb
cmapB,treeB,valuesB,rgbB=colorbar(2138,129,406,16)
cmapN,treeN,valuesN,rgbN=colorbar(2140,1014,1232,6.25)
def raster_values(pixels,tree,values):
    err,idx=tree.query(np.asarray(pixels,dtype=float));v=values[idx]
    return np.where(err<25,v,np.nan)
def front_crossings(values):
    result={}
    for level in [3,7,11]:
        hit=np.flatnonzero(values>=level)
        result[str(level)]=float(xfront[hit[0]]) if len(hit) and hit[0]>0 else None
    return result
def r7(values):
    found=values>=7;valid=found.any(0)
    rr=np.where(valid,radii[np.argmax(found,axis=0)],np.nan)
    return dict(median=float(np.median(rr)) if valid.all() else None,
                min=float(np.nanmin(rr)) if valid.any() else None,max=float(np.nanmax(rr)) if valid.any() else None,
                rays_resolved=int(valid.sum()))
pdf=[];hist=json.loads((ROOT.parent/'lunar_mesh_audit_20261206/reference_contours.json').read_text())['reference']['contours']
for col,t in enumerate(TIMES):
    left,top,right,bottom=XY[col];cx,cy=centers_pdf[col]
    sx=sx0*(right-left)/(XY[0][2]-XY[0][0]);sy=sy0*(bottom-top)/(XY[0][3]-XY[0][1])
    ext=[(left-cx)/sx,(right-cx)/sx,(cy-bottom)/sy,(cy-top)/sy]
    checks=[]
    for dx,dy in [(0,0),(-1,0),(1,0),(0,-1),(0,1)]:
        xx=np.rint(cx+dx+rays[:,:,0]*sx).astype(int);yp=np.rint(cy+dy-rays[:,:,1]*sy).astype(int)
        checks.append(r7(raster_values(im[yp,xx],treeB,valuesB)))
    # x=-2R equatorial reference profile; reject black current arrows by color distance.
    xp=np.rint(cx-2*sx).astype(int);yp=np.rint(cy-yline*sy).astype(int)
    profB=raster_values(im[yp,xp],treeB,valuesB)
    frontvalues=raster_values(im[np.full(len(xfront),round(cy-2*sy)),np.rint(cx+xfront*sx).astype(int)],treeB,valuesB)
    hits=np.flatnonzero(frontvalues>=7)
    front=float(xfront[hits[0]]) if len(hits) and hits[0]>0 else None
    l,top,r,bottom=YZ[col];cx2=(l+r)/2;cy2=(top+bottom)/2
    profYZ=raster_values(im[np.rint(cy2+yline*0).astype(int),np.rint(cx2+yline*(r-l)/5).astype(int)],treeB,valuesB)
    l,top,r,bottom=NN[col];cx2=(l+r)/2;cy2=(top+bottom)/2
    profN=raster_values(im[np.rint(cy2+yline*0).astype(int),np.rint(cx2+yline*(r-l)/5).astype(int)],treeN,valuesN)
    pdf.append(dict(figure_time_s=t-20,R7=checks[0],center_shift_checks=checks,pixel_width_R=1/sx,front_x_at_y2_R=front,front_crossings_at_y2_R=front_crossings(frontvalues),
                    extent_xy=ext,B_XY=profB,B_YZ=profYZ,n_YZ=profN))

regions=dict(moon=~fluid,central_wake=fluid&(xyz[:,0]>-3.5)&(xyz[:,0]<-1)&(np.linalg.norm(xyz[:,1:],axis=1)<2))
report=dict(geometry_sha256=sha(GEO),centroid_sha256=sha(CENTERS),reference_sha256=sha(REFERENCE),
            reference_pdf_sha256=sha(DEV/'Lunar/Figure 2.pdf'),before=str(BEFORE),after=str(AFTER),
            method='Same 3D linear interpolation on production centroids, scalar |B| and density. No volume-field error norm is inferred from raster. PDF origin/radius calibrated with white center/surface; original colorbar sampled after excluding dark ticks.',
            pdf_circle_fit_pixels=fit.tolist(),current_arrows='Simulation columns share physical nA/m^2 scale. Reference arrows retained unchanged; their lengths are not quantitatively compared.',
            figure_time_shift_s=-20,snapshots={})
maps={label:[] for label in ['before','after']};profiles={label:[] for label in maps}
for col,t in enumerate(TIMES):
    states={};item=dict(physical_time_s=t,figure_time_s=t-20,fields={},norms={},reference_R7=pdf[col]['R7'],
                        reference_R7_pixel_width_R=pdf[col]['pixel_width_R'],historical_PNG_R7=hist[col])
    for label,run in [('before',BEFORE),('after',AFTER)]:
        path=run/f'DATA/fields_t{t:09.3f}s.unsb';f=m.unsb(str(path));assert abs(f['f._time'][0]*m.TU-t)<1e-8
        state={key:f['f.'+key].reshape(len(gids),-1)[gids] for key in ['B_cell','J_cell','U_H']}
        assert all(np.isfinite(v).all() for v in state.values());states[label]=state
        bm=np.linalg.norm(state['B_cell'],axis=1);v=np.c_[bm,5*state['U_H'][:,0]]
        xy=interp(v,stxy);yz=interp(v,styz);line=interp(v,stline);ring=interp(v,string)[:,0]
        maps[label].append([xy[:,:,0],yz[:,:,0],yz[:,:,1],interp(state['J_cell']*m.JNA,stJ)])
        profiles[label].append(line)
        r= r7(interp(v,strays)[:,:,0]);off=(np.abs(yline)>.3)&(np.abs(yline)<2)
        hits=np.flatnonzero(interp(v,stfront)[:,0]>=7)
        front=float(xfront[hits[0]]) if len(hits) and hits[0]>0 else None
        item['fields'][label]=dict(path=str(path),sha256=sha(path),R7=r,center_B_nT=float(line[len(yline)//2,0]),
                                  center_n_cc=float(line[len(yline)//2,1]),off_axis_B_peak_minus_center_nT=float(line[off,0].max()-line[len(yline)//2,0]),
                                  interior_ring_r055_A4=float(abs(2*np.mean(ring*np.exp(-4j*angles)))),front_x_at_y2_R=front,
                                  front_crossings_at_y2_R=front_crossings(interp(v,stfront)[:,0]))
    for region,sel in regions.items():
        item['norms'][region]=dict(cells=int(sel.sum()))
        for key in states['before']:
            old,new=states['before'][key][sel],states['after'][key][sel];w=vol[sel,None]
            item['norms'][region][key]=float(np.sqrt(np.sum(w*(new-old)**2)/np.sum(w*old**2)))
    report['snapshots'][str(t)]=item

def plots(columns,filename,title):
    fig,axes=plt.subplots(3,len(columns),figsize=(4*len(columns),11.5),layout='constrained',squeeze=False)
    ims=[]
    for k,(kind,col,caption) in enumerate(columns):
        if kind in maps:
            data=maps[kind][col]
            for row in range(3):
                x,y=(gx,gy) if row==0 else (yy,zz)
                h=axes[row,k].pcolormesh(x,y,data[row],cmap=cmapB if row<2 else cmapN,vmin=0,vmax=16 if row<2 else 6.25,shading='auto',rasterized=True)
                if k==0:ims.append(h)
            axes[0,k].quiver(aqx,aqy,data[3][:,:,0],data[3][:,:,1],scale=600,width=.0025,color='k')
            axes[0,k].add_patch(plt.Circle((0,0),1,fill=False,color='w',lw=.8))
        else:
            for row,bounds in enumerate([XY[col],YZ[col],NN[col]]):
                l,top,r,bottom=bounds;extent=pdf[col]['extent_xy'] if row==0 else [-2.5,2.5,-2.5,2.5]
                axes[row,k].imshow(im[top+1:bottom,l+1:r],extent=extent,origin='upper',interpolation='nearest',aspect='equal')
        axes[0,k].set_title(caption,fontsize=11)
        for row in range(3):
            axes[row,k].set(aspect='equal',xlim=(-4,1.2) if row==0 else (-2.5,2.5),ylim=(-2.5,2.5),xlabel='x/R' if row==0 else 'y/R',ylabel='y/R' if row==0 else 'z/R')
    for row in range(3):fig.colorbar(ims[row],ax=axes[row,:],label='|B| [nT]' if row<2 else 'n [cm$^{-3}$]',shrink=.85,pad=.015)
    fig.suptitle(title+'\nRows: XY magnetic field / x=-2R magnetic field / x=-2R density',fontsize=13)
    fig.supxlabel('Simulation: same 8856-cell mesh, 3D centroid interpolation. Reference: original PDF pixels, own colorbar.\nCurrent-arrow magnitudes are compared only between simulation columns, not against the raster.',fontsize=9)
    fig.savefig(OUT/filename,dpi=150);plt.close(fig)

for t in [90,300]:
    col=[x-20 for x in TIMES].index(t)
    plots([('before',col,'Before resistive correction'),('after',col,'After resistive correction'),('pdf',col,'Original target PDF (raster)')],f'before_after_pdf_t{t}.png',f'Lunar IMF step: figure t={t} s (simulation t={t+20} s)')
plots([('after',col,f'Figure t={t-20} s') for col,t in enumerate(TIMES)],'corrected_all_times.png','Lunar IMF 2 -> 12 nT: corrected resistive operator, local 6 ranks')

fig,axs=plt.subplots(2,3,figsize=(14,8),layout='constrained')
for label,style in [('before','s--'),('after','o-')]:
    axs[0,0].plot([t-20 for t in TIMES],[report['snapshots'][str(t)]['fields'][label]['R7']['median'] for t in TIMES],style,label=label)
axs[0,0].errorbar([t-20 for t in TIMES],[p['R7']['median'] if p['R7']['median'] is not None else np.nan for p in pdf],yerr=[p['pixel_width_R'] for p in pdf],fmt='k^--',label='Original PDF, one-pixel scale')
axs[0,0].plot([t-20 for t in TIMES],[h['radius_B7_median_R'] if h['radius_B7_median_R'] is not None else np.nan for h in hist],'d:',label='Historical PNG')
axs[0,0].set(xlabel='Figure time [s]',ylabel='R7 / R',title='Same 7 nT threshold; sources distinguished')
for region in regions:
    axs[1,0].plot([t-20 for t in TIMES],[100*report['snapshots'][str(t)]['norms'][region]['B_cell'] for t in TIMES],'o-',label=region)
axs[1,0].set(xlabel='Figure time [s]',ylabel='B relative L2 change [%]',title='Correction effect on identical cells')
for col,idx in [(1,2),(2,4)]:
    for label,style in [('before','--'),('after','-')]:
        for row in [0,1]:axs[row,col].plot(yline,profiles[label][idx][:,row],style,label=label)
    axs[0,col].plot(yline,pdf[idx]['B_YZ'],'k:',label='Original PDF raster')
    axs[1,col].plot(yline,pdf[idx]['n_YZ'],'k:',label='Original PDF raster')
    axs[0,col].set(xlabel='y/R',ylabel='|B| [nT]',title=f'x=-2R, z=0, figure t={TIMES[idx]-20} s')
    axs[1,col].set(xlabel='y/R',ylabel='n [cm$^{-3}$]')
for ax in axs.flat:ax.legend(fontsize=8);ax.grid(alpha=.3)
fig.savefig(OUT/'metrics_summary.png',dpi=150);plt.close(fig)

# Keep reference profiles with missing (arrow/annotation) samples as null.
report['reference_calibration']= [{k:(v.tolist() if isinstance(v,np.ndarray) else v) for k,v in p.items()} for p in pdf]
report['wake_profile_y_R']=yline.tolist();report['profiles']={k:[v.tolist() for v in vv] for k,vv in profiles.items()}
def clean(v):
    if isinstance(v,float) and not np.isfinite(v):return None
    if isinstance(v,dict):return {k:clean(x) for k,x in v.items()}
    if isinstance(v,list):return [clean(x) for x in v]
    return v
(OUT/'comparison.json').write_text(json.dumps(clean(report),indent=2,allow_nan=False))
print(json.dumps({t:item for t,item in report['snapshots'].items()},indent=2))
