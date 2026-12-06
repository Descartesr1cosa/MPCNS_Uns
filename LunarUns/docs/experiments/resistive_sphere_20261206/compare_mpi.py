from pathlib import Path
import sys
import json
import numpy as np

root = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path.cwd()
def read(prefix):
    files = list(root.glob(prefix + '_r*.csv'))
    assert files, prefix
    d = np.concatenate([np.loadtxt(p, delimiter=',', skiprows=1) for p in files])
    d = d[np.argsort(d[:,0])]
    assert len(np.unique(d[:,0])) == len(d)
    return d

rows = []
for a, b, rotation in [
    ('gaussian_n8_a0_f1_np1', 'full_n8_f1_a0', 0),
    ('step_layered_n8_a0_f1_np1', 'step_layered_n8_a0_f1_np6', 0),
    ('tight_layered_np1', 'tight_layered_np6', 0),
    ('tight_layered_np6', 'tight_layered_rot_np6', 22.5),
    ('layered_n12_restart80', 'layered_n12_tight_restart80', 0),
]:
    if not list(root.glob(b+'_r*.csv')): continue
    x, y = read(a), read(b)
    assert np.array_equal(x[:,0],y[:,0])
    theta = rotation*np.pi/180
    inv = np.array([[np.cos(theta), np.sin(theta),0],[-np.sin(theta),np.cos(theta),0],[0,0,1]])
    y[:,1:4] = y[:,1:4]@inv.T
    y[:,5:8] = y[:,5:8]@inv.T
    assert np.max(np.abs(x[:,1:4]-y[:,1:4])) < 1e-12
    diff = x[:,5:8]-y[:,5:8]
    rel = np.sqrt(np.sum(x[:,4,None]*diff**2)/np.sum(x[:,4,None]*x[:,5:8]**2))
    rows.append(dict(a=a,b=b,rotation=rotation,relative_L2=rel,max_vector_delta=np.linalg.norm(diff,axis=1).max()))
(root/'mpi_comparison.json').write_text(json.dumps(rows,indent=2))
print(json.dumps(rows,indent=2))
