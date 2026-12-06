from pathlib import Path
import sys
import numpy as np
import json

root = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path.cwd()
namespace = {'__file__': str(Path(__file__).with_name('analyze_step.py'))}
exec(Path(__file__).with_name('analyze_step.py').read_text().split('rows=[];')[0], namespace)
reference = namespace['reference']
rows = []
sample = np.linspace(.1,.85,1000)
for mode in ['step_uniform','step_layered']:
    r,a,ap = reference(mode)
    q,b,bp = reference(mode,4000,.5)
    u = np.interp(sample,r[1:],a[1:]/r[1:]+ap[1:])
    v = np.interp(sample,q[1:],b[1:]/q[1:]+bp[1:])
    rows.append(dict(mode=mode,max_profile_change_nT=float(np.max(np.abs(u-v))),
                     ring_change_nT=float(np.interp(.65,sample,u-v)),
                     relative_profile_L2=float(np.linalg.norm(u-v)/np.linalg.norm(v))))
(root/'reference_convergence.json').write_text(json.dumps(rows,indent=2))
print(json.dumps(rows,indent=2))
