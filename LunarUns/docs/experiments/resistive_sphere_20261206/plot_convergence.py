from pathlib import Path
import sys
import json, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path.cwd()
n = np.array([4,8,12])
def errors(pattern):
    return [float(re.search(r'L2flux=([^ ]+)', (root/pattern.format(n=k)).read_text()).group(1)) for k in n]
old = errors('full_n{n}_f0_a0.log')
partial = errors('n{n}_f1_a0.log')
fixed = errors('full_n{n}_f1_a0.log')
fourfold = json.loads((root/'fourfold.json').read_text())
fig,axs = plt.subplots(1,2,figsize=(11,4.5),layout='constrained')
for label,v in [('Legacy',old),('Dual-line correction only',partial),('Both corrections',fixed)]:
    axs[0].loglog(n,100*np.array(v),'o-',label=label)
for f in [0,1]:
    vals = [next(r['A4'] for r in fourfold if r['n']==k and r['fixed']==f and r['rotation']==0 and r['radius']==.55) for k in n]
    axs[1].loglog(n,vals,'o-',label='Both corrections' if f else 'Legacy')
axs[0].set(ylabel='Relative face-flux L2 error [%]',title='Analytic diffusion: eta=0.1, T=0.2')
axs[1].set(ylabel='Fourfold error amplitude A4',title='Equator, r=0.55R; interpolation bias removed')
for ax in axs:
    ax.set(xlabel='Angular resolution n',xticks=n,xticklabels=['4 (832 cells)','8 (6656)','12 (22464)'])
    ax.grid(alpha=.3,which='both');ax.legend()
fig.savefig(root/'convergence_summary.png',dpi=160)
