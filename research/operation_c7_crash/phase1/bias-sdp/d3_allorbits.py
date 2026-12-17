import numpy as np, itertools, json, time, sys
sys.path.insert(0,'.')
from d3_bias_sdp import solve_biased

# canonical orbit reps for nonzero characters in Z7^3 under signed coordinate permutations
def canon(l): return tuple(sorted(min(x,7-x) for x in l))
reps={}
for l in itertools.product(range(7),repeat=3):
    if all(x==0 for x in l): continue
    c=canon(l)
    if c not in reps: reps[c]=l
print('num orbits',len(reps))
for c,l in reps.items(): print(c,l)

out={}
for c,l in reps.items():
    t=time.time(); v,st,tt=solve_biased(3,l,0.7077,0.0)
    out[str(c)]=dict(val=None if v is None else float(v), status=st, time=time.time()-t)
    print(c,l,'%.4f'%v,st,'%.1f'%(time.time()-t), flush=True)
    with open('d3_bc_allorbits_07077.json','w') as f: json.dump(out,f,indent=1)
print('max', max(o['val'] for o in out.values() if o['val'] is not None))