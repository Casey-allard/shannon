#!/usr/bin/env python3
"""Local support-pattern mutations around the d=4 sum-13 counterexample,
looking for a feasible sum-14+ all-lines configuration."""
import json, sys, time
import numpy as np
sys.path.insert(0, 'scripts')
from vecopt import run

base = {
 0:(3,4), 1:(0,4), 2:(6,2), 3:(1,4), 4:(5,6), 5:(0,1), 6:(3,2)
}
def pattern_from(supports):
    active=[]
    for i,cols in supports.items():
        for b in cols:
            active.append((i,int(b),1))
    return active

def potential_spans(active,d=4):
    by={}
    for i,b,r in active: by[i]=by.get(i,0)+1
    return sum(min(d,s) for s in by.values())

candidates=[]
# single-slot moves: replace one of the two columns of one message by any other column
for i in range(7):
    for which in (0,1):
        other=base[i][1-which]
        old=base[i][which]
        for nb in range(7):
            if nb in (other,old): continue
            new=dict(base); cols=[other,nb]; new[i]=tuple(cols)
            key=tuple(sorted((k,tuple(sorted(v))) for k,v in new.items()))
            candidates.append((key,new))
# dedupe
seen=set(); uniq=[]
for key,new in candidates:
    if key in seen: continue
    seen.add(key); uniq.append(new)
print('unique single mutations',len(uniq),flush=True)
t0=time.time()
best=(13,None)
feas=[]
for idx,supports in enumerate(uniq):
    active=pattern_from(supports)
    res=run(4,active,iters=900,restarts=2,seed=5000+idx)
    if res['feasible']:
        feas.append((res['sum_span'],supports,res))
        if res['sum_span']>best[0]:
            best=(res['sum_span'],supports)
            print('NEW',best[0],supports,flush=True)
        if res['sum_span']>=14:
            print('FOUND SUM>=14',supports,res,flush=True)
            break
    if idx%30==0:
        print(idx,'feas',len(feas),'best',best[0],'elapsed',round(time.time()-t0,1),flush=True)
print('done',len(uniq),'feasible',len(feas),'best',best[0],'elapsed',round(time.time()-t0,1))
with open('outputs/local_mutations_d4.json','w') as f:
    json.dump({'num_candidates':len(uniq),'feasible':[{'sum':s,'supports':{str(k):list(v) for k,v in sp.items()},'loss':r['loss']} for s,sp,r in feas],'best':best[0]},f,indent=1)
