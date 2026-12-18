#!/usr/bin/env python3
"""Reduction rules for MIS on U_lowe_K6: degree<=2 + domination; measure kernel size."""
import numpy as np
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
A=np.load(R+'/results/adj_K6.npy'); n=A.shape[0]
adj=[set(np.nonzero(A[i])[0].tolist()) for i in range(n)]
active=set(range(n)); forced=[]
def remove(v):
    for u in list(adj[v]): adj[u].discard(v)
    adj[v].clear(); active.discard(v)
changed=True; rounds=0
while changed:
    changed=False; rounds+=1
    # degree 0 or 1
    for v in list(active):
        if v not in active: continue
        d=len(adj[v])
        if d==0: forced.append(v); remove(v); changed=True
        elif d==1:
            u=next(iter(adj[v])); forced.append(v); remove(v); remove(u); changed=True
    # domination: if N[u] subseteq N[v] (both active, closed nbhd in active) remove v
    # do a pass over vertices sorted by degree
    # use bitsets
    if not changed:
        bits={v: (1<<v) | sum(1<<u for u in adj[v]) for v in active}
        # for each u, find v s.t. bits[u] | bits[v] == bits[v]
        # quick: sort by bit_count; for small degrees check candidates
        for u in list(active):
            if u not in active: continue
            bu=bits.get(u)
            if bu is None: continue
            for v in list(active):
                if v==u or v not in active: continue
                bv=bits.get(v)
                if bv is None: continue
                if (bu|bv)==bv:
                    remove(v); changed=True; break
            if changed: break
print('after reductions: active',len(active),'forced',len(forced),'rounds',rounds)
deg=np.array([len(adj[v]) for v in active]) if active else np.array([])
if len(deg): print('degree hist', np.bincount(deg).tolist())
np.save(R+'/results/kernel_active_K6.npy', np.array(sorted(active),dtype=np.int64))
np.save(R+'/results/kernel_forced_K6.npy', np.array(forced,dtype=np.int64))