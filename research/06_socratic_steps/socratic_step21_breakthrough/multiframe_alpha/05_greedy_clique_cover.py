#!/usr/bin/env python3
"""Quick greedy clique-cover diagnostic for U_lowe_K5 and U_lowe_K6 (unit-cube cliques)."""
import itertools, numpy as np, time, json
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
def build(K):
    P=np.loadtxt(f'{T}/frames/U_lowe_K{K}.txt',dtype=np.int64); n=len(P)
    code={tuple(r):i for i,r in enumerate(P.tolist())}
    offs=list(itertools.product([0,1],repeat=5))
    cl=set()
    t0=time.time()
    for base in itertools.product(range(7),repeat=5):
        mem=[]
        for o in offs:
            q=tuple((base[j]+o[j])%7 for j in range(5))
            if q in code: mem.append(code[q])
        if len(mem)>=2: cl.add(tuple(sorted(mem)))
    cl=list(cl); print(f'K{K}: n={n} cliques={len(cl)} build {time.time()-t0:.1f}s',flush=True)
    return n,cl
for K in (5,6):
    n,cl=build(K)
    masks=[sum(1<<i for i in c) for c in cl]
    full=(1<<n)-1
    covered=0; chosen=0; t0=time.time()
    while covered!=full:
        best=-1; bi=-1
        for j,m in enumerate(masks):
            g=(m & ~covered).bit_count()
            if g>best: best=g; bi=j
        covered |= masks[bi]; chosen+=1
    print(f'K{K}: greedy clique cover {chosen} (n={n}) in {time.time()-t0:.1f}s',flush=True)