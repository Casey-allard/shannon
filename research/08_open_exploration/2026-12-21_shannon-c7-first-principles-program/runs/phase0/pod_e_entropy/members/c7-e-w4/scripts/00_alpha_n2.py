#!/usr/bin/env python3
"""Exact independent-set enumeration for C7^2 (49 vertices) by bitset branch and bound.
Returns alpha(C7^2), number of maximum independent sets, and one support list.
Compatibility: distinct x,y are nonadjacent in C7^2 iff some coordinate differs by 2 or 3 mod 7.
"""
import json
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs" if False else HERE.parent/"outputs"
OUT.mkdir(exist_ok=True)
N=7
states=[(a,b) for a in range(N) for b in range(N)]
def compat(u,v):
    if u==v: return False
    return any(((u[i]-v[i])%N) in (2,3,4,5) for i in range(2))
# compat = can coexist in independent set (non-edge)
adjmask=[]
for i,u in enumerate(states):
    m=0
    for j,v in enumerate(states):
        if compat(u,v): m|=1<<j
    adjmask.append(m)

best=[0]; count=[0]; examples=[]
def expand(cand, size, chosen):
    if not cand:
        if size>best[0]:
            best[0]=size; count[0]=1; examples.clear(); examples.append(list(chosen))
        elif size==best[0]:
            count[0]+=1
            if len(examples)<5: examples.append(list(chosen))
        return
    # upper bound: greedy coloring of candidate graph? simple size bound
    if size + cand.bit_count() < best[0]:
        return
    # choose pivot vertex in cand with few candidates? branch include/exclude
    # Heuristic: pick vertex with max degree in cand (most constraining)
    # iterate bits
    m=cand
    # simple: pick lowest bit
    # To reduce symmetry, use branch and bound with greedy lower bound
    if size + cand.bit_count() == best[0] and best[0]>0:
        # could still find equal/smaller; need count of equal if all cand compatible? skip for counting exact only
        pass
    while m:
        lsb=m & -m; v=lsb.bit_length()-1
        # include v
        newcand=cand & adjmask[v]
        # only consider vertices >? We need avoid duplicates: standard: branch on a vertex; exclude from further loop
        expand(newcand, size+1, chosen+[v])
        # exclude v from cand for subsequent branches
        cand &= ~lsb
        m &= ~lsb
        if size + cand.bit_count() < best[0]: break

# First find one max with greedy/local to seed best
import random
random.seed(0)
# simple sequential greedy with candidate ordering
def greedy():
    cand=(1<<49)-1; chosen=[]
    while cand:
        # pick vertex with fewest compatible neighbors (max degree in C7^2)
        bits=[i for i in range(49) if cand>>i&1]
        v=min(bits,key=lambda i:(cand&adjmask[i]).bit_count())
        chosen.append(v); cand &= adjmask[v]
    return chosen
g=greedy(); best[0]=len(g); count[0]=0; examples=[g]
print('greedy size',len(g))
# full enumeration with pruning best
expand((1<<49)-1,0,[])
print('alpha',best[0],'count',count[0],'examples',examples[:1])
out={"alpha":best[0],"num_max_codes":count[0],"one_code_states":[states[i] for i in examples[0]],
     "one_code_indices":examples[0],"n_vertices":49}
with open(OUT/"alpha_n2.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
