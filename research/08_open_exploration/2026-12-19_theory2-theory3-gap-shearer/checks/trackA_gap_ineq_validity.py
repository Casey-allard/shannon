#!/usr/bin/env python3
"""Numerically check all stated axis-parallel 1D/k-subspace gap inequalities on real champions."""
import itertools,json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[3]
alphas={1:3,2:10,3:33,4:108,5:367}
base=ROOT/'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds'
seeds={4:'seed_d4_108.txt',5:'seed_d5_367.txt'}
out={}
for d,fn in seeds.items():
 pts=np.array([list(map(int,l.split())) for l in (base/fn).read_text().splitlines() if l.strip()])
 S=np.zeros((7,)*d,dtype=np.int16); S[tuple(pts.T)]=1
 G=np.ones((7,)*d,dtype=np.int16)
 for shift in itertools.product((0,-1),repeat=d): G-=np.roll(S,shift=shift,axis=tuple(range(d)))
 assert G.min()>=0
 checks=0; bad=0; minmargin=None
 for k in range(1,d+1):
  for fixed_axes in itertools.combinations(range(d),d-k):
   for fixedvals in itertools.product(range(7),repeat=d-k):
    ix=[slice(None)]*d
    for ax,val in zip(fixed_axes,fixedvals): ix[ax]=val
    margin=int(G[tuple(ix)].sum())-(7**k-2**k*alphas[k]); checks+=1
    minmargin=margin if minmargin is None or margin<minmargin else minmargin
    bad+=margin<0
 out[str(d)]={'M':len(pts),'Gsum':int(G.sum()),'subspace_checks':checks,'violations':int(bad),'min_margin':int(minmargin)}
 print(d,out[str(d)])
(HERE/'trackA_gap_ineq_validity.json').write_text(json.dumps(out,indent=1)+'\n')
