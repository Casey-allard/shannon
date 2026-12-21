"""Build explicit sparse tensors on the three 77-support families from the
ILP-maximal degeneration-free support O34, plus coefficient/rank probes.

Also verifies that O34 contains no feasible monomial-degeneration hyperedge E_D.
"""
import sys; sys.dont_write_bytecode = True
import os, json, itertools, random
from fractions import Fraction
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from lib77 import P, FAMILIES, support, offdiag, ranks3, tensor_from_entries

OUT=os.path.join(HERE,'..','outputs')
with open(os.path.join(OUT,'hitting77.json')) as fh: H=json.load(fh)
O=[tuple(t) for t in H['O_max_degeneration_free']]
assert len(O)==34
# verify no E_D inside O using enum file
with open(os.path.join(OUT,'enum77_F357.json')) as fh: EN=json.load(fh)
for raw in EN['feasible_D']:
    D=[tuple(t) for t in raw]
    E=set(t for t in D if not (t[0]==t[1]==t[2]))
    assert not E<=set(O), ("hyperedge inside O",E)
print('O34 degeneration-free verified; offdiag',len(O))

def analyze_entries(entries, perm, fam):
    allowed=set(support(fam))
    ents={}
    for t,v in entries.items():
        nt=tuple(t[perm[i]] for i in range(3))
        ents[nt]=v
    bad=[t for t,v in ents.items() if v!=0 and t not in allowed]
    T=dict(ents)
    for v in range(P):
        T[(v,v,v)]=T.get((v,v,v),Fraction(1))
    r=ranks3(T)
    return {"fits": not bad and all(T[(v,v,v)]!=0 for v in range(P)),
            "bad": [list(t) for t in bad[:5]],
            "ranks": {str(k):v for k,v in r.items()},
            "entries": [[list(t),str(v)] for t,v in sorted(T.items()) if v!=0]}

embed={"F357":[0,1,2],"F367":[0,2,1],"F567":[2,0,1]}
base={}
for v in range(P): base[(v,v,v)]=Fraction(1)
for t in O: base[t]=Fraction(1)
res={"O34":H['O_max_degeneration_free'],"allones_ranks":{}}
for fam in FAMILIES:
    rec=analyze_entries(base,embed[fam],fam)
    res["allones_ranks"][fam]={"fits":rec["fits"],"ranks":rec["ranks"],"bad":rec["bad"]}
    print('allones O34',fam,rec['ranks'],flush=True)
# coefficient/rank probes on F357 (same for isomorphic others): random integer coeffs on O and subsets
rng=np.random.default_rng(4242)
def make_T(coeff_map):
    T={}
    for v in range(P): T[(v,v,v)]=Fraction(1)
    for t,c in coeff_map.items():
        if c!=0: T[t]=Fraction(int(c))
    return T
mins={}
probe_summary=[]
for sz in [4,8,12,16,20,24,34]:
    minrank=7; count_special=0
    for trial in range(30):
        sub=rng.choice(len(O),size=min(sz,len(O)),replace=False)
        coeff={O[int(j)]:int(rng.choice([-2,-1,1,2])) for j in sub}
        T=make_T(coeff)
        r=ranks3(T)
        qs=[r[(m,)]['Q'] for m in range(3)]
        if min(qs)<minrank: minrank=min(qs)
        if any(x<7 for x in qs): count_special+=1
    probe_summary.append({"support_size":sz,"trials":30,"min_Q_rank":minrank,"num_with_rank_drop":count_special})
    print('sz',sz,'minrank',minrank,'special',count_special,flush=True)
res['coefficient_rank_probes']=probe_summary
# write entries of allones O34 for F357
res['tensor_F357_entries']=analyze_entries(base,[0,1,2],'F357')['entries']
with open(os.path.join(OUT,'sparse77_tensors.json'),'w') as fh:
    json.dump(res,fh,indent=1)
print('wrote sparse77_tensors.json')
