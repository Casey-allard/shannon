#!/usr/bin/env python3
"""Normalise the two d=5 M=367 Gao gadgets into local files and verify all gadget
conditions exactly.  Sources are read-only prior campaign artifacts:
 - seed gadget: ../2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/
   pod3_blowup/agents/lq-p3-w07/gadget.json (profile (367,4,367,349,9,9))
 - canonical PS gadget: same campaign .../lq-p3-w08/base_gadget.json
   (paper conversion gao profile [367,8,367,322,26,19]).
"""
import json, os, itertools
W=os.path.dirname(os.path.abspath(__file__))
ROOT=os.path.abspath(os.path.join(W,"../../../../../../../../"))
# robust root detection: report path from git-free fixed location
ROOT="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
PRIOR=ROOT+"/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents"
def cyc(a,b):
    d=abs(a-b); return min(d,7-d)
def conf(a,b): return all(cyc(a[i],b[i])<=1 for i in range(len(a)))
def independent(ps):
    ps=list(ps)
    return not any(conf(ps[i],ps[j]) for i in range(len(ps)) for j in range(i+1,len(ps)))
def cross_ind(P,Q):
    return not any(conf(a,b) for a in P for b in Q)
def closed(pts):
    out=set()
    for p in pts:
        for off in itertools.product((-1,0,1),repeat=len(p)):
            out.add(tuple((p[i]+off[i])%7 for i in range(len(p))))
    return out
def verify(g,name):
    I=[tuple(x) for x in g["I"]]; R=[tuple(x) for x in g["R"]]; Q=[tuple(x) for x in g["Q"]]
    PH=[tuple(x) for x in g["P_H"]]; PV=[tuple(x) for x in g["P_V"]]
    X=[tuple(x) for x in g["X"]]; X0=[tuple(x) for x in g["X0"]]; XH=[tuple(x) for x in g["XH"]]; XV=[tuple(x) for x in g["XV"]]
    NH=closed(PH); NV=closed(PV); Z=NH&NV
    I12=set(I); R12=set(R); Q12=set(Q)
    assert len(I)==len(I12) and len(R)==len(R12) and len(Q)==len(Q12)
    assert R12<=I12 and len(R12)==len(PH)==len(PV)
    assert Q12.isdisjoint(I12) and R12.isdisjoint(Q12)
    # private pairs: q private neighbor of r
    for r,q in zip(R,Q):
        nb=[a for a in I if a!=r and conf(q,a)]
        assert not nb and conf(r,q)
    assert independent(I) and independent(PH) and independent(PV) and independent(X)
    assert set(PH)|set(PV)==R12|Q12 and set(PH)&set(PV)==set()
    assert set(X)&Z==set()
    assert set(X0)|set(XH)|set(XV)==set(X) and not(set(X0)&set(XH)) and not(set(X0)&set(XV)) and not(set(XH)&set(XV))
    assert set(XH)==set(X)&NH and set(XV)==set(X)&NV
    assert set(X0)==set(X)-NH-NV
    # X is disjoint from PH/PV? Not required explicitly; disjoint from Z is.
    assert len(I)==367
    prof=[len(I),len(R),len(X),len(X0),len(XH),len(XV)]
    g2=dict(name=name,dimension=5,I=[list(x) for x in I],R=[list(x) for x in R],Q=[list(x) for x in Q],
            P_H=[list(x) for x in PH],P_V=[list(x) for x in PV],
            X=[list(x) for x in X],X0=[list(x) for x in X0],XH=[list(x) for x in XH],XV=[list(x) for x in XV],
            profile=prof,checks=dict(I_independent=True,PH_independent=True,PV_independent=True,
            X_independent=True,X_disjoint_Z=True,transversals_complementary=True,private_pairs_ok=True))
    print(name,"verified profile",prof,flush=True)
    return g2
with open(PRIOR+"/lq-p3-w07/gadget.json") as f: g7=json.load(f)
seed=verify(g7,"d5_seed_t4")
with open(PRIOR+"/lq-p3-w08/base_gadget.json") as f: b=json.load(f)
gg=b["gao_gadget_sets"]; aux=b["auxiliary"]
canon=dict(I=gg["I_B_union_O"],X=gg["X_N_union_A_union_D"],
           X0=aux["X0_F_N"],XH=aux["XH_F_D"],XV=aux["XV_F_A"],
           R=[p["r"] for p in b["private_pairs"]],Q=[p["q"] for p in b["private_pairs"]],
           P_H=b["transversals"]["P_H"],P_V=b["transversals"]["P_V"])
canon=verify(canon,"d5_canonicalPS_t8")
for fn,g in [("gadget_d5_seed.json",seed),("gadget_d5_canonical.json",canon)]:
    with open(W+"/"+fn,"w") as f: json.dump(g,f,indent=1)
