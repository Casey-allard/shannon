#!/usr/bin/env python3
r"""Analyze the 8 m=4 independent-line quotient graphs Q_H = C7^4/H.

For each line orbit representative v in F7^4:
  quotient pi: F7^4 -> F7^3 with kernel H=<v>;
  S_H = pi({-1,0,1}^4\{0}) (collisions possible);
  Q_H = Cay(F7^3, S_H), 343 vertices.
Compute degree, spectrum via characters, and theta by the exact
translation-invariant/Delsarte LP:
  max 343 F(0) s.t. F(chi)>=0, sum F=1,
  sum F(chi) cos(2pi chi.s/7)=0 for s in S_H (mod +-).
"""
import itertools, json, os, sys, time
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CAMPAIGN = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
ORBITS = os.path.join(CAMPAIGN, "runs/phase12/pod_s_spectral/lead/outputs/line_orbits.json")
THETA_REF = 17.307456172184565

def quotient_set(v):
    v = list(v)
    k = next(i for i, x in enumerate(v) if x != 0)
    inv = pow(v[k], -1, 7)
    coords = [i for i in range(4) if i != k]
    S = set()
    for d in itertools.product(range(-1, 2), repeat=4):
        if all(x == 0 for x in d):
            continue
        # pi_i(x)=x_i - v_i/v_k x_k for i != k
        y = []
        for i in coords:
            y.append((d[i] - v[i] * inv * d[k]) % 7)
        S.add(tuple(y))
    return S

def cos_matrix():
    verts = [(a,b,c) for a in range(7) for b in range(7) for c in range(7)]
    idx = {v:i for i,v in enumerate(verts)}
    C = np.empty((343,343), dtype=np.float64)
    for i,ch in enumerate(verts):
        dots = np.array([(ch[0]*x[0]+ch[1]*x[1]+ch[2]*x[2])%7 for x in verts])
        C[i] = np.cos(2*np.pi*dots/7)
    return verts, idx, C

def main():
    with open(ORBITS) as fh:
        od = json.load(fh)
    verts, idx, C = cos_matrix()
    N = 343
    out = {"theta_reference": THETA_REF, "orbits": []}
    for oi, o in enumerate(od["orbits"]):
        v = o["rep"]
        S = quotient_set(v)
        S0 = S - {(0,0,0)}
        # check symmetry -S=S
        sym = all(tuple((-x)%7 for x in s) in S0 for s in S0)
        deg = len(S0)
        # spectrum by characters
        vals = []
        for ch in verts:
            val = sum(np.cos(2*np.pi*((ch[0]*s[0]+ch[1]*s[1]+ch[2]*s[2])%7)/7) for s in S0)
            vals.append(val)
        vals = np.array(vals)
        # distinct values rounded
        keys = np.round(vals, 8)
        uniq, counts = np.unique(keys, return_counts=True)
        # theta LP
        reps=[]; seen=set()
        for s in S0:
            neg=tuple((-x)%7 for x in s)
            if s in seen: continue
            seen.add(s); seen.add(neg); reps.append(s)
        rows=[np.ones(N)]
        for s in reps:
            rows.append(C[idx[s]])
        Aeq=np.array(rows); beq=np.zeros(len(rows)); beq[0]=1.0
        c=np.zeros(N); c[0]=-N
        res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
        theta=float(-res.fun) if res.success else None
        # Schrijver theta' (add f>=0 entrywise; translation-invariant f)
        res2=linprog(c,A_ub=-C,b_ub=np.zeros(N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
        thp=float(-res2.fun) if res2.success else None
        row={"orbit_index":oi,"rep":v,"orbit_size":o["size"],
             "degree":deg,"symmetric":bool(sym),
             "num_distinct_eigenvalues":int(len(uniq)),
             "spectrum_min_max":[float(vals.min()),float(vals.max())],
             "theta":theta,"theta_prime":thp,
             "theta_minus_reference":None if theta is None else theta-THETA_REF,
             "eigenvalues":[[float(u),int(cnt)] for u,cnt in zip(uniq,counts)]}
        out["orbits"].append(row)
        print(json.dumps({k:row[k] for k in ("orbit_index","rep","degree","num_distinct_eigenvalues","theta","theta_prime","theta_minus_reference")}),flush=True)
    with open(os.path.join(HERE,"outputs","qh4_orbits_theta.json"),"w") as fh:
        json.dump(out,fh,indent=1)
    tight=[r for r in out["orbits"] if r["theta"] is not None and abs(r["theta"]-THETA_REF)<1e-7]
    print("theta-tight orbits:",len(tight),[r["rep"] for r in tight])

if __name__=="__main__":
    main()
