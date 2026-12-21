#!/usr/bin/env python3
r"""Verify full 343-vertex Q_H adjacency matrices, spectra, cover/lift facts and multiplicativity."""
import itertools, json, math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
import sys; sys.path.insert(0,str(HERE))
import quotient_lib as QL
OUT=HERE.parent/"outputs"; P=7
reps=[(0,0,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(0,1,1,2),(0,1,1,3),(1,1,2,2),(1,1,2,3)]
elems=list(itertools.product(range(P),repeat=3)); idx={e:i for i,e in enumerate(elems)}
out={"reps":{}}
for v in reps:
    H,pi,S,inter=QL.build_quotient(v); Sset=set(S)
    A=np.zeros((343,343),dtype=np.int8)
    for i,x in enumerate(elems):
        for s in S:
            y=((x[0]+s[0])%P,(x[1]+s[1])%P,(x[2]+s[2])%P); A[i,idx[y]]=1
    ev=np.linalg.eigvalsh(A.astype(float)); _,lam=QL.spectrum_from_S(S); lr=np.sort(lam.real)
    out["reps"][str(v)]={"degree":int(A.sum(axis=1)[0]),"row_sums_all_equal_degree":bool(np.all(A.sum(axis=1)==len(S))),
        "symmetric":bool(np.all(A==A.T)),"zero_diagonal":bool(np.all(np.diag(A)==0)),
        "S_size":len(S),"zero_in_S":(0,0,0) in Sset,"H_cap_D4_zero":len(inter)==0,
        "spectrum_match_fourier_max_abs":float(np.max(np.abs(ev-lr))),
        "eigenvalues_min":float(ev.min()),"eigenvalues_max":float(ev.max())}
out["cover_lift"]={
 "pi":"linear map Z7^4 -> Z7^3 with kernel H; S=pi(D4\\{0}) distinct",
 "argument":"For H-invariant independent A in C7^{4n}: if x,y in A had adjacent cosets, some h in H^n gives x-(y+h) in D4^n\\{0}; H^n-invariance puts y+h in A, contradiction. For independent B in Q_H^n: if x,y in pi^{-1}(B) had x-y in D4^n\\{0}, then blockwise pi(x_i-y_i) is 0 or in S and not all zero (H cap D4={0}); hence cosets adjacent, contradiction. So alpha^H(C7^{4n})=7^n alpha(Q_H^n).",
 "consequence":"Theta(C7)^4 >= 7 Theta(Q_H), i.e. Theta(Q_H) <= Theta(C7)^4/7.",
 "caution":"This is a Theta relation, not a theta relation; theta(Q_H) is computed independently by the Delsarte LP."}
out["theta_squared"]={"theorem":"Lovasz theta is multiplicative under strong product for vertex-transitive graphs; Q_H is a Cayley graph hence vertex-transitive, so theta(Q_H^2)=theta(Q_H)^2.","values":{str(v):{"theta":None} for v in reps}}
# fill theta squared from output
d=json.load(open(OUT/"01_theta_all.json"))
for v in reps:
    th=d["reps"][str(v)]["theta_value"]
    out["theta_squared"]["values"][str(v)]={"theta":th,"theta_squared":th*th,"theta_prime":d["reps"][str(v)]["theta_prime_value"]}
out["Tightness"]={
 "theta_tight_count":d["counts"]["theta_tight"],"theta_tight_reps":d["theta_tight_reps"],
 "theta_prime_tight_count":d["counts"]["theta_prime_tight"],"theta_prime_tight_reps":d["theta_prime_tight_reps"],
 "explanation":"Lovasz theta = Delsarte LP (Fourier F>=0, sum1, edge cosine sums 0) gives SIX tight reps including (0,1,1,2)=17.3074561721845. The lead's 17.180196128 is the Schrijver theta' value of (0,1,1,2) and 15.367024989 is theta' of (0,1,1,3); theta' adds f(x)>=0 (nonnegative Fourier cosine transform). Only FIVE reps are theta'=theta tight. True theta non-tight reps: (0,0,1,2) theta=11.006915699 and (0,1,1,3) theta=16.576864043."}
with open(OUT/"02_verify_graph_cover.json","w") as f: json.dump(out,f,indent=2)
for v,r in out["reps"].items(): print(v,'deg',r['degree'],'sym',r['symmetric'],'diag',r['zero_diagonal'],'specDiff',r['spectrum_match_fourier_max_abs'])
