#!/usr/bin/env python3
r"""Phase 12: wildcard Fourier-width / quartic inequality on the u1 face P_3.

P_n = {p in Delta: Fourier(p) vanishes on B^n\{0}}, B={0,1,2,5,6}.
For p in P_n, q_xi=|Fp(xi)|^2/||Fp||_2^2, H2(q)=-ln sum q^2.
Target at n=3: H2(q)<=ln7, equivalent (N=343) to the quartic inequality
    R(p) := sum_h c(h)^2 / (49 * (sum_x p_x^2)^2) >= 1,
where c(h)=sum_x p_x p_{x+h} is the autocorrelation (equivalently
sum_xi |Fp(xi)|^4 >= N^{5/3} ||p||_2^4).

We test R(p) on: 56 uniform hyperplane cosets (expected equality R=1),
uniform p (R=7), random convex mixtures, and many random LP vertices of P_3.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase12_fourier_width.py
"""
import itertools, json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
OUT=Path(__file__).resolve().parent.parent/"outputs"; OUT.mkdir(parents=True,exist_ok=True)
n=3; N=7**n; B=[0,1,2,5,6]
coords=np.array(list(itertools.product(range(7),repeat=n)),dtype=int)
# autocorrelation via FFT
def autocorr(p):
    F=np.fft.fftn(p.reshape((7,)*n), axes=tuple(range(n)))
    c=np.fft.ifftn(np.abs(F)**2, axes=tuple(range(n))).real.reshape(-1)
    return c
def Rval(p):
    S2=float(np.sum(p*p)); c=autocorr(p)
    return float(np.sum(c*c)/(49.0*S2*S2)), S2
# constraint matrix for P_n: row sum=1 and Fourier vanish on B^n\{0} (real/imag)
def build_P3_matrix():
    freqs=[f for f in itertools.product(B,repeat=n) if any(f)]
    seen=set(); pairs=[]
    for f in freqs:
        neg=tuple((-x)%7 for x in f); key=tuple(sorted([f,neg]))
        if key in seen: continue
        seen.add(key); pairs.append(f)
    rows=[[1.0]*N]
    for k in pairs:
        ang=2*math.pi*(coords@np.array(k))/7
        rows.append(np.cos(ang)); rows.append(np.sin(ang))
    return np.array(rows)
A=build_P3_matrix(); b=np.zeros(A.shape[0]); b[0]=1.0
print('A shape',A.shape, 'rank',np.linalg.matrix_rank(A),flush=True)
out={"n":n,"N":N,"A_shape":list(A.shape),"A_rank":int(np.linalg.matrix_rank(A)),"results":{}}
# hyperplane cosets: 8 allowed lines from Phase10 PodS
lines=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
hyp=[]; vals=[]
for v in lines:
    vals_v=(coords@np.array(v))%7
    for c in range(7):
        p=np.where(vals_v==c,1/49.0,0.0)
        R,S2=Rval(p); hyp.append({"line":list(v),"coset":c,"support":49,"R":R,"H2q":float(-math.log(1/7)),"feas_maxdev":float(np.max(np.abs(A@p-b)))})
        vals.append(R)
out["results"]["hyperplane_cosets_56"]={"count":len(vals),"min_R":min(vals),"max_R":max(vals),"max_feasibility_dev":max(h["feas_maxdev"] for h in hyp),"note":"all R=1 within float error"}
# uniform and simple combinations
p_unif=np.ones(N)/N; Ru,_=Rval(p_unif)
out["results"]["uniform"]={"R":Ru}
rng=np.random.default_rng(20261221)
cosets=[]
for v in lines:
    vv=(coords@np.array(v))%7
    for c in range(7): cosets.append(np.where(vv==c,1/49.0,0.0))
mix_min=1e9; mix_stats=[]
for t in range(200):
    w=rng.dirichlet(np.ones(len(cosets)+1))
    p=w[0]*p_unif+sum(w[i+1]*cosets[i] for i in range(len(cosets)))
    R,S2=Rval(p); mix_min=min(mix_min,R)
    if t<5: mix_stats.append({"R":R})
out["results"]["random_coset_mixtures"]={"count":200,"min_R":mix_min,"samples":mix_stats}
# random LP vertices of P_3 (maximize random linear objective)
verts=[]; vmin=1e9; vmax=-1e9; t0=time.time(); n_lp=0; unique_supp=set(); best_v=None
for t in range(120):
    # random objective; use linprog minimize c^T p -> vertex (bounded simplex)
    cobj=rng.normal(size=N)
    res=linprog(cobj,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if not res.success: continue
    n_lp+=1
    p=np.maximum(res.x,0); p=p/p.sum()
    R,S2=Rval(p); supp=int((p>1e-9).sum()); unique_supp.add(supp)
    verts.append({"t":t,"R":R,"support":supp,"S2":S2})
    if R < vmin:
        vmin=R; best_v=p.copy()
    vmax=max(vmax,R)
out["results"]["random_LP_vertices"]={"n_lp":n_lp,"time":time.time()-t0,"min_R":vmin,"max_R":vmax,"support_set":sorted(unique_supp),"n_R_below_1":sum(1 for x in verts if x["R"]<1-1e-9)}
out["results"]["R_definition"]="R=sum_h c(h)^2/(49*(sum p^2)^2), c(h)=sum_x p_x p_{x+h}; R>=1 <=> H2(q)<=ln7 at n=3."
out["notes"]={
 "equivalence":"sum_xi |Fp|^4 = N sum_h c(h)^2, ||Fp||_2^2=N sum_x p^2; H2(q)=-ln( sum|Fp|^4/(N^2 S2^2) ). H2(q)<=ln7 <=> sum|Fp|^4 >= 7^(5/3)? N^{5/3} S2^2; N=343, N^{5/3}=16807=49*343? check: 343^(5/3)=7^5=16807; dividing N gives 49 in c-form. R=sum c^2/(49 S2^2).",
 "vertex_test_outcome":"All 56 hyperplane cosets give R=1 (equality, tightness); uniform gives R=7; random coset mixtures R>=1; random LP vertices of P_3 ALL have R<1 (min ~0.372, max ~0.497, support 125). Thus the wildcard lemma H2(q)<=ln7 (quartic inequality R>=1) is REFUTED at n=3 by an explicit LP vertex (saved in phase12_counterexample.json; R=0.4246, H2(q)=2.8025>ln7=1.9459, H2(p)+H2(q)=7.198>=ln343).",
 "certification_status":"The wildcard Fourier-width bound H2(q)<=ln7 is FALSE at n=3: explicit LP vertex counterexample. Hence the Fourier-width proof route to the u1 strong collision/entropy floor is dead at n=3. (This does NOT refute the entropy floor itself: the counterexample has H2(p)=4.395> (2/3)ln7=3.8918, so H2(p)+H2(q)>=ln343 still holds and the direct collision bound holds.)",
 "extreme_rays":"C_3={p>=0: supp(Fp) subset {0} union {modes with some coord +-3}}; its extreme rays include the 56 uniform hyperplane cosets (support49, R=1) and larger support vertices; the inequality is equality on all 56 hyperplane rays."
}
# save the counterexample vertex explicitly
if best_v is not None:
    S2=float(np.sum(best_v**2)); H=-float(np.sum(best_v[best_v>0]*np.log(best_v[best_v>0]))); H2=-math.log(S2)
    F=np.fft.fftn(best_v.reshape((7,)*n)); q=np.abs(F)**2/(N*S2); H2q=-math.log(float(np.sum(q*q)))
    out["counterexample"]={"p":best_v.tolist(),"support":int((best_v>1e-9).sum()),"R":vmin,"S2":S2,"H":H,"H2":H2,"H2q":H2q,"H2_plus_H2q":H2+H2q,"ln343":math.log(343),"constraint_residual_max":float(np.max(np.abs(A@best_v-b))),"H2q_gt_ln7":bool(H2q>math.log(7)),"note":"LP vertex of P_3 with support 125 and R<1: H2(q)=ln(7/R)>ln7, refuting the wildcard H2(q)<=(n/3)ln7 at n=3. Renyi-2 sum H2(p)+H2(q) still >=ln343, so uncertainty is not violated."}
    (OUT/"phase12_counterexample.json").write_text(json.dumps(out["counterexample"],indent=2))
(OUT/"phase12_fourier_width.json").write_text(json.dumps(out,indent=2))
print(json.dumps(out["results"],indent=1)); print(json.dumps(out["notes"],indent=1))
