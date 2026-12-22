#!/usr/bin/env python3
"""Independent PTC audit Phase99 (c7-e-w5): n21 coordinate marginals over all
7^7 cosets, by direct syndrome-domain convolution (no FFT), validated against
MITM coset enumeration.

Computes for K21 (7x21, pinned lib94_copy.K21):
  Z(t) = sum_{x in {-1,0,1}^21: Kx=t} u^{wt(x)}
  J_t(a,b) = (1/Z(t)) sum_{x: Kx=t, x10=a, x13=b} u^{wt(x)}, a,b in {-1,0,1}.
This is the exact law of coordinates (10,13) in each n21 coset t, needed for
the n42 tilted marginals and n63 structured coset minimum.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent
OUT = MEMBER / "outputs"; OUT.mkdir(exist_ok=True)
CR = MEMBER.parents[4]  # runs dir? scripts->member->members->pod_e_entropy->phase99->runs
# robust locate runs/phase95
RUNS = HERE.parents[5] if not (HERE.parents[5]/"phase95").exists() else HERE.parents[5]
for cand in [HERE.parents[4], HERE.parents[5], HERE.parents[6]]:
    if (cand/"phase95").exists(): RUNS = cand; break
sys.path.insert(0, str(HERE))
import lib94_copy as L

P=7; R=7; SIZE=7**7
U = 1.0/(2.0*np.cos(np.pi/7.0))

def roll_syn(arr, k):
    """out[t] = arr[t-k] on little-endian base-7 syndrome index."""
    out = arr
    for i, ki in enumerate(k):
        ki = int(ki) % 7
        if ki:
            out = np.roll(out, shift=ki, axis=R-1-i)
    return out

def main():
    t0=time.time()
    K = L.K21_NP.astype(np.int64) % 7
    assert K.shape==(7,21)
    # convolution over coords except j10,j13
    Pex = np.zeros((7,)*7, dtype=np.float64); Pex[(0,)*7]=1.0
    for j in range(21):
        if j in (10,13): continue
        k = K[:,j]
        rp = roll_syn(Pex, k); rm = roll_syn(Pex, (-k)%7)
        Pex = Pex + U*(rp+rm)
    print("Pex built", round(time.time()-t0,2), "sum", Pex.sum(), flush=True)
    N = {}
    for a in (-1,0,1):
        for b in (-1,0,1):
            sh = (a*K[:,10]+b*K[:,13]) % 7
            w = (U if a!=0 else 1.0)*(U if b!=0 else 1.0)
            N[(a,b)] = w*roll_syn(Pex, sh)
    Z = sum(N.values())
    print("Z min/max/mean", Z.min(), Z.max(), Z.mean(), "range", Z.max()-Z.min(), flush=True)
    # save arrays flattened little-endian codes -> np.ravel of shape(7,)*7 indexes
    # last axis fastest; digit i is axis R-1-i -> ravel code = sum digit_i*7^i. check via decode
    # decode helper
    def code_of(t):
        c=0
        for i,x in enumerate(t): c += int(x%7)*(7**i)
        return c
    zeros=np.zeros(7,dtype=int); tstar=np.array([0,0,3,0,0,6,0],dtype=int)
    # validation direct MITM on several cosets
    eng=L.N21CosetEngine()
    val={}
    targets=[('zero',zeros),('tstar',tstar),('m2t',(-2*tstar)%7),('p2t',(2*tstar)%7),('p3t',(3*tstar)%7)]
    for name,tv in targets:
        rows,wt = eng.coset(tv)
        w = U**wt.astype(float); z = w.sum()
        c = code_of(tv)
        Zr = float(Z.ravel()[c]); Zc = float(Z.ravel()[code_of((-tv)%7)])
        q = {}
        for a in (-1,0,1):
            for b in (-1,0,1):
                m = (rows[:,10]==a)&(rows[:,13]==b)
                q[(a,b)] = float(w[m].sum()/z)
        Jfft = {ab: float(N[ab].ravel()[c]/Z.ravel()[c]) for ab in N}
        errJ = max(abs(q[ab]-Jfft[ab]) for ab in q)
        val[name] = {"size":int(len(rows)),"z_direct":float(z),"Z_conv_at_code":Zr,
                    "Z_conv_at_negcode":Zc,"max_abs_J_err":errJ,
                    "q_direct":{f"{a},{b}":q[(a,b)] for a,b in q},
                    "q_conv":{f"{a},{b}":Jfft[(a,b)] for a,b in q}}
        print(name,"size",len(rows),"zerr",abs(z-Zr),abs(z-Zc),"Jerr",errJ,flush=True)
    # save marginals normalized J=a,b as float64 arrays + Z
    flat = {f"J_{a}_{b}": (N[(a,b)]/Z).ravel().astype(np.float64) for a,b in N}
    flat["Z"] = Z.ravel().astype(np.float64)
    np.savez_compressed(OUT/"n21_joint_marginals_10_13.npz", **flat)
    # q10, q13 marginals
    J10 = {a: sum(float((N[(a,b)]/Z).ravel().sum()) for b in (-1,0,1)) for a in (-1,0,1)}
    # summaries at t=0,+t*
    summ={}
    for name,tv in [('zero',zeros),('tstar',tstar)]:
        c=code_of(tv)
        summ[name]={}
        for a in (-1,0,1):
            summ[name][f"p10={a}"]=float(sum(N[(a,b)].ravel()[c] for b in (-1,0,1))/Z.ravel()[c])
            summ[name][f"p13={a}"]=float(sum(N[(a,b)].ravel()[c] for b in (-1,0,1))/Z.ravel()[c])
    res={"member":"c7-e-w5","phase":99,"u":U,
         "Z_constant_check":{"min":float(Z.min()),"max":float(Z.max()),"range":float(Z.max()-Z.min())},
         "validation":val,"marginals_at":{"zero":summ.get("zero",{}),"tstar":summ.get("tstar",{})},
         "elapsed_sec":round(time.time()-t0,2)}
    (OUT/"ptc_p99_n21_marginals.json").write_text(json.dumps(res,indent=1))
    print("done",res["elapsed_sec"],"saved",OUT/"n21_joint_marginals_10_13.npz",flush=True)

if __name__=="__main__": main()
