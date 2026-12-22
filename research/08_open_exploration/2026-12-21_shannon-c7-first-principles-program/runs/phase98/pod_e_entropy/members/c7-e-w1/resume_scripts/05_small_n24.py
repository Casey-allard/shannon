#!/usr/bin/env python3
"""n3/n6 full spectra; n24new (F2 n21,n3) structured spectrum min; q-vector fixed points."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
MEMBER=HERE.parent
P97=MEMBER.parents[3]/"phase97"/"pod_e_entropy"/"members"/"c7-e-w1"/"scripts"
sys.path.insert(0,str(P97))
import lib96 as L
import lib94_copy as L94
OUT=MEMBER/"resume_outputs"; OUT.mkdir(exist_ok=True)
U=L.U

def atom_spectrum(n):
    K=L.M.FACTOR_KERNELS[n]; r=K.shape[0]
    T=L94.ternary(n); Tm=L94.ternary_mod(n).astype(np.int32)
    S=(Tm@K.T.astype(np.int32))%7
    code=L94.encode_mod7(S); wt=(T!=0).sum(axis=1).astype(np.int16)
    rows=[]
    for c in range(7**r):
        idx=np.flatnonzero(code==c)
        if len(idx)==0: rows.append(dict(code=c,size=0,Rphi=None)); continue
        st=L94.stats_D(T[idx],wt[idx],n=n)
        rows.append(dict(code=c,size=int(len(idx)),Rphi=float(st['R_phi'])))
    return rows

def conv_from_atom(Aname):
    """tab conv for outer C=Aname (n21/n12) with class0 and a ternary coordinate
    distribution mu on {0,+-1}. returns (convvec length7 for c0, min)."""
    tab=L.scalar_coset_table(Aname)
    return tab

if __name__=="__main__":
    t0=time.time(); res={}
    # n3,n6 spectra
    for n in (3,6):
        rows=atom_spectrum(n); R=[r['Rphi'] for r in rows]
        R0=R[0]; below=[(r['code'],r['Rphi']) for r in rows if r['Rphi'] is not None and r['Rphi']<R0-1e-15]
        res[f"n{n}_spectrum"]=rows
        res[f"n{n}_summary"]=dict(R0=R0,min=min(x for x in R if x is not None),argmin=int(np.nanargmin([x if x is not None else np.nan for x in R])),
            below=below,all=[None if x is None else float(x) for x in R])
        print("n",n,"spectrum",[None if x is None else round(x,8) for x in R], flush=True)
    # n24new full spectrum from formula
    R21=L.spectrum(21)["Rphi"].astype(np.float64)
    tab21=np.array([float(R21[int(L.L.encode_mod7(((cc*L.TSTAR['n21'])%7)[None,:])[0])]) for cc in range(7)])
    # n3 coset rows direct: coordinate functional a=e0 (best coord of n3 j=0)
    T=L94.ternary(3); Tm=L94.ternary_mod(3).astype(np.int32)
    K3=L.M.FACTOR_KERNELS[3]
    S=(Tm@K3.T.astype(np.int32))%7; cc3=L94.encode_mod7(S); wt3=(T!=0).sum(axis=1).astype(np.int16)
    n3spec=res["n3_summary"]; R3=np.array([np.nan if r is None else r for r in n3spec["all"]])
    # for each t3 in 0..6, distribution of a.y=y_0 over coset t3
    minv=np.inf; argmin=None; R0n24=None
    for t3 in range(7):
        idx=np.flatnonzero(cc3==t3)
        if len(idx)==0: continue
        w=U**wt3[idx].astype(np.float64); w=w/w.sum()
        vals=T[idx,0].astype(np.int64)
        mu=np.array([w[vals==v].sum() for v in (0,1,-1)])  # ternary values 0,1,-1
        # conv over c0: sum_{a in 0,1,6} mu_a * tab[(c0-a)%7]
        conv=np.array([mu[0]*tab21[c0]+mu[1]*tab21[(c0-1)%7]+mu[2]*tab21[(c0+1)%7] for c0 in range(7)])
        tot=R3[t3]+conv
        k=int(np.argmin(tot))
        if tot[k]<minv:
            minv=float(tot[k]); argmin=dict(t3=int(t3),c0=int(k),R3=float(R3[t3]),conv=float(conv[k]),mu=mu.tolist())
        if t3==0:
            R0n24=float(R3[0]+conv[0])
            res["n24_mu0"]=mu.tolist(); res["n24_conv0"]=conv.tolist()
    res["n24_R0"]=R0n24; res["n24_min"]=minv; res["n24_argmin"]=argmin
    res["n24_delta"]=R0n24-minv
    print("n24 R0",R0n24,"min",minv,"argmin",argmin,"delta",R0n24-minv,flush=True)
    # rates and fixed points
    delta21=float(tab21[0]-tab21[1]); R0_21=float(tab21[0])
    # p* from exact bisection using q vectors from qstats
    with open(P97.parent/"outputs"/"01_asymptotics.json") as fh: Q=json.load(fh)["qstats"]
    def pstar(q0,q1):
        lo,hi=0.0,1.0
        for _ in range(200):
            mid=0.5*(lo+hi)
            if float(((1-mid)*q0+mid*q1).max())<=mid: hi=mid
            else: lo=mid
        return hi
    q0=np.array(Q['n21']['0']['q05']); q1=np.array(Q['n21']['1']['q05'])
    ps=pstar(q0,q1)
    gamma21=(R0_21-delta21*ps)/21
    res["pstar"]=ps; res["gamma21"]=gamma21; res["R0_21"]=R0_21; res["delta21"]=delta21
    # n42 rate using delta42=delta21, pstar_A=pstar (verified below for x coords max .522739<ps)
    R0_42=1.8934998254350366
    res["gamma42"]= (R0_42-delta21*ps)/42
    res["gamma42_minus_gamma21"]=res["gamma42"]-gamma21
    # additive products tie check
    res["gamma_add_2x21"]=((2*R0_21)-(2*delta21)*ps)/42
    # n24new as outer: delta from above; need pstar_A
    # compute q0,q1 of n24new coordinates: y(n3) coords and x(n21) coords
    # x coords marginal at zero coset: mu=(m0,m1,m6) -> m0*q0_21 + m1*q6_21 + m6*q1_21 = (m1+m6)q1 + m0 q0 (q1=q6)
    m0,m1,m6=res["n24_mu0"]
    q0x=m0*q0+(m1+m6)*q1
    # at argmin coset t3=argmin t3: for argmin (t3*,c0), q1vector for y and x needs distribution at coset t3* and C-coset c0 t*; approximate using same structure
    # for y-block: q vector = conditional nonzero probs in n3 coset t3*; for x: sum over c' of mu_{t3*} * q_{21, coset (c0-c')t*}
    idx=np.flatnonzero(cc3==argmin['t3'])
    w=U**wt3[idx].astype(np.float64); w=w/w.sum(); vals=T[idx,0]
    mu_t=np.array([w[vals==v].sum() for v in (0,1,-1)])
    # y-block: only coordinate 0 is nonzero in n3's fiber? n3 rank1 kernel relation. compute q for y coords directly from rows T[idx]
    qy0=[]
    for t in [0,argmin['t3']]:
        idx_t=np.flatnonzero(cc3==t); w_t=U**wt3[idx_t].astype(np.float64); w_t=w_t/w_t.sum()
        qy0.append(np.array([float(w_t[(T[idx_t][:,j]!=0)].sum()) for j in range(3)]))
    qy0=np.array(qy0)
    # x-block: need q21 for cosets (c0-c')t*: c0 argmin c0, c' in 0,1,6
    c0=argmin['c0']
    qs=[]
    for c in range(7):
        code=int(L.L.encode_mod7(((c*L.TSTAR['n21'])%7)[None,:])[0])
        qv=np.array(Q['n21'][str(c)]['q05'])
        qs.append(qv)
    qs=np.array(qs)
    qx_t=np.zeros(21)
    for val,cc in ((0,0),(1,1),(6,6)):
        qx_t+=mu_t[0 if val==0 else (1 if val==1 else 2)]*qs[(c0-cc)%7]
    qA0=np.concatenate([qy0[0],q0x])
    qA1=np.concatenate([qy0[1],qx_t])
    ps24=pstar(qA0,qA1)
    res["qy0"]=qy0.tolist(); res["qx_argmax0"]=float(q0x.max()); res["qx_argmax_t"]=float(qx_t.max())
    res["pstar_n24"]=ps24
    res["gamma24"]=(R0n24-res["n24_delta"]*ps24)/24
    res["gamma24_minus_gamma21"]=res["gamma24"]-gamma21
    res["elapsed"]=round(time.time()-t0,2)
    print("p*",ps,"gamma21",gamma21)
    print("gamma42",res["gamma42"],"diff",res["gamma42_minus_gamma21"])
    print("gamma24",res["gamma24"],"pstar24",ps24,"diff",res["gamma24_minus_gamma21"])
    (OUT/"05_small_n24.json").write_text(json.dumps(res,indent=1))
    print("elapsed",res["elapsed"])
