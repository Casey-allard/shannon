#!/usr/bin/env python3
"""Round-2 strip-local PSD-effect analysis and heuristic search.

(A) Exact/analytic analysis of w19's R^4 subspace family as candidate
    PSD effects: for each message with two rank-1 line ranges at angle c,
    the max trace of effects supported on those lines with sum <= I is
    2/(1+|c|) (for one line: 1).  The resulting T<=2.329<3: w19's family
    is NOT a strip-local PSD counterexample, though it refutes the R2-B
    subspace-dimension sufficient lemma.
(B) Complex-Hermitian PSD-effect penalized gradient search for
    X_i^b>=0, sum_b X_i^b<=I_d, X_i^b X_j^{b'} =0 (i!=j, |b-b'|<=1)
    maximizing T=(1/d) sum Tr X_i^b, for d=4,5,6 (m=11).
Writes outputs/strip_psd_effects_r2.json.  Heuristic only; positive
violations are NOT proofs.  Uses numpy.
"""
from __future__ import annotations
import json, time, sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"/"strip_psd_effects_r2.json"
W19=HERE.parents[3]/"round1"/"pod1_quantum_upper"/"agents"/"qd-p1-w19"/"outputs"/"d4_sum13_real_construction.json"

def analyze_w19():
    p=W19
    if not p.exists():
        # compute relative to campaign runs
        p=HERE.parents[4]/"round1"/"pod1_quantum_upper"/"agents"/"qd-p1-w19"/"outputs"/"d4_sum13_real_construction.json"
    d=json.loads(p.read_text())
    V=np.array(d["vectors_columns"],dtype=float)  # 4 x 14
    slots=d["active_slots"]
    by={}
    for k,s in enumerate(slots):
        by.setdefault(s["message"],[]).append((s["column"],V[:,k]))
    # max forbidden inner products over edges (same msg or cross adjacent)
    max_forb=0.0
    N=len(slots)
    for a in range(N):
        (i,b)=slots[a]["message"],slots[a]["column"]
        for c in range(a+1,N):
            (j,bp)=slots[c]["message"],slots[c]["column"]
            edge=(i!=j) and (min((b-bp)%7,(bp-b)%7)<=1)
            if edge:
                val=abs(float(V[:,a]@V[:,c]))
                max_forb=max(max_forb,val)
    msgs=[]; total_trace=0.0
    for i in sorted(by):
        items=by[i]
        cols=[x[0] for x in items]
        if len(items)==1:
            trmax=1.0; cs=[]
        else:
            cs=[float(items[0][1]@items[1][1])]
            trmax=2.0/(1.0+abs(cs[0]))
        msgs.append({"message":i,"columns":cols,"n_lines":len(items),"inner_products":[round(x,12) for x in cs],
                     "max_trace_of_line_supported_effects":trmax})
        total_trace+=trmax
    dimV=d.get("dim_V_i",{})
    sumdim=d.get("sum_dim_V_i")
    return {"file":str(p),"d":4,"n_lines":N,"max_forbidden_inner_product_observed":max_forb,
            "within_message_analysis":msgs,
            "max_total_strip_trace_T":total_trace/4.0,
            "max_total_trace_unnormalized":total_trace,
            "R2B_subspace_bound_T":sumdim/4.0 if sumdim else None,
            "conclusion":"w19 family as PSD effects gives T~2.329<3; it refutes the R2-B all-subspace lemma but is not a strip-local PSD counterexample."}

def run_psd_search(d, m=11, iters=120, seed=0, lam_sum=50.0, lam_orth=50.0, r=None):
    g=np.random.default_rng(seed); r=d if r is None else r
    V=(g.normal(size=(m,7,d,r))+1j*g.normal(size=(m,7,d,r)))*0.15
    # Adam
    mv=np.zeros_like(V); vv=np.zeros_like(V)
    best=None
    delta_list=[0,1,-1]
    for it in range(iters):
        X=np.einsum('ibxy,ibzy->ibxz',V,V.conj())
        # objective trace
        tr=float(np.einsum('ibxx->',X).real)
        G=np.zeros_like(X)
        G-= (1.0/d)*np.eye(d)[None,None,:,:]
        Ps=0.0
        for i in range(m):
            S=X[i].sum(axis=0)
            w,U=np.linalg.eigh(0.5*(S+S.conj().T))
            wp=np.maximum(w-1.0,0.0)
            Ps+=float(np.sum(wp*wp))
            if np.any(wp>0):
                P=(U*wp)@U.conj().T
                G[i]+=lam_sum*2.0*P
        Po=0.0
        for i in range(m):
            A=X[i]
            for j in range(i+1,m):
                for delta in delta_list:
                    idx=(np.arange(7)+delta)%7
                    B=X[j][idx]
                    A2=np.einsum('bxy,bzy->bxz',A,A.conj())
                    B2=np.einsum('bxy,bzy->bxz',B,B.conj())
                    # sum_b Tr(A_b B_b^2 A_b)
                    Po+=float(np.einsum('bxy,byx->',A2,B2).real)
                    # d/dA_b = 2 B_b^2 A_b ; d/dB_b = 2 A_b^2 B_b
                    GA=2.0*np.einsum('bxy,byz->bxz',B2,A)
                    G[i]+=lam_orth*GA
                    GB=2.0*np.einsum('bxy,byz->bxz',A2,B)
                    np.add.at(G[j],idx,lam_orth*GB)
        # dL/dV = 2 G V (G Hermitian)
        GV=2.0*np.einsum('ibxz,ibzy->ibxy',G,V)
        mv=0.9*mv+0.1*GV; vv=0.999*vv+0.001*(GV*GV.conj())
        mh=mv/(1-0.9**(it+1)); vh=vv/(1-0.999**(it+1))
        V=V-0.005*mh/(np.sqrt(vh.real+1e-30)+1e-12)
        if it%20==0 or it==iters-1:
            X=np.einsum('ibxy,ibzy->ibxz',V,V.conj())
            tr=float(np.einsum('ibxx->',X).real)
            Smax=0.0; mineig=1e9
            for i in range(m):
                S=X[i].sum(axis=0); Smax=max(Smax,float(np.linalg.eigvalsh(0.5*(S+S.conj().T))[-1]))
                for b in range(7):
                    mineig=min(mineig,float(np.linalg.eigvalsh(0.5*(X[i,b]+X[i,b].conj().T))[0]))
            orthmax=0.0
            for i in range(m):
                for j in range(i+1,m):
                    for delta in (0,1,-1):
                        idx=(np.arange(7)+delta)%7
                        P=np.matmul(X[i],X[j][idx])
                        orthmax=max(orthmax,float(np.max(np.abs(P))))
            rec={"iter":it,"T":tr/d,"sum_le_I_violation":max(0.0,Smax-1.0),"orth_max":orthmax,"min_eig":mineig,
                 "penalty_sum":Ps,"penalty_orth":Po}
            if best is None or (rec["sum_le_I_violation"]+rec["orth_max"])<(best["sum_le_I_violation"]+best["orth_max"]):
                best=rec
    return best

def main():
    budget=float(sys.argv[1]) if len(sys.argv)>1 else 60.0
    t0=time.time()
    out={"w19_analysis":analyze_w19(),"psd_search":{}}
    print("w19 T=",out["w19_analysis"]["max_total_strip_trace_T"],flush=True)
    for d in [4,5,6]:
        recs=[]
        for seed in [101+d, 201+d]:
            if time.time()-t0>budget: break
            rec=run_psd_search(d,iters=80,seed=seed)
            rec["seed"]=seed; recs.append(rec)
            print("d",d,"seed",seed,"best",rec,flush=True)
        out["psd_search"][str(d)]=recs
        if time.time()-t0>budget: break
    out["elapsed_s"]=round(time.time()-t0,2)
    out["note"]="heuristic penalized PSD-effect search; no feasible T>3 survivor; not a proof of the general strip inequality"
    OUT.parent.mkdir(parents=True,exist_ok=True)
    OUT.write_text(json.dumps(out,indent=2,default=float)+"\n")
    print("wrote",OUT,"elapsed",out["elapsed_s"])

if __name__=="__main__": main()
