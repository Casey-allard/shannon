#!/usr/bin/env python3
"""Phase97 w1: high-precision exact Decimal replay of all new records.

Uses Phase96 w3 300-digit factor/coset tokens (_exact_factor_stats.json,
01_factors_records.json Aexact) and fresh exact q/pmax at context 300 digits.
Replays the order-optimized recipes in 03_exact_records.json for all 3233 new
records n>300.  Cross-checks against pod_v w2 exact_closure_eps10000.json.
"""
from __future__ import annotations
import importlib.util, json, os, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import lib96 as L
OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
W3=RUNS/"phase96"/"pod_e_entropy"/"members"/"c7-e-w3"/"outputs"
spec=importlib.util.spec_from_file_location("ex03",str(HERE/"03_exact_records.py"))
EX=importlib.util.module_from_spec(spec); spec.loader.exec_module(EX)
F2A=[("n21",21),("n12",12)]; RA={"n21":7,"n12":4}

def main():
    t0=time.time()
    N=int(os.environ.get("NMAX","10000"))
    d3=json.loads((OUT/"03_exact_records.json").read_text())
    recs=d3["records"]
    # high precision tokens
    fs=json.loads((W3/"_exact_factor_stats.json").read_text())
    rtok=json.loads((W3/"01_Rphi_tokens.json").read_text())
    fac=json.loads((W3/"01_factors_records.json").read_text())["Aexact"]
    # n6 R2 fresh at prec 300
    f6=L.M.build_factor_D("n6")
    st6=L.L.decimal_stats_D(f6["D"],f6["wt"],n=6,prec=300)
    n6R2=str(st6["R2"])
    getcontext().prec=300
    u1,ln1u,pi=L.L.dec_consts(290)
    assert getcontext().prec==300
    # atoms high precision
    atom_ex={}
    for name in ("n3","n6","n9","n12","n15","n18","n21"):
        n=int(name[1:]); B=L.build_B(name); D=B["D"]; wt=B["wt"].astype(int)
        maxw=int(wt.max()); uw=[u1**w for w in range(maxw+1)]
        histall=np.bincount(wt,minlength=maxw+1)
        Z=sum((Decimal(int(x))*uw[w] for w,x in enumerate(histall) if x),Decimal(0))
        pm=None; jbest=None; countsbest=None
        for j in range(D.shape[1]):
            col=D[:,j]; hist=np.bincount(wt[col!=0],minlength=maxw+1)
            num=sum((Decimal(int(x))*uw[w] for w,x in enumerate(hist) if x),Decimal(0))
            p=num/Z
            if pm is None or p>pm:
                pm=p; jbest=j
                countsbest=(int((col==0).sum()),int((col==1).sum()),int((col==-1).sum()))
        R_phi=rtok[name] if name in rtok else fs[name]["R_phi"]
        R2=fs[name]["R2"] if name in fs else n6R2
        rk=int(L.rank_rows(np.asarray(B["K"],dtype=np.int64)%7)[0])
        atom_ex[n]=dict(R=Decimal(R_phi),R2=Decimal(R2),p=pm,rank=rk,Dsize=int(len(D)),counts=countsbest)
    # coset high precision tokens
    R0={A:Decimal(fac[A]["0"]["R_phi"]) for A,_ in F2A}
    Rt={A:Decimal(fac[A]["1"]["R_phi"]) for A,_ in F2A}
    R20={A:Decimal(fac[A]["0"]["R2"]) for A,_ in F2A}
    R2t={A:Decimal(fac[A]["1"]["R2"]) for A,_ in F2A}
    delta={A:R0[A]-Rt[A] for A,_ in F2A}; dR2={A:R20[A]-R2t[A] for A,_ in F2A}
    # exact q at high precision
    qex={}
    for Aname in ("n21","n12"):
        cd=EX.coset_data(Aname); qq=[]
        for c in (0,1):
            rows,wt=cd[c]; wt_np=wt.astype(int); maxw=int(wt_np.max()); uw=[u1**w for w in range(maxw+1)]
            histall=np.bincount(wt_np,minlength=maxw+1)
            Z=sum((Decimal(int(x))*uw[w] for w,x in enumerate(histall) if x),Decimal(0))
            qk=[]
            for k in range(rows.shape[1]):
                hist=np.bincount(wt_np[rows[:,k]!=0],minlength=maxw+1)
                qk.append(sum((Decimal(int(x))*uw[w] for w,x in enumerate(hist) if x),Decimal(0))/Z)
            qq.append(qk)
        qex[Aname]=qq
    print("tokens/q ready sec",round(time.time()-t0,1),"R0_21",str(R0["n21"])[:50],flush=True)
    Hc={}
    def H_exact(A,p):
        q0,q1=qex[A]; best=Decimal(-1)
        for k in range(len(q0)):
            vk=(Decimal(1)-p)*q0[k]+p*q1[k]
            if vk>best: best=vk
        return best
    def replay_recipe(recipe):
        R=Decimal(0); R2=Decimal(0); rk=0; pmax=Decimal(-1)
        for seed,rle in recipe:
            a=atom_ex[seed]; Rc=a["R"]; R2c=a["R2"]; pc=a["p"]; rkc=a["rank"]
            ops=[]
            for A,k in rle: ops += [A]*int(k)
            for A in ops:
                vmax=H_exact(A,pc)
                Rc+=R0[A]-delta[A]*pc
                R2c+=R20[A]-dR2[A]*pc
                rkc+=RA[A]
                if vmax>pc: pc=vmax
            R+=Rc; R2+=R2c; rk+=rkc
            if pc>pmax: pmax=pc
        return R,R2,rk,pmax
    rows={}
    ns=sorted(recs.keys(),key=int)
    for idx,ns in enumerate(ns):
        rec=recs[ns]
        R,R2,rk,p=replay_recipe(rec["recipe"])
        rows[ns]=dict(n=int(ns),Rphi=str(R),R2=str(R2),pmax=str(p),rank=rk)
        if (idx+1)%400==0: print("replayed",idx+1,"sec",round(time.time()-t0,1),flush=True)
    print("replay done",len(rows),"sec",round(time.time()-t0,1),flush=True)
    # compare to pod_v w2 exact_closure_eps10000 if present
    cmp={}
    pv=RUNS/"phase97"/"pod_v_verify"/"c7-v-w2"/"outputs"/"exact_closure_eps10000.json"
    if pv.exists():
        other=json.loads(pv.read_text())["states_best"]
        getcontext().prec=400
        maxd=Decimal(0); maxn=None; maxpd=Decimal(0); rbad=0
        for ns,r in rows.items():
            o=other.get(ns)
            if o is None: continue
            dd=abs(Decimal(r["Rphi"])-Decimal(o["R"]))
            if dd>maxd: maxd=dd; maxn=ns
            dpd=abs(Decimal(r["pmax"])-Decimal(o["pmax"]))
            if dpd>maxpd: maxpd=dpd
            if r["rank"]!=o["rank"]: rbad+=1
        cmp=dict(compared=len(rows),max_Rphi_diff=str(maxd),max_Rphi_diff_at=maxn,
                 max_pmax_diff=str(maxpd),rank_mismatches=rbad)
        print("pod_v crosscheck max diff",str(maxd)[:30],flush=True)
    out=dict(N=N,prec_context=300,tokens="phase96 w3 300-digit factor/coset tokens; fresh q/pmax at context 300",
             records=rows,crosscheck_pod_v_w2=cmp,elapsed=round(time.time()-t0,2))
    (OUT/"09_highprec_records.json").write_text(json.dumps(out))
    print("saved 09_highprec_records.json size",os.path.getsize(OUT/"09_highprec_records.json"),"elapsed",out["elapsed"],flush=True)
if __name__=="__main__": main()
