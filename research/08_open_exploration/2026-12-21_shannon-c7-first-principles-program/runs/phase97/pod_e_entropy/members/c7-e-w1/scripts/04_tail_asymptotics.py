#!/usr/bin/env python3
"""Phase97 w1: exact tail asymptotics from the extended closure.

* exact fixed point p* of H_n21 and H_n12 from exact q (210-digit context)
* exact rho*=(R0-delta p*)/nA and atom rates
* verifies compressed recipes reproduce exact R_phi/R2/rank for milestones and
  a deterministic random sample of new records
* per-residue-mod-21 asymptotic offsets C_r = lim (R(n)-n rho*), recipes
"""
from __future__ import annotations
import importlib.util, json, os, random, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
OUT=HERE.parent/"outputs"
spec=importlib.util.spec_from_file_location("ex97",str(HERE/"03_exact_records.py"))
EX=importlib.util.module_from_spec(spec); spec.loader.exec_module(EX)
L=EX.L
F2A=[("n21",21),("n12",12)]
RA={"n21":7,"n12":4}

def main():
    t0=time.time()
    getcontext().prec=180
    u1,ln1u,pi=L.L.dec_consts(200)
    d3=json.loads((OUT/"03_exact_records.json").read_text())
    atoms={int(k):v for k,v in d3["atoms"].items()}
    tok=d3["scalar_tokens"]
    R0={A:Decimal(tok[A]["R0"]) for A,_ in F2A}; Rt={A:Decimal(tok[A]["Rt"]) for A,_ in F2A}
    delta={A:Decimal(tok[A]["delta"]) for A,_ in F2A}
    R20={A:Decimal(tok[A]["R20"]) for A,_ in F2A}; R2t={A:Decimal(tok[A]["R2t"]) for A,_ in F2A}
    dR2={A:Decimal(tok[A]["dR2"]) for A,_ in F2A}
    # exact q
    qex={}
    for Aname in ("n21","n12"):
        cd=EX.coset_data(Aname)
        qq=[]
        for c in (0,1):
            rows,wt=cd[c]; wt_np=wt.astype(int); maxw=int(wt_np.max())
            uw=[u1**w for w in range(maxw+1)]
            histall=np.bincount(wt_np,minlength=maxw+1)
            Z=sum((Decimal(int(x))*uw[w] for w,x in enumerate(histall) if x),Decimal(0))
            qk=[]
            for k in range(rows.shape[1]):
                hist=np.bincount(wt_np[rows[:,k]!=0],minlength=maxw+1)
                qk.append(sum((Decimal(int(x))*uw[w] for w,x in enumerate(hist) if x),Decimal(0))/Z)
            qq.append(qk)
        qex[Aname]=qq
    # fixed points exact via root formula max_k q0/(1+q0-q1)
    fixed={}
    for Aname,nA in F2A:
        q0,q1=qex[Aname]; best=None; kbest=0; roots=[]
        for k in range(len(q0)):
            r=q0[k]/(Decimal(1)+q0[k]-q1[k])
            roots.append(r)
            if best is None or r>best: best=r; kbest=k
        # verify G(p*)=p* and that p* is fixed point: max over k of line at pstar
        vals=[(Decimal(1)-best)*q0[k]+best*q1[k] for k in range(len(q0))]
        vmax=max(vals); kmax=int(vals.index(vmax))
        fixed[Aname]=dict(pstar=str(best),root_k=kbest,argmax_at_pstar=kmax,
                          G_at_pstar=str(vmax),diff=str(vmax-best),
                          rho=str((R0[Aname]-delta[Aname]*best)/nA))
    print("p*_21==p*_12 exact?",fixed["n21"]["pstar"]==fixed["n12"]["pstar"])
    print("pstar21",fixed["n21"]["pstar"][:80])
    print("pstar12",fixed["n12"]["pstar"][:80])
    pstar=Decimal(fixed["n21"]["pstar"]); rho=Decimal(fixed["n21"]["rho"]); rho12=Decimal(fixed["n12"]["rho"])
    print("rho21",str(rho)[:60],"rho12",str(rho12)[:60])
    # replay compressed recipe
    def replay(recipe):
        R=Decimal(0); R2=Decimal(0); rk=0; pmax=Decimal(0)
        for seed,rle in recipe:
            a=atoms[seed]
            Rc=Decimal(a["R"]); R2c=Decimal(a["R2"]); pc=Decimal(a["pmax"]); rkc=int(a["rank"])
            for A,k in rle:
                q0,q1=qex[A]
                for _ in range(k):
                    vmax=Decimal(-1)
                    for kk in range(len(q0)):
                        vk=(Decimal(1)-pc)*q0[kk]+pc*q1[kk]
                        if vk>vmax: vmax=vk
                    Rc+=R0[A]-delta[A]*pc
                    R2c+=R20[A]-dR2[A]*pc
                    rkc+=RA[A]
                    if vmax>pc: pc=vmax
            R+=Rc; R2+=R2c; rk+=rkc
            if pc>pmax: pmax=pc
        return R,R2,rk,pmax
    # verification sample
    recs=d3["records"]
    keys=list(recs.keys())
    rnd=random.Random(97001)
    sample=set(rnd.sample(keys,25))|set(["303","306","309","312","315","318","321","324","327","330","333","336","360","399","450","510","600","900","1200","1500","2100","3000","4500","6000","7500","9000","9996","9999"])
    ver=[]; maxdR=Decimal(0); maxdR2=Decimal(0); maxdp=Decimal(0); bad=[]
    for ns in sorted(sample,key=int):
        r=recs[ns]; R,R2,rk,p=replay(r["recipe"])
        dRv=abs(R-Decimal(r["Rphi"])); dR2v=abs(R2-Decimal(r["R2"])); dp=abs(p-Decimal(r["pmax"]))
        maxdR=max(maxdR,dRv); maxdR2=max(maxdR2,dR2v); maxdp=max(maxdp,dp)
        ok=(rk==r["rank"] and dRv<Decimal("1e-150"))
        if not ok: bad.append((ns,str(dRv)[:20],rk,r["rank"]))
        ver.append(dict(n=int(ns),dR=str(dRv),dR2=str(dR2v),dp=str(dp),rank_ok=bool(rk==r["rank"])))
    print("recipe replay:",len(ver),"bad",bad[:5],"maxdR",str(maxdR)[:25],"maxdR2",str(maxdR2)[:25],"maxdp",str(maxdp)[:25],flush=True)
    # tail offsets per residue class
    tail={}
    for r in range(0,21,3):
        vals=[]
        for n in range(3,10000,3):
            if n%21==r and str(n) in recs and n>9000:
                R=Decimal(recs[str(n)]["Rphi"])
                vals.append((n,R-Decimal(n)*rho))
        if vals:
            nlast,off=vals[-1]
            spread=max(v[1] for v in vals)-min(v[1] for v in vals)
            tail[str(r)]=dict(n=nlast,offset=str(off),offset_float=float(off),
                              spread_tail=str(spread),recipe=recs[str(nlast)]["recipe"])
    # single seed offsets and residue table: compute E(seed)=R_s-s*rho+delta*sum(p*-p_i) for n21-only chains
    seed_off={}
    for s in (3,6,9,12,15,18,21):
        a=atoms[s]; p=Decimal(a["pmax"]); E=Decimal(a["R"])-Decimal(s)*rho
        for i in range(2000):
            diff=pstar-p
            if abs(diff)<Decimal("1e-180"): break
            E+=delta["n21"]*diff
            # iterate H_n21 exact
            q0,q1=qex["n21"]
            vmax=max((Decimal(1)-p)*q0[k]+p*q1[k] for k in range(len(q0)))
            if vmax>p: p=vmax
        seed_off[str(s)]=dict(offset=str(E),offset_float=float(E),residue=s%21,tail_iterations=i+1)
    print("seed offsets",{k:v["offset_float"] for k,v in seed_off.items()})
    print("tail offsets",{r:(tail[r]["n"],tail[r]["offset_float"],tail[r]["recipe"]) for r in tail})
    # atom rates
    atom_rates={str(k):str(Decimal(v["R"])/k) for k,v in atoms.items()}
    out=dict(prec_context=int(getcontext().prec),fixed=fixed,
             pstar21_equals_pstar12=bool(fixed["n21"]["pstar"]==fixed["n12"]["pstar"]),pstar_diff=str(abs(Decimal(fixed["n21"]["pstar"])-Decimal(fixed["n12"]["pstar"]))),
             rho21=str(rho),rho21_float=float(rho),rho12=str(rho12),rho12_float=float(rho12),
             atom_rates=atom_rates,
             recipe_verification=dict(count=len(ver),max_dR=str(maxdR),max_dR2=str(maxdR2),max_dp=str(maxdp),bad=bad,rows=ver),
             tail_offsets=tail,seed_n21_offsets=seed_off,
             elapsed=round(time.time()-t0,2))
    (OUT/"04_tail_asymptotics.json").write_text(json.dumps(out))
    print("saved 04_tail_asymptotics.json elapsed",out["elapsed"],flush=True)
if __name__=="__main__": main()
