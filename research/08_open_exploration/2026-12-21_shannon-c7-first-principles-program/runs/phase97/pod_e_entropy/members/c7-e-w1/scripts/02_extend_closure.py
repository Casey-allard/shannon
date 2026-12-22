#!/usr/bin/env python3
"""Phase97 w1: extend additive+recursive-F2 Pareto closure far beyond N=300.

Optimized: additive Pareto frontier of Fa (+) Fb equals the nondominated part of
{(sa + Fb[0])} union {(Fa[0] + sb)}, proved by the max/ascending structure.
All frontier state definitions replicate Phase96 05_nested_closure.py.
"""
from __future__ import annotations
import json, os, sys, time
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import lib96 as L
OUT=HERE.parent/"outputs"
P96_OUT=HERE.parents[4]/"phase96"/"pod_e_entropy"/"members"/"c7-e-w1"/"outputs"
F2A=[("n21",21),("n12",12)]
TOL=1e-13
ROUND=14

class St:
    __slots__=("R","p","comp")
    def __init__(self,R,p,comp): self.R=R; self.p=p; self.comp=comp
    def __repr__(self): return f"St({self.R:.15f},{self.p:.15f},{self.comp[0]})"

def norm_candidates(cand):
    """cand: dict key rounded(p) -> St. Pareto prune like Phase96."""
    states=sorted(cand.values(), key=lambda s:(s.R,-s.p))
    pruned=[]; best_pm=-1.0
    for s in states:
        if s.p > best_pm + TOL:
            pruned.append(s); best_pm=s.p
    return {round(s.p,ROUND): s for s in pruned}, pruned

def add_merge(Fa,Fb):
    """Return dict key->St for additive Pareto frontier."""
    if not Fa or not Fb: return {}
    a0=Fa[0] if isinstance(Fa,list) else min(Fa.values(),key=lambda s:s.R)
    b0=Fb[0] if isinstance(Fb,list) else min(Fb.values(),key=lambda s:s.R)
    La=Fa if isinstance(Fa,list) else list(Fa.values())
    Lb=Fb if isinstance(Fb,list) else list(Fb.values())
    cand={}
    for s in La:
        p=max(s.p,b0.p); R=s.R+b0.R; k=round(p,ROUND)
        if k not in cand or R<cand[k].R-1e-15:
            cand[k]=St(R,p,("add",s,b0))
    for s in Lb:
        p=max(a0.p,s.p); R=a0.R+s.R; k=round(p,ROUND)
        if k not in cand or R<cand[k].R-1e-15:
            cand[k]=St(R,p,("add",a0,s))
    return cand

def H_map(A,p,q,tabs):
    v=(1.0-p)*q[A][0]+p*q[A][1]
    k=int(v.argmax())
    pn=max(p,float(v[k]))
    return pn,k

def closure(atoms,q,tabs,N, verbose=True, add_only=False):
    dp={}
    for n,a in atoms.items():
        dp[n]={round(a["pmax"],ROUND): St(a["R"],a["pmax"],("atom",n))}
    R0={A:tabs[A][0] for A,_ in F2A}
    delta={A:tabs[A][0]-tabs[A][1] for A,_ in F2A}
    maxF=0; sumF=0; count=0; t0=time.time()
    for n in range(3,N+1,3):
        cand={}
        if n in dp:
            cand=dict(dp[n])
        # additive combinations a<=b (result symmetric; fast merge)
        for a in range(3,n//2+1,3):
            b=n-a
            if b<3 or a not in dp or b not in dp: continue
            cm=add_merge(dp[a],dp[b])
            for k,s in cm.items():
                if k not in cand or s.R<cand[k].R-1e-15:
                    cand[k]=s
        if not add_only:
            for A,nA in F2A:
                m=n-nA
                if m<3 or m not in dp: continue
                for sm in dp[m].values():
                    pnew,argk=H_map(A,sm.p,q,tabs)
                    R=sm.R+R0[A]-delta[A]*sm.p
                    k=round(pnew,ROUND)
                    if k not in cand or R<cand[k].R-1e-15:
                        cand[k]=St(R,pnew,("f2",A,m,sm,argk))
        dpn,pruned=norm_candidates(cand)
        dp[n]=dpn
        maxF=max(maxF,len(dpn)); sumF+=len(dpn); count+=1
        if verbose and n%600==0:
            print(f"  n={n} sec={time.time()-t0:.1f} frontier={len(dpn)} maxF={maxF}",flush=True)
    return dp,dict(max_frontier=maxF,mean_frontier=sumF/max(count,1),elapsed=round(time.time()-t0,2))

def scalar_add_dp(N, blocks):
    """Min additive cost R_add[n] from a list of (length,R) blocks (unbounded)."""
    INF=float("inf")
    R=[INF]*(N+1); R[0]=0.0
    for n in range(1,N+1):
        best=INF
        for bl,rb in blocks:
            if bl<=n and R[n-bl]+rb<best: best=R[n-bl]+rb
        R[n]=best
    return R

def tree_recipe(st, maxdepth=100000):
    """Flatten a state into chains: each chain = seed atom + F2 steps."""
    chains=[]
    def visit(s, ops):
        c=s.comp
        if c[0]=="atom":
            chains.append(dict(seed=c[1], ops=ops))
        elif c[0]=="f2":
            # c=("f2",A,m,sm,argk): m = sm's length
            A=c[1]; sm=c[3]
            visit(sm, [(A,c[4],s.p)]+ops)
        elif c[0]=="add":
            visit(c[1], []); visit(c[2], [])
    visit(st, [])
    return chains

def chain_desc(s, max_ops=2000):
    """Return flat list of operations from seed up to s (single chain)."""
    ops=[]
    cur=s
    while cur.comp[0]=="f2":
        A=cur.comp[1]; sm=cur.comp[3]; argk=cur.comp[4]
        ops.append((A,argk,cur.R,cur.p,sm.p))
        cur=sm
    ops.reverse()
    return cur.comp, ops

def max_chain_depth(st, memo=None):
    if memo is None: memo={}
    key=id(st)
    if key in memo: return memo[key]
    c=st.comp
    if c[0]=="atom": d=0
    elif c[0]=="f2": d=1+max_chain_depth(c[3],memo)
    else: d=max(max_chain_depth(c[1],memo),max_chain_depth(c[2],memo))
    memo[key]=d; return d

def main():
    t0=time.time()
    N=int(os.environ.get("NMAX","10000"))
    asym=json.loads((OUT/"01_asymptotics.json").read_text())
    atoms={int(k):v for k,v in asym["atoms"].items()}
    tabs={A:asym["scalar_tables"][A] for A,_ in F2A}
    q={A:[asym["qstats"][A]["0"]["q05"],asym["qstats"][A]["1"]["q05"]] for A,_ in F2A}
    for A,_ in F2A:
        q[A][0]=__import__("numpy").array(q[A][0]); q[A][1]=__import__("numpy").array(q[A][1])
    print("building closure to N=",N,flush=True)
    # run up to 300 first for replication check
    dp,_=closure(atoms,q,tabs,300,verbose=False)
    ref=json.loads((P96_OUT/"05_nested_closure.json").read_text())
    refmap={r["n"]:r for r in ref["closure"]}
    diffs=[]; pmdiffs=[]; fmismatch=[]
    for n in range(3,301,3):
        best=min(dp[n].values(),key=lambda s:s.R)
        rr=refmap[n]
        diffs.append(abs(best.R-rr["R_new"])); pmdiffs.append(abs(best.p-rr["pmax"]))
        if len(dp[n])!=rr["frontier_size"]: fmismatch.append((n,len(dp[n]),rr["frontier_size"]))
    print("N300 check max_dR",max(diffs),"max_dpmax",max(pmdiffs),"frontier mismatch",len(fmismatch),fmismatch[:5],flush=True)
    # extend
    if N>300:
        # continue from existing dp (closure() recreates; easier call full up to N to keep same code path)
        pass
    t1=time.time()
    dp,stats=closure(atoms,q,tabs,N,verbose=True)
    print("closure done",stats,flush=True)
    # additive-only baseline from base atoms
    Radd_base=scalar_add_dp(N,[(n,a["R"]) for n,a in atoms.items()])
    # additive baseline using all Phase96 best records n<=300 as blocks (extrapolation of Phase96 + additive)
    blocks96=[]
    for n in range(3,301,3):
        r=refmap.get(n)
        if r is not None: blocks96.append((n,float(r["R_new"])))
    Radd_96=scalar_add_dp(N,blocks96)
    rows=[]; improved_base=[]; improved_96=[]; beyond=[]
    for n in range(3,N+1,3):
        best=min(dp[n].values(),key=lambda s:s.R)
        row=dict(n=n,R=best.R,pmax=best.p,frontier_size=len(dp[n]),depth=max_chain_depth(best),
                 top=best.comp[0] if best.comp[0]!="f2" else ("f2",best.comp[1],best.comp[2],best.comp[4]),
                 R_over_n=best.R/n)
        if best.comp[0]=="add":
            row["top"]=("add",best.comp[1].comp[0],best.comp[2].comp[0])
        if n<=300:
            rr=refmap[n]
            row["R_phase96"]=rr["R_new"]
            row["delta_vs_phase96"]=rr["R_new"]-best.R
        else:
            row["R_add_base"]=Radd_base[n]
            row["delta_vs_add_base"]=Radd_base[n]-best.R
            row["R_add_96"]=Radd_96[n]
            row["delta_vs_add_96"]=Radd_96[n]-best.R
            if Radd_base[n]-best.R>1e-12: improved_base.append(n)
            if Radd_96[n]-best.R>1e-12: improved_96.append(n)
            beyond.append(row)
        rows.append(row)
        if n in (303,306,309,312,315,318,321,324,327,330,333,336,339,342,345,348,351,354,357,360,363,366,369,372,375,378,381,384,387,390,399,420,450,480,510,540,600,900,1200,1500,3000,6000,9000,9999,N) or n%1000==0:
            chains=tree_recipe(best)
            nF2=sum(len(c["ops"]) for c in chains)
            print(f"n={n} R={best.R:.12f} R/n={best.R/n:.12f} p={best.p:.12f} F={len(dp[n])} chains={len(chains)} F2ops={nF2} depth={row['depth']}",flush=True)
    Rbs=[r for r in rows if r["n"]>300]
    pseq=[r["pmax"] for r in rows]
    print("improved vs add_base n>300:",len(improved_base),"vs add_96:",len(improved_96),flush=True)
    print("pmax: max overall",max(pseq),"last",pseq[-1],"min n>300",min(r["pmax"] for r in Rbs),"max n>300",max(r["pmax"] for r in Rbs),flush=True)
    rn=[r["R_over_n"] for r in rows]
    print("R/n min overall",min(rn),"at",rows[rn.index(min(rn))]["n"],"last",rn[-1],flush=True)
    # best states for selected milestone n (save recipes)
    sel=[303,306,309,312,315,318,321,324,327,330,333,336,339,342,345,348,351,354,357,360,363,366,369,372,375,378,381,384,387,390,399,420,450,480,510,540,600,750,900,1200,1500,1800,2100,2400,2700,3000,4500,6000,7500,9000,9999,N]
    sel=sorted(set(x for x in sel if x<=N and x>300 and x%3==0))
    recipes={}
    for n in sel:
        best=min(dp[n].values(),key=lambda s:s.R)
        chains=tree_recipe(best)
        recipes[str(n)]=dict(R=best.R,pmax=best.p,R_over_n=best.R/n,frontier_size=len(dp[n]),
            depth=max_chain_depth(best),
            chains=[dict(seed=c["seed"], ops=[dict(A=o[0],argk=o[1],pmax_after=o[2]) for o in c["ops"]]) for c in chains])
    out=dict(N=N,stats=stats,N300_check=dict(max_dR=max(diffs),max_dpmax=max(pmdiffs),frontier_mismatch=fmismatch),
             fixed=asym["fixed"],tables={A:[float(x) for x in tabs[A]] for A,_ in F2A},
             improved_vs_add_base_count=len(improved_base),improved_vs_add96_count=len(improved_96),
             improved_vs_add_base=improved_base,improved_vs_add96=improved_96,
             rows=rows,recipes=recipes,elapsed_total=round(time.time()-t0,2))
    (OUT/"02_extend_closure.json").write_text(json.dumps(out))
    print("saved",OUT/"02_extend_closure.json","size",os.path.getsize(OUT/"02_extend_closure.json"),"elapsed",out["elapsed_total"],flush=True)
if __name__=="__main__": main()
