#!/usr/bin/env python3
"""Phase97 w1 task2 part B: rank1 functional tests on nested sources.

Coordinate functionals, all scalar multiples (alternate A cosets), sparse
2-coordinate functionals, and SA/ILS over general rank1 functionals, evaluated
exactly in float64 (structured transfer matrix) against the full A spectra.
"""
from __future__ import annotations
import importlib.util, json, os, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import lib97eval as V
OUT=HERE.parent/"outputs"
spec=importlib.util.spec_from_file_location("ext97",str(HERE/"02_extend_closure.py"))
E=importlib.util.module_from_spec(spec); spec.loader.exec_module(E)

def build_recipes(N=300):
    asym=json.loads((OUT/"01_asymptotics.json").read_text())
    atoms={int(k):v for k,v in asym["atoms"].items()}
    tabs={A:asym["scalar_tables"][A] for A in ("n21","n12")}
    q={A:[np.array(asym["qstats"][A]["0"]["q05"]),np.array(asym["qstats"][A]["1"]["q05"])] for A in ("n21","n12")}
    dp,st=E.closure(atoms,q,tabs,N,verbose=False)
    def Hf(A,p):
        return max(p,float(((1.0-p)*q[A][0]+p*q[A][1]).max()))
    def chain_p(seed,ops):
        p=atoms[seed]["pmax"]
        for A in ops: p=Hf(A,p)
        return p
    def flatten(st):
        chains=[]
        def rec(s):
            c=s.comp
            if c[0]=="atom": chains.append([c[1],[]]); return
            if c[0]=="add": rec(c[1]); rec(c[2]); return
            A=c[1]; start=len(chains); rec(c[3])
            idx=max(range(start,len(chains)),key=lambda i:chain_p(chains[i][0],chains[i][1]))
            chains[idx][1].append(A)
        rec(st)
        out=[]
        for seed,ops in chains:
            rle=[]
            for A in ops:
                if rle and rle[-1][0]==A: rle[-1][1]+=1
                else: rle.append([A,1])
            out.append([seed,rle])
        return out
    recipes={}; bestp={}; bestR={}
    for n in range(3,N+1,3):
        b=min(dp[n].values(),key=lambda s:s.R)
        recipes[str(n)]=flatten(b); bestp[str(n)]=float(b.p); bestR[str(n)]=float(b.R)
    return recipes,bestp,bestR,dp

def main():
    t0=time.time()
    data=V.Data()
    recipes,bestp,bestR,dp=build_recipes(300)
    recs3=json.loads((OUT/"03_exact_records.json").read_text())["records"]
    for n in recs3: recipes[n]=recs3[n]["recipe"]; bestp[n]=recs3[n]["pmax_float"]
    nested=[45,54,57,60,63,66,69,72,75,78,81,84,87,90,93,96,99,102,105,108,114,120,135,150,165,180,189,210,240,270,300]
    tail=[303,306,315,360,600,1200,3000,9999]
    sources=nested+tail
    tabs={A:data.tabs[A] for A in ("n21","n12")}
    spec=json.loads((OUT/"05_alt_cosets_spectra.json").read_text())
    lossmin={"n21":spec["21"]["loss_min_outside_span"],"n12":spec["12"]["loss_min_outside_span"]}
    delta={A:float(tabs[A][0]-tabs[A][1]) for A in ("n21","n12")}
    def gain_dist(dist,A):
        tab=tabs[A]; R0=float(tab[0])
        return float(np.dot(dist,R0-tab))
    def S_dist(dist,A):
        pgood=float(dist[1]+dist[6]); pbad=float(1.0-dist[0]-dist[1]-dist[6])
        return pgood-(lossmin[A]/delta[A])*pbad
    out=dict(sources={},meta=dict(delta={k:float(v) for k,v in delta.items()},lossmin=lossmin,
                                tables={A:[float(x) for x in tabs[A]] for A in tabs}))
    pair_sources=[45,54,57,60,63,66,69,72]
    sa_sources=[45,54,57,60,63,66,69,72,90,120,189,300]
    do_pairs=os.environ.get("PAIRS","1")=="1"
    do_sa=os.environ.get("SA","1")=="1"
    for si,n in enumerate(sources):
        ts=time.time()
        recipe=recipes[str(n)]
        chains,lens=V.tower_blocks(data,recipe)
        total=sum(lens); assert total==n,(n,total,recipe)
        caches=[V.ChainCache1(data,ch) for ch in chains]
        def eval_full(ell):
            dists=[]; off=0
            for cc,L in zip(caches,lens):
                dists.append(cc.eval(ell[off:off+L])); off+=L
            return V.conv7(dists)
        pmax=float(bestp[str(n)])
        entry=dict(n=n,pmax=pmax,recipe=recipe,n_chains=len(chains),block_sizes=[[b["n"] for b in ch] for ch in chains],
                   coord_scan={},alt_coset_scan={},pairs=None,sa=None)
        # ---- coordinate scan (global coordinates via chains)
        bestcoord={A:None for A in ("n21","n12")}; maxpnz=-1; bestj=None
        altbest={A:None for A in ("n21","n12")}
        analytic_tail=(n>300)
        if analytic_tail:
            maxpnz=pmax; bestj=(0,0)
            for A in ("n21","n12"):
                R0=float(tabs[A][0]); dA=float(tabs[A][0]-tabs[A][1])
                bestg=dA*pmax; bc_=max(range(7),key=lambda c: float(R0-tabs[A][c])*pmax)
                bg=float(R0-tabs[A][bc_])*pmax
                bestcoord[A]=[float(dA*pmax),float(pmax),0,0,True]
                altbest[A]=[float(bg),int(bc_),0,0]
        for ci,(ch,cc,L) in enumerate([] if analytic_tail else zip(chains,caches,lens)):
            # local coordinate scan: for local coordinate l, evaluate single-chain dist
            for l in range(L):
                ell=np.zeros(L,dtype=np.int64); ell[l]=1
                dist=cc.eval(ell)
                pnz=float(dist[1]+dist[6])
                if pnz>maxpnz: maxpnz=pnz; bestj=(ci,l)
                for A in ("n21","n12"):
                    g=gain_dist(dist,A); S=S_dist(dist,A)
                    if bestcoord[A] is None or g>bestcoord[A][0]:
                        bestcoord[A]=[g,S,ci,l,bool(g>delta[A]*pmax-1e-12)]
                    # alternate cosets: scalar multiples c of coordinate functional
                    for c in range(1,7):
                        ell2=np.zeros(L,dtype=np.int64); ell2[l]=c
                        dist2=cc.eval(ell2)
                        g2=gain_dist(dist2,A)
                        if altbest[A] is None or g2>altbest[A][0]:
                            altbest[A]=[g2,c,ci,l]
        entry["coord_scan"]=dict(max_pnz=maxpnz,best_coord=bestj,
            delta_pmax_expected=float(delta["n21"]*pmax),
            expectation_maxdiff=float(abs(maxpnz-pmax)),
            best_gain={A:bestcoord[A] for A in bestcoord},
            max_gain_over_coords={A:max(bestcoord[A][0],delta[A]*pmax+0.0) for A in bestcoord})
        entry["alt_coset_scan"]=dict(
            note="scalar multiples of coordinate functionals map into c*t_A; only c=1,6 hit +-t_A; c=2,3,4,5 hit loss cosets",
            best_over_coords_and_scalars={A:altbest[A] for A in altbest},
            baseline_single_column={A:float(delta[A]*pmax) for A in ("n21","n12")},
            any_improvement={A:bool(altbest[A][0]>delta[A]*pmax+1e-12) for A in altbest})
        print(f"[{si+1}/{len(sources)}] n={n} coord pnz={maxpnz:.12f} pmax={pmax:.12f} diff={abs(maxpnz-pmax):.2e} alt_best21={altbest['n21'][0]:.3e} t={time.time()-ts:.1f}s",flush=True)
        # ---- sparse pairs
        if do_pairs and n in pair_sources:
            tp=time.time()
            bestpairs={A:None for A in ("n21","n12")}
            base={A:float(delta[A]*pmax) for A in ("n21","n12")}
            ntested=0
            # prebuild single-coordinate local tables already cached from coord scan (mult 1..6)
            for i in range(n):
                ei=np.zeros(n,dtype=np.int64); ei[i]=1
                for j in range(i+1,n):
                    for c in (1,6):
                        ell=ei.copy(); ell[j]=c
                        dist=eval_full(ell); ntested+=1
                        for A in ("n21","n12"):
                            g=gain_dist(dist,A)
                            if bestpairs[A] is None or g>bestpairs[A][0]:
                                bestpairs[A]=[g,i,j,c,S_dist(dist,A)]
            entry["pairs"]=dict(coeffs=[1,6],tested=ntested,best={A:bestpairs[A] for A in bestpairs},
                any_improvement={A:bool(bestpairs[A][0]>base[A]+1e-12) for A in bestpairs},sec=round(time.time()-tp,2))
            print(f"   pairs n={n} tested={ntested} best21={bestpairs['n21'][0]:.4e} vs {base['n21']:.4e} best12={bestpairs['n12'][0]:.4e} vs {base['n12']:.4e} sec={time.time()-tp:.1f}",flush=True)
        # ---- SA / ILS over general rank1 functionals
        if do_sa and n in sa_sources:
            tr=time.time()
            rng=np.random.default_rng(97000+n)
            # start: best coordinate*1 and random starts; objective actual gain for A=n21 (primary), also report vs n12
            starts=[]
            ell0=np.zeros(n,dtype=np.int64); ell0[0]=1
            starts.append(ell0.copy())
            # best coordinate from coord scan
            ci,l=bestj
            e=np.zeros(lens[ci],dtype=np.int64); e[l]=1
            ellb=np.zeros(n,dtype=np.int64); off=sum(lens[:ci]); ellb[off+l]=1
            starts.append(ellb)
            for s in range(3):
                v=np.zeros(n,dtype=np.int64)
                supp=rng.choice(n,size=min(n,int(rng.integers(2,8))),replace=False)
                v[supp]=rng.integers(1,7,size=len(supp))
                starts.append(v)
            bestg=-1e9; bestell=None; bestS=-1e9
            for st in starts:
                ell=st.copy(); g=gain_dist(eval_full(ell),"n21")
                # random coordinate descent proposals
                for it in range(600):
                    k=int(rng.integers(0,n)); old=int(ell[k])
                    nv=int(rng.integers(1,7))
                    if nv==old: continue
                    ell[k]=nv
                    g2=gain_dist(eval_full(ell),"n21")
                    if g2>g: g=g2
                    else: ell[k]=old
                if g>bestg: bestg=g; bestell=ell.copy()
            dist=eval_full(bestell)
            entry["sa"]=dict(starts=len(starts),proposals_per_start=600,
                best_gain_n21=float(bestg),baseline_n21=float(delta["n21"]*pmax),
                improvement_n21=float(bestg-delta["n21"]*pmax),
                gain_n12=float(gain_dist(dist,"n12")),baseline_n12=float(delta["n12"]*pmax),
                S_n21=float(S_dist(dist,"n21")),S_n12=float(S_dist(dist,"n12")),
                best_ell=bestell.tolist(),sec=round(time.time()-tr,2))
            print(f"   SA n={n} best_gain21={bestg:.9f} base={delta['n21']*pmax:.9f} diff={bestg-delta['n21']*pmax:.2e} sec={time.time()-tr:.1f}",flush=True)
        out["sources"][str(n)]=entry
        (OUT/"06_nested_scan.json").write_text(json.dumps(out))
    out["elapsed"]=round(time.time()-t0,2)
    (OUT/"06_nested_scan.json").write_text(json.dumps(out))
    print("DONE elapsed",out["elapsed"],flush=True)

if __name__=="__main__": main()
