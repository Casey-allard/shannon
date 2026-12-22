#!/usr/bin/env python3
"""Phase97 w1 task2 part C: rank>=2 / multi-column U tests on nested sources.

For U with image plane P containing t_A and a bad direction u (lowest-loss
coset outside span t_A), gain <= delta-(delta+loss_out)*P(psi.y != 0).
Directly evaluate structured rank-2 candidates:
  ell1 = best coordinate (or +-scalar), ell2 = every coordinate*scalar,
  random sparse/dense functionals, and SA-min-P(nonzero) functionals.
Also computes empirical min P(ell.y != 0) over searched functionals.
"""
from __future__ import annotations
import json, os, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import lib97eval as V
import lib96 as L
OUT=HERE.parent/"outputs"

def enc(v): return int(L.L.encode_mod7(np.asarray(v,dtype=np.int64)[None,:])[0])

def main():
    t0=time.time(); data=V.Data()
    scan=json.loads((OUT/"06_nested_scan.json").read_text())
    sp=json.loads((OUT/"05_alt_cosets_spectra.json").read_text())
    sources=[45,54,57,60,63,66,69,72,90,120,300]
    out=dict(sources={},meta={})
    rng=np.random.default_rng(97101)
    for n in sources:
        ts=time.time(); ent=scan["sources"][str(n)]; recipe=ent["recipe"]
        chains,lens=V.tower_blocks(data,recipe); assert sum(lens)==n
        caches2=[V.ChainCache2(data,ch) for ch in chains]
        caches1=[V.ChainCache1(data,ch) for ch in chains]
        pmax=float(ent["pmax"])
        def eval1(ell):
            ds=[]; off=0
            for cc,L in zip(caches1,lens):
                ds.append(cc.eval(ell[off:off+L])); off+=L
            return V.conv7(ds)
        def eval2(e1,e2):
            ds=[]; off=0
            for cc,L in zip(caches2,lens):
                ds.append(cc.eval(e1[off:off+L],e2[off:off+L])); off+=L
            return V.conv49(ds)
        # best coordinate (from scan)
        bc=ent["coord_scan"]["best_coord"]; ci,li=bc
        e_best=np.zeros(n,dtype=np.int64); off=sum(lens[:ci]); e_best[off+li]=1
        rec=dict(n=n,pmax=pmax,recipe=recipe,rank2={},L_search={})
        # ---- empirical L = min P(a.y != 0) over searched functionals
        bestL=1.0; besta=None
        # coordinates and scalar multiples
        for j in range(n):
            for c in (1,):
                a=np.zeros(n,dtype=np.int64); a[j]=c
                d=eval1(a); pnz=float(1.0-d[0])
                if pnz<bestL and pnz>1e-9: bestL=pnz; besta=a.copy()
        # random sparse/dense
        for it in range(150):
            a=np.zeros(n,dtype=np.int64)
            k=int(rng.integers(1,min(n,6)+1)) if it%2==0 else n
            supp=rng.choice(n,size=k,replace=False) if k<n else np.arange(n)
            a[supp]=rng.integers(1,7,size=len(supp))
            d=eval1(a); pnz=float(1.0-d[0])
            if pnz<bestL and pnz>1e-9: bestL=pnz; besta=a.copy()
        # sparse pairs (nontrivial only) for L_search
        for it in range(250):
            a=np.zeros(n,dtype=np.int64)
            i,j=rng.choice(n,size=2,replace=False)
            a[i]=1; a[j]=int(rng.choice([1,6,2,5,3,4]))
            d=eval1(a); pnz=float(1.0-d[0])
            if pnz<bestL and pnz>1e-9: bestL=pnz; besta=a.copy()
        # SA hill-climb minimizing P(nonzero)
        ell=(besta.copy() if besta is not None else e_best.copy())
        cur=float(1.0-eval1(ell)[0])
        if cur<=1e-9:
            ell=e_best.copy(); cur=float(1.0-eval1(ell)[0])
        for it in range(500):
            k=int(rng.integers(0,n)); old=int(ell[k]); nv=int(rng.integers(0,7))
            if nv==old: continue
            ell[k]=nv
            if not ell.any(): ell[k]=old; continue
            pn=float(1.0-eval1(ell)[0])
            if pn>1e-9 and pn<cur: cur=pn
            else: ell[k]=old
        if cur<bestL: bestL=cur; besta=ell.copy()
        rec["L_search"]=dict(min_P_nonzero_searched=bestL,a=besta.tolist(),
                             note="upper estimate of true L=min_a P(a!=0); lower bound not claimed over all a")
        print(f"n={n} L_search={bestL:.6f}",flush=True)
        # ---- rank2 tests for both outer A
        for A in ("n21","n12"):
            nA=int(A[1:]); R=data.spec[nA]; R0=float(R[0]); t=L.TSTAR[A]; rA=len(t)
            tab=data.tabs[A]; delta=float(tab[0]-tab[1])
            u=np.array(sp[str(nA)]["outside_span_min"][0]["vec"],dtype=np.int64)
            loss_out=float(sp[str(nA)]["outside_span_min"][0]["loss"])
            code_mat=np.zeros((7,7),dtype=np.int64)
            for s1 in range(7):
                for s2 in range(7):
                    v=((s1*t+s2*u)%7).astype(np.int64)
                    code_mat[s1,s2]=enc(v)
            g2=(R0-R[code_mat]).astype(np.float64)
            base=float(delta*pmax)
            best=[-1e9,None]; best_genuine=[-1e9,None]; best_genuine_rank=0
            # candidates ell1 = best coord (scalar 1 and 6), ell2 = coordinate*scalar
            ell1_list=[]
            for c in (1,6):
                e=e_best.copy()*c; ell1_list.append(("bestcoord*c%d"%c,e))
            # also each scalar multiple of best coordinate just in case? bestcoordinate itself optimal rank1; include all c
            for c in (2,3,4,5):
                ell1_list.append(("bestcoord*c%d"%c,e_best.copy()*c))
            # determine P(nonzero) best ell2 candidates: all coordinates scalars 1,6 plus SA min ell2 and random
            ell2_list=[]
            for j in range(n):
                for c in (1,6):
                    a=np.zeros(n,dtype=np.int64); a[j]=c; ell2_list.append((f"coord{j}*{c}",a))
            if besta is not None:
                for c in (1,2,3,4,5,6):
                    ell2_list.append((f"Lsearch*c{c}",(besta*c)%7))
            for it in range(20):
                a=np.zeros(n,dtype=np.int64); supp=rng.choice(n,size=min(n,int(rng.integers(1,4))),replace=False)
                a[supp]=rng.integers(1,7,size=len(supp)); ell2_list.append((f"rand{it}",a))
            for name1,e1v in ell1_list:
                # precompute outer marginal to skip zero cases; evaluate pairs
                for name2,e2v in ell2_list:
                    d2=eval2(e1v,e2v).reshape(7,7)
                    g=float(np.sum(d2*g2))
                    if g>best[0]: best=[g,(name1,name2)]
                    supp=np.argwhere(d2>1e-12)
                    rk_supp=int(L.rank_rows(supp.astype(np.int64))[0]) if len(supp)>0 else 0
                    m2=float(d2.sum(axis=0)[0]); pnz2=1.0-m2
                    if rk_supp>=2 and pnz2>1e-9 and g>best_genuine[0]:
                        best_genuine=[g,(name1,name2)]; best_genuine_rank=rk_supp
            # SA joint: start from best and try local moves on ell2 (and few on ell1)
            rec["rank2"][A]=dict(baseline_single_column=base,loss_outside_span=loss_out,
                best_gain_including_rank1_reductions=float(best[0]),candidate_any=best[1],
                best_gain_genuine_rank2=float(best_genuine[0]),candidate_genuine=best_genuine[1],
                genuine_rank=best_genuine_rank,
                improvement_genuine=float(best_genuine[0]-base),
                beats_single_column=bool(best_genuine[0]>base+1e-12),
                bound_from_Lsearch=float(delta-(delta+loss_out)*bestL),
                bound_uses_empirical_L=float(bestL),
                tested=len(ell1_list)*len(ell2_list))
            print(f"   A={A} genuine_rank2 best={best_genuine[0]:.6e} base={base:.6e} diff={best_genuine[0]-base:.2e} bound(Lemp)={delta-(delta+loss_out)*bestL:.6e}",flush=True)
        out["sources"][str(n)]=rec
        (OUT/"07_rank2_nested.json").write_text(json.dumps(out))
        print(f"done n={n} sec={time.time()-ts:.1f}",flush=True)
    out["elapsed"]=round(time.time()-t0,2)
    (OUT/"07_rank2_nested.json").write_text(json.dumps(out))
    print("DONE",out["elapsed"],flush=True)

if __name__=="__main__": main()
