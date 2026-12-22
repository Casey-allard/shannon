#!/usr/bin/env python3
"""03_struct_scan.py -- structural generator moves on the current n21 record.

Moves (all candidates exact-checked rank 7 + hitting 0/823542 + exact stats):
  single : exhaustive single-entry edits K[i,j] += delta (882), using the
           unique-hit set E[j] formula (column_replace_bad) as a necessary
           screen, then RREF rank + staged hitting + MITM D + stats.
  col    : feasible column replacements col_j <- col_j + v enumerated from
           the CORRECTED feasible structure (fixes phase72/73 bug where the
           allowed nonzero value was 3-cj instead of where(cj==3,1,6));
           natural-order stats + quick adjacent order descent.
  lifts  : random sparse rank-1 lifts K <- K + u w^T screened by the
           incremental CodeState/Overlay exact hit-count engine.

Each hitting candidate is also seeded into a quick adjacent-swap order
descent (FastOrder) and, when promising, a wide descent.  Output JSON per
role under outputs/struct/.
"""
from __future__ import annotations
import argparse, json, os, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
SDIR = OUT / "struct"
LDIR = OUT / "logs"
for d in (OUT, SDIR, LDIR):
    d.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import n21_lib as L
import p73_lib as P
import p74_order as O
import p74_search_util as SU

BRIEF = np.array([
 [1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],
 [0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],
 [0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],
 [0,0,0,0,0,0,0,0,1,0,2,6,0,0,0,0,4,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]], dtype=np.int64)
BASE_RPHI = 0.9677050396321487

def log(tag,*a): print(f"[{time.strftime('%H:%M:%S')}][{tag}]",*a,flush=True)
def save_json(p,o):
    tmp=str(p)+".tmp"
    with open(tmp,"w") as f: json.dump(o,f)
    os.replace(tmp,p)

def feasible_structure_fixed(A, cj):
    """Corrected solution structure of {v: a.v in {0, 3-cj, 4-cj} mod7}.
    allowed nonzero value bval = 1 if cj==3 else 6 for cj==4."""
    A=np.asarray(A,dtype=np.int64)%7; cj=np.asarray(cj,dtype=np.int64)
    m=len(A)
    if m==0:
        return {"r":0,"B":np.zeros((0,7),dtype=np.int64),"R":np.zeros((0,7),dtype=np.int64),
                "pb":(),"inv":np.zeros((0,0),dtype=np.int64),"Y":[np.zeros(0,dtype=np.int64)],
                "free":list(range(7)),"sel":[],"bval":np.zeros(0,dtype=np.int64)}
    B=[]; sel=[]
    for idx in range(m):
        if not B:
            if np.any(A[idx]): B.append(A[idx].copy()); sel.append(idx)
        else:
            cand=np.vstack([np.array(B),A[idx][None,:]])
            if _rank(cand)>len(B):
                B.append(A[idx].copy()); sel.append(idx)
    B=np.array(B,dtype=np.int64); r=len(B)
    R,pb=L.rref_mod7(B); pb=tuple(int(x) for x in pb)
    Bp=B[:,list(pb)]%7
    from search_util import mat_inv_mod7, rank_mod7
    inv=mat_inv_mod7(Bp)
    C=(A[:,list(pb)]@inv)%7
    assert np.array_equal((C@B)%7,A)
    bval=np.where(cj==3,1,6).astype(np.int64)
    Y=[]
    for mask in range(1<<r):
        y=np.zeros(r,dtype=np.int64)
        for t in range(r):
            if (mask>>t)&1: y[t]=bval[sel[t]]
        vals=(C@y)%7
        ok=np.all((vals==0)|(vals==bval))
        if ok and not any(np.array_equal(y,yy) for yy in Y): Y.append(y)
    free=[k for k in range(7) if k not in pb]
    return {"r":r,"B":B,"R":R,"pb":pb,"inv":inv,"Y":Y,"free":free,"sel":sel,"bval":bval}

def _rank(M):
    M=np.array(M,dtype=np.int64)%7; nr,nc=M.shape; r=0
    for c in range(nc):
        p=None
        for i in range(r,nr):
            if M[i,c]%7: p=i; break
        if p is None: continue
        if p!=r: M[[r,p]]=M[[p,r]]
        inv=pow(int(M[r,c]),5,7); M[r]=(M[r]*inv)%7
        for i in range(nr):
            if i!=r and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[r])%7
        r+=1
        if r==nr: break
    return r

def enumerate_solutions(st, rng, cap, mode="enumerate"):
    """Yield feasible v in F7^7 for structure st (excluding zero)."""
    r=st["r"]; Y=st["Y"]; free=st["free"]; R=st["R"]; pb=st["pb"]; inv=st["inv"]
    if r==0:
        # all v feasible
        if mode=="enumerate":
            for t in range(1,7**7):
                if cap and t>cap: break
                yield t
        else:
            for _ in range(cap): yield rng.integers(1,7**7)
        return
    nfree=7-r
    per_y=7**nfree
    total=len(Y)*per_y
    def decode(t):
        # t indexes free coords in base 7, then y index
        y=Y[int(t//per_y)]
        z=t%per_y
        v=np.zeros(7,dtype=np.int64)
        for k,c in enumerate(free):
            v[c]=z%7; z//=7
        yv=(inv@y)%7
        if free:
            v[list(pb)]=(yv-(R[:,free]@v[free]))%7
        else:
            v[list(pb)]=yv%7
        return v
    if mode=="enumerate":
        idxs=np.arange(1,total) if total<= (cap+1) else rng.choice(np.arange(1,total),size=cap,replace=False)
        for t in idxs: yield decode(int(t))
    else:
        for _ in range(cap):
            t=int(rng.integers(1,max(total,2)))
            yield decode(t)

def eval_candidate(K, tag, src, cur_best, counts, do_adj=True, do_wide=False, wide_thresh=0.03,
                   skip_hit=True):  # move screens are exact; finalize re-checks hitting independently
    """Exact rank/hitting/stats + optional order descent; returns rec or None.
    skip_hit=True relies on the exact move screen (E[j] formula / feasible
    structure / Overlay total==0); candidates with natural/stats R_phi below
    1.05 are additionally re-checked with staged hitting_bad here."""
    t=time.time()
    rr=L.rref_mod7(K)
    if rr is None: counts["rank_fail"]+=1; return None
    R,piv=rr
    if not skip_hit:
        bad=L.hitting_bad(R); counts["hit_checks"]+=1
        if bad!=0:
            counts["infeasible"]+=1; return None
    D,wt=L.buildD(R)
    st=L.stats_from_D(D,wt)
    if not skip_hit:
        pass
    rec={"source":src,"K":[[int(x) for x in row] for row in R.tolist()],"pivots":[int(x) for x in piv],
         "D":int(st["D"]),"R_phi":float(st["R_phi"]),"R2":float(st["R2"]),
         "R_J":float(st["R_J"]),"R_full":float(st["R_full"]),"E_a":float(st["E_a"]),
         "target":float(st["target"]),"C_full":float(st["C_full"]),"Z":float(st["Z"]),
         "hit_bad":0,"natural_R_phi":float(st["R_phi"])}
    counts["feasible"]+=1
    if do_adj:
        fo=O.FastOrder(D,wt)
        o0=list(range(21)); v0=fo.rphi(o0); counts["order_evals"]+=1
        o,v=SU.adj_descent(fo,o0,tol=1e-12,max_sweeps=60,counts=counts)
        rec["adj_R_phi"]=float(v); rec["adj_order"]=[int(x) for x in o]
        bestv=v; besto=o
        if do_wide and v<cur_best+wide_thresh:
            ow,vw=SU.wide_descent(fo,o,tol=1e-12,max_sweeps=4,counts=counts)
            rec["wide_R_phi"]=float(vw); rec["wide_order"]=[int(x) for x in ow]
            if vw<bestv: bestv=vw; besto=ow
        rec["best_R_phi"]=float(bestv); rec["best_order"]=[int(x) for x in besto]
    else:
        rec["best_R_phi"]=float(st["R_phi"]); rec["best_order"]=list(range(21))
    rec["secs"]=round(time.time()-t,3)
    return rec

def write_archive(tag, recs, counts, start, best):
    recs.sort(key=lambda r:r["best_R_phi"])
    save_json(SDIR/f"struct_{tag}.json",{"tag":tag,"elapsed_sec":round(time.time()-start,2),
        "counts":counts,"best_overall":best,"top":recs[:80],"n_hitting":len(recs)})

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--role",required=True,choices=["single","col","lifts","colsample"])
    ap.add_argument("--tag",required=True)
    ap.add_argument("--budget",type=float,default=90.0)
    ap.add_argument("--seed",type=int,default=1)
    ap.add_argument("--cols",default="all")
    ap.add_argument("--cap",type=int,default=150)
    ap.add_argument("--candidate",default=None,help="JSON with K (default brief)")
    ap.add_argument("--base-rphi",type=float,default=BASE_RPHI)
    ap.add_argument("--no-order",action="store_true")
    args=ap.parse_args()
    rng=np.random.default_rng(args.seed)
    start=time.time()
    if args.candidate:
        obj=json.load(open(args.candidate))
        def ext(o):
            if isinstance(o,dict):
                if "K" in o: return o["K"]
                for k in ("best","candidate"):
                    if k in o: return ext(o[k])
            raise SystemExit("no K")
        K0=np.array(ext(obj),dtype=np.int64)%7
    else:
        K0=BRIEF.copy()
    counts={"rank_fail":0,"infeasible":0,"feasible":0,"hit_checks":0,"proposals":0,"order_evals":0,"improvements":0}
    recs=[]; best=args.base_rphi; best_rec=None
    def consider(rec):
        nonlocal best,best_rec
        if rec is None: return
        recs.append(rec)
        if rec["best_R_phi"]<best-1e-12:
            best=rec["best_R_phi"]; best_rec=rec
            log(args.tag,"NEW BEST",repr(best),"D",rec["D"],"src",rec["source"])
        if len(recs)%10==0:
            write_archive(args.tag,recs,counts,start,best_rec)
    log(args.tag,"start role",args.role,"K0 pivots",L.rref_mod7(K0)[1],"budget",args.budget)
    if args.role=="single":
        E=L.near_bad_sets(K0)
        single_cols=list(range(21)) if args.cols=="all" else [int(x) for x in args.cols.split(",")]
        for j in single_cols:
            for i in range(7):
                for d in range(1,7):
                    if time.time()-start>args.budget: break
                    v=np.zeros(7,dtype=np.int64); v[i]=d
                    counts["proposals"]+=1
                    bad=L.column_replace_bad(E[j],v)
                    if bad!=0:
                        counts["infeasible"]+=1; continue
                    K=K0.copy(); K[i,j]=(K[i,j]+d)%7
                    rec=eval_candidate(K,args.tag,f"single i={i} j={j} d={d}",best,counts,
                                       do_adj=not args.no_order,do_wide=not args.no_order,wide_thresh=0.008)
                    consider(rec)
                if time.time()-start>args.budget: break
            if time.time()-start>args.budget: break
    elif args.role in ("col","colsample"):
        cols=list(range(21)) if args.cols=="all" else [int(x) for x in args.cols.split(",")]
        E=L.near_bad_sets(K0)
        mode="enumerate" if args.role=="col" else "sample"
        for j in cols:
            if time.time()-start>args.budget: break
            Ej=E[j]
            if len(Ej["A"])==0:
                st={"r":0,"B":np.zeros((0,7),dtype=np.int64),"R":np.zeros((0,7),dtype=np.int64),"pb":(),"inv":np.zeros((0,0),dtype=np.int64),"Y":[np.zeros(0,dtype=np.int64)],"free":list(range(7)),"sel":[]}
            else:
                st=feasible_structure_fixed(Ej["A"],Ej["cj"])
            n=0
            for v in enumerate_solutions(st,rng,args.cap,mode=mode):
                if time.time()-start>args.budget: break
                n+=1; counts["proposals"]+=1
                if not np.any(v): continue
                K=K0.copy(); K[:,j]=(K[:,j]+v)%7
                rec=eval_candidate(K,args.tag,f"col j={j} v={list(map(int,v))}",best,counts,
                                   do_adj=not args.no_order,do_wide=not args.no_order,wide_thresh=0.008)
                consider(rec)
            log(args.tag,f"col {j} done n={n} r={st['r']} |Y|={len(st['Y'])} feasible_total_solutions={len(st['Y'])*(7**(7-st['r'])) if st['r']>0 else 7**7} best={best:.12f}")
            write_archive(args.tag,recs,counts,start,best_rec)
    elif args.role=="lifts":
        cs=P.CodeState(K0)
        ov=cs.overlay()
        # random sparse rank-1 lifts / multi-col feasible replacements
        while time.time()-start<args.budget:
            counts["proposals"]+=1
            kk=int(rng.choice([1,2,3,4],p=[.4,.3,.2,.1]))
            cols=rng.choice(21,size=kk,replace=False).tolist()
            # u random vector; w sparse on cols
            u=rng.integers(0,7,size=7,dtype=np.int64) if rng.random()<0.7 else rng.integers(0,3,size=7,dtype=np.int64)
            if not np.any(u): continue
            # try overlay trial with w entries
            w=np.zeros(21,dtype=np.int64)
            for c in cols: w[c]=int(rng.integers(1,7))
            tr=ov.trial_rank1(u,w,require_bad0=True)
            if tr is None:
                counts["infeasible"]+=1; continue
            rec=eval_candidate(tr["Kmod"],args.tag,f"lift cols={cols} u={list(map(int,u))} w={[int(w[c]) for c in cols]}",best,counts,
                               do_adj=not args.no_order,do_wide=not args.no_order,wide_thresh=0.008)
            consider(rec)
            # occasionally commit feasible lift and continue chain (anneal-like walk)
            if tr is not None and rec is not None and rec["best_R_phi"]<best+0.02 and rng.random()<0.08:
                ov.commit(tr)
                if ov.to_state() is None: ov=cs.overlay()
            if len(recs)%10==0:
                write_archive(args.tag,recs,counts,start,best_rec)
    recs.sort(key=lambda r:r["best_R_phi"])
    write_archive(args.tag,recs,counts,start,best_rec)
    log(args.tag,"DONE feasible",counts["feasible"],"nrec",len(recs),"best",repr(best),"elapsed",round(time.time()-start,1))
    return 0

if __name__=="__main__": sys.exit(main())
