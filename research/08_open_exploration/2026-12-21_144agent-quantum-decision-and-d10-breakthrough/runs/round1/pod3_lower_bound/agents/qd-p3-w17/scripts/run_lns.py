#!/usr/bin/env python3
"""Domain-wall / layered LNS repair worker for d=7 or d=8.

Neighbourhood types:
  * random-k removal (k small: scattered plateau moves; k larger: destroy)
  * coordinate-threshold slab removal (width 1..2 consecutive layers)
  * linear-functional half-space removal (random a in {-1,0,1}^d, level set)
Each removal is repaired by randomized greedy maximal extension inside the
freed boxes; accepted if size grows, or (plateau) if size is unchanged with
probability p_eq.  All state is exact integer counts; every accepted state
satisfies cnt[s]==1 for s in S.
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import wd_common as wc, lns_engine as le
MY=HERE.parent; INPUTS=MY/"inputs"; OUT=MY/"outputs"

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--d",type=int,required=True)
    ap.add_argument("--seconds",type=float,default=300.0)
    ap.add_argument("--seed",type=int,default=1)
    ap.add_argument("--tag",type=str,default="w1")
    ap.add_argument("--p-eq",type=float,default=0.5)
    ap.add_argument("--slab-prob",type=float,default=0.08)
    args=ap.parse_args()
    rng=np.random.default_rng(args.seed)
    t_start=time.time()
    if args.d==7:
        P=wc.load_txt(INPUTS/"d7_M3686.txt",7)
    elif args.d==8:
        P=wc.load_txt(INPUTS/"d8_M12143.txt",8)
    else:
        raise SystemExit("d must be 7 or 8")
    e=le.TorusLNS(args.d,P)
    seed_M=len(e.S); best=e.S.copy(); best_M=seed_M
    outdir=OUT/("lns_d%d_%s"%(args.d,args.tag)); outdir.mkdir(parents=True,exist_ok=True)
    it=0; acc_eq=0; acc_imp=0; log=[]
    deadline=t_start+args.seconds
    while time.time()<deadline:
        it+=1
        old_M=len(e.S)
        u=rng.random()
        if u<args.slab_prob:
            axis=int(rng.integers(0,args.d))
            width=int(rng.integers(1,3))
            start=int(rng.integers(0,7))
            layers=[(start+i)%7 for i in range(width)]
            rem=e.slab_indices(axis,layers)
            move="slab ax%d w%d s%d"%(axis,width,start)
        elif u<args.slab_prob+0.06:
            # linear functional level set
            a=rng.integers(-1,2,size=args.d); a=np.array(a,dtype=np.int64)
            if not a.any(): a[int(rng.integers(0,args.d))]=1
            nlev=int(rng.integers(1,4))
            vals=rng.choice(7,size=nlev,replace=False)
            rem=e.linear_indices(a,vals)
            move="linear"
        else:
            if rng.random()<0.7:
                k=int(rng.integers(1,13))
            else:
                k=int(rng.integers(13,40))
            k=min(k,len(e.S))
            sel=rng.choice(len(e.S),size=k,replace=False)
            rem=e.S[sel]
            move="rand k=%d"%k
        if len(rem)==0:
            continue
        rem=np.asarray(rem,dtype=np.int64)
        # pool of candidate moves = union of boxes of removed points
        if len(rem)<=80:
            pool=np.unique(np.concatenate([e.box_flat(int(c)) for c in rem]))
        else:
            pool=None
        e.remove_idx(rem)
        trials=1
        if move.startswith("slab") and len(rem)>0 and rng.random()<0.3:
            trials=2
        added,_=e.refill(rng,trials=trials,pool=pool)
        new_M=len(e.S)
        if new_M>old_M:
            acc_imp+=1
            if new_M>best_M:
                best_M=new_M; best=e.S.copy()
                np.save(outdir/"best_S.npy",best)
                state={"d":args.d,"seed":args.seed,"tag":args.tag,"M":int(best_M),
                       "baseline_seed_M":seed_M,"iter":it,"elapsed_s":round(time.time()-t_start,1)}
                (outdir/"state.json").write_text(json.dumps(state,indent=1))
                print("IMPROVED",state,flush=True)
            else:
                print("improved-it",new_M,"best",best_M,"it",it,flush=True)
        elif new_M==old_M and rng.random()<args.p_eq:
            acc_eq+=1
        else:
            # revert
            e.remove_idx(added)
            e.add_idx(rem)
        if it%2000==0:
            state={"d":args.d,"seed":args.seed,"tag":args.tag,"M":int(len(e.S)),
                   "best_M":int(best_M),"iter":it,"accept_equal":acc_eq,
                   "accept_improve":acc_imp,"elapsed_s":round(time.time()-t_start,1),
                   "max_cnt":int(e.cnt.max())}
            (outdir/"progress.json").write_text(json.dumps(state))
            print("progress",state,flush=True)
    final={"d":args.d,"seed":args.seed,"tag":args.tag,"best_M":int(best_M),
           "final_M":int(len(e.S)),"iter":it,"accept_equal":acc_eq,
           "accept_improve":acc_imp,"elapsed_s":round(time.time()-t_start,1)}
    (outdir/"final.json").write_text(json.dumps(final,indent=1))
    np.save(outdir/"best_S.npy",best)
    np.save(outdir/"final_S.npy",e.S)
    if best_M>seed_M:
        pts=wc.decode(best,args.d)
        wc.write_witness_json(outdir/"best_candidate.json",
            "qd-p3-w17-d%d-LNS-%s-M%d"%(args.d,args.tag,best_M),args.d,pts,
            method="layered/domain-wall LNS repair worker tag %s seed %d"%(args.tag,args.seed),
            notes="candidate improved over seed; needs pinned verifier")
    print("FINAL",final,flush=True)

if __name__=="__main__":
    main()
