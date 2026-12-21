"""Randomised LNS on Z7^6 independent sets, starting from the M=1120 START witness.
Adapted (own implementation) from the Round-1 LNS move family plus slice/fiber-release moves.
Every new best candidate is exact-verified (bitmask + direct) and written as WITNESS_FORMAT JSON + sha256.
"""
import os, sys, json, time, random, argparse
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import d6_tools as T

N=T.N; D=T.D

class State:
    def __init__(self, idxs):
        self.count=np.zeros(N,dtype=np.int16)
        self.S=set(int(v) for v in idxs)
        for v in self.S:
            self.count[T.nbrs(v)] += 1
    def remove(self,R):
        for v in R:
            self.count[T.nbrs(v)] -= 1
            self.S.discard(int(v))
    def add(self,I):
        for v in I:
            self.count[T.nbrs(v)] += 1
            self.S.add(int(v))

def greedy_refill(count, rng, tries=3, mode="rand"):
    C=np.nonzero(count==0)[0]
    if len(C)==0: return []
    nde = None
    if mode=="deg":
        # degree within free set = number of free points conflicting with v
        deg=np.zeros(N,dtype=np.int32)
        for v in C:
            deg[T.nbrs(v)] += 1
        nde=deg
    best=[]
    for t in range(tries):
        av=np.zeros(N,dtype=bool); av[C]=True
        I=[]
        if t==0 and mode=="deg":
            order=C[np.argsort(nde[C],kind="stable")]
        else:
            order=rng.permutation(C)
        for v in order:
            if av[v]:
                I.append(int(v)); av[T.nbrs(v)]=False
        if len(I)>len(best): best=I
    return best

def idx_to_pts(idxs):
    return [T.idx_to_pt(v) for v in sorted(idxs)]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--seed",type=int,default=1)
    ap.add_argument("--iters",type=int,default=5000)
    ap.add_argument("--time",type=float,default=120.0)
    ap.add_argument("--kmin",type=int,default=4)
    ap.add_argument("--kmax",type=int,default=40)
    ap.add_argument("--tag",default="lns")
    ap.add_argument("--start",default="")
    ap.add_argument("--outdir",default="output")
    ap.add_argument("--slice-prob",type=float,default=0.12)
    ap.add_argument("--ball-prob",type=float,default=0.50)
    ap.add_argument("--sideways",type=float,default=1.0,help="accept equal-size moves with this prob")
    a=ap.parse_args()
    rng=np.random.default_rng(a.seed); py=random.Random(a.seed)
    outdir=os.path.join(HERE,a.outdir); os.makedirs(outdir,exist_ok=True)
    if a.start:
        if a.start.endswith(".json"):
            with open(a.start) as f: d=json.load(f)
            pts=[tuple(int(x) for x in p) for p in d["points"]]
        else:
            pts=[tuple(int(x) for x in row) for row in np.loadtxt(a.start,dtype=np.int64)]
    else:
        pts,_,sh=T.load_start()
        print("start sha256",sh,flush=True)
    T.build_nb()
    st=State(T.pts_to_idx(pts))
    M0=len(st.S); best_M=M0; best_S=set(st.S)
    print(f"start M={M0} seed={a.seed} iters={a.iters} time={a.time}",flush=True)
    # slices by coordinate 0
    def slice_of(v): return int(T.DIG[v,0])
    t0=time.time(); accepted=0; gains=0; it=0
    for it in range(1,a.iters+1):
        if time.time()-t0>a.time:
            print("time budget reached",flush=True); break
        Sarr=np.fromiter(st.S,dtype=np.int64)
        u=py.random(); R=[]
        if u < a.slice_prob:
            # slice/fiber release: remove an entire coord0 slice, or adjacent pair
            sa=py.randrange(7)
            if py.random()<0.25:
                allowed={sa,(sa+1)%7}
            else:
                allowed={sa}
            R=[int(x) for x in Sarr if slice_of(x) in allowed]
            if py.random()<0.5 and len(R)>10:
                # only part of slice
                R=py.sample(R,max(1,len(R)//2))
        elif u < a.slice_prob + a.ball_prob:
            for _ in range(40):
                v=int(rng.integers(0,N))
                if 2 <= st.count[v] <= 12: break
            R=[int(x) for x in T.nbrs(v) if int(x) in st.S]
        elif u < a.slice_prob + a.ball_prob + 0.2:
            k=py.randint(a.kmin,a.kmax); k=min(k,len(Sarr))
            R=[int(x) for x in rng.choice(Sarr,size=k,replace=False)]
        else:
            for _ in range(30):
                v=int(rng.integers(0,N))
                if 2 <= st.count[v] <= 14: break
            R=[int(x) for x in T.nbrs(v) if int(x) in st.S]
            k=py.randint(1,max(2,a.kmax//2))
            extra=[int(x) for x in Sarr if int(x) not in set(R)]
            if extra:
                R=R+py.sample(extra,min(k,len(extra)))
        if not R: continue
        R=list(dict.fromkeys(R))
        oldlen=len(st.S)
        st.remove(R)
        mode="rand" if py.random()<0.8 else "deg"
        I=greedy_refill(st.count,rng,tries=3 if mode=="rand" else 2,mode=mode)
        if len(I)>len(R) or (len(I)==len(R) and py.random()<a.sideways):
            st.add(I); accepted+=1
            if len(I)>len(R):
                gains+=1
                cur=len(st.S)
                if cur>best_M:
                    best_M=cur; best_S=set(st.S)
                    vpts=idx_to_pts(best_S)
                    vok=T.verify_two(vpts)
                    assert vok["both_ok"], (cur,vok)
                    out=os.path.join(outdir,f"{a.tag}_M{best_M}.txt")
                    with open(out,"w") as f:
                        for p in vpts: f.write(" ".join(map(str,p))+"\n")
                    print(f"iter {it} GAIN {len(R)}->{len(I)} M={cur} t={time.time()-t0:.1f}s verified={vok['both_ok']}",flush=True)
                    # write witness JSON immediately
                    wpath=os.path.join(outdir,f"witness_d6_M{best_M}_{a.tag}.json")
                    sha,vres=T.write_witness(vpts,wpath,f"lq-p1-w20-d6-M{best_M}-{a.tag}",
                        f"LNS from START M=1120 (own implementation; seed={a.seed}, iter={it})",
                        {"start":os.path.relpath(T.START,HERE),"lns_tag":a.tag,"lns_seed":a.seed})
                    with open(wpath+".receipt.json","w") as f: json.dump({"sha256":sha,"verify":vres},f,indent=2)
                    print(f"  saved {wpath} sha={sha}",flush=True)
        else:
            st.add(R)
        if it%500==0:
            print(f"iter {it} M={len(st.S)} best={best_M} acc={accepted} gains={gains} t={time.time()-t0:.1f}s",flush=True)
    print(f"done iters={it} best_M={best_M} accepted={accepted} gains={gains} time={time.time()-t0:.1f}s",flush=True)

if __name__=="__main__":
    main()
