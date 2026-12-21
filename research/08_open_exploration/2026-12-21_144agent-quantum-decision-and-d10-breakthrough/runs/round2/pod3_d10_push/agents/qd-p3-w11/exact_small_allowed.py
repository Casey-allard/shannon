#!/usr/bin/env python3
"""Exact maximum independent set for small 5D allowed sets (m<=60) and
dedupe of allowed-set classes for larger fibres."""
import json, sys, time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import block_model as bm
AG = Path(__file__).resolve().parent
N5 = 16807


def allowed_for_coset(f_base, state, coset, n5, xs):
    fib_y = (state[xs == coset] - coset * N5).astype(np.int64)
    tmp = fib_y.copy(); coords = np.zeros((len(tmp),5),dtype=np.int64)
    for j in range(4,-1,-1):
        coords[:,j]=tmp%7; tmp//=7
    own = bm.box5(coords, dtype=np.int32)
    fslice = f_base[coset*N5:(coset+1)*N5].astype(np.int32)
    return np.flatnonzero(fslice-own==0).astype(np.int64), fib_y


def exact_mis(A, n5):
    A=np.asarray(A,dtype=np.int64); m=len(A)
    pos=np.full(N5,-1,dtype=np.int32); pos[A]=np.arange(m,dtype=np.int32)
    closed=[]
    for i in range(m):
        js=pos[n5[A[i]]]; js=js[js>=0]
        mask=np.zeros(m,dtype=bool); mask[js]=True
        closed.append(int.from_bytes(np.packbits(mask,bitorder='little').tobytes(),'little'))
    best=[0]
    def rec(cand, cur):
        if cand==0:
            if cur>best[0]: best[0]=cur
            return
        if cur + cand.bit_count() <= best[0]:
            return
        # choose vertex in cand adjacent to fewest? just lsb
        lsb=cand & -cand
        v=lsb.bit_length()-1
        # branch include v
        rec(cand & ~closed[v], cur+1)
        # branch exclude v
        rec(cand & ~lsb, cur)
    rec((1<<m)-1, 0)
    return best[0]


def main():
    out={}
    for tag,ff,kf in [("w02","cache/f_w02_M134753_int16.npy","cache/w02_M134753_keys.npy"),
                      ("seed","_cache/f_base_int16.npy","_cache/seed_keys.npy")]:
        f_base=np.load(ff).reshape(-1); state=np.load(kf).astype(np.int64)
        m=bm.BlockModel(with_f=False); n5=m.n5; xs=state//N5
        used,counts=np.unique(xs,return_counts=True); fibsize=dict(zip(used.tolist(),counts.tolist()))
        # small fibres <=30
        small=[int(c) for c in used.tolist() if fibsize[int(c)]<=30]
        classes=defaultdict(list)
        for c in small:
            A,_=allowed_for_coset(f_base,state,c,n5,xs)
            classes[tuple(A.tolist())].append(c)
        print(f"[{tag}] small cosets {len(small)} distinct allowed sets {len(classes)}",flush=True)
        rows=[]
        for A_t,cs in classes.items():
            A=np.array(A_t,dtype=np.int64)
            alpha=exact_mis(A,n5)
            s=fibsize[cs[0]]
            rows.append({"fibre":s,"allowed":len(A),"alpha_exact":alpha,"net":alpha-s,"cosets":len(cs),"example":cs[0]})
            print(f"  fibre {s} allowed {len(A)} alpha_exact {alpha} net {alpha-s} cosets {len(cs)} example {cs[0]}",flush=True)
        out[tag]={"small_and_distinct":rows,"n_small_cosets":len(small),"n_classes":len(classes)}
    with open(AG/"exact_small_allowed_results.json","w") as fh: json.dump(out,fh,indent=1)

if __name__=="__main__": main()
