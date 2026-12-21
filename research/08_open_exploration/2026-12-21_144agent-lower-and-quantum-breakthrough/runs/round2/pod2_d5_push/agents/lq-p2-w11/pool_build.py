#!/usr/bin/env python3
"""Build exact K-exchange pools around seeds/d5_M367.txt.

Pool_K = seed (367) + all outside vertices with 1..K seed-conflicts.
Writes pool_K{K}.npz with: seed coords (367,5) int8, outside coords,
cycle-conflict adjacency CSR between outside vertices (undirected),
and C(a) lists (seed indices each outside vertex conflicts with).
"""
import itertools, json, sys, time
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAM = ROOT + "/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
SEED = CAM + "/seeds/d5_M367.txt"
D = 5
N = 7 ** D
OFFS = list(itertools.product((-1, 0, 1), repeat=D))

def encode(p):
    idx = 0
    for x in p: idx = idx * 7 + x
    return idx

def decode(idx):
    out = [0]*D
    for i in range(D-1, -1, -1):
        out[i] = idx % 7; idx //= 7
    return tuple(out)

def load_seed():
    pts=[]
    with open(SEED) as f:
        for line in f:
            s=line.strip()
            if s and not s.startswith("#"):
                pts.append(tuple(int(x) for x in s.split()))
    return pts

def main():
    seed=load_seed(); assert len(seed)==367
    sidx=np.array([encode(p) for p in seed],dtype=np.int32)
    seedset=set(sidx.tolist())
    # conflict list per outside vertex (only vertices within closed neighborhood of some seed)
    conf={}
    for si,p in enumerate(seed):
        for off in OFFS:
            q=tuple((x+o)%7 for x,o in zip(p,off))
            qi=encode(q)
            if qi in seedset: continue
            conf.setdefault(qi,[]).append(si)
    print("outside vertices with >=1 seed conflict:",len(conf))
    from collections import Counter
    hist=Counter(len(v) for v in conf.values())
    print("conflict count hist:",dict(sorted(hist.items())))
    outside_all=np.array(sorted(conf.keys()),dtype=np.int32)
    # conflicts among outside: for each outside vertex enumerate 3^5 neighbors present
    allset={int(x):i for i,x in enumerate(outside_all)}
    allcoords=np.array([decode(int(x)) for x in outside_all],dtype=np.int8)
    for K in [1,2,3,4]:
        sel=[i for i,qi in enumerate(outside_all) if len(conf[int(qi)])<=K]
        A=outside_all[sel]
        pos={int(qi):i for i,qi in enumerate(A)}
        rows=[];cols=[]
        for i,qi in enumerate(A):
            q=decode(int(qi))
            for off in OFFS:
                r=tuple((x+o)%7 for x,o in zip(q,off))
                j=pos.get(encode(r))
                if j is not None and j>i:
                    rows.append(i); cols.append(j)
        rows=np.array(rows,dtype=np.int32); cols=np.array(cols,dtype=np.int32)
        E=len(rows)
        C=[]; csz=[]
        for qi in A:
            lst=conf[int(qi)]; C.extend(lst); csz.append(len(lst))
        np.savez_compressed(f"pool_K{K}.npz", seed=sidx, outside=A,
            adj_u=rows, adj_v=cols, conf_seed=np.array(C,dtype=np.int32),
            conf_ptr=np.array(np.cumsum([0]+csz),dtype=np.int32),
            conf_size=np.array(csz,dtype=np.int8))
        info={"K":K,"outside":int(len(A)),"vars":int(len(A)+367),
              "edges_outside":int(E),"sum_c":int(len(C)),"max_c":int(max(csz))}
        print(json.dumps(info),flush=True)
        with open(f"pool_K{K}_info.json","w") as f: json.dump(info,f,indent=1)

if __name__=="__main__":
    main()
