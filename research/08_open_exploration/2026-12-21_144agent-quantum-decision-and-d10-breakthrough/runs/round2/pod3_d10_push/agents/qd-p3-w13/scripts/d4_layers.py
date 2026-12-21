"""Alternate d5 M=367 construction attempt from d4 M=108 layers.

Put 7 translates (and optionally isometry images) of the d4 M=108 seed into the
7 cyclic layers x5=0..6 of Z7^5.  Within each layer the 108 points are already
independent; conflicts arise only between adjacent layers (x5 difference +-1)
and only for d4-confusable pairs.  The maximum size selectable from these 756
candidate points is solved exactly by HiGHS MILP (scipy.optimize.milp).  Any
result of size >=367 gives alternate 367-codes from 4-dimensional structure.
"""
import sys, os, json, time, itertools, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from d5_tools import *

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'outputs')
D4_FILE = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"

def load_d4():
    pts=[]
    with open(D4_FILE) as f:
        for line in f:
            s=line.strip()
            if s and not s.startswith('#'):
                pts.append(tuple(int(x) for x in s.split()))
    assert len(pts)==108
    return pts

def conf4(a,b):
    for i in range(4):
        dx=abs(a[i]-b[i])
        if min(dx,7-dx)>1: return False
    return True

def solve_layers(layer_pts, time_limit=10.0, verbose=False):
    # layer_pts: list of 7 lists of 4-tuples
    pts5=[]; layers=[]
    for l,ps in enumerate(layer_pts):
        for p in ps:
            pts5.append(tuple(p)+(l,))
            layers.append(l)
    n=len(pts5) # 756
    # conflicts between adjacent layers
    edges=[]
    for l in range(7):
        lp=layer_pts[l]; ln=layer_pts[(l+1)%7]
        for i,a in enumerate(lp):
            for j,b in enumerate(ln):
                if conf4(a,b):
                    u=sum(len(layer_pts[k]) for k in range(l))+i
                    v=sum(len(layer_pts[k]) for k in range((l+1)%7))+j
                    edges.append((u,v))
    # dedupe
    edges=sorted(set(tuple(sorted(e)) for e in edges))
    A=lil_matrix((len(edges), n), dtype=float)
    for r,(u,v) in enumerate(edges):
        A[r,u]=1; A[r,v]=1
    cons=LinearConstraint(A.tocsr(), -np.inf, np.ones(len(edges)))
    c=-np.ones(n)
    res=milp(c=c, integrality=np.ones(n), bounds=Bounds(0,1), constraints=cons,
             options={'time_limit': time_limit, 'mip_rel_gap': 0.0})
    if res.x is None:
        return None, None, edges
    sel=[i for i in range(n) if res.x[i] > 0.5]
    chosen=[pts5[i] for i in sel]
    return chosen, res, edges

def apply_linear_image(pts, perm, signs):
    # perm: permutation of coords, signs: +1/-1
    out=[]
    for p in pts:
        q=[(signs[i]*p[perm[i]])%7 for i in range(4)]
        out.append(tuple(q))
    return out

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--n-shift', type=int, default=8)
    ap.add_argument('--time-limit', type=float, default=5.0)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--use-images', action='store_true')
    ap.add_argument('--out', default='d4_layers_results.json')
    args=ap.parse_args()
    rng=np.random.default_rng(args.seed)
    A=load_d4()
    results=[]
    for trial in range(args.n_shift):
        layer_pts=[]
        shifts=[]
        for l in range(7):
            shift=tuple(int(x) for x in rng.integers(0,7,size=4))
            base=A
            if args.use_images:
                perm=tuple(int(x) for x in rng.permutation(4))
                signs=tuple(int(x) for x in rng.choice([-1,1],size=4))
                base=apply_linear_image(A,perm,signs)
            lp=[tuple((p[i]+shift[i])%7 for i in range(4)) for p in base]
            layer_pts.append(lp); shifts.append(shift)
        chosen,res,edges=solve_layers(layer_pts, args.time_limit)
        opt = int(round(-res.fun)) if res is not None and res.x is not None else None
        status=int(res.status) if res is not None else None
        rec={'trial':trial,'opt':opt,'status':status,'edges':len(edges),
             'shifts':shifts,'time':round(time.time(),2)}
        if chosen:
            ok,pair=check_independent(chosen)
            cen=census(chosen) if ok else None
            rec.update({'independent':ok,'got':len(chosen),'census_t':cen['t'] if cen else None})
            np.save(os.path.join(OUT, f'd4layer_trial{trial}_M{len(chosen)}.npy'), np.array(sorted(chosen),dtype=np.int64))
            print(f"trial {trial}: MILP opt={opt} status={status} actual={len(chosen)} independent={ok} t={rec['census_t']}", flush=True)
        else:
            print(f"trial {trial}: no solution status={status}", flush=True)
        results.append(rec)
    with open(os.path.join(OUT,args.out),'w') as f: json.dump(results,f,indent=1)

if __name__=='__main__':
    main()
