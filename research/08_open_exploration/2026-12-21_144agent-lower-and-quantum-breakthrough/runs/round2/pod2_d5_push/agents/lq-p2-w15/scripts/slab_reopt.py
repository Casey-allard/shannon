#!/usr/bin/env python3
"""Exact window reoptimization on the 7-cycle of C7^4 slices.

For window W = {s, s+1, ..., s+L-1} (cyclic), external neighbors are the two
slices just outside W.  Allowed vertices for each position i in W are those
non-confusable in C7^4 with the external neighbor adjacent to i (if any).
Then a MILP chooses S_i subset allowed_i for i in W with:
  - S_i independent in C7^4,
  - S_i cross-independent with S_{i+1} in C7^4 for adjacent positions inside W,
maximizing sum |S_i|.
This is an exact reoptimization of a window given all other slices fixed.
"""
import importlib.util, json, sys, time, argparse
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
CAMPAIGN = HERE.parents[5]
TOOLS = HERE.parents[2] / "tools" / "pod2_exact.py"
spec = importlib.util.spec_from_file_location("pod2_exact", TOOLS)
pe = importlib.util.module_from_spec(spec); spec.loader.exec_module(pe)

coords4 = np.array([[a,b,c,d] for a in range(7) for b in range(7) for c in range(7) for d in range(7)], dtype=np.int16)
def mask_from_bool(b):
    return int.from_bytes(np.packbits(b.astype(np.uint8), bitorder='little').tobytes(), 'little')
def confusable_mask_idx(i):
    diff = np.abs(coords4 - coords4[i]); cyc = np.minimum(diff, 7 - diff)
    return (cyc <= 1).all(axis=1)
CONF = [mask_from_bool(confusable_mask_idx(i)) for i in range(2401)]
ALL = (1 << 2401) - 1
def vid(p): return p[0]*343+p[1]*49+p[2]*7+p[3]
def i2p(i): return tuple(int(x) for x in coords4[i])

def allowed_against(slice_pts):
    forb = 0
    for p in slice_pts: forb |= CONF[vid(p)]
    return ALL & ~forb

def bits(mask):
    out=[]
    while mask:
        lsb = mask & -mask; out.append(lsb.bit_length()-1); mask ^= lsb
    return out

def optimize_window(S, start, L, time_limit=60.0, gap=0.0):
    """Exact MILP for cyclic window start..start+L-1 given S outside fixed."""
    W = [(start+k)%7 for k in range(L)]
    masks=[]
    for k, i in enumerate(W):
        if L == 7:
            masks.append(ALL)
        else:
            # external neighbor adjacent to i within cycle but outside window
            left = (i-1)%7; right=(i+1)%7
            ext=[]
            if left not in W: ext += S[left]
            if right not in W: ext += S[right]
            masks.append(allowed_against(ext) if ext else ALL)
    idxs=[bits(m) for m in masks]
    offsets=[]; off=0
    for a in idxs: offsets.append(off); off += len(a)
    n=off
    rows=[]; cols=[]; data=[]; r=0
    # within-slice edges (confusable pairs in C7^4)
    for k, idx in enumerate(idxs):
        pos = {v: offsets[k]+j for j,v in enumerate(idx)}
        for j, v in enumerate(idx):
            m = CONF[v] & masks[k]
            m &= ~((1 << (v+1)) - 1)
            while m:
                lsb = m & -m; w=lsb.bit_length()-1
                rows.append(r); cols.append(offsets[k]+j); data.append(1.0)
                rows.append(r); cols.append(pos[w]); data.append(1.0)
                r+=1; m^=lsb
    # cross-slice edges between adjacent window positions (confusable in C7^4)
    for k in range(L-1):
        a, b = idxs[k], idxs[k+1]
        posb = {v: offsets[k+1]+j for j,v in enumerate(b)}
        for j, v in enumerate(a):
            m = CONF[v] & masks[k+1]
            while m:
                lsb = m & -m; w=lsb.bit_length()-1
                rows.append(r); cols.append(offsets[k]+j); data.append(1.0)
                rows.append(r); cols.append(posb[w]); data.append(1.0)
                r+=1; m^=lsb
    A = coo_matrix((data,(rows,cols)), shape=(r,n)).tocsr()
    cons=[LinearConstraint(A, -np.inf, np.ones(r))] if r>0 else []
    c=-np.ones(n)
    t0=time.time()
    res=milp(c=c, integrality=np.ones(n), bounds=Bounds(0,1), constraints=cons,
             options={"time_limit": time_limit, "mip_rel_gap": gap})
    elapsed=time.time()-t0
    if res.x is None:
        return {"ok": False, "status": res.message, "sec": round(elapsed,3),
                "window": W, "allowed_sizes":[len(a) for a in idxs], "n_vars":n, "n_constraints":r}
    newS=[]
    for k in range(L):
        vals=[idxs[k][j] for j in range(len(idxs[k])) if res.x[offsets[k]+j] > 0.5]
        newS.append([i2p(v) for v in vals])
    old_total=sum(len(S[i]) for i in W)
    new_total=sum(len(x) for x in newS)
    return {"ok": True, "status": res.message, "sec": round(elapsed,3), "window":W,
            "allowed_sizes":[len(a) for a in idxs], "n_vars":n, "n_constraints":r,
            "old_sizes":[len(S[i]) for i in W], "new_sizes":[len(x) for x in newS],
            "old_total":old_total, "new_total":new_total, "gain":new_total-old_total,
            "new_slices":newS, "mip_gap":getattr(res,"mip_gap",None)}

def slices_of(points):
    S=[[] for _ in range(7)]
    for p in points: S[p[4]].append(tuple(p[:4]))
    return S

def build_points(S):
    return [[int(p[0]),int(p[1]),int(p[2]),int(p[3]),i] for i,s in enumerate(S) for p in s]

def save_witness(S, path, witness_id, source_note):
    pts=build_points(S)
    v=pe.verify_discrete(pts,5,methods=("kdtree","pair"))
    obj={"witness_id":witness_id,"kind":"discrete_z7","d":5,"claimed_M":len(pts),"points":pts,
         "source":{"pod":"pod2_d5_push","agent":"lq-p2-w15","method":source_note},
         "notes":"Exact slice-based optimization from seeds/d5_M367.txt"}
    Path(path).write_text(json.dumps(obj,indent=1)+"\n")
    return {"M":len(pts),"ok":v.get("ok"),"verify":v.get("reason"),"filesha":pe.sha256_file(path),"path":str(path)}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--window", type=int, default=2)
    ap.add_argument("--time", type=float, default=120.0)
    ap.add_argument("--max-iters", type=int, default=50)
    ap.add_argument("--out-prefix", default="slab")
    args=ap.parse_args()
    pts=pe.load_points_txt(str(CAMPAIGN/"seeds"/"d5_M367.txt"),5)
    S=slices_of(pts)
    cur_total=sum(len(s) for s in S)
    history=[]
    it=0
    while it < args.max_iters:
        best=None
        for start in range(7):
            r=optimize_window(S,start,args.window,time_limit=args.time)
            r2={k:v for k,v in r.items() if k!="new_slices"}
            r2["iter"]=it
            history.append(r2)
            print(f"iter {it} start {start} win {args.window}: old {r.get('old_sizes')} -> new {r.get('new_sizes')} gain {r.get('gain')} allowed {r.get('allowed_sizes')} vars {r.get('n_vars')} cons {r.get('n_constraints')} sec {r.get('sec')} status {str(r.get('status'))[:40]}", flush=True)
            if r.get("ok") and r.get("gain",0) > 0:
                if best is None or r["gain"] > best["gain"]:
                    best=r
        if best is None:
            print("no improving window at iter",it,"best total",cur_total); break
        for k,i in enumerate(best["window"]): S[i]=best["new_slices"][k]
        cur_total=sum(len(s) for s in S)
        print("APPLIED",best["window"],"gain",best["gain"],"sizes",[len(s) for s in S],"total",cur_total)
        # verify current
        v=pe.verify_discrete(build_points(S),5,methods=("kdtree","pair"))
        print(" verify current",v.get("ok"),v.get("reason"))
        if cur_total>=368 and v.get("ok"):
            save=save_witness(S, AGENT/"outputs"/f"witness_d5_M{cur_total}.json", f"pod2-w15-r2-d5-M{cur_total}-slab{args.window}",
                              f"exact {args.window}-slice window MILP coordinate ascent from d5 seed")
            print("WITNESS SAVED",save)
            break
        it+=1
    out={"window":args.window,"final_slice_sizes":[len(s) for s in S],"final_total":cur_total,"history":history}
    (AGENT/"logs"/f"{args.out_prefix}_window{args.window}_history.json").write_text(json.dumps(out,indent=1)+"\n")
    if cur_total>=367:
        save=save_witness(S, AGENT/"outputs"/f"{args.out_prefix}_final_M{cur_total}.json", f"pod2-w15-r2-d5-M{cur_total}-{args.out_prefix}",
                          f"exact {args.window}-slice window MILP coordinate ascent from d5 seed")
        print("saved final",save)

if __name__=="__main__": main()
