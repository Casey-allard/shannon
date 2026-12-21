#!/usr/bin/env python3
"""Exact MIS in each single-slice allowed region for the d5 seed, and 1-slice coordinate ascent."""
import importlib.util, json, sys, time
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
    diff = np.abs(coords4 - coords4[i])
    cyc = np.minimum(diff, 7 - diff)
    return (cyc <= 1).all(axis=1)
CONF = [mask_from_bool(confusable_mask_idx(i)) for i in range(2401)]
ALL = (1 << 2401) - 1
def vid(p): return p[0]*343+p[1]*49+p[2]*7+p[3]

def mis_on_mask(allow_mask):
    idx = [i for i in range(2401) if (allow_mask >> i) & 1]
    n = len(idx)
    pos = {v:k for k,v in enumerate(idx)}
    rows=[]; cols=[]; data=[]; r=0
    # edges within allowed: only i<j
    for k, v in enumerate(idx):
        m = CONF[v] & allow_mask
        # extract bits > v
        m2 = m & ~((1 << (v+1)) - 1)
        while m2:
            lsb = m2 & -m2
            w = lsb.bit_length()-1
            rows.append(r); cols.append(k); data.append(1.0)
            rows.append(r); cols.append(pos[w]); data.append(1.0)
            r += 1
            m2 ^= lsb
    A = coo_matrix((data,(rows,cols)), shape=(r,n)).tocsr()
    cons = [LinearConstraint(A, -np.inf, np.ones(r))] if r>0 else []
    c = -np.ones(n)
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0,1), constraints=cons,
               options={"time_limit": 60.0, "mip_rel_gap": 0.0})
    if res.x is None:
        return {"ok": False, "n_allowed": n, "status": res.message}
    chosen = [idx[k] for k in range(n) if res.x[k] > 0.5]
    return {"ok": True, "n_allowed": n, "size": len(chosen),
            "chosen_vertices": chosen, "status": res.message, "fun": -res.fun if res.fun is not None else None}

def slices_of(points):
    S=[[] for _ in range(7)]
    for p in points: S[p[4]].append(tuple(p[:4]))
    return S

def build_points(S):
    pts=[]
    for i,s in enumerate(S):
        for p in s: pts.append([int(p[0]),int(p[1]),int(p[2]),int(p[3]),i])
    return pts

def allowed_masks(S):
    out=[]
    for i in range(7):
        forb=0
        for p in S[(i-1)%7]+S[(i+1)%7]:
            forb |= CONF[vid(p)]
        out.append(ALL & ~forb)
    return out

def main():
    pts = pe.load_points_txt(str(CAMPAIGN / "seeds" / "d5_M367.txt"), 5)
    S = slices_of(pts)
    print("seed sizes", [len(s) for s in S], "total", sum(len(s) for s in S))
    allow = allowed_masks(S)
    results=[]
    for i in range(7):
        t0=time.time()
        r = mis_on_mask(allow[i])
        r["slice"] = i; r["current_size"] = len(S[i]); r["seconds"]=round(time.time()-t0,3)
        if r.get("ok"):
            r["gain"] = r["size"] - len(S[i])
        print("slice",i,"allowed",r["n_allowed"],"current",len(S[i]),"MIS",r.get("size"),"gain",r.get("gain"),"sec",r["seconds"],"status",r.get("status","")[:60])
        results.append(r)
    out={"slice_sizes":[len(s) for s in S], "results":results}
    (AGENT/"logs"/"slice_mis_results.json").write_text(json.dumps(out,indent=1)+"\n")
    if any(r.get("gain",0)>0 for r in results):
        print("LOCAL IMPROVEMENT EXISTS -> coordinate ascent")
        # Apply best single slice improvement repeatedly
        cur_S=[list(s) for s in S]
        for it in range(20):
            am=allowed_masks(cur_S)
            best=None
            for i in range(7):
                r=mis_on_mask(am[i])
                if r.get("ok") and r["size"] > len(cur_S[i]):
                    if best is None or r["size"]-len(cur_S[i]) > best[0]:
                        best=(r["size"]-len(cur_S[i]), i, [tuple(coords4[k].tolist()) for k in r["chosen_vertices"]])
            if best is None:
                print("no single-slice improvement at iter",it,"total",sum(len(s) for s in cur_S)); break
            gain,i,newS=best
            cur_S[i]=newS
            tot=sum(len(s) for s in cur_S)
            print("iter",it,"replace slice",i,"gain",gain,"new sizes",[len(s) for s in cur_S],"total",tot)
            np_pts=build_points(cur_S)
            v=pe.verify_discrete(np_pts,5,methods=("kdtree","pair"))
            print(" verify",v.get("ok"),v.get("reason"))
            if v.get("ok"):
                (AGENT/"outputs"/f"coordinate_ascent_iter{it}_M{tot}.json").write_text(json.dumps({"d":5,"M":tot,"points":np_pts},indent=1)+"\n")
            if tot>=368:
                break
        # save final
        np_pts=build_points(cur_S)
        (AGENT/"outputs"/"coordinate_ascent_final.json").write_text(json.dumps({"d":5,"M":sum(len(s) for s in cur_S),"slice_sizes":[len(s) for s in cur_S],"points":np_pts},indent=1)+"\n")

if __name__=="__main__": main()
