"""Exact/limited-time MIS on a band of coordinate layers of Z7^6.

Free all vertices with x_j in VALUES (a subset of Z7); freeze the seed's points
with x_j not in VALUES.  Candidate vertices = free-layer vertices not blocked by
frozen points.  Solve max independent set on the candidate graph with
SciPy/HiGHS MILP.

Usage: band_milp.py <coord> <comma values> [time_limit=120] [mip_rel_gap=0.0] [tag]
"""
import itertools, json, os, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
import common

OFFS = np.array(list(itertools.product((-1,0,1), repeat=6)), dtype=np.int64)

def candidate_graph(C):
    n = len(C); ii=[]; jj=[]
    for i in range(n):
        d = np.abs(C[i]-C); dc = np.minimum(d, 7-d)
        conflict = np.all(dc <= 1, axis=1)
        conflict[:i+1] = False
        js = np.nonzero(conflict)[0]
        if len(js):
            ii.extend([i]*len(js)); jj.extend(js.tolist())
    return np.array(ii,dtype=np.int64), np.array(jj,dtype=np.int64)

def solve_mis(n, ii, jj, time_limit=120.0, mip_rel_gap=0.0):
    rows = np.arange(len(ii))
    A = coo_matrix((np.ones(2*len(ii)), (np.concatenate([rows,rows]),
                   np.concatenate([ii,jj]))), shape=(len(ii),n)).tocsr()
    t0=time.time()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0,1),
               constraints=LinearConstraint(A, -np.inf, 1.0),
               options={"time_limit": time_limit, "presolve": True,
                        "mip_rel_gap": mip_rel_gap})
    dt = time.time()-t0
    if res.x is None:
        return None, None, {"status": int(res.status), "message": str(res.message), "time": dt}
    sel = np.nonzero(res.x > 0.5)[0]
    info = {"status": int(res.status), "message": str(res.message),
            "fun": float(res.fun), "dual_bound": getattr(res, "mip_dual_bound", None),
            "gap": getattr(res, "mip_gap", None), "nodes": getattr(res,"mip_node_count",None),
            "time": dt}
    return int(round(-res.fun)), sel.tolist(), info

def run(coord, values, tlim=120.0, gap=0.0, tag=None, seed_pts=None):
    pts = common.load_seed(6) if seed_pts is None else seed_pts
    count = np.zeros((7,)*6, dtype=np.int16)
    allpos = (pts[:,None,:] + OFFS[None,:,:]) % 7
    flat = np.ravel_multi_index(tuple(allpos.reshape(-1,6).T), (7,)*6)
    np.add.at(count.reshape(-1), flat, 1)
    vm = np.isin(pts[:,coord], values)
    cpts = pts[vm]; cur = int(vm.sum())
    if len(cpts):
        pos=(cpts[:,None,:]+OFFS[None,:,:])%7
        fl=np.ravel_multi_index(tuple(pos.reshape(-1,6).T),(7,)*6)
        np.add.at(count.reshape(-1),fl,-1)
    idx=[np.array(values) if k==coord else np.arange(7) for k in range(6)]
    sub=count[np.ix_(*idx)]
    cand=np.argwhere(sub==0).astype(np.int64)
    # cand columns are sorted remaining axes
    rest=[k for k in range(6) if k!=coord]
    ii,jj = candidate_graph(cand)
    opt, sel, info = solve_mis(len(cand), ii, jj, time_limit=tlim, mip_rel_gap=gap)
    rec={"coord":coord,"values":values,"cur":cur,"cand":int(len(cand)),"edges":int(len(ii)),
         "opt":opt,"info":info}
    frozen = pts[~vm]
    if opt is not None:
        rec["band_new"] = opt
        rec["full_M"] = int(len(frozen)+opt)
        if opt > cur:
            selarr = cand[sel]
            newpts=[]
            for row in selarr:
                p=[0]*6
                for k,ax in enumerate(rest): p[ax]=int(row[k])
                # coord value: recover from cand? cand lacks coord value; need layer label
                newpts.append(p)
            # We must recover coord values: candidate rows were generated from sub array
            # over ascending (coord values in given order, rest axes). Recompute labels:
            # Build full candidate list with coord labels from sub indices.
            # (Redo below cleanly.)
    # Rebuild candidate coords with labels if improvement possible
    return rec, None

if __name__ == "__main__":
    coord=int(sys.argv[1]); values=[int(x) for x in sys.argv[2].split(",")]
    tlim=float(sys.argv[3]) if len(sys.argv)>3 else 120.0
    gap=float(sys.argv[4]) if len(sys.argv)>4 else 0.0
    tag=sys.argv[5] if len(sys.argv)>5 else f"c{coord}_v{'_'.join(map(str,values))}"
    pts=common.load_seed(6)
    count=np.zeros((7,)*6,dtype=np.int16)
    allpos=(pts[:,None,:]+OFFS[None,:,:])%7
    flat=np.ravel_multi_index(tuple(allpos.reshape(-1,6).T),(7,)*6)
    np.add.at(count.reshape(-1),flat,1)
    vm=np.isin(pts[:,coord],values); cpts=pts[vm]; cur=int(vm.sum())
    if len(cpts):
        pos=(cpts[:,None,:]+OFFS[None,:,:])%7
        fl=np.ravel_multi_index(tuple(pos.reshape(-1,6).T),(7,)*6)
        np.add.at(count.reshape(-1),fl,-1)
    # enumerate labels: coord value in values, other coords 0..6
    lab=[]
    for cv in values:
        for rest in itertools.product(range(7), repeat=5):
            lab.append((cv,)+rest)
    # rebuild in same lex order as sub array (coord axis first, then others ascending)
    sub=count[np.ix_(*([np.array(values)]+[np.arange(7)]*5))]  # careful coord is first in idx? no
    # Use explicit full index arrays to keep a deterministic 1:1 order
    # Enumerate all 6-tuples with x_coord in values in lexicographic order:
    cand_full=[]
    rest=[k for k in range(6) if k!=coord]
    for cv in values:
        for rest_tuple in itertools.product(range(7), repeat=5):
            p=[0]*6; p[coord]=cv
            for k,ax in enumerate(rest): p[ax]=rest_tuple[k]
            if count[tuple(p)]==0:
                cand_full.append(p)
    cand_full=np.array(cand_full,dtype=np.int64)
    cand=cand_full[:,rest]
    print(f"coord {coord} values {values}: cur {cur} cand {len(cand)}", flush=True)
    ii,jj=candidate_graph(cand)
    print(f"edges {len(ii)}", flush=True)
    opt,sel,info=solve_mis(len(cand),ii,jj,time_limit=tlim,mip_rel_gap=gap)
    rec={"coord":coord,"values":values,"cur":cur,"cand":int(len(cand)),"edges":int(len(ii)),
         "opt":opt,"info":info}
    print("RESULT", json.dumps(rec, default=str), flush=True)
    if opt is not None and opt>cur:
        newpts=cand_full[sel]
        full=np.vstack([pts[~vm],newpts])
        v=common.verify_two_methods(full.tolist(),6)
        assert v["both_ok"]
        rec["full_M"]=int(len(full)); rec["sha256"]=v["sha256"]
        print("*** IMPROVEMENT full M",len(full),"sha",v["sha256"][:16],flush=True)
        np.savetxt(os.path.join(common.ROOT,"output",f"band_{tag}_M{len(full)}.txt"),full,fmt="%d")
        # also save witness json through common later in a separate finalizer
    elif opt is not None:
        print("no improvement; band optimum equals current",flush=True)
    with open(os.path.join(common.ROOT,"output",f"band_{tag}.json"),"w") as f:
        json.dump(rec,f,indent=1,default=str)
