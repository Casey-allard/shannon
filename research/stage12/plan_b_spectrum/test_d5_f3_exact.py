import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

import time
from itertools import product
import numpy as np
import highspy
from test_d5_monodromy_and_farkas import build_polak_schrijver_367, idx5

def run_exact_f3_tubes():
    pts = build_polak_schrijver_367()
    fixed_slices = {0, 1, 2}
    fixed_F = [p for p in pts if p[0] in fixed_slices]
    fixed_set = set(fixed_F)
    forb = np.zeros(16807, dtype=bool)
    for p in fixed_F:
        for d0, d1, d2, d3, d4 in product((-1, 0, 1), repeat=5):
            u = ((p[0] + d0) % 7, (p[1] + d1) % 7, (p[2] + d2) % 7, (p[3] + d3) % 7, (p[4] + d4) % 7)
            forb[idx5(u)] = True
    active = np.flatnonzero(~forb)
    act_map = np.full(16807, -1, dtype=np.int32)
    act_map[active] = np.arange(len(active), dtype=np.int32)
    nc = len(active)
    print(f"F_3 active={nc}, |F|={len(fixed_F)}", flush=True)

    # Test (A): k in {1, 4, 5} (axis-0 tubes + all tubes + 32-boxes + 4D bands)
    # Test (B): full k in {1, 2, 3, 4, 5} with IPM (threads=2) on F_3 ONLY
    b_by_k = {1: 108, 2: 33, 3: 10, 4: 3, 5: 1}
    rows_by_k = {}
    for k in (1, 2, 3, 4, 5):
        b = b_by_k[k]
        rc, rr = [], []
        for mask in range(1, 32):
            if mask.bit_count() != k:
                continue
            axes = [a for a in range(5) if (mask >> a) & 1]
            for st_tup in product(range(7), repeat=k):
                st = [0] * 5
                for i, ax in enumerate(axes):
                    st[ax] = st_tup[i]
                ranges = [[(st[a] + d) % 7 for d in range(2)] if ((mask >> a) & 1) else list(range(7)) for a in range(5)]
                cols = []
                rhs = b
                for t in product(*ranges):
                    if t in fixed_set:
                        rhs -= 1
                    else:
                        ac = int(act_map[idx5(t)])
                        if ac >= 0:
                            cols.append(ac)
                if cols:
                    rc.append(cols)
                    rr.append(rhs)
        rows_by_k[k] = (rc, rr)

    for label, ks, solver in [
        ("k={1,4,5} ipm", (1, 4, 5), "ipm"),
        ("k={1,2,3,4,5} ipm", (1, 2, 3, 4, 5), "ipm"),
    ]:
        t0 = time.perf_counter()
        all_cols, all_rhs, all_k = [], [], []
        for k in ks:
            rc, rr = rows_by_k[k]
            all_cols.extend(rc)
            all_rhs.extend(rr)
            all_k.extend([k] * len(rc))
        nrows = len(all_cols)
        col_rows = [[] for _ in range(nc)]
        for ri, cs in enumerate(all_cols):
            for c in cs:
                col_rows[c].append(ri)
        starts, ridx = [], []
        for c in range(nc):
            starts.append(len(ridx))
            ridx.extend(col_rows[c])
        nnz = len(ridx)
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 2)
        h.setOptionValue("solver", solver)
        h.setOptionValue("time_limit", 45.0)
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        inf = highspy.kHighsInf
        h.addRows(nrows, np.full(nrows, -inf), np.array(all_rhs, dtype=np.float64), 0,
                  np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.array([], dtype=np.float64))
        h.addCols(nc, np.ones(nc, dtype=np.float64), np.zeros(nc, dtype=np.float64), np.ones(nc, dtype=np.float64),
                  nnz, np.array(starts, dtype=np.int32), np.array(ridx, dtype=np.int32), np.ones(nnz, dtype=np.float64))
        h.run()
        st_str = h.modelStatusToString(h.getModelStatus())
        sol = h.getSolution()
        lp_val = len(fixed_F) + float(np.sum(sol.col_value))
        rd = np.maximum(0.0, np.array(sol.row_dual, dtype=np.float64))
        dual_by_k = {k: 0.0 for k in ks}
        for ri, dval in enumerate(rd):
            if dval > 1e-9:
                dual_by_k[all_k[ri]] += float(dval * all_rhs[ri])
        print(f"[{label}] [{st_str}] LP={lp_val:.4f} dual_by_k={ {k: round(v,2) for k,v in dual_by_k.items()} } t={time.perf_counter()-t0:.2f}s", flush=True)

if __name__ == "__main__":
    run_exact_f3_tubes()
