import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

import re
import time
from collections import Counter
from itertools import product
import numpy as np
import highspy


def close_d(u, v):
    for a, b in zip(u, v):
        d = (a - b) % 7
        if d not in (0, 1, 6):
            return False
    return True


def parse_trie7_4(tokens, pos):
    tok = tokens[pos]
    if tok == ".empty":
        return [], pos + 1
    if tok == ".leaf":
        return [()], pos + 1
    assert tok == ".node", f"Unexpected token {tok}"
    pos += 1
    pts = []
    for child in range(7):
        sub, pos = parse_trie7_4(tokens, pos)
        for s in sub:
            pts.append((child,) + s)
    return pts, pos


def build_polak_schrijver_367():
    with open("/home/callard/shannon/ShannonC7/SmallPowers.lean", "r") as f:
        lines = f.readlines()
    pts = []
    for s_idx in range(7):
        start_marker = f"def ps367Slice{s_idx} : Trie7 4 :="
        st = None
        for i, ln in enumerate(lines):
            if start_marker in ln:
                st = i + 1
                break
        assert st is not None
        block = []
        for i in range(st, len(lines)):
            ln = lines[i].strip()
            if not ln or ln.startswith("--") or ln.startswith("/--") or ln.startswith("def "):
                if block:
                    break
                continue
            block.append(ln)
        tokens = re.findall(r"\.node|\.empty|\.leaf", " ".join(block))
        sub, pos = parse_trie7_4(tokens, 0)
        assert pos == len(tokens)
        for t in sub:
            pts.append((s_idx,) + t)
    assert len(pts) == 367
    return pts


def idx5(t):
    return (((t[0] * 7 + t[1]) * 7 + t[2]) * 7 + t[3]) * 7 + t[4]


def solve_d5_farkas_fast(pts, fixed_slices, max_k_list=(1, 2, 3, 4, 5)):
    t0 = time.perf_counter()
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
    print(f"\n=== d=5 Grid(7^5) Farkas LP on 367-crystal fixed_slices={sorted(fixed_slices)} (|F|={len(fixed_F)}, active={nc}) ===", flush=True)

    b_by_k = {1: 108, 2: 33, 3: 10, 4: 3, 5: 1}
    rows_by_k = {}
    for k in range(1, max(max_k_list) + 1):
        b = b_by_k[k]
        row_cols = []
        row_rhs = []
        for mask in range(1, 32):
            if mask.bit_count() != k:
                continue
            axes = [a for a in range(5) if (mask >> a) & 1]
            for st_tup in product(range(7), repeat=k):
                st = [0] * 5
                for i, ax in enumerate(axes):
                    st[ax] = st_tup[i]
                ranges = [
                    [(st[a] + d) % 7 for d in range(2)] if ((mask >> a) & 1) else list(range(7))
                    for a in range(5)
                ]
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
                    row_cols.append(cols)
                    row_rhs.append(rhs)
        rows_by_k[k] = (row_cols, row_rhs)

    for mk in max_k_list:
        t1 = time.perf_counter()
        all_cols = []
        all_rhs = []
        all_k = []
        for k in range(1, mk + 1):
            rc, rr = rows_by_k[k]
            all_cols.extend(rc)
            all_rhs.extend(rr)
            all_k.extend([k] * len(rc))
        nrows = len(all_cols)
        col_rows = [[] for _ in range(nc)]
        for ri, cs in enumerate(all_cols):
            for c in cs:
                col_rows[c].append(ri)
        starts = []
        ridx = []
        for c in range(nc):
            starts.append(len(ridx))
            ridx.extend(col_rows[c])
        nnz = len(ridx)

        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 2)
        h.setOptionValue("solver", "simplex")
        h.setOptionValue("time_limit", 12.0)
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
        dual_by_k = {k: 0.0 for k in range(1, 6)}
        for ri, dval in enumerate(rd):
            if dval > 1e-9:
                dual_by_k[all_k[ri]] += float(dval * all_rhs[ri])
        dt = time.perf_counter() - t1
        print(f"  max_k<={mk}: [{st_str}] LP={lp_val:.4f} (nnz={nnz}) | "
              f"dual_by_k={ {k: round(v, 2) for k, v in dual_by_k.items() if v > 0.01} } | t={dt:.2f}s", flush=True)


if __name__ == "__main__":
    pts = build_polak_schrijver_367()
    for ax in range(5):
        sl = [sum(1 for p in pts if p[ax] == t) for t in range(7)]
        print(f"Axis {ax} slices={sl}, bands={[sl[t]+sl[(t+1)%7] for t in range(7)]}")
    solve_d5_farkas_fast(pts, {0, 1, 2}, max_k_list=(1, 2, 3, 4, 5))
    solve_d5_farkas_fast(pts, {0, 1}, max_k_list=(1, 2, 3, 4, 5))
