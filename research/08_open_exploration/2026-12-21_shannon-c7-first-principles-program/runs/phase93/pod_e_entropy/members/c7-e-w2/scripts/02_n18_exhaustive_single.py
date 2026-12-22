#!/usr/bin/env python3
"""p93-w2: EXHAUSTIVE single-column replacement sweep around n18 baseline
K18 (rank6, n=18, D2069, hitting 117648, R_phi .8201487036600282...).

For each column j: U_j = nonzero words c in F7^6 hit by NO baseline column
other than j (exclusive coverage); any replacement vector v_j must satisfy
c.v_j in {3,4} for all c in U_j.  The feasible set over all v in F7^6 is
enumerated exactly modulo v ~ -v (58824 reps), giving 72455 candidates
(verified counts: 147,2401,4802,2,4802,42,4802,2,49,16807,1,16807,2401,
2401,147,16807,28,7).  Every such replacement keeps hitting exactly
(baseline other columns cover all words outside U_j; v_j covers U_j) and
rank 6 (a rank-deficient matrix cannot hit all nonzero words).

Each candidate evaluated by exact MITM D + C-accelerated exact float64 trie.
Fresh phase93 seed tag 930001.  Writes outputs/02_n18_single_all.json(.gz)
and 02_n18_single_summary.json.
"""
from __future__ import annotations
import json, sys, time, gzip
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L
import fast18 as F

OUT = HERE.parent / "outputs"
E = None
BASE = None


def build_lists():
    idx = np.arange(1, 7 ** 6, dtype=np.int64)
    C6 = np.empty((len(idx), 6), dtype=np.int32)
    for i in range(6):
        C6[:, i] = ((idx // 7 ** i) % 7).astype(np.int32)
    ALL = (1 << len(C6)) - 1
    nb = (len(C6) + 7) // 8

    def mask(v):
        vals = (C6 @ np.asarray(v, dtype=np.int32)) % 7
        hit = ((vals == 3) | (vals == 4)).astype(np.uint8)
        return int.from_bytes(np.packbits(hit, bitorder="little").tobytes(), "little")
    ms = [mask(L.K18[:, j]) for j in range(18)]
    reps = []
    for x in range(1, 7 ** 6):
        ds = [(x // 7 ** i) % 7 for i in range(6)]
        if next(d for d in ds if d) <= 3:
            reps.append(ds)
    REPS = np.array(reps, dtype=np.int32)
    lists = []
    for j in range(18):
        o = 0
        for k in range(18):
            if k != j:
                o |= ms[k]
        U = ALL & ~o
        bits = np.unpackbits(np.frombuffer(int(U).to_bytes(nb, "little"), dtype=np.uint8),
                             bitorder="little")[:len(C6)]
        uj = C6[bits.astype(bool)].astype(np.int32)
        if len(uj) == 0:
            li = np.arange(len(REPS), dtype=np.int32)
        else:
            vals = (REPS @ uj.T) % 7
            ok = ((vals == 3) | (vals == 4)).all(axis=1)
            li = np.nonzero(ok)[0].astype(np.int32)
        lists.append(li)
    return C6, REPS, ms, lists


def init():
    global E, BASE
    E = F.Fast18C()
    BASE = E.eval_K(L.K18)["R_phi"]


def work(task):
    j, rlist = task
    out = []
    for ri in rlist:
        v = REPS[ri]
        K = K0.copy()
        K[:, j] = v
        r = E.eval_K(K)
        out.append((int(j), int(ri), float(r["R_phi"]), float(r["R2"]),
                    int(r["D_size"]), int(np.count_nonzero(v))))
    return out


K0 = None
REPS = None


def main():
    global K0, REPS
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    t0 = time.time()
    C6, REPS0, ms, lists = build_lists()
    REPS = REPS0
    K0 = L.K18.copy()
    sizes = [len(x) for x in lists]
    total = sum(sizes)
    print("feasible single-column replacement counts", sizes, "total", total,
          "build_sec", round(time.time() - t0, 2), flush=True)
    # chunk tasks: split each column list into chunks of ~120
    tasks = []
    for j in range(18):
        li = lists[j]
        for s in range(0, len(li), 120):
            tasks.append((j, li[s:s + 120].tolist()))
    with mp.get_context("fork").Pool(nproc, initializer=init) as pool:
        res_lists = pool.map(work, tasks, chunksize=1)
    rows = [x for chunk in res_lists for x in chunk]
    dt = time.time() - t0
    base = None
    # baseline via same evaluator
    B = F.Fast18C()
    base = B.eval_K(L.K18)
    bref = float(base["R_phi"])
    arr = np.array([(r[2], r[3], r[4]) for r in rows], dtype=np.float64)
    order = np.argsort(arr[:, 0])
    below = [rows[i] for i in order if rows[i][2] < bref - 1e-10]
    ties = [rows[i] for i in order if abs(rows[i][2] - bref) <= 1e-10]
    top = [{"j": rows[i][0], "rep": rows[i][1], "v": REPS[rows[i][1]].tolist(),
            "R_phi": rows[i][2], "R2": rows[i][3], "D": rows[i][4],
            "delta": rows[i][2] - bref} for i in order[:60]]
    summ = {
        "experiment": "EXHAUSTIVE n18 single-column replacements from baseline",
        "seed_tag": 930001,
        "n_columns": 18,
        "feasible_counts": sizes,
        "candidates_total": total,
        "candidates_evaluated": len(rows),
        "baseline_R_phi_fast": bref,
        "baseline_R2_fast": float(base["R2"]),
        "n_strictly_below_1e-10": len(below),
        "n_float_ties_1e-10": len(ties),
        "best": top[0],
        "top60": top,
        "below": [{"j": r[0], "rep": r[1], "v": REPS[r[1]].tolist(), "R_phi": r[2],
                   "R2": r[3], "D": r[4]} for r in below[:50]],
        "min_D": int(np.min(arr[:, 2])),
        "max_D": int(np.max(arr[:, 2])),
        "hist_D_top": {str(int(k)): int(c) for k, c in
                       zip(*np.unique(arr[:, 2], return_counts=True))} if len(arr) < 100000 else {},
        "seconds": round(dt, 2),
        "workers": nproc,
    }
    with open(OUT / "02_n18_single_summary.json", "w") as f:
        json.dump(summ, f, indent=1)
    with gzip.open(OUT / "02_n18_single_all.json.gz", "wt") as f:
        json.dump([{"j": r[0], "rep": r[1], "R_phi": r[2], "R2": r[3], "D": r[4]}
                   for r in rows], f)
    print("DONE total", total, "below", len(below), "ties", len(ties),
          "best", top[0], "seconds", summ["seconds"], flush=True)


if __name__ == "__main__":
    main()
