#!/usr/bin/env python3
"""p93-w2: deep direct n27 F1/F2 mixing searches (C-accelerated exact).
Modes:
  f1rand    : random sparse/dense W (3x18) F1 mixing
  f1sa      : SA/ILS over W entries/columns
  f1single  : exhaustive single-column W (18 cols x 171 nonzero reps mod +-)
  f2rand    : random sparse/dense U (6x9) F2 mixing
  f2sa      : SA/ILS over U entries/columns
  f2single1 : exhaustive single-column U with u hamming weight 1
Fresh seeds 930701+.  Candidates keep rank9 + hitting by theorem; any strict
lower candidate is exact-validated separately (hitting_scan, D MITM,
Decimal180).
"""
from __future__ import annotations
import json, sys, time, heapq
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L
import fast18 as F
import mix93 as MX


def reps_nonzero_F7(k):
    out = []
    for x in range(1, 7 ** k):
        ds = [(x // 7 ** i) % 7 for i in range(k)]
        if next(d for d in ds if d) <= 3:
            out.append(x)
    return out


REPS_3_CODES = None
REPS_3 = None
REPS_6 = None
ALL6 = None


def build_globals():
    global REPS_3_CODES, REPS_3, REPS_6, ALL6
    if REPS_3 is not None:
        return
    REPS_3_CODES = reps_nonzero_F7(3)
    REPS_3 = np.array([[(x // 7 ** i) % 7 for i in range(3)] for x in REPS_3_CODES],
                      dtype=np.int64)
    allv = np.array([[x // 7 ** i % 7 for i in range(6)] for x in range(7 ** 6)],
                    dtype=np.int64)
    key = L.encode_mod7(allv)
    neg = L.encode_mod7((-allv) % 7)
    keep = key <= neg
    REPS_6 = allv[keep]
    ALL6 = allv


def eval_candidate(M, kind, W, U, order=None):
    if kind == "f1":
        return M.eval_F1(W, order=order)
    else:
        return M.eval_F2(U, order=order)


def worker(args):
    wid, mode, seed, budget, tag, rpath, cfg = args
    build_globals()
    M = MX.Mix93()
    rng = np.random.default_rng(seed)
    t0 = time.time()
    base = M.eval_F1(np.zeros((3, 18), dtype=np.int64))
    bref = float(base["R_phi"])
    stats = {"mode": mode, "worker": wid, "seed": seed, "evals": 0,
             "below": 0, "ties": 0, "restarts": 0, "accepted": 0,
             "best_R": bref, "best": None, "base_R": bref}
    top = []
    best_kind = "f1"
    best_mat = None

    def consider(kind, mat, r, extra):
        stats["evals"] += 1
        R = float(r["R_phi"])
        rec = {"kind": kind, "R_phi": R, "R2": float(r["R2"]),
               "R_J": float(r["R_J"]), "R_full": float(r["R_full"]),
               "Z": float(r["Z"]), "D": int(r["D_size"]), "delta": R - bref}
        rec.update(extra)
        if R < bref - 1e-10:
            stats["below"] += 1
        elif abs(R - bref) <= 1e-10:
            stats["ties"] += 1
        if R < bref + 0.02:
            rec["mat"] = np.asarray(mat, dtype=np.int64).tolist()
        if len(top) < 25:
            heapq.heappush(top, (R, json.dumps(rec)))
        elif R < top[-1][0]:
            heapq.heapreplace(top, (R, json.dumps(rec)))
        if R < stats["best_R"] - 1e-11:
            stats["best_R"] = R
            stats["best"] = rec
            stats["best"]["mat"] = np.asarray(mat, dtype=np.int64).tolist()
            stats["best_kind"] = kind
        return R

    last = time.time()
    if mode == "f1single":
        # exhaustive single-column W, 171 reps each column (task split)
        tasks = [(j, rc) for j in range(18) for rc in REPS_3_CODES]
        # distribute by worker
        mytasks = tasks[wid::cfg.get("nworkers", 1)]
        for j, rc in mytasks:
            if time.time() - t0 > budget:
                break
            w = np.array([(rc // 7 ** i) % 7 for i in range(3)], dtype=np.int64)
            W = np.zeros((3, 18), dtype=np.int64)
            W[:, j] = w
            r = M.eval_F1(W)
            consider("f1", W, r, {"j": int(j), "w": w.tolist()})
            if time.time() - last > 10:
                last = time.time()
                with open(rpath, "w") as f:
                    json.dump({**stats, "top": [json.loads(x[1]) for x in sorted(top)],
                               "done": False}, f)
        stats["done"] = True
    elif mode == "f2single1":
        tasks = []
        for j in range(9):
            for i in range(6):
                for a in (1, 2, 3):
                    u = np.zeros(6, dtype=np.int64); u[i] = a
                    tasks.append((j, u))
        mytasks = tasks[wid::cfg.get("nworkers", 1)]
        for j, u in mytasks:
            if time.time() - t0 > budget:
                break
            U = np.zeros((6, 9), dtype=np.int64)
            U[:, j] = u
            r = M.eval_F2(U)
            consider("f2", U, r, {"j": int(j), "u": u.tolist()})
            if time.time() - last > 10:
                last = time.time()
                with open(rpath, "w") as f:
                    json.dump({**stats, "top": [json.loads(x[1]) for x in sorted(top)],
                               "done": False}, f)
        stats["done"] = True
    elif mode == "f1rand":
        while time.time() - t0 < budget:
            W = np.zeros((3, 18), dtype=np.int64)
            k = int(rng.integers(1, 8))
            cols = rng.choice(18, size=k, replace=False)
            for j in cols:
                if rng.random() < 0.7:
                    W[:, int(j)] = REPS_3[int(rng.integers(len(REPS_3)))]
                else:
                    W[:, int(j)] = rng.integers(0, 7, size=3)
            r = M.eval_F1(W)
            consider("f1", W, r, {})
            if time.time() - last > 10:
                last = time.time()
                with open(rpath, "w") as f:
                    json.dump({**stats, "top": [json.loads(x[1]) for x in sorted(top)],
                               "done": False}, f)
        stats["done"] = True
    elif mode == "f2rand":
        while time.time() - t0 < budget:
            U = np.zeros((6, 9), dtype=np.int64)
            k = int(rng.integers(1, 5))
            cols = rng.choice(9, size=k, replace=False)
            for j in cols:
                if rng.random() < 0.7:
                    U[:, int(j)] = REPS_6[int(rng.integers(len(REPS_6)))]
                else:
                    U[:, int(j)] = rng.integers(0, 7, size=6)
            r = M.eval_F2(U)
            consider("f2", U, r, {})
            if time.time() - last > 10:
                last = time.time()
                with open(rpath, "w") as f:
                    json.dump({**stats, "top": [json.loads(x[1]) for x in sorted(top)],
                               "done": False}, f)
        stats["done"] = True
    elif mode in ("f1sa", "f2sa"):
        isf1 = mode == "f1sa"
        T0 = cfg.get("T0", 0.05)
        Tend = cfg.get("Tend", 0.001)
        cyc_steps = cfg.get("steps", 400)
        while time.time() - t0 < budget:
            stats["restarts"] += 1
            u = rng.random()
            if isf1:
                if u < 0.5:
                    W = np.zeros((3, 18), dtype=np.int64)
                elif u < 0.8:
                    W = np.zeros((3, 18), dtype=np.int64)
                    for j in rng.choice(18, size=int(rng.integers(1, 4)), replace=False):
                        W[:, int(j)] = REPS_3[int(rng.integers(len(REPS_3)))]
                else:
                    W = np.array(stats["best"]["mat"], dtype=np.int64) if stats.get("best") else np.zeros((3, 18), dtype=np.int64)
                Rcur = float(M.eval_F1(W)["R_phi"])
                mat = W
            else:
                if u < 0.5:
                    U = np.zeros((6, 9), dtype=np.int64)
                elif u < 0.8:
                    U = np.zeros((6, 9), dtype=np.int64)
                    for j in rng.choice(9, size=int(rng.integers(1, 4)), replace=False):
                        U[:, int(j)] = REPS_6[int(rng.integers(len(REPS_6)))]
                else:
                    U = np.array(stats["best"]["mat"], dtype=np.int64) if stats.get("best") else np.zeros((6, 9), dtype=np.int64)
                Rcur = float(M.eval_F2(U)["R_phi"])
                mat = U
            stats["evals"] += 1
            for step in range(cyc_steps):
                if time.time() - t0 >= budget:
                    break
                T = T0 * (Tend / T0) ** (step / max(1, cyc_steps - 1))
                p2 = mat.copy()
                if isf1:
                    mv = rng.random()
                    if mv < 0.6:
                        j = int(rng.integers(18))
                        if rng.random() < 0.12:
                            p2[:, j] = 0
                        elif rng.random() < 0.7:
                            p2[:, j] = REPS_3[int(rng.integers(len(REPS_3)))]
                        else:
                            p2[:, j] = rng.integers(0, 7, size=3)
                    elif mv < 0.9:
                        r = int(rng.integers(3)); j = int(rng.integers(18))
                        p2[r, j] = int(rng.integers(0, 7))
                    else:
                        for j in rng.choice(18, size=2, replace=False):
                            p2[:, int(j)] = rng.integers(0, 7, size=3)
                    r = M.eval_F1(p2)
                else:
                    mv = rng.random()
                    if mv < 0.6:
                        j = int(rng.integers(9))
                        if rng.random() < 0.12:
                            p2[:, j] = 0
                        elif rng.random() < 0.5:
                            p2[:, j] = REPS_6[int(rng.integers(len(REPS_6)))]
                        else:
                            # sparse random column
                            col = np.zeros(6, dtype=np.int64)
                            kk = int(rng.integers(1, 4))
                            for rr in rng.choice(6, size=kk, replace=False):
                                col[int(rr)] = int(rng.integers(1, 7))
                            p2[:, j] = col
                    elif mv < 0.9:
                        r = int(rng.integers(6)); j = int(rng.integers(9))
                        p2[r, j] = (p2[r, j] + int(rng.integers(1, 7))) % 7
                    else:
                        for j in rng.choice(9, size=2, replace=False):
                            p2[:, int(j)] = rng.integers(0, 7, size=6)
                    r = M.eval_F2(p2)
                Rp = consider("f1" if isf1 else "f2", p2, r, {})
                dR = Rp - Rcur
                if dR <= 0 or rng.random() < np.exp(-dR / max(T, 1e-12)):
                    mat, Rcur = p2, Rp
                    stats["accepted"] += 1
                if time.time() - last > 10:
                    last = time.time()
                    with open(rpath, "w") as f:
                        json.dump({**stats, "top": [json.loads(x[1]) for x in sorted(top)],
                                   "done": False}, f)
        stats["done"] = True
    else:
        raise ValueError(mode)
    stats["top"] = [json.loads(x[1]) for x in sorted(top)]
    stats["elapsed"] = round(time.time() - t0, 2)
    stats["tag"] = tag
    with open(rpath, "w") as f:
        json.dump(stats, f, indent=1)
    return {k: stats.get(k) for k in ("mode", "worker", "seed", "evals", "below", "ties",
                                      "restarts", "accepted", "best_R", "elapsed", "done")} | \
        {"best": stats.get("best")}


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "f1rand"
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 150.0
    seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 930701
    tag = sys.argv[5] if len(sys.argv) > 5 else mode
    cfg = json.loads(sys.argv[6]) if len(sys.argv) > 6 else {}
    cfg["nworkers"] = nproc
    build_globals()
    M = MX.Mix93()
    base = float(M.eval_F1(np.zeros((3, 18), dtype=np.int64))["R_phi"])
    t0 = time.time()
    print("n27 mix", mode, "tag", tag, "seed0", seed0, "workers", nproc,
          "budget", budget, "base", repr(base), "cfg", cfg, flush=True)
    tasks = [(w, mode, seed0 + 17 * w, budget, tag,
              str(HERE.parent / "outputs" / f"06_mix_{tag}_w{w}.json"), cfg)
             for w in range(nproc)]
    with mp.get_context("fork").Pool(nproc) as pool:
        res = pool.map(worker, tasks)
    summ = {"experiment": "n27 direct F1/F2 mixing deep (fresh phase93 seeds)",
            "mode": mode, "tag": tag, "seed0": seed0, "workers": nproc,
            "budget": budget, "base_R": base,
            "total_evals": sum(r["evals"] for r in res),
            "total_below": sum(r["below"] for r in res),
            "total_ties": sum(r["ties"] for r in res),
            "total_accepted": sum(r.get("accepted") or 0 for r in res),
            "total_restarts": sum(r.get("restarts") or 0 for r in res),
            "best_R": min(r["best_R"] for r in res),
            "workers_results": [{k: r[k] for k in ("mode", "worker", "seed", "evals",
                                                   "below", "ties", "restarts", "accepted",
                                                   "best_R", "elapsed", "done")} for r in res],
            "best": min(res, key=lambda r: r["best_R"])["best"],
            "seconds": round(time.time() - t0, 2)}
    summ["improved"] = bool(summ["best_R"] < base - 1e-10)
    with open(HERE.parent / "outputs" / f"06_mix_{tag}_summary.json", "w") as f:
        json.dump(summ, f, indent=1)
    print("DONE", mode, {k: summ[k] for k in ("total_evals", "total_below", "total_ties",
                                              "total_accepted", "total_restarts", "best_R",
                                              "improved", "seconds")}, flush=True)


if __name__ == "__main__":
    main()
