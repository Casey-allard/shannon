#!/usr/bin/env python3
"""p94-w2: search n21 coset spectrum R21(t) for targets lower than t*.

Modes:
  lowweight  exhaustive weights 0,1,2,3 targets in F7^7
  sa         fresh-seed multi-worker SA/ILS over target space F7^7
Fresh seeds 94xxxx.  A target t with R21(t) < R21(t*) yields F2 single-column
n30 candidate U[:,5] = -t with R_phi30 = R9 + P0 R21(0) + Ppm R21(t).
"""
from __future__ import annotations
import json, sys, time, itertools, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib94 as M
import lib91 as L
import fast18 as F
import mix94 as X

OUT = HERE.parent / "outputs"
BASE21_F = 0.9468978101679006
TSTAR = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)


def enc7(V):
    V = np.mod(np.asarray(V, dtype=np.int64), 7)
    key = V[..., 0].copy()
    p = 7
    for i in range(1, 7):
        key += V[..., i] * p
        p *= 7
    return key


class CosetEval:
    def __init__(self):
        self.Mx = X.Mix94()
        self.cache = {}
        self.evals = 0
        t0 = time.time()
        self.t0 = t0

    def R(self, t):
        t = np.asarray(t, dtype=np.int64) % 7
        k = int(enc7(t))
        v = self.cache.get(k)
        if v is not None:
            return v
        rows, wt = self.Mx.coset21(t)
        st = F.eval_D_c(rows, wt, 21, lib=self.Mx.lib)
        self.evals += 1
        out = (float(st["R_phi"]), int(len(rows)), float(st["Z"]))
        if len(self.cache) < 500000:
            self.cache[k] = out
        return out


def _lowweight_worker(args):
    wid, targets = args
    E = CosetEval()
    out = []
    for t in targets:
        r, n, z = E.R(t)
        out.append((r, n, z, enc7(t)))
    return out


def run_lowweight(workers, maxw=3):
    import multiprocessing as mp
    targets = []
    for w in range(0, maxw + 1):
        for coords in itertools.combinations(range(7), w):
            for vals in itertools.product(range(1, 7), repeat=w):
                t = np.zeros(7, dtype=np.int64)
                for c, v in zip(coords, vals):
                    t[c] = v
                targets.append(t)
    print("lowweight targets", len(targets), flush=True)
    chunks = [[] for _ in range(workers)]
    for i, t in enumerate(targets):
        chunks[i % workers].append(t)
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(workers) as pool:
        outs = pool.map(_lowweight_worker, [(w, chunks[w]) for w in range(workers)])
    vals = [x for o in outs for x in o]
    vals.sort(key=lambda x: x[0])
    rng = np.random.default_rng(0)
    res = {"mode": "exhaustive n21 coset targets weight 0..%d" % maxw,
           "seed": "deterministic 941001", "n_targets": len(vals),
           "baseline_R21": BASE21_F, "min": vals[0][0],
           "n_below_tstar": int(sum(1 for v in vals if v[0] < 0.946302473908 - 1e-11)),
           "lowest20": [{"Rphi": v[0], "size": v[1], "Z": v[2], "tcode": int(v[3])} for v in vals[:20]],
           "elapsed_s": round(time.time() - t0, 2)}
    (OUT / ("06_coset_lowweight_w%d.json" % maxw)).write_text(json.dumps(res, indent=1))
    print("lowweight min", res["min"], "below_tstar", res["n_below_tstar"],
          "sec", res["elapsed_s"], flush=True)


def _sa_worker(args):
    wid, seed, budget = args
    rng = np.random.default_rng(seed)
    E = CosetEval()
    t0 = time.time()
    cur = TSTAR.copy() if wid % 2 == 0 else rng.integers(0, 7, size=7)
    curR = E.R(cur)[0]
    best_t = cur.copy(); bestR = curR
    restarts = 0; accepted = 0; proposals = 0
    T0 = 0.002
    while time.time() - t0 < budget:
        proposals += 1
        t2 = cur.copy()
        mode = rng.random()
        if mode < 0.75:
            i = int(rng.integers(7))
            d = int(rng.integers(1, 7))
            t2[i] = (t2[i] + d) % 7
        elif mode < 0.9:
            for _ in range(2):
                i = int(rng.integers(7)); d = int(rng.integers(1, 7))
                t2[i] = (t2[i] + d) % 7
        else:
            t2 = rng.integers(0, 7, size=7)
        r = E.R(t2)[0]
        if r < bestR - 1e-11:
            bestR = r; best_t = t2.copy()
        T = T0 * max(0.05, 1.0 - (time.time() - t0) / budget)
        if r <= curR or rng.random() < math.exp(-(r - curR) / T):
            cur = t2; curR = r; accepted += 1
        if time.time() - t0 > budget * (restarts + 1) / 6.0:
            restarts += 1
            if restarts % 3 == 1:
                cur = best_t.copy(); curR = bestR
                for _ in range(int(rng.integers(1, 3))):
                    i = int(rng.integers(7)); cur[i] = (cur[i] + int(rng.integers(1, 7))) % 7
            else:
                cur = rng.integers(0, 7, size=7)
            curR = E.R(cur)[0]
            if curR < bestR - 1e-11:
                bestR = curR; best_t = cur.copy()
    return {"wid": wid, "seed": seed, "best_R": bestR,
            "best_t": [int(x) for x in best_t], "evals": E.evals,
            "accepted": accepted, "restarts": restarts,
            "elapsed": round(time.time() - t0, 2)}


def run_sa(workers, budget, seedbase):
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(workers) as pool:
        outs = pool.map(_sa_worker, [(w, seedbase + w, budget) for w in range(workers)])
    outs = sorted(outs, key=lambda o: o["best_R"])
    res = {"mode": "SA over n21 coset targets F7^7",
           "seeds": [seedbase + w for w in range(workers)], "budget_s": budget,
           "total_evals": int(sum(o["evals"] for o in outs)),
           "best_R": outs[0]["best_R"], "best_t": outs[0]["best_t"],
           "tstar_R": 0.946302473908, "baseline_R21": BASE21_F,
           "improved_on_tstar": bool(outs[0]["best_R"] < 0.946302473908 - 1e-11),
           "results": outs, "elapsed_s": round(time.time() - t0, 2)}
    (OUT / ("06_coset_sa_%d.json" % seedbase)).write_text(json.dumps(res, indent=1))
    print("coset SA evals", res["total_evals"], "best", res["best_R"],
          "t", res["best_t"], "improved_tstar", res["improved_on_tstar"],
          "sec", res["elapsed_s"], flush=True)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "lowweight"
    if mode == "lowweight":
        workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        maxw = int(sys.argv[3]) if len(sys.argv) > 3 else 3
        run_lowweight(workers, maxw)
    elif mode == "sa":
        workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        budget = float(sys.argv[3]) if len(sys.argv) > 3 else 60
        seedbase = int(sys.argv[4]) if len(sys.argv) > 4 else 941101
        run_sa(workers, budget, seedbase)
