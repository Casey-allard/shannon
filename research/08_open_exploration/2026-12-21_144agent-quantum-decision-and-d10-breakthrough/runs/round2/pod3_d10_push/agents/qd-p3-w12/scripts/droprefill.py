#!/usr/bin/env python3
"""Drop-and-refill SA for maximizing private-neighbour count t of d=5 M=367
codes.  From a size-367 independent set I: pick r selected points R, remove
them (temporary size 367-r), then add r vertices one at a time from the
addable pool (f==0), greedy maximising the private-neighbour count t at each
addition (with optional Boltzmann noise); restore size 367.  Accept the new
code by Metropolis on t.

This explores codes not reachable by slides alone.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from tsa import State, decode, encode, NIDX, COORDS, N, Q, AG  # noqa: E402


def add_deltas(st: State, pool: np.ndarray) -> np.ndarray:
    """Exact delta t for adding each vertex of pool (all f[pool]==0)."""
    vals = st.f[NIDX[pool]]  # (P,243) int16 (copy via fancy indexing)
    zeros = (vals == 0).sum(axis=1)
    ones = (vals == 1).sum(axis=1)
    return zeros - ones - 1


def grow_back(st: State, r: int, rng, tau: float = 0.0) -> bool:
    """Add r vertices greedily (Boltzmann if tau>0). Returns success."""
    for _ in range(r):
        pool = np.flatnonzero(st.f == 0)
        if len(pool) == 0:
            return False
        d = add_deltas(st, pool)
        mx = int(d.max())
        if tau <= 0:
            best = pool[d == mx]
            pick = int(rng.choice(best))
        else:
            w = np.exp((d - mx) / max(tau, 1e-6))
            w = w / w.sum()
            pick = int(rng.choice(pool, p=w))
        st.add(pick)
    st.refresh()
    return True


def choose_drop(st: State, r: int, rng, cluster_prob: float) -> np.ndarray:
    flat = st.flat
    if cluster_prob > 0 and rng.random() < cluster_prob and r > 1:
        base = int(flat[rng.integers(len(flat))])
        cb = COORDS[base].astype(np.int64)
        d = np.abs(COORDS[flat].astype(np.int64) - cb)
        d = np.minimum(d, Q - d)
        dmax = d.max(axis=1)
        for rad in (2, 3, 4):
            cand = flat[dmax <= rad]
            if len(cand) >= r:
                return rng.choice(cand, size=r, replace=False)
        return rng.choice(flat, size=r, replace=False)
    return rng.choice(flat, size=r, replace=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start-json", required=True, help="json with 'best_points' or 'points'")
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--r-min", type=int, default=2)
    ap.add_argument("--r-max", type=int, default=6)
    ap.add_argument("--cluster-prob", type=float, default=0.7)
    ap.add_argument("--T-hi", type=float, default=1.5)
    ap.add_argument("--T-lo", type=float, default=0.05)
    ap.add_argument("--cycle", type=float, default=800.0)
    ap.add_argument("--tau", type=float, default=0.0, help="Boltzmann noise in grow_back")
    ap.add_argument("--out", required=True, help="output prefix under outputs/")
    ap.add_argument("--tag", default="dr")
    a = ap.parse_args()

    with open(a.start_json) as f:
        sj = json.load(f)
    pts = sj.get("best_points") or sj.get("points")
    st = State(decode(pts))
    print(f"[{a.tag}] start t={st.t} tc={st.tc} seconds={a.seconds} R=[{a.r_min},{a.r_max}] seed={a.seed}", flush=True)
    best = {"t": st.t, "tc": st.tc, "flat": st.flat.copy()}
    rng = np.random.default_rng(a.seed)
    outdir = AG / "outputs"
    t0 = time.time()
    iters = 0
    accepted = 0
    improved_events = []
    last_log = 0
    while time.time() - t0 < a.seconds:
        iters += 1
        phase = (iters % int(max(1.0, a.cycle))) / max(1.0, a.cycle)
        T = a.T_lo + (a.T_hi - a.T_lo) * (0.5 - 0.5 * math.cos(2 * math.pi * phase))
        r = int(rng.integers(a.r_min, a.r_max + 1))
        R = choose_drop(st, r, rng, a.cluster_prob)
        old = st.copy()
        for p in R:
            st.remove(int(p))
        ok = grow_back(st, r, rng, tau=a.tau)
        if not ok:
            st.restore(old)
            continue
        dt = st.t - old.t
        if dt >= 0 or rng.random() < math.exp(dt / max(T, 1e-6)):
            accepted += 1
            if (st.t, st.tc) > (best["t"], best["tc"]):
                best = {"t": st.t, "tc": st.tc, "flat": st.flat.copy()}
                improved_events.append({"iter": iters, "t": st.t, "tc": st.tc,
                                        "r": r, "T": round(T, 3),
                                        "time": round(time.time() - t0, 2)})
                print(f"[{a.tag}] NEW BEST t={st.t} tc={st.tc} iter={iters} r={r} T={T:.3f} time={time.time()-t0:.1f}s", flush=True)
        else:
            st.restore(old)
        if iters - last_log >= 50:
            last_log = iters
            print(f"[{a.tag}] iter={iters} t={st.t} best={best['t']}/{best['tc']} accepted={accepted} T={T:.3f} time={time.time()-t0:.1f}s", flush=True)
    elapsed = round(time.time() - t0, 2)
    rec = {"tag": a.tag, "args": vars(a), "start_json": str(a.start_json),
           "start_t": int(State(decode(pts)).t),
           "best_t": best["t"], "best_centres": best["tc"],
           "iters": iters, "accepted": accepted, "elapsed_sec": elapsed,
           "improvements": improved_events,
           "best_points": encode(best["flat"])}
    with open(outdir / f"{a.out}.json", "w") as f:
        json.dump(rec, f, indent=1)
    print(f"[{a.tag}] DONE best_t={best['t']} tc={best['tc']} iters={iters} accepted={accepted} elapsed={elapsed}s", flush=True)


if __name__ == "__main__":
    main()
