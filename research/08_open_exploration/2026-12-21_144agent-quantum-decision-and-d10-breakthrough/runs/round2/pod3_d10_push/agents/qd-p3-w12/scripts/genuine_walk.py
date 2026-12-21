#!/usr/bin/env python3
"""Genuine k-for-k exchange Monte Carlo walk over exact d=5 M=367 codes,
maximising private-neighbour count t.

Unlike naive random k-exchange (which usually just re-selects the removed
points), this picks a cluster/targeted set R whose removal leaves a pool with
more than |R| addable vertices, then chooses a *different* independent |R|-set
from the pool.  This gives a genuine change of code at constant size 367.

Moves:
  k=2: candidate pairs biased to (i) a centre with a private neighbour + any
       other code point, (ii) the two blockers of a coverage-2 cell, (iii)
       random pairs; pool independent pairs are enumerated exactly.
  k=3: candidate triples biased to (i) 3 private centres / centre pairs,
       (ii) triples containing blockers of coverage-2/3 cells, (iii) random;
       pool independent triples enumerated by DFS (capped).

Metropolis on dt (maximise t); track best (t, distinct centres).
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


def indep_pairs(pool, exclude_set):
    P = len(pool)
    pc = COORDS[pool].astype(np.int32)
    out = []
    for i in range(P):
        a = int(pool[i])
        d = np.abs(pc[i + 1:] - pc[i])
        d = np.minimum(d, Q - d)
        ok = d.max(axis=1) > 1
        for off in np.flatnonzero(ok):
            j = i + 1 + int(off)
            b = int(pool[j])
            if len(exclude_set) == 2 and a == exclude_set[0] and b == exclude_set[1]:
                continue
            out.append((a, b))
    return out


def indep_triples(pool, R, max_nodes=2500):
    P = len(pool)
    if P < 3:
        return []
    pc = COORDS[pool].astype(np.int32)
    conf = np.zeros((P, P), dtype=bool)
    for i in range(P):
        d = np.abs(pc - pc[i])
        d = np.minimum(d, Q - d)
        conf[i] = d.max(axis=1) <= 1
    out = []
    nodes = [0]
    Rset = set(R)

    def dfs(start, chosen):
        nodes[0] += 1
        if nodes[0] > max_nodes:
            return
        if len(chosen) == 3:
            S = {int(pool[i]) for i in chosen}
            if S != Rset:
                out.append(tuple(int(pool[i]) for i in chosen))
            return
        rem = P - start
        if rem < 3 - len(chosen):
            return
        for i in range(start, P):
            if all(not conf[i][j] for j in chosen):
                chosen.append(i)
                dfs(i + 1, chosen)
                chosen.pop()
                if nodes[0] > max_nodes:
                    return
    dfs(0, [])
    return out


def pick_pair_move(st: State, rng):
    """Return (R, pool) for k=2 or None."""
    f = st.f
    pts = st.flat
    mode = rng.random()
    R = None
    if mode < 0.35 and len(st.centres) > 0:
        r = int(st.centres[rng.integers(len(st.centres))])
        # random other selected point
        for _ in range(10):
            x = int(pts[rng.integers(len(pts))])
            if x != r:
                R = [r, x]
                break
    elif mode < 0.7:
        # pick a coverage-2 cell, its two blockers
        f2 = np.flatnonzero(f == 2)
        if len(f2):
            q = int(f2[rng.integers(len(f2))])
            nbr = NIDX[q]
            sel = nbr[st.Sb[nbr]]
            R = sorted(int(x) for x in sel)
    if R is None:
        R = [int(x) for x in rng.choice(pts, size=2, replace=False)]
    f_rem = st.f.copy()
    f_rem[NIDX[R[0]]] -= 1
    f_rem[NIDX[R[1]]] -= 1
    pool = np.flatnonzero(f_rem == 0)
    if len(pool) <= 2:
        return None
    return R, pool


def pick_triple_move(st: State, rng):
    f = st.f
    pts = st.flat
    mode = rng.random()
    R = None
    if mode < 0.35 and len(st.centres) >= 2:
        cs = st.centres
        a, b = [int(x) for x in rng.choice(cs, size=2, replace=False)]
        for _ in range(10):
            x = int(pts[rng.integers(len(pts))])
            if x != a and x != b:
                R = [a, b, x]
                break
    elif mode < 0.7:
        # blockers of an f==3 cell (if any) or an f==2 cell + a private centre
        f3 = np.flatnonzero(f == 3)
        if len(f3):
            q = int(f3[rng.integers(len(f3))])
            nbr = NIDX[q]
            sel = nbr[st.Sb[nbr]]
            if len(sel) >= 3:
                R = [int(x) for x in sel[:3]]
    if R is None:
        R = [int(x) for x in rng.choice(pts, size=3, replace=False)]
    f_rem = st.f.copy()
    for r in R:
        f_rem[NIDX[r]] -= 1
    pool = np.flatnonzero(f_rem == 0)
    if len(pool) <= 3:
        return None
    return R, pool


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start-json", required=True)
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--k3-prob", type=float, default=0.0)
    ap.add_argument("--T-hi", type=float, default=1.2)
    ap.add_argument("--T-lo", type=float, default=0.05)
    ap.add_argument("--cycle", type=float, default=1200.0)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tag", default="gw")
    a = ap.parse_args()

    with open(a.start_json) as f:
        sj = json.load(f)
    pts = sj.get("best_points") or sj.get("points")
    st = State(decode(pts))
    print(f"[{a.tag}] start t={st.t} tc={st.tc} seconds={a.seconds} seed={a.seed} k3={a.k3_prob}", flush=True)
    best = {"t": st.t, "tc": st.tc, "flat": st.flat.copy()}
    rng = np.random.default_rng(a.seed)
    outdir = AG / "outputs"
    t0 = time.time()
    iters = 0
    accepted = 0
    genuine = 0
    moves_tried = 0
    improved_events = []
    last_log = 0
    while time.time() - t0 < a.seconds:
        iters += 1
        phase = (iters % int(max(1.0, a.cycle))) / max(1.0, a.cycle)
        T = a.T_lo + (a.T_hi - a.T_lo) * (0.5 - 0.5 * math.cos(2 * math.pi * phase))
        use3 = rng.random() < a.k3_prob
        if use3:
            mv = pick_triple_move(st, rng)
            if mv is None:
                continue
            R, pool = mv
            sets = indep_triples(pool, R)
            if not sets:
                continue
            S = [int(x) for x in sets[rng.integers(len(sets))]]
            k = 3
        else:
            mv = pick_pair_move(st, rng)
            if mv is None:
                continue
            R, pool = mv
            sets = indep_pairs(pool, sorted(R) if R[0] < R[1] else [R[1], R[0]])
            if not sets:
                continue
            S = [int(x) for x in sets[rng.integers(len(sets))]]
            k = 2
        moves_tried += 1
        old = st.copy()
        st.apply_k_exchange(R, S)
        dt = st.t - old.t
        if set(st.flat.tolist()) == set(old.flat.tolist()):
            # should not happen (excluded R) but guard
            st.restore(old)
            continue
        genuine += 1
        if dt >= 0 or rng.random() < math.exp(dt / max(T, 1e-6)):
            accepted += 1
            if (st.t, st.tc) > (best["t"], best["tc"]):
                best = {"t": st.t, "tc": st.tc, "flat": st.flat.copy()}
                improved_events.append({"iter": iters, "t": st.t, "tc": st.tc, "k": k,
                                        "T": round(T, 3), "time": round(time.time() - t0, 2)})
                print(f"[{a.tag}] NEW BEST t={st.t} tc={st.tc} iter={iters} k={k} T={T:.3f} time={time.time()-t0:.1f}s", flush=True)
        else:
            st.restore(old)
        if iters - last_log >= 2000:
            last_log = iters
            print(f"[{a.tag}] iter={iters} genuine={genuine} acc={accepted} t={st.t} best={best['t']}/{best['tc']} T={T:.3f} time={time.time()-t0:.1f}s", flush=True)
    elapsed = round(time.time() - t0, 2)
    rec = {"tag": a.tag, "args": vars(a), "start_json": str(a.start_json),
           "start_t": int(State(decode(pts)).t),
           "best_t": best["t"], "best_centres": best["tc"],
           "iters": iters, "moves_tried": moves_tried, "genuine_moves": genuine,
           "accepted": accepted, "elapsed_sec": elapsed,
           "improvements": improved_events,
           "best_points": encode(best["flat"])}
    with open(outdir / f"{a.out}.json", "w") as f:
        json.dump(rec, f, indent=1)
    print(f"[{a.tag}] DONE best_t={best['t']} tc={best['tc']} iters={iters} genuine={genuine} accepted={accepted} elapsed={elapsed}s", flush=True)


if __name__ == "__main__":
    main()
