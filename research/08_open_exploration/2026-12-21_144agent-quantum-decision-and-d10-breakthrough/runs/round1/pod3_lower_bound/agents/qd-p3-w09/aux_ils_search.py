#!/usr/bin/env python3
"""Part (d) step 2: construct an independent auxiliary X of size >= 366 inside
the allowed region V \\ Z = Z7^5 \\ (N(P_H) cap N(P_V)) for the best t=10
orientation of the d=5 X5 code (hash 09358577e9e3), using:
  1) FFT screening of all translations of all 21 known 367-codes for small
     overlap with Z, followed by greedy repair;
  2) iterated local search (remove r random points, greedy random refill) in
     the allowed induced subgraph.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error aux_ils_search.py [seconds]
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
D = 5
N = 7 ** D
SHAPE = (7,) * D
AXES = tuple(range(D))
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
WEIGHTS = np.array([7 ** (D - 1 - k) for k in range(D)], dtype=np.int64)
COORDS = np.array([[(i // 7 ** (D - 1 - k)) % 7 for k in range(D)] for i in range(N)], dtype=np.int64)


def build_NIDX():
    nb = (COORDS[:, None, :] + OFFS5[None, :, :]) % 7
    return (nb @ WEIGHTS).astype(np.int32)


NIDX = build_NIDX()


def enc(p):
    i = 0
    for x in p:
        i = i * 7 + int(x)
    return i


def Nset(ps):
    out = set()
    for p in ps:
        for e in OFFS5:
            out.add(tuple((int(p[k]) + int(e[k])) % 7 for k in range(D)))
    return out


def ph_pv(state, pairs):
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    PH = []
    PV = []
    for i, a in enumerate(state):
        if a == 0:
            continue
        if a == 1:
            PH.append(R[i]); PV.append(Q[i])
        else:
            PH.append(Q[i]); PV.append(R[i])
    return PH, PV


class State:
    def __init__(self, allowed, points):
        self.allowed = allowed
        self.Sb = np.zeros(N, dtype=bool)
        self.f = np.zeros(N, dtype=np.int16)
        self.S = set()
        for p in points:
            self.add(p)

    def add(self, p):
        assert self.allowed[p] and not self.Sb[p] and self.f[p] == 0
        self.Sb[p] = True
        self.f[NIDX[p]] += 1
        self.S.add(p)

    def remove(self, p):
        assert self.Sb[p]
        self.Sb[p] = False
        self.f[NIDX[p]] -= 1
        self.S.remove(p)

    def addable(self):
        return np.flatnonzero(self.allowed & (~self.Sb) & (self.f == 0))

    def greedy_fill(self, rng, random_order=True):
        added = 0
        added_list = []
        while True:
            add = self.addable()
            if len(add) == 0:
                break
            if random_order:
                y = int(add[rng.integers(len(add))])
            else:
                y = int(add[0])
            self.add(y)
            added += 1
            added_list.append(y)
        return added_list


def main():
    seconds = float(sys.argv[1]) if len(sys.argv) > 1 else 60.0
    census = json.loads((AGENT_DIR / "prior_codes_census.json").read_text())
    code_by_hash = {c["hash"]: c for c in census["codes"]}
    cross = json.loads((AGENT_DIR / "cross_code_aux_t9plus.json").read_text())
    target = next(r for r in cross["results"] if r["t"] == 10 and r["best_overlap"] == 6)
    gcode = code_by_hash[target["gadget_code"]]
    pairs = [(tuple(r), tuple(q)) for r, q in gcode["private_pairs"]]
    state = target["state"]
    PH, PV = ph_pv(state, pairs)
    Z = Nset(PH) & Nset(PV)
    Z_bool = np.zeros(N, dtype=bool)
    for p in Z:
        Z_bool[enc(p)] = True
    allowed = ~Z_bool
    print("target gadget", target["gadget_code"], "state", state, "t", target["t"], "Z", len(Z), flush=True)

    # Phase 1: all translations of all 21 codes with overlap <= RMAX
    RMAX = 11
    gZ = np.zeros(SHAPE, dtype=np.float64)
    for p in Z:
        gZ[p] = 1.0
    FZ = np.fft.rfftn(gZ)
    candidates = []
    for c in census["codes"]:
        arr = np.zeros(SHAPE, dtype=np.float64)
        for p in c["points"]:
            arr[tuple(p)] = 1.0
        F = np.fft.rfftn(arr)
        r = np.rint(np.fft.irfftn(np.conj(F) * FZ, s=SHAPE, axes=AXES)).astype(np.int64)
        flat_r = r.reshape(-1)
        for ov in range(0, RMAX + 1):
            idxs = np.flatnonzero(flat_r == ov)
            for bf in idxs.tolist():
                candidates.append((ov, c["hash"], bf))
    print("candidate (code,shift) pairs with overlap <= ", RMAX, ":", len(candidates), flush=True)
    from collections import Counter
    print("overlap histogram:", Counter(x[0] for x in candidates), flush=True)
    candidates.sort(key=lambda x: x[0])

    rng = np.random.default_rng(20261221)
    # Phase 2: greedy repair of the best candidates
    best_size = 0
    best_points = None
    best_meta = None
    t0 = time.time()
    for ci, (ov, ch, bf) in enumerate(candidates[:1500]):
        c = census["codes"]
        C = code_by_hash[ch]
        shift = np.array([(bf // 7 ** (D - 1 - k)) % 7 for k in range(D)], dtype=np.int64)
        pts = (np.array(C["points"], dtype=np.int64) + shift) % 7
        idx = pts @ WEIGHTS
        pts_allowed = [int(x) for x in idx if not Z_bool[int(x)]]
        assert len(pts_allowed) == 367 - ov
        # greedy fill with 3 random orders
        for trial in range(3):
            st = State(allowed, pts_allowed)
            st.greedy_fill(rng)
            n = len(st.S)
            if n > best_size:
                best_size = n
                best_points = sorted(st.S)
                best_meta = {"stage": "greedy_repair", "overlap": ov, "code": ch,
                             "shift": [int(x) for x in shift], "trial": trial}
                print("new best greedy", best_size, best_meta, "elapsed", round(time.time() - t0, 2), flush=True)
        if ci >= 200 and time.time() - t0 > 0.6 * seconds:
            break
    print("phase2 done best", best_size, "time", round(time.time() - t0, 2), flush=True)

    # Phase 3: iterated local search from best / fresh starts
    # Also record a pool of diverse starting sets (maximal sets from greedy).
    pool = []
    if best_points is not None:
        pool.append((best_size, best_points, best_meta))

    # collect some alternative maximal starts from best-overlap candidates
    for ci, (ov, ch, bf) in enumerate(candidates[:60]):
        C = code_by_hash[ch]
        shift = np.array([(bf // 7 ** (D - 1 - k)) % 7 for k in range(D)], dtype=np.int64)
        pts = (np.array(C["points"], dtype=np.int64) + shift) % 7
        idx = pts @ WEIGHTS
        pts_allowed = [int(x) for x in idx if not Z_bool[int(x)]]
        st = State(allowed, pts_allowed)
        st.greedy_fill(rng)
        pool.append((len(st.S), sorted(st.S), {"stage": "pool", "overlap": ov, "code": ch}))
    pool.sort(key=lambda x: -x[0])
    print("pool sizes top:", [x[0] for x in pool[:20]], flush=True)

    # ILS worker
    iterations = 0
    improvements = 0
    t_ils = time.time()
    # choose current from pool top randomly
    cur_size, cur_pts, cur_meta = pool[0]
    st_cur = State(allowed, cur_pts)
    target_size = 367
    history = []
    while time.time() - t_ils < seconds:
        # restart occasionally from a pool member or current best
        if iterations % 5000 == 0 and iterations > 0:
            if rng.random() < 0.5 and best_points is not None:
                cur_pts = best_points
                cur_size = best_size
            else:
                pick = pool[int(rng.integers(min(len(pool), 20)))]
                cur_pts = pick[1]
                cur_size = pick[0]
            st_cur = State(allowed, cur_pts)
        st = st_cur
        # choose removal count distribution
        r = int(rng.choice([1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20],
                           p=[.10, .14, .16, .16, .12, .10, .08, .06, .04, .02, .02]))
        r = min(r, len(st.S))
        rem = rng.choice(sorted(st.S), size=r, replace=False)
        for p in rem.tolist():
            st.remove(int(p))
        added = st.greedy_fill(rng)
        n = len(st.S)
        iterations += 1
        # accept
        if n >= cur_size or rng.random() < math.exp((n - cur_size) / 0.45):
            cur_pts = sorted(st.S)
            cur_size = n
        else:
            # revert
            for y in reversed(added):
                st.remove(y)
            for p in rem.tolist():
                st.add(int(p))
        if n > best_size:
            best_size = n
            best_points = sorted(st.S)
            best_meta = {"stage": "ils", "iter": iterations, "removed": r,
                         "time": round(time.time() - t_ils, 2)}
            improvements += 1
            print("ILS new best", best_size, best_meta, "iter", iterations, flush=True)
            history.append({"size": best_size, **best_meta})
            if best_size >= target_size:
                break
    print("ILS done best", best_size, "iters", iterations, "seconds", round(time.time() - t_ils, 2), flush=True)

    if best_points is not None:
        pts = [tuple(int(x) for x in COORDS[p]) for p in best_points]
        assert len(set(pts)) == best_size
        # verify independence and disjointness from Z exactly
        Sset = set(pts)
        conf = 0
        for p in pts:
            for e in OFFS5:
                q = tuple((p[k] + int(e[k])) % 7 for k in range(D))
                if q != p and q in Sset:
                    conf += 1
        assert conf == 0
        assert Sset.isdisjoint(Z)
        # profile
        h = len(Sset & set(Nset(PH)))
        v = len(Sset & set(Nset(PV)))
        M = (367 - 10) ** 2 + 10 * best_size + best_size * 10
        out = {
            "gadget_code": target["gadget_code"], "state": state, "t": 10,
            "Z_size": len(Z), "best_X_size": best_size,
            "best_points": [list(p) for p in pts],
            "meta": best_meta, "history": history,
            "iterations": iterations, "seconds_ils": round(time.time() - t_ils, 2),
            "h": h, "v": v, "profile": [367, 10, best_size, best_size - h - v, h, v],
            "M_d10": M,
            "beats_134753": M > 134753,
        }
        (AGENT_DIR / "aux_ils_result.json").write_text(json.dumps(out, indent=1) + "\n")
        print("wrote aux_ils_result.json best_size", best_size, "M", M, "h", h, "v", v, flush=True)
    else:
        print("no candidate found?", flush=True)


if __name__ == "__main__":
    main()
