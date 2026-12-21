#!/usr/bin/env python3
"""Round-2 qd-p3-w12: maximize the private-neighbour count t of d=5 M=367
independent sets in Z_7^5 (strong product C7^{boxtimes 5}) by simulated
annealing / tabu-style local search over exact size-367 codes.

State: I, independent set of size 367 (indices in Z7^5).
Objective: t(I) = #{q not in I : |N(q) cap I| = 1}, where N(q)=q+{-1,0,1}^5
(cyclic).  Also tracks the number of distinct centres r with a private
neighbour ("endpoint-disjoint private pairs" usable by a Gao gadget).

Moves (all preserve independence and |I|=367):
  * slide: pick a private neighbour y (f[y]=1, y not in I) and move its unique
    conflicting centre s to y.  Exact O(243) delta computed as:
      A = N[s]\\N[y]: f -> f-1, contribution [f==2]-[f==1]
      B = N[y]\\N[s]: f -> f+1, contribution [f==0]-[f==1]
      the leaving s (+1 private) and the entering y (-1 private) cancel.
  * k-exchange: remove k selected points, pool = {q : f_removed(q)==0},
    build a random independent k-subset of the pool by randomized greedy,
    install it.

See README.md for results.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

D = 5
Q = 7
N = Q ** D  # 16807
HERE = Path(__file__).resolve().parent
AG = HERE.parent

OFFS = np.stack(np.meshgrid(*([np.arange(-1, 2)] * D), indexing="ij"), -1).reshape(-1, D).astype(np.int64)
WEIGHTS = np.array([Q ** (D - 1 - k) for k in range(D)], dtype=np.int64)
COORDS = np.zeros((N, D), dtype=np.int16)
for i in range(N):
    for k in range(D):
        COORDS[i, k] = (i // Q ** (D - 1 - k)) % Q
NIDX = (((COORDS[:, None, :] + OFFS[None, :, :]) % Q) @ WEIGHTS).astype(np.int32)  # (N,243)


def decode(points):
    """points: list of 5-int lists -> flat indices."""
    return np.array([int(np.asarray(p, dtype=np.int64) @ WEIGHTS) for p in points], dtype=np.int32)


def encode(flat):
    return COORDS[np.asarray(flat)].astype(int).tolist()


class State:
    __slots__ = ("Sb", "f", "flat", "t", "q", "centres", "tc", "mark")

    def __init__(self, flat):
        self.Sb = np.zeros(N, dtype=bool)
        self.f = np.zeros(N, dtype=np.int16)
        for p in np.asarray(flat, dtype=np.int32):
            self.Sb[p] = True
            self.f[NIDX[p]] += 1
        self.mark = np.zeros(N, dtype=bool)
        self.flat = np.asarray(flat, dtype=np.int32).copy()
        self.refresh()

    def copy(self):
        s = State.__new__(State)
        s.Sb = self.Sb.copy()
        s.f = self.f.copy()
        s.flat = self.flat.copy()
        s.mark = self.mark  # scratch, not copied (all False between uses)
        s.t = self.t
        s.q = self.q
        s.centres = self.centres
        s.tc = self.tc
        return s

    def restore(self, other):
        self.Sb[:] = other.Sb
        self.f[:] = other.f
        self.flat = other.flat.copy()
        self.t = other.t
        self.q = other.q
        self.centres = other.centres
        self.tc = other.tc

    def refresh(self):
        priv = (self.f == 1) & (~self.Sb)
        q = np.flatnonzero(priv)
        self.q = q
        self.t = int(len(q))
        if len(q):
            nbr = NIDX[q]
            sel = self.Sb[nbr]
            # each row should have exactly one selected vertex
            cs = nbr[np.arange(len(q)), sel.argmax(axis=1)]
            self.centres = np.unique(cs)
        else:
            self.centres = np.zeros(0, dtype=np.int32)
        self.tc = int(len(self.centres))

    def remove(self, p):
        p = int(p)
        self.Sb[p] = False
        self.f[NIDX[p]] -= 1
        self.flat = self.flat[self.flat != p]

    def add(self, p):
        p = int(p)
        self.Sb[p] = True
        self.f[NIDX[p]] += 1
        self.flat = np.append(self.flat, p)

    def slide_moves(self):
        """Return (s_array, y_array) of all private-neighbour slides."""
        q = self.q
        if len(q) == 0:
            return np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.int32)
        nbr = NIDX[q]
        sel = self.Sb[nbr]
        s = nbr[np.arange(len(q)), sel.argmax(axis=1)]
        return s.astype(np.int32), q

    def slide_deltas(self, s_arr, y_arr):
        """Exact delta t for all slide moves."""
        out = np.empty(len(s_arr), dtype=np.int32)
        f = self.f
        mark = self.mark
        NIDX_ = NIDX
        for i in range(len(s_arr)):
            s = int(s_arr[i])
            y = int(y_arr[i])
            Ns = NIDX_[s]
            Ny = NIDX_[y]
            mark[Ny] = True
            A = Ns[~mark[Ns]]
            mark[Ny] = False
            mark[Ns] = True
            B = Ny[~mark[Ny]]
            mark[Ns] = False
            fa = f[A]
            fb = f[B]
            out[i] = int((fa == 2).sum() - (fa == 1).sum()
                         + (fb == 0).sum() - (fb == 1).sum())
        return out

    def apply_slide(self, s, y):
        s = int(s); y = int(y)
        self.Sb[s] = False
        self.f[NIDX[s]] -= 1
        self.Sb[y] = True
        self.f[NIDX[y]] += 1
        self.flat[self.flat == s] = y
        self.refresh()

    def k_exchange_move(self, k, rng, cluster_prob=0.5):
        """Propose (R, new) k-exchange; returns None if greedy fails to reach k."""
        flat = self.flat
        if cluster_prob > 0 and rng.random() < cluster_prob:
            # pick a random selected base, and choose k-1 other selected points
            # among its spatial neighbours (cyclic L_inf <= 2 / <= 3), fallback random.
            base = int(flat[rng.integers(len(flat))])
            cb = COORDS[base].astype(np.int64)
            d = np.abs(COORDS[flat].astype(np.int64) - cb)
            d = np.minimum(d, Q - d)
            dmax = d.max(axis=1)
            for rad in (1, 2, 3):
                poolR = flat[dmax <= rad]
                if len(poolR) >= k:
                    R = rng.choice(poolR, size=k, replace=False)
                    break
            else:
                R = rng.choice(flat, size=k, replace=False)
        else:
            R = rng.choice(flat, size=k, replace=False)
        f = self.f.copy()
        NIDX_ = NIDX
        for r in R:
            f[NIDX_[int(r)]] -= 1
        pool = np.flatnonzero(f == 0)
        if len(pool) < k:
            return None
        blocked = np.zeros(N, dtype=bool)
        rng.shuffle(pool)
        chosen = []
        for c in pool:
            c = int(c)
            if not blocked[c]:
                chosen.append(c)
                blocked[NIDX_[c]] = True
                if len(chosen) >= k:
                    break
        if len(chosen) < k:
            return None
        if len(chosen) > k:
            chosen = list(rng.choice(chosen, size=k, replace=False))
        return [int(r) for r in R], [int(c) for c in chosen]

    def apply_k_exchange(self, R, new):
        for r in R:
            self.remove(r)
        for c in new:
            self.add(c)
        self.refresh()


def load_codes():
    with open(AG / "data" / "prior_codes_census_readonly_snapshot.json") as f:
        cen = json.load(f)
    codes = []
    for c in cen["codes"]:
        if len(c["points"]) != 367:
            continue
        codes.append({"hash": c["hash"], "t_census": c["t_private_pairs"],
                      "sources": c["sources"], "points": c["points"]})
    return codes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default="all", help="'all', a hash prefix, or numeric index")
    ap.add_argument("--seconds", type=float, default=10.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--mode", default="slides", choices=["slides", "mixed", "kex"])
    ap.add_argument("--kmax", type=int, default=4)
    ap.add_argument("--T_hi", type=float, default=1.6)
    ap.add_argument("--T_lo", type=float, default=0.15)
    ap.add_argument("--cycle", type=float, default=4000.0, help="iterations per temperature cycle")
    ap.add_argument("--p_slide", type=float, default=0.6)
    ap.add_argument("--avg_over", type=int, default=0)
    ap.add_argument("--out", default="")
    ap.add_argument("--tag", default="tsa")
    a = ap.parse_args()

    codes = load_codes()
    if a.start == "all":
        starts = list(range(len(codes)))
    elif a.start.isdigit():
        starts = [int(a.start)]
    else:
        starts = [i for i, c in enumerate(codes) if c["hash"].startswith(a.start)]
        if not starts:
            # allow canonical PS without hash
            if a.start == "canonical_ps":
                starts = [i for i, c in enumerate(codes) if "canonical_PS_I5" in c["sources"][0]]
            else:
                raise SystemExit("no matching start")
    print(f"[{a.tag}] starts={starts} mode={a.mode} seconds={a.seconds} seed={a.seed}", flush=True)

    rng = np.random.default_rng(a.seed)
    outdir = AG / "outputs"
    outdir.mkdir(exist_ok=True)
    best_overall = None  # dict
    results = []
    for si in starts:
        code = codes[si]
        flat = decode(code["points"])
        st = State(flat)
        t0_state = st.t
        print(f"[{a.tag}] start {si} {code['hash'][:12]} t={st.t} centres={st.tc}", flush=True)
        best = {"t": st.t, "tc": st.tc, "flat": st.flat.copy(), "iter": -1,
                "state": st.copy()}
        t_start = time.time()
        iters = 0
        slide_moves_applied = 0
        kx_applied = 0
        kx_proposed = 0
        log = []
        last_log = 0
        while time.time() - t_start < a.seconds:
            iters += 1
            frac = (time.time() - t_start) / max(1e-9, a.seconds)
            # cyclic temperature
            phase = (iters % int(max(1.0, a.cycle))) / max(1.0, a.cycle)
            T = a.T_lo + (a.T_hi - a.T_lo) * (0.5 - 0.5 * math.cos(2 * math.pi * phase))
            use_slide = (a.mode == "slides" and (a.avg_over == 0 or iters % a.avg_over != 0)) or \
                        (a.mode == "mixed" and rng.random() < a.p_slide) or \
                        (a.mode == "kex" and False)
            old = None
            if use_slide:
                s_arr, y_arr = st.slide_moves()
                if len(s_arr) == 0:
                    # no private neighbour: fall back to k-exchange / restart
                    use_slide = False
                else:
                    deltas = st.slide_deltas(s_arr, y_arr)
                    # Boltzmann selection over all slides
                    mx = int(deltas.max())
                    w = np.exp((deltas - mx) / max(T, 1e-6))
                    w = w / w.sum()
                    pick = int(rng.choice(len(s_arr), p=w))
                    st.apply_slide(int(s_arr[pick]), int(y_arr[pick]))
                    slide_moves_applied += 1
            if not use_slide:
                k = int(rng.integers(2, a.kmax + 1))
                mv = st.k_exchange_move(k, rng)
                kx_proposed += 1
                if mv is not None:
                    old = st.copy()
                    R, new = mv
                    st.apply_k_exchange(R, new)
                    dt = st.t - old.t
                    # careful: old was copied BEFORE apply; its t is pre-move
                    if not (dt >= 0 or rng.random() < math.exp(dt / max(T, 1e-6))):
                        st.restore(old)
                    else:
                        kx_applied += 1
            # track best (objective t, secondary centres)
            if (st.t, st.tc) > (best["t"], best["tc"]):
                best = {"t": st.t, "tc": st.tc, "flat": st.flat.copy(), "iter": iters,
                        "state": st.copy()}
                print(f"[{a.tag}] start {si} {code['hash'][:12]} NEW BEST t={st.t} centres={st.tc} iter={iters} T={T:.3f} time={time.time()-t_start:.1f}s", flush=True)
                log.append({"iter": iters, "t": st.t, "tc": st.tc,
                            "time": round(time.time() - t_start, 2), "T": round(T, 3)})
            if iters - last_log >= 5000:
                last_log = iters
                print(f"[{a.tag}] start {si} iter={iters} t={st.t} centres={st.tc} best={best['t']}/{best['tc']} T={T:.3f} time={time.time()-t_start:.1f}s", flush=True)
            if a.avg_over and iters % a.avg_over == 0:
                # periodic restart from best (intensification)
                st = best["state"].copy()
        elapsed = round(time.time() - t_start, 2)
        rec = {"start_index": si, "start_hash": code["hash"], "start_t": t0_state,
               "best_t": best["t"], "best_centres": best["tc"],
               "best_iter": best["iter"], "iters": iters,
               "slide_moves": slide_moves_applied, "k_exchange_proposed": kx_proposed,
               "k_exchange_applied": kx_applied, "elapsed_sec": elapsed,
               "improvements": log,
               "best_points": encode(best["flat"])}
        results.append(rec)
        print(f"[{a.tag}] start {si} DONE best_t={best['t']} centres={best['tc']} iters={iters} elapsed={elapsed}s", flush=True)
        if best_overall is None or (rec["best_t"], rec["best_centres"]) > (best_overall["best_t"], best_overall["best_centres"]):
            best_overall = rec
        # save per-start best code
        if a.out:
            with open(outdir / f"{a.out}_start{si}.json", "w") as f:
                json.dump(rec, f, indent=1)
    if a.out:
        with open(outdir / f"{a.out}_summary.json", "w") as f:
            json.dump({"tag": a.tag, "args": vars(a), "starts": results,
                       "best": best_overall}, f, indent=1)
    print(f"[{a.tag}] ALL DONE best_overall t={best_overall['best_t']} centres={best_overall['best_centres']} start={best_overall['start_hash'][:12]}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
