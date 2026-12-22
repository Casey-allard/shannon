#!/usr/bin/env python3
"""Exact 530-orbit proof for m4_t08 ([7,7,7,7,7,19,19], x2_0=1, x5_0=6, x5_34=7, A135=A136=10, a5=a6=3).

Mathematical proof of exactness:
  1. s135_c01 + s135_c23 + s135_c45 + s135_c60 = 2*33 - (A135 + A136 + x5_34) = 66 - 27 = 39.
  2. Each slab <= 10, so AT MOST ONE of {s135_c01, s135_c60} equals 9.
  3. By tau(a,b,c,w) = (a,b,-c,w) (which swaps c01 <-> c60 and fixes all m4_t08 equalities),
     WLOG s135_c01 = 10, so S_5(0) U S_{135}(1) is a 10-IS of C_7^2 (one of 3 Aut(C_7^2)-orbits),
     partitioned into S_5(0) (size 6) and S_{135}(1) (size 4).
  4. Modulo Aut(C_7^2), there are exactly 530 pairs (S_5(0), S_{135}(1)) (vs 3 * C(10,4) = 630 raw).
  5. Moreover, s135_c01 = 10 forces s135_1 = 4, s135_2 = 6, x5_3 = 4, x5_4 = 3 (since s135_2 + x5_3 <= 10).
"""
from __future__ import annotations

import concurrent.futures
import itertools
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix, vstack

CHUNK6_DIR = Path(__file__).resolve().parents[2] / "chunk6" / "beta_f1c_k4_exact"
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent


def canon_pair(s6_pts: list[int], s4_pts: tuple[int, ...]) -> tuple[tuple[int, ...], tuple[int, ...]]:
    pts6 = [(v // 7, v % 7) for v in s6_pts]
    pts4 = [(v // 7, v % 7) for v in s4_pts]
    best: tuple[tuple[int, ...], tuple[int, ...]] | None = None
    for (a0, b0) in pts6:
        for sa in (1, -1):
            for sb in (1, -1):
                for sw in (False, True):
                    t6 = tuple(sorted(
                        ((sb * (b - b0) % 7) * 7 + sa * (a - a0) % 7) if sw else ((sa * (a - a0) % 7) * 7 + sb * (b - b0) % 7)
                        for a, b in pts6
                    ))
                    t4 = tuple(sorted(
                        ((sb * (b - b0) % 7) * 7 + sa * (a - a0) % 7) if sw else ((sa * (a - a0) % 7) * 7 + sb * (b - b0) % 7)
                        for a, b in pts4
                    ))
                    key = (t6, t4)
                    if best is None or key < best:
                        best = key
    assert best is not None
    return best


_G: dict[str, Any] = {}


def _init_worker(pairs: list[tuple[tuple[int, ...], tuple[int, ...]]]) -> None:
    q = s6.build_z2_quotient("cb7", (1, 1, -1), False, add_fiber_cuts=True)
    n, orbs = q["n_orbits"], q["orbs"]

    def ind(fn: Any) -> np.ndarray:
        return np.array([sum(1.0 for (_, _, c, w) in o if fn(c, w)) for o in orbs])

    V = {
        "x2_0": ind(lambda c, w: w == 2 and c == 0),
        "x5_0": ind(lambda c, w: w == 5 and c == 0),
        "x5_34": ind(lambda c, w: w == 5 and c in (3, 4)),
        "x5_3": ind(lambda c, w: w == 5 and c == 3),
        "A135": ind(lambda c, w: w in (1, 3, 5) and c in (1, 2)),
        "A136": ind(lambda c, w: w in (1, 3, 6) and c in (1, 2)),
        "a5": ind(lambda c, w: w == 5 and c in (1, 2)),
        "a6": ind(lambda c, w: w == 6 and c in (1, 2)),
        "s135_1": ind(lambda c, w: w in (1, 3, 5) and c == 1),
    }
    _G["q"] = q
    _G["V"] = V
    _G["pairs"] = pairs


def solve_one(args: tuple[int, float]) -> tuple[int, int, float, str]:
    idx, tl = args
    q, V = _G["q"], _G["V"]
    s6_t, s4_t = _G["pairs"][idx]
    n, M, ub, mw, orbs, pt_to_orb = (
        q["n_orbits"], q["M"], q["ub"], q["mw"], q["orbs"], q["pt_to_orb"]
    )
    lb_v = np.zeros(n)
    ub_v = np.ones(n)
    s6_oids = {pt_to_orb[(ab // 7, ab % 7, 0, 5)] for ab in s6_t}
    for i, o in enumerate(orbs):
        if any(p[3] == 5 and p[2] == 0 for p in o):
            if i in s6_oids:
                lb_v[i] = 1.0
            else:
                ub_v[i] = 0.0
    allowed_1: set[int] = set()
    rows = lil_matrix((4, n), dtype=float)
    for pi, ab in enumerate(s4_t):
        a, b = divmod(ab, 7)
        for w in (1, 3, 5):
            oid = pt_to_orb.get((a, b, 1, w))
            if oid is not None:
                rows[pi, oid] += 1.0
                allowed_1.add(oid)
    for i, o in enumerate(orbs):
        if any(p[3] in (1, 3, 5) and p[2] == 1 for p in o) and i not in allowed_1:
            ub_v[i] = 0.0

    ex = {"x2_0": 1, "x5_0": 6, "x5_34": 7, "x5_3": 4, "A135": 10, "A136": 10, "a5": 3, "a6": 3, "s135_1": 4}
    erows = [mw[[0, 1, 2, 5], :], rows.tocsc()] + [V[k][None, :] for k in ex]
    erhs = [np.array([7.0, 7.0, 7.0, 19.0]), np.ones(4)] + [np.array([float(ex[k])]) for k in ex]
    A_eq = vstack(erows).tocsc()
    b_eq = np.concatenate(erhs)
    bnds = [(float(lb_v[i]), float(ub_v[i])) for i in range(n)]

    t0 = time.perf_counter()
    rlp = linprog(np.zeros(n), A_ub=M, b_ub=ub, A_eq=A_eq, b_eq=b_eq, bounds=bnds, method="highs")
    if rlp.status == 2:
        return (idx, 2, round(time.perf_counter() - t0, 4), "LP")
    res = milp(
        np.zeros(n), integrality=np.ones(n, int), bounds=Bounds(lb_v, ub_v),
        constraints=[LinearConstraint(M, -np.inf, ub), LinearConstraint(A_eq, b_eq, b_eq)],
        options={"time_limit": tl},
    )
    return (idx, int(res.status), round(time.perf_counter() - t0, 4), "MILP")


def main() -> int:
    tl = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
    pairs_set = set()
    for i10 in s6.I10_ORBITS_CANON:
        for s4 in itertools.combinations(i10, 4):
            s4s = set(s4)
            s6_ = [v for v in i10 if v not in s4s]
            pairs_set.add(canon_pair(s6_, s4))
    pairs = sorted(pairs_set)
    print(f"m4_t08: {len(pairs)} exact Aut(C_7^2) orbits of (S5(0)=6, S135(1)=4) inside I_10", flush=True)

    t0 = time.perf_counter()
    with concurrent.futures.ProcessPoolExecutor(max_workers=6, initializer=_init_worker, initargs=(pairs,)) as pool:
        recs = list(pool.map(solve_one, [(i, tl) for i in range(len(pairs))]))
    n_lp = sum(1 for r in recs if r[1] == 2 and r[3] == "LP")
    n_milp = sum(1 for r in recs if r[1] == 2 and r[3] == "MILP")
    n_feas = sum(1 for r in recs if r[1] == 0)
    n_to = len(recs) - n_lp - n_milp - n_feas
    dt = round(time.perf_counter() - t0, 2)
    print(f"DONE m4_t08: LP-inf={n_lp} MILP-inf={n_milp} FEAS={n_feas} TO={n_to} | dt={dt}s", flush=True)
    if n_to > 0:
        print("  TO indices:", [r[0] for r in recs if r[1] not in (0, 2)][:20], flush=True)
    with open(OUT_DIR / "m4_t08_summary.json", "w") as f:
        json.dump({
            "n_orbits": len(pairs), "lp_inf": n_lp, "milp_inf": n_milp,
            "feas": n_feas, "timeout": n_to, "elapsed_sec": dt,
            "to_indices": [r[0] for r in recs if r[1] not in (0, 2)],
            "feas_indices": [r[0] for r in recs if r[1] == 0],
        }, f, indent=2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
