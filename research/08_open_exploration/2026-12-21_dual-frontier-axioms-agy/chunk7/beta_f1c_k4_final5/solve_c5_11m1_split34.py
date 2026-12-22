#!/usr/bin/env python3
"""Exact (S_2(3), S_2(4)) split proof for c5 (1,1,-1) [9,9,24,9,24] x2_34=10 cases (1,4,10) and (3,3,10)."""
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


def canon_split_pair(s3: tuple[int, ...], s4: tuple[int, ...], allow_swap_c: bool) -> tuple[tuple[int, ...], tuple[int, ...]]:
    pts3 = [(v // 7, v % 7) for v in s3]
    pts4 = [(v // 7, v % 7) for v in s4]
    all_pts = pts3 + pts4
    best: tuple[tuple[int, ...], tuple[int, ...]] | None = None
    for (a0, b0) in all_pts:
        for sa in (1, -1):
            for sb in (1, -1):
                for sw in (False, True):
                    t3 = tuple(sorted(
                        ((sb * (b - b0) % 7) * 7 + sa * (a - a0) % 7) if sw else ((sa * (a - a0) % 7) * 7 + sb * (b - b0) % 7)
                        for a, b in pts3
                    ))
                    t4 = tuple(sorted(
                        ((sb * (b - b0) % 7) * 7 + sa * (a - a0) % 7) if sw else ((sa * (a - a0) % 7) * 7 + sb * (b - b0) % 7)
                        for a, b in pts4
                    ))
                    k1 = (t3, t4)
                    if best is None or k1 < best:
                        best = k1
                    if allow_swap_c:
                        k2 = (t4, t3)
                        if k2 < best:
                            best = k2
    assert best is not None
    return best


def build_split_orbits() -> list[tuple[tuple[int, ...], tuple[int, ...]]]:
    """All exact (S_2(3), S_2(4)) orbits with |S_2(3)| >= 5 inside I_10, modulo Aut(C_7^2) + tau(S_2(3)<->S_2(4))."""
    seen: set[tuple[tuple[int, ...], tuple[int, ...]]] = set()
    for i10 in s6.I10_ORBITS_CANON:
        for k3 in (5, 6, 7, 8, 9, 10):
            for s3 in itertools.combinations(i10, k3):
                s3s = set(s3)
                s4 = tuple(v for v in i10 if v not in s3s)
                # For k3==5, tau swaps (s3,s4) <-> (s4,s3) keeping |s3|=5!
                seen.add(canon_split_pair(s3, s4, allow_swap_c=(k3 == 5)))
    return sorted(seen)


_G: dict[str, Any] = {}


def _init_worker(splits: list[tuple[tuple[int, ...], tuple[int, ...]]]) -> None:
    q = s6.build_z2_quotient("c5", (1, 1, -1), False, add_fiber_cuts=True)
    n, M, ub, mw, orbs, pt_to_orb = q["n_orbits"], q["M"], q["ub"], q["mw"], q["orbs"], q["pt_to_orb"]
    extra: dict[tuple[tuple[int, int], ...], float] = {}
    for i in range(7):
        for pts in [
            [((i + di) % 7, j, k, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)],
            [(j, (i + di) % 7, k, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)],
            [(j, k, (i + di) % 7, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)],
        ]:
            cnt: dict[int, int] = {}
            for p in pts:
                oid = pt_to_orb.get(p)
                if oid is not None:
                    cnt[oid] = cnt.get(oid, 0) + 1
            if sum(cnt.values()) > 23:
                extra[tuple(sorted(cnt.items()))] = 23.0
    keys = list(extra.keys())
    M2 = lil_matrix((len(keys), n), dtype=float)
    for r, k in enumerate(keys):
        for idx, c in k:
            M2[r, idx] = float(c)
    Ms = vstack([M, M2.tocsc()]).tocsc()
    ubs = np.concatenate([ub, np.full(len(keys), 23.0)])

    def ind(fn: Any) -> np.ndarray:
        return np.array([sum(1.0 for (_, _, c, w) in o if fn(c, w)) for o in orbs])

    V = {
        "x3_0": ind(lambda c, w: w == 3 and c == 0),
        "x2_0": ind(lambda c, w: w == 2 and c == 0),
    }
    _G["q"] = q
    _G["Ms"] = Ms
    _G["ubs"] = ubs
    _G["V"] = V
    _G["splits"] = splits


def solve_one(args: tuple[int, int, int, float]) -> tuple[int, int, float, str]:
    x3v, x2v, idx, tl = args
    q, Ms, ubs, V = _G["q"], _G["Ms"], _G["ubs"], _G["V"]
    s3, s4 = _G["splits"][idx]
    n, mw, orbs, pt_to_orb = q["n_orbits"], q["mw"], q["orbs"], q["pt_to_orb"]
    m_tgt = np.array([9.0, 9.0, 24.0, 9.0, 24.0])

    lb_v = np.zeros(n)
    ub_v = np.ones(n)
    pinned: set[int] = set()
    for ab in s3:
        oid = pt_to_orb[(ab // 7, ab % 7, 3, 2)]
        lb_v[oid] = 1.0
        pinned.add(oid)
    for ab in s4:
        oid = pt_to_orb[(ab // 7, ab % 7, 4, 2)]
        lb_v[oid] = 1.0
        pinned.add(oid)
    for i, o in enumerate(orbs):
        if any(p[3] == 2 and p[2] in (3, 4) for p in o) and i not in pinned:
            ub_v[i] = 0.0

    Ae = vstack([mw, V["x3_0"][None, :], V["x2_0"][None, :]]).tocsc()
    be = np.concatenate([m_tgt, [float(x3v), float(x2v)]])
    bnds = [(float(lb_v[i]), float(ub_v[i])) for i in range(n)]

    t0 = time.perf_counter()
    rlp = linprog(np.zeros(n), A_ub=Ms, b_ub=ubs, A_eq=Ae, b_eq=be, bounds=bnds, method="highs")
    if rlp.status == 2:
        return (idx, 2, round(time.perf_counter() - t0, 4), "LP")
    res = milp(
        np.zeros(n), integrality=np.ones(n, int), bounds=Bounds(lb_v, ub_v),
        constraints=[LinearConstraint(Ms, -np.inf, ubs), LinearConstraint(Ae, be, be)],
        options={"time_limit": tl},
    )
    return (idx, int(res.status), round(time.perf_counter() - t0, 4), "MILP")


def main() -> int:
    tl = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
    t0 = time.perf_counter()
    splits = build_split_orbits()
    by_k3: dict[int, int] = {}
    for s3, _ in splits:
        by_k3[len(s3)] = by_k3.get(len(s3), 0) + 1
    print(f"Exact (S_2(3), S_2(4)) orbits with |S_2(3)|>=5 in I_10: {len(splits)} {by_k3} in {time.perf_counter()-t0:.2f}s", flush=True)

    summary = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=6, initializer=_init_worker, initargs=(splits,)) as pool:
        for lbl, x3v, x2v in [("c5_(1,4,10)", 1, 4), ("c5_(3,3,10)", 3, 3)]:
            tc = time.perf_counter()
            recs = list(pool.map(solve_one, [(x3v, x2v, i, tl) for i in range(len(splits))]))
            n_lp = sum(1 for r in recs if r[1] == 2 and r[3] == "LP")
            n_milp = sum(1 for r in recs if r[1] == 2 and r[3] == "MILP")
            n_feas = sum(1 for r in recs if r[1] == 0)
            n_to = len(recs) - n_lp - n_milp - n_feas
            dt = round(time.perf_counter() - tc, 2)
            print(f"  {lbl:12s} | LP-inf={n_lp:4d} MILP-inf={n_milp:4d} FEAS={n_feas} TO={n_to:3d} | dt={dt}s", flush=True)
            summary[lbl] = {
                "x3_0": x3v, "x2_0": x2v, "n_orbits": len(splits),
                "lp_inf": n_lp, "milp_inf": n_milp, "feas": n_feas, "timeout": n_to, "elapsed_sec": dt,
                "to_indices": [r[0] for r in recs if r[1] not in (0, 2)],
                "feas_indices": [r[0] for r in recs if r[1] == 0],
            }
    with open(OUT_DIR / "c5_11m1_split34.json", "w") as f:
        json.dump(summary, f, indent=2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
