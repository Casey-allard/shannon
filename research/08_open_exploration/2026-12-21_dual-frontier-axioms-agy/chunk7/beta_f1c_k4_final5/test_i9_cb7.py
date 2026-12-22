#!/usr/bin/env python3
"""Exact 219-orbit I_9(C_7^2) pinning test for cb7 (1,1,-1) x5_34 = 9 sub-tuples."""
from __future__ import annotations

import concurrent.futures
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

CHUNK6_DIR = Path(__file__).resolve().parents[2] / "chunk6" / "beta_f1c_k4_exact"
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent


def enumerate_ik_orbits(k: int) -> tuple[int, list[list[int]]]:
    adj = [0] * 49
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            m = 0
            for da in (-1, 0, 1):
                for db in (-1, 0, 1):
                    if da or db:
                        m |= 1 << (((a + da) % 7) * 7 + (b + db) % 7)
            adj[u] = m
    row_mask = [sum(1 << (r * 7 + c) for c in range(7)) for r in range(7)]
    pair_mask = [row_mask[r] | row_mask[(r + 1) % 7] for r in range(7)]
    col_mask = [sum(1 << (r * 7 + c) for r in range(7)) for c in range(7)]
    cpair_mask = [col_mask[c] | col_mask[(c + 1) % 7] for c in range(7)]

    def canon(s: list[int]) -> tuple[int, ...]:
        pts = [(v // 7, v % 7) for v in s]
        best: tuple[int, ...] | None = None
        for (a0, b0) in pts:
            for sa in (1, -1):
                for sb in (1, -1):
                    for sw in (False, True):
                        t = []
                        for (a, b) in pts:
                            na = (sa * (a - a0)) % 7
                            nb = (sb * (b - b0)) % 7
                            if sw:
                                na, nb = nb, na
                            t.append(na * 7 + nb)
                        tt = tuple(sorted(t))
                        if best is None or tt < best:
                            best = tt
        assert best is not None
        return best

    chosen = [0] * k
    orbs: set[tuple[int, ...]] = set()
    total = 0

    def dfs(d: int, avail: int, cmask: int) -> None:
        nonlocal total
        if d == k:
            total += 1
            orbs.add(canon(chosen))
            return
        need = k - d
        if avail.bit_count() < need:
            return
        for pms in (pair_mask, cpair_mask):
            cs = 0
            for pm in pms:
                cs += min(3 - (cmask & pm).bit_count(), (avail & pm).bit_count())
            if cs < 2 * need:
                return
        rem = avail
        while rem:
            if rem.bit_count() < need:
                break
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            chosen[d] = v
            dfs(d + 1, rem & ~adj[v] & ~lsb, cmask | lsb)
            rem ^= lsb

    dfs(1, ((1 << 49) - 1) & ~adj[0] & ~1, 1)
    return total, [list(o) for o in sorted(orbs)]


_G: dict[str, Any] = {}


def _init_worker(k: int, orb_list: list[list[int]]) -> None:
    q = s6.build_z2_quotient("cb7", (1, 1, -1), False, add_fiber_cuts=True)
    n, orbs = q["n_orbits"], q["orbs"]

    def ind(fn: Any) -> np.ndarray:
        v = np.zeros(n)
        for i, o in enumerate(orbs):
            for (_, _, c, w) in o:
                if fn(c, w):
                    v[i] += 1.0
        return v

    V = {
        "x2_0": ind(lambda c, w: w == 2 and c == 0),
        "A024": ind(lambda c, w: w in (0, 2, 4) and c in (1, 2)),
        "x5_0": ind(lambda c, w: w == 5 and c == 0),
        "x5_34": ind(lambda c, w: w == 5 and c in (3, 4)),
        "A135": ind(lambda c, w: w in (1, 3, 5) and c in (1, 2)),
        "A136": ind(lambda c, w: w in (1, 3, 6) and c in (1, 2)),
        "a5": ind(lambda c, w: w == 5 and c in (1, 2)),
        "a6": ind(lambda c, w: w == 6 and c in (1, 2)),
        "x5_3": ind(lambda c, w: w == 5 and c == 3),
    }
    _G["q"] = q
    _G["V"] = V
    _G["orb_list"] = orb_list
    _G["k"] = k


def solve_one(args: tuple[str, list[int], dict[str, int], int, float]) -> tuple[int, int, float, str]:
    label, m, extra_eq, oi, tl = args
    q = _G["q"]
    V = _G["V"]
    k = _G["k"]
    ik = _G["orb_list"][oi]
    n, M, ub, mw, orbs, pt_to_orb = (
        q["n_orbits"], q["M"], q["ub"], q["mw"], q["orbs"], q["pt_to_orb"]
    )
    eq_m = mw[[0, 1, 2, 5], :]
    ev = np.array([float(m[w]) for w in [0, 1, 2, 5]])
    ub_v = np.ones(n)
    allowed = set()
    rows = lil_matrix((k, n), dtype=float)
    for pi, ab in enumerate(ik):
        a, b = divmod(ab, 7)
        for c in (3, 4):
            oid = pt_to_orb[(a, b, c, 5)]
            rows[pi, oid] = 1.0
            allowed.add(oid)
    for i, o in enumerate(orbs):
        if any(p[3] == 5 and p[2] in (3, 4) for p in o) and i not in allowed:
            ub_v[i] = 0.0

    extra_rows = [eq_m, rows.tocsc()]
    extra_rhs = [ev, np.ones(k)]
    for key, val in extra_eq.items():
        extra_rows.append(V[key][None, :])
        extra_rhs.append(np.array([float(val)]))
    from scipy.sparse import vstack
    A_eq = vstack(extra_rows).tocsc()
    b_eq = np.concatenate(extra_rhs)

    t0 = time.perf_counter()
    # Fast LP precheck first!
    rlp = linprog(np.zeros(n), A_ub=M, b_ub=ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, float(u)) for u in ub_v], method="highs")
    if rlp.status == 2:
        return (oi, 2, round(time.perf_counter() - t0, 4), "LP")

    cons = [LinearConstraint(M, -np.inf, ub), LinearConstraint(A_eq, b_eq, b_eq)]
    if extra_eq.get("A135", -1) == extra_eq.get("A136", -2) and extra_eq.get("a5", -1) == extra_eq.get("a6", -2):
        cons.append(LinearConstraint(V["x5_3"][None, :], [float((k + 1) // 2)], [float(k)]))
    res = milp(np.zeros(n), integrality=np.ones(n, int), bounds=Bounds(0, ub_v),
               constraints=cons, options={"time_limit": tl})
    return (oi, int(res.status), round(time.perf_counter() - t0, 4), "MILP")


CASES_9 = [
    ("m1_t2", [7,8,9,8,7,17,17], {"x2_0":3, "x5_0":4, "x5_34":9, "A135":10, "A136":10, "a5":2, "a6":2}),
    ("m2_t2", [8,7,7,7,8,18,18], {"x2_0":3, "x5_0":4, "x5_34":9, "A135":10, "A136":9,  "a5":3, "a6":2}),
    ("m3_t2", [8,8,7,8,8,17,17], {"x2_0":3, "x5_0":4, "x5_34":9, "A135":10, "A136":10, "a5":2, "a6":2}),
    ("m3_t5", [8,8,7,8,8,17,17], {"x2_0":3, "x5_0":5, "x5_34":9, "A135":10, "A136":9,  "a5":2, "a6":1}),
    ("m4_t02", [7,7,7,7,7,19,19], {"x2_0":1, "x5_0":4, "x5_34":9, "A135":10, "A136":10, "a5":3, "a6":3}),
    ("m4_t05", [7,7,7,7,7,19,19], {"x2_0":1, "x5_0":5, "x5_34":9, "A135":10, "A136":9,  "a5":3, "a6":2}),
    ("m4_t10", [7,7,7,7,7,19,19], {"x2_0":1, "x5_0":6, "x5_34":9, "A135":9,  "A136":9,  "a5":2, "a6":2}),
    ("m4_t11", [7,7,7,7,7,19,19], {"x2_0":1, "x5_0":6, "x5_34":9, "A135":10, "A136":8,  "a5":3, "a6":1}),
    ("m4_t15", [7,7,7,7,7,19,19], {"x2_0":3, "x5_0":4, "x5_34":9, "A135":10, "A136":10, "a5":3, "a6":3}),
]


def main() -> int:
    names = sys.argv[1:] if len(sys.argv) > 1 else ["m1_t2", "m2_t2"]
    tl = 30.0
    t0 = time.perf_counter()
    total, orb_list = enumerate_ik_orbits(9)
    print(f"Enumerated I_9(C_7^2): {total} containing (0,0), {len(orb_list)} Aut orbits in {time.perf_counter()-t0:.2f}s", flush=True)

    summary = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=6, initializer=_init_worker, initargs=(9, orb_list)) as pool:
        for cname, m, ex in CASES_9:
            if cname not in names:
                continue
            tc = time.perf_counter()
            jobs = [(cname, m, ex, oi, tl) for oi in range(len(orb_list))]
            recs = list(pool.map(solve_one, jobs))
            n_lp = sum(1 for r in recs if r[1] == 2 and r[3] == "LP")
            n_milp = sum(1 for r in recs if r[1] == 2 and r[3] == "MILP")
            n_feas = sum(1 for r in recs if r[1] == 0)
            n_to = len(recs) - n_lp - n_milp - n_feas
            print(
                f"  {cname:7s} m={m} | LP-inf={n_lp:3d} MILP-inf={n_milp:3d} FEAS={n_feas} TO={n_to:3d} | dt={time.perf_counter()-tc:.2f}s",
                flush=True,
            )
            if n_feas > 0:
                print("    FEAS ORBITS:", [r for r in recs if r[1] == 0], flush=True)
            if n_to > 0:
                print("    TO ORBITS:", [r[0] for r in recs if r[1] not in (0, 2)][:15], flush=True)
            summary[cname] = {
                "m": m, "extra_eq": ex, "n_orbits": len(orb_list),
                "lp_inf": n_lp, "milp_inf": n_milp, "feas": n_feas, "timeout": n_to,
                "elapsed_sec": round(time.perf_counter() - tc, 2),
                "to_orbits": [r[0] for r in recs if r[1] not in (0, 2)],
                "feas_orbits": [r[0] for r in recs if r[1] == 0],
            }
    out = OUT_DIR / f"i9_summary_{'_'.join(names)}.json"
    with open(out, "w") as f:
        json.dump(summary, f, indent=2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
