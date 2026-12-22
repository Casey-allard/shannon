#!/usr/bin/env python3
"""Exact proof runner for C_7^3 ⊠ C_5 [9,9,24,9,24] on c5 (1,1,-1) (n=686)."""
from __future__ import annotations

import concurrent.futures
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


def _init_worker(orb_map: dict[int, list[list[int]]]) -> None:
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
        "x2_34": ind(lambda c, w: w == 2 and c in (3, 4)),
        "x2_12": ind(lambda c, w: w == 2 and c in (1, 2)),
        "x1_12": ind(lambda c, w: w == 1 and c in (1, 2)),
    }
    _G["q"] = q
    _G["Ms"] = Ms
    _G["ubs"] = ubs
    _G["V"] = V
    _G["orb_map"] = orb_map


def solve_one(args: tuple[str, int, int, int, int | None, int | None, int, float]) -> tuple[str, int, int, float, str, list[int] | None]:
    label, x3v, x2v, x34v, x2_1v, x1_1v, oi, tl = args
    q = _G["q"]
    Ms, ubs, V = _G["Ms"], _G["ubs"], _G["V"]
    n, mw, orbs, pt_to_orb = q["n_orbits"], q["mw"], q["orbs"], q["pt_to_orb"]
    ik = _G["orb_map"][x34v][oi]
    m_tgt = np.array([9.0, 9.0, 24.0, 9.0, 24.0])

    ub_v = np.ones(n)
    allowed = set()
    rows = lil_matrix((x34v, n), dtype=float)
    for pi, ab in enumerate(ik):
        a, b = divmod(ab, 7)
        for c in (3, 4):
            oid = pt_to_orb[(a, b, c, 2)]
            rows[pi, oid] = 1.0
            allowed.add(oid)
    for i, o in enumerate(orbs):
        if any(p[3] == 2 and p[2] in (3, 4) for p in o) and i not in allowed:
            ub_v[i] = 0.0

    erows = [mw, rows.tocsc(), V["x3_0"][None, :], V["x2_0"][None, :]]
    erhs = [m_tgt, np.ones(x34v), np.array([float(x3v)]), np.array([float(x2v)])]
    if x2_1v is not None:
        erows.append(V["x2_12"][None, :])
        erhs.append(np.array([float(x2_1v)]))
    if x1_1v is not None:
        erows.append(V["x1_12"][None, :])
        erhs.append(np.array([float(x1_1v)]))
    Ae = vstack(erows).tocsc()
    be = np.concatenate(erhs)

    t0 = time.perf_counter()
    rlp = linprog(np.zeros(n), A_ub=Ms, b_ub=ubs, A_eq=Ae, b_eq=be, bounds=[(0.0, float(u)) for u in ub_v], method="highs")
    if rlp.status == 2:
        return (label, oi, 2, round(time.perf_counter() - t0, 4), "LP", None)
    res = milp(np.zeros(n), integrality=np.ones(n, int), bounds=Bounds(0, ub_v),
               constraints=[LinearConstraint(Ms, -np.inf, ubs), LinearConstraint(Ae, be, be)],
               options={"time_limit": tl})
    verts = None
    if int(res.status) == 0 and res.x is not None:
        verts = sorted(
            ((a * 7 + b) * 7 + c) * 5 + w
            for i, xv in enumerate(res.x) if xv > 0.5
            for (a, b, c, w) in orbs[i]
        )
    return (label, oi, int(res.status), round(time.perf_counter() - t0, 4), "MILP", verts)


def main() -> int:
    mode = sys.argv[1] if len(sys.argv) > 1 else "10_9"
    tl = float(sys.argv[2]) if len(sys.argv) > 2 else 60.0
    need_k = set()
    if "10" in mode:
        need_k.add(10)
    if "9" in mode:
        need_k.add(9)
    if "8" in mode:
        need_k.add(8)
    orb_map: dict[int, list[list[int]]] = {}
    for k in sorted(need_k):
        t0 = time.perf_counter()
        tot, olist = enumerate_ik_orbits(k)
        print(f"Enumerated I_{k}(C_7^2): {tot} containing (0,0), {len(olist)} Aut orbits in {time.perf_counter()-t0:.2f}s", flush=True)
        orb_map[k] = olist

    groups: list[tuple[str, int, int, int, int | None, int | None]] = []
    if 10 in need_k:
        groups += [
            ("c5_(1,4,10)_a", 1, 4, 10, 5, 5),
            ("c5_(1,4,10)_b", 1, 4, 10, 6, 3),
            ("c5_(1,4,10)_c", 1, 4, 10, 6, 4),
            ("c5_(1,5,10)",   1, 5, 10, None, None),
            ("c5_(1,6,10)",   1, 6, 10, None, None),
            ("c5_(3,3,10)_a", 3, 3, 10, 6, 4),
            ("c5_(3,3,10)_b", 3, 3, 10, 7, 3),
            ("c5_(3,4,10)",   3, 4, 10, None, None),
        ]
    if 9 in need_k:
        groups += [
            ("c5_(1,5,9)", 1, 5, 9, None, None),
            ("c5_(1,6,9)", 1, 6, 9, None, None),
            ("c5_(3,4,9)", 3, 4, 9, None, None),
        ]
    if 8 in need_k:
        groups += [
            ("c5_(1,6,8)", 1, 6, 8, None, None),
        ]

    summary = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=6, initializer=_init_worker, initargs=(orb_map,)) as pool:
        for lbl, x3v, x2v, x34v, x2_1v, x1_1v in groups:
            tc = time.perf_counter()
            jobs = [(lbl, x3v, x2v, x34v, x2_1v, x1_1v, oi, tl) for oi in range(len(orb_map[x34v]))]
            recs = list(pool.map(solve_one, jobs))
            n_lp = sum(1 for r in recs if r[2] == 2 and r[4] == "LP")
            n_milp = sum(1 for r in recs if r[2] == 2 and r[4] == "MILP")
            n_feas = sum(1 for r in recs if r[2] == 0)
            n_to = len(recs) - n_lp - n_milp - n_feas
            print(f"  {lbl:15s} | LP-inf={n_lp:3d} MILP-inf={n_milp:3d} FEAS={n_feas} TO={n_to:3d} | dt={time.perf_counter()-tc:.2f}s", flush=True)
            feas = [r for r in recs if r[2] == 0]
            if feas:
                print(f"  *** FEASIBLE FOUND IN {lbl} *** len={len(feas[0][5] or [])}", flush=True)
            summary[lbl] = {
                "x3_0": x3v, "x2_0": x2v, "x2_34": x34v, "x2_12": x2_1v, "x1_12": x1_1v,
                "n_orbits": len(orb_map[x34v]), "lp_inf": n_lp, "milp_inf": n_milp,
                "feas": n_feas, "timeout": n_to, "elapsed_sec": round(time.perf_counter() - tc, 2),
                "to_orbits": [r[1] for r in recs if r[2] not in (0, 2)],
                "feas_verts": feas[0][5] if feas else None,
            }
    out = OUT_DIR / f"c5_11m1_{mode}.json"
    with open(out, "w") as f:
        json.dump(summary, f, indent=2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
