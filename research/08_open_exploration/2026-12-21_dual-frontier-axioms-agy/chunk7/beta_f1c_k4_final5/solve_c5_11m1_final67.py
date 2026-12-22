#!/usr/bin/env python3
"""Exact (S_2(3), S_2(4)) split34 closer for the final 12+12+43 TO orbits of c5 (1,1,-1) [9,9,24,9,24]."""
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
sys.path.insert(0, str(OUT_DIR))
from solve_c5_11m1 import enumerate_ik_orbits  # noqa: E402


def ik_stabilizer_perms(ik: list[int]) -> list[tuple[int, ...]]:
    """All permutations of indices 0..k-1 induced by Aut(C_7^2) preserving ik."""
    pos = {v: i for i, v in enumerate(ik)}
    pts = [(v // 7, v % 7) for v in ik]
    perms: set[tuple[int, ...]] = set()
    for ta in range(7):
        for tb in range(7):
            for sa in (1, -1):
                for sb in (1, -1):
                    for sw in (False, True):
                        p = []
                        ok = True
                        for a, b in pts:
                            na = (sa * a + ta) % 7
                            nb = (sb * b + tb) % 7
                            if sw:
                                na, nb = nb, na
                            nv = na * 7 + nb
                            if nv not in pos:
                                ok = False
                                break
                            p.append(pos[nv])
                        if ok:
                            perms.add(tuple(p))
    return sorted(perms)


def canon_mask(mask: int, k: int, perms: list[tuple[int, ...]], allow_comp: bool) -> int:
    full = (1 << k) - 1
    best = mask
    for p in perms:
        nm = 0
        for i in range(k):
            if (mask >> i) & 1:
                nm |= 1 << p[i]
        if nm < best:
            best = nm
        if allow_comp:
            cm = full ^ nm
            if cm < best:
                best = cm
    return best


def reduce_splits(ik: list[int], k3_list: list[int]) -> list[int]:
    k = len(ik)
    perms = ik_stabilizer_perms(ik)
    seen: set[int] = set()
    for k3 in k3_list:
        allow_comp = (2 * k3 == k)
        for comb in itertools.combinations(range(k), k3):
            m = sum(1 << i for i in comb)
            seen.add(canon_mask(m, k, perms, allow_comp))
    return sorted(seen)


_G: dict[str, Any] = {}


def _init_worker() -> None:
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
    V = {
        "x3_0": np.array([sum(1.0 for (_, _, c, w) in o if w == 3 and c == 0) for o in orbs]),
        "x2_0": np.array([sum(1.0 for (_, _, c, w) in o if w == 2 and c == 0) for o in orbs]),
    }
    _G["q"] = q
    _G["Ms"] = Ms
    _G["ubs"] = ubs
    _G["V"] = V


def solve_split(args: tuple[list[int], int, int, int, float]) -> tuple[int, str]:
    ik, mask, x3v, x2v, tl = args
    q, Ms, ubs, V = _G["q"], _G["Ms"], _G["ubs"], _G["V"]
    n, mw, orbs, pt_to_orb = q["n_orbits"], q["mw"], q["orbs"], q["pt_to_orb"]
    m_tgt = np.array([9.0, 9.0, 24.0, 9.0, 24.0])
    lb_v = np.zeros(n)
    ub_v = np.ones(n)
    pinned: set[int] = set()
    for pi, ab in enumerate(ik):
        c = 3 if ((mask >> pi) & 1) else 4
        oid = pt_to_orb[(ab // 7, ab % 7, c, 2)]
        lb_v[oid] = 1.0
        pinned.add(oid)
    for i, o in enumerate(orbs):
        if any(p[3] == 2 and p[2] in (3, 4) for p in o) and i not in pinned:
            ub_v[i] = 0.0
    Ae = vstack([mw, V["x3_0"][None, :], V["x2_0"][None, :]]).tocsc()
    be = np.concatenate([m_tgt, [float(x3v), float(x2v)]])
    bnds = [(float(lb_v[i]), float(ub_v[i])) for i in range(n)]
    rlp = linprog(np.zeros(n), A_ub=Ms, b_ub=ubs, A_eq=Ae, b_eq=be, bounds=bnds, method="highs")
    if rlp.status == 2:
        return (2, "LP")
    res = milp(
        np.zeros(n), integrality=np.ones(n, int), bounds=Bounds(lb_v, ub_v),
        constraints=[LinearConstraint(Ms, -np.inf, ubs), LinearConstraint(Ae, be, be)],
        options={"time_limit": tl},
    )
    return (int(res.status), "MILP")


def main() -> int:
    mode = sys.argv[1] if len(sys.argv) > 1 else "9"
    tl = float(sys.argv[2]) if len(sys.argv) > 2 else 30.0
    with open(OUT_DIR / "c5_11m1_close.json") as f:
        dc = json.load(f)

    tasks: list[tuple[str, int, int, int, list[int]]] = []
    if "9" in mode:
        _, orbs9 = enumerate_ik_orbits(9)
        o159 = sorted({c[0] for c in dc["c5_(1,5,9)_to"]["to_cases"]})
        o349 = sorted({c[0] for c in dc["c5_(3,4,9)_to"]["to_cases"]})
        for oi in o159:
            tasks.append(("159", 1, 5, oi, orbs9[oi]))
        for oi in o349:
            tasks.append(("349", 3, 4, oi, orbs9[oi]))
    if "8" in mode:
        _, orbs8 = enumerate_ik_orbits(8)
        o168 = sorted(dc["c5_(1,6,8)"]["to_orbits"])
        for oi in o168:
            tasks.append(("168", 1, 6, oi, orbs8[oi]))

    print(f"Final split34 sweep mode={mode}: {len(tasks)} unique orbits (tl={tl}s)", flush=True)
    # Use a temporary quotient just to compute exact LP-feasible x2_3 ranges per orbit!
    q0 = s6.build_z2_quotient("c5", (1, 1, -1), False, add_fiber_cuts=True)
    n, mw, orbs, pt_to_orb = q0["n_orbits"], q0["mw"], q0["orbs"], q0["pt_to_orb"]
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
    Ms0 = vstack([q0["M"], M2.tocsc()]).tocsc()
    ubs0 = np.concatenate([q0["ub"], np.full(len(keys), 23.0)])
    x3_0 = np.array([sum(1.0 for (_, _, c, w) in o if w == 3 and c == 0) for o in orbs])
    x2_0 = np.array([sum(1.0 for (_, _, c, w) in o if w == 2 and c == 0) for o in orbs])
    x2_3 = np.array([sum(1.0 for (_, _, c, w) in o if w == 2 and c == 3) for o in orbs])
    m_tgt = np.array([9.0, 9.0, 24.0, 9.0, 24.0])

    results: list[dict[str, Any]] = []
    t_all = time.perf_counter()
    with concurrent.futures.ProcessPoolExecutor(max_workers=6, initializer=_init_worker) as pool:
        for lbl, x3v, x2v, oi, ik in tasks:
            k = len(ik)
            ub_v = np.ones(n)
            allowed = set()
            rows = lil_matrix((k, n), dtype=float)
            for pi, ab in enumerate(ik):
                a, b = divmod(ab, 7)
                for c in (3, 4):
                    oid = pt_to_orb[(a, b, c, 2)]
                    rows[pi, oid] = 1.0
                    allowed.add(oid)
            for i, o in enumerate(orbs):
                if any(p[3] == 2 and p[2] in (3, 4) for p in o) and i not in allowed:
                    ub_v[i] = 0.0
            Ae = vstack([mw, rows.tocsc(), x3_0[None, :], x2_0[None, :]]).tocsc()
            be = np.concatenate([m_tgt, np.ones(k), [float(x3v), float(x2v)]])
            bnds = [(0.0, float(u)) for u in ub_v]
            k3_feas = []
            for k3 in range((k + 1) // 2, k + 1):
                r = linprog(np.zeros(n), A_ub=Ms0, b_ub=ubs0, A_eq=vstack([Ae, x2_3[None, :]]).tocsc(),
                            b_eq=np.append(be, float(k3)), bounds=bnds, method="highs")
                if r.status == 0:
                    k3_feas.append(k3)
            # Note: k3_feas is exact by tau (since k3 >= (k+1)//2 covers all!)
            masks = reduce_splits(ik, k3_feas)
            tc = time.perf_counter()
            recs = list(pool.map(solve_split, [(ik, m, x3v, x2v, tl) for m in masks]))
            n_lp = sum(1 for s, t in recs if s == 2 and t == "LP")
            n_milp = sum(1 for s, t in recs if s == 2 and t == "MILP")
            n_feas = sum(1 for s, _ in recs if s == 0)
            n_to = len(recs) - n_lp - n_milp - n_feas
            dt = round(time.perf_counter() - tc, 2)
            print(f"  {lbl} oi={oi:3d} k3={k3_feas} splits={len(masks):3d} | LP={n_lp:3d} MILP={n_milp:3d} FEAS={n_feas} TO={n_to:2d} | dt={dt:5.2f}s", flush=True)
            results.append({
                "label": lbl, "oi": oi, "k3_feas": k3_feas, "n_splits": len(masks),
                "lp_inf": n_lp, "milp_inf": n_milp, "feas": n_feas, "timeout": n_to, "elapsed_sec": dt,
            })

    tot_feas = sum(r["feas"] for r in results)
    tot_to = sum(r["timeout"] for r in results)
    tot_splits = sum(r["n_splits"] for r in results)
    print(f"DONE mode={mode}: {len(results)} orbs, {tot_splits} splits | FEAS={tot_feas} TO={tot_to} | {time.perf_counter()-t_all:.2f}s", flush=True)
    with open(OUT_DIR / f"c5_11m1_final_{mode}.json", "w") as f:
        json.dump(results, f, indent=2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
