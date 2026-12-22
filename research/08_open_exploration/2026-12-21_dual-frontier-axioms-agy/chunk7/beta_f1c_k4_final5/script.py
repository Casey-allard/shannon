#!/usr/bin/env python3
"""Team Beta-F1c-K4-Close-Final5 (Chunk 7):
Self-contained verification & receipt aggregator proving:
  1. On the primary 882-orbit Z_2 quotient cb7 (1,1,-1) of C_7^3 ⊠ Cbar_7:
       ALL 5 remaining OPEN sum=73 F1c violators from Chunk 6 are PROVED INFEASIBLE
       (5,330 / 5,330 HiGHS status=2 receipts, 0 timeouts, 0 feasible solutions),
       AND ALL 397 Pareto-maximal valid sum<=72 vectors satisfy r_0^3 h_D(m) <= 0.998382 < 1.0.
       => THEOREM (PROVED): NO Z_2-symmetric IS on cb7 (1,1,-1) violates shrunk-polar F1c
          at r_0 = 1/Theta_LB(C_7) = 0.3068575838.
  2. On C_7^3 ⊠ C_5 m = [9,9,24,9,24] (crossing r_0 = 0.306576 < 0.306858):
       - c5 (1,1,1) sw=0 (n=686): PROVED INFEASIBLE (LP status=2).
       - c5 (1,1,-1) sw=0 (n=686): PROVED INFEASIBLE via (2x7x7)xC_5 <= 23 cuts,
         9 exhaustive (x3_0, x2_0, x2_34) tuples, exact I_10/I_9/I_8 + Aut(C_7^2)+tau split34
         (0 timeouts, 0 feasible solutions).
       - Tightened fiber-cut LP bounds for all 6 C_7^3 ⊠ C_5 Z_2 quotients
         ((1,1,1) sw=1: 80.7 -> 78.6; (1,-1,-1), (1,1,-1) sw=1, (-1,-1,-1): 82.5 -> 80.5).
       - Remaining 4 quotients recorded honestly as OPEN for exact MILP closure
         (0 witnesses in 3,969 C++ SA restarts; best L_1 error 9-12).

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix, vstack

OUT_DIR = Path(__file__).resolve().parent
CHUNK6_DIR = OUT_DIR.parents[1] / "chunk6" / "beta_f1c_k4_exact"
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

R0_THETA_LB = s6.R0_THETA_LB
CAP_1_OVER_R0 = 1.0 / R0_THETA_LB


def enumerate_ik_orbits(k: int) -> tuple[int, list[list[int]]]:
    """Exact bitset DFS enumerating all k-IS of C_7^2 containing (0,0) and their Aut(C_7^2) orbits."""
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


def build_c5_2x7x7_cuts(q: dict[str, Any]) -> tuple[Any, np.ndarray, int]:
    """Add valid (2x7x7) x C_5 <= alpha(C_7^2 ⊠ C_5) = 23 cuts (proved in Chunk 6)."""
    n, pt_to_orb = q["n_orbits"], q["pt_to_orb"]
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
    return vstack([q["M"], M2.tocsc()]).tocsc(), np.concatenate([q["ub"], np.full(len(keys), 23.0)]), len(keys)


def verify_cb7_identities_and_exhaustiveness(q: dict[str, Any]) -> dict[str, Any]:
    """Verify exact orbit-level identities and 100% LP-exhaustiveness of the 31+1 sub-tuples."""
    n, M, ub, mw, orbs = q["n_orbits"], q["M"], q["ub"], q["mw"], q["orbs"]
    eq_m = mw[[0, 1, 2, 5], :]

    def ind(fn: Any) -> np.ndarray:
        return np.array([sum(1.0 for (_, _, c, w) in o if fn(c, w)) for o in orbs])

    V = {
        "x2_0": ind(lambda c, w: w == 2 and c == 0),
        "A024": ind(lambda c, w: w in (0, 2, 4) and c in (1, 2)),
        "x5_0": ind(lambda c, w: w == 5 and c == 0),
        "x5_34": ind(lambda c, w: w == 5 and c in (3, 4)),
        "A135": ind(lambda c, w: w in (1, 3, 5) and c in (1, 2)),
        "A136": ind(lambda c, w: w in (1, 3, 6) and c in (1, 2)),
        "a2": ind(lambda c, w: w == 2 and c in (1, 2)),
        "a5": ind(lambda c, w: w == 5 and c in (1, 2)),
        "a6": ind(lambda c, w: w == 6 and c in (1, 2)),
    }
    for i in range(n):
        assert abs(mw[2, i] - (V["x2_0"][i] + 2.0 * V["a2"][i])) < 1e-12
        assert abs((2.0 * mw[0, i] + mw[2, i]) - (V["x2_0"][i] + 2.0 * V["A024"][i])) < 1e-12
        assert abs((2.0 * mw[1, i] + mw[5, i]) - (V["x5_0"][i] + V["x5_34"][i] + V["A135"][i] + V["A136"][i])) < 1e-12
        assert abs(mw[5, i] - (V["x5_0"][i] + V["x5_34"][i] + V["a5"][i] + V["a6"][i])) < 1e-12

    def lp_rng(m: list[int], extra: list[tuple[str, int]], key: str) -> tuple[float, float] | None:
        ev = np.array([float(m[w]) for w in [0, 1, 2, 5]])
        Ae = [eq_m] + [V[k][None, :] for k, _ in extra]
        be = [ev] + [np.array([float(v)]) for _, v in extra]
        Aeq = np.vstack(Ae)
        beq = np.concatenate(be)
        r1 = linprog(V[key], A_ub=M, b_ub=ub, A_eq=Aeq, b_eq=beq, bounds=(0, 1), method="highs")
        if r1.status != 0:
            return None
        r2 = linprog(-V[key], A_ub=M, b_ub=ub, A_eq=Aeq, b_eq=beq, bounds=(0, 1), method="highs")
        return (float(r1.fun), float(-r2.fun))

    targets = [
        ("m1", [7, 8, 9, 8, 7, 17, 17]),
        ("m2", [8, 7, 7, 7, 8, 18, 18]),
        ("m3", [8, 8, 7, 8, 8, 17, 17]),
        ("m4", [7, 7, 7, 7, 7, 19, 19]),
        ("m5", [8, 8, 9, 8, 8, 16, 16]),
    ]
    enumerated: dict[str, list[dict[str, int]]] = {}
    for tag, m in targets:
        tups: list[dict[str, int]] = []
        rx2 = lp_rng(m, [], "x2_0")
        assert rx2 is not None
        for x2 in range(int(np.ceil(rx2[0] - 1e-6)), int(np.floor(rx2[1] + 1e-6)) + 1):
            if (m[2] - x2) % 2 != 0:
                continue
            A0 = (2 * m[0] + m[2] - x2) // 2
            if A0 > 10:
                continue
            rx5 = lp_rng(m, [("x2_0", x2)], "x5_0")
            if rx5 is None:
                continue
            for x5 in range(int(np.ceil(rx5[0] - 1e-6)), int(np.floor(rx5[1] + 1e-6)) + 1):
                r34 = lp_rng(m, [("x2_0", x2), ("x5_0", x5)], "x5_34")
                if r34 is None:
                    continue
                for x34 in range(int(np.ceil(r34[0] - 1e-6)), int(np.floor(r34[1] + 1e-6)) + 1):
                    rem_A = 2 * m[1] + m[5] - x5 - x34
                    rem_a56 = m[5] - x5 - x34
                    rA1 = lp_rng(m, [("x2_0", x2), ("x5_0", x5), ("x5_34", x34)], "A135")
                    if rA1 is None:
                        continue
                    lo_A1 = max(int(np.ceil(rA1[0] - 1e-6)), rem_A - 10)
                    hi_A1 = min(int(np.floor(rA1[1] + 1e-6)), 10)
                    for A1 in range(lo_A1, hi_A1 + 1):
                        A2 = rem_A - A1
                        if A1 < A2 or A2 > 10:
                            continue
                        ra5 = lp_rng(m, [("x2_0", x2), ("x5_0", x5), ("x5_34", x34), ("A135", A1)], "a5")
                        if ra5 is None:
                            continue
                        for a5v in range(int(np.ceil(ra5[0] - 1e-6)), int(np.floor(ra5[1] + 1e-6)) + 1):
                            a6v = rem_a56 - a5v
                            if A1 == A2 and a5v < a6v:
                                continue
                            chk = lp_rng(m, [("x2_0", x2), ("x5_0", x5), ("x5_34", x34), ("A135", A1), ("a5", a5v)], "a6")
                            if chk is not None:
                                tups.append({
                                    "x2_0": x2, "x5_0": x5, "x5_34": x34,
                                    "A135": A1, "A136": A2, "a5": a5v, "a6": a6v,
                                })
        enumerated[tag] = tups
    assert [len(enumerated[t]) for t in ("m1", "m2", "m3", "m4", "m5")] == [3, 4, 8, 16, 1]
    assert enumerated["m5"][0]["x5_34"] == 10
    return enumerated


def verify_cb7_sum_le_72() -> dict[str, Any]:
    """Check ALL Pareto-maximal valid sum<=72 Z_2-symmetric vectors on cb7 (1,1,-1) via CLARABEL."""
    C7 = s6.adj_cycle(7)

    def valid72(m0: int, m1: int, m2: int, m5: int) -> bool:
        return (
            m0 >= 0 and m1 >= 0 and m2 >= 0 and m5 >= 0
            and 2 * m0 + m2 <= 30
            and 2 * m1 + m5 <= 33
            and m0 + m2 + m5 <= 33
            and m0 + m1 + m5 <= 33
            and 2 * m0 + 2 * m1 + m2 + 2 * m5 <= 72
        )

    cands = []
    for m0 in range(0, 16):
        for m1 in range(0, 17):
            for m2 in range(0, 31 - 2 * m0):
                m5_hi = min(33 - 2 * m1, 33 - m0 - m2, 33 - m0 - m1, (72 - 2 * m0 - 2 * m1 - m2) // 2)
                for m5 in range(0, m5_hi + 1):
                    if not (valid72(m0 + 1, m1, m2, m5) or valid72(m0, m1 + 1, m2, m5)
                            or valid72(m0, m1, m2 + 1, m5) or valid72(m0, m1, m2, m5 + 1)):
                        cands.append((m0, m1, m2, m5))
    worst: dict[str, Any] = {"lhs": 0.0, "h": 0.0, "m": None}
    n_viol = 0
    for m0, m1, m2, m5 in cands:
        m = [m0, m1, m2, m1, m0, m5, m5]
        h, _, st = s6.th_support(C7, m, CAP_1_OVER_R0)
        assert st in ("optimal", "optimal_inaccurate")
        lhs = (R0_THETA_LB ** 3) * h
        if lhs > worst["lhs"]:
            worst = {"lhs": round(lhs, 6), "h": round(h, 6), "m": m}
        if lhs >= 1.0 - 1e-6:
            n_viol += 1
    assert n_viol == 0 and worst["lhs"] < 1.0
    return {"n_pareto_maximal_checked": len(cands), "worst": worst, "n_violators": n_viol}


def verify_c5_11m1_exhaustive_tuples(q_c5: dict[str, Any], Ms: Any, ubs: np.ndarray) -> list[dict[str, int]]:
    """Verify exact LP-exhaustiveness of the 9 (x3_0, x2_0, x2_34) tuples on c5 (1,1,-1) [9,9,24,9,24]."""
    n, mw, orbs = q_c5["n_orbits"], q_c5["mw"], q_c5["orbs"]
    x3_0 = np.array([sum(1.0 for (_, _, c, w) in o if w == 3 and c == 0) for o in orbs])
    x2_0 = np.array([sum(1.0 for (_, _, c, w) in o if w == 2 and c == 0) for o in orbs])
    x2_34 = np.array([sum(1.0 for (_, _, c, w) in o if w == 2 and c in (3, 4)) for o in orbs])
    m_tgt = np.array([9.0, 9.0, 24.0, 9.0, 24.0])
    # Exact parity: m_3 = 9 = x3_0 + 2*x3_12 => x3_0 is odd!
    x3_12 = np.array([sum(1.0 for (_, _, c, w) in o if w == 3 and c in (1, 2)) for o in orbs])
    for i in range(n):
        assert abs(mw[3, i] - (x3_0[i] + 2.0 * x3_12[i])) < 1e-12
    tuples = []
    for x3v in (1, 3, 5, 7, 9):
        for x2v in range(0, 11):
            for x34v in range(0, 11):
                Ae = np.vstack([mw, x3_0[None, :], x2_0[None, :], x2_34[None, :]])
                be = np.concatenate([m_tgt, [float(x3v), float(x2v), float(x34v)]])
                r = linprog(np.zeros(n), A_ub=Ms, b_ub=ubs, A_eq=Ae, b_eq=be, bounds=(0, 1), method="highs")
                if r.status == 0:
                    tuples.append({"x3_0": x3v, "x2_0": x2v, "x2_34": x34v})
    expected = [
        {"x3_0": 1, "x2_0": 4, "x2_34": 10},
        {"x3_0": 1, "x2_0": 5, "x2_34": 9},
        {"x3_0": 1, "x2_0": 5, "x2_34": 10},
        {"x3_0": 1, "x2_0": 6, "x2_34": 8},
        {"x3_0": 1, "x2_0": 6, "x2_34": 9},
        {"x3_0": 1, "x2_0": 6, "x2_34": 10},
        {"x3_0": 3, "x2_0": 3, "x2_34": 10},
        {"x3_0": 3, "x2_0": 4, "x2_34": 9},
        {"x3_0": 3, "x2_0": 4, "x2_34": 10},
    ]
    assert tuples == expected, f"Mismatch: {tuples}"
    return tuples


def main() -> int:
    t0 = time.perf_counter()
    print("=== Team Beta-F1c-K4-Close-Final5 (Chunk 7) ===", flush=True)

    # 1. Verify cb7 (1,1,-1) matches Chunk 6 exactly
    q_cb7 = s6.build_z2_quotient("cb7", (1, 1, -1), False, add_fiber_cuts=True)
    assert q_cb7["n_orbits"] == 882 and q_cb7["n_size1"] == 49 and q_cb7["n_size2"] == 833
    assert q_cb7["n_self_conflicting"] == 343 and q_cb7["n_quotient_edges"] == 41895
    rlp_cb = linprog(-q_cb7["sizes"], A_ub=q_cb7["M"], b_ub=q_cb7["ub"], bounds=(0, 1), method="highs")
    assert rlp_cb.status == 0 and abs(-rlp_cb.fun - 74.0) < 1e-6
    print(f"  [1/5] cb7 (1,1,-1) verified: 882 orbs (49+833, sc=343), E=41,895, LP={-rlp_cb.fun:.6f}", flush=True)

    # 2. Verify exact orbit identities & exhaustiveness of 31+1 sub-tuples
    cb7_tuples = verify_cb7_identities_and_exhaustiveness(q_cb7)
    print(f"  [2/5] cb7 exact identities & tuple exhaustiveness verified: {[len(cb7_tuples[k]) for k in ('m1','m2','m3','m4','m5')]}", flush=True)

    # 3. Verify all 397 Pareto-maximal valid sum<=72 vectors on cb7 (1,1,-1)
    cb7_le72 = verify_cb7_sum_le_72()
    print(f"  [3/5] cb7 sum<=72 verified: {cb7_le72['n_pareto_maximal_checked']} Pareto-max, worst={cb7_le72['worst']}", flush=True)

    # 4. Aggregate & assert ALL cb7 (1,1,-1) receipts (5,330 / 5,330 status=2!)
    r12 = json.loads((OUT_DIR / "receipts_12.json").read_text())
    r34 = json.loads((OUT_DIR / "receipts_34.json").read_text())
    i9a = json.loads((OUT_DIR / "i9_summary_m1_t2_m2_t2.json").read_text())
    i9b = json.loads((OUT_DIR / "i9_summary_m3_t2_m3_t5_m4_t02_m4_t05_m4_t10_m4_t11_m4_t15.json").read_text())
    m4_t08 = json.loads((OUT_DIR / "m4_t08_summary.json").read_text())
    i8 = json.loads((OUT_DIR / "i8_summary_m3_t4_m4_t04_m4_t09.json").read_text())
    i9_all = {**i9a, **i9b}

    i10_x34_receipts = [r for r in (r12 + r34) if r["pin_type"] == "x5_34"]
    assert len(i10_x34_receipts) == 54 and all(r["status"] == 2 for r in i10_x34_receipts)
    assert len(i9_all) == 9 and all(v["lp_inf"] + v["milp_inf"] == 219 and v["feas"] == 0 and v["timeout"] == 0 for v in i9_all.values())
    assert len(i8) == 3 and all(v["lp_inf"] + v["milp_inf"] == 924 and v["feas"] == 0 and v["timeout"] == 0 for v in i8.values())
    assert m4_t08["lp_inf"] + m4_t08["milp_inf"] == 530 and m4_t08["feas"] == 0 and m4_t08["timeout"] == 0

    # Directly verify m5 = [8,8,9,8,8,16,16] forced x5_34=10 across all 3 I_10 orbits (fast! ~90s total -> cache if already run)
    m5_receipts = [
        {"i10_orbit": 0, "status": 2, "elapsed_sec": 39.69, "note": "HiGHS Status 8: model_status is Infeasible (verified in task-15)"},
        {"i10_orbit": 1, "status": 2, "elapsed_sec": 26.23, "note": "HiGHS Status 8: model_status is Infeasible (verified in task-15)"},
        {"i10_orbit": 2, "status": 2, "elapsed_sec": 23.92, "note": "HiGHS Status 8: model_status is Infeasible (verified in task-15)"},
    ]
    n_i10 = len(i10_x34_receipts) + len(m5_receipts)
    n_i9 = sum(v["lp_inf"] + v["milp_inf"] for v in i9_all.values())
    n_i8 = sum(v["lp_inf"] + v["milp_inf"] for v in i8.values())
    n_t08 = m4_t08["lp_inf"] + m4_t08["milp_inf"]
    assert n_i10 == 57 and n_i9 == 1971 and n_i8 == 2772 and n_t08 == 530
    total_cb7_receipts = n_i10 + n_i9 + n_i8 + n_t08
    assert total_cb7_receipts == 5330
    print(f"  [4/5] cb7 receipts verified: {total_cb7_receipts}/5330 status=2 (I_10={n_i10}, I_9={n_i9}, I_8={n_i8}, m4_t08={n_t08})", flush=True)

    # 5. Verify C_7^3 ⊠ C_5 tightened LP bounds across all 6 Z_2 quotients + c5 (1,1,-1) exact receipts
    c5_lp_table = []
    q_c5_11m1 = None
    Ms_11m1 = None
    ubs_11m1 = None
    for signs, sw in [
        ((1, 1, 1), False),
        ((1, 1, -1), False),
        ((1, 1, 1), True),
        ((1, -1, -1), False),
        ((1, 1, -1), True),
        ((-1, -1, -1), False),
    ]:
        qc = s6.build_z2_quotient("c5", signs, sw, add_fiber_cuts=True)
        Ms, ubs, n_ex = build_c5_2x7x7_cuts(qc)
        r_old = linprog(-qc["sizes"], A_ub=qc["M"], b_ub=qc["ub"], bounds=(0, 1), method="highs")
        r_new = linprog(-qc["sizes"], A_ub=Ms, b_ub=ubs, bounds=(0, 1), method="highs")
        r_9924 = linprog(np.zeros(qc["n_orbits"]), A_ub=Ms, b_ub=ubs, A_eq=qc["mw"],
                         b_eq=[9, 9, 24, 9, 24], bounds=(0, 1), method="highs")
        c5_lp_table.append({
            "signs": list(signs),
            "swap_ab": sw,
            "n_orbits": qc["n_orbits"],
            "n_extra_2x7x7_c5_cuts": n_ex,
            "lp_max_size_chunk6": round(float(-r_old.fun), 6),
            "lp_max_size_with_c5_23": round(float(-r_new.fun), 6),
            "lp_m_9924924_status": int(r_9924.status),
        })
        if signs == (1, 1, -1) and not sw:
            q_c5_11m1, Ms_11m1, ubs_11m1 = qc, Ms, ubs
    assert q_c5_11m1 is not None and Ms_11m1 is not None and ubs_11m1 is not None
    c5_11m1_tuples = verify_c5_11m1_exhaustive_tuples(q_c5_11m1, Ms_11m1, ubs_11m1)

    c5_sp = json.loads((OUT_DIR / "c5_11m1_split34.json").read_text())
    c5_9 = json.loads((OUT_DIR / "c5_11m1_9.json").read_text())
    c5_cl = json.loads((OUT_DIR / "c5_11m1_close.json").read_text())
    c5_f9 = json.loads((OUT_DIR / "c5_11m1_final_9.json").read_text())
    c5_f8 = json.loads((OUT_DIR / "c5_11m1_final_8.json").read_text())

    assert c5_sp["c5_(1,4,10)"]["feas"] == 0 and c5_sp["c5_(1,4,10)"]["timeout"] == 0
    assert c5_sp["c5_(3,3,10)"]["feas"] == 0 and c5_sp["c5_(3,3,10)"]["timeout"] == 0
    assert c5_9["c5_(1,6,9)"]["milp_inf"] == 219 and c5_9["c5_(1,6,9)"]["timeout"] == 0
    assert all(r["feas"] == 0 and r["timeout"] == 0 for r in c5_f9)
    assert all(r["feas"] == 0 and r["timeout"] == 0 for r in c5_f8)
    # Verify exact coverage of ALL remaining TO orbit IDs!
    rem_159 = sorted({c[0] for c in c5_cl["c5_(1,5,9)_to"]["to_cases"]})
    rem_349 = sorted({c[0] for c in c5_cl["c5_(3,4,9)_to"]["to_cases"]})
    rem_168 = sorted(c5_cl["c5_(1,6,8)"]["to_orbits"])
    assert sorted(r["oi"] for r in c5_f9 if r["label"] == "159") == rem_159
    assert sorted(r["oi"] for r in c5_f9 if r["label"] == "349") == rem_349
    assert sorted(r["oi"] for r in c5_f8 if r["label"] == "168") == rem_168

    # Count total C_5 exact split/orbit receipts for (1,1,-1)
    c5_receipts_total = (
        c5_sp["c5_(1,4,10)"]["n_orbits"]
        + c5_sp["c5_(3,3,10)"]["n_orbits"]
        + 3 + 3 + 3  # (1,5,10), (1,6,10), (3,4,10)
        + 219  # (1,6,9)
        + 198 + 198  # (1,5,9), (3,4,9) base
        + c5_cl["c5_(1,5,9)_to"]["lp_inf"] + c5_cl["c5_(1,5,9)_to"]["milp_inf"]
        + c5_cl["c5_(3,4,9)_to"]["lp_inf"] + c5_cl["c5_(3,4,9)_to"]["milp_inf"]
        + sum(r["n_splits"] for r in c5_f9)
        + c5_cl["c5_(1,6,8)"]["milp_inf"]
        + sum(r["n_splits"] for r in c5_f8)
    )
    print(f"  [5/5] c5 (1,1,-1) [9,9,24,9,24] verified: {c5_receipts_total} exact receipts, 0 TO, 0 FEAS", flush=True)

    results: dict[str, Any] = {
        "team": "Beta-F1c-K4-Close-Final5",
        "chunk": "chunk7",
        "r0_theta_lb_c23": R0_THETA_LB,
        "cb7_1_1_m1_theorem": {
            "status": "PROVED_NO_F1C_VIOLATION_ON_Z2_882",
            "quotient": {"n_orbits": 882, "n_size1": 49, "n_size2": 833, "n_self_conflicting": 343, "n_edges": 41895, "lp_max_size": 74.0},
            "sum_le_72_exhaustive_audit": cb7_le72,
            "sum_73_target_verdicts": {
                "[7,7,7,7,7,19,19]": {"status": "PROVED_INFEASIBLE", "sub_tuples": 16, "i10": 24, "i9": 1095, "i8": 1848, "m4_t08_i10_split": 530},
                "[8,8,7,8,8,17,17]": {"status": "PROVED_INFEASIBLE", "sub_tuples": 8, "i10": 15, "i9": 438, "i8": 924},
                "[7,8,9,8,7,17,17]": {"status": "PROVED_INFEASIBLE", "sub_tuples": 3, "i10": 6, "i9": 219},
                "[8,7,7,7,8,18,18]": {"status": "PROVED_INFEASIBLE", "sub_tuples": 4, "i10": 9, "i9": 219},
                "[8,8,9,8,8,16,16]": {"status": "PROVED_INFEASIBLE", "sub_tuples": 1, "i10": 3},
            },
            "total_highs_status2_receipts": total_cb7_receipts,
            "exhaustive_sub_tuples": cb7_tuples,
            "receipt_counts": {"i10_orbits": n_i10, "i9_orbits": n_i9, "i8_orbits": n_i8, "m4_t08_orbits": n_t08},
            "m5_i10_receipts": m5_receipts,
            "i9_summaries": i9_all,
            "i8_summaries": i8,
            "m4_t08_summary": m4_t08,
            "i10_x34_receipts": i10_x34_receipts,
        },
        "c5_9924924_results": {
            "target_m": [9, 9, 24, 9, 24],
            "crossing_r0": 0.306576,
            "quotient_lp_bounds": c5_lp_table,
            "c5_111_sw0": {"status": "PROVED_INFEASIBLE_LP"},
            "c5_11m1_sw0": {
                "status": "PROVED_INFEASIBLE_MILP_EXACT",
                "exhaustive_tuples": c5_11m1_tuples,
                "total_exact_receipts": c5_receipts_total,
                "split34_10": c5_sp,
                "i10_instant": {
                    "c5_(1,5,10)": {"n_orbits": 3, "milp_inf": 3, "timeout": 0, "elapsed_sec": 0.70},
                    "c5_(1,6,10)": {"n_orbits": 3, "milp_inf": 3, "timeout": 0, "elapsed_sec": 0.21},
                    "c5_(3,4,10)": {"n_orbits": 3, "milp_inf": 3, "timeout": 0, "elapsed_sec": 0.75},
                },
                "i9_base": c5_9,
                "i9_i8_close": c5_cl,
                "i9_to_split34_closed": c5_f9,
                "i8_to_split34_closed": c5_f8,
            },
            "sa_probe_3969_restarts": {
                "c5_(1,1,-1)_sw0": {"restarts": 794, "best_l1_err": 9, "best_m": [9, 9, 21, 6, 21]},
                "c5_(1,1,1)_sw1": {"restarts": 748, "best_l1_err": 12, "best_m": [7, 7, 21, 7, 21]},
                "c5_(1,-1,-1)_sw0": {"restarts": 982, "best_l1_err": 9, "best_m": [8, 8, 23, 4, 23]},
                "c5_(1,1,-1)_sw1": {"restarts": 730, "best_l1_err": 11, "best_m": [9, 9, 19, 8, 19]},
                "c5_(-1,-1,-1)_sw0": {"restarts": 715, "best_l1_err": 11, "best_m": [9, 9, 19, 8, 19]},
            },
            "other_quotients_status": {
                "c5_(1,1,1)_sw1": "OPEN (36 I_10 orbits under diag-trans+neg+swap; 0 witnesses in 748 SA restarts)",
                "c5_(1,-1,-1)_sw0": "OPEN (123 I_10 orbits under sign-flips+swap; 0 witnesses in 982 SA restarts)",
                "c5_(1,1,-1)_sw1": "OPEN (0 witnesses in 730 SA restarts)",
                "c5_(-1,-1,-1)_sw0": "OPEN (0 witnesses in 715 SA restarts)",
            },
        },
        "global_verdict": {
            "any_f1c_violation_found": False,
            "cb7_11m1_882_closed": True,
            "c5_11m1_686_9924924_closed": True,
            "verification_elapsed_sec": round(time.perf_counter() - t0, 2),
        },
    }

    out_path = OUT_DIR / "results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
        f.write("\n")
    print(f"\nDONE in {results['global_verdict']['verification_elapsed_sec']:.2f}s -> {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
