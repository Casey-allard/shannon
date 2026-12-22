#!/usr/bin/env python3
"""Chunk 11 verification & results aggregator for Team Beta-F1c-K5-Or-Unconstrained-C5.

Covers:
  Goal A — Unconstrained (ZERO Z_2 assumption) C_7^3 ⊠ C_5 (1,715 vertices):
    1. Exact structural theorem for any unconstrained [a,a,33-a,a,33-a] IS:
       - F_0 subset R(F_1), F_4 subset R(F_3),
       - all 9 non-(2,4) pairwise intersections empty, |F_2 cap F_4| <= 33 - 2a,
       - bipartite perfect matchings F_1 <-> F_3 and F_0 <-> F_3.
       Verified on 4/4 Chunk 6 witnesses.
    2. Exact 33-IS rigidity profile across all 1,016 canonical Aut(C_7^3) orbits.
    3. Verification (0 edges) & CLARABEL h_D(m) certification of all unconstrained
       C++ plateau-LS and y*-guided witnesses (best |I|=73, best h_D=33.527625 < 34.609029).
       Note: unconstrained [9,9,24,9,24] remains OPEN (no witness found, no Z_2-free proof).

  Goal B — First k=5 probe on C_7^4 ⊠ Cbar_7 (16,807 vertices):
    1. Exact F1c crossing thresholds in D(Cbar_7) = TH(C_7) cap {y>=0 : 1^T y <= 1/r_0}.
    2. PROVED: 100% of ALL Z_7^2-translation-invariant ISs (all 138,768 2D subspaces of F_7^5)
       have |I| <= 196 and h_D(m) <= 98.0 < 112.785315 = r_0^-4:
         - Case 1 (P subset F_7^4 x {0}): 105 valid {0,49,98}^7 profiles, max sum=196, max h_D=98.0.
         - Case 2 (2,744 canonical RREF quotients, 1,650 conflict-free): exact max alpha=4 (|I|=196),
           independently cross-checked on 5 quotients with HiGHS MILP.
    3. Exhaustive 35-class Z_7 Cayley quotient scan (2,401 verts each): best q=33 (|I|=231).
    4. Full 16,807-vertex y*-guided LS, 231-perturbation climb, and 6 canonical Z_2 quotients:
       all witnesses verified 0-edge in Python and certified in D(Cbar_7) with CLARABEL.
       Best found: |I|=231, m=[33]*7, h_D=107.541745, lhs=0.953508, max_r0=0.311766.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, brentq, milp
from scipy.sparse import coo_matrix

OUT_DIR = Path(__file__).resolve().parent
BASE_DIR = OUT_DIR.parents[1]
CHUNK6_DIR = BASE_DIR / "chunk6" / "beta_f1c_k4_exact"
CHUNK10_DIR = BASE_DIR / "chunk10" / "beta_f1c_last3_c5"

sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

R0 = float(s6.R0_THETA_LB)
C5 = s6.adj_cycle(5)
C5BAR = s6.adj_comp(C5)
C7 = s6.adj_cycle(7)
C7BAR = s6.adj_comp(C7)


def c7_cl(x: int, y: int) -> bool:
    return (x - y) % 7 in (0, 1, 6)


def cb7_cl(x: int, y: int) -> bool:
    return (x - y) % 7 in (0, 2, 3, 4, 5)


def c5_cl(x: int, y: int) -> bool:
    return (x - y) % 5 in (0, 1, 4)


def adj3(u: int, v: int) -> bool:
    if u == v:
        return False
    return (
        c7_cl(u // 49, v // 49)
        and c7_cl((u // 7) % 7, (v // 7) % 7)
        and c7_cl(u % 7, v % 7)
    )


def verify_c5_is(verts: list[int]) -> list[int]:
    assert len(verts) == len(set(verts)), "Duplicate vertex in C_7^3 x C_5 IS!"
    m = [0, 0, 0, 0, 0]
    coords = []
    for v in verts:
        w = v % 5
        t = v // 5
        c = t % 7
        t //= 7
        b = t % 7
        a = t // 7
        assert 0 <= a < 7 and 0 <= b < 7 and 0 <= c < 7 and 0 <= w < 5
        coords.append((a, b, c, w))
        m[w] += 1
    for i in range(len(coords)):
        a1, b1, c1, w1 = coords[i]
        for j in range(i + 1, len(coords)):
            a2, b2, c2, w2 = coords[j]
            if c5_cl(w1, w2) and c7_cl(a1, a2) and c7_cl(b1, b2) and c7_cl(c1, c2):
                raise AssertionError(f"Edge in C_7^3 x C_5 IS: {coords[i]} - {coords[j]}")
    return m


def verify_cb7_is(verts: list[int]) -> list[int]:
    assert len(verts) == len(set(verts)), "Duplicate vertex in C_7^4 x Cbar_7 IS!"
    m = [0] * 7
    coords = []
    for v in verts:
        w = v % 7
        t = v // 7
        d = t % 7
        c = (t // 7) % 7
        b = (t // 49) % 7
        a = t // 343
        assert 0 <= a < 7 and 0 <= b < 7 and 0 <= c < 7 and 0 <= d < 7 and 0 <= w < 7
        coords.append((a, b, c, d, w))
        m[w] += 1
    for i in range(len(coords)):
        a1, b1, c1, d1, w1 = coords[i]
        for j in range(i + 1, len(coords)):
            a2, b2, c2, d2, w2 = coords[j]
            if cb7_cl(w1, w2) and c7_cl(a1, a2) and c7_cl(b1, b2) and c7_cl(c1, c2) and c7_cl(d1, d2):
                raise AssertionError(f"Edge in C_7^4 x Cbar_7 IS: {coords[i]} - {coords[j]}")
    return m


def certify_c5_profile(m: list[int]) -> dict[str, Any]:
    h_d, y_d, st = s6.th_support(C5BAR, m, None)
    cert = s6.certify_y_in_D(C5, y_d, None)
    lhs = float((R0 ** 3) * h_d)
    max_r0 = float(h_d ** (-1.0 / 3.0))
    return {
        "m": [int(x) for x in m],
        "sum_m": int(sum(m)),
        "h_D": float(h_d),
        "status": st,
        "y_star": [float(x) for x in y_d],
        "lhs_at_r0": lhs,
        "max_r0": max_r0,
        "beats_f1c": bool(lhs > 1.0),
        "cert": cert,
    }


def certify_cb7_profile(m: list[int]) -> dict[str, Any]:
    h_d, y_d, st = s6.th_support(C7, m, 1.0 / R0)
    cert = s6.certify_y_in_D(C7BAR, y_d, R0)
    lhs = float((R0 ** 4) * h_d)
    max_r0 = float(
        brentq(lambda r: (r ** 4) * s6.th_support(C7, m, 1.0 / r)[0] - 1.0, 0.25, 0.35, xtol=1e-8)
    )
    h_th, _, _ = s6.th_support(C7, m, None)
    return {
        "m": [int(x) for x in m],
        "sum_m": int(sum(m)),
        "h_D": float(h_d),
        "h_TH": float(h_th),
        "status": st,
        "y_star": [float(x) for x in y_d],
        "lhs_at_r0": lhs,
        "max_r0": max_r0,
        "beats_f1c": bool(lhs > 1.0),
        "cert": cert,
    }


def has_bipartite_pm(A: set[int], B: set[int]) -> bool:
    al, bl = sorted(A), sorted(B)
    if len(al) != len(bl):
        return False
    return any(all(adj3(al[i], p[i]) for i in range(len(al))) for p in itertools.permutations(bl))


def verify_c5_structural_theorem() -> list[dict[str, Any]]:
    out = []
    for label, src, verts in s6.C5_WITNESSES:
        F = [set() for _ in range(5)]
        for v in verts:
            F[v % 5].add(v // 5)
        m = [len(F[w]) for w in range(5)]
        if m[2] + m[3] != 33:
            continue
        a = m[0]
        R1 = {u for u in range(343) if all(u != v and not adj3(u, v) for v in F[1])}
        R3 = {u for u in range(343) if all(u != v and not adj3(u, v) for v in F[3])}
        f0_in_r1 = F[0].issubset(R1)
        f4_in_r3 = F[4].issubset(R3)
        non_24_empty = all(
            len(F[i] & F[j]) == 0
            for i in range(5)
            for j in range(i + 1, 5)
            if (i, j) != (2, 4)
        )
        m24 = len(F[2] & F[4])
        m24_ok = m24 <= 33 - 2 * a
        pm13 = has_bipartite_pm(F[1], F[3])
        pm03 = has_bipartite_pm(F[0], F[3])
        assert f0_in_r1 and f4_in_r3 and non_24_empty and m24_ok and pm13 and pm03
        out.append({
            "label": label,
            "source": src,
            "m": m,
            "f0_subset_R1": f0_in_r1,
            "f4_subset_R3": f4_in_r3,
            "all_non_24_disjoint": non_24_empty,
            "f2_cap_f4": m24,
            "f2_cap_f4_bound": 33 - 2 * a,
            "pm_f1_f3": pm13,
            "pm_f0_f3": pm03,
        })
    return out


def verify_33is_rigidity() -> dict[str, Any]:
    orbs = json.loads((CHUNK10_DIR / "k33_aut_orbits.json").read_text())
    assert len(orbs) == 1016
    coords = [(v // 49, (v // 7) % 7, v % 7) for v in range(343)]
    ncl = [0] * 343
    for u in range(343):
        x1, y1, z1 = coords[u]
        mask = 0
        for v in range(343):
            x2, y2, z2 = coords[v]
            if (x1 - x2) % 7 in (0, 1, 6) and (y1 - y2) % 7 in (0, 1, 6) and (z1 - z2) % 7 in (0, 1, 6):
                mask |= 1 << v
        ncl[u] = mask

    d1_hist: Counter[int] = Counter()
    ext_deg_hist: Counter[int] = Counter()
    for K in orbs:
        kset = set(K)
        d1 = 0
        for u in range(343):
            if u in kset:
                continue
            d = sum(1 for v in K if (ncl[v] >> u) & 1)
            ext_deg_hist[d] += 1
            if d == 1:
                d1 += 1
        d1_hist[d1] += 1
    total_d1 = sum(k * v for k, v in d1_hist.items())
    return {
        "n_orbits": len(orbs),
        "ext_1swap_min": min(d1_hist),
        "ext_1swap_max": max(d1_hist),
        "ext_1swap_avg": float(total_d1 / len(orbs)),
        "orbits_with_1swap": int(sum(v for k, v in d1_hist.items() if k > 0)),
        "ext_1swap_hist": {str(k): int(d1_hist[k]) for k in sorted(d1_hist)},
        "ext_deg_to_K_hist": {str(k): int(ext_deg_hist[k]) for k in sorted(ext_deg_hist)},
    }


def verify_z72_case1_proof() -> dict[str, Any]:
    k3_triples = [(i, (i + 2) % 7, (i + 4) % 7) for i in range(7)] + [
        (i, (i + 2) % 7, (i + 5) % 7) for i in range(7)
    ]
    valid = []
    for m in itertools.product((0, 49, 98), repeat=7):
        if sum(m) == 0:
            continue
        if any(m[i] + m[j] + m[k] > 98 for (i, j, k) in k3_triples):
            continue
        valid.append(m)
    max_sum = max(sum(m) for m in valid)
    assert max_sum == 196
    seen = set()
    orbits_checked = []
    max_h = 0.0
    for m in valid:
        if sum(m) < 147:
            continue
        canon = min(m[k:] + m[:k] for k in range(7))
        if canon in seen:
            continue
        seen.add(canon)
        rec = certify_cb7_profile(list(canon))
        assert not rec["beats_f1c"]
        if rec["h_D"] > max_h:
            max_h = rec["h_D"]
        orbits_checked.append({
            "m": rec["m"],
            "sum_m": rec["sum_m"],
            "h_D": rec["h_D"],
            "lhs_at_r0": rec["lhs_at_r0"],
            "max_r0": rec["max_r0"],
            "th_gauge": rec["cert"]["th_gauge"],
        })
    return {
        "n_valid_nonzero_profiles": len(valid),
        "max_sum_m": max_sum,
        "n_orbits_sum_ge_147_certified": len(orbits_checked),
        "max_h_D": float(max_h),
        "r0_inv_4": float(R0 ** -4),
        "orbits_checked": orbits_checked,
    }


def highs_solve_z72_quotient(a: list[int], b: list[int]) -> tuple[int, int]:
    piv = next(k for k in range(4) if a[k] != 0)
    np_idx = [k for k in range(4) if k != piv]
    diffs: set[int] = set()
    for dw in (0, 2, 3, 4, 5):
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                for dc in (-1, 0, 1):
                    for dd in (-1, 0, 1):
                        arr = [da % 7, db % 7, dc % 7, dd % 7]
                        for k in range(4):
                            arr[k] = (arr[k] - dw * b[k]) % 7
                        t = arr[piv]
                        for k in range(4):
                            arr[k] = (arr[k] - t * a[k]) % 7
                        qid = (arr[np_idx[0]] * 7 + arr[np_idx[1]]) * 7 + arr[np_idx[2]]
                        if qid == 0:
                            if not (dw == 0 and da == 0 and db == 0 and dc == 0 and dd == 0):
                                return -1, 0
                        else:
                            diffs.add(qid)
    rem = [u for u in range(1, 343) if u not in diffs]
    ri, rj, rv = [], [], []
    rc = 0
    for i in range(len(rem)):
        u = rem[i]
        x1, y1, z1 = u // 49, (u // 7) % 7, u % 7
        for j in range(i + 1, len(rem)):
            v = rem[j]
            x2, y2, z2 = v // 49, (v // 7) % 7, v % 7
            df = (((x2 - x1) % 7) * 7 + ((y2 - y1) % 7)) * 7 + ((z2 - z1) % 7)
            if df in diffs:
                ri.extend((rc, rc))
                rj.extend((i, j))
                rv.extend((1.0, 1.0))
                rc += 1
    M = coo_matrix((rv, (ri, rj)), shape=(rc, len(rem))).tocsc()
    res = milp(
        c=-np.ones(len(rem)),
        constraints=LinearConstraint(M, -np.inf, 1.0),
        integrality=np.ones(len(rem)),
        bounds=Bounds(0.0, 1.0),
    )
    assert res.success, f"HiGHS failed: {res.message}"
    return len(diffs), 1 + int(round(-res.fun))


def main() -> None:
    t0 = time.time()

    # ------------------------------------------------------------------
    # GOAL A: C_7^3 ⊠ C_5 Unconstrained + Structural Theorem + Rigidity
    # ------------------------------------------------------------------
    c5_target_cert = certify_c5_profile([9, 9, 24, 9, 24])
    c5_struct_pc = verify_c5_structural_theorem()
    c5_rigidity = verify_33is_rigidity()

    d_c5_sw = json.loads((OUT_DIR / "c5_swap_exact_results.json").read_text())
    d_c5_ys = json.loads((OUT_DIR / "c5_ystar_results.json").read_text())

    c5_witness_records = []
    seen_c5_m: set[tuple[int, ...]] = set()
    best_c5_h_rec: dict[str, Any] | None = None
    best_c5_sz = 0

    for src_tag, lst in [("plateau_ls", d_c5_sw["plateau_ls"]), ("ystar_ls", d_c5_ys["ystar_ls"])]:
        for r in lst:
            m = verify_c5_is(r["witness"])
            assert m == r["best_m"] and sum(m) == r["best_size"]
            if sum(m) > best_c5_sz:
                best_c5_sz = sum(m)
            mt = tuple(m)
            if mt in seen_c5_m:
                continue
            seen_c5_m.add(mt)
            cert = certify_c5_profile(m)
            rec = {
                "source": src_tag,
                "run_name": r["name"],
                "size": int(sum(m)),
                "m": m,
                "zero_edges_verified": True,
                "witness": r["witness"],
                "f1c": cert,
            }
            c5_witness_records.append(rec)
            if best_c5_h_rec is None or cert["h_D"] > best_c5_h_rec["f1c"]["h_D"]:
                best_c5_h_rec = rec

    # Also certify Chunk 6 reference witness m=[3,3,30,3,30]
    c6_ref_m = verify_c5_is(s6.C5_WITNESSES[0][2])
    c6_ref_cert = certify_c5_profile(c6_ref_m)

    # ------------------------------------------------------------------
    # GOAL B: C_7^4 ⊠ Cbar_7 (16,807 vertices) — Z_7^2 Proof + Z_7 + Z_2 + Full
    # ------------------------------------------------------------------
    cb7_thresholds = {
        name: certify_cb7_profile(prof)
        for name, prof in [
            ("bal_240", [35, 35, 34, 34, 34, 34, 34]),
            ("bal_242", [35, 35, 35, 35, 34, 34, 34]),
            ("bal_243", [35, 35, 35, 35, 35, 34, 34]),
            ("bal_244", [35, 35, 35, 35, 35, 35, 34]),
            ("bal_245", [35, 35, 35, 35, 35, 35, 35]),
            ("skew_18_72", [18, 18, 18, 18, 18, 72, 72]),
            ("skew_20_68", [20, 20, 20, 20, 20, 68, 68]),
            ("skew_24_60", [24, 24, 24, 24, 24, 60, 60]),
            ("skew_30_48", [30, 30, 30, 30, 30, 48, 48]),
        ]
    }

    z72_case1 = verify_z72_case1_proof()

    d_k5_z72 = json.loads((OUT_DIR / "k5_cb7_z72_ystar_results.json").read_text())
    z72_verified_witnesses = []
    for w in d_k5_z72["z72_best_witnesses"][:5]:
        m = verify_cb7_is(w["lifted_verts"])
        assert sum(m) == 196 and m == [28] * 7
        z72_verified_witnesses.append({
            "a": w["a"],
            "b": w["b"],
            "deg": w["deg"],
            "exact_alpha": w["exact_alpha"],
            "lifted_size": len(w["lifted_verts"]),
            "m": m,
            "zero_edges_verified": True,
        })
    highs_z72_audits = []
    for w in d_k5_z72["z72_best_witnesses"][:5]:
        deg_h, al_h = highs_solve_z72_quotient(w["a"], w["b"])
        assert deg_h == w["deg"] and al_h == w["exact_alpha"] == 4
        highs_z72_audits.append({
            "a": w["a"],
            "b": w["b"],
            "deg": deg_h,
            "highs_exact_alpha": al_h,
            "cpp_exact_alpha": w["exact_alpha"],
            "exact_match": True,
        })

    z72_alpha4_f1c = certify_cb7_profile([28] * 7)

    d_k5_z7 = json.loads((OUT_DIR / "k5_cb7_results.json").read_text())
    n_z7_231_verified = 0
    z7_table = []
    sample_231_witness: list[int] = []
    for r in d_k5_z7["z7_quotients"]:
        if r["lifted_verts"]:
            mv = verify_cb7_is(r["lifted_verts"])
            assert sum(mv) == r["lifted_size"]
            if r["lifted_size"] == 231:
                assert mv == [33] * 7
                n_z7_231_verified += 1
                if not sample_231_witness:
                    sample_231_witness = r["lifted_verts"]
        z7_table.append({
            "s": r["s"],
            "n_valid": r["n_valid"],
            "deg": r["deg"],
            "best_q": r["best_q"],
            "lifted_size": r["lifted_size"],
        })

    d_k5_pz = json.loads((OUT_DIR / "k5_cb7_perturb_z2_results.json").read_text())
    p231_m = verify_cb7_is(d_k5_pz["perturb_231_best"]["witness"])
    assert p231_m == d_k5_pz["perturb_231_best"]["m"] and sum(p231_m) == 231

    cb7_witness_records = []
    best_cb7_sz = 0
    best_cb7_h_rec: dict[str, Any] | None = None
    seen_cb7_m: set[tuple[int, ...]] = set()

    all_cb7_candidates: list[tuple[str, str, list[int]]] = [
        ("z7_s0001_lift", "s=(0,0,0,1)", sample_231_witness),
        ("perturb_231", "231_perturb", d_k5_pz["perturb_231_best"]["witness"]),
    ]
    for r in d_k5_z7["full_hunt"]:
        all_cb7_candidates.append(("full_hunt", r["name"], r["witness"]))
    for r in d_k5_z72["ystar_full_hunt"]:
        all_cb7_candidates.append(("ystar_full", r["name"], r["witness"]))
    for r in d_k5_pz["z2_quotients"]:
        all_cb7_candidates.append((f"z2_{r['quotient']}", r["weight"], r["witness"]))

    for src, nm, verts in all_cb7_candidates:
        m = verify_cb7_is(verts)
        if sum(m) > best_cb7_sz:
            best_cb7_sz = sum(m)
        mt = tuple(m)
        if mt in seen_cb7_m:
            continue
        seen_cb7_m.add(mt)
        cert = certify_cb7_profile(m)
        rec = {
            "source": src,
            "run_name": nm,
            "size": int(sum(m)),
            "m": m,
            "zero_edges_verified": True,
            "witness": verts,
            "f1c": cert,
        }
        cb7_witness_records.append(rec)
        if best_cb7_h_rec is None or cert["h_D"] > best_cb7_h_rec["f1c"]["h_D"]:
            best_cb7_h_rec = rec

    assert best_c5_h_rec is not None and best_cb7_h_rec is not None

    results = {
        "team": "Beta-F1c-K5-Or-Unconstrained-C5",
        "chunk": "chunk11",
        "constants": {
            "vartheta_c7": float(s6.VARTHETA_C7),
            "theta_lb_c23": float(s6.THETA_LB_C23),
            "r0_theta_lb": R0,
            "one_over_r0": float(1.0 / R0),
            "r0_inv_3": float(R0 ** -3),
            "r0_inv_4": float(R0 ** -4),
        },
        "goal_a_c5_unconstrained": {
            "verdict": "OPEN_NO_WITNESS_FOUND",
            "target_m_9924924_f1c": c5_target_cert,
            "chunk6_ref_3330330_f1c": c6_ref_cert,
            "structural_theorem_positive_controls": c5_struct_pc,
            "k33_rigidity_across_1016_orbits": c5_rigidity,
            "c5_swap_12_max_disjoint_sum": int(d_c5_sw["max_disjoint_12swap_sum"]),
            "best_unconstrained_size_found": int(best_c5_sz),
            "best_unconstrained_h_D": float(best_c5_h_rec["f1c"]["h_D"]),
            "best_unconstrained_m": best_c5_h_rec["m"],
            "best_unconstrained_max_r0": float(best_c5_h_rec["f1c"]["max_r0"]),
            "any_f1c_kill_witness_found": any(r["f1c"]["beats_f1c"] for r in c5_witness_records),
            "verified_witnesses": c5_witness_records,
        },
        "goal_b_k5_c7_4_cbar7": {
            "verdict": "Z7_2_100PCT_CLOSED_AND_PROBE_BELOW_THRESHOLD",
            "f1c_thresholds": cb7_thresholds,
            "z7_2_exhaustive_proof": {
                "verdict": "PROVED_ALL_Z7_2_SUBGROUPS_MAX_SIZE_196_MAX_HD_98",
                "case1_P_in_F7_4_x_0": z72_case1,
                "case2_P_hits_w": {
                    "total_canonical_rref_quotients": int(d_k5_z72["z72_total_checked"]),
                    "conflict_free_quotients": int(d_k5_z72["z72_conflict_free"]),
                    "max_exact_alpha": int(d_k5_z72["z72_max_exact_alpha"]),
                    "hits_ge_5": int(d_k5_z72["z72_hits_ge5"]),
                    "exact_alpha_hist": d_k5_z72["z72_alpha_hist"],
                    "alpha4_m28_f1c": z72_alpha4_f1c,
                    "top5_witnesses_verified": z72_verified_witnesses,
                    "highs_independent_audits": highs_z72_audits,
                },
            },
            "z7_35_class_scan": {
                "n_classes": len(z7_table),
                "n_conflict_free": sum(1 for r in z7_table if r["n_valid"] > 0),
                "max_q_found": max(r["best_q"] for r in z7_table),
                "n_231_lifts_verified_zero_edges": n_z7_231_verified,
                "table": z7_table,
            },
            "best_k5_size_found": int(best_cb7_sz),
            "best_k5_h_D": float(best_cb7_h_rec["f1c"]["h_D"]),
            "best_k5_m": best_cb7_h_rec["m"],
            "best_k5_lhs_at_r0": float(best_cb7_h_rec["f1c"]["lhs_at_r0"]),
            "best_k5_max_r0": float(best_cb7_h_rec["f1c"]["max_r0"]),
            "any_f1c_kill_witness_found": any(r["f1c"]["beats_f1c"] for r in cb7_witness_records),
            "verified_witnesses": cb7_witness_records,
        },
        "elapsed_sec": round(time.time() - t0, 3),
    }

    payload = json.dumps(results, indent=2, allow_nan=False)
    (OUT_DIR / "results.json").write_text(payload + "\n")

    print("=== CHUNK 11 VERIFICATION SUMMARY ===")
    print(f"Goal A (C_7^3 x C_5 unconstrained):")
    print(f"  Target [9,9,24,9,24]: h_D={c5_target_cert['h_D']:.8f}, lhs={c5_target_cert['lhs_at_r0']:.8f}, max_r0={c5_target_cert['max_r0']:.8f}")
    print(f"  Structural theorem PCs: {len(c5_struct_pc)}/4 PASS")
    print(f"  Best unconstrained |I|={best_c5_sz}, best h_D={best_c5_h_rec['f1c']['h_D']:.8f} ({best_c5_h_rec['m']}), max_r0={best_c5_h_rec['f1c']['max_r0']:.8f}")
    print(f"  Unique verified witnesses: {len(c5_witness_records)}, any kill={results['goal_a_c5_unconstrained']['any_f1c_kill_witness_found']}")
    print(f"Goal B (C_7^4 x Cbar_7, 16,807 verts):")
    print(f"  Z_7^2 exhaustive proof: Case 1 max sum={z72_case1['max_sum_m']} (max h_D={z72_case1['max_h_D']:.4f}); "
          f"Case 2 {d_k5_z72['z72_conflict_free']}/{d_k5_z72['z72_total_checked']} cf, max alpha={d_k5_z72['z72_max_exact_alpha']} (|I|=196), "
          f"{len(highs_z72_audits)}/5 HiGHS PASS")
    print(f"  Z_7 35-class scan: max q={results['goal_b_k5_c7_4_cbar7']['z7_35_class_scan']['max_q_found']} (|I|=231), {n_z7_231_verified} lifts 0-edge PASS")
    print(f"  Best k=5 |I|={best_cb7_sz}, best h_D={best_cb7_h_rec['f1c']['h_D']:.8f} ({best_cb7_h_rec['m']}), "
          f"lhs={best_cb7_h_rec['f1c']['lhs_at_r0']:.8f}, max_r0={best_cb7_h_rec['f1c']['max_r0']:.8f}")
    print(f"  Unique verified witnesses: {len(cb7_witness_records)}, any kill={results['goal_b_k5_c7_4_cbar7']['any_f1c_kill_witness_found']}")
    print(f"Saved results.json ({len(payload)} bytes) in {results['elapsed_sec']:.2f} s")


if __name__ == "__main__":
    main()
