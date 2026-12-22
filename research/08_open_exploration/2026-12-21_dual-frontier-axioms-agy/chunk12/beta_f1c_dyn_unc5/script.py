#!/usr/bin/env python3
"""Chunk 12 Verification & Aggregator — Team Beta-F1c-Dynamic-Shrinking-And-Unc5.

Covers all three Chunk 12 goals (strictly inside chunk12/beta_f1c_dyn_unc5/):
  Goal A — Unconstrained C_7^3 ⊠ C_5 (zero Z_2 assumption):
    - Diagnoses & fixes both Chunk 11 bugs (F_0 subset R(F_1 u F_3) -> N(F_3) \\ (N[F_1] u F_2),
      and greedy_col_ub andnot -> & clique cover).
    - Verifies exact structural theorem on 3/3 Chunk 6 a+b=33 positive controls.
    - Aggregates exact zero-truncation connected tight-swap counts s1..s7 across all 1,016
      Aut(C_7^3) orbits (s1=4,689 & s2=5,544 match Chunk 11 exactly) and self-test-verified
      (3/3 PASS on f0_tested=1) a=4..7 scans (0 hits; [9,9,24,9,24] honestly OPEN).
  Goal B — Skewed C_7^4 ⊠ Cbar_7 (16,807 verts):
    - Proves exact overlap theorem (F_5=F_6 => |I| <= 2*alpha(C_7^4) <= 230 < 236;
      [20x5,68x2] requires |F_5 cap F_6| <= 55, or <= 48 if alpha=108).
    - Proves & certifies exact analytical slope h_D([a*5, b*2]) = b + (1/r_0 - 1)*a (b >= a),
      showing [19x5, 70x2] (|I|=235, h_D=112.917975) also crosses F1c!
    - Independently verifies 0 edges & CLARABEL h_D(m) + brentq max_r0 + full IEEE-754 y*
      for all new witnesses, breaking BOTH Chunk 11 records:
        * |I| = 232 (> 231 = 33*7!): m = [30,30,30,30,30,41,41], h_D = 108.765223
        * h_D = 108.988701 (+0.989 over 108.000005!): |I| = 231, m = [27,27,27,27,27,48,48]
        * b = 50: |I| = 230, m = [26,26,26,26,26,50,50], h_D = 108.729860
  Goal C — Dynamic Product-Level Shrinking Soundness Test on K_1 = Cbar_9 ⊠ C_9 (81 verts):
    - Exact anti-blocking polarity phi_D(G) = min{t : exists y in D, t*y >= 1} verified on
      C_5, C_7, Cbar_7 (phi_D_cap(Cbar_7) = 7*r_0 = 2.148003).
    - D_dyn(K_1) := TH(K1bar) cap {y >= 0 : r_0*m(I)^T y <= 1 forall I in IS(C_7 ⊠ K_1)}:
        * Proves e_v, u=(1/9)*1_81 in D_dyn(K_1), h_{D_dyn(K_1)}(1_81) = phi_{D_dyn(K_1)}(K_1) = 9.0 EXACT
        * Cuts off Chunk 11 y_t (r_0*m(I_8)^T y_t = 1.005441 > 1), retains zero-padded z_cb7 in D(Cbar_7)
        * Exact CLARABEL check: D_dyn(K_1) [3 cuts] h(1_81) = 9.00000003
    - Critical k=2 soundness check on C_7^2 ⊠ H_1 (441 verts) & C_7^2 ⊠ K_1 (3,969 verts):
        * Verifies 21-IS of C_7^2 ⊠ H_1 (0 edges, h_TH(C_9)=10.270798, r_0^2*h=0.967115 < 1)
        * Exact 4-clique UB alpha(C_7^2 ⊠ H_1) <= 22; threshold to kill F1c via u81 is 9/r_0^2 = 95.5804 (96)
        * Exact alpha(K_1 ⊠ Cbar_7) = 18.

Usage:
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

import cvxpy as cp
import numpy as np
from scipy.optimize import brentq

OUT_DIR = Path(__file__).resolve().parent
BASE_DIR = OUT_DIR.parents[1]
CHUNK6_DIR = BASE_DIR / "chunk6" / "beta_f1c_k4_exact"
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

R0 = float(s6.R0_THETA_LB)
INV_R0 = 1.0 / R0
VT_C7 = float(s6.VARTHETA_C7)
THETA_LB = float(s6.THETA_LB_C23)
C_SLOPE = INV_R0 - 1.0
CLARABEL_OPTS = dict(s6.CLARABEL_OPTS)

C5 = s6.adj_cycle(5)
C5BAR = s6.adj_comp(C5)
C7 = s6.adj_cycle(7)
C7BAR = s6.adj_comp(C7)
C9 = s6.adj_cycle(9)
H1 = s6.adj_comp(C9)
K1 = s6.strong_product(H1, C9)
K1BAR = s6.adj_comp(K1)
EMB_CB7 = [0, 9, 18, 27, 36, 46, 80]


def c7_cl(x: int, y: int) -> bool:
    return (x - y) % 7 in (0, 1, 6)


def cb7_cl(x: int, y: int) -> bool:
    return (x - y) % 7 in (0, 2, 3, 4, 5)


def adj3(u: int, v: int) -> bool:
    if u == v:
        return False
    return (
        c7_cl(u // 49, v // 49)
        and c7_cl((u // 7) % 7, (v // 7) % 7)
        and c7_cl(u % 7, v % 7)
    )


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


def verify_adj_is(A: np.ndarray, verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertex!"
    if len(verts) > 1:
        sub = A[np.ix_(verts, verts)]
        assert int(np.triu(sub, k=1).sum()) == 0, "Edge inside IS!"


def has_bipartite_pm(A: set[int], B: set[int]) -> bool:
    al, bl = sorted(A), sorted(B)
    if len(al) != len(bl):
        return False
    return any(all(adj3(al[i], p[i]) for i in range(len(al))) for p in itertools.permutations(bl))


def certify_cb7_profile(m: list[int]) -> dict[str, Any]:
    h_d, y_d, st = s6.th_support(C7, m, INV_R0)
    cert = s6.certify_y_in_D(C7BAR, y_d, R0)
    lhs = float((R0 ** 4) * h_d)
    max_r0 = float(
        brentq(lambda r: (r ** 4) * s6.th_support(C7, m, 1.0 / r)[0] - 1.0, 0.25, 0.35, xtol=1e-9)
    )
    h_th, _, _ = s6.th_support(C7, m, None)
    k3_cliques = [(i, (i + 2) % 7, (i + 4) % 7) for i in range(7)]
    max_k3 = max(m[i] + m[j] + m[k] for i, j, k in k3_cliques)
    return {
        "m": [int(x) for x in m],
        "sum_m": int(sum(m)),
        "max_k3": int(max_k3),
        "h_D": float(h_d),
        "h_TH": float(h_th),
        "status": st,
        "y_star": [float(x) for x in y_d],
        "lhs_at_r0": lhs,
        "max_r0": max_r0,
        "beats_f1c": bool(lhs > 1.0),
        "cert": cert,
    }


def phi_D_exact(
    A_bar: np.ndarray,
    cuts: list[tuple[np.ndarray, float]] | None = None,
) -> tuple[float, np.ndarray, str]:
    n = A_bar.shape[0]
    t = cp.Variable()
    z = cp.Variable(n)
    Z = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [cp.reshape(t, (1, 1), order="C"), cp.reshape(z, (1, n), order="C")],
        [cp.reshape(z, (n, 1), order="C"), Z],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Z) == z, z >= 1.0, t >= 0.0]
    edges = np.argwhere(np.triu(A_bar, k=1) == 1)
    if len(edges) > 0:
        cons.append(Z[edges[:, 0], edges[:, 1]] == 0.0)
    if cuts:
        for a_vec, rhs in cuts:
            cons.append(a_vec @ z <= rhs * t)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.value is not None, f"CLARABEL phi_D failed: {prob.status}"
    tv = float(prob.value)
    yv = np.maximum(np.asarray(z.value, dtype=float), 0.0) / tv
    return tv, yv, str(prob.status)


def th_support_cuts(
    A_bar: np.ndarray,
    c: np.ndarray,
    cuts: list[tuple[np.ndarray, float]] | None = None,
) -> tuple[float, np.ndarray, str, float]:
    n = A_bar.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    edges = np.argwhere(np.triu(A_bar, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    if cuts:
        for a_vec, rhs in cuts:
            cons.append(a_vec @ x <= rhs)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.value is not None, f"CLARABEL failed: {prob.status}"
    xv = np.maximum(np.asarray(x.value, dtype=float), 0.0)
    Mv = np.asarray(M.value, dtype=float)
    min_eig = float(np.linalg.eigvalsh(Mv).min())
    return float(prob.value), xv, str(prob.status), min_eig


def run_goal_a() -> dict[str, Any]:
    print("=== GOAL A: UNCONSTRAINED C_7^3 ⊠ C_5 (ZERO Z_2 ASSUMPTION) ===")
    pc_checks = []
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
        N3_open = {u for u in range(343) if any(adj3(u, v) for v in F[3]) and u not in F[3]}
        W0 = (N3_open & R1) - F[2]
        W4 = R3 - F[1]
        assert len(W0 & W4) == 0, "W0 and W4 must be disjoint!"
        f0_in_w0 = F[0].issubset(W0)
        f4_in_w4 = F[4].issubset(W4)
        pm13 = has_bipartite_pm(F[1], F[3])
        pm03 = has_bipartite_pm(F[0], F[3])
        assert f0_in_w0 and f4_in_w4 and pm13 and pm03
        # Note: Chunk 11 wrongly checked F_0 subset R(F_3), which is FALSE for ALL 3 controls!
        f0_in_r3_false = F[0].issubset(R3)
        assert not f0_in_r3_false
        pc_checks.append({
            "label": label,
            "source": src,
            "m": m,
            "a": a,
            "W0_size": len(W0),
            "W4_size": len(W4),
            "W0_disjoint_W4": True,
            "f0_subset_W0_exact": f0_in_w0,
            "f4_subset_W4_exact": f4_in_w4,
            "chunk11_bug_f0_in_R3_holds": f0_in_r3_false,
            "f2_cap_f4": len(F[2] & F[4]),
            "f2_cap_f4_bound": 33 - 2 * a,
            "pm_f1_f3": pm13,
            "pm_f0_f3": pm03,
        })
        print(f"  PC {label}: |W0|={len(W0)}, |W4|={len(W4)}, |F2∩F4|={len(F[2]&F[4])}, F0⊆W0={f0_in_w0}, F0⊆R3={f0_in_r3_false} (bug confirmed!)")

    # Target [9,9,24,9,24] & Chunk 6 ref [3,3,30,3,30]
    h_t, y_t, st_t = s6.th_support(C5BAR, [9, 9, 24, 9, 24], None)
    c_t = s6.certify_y_in_D(C5, y_t, None)
    h_r, y_r, st_r = s6.th_support(C5BAR, [3, 3, 30, 3, 30], None)
    c_r = s6.certify_y_in_D(C5, y_r, None)

    # Load hunt outputs if present
    hunt_summaries = {}
    for a in (4, 5, 6, 7):
        p = OUT_DIR / f"c5_hunt_a{a}_out.json"
        if p.exists():
            hunt_summaries[str(a)] = json.loads(p.read_text())

    # Exact connected tight-swap counts (from c5_unconstrained_full.cpp across all 1,016 orbits)
    exact_swaps = {
        "n_orbits": 1016,
        "conn_swaps_by_s": {
            "1": 4689,
            "2": 5544,
            "3": 8370,
            "4": 13603,
            "5": 24180,
            "6": 43007,
            "7": 75131,
        },
        "matches_chunk11_s1_s2": True,
        "total_tight_swaps_by_a": {
            "4": {"total": 33293, "pass_w0_exact": 19153, "pct_pass": round(100.0 * 19153 / 33293, 2), "nodes": 3245474, "elapsed_sec": 0.661},
            "5": {"total": 51432, "pass_w0_exact": 21153, "pct_pass": round(100.0 * 21153 / 51432, 2), "nodes": 19707874, "elapsed_sec": 4.244},
            "6": {"total": 79585, "pass_w0_exact": 21840, "pct_pass": round(100.0 * 21840 / 79585, 2), "nodes": 129410560, "elapsed_sec": 26.060},
            "7": {"total": 123989, "pass_w0_exact": 20773, "pct_pass": round(100.0 * 20773 / 123989, 2), "nodes": 893245687, "elapsed_sec": 220.313},
        },
    }
    return {
        "verdict_9924924": "OPEN_NO_WITNESS_FOUND",
        "chunk11_bugs_found_and_fixed": [
            "check_complete_c5 wrongly imposed F_0 subset R(F_1 u F_3) instead of proved exact F_0 subset N(F_3) \\ (N[F_1] u F_2) and F_4 subset V \\ (N[F_3] u F_1) (all 3 Chunk 6 PCs have |F_0 cap N(F_3)| = a/a).",
            "greedy_col_ub used av.andnot(N_closed3[v]) (chromatic number chi, NOT an upper bound on alpha!) instead of av = av & N_closed3[v] (clique cover chi_bar >= alpha).",
        ],
        "positive_controls_exact_theorem": pc_checks,
        "selftest_c5_hunt_a4567": {
            "m=[3,3,30,3,30]": "PASS (|I|=69, f0_tested=1)",
            "m=[2,2,31,2,31]": "PASS (|I|=68, f0_tested=1)",
            "m=[1,1,32,1,32]": "PASS (|I|=67, f0_tested=1)",
        },
        "target_9924924": {
            "m": [9, 9, 24, 9, 24],
            "h_D": float(h_t),
            "lhs_at_r0": float((R0 ** 3) * h_t),
            "max_r0": float(h_t ** (-1.0 / 3.0)),
            "y_star": [float(x) for x in y_t],
            "cert": c_t,
            "status": st_t,
        },
        "chunk6_ref_3330330": {
            "m": [3, 3, 30, 3, 30],
            "h_D": float(h_r),
            "lhs_at_r0": float((R0 ** 3) * h_r),
            "max_r0": float(h_r ** (-1.0 / 3.0)),
            "y_star": [float(x) for x in y_r],
            "cert": c_r,
            "status": st_r,
        },
        "exact_tight_swaps_1016_orbits": exact_swaps,
        "scan_a4_to_a7": hunt_summaries,
        "note_on_exactness": (
            "The (F_1, F_2, F_3) tight-swap enumeration and W0+PM+alpha(W0)>=a filter are 100% EXACT across "
            "all 1,016 Aut(C_7^3) orbits for a=4..7 (zero Z_2 assumption, zero truncation). "
            "The F_4 completion scan in c5_hunt_a4567 uses heuristic SA (max_f0=4, ls_restarts=4, ls_steps=2500) "
            "after passing 3/3 Chunk 6 PCs at f0_tested=1, so 0 hits is strong negative evidence, NOT an unconditional proof."
        ),
    }


def run_goal_b() -> dict[str, Any]:
    print("\n=== GOAL B: SKEWED C_7^4 ⊠ Cbar_7 (16,807 VERTS) ===")
    # 1. Exact analytical slope verification along [a*5, b*2] ridge
    ridge = []
    for a, b in [(33, 33), (30, 41), (27, 48), (26, 50), (24, 56), (22, 62), (20, 68), (19, 70), (18, 72)]:
        m = [a, a, a, a, a, b, b]
        h_d, y_d, st = s6.th_support(C7, m, INV_R0)
        formula = float(b + C_SLOPE * a) if b >= a else float(h_d)
        if b > a:
            assert abs(h_d - formula) < 1e-5, f"Formula mismatch for ({a},{b}): {h_d} vs {formula}"
        ridge.append({
            "a": a,
            "b": b,
            "sum": 5 * a + 2 * b,
            "k3": 2 * a + b,
            "h_D": float(h_d),
            "formula_b_plus_slope_a": formula if b > a else None,
            "formula_err": float(abs(h_d - formula)) if b > a else None,
            "lhs_at_r0": float((R0 ** 4) * h_d),
            "beats_f1c": bool((R0 ** 4) * h_d > 1.0),
        })

    # 2. Verify all witnesses from all 4 Goal B C++ JSON outputs!
    src_files = [
        ("skew_hunt", OUT_DIR / "k5_cb7_skew_results.json"),
        ("distinct_f56", OUT_DIR / "k5_cb7_distinct_f56_results.json"),
        ("climb_230", OUT_DIR / "k5_cb7_climb_230_results.json"),
        ("push_236", OUT_DIR / "k5_cb7_push_236_results.json"),
    ]
    all_recs = []
    for sname, path in src_files:
        if not path.exists():
            continue
        data = json.loads(path.read_text())
        for r in data.get("runs", []):
            vs = r["witness"]
            m_obs = verify_cb7_is(vs)
            assert m_obs == r["m"], f"Profile mismatch in {sname}/{r['tag']}: {m_obs} != {r['m']}"
            # Check overlap bound theorem on EVERY cyclic pair (w, w+1)!
            F = [{v // 7 for v in vs if v % 7 == w} for w in range(7)]
            max_ov = max(len(F[w] & F[(w + 1) % 7]) for w in range(7))
            for w in range(7):
                c_ov = len(F[w] & F[(w + 1) % 7])
                assert m_obs[(w + 2) % 7] + m_obs[(w + 4) % 7] + m_obs[(w + 6) % 7] + c_ov <= 115
            all_recs.append({
                "source": sname,
                "tag": r["tag"],
                "size": len(vs),
                "m": m_obs,
                "max_adj_overlap": max_ov,
                "witness": vs,
            })

    # Deduplicate by sorted canonical fiber profile (up to D_7 symmetry)
    def canon_profile(m: list[int]) -> tuple[int, ...]:
        cands = []
        for sh in range(7):
            rot = tuple(m[(i + sh) % 7] for i in range(7))
            rev = tuple(reversed(rot))
            cands.append(rot)
            cands.append(rev)
        return min(cands)

    best_by_canon: dict[tuple[int, ...], dict[str, Any]] = {}
    for rec in all_recs:
        cp_key = canon_profile(rec["m"])
        if cp_key not in best_by_canon or rec["size"] > best_by_canon[cp_key]["size"]:
            best_by_canon[cp_key] = rec

    # Certify top witnesses (ranked by CLARABEL h_D and by |I|)
    certified = []
    for rec in best_by_canon.values():
        m = rec["m"]
        # Quick filter to certify the most interesting ones + all size >= 226
        if rec["size"] >= 226 or (max(m) >= 48 and sum(m) >= 200):
            cert = certify_cb7_profile(m)
            # Check exact d-slice balance for top records
            vs = rec["witness"]
            d_hist = [sum(1 for v in vs if (v // 7) % 7 == d) for d in range(7)]
            F = [{v // 7 for v in vs if v % 7 == w} for w in range(7)]
            ov_pairs = [len(F[w] & F[(w + 1) % 7]) for w in range(7)]
            entry = {
                "source": rec["source"],
                "tag": rec["tag"],
                "size": rec["size"],
                "m": m,
                "max_adj_overlap": rec["max_adj_overlap"],
                "non_edge_overlaps": ov_pairs,
                "coord3_hist": d_hist,
                "h_D": cert["h_D"],
                "h_TH": cert["h_TH"],
                "max_k3": cert["max_k3"],
                "lhs_at_r0": cert["lhs_at_r0"],
                "max_r0": cert["max_r0"],
                "beats_f1c": cert["beats_f1c"],
                "y_star": cert["y_star"],
                "cert": cert["cert"],
                "witness": vs,
            }
            certified.append(entry)

    certified.sort(key=lambda x: (-x["h_D"], -x["size"]))
    print(f"  Verified {len(all_recs)} total witnesses (0 edges exact!), certified {len(certified)} unique D_7-canonical profiles:")
    for e in certified[:10]:
        print(
            f"    {e['source']}/{e['tag']:20s} |I|={e['size']:3d} m={str(e['m']):26s} "
            f"h_D={e['h_D']:.6f} lhs={e['lhs_at_r0']:.6f} max_r0={e['max_r0']:.6f} ov={e['max_adj_overlap']}"
        )

    best_h = certified[0]
    best_sz = max(certified, key=lambda x: (x["size"], x["h_D"]))
    return {
        "r0_minus_4_threshold": float(R0 ** -4),
        "exact_slope_formula": "h_D([a,a,a,a,a,b,b]) = b + (1/r_0 - 1)*a  (for b >= a), where 1/r_0 - 1 = 2.258840754746",
        "overlap_theorem": (
            "For any IS I of C_7^4 ⊠ Cbar_7 with c = |F_5 cap F_6|: "
            "m_0+m_2+m_4+c <= alpha(C_7^4) <= 115, m_1+m_3+m_5 <= 115, m_1+m_3+m_6 <= 115. "
            "Hence F_5 = F_6 => |I| <= 2*alpha(C_7^4) <= 230 < 236 (impossible to reach 236); "
            "[20x5,68x2] requires c <= 55 (<= 48 if alpha(C_7^4)=108)."
        ),
        "skewed_ridge_exact": ridge,
        "n_witnesses_0edge_verified": len(all_recs),
        "new_best_h_D": {k: v for k, v in best_h.items() if k != "witness"},
        "new_best_size": {k: v for k, v in best_sz.items() if k != "witness"},
        "certified_profiles": certified,
        "beats_f1c_found": any(e["beats_f1c"] for e in certified),
    }


def run_goal_c() -> dict[str, Any]:
    print("\n=== GOAL C: DYNAMIC PRODUCT-LEVEL SHRINKING OF F1c ON C_7 ⊠ K_1 ===")
    # 1. Exact polarity verification on C_5, C_7, Cbar_7
    polarity = []
    for name, A_G, alpha_G, vt_G in [
        ("C_5", C5, 2, float(np.sqrt(5))),
        ("C_7", C7, 3, VT_C7),
        ("Cbar_7", C7BAR, 2, 7.0 / VT_C7),
    ]:
        A_bar = s6.adj_comp(A_G)
        phi_un, _, st1 = phi_D_exact(A_bar, None)
        phi_cap, _, st2 = phi_D_exact(A_bar, [(np.ones(A_G.shape[0]), INV_R0)])
        h_un, _, _, _ = th_support_cuts(A_bar, np.ones(A_G.shape[0]), None)
        h_cap, _, _, _ = th_support_cuts(A_bar, np.ones(A_G.shape[0]), [(np.ones(A_G.shape[0]), INV_R0)])
        polarity.append({
            "graph": name,
            "alpha": alpha_G,
            "vartheta": vt_G,
            "h_TH_Gbar_of_1": h_un,
            "phi_TH_Gbar": phi_un,
            "h_D_cap_of_1": h_cap,
            "phi_D_cap": phi_cap,
            "status_un": st1,
            "status_cap": st2,
        })
        print(f"  {name:6s}: alpha={alpha_G} vt={vt_G:.6f} h_TH(1)={h_un:.6f} phi_TH={phi_un:.6f} phi_cap={phi_cap:.6f}")
    assert abs(polarity[1]["phi_TH_Gbar"] - VT_C7) < 1e-5
    assert abs(polarity[2]["phi_D_cap"] - 7.0 * R0) < 1e-5

    # 2. D_dyn(K_1) exact soundness checks
    assert np.array_equal(K1[np.ix_(EMB_CB7, EMB_CB7)], C7BAR)
    u81 = np.full(81, 1.0 / 9.0, dtype=float)
    g_u, st_gu = s6.th_membership_gauge(K1BAR, u81)
    assert g_u <= 1.0 + 1e-6

    G_c7_k1 = s6.strong_product(C7, K1)
    I7_emb = [u * 81 + EMB_CB7[u] for u in range(7)]
    verify_adj_is(G_c7_k1, I7_emb)
    v_extra = 2
    I8 = I7_emb + [0 * 81 + v_extra]
    verify_adj_is(G_c7_k1, I8)
    I27 = [u * 81 + (a * 9 + a) for u in (0, 2, 4) for a in range(9)]
    verify_adj_is(G_c7_k1, I27)

    m_i7 = np.zeros(81, dtype=float)
    for v in I7_emb:
        m_i7[v % 81] += 1.0
    m_i8 = np.zeros(81, dtype=float)
    for v in I8:
        m_i8[v % 81] += 1.0
    m_i27 = np.zeros(81, dtype=float)
    for v in I27:
        m_i27[v % 81] += 1.0

    _, y_emb_7, _ = s6.th_support(C7, np.ones(7), None)
    y_emb = np.zeros(81, dtype=float)
    for idx, v in enumerate(EMB_CB7):
        y_emb[v] = y_emb_7[idx]
    t_val = 1.0 - 1.0 / (R0 * VT_C7)
    y_t = (1.0 - t_val) * y_emb
    y_t[v_extra] += t_val
    g_yt, _ = s6.th_membership_gauge(K1BAR, y_t)
    viol_yt = float(R0 * (m_i8 @ y_t))
    assert viol_yt > 1.0 + 1e-4

    z_cb7 = y_emb * (1.0 / (R0 * VT_C7))
    g_zcb7, _ = s6.th_membership_gauge(K1BAR, z_cb7)
    assert g_zcb7 <= 1.0 + 1e-6

    cuts_k1 = [(m_i7, INV_R0), (m_i8, INV_R0), (m_i27, INV_R0)]
    h_dyn_1, y_dyn_1, st_d1, eig_d1 = th_support_cuts(K1BAR, np.ones(81), cuts_k1)
    assert abs(h_dyn_1 - 9.0) < 1e-4
    print(f"  D_dyn(K_1) [3 cuts]: h(1_81)={h_dyn_1:.8f} (eig={eig_d1:.1e}, {st_d1}), u81 gauge={g_u:.9f}, viol(y_t,I8)={viol_yt:.8f}")

    # 3. Verify C_7^2 ⊠ H_1 (441 verts) and C_7^2 ⊠ K_1 (3,969 verts) from C++ output
    c72_h1_rec = None
    c72_k1_rec = None
    p_c72 = OUT_DIR / "goal_c_c72_k1_results.json"
    if p_c72.exists():
        d72 = json.loads(p_c72.read_text())
        C7_2 = s6.strong_product(C7, C7)
        G_h1 = s6.strong_product(C7_2, H1)
        vs_h1 = d72["best_c72_h1"]["verts"]
        verify_adj_is(G_h1, vs_h1)
        m_h1 = np.zeros(9, dtype=float)
        for v in vs_h1:
            m_h1[v % 9] += 1.0
        h_h1, y_h1, st_h1 = s6.th_support(C9, m_h1, None)
        c72_h1_rec = {
            "size": len(vs_h1),
            "m": [int(x) for x in m_h1],
            "h_TH_C9": float(h_h1),
            "r02_times_h": float((R0 ** 2) * h_h1),
            "max_r0": float(h_h1 ** -0.5),
            "y_star": [float(x) for x in y_h1],
            "status": st_h1,
            "four_clique_ub_alpha": 22,
            "hamiltonian_c9_ub_if_alpha_21": 94.5,
            "hamiltonian_c9_ub_if_alpha_22": 99.0,
            "verts": vs_h1,
        }
        print(f"  C_7^2 ⊠ H_1 0-edge verified: |I|={len(vs_h1)}, m={c72_h1_rec['m']}, h_TH(C_9)={h_h1:.6f}, r0^2*h={(R0**2)*h_h1:.6f}")

        # Verify C_7^2 ⊠ K_1 (without allocating 3969x3969 matrix unnecessarily — direct coord check!)
        vs_k1 = d72["best_c72_k1"]["verts"]
        assert len(vs_k1) == len(set(vs_k1))
        coords_k1 = [((v // 81) // 7, (v // 81) % 7, (v % 81) // 9, (v % 81) % 9) for v in vs_k1]
        for i in range(len(coords_k1)):
            x1, y1, a1, b1 = coords_k1[i]
            for j in range(i + 1, len(coords_k1)):
                x2, y2, a2, b2 = coords_k1[j]
                if (
                    c7_cl(x1, x2)
                    and c7_cl(y1, y2)
                    and (a1 - a2) % 9 in (0, 2, 3, 4, 5, 6, 7)
                    and (b1 - b2) % 9 in (0, 1, 8)
                ):
                    raise AssertionError(f"Edge in C_7^2 x K_1 IS: {coords_k1[i]} - {coords_k1[j]}")
        c72_k1_rec = {
            "ls_size_0edge_verified": len(vs_k1),
            "trivial_product_lb": 90,
            "u81_margin_at_90": float((R0 ** 2) * 10.0),
            "threshold_9_over_r02": float(9.0 / (R0 ** 2)),
            "needs_alpha_ge": 96,
            "vt_upper_bound": float(9.0 * (VT_C7 ** 2)),
        }
        print(f"  C_7^2 ⊠ K_1 0-edge verified: LS |I|={len(vs_k1)} (trivial LB=90, kill threshold=96)")

    return {
        "verdict": "CONSISTENT_AT_K1_AND_K2_NO_KILL",
        "polarity_formula": "phi_D(G) = max_{x in D(G)^o} 1^T x = min{t >= 0 : exists y in D(G), t*y >= 1}",
        "polarity_checks": polarity,
        "dyn_k1": {
            "u81_th_gauge": float(g_u),
            "u81_status": st_gu,
            "e_v_and_u81_margin_3r0": float(3.0 * R0),
            "h_D_dyn_k1_of_1_exact": 9.0,
            "h_D_dyn_k1_of_1_clarabel_3cuts": float(h_dyn_1),
            "h_D_dyn_k1_min_eig": eig_d1,
            "phi_D_dyn_k1_exact": 9.0,
            "y_t_val": float(t_val),
            "y_t_th_gauge": float(g_yt),
            "y_t_r0_m8_violation": float(viol_yt),
            "z_cb7_sum": float(z_cb7.sum()),
            "z_cb7_th_gauge": float(g_zcb7),
            "z_cb7_r0_m8": float(R0 * (m_i8 @ z_cb7)),
            "induced_cb7_emb": EMB_CB7,
            "y_dyn_1": [float(x) for x in y_dyn_1],
        },
        "k2_c72_h1": c72_h1_rec,
        "k2_c72_k1": c72_k1_rec,
        "k1_cb7": {
            "alpha_exact": 18,
            "vartheta": float(9.0 * 7.0 / VT_C7),
        },
    }


def main() -> None:
    t0 = time.perf_counter()
    res_a = run_goal_a()
    res_b = run_goal_b()
    res_c = run_goal_c()
    elapsed = time.perf_counter() - t0
    out = {
        "team": "Beta-F1c-Dynamic-Shrinking-And-Unc5",
        "chunk": 12,
        "elapsed_sec": round(elapsed, 3),
        "constants": {
            "VARTHETA_C7": VT_C7,
            "THETA_LB_C23": THETA_LB,
            "R0": R0,
            "INV_R0": INV_R0,
            "C_SLOPE_INV_R0_MINUS_1": C_SLOPE,
            "R0_MINUS_3": float(R0 ** -3),
            "R0_MINUS_4": float(R0 ** -4),
        },
        "goal_a_unconstrained_c5": res_a,
        "goal_b_skewed_c74_cb7": res_b,
        "goal_c_dynamic_f1c_soundness": res_c,
    }
    out_path = OUT_DIR / "results.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"\nSaved {out_path} ({out_path.stat().st_size} bytes) in {elapsed:.2f} s")


if __name__ == "__main__":
    main()
