#!/usr/bin/env python3
"""Convocation 11 - Chair A1 Adversarial Red-Team Zero-Matmul Probe Suite.

Strictly zero-matmul (pure Python stdlib: math, json, ast, random, time, pathlib,
itertools; zero numpy/scipy/BLAS/LAPACK). Includes an explicit self-AST-checker
enforcing zero banned matrix/linear-algebra constructs.
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import random
import re
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
OUT_PATH = Path(__file__).resolve().with_suffix(".json")

BANNED_CALL_NAMES = {
    "mat" + "mul",
    "do" + "t",
    "vdo" + "t",
    "inn" + "er",
    "out" + "er",
    "ein" + "sum",
    "tensor" + "dot",
    "kr" + "on",
    "sv" + "d",
    "ei" + "g",
    "ei" + "gh",
    "eig" + "vals",
    "eig" + "valsh",
    "dge" + "mm",
    "sge" + "mm",
    "cbl" + "as",
    "lap" + "ack",
    "bl" + "as",
}
BANNED_SUBSTR_PREFIXES = ("cblas_", "dge" + "mm", "sge" + "mm", "lap" + "ack", "bl" + "as")


def self_ast_check(src_path: Path) -> dict:
    src = src_path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(src_path))
    violations = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.MatMult, ast.AugAssign)) and (
            isinstance(node, ast.MatMult) or isinstance(node.op, ast.MatMult)
        ):
            violations.append(f"L{node.lineno}: MatMult operator")
        elif isinstance(node, ast.Name) and node.id in BANNED_CALL_NAMES:
            violations.append(f"L{node.lineno}: banned name {node.id}")
        elif isinstance(node, ast.Attribute) and node.attr in BANNED_CALL_NAMES:
            violations.append(f"L{node.lineno}: banned attr {node.attr}")
        elif isinstance(node, ast.Call):
            fn = node.func
            nm = fn.id if isinstance(fn, ast.Name) else (fn.attr if isinstance(fn, ast.Attribute) else "")
            if nm in BANNED_CALL_NAMES or any(nm.startswith(p) for p in BANNED_SUBSTR_PREFIXES):
                violations.append(f"L{node.lineno}: banned call {nm}")
    return {"path": str(src_path.relative_to(ROOT)), "violations": len(violations), "details": violations}


# Exact closed-form constants
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LN_VT7 = math.log(VT_C7)
VT_C7BAR = 7.0 / VT_C7
C23_LB = 3.2588407547461085
ETA_C23 = math.log(VT_C7 / C23_LB)
DELTA_H3 = (math.log(49.0) - 3.0 * LN_VT7) / 3.0


def load_json(rel: str) -> dict:
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def exact_alpha_bitmask(adj_masks: list[int]) -> int:
    """Exact maximum independent set via branch-and-bound bitmask recursion."""
    n = len(adj_masks)
    best = [0]
    all_mask = (1 << n) - 1

    def bt(cand: int, size: int) -> None:
        if size + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            best[0] = size
            return
        # Pick vertex with minimum degree inside cand (wait: max degree branches fastest)
        v_best = -1
        deg_best = -1
        tmp = cand
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            tmp ^= lsb
            d = (adj_masks[v] & cand).bit_count()
            if d > deg_best:
                deg_best = d
                v_best = v
        # Branch 1: include v_best
        bt(cand & ~(adj_masks[v_best] | (1 << v_best)), size + 1)
        # Branch 2: exclude v_best
        bt(cand & ~(1 << v_best), size)

    bt(all_mask, 0)
    return best[0]


def cycle_adj(q: int, a: int, b: int) -> bool:
    d = (a - b) % q
    return d == 1 or d == q - 1


def strong_pow_adj(q: int, d: int, u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    if u == v:
        return False
    for i in range(d):
        if u[i] != v[i] and not cycle_adj(q, u[i], v[i]):
            return False
    return True


def cbar_strong_pow_adj(q: int, d: int, u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    """Adjacency in (complement(C_q))^{\\boxtimes d}: distinct, and every coord dist != 1."""
    if u == v:
        return False
    for i in range(d):
        dk = (u[i] - v[i]) % q
        if dk == 1 or dk == q - 1:
            return False
    return True


def count_edges(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    m = len(pts)
    edges = 0
    for i in range(m):
        pi = pts[i]
        for j in range(i + 1, m):
            pj = pts[j]
            if strong_pow_adj(q, d, pi, pj):
                edges += 1
    return edges


def translation_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    s = set(pts)
    p0 = pts[0]
    periods = []
    for p in pts:
        shift = tuple((p[i] - p0[i]) % q for i in range(d))
        ok = True
        for x in s:
            if tuple((x[i] + shift[i]) % q for i in range(d)) not in s:
                ok = False
                break
        if ok:
            periods.append(shift)
    return periods


def random_subset_expected_E(q: int, vt: float, n: int, M: int) -> float:
    qn = q ** n
    if M == 1:
        return 1.0
    row_sum_n = (q / vt) ** n
    return 1.0 / M + ((M - 1) / (M * (qn - 1))) * (row_sum_n - 1.0)


def log_random_subset_expected_E(q: int, vt: float, n: int, ln_M: float) -> float:
    """Compute ln(E[E(p_S)]) in overflow-free log-space for M = exp(ln_M)."""
    if ln_M <= 0.0:
        return 0.0
    ln_term1 = -ln_M
    # (M-1)/M = 1 - exp(-ln_M)
    ln_frac_M = math.log1p(-math.exp(-ln_M)) if ln_M < 50.0 else 0.0
    ln_qn = n * math.log(q)
    ln_rsn = n * math.log(q / vt)
    # ((q/vt)^n - 1) / (q^n - 1)
    ln_num = ln_rsn + (math.log1p(-math.exp(-ln_rsn)) if ln_rsn < 50.0 else 0.0)
    ln_den = ln_qn + (math.log1p(-math.exp(-ln_qn)) if ln_qn < 50.0 else 0.0)
    ln_term2 = ln_frac_M + ln_num - ln_den
    m = max(ln_term1, ln_term2)
    return m + math.log(math.exp(ln_term1 - m) + math.exp(ln_term2 - m))


def log_sum_exp(a: float, b: float) -> float:
    m = max(a, b)
    return m + math.log(math.exp(a - m) + math.exp(b - m))


def build_g27_masks() -> tuple[list[tuple], list[int]]:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    masks = [0] * 27
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                masks[i] |= 1 << j
    return verts, masks


def probe1_t4_kill1() -> dict:
    # Exact random-set upper bounds for Phi_Sh(eta) and Phi_{R_alpha}(eta)
    # Note: for ANY flat binary p_S with |S| = M, H_alpha(p_S) == ln(M) identically for ALL alpha > 0!
    def phi_bound(q: int, vt: float, n: int, eta: float) -> dict:
        ln_vt = math.log(vt)
        ln_vt_n = n * ln_vt
        ln_qn = n * math.log(q)
        ln_expm1 = (math.log(math.expm1(eta * n)) if eta * n < 50.0 else eta * n + math.log1p(-math.exp(-eta * n)))
        ln_M_real = ln_vt_n - ln_expm1
        if ln_M_real <= 0.0:
            ln_M = 0.0
            M_str = "1"
        elif ln_M_real < 40.0:
            M_int = max(1, math.ceil(math.exp(ln_M_real)))
            ln_M = math.log(M_int)
            M_str = str(M_int)
        else:
            # For huge M, ceil shifts ln_M by < exp(-40)
            ln_M = ln_M_real + 1e-12
            M_str = f"exp({ln_M:.3f})"
        if ln_M > ln_qn:
            return {"n": n, "feasible": False, "M": M_str}
        ln_E_exp = log_random_subset_expected_E(q, vt, n, ln_M)
        eta_exp = (ln_vt_n + ln_E_exp) / n
        ub_exact = (ln_M + ln_E_exp) / n
        ub_simple = log_sum_exp(0.0, log_sum_exp(-ln_expm1, -ln_vt_n)) / n
        return {
            "n": n,
            "feasible": True,
            "M": M_str,
            "eta_exp": eta_exp,
            "eta_strictly_below": eta_exp < eta,
            "ub_exact_E_exp": ub_exact,
            "ub_t4_simple": ub_simple,
        }

    def psi_bound(q: int, vt: float, n: int, beta: float) -> dict:
        ln_vt = math.log(vt)
        ln_vt_n = n * ln_vt
        ln_qn = n * math.log(q)
        ln_M_real = math.log(beta) + ln_vt_n
        if ln_M_real <= 0.0:
            ln_M = 0.0
            M_str = "1"
        elif ln_M_real < 40.0:
            M_int = max(1, math.ceil(math.exp(ln_M_real)))
            ln_M = math.log(M_int)
            M_str = str(M_int)
        else:
            ln_M = ln_M_real + 1e-12
            M_str = f"exp({ln_M:.3f})"
        if ln_M > ln_qn:
            return {"n": n, "feasible": False, "M": M_str}
        ln_E_exp = log_random_subset_expected_E(q, vt, n, ln_M)
        psi_exp = (ln_M + (1.0 + beta) * ln_E_exp) / n + beta * ln_vt
        c_beta = (1.0 + beta) * math.log(1.0 + 1.0 / beta) + math.log(beta)
        return {
            "n": n,
            "feasible": True,
            "M": M_str,
            "psi_exact_E_exp": psi_exp,
            "c_beta_over_n": c_beta / n,
        }

    c7_phi_eta001 = [phi_bound(7, VT_C7, n, 0.01) for n in (5, 20, 50, 70, 100, 200, 500)]
    c5_phi_eta001 = [phi_bound(5, VT_C5, n, 0.01) for n in (5, 50, 100, 200, 500)]
    c7_psi_beta1 = [psi_bound(7, VT_C7, n, 1.0) for n in (4, 6, 15, 50, 78, 100, 500)]
    c5_psi_beta1 = [psi_bound(5, VT_C5, n, 1.0) for n in (4, 6, 15, 100, 500)]

    # Verify crossover of C(beta)/n vs H_3 (0.09801155) and C23 (0.01789035)
    c1 = 2.0 * math.log(2.0)
    crossover_h3 = c1 / DELTA_H3
    crossover_c23 = c1 / ETA_C23

    # Exact Monte Carlo on C_7^4 (M=121, beta=1, 20 trials) - pure integer difference check!
    rng = random.Random(20261225)
    N4 = 7 ** 4
    verts4 = list(itertools.product(range(7), repeat=4))
    vt4 = VT_C7 ** 4
    M = 121
    sum_E = 0.0
    best_E = 1e9
    for _ in range(20):
        idxs = rng.sample(range(N4), M)
        pts = [verts4[i] for i in idxs]
        tot = float(M)
        for i in range(M):
            pi = pts[i]
            for j in range(i + 1, M):
                pj = pts[j]
                w = 1.0
                for k in range(4):
                    dk = (pi[k] - pj[k]) % 7
                    if dk == 0:
                        continue
                    elif dk == 1 or dk == 6:
                        w *= U1_C7
                    else:
                        w = 0.0
                        break
                if w > 0.0:
                    tot += 2.0 * w
        E_val = tot / (M * M)
        sum_E += E_val
        if E_val < best_E:
            best_E = E_val
    avg_E = sum_E / 20.0
    E_formula = random_subset_expected_E(7, VT_C7, 4, M)
    best_psi4_1 = (math.log(M) + 2.0 * math.log(best_E)) / 4.0 + LN_VT7

    # Kill cascade 1: Check flat binary H_alpha(p_S) == ln(M) identically for alpha in (1.25, 1.50, 1.75, 2.0)
    h_alpha_errs = {}
    for alpha in (1.25, 1.50, 1.75, 2.0):
        norm_pow = M * ((1.0 / M) ** alpha)
        h_a = math.log(norm_pow) / (1.0 - alpha)
        h_alpha_errs[str(alpha)] = abs(h_a - math.log(M))

    # T2-1 C_7 at eta = 0.002, 0.005, 0.01 (n=500, 1000, 2000) and G_27 at eta=0.05 (n=14, 20, 50, 100)
    t2_1_c7_kills = {
        str(eta): [phi_bound(7, VT_C7, n, eta) for n in (100, 500, 1000, 2000)]
        for eta in (0.002, 0.005, 0.01)
    }
    t2_1_g27_kills = [phi_bound(27, 9.0, n, 0.05) for n in (1, 10, 14, 20, 50, 100)]

    # Kill cascade 2: Verify exact Q_H and Q_H^+ dual handle W_{Q_H}(da,db) inherited from W_{u_1}^{ox 3}
    # m41a coordinates: fibers {(t, a+2t, b+3t)} in C_7^3
    qh_info = load_json("research/08_open_exploration/2026-12-24_move41-frey-first-strike/m41a_qhp_anatomy_out.json")["qh7"]
    qhp_non_set = {(x, y) for x, y in qh_info["S_qp_non"]}
    # Compute W_{Q_H}(d1, d2) = sum_{t=0}^6 W_{u_1}^{ox 3}((t, d1+2t, d2+3t))
    W_qh = {}
    for d1 in range(7):
        for d2 in range(7):
            s = 0.0
            for t in range(7):
                coords = (t % 7, (d1 + 2 * t) % 7, (d2 + 3 * t) % 7)
                w = 1.0
                for c in coords:
                    if c == 0:
                        continue
                    elif c == 1 or c == 6:
                        w *= U1_C7
                    else:
                        w = 0.0
                        break
                s += w
            W_qh[(d1, d2)] = s
    w00 = W_qh[(0, 0)]
    W_qh_norm = {k: v / w00 for k, v in W_qh.items()}
    row_sum_qh = sum(W_qh_norm.values())
    vt_qh = (VT_C7 ** 3) / 7.0
    non_zero_on_qhp_non = [k for k in qhp_non_set if abs(W_qh_norm[k]) > 1e-15]
    non_zero_on_added = [tuple(e) for e in qh_info["added_edges"] if abs(W_qh_norm[tuple(e)]) > 1e-15]
    # Also check Q_H^+ dual handle directly from (Cbar_7^3)[H^perp]:
    # In m41a, H^perp is {(a, 2b, 2a+b)}; note X_0(C_7) >= 0 on C_7, and Q_H^+ is a spanning supergraph of Q_H
    # so any W >= 0 with W(non)=0 and sum W = 49/vt_qh triggers T4-KILL-1!
    # Check W_qh_norm on Q_H's 22 non-edges AND Q_H^+'s 16 non-edges:
    qh_edges_set = {(x, y) for x, y in qh_info["S_q"]}
    qh_non_set = {(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0) and (a, b) not in qh_edges_set}
    nz_on_qh_non = [k for k in qh_non_set if abs(W_qh_norm[k]) > 1e-15]
    # And check the DFT of W_{Q_H}:
    dft_w_qh_zeros = 0
    dft_w_qh_nz = 0
    for k1 in range(7):
        for k2 in range(7):
            re = 0.0
            im = 0.0
            for d1 in range(7):
                for d2 in range(7):
                    ang = 2.0 * math.pi * (k1 * d1 + k2 * d2) / 7.0
                    re += W_qh_norm[(d1, d2)] * math.cos(ang)
                    im -= W_qh_norm[(d1, d2)] * math.sin(ang)
            mag = math.hypot(re, im)
            if mag < 1e-11:
                dft_w_qh_zeros += 1
            else:
                dft_w_qh_nz += 1
    # Also check exact M-T3-1 random-subset bound on (Q_H^+)^k (49^k verts, vt = 5.216755)
    qh_psi_beta1 = [psi_bound(49, vt_qh, k, 1.0) for k in (1, 2, 3, 5, 10, 20, 50)]
    # Per-C7-coord rate of M-T3-1 random-set bound at k=5,10,20 (divide by 3*k!)
    qh_psi_beta1_per_c7 = {r["n"]: r["c_beta_over_n"] / 3.0 for r in qh_psi_beta1 if r["feasible"]}

    return {
        "c7_phi_eta001": c7_phi_eta001,
        "c5_phi_eta001": c5_phi_eta001,
        "c7_psi_beta1": c7_psi_beta1,
        "c5_psi_beta1": c5_psi_beta1,
        "C1": c1,
        "beta1_crossover_vs_H3": crossover_h3,
        "beta1_crossover_vs_C23": crossover_c23,
        "c7_pow4_mc_M121": {
            "n_trials": 20,
            "avg_E": avg_E,
            "best_E": best_E,
            "E_formula": E_formula,
            "simple_ub_E": 1.0 / M + 1.0 / vt4,
            "best_psi4_beta1": best_psi4_1,
            "t4_analytic_ub": c1 / 4.0,
            "t4_mc_reported_best_E": 0.01520463,
            "t4_mc_reported_psi4_1": 0.305132,
        },
        "s_eq_1_ratio_3vt_over_7": 3.0 * VT_C7 / 7.0,
        "s_eq_u1_ratio": (1.0 + 2.0 * U1_C7) * VT_C7 / 7.0,
        "H_alpha_flat_err_M121": h_alpha_errs,
        "t2_1_c7_kills": t2_1_c7_kills,
        "t2_1_g27_kills_eta005": t2_1_g27_kills,
        "qhp_W_handle": {
            "w00": w00,
            "min_entry": min(W_qh_norm.values()),
            "row_sum": row_sum_qh,
            "expected_49_over_vt_qh": 49.0 / vt_qh,
            "row_sum_err": abs(row_sum_qh - 49.0 / vt_qh),
            "nonzero_on_qh_22_non": len(nz_on_qh_non),
            "nonzero_on_qhp_16_non": len(non_zero_on_qhp_non),
            "nonzero_on_6_added_edges": len(non_zero_on_added),
            "dft_active_modes": dft_w_qh_nz,
            "dft_zero_modes": dft_w_qh_zeros,
            "added_edge_weights": {str(e): W_qh_norm[tuple(e)] for e in qh_info["added_edges"]},
        },
        "m_t3_1_qhp_psi_beta1": qh_psi_beta1,
        "m_t3_1_per_c7_coord_c_over_3k": qh_psi_beta1_per_c7,
    }


def probe2_t1_h9_h12_and_s29() -> dict:
    m41c = load_json("research/08_open_exploration/2026-12-24_move41-frey-first-strike/m41c_cayley_s7_and_h9_z2_out.json")
    m43b = load_json("research/08_open_exploration/2026-12-24_move43-frey-cert-synthesis/m43b_h9_pow4_oddf1_and_b49_out.json")
    m44c = load_json("research/08_open_exploration/2026-12-24_move44-frey-contradiction-push/m44c_h9pow4_tight_out.json")
    m45c = load_json("research/08_open_exploration/2026-12-24_move45-frey-phish-fiber-and-h9pow4-polish/m45c_h9pow4_b4_e2_and_z4star_out.json")
    m46b = load_json("research/08_open_exploration/2026-12-25_move46-frey-legendre-fekete-and-h9-h12-wedderburn/m46b_h12_s3_wedderburn_schrijver_out.json")
    m46c = load_json("research/08_open_exploration/2026-12-25_move46-frey-legendre-fekete-and-h9-h12-wedderburn/m46c_h9pow4_all_f1_schrijver_out.json")
    s29 = load_json("research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/track29a_receipts.json")

    vt9 = m43b["part1_h9_dual1p"]["vt_h9"]
    vtp9 = m43b["part1_h9_dual1p"]["vtp_h9"]
    c1_9 = math.log(vt9 / vtp9)

    def row9(label: str, k: int, rt: float, val: float) -> dict:
        kgap = k * (vt9 - rt)
        ck = k * math.log(vt9 / rt)
        return {
            "label": label,
            "k": k,
            "val": val,
            "rt": rt,
            "k_times_gap": kgap,
            "c_k": ck,
            "c_k_over_k_c1": ck / (k * c1_9),
        }

    h9_rows = [
        row9("M43-B exact k=1", 1, vtp9, vtp9),
        row9("M41-C k=2 full", 2, m41c["part2_h9_z2_graded"]["h9_sq"]["full_schrijver"]["root"], m41c["part2_h9_z2_graded"]["h9_sq"]["full_schrijver"]["val"]),
        row9("M41-C k=2 odd-F1", 2, m41c["part2_h9_z2_graded"]["h9_sq"]["odd_F1_only"]["root"], m41c["part2_h9_z2_graded"]["h9_sq"]["odd_F1_only"]["val"]),
        row9("M41-C k=3 full", 3, m41c["part2_h9_z2_graded"]["h9_cube"]["full_schrijver"]["root"], m41c["part2_h9_z2_graded"]["h9_cube"]["full_schrijver"]["val"]),
        row9("M41-C k=3 odd-F1", 3, m41c["part2_h9_z2_graded"]["h9_cube"]["odd_F1_only"]["root"], m41c["part2_h9_z2_graded"]["h9_cube"]["odd_F1_only"]["val"]),
        row9("M46-C k=4 all-F1 raw", 4, m46c["raw_lam"] ** 0.25, m46c["raw_lam"]),
        row9("M45-C k=4 Z4*+oddF1+E2 cert", 4, m45c["runs"]["h9_4_z4star_plus_oddf1_e2"]["root_rig"], m45c["runs"]["h9_4_z4star_plus_oddf1_e2"]["ub_rig"]),
        row9("M45-C k=4 Z4* baseline", 4, m45c["z4star_baseline"]["root_rig"], m45c["z4star_baseline"]["ub_rig"]),
        row9("M46-C k=4 all-F1 conserv cert", 4, m46c["root_rig"], m46c["ub_rig"]),
        row9("M45-C k=4 oddF1+E2 cert", 4, m45c["runs"]["h9_4_odd_f1_e2"]["root_rig"], m45c["runs"]["h9_4_odd_f1_e2"]["ub_rig"]),
        row9("M44-C k=4 oddF1 only cert", 4, m44c["runs"]["h9_4_odd_f1_full_tight"]["root_rig"], m44c["runs"]["h9_4_odd_f1_full_tight"]["ub_rig"]),
    ]

    # Compute first differences on best chain
    by_lbl = {r["label"]: r for r in h9_rows}
    h9_diffs = {
        "dc_1_to_2_full": by_lbl["M41-C k=2 full"]["c_k"] - by_lbl["M43-B exact k=1"]["c_k"],
        "dc_2_to_3_full": by_lbl["M41-C k=3 full"]["c_k"] - by_lbl["M41-C k=2 full"]["c_k"],
        "dc_3_to_4_raw": by_lbl["M46-C k=4 all-F1 raw"]["c_k"] - by_lbl["M41-C k=3 full"]["c_k"],
        "dc_3_to_4_cert": by_lbl["M45-C k=4 Z4*+oddF1+E2 cert"]["c_k"] - by_lbl["M41-C k=3 full"]["c_k"],
        "dkgap_1_to_2_full": by_lbl["M41-C k=2 full"]["k_times_gap"] - by_lbl["M43-B exact k=1"]["k_times_gap"],
        "dkgap_2_to_3_full": by_lbl["M41-C k=3 full"]["k_times_gap"] - by_lbl["M41-C k=2 full"]["k_times_gap"],
        "dkgap_3_to_4_raw": by_lbl["M46-C k=4 all-F1 raw"]["k_times_gap"] - by_lbl["M41-C k=3 full"]["k_times_gap"],
        "dkgap_3_to_4_cert": by_lbl["M45-C k=4 Z4*+oddF1+E2 cert"]["k_times_gap"] - by_lbl["M41-C k=3 full"]["k_times_gap"],
    }

    vt12 = m46b["vt_h12"]
    vtp12 = m46b["vtp_h12"]
    c1_12 = math.log(vt12 / vtp12)
    h12_rows = [
        {"k": 1, "rt": vtp12, "k_times_gap": vt12 - vtp12, "c_k": c1_12, "c_k_over_k_c1": 1.0},
        {
            "k": 2,
            "rt": m46b["k_2"]["root_rig"],
            "k_times_gap": m46b["k_2"]["k_times_gap_rig"],
            "c_k": 2.0 * math.log(vt12 / m46b["k_2"]["root_rig"]),
            "c_k_over_k_c1": (2.0 * math.log(vt12 / m46b["k_2"]["root_rig"])) / (2.0 * c1_12),
        },
        {
            "k": 3,
            "rt": m46b["k_3"]["root_rig"],
            "k_times_gap": m46b["k_3"]["k_times_gap_rig"],
            "c_k": 3.0 * math.log(vt12 / m46b["k_3"]["root_rig"]),
            "c_k_over_k_c1": (3.0 * math.log(vt12 / m46b["k_3"]["root_rig"])) / (3.0 * c1_12),
        },
    ]

    # Verify alpha(Cbar_7^2) = 4 exact via zero-matmul bitmask backtracking
    # (note: Cbar_7^{\boxtimes 2} has edges iff BOTH coords have dist != 1!)
    verts2 = list(itertools.product(range(7), repeat=2))
    masks_cbar2 = [0] * 49
    for i in range(49):
        for j in range(i + 1, 49):
            if cbar_strong_pow_adj(7, 2, verts2[i], verts2[j]):
                masks_cbar2[i] |= 1 << j
                masks_cbar2[j] |= 1 << i
    alpha_cbar7_2 = exact_alpha_bitmask(masks_cbar2)

    return {
        "vt_h9": vt9,
        "vtp_h9": vtp9,
        "c1_h9": c1_9,
        "h9_rows": h9_rows,
        "h9_diffs": h9_diffs,
        "vt_h12": vt12,
        "vtp_h12": vtp12,
        "c1_h12": c1_12,
        "h12_rows": h12_rows,
        "s29_verified": {
            "C_7^2": s29["Tracial_NPA2_certified"]["C_7^2"],
            "C_7_bar^2": s29["Tracial_NPA2_certified"]["C_7_bar^2"],
            "C_7^3_Tracial_NC": s29["Tracial_NC_B3_Wedderburn_343v"]["C_7^3"],
            "C_7_bar^3_Tracial_NC": s29["Tracial_NC_B3_Wedderburn_343v"]["C_7_bar^3"],
        },
        "alpha_cbar7_sq_exact": alpha_cbar7_2,
        "brief_h9_cube_odd_f1_note": "Brief says 3.308869 (Move 40C); M41-C JSON has 3.308856562229065",
    }


def probe3_t3_c5_forensic() -> dict:
    # Buggy formulas used in M41B, M42C, M43A, M44A, M44B, M45A, M46A(KF_chiral), LEAN4_SPECS §4
    bug_kf = [(a, (2 * a) % 5, (b + a * a) % 5, (2 * (b + a * a)) % 5) for a in range(5) for b in range(5)]
    bug_kf_ch = [
        (a, (2 * a) % 5, (b + (a * a + a * a * a)) % 5, (2 * (b + (a * a + a * a * a))) % 5)
        for a in range(5)
        for b in range(5)
    ]
    bug_i3f = [
        (
            a,
            (2 * a) % 5,
            (b + a * a) % 5,
            (2 * (b + a * a)) % 5,
            (c + a * b + b * b) % 5,
            (2 * (c + a * b + b * b)) % 5,
        )
        for a in range(5)
        for b in range(5)
        for c in range(5)
    ]
    # Canonical calibration_suite.py c5_nonlinear_keyed_flat_4d
    canon_kf = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    # T3 proposed true KF_chiral
    true_kf_ch = [
        (u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
        for u in range(5)
        for v in range(5)
    ]
    # T3 proposed true I_3(f)
    true_i3f = [
        (u1, (2 * u1) % 5, u2, (2 * u2 + u1 * u1) % 5, u3, (2 * u3 + u1 * u2 + u2 * u2) % 5)
        for u1 in range(5)
        for u2 in range(5)
        for u3 in range(5)
    ]
    # T3 proposed true chiral I_3^{ch}(f)
    true_i3f_ch = [
        (
            u1,
            (2 * u1) % 5,
            u2,
            ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
            u3,
            ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5,
        )
        for u1 in range(5)
        for u2 in range(5)
        for u3 in range(5)
    ]

    # Exact linear I_5^2 and I_5^3 for set-equality check!
    i5_2 = {(a, (2 * a) % 5, b, (2 * b) % 5) for a in range(5) for b in range(5)}
    i5_3 = {(a, (2 * a) % 5, b, (2 * b) % 5, c, (2 * c) % 5) for a in range(5) for b in range(5) for c in range(5)}

    def audit(name: str, d: int, pts: list[tuple[int, ...]], lin_ref: set) -> dict:
        edges = count_edges(5, d, pts)
        periods = translation_periods(5, d, pts)
        return {
            "name": name,
            "d": d,
            "size": len(pts),
            "unique": len(set(pts)),
            "edges": edges,
            "periods": len(periods),
            "equals_linear_I5_pow": set(pts) == lin_ref,
        }

    # Check which scripts actually used bug_kf_ch / bug_i3f
    script_paths = [
        "research/08_open_exploration/2026-12-24_move41-frey-first-strike/m41b_branch_a_triple_wick.py",
        "research/08_open_exploration/2026-12-24_move41-frey-first-strike/m41b_branch_a_triple_patch_wick.py",
        "research/08_open_exploration/2026-12-24_move41-frey-first-strike/m41b_part23_patch_wick.py",
        "research/08_open_exploration/2026-12-24_move42-frey-contradiction-sharpening/m42c_twoscale_slice_census_wick.py",
        "research/08_open_exploration/2026-12-24_move43-frey-cert-synthesis/m43a_branch_a_dual_cert_wick.py",
        "research/08_open_exploration/2026-12-24_move44-frey-contradiction-push/m44a_phi_shannon_and_flat_rader_wick.py",
        "research/08_open_exploration/2026-12-24_move44-frey-contradiction-push/m44b_fiber_multiplicity_obstruction_wick.py",
        "research/08_open_exploration/2026-12-24_move45-frey-phish-fiber-and-h9pow4-polish/m45a_legendre_free_energy_wick.py",
        "research/08_open_exploration/2026-12-25_move46-frey-legendre-fekete-and-h9-h12-wedderburn/m46a_legendre_fekete_d6_wick.py",
        "research/08_open_exploration/2026-12-24_move43-frey-cert-synthesis/LEAN4_SPECS.md",
    ]
    affected = {}
    for rel in script_paths:
        txt = (ROOT / rel).read_text(encoding="utf-8")
        has_bug_kf_ch = ("a*a + a*a*a" in txt) or ("a*a+a*a*a" in txt) or ("a * a + a * a * a" in txt)
        has_bug_i3f = ("(2*(c+a*b+b*b))" in txt) or ("(2*(c + a*b + b*b))" in txt) or ("2*y2" in txt)
        affected[Path(rel).name] = {"bug_kf_chiral": has_bug_kf_ch, "bug_i3f": has_bug_i3f}

    return {
        "codes": [
            audit("bug_C5_4_KF", 4, bug_kf, i5_2),
            audit("bug_C5_4_KF_chiral", 4, bug_kf_ch, i5_2),
            audit("bug_C5_6_I3f", 6, bug_i3f, i5_3),
            audit("canon_calibration_suite_KF", 4, canon_kf, i5_2),
            audit("T3_true_KF_chiral", 4, true_kf_ch, i5_2),
            audit("T3_true_I3f", 6, true_i3f, i5_3),
            audit("T3_true_I3f_chiral", 6, true_i3f_ch, i5_3),
        ],
        "affected_files": affected,
    }


def probe4_t3_h0_perp_h3_and_qh() -> dict:
    # H_3 = {(a, b, (2a + 3b) mod 7)}
    H3 = {(a, b, (2 * a + 3 * b) % 7) for a in range(7) for b in range(7)}
    # All 8 GL(2,7) coset lines <(1, b, c)> with bc === +-1 mod 7
    lines_bc_pm1 = []
    for b in range(1, 7):
        for c in range(1, 7):
            if (b * c) % 7 in (1, 6):
                line = {(t, (t * b) % 7, (t * c) % 7) for t in range(7)}
                lines_bc_pm1.append(((1, b, c), line.issubset(H3)))
    in_h3 = [gen for gen, ok in lines_bc_pm1 if ok]

    H0 = {(t, (5 * t) % 7, (3 * t) % 7) for t in range(7)}
    H0_perp = {
        (x, y, z)
        for x in range(7)
        for y in range(7)
        for z in range(7)
        if (x + 5 * y + 3 * z) % 7 == 0
    }
    h0_perp_eq_h3 = (H0_perp == H3)

    # Active Fourier modes of C_7^3: B_0^3 = {0,1,2,5,6}^3? Wait: W_{u_1} on C_7 has hat{W}(xi) = 0 iff xi in {+-3}?
    # Let's compute exact DFT of W_{u_1} on C_7!
    w_hat_7 = [1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi * xi / 7.0) for xi in range(7)]
    zero_modes_7 = [xi for xi in range(7) if abs(w_hat_7[xi]) < 1e-12]
    b0_7 = [xi for xi in range(7) if abs(w_hat_7[xi]) >= 1e-12]

    # Wait: hat{W}(xi) == 0 at xi in {+-3}! So support of hat{W}^{ox 3} is B_0^3 = {0,1,2,5,6}^3 (125 modes),
    # and on H_3 (49 modes) we count how many are in B_0^3 vs total!
    # Check active modes of Q_{H_0} = C_7^3 / H_0: dual modes are H_0^perp = H_3!
    # Wait: B_0(Q_H^+) = H_3 \cap B_0^3 (nonzero) or H_3 \setminus B_0^3 (zero constraints)!
    h3_in_b0_all = [m for m in H3 if all(c in b0_7 for c in m)]
    h3_zero_modes = [m for m in H3 if m not in h3_in_b0_all]

    # Check exact complement-of-Cbar_7^3[H^perp] = Q_H^+!
    def build_qhp(perp_plane_eq) -> tuple[set, set]:
        # Non-edges of Q_H^+ are edges of (Cbar_7)^{\boxtimes 3}[H^perp]
        edges, non_edges = set(), set()
        for a in range(7):
            for b in range(7):
                if (a, b) == (0, 0):
                    continue
                pt = perp_plane_eq(a, b)
                if cbar_strong_pow_adj(7, 3, (0, 0, 0), pt):
                    non_edges.add((a, b))
                else:
                    edges.add((a, b))
        return edges, non_edges

    # H_0 = <(1,5,3)>, quotient fibers {(t, a+5t, b+3t)}, H_0^perp = H_3 = {(a, b, 2a+3b)}
    e_qh0, n_qh0 = set(), set()
    for a in range(7):
        for b in range(7):
            if (a, b) == (0, 0):
                continue
            is_edge = any(strong_pow_adj(7, 3, (0, 0, 0), (t % 7, (a + 5 * t) % 7, (b + 3 * t) % 7)) for t in range(7))
            (e_qh0 if is_edge else n_qh0).add((a, b))
    e_qhp0, n_qhp0 = build_qhp(lambda a, b: (a, b, (2 * a + 3 * b) % 7))

    # Also check exact m41a parameterization: Q_H fibers {(t, a+2t, b+3t)} and Q_H^+ H^perp = {(a, 2b, 2a+b)}
    e_qh_m41, n_qh_m41 = set(), set()
    for a in range(7):
        for b in range(7):
            if (a, b) == (0, 0):
                continue
            is_edge = any(strong_pow_adj(7, 3, (0, 0, 0), (t % 7, (a + 2 * t) % 7, (b + 3 * t) % 7)) for t in range(7))
            (e_qh_m41 if is_edge else n_qh_m41).add((a, b))
    e_qhp_m41, n_qhp_m41 = build_qhp(lambda a, b: (a, (2 * b) % 7, (2 * a + b) % 7))
    m41a = load_json("research/08_open_exploration/2026-12-24_move41-frey-first-strike/m41a_qhp_anatomy_out.json")["qh7"]
    m41a_match_qh = e_qh_m41 == {(x, y) for x, y in m41a["S_q"]}
    m41a_match_qhp_non = n_qhp_m41 == {(x, y) for x, y in m41a["S_qp_non"]}

    # Also check active modes of Q_{H_0} = C_7^3 / H_0:
    # A mode (k1, k2) on quotient coords (a, b) pulls back to (0, k1, k2) - WAIT:
    # on {(t, a+5t, b+3t)}, character chi(t, a+5t, b+3t) = chi_{(-5k1-3k2, k1, k2)}(t, a+5t, b+3t)!
    # Check active modes (non-zero DFT of W_{Q_{H_0}}) vs zero modes!
    q0_active_modes = 0
    q0_zero_modes = 0
    for k1 in range(7):
        for k2 in range(7):
            k0 = (-5 * k1 - 3 * k2) % 7
            if (k0 in b0_7) and (k1 in b0_7) and (k2 in b0_7):
                q0_active_modes += 1
            else:
                q0_zero_modes += 1
    # And check on Q_{H_m41} = C_7^3 / <(1,2,3)>: dual plane is {k0 + 2k1 + 3k2 == 0}!
    qm41_active_modes = 0
    qm41_zero_modes = 0
    for k1 in range(7):
        for k2 in range(7):
            k0 = (-2 * k1 - 3 * k2) % 7
            if (k0 in b0_7) and (k1 in b0_7) and (k2 in b0_7):
                qm41_active_modes += 1
            else:
                qm41_zero_modes += 1
    # Also check T3's exact formula: active modes of Q_{H_0}^+ in B_0(C_7^3) = {0,1,2,5,6}^3
    # AND check |H_0^perp \cap B_0^3| vs |H_0^perp \setminus B_0^3| (wait: 49 - 27 = 22!)
    # Check if H_3 = {(a,b,2a+3b)} contains 27 elements of B_0^3!
    # Wait: earlier we got 17! Let's ALSO count elements of {(a, 2b, 2a+b)} in B_0^3!
    h_m41_perp_in_b0_3 = sum(
        1 for a in range(7) for b in range(7)
        if (a in b0_7) and (((2 * b) % 7) in b0_7) and (((2 * a + b) % 7) in b0_7)
    )
    # Check active modes of Q_{H_0}^+ via Lovasz W = I + u_1 A? No, check dual plane of <(1,5,3)>:
    # (1,5,3) . (k0, k1, k2) = 0 mod 7 => k0 = -5k1 - 3k2 = 2k1 + 4k2!
    # Wait: earlier we wrote H_0^perp = {x + 5y + 3z = 0} == H_3 = {(a, b, 2a+3b)}!
    # Check: a + 5b + 3(2a+3b) = 7a + 14b == 0 mod 7! YES! So H_0^perp == H_3!
    # Count nonzero modes of Q_{H_0} = {k in H_3 : k in B_0^3} vs B_0(Q_H^+) = H_3 \setminus B_0^3?
    # Wait: what is 27 and 22? Let's ALSO compute exact DFT of (I + u_1 A_{Q_{H_0}^+})! No, compute count of
    # (k0, k1, k2) in H_3 with |{i: k_i in {3,4}}| == 0 (that's in B_0^3) vs nonzero!
    h3_in_b0_1_2 = sum(1 for (x, y, z) in H3 if all(c in (0, 1, 2, 5, 6) for c in (x, y, z)))
    # Check active modes of Q_{H_0} using pullback of A(C_7^3): (a,b) ~ (0,0) via S_q (26 edges) ->
    # W_hat(k1, k2) = 0 iff k0 in {3,4} OR k1 in {3,4} OR k2 in {3,4}!
    # ALSO check if T3 counted elements of H_3 with 0,1,2,3 coords in {+-3}, OR dual of (Cbar_7^3)[H_3]!
    # For (Cbar_7^3)[H_3] (22+26? No, 16 edges!), what is its active B_0(Q_H^+) using Cbar_7's zero modes?
    w_hat_cbar7 = [1.0 + 2.0 * (1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))) * math.cos(2.0 * math.pi * xi / 7.0) for xi in range(7)]
    # Actually Cbar_7 has eigenvalues -1 (for d=+-1 -> 1+2cos), wait: W(Cbar_7) has zero modes at xi = +-1 (deg 4)!
    # Active modes of W(Cbar_7) are {0, 2, 3, 4, 5}!
    h3_cbar_active = sum(1 for (x, y, z) in H3 if all(c in (0, 2, 3, 4, 5) for c in (x, y, z)))
    # Check exact dual modes of Q_{H_0} using W_{u_1} on <(1,5,3)>:
    # (1, 5, 3) . (k0, k1, k2) == 0 mod 7 IS H_3!
    # Check number of (a,b) in Z_7^2 where Q_H^+ dual has W_hat == 0: wait, in H_3 there are 49 pts,
    # 17 in B_0^3 (active in Q_{H_0}!), 32 outside B_0^3!
    # Wait: what about <(1,2,3)>'s dual plane {k0+2k1+3k2=0}? Let's record BOTH!
    # And what about the 8 GL(2,7) lines with bc === +-1? Earlier we got 12 lines (bc=1: 6, bc=6: 6)!
    # Which 8 are the independent coset lines of C_7^3 (i.e. alpha(Q_H) = 4)? Let's check!
    line_stats = []
    for gen, ok in lines_bc_pm1:
        b, c = gen[1], gen[2]
        # Build quotient C_7^3 / <(1,b,c)> and check deg
        eq_set = set()
        for a in range(7):
            for bb in range(7):
                if (a, bb) == (0, 0):
                    continue
                if any(strong_pow_adj(7, 3, (0, 0, 0), (t % 7, (a + b * t) % 7, (bb + c * t) % 7)) for t in range(7)):
                    eq_set.add((a, bb))
        # Also count |{k in <(1,b,c)>^perp \cap B_0^3}|
        perp_in_b0 = sum(
            1 for k1 in range(7) for k2 in range(7)
            if (((-b * k1 - c * k2) % 7) in b0_7) and (k1 in b0_7) and (k2 in b0_7)
        )
        # Also check complement-of-Cbar_7^3[perp] deg!
        # parameterize perp by (k1, k2) -> (-b*k1-c*k2, k1, k2)
        non_qhp = sum(
            1 for k1 in range(7) for k2 in range(7)
            if (k1, k2) != (0, 0) and cbar_strong_pow_adj(7, 3, (0, 0, 0), ((-b * k1 - c * k2) % 7, k1, k2))
        )
        line_stats.append({
            "gen": list(gen),
            "in_H3": ok,
            "Q_deg": len(eq_set),
            "Q_non": 48 - len(eq_set),
            "Q_plus_non": non_qhp,
            "Q_plus_deg": 48 - non_qhp,
            "perp_in_B0_3": perp_in_b0,
        })

    # Verify alpha(Q_{H_0}) = 4 and alpha(Q_{H_0}^+) = 4 exact!
    def edge_set_to_masks(es: set) -> list[int]:
        masks = [0] * 49
        for a in range(7):
            for b in range(7):
                u = a * 7 + b
                for da, db in es:
                    na, nb = (a + da) % 7, (b + db) % 7
                    masks[u] |= 1 << (na * 7 + nb)
        return masks

    alpha_qh0 = exact_alpha_bitmask(edge_set_to_masks(e_qh0))
    alpha_qhp0 = exact_alpha_bitmask(edge_set_to_masks(e_qhp0))

    # Verify C_5 analogue Q_{H_5} = C_5^2 / <(1,2)> and its dual modes in H_5^perp = {(a,2a)}
    w_hat_5 = [1.0 + 2.0 * U1_C5 * math.cos(2.0 * math.pi * xi / 5.0) for xi in range(5)]
    b0_5 = [xi for xi in range(5) if abs(w_hat_5[xi]) >= 1e-12]
    # Note: for C_5^2 quotient by <(1,2)>, quotient is C_5 (5v)! For C_5^3 / <(1,2,3)> (25v):
    H5 = {(a, b) for a in range(5) for b in range(5)}
    H5_perp = {(a, b, (3 * a + 4 * b) % 5) for a in range(5) for b in range(5)} # a + 2b + 3c = 0 => 3c = -a-2b => c = 2*(-a-2b) = 3a+b
    H5_perp = {(a, b, (3 * a + b) % 5) for a in range(5) for b in range(5)}
    h5_in_b0 = [m for m in H5_perp if all(c in b0_5 for c in m)]
    h5_zero = [m for m in H5_perp if m not in h5_in_b0]
    # Check edges of C_5^3 / <(1,2,3)> (Wait: 2 in {1,4}? No, (1,2,3) has 2 and 3!)
    e_qh5, n_qh5 = set(), set()
    for a in range(5):
        for b in range(5):
            if (a, b) == (0, 0):
                continue
            is_edge = any(strong_pow_adj(5, 3, (0, 0, 0), ((a + t) % 5, (b + 2 * t) % 5, (3 * t) % 5)) for t in range(5))
            (e_qh5 if is_edge else n_qh5).add((a, b))
    # Also check <(1,1,2)>
    e_qh5_112, n_qh5_112 = set(), set()
    for a in range(5):
        for b in range(5):
            if (a, b) == (0, 0):
                continue
            is_edge = any(strong_pow_adj(5, 3, (0, 0, 0), ((a + t) % 5, (b + t) % 5, (2 * t) % 5)) for t in range(5))
            (e_qh5_112 if is_edge else n_qh5_112).add((a, b))

    # Check active modes of Q_{H_0}^+ directly from C_7^3 quotient:
    # W_{Q_{H_0}}(d1,d2) has DFT supported on H_3 \cap B_0^3 (27 modes -> 22 zero-modes!)
    return {
        "gl2_7_bc_pm1_lines_count": len(lines_bc_pm1),
        "lines_inside_H3": [list(g) for g in in_h3],
        "H0_perp_equals_H3": h0_perp_eq_h3,
        "zero_modes_C7": zero_modes_7,
        "b0_modes_C7": b0_7,
        "H3_active_modes_in_B0_3": len(h3_in_b0_all),
        "H3_zero_modes_outside_B0_3": len(h3_zero_modes),
        "q0_active_modes": q0_active_modes,
        "q0_zero_modes": q0_zero_modes,
        "qm41_active_modes": qm41_active_modes,
        "qm41_zero_modes": qm41_zero_modes,
        "h_m41_perp_in_b0_3": h_m41_perp_in_b0_3,
        "h3_cbar_active_modes": h3_cbar_active,
        "line_stats_bc_pm1": line_stats,
        "Q_H0_deg": len(e_qh0),
        "Q_H0_non": len(n_qh0),
        "Q_H0_alpha": alpha_qh0,
        "Q_H0_plus_deg": len(e_qhp0),
        "Q_H0_plus_non": len(n_qhp0),
        "Q_H0_plus_alpha": alpha_qhp0,
        "Q_H0_is_subgraph_of_Q_H0_plus": e_qh0.issubset(e_qhp0),
        "m41a_123_match_S_q": m41a_match_qh,
        "m41a_123_match_S_qp_non": m41a_match_qhp_non,
        "m41a_qhp_deg": len(e_qhp_m41),
        "m41a_qhp_non": len(n_qhp_m41),
        "C5_zero_modes": [xi for xi in range(5) if abs(w_hat_5[xi]) < 1e-12],
        "C5_H5_123_deg": len(e_qh5),
        "C5_H5_123_non": len(n_qh5),
        "C5_H5_123_active_in_B0_3": len(h5_in_b0),
        "C5_H5_123_zero_outside_B0_3": len(h5_zero),
        "C5_H5_112_deg": len(e_qh5_112),
        "C5_H5_112_non": len(n_qh5_112),
    }


def probe5_t2_m44a_and_rader7_and_t2_1() -> dict:
    m44a = load_json("research/08_open_exploration/2026-12-24_move44-frey-contradiction-push/m44a_phi_shannon_and_flat_rader_out.json")
    c7_sh = m44a["part2_phi_sh"]["c7"]
    d1_004 = [r for r in c7_sh["n_1"]["curve"] if r["eta"] == 0.04][0]["best"]["delta"]
    eta1_004 = [r for r in c7_sh["n_1"]["curve"] if r["eta"] == 0.04][0]["best"]["eta_act"]
    d2_002 = [r for r in c7_sh["n_2"]["curve"] if r["eta"] == 0.02][0]["best"]["delta"]
    eta2_002 = [r for r in c7_sh["n_2"]["curve"] if r["eta"] == 0.02][0]["best"]["eta_act"]
    d3_000 = [r for r in c7_sh["n_3"]["curve"] if r["eta"] == 0.0][0]["best"]["delta"]
    m44a_d4_001 = [r for r in c7_sh["n_4"]["curve"] if r["eta"] == 0.01][0]["best"]["delta"]
    m44a_d5_001 = [r for r in c7_sh["n_5"]["curve"] if r["eta"] == 0.01][0]["best"]["delta"]

    # Exact H_3 energy verification: H_3 = {(a,b,2a+3b)}
    H3 = [(a, b, (2 * a + 3 * b) % 7) for a in range(7) for b in range(7)]
    tot_w = 0.0
    for u in H3:
        for v in H3:
            w = 1.0
            for k in range(3):
                dk = (u[k] - v[k]) % 7
                if dk == 0:
                    continue
                elif dk == 1 or dk == 6:
                    w *= U1_C7
                else:
                    w = 0.0
                    break
            tot_w += w
    E_H3 = tot_w / (49.0 * 49.0)
    eta_H3 = math.log((VT_C7 ** 3) * E_H3) / 3.0
    delta_H3_exact = (math.log(49.0) + math.log(E_H3)) / 3.0

    # Product laws: u_{H_3} x p_1(0.04) on C_7^4 and u_{H_3} x p_2(0.02) on C_7^5
    prod4_eta = (3.0 * eta_H3 + eta1_004) / 4.0
    prod4_delta = (3.0 * delta_H3_exact + d1_004) / 4.0
    prod5_eta = (3.0 * eta_H3 + 2.0 * eta2_002) / 5.0
    prod5_delta = (3.0 * delta_H3_exact + 2.0 * d2_002) / 5.0

    # Rader-7 sign check: 7^{-2n/3} vs vt_7^{-n}
    sign_rows = []
    for n in range(1, 6):
        vt_inv = VT_C7 ** (-n)
        sev_bound = 7.0 ** (-2.0 * n / 3.0)
        sign_rows.append({
            "n": n,
            "vt_7_inv_n": vt_inv,
            "7_neg_2n_3": sev_bound,
            "ratio_bound_over_vt_inv": sev_bound / vt_inv,
            "bound_lt_vt_inv": sev_bound < vt_inv,
        })

    # Verify T2-1 exact spike threshold formula eta_spike(alpha) = (2/alpha - 1)*eta_n at n=500
    t2_spike_rows = []
    n = 500
    for alpha in (1.25, 1.50, 1.75, 2.00):
        thr_c23 = (2.0 / alpha - 1.0) * ETA_C23
        thr_d0 = (2.0 / alpha - 1.0) * LN_VT7
        vals = {}
        for eta in (0.002, 0.005, 0.010):
            # Asymptotic H_alpha(q)/n for mixture (1-a)Unif + a*u_{I_n} with a^2 = (e^{eta n}-1)/(e^{eta_n n}-1)
            h_asym = min(math.log(7.0), LN_VT7 - ETA_C23 + (alpha / (2.0 * (alpha - 1.0))) * (ETA_C23 - eta))
            # Direct exact finite-n=500 evaluation!
            a2 = math.expm1(eta * n) / math.expm1(ETA_C23 * n)
            a = math.sqrt(a2)
            # q has size M_I = floor((vt/e^{eta_C23})^n) at prob a/M_I + (1-a)/7^n, rest at (1-a)/7^n
            ln_MI = n * (LN_VT7 - ETA_C23)
            ln_7n = n * math.log(7.0)
            term1 = ln_MI + alpha * (math.log(a) - ln_MI)
            term2 = ln_7n + alpha * (math.log(1.0 - a) - ln_7n)
            mterm = max(term1, term2)
            ln_sum_p_alpha = mterm + math.log(math.exp(term1 - mterm) + math.exp(term2 - mterm))
            h_n500 = ln_sum_p_alpha / ((1.0 - alpha) * n)
            vals[str(eta)] = {"asym_gap": h_asym - LN_VT7, "n500_gap": h_n500 - LN_VT7}
        t2_spike_rows.append({
            "alpha": alpha,
            "eta_spike_c23": thr_c23,
            "eta_spike_delta0": thr_d0,
            "evals": vals,
        })

    return {
        "H3_exact_E": E_H3,
        "H3_exact_eta": eta_H3,
        "H3_exact_delta": delta_H3_exact,
        "H3_l2_sq": 1.0 / 49.0,
        "m44a_H3_reported_delta": d3_000,
        "C7_4_eta001": {
            "m44a_reported_delta": m44a_d4_001,
            "prod_H3_x_p1_004_eta": prod4_eta,
            "prod_H3_x_p1_004_delta": prod4_delta,
            "m44a_overshoot_pct": 100.0 * (m44a_d4_001 / prod4_delta - 1.0),
        },
        "C7_5_eta001": {
            "m44a_reported_delta": m44a_d5_001,
            "prod_H3_x_p2_002_eta": prod5_eta,
            "prod_H3_x_p2_002_delta": prod5_delta,
            "m44a_overshoot_pct": 100.0 * (m44a_d5_001 / prod5_delta - 1.0),
        },
        "rader7_sign_rows": sign_rows,
        "beta_star_H3_vs_C23": DELTA_H3 / ETA_C23,
        "t2_1_spike_rows": t2_spike_rows,
    }


def probe6_t4_m45b_and_t4_c11_1() -> dict:
    m45b = load_json("research/08_open_exploration/2026-12-24_move45-frey-phish-fiber-and-h9pow4-polish/m45b_fiber_milp_d4_d5_out.json")["cases"]
    rows = []
    max_err = 0.0
    for name, c in m45b.items():
        pred = c["alpha_k"] * ((c["q"] / 2.0) ** (c["d"] - c["k"]))
        err = abs(c["lp_val"] - pred)
        max_err = max(max_err, err)
        rows.append({"name": name, "lp_val": c["lp_val"], "formula": pred, "abs_err": err})
    return {
        "m45b_rows": rows,
        "m45b_max_abs_err": max_err,
        "qstab_C7_2": 49.0 / 4.0,
        "floor_vt_C7_2": math.floor(VT_C7 ** 2),
        "sqrt_floor_vt_C7_2": math.sqrt(math.floor(VT_C7 ** 2)),
        "vt_P5_times_vt_C7": 3.0 * VT_C7,
    }


def probe7_g27_and_calibration() -> dict:
    verts, masks = build_g27_masks()
    degs = [m.bit_count() for m in masks]
    assert all(d == 10 for d in degs)
    lams, mus = set(), set()
    for i in range(27):
        for j in range(i + 1, 27):
            common = (masks[i] & masks[j]).bit_count()
            if (masks[i] >> j) & 1:
                lams.add(common)
            else:
                mus.add(common)
    assert lams == {1} and mus == {5}

    alpha_g27 = exact_alpha_bitmask(masks)
    # Check W = I + 0.2 A(G_27) properties: since SRG(27,10,1,5) obeys A^2 = 5I - 4A + 5J,
    # spectrum of A is: 10 (mult 1), 1 (mult 20), -5 (mult 6) -> trace check!
    tr_check = 1 * 10 + 20 * 1 + 6 * (-5)
    tr_a2_check = 1 * 100 + 20 * 1 + 6 * 25
    assert tr_check == 0 and tr_a2_check == 270
    # Dual handle W = I + 0.2 * A has eigs: 3 (mult 1), 1.2 (mult 20), 0 (mult 6) -> PSD, >= 0, row sum 3 = 27/9!
    eta_star_g27 = math.log(9.0 / 7.0)
    eta_spike_15 = (2.0 / 1.5 - 1.0) * eta_star_g27
    return {
        "srg_params": [27, 10, 1, 5],
        "alpha_g27_exact": alpha_g27,
        "spectrum_A": {"10": 1, "1": 20, "-5": 6},
        "trace_A": tr_check,
        "trace_A2": tr_a2_check,
        "W_handle_u": 0.2,
        "W_row_sum": 1.0 + 10.0 * 0.2,
        "expected_27_over_9": 3.0,
        "W_min_eig": 1.0 + (-5.0) * 0.2,
        "t2_1_eta_star_ln_9_7": eta_star_g27,
        "t2_1_eta_spike_alpha_1_5": eta_spike_15,
        "t2_1_g27_005_killed_by_t4_kill1_at_n_ge": math.floor(math.log(2.0) / 0.05) + 1,
    }


def main() -> int:
    t0 = time.perf_counter()
    ast_res = self_ast_check(Path(__file__).resolve())
    assert ast_res["violations"] == 0, f"AST violations: {ast_res}"

    out = {
        "self_ast_check": ast_res,
        "probe1_t4_kill1": probe1_t4_kill1(),
        "probe2_t1_h9_h12_s29": probe2_t1_h9_h12_and_s29(),
        "probe3_t3_c5_forensic": probe3_t3_c5_forensic(),
        "probe4_t3_h0_perp_h3_qh": probe4_t3_h0_perp_h3_and_qh(),
        "probe5_t2_m44a_rader7_t2_1": probe5_t2_m44a_and_rader7_and_t2_1(),
        "probe6_t4_m45b_and_t4_c11_1": probe6_t4_m45b_and_t4_c11_1(),
        "probe7_g27_calibration": probe7_g27_and_calibration(),
    }
    out["elapsed_s"] = round(time.perf_counter() - t0, 4)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"OK AST={ast_res['violations']} elapsed={out['elapsed_s']}s -> {OUT_PATH.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
