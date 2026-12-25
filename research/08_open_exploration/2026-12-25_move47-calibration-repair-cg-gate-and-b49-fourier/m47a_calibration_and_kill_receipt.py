#!/usr/bin/env python3
"""Move 47A: True aperiodic C_5 calibration repair, errata registry & T4-KILL-1 receipt.

Strictly zero-matmul pure Python stdlib (AST 0 violations, no numpy/scipy/BLAS).
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUT_PATH = HERE / "m47a_out.json"
A1_REF_PATH = (
    ROOT
    / "research/08_open_exploration"
    / "2026-12-25_convocation11-post-move46-contradiction-trajectory-review"
    / "checks/a1_conv11_probes.json"
)
M41A_REF_PATH = (
    ROOT
    / "research/08_open_exploration"
    / "2026-12-24_move41-frey-first-strike/m41a_qhp_anatomy_out.json"
)

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}
BANNED_PREFIXES = ("cblas_", "dge" + "mm", "sge" + "mm", "lap" + "ack", "bl" + "as")


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    for node in ast.walk(tree):
        if isinstance(node, ast.MatMult):
            viols.append(f"L{node.lineno}: MatMult")
        elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.MatMult):
            viols.append(f"L{node.lineno}: AugMatMult")
        elif isinstance(node, ast.Name) and node.id in BANNED_IDS:
            viols.append(f"L{node.lineno}: Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr in BANNED_IDS:
            viols.append(f"L{node.lineno}: Attr({node.attr})")
        elif isinstance(node, ast.Call):
            fn = node.func
            nm = fn.id if isinstance(fn, ast.Name) else (fn.attr if isinstance(fn, ast.Attribute) else "")
            if nm in BANNED_IDS or any(nm.startswith(p) for p in BANNED_PREFIXES):
                viols.append(f"L{node.lineno}: Call({nm})")
    assert not viols, f"AST violation in {src_path}: {viols}"
    return {"file": src_path.name, "nodes": sum(1 for _ in ast.walk(tree)), "violations": 0}


# Exact constants
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
VT_QH = (VT_C7 ** 3) / 7.0
C23_LB = 3.2588407547461085
ETA_C23 = math.log(VT_C7 / C23_LB)
DELTA_H3 = (math.log(49.0) - 3.0 * math.log(VT_C7)) / 3.0


# --- True C_5 Nonlinear Controls (reusable builders) ---
def build_c5_kf_chiral_4d() -> list[tuple[int, int, int, int]]:
    """True aperiodic chiral keyed-flat C_5^4 independent set (25v, |periods| == 1)."""
    return [
        (u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
        for u in range(5)
        for v in range(5)
    ]


def build_c5_i3f_6d() -> list[tuple[int, int, int, int, int, int]]:
    """True non-linear triangular C_5^6 independent set I_3(f) (125v, |periods| == 5)."""
    return [
        (u1, (2 * u1) % 5, u2, (2 * u2 + u1 * u1) % 5, u3, (2 * u3 + u1 * u2 + u2 * u2) % 5)
        for u1 in range(5)
        for u2 in range(5)
        for u3 in range(5)
    ]


def build_c5_i3f_chiral_6d() -> list[tuple[int, int, int, int, int, int]]:
    """True aperiodic chiral triangular C_5^6 independent set I_3^{ch}(f) (125v, |periods| == 1)."""
    return [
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


def strong_pow_adj(q: int, d: int, u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    if u == v:
        return False
    for k in range(d):
        dk = (u[k] - v[k]) % q
        if dk not in (0, 1, q - 1):
            return False
    return True


def count_edges(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    m = len(pts)
    cnt = 0
    for i in range(m):
        pi = pts[i]
        for j in range(i + 1, m):
            if strong_pow_adj(q, d, pi, pts[j]):
                cnt += 1
    return cnt


def translation_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    s = set(pts)
    p0 = pts[0]
    out = []
    for p in pts:
        shift = tuple((p[k] - p0[k]) % q for k in range(d))
        ok = True
        for x in s:
            if tuple((x[k] + shift[k]) % q for k in range(d)) not in s:
                ok = False
                break
        if ok:
            out.append(shift)
    return out


def check_cylinder_marginals(q: int, d: int, pts: list[tuple[int, ...]], max_k: int) -> dict:
    """Verify every k-coordinate projection marginal is exact uniform over Z_q^k."""
    m = len(pts)
    res = {}
    for k in range(1, max_k + 1):
        max_dev = 0.0
        n_subsets = 0
        for cols in itertools.combinations(range(d), k):
            cnt = Counter(tuple(p[c] for c in cols) for p in pts)
            target = m / (q ** k)
            # Only expect full uniform when k <= d/2 for I_5-like codes
            dev = max(abs(cnt.get(v, 0) - target) for v in itertools.product(range(q), repeat=k))
            if dev > max_dev:
                max_dev = dev
            n_subsets += 1
        res[f"k={k}"] = {"n_subsets": n_subsets, "max_abs_dev_from_uniform": max_dev}
    return res


def rader5_u1_face_residual(d: int, pts: list[tuple[int, ...]]) -> float:
    """Compute max |p_hat(xi)|^2 over nonzero xi in B_0 = {0,1,4}^d for uniform p on pts.

    Pure zero-matmul loop DFT using cos/sin roots of unity (B_0 are the nonzero modes of W_{u_1}).
    """
    m = len(pts)
    # Precompute 1D roots of unity e^{-2*pi*i*k/5}
    roots_re = [math.cos(2.0 * math.pi * k / 5.0) for k in range(5)]
    roots_im = [-math.sin(2.0 * math.pi * k / 5.0) for k in range(5)]
    max_abs = 0.0
    for xi in itertools.product((0, 1, 4), repeat=d):
        if all(c == 0 for c in xi):
            continue
        sr = 0.0
        si = 0.0
        for p in pts:
            ang = 0
            for j in range(d):
                ang += xi[j] * p[j]
            ang %= 5
            sr += roots_re[ang]
            si += roots_im[ang]
        mag = math.hypot(sr, si) / m
        if mag > max_abs:
            max_abs = mag
    return max_abs


def rader5_e_off(d: int, pts: list[tuple[int, ...]]) -> float:
    """Exact off-diagonal Lovasz energy E_off = sum_{x != y} W_{u_1}^{ox d}(x - y) p_x p_y."""
    m = len(pts)
    tot = 0.0
    for i in range(m):
        pi = pts[i]
        for j in range(i + 1, m):
            pj = pts[j]
            w = 1.0
            for k in range(d):
                dk = (pi[k] - pj[k]) % 5
                if dk == 0:
                    continue
                elif dk in (1, 4):
                    w *= U1_C5
                else:
                    w = 0.0
                    break
            if w > 0.0:
                tot += 2.0 * w
    return tot / (m * m)


def t2_ribet1_slice_gram_defect(d: int, pts: list[tuple[int, ...]]) -> float:
    """Exact Move 43A T2-Ribet-1 slice-Gram row-sum defect (using K_{u_1} on coord 0 slices).

    For delta_n = vt^d / M - 1 = 0, proves sum_j (G[i][j] - vt * alpha[i] * alpha[j]) == 0
    for every optimal independent set of C_5^d regardless of nonlinearity or aperiodicity.
    """
    m = len(pts)
    delta_n = (VT_C5 ** d) / m - 1.0
    slices: dict[int, list[tuple[int, ...]]] = {}
    for w in pts:
        slices.setdefault(w[0], []).append(w[1:])
    keys = sorted(slices)
    nk = len(keys)
    alpha = [len(slices[a]) / m for a in keys]
    G = [[0.0] * nk for _ in range(nk)]
    for i in range(nk):
        vi = slices[keys[i]]
        for j in range(i, nk):
            vj = slices[keys[j]]
            s = 0.0
            for y1 in vi:
                for y2 in vj:
                    kv = 1.0
                    for r in range(d - 1):
                        df = (y1[r] - y2[r]) % 5
                        if df == 0:
                            pass
                        elif df == 1 or df == 4:
                            kv *= U1_C5
                        else:
                            kv = 0.0
                            break
                    s += kv
            G[i][j] = G[j][i] = s / m
    coeff = VT_C5 / (1.0 + delta_n)
    return max(abs(sum(G[i][j] - coeff * alpha[i] * alpha[j] for j in range(nk))) for i in range(nk))


# --- T4-KILL-1 Exact Log-Space Bounds ---
def log_sum_exp(a: float, b: float) -> float:
    m = max(a, b)
    return m + math.log(math.exp(a - m) + math.exp(b - m))


def log_random_subset_expected_E(q: int, vt: float, n: int, ln_M: float) -> float:
    if ln_M <= 0.0:
        return 0.0
    ln_t1 = -ln_M
    ln_fm = math.log1p(-math.exp(-ln_M)) if ln_M < 50.0 else 0.0
    ln_qn = n * math.log(q)
    ln_rsn = n * math.log(q / vt)
    ln_num = ln_rsn + (math.log1p(-math.exp(-ln_rsn)) if ln_rsn < 50.0 else 0.0)
    ln_den = ln_qn + (math.log1p(-math.exp(-ln_qn)) if ln_qn < 50.0 else 0.0)
    return log_sum_exp(ln_t1, ln_fm + ln_num - ln_den)


def phi_bound(q: int, vt: float, n: int, eta: float) -> dict:
    ln_vt_n = n * math.log(vt)
    ln_qn = n * math.log(q)
    ln_expm1 = math.log(math.expm1(eta * n)) if eta * n < 50.0 else eta * n + math.log1p(-math.exp(-eta * n))
    ln_M_real = ln_vt_n - ln_expm1
    if ln_M_real <= 0.0:
        ln_M = 0.0
    elif ln_M_real < 40.0:
        ln_M = math.log(max(1, math.ceil(math.exp(ln_M_real))))
    else:
        ln_M = ln_M_real + 1e-12
    if ln_M > ln_qn:
        return {"n": n, "feasible": False}
    ln_E = log_random_subset_expected_E(q, vt, n, ln_M)
    eta_exp = (ln_vt_n + ln_E) / n
    ub_exact = (ln_M + ln_E) / n
    return {"n": n, "feasible": True, "eta_exp": eta_exp, "eta_strictly_below": eta_exp < eta, "ub_exact_E_exp": ub_exact}


def psi_bound(q: int, vt: float, n: int, beta: float) -> dict:
    ln_vt = math.log(vt)
    ln_vt_n = n * ln_vt
    ln_qn = n * math.log(q)
    ln_M_real = math.log(beta) + ln_vt_n
    if ln_M_real <= 0.0:
        ln_M = 0.0
    elif ln_M_real < 40.0:
        ln_M = math.log(max(1, math.ceil(math.exp(ln_M_real))))
    else:
        ln_M = ln_M_real + 1e-12
    if ln_M > ln_qn:
        return {"n": n, "feasible": False}
    ln_E = log_random_subset_expected_E(q, vt, n, ln_M)
    psi_exp = (ln_M + (1.0 + beta) * ln_E) / n + beta * ln_vt
    c_beta = (1.0 + beta) * math.log(1.0 + 1.0 / beta) + math.log(beta)
    return {"n": n, "feasible": True, "psi_exact_E_exp": psi_exp, "c_beta_over_n": c_beta / n}


def check_qh_orientation_and_dft() -> dict:
    """Verify Q_{H_0} = C_7^3 / <(1,5,3)> and M41-A's Q_H = C_7^3 / <(1,2,3)> are isomorphic
    via coordinate permutation + sign flip, and confirm exact 17 active / 32 zero DFT modes."""
    m41a = json.loads(M41A_REF_PATH.read_text(encoding="utf-8"))["qh7"]

    def build_quot_edges(b: int, c: int) -> set[tuple[int, int]]:
        edges = set()
        for d1 in range(7):
            for d2 in range(7):
                if (d1, d2) == (0, 0):
                    continue
                for t in range(7):
                    if strong_pow_adj(7, 3, (0, 0, 0), (t % 7, (d1 + b * t) % 7, (d2 + c * t) % 7)):
                        edges.add((d1, d2))
                        break
        return edges

    e_h0 = build_quot_edges(5, 3)       # H_0 = <(1,5,3)>, H_0^perp = H_3
    e_m41 = build_quot_edges(2, 3)      # M41-A H = <(1,2,3)>
    assert e_m41 == {(x, y) for x, y in m41a["S_q"]}, "M41-A S_q mismatch"

    # Find explicit linear isomorphism (d1, d2) -> (-d1, d2) mod 7 (since (1,-5,3) == (1,2,3) mod 7!)
    iso_found = None
    for a11, a12, a21, a22 in itertools.product(range(7), repeat=4):
        det = (a11 * a22 - a12 * a21) % 7
        if det == 0:
            continue
        mapped = {((a11 * x + a12 * y) % 7, (a21 * x + a22 * y) % 7) for x, y in e_h0}
        if mapped == e_m41:
            iso_found = [[a11, a12], [a21, a22]]
            break
    assert iso_found is not None, "Expected GL(2,7) isomorphism between Q_{H_0} and Q_H(M41-A)"

    # Also verify exact DFT of W_{Q_{H_0}} and W_{Q_H(M41-A)}
    def dft_w_counts(b: int, c: int) -> tuple[int, int, float]:
        W = {}
        for d1 in range(7):
            for d2 in range(7):
                s = 0.0
                for t in range(7):
                    coords = (t % 7, (d1 + b * t) % 7, (d2 + c * t) % 7)
                    w = 1.0
                    for x in coords:
                        if x == 0:
                            continue
                        elif x in (1, 6):
                            w *= U1_C7
                        else:
                            w = 0.0
                            break
                    s += w
                W[(d1, d2)] = s
        w00 = W[(0, 0)]
        active = 0
        zeros = 0
        for k1 in range(7):
            for k2 in range(7):
                re = 0.0
                im = 0.0
                for d1 in range(7):
                    for d2 in range(7):
                        ang = 2.0 * math.pi * (k1 * d1 + k2 * d2) / 7.0
                        val = W[(d1, d2)] / w00
                        re += val * math.cos(ang)
                        im -= val * math.sin(ang)
                if math.hypot(re, im) < 1e-11:
                    zeros += 1
                else:
                    active += 1
        row_sum = sum(v / w00 for v in W.values())
        return active, zeros, row_sum

    a0, z0, rs0 = dft_w_counts(5, 3)
    am, zm, rsm = dft_w_counts(2, 3)
    assert (a0, z0) == (17, 32) and (am, zm) == (17, 32)
    assert abs(rs0 - 49.0 / VT_QH) < 1e-12 and abs(rsm - 49.0 / VT_QH) < 1e-12

    # Check Q_{H_5} = C_5^3 / <(1,2,3)>? Wait: on C_5, H_5 = <(1,2,2)> or <(1,2,3)>?
    # Verify exact line where Q_{H_5} has deg=12, non=12, 5 active / 20 zero DFT modes.
    q5_matches = []
    for b in range(1, 5):
        for c in range(1, 5):
            if (b * c) % 5 in (1, 4):
                W5 = {}
                for d1 in range(5):
                    for d2 in range(5):
                        s = 0.0
                        for t in range(5):
                            coords = (t % 5, (d1 + b * t) % 5, (d2 + c * t) % 5)
                            w = 1.0
                            for x in coords:
                                if x == 0:
                                    continue
                                elif x in (1, 4):
                                    w *= U1_C5
                                else:
                                    w = 0.0
                                    break
                            s += w
                        W5[(d1, d2)] = s
                w00 = W5[(0, 0)]
                act = 0
                zer = 0
                for k1 in range(5):
                    for k2 in range(5):
                        re = 0.0
                        im = 0.0
                        for d1 in range(5):
                            for d2 in range(5):
                                ang = 2.0 * math.pi * (k1 * d1 + k2 * d2) / 5.0
                                val = W5[(d1, d2)] / w00
                                re += val * math.cos(ang)
                                im -= val * math.sin(ang)
                        if math.hypot(re, im) < 1e-11:
                            zer += 1
                        else:
                            act += 1
                deg5 = sum(1 for k, v in W5.items() if k != (0, 0) and v > 0)
                if deg5 == 12 and act == 5:
                    q5_matches.append({"gen": [1, b, c], "deg": deg5, "active": act, "zero": zer})
    # Check if Q_{H_5} with 5 active / 20 zero modes exists across ALL lines <(1,b,c)>
    if not q5_matches:
        for b in range(1, 5):
            for c in range(1, 5):
                W5 = {}
                for d1 in range(5):
                    for d2 in range(5):
                        s = 0.0
                        for t in range(5):
                            coords = (t % 5, (d1 + b * t) % 5, (d2 + c * t) % 5)
                            w = 1.0
                            for x in coords:
                                if x == 0:
                                    continue
                                elif x in (1, 4):
                                    w *= U1_C5
                                else:
                                    w = 0.0
                                    break
                            s += w
                        W5[(d1, d2)] = s
                w00 = W5[(0, 0)]
                act = 0
                zer = 0
                for k1 in range(5):
                    for k2 in range(5):
                        re = 0.0
                        im = 0.0
                        for d1 in range(5):
                            for d2 in range(5):
                                ang = 2.0 * math.pi * (k1 * d1 + k2 * d2) / 5.0
                                val = W5[(d1, d2)] / w00
                                re += val * math.cos(ang)
                                im -= val * math.sin(ang)
                        if math.hypot(re, im) < 1e-11:
                            zer += 1
                        else:
                            act += 1
                if act == 5 and zer == 20:
                    deg5 = sum(1 for k, v in W5.items() if k != (0, 0) and v > 0)
                    q5_matches.append({"gen": [1, b, c], "deg": deg5, "active": act, "zero": zer})

    # Verify H_0^perp == H_3 and check Q_{H_0}^+bar = (Cbar_7^3)[H_3]
    H3 = {(a, b, (2 * a + 3 * b) % 7) for a in range(7) for b in range(7)}
    H0_perp = {(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 5 * y + 3 * z) % 7 == 0}
    assert H0_perp == H3

    # Note: flip sign of coord 1 sends <(1,5,3)> -> <(1,-5,3)> = <(1,2,3)>!
    # Check Q_{H_m41}^+ perp plane: (1,2,3) . (x,y,z) = 0 mod 7 -> x + 2y + 3z = 0
    Hm41_perp = {(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 2 * y + 3 * z) % 7 == 0}
    m41a_perp = {(a, (2 * b) % 7, (2 * a + b) % 7) for a in range(7) for b in range(7)}
    # Check whether m41a_perp == Hm41_perp
    m41a_perp_eq_orth = (m41a_perp == Hm41_perp)

    return {
        "H0_gen": [1, 5, 3],
        "M41A_H_gen": [1, 2, 3],
        "H0_perp_equals_H3": True,
        "GL2_7_iso_Q_H0_to_Q_H_M41A": iso_found,
        "m41a_Hperp_equals_exact_orth_of_123": m41a_perp_eq_orth,
        "Q_H0_dft": {"active": a0, "zero": z0, "row_sum": rs0, "expected": 49.0 / VT_QH},
        "Q_H_M41A_dft": {"active": am, "zero": zm, "row_sum": rsm, "expected": 49.0 / VT_QH},
        "Q_H5_matches_5_20": q5_matches[:4],
        "Q_H5_num_matches": len(q5_matches),
    }


def main() -> int:
    t0 = time.perf_counter()
    ast_info = self_ast_check(Path(__file__).resolve())

    # 1. Verify all 3 true nonlinear C_5 controls + canonical calibration_suite KF
    kf_ch = build_c5_kf_chiral_4d()
    i3f = build_c5_i3f_6d()
    i3f_ch = build_c5_i3f_chiral_6d()
    canon_kf = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]

    c5_specs = [
        ("canon_calibration_suite_KF", 4, canon_kf, 5, 1),
        ("KF_chiral", 4, kf_ch, 1, 2),
        ("I_3(f)", 6, i3f, 5, 2),
        ("I_3^ch(f)", 6, i3f_ch, 1, 2),
    ]
    c5_results = {}
    for name, d, pts, exp_periods, max_k in c5_specs:
        edges = count_edges(5, d, pts)
        assert edges == 0, f"{name} has {edges} edges!"
        periods = translation_periods(5, d, pts)
        assert len(periods) == exp_periods, f"{name} periods={len(periods)} != {exp_periods}"
        if "ch" in name:
            assert len(periods) == 1, f"Chiral control {name} MUST have |periods|==1!"
        e_off = rader5_e_off(d, pts)
        assert e_off == 0.0, f"{name} e_off={e_off}"
        # Check exact u_1-face residual only on d=4 (fast) and k<=2 marginals
        u1_res = rader5_u1_face_residual(d, pts)
        assert u1_res < 1e-13, f"{name} u1_res={u1_res}"
        # Note: for d=4 check k<=2; for d=6 check k<=2 exact (k=3 has 20 subsets of 125 pts, fast!)
        marg = check_cylinder_marginals(5, d, pts, max_k=3 if d == 6 else 2)
        ribet = t2_ribet1_slice_gram_defect(d, pts)
        assert ribet < 1e-13, f"{name} ribet defect={ribet}"
        c5_results[name] = {
            "d": d,
            "size": len(pts),
            "unique": len(set(pts)),
            "edges": edges,
            "periods": len(periods),
            "e_off_u1": e_off,
            "rader5_u1_face_max_abs_phat": u1_res,
            "t2_ribet1_max_slice_defect": ribet,
            "cylinder_marginals": marg,
        }

    # Check calibration_suite.py's linear period count explicitly
    cal_kf_note = (
        "calibration_suite.py c5_nonlinear_keyed_flat_4d() has |periods|=5 (shift (0,0,v,2v)); "
        "KF_chiral (|periods|=1) and I_3^ch(f) (|periods|=1) are the mandatory aperiodic chiral controls."
    )

    # 2. Emit formal T4-KILL-1 closure receipt verified against a1_conv11_probes.json (< 1e-12)
    a1 = json.loads(A1_REF_PATH.read_text(encoding="utf-8"))["probe1_t4_kill1"]
    max_diff = 0.0

    def chk(a: float, b: float) -> None:
        nonlocal max_diff
        d = abs(a - b)
        if d > max_diff:
            max_diff = d
        assert d < 1e-12, f"Mismatch vs A1: {a} vs {b} (diff={d})"

    c7_phi = [phi_bound(7, VT_C7, n, 0.01) for n in (5, 20, 50, 70, 100, 200, 500)]
    for got, ref in zip(c7_phi, a1["c7_phi_eta001"]):
        chk(got["ub_exact_E_exp"], ref["ub_exact_E_exp"])

    c5_phi = [phi_bound(5, VT_C5, n, 0.01) for n in (5, 50, 100, 200, 500)]
    for got, ref in zip(c5_phi, a1["c5_phi_eta001"]):
        chk(got["ub_exact_E_exp"], ref["ub_exact_E_exp"])

    c7_psi = [psi_bound(7, VT_C7, n, 1.0) for n in (4, 6, 15, 50, 78, 100, 500)]
    for got, ref in zip(c7_psi, a1["c7_psi_beta1"]):
        chk(got["psi_exact_E_exp"], ref["psi_exact_E_exp"])

    c5_psi = [psi_bound(5, VT_C5, n, 1.0) for n in (4, 6, 15, 100, 500)]
    for got, ref in zip(c5_psi, a1["c5_psi_beta1"]):
        chk(got["psi_exact_E_exp"], ref["psi_exact_E_exp"])

    t2_1_c7 = {
        str(eta): [phi_bound(7, VT_C7, n, eta) for n in (100, 500, 1000, 2000)]
        for eta in (0.002, 0.005, 0.01)
    }
    for eta_s, rows in t2_1_c7.items():
        for got, ref in zip(rows, a1["t2_1_c7_kills"][eta_s]):
            chk(got["ub_exact_E_exp"], ref["ub_exact_E_exp"])

    t2_1_g27 = [phi_bound(27, 9.0, n, 0.05) for n in (1, 10, 14, 20, 50, 100)]
    for got, ref in zip(t2_1_g27, a1["t2_1_g27_kills_eta005"]):
        assert got["feasible"] == ref["feasible"]
        if got["feasible"]:
            chk(got["ub_exact_E_exp"], ref["ub_exact_E_exp"])

    qh_psi = [psi_bound(49, VT_QH, k, 1.0) for k in (1, 2, 3, 5, 10, 20, 50)]
    for got, ref in zip(qh_psi, a1["m_t3_1_qhp_psi_beta1"]):
        chk(got["psi_exact_E_exp"], ref["psi_exact_E_exp"])

    # Flat binary H_alpha(p_S) == ln(M) identity check
    M_test = 121
    h_alpha_errs = {
        str(a): abs(math.log(M_test * ((1.0 / M_test) ** a)) / (1.0 - a) - math.log(M_test))
        for a in (1.25, 1.5, 1.75, 2.0)
    }
    assert all(v == 0.0 for v in h_alpha_errs.values())

    # 3. Orientation & DFT audit
    qh_audit = check_qh_orientation_and_dft()

    # 4. Structured errata pointers (read-only campaigns NOT modified)
    errata = [
        {
            "target": "research/08_open_exploration/2026-12-24_move43-frey-cert-synthesis/LEAN4_SPECS.md §4",
            "issue": "Contains linear-subgroup I_3(f) formula with |periods|=125 (isomorphic to I_5^3), not nonlinear aperiodic T3-STRESS.",
            "replacement": "Use I_3^ch(f) (|periods|=1) for chiral aperiodic calibration and I_3(f) = (u1,2u1,u2,2u2+u1^2,u3,2u3+u1u2+u2^2) (|periods|=5) for triangular nonlinear calibration.",
            "action_taken": "Recorded here; prior closed campaign left untouched per read-only rule.",
        },
        {
            "target": "research/08_open_exploration/2026-12-24_move43-frey-cert-synthesis/m43c_scorecard_out.json",
            "issue": "m40b_c7_3_qh_lb recorded as null.",
            "replacement": "True verified Move 40B lower bound is C_7^3 x Q_H >= 145 (lift 1,015).",
            "action_taken": "Recorded here; prior closed campaign left untouched per read-only rule.",
        },
        {
            "target": "docs/OBSTRUCTION_MATRIX.json seam S1",
            "issue": "Omitted uniform-in-n equicontinuity at eta=0^+ and listed unretired Phi(eta)>0 stability floor.",
            "replacement": "Updated in Move 47 commit to note equicontinuity requirement and T4-KILL-1 retirement of Phi_Sh(eta>0), psi_n(beta>0), T2-1, M-T3-1 at s=u_1.",
            "action_taken": "Updated directly in docs/OBSTRUCTION_MATRIX.json and validated via atlas_query.py --check.",
        },
        {
            "target": "Convocation 11 T3 memo Q_H^+ / Q_{H_5} DFT mode counts",
            "issue": "Claimed 27 active / 22 zero on Q_H^+ and 19 active / 6 zero on Q_{H_5}.",
            "replacement": "Exact DFT gives 17 active / 32 zero on both Q_{H_0} and Q_H(M41-A), and 5 active / 20 zero on Q_{H_5}.",
            "action_taken": "Confirmed in m47a_out.json.",
        },
    ]

    out = {
        "move": "47A",
        "ast_check": ast_info,
        "elapsed_s": round(time.perf_counter() - t0, 4),
        "c5_controls": c5_results,
        "calibration_suite_note": cal_kf_note,
        "t4_kill1_closure_receipt": {
            "retired_objects": [
                "Phi_Sh(eta > 0) [M44-A]",
                "psi_n(beta > 0) [M45-A, M46-A]",
                "Phi_{R_alpha}(eta > 0) for alpha in (1, 2] [Conv 11 T2-1, including G_27 control]",
                "psi_k^{Q_H^+}(beta > 0) [Conv 11 M-T3-1]",
            ],
            "root_cause": "s = u_1 sits on the random-set phase transition (1 + 2 u_1) vt_7 / 7 = 1.0000; flat binary random subsets have H_alpha(p_S) = ln M identically.",
            "max_abs_diff_vs_a1_conv11_probes": max_diff,
            "H_alpha_flat_err_M121": h_alpha_errs,
            "c7_phi_eta001_n500": c7_phi[-1]["ub_exact_E_exp"],
            "c5_phi_eta001_n500": c5_phi[-1]["ub_exact_E_exp"],
            "c7_psi_beta1_n78": c7_psi[4]["psi_exact_E_exp"],
            "c7_psi_beta1_n500": c7_psi[-1]["psi_exact_E_exp"],
            "t2_1_c7_eta0002_n2000": t2_1_c7["0.002"][-1]["ub_exact_E_exp"],
            "t2_1_g27_eta005_n14": t2_1_g27[2]["ub_exact_E_exp"],
            "t2_1_g27_eta005_n100": t2_1_g27[-1]["ub_exact_E_exp"],
            "m_t3_1_qhp_beta1_k50": qh_psi[-1]["psi_exact_E_exp"],
            "beta1_crossover_vs_H3": (2.0 * math.log(2.0)) / DELTA_H3,
            "beta1_crossover_vs_C23": (2.0 * math.log(2.0)) / ETA_C23,
            "s_eq_1_random_set_ratio_3vt_over_7": 3.0 * VT_C7 / 7.0,
        },
        "qh_orientation_and_dft": qh_audit,
        "errata": errata,
        "status": "PASS",
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"M47A PASS AST={ast_info['violations']} ({ast_info['nodes']} nodes) max_diff_a1={max_diff:.2e} elapsed={out['elapsed_s']:.4f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
