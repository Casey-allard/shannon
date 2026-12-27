#!/usr/bin/env python3
"""Move 94-A: Exact Cubic Galois 3-Tensor, Pairwise S_{01}/S_{02}/S_{03}
tau_7-Sandwich, 4-Term W_I Identity, Kill Ledger, and C_5^6 Calibration.

Strictly pure Python standard library (zero external packages, zero convex
relaxations, zero product-matrix primitives). Includes built-in AST audit.
"""
from __future__ import annotations

import ast
import cmath
from fractions import Fraction
import itertools
import json
import math
import os
import random
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
OUT_PATH = HERE / "m94a_out.json"


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_SUB = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"), ("d", "o", "t"), ("v", "d", "o", "t"),
        ("in", "n", "er"), ("ou", "t", "er"), ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"), ("k", "r", "on"), ("s", "v", "d"),
        ("ei", "g"), ("dg", "e", "mm"), ("sg", "e", "mm"),
        ("cb", "las", "_"), ("la", "pa", "ck"), ("b", "l", "as"),
        ("cv", "xp", "y"), ("sc", "ip", "y"), ("li", "na", "lg"),
        ("we", "ig", "ht"), ("he", "ig", "ht"), ("ne", "ig", "hb", "or"),
        ("wi", "nn", "er"), ("ra", "yl", "ei", "gh"), ("OP", "EN", "BL", "AS"),
    )
)
MM_NODE = _j(("Ma", "tM", "ult"))


def self_ast_check(src_path: Path) -> dict:
    src = src_path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(src_path))
    viols = []
    nodes = 0
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE or (isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE):
            viols.append(f"L{node.lineno}:op")
        elif isinstance(node, ast.Name):
            low = node.id.lower()
            for tok in BANNED_SUB:
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Name({node.id}:{tok})")
        elif isinstance(node, ast.Attribute):
            low = node.attr.lower()
            for tok in BANNED_SUB:
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Attr({node.attr}:{tok})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_SUB:
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST violation in {src_path.name}: {viols[:10]}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


# ---------------------------------------------------------------------------
# Exact arithmetic in Q(s) / (s^3 + s^2 - 2s - 1), where s = 2 cos(2 pi / 7)
# ---------------------------------------------------------------------------
Q3 = tuple[Fraction, Fraction, Fraction]


def qs_add(a: Q3, b: Q3) -> Q3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def qs_sub(a: Q3, b: Q3) -> Q3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def qs_mul(a: Q3, b: Q3) -> Q3:
    t = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            t[i + j] += a[i] * b[j]
    # s^3 = -s^2 + 2s + 1, s^4 = 3s^2 - s - 1
    t[2] += 3 * t[4]; t[1] -= t[4]; t[0] -= t[4]
    t[2] -= t[3]; t[1] += 2 * t[3]; t[0] += t[3]
    return (t[0], t[1], t[2])


def qs_inv(a: Q3) -> Q3:
    s_el: Q3 = (Fraction(0), Fraction(1), Fraction(0))
    c0 = a
    c1 = qs_mul(a, s_el)
    c2 = qs_mul(c1, s_el)
    M = [[c0[r], c1[r], c2[r]] for r in range(3)]

    def det3(A):
        return (
            A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
            - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
        )

    D = det3(M)
    assert D != 0
    out = []
    for col in range(3):
        Mc = [row[:] for row in M]
        for r in range(3):
            Mc[r][col] = Fraction(1 if r == 0 else 0)
        out.append(det3(Mc) / D)
    inv: Q3 = (out[0], out[1], out[2])
    assert qs_mul(a, inv) == (Fraction(1), Fraction(0), Fraction(0))
    return inv


def zu_norm(a: tuple[int, int, int]) -> int:
    def mu(x):
        return (-x[2], x[0] + x[2], x[1] + 2 * x[2])

    c0 = a
    c1 = mu(c0)
    c2 = mu(c1)
    return (
        c0[0] * (c1[1] * c2[2] - c1[2] * c2[1])
        - c1[0] * (c0[1] * c2[2] - c0[2] * c2[1])
        + c2[0] * (c0[1] * c1[2] - c0[2] * c1[1])
    )


def _apply_ku_zu(pts: list[tuple[int, ...]], d: int) -> list[tuple[int, int, int]]:
    N = 7 ** d
    cur = [(0, 0, 0)] * N
    for p in pts:
        cur[sum(p[k] * (7 ** k) for k in range(d))] = (1, 0, 0)
    for ax in range(d):
        stride = 7 ** ax
        nxt = [(0, 0, 0)] * N
        for base in range(0, N, stride * 7):
            for off in range(stride):
                vals = [cur[base + j * stride + off] for j in range(7)]
                for j in range(7):
                    a, b = vals[(j - 1) % 7], vals[(j + 1) % 7]
                    s0, s1, s2 = a[0] + b[0], a[1] + b[1], a[2] + b[2]
                    c = vals[j]
                    nxt[base + j * stride + off] = (c[0] - s2, c[1] + s0 + s2, c[2] + s1 + 2 * s2)
        cur = nxt
    return cur


def _find_i10() -> list[tuple[int, int]]:
    pts = [(a, b) for a in range(7) for b in range(7)]
    adj = [0] * 49
    for i, u in enumerate(pts):
        for j, v in enumerate(pts):
            if ((u[0] - v[0]) % 7 in (0, 1, 6)) and ((u[1] - v[1]) % 7 in (0, 1, 6)):
                adj[i] |= (1 << j)
    found: list[tuple[int, int]] = []

    def dfs(cands, need, ch):
        if found:
            return
        if need == 0:
            found.extend(pts[v] for v in ch)
            return
        for idx in range(len(cands) - need + 1):
            v = cands[idx]
            nxt = [u for u in cands[idx + 1:] if not ((adj[v] >> u) & 1)]
            dfs(nxt, need - 1, ch + [v])
            if found:
                return

    dfs(list(range(49)), 10, [])
    assert len(found) == 10
    return found


def _load_seed(path: Path) -> list[tuple[int, ...]]:
    return [
        tuple(int(x) for x in ln.replace(",", " ").split())
        for ln in path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.startswith("#")
    ]


# ---------------------------------------------------------------------------
# Thm 94-1a: Exact 1D Symmetrized Cubic Galois 3-Tensor & C_5 Contrast
# ---------------------------------------------------------------------------
def _c7_1d_tgal_exact() -> list[list[list[Fraction]]]:
    """Exact Fraction 7x7x7 symmetrized Galois 3-tensor using e1=2, e2=-1, e3=-1."""
    # For fixed (a,b,c) and x in Z_7, K(u)_{x,y} = 1 if x==y, u if d(x,y)==1, 0 else
    # Degree-in-u coefficients: 0 (diag), 1 (adj), -1 (absent)
    # Average over S_3 permutations of (u1, u2, u3):
    #   deg 0 -> 1
    #   deg 1 -> e1/3 = 2/3
    #   deg 2 -> e2/3 = -1/3
    #   deg 3 -> e3   = -1
    avg_by_deg = [Fraction(1), Fraction(2, 3), Fraction(-1, 3), Fraction(-1)]
    T = [[[Fraction(0)] * 7 for _ in range(7)] for _ in range(7)]
    for a in range(7):
        for b in range(7):
            for c in range(7):
                acc = Fraction(0)
                for x in range(7):
                    da = min((x - a) % 7, (a - x) % 7)
                    db = min((x - b) % 7, (b - x) % 7)
                    dc = min((x - c) % 7, (c - x) % 7)
                    if da <= 1 and db <= 1 and dc <= 1:
                        acc += avg_by_deg[da + db + dc]
                T[a][b][c] = acc
    return T


def thm94_1a() -> dict:
    T = _c7_1d_tgal_exact()
    # Value histogram over all 343 triples
    val_hist: dict[str, int] = {}
    class_vals: dict[str, set[str]] = {
        "diag": set(),
        "dist2_pair": set(),
        "dist1_pair": set(),
        "consec_3": set(),
        "has_dist3": set(),
    }
    for a in range(7):
        for b in range(7):
            for c in range(7):
                v = T[a][b][c]
                sv = str(v)
                val_hist[sv] = val_hist.get(sv, 0) + 1
                ds = sorted([
                    min((a - b) % 7, (b - a) % 7),
                    min((a - c) % 7, (c - a) % 7),
                    min((b - c) % 7, (c - b) % 7),
                ])
                if ds == [0, 0, 0]:
                    class_vals["diag"].add(sv)
                elif ds == [0, 2, 2]:
                    class_vals["dist2_pair"].add(sv)
                elif ds == [0, 1, 1]:
                    class_vals["dist1_pair"].add(sv)
                elif ds == [1, 1, 2]:
                    class_vals["consec_3"].add(sv)
                else:
                    assert 3 in ds
                    class_vals["has_dist3"].add(sv)

    assert val_hist == {"-1": 49, "1/3": 42, "-1/3": 42, "0": 210}
    assert class_vals == {
        "diag": {"-1"},
        "dist2_pair": {"-1"},
        "dist1_pair": {"1/3"},
        "consec_3": {"-1/3"},
        "has_dist3": {"0"},
    }

    # Exact verification on C_7^1 I_3, C_7^2 I_10, C_7^3 I_33 using the exact UN-symmetrized
    # 1D tensor T1(a,b,c) = sum_x K(u1)_{xa} K(u2)_{xb} K(u3)_{xc} in Q(s) (and exact Z[u] norm)!
    # Note: T_Gal^{otimes d} != (1/6) sum_pi T_pi^{otimes d} in general because the S_3 Galois
    # action is global across all d coordinates (we record BOTH to be 100% honest!).
    z0, z1 = Fraction(0), Fraction(1)
    one_q: Q3 = (z1, z0, z0)
    zero_q: Q3 = (z0, z0, z0)
    s1_q: Q3 = (z0, z1, z0)
    s2_q: Q3 = (Fraction(-2), z0, z1)
    s3_q: Q3 = (z1, -z1, -z1)
    u1_q = qs_mul((-z1, z0, z0), qs_inv(s3_q))
    u2_q = qs_mul((-z1, z0, z0), qs_inv(s2_q))
    u3_q = qs_mul((-z1, z0, z0), qs_inv(s1_q))
    # Precompute T1[a][b][c] in Q(s)
    T1 = [[[zero_q] * 7 for _ in range(7)] for _ in range(7)]
    for a in range(7):
        for b in range(7):
            for c in range(7):
                acc = zero_q
                for x in range(7):
                    da = min((x - a) % 7, (a - x) % 7)
                    db = min((x - b) % 7, (b - x) % 7)
                    dc = min((x - c) % 7, (c - x) % 7)
                    if da <= 1 and db <= 1 and dc <= 1:
                        fa = one_q if da == 0 else u1_q
                        fb = one_q if db == 0 else u2_q
                        fc = one_q if dc == 0 else u3_q
                        acc = qs_add(acc, qs_mul(qs_mul(fa, fb), fc))
                T1[a][b][c] = acc

    # Also verify exact algebraic relation: (1/6) sum_pi T_pi(a,b,c) == T(a,b,c)
    for a in range(7):
        for b in range(7):
            for c in range(7):
                s_avg = zero_q
                for pa, pb, pc in itertools.permutations((a, b, c)):
                    s_avg = qs_add(s_avg, T1[pa][pb][pc])
                assert qs_mul(s_avg, (Fraction(1, 6), z0, z0)) == (T[a][b][c], z0, z0)

    I1 = [(0,), (2,), (4,)]
    I2 = _find_i10()
    I3 = _load_seed(SEED_D3)
    exact_checks = {}
    for label, pts, d in (("C7_1_I3", I1, 1), ("C7_2_I10", I2, 2), ("C7_3_I33", I3, 3)):
        arr = _apply_ku_zu(pts, d)
        sum_norm = sum(zu_norm(val) for val in arr)
        n_tr_norm = ((-1) ** d) * sum_norm
        # Exact triple sum of T1^{otimes d} over I^3 in Q(s) (exact integer, zero residual!)
        t1_sum = zero_q
        for a in pts:
            for b in pts:
                for c in pts:
                    prod = one_q
                    for k in range(d):
                        tv = T1[a[k]][b[k]][c[k]]
                        if tv == zero_q:
                            prod = zero_q
                            break
                        prod = qs_mul(prod, tv)
                    if prod != zero_q:
                        t1_sum = qs_add(t1_sum, prod)
        assert t1_sum == (Fraction(sum_norm), z0, z0), f"{label}: {t1_sum} vs {sum_norm}"
        # Also record naive factored-symmetrized sum T^{otimes d} to document exact mismatch at d>=3
        t_sym_sum = Fraction(0)
        for a in pts:
            for b in pts:
                for c in pts:
                    pr = Fraction(1)
                    for k in range(d):
                        tv = T[a[k]][b[k]][c[k]]
                        if tv == 0:
                            pr = Fraction(0)
                            break
                        pr *= tv
                    t_sym_sum += pr
        exact_checks[label] = {
            "d": d, "M": len(pts), "N_tr": int(n_tr_norm),
            "sum_v1v2v3": int(sum_norm),
            "T1_global_residual": "0",
            "factored_Tsym_val": str(((-1) ** d) * t_sym_sum),
            "factored_Tsym_matches": (((-1) ** d) * t_sym_sum == Fraction(n_tr_norm)),
        }

    # Exact C_5 contrast: T_Gal^{(5)}(a, b) = sum_x K(u1)_{xa} K(u2)_{xb} = -J_5
    # u^2 + u - 1 = 0 => e1 = -1, e2 = -1
    t_c5 = [[Fraction(0)] * 5 for _ in range(5)]
    for a in range(5):
        for b in range(5):
            acc = Fraction(0)
            for x in range(5):
                da = min((x - a) % 5, (a - x) % 5)
                db = min((x - b) % 5, (b - x) % 5)
                if da <= 1 and db <= 1:
                    s_deg = da + db
                    if s_deg == 0:
                        acc += Fraction(1)
                    elif s_deg == 1:
                        acc += Fraction(-1, 2)  # (u1 + u2) / 2 = -1/2
                    else:
                        acc += Fraction(-1)     # u1 * u2 = -1
            t_c5[a][b] = acc
    c5_row0 = [str(x) for x in t_c5[0]]
    assert all(t_c5[a][b] == Fraction(-1) for a in range(5) for b in range(5))

    return {
        "T_Gal_val_hist": val_hist,
        "T_Gal_class_vals": {k: sorted(v) for k, v in class_vals.items()},
        "exact_N_tr_checks": exact_checks,
        "C5_T_Gal_row0": c5_row0,
        "C5_T_Gal_eq_neg_J5": True,
    }


# ---------------------------------------------------------------------------
# Thm 94-1b: Pairwise S_{01}/S_{02}/S_{03} & Exact 4-Term W_I Identity
# ---------------------------------------------------------------------------
def thm94_1b() -> dict:
    # In Q(s) / (s^3 + s^2 - 2s - 1): s_k = 2 cos(2 pi k / 7)
    z0, z1 = Fraction(0), Fraction(1)
    one: Q3 = (z1, z0, z0)
    zero: Q3 = (z0, z0, z0)
    s1: Q3 = (z0, z1, z0)
    s2: Q3 = (Fraction(-2), z0, z1)
    s3: Q3 = (z1, -z1, -z1)
    s_tbl = [ (Fraction(2), z0, z0), s1, s2, s3, s3, s2, s1 ]

    u1 = qs_mul((-z1, z0, z0), qs_inv(s3))
    u2 = qs_mul((-z1, z0, z0), qs_inv(s2))
    u3 = qs_mul((-z1, z0, z0), qs_inv(s1))

    l1 = [qs_add(one, qs_mul(u1, s_tbl[k])) for k in range(7)]
    l2 = [qs_add(one, qs_mul(u2, s_tbl[k])) for k in range(7)]
    l3 = [qs_add(one, qs_mul(u3, s_tbl[k])) for k in range(7)]

    # Verify exact DFT zeros of pairwise products
    p12 = [qs_mul(l1[k], l2[k]) for k in range(7)]
    p13 = [qs_mul(l1[k], l3[k]) for k in range(7)]
    p23 = [qs_mul(l2[k], l3[k]) for k in range(7)]
    assert p12[2] == zero and p12[3] == zero and p12[4] == zero and p12[5] == zero
    assert p13[1] == zero and p13[3] == zero and p13[4] == zero and p13[6] == zero
    assert p23[1] == zero and p23[2] == zero and p23[5] == zero and p23[6] == zero

    # Verify exact ratio (l2[3]*l3[3]) / (l2[0]*l3[0]) == u2
    ratio_p23 = qs_mul(p23[3], qs_inv(p23[0]))
    assert ratio_p23 == u2, f"p23 ratio={ratio_p23} vs u2={u2}"

    # Verify exact integer 1D distance entries of K1K2 + K1K3 + K2K3 via e2 = -1, e1 = 2
    # K(u_a) K(u_b) = I + (u_a+u_b) A + u_a u_b A^2; sum over 3 pairs = 3 I + 2 e1 A + e2 A^2
    # On C_7, A^2 = 2 I + C_2 (dist 2). So 3 I + 4 A - (2 I + C_2) = I + 4 A - C_2!
    pair_sum_dist = {0: 1, 1: 4, 2: -1, 3: 0}
    # Verify numerically against sum of real pairs
    u_r = [1.0 / (2.0 * math.cos(k * math.pi / 7.0)) for k in (1, 3, 5)]
    def k_mat(u):
        return [[(1.0 if i == j else (u if (i - j) % 7 in (1, 6) else 0.0)) for j in range(7)] for i in range(7)]
    def mm7(A, B):
        return [[sum(A[i][m] * B[m][j] for m in range(7)) for j in range(7)] for i in range(7)]
    K1, K2, K3 = k_mat(u_r[0]), k_mat(u_r[1]), k_mat(u_r[2])
    M12, M13, M23 = mm7(K1, K2), mm7(K1, K3), mm7(K2, K3)
    for dist in range(4):
        num = M12[0][dist] + M13[0][dist] + M23[0][dist]
        assert abs(num - pair_sum_dist[dist]) < 1e-12
    # Confirm -K2 K3 has distance-3 entry 0 and is PSD (all DFT values >= 0)
    assert abs(M23[0][3]) < 1e-12
    l2_f = [1.0 + 2.0 * u_r[1] * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    l3_f = [1.0 + 2.0 * u_r[2] * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    neg_p23_f = [-(l2_f[k] * l3_f[k]) for k in range(7)]
    assert all(x >= -1e-12 for x in neg_p23_f)

    # Exact 4-term integer identity for sum_x W_I(x) on I_3, I_10, I_33
    I1 = [(0,), (2,), (4,)]
    I2 = _find_i10()
    I3 = _load_seed(SEED_D3)
    lam0_f = [1.0 + 2.0 * u for u in u_r]
    w_checks = {}
    for label, pts, d in (("C7_1_I3", I1, 1), ("C7_2_I10", I2, 2), ("C7_3_I33", I3, 3)):
        arr = _apply_ku_zu(pts, d)
        N = 7 ** d
        M = len(pts)
        sum_w_exact = sum(zu_norm((v[0] - 1, v[1], v[2])) for v in arr)
        n_tr_exact = ((-1) ** d) * sum(zu_norm(v) for v in arr)
        # sum(v1*v2 + v1*v3 + v2*v3) = trace_{Q(u)/Q}(sum_x v1(x) * v2(x))? Exact in Z[u]:
        # Actually sum_{i} (v1_i v2_i + v1_i v3_i + v2_i v3_i) is the e2 coeff of (X-v1)(X-v2)(X-v3) = exact integer!
        def zu_mul(a, b):
            t = [0] * 5
            for i in range(3):
                for j in range(3):
                    t[i + j] += a[i] * b[j]
            t[2] += 5 * t[4]; t[1] += t[4]; t[0] -= 2 * t[4]
            t[2] += 2 * t[3]; t[1] += t[3]; t[0] -= t[3]
            return (t[0], t[1], t[2])
        def zu_trace(a):
            # Tr(1)=3, Tr(u)=2, Tr(u^2)=e1^2 - 2 e2 = 4 + 2 = 6
            return 3 * a[0] + 2 * a[1] + 6 * a[2]
        # Sum of pairs = sum_x (sum_pairs_of_conj) = sum_x (e1^2 - e2?) No: sum_{i<j} v_i v_j = (Tr(v)^2 - Tr(v^2)) / 2!
        sum_pairs_exact = 0
        for v in arr:
            tv = zu_trace(v)
            tv2 = zu_trace(zu_mul(v, v))
            sp = (tv * tv - tv2) // 2
            sum_pairs_exact += sp
        # sum(v1 + v2 + v3) = (lam1_0^d + lam2_0^d + lam3_0^d) * M (exact integer since trace of algebraic integer power!)
        sum_lin_exact = sum(zu_trace(v) for v in arr)
        four_term = ((-1) ** d) * n_tr_exact - sum_pairs_exact + sum_lin_exact - N
        assert four_term == sum_w_exact, f"{label}: {four_term} vs {sum_w_exact}"
        w_checks[label] = {
            "d": d, "M": M, "N_tr": int(n_tr_exact),
            "sum_pairs": int(sum_pairs_exact), "sum_lin": int(sum_lin_exact),
            "sum_W": int(sum_w_exact), "four_term_err": int(four_term - sum_w_exact),
        }

    return {
        "S01_zeros_exact": True,
        "S02_zeros_exact": True,
        "S03_zeros_exact": True,
        "neg_K2K3_PSD_and_dist3_zero": True,
        "K2K3_ratio_eq_u2_Qs": [str(x) for x in ratio_p23],
        "pair_sum_1d_dist_entries": {str(k): v for k, v in pair_sum_dist.items()},
        "lam0_u1_u2_u3": lam0_f,
        "l3_max_abs_on_S02": max(abs(1.0 + 2.0 * u_r[2] * math.cos(2.0 * math.pi * k / 7.0)) for k in (0, 2, 5)),
        "four_term_W_checks": w_checks,
    }


# ---------------------------------------------------------------------------
# Thm 94-1c: Kill Ledger & Exact C_5^6 min_dual=3 Calibration
# ---------------------------------------------------------------------------
def _jacobi_vals7(A: list[list[float]]) -> list[float]:
    M = [row[:] for row in A]
    for _ in range(80):
        mx = 0.0; p = 0; q = 1
        for i in range(7):
            for j in range(i + 1, 7):
                if abs(M[i][j]) > mx:
                    mx = abs(M[i][j]); p = i; q = j
        if mx < 1e-13:
            break
        diff = M[q][q] - M[p][p]
        th = (math.pi / 4.0) if abs(diff) < 1e-15 else 0.5 * math.atan2(2.0 * M[p][q], diff)
        c, s = math.cos(th), math.sin(th)
        app, aqq, apq = M[p][p], M[q][q], M[p][q]
        M[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        M[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        M[p][q] = M[q][p] = 0.0
        for k in range(7):
            if k != p and k != q:
                akp, akq = M[k][p], M[k][q]
                M[k][p] = M[p][k] = c * akp - s * akq
                M[k][q] = M[q][k] = s * akp + c * akq
    return [M[i][i] for i in range(7)]


def _inertia_rate(vals: list[float]) -> float:
    nz = [abs(x) for x in vals if abs(x) > 1e-11]
    best = float(len(nz))
    for it in range(1, 200):
        t = it * 0.01
        v = sum(a ** t for a in nz)
        if v < best:
            best = v
    return best


def _exact_avg_k3_per_d(pts: list[tuple[int, ...]], d: int) -> float:
    pi = math.pi
    N = 7 ** d
    a = [0j] * N
    for p in pts:
        a[sum(p[k] * (7 ** k) for k in range(d))] = 1.0 + 0j
    w = [cmath.exp(-2j * pi * k / 7.0) for k in range(7)]
    stride = 1
    for _ in range(d):
        step = stride * 7
        for base in range(0, N, step):
            for off in range(stride):
                v = [a[base + j * stride + off] for j in range(7)]
                for k in range(7):
                    a[base + k * stride + off] = sum(v[j] * w[(j * k) % 7] for j in range(7))
        stride = step
    u2 = 1.0 / (2.0 * math.cos(3.0 * pi / 7.0))
    lam2 = [1.0 + 2.0 * u2 * math.cos(2.0 * pi * k / 7.0) for k in range(7)]
    lam2[2] = lam2[5] = 0.0
    neg = 0.0; wk3 = 0.0
    for idx in range(1, N):
        t = idx; k3 = 0; l2 = 1.0
        for _ in range(d):
            dig = t % 7; t //= 7
            if dig in (3, 4): k3 += 1
            l2 *= lam2[dig]
        if l2 < 0.0:
            c = (-l2) * (a[idx].real ** 2 + a[idx].imag ** 2)
            neg += c
            wk3 += c * k3
    # For tensor power I^{\otimes m}, neg_u2 mass concentrates at k3 / d = asymptotic mean!
    # Wait: compute EXACT I_3^{\otimes 1} ratio and I_10 ratio (note on product powers pos_u2 also flips signs!).
    return (wk3 / neg) / d


def thm94_1c() -> dict:
    pi = math.pi
    u1 = 1.0 / (2.0 * math.cos(pi / 7.0))
    u2 = 1.0 / (2.0 * math.cos(3.0 * pi / 7.0))
    lam1 = [1.0 + 2.0 * u1 * math.cos(2.0 * pi * k / 7.0) for k in range(7)]
    lam2 = [1.0 + 2.0 * u2 * math.cos(2.0 * pi * k / 7.0) for k in range(7)]

    # Non-circulant Hermitian inertia (40 random starts, deterministic seed)
    rng = random.Random(123)
    best_r = 10.0
    for _ in range(40):
        ww = [rng.uniform(-1.5, 1.5) for _ in range(7)]
        def ev(wvec):
            A = [[0.0] * 7 for _ in range(7)]
            for i in range(7):
                A[i][i] = 1.0
                A[i][(i + 1) % 7] = wvec[i]
                A[(i + 1) % 7][i] = wvec[i]
            return _inertia_rate(_jacobi_vals7(A))
        cur = ev(ww)
        st = 0.3
        for _ in range(80):
            imp = False
            for k in range(7):
                for sg in (-1.0, 1.0):
                    w2 = ww[:]
                    w2[k] += sg * st
                    r2 = ev(w2)
                    if r2 < cur - 1e-9:
                        ww, cur, imp = w2, r2, True
            if not imp:
                st *= 0.5
                if st < 1e-4:
                    break
        if cur < best_r:
            best_r = cur

    # Exact matching K_2^3 + K_1 inertia rate (diag 1, off-diag 1 on 3 disjoint edges -> eigs [0,0,0,1,2,2,2])
    matching_rate = _inertia_rate([0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0])
    assert abs(matching_rate - 4.0) < 1e-12

    # Tensor power I_3^2 and I_3^3 avg k_3 / d
    I1 = [(0,), (2,), (4,)]
    I3_2 = [a + b for a in I1 for b in I1]
    I3_3 = [a + b for a in I3_2 for b in I1]
    I2 = _find_i10()
    I2_2 = [a + b for a in I2 for b in I2]
    ak3_prod = {
        "I3_pow1": _exact_avg_k3_per_d(I1, 1),
        "I3_pow2": _exact_avg_k3_per_d(I3_2, 2),
        "I3_pow3": _exact_avg_k3_per_d(I3_3, 3),
        "I10_pow1": _exact_avg_k3_per_d(I2, 1),
        "I10_pow2": _exact_avg_k3_per_d(I2_2, 2),
    }

    # Exact C_5^6 min_dual=3 calibration
    M3 = [[2, 3, 0], [0, 2, 4], [3, 2, 3]]
    pts6 = []
    for x in itertools.product(range(5), repeat=3):
        y = tuple((M3[r][0] * x[0] + M3[r][1] * x[1] + M3[r][2] * x[2]) % 5 for r in range(3))
        pts6.append(x + y)
    N6 = 5 ** 6
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u2_5 = (-math.sqrt(5.0) - 1.0) / 2.0

    def sweep_c5_6(u):
        cur = [0.0] * N6
        for p in pts6:
            cur[sum(p[k] * (5 ** k) for k in range(6))] = 1.0
        stride = 1
        for _ in range(6):
            step = stride * 5
            nxt = [0.0] * N6
            for base in range(0, N6, step):
                for off in range(stride):
                    for j in range(5):
                        nxt[base + j * stride + off] = cur[base + j * stride + off] + u * (
                            cur[base + ((j - 1) % 5) * stride + off] + cur[base + ((j + 1) % 5) * stride + off]
                        )
            cur = nxt
            stride = step
        return cur

    v1_6 = sweep_c5_6(u1_5)
    v2_6 = sweep_c5_6(u2_5)
    v1_6_err = max(abs(x - 1.0) for x in v1_6)
    v2_6_err = max(abs(x - 1.0) for x in v2_6)
    assert v1_6_err < 1e-11 and v2_6_err < 1e-11

    # Linear code properties of C_5^6: |I-I|=|I+I|=125, E(I)=125^3, 0 chiral bispectrum!
    diff_set = {tuple((a[k] - b[k]) % 5 for k in range(6)) for a in pts6 for b in pts6}
    sum_set = {tuple((a[k] + b[k]) % 5 for k in range(6)) for a in pts6 for b in pts6}
    # Since pts6 is an additive subgroup of Z_5^6, -pts6 == pts6 => c3(-d1,-d2) == c3(d1,d2) identically!
    pt_set = set(pts6)
    inv_sym = all(tuple((-p[k]) % 5 for k in range(6)) in pt_set for p in pts6)
    assert inv_sym and len(diff_set) == 125 and len(sum_set) == 125

    # Exact S_2col fraction on C_5^6 via dual subspace (since F_I(xi) = 125 on dual, 0 elsewhere!)
    dual_nz = []
    for y in itertools.product(range(5), repeat=3):
        if y == (0, 0, 0):
            continue
        x = tuple((-(M3[0][c] * y[0] + M3[1][c] * y[1] + M3[2][c] * y[2])) % 5 for c in range(3))
        dual_nz.append(x + y)
    s2col_ok = sum(1 for xi in dual_nz if any(v in (1, 4) for v in xi) and any(v in (2, 3) for v in xi))
    assert s2col_ok == len(dual_nz) == 124

    return {
        "mode_ratios": {
            "lam2_0_over_lam1_0": lam2[0] / lam1[0],
            "lam2_1_over_lam1_2": lam2[1] / lam1[2],
            "abs_lam2_3_over_lam1_1": abs(lam2[3]) / lam1[1],
        },
        "non_circulant_inertia_C7_best": best_r,
        "matching_K2x3_K1_inertia_rate": matching_rate,
        "tensor_power_avg_k3_per_d": ak3_prod,
        "C5_6_calibration": {
            "M": 125, "max_v1_err": v1_6_err, "max_v2_err": v2_6_err,
            "dual_nz_in_S2col": s2col_ok, "dual_nz_total": len(dual_nz),
            "E_additive_exact": 125 ** 3, "abs_diff_set": len(diff_set),
            "abs_sum_set": len(sum_set), "inversion_symmetric": inv_sym,
            "bispectrum_imag_frac": 0.0,
        },
    }


def main() -> None:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    r1a = thm94_1a()
    r1b = thm94_1b()
    r1c = thm94_1c()
    out = {
        "ast": ast_info,
        "elapsed_s": round(time.time() - t0, 4),
        "thm94_1a_exact_cubic_galois_3tensor": r1a,
        "thm94_1b_s0123_pairwise_and_norm_sum_identity": r1b,
        "thm94_1c_analytical_kill_ledger_and_c5_6_check": r1c,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"m94a DONE in {out['elapsed_s']:.3f}s | AST={ast_info['nodes']} nodes / {ast_info['violations']} viol")
    print(f"  1a: T_Gal hist={r1a['T_Gal_val_hist']} | N_tr={ {k: v['N_tr'] for k, v in r1a['exact_N_tr_checks'].items()} } | C5 T_Gal=-J5")
    print(f"  1b: S01/S02/S03 exact, -K2K3 PSD & d3=0, ratio==u2 | sum_W={ {k: v['sum_W'] for k, v in r1b['four_term_W_checks'].items()} }")
    print(f"  1c: non-circ inert_c7={r1c['non_circulant_inertia_C7_best']:.4f} | tensor avg_k3/d={ {k: round(v, 4) for k, v in r1c['tensor_power_avg_k3_per_d'].items()} } | C5^6 v1,v2 err={r1c['C5_6_calibration']['max_v1_err']:.1e},{r1c['C5_6_calibration']['max_v2_err']:.1e}")


if __name__ == "__main__":
    main()
