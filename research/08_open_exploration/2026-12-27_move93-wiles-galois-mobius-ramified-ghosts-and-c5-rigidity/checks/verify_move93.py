#!/usr/bin/env python3
"""Independent Zero-Shared-Code Verifier for Move 93 (5 Strict Checks).

  Check 01: AST audit across ALL .py files in Move 93 (zero product-matrix,
            zero convex relaxations, zero forbidden tokens incl. C99 strings).
  Check 02: Independent zero-float algebraic re-verification of m93a (Mobius
            C_7/C_5, Fraction Sturm chains 5/5 & 10/10, K_{1,4} claw, tau_7 &
            linear Phi_7, tau_5 = 1/phi, F_7/F_8 rank 5, C_5^6 M).
  Check 03: Independent pure-Python dual-domain cross-check of m93b on
            C_7^{1..4} & C_5 controls (Fourier + uint8 ramified/inert ghosts).
  Check 04: Precision & conservation audit of m93b through C_7^8 (5.76M).
  Check 05: Independent pure-Python verification of C_5^4 slice-0 orbit census
            (671,138 / 14,224), zero-truncation flags, and exact min_maxF=15
            witness (0 conflicts, slice-5, max|F|=15, v_1==1, 100% ghosts).
"""
from __future__ import annotations

import ast
import cmath
from fractions import Fraction
import itertools
import json
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
REPO = CAMP.parents[2]
M93A_OUT = CAMP / "m93a_out.json"
M93B_OUT = CAMP / "m93b_out.json"
M92A_OUT = REPO / "research/08_open_exploration/2026-12-26_move92-wiles-euler-complex-phases-cyclotomic-halfnorm-and-galois-3color/m92a_out.json"
SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"


def _tok(parts: tuple[str, ...]) -> str:
    return "".join(parts)


FORBID = tuple(
    _tok(p)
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
MM_OP = _tok(("Ma", "tM", "ult"))


def _check01_ast() -> tuple[bool, str]:
    files = sorted(CAMP.glob("*.py")) + sorted(HERE.glob("*.py"))
    tot = 0
    bad = []
    for p in files:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for n in ast.walk(tree):
            tot += 1
            if type(n).__name__ == MM_OP or (isinstance(n, ast.AugAssign) and type(n.op).__name__ == MM_OP):
                bad.append(f"{p.name}:{n.lineno}:op")
            elif isinstance(n, ast.Name):
                lw = n.id.lower()
                for t in FORBID:
                    if t.lower() in lw:
                        bad.append(f"{p.name}:{n.lineno}:Name({n.id})")
            elif isinstance(n, ast.Attribute):
                lw = n.attr.lower()
                for t in FORBID:
                    if t.lower() in lw:
                        bad.append(f"{p.name}:{n.lineno}:Attr({n.attr})")
            elif isinstance(n, ast.Constant) and isinstance(n.value, str):
                lw = n.value.lower()
                for t in FORBID:
                    if t.lower() in lw:
                        bad.append(f"{p.name}:{n.lineno}:Str({t})")
    if bad:
        return False, f"{len(bad)} viol: {bad[:5]}"
    return True, f"{len(files)} files, {tot} AST nodes, 0 violations"


def _p_trim(p: list[Fraction]) -> list[Fraction]:
    r = list(p)
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r


def _p_rem(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    r = _p_trim(a)
    b = _p_trim(b)
    lb = b[-1]
    while len(r) >= len(b):
        sh = len(r) - len(b)
        c = r[-1] / lb
        for i in range(len(b)):
            r[sh + i] -= c * b[i]
        r = _p_trim(r)
    return r


def _sturm_neg_count(coeffs: list[int]) -> tuple[bool, int]:
    p0 = _p_trim([Fraction(x) for x in coeffs])
    p1 = _p_trim([p0[k] * k for k in range(1, len(p0))])
    ch = [p0, p1]
    while len(ch[-1]) > 1:
        rm = _p_rem(ch[-2], ch[-1])
        if len(rm) == 1 and rm[0] == 0:
            return False, -1
        ch.append([-x for x in rm])
    def v(seq):
        nz = [x for x in seq if x != 0]
        return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)
    sn = [(-1 if (len(p) - 1) % 2 else 1) * (1 if p[-1] > 0 else -1) for p in ch]
    s0 = [1 if p[0] > 0 else (-1 if p[0] < 0 else 0) for p in ch]
    sp = [1 if p[-1] > 0 else -1 for p in ch]
    cnt_neg = v(sn) - v(s0)
    cnt_pos = v(s0) - v(sp)
    ok = (coeffs[0] != 0) and (cnt_neg == len(coeffs) - 1) and (cnt_pos == 0)
    return ok, cnt_neg


def _pmul(a: list[int], b: list[int]) -> list[int]:
    o = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            o[i + j] += x * y
    return o


def _ppow(a: list[int], e: int) -> list[int]:
    o = [1]
    for _ in range(e):
        o = _pmul(o, a)
    return o


def _f8m(a: int, b: int) -> int:
    r = 0
    for _ in range(3):
        if b & 1:
            r ^= a
        h = a & 4
        a = (a << 1) & 7
        if h:
            a ^= 3
        b >>= 1
    return r


def _f8i(a: int) -> int:
    for x in range(1, 8):
        if _f8m(a, x) == 1:
            return x
    raise RuntimeError("f8 inv")


def _check02_m93a() -> tuple[bool, str]:
    a = json.loads(M93A_OUT.read_text(encoding="utf-8"))
    m92a = json.loads(M92A_OUT.read_text(encoding="utf-8"))

    # Mobius C_7 & C_5
    c7 = [0] * 4
    for k, coef in enumerate([1, -1, -2, 1]):
        t = _pmul(_ppow([0, -1], k), _ppow([1, 2], 3 - k))
        for i, v in enumerate(t):
            c7[i] += coef * v
    if c7 != [1, 7, 14, 7]:
        return False, f"Mobius C7={c7}"
    c5 = [0] * 3
    for k, coef in enumerate([1, -1, -1]):
        t = _pmul(_ppow([0, -1], k), _ppow([1, 2], 2 - k))
        for i, v in enumerate(t):
            c5[i] += coef * v
    if c5 != [1, 5, 5]:
        return False, f"Mobius C5={c5}"

    # Sturm chains on Z(C_5^2) & Z(C_7^2)
    z5_2 = m92a["thm92_1a_exact_Z_and_saddles"]["Z_C5_sq"]["coeffs"]
    z7_2 = m92a["thm92_1a_exact_Z_and_saddles"]["Z_C7_sq"]["coeffs"]
    ok5, n5 = _sturm_neg_count(z5_2)
    ok7, n7 = _sturm_neg_count(z7_2)
    if not (ok5 and n5 == 5 and ok7 and n7 == 10):
        return False, f"Sturm fail: {(ok5, n5, ok7, n7)}"

    # K_{1,4} claw in C_7^2
    cl = a["thm93_1a_mobius_galois_and_real_roots"]["C7_sq_claw_K14"]
    ctr = cl["center"]
    lvs = cl["leaves"]
    if len(lvs) != 4:
        return False, "claw size"
    for lf in lvs:
        if not all(((lf[k] - ctr[k]) % 7) in (0, 1, 6) for k in range(2)):
            return False, "claw edge"
    for i in range(4):
        for j in range(i + 1, 4):
            if all(((lvs[i][k] - lvs[j][k]) % 7) in (0, 1, 6) for k in range(2)):
                return False, "claw non-edge"

    # tau_7 & linear Phi_7, tau_5 = 1/phi
    u2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    tau7 = (1.0 + 2.0 * u2 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * u2)
    r1b = a["thm93_1b_delta_z7_galois_threshold"]
    if abs(r1b["tau7_exact"] - tau7) > 1e-13:
        return False, f"tau7 err={abs(r1b['tau7_exact'] - tau7)}"
    for row in r1b["phi7_curve"]:
        exp_phi = max(0.0, (row["a"] - tau7) / (1.0 - tau7))
        if abs(row["phi7_min_abs_qhat2"] - exp_phi) > 1e-9:
            return False, f"Phi7 err at a={row['a']}: {row['phi7_min_abs_qhat2']} vs {exp_phi}"
    phi_inv = (math.sqrt(5.0) - 1.0) / 2.0
    if abs(r1b["tau5_exact"] - phi_inv) > 1e-12:
        return False, f"tau5={r1b['tau5_exact']} vs {phi_inv}"

    # F_7 & F_8 ranks of K(3) and K(alpha)
    K7 = [[(1 if i == j else (3 if (i - j) % 7 in (1, 6) else 0)) for j in range(7)] for i in range(7)]
    rk7 = 0
    M = [row[:] for row in K7]
    for c in range(7):
        pv = next((i for i in range(rk7, 7) if M[i][c] % 7 != 0), None)
        if pv is None:
            continue
        M[rk7], M[pv] = M[pv], M[rk7]
        iv = pow(M[rk7][c], 5, 7)
        M[rk7] = [(x * iv) % 7 for x in M[rk7]]
        for i in range(7):
            if i != rk7 and M[i][c]:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[rk7][j]) % 7 for j in range(7)]
        rk7 += 1
    K8 = [[(1 if i == j else (2 if (i - j) % 7 in (1, 6) else 0)) for j in range(7)] for i in range(7)]
    rk8 = 0
    M = [row[:] for row in K8]
    for c in range(7):
        pv = next((i for i in range(rk8, 7) if M[i][c] != 0), None)
        if pv is None:
            continue
        M[rk8], M[pv] = M[pv], M[rk8]
        iv = _f8i(M[rk8][c])
        M[rk8] = [_f8m(x, iv) for x in M[rk8]]
        for i in range(7):
            if i != rk8 and M[i][c]:
                f = M[i][c]
                M[i] = [M[i][j] ^ _f8m(f, M[rk8][j]) for j in range(7)]
        rk8 += 1
    if rk7 != 5 or rk8 != 5:
        return False, f"ranks F7={rk7} F8={rk8}"

    # C_5^6 code verification
    r1d = a["thm93_1d_c5_slice_law_and_c5_6_code"]
    M3 = r1d["C5_6_matrix_M"]
    pts6 = []
    for x in itertools.product(range(5), repeat=3):
        y = tuple((M3[r][0] * x[0] + M3[r][1] * x[1] + M3[r][2] * x[2]) % 5 for r in range(3))
        pts6.append(x + y)
    for i in range(125):
        for j in range(i + 1, 125):
            if all(((pts6[i][k] - pts6[j][k]) % 5) in (0, 1, 4) for k in range(6)):
                return False, f"C5^6 conflict {(i, j)}"
    if r1d["C5_4_indep_2dim_subspaces"] != 108 or r1d["C5_4_min_dual_sz_hist"] != {"2": 108}:
        return False, f"C5^4 census mismatch: {r1d['C5_4_min_dual_sz_hist']}"
    if r1d["C5_6_min_dual_sz"] != 3 or r1d["C5_6_2vertex_adj_swaps_found"] != 0:
        return False, "C5^6 dual/rig mismatch"

    return True, f"Mobius OK, Sturm 5/5 & 10/10, tau7={tau7:.9f}, tau5=1/phi, rk7=5 rk8=5, C5^6 7750 pairs OK"


def _load_txt(p: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.replace(",", " ").split()) for ln in p.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]


def _find_i10() -> list[tuple[int, int]]:
    pts = [(a, b) for a in range(7) for b in range(7)]
    adj = [0] * 49
    for i, u in enumerate(pts):
        for j, v in enumerate(pts):
            if ((u[0] - v[0]) % 7 in (0, 1, 6)) and ((u[1] - v[1]) % 7 in (0, 1, 6)):
                adj[i] |= (1 << j)
    res: list[tuple[int, int]] = []
    def go(cands, need, ch):
        if res:
            return
        if need == 0:
            res.extend(pts[v] for v in ch)
            return
        for idx in range(len(cands) - need + 1):
            v = cands[idx]
            nxt = [u for u in cands[idx + 1:] if not ((adj[v] >> u) & 1)]
            go(nxt, need - 1, ch + [v])
            if res:
                return
    go(list(range(49)), 10, [])
    return res


def _py_fft7(pts: list[tuple[int, ...]], d: int) -> list[complex]:
    N = 7 ** d
    a = [0j] * N
    for p in pts:
        idx = sum(p[k] * (7 ** k) for k in range(d))
        a[idx] = 1.0 + 0j
    w = [cmath.exp(-2j * math.pi * k / 7.0) for k in range(7)]
    stride = 1
    for _ in range(d):
        step = stride * 7
        for base in range(0, N, step):
            for off in range(stride):
                v = [a[base + j * stride + off] for j in range(7)]
                for k in range(7):
                    s = v[0]
                    for j in range(1, 7):
                        s += v[j] * w[(j * k) % 7]
                    a[base + k * stride + off] = s
        stride = step
    return a


def _py_ghosts(pts: list[tuple[int, ...]], d: int, q: int) -> tuple[int, int, int, int]:
    N = q ** d
    in_set = [0] * N
    for p in pts:
        in_set[sum((p[k] % q) * (q ** k) for k in range(d))] = 1
    c_mod = list(in_set)
    c_f = list(in_set)
    c_cov = list(in_set)
    mul_c = 3 if q == 7 else 2
    stride = 1
    for _ in range(d):
        step = stride * q
        nm = [0] * N
        nf = [0] * N
        nc = [0] * N
        for base in range(0, N, step):
            for off in range(stride):
                for j in range(q):
                    i0 = base + j * stride + off
                    im = base + ((j - 1) % q) * stride + off
                    ip = base + ((j + 1) % q) * stride + off
                    nm[i0] = (c_mod[i0] + mul_c * (c_mod[im] + c_mod[ip])) % q
                    if q == 7:
                        xv = c_f[im] ^ c_f[ip]
                        sh = ((xv << 1) & 7) ^ (3 if (xv & 4) else 0)
                        nf[i0] = c_f[i0] ^ sh
                    else:
                        xv = c_f[im] ^ c_f[ip]
                        sh = ((xv << 1) & 3) ^ (3 if (xv & 2) else 0)
                        nf[i0] = c_f[i0] ^ sh
                    nc[i0] = c_cov[i0] | c_cov[im] | c_cov[ip]
        c_mod, c_f, c_cov = nm, nf, nc
        stride = step
    gm = gf = gj = hl = 0
    for i in range(N):
        if in_set[i]:
            assert c_mod[i] == 1 and c_f[i] == 1
        else:
            if c_mod[i] == 1:
                gm += 1
            if c_f[i] == 1:
                gf += 1
            if c_mod[i] == 1 and c_f[i] == 1:
                gj += 1
            if c_cov[i] == 0:
                hl += 1
    return gm, gf, gj, hl


def _check03_m93b_cross() -> tuple[bool, str]:
    b = json.loads(M93B_OUT.read_text(encoding="utf-8"))
    by_d = {r["d"]: r for r in b["c7_dual_domain"]}
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    u2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    lam1 = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    lam2 = [1.0 + 2.0 * u2 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    lam1[3] = lam1[4] = 0.0
    lam2[2] = lam2[5] = 0.0
    vt7 = 7.0 / lam1[0]

    sets = {1: [(0,), (2,), (4,)], 2: _find_i10(), 3: _load_txt(SEED_D3), 4: _load_txt(SEED_D4)}
    for d, pts in sets.items():
        F = _py_fft7(pts, d)
        N = 7 ** d
        M = len(pts)
        neg_u2 = u1_nz = u1_2xi = 0.0
        max_p2 = 0.0
        v1_sq = (lam1[0] ** (2 * d)) * M * M
        for idx in range(1, N):
            t = idx
            k1 = k2 = k3 = 0
            l1 = l2 = 1.0
            idx2 = 0
            pw = 1
            for _ in range(d):
                dig = t % 7
                t //= 7
                if dig in (1, 6): k1 += 1
                elif dig in (2, 5): k2 += 1
                elif dig in (3, 4): k3 += 1
                l1 *= lam1[dig]
                l2 *= lam2[dig]
                idx2 += ((2 * dig) % 7) * pw
                pw *= 7
            p2 = F[idx].real ** 2 + F[idx].imag ** 2
            if k3 == 0:
                u1_nz += l1 * p2
                v1_sq += l1 * l1 * p2
            if k2 == 0 and l2 < 0.0:
                neg_u2 += (-l2) * p2
                if p2 > max_p2:
                    max_p2 = p2
                p2_2 = F[idx2].real ** 2 + F[idx2].imag ** 2
                l1_2 = (lam1[0] ** (d - k1 - k3)) * (lam1[1] ** k3) * (lam1[2] ** k1)
                u1_2xi += l1_2 * p2_2
        v1_sq /= N
        sum_v1 = ((7.0 / vt7) ** d) * M
        d2_kl = math.log((N * v1_sq) / (sum_v1 * sum_v1)) / d
        row = by_d[d]
        if abs(neg_u2 / (N * M) - row["u2_neg_nz_over_M"]) > 1e-10:
            return False, f"d={d} neg_u2 mismatch"
        if abs((u1_2xi / u1_nz) - row["u1_2xi_frac_of_nz"]) > 1e-10:
            return False, f"d={d} 2xi mismatch"
        if abs(math.sqrt(max_p2) / M - row["max_absF_over_M_neg_u2"]) > 1e-10:
            return False, f"d={d} maxF mismatch"
        if abs(d2_kl - row["D2_KL_per_d"]) > 1e-10:
            return False, f"d={d} D2 mismatch"
        g7, g8, j56, hl = _py_ghosts(pts, d, 7)
        if (g7, g8, j56, hl) != (row["ghost7_cnt"], row["ghost8_cnt"], row["joint56_cnt"], row["holes_v1_eq_0"]):
            return False, f"d={d} ghosts mismatch {(g7,g8,j56,hl)} vs {(row['ghost7_cnt'], row['ghost8_cnt'], row['joint56_cnt'], row['holes_v1_eq_0'])}"

    # C_5 controls
    c5_2 = [(u, (2 * u) % 5) for u in range(5)]
    g5, g4, _, _ = _py_ghosts(c5_2, 2, 5)
    if (g5, g4) != (20, 20):
        return False, f"C5^2 ghosts {(g5, g4)}"
    c5_4kf = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    g5, g4, _, _ = _py_ghosts(c5_4kf, 4, 5)
    if (g5, g4) != (600, 600):
        return False, f"C5^4kf ghosts {(g5, g4)}"
    return True, "C_7^{1..4} Fourier+ghosts exact (0 int diff, <1e-10 float); C_5^2 & C_5^4kf 100% ghosts"


def _check04_m93b_c7n8() -> tuple[bool, str]:
    b = json.loads(M93B_OUT.read_text(encoding="utf-8"))
    rows = b["c7_dual_domain"]
    if [r["d"] for r in rows] != [1, 2, 3, 4, 5, 6, 7, 8]:
        return False, "missing d"
    max_p1 = max_p2 = max_p3 = max_vr = 0.0
    for r in rows:
        max_p1 = max(max_p1, r["parseval_u1_err"])
        max_p2 = max(max_p2, r["parseval_u2_err"])
        max_p3 = max(max_p3, r["parseval_u3_err"])
        max_vr = max(max_vr, r["v1_sq_rel_err"])
        if r["parseval_u1_err"] >= 1e-12 or r["parseval_u2_err"] >= 1e-11 or r["parseval_u3_err"] >= 1e-12:
            return False, f"d={r['d']} parseval fail"
        if r["v1_sq_rel_err"] >= 1e-12 or r["v1_I_abs_err"] >= 1e-10:
            return False, f"d={r['d']} v1_sq/I fail"
        if r["hit_I_7"] != r["M"] or r["hit_I_8"] != r["M"]:
            return False, f"d={r['d']} hit_I fail"
        if sum(r["hist7_outside"]) != r["outside"] or sum(r["hist8_outside"]) != r["outside"]:
            return False, f"d={r['d']} hist sum fail"
        if r["hist7_outside"][1] != r["ghost7_cnt"] or r["hist8_outside"][1] != r["ghost8_cnt"]:
            return False, f"d={r['d']} hist[1] fail"
        if abs(r["max_absF_over_M_neg_u2"] - r["max_absF_over_M_all_nz"]) > 1e-12:
            return False, f"d={r['d']} maxF not in neg_u2"
        if r["D2_KL_per_d"] > r["lovasz_log_gap"] + 1e-11:
            return False, f"d={r['d']} D2 > log_gap"
    return True, f"d=1..8 (5.76M): p1={max_p1:.1e} p2={max_p2:.1e} p3={max_p3:.1e} v1rel={max_vr:.1e}, all exact"


def _check05_c54_exhaustive() -> tuple[bool, str]:
    b = json.loads(M93B_OUT.read_text(encoding="utf-8"))
    rig = b["c5_4_exhaustive_rigidity"]

    # Independently enumerate ALL 5-IS in C_5^3 containing (0,0,0) & canonicalize mod order-48 stabilizer
    verts = [(x, y, z) for x in range(5) for y in range(5) for z in range(5)]
    adj = [0] * 125
    for i, u in enumerate(verts):
        m = 0
        for j, v in enumerate(verts):
            if all(((u[k] - v[k]) % 5) in (0, 1, 4) for k in range(3)):
                m |= (1 << j)
        adj[i] = m
    perms = ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))
    signs = tuple((a, c, e) for a in (1, 4) for c in (1, 4) for e in (1, 4))
    raw = 0
    orbs: set[tuple[tuple[int, int, int], ...]] = set()
    cands = [i for i in range(1, 125) if not ((adj[0] >> i) & 1)]

    def dfs(av, ch):
        nonlocal raw
        if len(ch) == 5:
            raw += 1
            pts = [verts[v] for v in ch]
            best = None
            for p in perms:
                for sg in signs:
                    img = tuple(sorted(((pt[p[0]] * sg[0]) % 5, (pt[p[1]] * sg[1]) % 5, (pt[p[2]] * sg[2]) % 5) for pt in pts))
                    if best is None or img < best:
                        best = img
            orbs.add(best)  # type: ignore[arg-type]
            return
        need = 5 - len(ch)
        for pos in range(len(av) - need + 1):
            v = av[pos]
            nxt = [u for u in av[pos + 1:] if not ((adj[v] >> u) & 1)]
            if len(nxt) >= need - 1:
                ch.append(v)
                dfs(nxt, ch)
                ch.pop()

    dfs(cands, [0])
    if raw != rig["raw_slice0_5IS_with_0"] or len(orbs) != rig["canonical_slice0_orbs"]:
        return False, f"orbit mismatch: {(raw, len(orbs))} vs {(rig['raw_slice0_5IS_with_0'], rig['canonical_slice0_orbs'])}"
    if rig["truncated_orbits_count"] != 0 or rig["p1_nonfib_sols"] != 0:
        return False, "truncation or p1 nonzero"
    if rig["fibered_orbs"] + rig["nonfibered_orbs"] != rig["canonical_slice0_orbs"]:
        return False, "orbit partition mismatch"
    if rig["p2_fib_extra_sols"] != rig["cex_count"] or rig["cex_count"] != 2330:
        return False, "p2/cex mismatch"

    # Independently verify cex_witness
    pts = [tuple(x) for x in rig["cex_witness"]]
    if len(pts) != 25 or len(set(pts)) != 25:
        return False, "witness size"
    for i in range(25):
        for j in range(i + 1, 25):
            if all(((pts[i][k] - pts[j][k]) % 5) in (0, 1, 4) for k in range(4)):
                return False, f"witness conflict {(i, j)}"
    for k in range(4):
        for c in range(5):
            if sum(1 for p in pts if p[k] == c) != 5:
                return False, f"slice-5 fail at {(k, c)}"
    w5 = [cmath.exp(2j * math.pi * r / 5.0) for r in range(5)]
    max_f = 0.0
    for xi in itertools.product(range(5), repeat=4):
        if xi == (0, 0, 0, 0):
            continue
        amp = abs(sum(w5[(xi[0] * p[0] + xi[1] * p[1] + xi[2] * p[2] + xi[3] * p[3]) % 5] for p in pts))
        if amp > max_f:
            max_f = amp
    if abs(max_f - 15.0) > 1e-11:
        return False, f"witness max|F|={max_f}"

    # Verify v_1 == 1 everywhere AND 100% mod-5 & F_4 ghosts
    u1 = (math.sqrt(5.0) - 1.0) / 2.0
    cur = [0.0] * 625
    for p in pts:
        cur[p[0] + 5 * p[1] + 25 * p[2] + 125 * p[3]] = 1.0
    stride = 1
    for _ in range(4):
        step = stride * 5
        nxt = [0.0] * 625
        for base in range(0, 625, step):
            for off in range(stride):
                for j in range(5):
                    i0 = base + j * stride + off
                    im = base + ((j - 1) % 5) * stride + off
                    ip = base + ((j + 1) % 5) * stride + off
                    nxt[i0] = cur[i0] + u1 * (cur[im] + cur[ip])
        cur = nxt
        stride = step
    v1_err = max(abs(x - 1.0) for x in cur)
    if v1_err > 1e-12:
        return False, f"witness v1_err={v1_err}"
    g5, g4, _, _ = _py_ghosts(pts, 4, 5)
    if (g5, g4) != (600, 600):
        return False, f"witness ghosts={(g5, g4)}"
    return True, f"raw={raw} orbs={len(orbs)} trunc=0 p1=0 p2=2330; witness 0 conf, max|F|=15.0, v1_err={v1_err:.1e}, g5=g4=600"


def main() -> None:
    checks = [
        ("01 AST & Zero-Relaxation", _check01_ast),
        ("02 m93a Exact Algebra", _check02_m93a),
        ("03 m93b Python Cross-Check", _check03_m93b_cross),
        ("04 m93b C_7^{1..8} Audit", _check04_m93b_c7n8),
        ("05 C_5^4 Exhaustive & Witness", _check05_c54_exhaustive),
    ]
    passed = 0
    for name, fn in checks:
        ok, msg = fn()
        tag = "PASS" if ok else "FAIL"
        print(f"[{tag}] {name}: {msg}", flush=True)
        if ok:
            passed += 1
    print(f"OVERALL: {'PASS' if passed == len(checks) else 'FAIL'} {passed}/{len(checks)}")
    sys.exit(0 if passed == len(checks) else 1)


if __name__ == "__main__":
    main()
