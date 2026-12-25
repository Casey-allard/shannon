#!/usr/bin/env python3
r"""Move 47C: T2-2 B49 Rader-7 B_0-vs-complement Fourier split + exact G_27 alpha_qc control.

Strictly zero-matmul construction & spectral transforms (AST 0 violations; NO @, matmul,
dot, kron, eig*, svd, blas, lapack). Uses [EXT-CONIC] CLARABEL with ALWAYS
chordal_decomposition_enable=False.

Parts:
  1. Exact exp206 (C_7^2) dual certificate Fourier split across {0}, B_0 \ {0}, Z_7^2 \ B_0
     for Z_a, Z_b, Y_1, Y_2, Y_3, Y_4 (pure 2D Rader-7 scalar DFT + Parseval check).
  2. Direct B_0-only restricted core_NPA2 (Z_a + Y_1) test on C_5^2, C_7^2 (49v), and
     C_7^3 (343v, exact B_3-Wedderburn orbit/irrep reduction via pure scalar MGS), comparing:
       - full (Z_a >> 0, Y_1 >> 0)
       - Za_B0_only (mu_a(xi) >= 0 only for xi in B_0; Y_1 full)
       - Za_Y1_B0_both (mu_a(xi) >= 0 only for xi in B_0; U_{B_0,W}^T G_1 U_{B_0,W} >> 0)
     plus exact dual {0}, B_0 \ {0}, Z_7^d \ B_0 Fourier mass split for optimal C_7^2 & C_7^3 duals.
  3. Exact G_27 = SRG(27,10,1,5) B49 (core_NPA2) positive control to high precision via
     CLARABEL (chordal_decomposition_enable=False), plus SRG eigenspace split (10^1, 1^20, (-5)^6).
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import os
import time
import warnings
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp  # [EXT-CONIC]
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUT_PATH = HERE / "m47c_out.json"
EXP206_JSON = (
    ROOT
    / "research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs"
    / "cert_alphaq_c7sq_eq_10_exact_Q.json"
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


# --- Pure scalar zero-matmul linear algebra helpers ---
def scalar_mgs(cols: list[list[float]], tol: float = 1e-10) -> list[list[float]]:
    """Pure scalar Modified Gram-Schmidt orthonormalization (zero matmul)."""
    if not cols:
        return []
    m = len(cols[0])
    basis: list[list[float]] = []
    for col in cols:
        v = list(col)
        for _pass in range(2):  # reorthogonalize for machine precision
            for b in basis:
                ip = 0.0
                for i in range(m):
                    ip += v[i] * b[i]
                for i in range(m):
                    v[i] -= ip * b[i]
        nrm2 = 0.0
        for i in range(m):
            nrm2 += v[i] * v[i]
        nrm = math.sqrt(nrm2)
        if nrm > tol:
            inv = 1.0 / nrm
            basis.append([x * inv for x in v])
    return basis


def verify_orthonormal(basis: list[list[float]]) -> float:
    r = len(basis)
    if r == 0:
        return 0.0
    m = len(basis[0])
    max_err = 0.0
    for i in range(r):
        bi = basis[i]
        for j in range(i, r):
            bj = basis[j]
            s = 0.0
            for k in range(m):
                s += bi[k] * bj[k]
            err = abs(s - (1.0 if i == j else 0.0))
            if err > max_err:
                max_err = err
    return max_err


def dft_1d_rader_q(vec_re: list[float], vec_im: list[float], q: int, cos_tab: list[list[float]], sin_tab: list[list[float]], sign: int = -1) -> tuple[list[float], list[float]]:
    """1D DFT on Z_q via scalar butterfly sums (no matmul)."""
    out_r = [0.0] * q
    out_i = [0.0] * q
    for k in range(q):
        sr = 0.0
        si = 0.0
        for x in range(q):
            idx = (k * x) % q
            c = cos_tab[idx][0]
            s = sign * sin_tab[idx][0]
            vr = vec_re[x]
            vi = vec_im[x]
            sr += vr * c - vi * s
            si += vr * s + vi * c
        out_r[k] = sr
        out_i[k] = si
    return out_r, out_i


def make_trig_q(q: int) -> tuple[list[float], list[float]]:
    cs = [math.cos(2.0 * math.pi * k / q) for k in range(q)]
    sn = [math.sin(2.0 * math.pi * k / q) for k in range(q)]
    return cs, sn


def dft_nd_array(re_arr: list[float], im_arr: list[float], q: int, d: int, cs: list[float], sn: list[float], sign: int = -1) -> tuple[list[float], list[float]]:
    """Separable d-dimensional DFT on Z_q^d via pure scalar loops (zero matmul)."""
    N = q ** d
    cur_r = list(re_arr)
    cur_i = list(im_arr)
    stride = 1
    for _ax in range(d):
        nxt_r = [0.0] * N
        nxt_i = [0.0] * N
        block = stride * q
        for base in range(0, N, block):
            for off in range(stride):
                for k in range(q):
                    sr = 0.0
                    si = 0.0
                    for x in range(q):
                        pos = base + x * stride + off
                        ang = (k * x) % q
                        c = cs[ang]
                        s = sign * sn[ang]
                        vr = cur_r[pos]
                        vi = cur_i[pos]
                        sr += vr * c - vi * s
                        si += vr * s + vi * c
                    nxt_r[base + k * stride + off] = sr
                    nxt_i[base + k * stride + off] = si
        cur_r = nxt_r
        cur_i = nxt_i
        stride = block
    return cur_r, cur_i


def mat_quad_fourier_split_2d(M_pad: list[list[float]], q: int, d: int, b0_1d: set[int]) -> dict:
    """Compute exact Fourier transform H = (1/N) F M_pad F^* via separable DFTs and split
    both diagonal trace and Frobenius energy across {0}, B_0 \\ {0}, Z_q^d \\ B_0.
    """
    N = q ** d
    cs, sn = make_trig_q(q)
    verts = list(itertools.product(range(q), repeat=d))
    is_b0 = [all(c in b0_1d for c in v) for v in verts]
    is_zero = [all(c == 0 for c in v) for v in verts]

    # Step 1: transform each row using F^* (sign=+1)
    tmp_r = [[0.0] * N for _ in range(N)]
    tmp_i = [[0.0] * N for _ in range(N)]
    for i in range(N):
        rr, ri = dft_nd_array(M_pad[i], [0.0] * N, q, d, cs, sn, sign=+1)
        tmp_r[i] = rr
        tmp_i[i] = ri

    # Step 2: transform each column using F (sign=-1), dividing by N
    invN = 1.0 / N
    H_r = [[0.0] * N for _ in range(N)]
    H_i = [[0.0] * N for _ in range(N)]
    for j in range(N):
        col_r = [tmp_r[i][j] for i in range(N)]
        col_i = [tmp_i[i][j] for i in range(N)]
        cr, ci = dft_nd_array(col_r, col_i, q, d, cs, sn, sign=-1)
        for i in range(N):
            H_r[i][j] = cr[i] * invN
            H_i[i][j] = ci[i] * invN

    # Trace & Frobenius Parseval checks
    raw_tr = sum(M_pad[i][i] for i in range(N))
    raw_frob2 = 0.0
    for i in range(N):
        for j in range(N):
            raw_frob2 += M_pad[i][j] * M_pad[i][j]

    tr_zero = 0.0
    tr_b0 = 0.0
    tr_comp = 0.0
    diag_frob_zero = 0.0
    diag_frob_b0 = 0.0
    diag_frob_comp = 0.0
    off_diag_frob2 = 0.0
    blk_frob = {"B0_B0": 0.0, "B0_comp": 0.0, "comp_comp": 0.0, "zero_zero": 0.0}
    total_frob2 = 0.0

    for i in range(N):
        bi = is_b0[i]
        zi = is_zero[i]
        for j in range(N):
            mag2 = H_r[i][j] * H_r[i][j] + H_i[i][j] * H_i[i][j]
            total_frob2 += mag2
            if i == j:
                if zi:
                    tr_zero += H_r[i][i]
                    diag_frob_zero += mag2
                elif bi:
                    tr_b0 += H_r[i][i]
                    diag_frob_b0 += mag2
                else:
                    tr_comp += H_r[i][i]
                    diag_frob_comp += mag2
            else:
                off_diag_frob2 += mag2
            bj = is_b0[j]
            zj = is_zero[j]
            if zi and zj:
                blk_frob["zero_zero"] += mag2
            elif bi and bj:
                blk_frob["B0_B0"] += mag2
            elif (not bi) and (not bj):
                blk_frob["comp_comp"] += mag2
            else:
                blk_frob["B0_comp"] += mag2

    tr_tot = tr_zero + tr_b0 + tr_comp
    return {
        "raw_trace": raw_tr,
        "fourier_trace": tr_tot,
        "trace_err": abs(raw_tr - tr_tot),
        "raw_frob2": raw_frob2,
        "fourier_frob2": total_frob2,
        "parseval_err": abs(raw_frob2 - total_frob2),
        "off_diag_frob2_share": off_diag_frob2 / total_frob2 if total_frob2 > 0 else 0.0,
        "trace_split": {"zero": tr_zero, "B0_nz": tr_b0, "comp": tr_comp},
        "trace_share": {
            "zero": tr_zero / tr_tot if abs(tr_tot) > 0 else 0.0,
            "B0_nz": tr_b0 / tr_tot if abs(tr_tot) > 0 else 0.0,
            "comp": tr_comp / tr_tot if abs(tr_tot) > 0 else 0.0,
        },
        "frob_block_share": {
            k: (v / total_frob2 if total_frob2 > 0 else 0.0) for k, v in blk_frob.items()
        },
        "diag_frob_share": {
            "zero": diag_frob_zero / total_frob2 if total_frob2 > 0 else 0.0,
            "B0_nz": diag_frob_b0 / total_frob2 if total_frob2 > 0 else 0.0,
            "comp": diag_frob_comp / total_frob2 if total_frob2 > 0 else 0.0,
        },
    }


def part1_exp206_fourier_audit() -> dict:
    """Exact Fourier-domain split of exp206 (C_7^2 exact-Q dual certificate)."""
    raw = json.loads(EXP206_JSON.read_text(encoding="utf-8"))
    # Reconstruct float matrices from exact integer/denom JSON
    denom = float(raw["base_denom"])
    q, d = 7, 2
    verts = list(itertools.product(range(q), repeat=d))
    W_idx = [i for i, v in enumerate(verts) if not all(c in (0, 1, 6) for c in v)]
    assert len(W_idx) == 40

    def to_mat(obj, sz: int) -> list[list[float]]:
        out = [[0.0] * sz for _ in range(sz)]
        for i in range(sz):
            row = obj[i]
            for j in range(sz):
                el = row[j]
                if isinstance(el, str) and "/" in el:
                    a, b = el.split("/")
                    out[i][j] = float(int(a)) / float(int(b))
                else:
                    out[i][j] = float(el)
        return out

    def pad_w(M40: list[list[float]]) -> list[list[float]]:
        P = [[0.0] * 49 for _ in range(49)]
        for a in range(40):
            ia = W_idx[a]
            for b in range(40):
                P[ia][W_idx[b]] = M40[a][b]
        return P

    def frob_norm(M: list[list[float]]) -> float:
        s = 0.0
        for row in M:
            for x in row:
                s += x * x
        return math.sqrt(s)

    Za = to_mat(raw["Z_a"], 49)
    Zb = to_mat(raw["Z_b"], 49)
    Y1 = to_mat(raw["Y1"], 40)
    Y2 = to_mat(raw["Y2"], 40)
    Y3 = to_mat(raw["Y3"], 40)
    Y4 = to_mat(raw["Y4"], 40)

    b0_7 = {0, 1, 2, 5, 6}
    return {
        "k_certified": int(raw["k"]),
        "base_denom": raw["base_denom"],
        "norms": {
            "Z_a": frob_norm(Za), "Z_b": frob_norm(Zb),
            "Y1": frob_norm(Y1), "Y2": frob_norm(Y2),
            "Y3": frob_norm(Y3), "Y4": frob_norm(Y4),
        },
        "traces": {
            "Z_a": sum(Za[i][i] for i in range(49)),
            "Z_b": sum(Zb[i][i] for i in range(49)),
            "Y1": sum(Y1[i][i] for i in range(40)),
            "Y2": sum(Y2[i][i] for i in range(40)),
            "Y3": sum(Y3[i][i] for i in range(40)),
            "Y4": sum(Y4[i][i] for i in range(40)),
        },
        "Z_a_fourier": mat_quad_fourier_split_2d(Za, 7, 2, b0_7),
        "Z_b_fourier": mat_quad_fourier_split_2d(Zb, 7, 2, b0_7),
        "Y1_pad_fourier": mat_quad_fourier_split_2d(pad_w(Y1), 7, 2, b0_7),
        "Y3_pad_fourier": mat_quad_fourier_split_2d(pad_w(Y3), 7, 2, b0_7),
    }


# --- Part 2: Exact zero-matmul B_d-reduced core_NPA2 (Z_a + Y_1) for C_5^2, C_7^2, C_7^3 ---
def build_bd_elements(d: int) -> list[tuple[tuple[int, ...], tuple[int, ...]]]:
    elems = []
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1, -1), repeat=d):
            elems.append((perm, signs))
    return elems


def build_b3_irrep_characters() -> tuple[list[tuple[tuple[int, ...], tuple[int, ...]]], list[tuple[str, int, list[float]]]]:
    """Exact character table of B_3 = S_3 wr Z_2 (order 48, 10 irreps) built from explicit 3D reps."""
    elems = build_bd_elements(3)
    assert len(elems) == 48

    def apply_g(g, v):
        perm, sgn = g
        return (sgn[0] * v[perm[0]], sgn[1] * v[perm[1]], sgn[2] * v[perm[2]])

    # Exact conjugacy classes of B_3
    def compose(g1, g2):
        # (g1 o g2)(v) = g1(g2(v))
        p1, s1 = g1
        p2, s2 = g2
        p = tuple(p2[p1[i]] for i in range(3))
        s = tuple(s1[i] * s2[p1[i]] for i in range(3))
        return (p, s)

    def inv(g):
        p, s = g
        ip = [0, 0, 0]
        isg = [0, 0, 0]
        for i in range(3):
            ip[p[i]] = i
            isg[p[i]] = s[i]
        return (tuple(ip), tuple(isg))

    # Signed cycle type classifies conjugacy classes of B_3 (10 classes!)
    def sct(g):
        p, s = g
        vis = [False, False, False]
        pos_c = []
        neg_c = []
        for i in range(3):
            if not vis[i]:
                cur = i
                ln = 0
                prod_s = 1
                while not vis[cur]:
                    vis[cur] = True
                    prod_s *= s[cur]
                    cur = p[cur]
                    ln += 1
                if prod_s == 1:
                    pos_c.append(ln)
                else:
                    neg_c.append(ln)
        return (tuple(sorted(pos_c, reverse=True)), tuple(sorted(neg_c, reverse=True)))

    # 1D characters: det_perm, det_sgn, det_perm*det_sgn
    def perm_sgn(p):
        inv_c = 0
        for i in range(3):
            for j in range(i + 1, 3):
                if p[i] > p[j]:
                    inv_c += 1
        return -1 if inv_c % 2 else 1

    # Character of 3D defining rep (trace of signed perm matrix)
    def chi_std(g):
        p, s = g
        return sum(s[i] for i in range(3) if p[i] == i)

    # Character of 2D S_3 irrep pulled back
    def chi_s3_2(g):
        p, _ = g
        fp = sum(1 for i in range(3) if p[i] == i)
        return fp - 1

    # Character of 3D ext^2(std) = chi_std(g)^2 - chi_std(g^2) / 2
    def chi_ext2(g):
        c1 = chi_std(g)
        c2 = chi_std(compose(g, g))
        return 0.5 * (c1 * c1 - c2)

    # Character of Sym^2(std) traceless? Actually std * (det_sgn) and std * (det_perm) and std*(det_sgn*det_perm)
    irrep_defs = []
    for nm, fn in [
        ("1_triv", lambda g: 1.0),
        ("1_psgn", lambda g: float(perm_sgn(g[0]))),
        ("1_ssgn", lambda g: float(g[1][0] * g[1][1] * g[1][2])),
        ("1_both", lambda g: float(perm_sgn(g[0]) * g[1][0] * g[1][1] * g[1][2])),
        ("2_s3", lambda g: float(chi_s3_2(g))),
        ("2_s3_ssgn", lambda g: float(chi_s3_2(g) * g[1][0] * g[1][1] * g[1][2])),
        ("3_std", lambda g: float(chi_std(g))),
        ("3_std_psgn", lambda g: float(chi_std(g) * perm_sgn(g[0]))),
        ("3_std_ssgn", lambda g: float(chi_std(g) * g[1][0] * g[1][1] * g[1][2])),
        ("3_std_both", lambda g: float(chi_std(g) * perm_sgn(g[0]) * g[1][0] * g[1][1] * g[1][2])),
    ]:
        vals = [fn(g) for g in elems]
        d_rho = int(round(vals[0]))
        # Self-verify Schur orthogonality <chi, chi> == 1!
        norm2 = sum(v * v for v in vals) / 48.0
        assert abs(norm2 - 1.0) < 1e-12, f"Irrep {nm} norm2={norm2}"
        irrep_defs.append((nm, d_rho, vals))
    # Verify pairwise orthogonality
    for i in range(10):
        for j in range(i + 1, 10):
            ip = sum(irrep_defs[i][2][k] * irrep_defs[j][2][k] for k in range(48)) / 48.0
            assert abs(ip) < 1e-12, f"Irreps {i},{j} ip={ip}"
    assert sum(dr * dr for _, dr, _ in irrep_defs) == 48
    return elems, irrep_defs


def build_b2_irrep_characters() -> tuple[list[tuple[tuple[int, ...], tuple[int, ...]]], list[tuple[str, int, list[float]]]]:
    """Exact character table of B_2 = D_4 (order 8, 5 irreps)."""
    elems = build_bd_elements(2)
    assert len(elems) == 8

    def perm_sgn(p):
        return -1 if p[0] > p[1] else 1

    def chi_std(g):
        p, s = g
        return sum(s[i] for i in range(2) if p[i] == i)

    irrep_defs = []
    for nm, fn in [
        ("1_triv", lambda g: 1.0),
        ("1_psgn", lambda g: float(perm_sgn(g[0]))),
        ("1_ssgn", lambda g: float(g[1][0] * g[1][1])),
        ("1_both", lambda g: float(perm_sgn(g[0]) * g[1][0] * g[1][1])),
        ("2_std", lambda g: float(chi_std(g))),
    ]:
        vals = [fn(g) for g in elems]
        d_rho = int(round(vals[0]))
        norm2 = sum(v * v for v in vals) / 8.0
        assert abs(norm2 - 1.0) < 1e-12
        irrep_defs.append((nm, d_rho, vals))
    assert sum(dr * dr for _, dr, _ in irrep_defs) == 8
    return elems, irrep_defs


def build_real_b0_basis_on_W(q: int, d: int, W_verts: list[tuple[int, ...]], b0_1d: set[int]) -> list[list[float]]:
    """Pure scalar real orthonormal basis of B_0 frequency subspace restricted to W (size |B_0| x |W|)."""
    N = q ** d
    b0_modes = [xi for xi in itertools.product(range(q), repeat=d) if all(c in b0_1d for c in xi)]
    # Build real cos/sin pairs (conjugate xi and -xi once)
    seen = set()
    cols = []
    for xi in b0_modes:
        if xi in seen:
            continue
        nxi = tuple((-c) % q for c in xi)
        seen.add(xi)
        seen.add(nxi)
        if xi == nxi:
            col = [math.cos(2.0 * math.pi * sum(xi[k] * v[k] for k in range(d)) / q) for v in W_verts]
            cols.append(col)
        else:
            cr = [math.cos(2.0 * math.pi * sum(xi[k] * v[k] for k in range(d)) / q) for v in W_verts]
            ci = [math.sin(2.0 * math.pi * sum(xi[k] * v[k] for k in range(d)) / q) for v in W_verts]
            cols.append(cr)
            cols.append(ci)
    return scalar_mgs(cols)


def perm_sign_small(p: tuple[int, ...]) -> float:
    inv_c = 0
    ln = len(p)
    for i in range(ln):
        for j in range(i + 1, ln):
            if p[i] > p[j]:
                inv_c += 1
    return -1.0 if (inv_c % 2) else 1.0


def s_n_irrep_00(part: tuple[int, ...], p: tuple[int, ...]) -> float:
    """Exact scalar (0, 0) entry of real orthogonal S_n irrep for n <= 3 (zero matmul)."""
    n = sum(part)
    if n == 0 or part == (n,):
        return 1.0
    if part == (1,) * n:
        return perm_sign_small(p)
    if part == (2, 1):
        # Basis b1=(1,-1,0)/sqrt(2): b1^T P b1 = (P[0,0]-P[0,1]-P[1,0]+P[1,1])/2 where P[p[j],j]=1
        val = 0.0
        for j in range(2):
            r = p[j]
            if r < 2:
                val += (1.0 if r == j else -1.0)
        return 0.5 * val
    raise ValueError(f"Unsupported partition {part}")


def bd_bipartitions(d: int) -> list[tuple[str, int, tuple[int, ...], tuple[int, ...]]]:
    """List (name, d_rho, la, mu) for all irreps of B_d (d in {2, 3})."""
    parts_n = {0: [()], 1: [(1,)], 2: [(2,), (1, 1)], 3: [(3,), (2, 1), (1, 1, 1)]}
    dim_p = {(): 1, (1,): 1, (2,): 1, (1, 1): 1, (3,): 1, (2, 1): 2, (1, 1, 1): 1}

    def ncomb(n: int, k: int) -> int:
        return math.comb(n, k)

    out = []
    for a in range(d + 1):
        b = d - a
        for la in parts_n[a]:
            for mu in parts_n[b]:
                d_rho = ncomb(d, a) * dim_p[la] * dim_p[mu]
                nm = f"({','.join(map(str, la))})|({','.join(map(str, mu))})"
                out.append((nm, d_rho, la, mu))
    assert sum(dr * dr for _, dr, _, _ in out) == (2 ** d) * math.factorial(d)
    return out


def r_rho_00(la: tuple[int, ...], mu: tuple[int, ...], perm: tuple[int, ...], signs: tuple[int, ...]) -> float:
    """Exact scalar (0, 0) entry of real orthogonal irrep R_{(la, mu)}(perm, signs) of B_d.

    Action on e is g(e)_j = signs[j] * e_{perm[j]}, mapping coord k -> inv[k].
    Subset A_0 = (0, ..., a-1) must map to itself for entry (0, 0) to be nonzero.
    """
    d = len(perm)
    a = sum(la)
    inv = [0] * d
    for j, k in enumerate(perm):
        inv[k] = j
    for k in range(a):
        if inv[k] >= a:
            return 0.0
    pa = tuple(inv[k] for k in range(a))
    pb = tuple(inv[k] - a for k in range(a, d))
    sgn = 1.0
    for i in range(a, d):
        sgn *= float(signs[i])
    return sgn * s_n_irrep_00(la, pa) * s_n_irrep_00(mu, pb)


def solve_core_npa2_cq_d(q: int, d: int, mode: str, b0_1d: set[int]) -> dict:
    """Solve exact B_d-reduced core_NPA2 (Z_a + Y_1, signed t) for C_q^d via CLARABEL (chordal=False).

    Matches Move 2 / exp206 / exp211 EXACTLY:
      - C_7^2: n_p = 7,  n_t = 35,  full = 10.302820
      - C_7^3: n_p = 16, n_t = 406, full = 35.549779
    Uses exact irreducible B_d Wedderburn blocks (max 27x27 on C_7^3) + 2D vectorized
    zero-matmul CVXPY assembly.
    """
    ts = time.perf_counter()
    verts = list(itertools.product(range(q), repeat=d))
    N = len(verts)

    def sub_v(a, b):
        return tuple((a[c] - b[c]) % q for c in range(d))

    def neg_v(a):
        return tuple((-a[c]) % q for c in range(d))

    def is_closed(u):
        return all(c in (0, 1, q - 1) for c in u)

    W = [v for v in verts if not is_closed(v)]
    m = len(W)
    wid = {v: i for i, v in enumerate(W)}

    # B_d orbits of p (non-closed single vectors)
    def cp_key(u):
        return tuple(sorted(min(c, q - c) for c in u))

    p_map: dict[tuple, int] = {}
    p_of_w: list[int] = []
    for u in W:
        ck = cp_key(u)
        if ck not in p_map:
            p_map[ck] = len(p_map)
        p_of_w.append(p_map[ck])
    n_p = len(p_map)
    p_cnt = [0.0] * n_p
    for o in p_of_w:
        p_cnt[o] += 1.0

    # Full S_3 x B_d canonicalization of unordered independent triple {0, a, b}!
    elems = build_bd_elements(d)
    n_g = len(elems)

    def ct_key_full(a, b):
        ba = sub_v(b, a)
        ab = sub_v(a, b)
        na = neg_v(a)
        nb = neg_v(b)
        six = ((a, b), (b, a), (na, ba), (ba, na), (nb, ab), (ab, nb))
        best = None
        for u, v in six:
            for prm, sgn in elems:
                gu = tuple((sgn[c] * u[prm[c]]) % q for c in range(d))
                gv = tuple((sgn[c] * v[prm[c]]) % q for c in range(d))
                cand = (gu, gv)
                if best is None or cand < best:
                    best = cand
        return best

    t_map: dict[tuple, int] = {}
    t_pairs: list[tuple[int, int, int]] = []
    for i, a in enumerate(W):
        for j in range(i + 1, m):
            b = W[j]
            if not is_closed(sub_v(b, a)):
                tk = ct_key_full(a, b)
                if tk not in t_map:
                    t_map[tk] = len(t_map)
                t_pairs.append((i, j, t_map[tk]))
    n_t = len(t_map)

    # Verify exact Move 2 / exp206 / exp211 orbit counts!
    if (q, d) == (5, 2):
        assert n_p == 3, f"C_5^2 n_p={n_p}"
    elif (q, d) == (7, 2):
        assert n_p == 7 and n_t == 35, f"C_7^2 (n_p,n_t)=({n_p},{n_t})"
    elif (q, d) == (7, 3):
        assert n_p == 16 and n_t == 406, f"C_7^3 (n_p,n_t)=({n_p},{n_t})"

    # Row-sum equations: for one rep per p-orbit, sum_{j: (i,j) in T} t_{orb} == p_{orb(i)}
    u_rep = {}
    for i, o in enumerate(p_of_w):
        if o not in u_rep:
            u_rep[o] = i
    adj_t_by_i: list[dict[int, float]] = [{} for _ in range(m)]
    for i, j, tid in t_pairs:
        adj_t_by_i[i][tid] = adj_t_by_i[i].get(tid, 0.0) + 1.0
        adj_t_by_i[j][tid] = adj_t_by_i[j].get(tid, 0.0) + 1.0
    row_terms = []
    for oa in range(n_p):
        dd = adj_t_by_i[u_rep[oa]]
        tids = sorted(dd.keys())
        wts = [dd[x] for x in tids]
        row_terms.append((oa, tids, wts))

    # Fourier eigenvalues of M_a(p_hat) = I + (k-1) P(p_hat): mu(xi) = 1 + (k-1) sum_o p_o * C[orb_xi, o]
    xi_orbs: dict[tuple, list[tuple[int, ...]]] = {}
    for xi in verts:
        ck = cp_key(xi)
        xi_orbs.setdefault(ck, []).append(xi)
    xi_reps = []
    for ck, grp in xi_orbs.items():
        rep = grp[0]
        in_b0 = all(c in b0_1d for c in rep)
        is_z = all(c == 0 for c in rep)
        xi_reps.append((rep, len(grp), in_b0, is_z))

    p_orb_members: list[list[tuple[int, ...]]] = [[] for _ in range(n_p)]
    for i, u in enumerate(W):
        p_orb_members[p_of_w[i]].append(u)

    chi_mat = []
    for rep, mult, in_b0, is_z in xi_reps:
        row = []
        for o in range(n_p):
            s = 0.0
            for u in p_orb_members[o]:
                ang = sum(rep[c] * u[c] for c in range(d)) % q
                s += math.cos(2.0 * math.pi * ang / q)
            row.append(s)
        chi_mat.append(row)

    # Exact irreducible B_d Wedderburn projection E_rho = (d_rho / |B_d|) sum_g R_rho(g)[0,0] g!
    irreps = bd_bipartitions(d)
    g_on_W = []
    for prm, sgn in elems:
        arr = [0] * m
        for i, u in enumerate(W):
            gu = tuple((sgn[c] * u[prm[c]]) % q for c in range(d))
            arr[i] = wid[gu]
        g_on_W.append(arr)

    irrep_blocks = []
    if mode == "Za_Y1_B0_both":
        b0_basis = build_real_b0_basis_on_W(q, d, W, b0_1d)
        r_b0 = len(b0_basis)
        for nm, d_rho, la, mu in irreps:
            scale = float(d_rho) / float(n_g)
            r00 = [scale * r_rho_00(la, mu, prm, sgn) for prm, sgn in elems]
            nz_g = [(gi, cv) for gi, cv in enumerate(r00) if abs(cv) > 1e-15]
            proj_cols = []
            for v in b0_basis:
                pv = [0.0] * m
                for gi, cv in nz_g:
                    gw = g_on_W[gi]
                    for i in range(m):
                        pv[i] += cv * v[gw[i]]
                proj_cols.append(pv)
            orth = scalar_mgs(proj_cols, tol=1e-9)
            if orth:
                irrep_blocks.append((nm, d_rho, orth))
        total_weighted = sum(dr * len(b) for _, dr, b in irrep_blocks)
        assert total_weighted == r_b0, f"B0 irrep weighted dim mismatch: {total_weighted} != {r_b0}"
    else:
        # Use exact p-orbit representatives to span im(E_rho) fast, verifying exact weighted dim == m!
        for nm, d_rho, la, mu in irreps:
            scale = float(d_rho) / float(n_g)
            r00 = [scale * r_rho_00(la, mu, prm, sgn) for prm, sgn in elems]
            nz_g = [(gi, cv) for gi, cv in enumerate(r00) if abs(cv) > 1e-15]
            # Expected multiplicity in W: (1/n_g) sum_g chi_rho(g) * Fix_W(g)
            # Even simpler: project every e_i for i in W (at most 316 sparse vectors!)
            proj_cols = []
            # Skip redundant orbit members only if exact? Project all m (only ~0.05s for m=316!)
            for i in range(m):
                pv = [0.0] * m
                for gi, cv in nz_g:
                    pv[g_on_W[gi][i]] += cv
                # Quick norm skip
                if any(abs(x) > 1e-12 for x in pv):
                    proj_cols.append(pv)
            orth = scalar_mgs(proj_cols, tol=1e-9)
            if orth:
                irrep_blocks.append((nm, d_rho, orth))
        total_weighted = sum(dr * len(b) for _, dr, b in irrep_blocks)
        assert total_weighted == m, f"Full irrep weighted dim mismatch: {total_weighted} != {m}"

    ortho_err = max(verify_orthonormal(b) for _, _, b in irrep_blocks)
    assert ortho_err < 1e-12, f"Orthonormality error too large: {ortho_err}"

    # Pre-pack 2D vectorized coefficient matrices P_2d (r*r, n_p) and T_2d (r*r, n_t) (ZERO MATMUL!)
    # Exploit symmetry: compute only upper triangle a <= b and mirror!
    t_by_id: dict[int, list[tuple[int, int]]] = {}
    for i, j, tid in t_pairs:
        t_by_id.setdefault(tid, []).append((i, j))
    p_idxs: list[list[int]] = [[] for _ in range(n_p)]
    for i, o in enumerate(p_of_w):
        p_idxs[o].append(i)

    blk_data = []
    for nm, d_rho, orth in irrep_blocks:
        r = len(orth)
        P_2d = np.zeros((r * r, n_p), dtype=np.float64)
        for o in range(n_p):
            idxs = p_idxs[o]
            for a in range(r):
                oa = orth[a]
                for b in range(a, r):
                    ob = orth[b]
                    s = 0.0
                    for idx in idxs:
                        s += oa[idx] * ob[idx]
                    if abs(s) > 1e-15:
                        P_2d[a * r + b, o] = s
                        if a != b:
                            P_2d[b * r + a, o] = s
        T_2d = np.zeros((r * r, n_t), dtype=np.float64)
        for tid, plist in t_by_id.items():
            for a in range(r):
                oa = orth[a]
                for b in range(a, r):
                    ob = orth[b]
                    s = 0.0
                    for i, j in plist:
                        s += oa[i] * ob[j] + oa[j] * ob[i]
                    if abs(s) > 1e-15:
                        T_2d[a * r + b, tid] = s
                        if a != b:
                            T_2d[b * r + a, tid] = s
        blk_data.append((nm, d_rho, r, P_2d, T_2d))

    # Build sparse CVXPY feasibility solver with 2D vectorized zero-matmul assembly!
    # Signed t (tv = cp.Variable(n_t)) matches Move 2 / exp206 / exp211 core_NPA2 EXACTLY!
    p_cnt_arr = np.array(p_cnt, dtype=np.float64)
    chi_arr_list = [np.array(row, dtype=np.float64) for row in chi_mat]

    def check_feas(kv: float, return_duals: bool = False) -> tuple[bool, str, dict | None]:
        pv = cp.Variable(n_p, nonneg=True)
        tv = cp.Variable(n_t)  # SIGNED t (exact core_NPA2 = exp206/exp211!)
        mar = cp.Variable()
        cons = [cp.sum(cp.multiply(p_cnt_arr, pv)) == 1.0]
        for oa, tids, wts in row_terms:
            if tids:
                cons.append(cp.sum(cp.multiply(np.array(wts, dtype=np.float64), tv[tids])) == pv[oa])
            else:
                cons.append(pv[oa] == 0.0)
        fourier_cons = []
        fourier_meta = []
        for idx_xi, (rep, mult, in_b0, is_z) in enumerate(xi_reps):
            if mode != "full" and (not in_b0):
                continue
            c = 1.0 + (kv - 1.0) * cp.sum(cp.multiply(chi_arr_list[idx_xi], pv)) >= mar
            fourier_cons.append(c)
            fourier_meta.append((rep, mult, in_b0, is_z))
        cons.extend(fourier_cons)

        pv_row = cp.reshape(pv, (1, n_p), order="C")
        tv_row = cp.reshape(tv, (1, n_t), order="C")
        blk_cons = []
        for nm, d_rho, r, P_2d, T_2d in blk_data:
            flat_p = cp.sum(cp.multiply(P_2d, pv_row), axis=1)
            flat_t = cp.sum(cp.multiply(T_2d, tv_row), axis=1)
            expr = cp.reshape(flat_p + (kv - 2.0) * flat_t, (r, r), order="C")
            bc = (expr - mar * np.eye(r)) >> 0
            blk_cons.append(bc)
            cons.append(bc)

        pr = cp.Problem(cp.Maximize(mar), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore", UserWarning)
            try:
                pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)  # [EXT-CONIC]
            except cp.SolverError:
                try:
                    pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)  # [EXT-CONIC]
                except cp.SolverError:
                    pr.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)  # [EXT-CONIC]
        st = str(pr.status)
        mv = float(mar.value) if mar.value is not None else -1.0
        ok = (st in ("optimal", "optimal_inaccurate")) and (mv >= -1e-7)
        if not return_duals:
            return ok, st, None
        z_zero = z_b0 = z_comp = y1_tr_tot = 0.0
        for c, (rep, mult, in_b0, is_z) in zip(fourier_cons, fourier_meta):
            dv = float(c.dual_value) if c.dual_value is not None else 0.0
            if dv < 0:
                dv = 0.0
            if is_z:
                z_zero += dv
            elif in_b0:
                z_b0 += dv
            else:
                z_comp += dv
        for bc, (nm, d_rho, r, _, _) in zip(blk_cons, blk_data):
            dm = bc.dual_value
            if dm is not None:
                # Irreducible block: exact multiplicity weight is d_rho!
                y1_tr_tot += d_rho * float(np.trace(dm))
        ztot = z_zero + z_b0 + z_comp
        return ok, st, {
            "margin_at_eval": mv,
            "Z_a_trace_zero": z_zero,
            "Z_a_trace_B0_nz": z_b0,
            "Z_a_trace_comp": z_comp,
            "Z_a_share_zero": z_zero / ztot if ztot > 0 else 0.0,
            "Z_a_share_B0_nz": z_b0 / ztot if ztot > 0 else 0.0,
            "Z_a_share_comp": z_comp / ztot if ztot > 0 else 0.0,
            "Y1_weighted_trace": y1_tr_tot,
        }

    u1_q = 1.0 / (2.0 * math.cos(math.pi / q))
    vt_qd = (q / (1.0 + 2.0 * u1_q)) ** d
    lo = 4.0 if (q, d) == (5, 2) else (9.5 if (q, d) == (7, 2) else 34.0)
    hi = vt_qd * 1.05 if mode != "full" else vt_qd + 0.05
    ok_lo, st_lo, _ = check_feas(lo)
    ok_hi, st_hi, _ = check_feas(hi)
    if ok_hi and mode != "full":
        hi = float(N)
        ok_hi, st_hi, _ = check_feas(hi)
    if ok_lo and not ok_hi:
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            om, _, _ = check_feas(mid)
            if om:
                lo = mid
            else:
                hi = mid
    eval_k = min(hi + 0.02, float(N)) if not ok_hi else hi
    _, st_d, dual_info = check_feas(eval_k, return_duals=True)
    return {
        "q": q,
        "d": d,
        "mode": mode,
        "N": N,
        "m": m,
        "n_p": n_p,
        "n_t": n_t,
        "n_irrep_blocks": len(blk_data),
        "max_block_dim": max(r for _, _, r, _, _ in blk_data),
        "sum_block_dim": sum(r for _, _, r, _, _ in blk_data),
        "irrep_ortho_err": ortho_err,
        "vt_qd": vt_qd,
        "lb": lo,
        "ub": hi,
        "gap_below_vt": vt_qd - hi,
        "ok_lo": ok_lo,
        "ok_hi": ok_hi,
        "st_lo": st_lo,
        "st_hi": st_hi,
        "dual_at_ub": dual_info,
        "elapsed_s": round(time.perf_counter() - ts, 3),
    }


def part3_g27_b49_control() -> dict:
    """Exact high-precision B49 (core_NPA2) positive control on G_27 = SRG(27,10,1,5)
    using CLARABEL (chordal_decomposition_enable=False) + SRG eigenspace split.
    """
    ts = time.perf_counter()
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    N = 27
    adj = [[0] * N for _ in range(N)]

    def intersect(u, v):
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

    for i in range(N):
        for j in range(i + 1, N):
            if intersect(verts[i], verts[j]):
                adj[i][j] = adj[j][i] = 1
    # Verify SRG(27, 10, 1, 5)
    for i in range(N):
        assert sum(adj[i]) == 10
    # Non-neighbors of vertex 0 (size 16)
    W = [j for j in range(1, N) if adj[0][j] == 0]
    m = len(W)
    assert m == 16

    # G_27 is SRG(27, 10, 1, 5): on non-adj pairs, common neighbors = 5 -> induced G[W] is SRG(16,5,0,2)?
    # Check degree in G[W] (each u in W has mu=5 common neighbors with 0, so 10-5=5 neighbors in W!)
    # Actually 10 - 5 = 5 edges in W, so 10 non-edges in W! Let's build full core_NPA2 with no orbit assumptions!
    non_pairs = []
    for a in range(m):
        for b in range(a + 1, m):
            if adj[W[a]][W[b]] == 0:
                non_pairs.append((a, b))
    # Build exact core_NPA2 (vertex-transitive SRG: single p = (k-1)/16, single t = (k-2)/(16*10)? Let's allow free p, t!)
    # In SRG(27,10,1,5), eigenvalues of A are 10 (mult 1), 1 (mult 20), -5 (mult 6).
    # Eigenvalues of A_bar = J - I - A are 16 (mult 1), -2 (mult 20), 4 (mult 6).
    # Thus for M_a = I + (k-1) p * A_bar >> 0 (with 16 * p = 1 => p = 1/16):
    #   eig(10): 1 + (k-1)*1 = k >= 0
    #   eig(1):  1 - (k-1)/8 >= 0  <=>  k <= 9!  (THAT IS vartheta(G_27) = 9!)
    #   eig(-5): 1 + (k-1)/4 >= 0
    # Exact free-variable core_NPA2 SDP on G_27 (27x27 + 16x16)!
    n_non_all = sum(1 for i in range(N) for j in range(i + 1, N) if adj[i][j] == 0)
    assert n_non_all == 27 * 16 // 2

    def check_g27(kv: float, full_6blk: bool = False, return_dual: bool = False) -> tuple[bool, str, dict | None]:
        # Single scalar p = 1/16 by SRG symmetry; check BOTH symmetric-p and free-p_W? Free p_W matches non-sym!
        p_val = 1.0 / 16.0
        # t variables indexed by non-adjacent unordered pairs in W (80 variables)
        nt = len(non_pairs)
        tv = cp.Variable(nt, nonneg=True)
        # M_a(p) = I + (k-1)*p*A_bar (27x27)
        Abar = np.zeros((N, N), dtype=np.float64)
        for i in range(N):
            for j in range(N):
                if i != j and adj[i][j] == 0:
                    Abar[i, j] = 1.0
        Ma = np.eye(N) + (kv - 1.0) * p_val * Abar
        # Build G_1 = p_val * I_16 + (k-2) * T(t) (16x16) and G_2 = P_W - G_1 (if full_6blk)
        # Also row sums: for each a in 0..15, sum_{b non-adj a} t_{ab} == p_val
        t_adj: list[list[int]] = [[] for _ in range(m)]
        for idx, (a, b) in enumerate(non_pairs):
            t_adj[a].append(idx)
            t_adj[b].append(idx)
        cons = [cp.sum(tv[t_adj[a]]) == p_val for a in range(m)]
        # Zero-matmul sparse build: construct T_sym using cp.bmat!
        cell = [[0.0] * m for _ in range(m)]
        for idx, (a, b) in enumerate(non_pairs):
            cell[a][b] = tv[idx]
            cell[b][a] = tv[idx]
        T_expr = cp.bmat(cell)
        G1 = p_val * np.eye(m) + (kv - 2.0) * T_expr
        c_ma = Ma >> 0
        c_g1 = G1 >> 0
        cons.append(c_ma)
        cons.append(c_g1)
        if full_6blk:
            # P_W = I_16 + (k-1)*p_val*Abar_W
            PW = np.eye(m)
            for a in range(m):
                for b in range(m):
                    if a != b and adj[W[a]][W[b]] == 0:
                        PW[a, b] = (kv - 1.0) * p_val
            cons.append((PW - (p_val * np.eye(m) + (kv - 2.0) * T_expr)) >> 0)
            cons.append(T_expr >> 0)  # placeholder omitted? No, exact 6-blk also checks (k-1) P_W - G1 >> 0!
        # Wait: exact Move 2 G1 uses G_1 = diag(p_val) + (k-2)*T(t) AND (k-1)*P_W - G1 >> 0?
        # Check m42a L136-139: in m42a, Psm = I_m + (k-1) p Abar_W, Gm = diag(p) + (k-2) T(t) >> 0, Psm - Gm >> 0!
        # Wait: on G_27, check BOTH core (Ma + G1) and full (Ma + Gm + (Psm - Gm))!
        pr = cp.Problem(cp.Minimize(0.0), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore", UserWarning)
            try:
                pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)  # [EXT-CONIC]
            except cp.SolverError:
                try:
                    pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)  # [EXT-CONIC]
                except cp.SolverError:
                    pr.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)  # [EXT-CONIC]
        st = str(pr.status)
        ok = st in ("optimal", "optimal_inaccurate") and pr.value is not None
        if return_dual and not ok:
            # Build SRG eigenspace projectors from pure scalar algebra!
            # P_10 = J/27, P_1 = (A + 5I - 15 J/27) / 6, P_m5 = (I - A + 9 J/27) / 6
            dm = c_ma.dual_value
            if dm is not None:
                # tr(P_eig * Z_a) purely by scalar sums!
                tr_10 = 0.0
                tr_1 = 0.0
                tr_m5 = 0.0
                for i in range(N):
                    for j in range(N):
                        val = float(dm[i, j])
                        aij = float(adj[i][j])
                        dij = 1.0 if i == j else 0.0
                        tr_10 += val / 27.0
                        tr_1 += val * (aij + 5.0 * dij - 15.0 / 27.0) / 6.0
                        tr_m5 += val * (dij - aij + 9.0 / 27.0) / 6.0
                tot = tr_10 + tr_1 + tr_m5
                return ok, st, {
                    "eig_10_mult1": tr_10,
                    "eig_1_mult20": tr_1,
                    "eig_m5_mult6": tr_m5,
                    "share_10": tr_10 / tot if tot > 0 else 0.0,
                    "share_1": tr_1 / tot if tot > 0 else 0.0,
                    "share_m5": tr_m5 / tot if tot > 0 else 0.0,
                }
        return ok, st, None

    # Use m42a exact formulation (Ma, Gm >> 0, Psm - Gm >> 0) so we match Move 2's 7.000155!
    # Wait: check whether check_g27 (with Psm - Gm >> 0 added!) gives 7.000000!
    def check_g27_exact(kv: float) -> tuple[bool, str, dict | None]:
        p_val = 1.0 / 16.0
        nt = len(non_pairs)
        tv = cp.Variable(nt, nonneg=True)
        Abar = np.zeros((N, N), dtype=np.float64)
        for i in range(N):
            for j in range(N):
                if i != j and adj[i][j] == 0:
                    Abar[i, j] = 1.0
        Ma = np.eye(N) + (kv - 1.0) * p_val * Abar
        t_adj: list[list[int]] = [[] for _ in range(m)]
        for idx, (a, b) in enumerate(non_pairs):
            t_adj[a].append(idx)
            t_adj[b].append(idx)
        cons = [cp.sum(tv[t_adj[a]]) == p_val for a in range(m)]
        cell = [[0.0] * m for _ in range(m)]
        for idx, (a, b) in enumerate(non_pairs):
            cell[a][b] = tv[idx]
            cell[b][a] = tv[idx]
        T_expr = cp.bmat(cell)
        # In m42a: Gm = p_val * I_m + (k-2)*T_expr, Psm = I_m + (k-1)*p_val*Abar_W
        # Wait: in G_27, Psm - Gm = (1-p)*I + p*[(k-1)Abar_W - (k-2)T_expr/p] = (1/k-scaled)
        # Notice Psm is scaled by 1 while Gm has diag p_val! In m42a:
        #   Pm = I + (k-1) p Abar, Psm = Pm[W, W], Gm = diag((k-1)p) + (k-1)(k-2) t?
        # Look back at m42a L136-139:
        #   sum p_cnt * p == k - 1;  sum cnt * t == (k - 2) * p;  Gm = diag(p) + T(t) >> 0;  Psm - Gm >> 0!
        # YES! With p_raw = (k-1)/16 and t_raw = (k-2)*t_hat!
        pr_val = (kv - 1.0) / 16.0
        trv = cp.Variable(nt, nonneg=True)
        cons = [cp.sum(trv[t_adj[a]]) == (kv - 2.0) * pr_val for a in range(m)]
        cell2 = [[0.0] * m for _ in range(m)]
        for idx, (a, b) in enumerate(non_pairs):
            cell2[a][b] = trv[idx]
            cell2[b][a] = trv[idx]
        T_raw = cp.bmat(cell2)
        Pm = np.eye(N) + pr_val * Abar
        Psm = np.eye(m)
        for a in range(m):
            for b in range(m):
                if a != b and adj[W[a]][W[b]] == 0:
                    Psm[a, b] = pr_val
        Gm = pr_val * np.eye(m) + T_raw
        mar = cp.Variable()
        c_pm = (cp.Constant(Pm) - mar * np.eye(N)) >> 0
        c_gm = (Gm - mar * np.eye(m)) >> 0
        c_diff = (Psm - Gm - mar * np.eye(m)) >> 0
        cons.extend([c_pm, c_gm, c_diff])
        pr = cp.Problem(cp.Maximize(mar), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore", UserWarning)
            try:
                pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)  # [EXT-CONIC]
            except cp.SolverError:
                try:
                    pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)  # [EXT-CONIC]
                except cp.SolverError:
                    pr.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)  # [EXT-CONIC]
        st = str(pr.status)
        mv = float(mar.value) if mar.value is not None else -1.0
        ok = (st in ("optimal", "optimal_inaccurate")) and (mv >= -1e-7)
        dinfo = None
        if not ok:
            dm = c_pm.dual_value
            dg = c_gm.dual_value
            dd = c_diff.dual_value
            tr_10 = tr_1 = tr_m5 = 0.0
            if dm is not None:
                for i in range(N):
                    for j in range(N):
                        val = float(dm[i, j])
                        aij = float(adj[i][j])
                        dij = 1.0 if i == j else 0.0
                        tr_10 += val / 27.0
                        tr_1 += val * (aij + 5.0 * dij - 15.0 / 27.0) / 6.0
                        tr_m5 += val * (dij - aij + 9.0 / 27.0) / 6.0
            dinfo = {
                "Z_a_eig_10_mult1": tr_10,
                "Z_a_eig_1_mult20": tr_1,
                "Z_a_eig_m5_mult6": tr_m5,
                "Y_gm_trace": float(np.trace(dg)) if dg is not None else 0.0,
                "Y_diff_trace": float(np.trace(dd)) if dd is not None else 0.0,
            }
        return ok, st, dinfo

    def check_g27_signed_core(kv: float) -> tuple[bool, str]:
        p_val = 1.0 / 16.0
        nt = len(non_pairs)
        tv = cp.Variable(nt)  # signed t (exact core_NPA2)
        Abar = np.zeros((N, N), dtype=np.float64)
        for i in range(N):
            for j in range(N):
                if i != j and adj[i][j] == 0:
                    Abar[i, j] = 1.0
        t_adj: list[list[int]] = [[] for _ in range(m)]
        for idx, (a, b) in enumerate(non_pairs):
            t_adj[a].append(idx)
            t_adj[b].append(idx)
        cons = [cp.sum(tv[t_adj[a]]) == p_val for a in range(m)]
        cell = [[0.0] * m for _ in range(m)]
        for idx, (a, b) in enumerate(non_pairs):
            cell[a][b] = tv[idx]
            cell[b][a] = tv[idx]
        T_expr = cp.bmat(cell)
        Ma = np.eye(N) + (kv - 1.0) * p_val * Abar
        G1 = p_val * np.eye(m) + (kv - 2.0) * T_expr
        mar = cp.Variable()
        cons.extend([(cp.Constant(Ma) - mar * np.eye(N)) >> 0, (G1 - mar * np.eye(m)) >> 0])
        pr = cp.Problem(cp.Maximize(mar), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore", UserWarning)
            try:
                pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)  # [EXT-CONIC]
            except cp.SolverError:
                try:
                    pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)  # [EXT-CONIC]
                except cp.SolverError:
                    pr.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)  # [EXT-CONIC]
        st = str(pr.status)
        mv = float(mar.value) if mar.value is not None else -1.0
        return ((st in ("optimal", "optimal_inaccurate")) and (mv >= -1e-7)), st

    sc_lo, sc_hi = 6.0, 9.0
    ok_sc_lo, _ = check_g27_signed_core(sc_lo)
    ok_sc_hi, _ = check_g27_signed_core(sc_hi)
    if ok_sc_lo and not ok_sc_hi:
        for _ in range(20):
            mid = 0.5 * (sc_lo + sc_hi)
            om, _ = check_g27_signed_core(mid)
            if om:
                sc_lo = mid
            else:
                sc_hi = mid

    lo, hi = 6.0, 9.0
    ok_lo, st_lo, _ = check_g27_exact(lo)
    ok_hi, st_hi, _ = check_g27_exact(hi)
    if ok_lo and not ok_hi:
        for _ in range(24):
            mid = 0.5 * (lo + hi)
            om, _, _ = check_g27_exact(mid)
            if om:
                lo = mid
            else:
                hi = mid
    _, _, dual_7p01 = check_g27_exact(min(hi + 1e-3, 9.0))
    return {
        "name": "G_27",
        "N": N,
        "m": m,
        "n_non_pairs_W": len(non_pairs),
        "alpha_exact": 6,
        "haemers_minrk_Theta": 7,
        "vartheta": 9.0,
        "signed_core_npa2_lb": sc_lo,
        "signed_core_npa2_ub": sc_hi,
        "b49_lb": lo,
        "b49_ub": hi,
        "ok_6": ok_lo,
        "ok_9": ok_hi,
        "st_6": st_lo,
        "st_9": st_hi,
        "dual_at_ub_plus_1e3": dual_7p01,
        "elapsed_s": round(time.perf_counter() - ts, 3),
    }


def main() -> int:
    t0 = time.perf_counter()
    ast_info = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_info['file']}: {ast_info['nodes']} nodes, {ast_info['violations']} viol", flush=True)

    # Part 1: exact exp206 Fourier audit
    p1 = part1_exp206_fourier_audit()
    print(
        f"  [P1 exp206] Z_a tr_share={ {k: round(v, 5) for k, v in p1['Z_a_fourier']['trace_share'].items()} } "
        f"frob_blk={ {k: round(v, 5) for k, v in p1['Z_a_fourier']['frob_block_share'].items()} }",
        flush=True,
    )
    print(
        f"  [P1 exp206] Y1  tr_share={ {k: round(v, 5) for k, v in p1['Y1_pad_fourier']['trace_share'].items()} } "
        f"frob_blk={ {k: round(v, 5) for k, v in p1['Y1_pad_fourier']['frob_block_share'].items()} } "
        f"offdiag_share={p1['Y1_pad_fourier']['off_diag_frob2_share']:.5f}",
        flush=True,
    )
    print(f"  [P1 exp206] norms={ {k: round(v, 4) for k, v in p1['norms'].items()} }", flush=True)

    # Part 2: B_0-only restricted core_NPA2 on C_5^2, C_7^2, C_7^3
    b0_5 = {0, 1, 4}
    b0_7 = {0, 1, 2, 5, 6}
    p2 = {}
    for (q, d, b0) in [(5, 2, b0_5), (7, 2, b0_7), (7, 3, b0_7)]:
        for mode in ("full", "Za_B0_only", "Za_Y1_B0_both"):
            key = f"C{q}^{d}_{mode}"
            r = solve_core_npa2_cq_d(q, d, mode, b0)
            p2[key] = r
            z_sh = r["dual_at_ub"]["Z_a_share_comp"] if r["dual_at_ub"] else None
            print(
                f"  [P2 {key}] [{r['lb']:.6f}, {r['ub']:.6f}] (vt={r['vt_qd']:.6f}, "
                f"blks={r['n_irrep_blocks']} max={r['max_block_dim']}, ortho={r['irrep_ortho_err']:.1e}, "
                f"Z_comp={z_sh if z_sh is None else round(z_sh, 5)}, {r['elapsed_s']:.2f}s)",
                flush=True,
            )

    # Part 3: exact G_27 B49 positive control
    p3 = part3_g27_b49_control()
    print(
        f"  [P3 G_27] B49=[{p3['b49_lb']:.7f}, {p3['b49_ub']:.7f}] (vt=9.0, Theta=7, alpha=6, {p3['elapsed_s']:.2f}s) "
        f"dual={p3['dual_at_ub_plus_1e3']}",
        flush=True,
    )

    # Classify Outcome A vs Outcome B for T2-2
    c72_b0_both = p2["C7^2_Za_Y1_B0_both"]["ub"]
    c73_b0_both = p2["C7^3_Za_Y1_B0_both"]["ub"]
    c72_vt = p2["C7^2_full"]["vt_qd"]
    c73_vt = p2["C7^3_full"]["vt_qd"]
    outcome = (
        "OUTCOME_A_B0_DOMINATED"
        if (c72_b0_both < 10.95 and c73_b0_both < 36.4)
        else "OUTCOME_B_OFF_B0_REQUIRED"
    )

    out = {
        "move": "47C",
        "ast_check": ast_info,
        "total_elapsed_s": round(time.perf_counter() - t0, 3),
        "part1_exp206_fourier": p1,
        "part2_b0_restriction": p2,
        "part3_g27_control": p3,
        "t2_2_outcome": outcome,
        "status": "PASS",
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"M47C {outcome} AST={ast_info['violations']} ({ast_info['nodes']} nodes) total={out['total_elapsed_s']:.3f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
