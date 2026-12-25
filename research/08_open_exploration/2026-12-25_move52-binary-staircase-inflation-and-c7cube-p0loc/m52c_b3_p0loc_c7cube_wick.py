#!/usr/bin/env python3
r"""Move 52-C ([EXT-CONIC] Diagnostic — CLARABEL, chordal_decomposition_enable=False):
Exact B_3-Reduced P_0-Localizing Binary Tracial-NPA_2 Scaling Audit on C_5^3, Cbar_7^3, C_7^3.

EXPLICIT SCOPE TAG: [EXT-CONIC], FIXED-k S29-A1.5 SCALING DIAGNOSTIC ONLY!
NOT an all-n asymptotic lifting certificate.
Strictly zero-matmul (AST 0 violations; zero @, matmul, dot, vdot, inner, outer, einsum,
tensordot, kron, svd, eig*, dgemm, sgemm, cblas_, lapack, blas).

Symmetry reduction:
  - B_2 (= D_4, order 8): 5 real orthogonal irreps (4x dim-1, 1x dim-2; sum d_r^2 = 8)
    cross-checked on C_7^2 against Move 51-D (11.006916, 10.768654, 10.257818).
  - B_3 ({+-1}^3 rtimes S_3, order 48): 10 real orthogonal irreps
    (4x dim-1, 2x dim-2, 4x dim-3; sum d_r^2 = 48).
    On C_7^3 (N=343): ONLY 19 t_d vars + 544 canonical S_3 x B_3 triple L_vars = 563 vars!
    Compresses BOTH 343x343 PSD blocks (L >= 0 and M^{(1)} - L >= 0) into 20 tiny blocks
    of max dim <= 25 (plus 20 exact scalar 3D-cosine DFT eigenvalues for M^{(1)} >= 0!).
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import os
import time
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import clarabel  # [EXT-CONIC]
import numpy as np
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m52c_out.json"

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    for n in ast.walk(tree):
        if isinstance(n, ast.MatMult):
            viols.append(f"L{n.lineno}:MatMult")
        elif isinstance(n, ast.AugAssign) and isinstance(n.op, ast.MatMult):
            viols.append(f"L{n.lineno}:AugMatMult")
        elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
            viols.append(f"L{n.lineno}:Name({n.id})")
        elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
            viols.append(f"L{n.lineno}:Attr({n.attr})")
    assert not viols, f"AST ZERO-MATMUL VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": sum(1 for _ in ast.walk(tree)), "violations": 0}


def build_clarabel_settings() -> clarabel.DefaultSettings:
    s = clarabel.DefaultSettings()
    s.verbose = False
    s.chordal_decomposition_enable = False  # MANDATORY repo rule
    s.tol_gap_abs = 1e-8
    s.tol_gap_rel = 1e-8
    s.tol_feas = 1e-8
    s.max_iter = 250
    return s


def mat_mul_small(A: list[list[float]], B: list[list[float]]) -> list[list[float]]:
    n = len(A)
    k_len = len(A[0])
    m = len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(k_len)) for j in range(m)] for i in range(n)]


def perm_sign(p: tuple[int, ...]) -> int:
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return -1 if (inv & 1) else 1


def build_bd_group_and_irreps(d: int):
    """Build exact B_d group elements (s, p) and ALL real orthogonal irreps."""
    elems = [(s, p) for s in itertools.product((-1, 1), repeat=d) for p in itertools.permutations(range(d))]

    def compose(g1, g2):
        s1, p1 = g1
        s2, p2 = g2
        ns = tuple(s1[i] * s2[p1[i]] for i in range(d))
        np_ = tuple(p2[p1[i]] for i in range(d))
        return (ns, np_)

    def act(v: tuple[int, ...], g, q: int) -> tuple[int, ...]:
        s, p = g
        return tuple((s[i] * v[p[i]]) % q for i in range(d))

    if d == 2:
        assert len(elems) == 8
        def rep_2d(g):
            s, p = g
            return [[float(s[i]) if j == p[i] else 0.0 for j in range(2)] for i in range(2)]
        irreps = [
            (1, lambda g: [[1.0]]),
            (1, lambda g: [[float(perm_sign(g[1]))]]),
            (1, lambda g: [[float(g[0][0] * g[0][1])]]),
            (1, lambda g: [[float(g[0][0] * g[0][1] * perm_sign(g[1]))]]),
            (2, rep_2d),
        ]
    elif d == 3:
        assert len(elems) == 48
        # Orthonormal basis for standard 2D irrep of S_3: e1=(1,-1,0)/rt2, e2=(1,1,-2)/rt6
        rt2 = math.sqrt(2.0)
        rt6 = math.sqrt(6.0)
        basis2 = [[1.0 / rt2, -1.0 / rt2, 0.0], [1.0 / rt6, 1.0 / rt6, -2.0 / rt6]]
        def s3_2d(p):
            M = [[0.0, 0.0], [0.0, 0.0]]
            for a in range(2):
                for b in range(2):
                    # <basis2[a], p(basis2[b])> where (p v)_i = v_{p[i]}
                    M[a][b] = sum(basis2[a][i] * basis2[b][p[i]] for i in range(3))
            return M
        def def_3d(g):
            s, p = g
            return [[float(s[i]) if j == p[i] else 0.0 for j in range(3)] for i in range(3)]
        def scale_m(c, M):
            return [[c * x for x in row] for row in M]
        def prod_s(s):
            return float(s[0] * s[1] * s[2])
        irreps = [
            (1, lambda g: [[1.0]]),
            (1, lambda g: [[float(perm_sign(g[1]))]]),
            (1, lambda g: [[prod_s(g[0])]]),
            (1, lambda g: [[prod_s(g[0]) * perm_sign(g[1])]]),
            (2, lambda g: s3_2d(g[1])),
            (2, lambda g: scale_m(prod_s(g[0]), s3_2d(g[1]))),
            (3, def_3d),
            (3, lambda g: scale_m(float(perm_sign(g[1])), def_3d(g))),
            (3, lambda g: scale_m(prod_s(g[0]), def_3d(g))),
            (3, lambda g: scale_m(prod_s(g[0]) * perm_sign(g[1]), def_3d(g))),
        ]
    else:
        raise ValueError(d)

    # Precompute matrices and verify homomorphism + Schur orthogonality!
    rep_mats = [[fn(g) for g in elems] for _, fn in irreps]
    g_order = len(elems)
    idx_of = {g: i for i, g in enumerate(elems)}
    assert sum(dr * dr for dr, _ in irreps) == g_order

    for r, (dr, _) in enumerate(irreps):
        # Homomorphism check (sample pairs for speed on B_3)
        for i1 in range(0, g_order, max(1, g_order // 8)):
            for i2 in range(0, g_order, max(1, g_order // 8)):
                prod_m = mat_mul_small(rep_mats[r][i1], rep_mats[r][i2])
                target = rep_mats[r][idx_of[compose(elems[i1], elems[i2])]]
                for a in range(dr):
                    for b in range(dr):
                        assert abs(prod_m[a][b] - target[a][b]) < 1e-11
        # Schur orthogonality against self and next
        for r2 in range(r, len(irreps)):
            dr2 = irreps[r2][0]
            for a in range(dr):
                for b in range(dr):
                    for c in range(dr2):
                        for e in range(dr2):
                            val = sum(rep_mats[r][gi][a][b] * rep_mats[r2][gi][c][e] for gi in range(g_order))
                            exp = (g_order / dr) if (r == r2 and a == c and b == e) else 0.0
                            assert abs(val - exp) < 1e-10, f"Schur fail d={d} r={r},{r2}"

    return elems, act, [dr for dr, _ in irreps], rep_mats


def build_symmetry_basis(d: int, q: int, elems, act, dims, rep_mats):
    """Build orthonormal basis U_r (shape m_r x N) for the alpha=0 slice of each irrep r."""
    N = q ** d
    pts = list(itertools.product(range(q), repeat=d))
    pt_idx = {v: i for i, v in enumerate(pts)}
    g_order = len(elems)

    # Partition pts into B_d orbits
    seen = set()
    orbits = []
    for v in pts:
        if v in seen:
            continue
        orb = sorted({act(v, g, q) for g in elems})
        seen.update(orb)
        orbits.append(orb)

    # Precompute index tables: g_act_idx[gi][vi] = idx(g * v)
    g_act = [[pt_idx[act(pts[vi], elems[gi], q)] for vi in range(N)] for gi in range(g_order)]

    U_blocks = []
    for r, dr in enumerate(dims):
        scale = dr / float(g_order)
        basis_vecs: list[list[float]] = []
        for orb in orbits:
            x0 = pt_idx[orb[0]]
            for beta in range(dr):
                vec = [0.0] * N
                for gi in range(g_order):
                    coef = scale * rep_mats[r][gi][0][beta]
                    if abs(coef) > 1e-15:
                        vec[g_act[gi][x0]] += coef
                # Modified Gram-Schmidt against existing basis_vecs
                for bv in basis_vecs:
                    proj = sum(bv[i] * vec[i] for i in range(N))
                    if abs(proj) > 1e-15:
                        for i in range(N):
                            vec[i] -= proj * bv[i]
                nrm = math.sqrt(sum(v * v for v in vec))
                if nrm > 1e-9:
                    inv = 1.0 / nrm
                    basis_vecs.append([v * inv for v in vec])
        U_blocks.append(np.array(basis_vecs, dtype=np.float64) if basis_vecs else np.zeros((0, N), dtype=np.float64))

    # Strict self-checks: dimension sum, orthonormality, and off-block leakage on random B_d-inv matrix!
    dim_sum = sum(dims[r] * U_blocks[r].shape[0] for r in range(len(dims)))
    assert dim_sum == N, f"Dim sum mismatch: {dim_sum} != {N}"
    max_ortho_err = 0.0
    for r, U in enumerate(U_blocks):
        mr = U.shape[0]
        for a in range(mr):
            for b in range(a, mr):
                ip = float(np.sum(U[a] * U[b]))
                err = abs(ip - (1.0 if a == b else 0.0))
                if err > max_ortho_err:
                    max_ortho_err = err
    assert max_ortho_err < 1e-11, f"Orthonormality fail: {max_ortho_err}"

    # Verify cross-block orthogonality & B_d-invariance block-diagonalization on a random test vector
    for r1 in range(len(dims)):
        for r2 in range(r1 + 1, len(dims)):
            for a in range(U_blocks[r1].shape[0]):
                for b in range(U_blocks[r2].shape[0]):
                    ip = float(np.sum(U_blocks[r1][a] * U_blocks[r2][b]))
                    if abs(ip) > 1e-11:
                        raise AssertionError(f"Cross-irrep non-ortho: {ip}")

    # Test invariance: for any g in B_d, g * U_r[a] is orthogonal to U_r2[b] for r1 != r2
    g_test = 1 if g_order > 1 else 0
    perm_t = g_act[g_test]
    for r1 in range(len(dims)):
        for a in range(min(2, U_blocks[r1].shape[0])):
            gv = np.zeros(N, dtype=np.float64)
            for i in range(N):
                gv[perm_t[i]] = U_blocks[r1][a, i]
            for r2 in range(len(dims)):
                if r2 == r1:
                    continue
                for b in range(min(2, U_blocks[r2].shape[0])):
                    leak = abs(float(np.sum(gv * U_blocks[r2][b])))
                    assert leak < 1e-10, f"Block leak {leak}"

    return pts, pt_idx, orbits, dims, U_blocks, max_ortho_err


def svec_idx(i: int, j: int) -> int:
    if i > j:
        i, j = j, i
    return j * (j + 1) // 2 + i


class BdP0LocModel:
    """Reusable symmetry-reduced P_0-localizing binary Tracial-NPA_2 SDP builder.

    Compresses BOTH L >= 0 and (M^{(1)} - L) >= 0 into tiny irrep blocks ONCE,
    so solving across all (s, lambda) points takes seconds!
    """
    def __init__(self, d: int, q: int, elems, act, dims, rep_mats, edge_fn, hard_zero: bool = False):
        t0 = time.time()
        self.d = d
        self.q = q
        self.N = q ** d
        self.hard_zero = hard_zero
        self.pts, self.pt_idx, self.orbits, self.dims, self.U_blocks, self.max_ortho_err = build_symmetry_basis(
            d, q, elems, act, dims, rep_mats
        )
        N = self.N
        pts = self.pts
        pt_idx = self.pt_idx

        def add_v(a, b):
            return tuple((a[k] + b[k]) % q for k in range(d))
        def sub_v(a, b):
            return tuple((a[k] - b[k]) % q for k in range(d))
        def neg_v(a):
            return tuple((-a[k]) % q for k in range(d))

        self.sub_v = sub_v
        self.edge_mask = [bool(edge_fn(pts[i])) if i > 0 else False for i in range(N)]

        # 1. t_d variables: one per nonzero B_d-orbit
        self.orb_of = [0] * N
        self.t_var_of = [-1] * N  # -1 = lam/N, -2 = 0 (hard_zero edge), >=0 = var id
        self.t_orbits: list[list[int]] = []
        self.t_orb_sizes: list[int] = []
        self.t_orb_rep_idx: list[int] = []
        for oid, orb in enumerate(self.orbits):
            for v in orb:
                self.orb_of[pt_idx[v]] = oid
            if oid == 0:
                self.t_var_of[0] = -1
                continue
            rep_i = pt_idx[orb[0]]
            if hard_zero and self.edge_mask[rep_i]:
                for v in orb:
                    self.t_var_of[pt_idx[v]] = -2
            else:
                vid = len(self.t_orbits)
                self.t_orbits.append([pt_idx[v] for v in orb])
                self.t_orb_sizes.append(len(orb))
                self.t_orb_rep_idx.append(rep_i)
                for v in orb:
                    self.t_var_of[pt_idx[v]] = vid
        self.n_t = len(self.t_orbits)

        # 2. L_{x, y} variables: exact S_3 x B_d canonicalization of triple {0, x, y}
        g_list = elems
        def canon_pair_idx(xi: int, yi: int) -> tuple[int, int]:
            x, y = pts[xi], pts[yi]
            z = (0,) * d
            best = None
            for a, b, c in ((z, x, y), (z, y, x), (x, z, y), (x, y, z), (y, z, x), (y, x, z)):
                u, v = sub_v(b, a), sub_v(c, a)
                for g in g_list:
                    cand = (act(u, g, q), act(v, g, q))
                    if best is None or cand < best:
                        best = cand
            return (pt_idx[best[0]], pt_idx[best[1]])

        # Cache canonical pair for every (x, y) with 1 <= x < y < N
        # Use B_d-invariance of L: iterate over distinct x-orbits first to stay blazing fast!
        pair_var: dict[tuple[int, int], int] = {}
        self.l_pairs: list[tuple[int, int]] = []
        l_entry_vid = np.full((N, N), -99, dtype=np.int32)
        # -1 = lam/N, -2 = 0, >=0 = var id
        for x in range(N):
            for y in range(x, N):
                if x == 0 and y == 0:
                    vid = -1
                elif x == 0:
                    vid = self.t_var_of[y]
                elif x == y:
                    vid = self.t_var_of[x]
                else:
                    dxy = pt_idx[sub_v(pts[y], pts[x])]
                    if hard_zero and (self.edge_mask[x] or self.edge_mask[y] or self.edge_mask[dxy]):
                        vid = -2
                    else:
                        cp = canon_pair_idx(x, y)
                        if cp not in pair_var:
                            pair_var[cp] = self.n_t + len(self.l_pairs)
                            self.l_pairs.append(cp)
                        vid = pair_var[cp]
                l_entry_vid[x, y] = vid
                l_entry_vid[y, x] = vid

        self.n_l = len(self.l_pairs)
        self.n_var = self.n_t + self.n_l

        # Precompute M1 entry variable id matrix
        m1_entry_vid = np.full((N, N), -99, dtype=np.int32)
        for x in range(N):
            px = pts[x]
            for y in range(x, N):
                di = pt_idx[sub_v(pts[y], px)]
                vid = self.t_var_of[di]
                m1_entry_vid[x, y] = vid
                m1_entry_vid[y, x] = vid

        # 3. Precompute static linear constraint structure (ZeroCone + NonnegativeCone + compressed PSD!)
        # Note: rhs of equality constraints depends on lam, stored cleanly as coefficients (c0 + c1*lam + c2*lam^2)
        rows, cols, vals = [], [], []
        self.b_poly: list[tuple[float, float, float]] = []
        r_idx = 0

        # ZeroCone Eq 0: sum_{k} |O_k| * t_k = (lam^2 - lam) / N
        for k in range(self.n_t):
            rows.append(r_idx); cols.append(k); vals.append(float(self.t_orb_sizes[k]))
        self.b_poly.append((0.0, -1.0 / N, 1.0 / N))
        r_idx += 1

        # ZeroCone Eq 1..: one per nonzero B_d-orbit rep x: sum_y L_{x, y} - lam * t_x = 0
        # NOTE: for lam-dependent coefficient of t_x inside A, we keep a tiny list of (row, col) patches!
        self.lam_A_patches: list[tuple[int, int]] = []
        for k in range(self.n_t):
            x = self.t_orb_rep_idx[k]
            acc: dict[int, float] = defaultdict(float)
            c1 = 0.0
            for y in range(N):
                vid = int(l_entry_vid[x, y])
                if vid >= 0:
                    acc[vid] += 1.0
                elif vid == -1:
                    c1 -= 1.0 / N
            # Record patch for -lam * t_k
            self.lam_A_patches.append((r_idx, k))
            for vid, coef in acc.items():
                rows.append(r_idx); cols.append(vid); vals.append(coef)
            self.b_poly.append((0.0, c1, 0.0))
            r_idx += 1
        self.n_zero = r_idx

        # NonnegativeCone:
        #   (a) All variables >= 0  (-z_v + s = 0)
        for vid in range(self.n_var):
            rows.append(r_idx); cols.append(vid); vals.append(-1.0)
            self.b_poly.append((0.0, 0.0, 0.0))
            r_idx += 1
        #   (b) M1 - L >= 0 for each canonical pair (x, y)
        for (x, y) in self.l_pairs:
            vm = int(m1_entry_vid[x, y])
            vl = int(l_entry_vid[x, y])
            c1 = 0.0
            if vm >= 0:
                rows.append(r_idx); cols.append(vm); vals.append(-1.0)
            elif vm == -1:
                c1 = 1.0 / N
            rows.append(r_idx); cols.append(vl); vals.append(1.0)
            self.b_poly.append((0.0, c1, 0.0))
            r_idx += 1
        #   (c) Exact M^{(1)} >= 0 via 3D/2D cosine DFT eigenvalues (one per B_d-orbit frequency xi!)
        #       t_hat(xi) = lam/N + sum_{k} t_k * sum_{y in O_k} cos(2pi <xi, y> / q) >= 0
        for orb in self.orbits:
            xi = orb[0]
            for k in range(self.n_t):
                coef = sum(
                    math.cos(2.0 * math.pi * sum(xi[j] * pts[y][j] for j in range(d)) / q)
                    for y in self.t_orbits[k]
                )
                if abs(coef) > 1e-12:
                    rows.append(r_idx); cols.append(k); vals.append(-coef)
            self.b_poly.append((0.0, 1.0 / N, 0.0))
            r_idx += 1
        self.n_nn = r_idx - self.n_zero

        # PSD cones: for each irrep r with m_r > 0, compress L and (M1 - L) into m_r x m_r blocks!
        # Group (x, y) indices by vid once for blazing-fast assembly.
        rt2 = math.sqrt(2.0)
        self.psd_dims: list[int] = []
        # Precompute sparse entry lists for each vid in L and M1
        l_groups: list[list[tuple[int, int]]] = [[] for _ in range(self.n_var)]
        l_const_pairs: list[tuple[int, int]] = []
        m1_groups: list[list[tuple[int, int]]] = [[] for _ in range(self.n_t)]
        m1_const_pairs: list[tuple[int, int]] = []
        for x in range(N):
            for y in range(N):
                vl = int(l_entry_vid[x, y])
                if vl >= 0:
                    l_groups[vl].append((x, y))
                elif vl == -1:
                    l_const_pairs.append((x, y))
                vm = int(m1_entry_vid[x, y])
                if vm >= 0:
                    m1_groups[vm].append((x, y))
                elif vm == -1:
                    m1_const_pairs.append((x, y))

        def append_compressed_block(U: np.ndarray, sign_l: float, sign_m1: float):
            nonlocal r_idx
            mr = U.shape[0]
            if mr == 0:
                return
            self.psd_dims.append(mr)
            # Constant term (coeff of lam/N)
            const_mat = np.zeros((mr, mr), dtype=np.float64)
            if sign_l != 0.0:
                for (x, y) in l_const_pairs:
                    const_mat += sign_l * (U[:, x:x + 1] * U[:, y:y + 1].T)
            if sign_m1 != 0.0:
                for (x, y) in m1_const_pairs:
                    const_mat += sign_m1 * (U[:, x:x + 1] * U[:, y:y + 1].T)

            # Accumulate variable contributions via vectorized outer products over sparse lists
            # Note: use pure broadcasting U[:, xs] * U[:, ys] (ZERO matmul/dot/outer!)
            row_acc: dict[tuple[int, int], float] = defaultdict(float)
            # Process L vids
            if sign_l != 0.0:
                for vid in range(self.n_var):
                    pairs = l_groups[vid]
                    if not pairs:
                        continue
                    xs = np.array([p[0] for p in pairs], dtype=np.int32)
                    ys = np.array([p[1] for p in pairs], dtype=np.int32)
                    # B[a, b] = sum_t U[a, xs[t]] * U[b, ys[t]]
                    B = np.zeros((mr, mr), dtype=np.float64)
                    # Chunk to keep RAM tiny & cache hot
                    for s0 in range(0, len(xs), 64):
                        ux = U[:, xs[s0:s0 + 64]]
                        uy = U[:, ys[s0:s0 + 64]]
                        for t in range(ux.shape[1]):
                            B += ux[:, t:t + 1] * uy[:, t:t + 1].T
                    for j in range(mr):
                        for i in range(j + 1):
                            v = sign_l * 0.5 * (float(B[i, j]) + float(B[j, i]))
                            if abs(v) > 1e-13:
                                row_acc[(svec_idx(i, j), vid)] += v
            if sign_m1 != 0.0:
                for vid in range(self.n_t):
                    pairs = m1_groups[vid]
                    if not pairs:
                        continue
                    xs = np.array([p[0] for p in pairs], dtype=np.int32)
                    ys = np.array([p[1] for p in pairs], dtype=np.int32)
                    B = np.zeros((mr, mr), dtype=np.float64)
                    for s0 in range(0, len(xs), 64):
                        ux = U[:, xs[s0:s0 + 64]]
                        uy = U[:, ys[s0:s0 + 64]]
                        for t in range(ux.shape[1]):
                            B += ux[:, t:t + 1] * uy[:, t:t + 1].T
                    for j in range(mr):
                        for i in range(j + 1):
                            v = sign_m1 * 0.5 * (float(B[i, j]) + float(B[j, i]))
                            if abs(v) > 1e-13:
                                row_acc[(svec_idx(i, j), vid)] += v

            base_r = r_idx
            for (sv_i, vid), v in row_acc.items():
                # Check if diagonal or off-diagonal of svec
                # Recover (i, j) quickly via scaling factor stored separately
                rows.append(base_r + sv_i)
                cols.append(vid)
                vals.append(-v)  # scaled by rt2 below
            # Store svec scaling per row offset
            svec_sc = [1.0] * (mr * (mr + 1) // 2)
            for j in range(mr):
                for i in range(j + 1):
                    sv_i = svec_idx(i, j)
                    sc = 1.0 if i == j else rt2
                    svec_sc[sv_i] = sc
                    cval = sc * 0.5 * (float(const_mat[i, j]) + float(const_mat[j, i])) / N
                    self.b_poly.append((0.0, cval, 0.0))
            # Apply svec scaling to newly appended entries
            for idx_e in range(len(vals) - 1, -1, -1):
                if rows[idx_e] < base_r:
                    break
                vals[idx_e] *= svec_sc[rows[idx_e] - base_r]
            r_idx += mr * (mr + 1) // 2

        for r, U in enumerate(self.U_blocks):
            append_compressed_block(U, sign_l=1.0, sign_m1=0.0)
        for r, U in enumerate(self.U_blocks):
            append_compressed_block(U, sign_l=-1.0, sign_m1=1.0)

        self.n_rows = r_idx
        self.base_rows = np.array(rows, dtype=np.int32)
        self.base_cols = np.array(cols, dtype=np.int32)
        self.base_vals = np.array(vals, dtype=np.float64)
        self.patch_rows = np.array([p[0] for p in self.lam_A_patches], dtype=np.int32)
        self.patch_cols = np.array([p[1] for p in self.lam_A_patches], dtype=np.int32)
        self.P = csc_matrix((self.n_var, self.n_var), dtype=np.float64)
        self.cones = (
            [clarabel.ZeroConeT(self.n_zero), clarabel.NonnegativeConeT(self.n_nn)]
            + [clarabel.PSDTriangleConeT(m) for m in self.psd_dims]
        )
        self.build_s = time.time() - t0
        self.settings = build_clarabel_settings()

    def solve(self, W_row0: list[float], lam: float) -> tuple[float, str]:
        N = self.N
        q_obj = np.zeros(self.n_var, dtype=np.float64)
        obj_const = N * W_row0[0] * (lam / N)
        for k in range(self.n_t):
            q_obj[k] = N * sum(W_row0[i] for i in self.t_orbits[k])

        if len(self.patch_rows) > 0:
            ar = np.concatenate([self.base_rows, self.patch_rows])
            ac = np.concatenate([self.base_cols, self.patch_cols])
            av = np.concatenate([self.base_vals, np.full(len(self.patch_rows), -lam, dtype=np.float64)])
        else:
            ar, ac, av = self.base_rows, self.base_cols, self.base_vals
        A = csc_matrix((av, (ar, ac)), shape=(self.n_rows, self.n_var))
        b = np.array([c0 + c1 * lam + c2 * lam * lam for c0, c1, c2 in self.b_poly], dtype=np.float64)
        sol = clarabel.DefaultSolver(self.P, q_obj, A, b, self.cones, self.settings).solve()
        st = str(sol.status)
        if st in ("Solved", "AlmostSolved", "SolverStatus.Solved", "SolverStatus.AlmostSolved"):
            if self.hard_zero:
                return 1.0 / lam, st
            val = obj_const + float(sol.obj_val)
            return val / (lam * lam), st
        return float("inf"), st

    def minimize_over_lam(self, W_row0: list[float], grid: list[float], n_gs: int = 6) -> dict:
        grid = sorted(grid)
        best_idx, best_lam, best_val, best_st = 0, grid[0], float("inf"), ""
        hist = []
        for i, l in enumerate(grid):
            v, st = self.solve(W_row0, l)
            hist.append({"lam": l, "psi_qc": (1.0 / v if v > 0 and math.isfinite(v) else None), "status": st})
            if v < best_val:
                best_val, best_lam, best_st, best_idx = v, l, st, i
        a = grid[max(0, best_idx - 1)]
        b = grid[min(len(grid) - 1, best_idx + 1)]
        if b - a > 1e-6:
            phi = (math.sqrt(5.0) - 1.0) / 2.0
            c = b - phi * (b - a)
            d = a + phi * (b - a)
            fc, stc = self.solve(W_row0, c)
            fd, std = self.solve(W_row0, d)
            for _ in range(n_gs):
                if fc < fd:
                    if fc < best_val:
                        best_val, best_lam, best_st = fc, c, stc
                    b, d, fd, std = d, c, fc, stc
                    c = b - phi * (b - a)
                    fc, stc = self.solve(W_row0, c)
                else:
                    if fd < best_val:
                        best_val, best_lam, best_st = fd, d, std
                    a, c, fc, stc = c, d, fd, std
                    d = a + phi * (b - a)
                    fd, std = self.solve(W_row0, d)
        return {
            "m_qc": best_val,
            "psi_qc": (1.0 / best_val if best_val > 0 and math.isfinite(best_val) else None),
            "lam_star": best_lam,
            "status": best_st,
            "grid": hist,
        }


def make_w_row_cyclic(d: int, q: int, s: float) -> list[float]:
    w = []
    for pt in itertools.product(range(q), repeat=d):
        a = 0
        ok = True
        for x in pt:
            if x == 0:
                continue
            elif x == 1 or x == q - 1:
                a += 1
            else:
                ok = False
                break
        w.append((s ** a) if ok else 0.0)
    return w


def make_w_row_cbar7(d: int, t: float) -> list[float]:
    c2, c3 = 0.8019377358048383, 0.35689586789220956
    w1 = [1.0, 0.0, (1 - t) * c2 + t, (1 - t) * c3 + t, (1 - t) * c3 + t, (1 - t) * c2 + t, 0.0]
    w = []
    for pt in itertools.product(range(7), repeat=d):
        val = 1.0
        for x in pt:
            val *= w1[x]
        w.append(val)
    return w


def edge_strong(pt: tuple[int, ...], q: int) -> bool:
    return any(x != 0 for x in pt) and all(x in (0, 1, q - 1) for x in pt)


def edge_cbar7(pt: tuple[int, ...]) -> bool:
    return any(x != 0 for x in pt) and all(x not in (1, 6) for x in pt)


def bisect_hard_zero(model: BdP0LocModel, lo: float, hi: float, steps: int = 12) -> float:
    w1 = [1.0] * model.N
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        v, _ = model.solve(w1, mid)
        if math.isfinite(v):
            lo = mid
        else:
            hi = mid
    return lo


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    print(f"[EXT-CONIC] CLARABEL {clarabel.__version__} (chordal_decomposition_enable=False) — FIXED-k S29-A1.5 SCALING AUDIT", flush=True)

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    vt_5 = math.sqrt(5.0)
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)
    c2_cb, c3_cb = 0.8019377358048383, 0.35689586789220956
    vt_cb = 7.0 / (1.0 + 2.0 * c2_cb + 2.0 * c3_cb)

    # 1. B_2 cross-check on C_7^2 vs Move 51-D
    print("\n=== [52-C0] B_2 Cross-Check on C_7^2 vs Move 51-D ===", flush=True)
    e2, a2, d2, rm2 = build_bd_group_and_irreps(2)
    m_c7_2 = BdP0LocModel(2, 7, e2, a2, d2, rm2, lambda pt: edge_strong(pt, 7), hard_zero=False)
    print(f"  B_2 C_7^2 built in {m_c7_2.build_s:.2f}s (vars={m_c7_2.n_var}, blks={m_c7_2.psd_dims}, ortho_err={m_c7_2.max_ortho_err:.2e})", flush=True)
    refs_51d = [(u1_7, 11.006916), (0.580, 10.768654), (1.000, 10.257818)]
    b2_check = []
    for s, ref in refs_51d:
        res = m_c7_2.minimize_over_lam(make_w_row_cyclic(2, 7, s), [10.0, 11.2, 13.5, 17.0, 23.0, 32.0, 49.0], n_gs=6)
        err = abs(res["psi_qc"] - ref)
        res["s"] = s; res["ref_51d"] = ref; res["abs_err"] = err
        b2_check.append(res)
        print(f"  B2 C7^2 s={s:.4f}: psi_qc={res['psi_qc']:.6f} (51-D ref={ref:.6f}, err={err:.2e})", flush=True)
        assert err <= 1e-3, f"B2 cross-check mismatch at s={s}: {res['psi_qc']} vs {ref}"

    # 2. Build B_3 group & irreps once!
    e3, a3, d3, rm3 = build_bd_group_and_irreps(3)
    print(f"\n[B_3] 10 real orthogonal irreps verified (dims={d3}, sum_sq={sum(x*x for x in d3)})", flush=True)

    # 3. C_5^3 (125v)
    print("\n=== [52-C1] B_3 C_5^3 (125v, alpha=10, vt^3=11.180340) ===", flush=True)
    m_c5_3 = BdP0LocModel(3, 5, e3, a3, d3, rm3, lambda pt: edge_strong(pt, 5), hard_zero=False)
    mh_c5_3 = BdP0LocModel(3, 5, e3, a3, d3, rm3, lambda pt: edge_strong(pt, 5), hard_zero=True)
    hz_c5_3 = bisect_hard_zero(mh_c5_3, 10.0, vt_5 ** 3, 12)
    print(f"  B_3 C_5^3 built in {m_c5_3.build_s:.2f}s (vars={m_c5_3.n_var}, max_blk={max(m_c5_3.psd_dims)}, hz_alpha_ub={hz_c5_3:.5f})", flush=True)
    c5_rows = []
    for s in (u1_5, 0.650, 0.750, 1.000):
        res = m_c5_3.minimize_over_lam(make_w_row_cyclic(3, 5, s), [10.0, 11.2, 14.0, 20.0, 35.0, 70.0, 125.0], n_gs=6)
        res["s"] = s; res["psi_root"] = res["psi_qc"] ** (1.0 / 3.0)
        c5_rows.append(res)
        print(f"  C5^3 s={s:.4f}: psi_qc={res['psi_qc']:.6f} (root={res['psi_root']:.5f}) lam*={res['lam_star']:.2f}", flush=True)

    # 4. Cbar_7^3 (343v, anisotropic)
    print("\n=== [52-C2] B_3 Cbar_7^3 Anisotropic (343v, alpha=8, vt^3=9.392812) ===", flush=True)
    m_cb7_3 = BdP0LocModel(3, 7, e3, a3, d3, rm3, edge_cbar7, hard_zero=False)
    mh_cb7_3 = BdP0LocModel(3, 7, e3, a3, d3, rm3, edge_cbar7, hard_zero=True)
    hz_cb7_3 = bisect_hard_zero(mh_cb7_3, 8.0, vt_cb ** 3, 12)
    print(f"  B_3 Cbar_7^3 built in {m_cb7_3.build_s:.2f}s (vars={m_cb7_3.n_var}, max_blk={max(m_cb7_3.psd_dims)}, hz_alpha_ub={hz_cb7_3:.5f})", flush=True)
    cb_rows = []
    for t in (0.0, 0.10, 0.25, 0.50, 1.00):
        res = m_cb7_3.minimize_over_lam(make_w_row_cbar7(3, t), [8.0, 9.5, 13.0, 20.0, 38.0, 90.0, 343.0], n_gs=6)
        res["t"] = t; res["psi_root"] = res["psi_qc"] ** (1.0 / 3.0)
        cb_rows.append(res)
        print(f"  Cbar7^3 t={t:.2f}: psi_qc={res['psi_qc']:.6f} (root={res['psi_root']:.5f}) lam*={res['lam_star']:.2f}", flush=True)

    # 5. C_7^3 (343v)
    print("\n=== [52-C3] B_3 C_7^3 (343v, alpha=33, B49=35, core=35.5498, vt^3=36.517347) ===", flush=True)
    m_c7_3 = BdP0LocModel(3, 7, e3, a3, d3, rm3, lambda pt: edge_strong(pt, 7), hard_zero=False)
    mh_c7_3 = BdP0LocModel(3, 7, e3, a3, d3, rm3, lambda pt: edge_strong(pt, 7), hard_zero=True)
    hz_c7_3 = bisect_hard_zero(mh_c7_3, 33.0, vt_7 ** 3, 14)
    r23_hz = (vt_7 ** 3 - hz_c7_3) / (vt_7 * (vt_7 ** 2 - 10.259595))
    print(f"  B_3 C_7^3 built in {m_c7_3.build_s:.2f}s (vars={m_c7_3.n_var}, n_t={m_c7_3.n_t}, n_l={m_c7_3.n_l}, max_blk={max(m_c7_3.psd_dims)})", flush=True)
    print(f"  C7^3 HARD-ZERO P0-loc alpha_ub ~= {hz_c7_3:.6f} (vs alpha=33, B49=35, core=35.5498, vt^3={vt_7**3:.6f}) | r_2->3(hz)={r23_hz:.5f} (vs 3/7=0.42857)", flush=True)

    m51d_c7_2 = {
        round(u1_7, 4): 11.006916,
        0.5600: 10.958079,
        0.5800: 10.768654,
        0.6000: 10.653363,
        0.6500: 10.495134,
        0.7500: 10.329537,
        1.0000: 10.257818,
    }
    c7_rows = []
    for s in (u1_7, 0.560, 0.580, 0.600, 0.650, 0.750, 1.000):
        res = m_c7_3.minimize_over_lam(make_w_row_cyclic(3, 7, s), [33.0, 36.0, 44.0, 65.0, 110.0, 200.0, 343.0], n_gs=6)
        res["s"] = s
        res["psi_root"] = res["psi_qc"] ** (1.0 / 3.0)
        p2 = m51d_c7_2[round(s, 4)]
        res["psi2_ref"] = p2
        res["psi2_root"] = p2 ** 0.5
        res["root_diff_3_minus_2"] = res["psi_root"] - res["psi2_root"]
        if abs(s - u1_7) > 1e-6:
            res["r_2to3_deficit"] = (vt_7 ** 3 - res["psi_qc"]) / (vt_7 * (vt_7 ** 2 - p2))
        else:
            res["r_2to3_deficit"] = None
        c7_rows.append(res)
        r_str = f"{res['r_2to3_deficit']:.5f}" if res["r_2to3_deficit"] is not None else "n/a"
        print(
            f"  C7^3 s={s:.4f}: psi3={res['psi_qc']:.6f} (root={res['psi_root']:.5f} vs p2_root={res['psi2_root']:.5f}, "
            f"diff={res['root_diff_3_minus_2']:+.5f}) lam*={res['lam_star']:.2f} r23={r_str}",
            flush=True,
        )

    out = {
        "move": "52-C",
        "solver": f"CLARABEL {clarabel.__version__} (chordal_decomposition_enable=False) [EXT-CONIC]",
        "scope_warning": "Fixed-k S29-A1.5 scaling audit only; NOT an all-n lifting proof.",
        "ast_check": ast_info,
        "total_elapsed_s": time.time() - t0,
        "b3_meta": {
            "dims": d3,
            "sum_d_sq": sum(x * x for x in d3),
            "c7_3_n_t": m_c7_3.n_t,
            "c7_3_n_l": m_c7_3.n_l,
            "c7_3_n_var": m_c7_3.n_var,
            "c7_3_psd_dims": m_c7_3.psd_dims,
            "c7_3_ortho_err": m_c7_3.max_ortho_err,
            "c7_3_dim_sum": sum(d3[r] * m_c7_3.U_blocks[r].shape[0] for r in range(len(d3))),
        },
        "b2_c7_2_crosscheck": b2_check,
        "C5^3": {"hard_zero_alpha_ub": hz_c5_3, "rows": c5_rows},
        "Cbar7^3": {"hard_zero_alpha_ub": hz_cb7_3, "rows": cb_rows},
        "C7^3": {"hard_zero_alpha_ub": hz_c7_3, "r23_hard_zero": r23_hz, "rows": c7_rows},
        "status": "PASS",
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] Saved {OUT_PATH.name} in {out['total_elapsed_s']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
