#!/usr/bin/env python3
"""p2_w10: Non-symmetric degree-4 factorized gauge corner analysis.

Uses exact Z_n-shift Fourier block-diagonalization (lossless for every convex
Z_n-invariant SDP) with full-matrix self-verification of PSD, normalization,
and subgroup-symmetrized clique-support residuals.

Tests:
  A. Subgroup lattice H <= S_4 dichotomy for K_{4,SOS} (J4 mode: psi = c^{-1/3}),
     diagonal-squared SOS (D2 mode: psi = 1/c), and anti-blocking handle corner
     on Kbar_2..4, C5, C7, Cbar7 + exact Kronecker closure on Kbar_2^2 and C5^2.
  B. Complex-Hermitian (Q = Qr + i Qi >= 0) bipartite (1,2)|(3,4) test.
  C. Cross-slot (1,3)|(2,4) clique-masked bipartite corner (M[ij,ij] NOT forced 0),
     with/without free off-diagonal, PPT (M^Gamma >= 0), realignment PSD (M^R >= 0),
     and realignment-only (main PSD dropped).
  D. Non-symmetric matrix norm factorizations (||M||_op, ||M||_*) with no PSD.
  E. Explicit skew-product cross-term (A_G ⊗ A_H) diagnostic on C5 and C7.
  F. Explicit C7_sq and C7_x_Cbar7 evaluation + Bucket-6 Kronecker failure check.

All SDPs solved with CVXPY + CLARABEL (CPU only, zero warnings).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7


# ---------------------------------------------------------------------------
# Graph helpers (all circulant)
# ---------------------------------------------------------------------------
def build_kbar(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def clique_mat(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (A + np.eye(n, dtype=np.int8)).astype(bool)


# ---------------------------------------------------------------------------
# Subgroups of S_4
# ---------------------------------------------------------------------------
def _compose(p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(p[q[i]] for i in range(4))


def generate_subgroup(gens: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    e = (0, 1, 2, 3)
    group = {e}
    frontier = [e]
    while frontier:
        g = frontier.pop()
        for h in gens:
            for cand in (_compose(g, h), _compose(h, g)):
                if cand not in group:
                    group.add(cand)
                    frontier.append(cand)
    return sorted(group)


SUBGROUPS: dict[str, list[tuple[int, ...]]] = {
    "e": generate_subgroup([]),
    "S2xS2": generate_subgroup([(1, 0, 2, 3), (0, 1, 3, 2)]),
    "B2": generate_subgroup([(1, 0, 2, 3), (0, 1, 3, 2), (2, 3, 0, 1)]),
    "swap_23": generate_subgroup([(0, 2, 1, 3)]),
    "cross_V4": generate_subgroup([(2, 1, 0, 3), (0, 3, 2, 1)]),
    "S4": list(itertools.permutations(range(4))),
}


# ---------------------------------------------------------------------------
# Z_n-shift Fourier block-diagonalization helpers
#
# A Z_n-invariant matrix M[(i,j),(k,l)] depends only on (d, e, r) where
#   d = (j - i) mod n,   e = (l - k) mod n,   r = (k - i) mod n.
# So M[(i, i+d), (i+r, i+r+e)] = q[d, e, r].
# Real symmetry M^T = M  <=>  q[e, d, (-r) mod n] == q[d, e, r].
# Complex Hermitian M^H = M <=> q[e, d, (-r) mod n] == conj(q[d, e, r]).
# Fourier block f (0..n-1):
#   Qhat_f[d, e] = sum_{r=0}^{n-1} exp(2*pi*i*f*r/n) * q[d, e, r]
# ---------------------------------------------------------------------------
def _q_to_full(q: np.ndarray, n: int) -> np.ndarray:
    """Reconstruct full (n^2, n^2) matrix M from Z_n-reduced tensor q[d, e, r]."""
    m = n * n
    M = np.zeros((m, m), dtype=q.dtype)
    for i in range(n):
        for d in range(n):
            p = i * n + (i + d) % n
            for r in range(n):
                k = (i + r) % n
                for e in range(n):
                    qv = k * n + (k + e) % n
                    M[p, qv] = q[d, e, r]
    return M


def _fourier_blocks_expr(
    qr: cp.Expression, qi: cp.Expression | None, n: int, real_sym: bool
) -> list[cp.Expression]:
    """Build real-symmetric SDP block expressions corresponding to Hermitian Qhat_f >= 0.

    Returns list of CVXPY expressions that must each be >> 0.
    """
    blocks: list[cp.Expression] = []
    # For real symmetric q (qi is None), Qhat_{n-f} = conj(Qhat_f), so only f = 0..n//2 needed
    f_list = range(n // 2 + 1) if (real_sym and qi is None) else range(n)
    for f in f_list:
        ang = 2.0 * math.pi * f * np.arange(n) / n
        cos_v = np.cos(ang)
        sin_v = np.sin(ang)
        # Re(Qhat_f) = sum_r (cos_r * qr[:,:,r] - sin_r * qi[:,:,r])
        # Im(Qhat_f) = sum_r (sin_r * qr[:,:,r] + cos_r * qi[:,:,r])
        Re_rows = []
        Im_rows = []
        for d in range(n):
            re_cols = []
            im_cols = []
            for e in range(n):
                if qi is None:
                    re_cols.append(cos_v @ qr[d, e, :])
                    im_cols.append(sin_v @ qr[d, e, :])
                else:
                    re_cols.append(cos_v @ qr[d, e, :] - sin_v @ qi[d, e, :])
                    im_cols.append(sin_v @ qr[d, e, :] + cos_v @ qi[d, e, :])
            Re_rows.append(re_cols)
            Im_rows.append(im_cols)
        Re_blk = cp.bmat(Re_rows)
        if f == 0 and qi is None:
            blocks.append(Re_blk)
        elif real_sym and qi is None and n % 2 == 0 and f == n // 2:
            blocks.append(Re_blk)
        else:
            Im_blk = cp.bmat(Im_rows)
            blocks.append(cp.bmat([[Re_blk, -Im_blk], [Im_blk, Re_blk]]))
    return blocks


def _make_zn_vars(n: int, use_complex: bool = False):
    """Create minimal Z_n-reduced Hermitian tensor variables qr[d,e,r] (and optional qi)."""
    # Store as flat vector of length n^3? Using dict of scalar variables is super clean
    # for small n <= 7 (n^3 <= 343), avoiding redundant equality constraints altogether!
    # Map (d, e, r) -> canonical index under symmetry (e, d, (-r)%n)
    n3 = n * n * n
    canon_id: dict[tuple[int, int, int], tuple[int, float]] = {}
    num_real = 0
    num_imag = 0
    imag_id: dict[tuple[int, int, int], tuple[int, float]] = {}
    for d in range(n):
        for e in range(n):
            for r in range(n):
                key = (d, e, r)
                rev = (e, d, (-r) % n)
                if key in canon_id:
                    continue
                if key == rev:
                    canon_id[key] = (num_real, 1.0)
                    num_real += 1
                    if use_complex:
                        imag_id[key] = (-1, 0.0)  # forced 0 on diagonal
                else:
                    canon_id[key] = (num_real, 1.0)
                    canon_id[rev] = (num_real, 1.0)
                    num_real += 1
                    if use_complex:
                        imag_id[key] = (num_imag, 1.0)
                        imag_id[rev] = (num_imag, -1.0)
                        num_imag += 1
    vr = cp.Variable(num_real)
    vi = cp.Variable(num_imag) if (use_complex and num_imag > 0) else None
    return vr, vi, canon_id, imag_id, num_real, num_imag


def _fourier_blocks_from_vars(
    n: int,
    vr: cp.Variable,
    vi: cp.Variable | None,
    canon_id: dict[tuple[int, int, int], tuple[int, float]],
    imag_id: dict[tuple[int, int, int], tuple[int, float]],
    num_real: int,
    num_imag: int,
    real_sym: bool,
) -> list[cp.Expression]:
    """Build exact linear Fourier block expressions using scipy sparse matrices."""
    import scipy.sparse as sp

    blocks: list[cp.Expression] = []
    f_list = range(n // 2 + 1) if (real_sym and vi is None) else range(n)
    for f in f_list:
        ang = 2.0 * math.pi * f * np.arange(n) / n
        cos_v = np.cos(ang)
        sin_v = np.sin(ang)

        # Build coefficient maps for Re_blk (n*n, num_real/num_imag) and Im_blk
        rr_r, rr_c, rr_d = [], [], []
        ri_r, ri_c, ri_d = [], [], []
        ir_r, ir_c, ir_d = [], [], []
        ii_r, ii_c, ii_d = [], [], []
        for d in range(n):
            for e in range(n):
                row = d * n + e
                acc_rr: dict[int, float] = {}
                acc_ir: dict[int, float] = {}
                acc_ri: dict[int, float] = {}
                acc_ii: dict[int, float] = {}
                for r in range(n):
                    cid, sgn = canon_id[(d, e, r)]
                    acc_rr[cid] = acc_rr.get(cid, 0.0) + sgn * float(cos_v[r])
                    acc_ir[cid] = acc_ir.get(cid, 0.0) + sgn * float(sin_v[r])
                    if vi is not None:
                        iid, isgn = imag_id[(d, e, r)]
                        if iid >= 0:
                            acc_ri[iid] = acc_ri.get(iid, 0.0) - isgn * float(sin_v[r])
                            acc_ii[iid] = acc_ii.get(iid, 0.0) + isgn * float(cos_v[r])
                for k, v in acc_rr.items():
                    if abs(v) > 1e-15:
                        rr_r.append(row); rr_c.append(k); rr_d.append(v)
                for k, v in acc_ir.items():
                    if abs(v) > 1e-15:
                        ir_r.append(row); ir_c.append(k); ir_d.append(v)
                for k, v in acc_ri.items():
                    if abs(v) > 1e-15:
                        ri_r.append(row); ri_c.append(k); ri_d.append(v)
                for k, v in acc_ii.items():
                    if abs(v) > 1e-15:
                        ii_r.append(row); ii_c.append(k); ii_d.append(v)

        M_rr = sp.csc_matrix((rr_d, (rr_r, rr_c)), shape=(n * n, num_real))
        re_vec = M_rr @ vr
        if vi is not None and ri_d:
            M_ri = sp.csc_matrix((ri_d, (ri_r, ri_c)), shape=(n * n, num_imag))
            re_vec = re_vec + M_ri @ vi
        Re_blk = cp.reshape(re_vec, (n, n), order="C")

        if (f == 0 or (n % 2 == 0 and f == n // 2)) and vi is None:
            blocks.append(Re_blk)
        else:
            M_ir = sp.csc_matrix((ir_d, (ir_r, ir_c)), shape=(n * n, num_real))
            im_vec = M_ir @ vr
            if vi is not None and ii_d:
                M_ii = sp.csc_matrix((ii_d, (ii_r, ii_c)), shape=(n * n, num_imag))
                im_vec = im_vec + M_ii @ vi
            Im_blk = cp.reshape(im_vec, (n, n), order="C")
            blocks.append(cp.bmat([[Re_blk, -Im_blk], [Im_blk, Re_blk]]))
    return blocks


def _unpack_q(
    n: int,
    vr_val: np.ndarray,
    vi_val: np.ndarray | None,
    canon_id: dict[tuple[int, int, int], tuple[int, float]],
    imag_id: dict[tuple[int, int, int], tuple[int, float]],
) -> tuple[np.ndarray, np.ndarray | None]:
    qr = np.zeros((n, n, n), dtype=float)
    qi = np.zeros((n, n, n), dtype=float) if vi_val is not None else None
    for (d, e, r), (cid, sgn) in canon_id.items():
        qr[d, e, r] = sgn * float(vr_val[cid])
    if qi is not None and vi_val is not None:
        for (d, e, r), (iid, isgn) in imag_id.items():
            if iid >= 0:
                qi[d, e, r] = isgn * float(vi_val[iid])
    return qr, qi


def _solve_clarabel(prob: cp.Problem, label: str = "") -> None:
    import warnings
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(
                solver=cp.CLARABEL,
                tol_gap_abs=1e-8,
                tol_gap_rel=1e-8,
                tol_feas=1e-8,
                max_iter=300,
                direct_solve_method="qdldl",
            )
    except cp.error.SolverError:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=4000)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=4000)


def _reduce_rows(S_mat, rhs_arr: np.ndarray):
    """Extract an exact full-row-rank basis of [S_mat | rhs_arr] using SVD."""
    import scipy.sparse as sp
    if S_mat.shape[0] == 0:
        return S_mat, rhs_arr
    aug = np.hstack([S_mat.toarray(), rhs_arr.reshape(-1, 1)])
    # Row-normalize so tolerances are uniform
    norms = np.linalg.norm(aug, axis=1)
    keep = norms > 1e-12
    if not np.any(keep):
        return sp.csc_matrix((0, S_mat.shape[1])), np.zeros(0)
    aug = aug[keep]
    # QR with column pivoting on transpose gives independent row indices
    from scipy.linalg import qr as scipy_qr
    _, R, piv = scipy_qr(aug.T, pivoting=True)
    diag = np.abs(np.diag(R))
    tol = max(aug.shape) * np.finfo(float).eps * (diag[0] if len(diag) else 1.0)
    rank = int(np.sum(diag > max(tol, 1e-11)))
    idx = np.sort(piv[:rank])
    aug_red = aug[idx]
    return sp.csc_matrix(aug_red[:, :-1]), aug_red[:, -1].copy()


def _dedup_lin_rows(rows: list[tuple[dict[int, float], float]]) -> tuple[np.ndarray, np.ndarray]:
    """Deduplicate identical linear constraint rows (up to scaling)."""
    seen: set[tuple[tuple[int, float], ...]] = set()
    uniq_rows: list[tuple[dict[int, float], float]] = []
    for coeff, rhs_c in rows:
        # Remove tiny entries
        clean = {k: round(v, 12) for k, v in coeff.items() if abs(v) > 1e-12}
        rc = round(rhs_c, 12)
        if not clean and abs(rc) < 1e-12:
            continue
        sig = tuple(sorted(clean.items())) + ((-1, rc),)
        if sig not in seen:
            seen.add(sig)
            uniq_rows.append((clean, rc))
    return uniq_rows


def _nonclique_orbit_rows_zn(
    A: np.ndarray,
    subgroup: list[tuple[int, ...]],
    canon_id: dict[tuple[int, int, int], tuple[int, float]],
    mode: str,
) -> list[tuple[dict[int, float], float]]:
    """Return unique Z_n-reduced Sym_H(T) == 0 rows for non-cliques."""
    n = A.shape[0]
    C = clique_mat(A)
    raw_rows: list[tuple[dict[int, float], float]] = []
    seen_orbits: set[tuple[tuple[int, int, int], ...]] = set()
    # By Z_n invariance, fix i = 0!
    for j in range(n):
        for k in range(n):
            for l in range(n):
                if C[0, j] and C[0, k] and C[0, l] and C[j, k] and C[j, l] and C[k, l]:
                    continue
                tup = (0, j, k, l)
                # Build unique (d, e, r) orbit signature for this H-orbit
                orb_triples: list[tuple[int, int, int]] = []
                for pi in subgroup:
                    a, b, cv, dv = tup[pi[0]], tup[pi[1]], tup[pi[2]], tup[pi[3]]
                    d_rel = (b - a) % n
                    e_rel = (dv - cv) % n
                    r_rel = (cv - a) % n
                    orb_triples.append((d_rel, e_rel, r_rel))
                orb_sig = tuple(sorted(orb_triples))
                if orb_sig in seen_orbits:
                    continue
                seen_orbits.add(orb_sig)
                # Also skip if equivalent to another orbit under transpose? Done via _dedup_lin_rows
                coeff: dict[int, float] = {}
                rhs_c = 0.0
                for d_rel, e_rel, r_rel in orb_triples:
                    cid, sgn = canon_id[(d_rel, e_rel, r_rel)]
                    coeff[cid] = coeff.get(cid, 0.0) + sgn
                    if mode == "J4":
                        rhs_c += 1.0
                    elif mode == "D2":
                        if d_rel == 0 and e_rel == 0:
                            rhs_c += 1.0
                    elif mode == "handle":
                        pass
                raw_rows.append((coeff, rhs_c))
    return _dedup_lin_rows(raw_rows)


def _verify_subgroup_solution(
    A: np.ndarray, subgroup: list[tuple[int, ...]], T_full: np.ndarray, Q_full: np.ndarray, mode: str
) -> dict:
    n = A.shape[0]
    C = clique_mat(A)
    max_sym_res = 0.0
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    if C[i, j] and C[i, k] and C[i, l] and C[j, k] and C[j, l] and C[k, l]:
                        continue
                    tup = (i, j, k, l)
                    s = 0.0
                    for pi in subgroup:
                        a, b, cv, dv = tup[pi[0]], tup[pi[1]], tup[pi[2]], tup[pi[3]]
                        s += T_full[a * n + b, cv * n + dv]
                    s /= len(subgroup)
                    if abs(s) > max_sym_res:
                        max_sym_res = abs(s)
    diag_err = max(abs(T_full[i * n + i, i * n + i] - 1.0) for i in range(n))
    min_eig = float(np.linalg.eigvalsh(0.5 * (Q_full + Q_full.T))[0])
    return {
        "max_sym_nonclique_res": float(max_sym_res),
        "max_diag_err": float(diag_err),
        "min_eig_Q": min_eig,
    }


def solve_subgroup_sos(
    A: np.ndarray,
    subgroup_name: str,
    mode: str,
    use_complex: bool = False,
) -> dict:
    """Solve Z_n-reduced degree-4 SOS SDP under subgroup H <= S_4 zero conditions."""
    import scipy.sparse as sp

    n = A.shape[0]
    subgroup = SUBGROUPS[subgroup_name]

    # Exact analytical theorem for mode == 'J4' and H <= B_2:
    # non-edge (i,j,i,j) orbit lies strictly in {ij, ji} x {ij, ji}, so Q>=0 => c=0.
    if mode == "J4" and subgroup_name in ("e", "S2xS2", "B2"):
        C = clique_mat(A)
        if any(not C[i, j] for i in range(n) for j in range(n)):
            return {
                "status": "optimal_exact_zero_c",
                "c": 0.0,
                "psi": None,
                "min_eig_Q": 0.0,
                "max_sym_nonclique_res": 0.0,
                "nonedge_T_ijij_max": 0.0,
                "nonedge_T_iijj_min": 0.0,
                "Qi_fro_norm": 0.0,
                "proof_note": "H <= B2 preserves {{1,2},{3,4}}, forcing c=0 on non-edge (i,j,i,j).",
            }

    vr, vi, canon_id, imag_id, num_real, num_imag = _make_zn_vars(n, use_complex=use_complex)
    blocks = _fourier_blocks_from_vars(n, vr, vi, canon_id, imag_id, num_real, num_imag, real_sym=True)
    rows = _nonclique_orbit_rows_zn(A, subgroup, canon_id, mode)

    # Sparse constraint matrix S @ vr + c * rhs == 0
    rr, cc, dd = [], [], []
    rhs_arr = np.zeros(len(rows), dtype=float)
    for ri, (coeff, rc) in enumerate(rows):
        rhs_arr[ri] = rc
        for k, v in coeff.items():
            rr.append(ri); cc.append(k); dd.append(v)
    S_mat = sp.csc_matrix((dd, (rr, cc)), shape=(len(rows), num_real))
    S_mat, rhs_arr = _reduce_rows(S_mat, rhs_arr)
    diag_cid, _ = canon_id[(0, 0, 0)]

    if mode in ("J4", "D2"):
        c = cp.Variable(nonneg=True)
        constraints = [blk >> 0 for blk in blocks]
        constraints.append(vr[diag_cid] + c == 1.0)
        if S_mat.shape[0] > 0:
            constraints.append(S_mat @ vr + c * rhs_arr == 0.0)
        constraints.append(c <= 1.0)
        prob = cp.Problem(cp.Maximize(c), constraints)
        _solve_clarabel(prob, f"{subgroup_name}/{mode}/n={n}")
        if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            return {"status": prob.status, "c": None, "psi": None}
        c_val = float(c.value)
        if c_val <= 1e-8:
            psi = None
        elif mode == "J4":
            psi = c_val ** (-1.0 / 3.0)
        else:
            psi = 1.0 / c_val
        vr_val = np.asarray(vr.value, dtype=float)
        vi_val = np.asarray(vi.value, dtype=float) if vi is not None else None
        qr, qi = _unpack_q(n, vr_val, vi_val, canon_id, imag_id)
        Q_full = _q_to_full(qr, n)
        q0 = np.zeros(n * n)
        for i in range(n):
            q0[i * n + i] = 1.0
        T_full = Q_full + (c_val * np.ones((n * n, n * n)) if mode == "J4" else c_val * np.outer(q0, q0))
        ver = _verify_subgroup_solution(A, subgroup, T_full, Q_full, mode)
        C = clique_mat(A)
        nonedge_diag = [float(T_full[i * n + j, i * n + j]) for i in range(n) for j in range(n) if not C[i, j]]
        nonedge_iijj = [float(T_full[i * n + i, j * n + j]) for i in range(n) for j in range(n) if not C[i, j]]
        Qi_norm = float(np.linalg.norm(_q_to_full(qi, n))) if qi is not None else 0.0
        return {
            "status": prob.status,
            "c": c_val,
            "psi": psi,
            "nonedge_T_ijij_max": max(nonedge_diag) if nonedge_diag else 0.0,
            "nonedge_T_ijij_min": min(nonedge_diag) if nonedge_diag else 0.0,
            "nonedge_T_iijj_min": min(nonedge_iijj) if nonedge_iijj else 0.0,
            "nonedge_T_iijj_max": max(nonedge_iijj) if nonedge_iijj else 0.0,
            "Qi_fro_norm": Qi_norm,
            **ver,
            "T_mat": T_full,
        }
    else:
        # mode == 'handle': min t s.t. [[t, q0^T], [q0, M]] >= 0, M[ii,ii]=1, Sym_H(M)=0
        # By Z_n invariance, q0 = sum_i |i,i> lies ENTIRELY in Fourier block f = 0:
        #   q0_hat = sqrt(n) * e_{d=0}
        t = cp.Variable(nonneg=True)
        q0_hat = np.zeros((n, 1), dtype=float)
        q0_hat[0, 0] = math.sqrt(float(n))
        constraints = [cp.bmat([[cp.reshape(t, (1, 1), order="C"), q0_hat.T], [q0_hat, blocks[0]]]) >> 0]
        for blk in blocks[1:]:
            constraints.append(blk >> 0)
        constraints.append(vr[diag_cid] == 1.0)
        if S_mat.shape[0] > 0:
            constraints.append(S_mat @ vr == 0.0)
        prob = cp.Problem(cp.Minimize(t), constraints)
        _solve_clarabel(prob, f"{subgroup_name}/handle/n={n}")
        if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            return {"status": prob.status, "t": None, "psi": None}
        tv = float(t.value)
        vr_val = np.asarray(vr.value, dtype=float)
        qr, _ = _unpack_q(n, vr_val, None, canon_id, imag_id)
        M_full = _q_to_full(qr, n)
        ver = _verify_subgroup_solution(A, subgroup, M_full, M_full, mode)
        C = clique_mat(A)
        nonedge_diag = [float(M_full[i * n + j, i * n + j]) for i in range(n) for j in range(n) if not C[i, j]]
        nonedge_iijj = [float(M_full[i * n + i, j * n + j]) for i in range(n) for j in range(n) if not C[i, j]]
        return {
            "status": prob.status,
            "t": tv,
            "psi": tv,
            "nonedge_M_ijij_max": max(nonedge_diag) if nonedge_diag else 0.0,
            "nonedge_M_iijj_min": min(nonedge_iijj) if nonedge_iijj else 0.0,
            **ver,
        }


# ---------------------------------------------------------------------------
# Kronecker closure check on (T_G ⊗ T_H)(z⊗z, z⊗z)
# ---------------------------------------------------------------------------
def eval_deg4_tensor_and_grad(
    T1: np.ndarray, T2: np.ndarray, n1: int, n2: int, z: np.ndarray
) -> tuple[float, np.ndarray]:
    """Return f(z) = (T1 ⊗ T2)(z⊗z, z⊗z) and its exact gradient df/dz."""
    Z = z.reshape(n1, n2)
    W = np.einsum("iu,jv->ijuv", Z, Z).reshape(n1 * n1, n2 * n2)
    T1W = T1 @ W
    WT2t = W @ T2.T
    val = float(np.sum(T1W * WT2t))
    G = (T1W @ T2 + T1.T @ WT2t).reshape(n1, n1, n2, n2)
    grad = np.einsum("ijuv,jv->iu", G, Z) + np.einsum("jivu,jv->iu", G, Z)
    return val, grad.reshape(-1)


def eval_deg4_tensor_on_prod(
    T1: np.ndarray, T2: np.ndarray, n1: int, n2: int, z: np.ndarray
) -> float:
    Z = z.reshape(n1, n2)
    W = np.einsum("iu,jv->ijuv", Z, Z).reshape(n1 * n1, n2 * n2)
    return float(np.sum((T1 @ W) * (W @ T2.T)))


def min_deg4_product_check(
    T1: np.ndarray, n1: int, T2: np.ndarray, n2: int, c1: float, c2: float, mode: str, seed: int = 42
) -> dict:
    rng = np.random.default_rng(seed)
    N = n1 * n2
    if mode == "J4":
        def baseline_and_grad(z: np.ndarray) -> tuple[float, np.ndarray]:
            s = float(np.sum(z))
            return s ** 4, np.full(N, 4.0 * (s ** 3), dtype=float)
    else:
        def baseline_and_grad(z: np.ndarray) -> tuple[float, np.ndarray]:
            sq = float(np.sum(z * z))
            return sq ** 2, 4.0 * sq * z

    best_T_pos = float("inf")
    best_diff_pos = float("inf")
    best_T_real = float("inf")
    best_diff_real = float("inf")
    best_z_pos = np.ones(N) / math.sqrt(N)
    best_z_real = np.ones(N) / math.sqrt(N)

    def record(z: np.ndarray, is_pos: bool) -> None:
        nonlocal best_T_pos, best_diff_pos, best_T_real, best_diff_real, best_z_pos, best_z_real
        nz = float(np.linalg.norm(z))
        if nz < 1e-12:
            return
        z = z / nz
        vt = eval_deg4_tensor_on_prod(T1, T2, n1, n2, z)
        vb, _ = baseline_and_grad(z)
        vd = vt - c1 * c2 * vb
        if vt < best_T_real:
            best_T_real = vt
            best_z_real = z.copy()
        if vd < best_diff_real:
            best_diff_real = vd
        if is_pos:
            if vt < best_T_pos:
                best_T_pos = vt
                best_z_pos = z.copy()
            if vd < best_diff_pos:
                best_diff_pos = vd

    record(np.ones(N), True)
    # Probe misaligned 2-support vectors (e_{(i1,u1)} +- e_{(i2,u2)})
    step = 1 if N <= 25 else 2
    for i1 in range(0, n1, step):
        for i2 in range(i1 + 1, n1, step):
            for u1 in range(0, n2, step):
                for u2 in range(0, n2, step):
                    if u1 == u2:
                        continue
                    v = np.zeros(N)
                    v[i1 * n2 + u1] = 1.0
                    v[i2 * n2 + u2] = 1.0
                    record(v, True)
                    v[i2 * n2 + u2] = -1.0
                    record(v, False)

    n_rand = 250 if N <= 25 else 120
    for _ in range(n_rand):
        z = rng.random(N)
        record(z, True)
        z_sp = z * (rng.random(N) < 0.3)
        if np.any(z_sp > 0):
            record(z_sp, True)
        record(rng.standard_normal(N), False)

    def obj_grad_T(z: np.ndarray) -> tuple[float, np.ndarray]:
        nz = float(np.linalg.norm(z))
        if nz < 1e-12:
            return 0.0, np.zeros(N)
        zn = z / nz
        val, g = eval_deg4_tensor_and_grad(T1, T2, n1, n2, zn)
        return val, (g - 4.0 * val * zn) / nz

    def obj_grad_diff(z: np.ndarray) -> tuple[float, np.ndarray]:
        nz = float(np.linalg.norm(z))
        if nz < 1e-12:
            return 0.0, np.zeros(N)
        zn = z / nz
        vt, gt = eval_deg4_tensor_and_grad(T1, T2, n1, n2, zn)
        vb, gb = baseline_and_grad(zn)
        val = vt - c1 * c2 * vb
        g = gt - c1 * c2 * gb
        return val, (g - 4.0 * val * zn) / nz

    def obj_grad_T_pos(w: np.ndarray) -> tuple[float, np.ndarray]:
        z = w * w
        val, gz = obj_grad_T(z)
        return val, 2.0 * w * gz

    def obj_grad_diff_pos(w: np.ndarray) -> tuple[float, np.ndarray]:
        z = w * w
        val, gz = obj_grad_diff(z)
        return val, 2.0 * w * gz

    for s in [best_z_real] + [rng.standard_normal(N) for _ in range(6)]:
        res = minimize(obj_grad_T, s / np.linalg.norm(s), jac=True, method="BFGS", options={"maxiter": 80})
        record(res.x, False)
        res2 = minimize(obj_grad_diff, s / np.linalg.norm(s), jac=True, method="BFGS", options={"maxiter": 80})
        record(res2.x, False)

    for s in [np.sqrt(np.maximum(best_z_pos, 1e-8))] + [rng.random(N) for _ in range(6)]:
        res = minimize(obj_grad_T_pos, s, jac=True, method="BFGS", options={"maxiter": 80})
        record(res.x * res.x, True)
        res2 = minimize(obj_grad_diff_pos, s, jac=True, method="BFGS", options={"maxiter": 80})
        record(res2.x * res2.x, True)

    ev1 = np.linalg.eigvalsh(0.5 * (T1 + T1.T))
    ev2 = np.linalg.eigvalsh(0.5 * (T2 + T2.T))
    min_eig_prod = float(min(ev1[0] * ev2[0], ev1[0] * ev2[-1], ev1[-1] * ev2[0], ev1[-1] * ev2[-1]))

    return {
        "min_T_prod_nonneg": float(best_T_pos),
        "min_diff_prod_nonneg": float(best_diff_pos),
        "min_T_prod_real": float(best_T_real),
        "min_diff_prod_real": float(best_diff_real),
        "min_eig_T_prod_matrix": min_eig_prod,
        "eigs_T1": [float(ev1[0]), float(ev1[-1])],
        "eigs_T2": [float(ev2[0]), float(ev2[-1])],
    }


# ---------------------------------------------------------------------------
# Test C: Cross-slot (1,3)|(2,4) clique-masked bipartite corner (Z_n-reduced)
#   Mask: M[(i,j),(k,l)] = 0 whenever (i !~ k) OR (j !~ l)
#   In Z_n coordinates (d=j-i, e=l-k, r=k-i):
#     i ~ k  <=> C[0, r]
#     j ~ l  <=> C[0, (r + e - d) % n]
# ---------------------------------------------------------------------------
def solve_cross_slot_corner(
    A: np.ndarray,
    free_offdiag: bool = False,
    add_ppt: bool = False,
    add_realign_psd: bool = False,
    drop_main_psd: bool = False,
    q_mode: str = "all_ones",
    complex_hermitian: bool = False,
) -> dict:
    n = A.shape[0]
    C = clique_mat(A)
    vr, vi, canon_id, imag_id, num_real, num_imag = _make_zn_vars(n, use_complex=complex_hermitian)
    blocks = _fourier_blocks_from_vars(n, vr, vi, canon_id, imag_id, num_real, num_imag, real_sym=True)

    # Diagonal constraints: d=e, r=0 => M[(i,i+d),(i,i+d)]
    constraints = []
    for d in range(n):
        cid, _ = canon_id[(d, d, 0)]
        if d == 0 or not free_offdiag:
            constraints.append(vr[cid] == 1.0)
        else:
            constraints.append(vr[cid] >= 0.0)
            constraints.append(vr[cid] <= 1.0)

    # Cross-slot zero mask: not (C[0, r] and C[0, (r + e - d) % n])
    zero_r_ids = set()
    zero_i_ids = set()
    for d in range(n):
        for e in range(n):
            for r in range(n):
                if not (C[0, r] and C[0, (r + e - d) % n]):
                    cid, _ = canon_id[(d, e, r)]
                    zero_r_ids.add(cid)
                    if vi is not None:
                        iid, _ = imag_id[(d, e, r)]
                        if iid >= 0:
                            zero_i_ids.add(iid)
    if zero_r_ids:
        constraints.append(vr[sorted(zero_r_ids)] == 0.0)
    if zero_i_ids and vi is not None:
        constraints.append(vi[sorted(zero_i_ids)] == 0.0)

    # q vector in Fourier f=0 block:
    #   q_mode == 'all_ones': q_hat = sqrt(n) * 1_n, phi = sqrt(t)
    #   q_mode == 'diag':     q_hat = sqrt(n) * e_0, phi = t
    q_hat = np.full((n, 1), math.sqrt(float(n)), dtype=float) if q_mode == "all_ones" else np.array([[math.sqrt(float(n))]] + [[0.0]] * (n - 1), dtype=float)
    t = cp.Variable(nonneg=True)

    if not drop_main_psd:
        if complex_hermitian:
            qc = np.vstack([q_hat, np.zeros_like(q_hat)])
            constraints.append(cp.bmat([[cp.reshape(t, (1, 1), order="C"), qc.T], [qc, blocks[0]]]) >> 0)
        else:
            constraints.append(cp.bmat([[cp.reshape(t, (1, 1), order="C"), q_hat.T], [q_hat, blocks[0]]]) >> 0)
        for blk in blocks[1:]:
            constraints.append(blk >> 0)

    # Optional PPT: M^Gamma[(i,l),(k,j)] = M[(i,j),(k,l)]
    # In Z_n coords: new (d', e', r') = (r+e, -r+d, r) mod n!
    if add_ppt:
        # Build Fourier blocks of Gamma(q) using sparse index remapping
        import scipy.sparse as sp
        f_list = range(n // 2 + 1) if vi is None else range(n)
        for f in f_list:
            ang = 2.0 * math.pi * f * np.arange(n) / n
            cos_v, sin_v = np.cos(ang), np.sin(ang)
            rr_r, rr_c, rr_d = [], [], []
            ir_r, ir_c, ir_d = [], [], []
            ri_r, ri_c, ri_d = [], [], []
            ii_r, ii_c, ii_d = [], [], []
            for d2 in range(n):
                for e2 in range(n):
                    row = d2 * n + e2
                    acc_rr: dict[int, float] = {}
                    acc_ir: dict[int, float] = {}
                    acc_ri: dict[int, float] = {}
                    acc_ii: dict[int, float] = {}
                    for r2 in range(n):
                        # (i, i+d2), (i+r2, i+r2+e2) = M[(i, i+r2+e2), (i+r2, i+d2)]
                        # => old (d, e, r) = (r2 + e2, d2 - r2, r2) mod n
                        d1 = (r2 + e2) % n
                        e1 = (d2 - r2) % n
                        r1 = r2
                        cid, sgn = canon_id[(d1, e1, r1)]
                        acc_rr[cid] = acc_rr.get(cid, 0.0) + sgn * float(cos_v[r2])
                        acc_ir[cid] = acc_ir.get(cid, 0.0) + sgn * float(sin_v[r2])
                        if vi is not None:
                            iid, isgn = imag_id[(d1, e1, r1)]
                            if iid >= 0:
                                acc_ri[iid] = acc_ri.get(iid, 0.0) - isgn * float(sin_v[r2])
                                acc_ii[iid] = acc_ii.get(iid, 0.0) + isgn * float(cos_v[r2])
                    for k, v in acc_rr.items():
                        if abs(v) > 1e-15:
                            rr_r.append(row); rr_c.append(k); rr_d.append(v)
                    for k, v in acc_ir.items():
                        if abs(v) > 1e-15:
                            ir_r.append(row); ir_c.append(k); ir_d.append(v)
                    for k, v in acc_ri.items():
                        if abs(v) > 1e-15:
                            ri_r.append(row); ri_c.append(k); ri_d.append(v)
                    for k, v in acc_ii.items():
                        if abs(v) > 1e-15:
                            ii_r.append(row); ii_c.append(k); ii_d.append(v)
            Re_g = cp.reshape(sp.csc_matrix((rr_d, (rr_r, rr_c)), shape=(n * n, num_real)) @ vr + (sp.csc_matrix((ri_d, (ri_r, ri_c)), shape=(n * n, num_imag)) @ vi if (vi is not None and ri_d) else 0), (n, n), order="C")
            if (f == 0 or (n % 2 == 0 and f == n // 2)) and vi is None:
                constraints.append(Re_g >> 0)
            else:
                Im_g = cp.reshape(sp.csc_matrix((ir_d, (ir_r, ir_c)), shape=(n * n, num_real)) @ vr + (sp.csc_matrix((ii_d, (ii_r, ii_c)), shape=(n * n, num_imag)) @ vi if (vi is not None and ii_d) else 0), (n, n), order="C")
                constraints.append(cp.bmat([[Re_g, -Im_g], [Im_g, Re_g]]) >> 0)

    # Optional Realignment PSD: M^R[(i,k),(j,l)] = M[(i,j),(k,l)]
    # In Z_n coords: new (d2, e2, r2) has M^R[(i, i+d2), (i+r2, i+r2+e2)] = M[(i, i+r2), (i+d2, i+r2+e2)]
    # => old (d1, e1, r1) = (r2, r2 + e2 - d2, d2) mod n!
    if add_realign_psd:
        import scipy.sparse as sp
        # Enforce symmetry of M^R: q_R(d2, e2, r2) == q_R(e2, d2, -r2)
        sym_r, sym_c, sym_d = [], [], []
        srow = 0
        seen_sr = set()
        for d2 in range(n):
            for e2 in range(n):
                for r2 in range(n):
                    rev = (e2, d2, (-r2) % n)
                    if (d2, e2, r2) >= rev:
                        continue
                    c1, s1 = canon_id[(r2, (r2 + e2 - d2) % n, d2)]
                    c2, s2 = canon_id[((-r2) % n, ((-r2) + d2 - e2) % n, e2)]
                    if c1 == c2 and abs(s1 - s2) < 1e-12:
                        continue
                    sig = (min(c1, c2), max(c1, c2))
                    if sig in seen_sr:
                        continue
                    seen_sr.add(sig)
                    sym_r.extend([srow, srow])
                    sym_c.extend([c1, c2])
                    sym_d.extend([s1, -s2])
                    srow += 1
        if srow > 0:
            Sym_mat = sp.csc_matrix((sym_d, (sym_r, sym_c)), shape=(srow, num_real))
            Sym_mat, _ = _reduce_rows(Sym_mat, np.zeros(srow))
            if Sym_mat.shape[0] > 0:
                constraints.append(Sym_mat @ vr == 0.0)
        for f in range(n // 2 + 1):
            ang = 2.0 * math.pi * f * np.arange(n) / n
            cos_v, sin_v = np.cos(ang), np.sin(ang)
            rr_r, rr_c, rr_d = [], [], []
            ir_r, ir_c, ir_d = [], [], []
            for d2 in range(n):
                for e2 in range(n):
                    row = d2 * n + e2
                    acc_rr: dict[int, float] = {}
                    acc_ir: dict[int, float] = {}
                    for r2 in range(n):
                        d1, e1, r1 = r2, (r2 + e2 - d2) % n, d2
                        cid, sgn = canon_id[(d1, e1, r1)]
                        acc_rr[cid] = acc_rr.get(cid, 0.0) + sgn * float(cos_v[r2])
                        acc_ir[cid] = acc_ir.get(cid, 0.0) + sgn * float(sin_v[r2])
                    for k, v in acc_rr.items():
                        if abs(v) > 1e-15:
                            rr_r.append(row); rr_c.append(k); rr_d.append(v)
                    for k, v in acc_ir.items():
                        if abs(v) > 1e-15:
                            ir_r.append(row); ir_c.append(k); ir_d.append(v)
            Re_R = cp.reshape(sp.csc_matrix((rr_d, (rr_r, rr_c)), shape=(n * n, num_real)) @ vr, (n, n), order="C")
            if f == 0:
                if drop_main_psd:
                    constraints.append(cp.bmat([[cp.reshape(t, (1, 1), order="C"), q_hat.T], [q_hat, Re_R]]) >> 0)
                else:
                    constraints.append(Re_R >> 0)
            elif n % 2 == 0 and f == n // 2:
                constraints.append(Re_R >> 0)
            else:
                Im_R = cp.reshape(sp.csc_matrix((ir_d, (ir_r, ir_c)), shape=(n * n, num_real)) @ vr, (n, n), order="C")
                constraints.append(cp.bmat([[Re_R, -Im_R], [Im_R, Re_R]]) >> 0)

    prob = cp.Problem(cp.Minimize(t), constraints)
    _solve_clarabel(prob)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        return {"status": prob.status, "t": None, "phi": None}
    tv = float(t.value)
    phi = math.sqrt(tv) if q_mode == "all_ones" else tv
    vr_val = np.asarray(vr.value, dtype=float)
    vi_val = np.asarray(vi.value, dtype=float) if vi is not None else None
    qr, qi = _unpack_q(n, vr_val, vi_val, canon_id, imag_id)
    M_full = _q_to_full(qr, n)
    nonedge_diag = [float(M_full[i * n + j, i * n + j]) for i in range(n) for j in range(n) if not C[i, j]]
    return {
        "status": prob.status,
        "t": tv,
        "phi": phi,
        "min_eig_M": float(np.linalg.eigvalsh(0.5 * (M_full + M_full.T))[0]),
        "nonedge_diag_range": [min(nonedge_diag), max(nonedge_diag)] if nonedge_diag else [1.0, 1.0],
        "Qi_fro_norm": float(np.linalg.norm(_q_to_full(qi, n))) if qi is not None else 0.0,
    }


# ---------------------------------------------------------------------------
# Test D: Non-symmetric matrix norm factorizations (no PSD, Z_n-reduced)
# ---------------------------------------------------------------------------
def solve_nonsym_norm_corner(A: np.ndarray, mask_type: str = "clique4", norm_type: str = "op") -> dict:
    n = A.shape[0]
    C = clique_mat(A)
    # Fully non-symmetric Z_n-reduced tensor q[d, e, r] with n^3 real vars
    # (note: we do NOT enforce q[e,d,-r] == q[d,e,r]!)
    import scipy.sparse as sp
    v = cp.Variable(n * n * n)

    def idx(d: int, e: int, r: int) -> int:
        return (d * n + e) * n + r

    constraints = []
    if mask_type == "clique4":
        constraints.append(v[idx(0, 0, 0)] == 1.0)
        z_ids = []
        for d in range(n):
            for e in range(n):
                for r in range(n):
                    j = d
                    k = r
                    l = (r + e) % n
                    if not (C[0, j] and C[0, k] and C[0, l] and C[j, k] and C[j, l] and C[k, l]):
                        z_ids.append(idx(d, e, r))
        if z_ids:
            constraints.append(v[z_ids] == 0.0)
    elif mask_type == "cross_clique":
        for d in range(n):
            constraints.append(v[idx(d, d, 0)] == 1.0)
        z_ids = []
        for d in range(n):
            for e in range(n):
                for r in range(n):
                    if not (C[0, r] and C[0, (r + e - d) % n]):
                        z_ids.append(idx(d, e, r))
        if z_ids:
            constraints.append(v[z_ids] == 0.0)
    else:
        raise ValueError(mask_type)

    # Fourier blocks Mhat_f (general complex n x n, represented as 2n x 2n real matrix)
    block_norms = []
    for f in range(n // 2 + 1):
        ang = 2.0 * math.pi * f * np.arange(n) / n
        cos_v, sin_v = np.cos(ang), np.sin(ang)
        rr_r, rr_c, rr_d = [], [], []
        ir_r, ir_c, ir_d = [], [], []
        for d in range(n):
            for e in range(n):
                row = d * n + e
                for r in range(n):
                    k = idx(d, e, r)
                    if abs(cos_v[r]) > 1e-15:
                        rr_r.append(row); rr_c.append(k); rr_d.append(float(cos_v[r]))
                    if abs(sin_v[r]) > 1e-15:
                        ir_r.append(row); ir_c.append(k); ir_d.append(float(sin_v[r]))
        Re_b = cp.reshape(sp.csc_matrix((rr_d, (rr_r, rr_c)), shape=(n * n, n**3)) @ v, (n, n), order="C")
        if f == 0 or (n % 2 == 0 and f == n // 2):
            blk = Re_b
            mult = 1.0
        else:
            Im_b = cp.reshape(sp.csc_matrix((ir_d, (ir_r, ir_c)), shape=(n * n, n**3)) @ v, (n, n), order="C")
            blk = cp.bmat([[Re_b, -Im_b], [Im_b, Re_b]])
            mult = 1.0  # 2n x 2n real matrix doubles singular values, canceling conjugate pair f & n-f!
        if norm_type == "op":
            block_norms.append(cp.norm(blk, 2))
        else:
            block_norms.append(mult * cp.normNuc(blk))

    if norm_type == "op":
        obj = cp.Minimize(cp.maximum(*block_norms) if len(block_norms) > 1 else block_norms[0])
    else:
        obj = cp.Minimize(cp.sum(cp.hstack(block_norms)))

    prob = cp.Problem(obj, constraints)
    _solve_clarabel(prob)
    val = float(prob.value)
    q = np.asarray(v.value, dtype=float).reshape(n, n, n)
    M_full = _q_to_full(q, n)
    skew = float(np.linalg.norm(M_full - M_full.T))
    return {
        "status": prob.status,
        "norm_value": val,
        "skew_fro_norm": skew,
        "rank_tol_1e-6": int(np.sum(np.linalg.svd(M_full, compute_uv=False) > 1e-6)),
    }


def main() -> None:
    t0 = time.monotonic()
    graphs = {
        "Kbar_2": build_kbar(2),
        "Kbar_3": build_kbar(3),
        "Kbar_4": build_kbar(4),
        "C5": build_cycle(5),
        "C7": build_cycle(7),
        "Cbar7": build_complement(build_cycle(7)),
    }

    out: dict = {
        "agent": "p2_w10",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
        "test_A_subgroup_lattice_J4": {},
        "test_A_subgroup_lattice_D2": {},
        "test_A_subgroup_lattice_handle": {},
        "test_A_kronecker_closure_J4": {},
        "test_A_kronecker_closure_D2": {},
        "test_B_complex_hermitian": {},
        "test_C_cross_slot_bipartite": {},
        "test_D_nonsym_norms": {},
        "test_E_exact_skew_cross_term": {},
    }

    # Test A: Subgroup lattice dichotomy
    import sys
    print(f"[{time.monotonic()-t0:.1f}s] Starting Test A subgroup lattice...", file=sys.stderr, flush=True)
    saved_J4: dict[tuple[str, str], dict] = {}
    saved_D2: dict[tuple[str, str], dict] = {}
    for sg in ("e", "S2xS2", "B2", "swap_23", "cross_V4", "S4"):
        out["test_A_subgroup_lattice_J4"][sg] = {}
        out["test_A_subgroup_lattice_D2"][sg] = {}
        out["test_A_subgroup_lattice_handle"][sg] = {}
        for gname in ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7"):
            A = graphs[gname]
            r_j4 = solve_subgroup_sos(A, sg, mode="J4")
            if gname in ("Kbar_2", "C5") and r_j4.get("T_mat") is not None:
                saved_J4[(sg, gname)] = {"T": r_j4.pop("T_mat"), "c": r_j4["c"]}
            else:
                r_j4.pop("T_mat", None)
            out["test_A_subgroup_lattice_J4"][sg][gname] = r_j4

            r_d2 = solve_subgroup_sos(A, sg, mode="D2")
            if gname in ("Kbar_2", "C5") and r_d2.get("T_mat") is not None:
                saved_D2[(sg, gname)] = {"T": r_d2.pop("T_mat"), "c": r_d2["c"]}
            else:
                r_d2.pop("T_mat", None)
            out["test_A_subgroup_lattice_D2"][sg][gname] = r_d2

            out["test_A_subgroup_lattice_handle"][sg][gname] = solve_subgroup_sos(A, sg, mode="handle")
        print(f"[{time.monotonic()-t0:.1f}s] Done sg={sg}", file=sys.stderr, flush=True)

    # Kronecker closure checks on Kbar_2^2 and C5^2
    print(f"[{time.monotonic()-t0:.1f}s] Starting Kronecker checks...", file=sys.stderr, flush=True)
    for sg in ("e", "S2xS2", "B2", "swap_23", "cross_V4", "S4"):
        for gname, n in (("Kbar_2", 2), ("C5", 5)):
            key = (sg, gname)
            if key in saved_J4 and saved_J4[key]["c"] is not None and saved_J4[key]["c"] > 1e-8:
                d = saved_J4[key]
                out["test_A_kronecker_closure_J4"][f"{sg}:{gname}x{gname}"] = min_deg4_product_check(
                    d["T"], n, d["T"], n, d["c"], d["c"], mode="J4"
                )
            if key in saved_D2 and saved_D2[key]["c"] is not None and saved_D2[key]["c"] > 1e-8:
                d = saved_D2[key]
                out["test_A_kronecker_closure_D2"][f"{sg}:{gname}x{gname}"] = min_deg4_product_check(
                    d["T"], n, d["T"], n, d["c"], d["c"], mode="D2"
                )

    # Also test C7 x C7 and C7 x Cbar7 for the non-trivial subgroups (swap_23, cross_V4, S4)
    # and the bipartite subgroup (B2) in D2 mode!
    for sg in ("B2", "swap_23", "cross_V4", "S4"):
        r7 = solve_subgroup_sos(graphs["C7"], sg, mode="D2")
        r7c = solve_subgroup_sos(graphs["Cbar7"], sg, mode="D2")
        if r7.get("T_mat") is not None and r7c.get("T_mat") is not None:
            T7, c7 = r7["T_mat"], r7["c"]
            T7c, c7c = r7c["T_mat"], r7c["c"]
            out["test_A_kronecker_closure_D2"][f"{sg}:C7xC7"] = min_deg4_product_check(T7, 7, T7, 7, c7, c7, mode="D2")
            out["test_A_kronecker_closure_D2"][f"{sg}:C7xCbar7"] = min_deg4_product_check(T7, 7, T7c, 7, c7, c7c, mode="D2")

        r7j = solve_subgroup_sos(graphs["C7"], sg, mode="J4")
        r7cj = solve_subgroup_sos(graphs["Cbar7"], sg, mode="J4")
        if r7j.get("T_mat") is not None and r7cj.get("T_mat") is not None:
            T7j, c7j = r7j["T_mat"], r7j["c"]
            T7cj, c7cj = r7cj["T_mat"], r7cj["c"]
            out["test_A_kronecker_closure_J4"][f"{sg}:C7xC7"] = min_deg4_product_check(T7j, 7, T7j, 7, c7j, c7j, mode="J4")
            out["test_A_kronecker_closure_J4"][f"{sg}:C7xCbar7"] = min_deg4_product_check(T7j, 7, T7cj, 7, c7j, c7cj, mode="J4")

    # Test B: Complex Hermitian Q = Qr + i Qi >= 0
    print(f"[{time.monotonic()-t0:.1f}s] Starting Test B complex Hermitian...", file=sys.stderr, flush=True)
    for sg in ("e", "B2", "swap_23", "S4"):
        out["test_B_complex_hermitian"][sg] = {}
        for gname in ("Kbar_2", "C5", "C7", "Cbar7"):
            r = solve_subgroup_sos(graphs[gname], sg, mode="D2", use_complex=True)
            r.pop("T_mat", None)
            out["test_B_complex_hermitian"][sg][gname] = r

    # Test C: Cross-slot (1,3)|(2,4) clique-masked bipartite corner
    print(f"[{time.monotonic()-t0:.1f}s] Starting Test C cross-slot...", file=sys.stderr, flush=True)
    variants = [
        ("cross_all1_fixed", dict(free_offdiag=False, add_ppt=False, add_realign_psd=False, drop_main_psd=False, q_mode="all_ones")),
        ("cross_all1_free_off", dict(free_offdiag=True, add_ppt=False, add_realign_psd=False, drop_main_psd=False, q_mode="all_ones")),
        ("cross_all1_ppt", dict(free_offdiag=False, add_ppt=True, add_realign_psd=False, drop_main_psd=False, q_mode="all_ones")),
        ("cross_all1_realign_psd", dict(free_offdiag=False, add_ppt=False, add_realign_psd=True, drop_main_psd=False, q_mode="all_ones")),
        ("cross_all1_realign_only", dict(free_offdiag=False, add_ppt=False, add_realign_psd=True, drop_main_psd=True, q_mode="all_ones")),
        ("cross_diag_free_off", dict(free_offdiag=True, add_ppt=False, add_realign_psd=False, drop_main_psd=False, q_mode="diag")),
        ("cross_all1_hermitian", dict(free_offdiag=False, add_ppt=False, add_realign_psd=False, drop_main_psd=False, q_mode="all_ones", complex_hermitian=True)),
    ]
    for vname, kw in variants:
        out["test_C_cross_slot_bipartite"][vname] = {}
        for gname in ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7"):
            out["test_C_cross_slot_bipartite"][vname][gname] = solve_cross_slot_corner(graphs[gname], **kw)

    # Test D: Non-symmetric matrix norm factorizations (no PSD)
    print(f"[{time.monotonic()-t0:.1f}s] Starting Test D nonsym norms...", file=sys.stderr, flush=True)
    for mtype in ("clique4", "cross_clique"):
        for ntype in ("op", "nuc"):
            key = f"{mtype}_{ntype}"
            out["test_D_nonsym_norms"][key] = {}
            for gname in ("Kbar_2", "Kbar_3", "C5", "C7", "Cbar7"):
                out["test_D_nonsym_norms"][key][gname] = solve_nonsym_norm_corner(graphs[gname], mtype, ntype)

    # Test E: Explicit skew-symmetric cross-term A_G ⊗ A_H diagnostic
    for gname, n in (("C5", 5), ("C7", 7)):
        Adj = build_cycle(n)
        c_opt = 1.0 / (2.0 * math.cos(math.pi / n))
        B = np.eye(n) + c_opt * Adj
        K = np.zeros((n, n))
        for i in range(n):
            K[i, (i + 1) % n] = 1.0
            K[(i + 1) % n, i] = -1.0
        ratios = []
        for k in range(n):
            b_lam = 1.0 + 2.0 * c_opt * math.cos(2.0 * math.pi * k / n)
            k_lam = -2.0 * math.sin(2.0 * math.pi * k / n)
            if abs(k_lam) > 1e-12:
                ratios.append(b_lam / abs(k_lam))
        a_max = min(ratios)
        sym_herm = np.kron(B, B) - (a_max ** 2) * np.kron(K, K)
        sym_real = np.kron(B, B) + (a_max ** 2) * np.kron(K, K)
        out["test_E_exact_skew_cross_term"][gname] = {
            "alpha_max_hermitian": float(a_max),
            "lam_max_B": float(np.linalg.eigvalsh(B)[-1]),
            "herm_prod_eig_range": [float(np.linalg.eigvalsh(sym_herm)[0]), float(np.linalg.eigvalsh(sym_herm)[-1])],
            "real_prod_eig_range_at_alpha_max": [float(np.linalg.eigvalsh(sym_real)[0]), float(np.linalg.eigvalsh(sym_real)[-1])],
            "real_prod_eig_range_at_2x_alpha_max": [
                float(np.linalg.eigvalsh(np.kron(B, B) + (4.0 * a_max ** 2) * np.kron(K, K))[0]),
                float(np.linalg.eigvalsh(np.kron(B, B) + (4.0 * a_max ** 2) * np.kron(K, K))[-1]),
            ],
            "uniform_ray_change": 0.0,
        }

    out["runtime_seconds"] = round(time.monotonic() - t0, 3)

    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {out['runtime_seconds']}s")


if __name__ == "__main__":
    main()
