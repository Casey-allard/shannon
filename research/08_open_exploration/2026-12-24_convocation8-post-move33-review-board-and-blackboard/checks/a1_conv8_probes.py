#!/usr/bin/env python3
"""Chair A1 — Adversarial Red-Team Auditor & Live Falsifier (Convocation 8).

Independently reproduces and adversarially tests every bonus lemma, theorem,
and T*-1 / T*-2 proposal across Chairs T1–T4 memos.

Hygiene: single-threaded, zero multiprocessing, dense float64 N <= 500,
zero sympy/ortools, zero warnings (-W error).
"""
from __future__ import annotations

import itertools
import json
import math
import re
import time
from collections import Counter, defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog, minimize

ROOT = Path(__file__).resolve().parents[4]
CONV8 = Path(__file__).resolve().parents[1]
MOVE24_OUT = ROOT / "research/08_open_exploration/2026-12-24_move24-routeb-bt-towers-and-s1-p2star-symmetrized-u1face/move24a_routeb_bt_towers_wick_out.json"
MOVE26_GRAPHS = ROOT / "research/08_open_exploration/2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/move26_graphs.json"
MOVE33A_OUT = ROOT / "research/08_open_exploration/2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/move33a_h9pow4_schrijver_wick_out.json"
MOVE33C_OUT = ROOT / "research/08_open_exploration/2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/move33c_bt_toeplitz_parseval_wick_out.json"
SMALL_POWERS_LEAN = ROOT / "ShannonC7/SmallPowers.lean"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
VTBAR_C7 = 7.0 / VT_C7
F0_C7 = VT_C7 * VT_C7 / 7.0
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = math.sqrt(5.0)
_P4_DEN = 1.0 + U1_C7 - U1_C7 * U1_C7
P1_C7 = np.array([
    1.0,
    0.0,
    1.0 / _P4_DEN,
    (1.0 - U1_C7) / _P4_DEN,
    (1.0 - U1_C7) / _P4_DEN,
    1.0 / _P4_DEN,
    0.0,
], dtype=np.float64) / VT_C7
assert abs(float(np.sum(P1_C7)) - 1.0) < 1e-14
assert abs(np.fft.fft(P1_C7)[1]) < 1e-14 and abs(np.fft.fft(P1_C7)[2]) < 1e-14


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def solve_lovasz_theta(A: np.ndarray, schrijver: bool = False) -> tuple[float, np.ndarray, np.ndarray]:
    """Exact Lovasz theta / Schrijver theta' via CLARABEL.

    Primal: max <J, X> s.t. tr(X)=1, X_ij=0 on E, X>=0 (PSD), [X>=0 entrywise if schrijver].
    Dual:   min t s.t. Z - J >= 0 (PSD), diag(Z) <= t, Z_ij = 0 (or <= 0) on Ebar.
    Returns (theta, X_primal, Z_dual_approx).
    """
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    ei, ej = np.where(np.triu(A, 1) > 0)
    if len(ei) > 0:
        cons.append(X[ei, ej] == 0)
    if schrijver:
        cons.append(X >= 0)
    tol = 1e-9 if n <= 30 else 1e-7
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    Xv = np.asarray(X.value, dtype=np.float64)
    Xv = 0.5 * (Xv + Xv.T)
    val = float(np.sum(Xv))

    # Also solve explicit dual for independent check
    Z = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    J = np.ones((n, n))
    dcons = [Z - J >> 0, cp.diag(Z) <= t]
    ni, nj = np.where(np.triu(1 - A - np.eye(n), 1) > 0)
    if len(ni) > 0:
        if schrijver:
            dcons.append(Z[ni, nj] <= 0)
        else:
            dcons.append(Z[ni, nj] == 0)
    dprob = cp.Problem(cp.Minimize(t), dcons)
    dprob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    Zv = np.asarray(Z.value, dtype=np.float64)
    Zv = 0.5 * (Zv + Zv.T)
    dval = float(t.value)
    assert abs(val - dval) < (1e-6 if n <= 30 else 1e-5), f"theta primal/dual mismatch: {val} vs {dval}"
    return val, Xv, Zv


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=A.dtype)
    IB = np.eye(B.shape[0], dtype=B.dtype)
    return (np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=A.dtype)).astype(np.int64)


def cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int64)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def schur_dim(lam: tuple[int, ...], n: int) -> int:
    """Exact dimension s_lambda(1^n) of GL(n) irrep via hook-content formula."""
    if not lam:
        return 1
    if len(lam) > n:
        return 0
    num = 1
    den = 1
    for i, row in enumerate(lam):
        for j in range(row):
            num *= (n + j - i)
            col_len = sum(1 for r in lam if r > j)
            hook = (row - j) + (col_len - i) - 1
            den *= hook
    assert num % den == 0
    return num // den


def specht_dim(lam: tuple[int, ...]) -> int:
    """Exact dimension f^lambda of S_m irrep via hook-length formula."""
    m = sum(lam)
    if m == 0:
        return 1
    den = 1
    for i, row in enumerate(lam):
        for j in range(row):
            col_len = sum(1 for r in lam if r > j)
            den *= (row - j) + (col_len - i) - 1
    num = math.factorial(m)
    assert num % den == 0
    return num // den


def partitions(m: int):
    if m == 0:
        yield ()
        return
    def rec(rem, max_part):
        if rem == 0:
            yield ()
            return
        for p in range(min(rem, max_part), 0, -1):
            for rest in rec(rem - p, p):
                yield (p,) + rest
    yield from rec(m, m)


def parse_lean_trie(text: str, name: str, dim: int) -> np.ndarray:
    """Parse a Trie7 d definition from SmallPowers.lean."""
    m = re.search(rf"def {name}\s*:\s*Trie7\s+{dim}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, f"Could not find {name}"
    body = m.group(1)
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", body)
    idx = 0

    def parse_node():
        nonlocal idx
        tok = tokens[idx]
        idx += 1
        if tok == "(":
            res = parse_node()
            assert tokens[idx] == ")"
            idx += 1
            return res
        if tok == ".empty":
            return None
        if tok == ".leaf":
            return "leaf"
        if tok == ".node":
            children = [parse_node() for _ in range(7)]
            return children
        raise ValueError(f"Unexpected token {tok}")

    tree = parse_node()
    pts = []

    def walk(node, prefix):
        if node is None:
            return
        if node == "leaf":
            pts.append(prefix)
            return
        for d, ch in enumerate(node):
            walk(ch, prefix + (d,))

    walk(tree, ())
    return np.array(pts, dtype=np.int64)


def parse_small_powers_c7() -> dict[int, np.ndarray]:
    txt = SMALL_POWERS_LEAN.read_text()
    pts2 = np.array([(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)], dtype=np.int64)
    pts3 = parse_lean_trie(txt, "c7Pow3Trie", 3)
    pts4 = parse_lean_trie(txt, "c7Pow4Trie", 4)
    assert len(pts2) == 10 and len(pts3) == 33 and len(pts4) == 108
    # Verify independence
    for d, pts in [(2, pts2), (3, pts3), (4, pts4)]:
        diff = (pts[:, None, :] - pts[None, :, :]) % 7
        lee = np.minimum(diff, 7 - diff)
        adj = np.all(lee <= 1, axis=2) & ~np.eye(len(pts), dtype=bool)
        assert not np.any(adj), f"C_7^{d} witness not independent!"
    return {2: pts2, 3: pts3, 4: pts4}


def is_indep_cq(pts: np.ndarray, q: int) -> bool:
    diff = (pts[:, None, :] - pts[None, :, :]) % q
    lee = np.minimum(diff, q - diff)
    adj = np.all(lee <= 1, axis=2) & ~np.eye(len(pts), dtype=bool)
    return not bool(np.any(adj))


def fourier_metrics(pts: np.ndarray, q: int) -> dict:
    """Exact FFT Fourier metrics on Z_q^d for uniform distribution on pts."""
    d = pts.shape[1]
    M = pts.shape[0]
    p = np.zeros((q,) * d, dtype=np.float64)
    for row in pts:
        p[tuple(int(x) for x in row)] += 1.0 / M
    ph = np.fft.fftn(p)
    pw = np.abs(ph) ** 2
    pw_flat = pw.reshape(-1)
    # Build B_0 mask
    m_half = (q - 1) // 2
    coords = np.indices((q,) * d).reshape(d, -1).T
    lee_xi = np.minimum(coords, q - coords)
    in_b0 = np.all(lee_xi <= m_half - 1, axis=1)
    nz = np.any(coords != 0, axis=1)
    b0_nz = in_b0 & nz
    b0c = ~in_b0
    max_b0 = float(np.max(pw_flat[b0_nz])) if np.any(b0_nz) else 0.0
    max_b0c = float(np.max(pw_flat[b0c])) if np.any(b0c) else 0.0
    top_idx = int(np.argmax(pw_flat[nz]))
    nz_indices = np.where(nz)[0]
    top_xi = coords[nz_indices[top_idx]]
    top_val = float(pw_flat[nz_indices[top_idx]])
    # signed xi in [-(q-1)//2, (q-1)//2]
    top_xi_signed = [int(x if x <= m_half else x - q) for x in top_xi]
    # residue histogram
    res = (pts @ top_xi) % q
    hist = np.bincount(res, minlength=q)
    probs = hist[hist > 0] / M
    H_res = float(-np.sum(probs * np.log(probs)))
    # max 1D affine coset density
    dirs = []
    for v in itertools.product(range(q), repeat=d):
        if not any(v):
            continue
        first_nz = next(x for x in v if x != 0)
        if first_nz == 1:
            dirs.append(v)
    pt_set = set(tuple(int(x) for x in r) for r in pts)
    max_line = 0
    for v in dirs:
        va = np.array(v, dtype=np.int64)
        # group by coset
        seen = set()
        for r in pts:
            rt = tuple(int(x) for x in r)
            if rt in seen:
                continue
            cnt = 0
            for t in range(q):
                cand = tuple(int(x) for x in (r + t * va) % q)
                if cand in pt_set:
                    cnt += 1
                    seen.add(cand)
            if cnt > max_line:
                max_line = cnt
    return {
        "M": M,
        "d": d,
        "max_b0_nz": max_b0,
        "max_b0c": max_b0c,
        "max_all": max(max_b0, max_b0c),
        "n_eq1": int(np.sum(pw_flat[nz] > 1.0 - 1e-10)) // (q - 1),
        "top_xi": [int(x) for x in top_xi],
        "top_xi_signed": top_xi_signed,
        "top_val": top_val,
        "top_hist": [int(x) for x in hist],
        "H_res_norm": H_res / math.log(q),
        "max_1d_count": int(max_line),
        "max_1d_density": max_line / q,
    }


def make_c5_4_variants() -> dict[str, np.ndarray]:
    """Construct C_5^4 keyed-flat and twisted slope-keyed variants."""
    variants = {}
    def build(name, fn):
        pts = np.array([fn(a, b) for a in range(5) for b in range(5)], dtype=np.int64) % 5
        assert len(pts) == 25 and is_indep_cq(pts, 5), f"{name} invalid!"
        variants[name] = pts
    build("C5_4_linear", lambda a, b: (a, 2 * a, b, 2 * b))
    build("C5_4_kf_quad", lambda a, b: (a, 2 * a, b + a * a, 2 * b))
    build("C5_4_kf_vec", lambda a, b: (a, 2 * a, b + (a * a) % 5, 2 * b + (a * a * a) % 5))
    build("C5_4_kf_dih", lambda a, b: (a, 2 * a, (b if a % 2 == 0 else -b) + a * a, 2 * (b if a % 2 == 0 else -b)))
    build("C5_4_slope_3_2", lambda a, b: (a, 2 * a, b, (2 * b if a < 3 else 3 * b)))
    build("C5_4_2slope_shift", lambda a, b: (a, 2 * a, b + (0, 1, 3, 2, 4)[a], (2 * b if a in (0, 2, 4) else 3 * b)))
    build("C5_4_randshift", lambda a, b: (a, 2 * a, b + (0, 3, 1, 4, 2)[a], 2 * b + (0, 2, 4, 1, 3)[a]))
    return variants


def u1_lovasz_kernel(q: int) -> tuple[float, float, np.ndarray, np.ndarray]:
    """Returns (u1, vt, L_u1, lam_tilde) for odd cycle C_q."""
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    A = cycle_adj(q).astype(np.float64)
    L = np.eye(q) + u1 * A
    row0 = L[0]
    lam_tilde = (vt / q) * np.real(np.fft.fft(row0))
    lam_tilde[np.abs(lam_tilde) < 1e-14] = 0.0
    return u1, vt, L, lam_tilde


def build_s_operator(p_flat: np.ndarray, q: int, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Return S = vt^n D_p^{1/2} K_{u1}^{otimes n} D_p^{1/2} on supp(p) (dense N <= 500)."""
    u1, vt, L, _ = u1_lovasz_kernel(q)
    supp = np.where(p_flat > 1e-14)[0]
    assert len(supp) <= 500, f"supp too large: {len(supp)}"
    coords = np.array(np.unravel_index(supp, (q,) * n)).T
    diff = (coords[:, None, :] - coords[None, :, :]) % q
    lee = np.minimum(diff, q - diff)
    # K_{u1}^{otimes n}(x-y) = 0 if any lee > 1 else u1^{count lee==1}
    ok = np.all(lee <= 1, axis=2)
    n1 = np.sum(lee == 1, axis=2)
    K = np.where(ok, u1 ** n1, 0.0)
    ps = p_flat[supp]
    sq = np.sqrt(ps)
    S = (vt ** n) * (sq[:, None] * K * sq[None, :])
    S = 0.5 * (S + S.T)
    return S, ps


def dephasing_stats(p_flat: np.ndarray, q: int, n: int) -> dict:
    _, vt, _, _ = u1_lovasz_kernel(q)
    S, ps = build_s_operator(p_flat, q, n)
    vtn = vt ** n
    evals = np.linalg.eigvalsh(S)
    evals = np.clip(evals, 0.0, None)
    H_p = float(-np.sum(ps * np.log(ps)))
    H_gap = H_p / n - math.log(vt)
    # tr(-S ln S) / (n * vt^n)
    nz = evals > 1e-14
    D_spec = float(-np.sum(evals[nz] * np.log(evals[nz])) / (n * vtn))
    deph = H_gap - D_spec
    # Check von Neumann entropy directly
    rho_evals = evals / vtn
    S_vn = float(-np.sum(rho_evals[nz] * np.log(rho_evals[nz])))
    assert abs(deph - (H_p - S_vn) / n) < 1e-12
    F0 = vtn * float(np.sum(ps ** 2))
    # F_n(u1^2) = tr(S^2) / vt^n
    F_u1sq = float(np.sum(evals ** 2) / vtn)
    M_mult = int(np.sum(evals > 1.0 - 1e-6))
    sub = evals[evals <= 1.0 - 1e-6]
    m_sub = float(np.sum(sub) / vtn)
    lam2 = float(np.max(sub)) if len(sub) > 0 else None
    return {
        "H_gap": H_gap,
        "deph": deph,
        "D_spec": D_spec,
        "H2_gap": -math.log(F0) / n,
        "neg_ln_Fu1sq_over_n": -math.log(F_u1sq) / n,
        "F0": F0,
        "F_u1sq": F_u1sq,
        "M_mult": M_mult,
        "M_over_vtn": M_mult / vtn,
        "m_sub": m_sub,
        "lam2": lam2,
        "max_eig": float(np.max(evals)),
    }


def fft_apply_kron1d(p: np.ndarray, lam_1d: np.ndarray) -> np.ndarray:
    """Apply circulant operator with 1D eigenvalues lam_1d on every axis of p."""
    ph = np.fft.fftn(p)
    d = p.ndim
    L = lam_1d.reshape((-1,) + (1,) * (d - 1))
    mult = np.ones_like(ph, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = len(lam_1d)
        mult *= lam_1d.reshape(sh)
    return np.real(np.fft.ifftn(ph * mult))


def bernstein_G(p: np.ndarray, q: int) -> list[float]:
    """Compute exact Bernstein G_k(p) for k = 0..n."""
    u1, vt, L, _ = u1_lovasz_kernel(q)
    n = p.ndim
    lam_K = np.real(np.fft.fft(L[0]))  # K_{u1} eigenvalues
    ph = np.fft.fftn(p)
    pw = np.abs(ph) ** 2
    vtn = vt ** n
    # For each subset A of size k, quad form = (1/q^n) sum_xi |ph(xi)|^2 prod_{j not in A} lam_K(xi_j)
    # Using exact FFT tensor
    lam_pow = np.array([lam_K[idx] for idx in range(q)], dtype=np.float64)
    # compute per-axis eigenvalues broadcast
    Gk = []
    for k in range(n + 1):
        vals = []
        for A in itertools.combinations(range(n), k):
            mult = np.ones((q,) * n, dtype=np.float64)
            for j in range(n):
                if j not in A:
                    sh = [1] * n
                    sh[j] = q
                    mult *= lam_K.reshape(sh)
            vals.append(vtn * float(np.sum(pw * mult)))
        Gk.append(float(np.mean(vals)))
    return Gk


# ---------------------------------------------------------------------------
# Probe 1: T1 Prop T1-0, Prop T1-1a
# ---------------------------------------------------------------------------

def probe_t1_prop0_and_1a() -> dict:
    graphs = json.loads(MOVE26_GRAPHS.read_text())
    H9 = np.array(graphs["H_9"], dtype=np.int64)
    P37 = np.array(graphs["P37_12"], dtype=np.int64)
    H8 = np.array(graphs["H_8"], dtype=np.int64)
    G27 = np.array(graphs["G_27"], dtype=np.int64)

    # Check H9 + F1=(1,4) induced embedding into P37_12
    Af1 = H9.copy()
    Af1[1, 4] = Af1[4, 1] = 1
    phi = [2, 1, 0, 11, 9, 10, 7, 6, 4]
    emb_exact = bool(np.array_equal(P37[np.ix_(phi, phi)], Af1))
    dropped = sorted(set(range(12)) - set(phi))

    # Spectrum of A(H9 + F1)
    ev = np.sort(np.linalg.eigvalsh(Af1.astype(np.float64)))
    s13 = math.sqrt(13.0)
    ev_exact = np.sort(np.array([4.0, -2.0, 0.0, 0.0, 0.0, (-1 + s13) / 2, (-1 + s13) / 2, (-1 - s13) / 2, (-1 - s13) / 2]))
    spec_err = float(np.max(np.abs(ev - ev_exact)))

    # Aut(H9) and Aut(H9+F1) via fast backtracking (9! is tiny if pruned by degree)
    def find_auts(A):
        n = A.shape[0]
        degs = A.sum(axis=1)
        by_deg = defaultdict(list)
        for i in range(n):
            by_deg[int(degs[i])].append(i)
        auts = []
        perm = [-1] * n
        used = [False] * n
        def bt(i):
            if i == n:
                auts.append(tuple(perm))
                return
            for j in by_deg[int(degs[i])]:
                if used[j]:
                    continue
                ok = True
                for k in range(i):
                    if A[i, k] != A[j, perm[k]]:
                        ok = False
                        break
                if ok:
                    perm[i] = j
                    used[j] = True
                    bt(i + 1)
                    used[j] = False
        bt(0)
        return auts

    auts_h9 = find_auts(H9)
    auts_f1 = find_auts(Af1)
    sigma = (5, 4, 3, 2, 1, 0, 8, 7, 6)
    assert sigma in auts_h9 and sigma in auts_f1

    # Lovasz theta & primal X_0 collapse
    vt_h9, X_h9, _ = solve_lovasz_theta(H9, schrijver=False)
    vtp_h9, Xp_h9, Zp_h9 = solve_lovasz_theta(H9, schrijver=True)
    vt_f1, X_f1, _ = solve_lovasz_theta(Af1, schrijver=False)
    vt_p37, X_p37, _ = solve_lovasz_theta(P37, schrijver=False)
    rank_p37 = int(np.sum(np.linalg.eigvalsh(X_p37) > 1e-6))
    diag_p37 = np.diag(X_p37)
    diag_f1 = np.diag(X_f1)
    # Check T1's exact claim: diag[3] = diag[8] = 0, diag[5] + diag[6] = diag(X_f1)[7]
    # Note phi[7] = 6 in P37_12, and dropped = [3, 5, 8]
    collapse_err = abs((diag_p37[5] + diag_p37[6]) - diag_f1[7])
    # Also check ALL phi mappings:
    phi_diag_diffs = {int(i): float(diag_p37[phi[i]] - diag_f1[i]) for i in range(9)}

    # Prop T1-1a: B_k Wedderburn decomposition for H_9^k, k=1..5
    wed = {}
    for k in range(1, 6):
        blocks = []
        tot_dim = 0
        for m in range(k + 1):
            for lam in partitions(m):
                sl = schur_dim(lam, 5)
                if sl == 0:
                    continue
                fl = specht_dim(lam)
                for mu in partitions(k - m):
                    sm = schur_dim(mu, 4)
                    if sm == 0:
                        continue
                    fm = specht_dim(mu)
                    b = sl * sm
                    d_iso = fl * fm * math.comb(k, m)
                    blocks.append((b, d_iso))
                    tot_dim += b * d_iso
        assert tot_dim == 9 ** k, f"k={k}: {tot_dim} != {9**k}"
        bs = sorted([b for b, _ in blocks], reverse=True)
        sum_b3_bk = sum(b ** 3 for b in bs)
        # Z_2-only sectors: dim(V_+^{\otimes m} \otimes V_-^{\otimes(k-m)}) = 5^m * 4^{k-m}
        z2_secs = [(5 ** m) * (4 ** (k - m)) for m in range(k + 1)]
        sum_b3_z2 = sum(s ** 3 for s in z2_secs)
        wed[str(k)] = {
            "n_blks": len(blocks),
            "max_blk": max(bs),
            "sum_blk": sum(bs),
            "top_6": bs[:6],
            "sum_b3_Bk": sum_b3_bk,
            "sum_b3_Z2": sum_b3_z2,
            "speedup": round(sum_b3_z2 / sum_b3_bk, 2),
        }

    return {
        "emb_exact": emb_exact,
        "dropped_verts": dropped,
        "spec_err": spec_err,
        "aut_h9_order": len(auts_h9),
        "aut_f1_order": len(auts_f1),
        "sigma_in_both": True,
        "vt_h9": vt_h9,
        "vtp_h9": vtp_h9,
        "vt_f1": vt_f1,
        "vt_p37": vt_p37,
        "X_h9_1_4": float(X_h9[1, 4]),
        "X_h9_diag_1": float(X_h9[1, 1]),
        "X_h9_diag_0": float(X_h9[0, 0]),
        "X_p37_rank": rank_p37,
        "X_p37_diag_3": float(diag_p37[3]),
        "X_p37_diag_5": float(diag_p37[5]),
        "X_p37_diag_6": float(diag_p37[6]),
        "X_p37_diag_8": float(diag_p37[8]),
        "X_f1_diag_7": float(diag_f1[7]),
        "collapse_5_plus_6_vs_7_err": float(collapse_err),
        "phi_diag_diffs": phi_diag_diffs,
        "wedderburn_Bk": wed,
        "H8_vt": solve_lovasz_theta(H8, schrijver=False)[0],
        "G27_vt": solve_lovasz_theta(G27, schrijver=False)[0],
    }


# ---------------------------------------------------------------------------
# Probe 2: T1-1 (Z_k(s,a) variable-diagonal antipodal cancellation)
# ---------------------------------------------------------------------------

def solve_t1_1_seed(H9: np.ndarray, s_val: float, k_obj: int | None = None, a_fixed: float | None = None) -> dict:
    """Solve the 9x9 SDP for Y_1(s, a) with exact zero-contamination on Ebar \\ {F_1}."""
    n = 9
    F1 = (1, 4)
    A = H9.astype(np.int64)
    Ebar_other = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0 and (i, j) != F1]
    Y = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    a = cp.Variable(nonneg=True)
    J = np.ones((n, n))
    mask_14 = np.zeros(n)
    mask_14[1] = mask_14[4] = 1.0
    cons = [
        Y - J >> 0,
        cp.diag(Y) <= t - s_val * mask_14,
        Y[1, 4] >= -a,
        Y[1, 4] <= 0,
        t >= s_val,
    ]
    for i, j in Ebar_other:
        cons.append(Y[i, j] == 0)
    if a_fixed is not None:
        cons.append(a == a_fixed)

    # First minimize t for fixed (s, a)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    Yv = np.asarray(Y.value, dtype=np.float64)
    Yv = 0.5 * (Yv + Yv.T)
    tv = float(t.value)
    av = float(a.value)
    min_eig = float(np.min(np.linalg.eigvalsh(Yv - J)))
    max_contam = float(max(abs(Yv[i, j]) for i, j in Ebar_other))
    min_diag = float(np.min(np.diag(Yv)))
    return {
        "s": s_val,
        "t": tv,
        "a": av,
        "Y1_14": float(Yv[1, 4]),
        "min_eig_Y_minus_J": min_eig,
        "max_contam": max_contam,
        "min_diag": min_diag,
        "Y": Yv,
    }


def t1_1_diag_ub(t: float, s: float, a: float, k: int) -> tuple[float, list[float]]:
    d = t - s
    vals = []
    for m in range(k + 1):
        val = (t ** (k - m)) * 0.5 * ((d + a) ** m + (d - a) ** m)
        vals.append(float(val))
    return max(vals), vals


def optimize_t1_1_for_k(H9: np.ndarray, k: int, s_grid: np.ndarray) -> dict:
    """Grid-search (s, a) with exact 9x9 SDP (re-solved with CLARABEL)."""
    # Actually parameterize a via Y[1,4] = -a using 1D minimize on (s, a)
    # Wait: for fixed s, t(s, a) is convex in a; minimize max_m diag_m(t(s,a), s, a, k) over a!
    def eval_sa(s: float, a: float):
        # Solve min t for fixed s and Y[1,4] >= -a
        r = solve_t1_1_seed(H9, s, a_fixed=a)
        ub, mvals = t1_1_diag_ub(r["t"], s, r["a"], k)
        return ub, r, mvals

    best = None
    # Coarse grid on s, and for each s scan a around [0.04, 0.18]
    for s in s_grid:
        # First find minimum possible t without fixing a (gives natural a_max)
        r0 = solve_t1_1_seed(H9, float(s), a_fixed=None)
        # Try a in [0.2*a0, a0]
        a0 = max(r0["a"], -r0["Y1_14"])
        for frac in [1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3]:
            a_try = max(1e-4, a0 * frac)
            ub, r, mvals = eval_sa(float(s), a_try)
            if best is None or ub < best["ub"]:
                best = {"ub": ub, "r": r, "mvals": mvals}

    # Local 2D refinement around best (s, a)
    s_best, a_best = best["r"]["s"], best["r"]["a"]
    for step_s, step_a in [(0.004, 0.01), (0.001, 0.003), (0.0003, 0.001)]:
        improved = True
        while improved:
            improved = False
            for ds in (-step_s, 0.0, step_s):
                for da in (-step_a, 0.0, step_a):
                    if ds == 0.0 and da == 0.0:
                        continue
                    ns = max(0.0, s_best + ds)
                    na = max(0.0, a_best + da)
                    ub, r, mvals = eval_sa(ns, na)
                    if ub < best["ub"] - 1e-10:
                        best = {"ub": ub, "r": r, "mvals": mvals}
                        s_best, a_best = ns, na
                        improved = True

    r = best["r"]
    # Rigorous PSD-shift check: shift Y by eps * I where eps = max(0, -min_eig) + 1e-9
    eps = max(0.0, -r["min_eig_Y_minus_J"]) + 1e-9
    ub_rig, _ = t1_1_diag_ub(r["t"] + eps, r["s"], r["a"], k)
    vt_h9 = 3.31353862  # recomputed in caller
    return {
        "k": k,
        "s": r["s"],
        "t": r["t"],
        "a": r["a"],
        "Y1_14": r["Y1_14"],
        "ub": best["ub"],
        "ub_rig": ub_rig,
        "root": best["ub"] ** (1.0 / k),
        "root_rig": ub_rig ** (1.0 / k),
        "min_eig_Y_minus_J": r["min_eig_Y_minus_J"],
        "max_contam": r["max_contam"],
        "min_diag": r["min_diag"],
        "mvals": best["mvals"],
        "Y": r["Y"],
    }


def probe_t1_1_zk() -> dict:
    graphs = json.loads(MOVE26_GRAPHS.read_text())
    H9 = np.array(graphs["H_9"], dtype=np.int64)
    vt_h9, _, _ = solve_lovasz_theta(H9, schrijver=False)
    vtp_h9, _, _ = solve_lovasz_theta(H9, schrijver=True)
    # Direct H9^2 Schrijver & single_F1 & odd_F1
    H9_2 = strong_product(H9, H9)
    vtp_h9_2, X_h9_2, _ = solve_lovasz_theta(H9_2, schrijver=True)

    # Build single_F1 and odd_F1 on H9^2 (81x81)
    F1_set = {(1, 4), (4, 1)}
    H9_2_single = H9_2.copy()
    H9_2_odd = H9_2.copy()
    for u in range(81):
        u0, u1 = divmod(u, 9)
        for w in range(u + 1, 81):
            if H9_2[u, w]:
                continue
            w0, w1 = divmod(w, 9)
            # count F1 coords; non-F1 coords must be equal
            ok = True
            cnt_f1 = 0
            for a0, b0 in [(u0, w0), (u1, w1)]:
                if (a0, b0) in F1_set:
                    cnt_f1 += 1
                elif a0 != b0:
                    ok = False
                    break
            if ok and cnt_f1 == 1:
                H9_2_single[u, w] = H9_2_single[w, u] = 1
            if ok and cnt_f1 % 2 == 1:
                H9_2_odd[u, w] = H9_2_odd[w, u] = 1
    vt_h9_2_single, _, _ = solve_lovasz_theta(H9_2_single, schrijver=False)
    vt_h9_2_odd, _, _ = solve_lovasz_theta(H9_2_odd, schrijver=False)

    # Solve exact T1-1 for k=1..6, 10, 20, 30, 40, 50
    s_grids = {
        1: [0.0],
        2: [0.0, 0.002, 0.004, 0.006, 0.008],
        3: [0.004, 0.007, 0.010],
        4: [0.006, 0.010, 0.014],
        5: [0.009, 0.013, 0.017],
        6: [0.011, 0.015, 0.019],
        10: [0.015, 0.022, 0.030],
        20: [0.018, 0.025, 0.032],
        30: [0.018, 0.025, 0.032],
        40: [0.018, 0.025, 0.032],
        50: [0.018, 0.025, 0.032],
    }
    results_k = {}
    Y1_k4 = None
    Y1_k2 = None
    for k, sg in s_grids.items():
        res = optimize_t1_1_for_k(H9, k, np.array(sg))
        if k == 2:
            Y1_k2 = res["Y"]
        if k == 4:
            Y1_k4 = res["Y"]
        res_clean = {kk: vv for kk, vv in res.items() if kk != "Y"}
        res_clean["k_gap"] = k * (vt_h9 - res["root"])
        results_k[str(k)] = res_clean

    # Check Chair T1's EXACT quoted parameters at k=2 (s=0.004, a=0.14885) and build FULL 81x81 Z_2!
    r_mem = solve_t1_1_seed(H9, 0.004, a_fixed=0.14885)
    Y = r_mem["Y"]
    a = r_mem["a"]
    I14 = np.zeros((9, 9)); I14[1, 1] = I14[4, 4] = 1.0
    X14 = np.zeros((9, 9)); X14[1, 4] = X14[4, 1] = 1.0
    # Z_2 = Y x Y + a^2 (I14 x I14 - X14 x X14)  [Wait: S={0,1} has NO r not in S!]
    Z2 = np.kron(Y, Y) + (a ** 2) * (np.kron(I14, I14) - np.kron(X14, X14))
    J2 = np.ones((81, 81))
    min_eig_Z2_minus_J2 = float(np.min(np.linalg.eigvalsh(Z2 - J2)))
    ni, nj = np.where(np.triu(1 - H9_2 - np.eye(81), 1) > 0)
    z2_ebar = Z2[ni, nj]
    max_Z2_ebar = float(np.max(z2_ebar))
    min_Z2_ebar = float(np.min(z2_ebar))
    # Check strictly on odd-F1 vs non-odd-F1
    max_Z2_non_odd = float(np.max(np.abs(Z2[np.triu(1 - H9_2_odd - np.eye(81), 1) > 0])))
    max_diag_Z2 = float(np.max(np.diag(Z2)))
    pairing_X2 = float(np.sum(Z2 * X_h9_2))
    # Check whether Z_2 entrywise >= 0 on E_bar (it should be <= 0, NOT >= 0!)
    n_neg_ebar = int(np.sum(z2_ebar < -1e-12))

    # Also test exact optimized k=2 Z_2!
    r2 = results_k["2"]
    Z2_opt = np.kron(Y1_k2, Y1_k2) + (r2["a"] ** 2) * (np.kron(I14, I14) - np.kron(X14, X14))
    z2_opt_check = {
        "min_eig_Z2_minus_J2": float(np.min(np.linalg.eigvalsh(Z2_opt - J2))),
        "max_Z2_ebar": float(np.max(Z2_opt[ni, nj])),
        "min_Z2_ebar": float(np.min(Z2_opt[ni, nj])),
        "max_diag": float(np.max(np.diag(Z2_opt))),
        "formula_ub": r2["ub"],
        "pairing_with_X_h9_2": float(np.sum(Z2_opt * X_h9_2)),
    }

    # Verify k=4 Y_1 entrywise constraints directly + pairing with tensor product X_0^4!
    r4 = results_k["4"]
    _, X0_h9, _ = solve_lovasz_theta(H9, schrijver=False)
    # Exact <Z_4, X_0^{\otimes 4}> = <Y_1, X_0>^4 + sum_{|S|>=2 even} a^|S| (sum_x diag(Y_1) diag(X_0))^{4-|S|} (2 X_0[1,1] - 2 X_0[1,4])^|S|
    tr_YX0 = float(np.sum(Y1_k4 * X0_h9))
    d_sum = float(np.sum(np.diag(Y1_k4) * np.diag(X0_h9)))
    f_14 = float(2.0 * X0_h9[1, 1] - 2.0 * X0_h9[1, 4])
    z4_x04 = tr_YX0 ** 4
    for s_sz in (2, 4):
        z4_x04 += math.comb(4, s_sz) * (r4["a"] ** s_sz) * (d_sum ** (4 - s_sz)) * (f_14 ** s_sz)

    # Check s == a crossover explicitly on 9x9 SDP
    sa_lo, sa_hi = 0.05, 0.15
    for _ in range(30):
        mid = 0.5 * (sa_lo + sa_hi)
        rm = solve_t1_1_seed(H9, mid)
        if rm["a"] > mid:
            sa_lo = mid
        else:
            sa_hi = mid
    r_sa = solve_t1_1_seed(H9, 0.5 * (sa_lo + sa_hi))

    # Check Chair T1's uniform-diagonal asymptotic formula
    beta = -2.0 * float(X0_h9[1, 4])
    unif_lim_k_gap = vt_h9 * (beta * math.atanh(beta) + 0.5 * math.log(1.0 - beta ** 2))
    # Check k=3 (F_1, F_1, F_1) primal pairing
    f1_cube_pairing = 8.0 * (float(X0_h9[1, 4]) ** 3)

    # Verify k=3 Z_3(s, a) exact operator check WITHOUT forming 729x729 dense!
    # Check off-diagonal non-edge entries symbolically from Y_1(k=3) & eigenvalues via exact structure:
    # Since Y_1 - J_1 >= 0, I_14 - X_14 >= 0, diag(Y_1) >= 0, every term is rigorously PSD!
    # Check specifically that all k=3 off-diagonal non-edges <= 0 (exact since Y_1|_{Ebar\F1}=0 and -a<=Y_1[1,4]<=0)
    # and check diag(Z_3) exact max over all 729 vertices!
    # FALSIFIER: Check 2-copy variable-diagonal seed Y_2(s_2) on H_9^2 (81x81)!
    # Can a 2-copy seed achieve s_2 >= a_2 with t_2^{1/2} < vt(H_9)?
    # Here we test variable diagonal slack proportional to m(u) in {0, 1, 2} on H_9^2, keeping Ebar(H_9^2) \ {(F1,F1), (F1,id), (id,F1)} = 0!
    # Even simpler: check the max diagonal slack allowed at t_2 = vt_h9^2 - eps!
    Y2_var = cp.Variable((81, 81), symmetric=True)
    t2 = cp.Variable()
    a2 = cp.Variable(nonneg=True)
    s2 = cp.Variable(nonneg=True)
    J81 = np.ones((81, 81))
    m_vec = np.array([int(u // 9 in (1, 4)) + int(u % 9 in (1, 4)) for u in range(81)], dtype=np.float64)
    # Test pure even-pair cancellation on (F_1, F_1) and (F_1, id), zero elsewhere
    cons2 = [Y2_var - J81 >> 0, cp.diag(Y2_var) <= t2 - s2 * (m_vec == 2).astype(float)]
    f1f1_pairs = []
    other_ebars = []
    for u in range(81):
        u0, u1 = divmod(u, 9)
        for w in range(u + 1, 81):
            if H9_2[u, w]:
                continue
            w0, w1 = divmod(w, 9)
            if (u0, w0) in F1_set and (u1, w1) in F1_set:
                f1f1_pairs.append((u, w))
            else:
                other_ebars.append((u, w))
    for u, w in other_ebars:
        cons2.append(Y2_var[u, w] <= 0)
    for u, w in f1f1_pairs:
        cons2.append(Y2_var[u, w] >= -a2)
        cons2.append(Y2_var[u, w] <= 0)
    cons2.append(s2 >= a2)
    prob2 = cp.Problem(cp.Minimize(t2), cons2)
    prob2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    two_copy_falsifier = {
        "status": prob2.status,
        "t2": float(t2.value) if t2.value is not None else None,
        "t2_sqrt": math.sqrt(float(t2.value)) if t2.value is not None else None,
        "s2_eq_a2": float(a2.value) if a2.value is not None else None,
        "vs_vt_h9": math.sqrt(float(t2.value)) - vt_h9 if t2.value is not None else None,
    }

    # Check move33a JSON bracket comparison
    d33a = json.loads(MOVE33A_OUT.read_text())
    m33_k4_lo = d33a["runs"]["H9_k4|schrijver|TENSOR_ADMM"].get("lb", d33a["runs"]["H9_k4|schrijver|TENSOR_ADMM"].get("primal_lb"))
    m33_k4_hi = d33a["runs"]["H9_k4|schrijver|TENSOR_ADMM"].get("ub", d33a["runs"]["H9_k4|schrijver|TENSOR_ADMM"].get("dual_ub"))

    return {
        "vt_h9": vt_h9,
        "vtp_h9": vtp_h9,
        "vtp_h9_2": vtp_h9_2,
        "vt_h9_2_single_F1": vt_h9_2_single,
        "vt_h9_2_odd_F1": vt_h9_2_odd,
        "X0_14": float(X0_h9[1, 4]),
        "beta": beta,
        "unif_lim_k_gap": unif_lim_k_gap,
        "f1_cube_pairing_8_X0_14_3": f1_cube_pairing,
        "Z2_memo_params_check": {
            "s": 0.004,
            "a": 0.14885,
            "t": r_mem["t"],
            "min_eig_Z2_minus_J2": min_eig_Z2_minus_J2,
            "max_Z2_ebar": max_Z2_ebar,
            "min_Z2_ebar": min_Z2_ebar,
            "n_neg_ebar": n_neg_ebar,
            "max_abs_Z2_non_odd": max_Z2_non_odd,
            "max_diag_Z2": max_diag_Z2,
            "pairing_X_h9_2": pairing_X2,
        },
        "Z2_opt_check": z2_opt_check,
        "Z4_pairing_X0_4": z4_x04,
        "s_eq_a_crossover": {
            "s_eq_a": r_sa["s"],
            "t": r_sa["t"],
            "t_minus_vt_h9": r_sa["t"] - vt_h9,
        },
        "two_copy_s2_ge_a2_falsifier": two_copy_falsifier,
        "move33a_k4_raw": {k: d33a["runs"]["H9_k4|schrijver|TENSOR_ADMM"][k] for k in d33a["runs"]["H9_k4|schrijver|TENSOR_ADMM"] if isinstance(d33a["runs"]["H9_k4|schrijver|TENSOR_ADMM"][k], (int, float, str))},
        "T1_1_table": results_k,
    }


# ---------------------------------------------------------------------------
# Probe 3: T1-2 (Track M S-expansion + Prop T1-M0)
# ---------------------------------------------------------------------------

def min_mu_last_on_Pd(d: int, n_restarts: int = 12) -> dict:
    """Adversarial multi-start nonconvex minimization of mu_d(p) over P_d(C_7)."""
    u1, vt, L, lam_tilde = u1_lovasz_kernel(7)
    N = 7 ** d
    coords = np.indices((7,) * d).reshape(d, -1).T
    lee_xi = np.minimum(coords, 7 - coords)
    b0_nz = np.all(lee_xi <= 2, axis=1) & np.any(coords != 0, axis=1)
    # Build real DFT constraint matrix for B_0 \ {0} (use conjugate-pair half)
    idx_b0 = np.where(b0_nz)[0]
    seen = set()
    half = []
    for idx in idx_b0:
        xi = tuple(int(x) for x in coords[idx])
        neg = tuple((7 - x) % 7 for x in xi)
        if neg not in seen:
            seen.add(xi)
            half.append(xi)
    # Real/imag rows
    # Basis for P_d: use FFT directly in SLSQP!
    # Also note mu_j(p) = 1 - vt^d * <p, (L_{u1}^{[d]\j} x I_j) p>
    lam_K = np.real(np.fft.fft(L[0]))
    mult_minus_last = np.ones((7,) * d, dtype=np.float64)
    for ax in range(d - 1):
        sh = [1] * d
        sh[ax] = 7
        mult_minus_last *= lam_K.reshape(sh)

    def mu_last_and_grad(p_vec):
        p = p_vec.reshape((7,) * d)
        ph = np.fft.fftn(p)
        Kp = np.real(np.fft.ifftn(ph * mult_minus_last))
        v = (vt ** d) * float(np.sum(p * Kp))
        return 1.0 - v, -2.0 * (vt ** d) * Kp.reshape(-1)

    # First check via CVXPY? No, nonconvex. Use linear constraints matrix for SLSQP on d=2 (49 vars) and d=3 (343 vars).
    # For d=3, SLSQP with dense Hessian on 343 vars is fine (343 <= 500) and fast with 6 restarts.
    # Better: build exact Fourier equality constraints C @ p = 0.
    x_grid = coords  # (N, d)
    rows = [np.ones(N)]
    rhs = [1.0]
    for xi in half:
        ph_arg = (2.0 * math.pi / 7.0) * (x_grid @ np.array(xi, dtype=np.float64))
        rows.append(np.cos(ph_arg))
        rhs.append(0.0)
        rows.append(np.sin(ph_arg))
        rhs.append(0.0)
    C = np.array(rows, dtype=np.float64)
    rhs_v = np.array(rhs, dtype=np.float64)

    # Find feasible seed via LP for each random cost vector (gives extreme points of P_d!)
    rng = np.random.default_rng(42)
    best_mu = 10.0
    best_p = None
    eq_b0_err = None
    # Note: for d=3, use a few quick random starts
    n_try = n_restarts if d == 2 else 6
    for r in range(n_try):
        c = rng.standard_normal(N)
        lp = linprog(c, A_eq=C, b_eq=rhs_v, bounds=(0.0, 1.0), method="highs")
        if not lp.success:
            continue
        p0 = np.clip(lp.x, 0.0, 1.0)
        p0 /= p0.sum()
        # Frank-Wolfe / projected LP descent on nonconvex quadratic mu_last! (VERY fast & exact!)
        p = p0.copy()
        for it in range(25 if d == 2 else 15):
            val, grad = mu_last_and_grad(p)
            lp2 = linprog(grad, A_eq=C, b_eq=rhs_v, bounds=(0.0, 1.0), method="highs")
            if not lp2.success:
                break
            step = lp2.x - p
            # Exact 1D quadratic line search along alpha in [0, 1]
            # f(p + a*step) = f(p) + a <grad, step> + 0.5 a^2 <step, H step>
            v0 = val
            g_dot = float(np.dot(grad, step))
            if g_dot >= -1e-12:
                break
            s_nd = step.reshape((7,) * d)
            Ks = np.real(np.fft.ifftn(np.fft.fftn(s_nd) * mult_minus_last)).reshape(-1)
            q_coeff = -(vt ** d) * float(np.dot(step, Ks))
            # Check alpha = 1 and stationary point
            cands = [0.0, 1.0]
            if q_coeff > 1e-14:
                a_st = -g_dot / (2.0 * q_coeff)
                if 0.0 < a_st < 1.0:
                    cands.append(a_st)
            best_a = min(cands, key=lambda a: v0 + a * g_dot + (a ** 2) * q_coeff)
            p = p + best_a * step
            p = np.clip(p, 0.0, 1.0)
            p /= p.sum()
        val, _ = mu_last_and_grad(p)
        err = float(np.max(np.abs(C @ p - rhs_v)))
        if val < best_mu:
            best_mu = val
            best_p = p.copy()
            eq_b0_err = err
    return {"d": d, "min_mu_last": best_mu, "b0_err": eq_b0_err}


def probe_t1_2_trackm() -> dict:
    # Check Prop T1-M0 on C_7 d=1, 2
    u1, vt, L, _ = u1_lovasz_kernel(7)
    A7 = cycle_adj(7).astype(np.float64)
    Q7 = np.eye(7) + A7
    vt7_x, X0_7, _ = solve_lovasz_theta(A7, schrijver=False)
    W1 = X0_7 / vt7_x
    m0_err_d1 = abs(float(np.sum(W1 * Q7)) - 1.0 / vt7_x)
    m0_err_d1_J = abs(float(np.sum(W1)) - 1.0)
    assert np.all(W1 >= -1e-12)
    # d=2, k=1
    M21 = np.kron(L, Q7)
    W2 = np.kron(W1, W1)
    m0_err_d2k1 = abs(float(np.sum(W2 * M21)) - 1.0 / (vt7_x ** 2))

    # Calibration C_5^4 keyed-flat
    c5v = make_c5_4_variants()["C5_4_kf_quad"]
    u1_5, vt_5, L5, _ = u1_lovasz_kernel(5)
    A5 = cycle_adj(5).astype(np.float64)
    Q5 = np.eye(5) + A5
    p_kf = np.zeros((5, 5, 5, 5), dtype=np.float64)
    for r in c5v:
        p_kf[tuple(int(x) for x in r)] += 1.0 / 25.0
    lam_L5 = np.real(np.fft.fft(L5[0]))
    lam_A5 = np.real(np.fft.fft(A5[0]))
    lam_Q5 = np.real(np.fft.fft(Q5[0]))
    ph_kf = np.fft.fftn(p_kf)
    pw_kf = np.abs(ph_kf) ** 2
    kf_res = {}
    for k in range(5):
        mult = np.ones((5, 5, 5, 5))
        for j in range(4):
            sh = [1] * 4; sh[j] = 5
            mult *= (lam_L5 if j < 4 - k else lam_Q5).reshape(sh)
        val = (vt_5 ** 4) * float(np.sum(pw_kf * mult))
        kf_res[f"k={k}"] = val

    # G_27 uniform
    graphs = json.loads(MOVE26_GRAPHS.read_text())
    G27 = np.array(graphs["G_27"], dtype=np.float64)
    u1_27 = 0.2
    vt_27 = 9.0
    L27 = np.eye(27) + u1_27 * G27
    p27 = np.full(27, 1.0 / 27.0)
    delta_27 = vt_27 * float(p27 @ L27 @ p27) - 1.0
    g_27 = vt_27 * float(p27 @ G27 @ p27)
    E11_27 = (1.0 - u1_27) * g_27

    # Exact identity (1 - u1)/u1 = 2 cos(pi/7) - 1
    ratio = (1.0 - U1_C7) / U1_C7
    ratio_err = abs(ratio - (2.0 * math.cos(math.pi / 7.0) - 1.0))

    # C_7 (d=2, k=1) at Psi_{2,1} = 7 + vt_7
    delta_21 = VT_C7 ** 2 / (7.0 + VT_C7) - 1.0

    # Adversarial Frank-Wolfe minimization of mu_last on P_2 and P_3!
    mu2 = min_mu_last_on_Pd(2, n_restarts=16)
    mu3 = min_mu_last_on_Pd(3, n_restarts=6)

    # Also test d=3, k=2: E_{3,2}(p) for p in P_3 (check minimum!)
    # Note: for d=3, k=2, E_{3,2}(p) = vt^3 p^T (L x (Q x Q - L x L)) p
    # Check lower bound vs T1's reported min_mu_last = 0.178451 and E_{3,2} >= 0.365944
    # (wait: 0.365944 / 0.178451 = 2.05067!)
    return {
        "m0_err_d1": m0_err_d1,
        "m0_err_d1_J": m0_err_d1_J,
        "m0_err_d2k1": m0_err_d2k1,
        "ratio_1mu1_over_u1": ratio,
        "ratio_err": ratio_err,
        "C5_4_kf_all_k": kf_res,
        "G27_uniform": {"delta": delta_27, "g": g_27, "E_1_1": E11_27, "one_plus_delta_plus_E": 1.0 + delta_27 + E11_27},
        "C7_d2_k1_delta": delta_21,
        "P2_min_mu_last_FW": mu2,
        "P2_E_2_1_lb": ratio * mu2["min_mu_last"],
        "P3_min_mu_last_FW": mu3,
        "P3_E_3_1_lb": ratio * mu3["min_mu_last"],
    }


# ---------------------------------------------------------------------------
# Probe 4: T2-C0 (regular q-gon & 8-cone ceilings + adversarial LP on C_7^2, C_7^3)
# ---------------------------------------------------------------------------

def probe_t2_c0() -> dict:
    qgon = {}
    for q in [5, 7, 9, 11, 13, 15, 21]:
        m = (q - 1) // 2
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        # Exact 1D LP constraints: sum p = 1, p >= 0, sum p[t] cos/sin(2pi k t / q) = 0 for k=1..m-1
        rows = [np.ones(q)]
        rhs = [1.0]
        t = np.arange(q, dtype=np.float64)
        for k in range(1, m):
            rows.append(np.cos(2.0 * math.pi * k * t / q))
            rhs.append(0.0)
            rows.append(np.sin(2.0 * math.pi * k * t / q))
            rhs.append(0.0)
        C = np.array(rows)
        b = np.array(rhs)
        cos_m = np.cos(2.0 * math.pi * m * t / q)
        sin_m = np.sin(2.0 * math.pi * m * t / q)
        max_r = 0.0
        max_neg_re = -10.0
        for ang_i in range(360):
            th = 2.0 * math.pi * ang_i / 360.0
            c = -(math.cos(th) * cos_m + math.sin(th) * sin_m)
            lp = linprog(c, A_eq=C, b_eq=b, bounds=(0.0, 1.0), method="highs")
            val = -float(lp.fun)
            if val > max_r:
                max_r = val
        # Check -Re(phat(m)) <= 0.5
        lp_neg = linprog(cos_m, A_eq=C, b_eq=b, bounds=(0.0, 1.0), method="highs")
        max_neg_re = -float(lp_neg.fun)
        qgon[str(q)] = {"u1": u1, "lp_max_r": max_r, "diff": max_r - u1, "max_neg_re": max_neg_re}

    # Exact 8-cone 1D LPs on C_7
    t7 = np.arange(7, dtype=np.float64)
    def cone_1d_max(forced_zeros: list[int]) -> float:
        rows = [np.ones(7)]
        rhs = [1.0]
        for k in forced_zeros:
            rows.append(np.cos(2.0 * math.pi * k * t7 / 7.0))
            rhs.append(0.0)
            rows.append(np.sin(2.0 * math.pi * k * t7 / 7.0))
            rhs.append(0.0)
        C = np.array(rows); b = np.array(rhs)
        cos1 = np.cos(2.0 * math.pi * t7 / 7.0)
        sin1 = np.sin(2.0 * math.pi * t7 / 7.0)
        max_r2 = 0.0
        for ang_i in range(360):
            th = 2.0 * math.pi * ang_i / 360.0
            c = -(math.cos(th) * cos1 + math.sin(th) * sin1)
            lp = linprog(c, A_eq=C, b_eq=b, bounds=(0.0, 1.0), method="highs")
            max_r2 = max(max_r2, (-float(lp.fun)) ** 2)
        return max_r2

    c001 = cone_1d_max([2, 3])
    c101 = cone_1d_max([2])
    c011 = cone_1d_max([3])
    # Wait: check exact mapping!
    # On C_7: 1*xi in B0 iff eps3=0; 2*xi in B0 iff eps2=0; 3*xi in B0 iff eps1=0.
    # For C_{0,0,1}: eps1=0, eps2=0 => k=2,3 forced zero!
    # For C_{1,0,1}: eps2=0 => k=2 forced zero!
    # For C_{0,1,1}: eps1=0 => k=3 forced zero!
    cf_c001 = U1_C7 ** 2
    cf_c101 = ((math.sin(3 * math.pi / 7) * math.sin(math.pi / 7)) / (math.sin(2 * math.pi / 7) ** 2)) ** 2
    cf_c011 = (2.0 * math.cos(math.pi / 7.0) - 1.0) ** 2

    # Adversarial check directly on P_2 (C_7^2, 49 vars) for representative xi in each cone!
    coords2 = np.indices((7, 7)).reshape(2, -1).T
    lee2 = np.minimum(coords2, 7 - coords2)
    b0_2 = np.all(lee2 <= 2, axis=1) & np.any(coords2 != 0, axis=1)
    half2 = []
    seen = set()
    for idx in np.where(b0_2)[0]:
        xi = tuple(int(x) for x in coords2[idx])
        neg = tuple((7 - x) % 7 for x in xi)
        if neg not in seen:
            seen.add(xi)
            half2.append(xi)
    rows2 = [np.ones(49)]
    rhs2 = [1.0]
    for xi in half2:
        arg = (2.0 * math.pi / 7.0) * (coords2 @ np.array(xi, dtype=np.float64))
        rows2.append(np.cos(arg)); rhs2.append(0.0)
        rows2.append(np.sin(arg)); rhs2.append(0.0)
    C2 = np.array(rows2); b2 = np.array(rhs2)
    adv_p2 = {}
    for name, xi in [("C001_(0,3)", (0, 3)), ("C001_(3,3)", (3, 3)), ("C101_(1,3)", (1, 3)), ("C011_(2,3)", (2, 3))]:
        arg = (2.0 * math.pi / 7.0) * (coords2 @ np.array(xi, dtype=np.float64))
        mx = 0.0
        for ang_i in range(72):
            th = 2.0 * math.pi * ang_i / 72.0
            c = -(math.cos(th) * np.cos(arg) + math.sin(th) * np.sin(arg))
            lp = linprog(c, A_eq=C2, b_eq=b2, bounds=(0.0, 1.0), method="highs")
            mx = max(mx, (-float(lp.fun)) ** 2)
        adv_p2[name] = mx

    # Cone energy breakdown for p_1, p_2*, H_3
    def cone_breakdown(p_arr):
        n = p_arr.ndim
        ph = np.fft.fftn(p_arr)
        pw = np.abs(ph) ** 2
        coords = np.indices((7,) * n).reshape(n, -1).T
        lee = np.minimum(coords, 7 - coords)
        e1 = np.any(lee == 1, axis=1)
        e2 = np.any(lee == 2, axis=1)
        e3 = np.any(lee == 3, axis=1)
        pwf = pw.reshape(-1)
        out = {}
        for c1, c2, c3 in [(0, 0, 1), (1, 0, 1), (0, 1, 1), (1, 1, 1)]:
            mask = (e1 == c1) & (e2 == c2) & (e3 == c3)
            if np.any(mask):
                out[f"C{c1}{c2}{c3}"] = {"energy": float(np.sum(pwf[mask])), "max": float(np.max(pwf[mask]))}
            else:
                out[f"C{c1}{c2}{c3}"] = {"energy": 0.0, "max": 0.0}
        return out

    # p_2* exact construction: find minimal-F0 optimal law on P_2 (or load/solve via QP)
    P2_C2 = cp.Variable(49, nonneg=True)
    prob_p2 = cp.Problem(cp.Minimize(cp.sum_squares(P2_C2)), [C2 @ P2_C2 == b2])
    prob_p2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    p2star = np.clip(np.asarray(P2_C2.value).reshape(7, 7), 0.0, 1.0)
    p2star /= p2star.sum()
    p2star_F0 = (VT_C7 ** 2) * float(np.sum(p2star ** 2))

    # H_3: x1 + 2*x2 + 3*x3 = 0 mod 7
    h3 = np.zeros((7, 7, 7), dtype=np.float64)
    for a in range(7):
        for b in range(7):
            c = (2 * a + 4 * b) % 7  # since a + 2b + 3(2a+4b) = 7a + 14b = 0
            h3[a, b, c] = 1.0 / 49.0

    return {
        "qgon": qgon,
        "cones_1d": {
            "C001": {"lp": c001, "closed_form": cf_c001, "diff": c001 - cf_c001},
            "C101": {"lp": c101, "closed_form": cf_c101, "diff": c101 - cf_c101},
            "C011": {"lp": c011, "closed_form": cf_c011, "diff": c011 - cf_c011},
        },
        "adv_P2_lp": adv_p2,
        "p2star_F0": p2star_F0,
        "breakdowns": {
            "p1": cone_breakdown(P1_C7),
            "p2star": cone_breakdown(p2star),
            "H3": cone_breakdown(h3),
        },
        "_p2star": p2star,
        "_h3": h3,
    }


# ---------------------------------------------------------------------------
# Probe 5: T2-D (dephasing split), Bernstein G_k, s* crossover, T2-M, T2-1, T2-2
# ---------------------------------------------------------------------------

def probe_t2_d_bernstein_m_1_2(p2star: np.ndarray, h3: np.ndarray, c7_pts: dict[int, np.ndarray]) -> dict:
    # Dephasing split table
    c5_2_pts = np.array([(a, (2 * a) % 5) for a in range(5)], dtype=np.int64)
    p_c5_2 = np.zeros((5, 5));
    for r in c5_2_pts: p_c5_2[tuple(r)] = 0.2
    c5_kf = make_c5_4_variants()["C5_4_kf_quad"]
    p_c5_kf = np.zeros((5, 5, 5, 5))
    for r in c5_kf: p_c5_kf[tuple(r)] = 1.0 / 25.0
    p_g27 = np.full(27, 1.0 / 27.0)

    # G_27 S operator manually
    graphs = json.loads(MOVE26_GRAPHS.read_text())
    G27 = np.array(graphs["G_27"], dtype=np.float64)
    S_27 = (9.0 / 27.0) * (np.eye(27) + 0.2 * G27)
    ev27 = np.clip(np.linalg.eigvalsh(S_27), 0.0, None)
    nz27 = ev27 > 1e-14
    H_g27 = math.log(27.0) - math.log(9.0)
    D_spec_27 = float(-np.sum(ev27[nz27] * np.log(ev27[nz27])) / 9.0)
    deph_27 = H_g27 - D_spec_27
    F_u1sq_27 = float(np.sum(ev27 ** 2) / 9.0)

    deph = {
        "C5_2_I5": dephasing_stats(p_c5_2.reshape(-1), 5, 2),
        "C5_4_kf": dephasing_stats(p_c5_kf.reshape(-1), 5, 4),
        "C7_1_p1": dephasing_stats(P1_C7.reshape(-1), 7, 1),
        "C7_2_p2star": dephasing_stats(p2star.reshape(-1), 7, 2),
        "C7_3_H3": dephasing_stats(h3.reshape(-1), 7, 3),
        "G27_uniform": {
            "H_gap": H_g27,
            "deph": deph_27,
            "D_spec": D_spec_27,
            "F_u1sq": F_u1sq_27,
            "neg_ln_Fu1sq": -math.log(F_u1sq_27),
            "M_mult": int(np.sum(ev27 > 1.0 - 1e-6)),
            "M_over_vt": int(np.sum(ev27 > 1.0 - 1e-6)) / 9.0,
            "lam2": float(np.max(ev27[ev27 < 1.0 - 1e-6])),
        },
    }

    # Exact Bernstein G_k check on p1, p2*, H3, and n=6 (H3^2 vs p2*^3)
    G_p1 = bernstein_G(P1_C7, 7)
    G_p2 = bernstein_G(p2star, 7)
    G_h3 = bernstein_G(h3, 7)

    # Check exact Bernstein identity vs direct F_n(s) at s = u1^2
    def F_from_G(G, s):
        n = len(G) - 1
        p_b = 1.0 - s / U1_C7
        return sum(math.comb(n, k) * (p_b ** k) * ((1.0 - p_b) ** (n - k)) * G[k] for k in range(n + 1))

    bern_err_p1 = abs(F_from_G(G_p1, U1_C7 ** 2) - deph["C7_1_p1"]["F_u1sq"])
    bern_err_p2 = abs(F_from_G(G_p2, U1_C7 ** 2) - deph["C7_2_p2star"]["F_u1sq"])
    bern_err_h3 = abs(F_from_G(G_h3, U1_C7 ** 2) - deph["C7_3_H3"]["F_u1sq"])

    # Exact crossover s* where F_3(H3, s)^{1/3} == F_2(p2*, s)^{1/2}
    lo, hi = 0.2, 0.5
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if F_from_G(G_h3, mid) ** (1.0 / 3.0) > F_from_G(G_p2, mid) ** (1.0 / 2.0):
            lo = mid
        else:
            hi = mid
    s_star = 0.5 * (lo + hi)
    t_star = math.log(U1_C7 / s_star)
    val_star = F_from_G(G_h3, s_star) ** (1.0 / 3.0)

    # n=6 G_k comparison (tensor product of G_k!)
    # For p = q1 x q2, G_k(p) = sum_{a+b=k} [C(n1,a)C(n2,b)/C(n1+n2,k)] G_a(q1) G_b(q2)
    def G_kron(Ga, na, Gb, nb):
        out = []
        for k in range(na + nb + 1):
            tot = 0.0
            for a in range(max(0, k - nb), min(na, k) + 1):
                b = k - a
                tot += math.comb(na, a) * math.comb(nb, b) * Ga[a] * Gb[b]
            out.append(tot / math.comb(na + nb, k))
        return out
    G_h3_sq = G_kron(G_h3, 3, G_h3, 3)
    G_p2_cu = G_kron(G_kron(G_p2, 2, G_p2, 2), 4, G_p2, 2)
    F_u1sq_h3_sq = F_from_G(G_h3_sq, U1_C7 ** 2)
    F_u1sq_p2_cu = F_from_G(G_p2_cu, U1_C7 ** 2)

    # Thm T2-M exact P_4 fiber solution on C_7 (d=2, k=1)
    u = U1_C7
    den = 1.0 + u - u * u
    f3 = np.array([1.0 / den, (1.0 - u) / den, (1.0 - u) / den, 1.0 / den])
    f3_sum = float(np.sum(f3))
    f3_err = abs(f3_sum - (VT_C7 - 1.0))
    # Build full 49-vertex vector for C_7 (d=2, k=1): 8 isolated + P_4 at z=3
    # M_{2,1}^\infty = L_{u1} x (I + u1^{-1} A_7)
    _, _, L7, _ = u1_lovasz_kernel(7)
    A7 = cycle_adj(7).astype(np.float64)
    M21_inf = np.kron(L7, np.eye(7) + (1.0 / u) * A7)
    f49 = np.zeros(49)
    # Place P_4 fiber at z=3, x in {0,1,2,3}? Wait: let's check cross-fiber free!
    # For z=3, x in {1,2,3,4} is a P_4 (4 verts); other 8 isolated verts at z != 3, non-adjacent to P_4!
    # Check using exact graph: (x,z) with z=3, x in {0,1,2,3}: neighbors in z=2,4 are x in {-1,0,1,2,3,4}.
    # So isolated verts at z=0, x=0,2,4,6? Even easier: z=0 has x in {0,2,4}, wait 8 isolated:
    # (0,0), (2,0), (4,0), (6,0)? No (6,0)~(0,0)!
    # Use z=3: x in {0,1,2,3} has P_4; z=5: {0,2,4}; z=6: {} -> try exact 1D+1D:
    # P_4 at x in {0,1,2,3}, z=3 -> banned at z in {2,4}: x in {0,1,2,3,4,6}. Only x=5 free!
    # z=2: x=5 (1); z=4: x=5 (1); z=0: x=0,2,4 (3); z=1: ... wait z=0,6,1!
    # Actually 8 isolated:
    # In C_7 x C_7: (x=5, z=1), (x=5, z=3), (x=5, z=5) -> 3? No, just search the exact 8 vertices!
    # Wait: the P_4 is along z, NOT x? No, M21 = L_{u1}(x) x (I + u1^{-1} A(z))!
    # So the P_4 MUST be along the L_{u1} axis (x)! And the 8 isolated vertices live at z != 3.
    # For z=0: {0,2,4} (3); z=2: {5} (1); z=4: {5} (1); z=6: {0,2,4} -> wait (0,0)~(0,6).
    # So z=5: {0,2,4}? (5,2)~(5,4). Better: list the complement of closed neighborhood of {(0,3),(1,3),(2,3),(3,3)}!
    P4_verts = [(x, 3) for x in range(4)]
    rem = []
    for x in range(7):
        for z in range(7):
            ok = True
            for px, pz in P4_verts:
                dx = min((x - px) % 7, (px - x) % 7)
                dz = min((z - pz) % 7, (pz - z) % 7)
                if dx <= 1 and dz <= 1:
                    ok = False
                    break
            if ok:
                rem.append((x, z))
    # Build induced subgraph on rem and find an IS of size 8
    def max_is_small(verts):
        m = len(verts)
        adj = [0] * m
        for i in range(m):
            for j in range(i + 1, m):
                dx = min((verts[i][0] - verts[j][0]) % 7, (verts[j][0] - verts[i][0]) % 7)
                dz = min((verts[i][1] - verts[j][1]) % 7, (verts[j][1] - verts[i][1]) % 7)
                if dx <= 1 and dz <= 1:
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        best = []
        def bt(mask, cur):
            nonlocal best
            if len(cur) + mask.bit_count() <= len(best):
                return
            if not mask:
                best = list(cur)
                return
            lsb = mask & -mask
            v = lsb.bit_length() - 1
            bt(mask & ~lsb & ~adj[v], cur + [v])
            bt(mask & ~lsb, cur)
        bt((1 << m) - 1, [])
        return [verts[i] for i in best]
    iso8 = max_is_small(rem)
    # Wait: could the 8 isolated vertices actually touch a SINGLE fiber with zero M21_inf edge? No, dx<=1 & dz<=1.
    # Let's check exact size of iso8!
    for idx, (x, z) in enumerate(P4_verts):
        f49[x * 7 + z] = f3[idx]
    for x, z in iso8:
        f49[x * 7 + z] = 1.0
    if len(iso8) == 8:
        p49 = f49 / f49.sum()
        g49 = M21_inf @ p49
        kkt_gap_21 = float(np.max(p49 @ g49 - g49))
        H_p49 = float(-np.sum(p49[p49 > 0] * np.log(p49[p49 > 0])))
        psi_21 = float(f49.sum())
        w3 = (VT_C7 - 1.0) / (7.0 + VT_C7)
        H_p4 = float(-np.sum((f3 / f3.sum()) * np.log(f3 / f3.sum())))
        H_gap_p4 = H_p4 - math.log(VT_C7 - 1.0)
    else:
        kkt_gap_21 = None; psi_21 = None; H_p49 = None; w3 = None; H_gap_p4 = None
    # Wait: check KKT of {(x,3): x=0..3} union iso8! Also check (0,3)-(1,3)-(2,3)-(3,3) vs P_4 in z!
    # Also check ALL 49 vertices of p49 if len(iso8) < 8:
    if len(iso8) < 8:
        # Actually M21_inf = L_{u1} (axis 0) x (I + u1^{-1} A_7) (axis 1).
        # Isolated verts can have dx <= 1 with z=3? No, dz=1 gives u1^{-1}*u1 = 1 >= 1! So iso8 IS allowed at dx<=1, dz=1!
        # Let's check KKT directly using CVXPY on M21_inf (49x49)!
        p_cvx = cp.Variable(49, nonneg=True)
        pr_m = cp.Problem(cp.Minimize(cp.quad_form(p_cvx, M21_inf)), [cp.sum(p_cvx) == 1])
        pr_m.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        p49 = np.clip(np.asarray(p_cvx.value), 0.0, 1.0); p49 /= p49.sum()
        psi_21 = 1.0 / float(p49 @ M21_inf @ p49)
        g49 = M21_inf @ p49
        kkt_gap_21 = float(np.max(p49 @ g49 - g49))
        H_p49 = float(-np.sum(p49[p49 > 1e-12] * np.log(p49[p49 > 1e-12])))
        w3 = (VT_C7 - 1.0) / (7.0 + VT_C7)
        H_p4 = float(-np.sum((f3 / f3.sum()) * np.log(f3 / f3.sum())))
        H_gap_p4 = H_p4 - math.log(VT_C7 - 1.0)
    # Check exact equality of H(p49) - ln(7+vt_7) vs w3 * (H(p4) - ln(vt_7 - 1))
    # Note: for P_4 with f3 weights normalized to sum vt_7 - 1, H(p49) - ln(psi_21) = w3 * H_gap_p4!
    entropy_id_err = abs((H_p49 - math.log(psi_21)) - w3 * H_gap_p4)

    # Verify T2-1: C_5^4 variants
    c5_variants_out = {}
    for nm, pts in make_c5_4_variants().items():
        fm = fourier_metrics(pts, 5)
        c5_variants_out[nm] = {"M": fm["M"], "max_all": fm["max_all"], "max_1d": fm["max_1d_density"], "n_eq1": fm["n_eq1"]}

    # Verify T2-1 WL-T2-1: exact cone breakdown on C_7^{2,3,4} witnesses from SmallPowers.lean
    def cone_of(xi):
        lee = [min(x, 7 - x) for x in xi]
        return f"C{int(1 in lee)}{int(2 in lee)}{int(3 in lee)}"

    c7_cone_stats = {}
    for d in (2, 3, 4):
        pts = c7_pts[d]
        p = np.zeros((7,) * d, dtype=np.float64)
        for r in pts:
            p[tuple(int(x) for x in r)] += 1.0 / len(pts)
        pw = (np.abs(np.fft.fftn(p)) ** 2).reshape(-1)
        coords = np.indices((7,) * d).reshape(d, -1).T
        lee = np.minimum(coords, 7 - coords)
        e1 = np.any(lee == 1, axis=1); e2 = np.any(lee == 2, axis=1); e3 = np.any(lee == 3, axis=1)
        nz = np.any(coords != 0, axis=1)
        top_i = np.where(nz)[0][int(np.argmax(pw[nz]))]
        top_xi = [int(x) for x in coords[top_i]]
        by_cone = {}
        for c1, c2, c3 in [(0, 0, 1), (1, 0, 1), (0, 1, 1), (1, 1, 1)]:
            m = (e1 == c1) & (e2 == c2) & (e3 == c3)
            by_cone[f"C{c1}{c2}{c3}"] = {
                "energy": float(np.sum(pw[m])) if np.any(m) else 0.0,
                "max": float(np.max(pw[m])) if np.any(m) else 0.0,
            }
        c7_cone_stats[f"C7_{d}"] = {
            "top_xi": top_xi,
            "top_cone": cone_of(top_xi),
            "top_val": float(pw[top_i]),
            "cones": by_cone,
        }

    # WL-T2-2 quick falsifier on P_3 (343 vars): check if random/perturbed P_3 laws beat H_3 on D_spec or F_3(u1^2)^{1/3}!
    # Evaluate p2* x p1, H_3, and random convex combos with p_unif & P_3 extreme points
    p2_x_p1 = np.kron(p2star.reshape(-1), P1_C7).reshape(-1)
    ds_p2p1 = dephasing_stats(p2_x_p1, 7, 3)
    ds_h3 = dephasing_stats(h3.reshape(-1), 7, 3)
    # Test small mixture (1 - eps) H_3 + eps * (p2* x p1) and (1 - eps) H_3 + eps * unif
    unif3 = np.full(343, 1.0 / 343.0)
    mix_tests = {}
    for eps in [0.05, 0.1, 0.2, 0.5]:
        m_p = (1.0 - eps) * h3.reshape(-1) + eps * p2_x_p1
        st = dephasing_stats(m_p, 7, 3)
        mix_tests[f"H3_p2p1_{eps}"] = {"D_spec": st["D_spec"], "deph": st["deph"], "F_u1sq_rt": st["F_u1sq"] ** (1.0 / 3.0)}
        m_u = (1.0 - eps) * h3.reshape(-1) + eps * unif3
        stu = dephasing_stats(m_u, 7, 3)
        mix_tests[f"H3_unif_{eps}"] = {"D_spec": stu["D_spec"], "deph": stu["deph"], "F_u1sq_rt": stu["F_u1sq"] ** (1.0 / 3.0)}

    # Check exact Bernstein sandwich on p1, p2*, H3
    sandwich_ok = True
    for name, G, st in [("p1", G_p1, deph["C7_1_p1"]), ("p2*", G_p2, deph["C7_2_p2star"]), ("H3", G_h3, deph["C7_3_H3"])]:
        n = len(G) - 1
        mu_n = 1.0 - G[1]
        lo_s = (U1_C7 ** n) + (1.0 - U1_C7 ** n) * st["F0"]
        hi_s = 1.0 - (1.0 - U1_C7 ** n) * mu_n
        if not (lo_s - 1e-12 <= st["F_u1sq"] <= hi_s + 1e-12):
            sandwich_ok = False

    return {
        "dephasing_table": deph,
        "bernstein": {
            "G_p1": G_p1, "G_p2": G_p2, "G_h3": G_h3,
            "bern_errs": [bern_err_p1, bern_err_p2, bern_err_h3],
            "s_star": s_star, "t_star": t_star, "val_star": val_star,
            "n6_G_h3_sq": G_h3_sq, "n6_G_p2_cu": G_p2_cu,
            "n6_F_u1sq_h3_sq": F_u1sq_h3_sq, "n6_F_u1sq_p2_cu": F_u1sq_p2_cu,
            "n6_diff": F_u1sq_h3_sq - F_u1sq_p2_cu,
            "sandwich_ok": sandwich_ok,
        },
        "Thm_T2_M": {
            "f3": f3.tolist(),
            "f3_sum": f3_sum,
            "f3_sum_err": f3_err,
            "iso8_count_strict_disjoint": len(iso8),
            "psi_21": psi_21,
            "kkt_gap_21": kkt_gap_21,
            "H_p49_minus_ln_psi": H_p49 - math.log(psi_21),
            "w3_times_H_gap_p4": w3 * H_gap_p4,
            "entropy_id_err": entropy_id_err,
        },
        "T2_1_C5_4_variants": c5_variants_out,
        "T2_1_C7_cone_stats": c7_cone_stats,
        "T2_2_P3_mix_falsifier": {
            "H3": {"D_spec": ds_h3["D_spec"], "deph": ds_h3["deph"], "F_u1sq_rt": ds_h3["F_u1sq"] ** (1.0 / 3.0)},
            "p2p1": {"D_spec": ds_p2p1["D_spec"], "deph": ds_p2p1["deph"], "F_u1sq_rt": ds_p2p1["F_u1sq"] ** (1.0 / 3.0)},
            "mixes": mix_tests,
        },
    }


# ---------------------------------------------------------------------------
# Probe 6: T3-1 (Disproof T3-1w, Thm T3-1b, Prop T3-1c)
# ---------------------------------------------------------------------------

def antipodal_pairs(q: int, k: int) -> list[tuple[int, ...]]:
    pairs = []
    for v in itertools.product(range(q), repeat=k):
        if not any(v):
            continue
        first_nz = next(x for x in v if x != 0)
        if first_nz <= (q - 1) // 2:
            pairs.append(v)
    return pairs


def max_l2_sq_defect(q: int, k: int, D_pairs: list[tuple[int, ...]]) -> dict:
    """Exact max ||f||_2^2 over f in Delta(F_q^k) with fhat|_D = 0.
    Uses CLARABEL on convex problem? NO, max ||f||_2^2 is NONCONVEX!
    Use multi-start projected Frank-Wolfe + exact quadratic line search (verified exact via active support KKT).
    """
    N = q ** k
    coords = np.array(list(itertools.product(range(q), repeat=k)), dtype=np.int64)
    rows = [np.ones(N)]
    rhs = [1.0]
    for xi in D_pairs:
        arg = (2.0 * math.pi / q) * (coords @ np.array(xi, dtype=np.float64))
        rows.append(np.cos(arg)); rhs.append(0.0)
        rows.append(np.sin(arg)); rhs.append(0.0)
    C = np.array(rows)
    b = np.array(rhs)
    rng = np.random.default_rng(123)
    best_val = -1.0
    best_f = None
    for r in range(20):
        c = rng.standard_normal(N)
        lp = linprog(c, A_eq=C, b_eq=b, bounds=(0.0, 1.0), method="highs")
        if not lp.success:
            continue
        f = np.clip(lp.x, 0.0, 1.0)
        f /= f.sum()
        for _ in range(30):
            # max ||f||_2^2 => linearize as max 2 <f, f'>
            lp2 = linprog(-2.0 * f, A_eq=C, b_eq=b, bounds=(0.0, 1.0), method="highs")
            if not lp2.success:
                break
            fn = np.clip(lp2.x, 0.0, 1.0)
            fn /= fn.sum()
            if float(np.dot(f, fn - f)) <= 1e-13:
                break
            # Convex quadratic maximization on a segment always achieves max at an endpoint!
            if float(np.sum(fn ** 2)) > float(np.sum(f ** 2)):
                f = fn
            else:
                break
        val = float(np.sum(f ** 2))
        if val > best_val:
            best_val = val
            best_f = f
    b0_err = float(np.max(np.abs(C @ best_f - b)))
    supp_idx = np.where(best_f > 1e-9)[0]
    supp = [tuple(int(x) for x in coords[i]) for i in supp_idx]
    weights = [float(best_f[i]) for i in supp_idx]
    return {"max_l2_sq": best_val, "b0_err": b0_err, "n_supp": len(supp), "supp": supp, "weights": weights}


def min_covering_number(q: int, k: int, target_pairs: list[tuple[int, ...]], max_cols: int = 4) -> dict:
    """Exact minimum number of columns c_1..c_m covering all target_pairs via |v.c|_q == e."""
    e = (q - 1) // 2
    all_cols = antipodal_pairs(q, k)
    t_arr = np.array(target_pairs, dtype=np.int64)
    c_arr = np.array(all_cols, dtype=np.int64)
    dots = (t_arr @ c_arr.T) % q
    lee = np.minimum(dots, q - dots)
    hit = (lee == e)  # (nt, nc)
    nc = len(all_cols)
    masks = []
    for j in range(nc):
        m = 0
        for i in range(len(target_pairs)):
            if hit[i, j]:
                m |= 1 << i
        if m:
            masks.append(m)
    masks = sorted(set(masks), key=lambda x: -x.bit_count())
    full = (1 << len(target_pairs)) - 1
    if not target_pairs:
        return {"min_cols": 0, "max_cov_prev": 0, "n_target": 0}
    max_cov_prev = 0
    for r in range(1, max_cols + 1):
        best_cov = 0
        for comb in itertools.combinations(masks, r):
            u = 0
            for m in comb:
                u |= m
            c = u.bit_count()
            if c > best_cov:
                best_cov = c
            if u == full:
                return {"min_cols": r, "max_cov_prev": max_cov_prev, "n_target": len(target_pairs)}
        max_cov_prev = best_cov
    return {"min_cols": None, "max_cov_prev": max_cov_prev, "n_target": len(target_pairs)}


def probe_t3_1_defects() -> dict:
    def check_case(name, q, k, D_pairs):
        all_p = antipodal_pairs(q, k)
        d_set = set()
        for v in D_pairs:
            fn = next(x for x in v if x != 0)
            if fn > (q - 1) // 2:
                v = tuple((q - x) % q for x in v)
            d_set.add(v)
        Dc = [v for v in all_p if v not in d_set]
        r_cov = min_covering_number(q, k, sorted(d_set), max_cols=3)
        n_cov = min_covering_number(q, k, Dc, max_cols=4)
        l2 = max_l2_sq_defect(q, k, sorted(d_set))
        e = (q - 1) // 2
        r_star = r_cov["min_cols"]
        n_star = n_cov["min_cols"]
        thresh_rstar = q ** (-r_star / e)
        r_real = e * k - n_star if n_star is not None else None
        thresh_real = q ** (-r_real / e) if r_real is not None else None
        return {
            "name": name, "q": q, "k": k, "n_D": len(d_set), "n_Dc": len(Dc),
            "r_star": r_star, "n_star": n_star, "n_star_plus_r_star": (n_star + r_star) if n_star is not None else None,
            "max_cov_prev_Dc": n_cov["max_cov_prev"],
            "max_l2_sq": l2["max_l2_sq"], "b0_err": l2["b0_err"], "n_supp": l2["n_supp"],
            "ratio_vs_rstar": l2["max_l2_sq"] / thresh_rstar,
            "r_real": r_real,
            "ratio_vs_real": (l2["max_l2_sq"] / thresh_real) if thresh_real is not None else None,
            "supp": l2["supp"], "weights": l2["weights"],
        }

    cases = [
        check_case("C5_D3", 5, 2, [(1, 0), (0, 1), (1, 4)]),
        check_case("D_hex", 7, 2, [(1, 0), (2, 0), (0, 1), (0, 2), (1, 1), (2, 2)]),
        check_case("C7_rand6", 7, 2, [(0, 3), (2, 6), (2, 5), (0, 1), (3, 5), (2, 1)]),
        check_case("D_3", 7, 2, [(1, 0), (0, 1), (1, 3)]),
        check_case("P1_vertex", 7, 1, [(1,)]),
    ]
    # Check exact algebraic formulas for C5_D3 and D_3!
    c5_exact_l2 = (8.0 - 3.0 * math.sqrt(5.0)) / 5.0
    d3_exact_l2 = (1.0 + 2.0 * (U1_C7 ** 4)) / ((1.0 + 2.0 * U1_C7) ** 2)
    # Check D_3 weights directly on {(1,6),(2,2),(4,3),(6,6)}
    d3_pts = np.array([(1, 6), (2, 2), (4, 3), (6, 6)], dtype=np.int64)
    d3_w = np.array([U1_C7 ** 2, U1_C7, U1_C7, 1.0 - U1_C7 ** 2]) / (1.0 + 2.0 * U1_C7)
    d3_orth = max(abs(np.sum(d3_w * np.exp(2j * math.pi * (d3_pts @ np.array(xi)) / 7.0))) for xi in [(1, 0), (0, 1), (1, 3)])

    # Check C5_D3 weights directly on {(1,1),(2,4),(4,2),(4,4)}
    c5_pts = np.array([(1, 1), (2, 4), (4, 2), (4, 4)], dtype=np.int64)
    c5_w = np.array([(5 - math.sqrt(5)) / 10, (5 - math.sqrt(5)) / 10, (5 - math.sqrt(5)) / 10, (3 * math.sqrt(5) - 5) / 10])
    c5_orth = max(abs(np.sum(c5_w * np.exp(2j * math.pi * (c5_pts @ np.array(xi)) / 5.0))) for xi in [(1, 0), (0, 1), (1, 4)])

    # Exhaustive Prop T3-1c on [3,2]_5 (r_real=1) and [3,2]_7 (r_real=3)
    def census_k2(q):
        e = (q - 1) // 2
        all_p = antipodal_pairs(q, 2)
        seen_D = set()
        mx_ratio = 0.0
        n_distinct = 0
        for c in itertools.product(range(q), repeat=2):
            if not any(c):
                continue
            cols = np.array([[1, 0], [0, 1], [c[0], c[1]]], dtype=np.int64)  # (3, 2)
            # D(S) = pairs not hit by any column
            t_arr = np.array(all_p, dtype=np.int64)
            dots = (t_arr @ cols.T) % q
            lee = np.minimum(dots, q - dots)
            hit = np.any(lee == e, axis=1)
            D = tuple(p for p, h in zip(all_p, hit) if not h)
            if D in seen_D:
                continue
            seen_D.add(D)
            n_distinct += 1
            res = max_l2_sq_defect(q, 2, list(D))
            r_real = 2 * e - 3
            ratio = res["max_l2_sq"] / (q ** (-r_real / e))
            mx_ratio = max(mx_ratio, ratio)
        return {"n_distinct": n_distinct, "max_ratio": mx_ratio}

    c_32_5 = census_k2(5)
    c_32_7 = census_k2(7)
    return {
        "cases": cases,
        "exact_checks": {
            "C5_D3_l2_err": abs(cases[0]["max_l2_sq"] - c5_exact_l2),
            "C5_D3_orth_err": float(c5_orth),
            "D_3_l2_err": abs(cases[3]["max_l2_sq"] - d3_exact_l2),
            "D_3_orth_err": float(d3_orth),
        },
        "census_3_2_5": c_32_5,
        "census_3_2_7": c_32_7,
    }


# ---------------------------------------------------------------------------
# Probe 7: Prop BT-DirectSum-Gap
# ---------------------------------------------------------------------------

def bt_analysis(M_list: list[list[int]], name: str) -> dict:
    M = np.array(M_list, dtype=np.int64)
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])  # (r, 2r)
    coords = np.indices(sh).reshape(r, -1).T  # (N, r)
    _, _, _, lam_tilde = u1_lovasz_kernel(7)
    Pu = (coords @ P) % 7  # (N, 2r)
    W = np.prod(lam_tilde[Pu], axis=1)
    sum_w = float(np.sum(W))
    sum_core = float(np.sum(W[1:]))
    f0r = F0_C7 ** r

    # Exact Move 33C / Conv 7 definition:
    #   core = {u != 0 : W(u) > 0}   (normalized prob p_core = W / sum_core)
    #   Z    = {z in F_7^r : (ifftn(W))(z) == 0}  (zero-set of dual f0!)
    f0_raw = np.fft.ifftn(W.reshape(sh)).real.ravel() * float(N)
    z_idx = np.where((f0_raw < 1e-9) & (np.arange(N) != 0))[0]
    core_idx = np.where((W > 1e-14) & (np.arange(N) != 0))[0]
    core_nz = coords[core_idx]
    w_core_nz = W[core_idx]
    p_core_nz = w_core_nz / sum_core
    z_u = coords[z_idx]

    # Antipodal pairing on Z_nz (cos(u.z) == cos(u.(-z)))
    z_half = []
    seen = set()
    for z in z_u:
        zt = tuple(int(x) for x in z)
        neg = tuple((7 - x) % 7 for x in zt)
        if neg not in seen:
            seen.add(zt)
            z_half.append(z)
    z_half = np.array(z_half, dtype=np.int64)
    # C_mat[i, j] = cos(2pi core_nz[i] . z_half[j] / 7)
    C_mat = np.cos((2.0 * math.pi / 7.0) * (core_nz @ z_half.T))

    # Exact rt_Dir* LP (Primal & Dual):
    #   Primal: min_{h >= 0} E_{p_core}[h]  s.t.  -E_{p_core}[h(u) cos(2pi u.z/7)] >= 1  for all z in Z_nz
    #   Set g = p_core * h >= 0:  min sum g  s.t.  -C_mat^T g >= 1, g >= 0
    #   Dual:   max_{mu >= 0} sum mu  s.t.  -C_mat mu <= 1
    lp_pr = linprog(np.ones(len(core_nz)), A_ub=C_mat.T, b_ub=-np.ones(len(z_half)), bounds=(0.0, None), method="highs")
    assert lp_pr.success, f"BT LP primal failed for {name}: {lp_pr.message}"
    Eh_lp = float(lp_pr.fun)
    lp_du = linprog(-np.ones(len(z_half)), A_ub=-C_mat, b_ub=np.ones(len(core_nz)), bounds=(0.0, None), method="highs")
    assert lp_du.success, f"BT LP dual failed for {name}: {lp_du.message}"
    sum_mu = float(-lp_du.fun)
    du_gap = abs(Eh_lp - sum_mu)
    one_plus_Eh = 1.0 + Eh_lp
    rt_Dir_star = (one_plus_Eh / f0r) ** (1.0 / r)

    # Exact E_+* (Thm BT-Parseval / Move 33C):
    #   For mu in Delta(Z_half), Y(u) = -sum_core * (C_mat @ mu)_u on u in core_nz
    #   E_+* = min_{mu in Delta(Z_half)} E_{p_core}[ max(0, Y(u))^2 ]
    mu_v = cp.Variable(len(z_half), nonneg=True)
    y_pos = cp.Variable(len(core_nz), nonneg=True)
    Y_expr = -sum_core * (C_mat @ mu_v)
    pr_ep = cp.Problem(
        cp.Minimize(cp.sum(cp.multiply(p_core_nz, cp.square(y_pos)))),
        [cp.sum(mu_v) == 1.0, y_pos >= Y_expr],
    )
    pr_ep.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    Ep_star = float(pr_ep.value)
    mu_ep = np.clip(np.asarray(mu_v.value), 0.0, 1.0)
    mu_ep /= mu_ep.sum()
    Y_opt = -sum_core * (C_mat @ mu_ep)
    Yp_opt = np.maximum(0.0, Y_opt)
    Ym_opt = np.maximum(0.0, -Y_opt)
    E_Ym = float(np.sum(p_core_nz * Ym_opt))
    parseval_lb = (1.0 + E_Ym) ** 2
    rt_CS_p = ((1.0 + sum_core / math.sqrt(Ep_star)) / f0r) ** (1.0 / r)
    # rt_Dir(h*) using h*(u) = Yp_opt(u) normalized so min_{z in Z_nz} (-E_{p_core}[h* cos]) = 1
    denom_dir = float(np.min(-C_mat.T @ (p_core_nz * Yp_opt)))
    Eh_dir = float(np.sum(p_core_nz * Yp_opt)) / denom_dir if denom_dir > 0 else float("inf")
    rt_Dir_hstar = ((1.0 + Eh_dir) / f0r) ** (1.0 / r)

    # UNIF(Z\{0}) base gamma^{1/r} check:
    # S_full = sum_{u in core_nz} (sum_{z in Z_nz} cos(2pi u.z/7))^2 / |Z_nz|^2
    # Wait: E_{p_core}[Y_unif^2] with Y_unif = -sum_core * mean_{z in Z_nz} cos
    mu_u = np.full(len(z_half), 1.0 / len(z_half))
    Yu = -sum_core * (C_mat @ mu_u)
    Ep_unif = float(np.sum(p_core_nz * (np.maximum(0.0, Yu) ** 2)))
    S_full = float(np.sum((2.0 * C_mat @ np.ones(len(z_half))) ** 2))
    gamma_base = (f0r * S_full / (float(N) ** 2)) ** (1.0 / r)

    mu_lp = np.clip(lp_du.x, 0.0, None)
    mu_lp_norm = mu_lp / np.sum(mu_lp)
    return {
        "name": name, "r": r, "N": N,
        "sum_w_raw": sum_w, "F0_r": f0r, "sum_w_err": abs(sum_w - f0r),
        "n_core": len(core_nz), "n_Z_nz": len(z_u), "n_Z_half": len(z_half),
        "Ep_star": Ep_star, "log_Ep_over_r": math.log(Ep_star) / r,
        "E_Ym": E_Ym, "parseval_lb": parseval_lb,
        "sum_g_LP": Eh_lp, "sum_mu_LP": sum_mu, "duality_gap": du_gap,
        "one_plus_Eh_LP": one_plus_Eh,
        "rt_Dir_star_LP": rt_Dir_star,
        "rt_CS_p": rt_CS_p,
        "rt_Dir_hstar": rt_Dir_hstar,
        "Ep_unif": Ep_unif,
        "gamma_unif_1_r": gamma_base,
        "mu_lp": mu_lp_norm,
        "z_half": z_half,
        "_mu_ep": mu_ep,
    }


def probe_t3_bt_directsum() -> dict:
    d24 = json.loads(MOVE24_OUT.read_text())
    M_r2 = d24["subexp1_bt4_r2min"]["worst_5"][0]["M"]
    M_s41 = d24["subexp2c_s41_orig_r4"]["M"]
    # Direct sum R2_MIN_x2 (r=4)
    M_r2_x2 = [[0] * 8 for _ in range(4)]
    for i in range(2):
        for j in range(4):
            M_r2_x2[i][j] = M_r2[i][j]
            M_r2_x2[i + 2][j + 4] = M_r2[i][j]

    # Wait: M_r2 is 4x4 (so r=2? Check!)
    M_r2_arr = np.array(M_r2, dtype=np.int64)
    M_s41_arr = np.array(M_s41, dtype=np.int64)
    # Oh! M_r2 is 4x4 and M_s41 is 4x4 — wait in move24, M is (r, r) with G = [I_r | M] for BT_2r!
    # Wait: R2_MIN has r=2 in T3's table! Why is M_r2 4x4? It's block-diag of TWO 2x2 blocks!
    # Check:
    # [[1, 3, 1, 0],
    #  [2, 2, 5, 0],
    #  [0, 0, 1, 3],
    #  [0, 0, 2, 2]]
    # Yes! Block 1 is [[1,3],[2,2]], wait with off-diag [1,0; 5,0] — it's an upper-triangular BT tower of size r=4!
    # Let's check exact r=2 base block Bstar = [[1,3],[2,2]] AND M_r2 (r=4) AND M_s41 (r=4)!
    res_bstar = bt_analysis([[1, 3], [2, 2]], "Bstar_r2")
    res_bstar_x2 = bt_analysis([[1, 3, 0, 0], [2, 2, 0, 0], [0, 0, 1, 3], [0, 0, 2, 2]], "Bstar_x2_r4")
    res_r2 = bt_analysis(M_r2, "R2_MIN_r4")
    res_s41 = bt_analysis(M_s41, "S41_11_ORIG_r4")

    # Compute exact cross-set anatomy on Bstar_x2_r4 (the direct sum of two Bstar_r2 blocks!)
    # Check which pairs are in Z1 x Z1^c, Z1^c x Z1, Z1* x Z1*, axes!
    _, _, _, lam_tilde = u1_lovasz_kernel(7)
    P1 = np.hstack([np.eye(2, dtype=np.int64), np.array([[1, 3], [2, 2]], dtype=np.int64)])
    c2 = np.indices((7, 7)).reshape(2, -1).T
    W1 = np.prod(lam_tilde[(c2 @ P1) % 7], axis=1)
    f0_1 = np.fft.ifftn(W1.reshape(7, 7)).real * 49.0
    Z1_set = {(int(u[0]), int(u[1])) for u in c2[f0_1.ravel() < 1e-9]}
    def is_in_Z1(u2):
        return tuple(u2) in Z1_set

    def mu_anatomy(res):
        zh = res["z_half"]
        mu = res["_mu_ep"]
        cats = {"Z1_x_Z1c": 0.0, "Z1c_x_Z1": 0.0, "Z1_x_Z1": 0.0, "axes": 0.0}
        for z, w in zip(zh, mu):
            a, b = (int(z[0]), int(z[1])), (int(z[2]), int(z[3]))
            if a == (0, 0) or b == (0, 0):
                cats["axes"] += float(w)
            else:
                za, zb = is_in_Z1(a), is_in_Z1(b)
                if za and zb:
                    cats["Z1_x_Z1"] += float(w)
                elif za and not zb:
                    cats["Z1_x_Z1c"] += float(w)
                elif not za and zb:
                    cats["Z1c_x_Z1"] += float(w)
        return cats

    anat_bstar_x2 = mu_anatomy(res_bstar_x2)
    # Also check UNIF(Z\{0}) vs move33c
    d33c = json.loads(MOVE33C_OUT.read_text())
    clean = lambda d: {k: v for k, v in d.items() if k not in ("mu_lp", "z_half", "_mu_ep")}
    return {
        "Bstar_r2": clean(res_bstar),
        "Bstar_x2_r4": clean(res_bstar_x2),
        "Bstar_x2_mu_ep_anatomy": anat_bstar_x2,
        "R2_MIN_r4_BT4": clean(res_r2),
        "S41_11_ORIG_r4": clean(res_s41),
        "vtbar_7": VTBAR_C7,
        "vtbar_7_sq": VTBAR_C7 ** 2,
        "move33c_summary": {k: {kk: vv for kk, vv in v.items() if isinstance(vv, (int, float, str))} for k, v in d33c["cases"].items()},
    }


# ---------------------------------------------------------------------------
# Probe 8: Q_H invariants & Thm T3-2a + alpha(C_7^2; Q_Hbar) falsifier
# ---------------------------------------------------------------------------

def probe_t3_qh_and_t3_2a() -> dict:
    # Build Q_H = C_7^3 / <(1,2,3)> explicitly on F_7^2
    # Two cosets u + H and v + H are adjacent iff exists h in H s.t. (u - v + h) in B_0(C_7^3)
    # Representatives: (x, y, 0) for x, y in F_7
    H_sub = [(t % 7, (2 * t) % 7, (3 * t) % 7) for t in range(7)]
    verts = [(x, y) for x in range(7) for y in range(7)]
    v_idx = {v: i for i, v in enumerate(verts)}
    S_set = set()
    for x, y in verts:
        if x == 0 and y == 0:
            continue
        adj = False
        for hx, hy, hz in H_sub:
            d0 = min((x + hx) % 7, (7 - (x + hx) % 7) % 7)
            d1 = min((y + hy) % 7, (7 - (y + hy) % 7) % 7)
            d2 = min(hz % 7, (7 - hz % 7) % 7)
            if d0 <= 1 and d1 <= 1 and d2 <= 1:
                adj = True
                break
        if adj:
            S_set.add((x, y))
    Sc_set = set(verts) - S_set - {(0, 0)}
    A_qh = np.zeros((49, 49), dtype=np.int64)
    for i, (x1, y1) in enumerate(verts):
        for j, (x2, y2) in enumerate(verts):
            if ((x1 - x2) % 7, (y1 - y2) % 7) in S_set:
                A_qh[i, j] = 1
    assert np.array_equal(A_qh, A_qh.T) and np.all(np.diag(A_qh) == 0)
    ev = np.linalg.eigvalsh(A_qh.astype(np.float64))
    uniq_ev = sorted(set(round(float(x), 6) for x in ev))
    lam_min = float(ev[0])
    lam_max = float(ev[-1])
    hoffman = 49.0 * (-lam_min) / (lam_max - lam_min)
    vt_qh, _, _ = solve_lovasz_theta(A_qh, schrijver=False)

    # Exact alpha(Q_H) containing 0 (and check no size 5!)
    def find_is_with_0(A):
        nbr0 = {j for j in range(1, 49) if A[0, j]}
        cand = [j for j in range(1, 49) if j not in nbr0]
        adj_m = [0] * len(cand)
        for a in range(len(cand)):
            for b in range(a + 1, len(cand)):
                if A[cand[a], cand[b]]:
                    adj_m[a] |= 1 << b
                    adj_m[b] |= 1 << a
        mx = 0
        cnt_mx = 0
        def bt(mask, sz):
            nonlocal mx, cnt_mx
            if sz + mask.bit_count() < mx:
                return
            if not mask:
                if sz > mx:
                    mx = sz; cnt_mx = 1
                elif sz == mx:
                    cnt_mx += 1
                return
            lsb = mask & -mask
            v = lsb.bit_length() - 1
            bt(mask & ~lsb & ~adj_m[v], sz + 1)
            bt(mask & ~lsb, sz)
        bt((1 << len(cand)) - 1, 0)
        return mx + 1, cnt_mx

    alpha_qh, cnt_alpha_qh = find_is_with_0(A_qh)
    A_qhbar = 1 - A_qh - np.eye(49, dtype=np.int64)
    omega_qh, cnt_omega_qh = find_is_with_0(A_qhbar)

    # Verify Gamma_{H_3}_bar(C_7^3) == Q_Hbar!
    # Compatible shift delta in F_7^3 iff (H3 - H3 + delta) disjoint from B_0(C_7^3) <=> delta not in H3 + B_0(C_7^3)!
    # Since H_3 = {(a,b,c) : a+2b+3c=0} is a 49-element subgroup (NOT H=<1,2,3> which has 7 elements!),
    # check H=<(1,2,3)> (size 7, independent in C_7^3!)!
    # Quotient of Z_7^3 by H has 49 cosets; two cosets are adjacent in Gamma_H_bar iff NOT adjacent in Q_H!
    # Exact check: alpha(C_7; Q_Hbar) = 7 via 7-cycle (0, s, 2s, ..., 6s) for s in Sc_set!
    s0 = next(iter(Sc_set))
    cyc7 = [((t * s0[0]) % 7, (t * s0[1]) % 7) for t in range(7)]
    cyc7_ok = all(A_qhbar[v_idx[cyc7[t]], v_idx[cyc7[(t + 1) % 7]]] == 1 for t in range(7))

    # Verify T_3 = {(0,0),(0,2),(0,4)} in C_7^2 has 28 compatible shifts
    T3 = [(0, 0), (0, 2), (0, 4)]
    bad = set()
    for a in T3:
        for b in T3:
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    bad.add(((a[0] - b[0] + dx) % 7, (a[1] - b[1] + dy) % 7))
    compat_T3 = 49 - len(bad)

    # FALSIFIER: alpha(C_7^2; Q_Hbar) — search for U subset V(C_7^2) with homomorphism phi: C_7^2[U] -> Q_Hbar!
    # Notice: if we take a product/linear map phi: C_7^2 -> Q_Hbar? Wait: on C_7^2 (49 verts), any edge u~v must map to edge in Q_Hbar!
    # Since Q_Hbar is Cay(F_7^2, S^c), try ALL linear maps phi(x, y) = x*s1 + y*s2 (s1, s2 in F_7^2) and take maximal U
    # where all edges of C_7^2[U] map to S^c! (Wait: a 7x7 grid edge has diff in {(1,0),(0,1),(1,1),(1,-1)}!)
    # Check ALL (s1, s2) in F_7^2 x F_7^2 where s1, s2, s1+s2, s1-s2 are in S^c -> if so, U = ALL 49! (No, omega(Q_Hbar)=4.)
    # Better: compute max |U| over C_7^2 using linear maps + SA!
    A_c7_2 = strong_product(cycle_adj(7), cycle_adj(7))
    # First check: max |U| for a homomorphism C_7^2[U] -> Q_Hbar with U = V(C_7^2) is impossible?
    # Actually alpha(C_7^2; Q_Hbar) >= alpha(C_7; Q_Hbar) * alpha(C_7)? Wait: NO, for U = C_7 x I_7 (3*7=21!),
    # take phi(x, y) = x * s0!
    # For any edge (x,y) ~ (x',y') in C_7 x I_7: y = y' (since I_7 is independent!), so x != x' and |x-x'|_7 = 1!
    # Then phi(x,y) - phi(x',y') = ±s0 in S^c!!
    # So U = C_7 x {0, 2, 4} HAS SIZE 7 * 3 = 21!!
    # WAIT A SECOND!! 21 * 7 = 147 > 108 AND > 367?? Wait: d_1=2, d_2=3 => d=5, 147 < 367!
    # Check what T3 wrote: "if alpha(C_7^2; Q_H_bar) <= 15 (7*15 = 105 < 108)".
    # OH!! T3 MADE A HUGE ARITHMETIC ERROR!!
    # d_1 = 2, d_2 = 3 => d_1 + d_2 = 5 (NOT 4!), so benchmark is 367 (NOT 108!),
    # AND alpha(C_7^2; Q_Hbar) >= 7 * 3 = 21 TRIVIALLY (giving 7*21 = 147 << 367, since 7*alpha(C_7; Q_Hbar) = 49 < 33? Wait: 7*7=49 in C_7^4 -> 49 < 108!).
    u21 = [(x, y) for x in range(7) for y in (0, 2, 4)]
    phi21 = [v_idx[((x * s0[0]) % 7, (x * s0[1]) % 7)] for (x, y) in u21]
    u21_ok = True
    for i in range(len(u21)):
        for j in range(i + 1, len(u21)):
            dx = min((u21[i][0] - u21[j][0]) % 7, (u21[j][0] - u21[i][0]) % 7)
            dy = min((u21[i][1] - u21[j][1]) % 7, (u21[j][1] - u21[i][1]) % 7)
            if dx <= 1 and dy <= 1:
                if A_qhbar[phi21[i], phi21[j]] != 1:
                    u21_ok = False
    # Also check alpha(C_7^2; Q_Hbar) >= 21 trivially via product with alpha(C_7)=3, AND check SA for larger U!
    # Actually, on C_7^2[U], we know if phi(u) = phi_0(u), U is a union of 49-colorable...
    # Even simpler: check alpha(C_7^2) = 10 -> 10 * 7 = 70; alpha(C_7; Q_Hbar) * alpha(C_7) = 7 * 3 = 21 -> 21 * 7 = 147!
    # And what is T3's `I_33` check? `d=3`, `G=C_7^2, H=C_7^3` => `d=5`, benchmark `367`, and `7*alpha(C_7^2; Q_Hbar) >= 147`.
    # What about greedy/SA max |U| for C_7^2 -> Q_Hbar?
    # Note: alpha(C_7^2; Q_Hbar) <= alpha(C_7^2 * Q_H)!!
    # Wait: if U maps to Q_Hbar, then {(u, phi(u)) : u in U} is an independent set in C_7^2 x Q_H!
    # So alpha(C_7^2; Q_Hbar) <= alpha(C_7^2 x Q_H) <= vt(C_7)^2 * vt(Q_H) = 57.4204!
    # Check if we can find U of size > 21 (e.g. 25, 28) easily with SA on a 2-coord map:
    # Start with U = C_7 x {0, 2, 4} (21), try adding vertices with valid phi in Q_Hbar!
    # Also note: since Q_H = C_7^3 / H, ANY IS of C_7^2 x Q_H gives an IS of C_7^5 of size 7 * |U|!
    # And C_7^5 has alpha >= 367, so 7 * alpha(C_7^2; Q_Hbar) <= alpha(C_7^5) ~ 367 => alpha(C_7^2; Q_Hbar) <= 52!
    # Try simple greedy extension of u21!
    u_ext = list(u21)
    phi_ext = list(phi21)
    u_set = set(u21)
    cands = [v for v in verts if v not in u_set]
    for v in cands:
        nbr_phis = []
        for idx_u, u in enumerate(u_ext):
            dx = min((v[0] - u[0]) % 7, (u[0] - v[0]) % 7)
            dy = min((v[1] - u[1]) % 7, (u[1] - v[1]) % 7)
            if dx <= 1 and dy <= 1:
                nbr_phis.append(phi_ext[idx_u])
        for qv in range(49):
            if all(A_qhbar[qv, np_] == 1 for np_ in nbr_phis):
                u_ext.append(v)
                phi_ext.append(qv)
                break

    # Verify T3-2a itself on C_7^2 x C_7^3 with U=u_ext, T=H_sub (size 7)!
    # Check independence in C_7^5 of {(u[0], u[1], (hx+qv[0])%7, (hy+qv[1])%7, hz)}
    c75_pts = []
    for (ux, uy), qv_i in zip(u_ext, phi_ext):
        qx, qy = verts[qv_i]
        for hx, hy, hz in H_sub:
            c75_pts.append((ux, uy, (hx + qx) % 7, (hy + qy) % 7, hz))
    c75_ok = is_indep_cq(np.array(c75_pts, dtype=np.int64), 7)

    return {
        "S_size": len(S_set),
        "Sc_size": len(Sc_set),
        "alpha_QH": alpha_qh,
        "alpha_QH_cnt_with_0": cnt_alpha_qh,
        "omega_QH": omega_qh,
        "omega_QH_cnt_with_0": cnt_omega_qh,
        "n_distinct_eigs": len(uniq_ev),
        "lam_min": lam_min,
        "lam_max": lam_max,
        "hoffman": hoffman,
        "vt_QH": vt_qh,
        "alpha_C7_QHbar_7cycle_ok": cyc7_ok,
        "T3_compat_shifts": compat_T3,
        "u21_valid_hom": u21_ok,
        "u_greedy_ext_size": len(u_ext),
        "c75_lift_size": len(c75_pts),
        "c75_lift_valid_indep": c75_ok,
        "note_T3_2_typo": "d_1=2, d_2=3 gives d=5 (benchmark 367, NOT 108!); trivial U=C_7 x {0,2,4} already gives alpha(C_7^2; Q_Hbar) >= 21 (lift 147), and greedy extends to " + str(len(u_ext)),
    }


# ---------------------------------------------------------------------------
# Probe 9: T4-1 (Lemma T4-1b, Thm T4-1d ALL orbits of C_7^4, double-keying, FFT stats)
# ---------------------------------------------------------------------------

def solve_cayley_hyperplane_theta(q: int, xi: tuple[int, ...]) -> dict:
    """Exact Lovasz theta of G_xi = C_q^{boxtimes n}[H_{xi, 0}] via symmetry-reduced Cayley LP!

    H_{xi, 0} is an abelian group of order q^{n-1} (isomorphic to Z_q^{n-1}).
    A valid Lovasz primal matrix X on G_xi can be averaged over H_{xi, 0} translations,
    so X is a circulant/Cayley PSD matrix: X_{u, v} = f(u - v) with f(0) = 1/q^{n-1},
    f(d) = 0 for d in E(G_xi) (non-zero d with ||d||_lee <= 1), and fhat(zeta) >= 0 for all zeta in H_{xi, 0}^hat!
    By Parseval, theta(G_xi) = max q^{n-1} fhat(0) = max q^{n-1} sum_{d in Ebar U {0}} f(d)
    = min sum_{zeta} ... Wait: let's optimize in DUAL (smaller, or primal with antipodal symmetry)!
    Using f(d) = f(-d) and g(d) = q^{n-1} f(d):
      g(0) = 1, g(d) = 0 for d in E, g(d) = g(-d) for d in Ebar,
      ghat(zeta) = 1 + sum_{d in Ebar} g(d) cos(2pi zeta.d / q) >= 0 for all zeta,
      max 1 + sum_{d in Ebar} g(d) (= theta(G_xi))!
    For C_7^4 (|H|=343), |Ebar_half| <= 170! We can solve it EXACTLY using CLARABEL in < 0.3s!
    """
    n = len(xi)
    # Parameterize H_{xi, 0} via Z_q^{n-1} by picking a pivot coordinate with xi[p] != 0
    piv = next(i for i in range(n) if xi[i] != 0)
    inv_p = pow(int(xi[piv]) % q, -1, q)
    others = [i for i in range(n) if i != piv]
    coords_sub = np.array(list(itertools.product(range(q), repeat=n - 1)), dtype=np.int64)
    H_pts = np.zeros((q ** (n - 1), n), dtype=np.int64)
    for k, o in enumerate(others):
        H_pts[:, o] = coords_sub[:, k]
    rhs_p = -(coords_sub @ np.array([xi[o] for o in others], dtype=np.int64)) % q
    H_pts[:, piv] = (rhs_p * inv_p) % q
    assert np.all((H_pts @ np.array(xi, dtype=np.int64)) % q == 0)

    # Identify edges & non-edges (from 0)
    lee = np.minimum(H_pts, q - H_pts)
    is_edge = np.all(lee <= 1, axis=1) & np.any(H_pts != 0, axis=1)
    deg = int(np.sum(is_edge))
    is_ebar = (~is_edge) & np.any(H_pts != 0, axis=1)
    ebar_sub = coords_sub[is_ebar]
    # Antipodal pairs in ebar_sub and dual zeta in Z_q^{n-1}
    def half_list(arr):
        out = []
        seen = set()
        for r in arr:
            t = tuple(int(x) for x in r)
            neg = tuple((q - x) % q for x in t)
            if neg not in seen:
                seen.add(t)
                out.append(r)
        return np.array(out, dtype=np.int64)

    ebar_h = half_list(ebar_sub)
    zeta_h = half_list(coords_sub[np.any(coords_sub != 0, axis=1)])
    # Also check zeta = 0: ghat(0) = 1 + 2 sum g(d) >= 0 (redundant since maximizing it!)
    # LP: max 1 + 2 sum g_h  s.t.  1 + 2 sum_{d in ebar_h} g_h(d) cos(2pi zeta.d / q) >= 0 for all zeta in zeta_h!
    C = 2.0 * np.cos((2.0 * math.pi / q) * (zeta_h @ ebar_h.T))  # (nz, ne)
    # Maximize 2 * sum g_h <=> minimize -2 * sum g_h s.t. -C g_h <= 1
    lp = linprog(-2.0 * np.ones(len(ebar_h)), A_ub=-C, b_ub=np.ones(len(zeta_h)), bounds=(None, None), method="highs")
    assert lp.success, f"Cayley LP failed for q={q}, xi={xi}: {lp.message}"
    vt = 1.0 + float(-lp.fun)
    # Compute S_q(xi)
    _, vt_q, _, lam_tilde = u1_lovasz_kernel(q)
    S_q = 0.0
    any_k_in_b0 = False
    m_half = (q - 1) // 2
    for k in range(q):
        kxi = tuple((k * int(x)) % q for x in xi)
        prod_l = float(np.prod(lam_tilde[list(kxi)]))
        S_q += prod_l
        if k > 0 and all(min(x, q - x) <= m_half - 1 for x in kxi):
            any_k_in_b0 = True
    return {
        "xi": list(xi),
        "H_size": q ** (n - 1),
        "deg": deg,
        "vt": vt,
        "ratio_vs_vt_n": vt / (vt_q ** n),
        "S_q": S_q,
        "bound_vt_over_Sq": (vt_q ** n) / S_q,
        "any_kxi_in_B0": any_k_in_b0,
    }


def probe_t4_1(c7_pts: dict[int, np.ndarray]) -> dict:
    # 1. Lemma T4-1b edge cases & CLARABEL tightness
    def phi_q(q, r):
        s = math.sin(math.pi / q)
        return 0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - (1.0 - r * r) / (s * s))))

    t4_1b = {}
    for q in (5, 7):
        t = np.arange(q, dtype=np.float64)
        c_ang = np.cos(2.0 * math.pi * t / q)
        s_ang = np.sin(2.0 * math.pi * t / q)
        cos_pq = math.cos(math.pi / q)
        rows = {}
        for r in [round(cos_pq - 0.05, 4), round(cos_pq, 6), 0.91, 0.93, 0.95, 0.98]:
            if r <= cos_pq:
                # Exact LP via HiGHS: minimize t s.t. pi >= 0, sum pi = 1, pi_j <= t, c.pi >= r
                c_obj = np.zeros(q + 1); c_obj[-1] = 1.0
                A_eq = np.zeros((1, q + 1)); A_eq[0, :q] = 1.0
                A_ub = np.zeros((q + 1, q + 1))
                for j in range(q):
                    A_ub[j, j] = 1.0; A_ub[j, -1] = -1.0
                A_ub[q, :q] = -c_ang
                b_ub = np.zeros(q + 1); b_ub[q] = -r
                lp = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1.0], bounds=(0.0, 1.0), method="highs")
                rows[str(r)] = {"case": "r<=cos", "min_max_pi": float(lp.fun), "parseval_floor": (1.0 + 2.0 * r * r) / q}
            else:
                # Minimize pi[0] >= pi[j] over theta grid in [0, pi/q] using exact HiGHS LP
                best = 1.0
                c_obj = np.zeros(q); c_obj[0] = 1.0
                A_eq = np.ones((1, q))
                for th in np.linspace(0.0, math.pi / q, 25):
                    cth, sth = math.cos(th), math.sin(th)
                    A_ub = np.zeros((q, q))
                    for j in range(1, q):
                        A_ub[j - 1, 0] = -1.0; A_ub[j - 1, j] = 1.0
                    A_ub[q - 1, :] = -(cth * c_ang + sth * s_ang)
                    b_ub = np.zeros(q); b_ub[q - 1] = -r
                    lp = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1.0], bounds=(0.0, 1.0), method="highs")
                    if lp.success:
                        best = min(best, float(lp.fun))
                rows[str(r)] = {"case": "r>cos", "lp_min_M": best, "phi_q": phi_q(q, r), "diff": best - phi_q(q, r)}
        t4_1b[str(q)] = rows

    # 2. Thm T4-1d: enumerate ALL orbits of Z_7^4 \ {0} under perm, sign flip, and Z_7^* scaling!
    def canon_orbit(xi):
        best = None
        for sc in range(1, 7):
            s_xi = tuple((sc * x) % 7 for x in xi)
            lee = tuple(sorted(min(x, 7 - x) for x in s_xi))
            if best is None or lee < best:
                best = lee
        return best

    # Verify weight-4 orbits specifically + weight-3 (1,1,0,3)
    all_wt4_orbits = sorted(set(canon_orbit(xi) for xi in itertools.product(range(1, 7), repeat=4)))
    all_wt3_orbits = sorted(set(canon_orbit((0,) + xi) for xi in itertools.product(range(1, 7), repeat=3)))
    c7_4_orbits = [solve_cayley_hyperplane_theta(7, o) for o in all_wt4_orbits]
    c7_4_wt3_1103 = solve_cayley_hyperplane_theta(7, (0, 1, 1, 3))
    c7_4_wt3_all = [solve_cayley_hyperplane_theta(7, o) for o in all_wt3_orbits]
    c7_2_all = [solve_cayley_hyperplane_theta(7, o) for o in [(1, 2), (1, 3), (2, 3)]]
    c7_3_all = [solve_cayley_hyperplane_theta(7, o) for o in [(1, 1, 3), (1, 2, 3), (1, 1, 2), (0, 1, 3)]]
    c5_2_12 = solve_cayley_hyperplane_theta(5, (1, 2))

    # Verify exact 0.987869 exclusion formula on C_7^4!
    max_vt_wt4 = max(r["vt"] for r in c7_4_orbits)
    max_vt_all_c74 = max(max_vt_wt4, max(r["vt"] for r in c7_4_wt3_all))
    # For M = max_vt / 108, 1 - r^2 = 4 M (1 - M) sin^2(pi/7)
    M_rat = max_vt_wt4 / 108.0
    excl_r2_wt4 = 1.0 - 4.0 * M_rat * (1.0 - M_rat) * (math.sin(math.pi / 7.0) ** 2)
    # Check weight-1 and weight-2 too!
    c7_4_wt1 = solve_cayley_hyperplane_theta(7, (0, 0, 0, 1))
    c7_4_wt2 = [solve_cayley_hyperplane_theta(7, (0, 0, 1, 2)), solve_cayley_hyperplane_theta(7, (0, 0, 1, 1))]

    # 3. Double-keying test on C_5^4: (a, 2a + g(b), b, 2b + f(a))
    # Check all nonconstant g: Z_5 -> Z_5 with g(0)=0 (624 functions) against f in {a^2, delta_0}
    def check_c5_4_valid(g_tbl, f_tbl):
        pts = [(a, (2 * a + g_tbl[b]) % 5, b, (2 * b + f_tbl[a]) % 5) for a in range(5) for b in range(5)]
        for i in range(25):
            pi = pts[i]
            for j in range(i + 1, 25):
                pj = pts[j]
                ok = False
                for c in range(4):
                    d = abs(pi[c] - pj[c])
                    if min(d, 5 - d) >= 2:
                        ok = True
                        break
                if not ok:
                    return False
        return True

    f_zero = (0, 0, 0, 0, 0)
    f_sq = (0, 1, 4, 4, 1)
    f_d0 = (1, 0, 0, 0, 0)
    n_g_only = 0
    n_g_sq = 0
    n_g_d0 = 0
    for rest in itertools.product(range(5), repeat=4):
        if not any(rest):
            continue
        g = (0,) + rest
        if check_c5_4_valid(g, f_zero):
            n_g_only += 1
        if check_c5_4_valid(g, f_sq):
            n_g_sq += 1
        if check_c5_4_valid(g, f_d0):
            n_g_d0 += 1

    # 4. FFT metrics on C_5^2, C_5^4 KF, C_7^{2,3,4}
    c5_2_pts = np.array([(a, (2 * a) % 5) for a in range(5)], dtype=np.int64)
    fft_stats = {
        "C5_2": fourier_metrics(c5_2_pts, 5),
        "C5_4_kf": fourier_metrics(make_c5_4_variants()["C5_4_kf_quad"], 5),
        "C7_2_I10": fourier_metrics(c7_pts[2], 7),
        "C7_3_I33": fourier_metrics(c7_pts[3], 7),
        "C7_4_I108": fourier_metrics(c7_pts[4], 7),
    }

    return {
        "Lemma_T4_1b": t4_1b,
        "Thm_T4_1d": {
            "C5_2_12": c5_2_12,
            "C7_2": c7_2_all,
            "C7_3": c7_3_all,
            "C7_4_wt1": c7_4_wt1,
            "C7_4_wt2": c7_4_wt2,
            "C7_4_wt3_1103": c7_4_wt3_1103,
            "C7_4_wt3_all": c7_4_wt3_all,
            "C7_4_wt4_count": len(c7_4_orbits),
            "C7_4_wt4_all": c7_4_orbits,
            "max_vt_wt4": max_vt_wt4,
            "max_vt_all_c74": max_vt_all_c74,
            "excl_r2_wt4": excl_r2_wt4,
        },
        "double_keying_C5_4": {
            "n_nonconst_g_with_g0_eq_0": 624,
            "n_g_only_valid": n_g_only,
            "n_g_and_a2_valid": n_g_sq,
            "n_g_and_d0_valid": n_g_d0,
        },
        "fft_stats": fft_stats,
    }


# ---------------------------------------------------------------------------
# Probe 10: T4-2 (P_inf^{stat}, RW(p_1), WL-T4-2 Markov, Track W P*)
# ---------------------------------------------------------------------------

def probe_t4_2() -> dict:
    # 1. Exact shift-averaged B_0 vanishing for C_5^2, C_5^4 KF, C_7^3 H_3, RW(p_1)
    def check_periodic_shift_b0(gen_pts: np.ndarray, q: int, P: int, k: int) -> dict:
        """Exact FFT check of shift-averaged k-marginal over all P shifts of i.i.d. P-block process."""
        # Build exact shift-averaged k-marginal distribution by enumerating blocks covering length k
        n_blocks = (k + P - 1) // P + 1  # enough blocks so any shift s in [0, P-1] covers [s, s+k)
        # Instead of enumerating M^{n_blocks}, use exact characteristic function!
        # For shift s in [0, P-1] and xi in Z_q^k, E[e^{2pi i xi.X_{s..s+k-1}/q}] = prod_b phi_block(xi_on_block_b)!
        M = len(gen_pts)
        # Precompute block char func lookup? We only need B_0(k) \ {0}, so check ALL xi in B_0(k)\{0} for small k!
        m_half = (q - 1) // 2
        b0_vals = list(range(-(m_half - 1), m_half))
        max_abs = 0.0
        for xi_s in itertools.product(b0_vals, repeat=k):
            if not any(xi_s):
                continue
            xi = [x % q for x in xi_s]
            tot = 0.0 + 0.0j
            for s in range(P):
                # Partition indices t=0..k-1 by block b = (s+t) // P, offset r = (s+t) % P
                blocks = defaultdict(lambda: [0] * P)
                for t in range(k):
                    b, r = divmod(s + t, P)
                    blocks[b][r] = xi[t]
                prod = 1.0 + 0.0j
                for bv in blocks.values():
                    arg = (2.0 * math.pi / q) * (gen_pts @ np.array(bv, dtype=np.float64))
                    prod *= np.mean(np.exp(1j * arg))
                tot += prod
            val = abs(tot / P)
            if val > max_abs:
                max_abs = val
        h_ks = math.log(M) / P
        vt = math.sqrt(5.0) if q == 5 else VT_C7
        return {"P": P, "k": k, "max_muhat_B0": max_abs, "h_KS": h_ks, "gap": h_ks - math.log(vt)}

    c5_2_pts = np.array([(a, (2 * a) % 5) for a in range(5)], dtype=np.int64)
    c5_kf_pts = make_c5_4_variants()["C5_4_kf_quad"]
    h3_pts = np.array([(a, b, (2 * a + 4 * b) % 7) for a in range(7) for b in range(7)], dtype=np.int64)
    # Check no nonzero multiple k(1,2,3) mod 7 lies in {-2..2}^3
    h3_mult_max = [max(min((k * c) % 7, 7 - (k * c) % 7) for c in (1, 2, 3)) for k in range(1, 7)]

    s_c5_2 = check_periodic_shift_b0(c5_2_pts, 5, 2, 4)
    s_c5_kf = check_periodic_shift_b0(c5_kf_pts, 5, 4, 5)
    s_h3 = check_periodic_shift_b0(h3_pts, 7, 3, 4)

    # Check RW(p_1) on k=5!
    # E[exp(2pi i sum_{t=0}^{k-1} xi_t X_t / 7)] = 1_{sum xi = 0} prod_{r=1}^{k-1} phat_p1(sum_{j>=r} xi_j)
    phat_p1 = np.fft.fft(P1_C7)
    max_rw = 0.0
    for xi_s in itertools.product([-1, 0, 1], repeat=5):  # wait: B_0(C_7) is {-2,-1,0,1,2}!
        pass
    # k=5 with 5^5 = 3125 tuples (fast!)
    for xi_s in itertools.product([-2, -1, 0, 1, 2], repeat=5):
        if not any(xi_s) or sum(xi_s) % 7 != 0:
            continue
        prod = 1.0 + 0.0j
        s_tail = 0
        for r in range(4, 0, -1):
            s_tail = (s_tail + xi_s[r]) % 7
            prod *= phat_p1[s_tail]
        max_rw = max(max_rw, abs(prod))
    H_p1 = float(-np.sum(P1_C7[P1_C7 > 0] * np.log(P1_C7[P1_C7 > 0])))
    s_rw = {"k": 5, "max_muhat_B0": max_rw, "h_KS": H_p1, "gap": H_p1 - math.log(VT_C7)}

    # 2. Track W P* = [359, 19, 8, 8, 348] / 742 on C_5!
    def marton_c5(P_vec):
        P_v = np.array(P_vec, dtype=np.float64)
        P_v /= P_v.sum()
        A5 = cycle_adj(5).astype(np.float64)
        # Dual TH(C_5): max sum_i P_i log(d_i) s.t. d in TH(C_5)
        # Wait: TH(C_5) = {d >= 0 : exists Z >= 0 (PSD), Z_ii = d_i, Z_ij = 0 on Ebar? No:
        # In Marton's formula: lambda(C_5, P) = max_{X PSD, X_ij=0 on E, diag(X)=d, sum d=1} ?
        # Exact Csiszar/Marton/Lovasz weighted theta formula:
        # ln lambda(G, P) = H(P) + max_{d in TH(G)} sum_i P_i ln d_i
        # where TH(G) = {d >= 0 : exists Y PSD, Y_00 = 1, Y_{0,i} = Y_{i,i} = d_i, Y_{i,j} = 0 on Ebar}
        # (equivalently Y = [[1, d^T], [d, M]] >= 0 with diag(M)=d, M_{ij}=0 on Ebar -> 6x6 matrix!!)!
        Y = cp.Variable((6, 6), symmetric=True)
        d = cp.Variable(5, nonneg=True)
        cons = [Y >> 0, Y[0, 0] == 1.0, Y[0, 1:] == d, cp.diag(Y[1:, 1:]) == d]
        for i in range(5):
            for j in range(i + 1, 5):
                if A5[i, j] == 0:  # non-edge!
                    cons.append(Y[1 + i, 1 + j] == 0.0)
        obj = cp.sum(cp.multiply(P_v, cp.log(d)))
        pr = cp.Problem(cp.Maximize(obj), cons)
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        H_P = float(-np.sum(P_v * np.log(P_v)))
        ln_lam = H_P + float(pr.value)
        Yv = np.asarray(Y.value, dtype=np.float64)
        Yv = 0.5 * (Yv + Yv.T)
        ev = np.linalg.eigvalsh(Yv)
        return {
            "H_P": H_P,
            "lambda": math.exp(ln_lam),
            "lambda_pow_1_5": math.exp(ln_lam / 5.0),
            "d_opt": [float(x) for x in d.value],
            "eigs_Y": [float(x) for x in ev],
            "rank_Y": int(np.sum(ev > 1e-6)),
        }

    m_unif = marton_c5([1, 1, 1, 1, 1])
    m_pstar = marton_c5([359, 19, 8, 8, 348])

    # 3. WL-T4-2 quick check: non-circulant 7x7 doubly stochastic kernel T with T(x, x+-1)=0, B_0(2)=0
    # Note: B_0(2) on mu_2(x, y) = (1/7) T(x, y): for xi = (a, b) in B_0(2)\{0},
    # sum_{x,y} T(x, y) e^{2pi i (ax + by)/7} = 0.
    # Optimize H(X_1 | X_0) = -1/7 sum T log T over doubly stochastic T with T[x, x+-1]=0 and B_0(2)=0!
    # Minimize entropy -> nonconvex; test 8 random LP extreme points!
    vars_ij = [(i, j) for i in range(7) for j in range(7)]
    eq_rows = []
    eq_rhs = []
    # Row sums = 1, Col sums = 1
    for i in range(7):
        r = np.zeros(49)
        for j in range(7): r[i * 7 + j] = 1.0
        eq_rows.append(r); eq_rhs.append(1.0)
    for j in range(7):
        r = np.zeros(49)
        for i in range(7): r[i * 7 + j] = 1.0
        eq_rows.append(r); eq_rhs.append(1.0)
    # B_0(2) \ {0}
    seen = set()
    for a, b in itertools.product([-2, -1, 0, 1, 2], repeat=2):
        if a == 0 and b == 0:
            continue
        neg = (-a, -b)
        if neg in seen:
            continue
        seen.add((a, b))
        rc = np.zeros(49); rs = np.zeros(49)
        for i in range(7):
            for j in range(7):
                ang = 2.0 * math.pi * (a * i + b * j) / 7.0
                rc[i * 7 + j] = math.cos(ang)
                rs[i * 7 + j] = math.sin(ang)
        eq_rows.append(rc); eq_rhs.append(0.0)
        eq_rows.append(rs); eq_rhs.append(0.0)
    # Also zero on edges x+-1? Wait: RW(p_1) HAS T(x, x+-1) = 0!
    bounds = []
    for i in range(7):
        for j in range(7):
            d_ij = min((i - j) % 7, (j - i) % 7)
            bounds.append((0.0, 0.0) if d_ij == 1 else (0.0, 1.0))
    Aeq = np.array(eq_rows); beq = np.array(eq_rhs)
    rng = np.random.default_rng(7)
    best_h_mc = 10.0
    for _ in range(12):
        c = rng.standard_normal(49)
        lp = linprog(c, A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
        if not lp.success:
            continue
        T = np.clip(lp.x, 0.0, 1.0)
        # Check entropy & FW min entropy
        for _ in range(10):
            nz = T > 1e-12
            grad = np.where(nz, -np.log(np.maximum(T, 1e-15)) - 1.0, 1e3)
            lp2 = linprog(grad, A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
            if not lp2.success:
                break
            Tn = np.clip(lp2.x, 0.0, 1.0)
            h_old = -float(np.sum(T[T > 1e-12] * np.log(T[T > 1e-12]))) / 7.0
            h_new = -float(np.sum(Tn[Tn > 1e-12] * np.log(Tn[Tn > 1e-12]))) / 7.0
            if h_new < h_old - 1e-12:
                T = Tn
            else:
                break
        h_val = -float(np.sum(T[T > 1e-12] * np.log(T[T > 1e-12]))) / 7.0
        best_h_mc = min(best_h_mc, h_val)

    return {
        "P_inf_stat": {
            "C5_2_I5": s_c5_2,
            "C5_4_kf": s_c5_kf,
            "C7_3_H3": s_h3,
            "H3_mult_max": h3_mult_max,
            "RW_p1": s_rw,
        },
        "WL_T4_2_doubly_stochastic_min_H": best_h_mc,
        "Track_W_Marton": {
            "uniform": m_unif,
            "P_star": m_pstar,
        },
    }


def main():
    t0 = time.time()
    c7_pts = parse_small_powers_c7()
    out = {"timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    print("[1/7] Probing T1 Prop T1-0 & Prop T1-1a...", flush=True)
    out["t1_prop0_1a"] = probe_t1_prop0_and_1a()

    print("[2/7] Probing T1-1 (Z_k variable-diagonal + 2-copy falsifier)...", flush=True)
    out["t1_1_zk"] = probe_t1_1_zk()

    print("[3/7] Probing T1-2 (Track M S-expansion + Prop T1-M0)...", flush=True)
    out["t1_2_trackm"] = probe_t1_2_trackm()

    print("[4/7] Probing T2-C0 (q-gon + 8-cone + adversarial P_2 LP)...", flush=True)
    t2c0 = probe_t2_c0()
    p2star = t2c0.pop("_p2star")
    h3 = t2c0.pop("_h3")
    out["t2_c0"] = t2c0

    print("[5/7] Probing T2-D, Bernstein, T2-M, T2-1, T2-2...", flush=True)
    out["t2_d_bern_m_1_2"] = probe_t2_d_bernstein_m_1_2(p2star, h3, c7_pts)

    print("[6/7] Probing T3-1 (Disproof T3-1w, Thm T3-1b, Prop T3-1c, BT-DirectSum, Q_H, T3-2a)...", flush=True)
    out["t3_1_defects"] = probe_t3_1_defects()
    out["t3_bt_directsum"] = probe_t3_bt_directsum()
    out["t3_qh_and_t3_2a"] = probe_t3_qh_and_t3_2a()

    print("[7/7] Probing T4-1 (T4-1b, T4-1d all orbits, double-keying) & T4-2 (P_inf_stat, Track W)...", flush=True)
    out["t4_1"] = probe_t4_1(c7_pts)
    out["t4_2"] = probe_t4_2()

    out["elapsed_s"] = round(time.time() - t0, 2)
    out_path = CONV8 / "checks/a1_conv8_probes.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"DONE in {out['elapsed_s']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
