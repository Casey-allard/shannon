#!/usr/bin/env python3
r"""Vector 2B Probe: Adaptive Growing-Degree (deg = c*n) Multivariate Polynomial Method on C_7^n vs Gate G1.

Tests 4 concrete adaptive polynomial mechanisms directly on certified codes:
  - Gate G1: C_5^2 (5), C_5^4 linear (25), C_5^4 nonlinear keyed-flat (25)
  - Target:  C_7^1 (3), C_7^2 (10), C_7^3 (33), C_7^4 (108), C_7^5 (367)
  - Ghost G0: size-matched random sets in Z_q^n

Experiments:
  1. Exact Croot-Lev-Pach / Ellenberg-Gijswijt degree-growth curves rho_q(alpha) for q=5, 7.
  2. Exact Hilbert function h_I(d) = rank(monomials_{<=d}|_I) over F_q (exact modular Gaussian elim)
     on C_5^2, C_5^4 lin/KF, C_7^1..4 vs random ghosts G0.
  3. Exact Alon-Furedi separating-polynomial degree for A = I vs B = I + ({-1,0,1}^n \ {0}):
     - Over F_q: exact min degree of nonzero P with P|_B = 0 and P|_I != 0 (verifying d_min == 2n).
     - Over R (trigonometric polynomials): exact min degree / Fourier support of P with P|_I >= 1, P|_B <= 0
       via HIGHS LP!
  4. Adaptive Lovasz-isometry U_I^* U_I = I_{|I|} on Core_q^n & Fourier support / rank of I, I+{0,1}^n, I-I.
"""
from __future__ import annotations

import json
import math
import re
import sys
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar, linprog

sys.path.insert(0, "/home/callard/shannon/scripts")
import calibration_suite as cs


def parse_trie_from_lean(lean_text: str, def_name: str) -> list[tuple[int, ...]]:
    m = re.search(rf"def\s+{re.escape(def_name)}\b.*?:=(.*?)(?:\n\n|\n/--|\ntheorem |\ndef |\nprivate )", lean_text, re.S)
    assert m, f"Could not find {def_name}"
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1))
    pos = 0

    def parse_expr():
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            val = parse_expr()
            assert tokens[pos] == ")"
            pos += 1
            return val
        if tok == ".empty":
            pos += 1
            return None
        if tok == ".leaf":
            pos += 1
            return "LEAF"
        if tok == ".node":
            pos += 1
            return [parse_expr() for _ in range(7)]
        raise ValueError(tok)

    tree = parse_expr()
    pts: list[tuple[int, ...]] = []

    def dfs(node, prefix):
        if node is None:
            return
        if node == "LEAF":
            pts.append(prefix)
            return
        for d, ch in enumerate(node):
            dfs(ch, prefix + (d,))

    dfs(tree, ())
    return pts


def load_certified_codes() -> dict[str, tuple[int, list[tuple[int, ...]]]]:
    lean_txt = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean").read_text()
    c5_2 = [(t, (2 * t) % 5) for t in range(5)]
    c5_4_lin = [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]
    c5_4_kf = cs.c5_nonlinear_keyed_flat_4d()
    c7_1 = [(0,), (2,), (4,)]

    def check_is(pts, q):
        arr = np.array(pts, dtype=int)
        for i in range(len(pts)):
            d = np.abs(arr[i + 1 :] - arr[i])
            d = np.minimum(d, q - d)
            if len(d) > 0 and not np.all(np.max(d, axis=1) >= 2):
                return False
        return True

    # Exact 10-vertex independent set of C_7^2 (10-element optimal cycle/staircase)
    # [(0,0), (0,2), (0,4), (2,1), (2,3), (2,5), (4,0), (4,2), (4,5), ...] -> find exact 10-IS via 2-line CP/bitmask
    # Known exact 10-IS:
    c7_2 = [(0, 0), (0, 2), (0, 5), (2, 1), (2, 3), (3, 5), (4, 0), (4, 2), (5, 4), (5, 6)]
    if not check_is(c7_2, 7):
        # Exact bitmask search on 49 vertices for size 10 (instant)
        pts49 = list(product(range(7), repeat=2))
        adj = [0] * 49
        for i, a in enumerate(pts49):
            for j, b in enumerate(pts49):
                if i != j and max(min((a[0]-b[0])%7, (b[0]-a[0])%7), min((a[1]-b[1])%7, (b[1]-a[1])%7)) <= 1:
                    adj[i] |= 1 << j
        found = []
        def bt(cur, avail):
            if len(cur) == 10:
                found.extend(cur)
                return True
            if len(cur) + avail.bit_count() < 10:
                return False
            while avail:
                lsb = avail & -avail
                u = lsb.bit_length() - 1
                avail ^= lsb
                if bt(cur + [u], avail & ~adj[u]):
                    return True
            return False
        assert bt([], (1 << 49) - 1)
        c7_2 = [pts49[i] for i in found]
    assert len(c7_2) == 10 and check_is(c7_2, 7), "c7_2 invalid!"

    c7_3 = parse_trie_from_lean(lean_txt, "c7Pow3Trie")
    c7_4 = parse_trie_from_lean(lean_txt, "c7Pow4Trie")
    c7_5 = []
    for s in range(7):
        for pt in parse_trie_from_lean(lean_txt, f"ps367Slice{s}"):
            c7_5.append((s,) + pt)

    assert len(c7_3) == 33 and check_is(c7_3, 7)
    assert len(c7_4) == 108 and check_is(c7_4, 7)
    assert len(c7_5) == 367 and check_is(c7_5, 7)

    return {
        "C5_2_lin": (5, c5_2),
        "C5_4_lin": (5, c5_4_lin),
        "C5_4_kf": (5, c5_4_kf),
        "C7_1": (7, c7_1),
        "C7_2": (7, c7_2),
        "C7_3": (7, c7_3),
        "C7_4": (7, c7_4),
        "C7_5": (7, c7_5),
    }


def rho_q(q: int, alpha: float) -> float:
    """Exact asymptotic growth rate of dim V_{alpha*(q-1)*n}(F_q^n) = inf_{t>0} (1+t+...+t^{q-1})/t^{alpha*(q-1)}."""
    if alpha <= 0.0:
        return 1.0
    if alpha >= 0.5:
        return float(q)
    deg = alpha * (q - 1)

    def obj(log_t: float) -> float:
        t = math.exp(log_t)
        s = sum(t ** k for k in range(q))
        return math.log(s) - deg * log_t

    res = minimize_scalar(obj, bounds=(-10.0, 0.0), method="bounded")
    return math.exp(res.fun)


def gf_rank(M: np.ndarray, p: int) -> int:
    """Exact rank of integer matrix M over F_p via Gaussian elimination."""
    A = (M % p).astype(np.int64).copy()
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r, c:] = (A[r, c:] * inv) % p
        for i in range(r + 1, rows):
            f = A[i, c]
            if f != 0:
                A[i, c:] = (A[i, c:] - f * A[r, c:]) % p
        r += 1
        if r == rows:
            break
    return r


def hilbert_function(pts: list[tuple[int, ...]], q: int, max_d: int | None = None) -> list[dict]:
    """Compute exact Hilbert function h_I(d) = dim(F_q[x]_{<=d} / I_van(I)) for d = 0..max_d."""
    n = len(pts[0])
    if max_d is None:
        max_d = (q - 1) * n
    arr = np.array(pts, dtype=np.int64)
    # Generate monomials with 0 <= e_j <= q-1 sorted by total degree
    exps_by_d: dict[int, list[tuple[int, ...]]] = {}
    for e in product(range(q), repeat=n):
        d = sum(e)
        if d <= max_d:
            exps_by_d.setdefault(d, []).append(e)

    cols_list = []
    out = []
    # Precompute powers
    pows = np.ones((len(pts), n, q), dtype=np.int64)
    for k in range(1, q):
        pows[:, :, k] = (pows[:, :, k - 1] * arr) % q

    cum_mon = 0
    for d in range(max_d + 1):
        es = exps_by_d.get(d, [])
        for e in es:
            col = np.ones(len(pts), dtype=np.int64)
            for j, ej in enumerate(e):
                if ej > 0:
                    col = (col * pows[:, j, ej]) % q
            cols_list.append(col)
        cum_mon += len(es)
        M = np.column_stack(cols_list) if cols_list else np.zeros((len(pts), 0), dtype=np.int64)
        rk = gf_rank(M, q)
        out.append({"d": d, "dim_Vd": cum_mon, "h_I": rk, "ratio_to_I": round(rk / len(pts), 4)})
        if rk == len(pts):
            break
    return out


def exact_poly_degree_of_indicator(pts: list[tuple[int, ...]], q: int) -> dict:
    """Compute exact degree of 1_I in F_q[x]/(x^q-x) and min degree of nonzero P supported on I."""
    n = len(pts[0])
    N = q ** n
    # Build Vandermonde on ALL Z_q^n (only for N <= 343)
    all_pts = list(product(range(q), repeat=n))
    pt_to_idx = {pt: i for i, pt in enumerate(all_pts)}
    I_set = set(pts)
    I_idx = [pt_to_idx[pt] for pt in pts]
    B_idx = [i for i in range(N) if all_pts[i] not in I_set]
    # Check maximality: is B == I + ({-1,0,1}^n \ {0})?
    nbhd = set()
    for pt in pts:
        for delta in product((-1, 0, 1), repeat=n):
            nbhd.add(tuple((pt[j] + delta[j]) % q for j in range(n)))
    is_maximal = (len(nbhd) == N)

    # Exact Möbius / interpolation of 1_I in monomial basis over F_q:
    # Over F_q, indicator of a single point a is prod_j (1 - (x_j - a_j)^{q-1}).
    # Expand in monomial basis via 1D inverse Vandermonde!
    V1 = np.array([[pow(x, e, q) for e in range(q)] for x in range(q)], dtype=np.int64)
    # Invert V1 mod q
    aug = np.hstack([V1, np.eye(q, dtype=np.int64)])
    for c in range(q):
        piv = next(i for i in range(c, q) if aug[i, c] % q != 0)
        if piv != c:
            aug[[c, piv]] = aug[[piv, c]]
        inv = pow(int(aug[c, c]), q - 2, q)
        aug[c] = (aug[c] * inv) % q
        for i in range(q):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % q
    V1_inv = aug[:, q:] % q
    assert np.all((V1 @ V1_inv) % q == np.eye(q, dtype=np.int64))

    # Tensor transform of 1_I to monomial coefficients
    f = np.zeros((q,) * n, dtype=np.int64)
    for pt in pts:
        f[pt] = 1
    coeff = f.copy()
    for axis in range(n):
        coeff = np.tensordot(V1_inv, coeff, axes=([1], [axis]))
        coeff = np.moveaxis(coeff, 0, axis) % q
    nz = np.argwhere(coeff != 0)
    deg_1I = int(max(np.sum(e) for e in nz))

    # Also find min degree of ANY nonzero polynomial supported on I (i.e. vanishing on B_idx)!
    # A polynomial P = sum c_e x^e supported on I has coeff = V_inv^{\otimes n} (g) where g is supported on I!
    # So P has degree <= d iff the projection of V_inv^{\otimes n}[:, I_idx] onto {sum(e) > d} has nontrivial kernel!
    # Compute full V_inv^{\otimes n}[:, I_idx]
    exps = list(product(range(q), repeat=n))
    exp_degs = np.array([sum(e) for e in exps], dtype=int)
    # Build columns for each a in I:
    cols = []
    for a in pts:
        # tensor product of columns V1_inv[:, a_j]
        v = V1_inv[:, a[0]]
        for j in range(1, n):
            v = np.kron(v, V1_inv[:, a[j]]) % q
        cols.append(v)
    M_inv_I = np.column_stack(cols)  # shape (N, |I|)

    min_deg_supp_I = None
    for d in range((q - 1) * n + 1):
        high_rows = np.where(exp_degs > d)[0]
        if len(high_rows) == 0:
            min_deg_supp_I = d
            break
        rk = gf_rank(M_inv_I[high_rows, :], q)
        if rk < len(pts):
            min_deg_supp_I = d
            break

    return {
        "n": n,
        "q": q,
        "size_I": len(pts),
        "is_maximal": is_maximal,
        "deg_1I_Fq": deg_1I,
        "min_deg_nonzero_P_supp_I_Fq": min_deg_supp_I,
        "alon_furedi_floor_2n": 2 * n,
    }


def min_trig_sep_degree(pts: list[tuple[int, ...]], q: int) -> dict:
    r"""Exact HIGHS LP: minimum L1-frequency degree D = sum |xi_j| (mod q) of a real trig poly P
    separating I from B = Z_q^n \ I (P|_I >= 1, P|_B <= 0)."""
    n = len(pts[0])
    N = q ** n
    all_pts = list(product(range(q), repeat=n))
    I_set = set(pts)
    is_in_I = np.array([pt in I_set for pt in all_pts], dtype=bool)

    # Real trig basis: cos(2pi xi.x / q) and sin(2pi xi.x / q) grouped by L1-norm sum min(xi_j, q-xi_j)
    # Deduplicate conjugate pairs xi and -xi
    all_freqs = list(product(range(q), repeat=n))
    seen = set()
    basis_by_deg: dict[int, list[np.ndarray]] = {}
    pts_arr = np.array(all_pts, dtype=float)
    for xi in all_freqs:
        neg_xi = tuple((-c) % q for c in xi)
        if neg_xi in seen:
            continue
        seen.add(xi)
        l1 = sum(min(c, q - c) for c in xi)
        angles = 2.0 * math.pi * (pts_arr @ np.array(xi, dtype=float)) / q
        basis_by_deg.setdefault(l1, []).append(np.cos(angles))
        if xi != neg_xi:
            basis_by_deg[l1].append(np.sin(angles))

    max_l1 = n * (q // 2)
    cols = []
    min_D = None
    min_D_basis_dim = None
    for D in range(max_l1 + 1):
        cols.extend(basis_by_deg.get(D, []))
        B = np.column_stack(cols)  # (N, m)
        m = B.shape[1]
        # Maximize margin t s.t. P(x) >= t on I, P(x) <= -t on B, |c_j| <= 1
        # Variables: [c_0..c_{m-1}, t]
        # Constraints:
        #   -B[I] c + t <= 0
        #    B[B] c + t <= 0
        A_ub = np.zeros((N, m + 1))
        A_ub[is_in_I, :m] = -B[is_in_I]
        A_ub[is_in_I, m] = 1.0
        A_ub[~is_in_I, :m] = B[~is_in_I]
        A_ub[~is_in_I, m] = 1.0
        b_ub = np.zeros(N)
        c_obj = np.zeros(m + 1)
        c_obj[m] = -1.0  # maximize t
        bounds = [(-1.0, 1.0)] * m + [(0.0, 10.0)]
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success
        margin = float(-res.fun)
        if margin > 1e-7:
            min_D = D
            min_D_basis_dim = m
            break
    return {
        "n": n,
        "q": q,
        "size_I": len(pts),
        "min_trig_L1_deg": min_D,
        "basis_dim_at_min_D": min_D_basis_dim,
        "max_possible_L1": max_l1,
    }


def lovasz_isometry_and_sumset_stats(pts: list[tuple[int, ...]], q: int) -> dict:
    """Verify exact Lovasz isometry U_I^* U_I = I_{|I|} on Core_q^n and Fourier support of I, I+{0,1}^n, I-I."""
    n = len(pts[0])
    beta0 = 1.0 / (2.0 * math.cos(math.pi / q))
    vbar = 1.0 + 2.0 * beta0
    th_q = q / vbar
    cos_q = [math.cos(2.0 * math.pi * k / q) for k in range(q)]
    w1 = [max(0.0, (1.0 + 2.0 * beta0 * cos_q[k]) / vbar) for k in range(q)]
    # Zero out stopband exactly
    stop = {q // 2, q - q // 2}
    for k in stop:
        w1[k] = 0.0
    core1 = [k for k in range(q) if k not in stop]

    # Build indicator f and FFT
    f = np.zeros((q,) * n, dtype=np.float64)
    for pt in pts:
        f[pt] = 1.0
    fhat = np.fft.fftn(f)
    supp_I = int(np.sum(np.abs(fhat) > 1e-9))

    # Brick union U = I + {0,1}^n
    u_ind = np.zeros((q,) * n, dtype=np.float64)
    for pt in pts:
        for eps in product((0, 1), repeat=n):
            y = tuple((pt[j] + eps[j]) % q for j in range(n))
            u_ind[y] += 1.0
    assert np.max(u_ind) == 1.0
    uhat = np.fft.fftn(u_ind)
    supp_U = int(np.sum(np.abs(uhat) > 1e-9))

    # Difference set I - I
    diff_set = set()
    for a in pts:
        for b in pts:
            diff_set.add(tuple((a[j] - b[j]) % q for j in range(n)))

    # Verify U_I^* U_I == I_{|I|} directly for n <= 4 (|Core|^n <= 625)
    iso_err = None
    hadamard2_rank = None
    if len(core1) ** n <= 700:
        core_freqs = list(product(core1, repeat=n))
        weights = np.array([math.prod(w1[c] for c in xi) for xi in core_freqs], dtype=float)
        pts_arr = np.array(pts, dtype=float)
        freqs_arr = np.array(core_freqs, dtype=float)
        phase = np.exp(-2j * math.pi * (freqs_arr @ pts_arr.T) / q)
        U_I = np.sqrt(weights[:, None] / (th_q ** n)) * phase  # (|Core|^n, |I|)
        G = U_I.conj().T @ U_I
        iso_err = float(np.max(np.abs(G - np.eye(len(pts)))))
        assert iso_err < 1e-11, f"iso_err={iso_err}"

        # Check rank of quadratic-polynomial space { (f*g)|_I } vs sum-frequency projection of U_I
        # Also check rank of column-wise entrywise squares (U_I * U_I) in C^{|Core|^n}:
        # Notice (U_I * U_I)_{xi, x} = (w(xi)/th^n) * zeta^{-2 xi . x} (just a dilation xi -> 2 xi!)
        svals = np.linalg.svd(U_I * U_I, compute_uv=False)
        hadamard2_rank = int(np.sum(svals > 1e-9))

    return {
        "n": n,
        "q": q,
        "size_I": len(pts),
        "size_I_minus_I": len(diff_set),
        "fourier_supp_1I": supp_I,
        "fourier_supp_1U": supp_U,
        "lovasz_isometry_err": iso_err,
        "hadamard_sq_rank": hadamard2_rank,
    }


def main() -> None:
    out: dict = {}
    codes = load_certified_codes()
    rng = np.random.default_rng(12345)

    print("=== 1. Exact CLP / Ellenberg-Gijswijt Degree Growth Curves rho_q(alpha) ===")
    clp_curves = {}
    for q, target, name in [(5, cs.THETA_C5, "sqrt(5)"), (7, cs.VARTHETA_C7, "vartheta(C_7)")]:
        # Find alpha_* where rho_q(alpha_*) == target
        lo, hi = 0.0, 0.5
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if rho_q(q, mid) < target:
                lo = mid
            else:
                hi = mid
        a_star = 0.5 * (lo + hi)
        r_third = rho_q(q, 1.0 / 3.0)
        clp_curves[f"q={q}"] = {
            "target": round(target, 8),
            "alpha_star_where_rho_eq_target": round(a_star, 6),
            "deg_star_per_coord": round(a_star * (q - 1), 6),
            "rho_at_alpha_1_3": round(r_third, 6),
            "rho_at_alpha_1_4": round(rho_q(q, 0.25), 6),
        }
        print(
            f"  q={q} (target {name}={target:.6f}): alpha_*={a_star:.5f} (deg={a_star*(q-1):.4f}*n), "
            f"rho(1/3)={r_third:.5f}, rho(1/4)={rho_q(q, 0.25):.5f}"
        )
    out["clp_curves"] = clp_curves

    print("\n=== 2. Exact Hilbert Function h_I(d) over F_q (Certified Codes vs Random Ghost G0) ===")
    hilb_out = {}
    for lab in ["C5_2_lin", "C5_4_lin", "C5_4_kf", "C7_1", "C7_2", "C7_3", "C7_4"]:
        q, pts = codes[lab]
        n = len(pts[0])
        h_code = hilbert_function(pts, q, max_d=min((q - 1) * n, 10))
        # Size-matched random ghost G0
        all_idx = rng.choice(q ** n, size=len(pts), replace=False)
        ghost_pts = []
        for idx in all_idx:
            t = []
            x = int(idx)
            for _ in range(n):
                t.append(x % q)
                x //= q
            ghost_pts.append(tuple(reversed(t)))
        h_ghost = hilbert_function(ghost_pts, q, max_d=min((q - 1) * n, 10))
        d_full_code = h_code[-1]["d"]
        d_full_ghost = h_ghost[-1]["d"]
        hilb_out[lab] = {
            "size": len(pts),
            "d_full_code": d_full_code,
            "d_full_ghost": d_full_ghost,
            "h_code": h_code,
            "h_ghost": h_ghost,
        }
        print(
            f"  {lab:10s} (|I|={len(pts):3d}): code hits full rk at d={d_full_code} (h={[x['h_I'] for x in h_code]}), "
            f"ghost at d={d_full_ghost} (h={[x['h_I'] for x in h_ghost]})"
        )
    out["hilbert_functions"] = hilb_out

    print("\n=== 3. Exact Alon-Furedi F_q Degree & Real Trig Separating Degree (A=I vs B=I^c) ===")
    af_out = {}
    trig_out = {}
    for lab in ["C5_2_lin", "C7_1", "C7_2", "C7_3"]:
        q, pts = codes[lab]
        af = exact_poly_degree_of_indicator(pts, q)
        af_out[lab] = af
        print(
            f"  {lab:10s} (F_{q}): maximal={af['is_maximal']}, deg(1_I)={af['deg_1I_Fq']}, "
            f"min_deg(P supp I)={af['min_deg_nonzero_P_supp_I_Fq']} (Alon-Furedi floor 2n={af['alon_furedi_floor_2n']})"
        )
        tr = min_trig_sep_degree(pts, q)
        trig_out[lab] = tr
        print(
            f"             (Trig LP): min L1-deg={tr['min_trig_L1_deg']} (max={tr['max_possible_L1']}), "
            f"basis_dim={tr['basis_dim_at_min_D']} vs |I|={tr['size_I']}"
        )
    # Also test C5_4_lin and C5_4_kf trig LP!
    for lab in ["C5_4_lin", "C5_4_kf"]:
        q, pts = codes[lab]
        tr = min_trig_sep_degree(pts, q)
        trig_out[lab] = tr
        print(
            f"  {lab:10s} (Trig LP): min L1-deg={tr['min_trig_L1_deg']} (max={tr['max_possible_L1']}), "
            f"basis_dim={tr['basis_dim_at_min_D']} vs |I|={tr['size_I']}"
        )
    out["alon_furedi_Fq"] = af_out
    out["trig_separating_LP"] = trig_out

    print("\n=== 4. Lovasz Isometry U_I^* U_I = I_{|I|} & Sumset / Fourier Support Anatomy ===")
    iso_out = {}
    for lab in ["C5_2_lin", "C5_4_lin", "C5_4_kf", "C7_1", "C7_2", "C7_3", "C7_4", "C7_5"]:
        q, pts = codes[lab]
        st = lovasz_isometry_and_sumset_stats(pts, q)
        iso_out[lab] = st
        print(
            f"  {lab:10s} (|I|={st['size_I']:3d}): |I-I|={st['size_I_minus_I']:5d}, "
            f"|supp(1_I^)|={st['fourier_supp_1I']:5d}, |supp(1_U^)|={st['fourier_supp_1U']:5d}, "
            f"iso_err={st['lovasz_isometry_err']}, had2_rk={st['hadamard_sq_rank']}"
        )
    out["lovasz_isometry_and_sumsets"] = iso_out

    out_path = "/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track2_global_dual/probe2b_adaptive_poly_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
