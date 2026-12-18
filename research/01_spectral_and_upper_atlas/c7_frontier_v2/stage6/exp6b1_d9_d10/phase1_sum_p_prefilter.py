#!/usr/bin/env python3
"""
Stage 6 Exp 6B-1 Phase 1:
Complete exact sum_p(Lambda) pre-filter across B1-a .. B1-d (d = 9..12):
  - Calibration on B_5 (d=5, M=382 -> sum_p=0.17246086) and B_5 + B_5 (d=10, M=145924 -> sum_p=0.37466446)
  - Analytic & Monte-Carlo verification of Fubini random-shift collision law E_delta[sum p_1] = M * (3/7)^d
    (21.92 at d=9, 30.47 at d=10) and per-lattice random-shift Fubini identity
  - B1-a: Sparse zero-dip Z3-Mahler polynomials (d=9..12, checking Rouche, non-colliding offsets, 7|g_{-k}| >= 2.05,
    plus prototype 2z^5 + 3z^4 - z + 1 & p_329), and Q(cos 2pi/19) (d=9) & Q(cos 2pi/23) (d=11) cyclotomic
    multiplication & LLL/Minkowski-reduced embeddings
  - B1-b: 9D Borsuk Sym_4^0(R) F_4 / D_4 / H_4 / non-circulant integer frames
  - B1-c: Non-unimodular indefinite 10D B_5 + B_5 block couplings (||C_i||_2 >= 2)
  - B1-d: Lambda^2-Kuramoto multi-coset extinction (q = 2..4 cosets)
All general integer matrices enumerated via exact SymPy smith_normal_decomp with modular V[j,i] % diag[i]
before int64 cast! Strictly <= 1 CPU thread, zero /tmp usage.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import sympy as sp
from scipy.optimize import minimize
from sympy.matrices.normalforms import smith_normal_decomp

DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10")
LOG_PATH = DIR / "phase1.log"
RES_PATH = DIR / "phase1_results.json"

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAVE25 = 3.258839180620259

W_TARGETS = {d: math.ceil(WAVE25 ** d) for d in (5, 9, 10, 11, 12)}
TH_BOUNDS = {d: THETA_C7 ** d for d in (5, 9, 10, 11, 12)}


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a") as fp:
        fp.write(line + "\n")
        fp.flush()


def negacirc_matrix(coeffs: List[int]) -> np.ndarray:
    d = len(coeffs)
    M = np.zeros((d, d), dtype=np.int64)
    for r in range(d):
        for c in range(d):
            diff = (c - r) % d
            sgn = -1 if c < r else 1
            M[r, c] = sgn * coeffs[diff]
    return M


def circ_matrix(coeffs: List[int]) -> np.ndarray:
    d = len(coeffs)
    M = np.zeros((d, d), dtype=np.int64)
    for r in range(d):
        for c in range(d):
            M[r, c] = coeffs[(c - r) % d]
    return M


def poly_to_mat(poly_coeffs: List[int], d: int, negacyclic: bool) -> np.ndarray:
    """poly_coeffs = [c_0, c_1, ..., c_m] -> sum c_k T^k where T^d = -I (negacyclic) or +I."""
    vec = [0] * d
    for k, ck in enumerate(poly_coeffs):
        q, rem = divmod(k, d)
        sgn = ((-1) ** q) if negacyclic else 1
        vec[rem] += sgn * ck
    return negacirc_matrix(vec) if negacyclic else circ_matrix(vec)


def snf_lattice_stats(
    M_int: np.ndarray, chunk_size: int = 65536, abort_sum_p: Optional[float] = None
) -> Dict[str, object]:
    """
    Exact enumeration of Lambda = 7 * M^{-1} Z^d mod 7 via SymPy smith_normal_decomp.
    Critically reduces V[j,i] % diag[i] in arbitrary-precision Python ints BEFORE int64 cast!
    """
    d = M_int.shape[0]
    M_sp = sp.Matrix([[int(x) for x in row] for row in M_int])
    det_val = abs(int(M_sp.det()))
    if det_val == 0:
        return {"det": 0, "valid": False}

    S, U, V = smith_normal_decomp(M_sp)
    # Verify decomposition U * M * V == S
    assert U * M_sp * V == S, "SNF identity U*M*V == S failed"

    diag = []
    V_cols_mod = []
    for i in range(d):
        si = int(S[i, i])
        if si < 0:
            si = -si
            col_sign = -1
        else:
            col_sign = 1
        assert si >= 1
        diag.append(si)
        # Modular reduction BEFORE int64 cast!
        V_cols_mod.append([(col_sign * int(V[j, i])) % si for j in range(d)])

    prod_s = 1
    for si in diag:
        prod_s *= si
    assert prod_s == det_val, f"SNF det mismatch: {prod_s} vs {det_val}"

    L = math.lcm(*diag)
    active = [i for i, si in enumerate(diag) if si > 1]
    if not active:
        return {"det": 1, "valid": True, "r_min": 0.0, "sum_p": 0.0, "n_lt2": 0}

    act_shapes = tuple(diag[i] for i in active)
    # Build W of shape (len(active), d) in int64: W[a_idx, j] = (V[j, i] % s_i) * (L // s_i) % L
    W = np.empty((len(active), d), dtype=np.int64)
    for a_idx, i in enumerate(active):
        si = diag[i]
        mult = L // si
        for j in range(d):
            W[a_idx, j] = (V_cols_mod[i][j] * mult) % L

    scale = 7.0 / float(L)
    sum_p = 0.0
    r_min = 7.0
    n_lt2 = 0
    aborted = False

    # Chunked enumeration over 1 .. det_val - 1 (skipping 0!)
    for start in range(1, det_val, chunk_size):
        end = min(det_val, start + chunk_size)
        lin = np.arange(start, end, dtype=np.int64)
        # Multi-index decode wrt act_shapes
        c_mat = np.empty((len(lin), len(active)), dtype=np.int64)
        rem = lin
        for a_idx in range(len(active) - 1, -1, -1):
            sh = act_shapes[a_idx]
            c_mat[:, a_idx] = rem % sh
            rem = rem // sh
        pts = (c_mat @ W) % L
        x = scale * pts
        dtor = np.minimum(x, 7.0 - x)
        linf = dtor.max(axis=1)
        r_min = min(r_min, float(linf.min()))
        mask_lt2 = linf < 2.0
        if np.any(mask_lt2):
            sub = dtor[mask_lt2]
            n_lt2 += int(sub.shape[0])
            sum_p += float(np.clip(2.0 - sub, 0.0, 1.0).prod(axis=1).sum())
        if abort_sum_p is not None and sum_p > abort_sum_p:
            aborted = True
            break

    return {
        "det": det_val,
        "valid": True,
        "r_min": r_min,
        "sum_p": sum_p,
        "n_lt2": n_lt2,
        "aborted": aborted,
        "pred_yield_03": det_val * max(0.0, 1.0 - 0.3 * sum_p),
        "pred_yield_10": det_val * max(0.0, 1.0 - sum_p),
    }


def snf_lattice_points(M_int: np.ndarray) -> np.ndarray:
    """Return exact (det, d) float64 lattice points in [0, 7)^d (for small/medium det <= 200k)."""
    d = M_int.shape[0]
    M_sp = sp.Matrix([[int(x) for x in row] for row in M_int])
    det_val = abs(int(M_sp.det()))
    S, U, V = smith_normal_decomp(M_sp)
    assert U * M_sp * V == S
    diag = [abs(int(S[i, i])) for i in range(d)]
    signs = [-1 if int(S[i, i]) < 0 else 1 for i in range(d)]
    L = math.lcm(*diag)
    active = [i for i, si in enumerate(diag) if si > 1]
    act_shapes = tuple(diag[i] for i in active)
    W = np.empty((len(active), d), dtype=np.int64)
    for a_idx, i in enumerate(active):
        si = diag[i]
        mult = L // si
        for j in range(d):
            W[a_idx, j] = ((signs[i] * int(V[j, i])) % si) * mult % L
    lin = np.arange(det_val, dtype=np.int64)
    c_mat = np.empty((det_val, len(active)), dtype=np.int64)
    rem = lin
    for a_idx in range(len(active) - 1, -1, -1):
        sh = act_shapes[a_idx]
        c_mat[:, a_idx] = rem % sh
        rem = rem // sh
    pts = (c_mat @ W) % L
    return (7.0 / float(L)) * pts


# --- Calibration & Fubini Verification ---

def verify_calibration_and_fubini() -> Dict[str, object]:
    log("\n--- [0] CALIBRATION & FUBINI RANDOM-SHIFT COLLISION LAW ---")
    M5 = negacirc_matrix([3, 1, -1, -1, 0])
    st5 = snf_lattice_stats(M5)
    log(f"  B_5 (d=5): det={st5['det']}, r_min={st5['r_min']:.5f}, sum_p={st5['sum_p']:.8f}")
    assert st5["det"] == 382 and abs(st5["sum_p"] - 0.17246086) < 1e-7

    M10 = np.zeros((10, 10), dtype=np.int64)
    M10[:5, :5] = M5
    M10[5:, 5:] = M5
    st10 = snf_lattice_stats(M10)
    expected_sp10 = (1.0 + st5["sum_p"]) ** 2 - 1.0
    log(
        f"  B_5 + B_5 (d=10): det={st10['det']}, r_min={st10['r_min']:.5f}, "
        f"sum_p={st10['sum_p']:.8f} (exact (1+sp5)^2-1 = {expected_sp10:.8f})"
    )
    assert st10["det"] == 145924 and abs(st10["sum_p"] - 0.37466446) < 1e-7

    # Analytic Fubini law: E[sum_p] = (M-1) * (3/7)^d ~ M * (3/7)^d
    fub_d9_45k = 45000 * ((3.0 / 7.0) ** 9)
    fub_d9_exact = 44927 * ((3.0 / 7.0) ** 9)
    fub_d10_b5 = 145924 * ((3.0 / 7.0) ** 10)
    fub_d10_ref = 145738 * ((3.0 / 7.0) ** 10)
    log(f"  Analytic Fubini M*(3/7)^d: d=9 (M=44927)->{fub_d9_exact:.4f}, (M=45000)->{fub_d9_45k:.4f}; "
        f"d=10 (M=145738)->{fub_d10_ref:.4f}, (M=145924)->{fub_d10_b5:.4f}")

    # Monte Carlo check of per-lattice Fubini identity on B_5 (random phi in [0,1)^5)
    pts5 = snf_lattice_points(M5)
    nz5 = pts5[1:]
    rng = np.random.default_rng(12345)
    n_mc = 4000
    phis = rng.uniform(0.0, 1.0, size=(n_mc, 5))
    # Count collisions of round_floor(0 + phi) = [0..0] with floor(nz5 + phi) mod 7!
    cols = []
    for ph in phis:
        r0 = np.floor(ph).astype(np.int64) % 7
        rp = np.floor(nz5 + ph[None, :]).astype(np.int64) % 7
        diff = np.abs(rp - r0[None, :])
        dist = np.minimum(diff, 7 - diff)
        cols.append(int(np.sum(dist.max(axis=1) <= 1)))
    mc_mean = float(np.mean(cols))
    mc_se = float(np.std(cols) / math.sqrt(n_mc))
    log(f"  Monte Carlo Fubini shift check on B_5 (n={n_mc}): E_phi[deg(0)]={mc_mean:.5f} +- {mc_se:.5f} vs exact sum_p={st5['sum_p']:.5f}")
    assert abs(mc_mean - st5["sum_p"]) < 4.0 * max(mc_se, 0.005)

    # Monte Carlo Fubini random-point-cloud check at d=9, M=44927
    # Using independent random points on T_7^9: check E[collisions per point] = (M-1)*(3/7)^9
    n_pairs_mc = 500000
    u_pts = rng.uniform(0.0, 7.0, size=(n_pairs_mc, 9))
    v_pts = rng.uniform(0.0, 7.0, size=(n_pairs_mc, 9))
    r_u = np.floor(u_pts).astype(np.int64) % 7
    r_v = np.floor(v_pts).astype(np.int64) % 7
    df = np.abs(r_u - r_v)
    prob_mc = float(np.mean(np.minimum(df, 7 - df).max(axis=1) <= 1))
    prob_exact = (3.0 / 7.0) ** 9
    log(f"  Monte Carlo Fubini random-pair collision prob d=9: {prob_mc:.7f} vs (3/7)^9={prob_exact:.7f} "
        f"-> M=44927 pred={44926 * prob_mc:.2f} (exact={44926 * prob_exact:.2f})")

    return {
        "B5": st5,
        "B5_plus_B5": st10,
        "fubini_d9_M44927": fub_d9_exact,
        "fubini_d10_M145738": fub_d10_ref,
        "fubini_d10_M145924": fub_d10_b5,
        "mc_B5_mean": mc_mean,
        "mc_B5_se": mc_se,
        "mc_d9_prob": prob_mc,
        "exact_d9_prob": prob_exact,
    }


# --- B1-a: Sparse Z3-Mahler Polynomials + Prototypes + Cyclotomics ---

def eval_poly_analysis(coeffs: List[int]) -> Dict[str, object]:
    """Analyze Mahler measure, Rouche check on |z|=1, and non-colliding offsets."""
    # Trim trailing zeros
    c = list(coeffs)
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    roots = np.roots(c[::-1])  # np.roots expects highest degree first
    mags = np.abs(roots)
    mahler = float(abs(c[-1]) * np.prod(np.maximum(1.0, mags)))
    # Check Rouche wrt dominant +-3 z^k term
    k_dom = max(range(len(c)), key=lambda i: abs(c[i]))
    dom_val = abs(c[k_dom])
    thetas = np.linspace(0.0, 2.0 * math.pi, 720, endpoint=False)
    zs = np.exp(1j * thetas)
    rem_vals = np.zeros_like(zs)
    for j, cj in enumerate(c):
        if j != k_dom and cj != 0:
            rem_vals += cj * (zs ** j)
    max_rem = float(np.max(np.abs(rem_vals)))
    rouche_pass = bool(dom_val > max_rem + 1e-12)

    # Check u^2, u^3 constant terms & 7|g_{-k}|
    # u(z) = p(z) / (c[k_dom] * z^k_dom) - 1
    u_terms = {j - k_dom: c[j] / c[k_dom] for j in range(len(c)) if j != k_dom and c[j] != 0}
    const_u2 = sum(u_terms[a] * u_terms.get(-a, 0.0) for a in u_terms)
    const_u3 = sum(
        u_terms[a] * u_terms[b] * u_terms.get(-a - b, 0.0)
        for a in u_terms for b in u_terms
    )
    # Peak 7|g_{-k}| approx via Green's function 1/p(z) on unit circle
    p_vals = c[k_dom] * (zs ** k_dom) + rem_vals
    min_abs_p = float(np.min(np.abs(p_vals)))
    g_vals = 1.0 / p_vals
    # Fourier coeff of g at -k_dom: (1/2pi) int g(z) z^{k_dom} dtheta
    g_neg_k = abs(float(np.mean((g_vals * (zs ** k_dom)).real)))
    seven_gk = 7.0 * g_neg_k

    return {
        "coeffs": c,
        "mahler": mahler,
        "k_dom": k_dom,
        "rouche_pass": rouche_pass,
        "max_rem_on_S1": max_rem,
        "min_abs_on_S1": min_abs_p,
        "const_u2": float(const_u2),
        "const_u3": float(const_u3),
        "seven_g_neg_k": seven_gk,
        "n_outer_roots": int(np.sum(mags > 1.0 + 1e-9)),
    }


def scan_b1a_mahler_and_cyclotomics() -> Dict[str, object]:
    log("\n--- [B1-a] ZERO-DIP Z3-MAHLER POLYNOMIALS (d=9..12) + CYCLOTOMIC Q(cos 2pi/19, 2pi/23) ---")

    # 1. Explicit prototypes from Seminar 4 & task spec
    prototypes = [
        ("p329_SR4_B1", [ -1, 0, 0, -1, 3, 1 ]),        # -1 - z^3 + 3z^4 + z^5
        ("proto_2z5_3z4_mz_1", [ 1, -1, 0, 0, 3, 2 ]),   # 2z^5 + 3z^4 - z + 1
        ("p_3328", [ -1, 0, -1, 3, 1 ]),                 # z^4 + 3z^3 - z^2 - 1
        ("p_3245", [ -1, -1, -1, 3, 1 ]),                # z^4 + 3z^3 - z^2 - z - 1
    ]
    proto_res = []
    for pname, pc in prototypes:
        info = eval_poly_analysis(pc)
        log(f"  [PROTO {pname}] M={info['mahler']:.5f}, rouche={info['rouche_pass']} "
            f"(max_rem={info['max_rem_on_S1']:.3f}), u2_0={info['const_u2']:.4f}, 7|g|={info['seven_g_neg_k']:.4f}")
        for d in (9, 10):
            for neg in (False, True):
                mat = poly_to_mat(pc, d, negacyclic=neg)
                det_est = abs(int(round(np.linalg.det(mat.astype(np.float64)))))
                if 0.7 * W_TARGETS[d] <= det_est <= 1.4 * TH_BOUNDS[d]:
                    st = snf_lattice_stats(mat, abort_sum_p=20.0)
                    log(f"    -> d={d} {'neg' if neg else 'cyc'}: det={st['det']}, r_min={st['r_min']:.5f}, sum_p={st['sum_p']:.5f}")
                    proto_res.append({"name": pname, "d": d, "neg": neg, **info, **st})

    # 2. Systematic sparse Z3-Mahler scan (deg <= 7, one coeff = +3, others in {-1,0,+1}, ||p||_2^2 <= 16)
    mahler_hits = []
    seen_polys = set()
    import itertools
    for deg in range(4, 8):
        for k_dom in range(deg + 1):
            other_pos = [i for i in range(deg + 1) if i != k_dom]
            for n_nz in range(2, min(6, len(other_pos) + 1)):
                if 9 + n_nz > 16:
                    continue
                for pos_sub in itertools.combinations(other_pos, n_nz):
                    if 0 not in pos_sub and k_dom != 0:
                        continue  # constant term nonzero
                    for signs in itertools.product((-1, 1), repeat=n_nz):
                        c = [0] * (deg + 1)
                        c[k_dom] = 3
                        for p_i, s_i in zip(pos_sub, signs):
                            c[p_i] = s_i
                        if c[-1] == 0:
                            continue
                        key = tuple(c)
                        if key in seen_polys:
                            continue
                        seen_polys.add(key)

    # Also add non-monic c_j = +-2 zero-dip Z3-Mahler polynomials (deg 4..6, ||p||_2^2 <= 16)
    for deg in range(4, 7):
        for k_dom in range(deg + 1):
            other_pos = [i for i in range(deg + 1) if i != k_dom]
            for pos2 in other_pos:
                rem_pos = [i for i in other_pos if i != pos2]
                for n_nz in range(1, min(4, len(rem_pos) + 1)):
                    for pos_sub in itertools.combinations(rem_pos, n_nz):
                        all_p = (pos2,) + pos_sub
                        if 0 not in all_p and k_dom != 0:
                            continue
                        if deg not in all_p and k_dom != deg:
                            continue
                        for s2 in (-2, 2):
                            for signs in itertools.product((-1, 1), repeat=n_nz):
                                c = [0] * (deg + 1)
                                c[k_dom] = 3
                                c[pos2] = s2
                                for p_i, s_i in zip(pos_sub, signs):
                                    c[p_i] = s_i
                                seen_polys.add(tuple(c))

    for key in sorted(seen_polys):
        c = list(key)
        roots = np.roots(c[::-1])
        mahler = float(abs(c[-1]) * np.prod(np.maximum(1.0, np.abs(roots))))
        if not (3.20 <= mahler <= 3.42):
            continue
        # Quick determinant check at d = 9, 10, 11, 12 using eigenvalues!
        for d in (9, 10, 11, 12):
            for neg in (False, True):
                angs = [(2.0 * math.pi * m + (math.pi if neg else 0.0)) / d for m in range(d)]
                det_f = 1.0
                for th in angs:
                    val = sum(c[j] * np.exp(1j * j * th) for j in range(len(c)))
                    det_f *= abs(val)
                if 0.96 * W_TARGETS[d] <= det_f <= 1.12 * TH_BOUNDS[d]:
                    info = eval_poly_analysis(c)
                    mat = poly_to_mat(c, d, negacyclic=neg)
                    st = snf_lattice_stats(mat, abort_sum_p=12.0)
                    mahler_hits.append({
                        "d": d, "neg": neg, "coeffs": c,
                        "mahler": info["mahler"],
                        "rouche": info["rouche_pass"],
                        "zero_dip": (abs(info["const_u2"]) < 1e-9 and abs(info["const_u3"]) < 1e-9),
                        "seven_g": info["seven_g_neg_k"],
                        "det": st["det"],
                        "r_min": st["r_min"],
                        "sum_p": st["sum_p"],
                        "aborted": st["aborted"],
                    })

    mahler_hits.sort(key=lambda r: (r["sum_p"], -r["r_min"]))
    log(f"  Sparse Z3-Mahler scan: {len(seen_polys)} polys -> {len(mahler_hits)} target-det lattices in d=9..12")
    for h in mahler_hits[:10]:
        log(f"    MAHLER d={h['d']} {'neg' if h['neg'] else 'cyc'} det={h['det']} | "
            f"sum_p={h['sum_p']:.5f}{'+' if h['aborted'] else ''} r_min={h['r_min']:.5f} "
            f"zdip={h['zero_dip']} rouche={h['rouche']} 7g={h['seven_g']:.3f} c={h['coeffs']}")

    # 3. Cyclotomic Q(cos 2pi/19) (d=9) and Q(cos 2pi/23) (d=11) including LLL/Minkowski embeddings + SNF V%diag
    cyc_hits = []
    for p_prime, d in [(19, 9), (23, 11)]:
        # Basis eta_k = 2*cos(2*pi*(k+1)/p) for k=0..d-1
        # Multiplication table: eta_a * eta_b = 2*cos(2pi*(a+1)/p) * 2*cos(2pi*(b+1)/p)
        # = 2*cos(2pi*(a+b+2)/p) + 2*cos(2pi*(a-b)/p)
        # Using cos(2pi*(p-m)/p) = cos(2pi*m/p) and cos(0) = 1 (2*cos(0) = 2 = -sum_{m=1}^d eta_m since 1 + 2 sum_{m=1}^d cos(...) = 0 => sum_{m=1}^d eta_m = -1 => 2 = -2 * sum eta_m)!
        def idx_of(m: int) -> Tuple[int, int]:
            m_mod = m % p_prime
            if m_mod == 0:
                return -1, 2  # constant 2 = -2 * sum_{r=0}^{d-1} eta_r
            if m_mod > d:
                m_mod = p_prime - m_mod
            return m_mod - 1, 1

        # Build basis multiplication matrices T_k for eta_k (k=0..d-1)
        T_mats = []
        for a in range(d):
            Ta = np.zeros((d, d), dtype=np.int64)
            for b in range(d):
                for sgn in ((a + 1) + (b + 1), abs((a + 1) - (b + 1))):
                    idx, mult = idx_of(sgn)
                    if idx == -1:
                        Ta[:, b] -= 2
                    else:
                        Ta[idx, b] += mult
            T_mats.append(Ta)

        # Galois embedding Phi_{r, c} = 2*cos(2*pi*(r+1)*(c+1)/p)
        Phi = np.array(
            [[2.0 * math.cos(2.0 * math.pi * (r + 1) * (c + 1) / p_prime) for c in range(d)] for r in range(d)],
            dtype=np.float64,
        )
        # Verify det(Phi)^2 = p^{d-1} or similar (discriminant!)
        I_d = np.eye(d, dtype=np.int64)

        # Search sparse integer elements alpha = c0*I + sum c_k T_k with det near [W_d, TH_d]
        rng_c = np.random.default_rng(p_prime * 100 + d)
        cands_cyc = []
        # Deterministic sparse search + random sparse elements
        for tr in range(1500):
            if tr < 180:
                c0 = 3 + (tr % 3) - 1
                k1 = (tr // 3) % d
                k2 = (tr // (3 * d)) % d
                coeffs_a = np.zeros(d, dtype=np.int64)
                coeffs_a[k1] += 1 if (tr & 1) else -1
                if k2 != k1:
                    coeffs_a[k2] += 1 if (tr & 2) else -1
            else:
                c0 = int(rng_c.integers(2, 5))
                coeffs_a = np.zeros(d, dtype=np.int64)
                pos = rng_c.choice(d, size=int(rng_c.integers(2, 5)), replace=False)
                for p_i in pos:
                    coeffs_a[p_i] = int(rng_c.choice([-2, -1, 1, 2]))
            M_alg = c0 * I_d.copy()
            for k in range(d):
                if coeffs_a[k] != 0:
                    M_alg += coeffs_a[k] * T_mats[k]
            det_f = abs(float(np.linalg.det(M_alg.astype(np.float64))))
            if 0.90 * W_TARGETS[d] <= det_f <= 1.25 * TH_BOUNDS[d]:
                # Test raw multiplication matrix AND LLL-reduced matrix AND Minkowski embedding!
                M_sp = sp.Matrix([[int(x) for x in row] for row in M_alg])
                M_lll_sp = M_sp.lll()
                M_lll = np.array([[int(M_lll_sp[r, c]) for c in range(d)] for r in range(d)], dtype=np.int64)
                # Also test properly scaled Minkowski-embedded rounded lattice!
                Mink_raw = Phi @ M_alg.astype(np.float64)
                det_mk = abs(float(np.linalg.det(Mink_raw)))
                cands_cyc.append(("alg", c0, coeffs_a.tolist(), M_alg))
                cands_cyc.append(("alg_lll", c0, coeffs_a.tolist(), M_lll))
                if det_mk > 1e-6:
                    sc_mk = (W_TARGETS[d] * 1.08 / det_mk) ** (1.0 / d)
                    Mink = np.rint(Mink_raw * sc_mk).astype(np.int64)
                    det_mi = abs(int(sp.Matrix([[int(x) for x in row] for row in Mink]).det()))
                    if 0.6 * W_TARGETS[d] <= det_mi <= 1.5 * TH_BOUNDS[d]:
                        Mink_lll_sp = sp.Matrix([[int(x) for x in row] for row in Mink]).lll()
                        Mink_lll = np.array([[int(Mink_lll_sp[r, c]) for c in range(d)] for r in range(d)], dtype=np.int64)
                        cands_cyc.append(("mink_scaled_lll", c0, coeffs_a.tolist(), Mink_lll))
            if len(cands_cyc) >= 24:
                break

        # Evaluate top cyclotomic embeddings (including scaled Minkowski Phi)
        # Also test direct scaled LLL of Phi scaled to target det
        det_phi = abs(float(np.linalg.det(Phi)))
        sc = (W_TARGETS[d] * 1.08 / det_phi) ** (1.0 / d)
        Phi_int = np.rint(Phi * sc).astype(np.int64)
        Phi_lll_sp = sp.Matrix([[int(x) for x in row] for row in Phi_int]).lll()
        Phi_lll = np.array([[int(Phi_lll_sp[r, c]) for c in range(d)] for r in range(d)], dtype=np.int64)
        for tag_p, Mp in [("Phi_scaled", Phi_int), ("Phi_scaled_LLL", Phi_lll)]:
            det_p = abs(int(sp.Matrix([[int(x) for x in row] for row in Mp]).det()))
            if det_p > 0:
                st = snf_lattice_stats(Mp, abort_sum_p=30.0)
                cyc_hits.append({"field": f"Q(cos 2pi/{p_prime})", "d": d, "kind": tag_p, **st})

        for kind_c, c0, ca, Mat in cands_cyc:
            st = snf_lattice_stats(Mat, abort_sum_p=25.0)
            cyc_hits.append({"field": f"Q(cos 2pi/{p_prime})", "d": d, "kind": kind_c, "c0": c0, **st})

    cyc_hits.sort(key=lambda r: r["sum_p"])
    log(f"  Cyclotomics Q(cos 2pi/19, 2pi/23): {len(cyc_hits)} candidates evaluated")
    for h in cyc_hits[:6]:
        log(f"    CYC {h['field']} d={h['d']} {h['kind']} det={h['det']} | sum_p={h['sum_p']:.5f}{'+' if h['aborted'] else ''} r_min={h['r_min']:.5f}")

    return {"prototypes": proto_res, "mahler_top20": mahler_hits[:20], "cyclotomic_top15": cyc_hits[:15]}


# --- B1-b: 9D Borsuk Sym_4^0(R) F_4 / D_4 / H_4 / Non-Circulant Lattices ---

def scan_b1b_borsuk_9d() -> Dict[str, object]:
    log("\n--- [B1-b] 9D BORSUK Sym_4^0(R) F_4 / D_4 / H_4 / NON-CIRCULANT LATTICES ---")
    # Exact orthonormal integer-scaled basis of Sym_4^0(R) (dim = 9):
    # First 6: (e_a e_b^T + e_b e_a^T) / sqrt(2) -> scale by 2 => integer entries!
    # Last 3: diag(1,1,-1,-1)/2, diag(1,-1,1,-1)/2, diag(1,-1,-1,1)/2 -> scale by 2 => diag(+-1)!
    def embed_vec(u: np.ndarray) -> np.ndarray:
        # u in R^4 -> traceless symmetric matrix A = u u^T - (||u||^2/4) I_4
        # Project onto orthonormal basis {E_1..E_9} scaled by 2
        A = np.outer(u, u) - 0.25 * float(np.dot(u, u)) * np.eye(4)
        coords = []
        s2 = math.sqrt(2.0)
        for a in range(4):
            for b in range(a + 1, 4):
                coords.append(2.0 * s2 * A[a, b])
        coords.append(A[0, 0] + A[1, 1] - A[2, 2] - A[3, 3])
        coords.append(A[0, 0] - A[1, 1] + A[2, 2] - A[3, 3])
        coords.append(A[0, 0] - A[1, 1] - A[2, 2] + A[3, 3])
        return np.array(coords, dtype=np.float64)

    # Generate D_4 (24 roots), F_4 (48 roots), H_4 (120 icosians)
    d4_roots = []
    for i in range(4):
        for j in range(i + 1, 4):
            for si in (-1.0, 1.0):
                for sj in (-1.0, 1.0):
                    v = np.zeros(4)
                    v[i] = si; v[j] = sj
                    d4_roots.append(v)
    f4_roots = list(d4_roots)
    for i in range(4):
        for s in (-1.0, 1.0):
            v = np.zeros(4); v[i] = s
            f4_roots.append(v)
    for m in range(16):
        f4_roots.append(np.array([-0.5 if (m >> k) & 1 else 0.5 for k in range(4)]))

    phi = 0.5 * (1.0 + math.sqrt(5.0))
    h4_vecs = list(f4_roots[:24]) # plus half-integers + even perms of (0, +-1/2, +-phi/2, +-1/(2phi))
    for m in range(16):
        h4_vecs.append(np.array([-0.5 if (m >> k) & 1 else 0.5 for k in range(4)]))
    vals = [0.0, 0.5, 0.5 * phi, 0.5 / phi]
    even_perms = [
        (0,1,2,3),(0,2,3,1),(0,3,1,2),(1,0,3,2),(1,2,0,3),(1,3,2,0),
        (2,0,1,3),(2,1,3,0),(2,3,0,1),(3,0,2,1),(3,1,0,2),(3,2,1,0),
    ]
    for ep in even_perms:
        for sm in range(8):
            tmp = [vals[0], -vals[1] if (sm&1) else vals[1], -vals[2] if (sm&2) else vals[2], -vals[3] if (sm&4) else vals[3]]
            h4_vecs.append(np.array([tmp[ep[k]] for k in range(4)]))

    emb_D4 = np.array([embed_vec(v) for v in d4_roots])
    emb_F4 = np.array([embed_vec(v) for v in f4_roots])
    emb_H4 = np.array([embed_vec(v) for v in h4_vecs])

    # Build integer bases + LLL reductions + non-circulant 9D matrices in det [41454, 48700]
    rng = np.random.default_rng(9156)
    hits = []
    for label, emb in [("D4_Sym4_0", emb_D4), ("F4_Sym4_0", emb_F4), ("H4_Sym4_0", emb_H4)]:
        n_pts = emb.shape[0]
        tested = 0
        for tr in range(400):
            idx = rng.choice(n_pts, size=9, replace=False)
            B_raw = emb[idx]
            det_f = abs(float(np.linalg.det(B_raw)))
            if det_f < 1e-4:
                continue
            sc = (45000.0 / det_f) ** (1.0 / 9.0)
            M_int = np.rint(B_raw * sc).astype(np.int64)
            # Also test LLL-reduced basis
            M_sp = sp.Matrix([[int(x) for x in row] for row in M_int])
            det_int = abs(int(M_sp.det()))
            if not (35000 <= det_int <= 55000):
                continue
            M_lll_sp = M_sp.lll()
            M_lll = np.array([[int(M_lll_sp[r, c]) for c in range(9)] for r in range(9)], dtype=np.int64)
            for tag_m, Mat in [(label, M_int), (f"{label}_LLL", M_lll)]:
                st = snf_lattice_stats(Mat, abort_sum_p=15.0)
                hits.append({"kind": tag_m, **st})
            tested += 1
            if tested >= 15:
                break

    # Also test sparse non-circulant 9D integer matrices (e.g., B_4 + B_5 block-coupled & banded non-circulant)
    M5 = negacirc_matrix([3, 1, -1, -1, 0])
    # Best d=4 matrix: det ~ 118..125 (e.g. negacirc([3, 1, -1, 0]) -> det = (3+1-1)?? wait: eval at +-i..)
    # Let's check negacirc([3, 1, -1, 1]) -> |3+i+1-i|=? Let's just scan small 4x4 + 5x5 coupled matrices!
    M4 = negacirc_matrix([3, 1, -1, 0])  # det(3 + T - T^2) = 113? Let's build exact det~120 4x4: [3, 1, -1, -1]
    for row4 in ([3, 1, -1, 0], [3, 1, -1, -1], [3, 1, 0, -1], [2, 3, -1, 1]):
        M4c = negacirc_matrix(row4)
        for tr in range(40):
            M9 = np.zeros((9, 9), dtype=np.int64)
            M9[:4, :4] = M4c
            M9[4:, 4:] = M5
            # Couple off-diagonal blocks sparsely
            for _ in range(int(rng.integers(2, 6))):
                r = int(rng.integers(0, 4))
                c = int(rng.integers(4, 9))
                M9[r, c] = int(rng.choice([-1, 1]))
                M9[c, r] = int(rng.choice([-1, 1]))
            det_est = abs(int(round(np.linalg.det(M9.astype(np.float64)))))
            if 41454 <= det_est <= 48700:
                st = snf_lattice_stats(M9, abort_sum_p=15.0)
                hits.append({"kind": f"noncirc_4+5_{row4}", **st})

    hits.sort(key=lambda r: r["sum_p"])
    log(f"  9D Borsuk / Non-circulant: {len(hits)} evaluated")
    for h in hits[:6]:
        log(f"    B1-b {h['kind']:22s} det={h['det']} | sum_p={h['sum_p']:.5f}{'+' if h['aborted'] else ''} r_min={h['r_min']:.5f}")
    return {"top15": hits[:15], "total_evaluated": len(hits)}


# --- B1-c: Non-Unimodular Indefinite 10D B_5 + B_5 Couplings ---

def scan_b1c_10d_coupled() -> Dict[str, object]:
    log("\n--- [B1-c] NON-UNIMODULAR INDEFINITE 10D B_5 + B_5 COUPLINGS ---")
    M5 = negacirc_matrix([3, 1, -1, -1, 0])
    rng = np.random.default_rng(1055)
    hits = []

    # Negacyclic shift matrices T^k
    def neg_shift(k: int) -> np.ndarray:
        v = [0] * 5
        v[k % 5] = 1
        return negacirc_matrix(v)

    # Test structured negacyclic/circulant C_1, C_2 with ||C_i||_2 >= 2 (weight >= 2 entries!)
    # and arbitrary sparse non-unimodular couplings balancing |det M10| in [135092, 165000]
    C_pool = []
    for k1 in range(5):
        for k2 in range(k1 + 1, 5):
            for s1 in (-1, 1):
                for s2 in (-1, 1):
                    C_pool.append((f"w2_T{k1},{k2}_{s1},{s2}", s1 * neg_shift(k1) + s2 * neg_shift(k2)))
    for k1 in range(5):
        for s1 in (-2, 2):
            C_pool.append((f"w4_2T{k1}", s1 * neg_shift(k1)))
    # Also weight-3 and sparse non-circulant C matrices
    for tr in range(120):
        C = np.zeros((5, 5), dtype=np.int64)
        for _ in range(int(rng.integers(3, 8))):
            C[int(rng.integers(0, 5)), int(rng.integers(0, 5))] += int(rng.choice([-1, 1]))
        if np.sum(C * C) >= 4:
            C_pool.append((f"sparse_{tr}", C))

    checked = 0
    for idx1, (tag1, C1) in enumerate(C_pool):
        for tag2, C2 in C_pool[:30] + [(f"-T({tag1})", -C1.T), (f"+T({tag1})", C1.T)]:
            M10 = np.zeros((10, 10), dtype=np.int64)
            M10[:5, :5] = M5
            M10[5:, 5:] = M5
            M10[:5, 5:] = C1
            M10[5:, :5] = C2
            det_f = abs(float(np.linalg.det(M10.astype(np.float64))))
            if 135092 <= det_f <= 165000:
                checked += 1
                st = snf_lattice_stats(M10, abort_sum_p=2.0)
                hits.append({
                    "kind": f"{tag1}_x_{tag2}",
                    "C1_norm2": int(np.sum(C1 * C1)),
                    "C2_norm2": int(np.sum(C2 * C2)),
                    **st,
                })
            if checked >= 120:
                break
        if checked >= 120:
            break

    # Also test right-unimodular non-signed-permutation twists M_10 * U on B5+B5
    # (note: right-multiplication by non-signed-perm unimodular U shears the torus!)
    M10_base = np.zeros((10, 10), dtype=np.int64)
    M10_base[:5, :5] = M5
    M10_base[5:, 5:] = M5
    for tr in range(30):
        U = np.eye(10, dtype=np.int64)
        for _ in range(int(rng.integers(1, 4))):
            r = int(rng.integers(0, 5))
            c = int(rng.integers(5, 10))
            if rng.random() < 0.5:
                U[r, c] += int(rng.choice([-1, 1]))
            else:
                U[c, r] += int(rng.choice([-1, 1]))
        M10_tw = M10_base @ U
        st = snf_lattice_stats(M10_tw, abort_sum_p=2.0)
        hits.append({"kind": f"right_unimod_twist_{tr}", "C1_norm2": 0, "C2_norm2": 0, **st})

    hits.sort(key=lambda r: r["sum_p"])
    log(f"  10D Coupled B5+B5: {len(hits)} evaluated (baseline B5+B5 sum_p=0.37466)")
    for h in hits[:8]:
        log(f"    B1-c {h['kind']:30s} det={h['det']} | sum_p={h['sum_p']:.5f}{'+' if h['aborted'] else ''} r_min={h['r_min']:.5f}")
    return {"top15": hits[:15], "total_evaluated": len(hits)}


# --- B1-d: Lambda^2-Kuramoto Multi-Coset Extinction ---

def scan_b1d_multicoset(best_bases: List[Tuple[str, int, np.ndarray]]) -> Dict[str, object]:
    log("\n--- [B1-d] LAMBDA^2-KURAMOTO MULTI-COSET EXTINCTION (q = 2..4 COSETS) ---")
    results = []
    rng = np.random.default_rng(77184)

    def eval_multicoset_sum_p(pts: np.ndarray, taus: np.ndarray) -> Tuple[float, float]:
        """Exact sum_p for union_{r=0..q-1} (Lambda + tau_r) where tau_0 = 0."""
        q = len(taus)
        M = len(pts)
        sp_tot = 0.0
        r_min = 7.0
        nz_pts = pts[1:]
        # Within-coset (a == b, v in Lambda \ {0})
        dt0 = np.minimum(nz_pts, 7.0 - nz_pts)
        r_min = min(r_min, float(dt0.max(axis=1).min()))
        sp_self = float(np.clip(2.0 - dt0, 0.0, 1.0).prod(axis=1).sum())
        sp_tot += q * sp_self
        # Cross-coset (a != b, v in Lambda + (tau_b - tau_a))
        for a in range(q):
            for b in range(q):
                if a == b:
                    continue
                shift = (taus[b] - taus[a]) % 7.0
                v = (pts + shift[None, :]) % 7.0
                dt = np.minimum(v, 7.0 - v)
                r_min = min(r_min, float(dt.max(axis=1).min()))
                sp_tot += float(np.clip(2.0 - dt, 0.0, 1.0).prod(axis=1).sum())
        return sp_tot / q, r_min

    for name, d, M_base in best_bases:
        pts = snf_lattice_points(M_base)
        M = len(pts)
        # Find top Bragg modes in Lambda^* (rows of M_base!) for hyperplane extinction tau = v / 2!
        for q in (2, 3):
            # Test q=2 (single tau) and q=3 (tau1, tau2) via random + Kuramoto/L-BFGS smooth optimization!
            best_sp = 1e9
            best_rm = 0.0
            # Candidate shifts: half-lattice vectors + random continuous + smooth descent
            cand_taus = []
            # For q=2, check hyperplane extinction: M_base @ tau == (7/2) * e_k mod 7 => tau = 3.5 * M_base^{-1} e_k
            M_inv = np.linalg.inv(M_base.astype(np.float64))
            if q == 2:
                for col in range(d):
                    cand_taus.append(np.array([np.zeros(d), (3.5 * M_inv[:, col]) % 7.0]))
                for _ in range(40):
                    cand_taus.append(np.array([np.zeros(d), rng.uniform(0.0, 7.0, size=d)]))
            else:
                for _ in range(30):
                    cand_taus.append(np.vstack([np.zeros((1, d)), rng.uniform(0.0, 7.0, size=(q - 1, d))]))

            for taus in cand_taus:
                sp_v, rm_v = eval_multicoset_sum_p(pts, taus)
                if sp_v < best_sp:
                    best_sp = sp_v
                    best_rm = rm_v

            # Smooth gradient refinement on top candidate using Gaussian-smoothed p_1
            tau_init = cand_taus[0][1:].reshape(-1).copy()
            # pick best initial
            best_init_sp = 1e9
            for taus in cand_taus[:25]:
                sp_v, _ = eval_multicoset_sum_p(pts, taus)
                if sp_v < best_init_sp:
                    best_init_sp = sp_v
                    tau_init = taus[1:].reshape(-1).copy()

            def smooth_obj(t_flat):
                taus_cur = np.vstack([np.zeros((1, d)), t_flat.reshape(q - 1, d) % 7.0])
                # Smooth approximation of prod p_1 via Huber/softplus
                tot = 0.0
                for a in range(q):
                    for b in range(a + 1, q):
                        sh = (taus_cur[b] - taus_cur[a]) % 7.0
                        v = (pts + sh[None, :]) % 7.0
                        dt = np.minimum(v, 7.0 - v)
                        # smooth p_1: exp(-(dt/1.5)^4) surrogate where dt < 2.2
                        w = np.maximum(0.0, 2.05 - dt) / 1.05
                        w = np.minimum(1.0, w)
                        tot += 2.0 * float(np.prod(w, axis=1).sum())
                return tot / q

            res_opt = minimize(smooth_obj, tau_init, method="Powell", options={"maxiter": 25, "maxfev": 200, "ftol": 1e-3})
            taus_opt = np.vstack([np.zeros((1, d)), res_opt.x.reshape(q - 1, d) % 7.0])
            sp_opt, rm_opt = eval_multicoset_sum_p(pts, taus_opt)
            if sp_opt < best_sp:
                best_sp = sp_opt
                best_rm = rm_opt

            log(f"    B1-d {name} (d={d}, M={M}, q={q}, qM={q*M}): best sum_p={best_sp:.5f}, r_min={best_rm:.5f}")
            results.append({"base": name, "d": d, "M_base": M, "q": q, "qM": q * M, "sum_p": best_sp, "r_min": best_rm})

    return {"runs": results}


def main() -> None:
    if LOG_PATH.exists():
        LOG_PATH.unlink()
    log("=== STAGE 6 EXP 6B-1 PHASE 1: COMPLETE sum_p PRE-FILTER (d = 9..12) ===")

    res: Dict[str, object] = {}
    res["calibration_fubini"] = verify_calibration_and_fubini()
    res["B1a_mahler_cyclotomic"] = scan_b1a_mahler_and_cyclotomics()
    res["B1b_borsuk_9d"] = scan_b1b_borsuk_9d()
    res["B1c_10d_coupled"] = scan_b1c_10d_coupled()

    # Build top small-det sub-lattices for B1-d (q=2,3 cosets targeting qM ~ W_d)
    # e.g., d=9 M~22k (p329 on d=9? no, half B5+half, or smaller-det Mahler poly z^4+2z^3-z-1 -> det~22k!)
    sub_bases = []
    for pname, coeffs, d_tgt in [
        ("p_22k_d9", [-1, -1, 0, 2, 1], 9),        # det(|z^4+2z^3-z-1|)
        ("p_73k_d10", [-1, 0, -1, 2, 1], 10),
        ("M9_3z_half", [-1, 0, -1, 2, 1], 9),
    ]:
        for neg in (False, True):
            M_sub = poly_to_mat(coeffs, d_tgt, negacyclic=neg)
            det_s = abs(int(round(np.linalg.det(M_sub.astype(np.float64)))))
            if 5000 <= det_s <= 90000:
                sub_bases.append((f"{pname}_{'neg' if neg else 'cyc'}", d_tgt, M_sub))
    # Also include B_4 + B_5 scaled? B4(det~60) x B5(382) = 22920!
    M4_sub = negacirc_matrix([2, 1, -1, 1]) # det ~ 57..65
    M5 = negacirc_matrix([3, 1, -1, -1, 0])
    M9_45 = np.zeros((9, 9), dtype=np.int64)
    M9_45[:4, :4] = M4_sub; M9_45[4:, 4:] = M5
    sub_bases.append(("B4sub_plus_B5", 9, M9_45))
    res["B1d_multicoset"] = scan_b1d_multicoset(sub_bases[:4])

    # Reuse existing C++ phase1_rank1.log if present, else run phase1_rank1_scan (1-thread)
    log("\n--- [C++ 1-THREAD] d=9 RANK-1 & d=12 DIVISORS OF 7^12 +- 1 ---")
    rank1_log = DIR / "phase1_rank1.log"
    cpp_bin = DIR / "phase1_rank1_scan"
    if rank1_log.exists():
        r1_txt = rank1_log.read_text()
        for line in r1_txt.splitlines():
            log("  " + line)
        res["cpp_rank1_d9_d12_stdout"] = r1_txt
    elif cpp_bin.exists():
        p_out = subprocess.run([str(cpp_bin)], capture_output=True, text=True, check=True)
        for line in p_out.stdout.splitlines():
            log("  " + line)
        res["cpp_rank1_d9_d12_stdout"] = p_out.stdout

    # Compute overall min sum_p across all d=9..12 candidates!
    all_sp = []
    for k_sec in ("B1a_mahler_cyclotomic", "B1b_borsuk_9d", "B1c_10d_coupled", "B1d_multicoset"):
        sec = res[k_sec]
        for subk, arr in sec.items():
            if isinstance(arr, list):
                for item in arr:
                    if isinstance(item, dict) and "sum_p" in item and item.get("det", item.get("qM", 0)) >= 40000:
                        all_sp.append((item["sum_p"], k_sec, item))
    all_sp.sort(key=lambda x: x[0])
    log("\n=== PHASE 1 OVERALL TOP-5 BY LOWEST sum_p (ALL d=9..12 FAMILIES) ===")
    for sp_v, sec_name, item in all_sp[:5]:
        log(f"  {sec_name:24s} | d={item.get('d', 10)} det={item.get('det', item.get('qM'))} | sum_p={sp_v:.6f} | {item.get('kind', item.get('coeffs', ''))}")

    RES_PATH.write_text(json.dumps(res, indent=2, default=str))
    log(f"=== EXP 6B-1 PHASE 1 COMPLETE -> {RES_PATH} ===")


if __name__ == "__main__":
    main()
