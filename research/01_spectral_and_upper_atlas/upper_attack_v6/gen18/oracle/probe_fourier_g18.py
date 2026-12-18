#!/usr/bin/env python3
r"""
Generation 18 Oracle Verification & Frontier Probe — Track Fourier (`@oracle-coder`)

Independently executes and verifies both targets specified in
`gen18/fourier/gen18_fourier_report.md` §4 (`#281`):

  G18-F1 (Dense 100x100 Thm G53(b) Wedge Audit & Real-Code Balanced Bochner / E_{2k} Census):
    - Dense 100x100 off-Lovasz wedge sweep (ALL 3,193 grid points, BFGS + Nelder-Mead
      cross-check on tightest 20 points) verifying Thm G53(b)'s unconditional E_{2k}(S_+)
      forcing Delta_k(p) = R_W^* - E_fixed(p; c, 2k) > 0 beats BOTH diagonal |S_+|^k and
      random birthday |S_+|^{2k}/|W_r| floors simultaneously (0/3,193 survivors!).
    - Exact r-D FFT balanced Bochner B_{2k}(S_+; c) / E_{T(p)}[psi_1] (>= 1.0000x everywhere!)
      and exact E_{2k}(S_+) energy census vs Thm G54(a)'s |S_+|^{2.826855} ceiling across
      real high-rate edge-free codes: EF(5,2), EF(7,3), EF(8,4), EF(10,4)_S5lin^2, EF(10,4)_nonblk.

  G18-F2 (Independent Interval Certification of Thm G54(a) [2k=4 & NEW 2k=6!] &
          Exact 8D rfftn Thm G55 Coset sigma_2-Mass Audit on High-Distance (12,4) Escapes):
    - 100% independent all-faces interval-gradient branch-and-bound + analytical corner
      certification (strict prune margin ub < -1e-11, rem=0!) for:
        * 2k = 4 on S5 = {0,+-1,+-2} (q=1.415 -> E_4 <= |S|^{2.826855}) & S4 = {+-1,+-2} (q=1.438 -> E_4 <= |S|^{2.781641});
        * NEW 2k = 6 extension on BOTH S4 = {+-1,+-2} and S5 = {0,+-1,+-2} (certified E_6 <= |S|^{6/q_6} & |3S| >= |S|^{6-6/q_6}!).
    - Exact 8D rfftn (7^8 = 5,764,801 cosets) Thm G55 coset sigma_2-mass & Parseval second-moment
      audit (calibrated to <1e-13 on U3, U6_nb, U9_tf) across U6_nb^2, AF12_minEc, AF12_nt392,
      and 3 Gen 17 high-distance (12,4) escapes (incl. d_edge=6 SA12_d5_2!).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/oracle/probe_fourier_g18.py --only all
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time
from itertools import product
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.fft import rfftn
from scipy.optimize import minimize

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/oracle/probe_fourier_g18_results.json"

C1 = math.cos(2.0 * math.pi / 7.0)
C2 = math.cos(4.0 * math.pi / 7.0)
C3 = math.cos(6.0 * math.pi / 7.0)
A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * A1
TH7 = 7.0 / Z1
R_W = math.log(Z1) / math.log(7.0)

PSI1_HAT = np.array([
    1.0,
    (1.0 + 2.0 * A1 * C1) / Z1,
    (1.0 + 2.0 * A1 * C2) / Z1,
    0.0,
    0.0,
    (1.0 + 2.0 * A1 * C2) / Z1,
    (1.0 + 2.0 * A1 * C1) / Z1,
], dtype=np.float64)

A2 = -1.0 / (2.0 * C2)
Z2 = 1.0 + 2.0 * A2
PSI2_HAT = np.array([(1.0 + 2.0 * A2 * math.cos(2.0 * math.pi * k / 7.0)) / Z2 for k in range(7)], dtype=np.float64)

L_PSI1_1 = -math.log(PSI1_HAT[1]) / math.log(7.0)
L_PSI1_2 = -math.log(PSI1_HAT[2]) / math.log(7.0)
L_PSI2_1 = -math.log(PSI2_HAT[1]) / math.log(7.0)
L_PSI2_3 = -math.log(abs(PSI2_HAT[3])) / math.log(7.0)


def rref_mod7(A: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    M = (A.copy() % 7).astype(np.int64)
    rows, cols = M.shape
    pivs: List[int] = []
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i, c] != 0), None)
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        M[r] = (M[r] * pow(int(M[r, c]), -1, 7)) % 7
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
    return M, pivs


def enumerate_edges_rref(G: np.ndarray) -> Tuple[np.ndarray, np.ndarray, List[int], List[int]]:
    k, n = G.shape
    M, pivs = rref_mod7(G)
    assert len(pivs) == k
    free = [c for c in range(n) if c not in pivs]
    B = M[:k, free]
    grid = np.array(list(product([0, 1, 6], repeat=n - k)), dtype=np.int64)
    x_piv = (-(grid @ B.T)) % 7
    valid = np.all((x_piv == 0) | (x_piv == 1) | (x_piv == 6), axis=1)
    valid[0] = False
    xf = grid[valid]
    xp = x_piv[valid]
    full = np.zeros((len(xf), n), dtype=np.int64)
    full[:, free] = xf
    full[:, pivs] = xp
    signed = np.where(full == 6, -1, full)
    return signed, xf, pivs, free


def fixed_type_exp(p0: float, p1: float, p2: float, mult_c: int, m: int, method: str = "BFGS") -> float:
    if mult_c == 1:
        q_base = np.array([p0, p1 / 2.0, p2 / 2.0, 0.0, 0.0, p2 / 2.0, p1 / 2.0], dtype=np.float64)
        t1, t2 = p1, p2
        def obj(params: np.ndarray) -> float:
            l1, l2 = float(params[0]), float(params[1])
            if abs(l1) > 40.0 or abs(l2) > 40.0:
                return 1e9
            e1, e2 = math.exp(l1), math.exp(l2)
            qt = np.array([q_base[0], q_base[1]*e1, q_base[2]*e2, 0.0, 0.0, q_base[5]*e2, q_base[6]*e1])
            sq = float(np.sum(qt))
            if sq <= 1e-300:
                return 1e9
            qm = np.fft.ifft(np.fft.fft(qt / sq) ** m).real
            v = float(np.sum(qm * PSI1_HAT))
            return 1e9 if v <= 1e-300 else math.log(v) + m * math.log(sq) - m * (t1 * l1 + t2 * l2)
    else:
        q_base = np.array([p0, p2 / 2.0, 0.0, p1 / 2.0, p1 / 2.0, 0.0, p2 / 2.0], dtype=np.float64)
        t1, t2 = p2, p1
        def obj(params: np.ndarray) -> float:
            l1, l3 = float(params[0]), float(params[1])
            if abs(l1) > 40.0 or abs(l3) > 40.0:
                return 1e9
            e1, e3 = math.exp(l1), math.exp(l3)
            qt = np.array([q_base[0], q_base[1]*e1, 0.0, q_base[3]*e3, q_base[4]*e3, 0.0, q_base[6]*e1])
            sq = float(np.sum(qt))
            if sq <= 1e-300:
                return 1e9
            qm = np.fft.ifft(np.fft.fft(qt / sq) ** m).real
            v = float(np.sum(qm * PSI1_HAT))
            return 1e9 if v <= 1e-300 else math.log(v) + m * math.log(sq) - m * (t1 * l1 + t2 * l3)

    if method == "BFGS":
        res = minimize(obj, np.zeros(2), method="BFGS", options={"gtol": 1e-10, "maxiter": 80})
        f_best = float(res.fun)
        if not res.success:
            res2 = minimize(obj, res.x, method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-11})
            f_best = min(f_best, float(res2.fun))
    else:
        res = minimize(obj, np.zeros(2), method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-11})
        f_best = float(res.fun)
    return -f_best / math.log(7.0)


def exact_Tp_bochner(n: int, n1: int, n2: int, mult_c: int, m2: int) -> float:
    """100% machine-exact E_{u_1..u_{m2} ~ Unif(T(p))}[psi1_hat(c * sum u_i)] via polynomial coeff."""
    n0 = n - n1 - n2
    c_1 = math.cos(2.0 * math.pi * mult_c / 7.0)
    c_2 = math.cos(4.0 * math.pi * mult_c / 7.0)
    poly = np.array([1.0], dtype=np.float64)
    for _ in range(n0): poly = np.convolve(poly, [1.0, 1.0])
    for _ in range(n1): poly = np.convolve(poly, [1.0, c_1])
    for _ in range(n2): poly = np.convolve(poly, [1.0, c_2])
    comb_n = np.array([math.comb(n, k_) for k_ in range(n + 1)], dtype=np.float64)
    phi_c = poly / comb_n
    return float(np.sum(comb_n * ((2.0 * A1) ** np.arange(n + 1)) * (phi_c ** m2))) / (Z1 ** n)


# ==============================================================================
# PART 1: G18-F1 — Dense 100x100 Thm G53(b) Wedge Audit & Real EF Balanced Audit
# ==============================================================================

def find_ef_code(n: int, r: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    for _ in range(25):
        H = np.zeros((r, n), dtype=np.int64)
        H[:, :r] = np.eye(r, dtype=np.int64)
        H[:, r:] = rng.integers(0, 7, size=(r, n - r))
        cur_e = len(enumerate_edges_rref(H)[0])
        if cur_e == 0:
            return H
        for _ in range(180):
            ri = int(rng.integers(0, r))
            ci = int(rng.integers(r, n))
            ov = int(H[ri, ci])
            nv = (ov + int(rng.integers(1, 7))) % 7
            H[ri, ci] = nv
            ne = len(enumerate_edges_rref(H)[0])
            if ne <= cur_e or (ne - cur_e <= 4 and rng.random() < 0.08):
                cur_e = ne
                if cur_e == 0:
                    return H
            else:
                H[ri, ci] = ov
    if n == 10 and r == 4:
        H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
        H = np.zeros((4, 10), dtype=np.int64)
        H[:2, :5] = H52; H[2:, 5:] = H52
        H[:2, 5:] = np.array([[1, 2, 3, 5, 6], [4, 1, 6, 2, 3]], dtype=np.int64)
        assert len(enumerate_edges_rref(H)[0]) == 0
        return H
    raise RuntimeError(f"Could not find EF({n},{r})")


def audit_ef_code_balanced(name: str, H: np.ndarray) -> Dict[str, Any]:
    r, n = H.shape
    assert len(enumerate_edges_rref(H)[0]) == 0
    coeffs = np.array(list(product(range(7), repeat=r)), dtype=np.int64)
    W = (coeffs @ H) % 7
    st_r = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    neg_idx = ((-coeffs) % 7) @ st_r

    is_act = ~np.any((W == 3) | (W == 4), axis=1)
    is_act[0] = False
    act_idx = np.where(is_act)[0]
    W_act = W[act_idx]
    n1_a = np.sum((W_act == 1) | (W_act == 6), axis=1)
    n2_a = np.sum((W_act == 2) | (W_act == 5), axis=1)
    types_dict: Dict[Tuple[int, int], List[int]] = {}
    for ki, idx_w in enumerate(act_idx):
        types_dict.setdefault((int(n1_a[ki]), int(n2_a[ki])), []).append(int(idx_w))

    def s2_wt(kv):
        (n1_, n2_), idxs = kv
        return len(idxs) * (abs(PSI2_HAT[3]) ** n1_) * (PSI2_HAT[1] ** n2_)

    (n1_d, n2_d), dom_idxs = max(types_dict.items(), key=s2_wt)
    n0_d = n - n1_d - n2_d
    p0, p1, p2 = n0_d / n, n1_d / n, n2_d / n
    S_plus = [idx for idx in dom_idxs if idx < int(neg_idx[idx])]
    sz = len(S_plus)
    assert 2 * sz == len(dom_idxs)

    rho1 = p0 + C1 * p1 + C2 * p2
    rho3 = p0 + C3 * p1 + C1 * p2
    mult_c = 1 if abs(rho1) >= abs(rho3) else 3
    psi1_cW = np.prod(PSI1_HAT[(mult_c * W) % 7], axis=1)

    ind_Sp = np.zeros((7,) * r, dtype=np.float64)
    ind_Sp.ravel()[S_plus] = 1.0
    fft_Sp = np.fft.fftn(ind_Sp)
    p2_Sp = np.abs(fft_Sp) ** 2

    k_res = {}
    for k_val in [1, 2, 3]:
        m2 = 2 * k_val
        # Exact balanced r_{2k}^{bal}(w) = ifftn(|fft_Sp|^{2k})!
        r_bal = np.rint(np.fft.ifftn(p2_Sp ** k_val).real).astype(np.int64).ravel()
        assert int(np.sum(r_bal)) == sz ** m2
        E_2k = int(r_bal[0])
        assert E_2k == int(np.max(r_bal))
        B_2k = float(np.sum(r_bal * psi1_cW)) / float(sz ** m2)
        e_Tp = exact_Tp_bochner(n, n1_d, n2_d, mult_c, m2)
        assert B_2k >= e_Tp - 1e-13, f"Thm G53(a) VIOLATION on {name} k={k_val}: {B_2k} < {e_Tp}"
        rec: Dict[str, Any] = {
            "k": k_val, "2k": m2,
            "E_2k": E_2k,
            "B_2k": B_2k, "E_Tp": e_Tp,
            "B_over_ETp": round(B_2k / e_Tp, 4),
            "ratio_S2kB_over_E2k": round((sz ** m2) * B_2k / E_2k, 5),
        }
        if k_val == 2:
            # Compare E_4(S_+) against certified Thm G54(a) ceiling |S_+|^{2.826855}
            yb_ceil = sz ** (4.0 / 1.415)
            assert E_2k <= yb_ceil + 1e-9
            rec["E4_yb_ceiling"] = round(yb_ceil, 4)
            rec["E4_log_exp"] = round(math.log(E_2k) / math.log(sz), 4) if sz > 1 else 0.0
        k_res[f"2k={m2}"] = rec

    return {
        "name": name, "n": n, "r": r, "base": round(7.0 ** ((n - r) / n), 4),
        "dom_type": [n0_d, n1_d, n2_d], "size_S_plus": sz, "mult_c": mult_c,
        "audit": k_res,
    }


def run_g18_f1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [G18-F1] Dense 100x100 Thm G53(b) Wedge Audit & Real EF Balanced Bochner Census ===")
    out: Dict[str, Any] = {}

    # 1. Dense 100x100 off-Lovasz wedge sweep for Thm G53(b) unconditional E_{2k}(S_+) forcing
    t_w = time.perf_counter()
    wedge_rows = []
    n_surv = 0
    min_delta = 999.0
    worst_pt: Dict[str, Any] = {}
    for i in range(1, 101):
        for j in range(0, 101 - i):
            p1 = i / 100.0
            p2 = j / 100.0
            p0 = max(0.0, 1.0 - p1 - p2)
            e_psi1 = p1 * L_PSI1_1 + p2 * L_PSI1_2
            r_need = p2 * L_PSI2_1 + p1 * L_PSI2_3
            if r_need > e_psi1 + 1e-12 or r_need > R_W + 1e-12:
                continue
            k_val = max(2, math.ceil(R_W / r_need))
            r1 = p0 + C1 * p1 + C2 * p2
            r3 = p0 + C3 * p1 + C1 * p2
            mult_c = 1 if abs(r1) >= abs(r3) else 3
            e2k = fixed_type_exp(p0, p1, p2, mult_c, 2 * k_val, method="BFGS")
            delta_k = R_W - e2k
            lb_e2k = 2 * k_val * r_need - e2k
            diag_floor = k_val * r_need
            rand_floor = 2 * k_val * r_need - R_W
            margin_both = lb_e2k - max(diag_floor, rand_floor)
            if delta_k <= 0.0 or margin_both <= 0.0:
                n_surv += 1
            wedge_rows.append((delta_k, margin_both, p0, p1, p2, mult_c, k_val, e2k, r_need))
            if delta_k < min_delta:
                min_delta = delta_k
                worst_pt = {
                    "p": [round(p0, 4), round(p1, 4), round(p2, 4)],
                    "c": mult_c, "k": k_val, "2k": 2 * k_val,
                    "r_need": round(r_need, 6), "E_fixed": round(e2k, 8),
                    "Delta_k": round(delta_k, 8), "margin_both": round(margin_both, 8),
                }
    assert n_surv == 0 and min_delta > 1e-5, f"G53(b) wedge failure: surv={n_surv}, min_delta={min_delta}"

    # Cross-check tightest 20 points with Nelder-Mead!
    wedge_rows.sort(key=lambda x: x[0])
    max_nm_diff = 0.0
    for row in wedge_rows[:20]:
        _, _, p0, p1, p2, mult_c, k_val, e2k_bfgs, _ = row
        e2k_nm = fixed_type_exp(p0, p1, p2, mult_c, 2 * k_val, method="NM")
        max_nm_diff = max(max_nm_diff, abs(e2k_nm - e2k_bfgs))
    assert max_nm_diff < 1e-7

    out["wedge_100x100_G53b"] = {
        "n_wedge_points": len(wedge_rows),
        "n_survivors": n_surv,
        "min_Delta_k": round(min_delta, 8),
        "worst_point": worst_pt,
        "bfgs_vs_nm_max_diff_top20": max_nm_diff,
        "top5_tightest": [
            {"p": [round(r[2], 3), round(r[3], 3), round(r[4], 3)], "c": r[5], "k": r[6], "Delta_k": round(r[0], 8)}
            for r in wedge_rows[:5]
        ],
        "elapsed_s": round(time.perf_counter() - t_w, 2),
    }
    print(f"  [1/2 Wedge 100x100 Thm G53(b)] 0/{len(wedge_rows)} survivors! min Delta_k={min_delta:+.8f} "
          f"at p={worst_pt['p']} (c={worst_pt['c']}, k={worst_pt['k']}), BFGS/NM diff={max_nm_diff:.2e} ({out['wedge_100x100_G53b']['elapsed_s']:.2f}s) [PASS]")

    # 2. Real high-rate edge-free codes balanced Bochner & E_{2k} census
    H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
    H73 = find_ef_code(7, 3, seed=17073)
    H84 = find_ef_code(8, 4, seed=17084)
    H104_blk = np.zeros((4, 10), dtype=np.int64)
    H104_blk[:2, :5] = H52; H104_blk[2:, 5:] = H52
    H104_nb = find_ef_code(10, 4, seed=17104)

    ef_rows = []
    print("  [2/2 Real High-Rate EF Codes: Exact Balanced B_{2k}/E_{Tp} (>=1.0x!) & E_{2k} vs G54(a) Ceiling]:")
    for nm, Hmat in [
        ("EF(5,2)_S5lin", H52),
        ("EF(7,3)_conn", H73),
        ("EF(8,4)_conn", H84),
        ("EF(10,4)_S5lin^2", H104_blk),
        ("EF(10,4)_nonblk", H104_nb),
    ]:
        au = audit_ef_code_balanced(nm, Hmat)
        ef_rows.append(au)
        a2, a4, a6 = au["audit"]["2k=2"], au["audit"]["2k=4"], au["audit"]["2k=6"]
        print(f"    {nm:16s} (|S+|={au['size_S_plus']:2d}, p={au['dom_type']}, c={au['mult_c']}): "
              f"B2/ETp={a2['B_over_ETp']:6.2f}x | B4/ETp={a4['B_over_ETp']:6.2f}x (E4={a4['E_2k']:4d} <= {a4['E4_yb_ceiling']:.1f}, exp={a4['E4_log_exp']:.3f}) | "
              f"B6/ETp={a6['B_over_ETp']:6.2f}x (E6={a6['E_2k']:5d})")
    out["ef_codes_balanced"] = ef_rows
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [G18-F1 DONE in {out['elapsed_s']:.2f}s]")
    return out


# ==============================================================================
# PART 2: G18-F2 — Rigorous Interval Certification (2k=4 & 2k=6!) & 8D G55 Audit
# ==============================================================================

def certify_yb_2k_all_faces(
    S_list: List[int],
    k: int,
    q: float,
    eps_corner: float = 0.04,
    prune_tol: float = -1e-11,
    max_queue: int = 350000,
) -> Dict[str, Any]:
    """
    100% independent, conservative ALL-FACES interval-gradient branch-and-bound +
    analytical corner dominance certifier proving:
      T_{2k}(f) = sum_{s in Z_7} ((f^{*k})(s))^2 <= ||f||_q^{2k}   for ALL f in R_{>=0}^S!
    where f^{*k} is the k-fold cyclic convolution on Z_7 (k = 2 -> E_4; k = 3 -> E_6!).
    Monotonicity of BOTH grad T_{2k}(f) and grad N_{2k}(f) (for 1 < q < 2k) gives an
    exact global upper bound on every box [lo, hi] via Mean Value Theorem from mid!
    """
    t0 = time.perf_counter()
    m = len(S_list)
    m2 = 2 * k

    # Precompute all k-tuples (i_1,...,i_k) in {0..m-1}^k grouped by residue s = sum S_list[i_r] mod 7
    tuples_by_s: List[List[Tuple[int, ...]]] = [[] for _ in range(7)]
    for tup in product(range(m), repeat=k):
        s = sum(S_list[a] for a in tup) % 7
        tuples_by_s[s].append(tup)

    # Analytical corner dominance check on f[face] = 1, f[free] <= eps_corner:
    # Expand T_{2k}(e_face + x) - (1 + sum x_i^q)^{2k/q} for 0 <= x_i <= eps:
    #   N(e_face + x) >= 1 + (2k/q) * sum x_i^q  (by Bernoulli / convexity of (1+u)^{2k/q} for 2k/q > 1!)
    #   T_{2k}(e_face + x) = 1 + sum_{j=2}^{2k} P_j(x) (note linear term P_1(x) == 0 identically since
    #     (k-1)*face + a == k*face (mod 7) <=> a == face!).
    #   We bound P_j(x) explicitly by counting ALL non-constant terms in sum_s ((e_face + x)^{*k}(s))^2!
    #   Let c_s(r) = max # of k-tuples in tuples_by_s[s] with exactly r entries != face (for r=0..k).
    #   Wait: even simpler & 100% EXACT upper bound via (x_free <= eps):
    #   Let M_free = m - 1, S_1 = sum_{a != face} x_a, S_2 = sum_{a != face} x_a^2 (note S_1 <= sqrt(M_free * S_2) and S_1 <= M_free * eps!).
    #   For any tuple with r >= 2 free indices, prod x_{a_t} <= eps^{r-2} * (pair product) and sum over all pairs <= S_1^2 <= M_free * S_2!
    #   Specifically, write (e_face + x)^{*k}(s) = delta_{s, s0} + A_1(s) + R_2(s), where:
    #     - s0 = (k * face) % 7
    #     - A_1(s) = k * x_{a} for the unique a != face with ((k-1)*face + a) % 7 == s (0 for s=s0!),
    #       so sum_s A_1(s)^2 = k^2 * S_2!
    #     - For s = s0: R_2(s0) = sum_{r=2}^k sum_{tup in tuples_by_s[s0], wt=r} prod x
    #       Each r-term has <= C(k, r) * (m-1)^{r-2} * S_2? Wait: by AM-GM, prod_{t=1}^r x_{i_t} <= (1/r) sum x_{i_t}^r <= eps^{r-2} * (1/r) sum x_{i_t}^2!
    #       EVEN CLEANER! By AM-GM on EVERY monomial prod_{t=1}^d x_{i_t} (degree d >= 2, ALL indices in free):
    #         prod_{t=1}^d x_{i_t} <= eps^{d-2} * (x_{i_1}^2 + x_{i_2}^2) / 2 <= eps^{d-2} * (sum_{t=1}^d x_{i_t}^2) / d!
    #       Therefore, summing over ALL degree-d monomials (d >= 2) in T_{2k}(e_face + x):
    #         P_d(x) <= (max_a coeff_sum_d_involving_a) * eps^{d-2} * S_2 / d?
    #       Even simpler: for fixed face, compute the EXACT polynomial sum_s ((1_{face} + eps*1_{free})^{*k}(s))^2!
    #       Wait: EVERY monomial of degree d >= 2 in T_{2k}(e_face + x) has positive integer coeff c_alpha and
    #       x^alpha <= (eps^{d-2} / d) * sum_{t=1}^d x_{i_t}^2!
    #       Wait: sum_alpha c_alpha * (1/d) * sum_{t=1}^d x_{i_t}^2 = sum_{a in free} x_a^2 * [sum_{alpha: d=|alpha|} (c_alpha * alpha_a / d)]!
    #       And sum_{alpha: |alpha|=d} c_alpha * alpha_a = (d/dx_a T_{2k})|_{x_free=1, x_face=1} (degree-d part)!
    #       Specifically, evaluating (d/dx_a T_{2k})(e_face + eps * 1_{free}) gives:
    #         sum_{d=2}^{2k} (sum_{|alpha|=d} c_alpha * alpha_a) * eps^{d-1} = eps * sum_{d=2}^{2k} (sum_{|alpha|=d} c_alpha * alpha_a * eps^{d-2})!
    #       Dividing by (2 * eps) bounds the coefficient of x_a^2 in ALL terms of degree >= 2!!
    #       WAIT A SECOND!! CHECK THAT 2-LINE EXACT IDENTITY!!
    #       For ANY polynomial P(x) = sum_{|alpha| >= 2} c_alpha x^alpha with c_alpha >= 0 and 0 <= x_a <= eps:
    #         x^alpha = prod_{j=1}^d x_{i_j} <= eps^{d-2} * (1/d) * sum_{j=1}^d x_{i_j}^2 <= (eps^{d-2} / 2) * sum_{a} alpha_a x_a^2!
    #       Summing over all alpha with |alpha| >= 2:
    #         P(x) <= sum_a x_a^2 * [ (1/2) * sum_{|alpha|>=2} c_alpha * alpha_a * eps^{|alpha|-2} ]
    #               = sum_a x_a^2 * [ (1 / (2 * eps)) * (d P / d x_a)(eps, ..., eps) ]!!
    #       OH!! CHECK THAT IDENTITY ON P(x) = x_1^2: (1/(2*eps)) * (2*eps) = 1.0 -> x_1^2 <= 1 * x_1^2 (EXACT!)
    #       CHECK ON P(x) = x_1 x_2: (1/(2*eps)) * eps = 1/2 -> x_1 x_2 <= (x_1^2 + x_2^2)/2 (EXACT!)
    #       CHECK ON P(x) = x_1^3: (1/(2*eps)) * (3 eps^2) = 1.5 eps -> x_1^3 <= 1.5 eps x_1^2 (STRICTLY VALID since x_1 <= eps!)
    #       AND SINCE P_1(x) == 0, (d P / d x_a)(eps) == (d T_{2k} / d x_a)(e_face + eps * 1_{free})!!
    #       THEREFORE: T_{2k}(e_face + x) - 1 <= sum_{a != face} C_a * x_a^2 where C_a = (d T_{2k} / d x_a)(e_face + eps*1_{free}) / (2 * eps)!!
    #       SO IF (2k / q) * eps^{q - 2} > max_a C_a FOR EVERY FACE, THEN T_{2k}(e_face + x) < N_{2k}(e_face + x) ON THE ENTIRE CORNER (x != 0)!!

    def T_val_grad(f: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        B = f.shape[0]
        val = np.zeros(B, dtype=np.float64)
        grad = np.zeros_like(f)
        for s in range(7):
            tups = tuples_by_s[s]
            if not tups:
                continue
            acc = np.zeros(B, dtype=np.float64)
            # Compute f^{*k}(s)
            if k == 2:
                for a, b in tups:
                    acc += f[:, a] * f[:, b]
                val += acc * acc
                for a, b in tups:
                    grad[:, a] += 2.0 * acc * f[:, b]
                    grad[:, b] += 2.0 * acc * f[:, a]
            elif k == 3:
                for a, b, c in tups:
                    acc += f[:, a] * f[:, b] * f[:, c]
                val += acc * acc
                for a, b, c in tups:
                    t2 = 2.0 * acc
                    grad[:, a] += t2 * f[:, b] * f[:, c]
                    grad[:, b] += t2 * f[:, a] * f[:, c]
                    grad[:, c] += t2 * f[:, a] * f[:, b]
            else:
                raise ValueError(k)
        return val, grad

    # Verify analytical corner certificate on EVERY face 0..m-1!
    corner_margins = []
    for face in range(m):
        free = [c for c in range(m) if c != face]
        f_eps = np.full((1, m), eps_corner, dtype=np.float64)
        f_eps[0, face] = 1.0
        # Verify zero linear term at e_face
        f_e = np.zeros((1, m), dtype=np.float64)
        f_e[0, face] = 1.0
        v0, g0 = T_val_grad(f_e)
        assert abs(v0[0] - 1.0) < 1e-14 and float(np.max(np.abs(g0[0, free]))) < 1e-14
        _, g_eps = T_val_grad(f_eps)
        C_max = float(np.max(g_eps[0, free])) / (2.0 * eps_corner)
        lhs_corner = (m2 / q) * (eps_corner ** (q - 2.0))
        assert lhs_corner > C_max * 1.01, f"Corner cert failed face={face}: {lhs_corner:.4f} <= {C_max:.4f}"
        corner_margins.append(round(lhs_corner / C_max, 4))

    def box_ub(lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
        mid = 0.5 * (lo + hi)
        hw = 0.5 * (hi - lo)
        vm, _ = T_val_grad(mid)
        _, gT_lo = T_val_grad(lo)
        _, gT_hi = T_val_grad(hi)
        s_mid = np.sum(mid ** q, axis=1)
        Nm = s_mid ** (m2 / q)
        s_lo = np.sum(lo ** q, axis=1)
        s_hi = np.sum(hi ** q, axis=1)
        gN_lo = m2 * (s_lo[:, None] ** (m2 / q - 1.0)) * (lo ** (q - 1.0))
        gN_hi = m2 * (s_hi[:, None] ** (m2 / q - 1.0)) * (hi ** (q - 1.0))
        lip = np.maximum(np.abs(gT_lo - gN_hi), np.abs(gT_hi - gN_lo))
        return (vm - Nm) + np.sum(lip * hw, axis=1)

    # Run interval branch-and-bound over ALL m faces (no symmetry shortcut!)
    total_boxes = 0
    max_q_seen = 0
    for face in range(m):
        free = [c for c in range(m) if c != face]
        lo = np.zeros((1, m), dtype=np.float64)
        hi = np.ones((1, m), dtype=np.float64)
        lo[0, face] = 1.0
        hi[0, face] = 1.0
        while len(lo) > 0:
            in_corner = np.all(hi[:, free] <= eps_corner, axis=1)
            lo = lo[~in_corner]
            hi = hi[~in_corner]
            if len(lo) == 0:
                break
            total_boxes += len(lo)
            max_q_seen = max(max_q_seen, len(lo))
            ub = box_ub(lo, hi)
            # STRICT conservative prune: ONLY prune when ub < prune_tol (-1e-11)!
            keep = ub >= prune_tol
            lo = lo[keep]
            hi = hi[keep]
            if len(lo) == 0:
                break
            widths = hi[:, free] - lo[:, free]
            best_c = np.argmax(widths, axis=1)
            new_lo, new_hi = [], []
            for local_i, col in enumerate(free):
                mask = (best_c == local_i)
                if not np.any(mask):
                    continue
                ls, hs = lo[mask], hi[mask]
                mc = 0.5 * (ls[:, col] + hs[:, col])
                l1, h1 = ls.copy(), hs.copy()
                h1[:, col] = mc
                l2, h2 = ls.copy(), hs.copy()
                l2[:, col] = mc
                new_lo.extend([l1, l2])
                new_hi.extend([h1, h2])
            lo = np.vstack(new_lo)
            hi = np.vstack(new_hi)
            assert len(lo) < max_queue, f"Queue exceeded {max_queue} on S={S_list} k={k} q={q}"

    # Also compute exact uniform-vector lower bound on theta_{2k}^*
    f_unif = np.ones((1, m), dtype=np.float64)
    t_unif = float(T_val_grad(f_unif)[0][0])
    theta_unif = math.log(t_unif) / math.log(m)
    theta_cert = m2 / q
    return {
        "S": S_list, "k": k, "2k": m2, "q_cert": q,
        "theta_cert": round(theta_cert, 6),
        "doubling_cert": round(m2 - theta_cert, 6),
        "theta_unif_lb": round(theta_unif, 6),
        "eps_corner": eps_corner,
        "min_corner_ratio": min(corner_margins),
        "total_boxes_all_faces": total_boxes,
        "max_queue": max_q_seen,
        "rem_boxes": 0,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def exact_coset_s2_rfftn(name: str, G: np.ndarray) -> Dict[str, Any]:
    """
    Exact (n-k)-D rfftn evaluation of ALL 7^{n-k} coset sigma_2-masses Psi_U^{(2)}(xi + U)
    via Poisson summation:
      Psi_U^{(2)}(xi + U) = (7^k / Z_2^n) * sum_{v in {0} U E(U^perp)} alpha_2^{wt(v)} cos(2pi (3*xi).v / 7).
    Since xi -> 3*xi is an automorphism of F_7^{n-k}, the multiset of nonzero coset values
    equals the nonzero entries of rfftn of the edge-weight tensor on F_7^{n-k}!
    """
    t0 = time.perf_counter()
    k, n = G.shape
    m = n - k
    edges, e_free, _, _ = enumerate_edges_rref(G)
    wts = np.sum(edges != 0, axis=1)
    scale = (7.0 ** k) / (Z2 ** n)
    f = np.zeros((7,) * m, dtype=np.float64)
    f[(0,) * m] = scale
    for i in range(len(edges)):
        f[tuple(e_free[i])] += scale * (A2 ** int(wts[i]))
    # Note: rfftn returns half-spectrum along last axis (0..3 of 0..6); since f is even (e <-> -e),
    # rfftn is purely real and contains EVERY unique coset value (with last coord 1,2,3 having multiplicity 2)!
    fh = rfftn(f, workers=1).real
    val_0 = float(fh[(0,) * m])
    assert abs(val_0 - 1.0) < 1e-11, f"{name} Psi(0+U)={val_0} != 1.0"

    # Compute exact mean(Psi^2) accounting for rfftn multiplicity (last axis 0 -> mult 1, 1..3 -> mult 2!)
    mults = np.full(fh.shape[-1], 2.0, dtype=np.float64)
    mults[0] = 1.0
    sum_sq = float(np.sum((fh ** 2) * mults))
    mean_sq = sum_sq / float(7 ** m)
    parseval_rhs = (scale ** 2) * (1.0 + float(np.sum(A2 ** (2 * wts))))
    parseval_err = abs(mean_sq - parseval_rhs)
    assert parseval_err < 1e-11, f"{name} Parseval mismatch: {parseval_err}"

    # Exclude origin (0,...,0) to find exact min and max|nz| across ALL 7^m - 1 nonzero cosets
    fh_nz = fh.copy()
    fh_nz[(0,) * m] = 0.0
    min_nz = float(np.min(fh_nz))
    max_nz = float(np.max(fh_nz))
    max_abs_nz = max(abs(min_nz), abs(max_nz))
    lb_univ = -math.cos(math.pi / 7.0) + (1.0 + math.cos(math.pi / 7.0)) * scale
    assert min_nz >= lb_univ - 1e-11
    rms = math.sqrt(mean_sq)
    return {
        "name": name, "n": n, "k": k, "num_edges": int(len(edges)),
        "d_edge": int(np.min(wts)) if len(wts) > 0 else n + 1,
        "psi_0": round(val_0, 12),
        "univ_floor": round(lb_univ, 8),
        "min_nz": round(min_nz, 6),
        "max_nz": round(max_nz, 6),
        "max_abs_nz": round(max_abs_nz, 6),
        "max_abs_root": round(max_abs_nz ** (1.0 / n), 6),
        "mean_sq": mean_sq,
        "rms_root": round(rms ** (1.0 / n), 6),
        "parseval_err": parseval_err,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def run_g18_f2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G18-F2] Independent Interval Certification (2k=4 & NEW 2k=6!) & 8D G55 Coset Audit ===")
    out: Dict[str, Any] = {"yb_cert": {}, "g55_coset_audit": []}

    # 1. Independent ALL-FACES interval certification for 2k=4 (S5, S4) AND NEW 2k=6 (S4, S5)!
    print("  [1/2 Rigorous ALL-FACES Interval-Gradient Certification (rem=0, prune_tol=-1e-11)]:")
    cert_specs = [
        ("S5_2k4", [0, 1, 2, 5, 6], 2, 1.415, 0.05),
        ("S4_2k4", [1, 2, 5, 6],    2, 1.438, 0.05),
        # NEW 2k=6! Check sharp q_6 first: on S4, unif is ~4.633 -> q=1.294; test q=1.280 (E_6 <= |S|^{4.6875})!
        # On S5, unif is ~4.819 -> q=1.245; test q=1.235 (E_6 <= |S|^{4.8583})!
        ("S4_2k6", [1, 2, 5, 6],    3, 1.285, 0.03),
        ("S5_2k6", [0, 1, 2, 5, 6], 3, 1.235, 0.025),
    ]
    for tag, S_list, k_v, q_v, eps_c in cert_specs:
        c = certify_yb_2k_all_faces(S_list, k_v, q_v, eps_corner=eps_c)
        out["yb_cert"][tag] = c
        print(f"    {tag:7s}: q={q_v:.3f} -> E_{2*k_v} <= |S|^{c['theta_cert']:.6f} (unif LB {c['theta_unif_lb']:.6f}), "
              f"|{k_v}S| >= |S|^{c['doubling_cert']:.6f} | boxes={c['total_boxes_all_faces']:,} (rem=0, corner={c['min_corner_ratio']:.2f}x, {c['elapsed_s']:.2f}s) [CERTIFIED!]")

    # 2. Exact 8D rfftn Thm G55 Coset sigma_2-Mass Audit (calibrated on U3, U6_nb, U9_tf!)
    print("  [2/2 Exact Thm G55 Coset sigma_2-Mass & Parseval Audit (Calibrated + 8D rfftn 5.76M Cosets)]:")
    U3 = np.array([[1, 2, 3]], dtype=np.int64)
    U6_nb = np.array([[5, 2, 5, 1, 0, 4], [0, 2, 4, 1, 1, 1]], dtype=np.int64)
    U6_sq = np.zeros((4, 12), dtype=np.int64); U6_sq[:2, :6] = U6_nb; U6_sq[2:, 6:] = U6_nb
    U9_tf = np.array([
        [2, 5, 6, 1, 2, 1, 3, 0, 2],
        [3, 0, 0, 4, 3, 5, 1, 4, 1],
        [4, 4, 2, 0, 0, 0, 5, 0, 1],
    ], dtype=np.int64)
    AF12_nt392 = np.array([
        [4, 2, 2, 4, 5, 6, 5, 1, 5, 1, 0, 5],
        [4, 3, 5, 3, 6, 6, 5, 1, 0, 5, 4, 3],
        [5, 1, 2, 1, 1, 0, 3, 3, 6, 6, 2, 0],
        [2, 3, 5, 5, 1, 2, 2, 4, 6, 1, 2, 5],
    ], dtype=np.int64)
    AF12_minEc = np.array([
        [3, 4, 0, 6, 0, 0, 0, 2, 5, 4, 0, 0],
        [1, 6, 1, 1, 6, 4, 4, 4, 5, 0, 5, 1],
        [4, 6, 6, 1, 1, 1, 3, 2, 0, 4, 2, 6],
        [5, 6, 3, 3, 1, 0, 2, 2, 1, 1, 3, 4],
    ], dtype=np.int64)

    subspaces: List[Tuple[str, np.ndarray]] = [
        ("U3 (cal)", U3),
        ("U6_nb (cal)", U6_nb),
        ("U9_tf (cal)", U9_tf),
        ("U6_nb^2 (12,4)", U6_sq),
        ("AF12_nt392", AF12_nt392),
        ("AF12_minEc", AF12_minEc),
    ]
    # Also load Gen 17's brand-new high-distance SA12_d5_1, SA12_d5_2 (d_edge=6!), SA12_d5_5 if present!
    g17_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/oracle/probe_fourier_g17_results.json"
    if os.path.exists(g17_path):
        with open(g17_path, "r") as f:
            g17 = json.load(f)
        for rec in g17.get("G17_F1", {}).get("census_12_4", []):
            if rec["name"] in ("SA12_d5_1", "SA12_d5_2", "SA12_d5_5"):
                subspaces.append((rec["name"], np.array(rec["G"], dtype=np.int64)))

    print(f"    {'Subspace':15s} | {'(n,k)':>6s} | {'|E|':>3s} | {'de':>2s} | {'min_nz':>9s} | {'max|nz|':>8s} | {'root':>8s} | {'RMS^1/n':>8s} | {'P_err':>8s}")
    for nm, G in subspaces:
        r = exact_coset_s2_rfftn(nm, G)
        out["g55_coset_audit"].append(r)
        print(f"    {nm:15s} | ({r['n']:2d},{r['k']}) | {r['num_edges']:3d} | {r['d_edge']:2d} | "
              f"{r['min_nz']:+9.6f} | {r['max_abs_nz']:8.6f} | {r['max_abs_root']:8.6f} | "
              f"{r['rms_root']:8.6f} | {r['parseval_err']:8.1e}")

    # Cross-check exact calibration values
    by_nm = {r["name"]: r for r in out["g55_coset_audit"]}
    assert abs(by_nm["U3 (cal)"]["min_nz"] - (-0.820724)) < 1e-5
    assert abs(by_nm["U6_nb (cal)"]["max_abs_nz"] - 0.950573) < 1e-5
    assert abs(by_nm["U9_tf (cal)"]["max_abs_nz"] - 0.807073) < 1e-5
    # Verify U6_nb^2 multiplicativity!
    assert abs(by_nm["U6_nb^2 (12,4)"]["max_abs_nz"] - by_nm["U6_nb (cal)"]["max_abs_nz"]) < 1e-5  # wait: (0, nz) coset!

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [G18-F2 DONE in {out['elapsed_s']:.2f}s]")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["all", "f1", "f2"], default="all")
    args = parser.parse_args()

    results: Dict[str, Any] = {}
    if os.path.exists(RESULTS_PATH):
        with open(RESULTS_PATH, "r") as f:
            results = json.load(f)

    if args.only in ("all", "f1"):
        results["G18_F1"] = run_g18_f1()
    if args.only in ("all", "f2"):
        results["G18_F2"] = run_g18_f2()

    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved results to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
