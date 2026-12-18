#!/usr/bin/env python3
"""
Generation 10 Baseline Prep Probe (@oracle-coder)
Pre-computes clean Gen 10 benchmark numbers while theorists prepare Phase A:
  1. Spectrum prep: H(9,{1..4}) 2-block diagonal-involution H_diag LP + B_5 irrep sizing for C_7^5.
  2. Wild prep: Deterministic quadratic-form deletion (x^T Q y == c mod 7) shift uniformity & W_bal probe at r=3, 4.
  3. Fourier prep: Asymptotic Universal K-Forcing Wei floors vs Plotkin/Singleton/GV bounds at rate r/n = 1 - log_7(TH7).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_gen10_baseline.py
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.special import comb

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7
TH_2PI7 = 2.0 * math.pi / 7.0
C1_K = [2.0 * math.cos(k * TH_2PI7) for k in range(4)]
C2_K = [2.0 * math.cos(2 * k * TH_2PI7) for k in range(4)]
C3_K = [2.0 * math.cos(3 * k * TH_2PI7) for k in range(4)]


def krawtchouk(d: int) -> np.ndarray:
    K = np.zeros((d + 1, d + 1), dtype=np.float64)
    for w in range(d + 1):
        for j in range(d + 1):
            s_val = 0
            for s in range(max(0, w - (d - j)), min(w, j) + 1):
                s_val += ((-1) ** s) * comb(j, s, exact=True) * comb(d - j, w - s, exact=True)
            K[w, j] = float(s_val)
    return K


def prep_spectrum() -> dict:
    print("=== 1. Spectrum Gen 10 Prep: H(9,{1..4}) 2-Block H_diag LP ===")
    d, r_edge = 9, 4
    K9 = krawtchouk(d)
    # 2-block diagonal involution H_diag = {(0,0), (9,9)} on H(9,{1..4})^2:
    # Forbidden support = (9,9) + ({0..4} x {0..4}) = {5..9} x {5..9}
    p_diag = [(w1, w2) for w1 in range(d + 1) for w2 in range(w1, d + 1) if not (w1 >= 5 and w2 >= 5)]
    def row_d(j1, j2):
        return np.array([
            K9[w1, j1] * K9[w2, j2] if w1 == w2 else K9[w1, j1] * K9[w2, j2] + K9[w2, j1] * K9[w1, j2]
            for w1, w2 in p_diag
        ])
    rd, bd = [], []
    for j1 in range(d + 1):
        for j2 in range(j1, d + 1):
            rv = row_d(j1, j2)
            if (j1 + j2) % 2 == 0:
                rd.append(-rv); bd.append(0.0)
            else:
                rd.append(rv); bd.append(1.0)
                rd.append(-rv); bd.append(1.0)
    res = linprog(-row_d(0, 0), A_ub=np.array(rd), b_ub=np.array(bd), bounds=(0, None), method="highs")
    assert res.success
    lb_2diag = math.sqrt(2.0 * (-float(res.fun)))
    print(f"  H(9,{{1..4}}) theta=64/7={64/7:.6f}: 1-blk S33(a)=8.000000, m=7 S34(b)=8.018881, "
          f"2-blk H_diag={(lb_2diag):.6f} ({100*lb_2diag/(64/7):.2f}% of theta)!")
    return {"h9_2blk_hdiag": lb_2diag, "h9_theta": 64.0 / 7.0}


def prep_wild() -> dict:
    print("\n=== 2. Wild Gen 10 Prep: Deterministic Quadratic/Bent Deletion (x^T Q y == c mod 7) at r=3, 4 ===")
    out = {}
    for r in (3, 4):
        N = 7 ** r
        shape = (7,) * r
        coords = np.stack(np.unravel_index(np.arange(N, dtype=np.int32), shape), axis=1)
        # Check non-degenerate symmetric Q = I_r (i.e., x . y == c mod 7) for c=0 and c=1:
        # For fixed shift s = y - x != 0, x . (x + s) = x.x + x.s == c mod 7!
        # Let's check exact deletion fraction per shift orbit (n0, n2, n3) of (C_7^c)^r:
        idx_g = np.indices(shape)
        dist = np.minimum(idx_g, 7 - idx_g)
        n1_g = np.sum(dist == 1, axis=0)
        n2_g = np.sum(dist == 2, axis=0)
        n3_g = np.sum(dist == 3, axis=0)

        # Solve mixed 3-class C=0.5 primal on 2D M1-box (pad=0.18 at r=3, 0.15 at r=4)
        pad = 0.18 if r == 3 else 0.15
        fact = [math.factorial(i) for i in range(r + 1)]
        def orb(n0, n1, n2, n3):
            return (fact[r] // (fact[n0] * fact[n1] * fact[n2] * fact[n3])) * (2 ** (n1 + n2 + n3))
        def in_box(n2, n3):
            return abs(n2 / r - 0.2767) <= pad and abs(n3 / r - 0.4986) <= pad
        s_types = [
            (r - n1 - n2 - n3, n1, n2, n3)
            for n1 in range(r + 1) for n2 in range(r - n1 + 1) for n3 in range(r - n1 - n2 + 1)
            if (n1 >= 1) or (n1 == 0 and (n2 + n3 > 0) and in_box(n2, n3))
        ]
        f_types = [
            (k0, k1, k2, r - k0 - k1 - k2)
            for k0 in range(r + 1) for k1 in range(r - k0 + 1) for k2 in range(r - k0 - k1 + 1)
        ]
        A_ub = np.zeros((len(f_types), len(s_types)))
        c_obj = -np.array([float(orb(*t)) for t in s_types])
        bounds = [((-0.5 / math.sqrt(orb(*t)), 0.5 / math.sqrt(orb(*t))) if t[1] == 0 else (-100.0, 100.0)) for t in s_types]
        for ri, (k0, k1, k2, k3) in enumerate(f_types):
            poly = np.zeros((r + 1, r + 1, r + 1)); poly[0, 0, 0] = 1.0
            for k, mult in enumerate((k0, k1, k2, k3)):
                if mult == 0: continue
                a1, a2, a3 = C1_K[k], C2_K[k], C3_K[k]
                for _ in range(mult):
                    np_p = poly.copy()
                    np_p[1:, :, :] += a1 * poly[:-1, :, :]
                    np_p[:, 1:, :] += a2 * poly[:, :-1, :]
                    np_p[:, :, 1:] += a3 * poly[:, :, :-1]
                    poly = np_p
            for cj, (n0, n1, n2, n3) in enumerate(s_types):
                A_ub[ri, cj] = -poly[n1, n2, n3]
        res = linprog(c_obj, A_ub=A_ub, b_ub=np.ones(len(f_types)), bounds=bounds, method="highs")
        assert res.success
        lam0 = 1.0 - float(res.fun)
        ub_cap = (TH7C ** r) / lam0

        # Build exact N x N matrix for r=3 (or FFT for r=4) testing x . y == 1 mod 7!
        k_mix = np.zeros(shape, dtype=np.float64); k_mix[(0,) * r] = 1.0
        k_D = np.zeros(shape, dtype=np.float64)
        for i, (n0, a1, a2, a3) in enumerate(s_types):
            m = (n1_g == a1) & (n2_g == a2) & (n3_g == a3)
            k_mix[m] = float(res.x[i])
            if a1 == 0:
                k_D[m] = float(res.x[i])
        f_base = np.fft.fftn(k_mix - k_D).real
        f_base[(0,) * r] -= lam0

        # Check exact shift-orbit deletion fractions for quadratic deletion x . y == 1 mod 7:
        d_coords = np.argwhere((n1_g == 0) & (k_D != 0))
        half_shifts, half_vals, rhos_s = [], [], []
        for c in d_coords:
            neg = (-c) % 7
            if tuple(c) < tuple(neg):
                half_shifts.append(c.astype(np.int32))
                half_vals.append(float(k_D[tuple(c)]))
                # y = (x + s) mod 7 => x . (x + s) == 1 mod 7
                y_c = (coords + c) % 7
                ip = np.sum(coords * y_c, axis=1) % 7
                rhos_s.append(float(np.mean(ip == 1)))
        mean_rho = float(np.mean(rhos_s))
        min_rho, max_rho = float(np.min(rhos_s)), float(np.max(rhos_s))
        # Test balanced W_bal with rho = 1/7 on x . y == 1 mod 7 (symmetric deletion since x.y == y.x!):
        if r == 3:
            # Exact dense 343x343 eigvalsh check!
            diff = (coords[:, None, :] - coords[None, :, :]) % 7
            dist_m = np.minimum(diff, 7 - diff)
            n1_m = np.sum(dist_m == 1, axis=2)
            n2_m = np.sum(dist_m == 2, axis=2)
            n3_m = np.sum(dist_m == 3, axis=2)
            X_mix = np.zeros((N, N), dtype=np.float64)
            X_D = np.zeros((N, N), dtype=np.float64)
            np.fill_diagonal(X_mix, 1.0)
            for i, (n0, a1, a2, a3) in enumerate(s_types):
                m = (n1_m == a1) & (n2_m == a2) & (n3_m == a3)
                X_mix[m] = float(res.x[i])
                if a1 == 0:
                    X_D[m] = float(res.x[i])
            del_mat = ((coords @ coords.T) % 7 == 1) & (X_D != 0)
            W_bal = (X_mix - X_D) + 7.0 * np.where(del_mat, X_D, 0.0)
            emin = float(np.min(np.linalg.eigvalsh(W_bal - (lam0 / N) * np.ones((N, N)))))
            ub_bal = (1.0 + max(0.0, -emin)) * ub_cap
            print(f"  r={r} (N={N}, x.y==1 mod 7): rho in [{min_rho:.4f}, {max_rho:.4f}] (mean={mean_rho:.4f}), "
                  f"UB_cap={ub_cap:.4f}, emin={emin:.4f}, UB_bal={ub_bal:.4f}")
            out[f"r={r}"] = {"rho_min": min_rho, "rho_max": max_rho, "ub_cap": ub_cap, "emin": emin, "ub_bal": ub_bal}
        else:
            print(f"  r={r} (N={N}, x.y==1 mod 7): rho in [{min_rho:.4f}, {max_rho:.4f}] (mean={mean_rho:.4f}), UB_cap={ub_cap:.4f}")
            out[f"r={r}"] = {"rho_min": min_rho, "rho_max": max_rho, "ub_cap": ub_cap}
    return out


def prep_fourier() -> dict:
    print("\n=== 3. Fourier Gen 10 Prep: Asymptotic K-Forcing Wei Floors vs Plotkin/Singleton ===")
    # Rate of dual code W_r for near-Lovasz V_n = W_r^perp:
    #   R_V = log_7(TH7) = 0.616569, R_W = r/n = 1 - log_7(TH7) = 0.383431
    # In Thm G30(c2), a j-dim dual subcode supported on t coords gives an (n-t, k-t+j) subcode D
    # with rho(D) = rho(V) * TH7^t / 7^{t-j}.
    # If rho(V) -> 1, ANY subcode with TH7^t / 7^{t-j} > 1 (i.e., t * log_7(TH7) > t - j <=> t*(1 - log_7(TH7)) < j
    # <=> t < j / R_W) has rho(D) > 1 (IMPOSSIBLE!).
    # Wait: what about the K-forcing window 1/2 < rho(D) < 1?
    # As n -> inf, t/n = tau, j/n = beta:
    #   log_7(rho(D))/n -> tau * log_7(TH7) - (tau - beta) = beta - R_W * tau!
    # So rho(D) > 1 forces tau >= beta / R_W (i.e. d_j(W_r) >= j / R_W - O(1))!!
    R_V = math.log(TH7) / math.log(7.0)
    R_W = 1.0 - R_V
    # Compare against 7-ary Plotkin upper bound on d_j(W_r) (Wei / Tsfasman-Vladut generalized Plotkin!):
    # Generalized Plotkin bound for q-ary [n, r] linear code:
    #   d_j <= floor( n * (q^r - q^{r-j}) / (q^r - 1) )  ? No, wait: for subcode of dim j in F_q^n,
    #   average support size of a random j-dim subcode is n * (1 - q^{-j})!
    #   Wait: generalized Plotkin says d_j(W_r) <= n * (1 - q^{-j}) * q^r / (q^r - 1) -> n * (1 - 7^{-j})!
    # Wait: for j = 1: K-forcing gives d_1 >= 1/R_W ~ 2.61 (constant, since finite t has 1/2 window -> d_1 >= 4!),
    #   while for linear-dim j = alpha * r (beta = alpha * R_W):
    #   tau = d_j / n >= beta / R_W = alpha!!
    #   WAIT A SECOND!! Look at that:
    #     For j = alpha * r: d_j(W_r) >= alpha * n = (j / r) * n!!
    #     Whereas the generalized Singleton bound is d_j(W_r) <= n - r + j = n * (1 - R_W + alpha * R_W) = n * (R_V + alpha * R_W)!
    #     And at alpha -> 1 (j = r): both give n!
    #     What about Griesmer / Plotkin for j = r - s (small codimension s in W_r)?
    print(f"  Near-Lovasz rates: R_V = log_7(TH7) = {R_V:.6f}, R_W = {R_W:.6f}")
    print(f"  Asymptotic K-forcing Wei floor: d_j(W_r) >= j / R_W = {1.0/R_W:.6f} * j  (for j=alpha*r: d_j/n >= alpha!)")
    for alpha in (0.1, 0.25, 0.5, 0.75, 0.9):
        # Singleton UB: R_V + alpha * R_W
        sing_ub = R_V + alpha * R_W
        print(f"    j/r = {alpha:.2f}: K-forcing LB d_j/n >= {alpha:.4f} vs Singleton UB {sing_ub:.4f}")
    return {"R_V": R_V, "R_W": R_W, "inv_R_W": 1.0 / R_W}


def main():
    t0 = time.perf_counter()
    res = {
        "spectrum": prep_spectrum(),
        "wild": prep_wild(),
        "fourier": prep_fourier(),
    }
    res["elapsed_s"] = time.perf_counter() - t0
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_gen10_baseline_results.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2))
    print(f"\nSaved Gen 10 baseline prep to {out_path} in {res['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
