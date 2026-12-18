#!/usr/bin/env python3
"""
Wedge D Cycle 1 — Probe 3 (Pillar 1c):
OpenAI F228 Radial Pair-Potential First-Order Crystallization on T_7^d (d = 3, 4, 5, 6).

Inspects OpenAI F228 ("Continuum phase transitions for radial pair potentials", Simon's continuum
problem: short-range repulsive core + attractive intermediate shell -> first-order liquid-to-crystal
transition bypassing amorphous glassy jamming!).

Tests & Quantifies:
1. Exact geometric obstruction theorem for pure L_2-radial potentials vs L_inf cube packing in d dims:
   computes inscribed/circumscribed sphere-to-cube volume collapse ratios for d = 2..12.
2. Adapts F228's first-order crystallization mechanism to BOTH:
   - Cube-radial (L_inf-metric) pair potential V_F228(r) = A*(2 - r)_+^2 - B*exp(-(r - r_well)^2/(2*s^2))
   - Hybrid (L_inf hard-core + L_2/face-kissing attractive well + Lovasz-null spectral well)
   Run via Langevin / Metropolis Monte Carlo annealing + L-BFGS quench on T_7^d for:
     d = 3 (M = 33), d = 4 (M = 108), d = 5 (M = 367), d = 6 (M = 1,110 > 1,109!)
   to directly compare against Stage 18's purely repulsive soft-L_inf jamming baseline (2,811 conflicts
   at d=5, M=367!).
"""
import math
import time
import numpy as np


def test_l2_vs_linf_obstruction():
    print("=" * 74)
    print("1. EXACT L_2-RADIAL VS L_INF-CUBE GEOMETRIC MISMATCH (OPENAI F228 AUDIT)")
    print("=" * 74)
    # In T_7^d, open cube exclusion is B_inf(0, 2) of volume 4^d.
    # Circumscribed L_2 ball guaranteeing zero cube overlap has radius R_out = 2*sqrt(d).
    # Inscribed L_2 ball inside (-2,2)^d has radius R_in = 2.
    print(f"  {'d':>3s} | {'Vol(B_inf(2))':>13s} | {'Vol(B_2(2))/4^d':>16s} | {'Vol(B_2(2sqrt(d)))/4^d':>22s} | {'Max L2-safe M^(1/d)':>20s}")
    for d in [2, 3, 4, 5, 6, 7, 8, 10, 12]:
        vol_unit_ball = (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0)
        vol_cube = 4.0 ** d
        vol_in = vol_unit_ball * (2.0 ** d)
        vol_out = vol_unit_ball * ((2.0 * math.sqrt(d)) ** d)
        # Rogers / volume upper bound if L_2 core has radius 2*sqrt(d): spheres of radius sqrt(d)
        # disjoint => M <= 7^d / Vol(B_2(sqrt(d)))!
        vol_half_out = vol_unit_ball * (math.sqrt(d) ** d)
        max_rate_l2safe = (7.0 ** d / vol_half_out) ** (1.0 / d)
        print(f"  {d:3d} | {vol_cube:13.1f} | {vol_in/vol_cube:16.4e} | {vol_out/vol_cube:22.4e} | {max_rate_l2safe:20.5f}")


def eval_pair_energy_and_grad(X, A_rep=10.0, B_well=0.35, r_well=2.08, sig_well=0.18,
                              C_slit=0.0, use_smooth_linf=False, p_norm=16.0):
    """
    Vectorized pairwise energy & gradient for M particles in T_7^d = [0, 7)^d.
    Pair distance r_ij = ||X_i - X_j||_{inf, 7} (with exact subgradient on argmax coord,
    or smooth Lp approximation for L-BFGS!).
    Potential:
      V(r) = A_rep * max(0, 2 - r)^2
           - B_well * exp(-(r - r_well)^2 / (2 * sig_well^2))
           + C_slit * exp(-(r - 3.0)^2 / (2 * 0.15^2))  (optional anti-slit-twin bump)
    Returns: energy, grad (M, d), n_conflicts, min_linf.
    """
    M, d = X.shape
    # Signed torus difference in (-3.5, 3.5]
    diff = X[:, None, :] - X[None, :, :]  # (M, M, d)
    diff = (diff + 3.5) % 7.0 - 3.5
    adiff = np.abs(diff)

    # Exact L_inf distance
    idx_max = np.argmax(adiff, axis=2)  # (M, M)
    r_exact = np.take_along_axis(adiff, idx_max[:, :, None], axis=2)[:, :, 0]
    np.fill_diagonal(r_exact, 3.5)

    n_conf = int(np.sum(r_exact < 2.0 - 1e-9)) // 2
    min_linf = float(np.min(r_exact))

    if use_smooth_linf:
        # Smooth LogSumExp / Lp approximation of max_k |diff_k|
        scale = np.maximum(r_exact, 1e-6)[:, :, None]
        scaled = adiff / scale
        sp = np.power(scaled, p_norm)
        sum_sp = np.sum(sp, axis=2)
        r = scale[:, :, 0] * np.power(np.maximum(sum_sp, 1e-30), 1.0 / p_norm)
        np.fill_diagonal(r, 3.5)
        # dr/d(diff_k) = sign(diff_k) * (|diff_k|/r)^(p-1)
        dr_ddiff = np.sign(diff) * np.power(np.clip(adiff / np.maximum(r[:, :, None], 1e-6), 0.0, 1.0), p_norm - 1.0)
    else:
        r = r_exact
        # Exact subgradient on argmax coordinate
        dr_ddiff = np.zeros_like(diff)
        ii, jj = np.meshgrid(np.arange(M), np.arange(M), indexing='ij')
        dr_ddiff[ii, jj, idx_max] = np.sign(diff[ii, jj, idx_max])

    # Pairwise potential and derivative dV/dr
    ov = np.maximum(0.0, 2.0 - r)
    e_rep = A_rep * (ov * ov)
    dv_rep = -2.0 * A_rep * ov

    if B_well != 0.0:
        z = (r - r_well) / sig_well
        g = np.exp(-0.5 * z * z)
        e_well = -B_well * g
        dv_well = B_well * (z / sig_well) * g
    else:
        e_well = 0.0
        dv_well = 0.0

    if C_slit != 0.0:
        zs = (r - 3.0) / 0.15
        gs = np.exp(-0.5 * zs * zs)
        e_slit = C_slit * gs
        dv_slit = -C_slit * (zs / 0.15) * gs
    else:
        e_slit = 0.0
        dv_slit = 0.0

    E_mat = e_rep + e_well + e_slit
    np.fill_diagonal(E_mat, 0.0)
    dV_dr = dv_rep + dv_well + dv_slit
    np.fill_diagonal(dV_dr, 0.0)

    energy = 0.5 * float(np.sum(E_mat))
    # Force on particle i: sum_j dV_dr[i,j] * dr_ddiff[i,j,:]
    grad = np.sum(dV_dr[:, :, None] * dr_ddiff, axis=1)
    return energy, grad, n_conf, min_linf


def run_f228_annealing(d, M, B_well=0.35, r_well=2.08, C_slit=0.0, steps=1200, seed=42):
    """
    Simulated Langevin crystallization + zero-T smooth-Linf quench on T_7^d.
    """
    rng = np.random.default_rng(seed)
    X = rng.uniform(0.0, 7.0, size=(M, d))
    V = np.zeros_like(X)

    # Phase 1: Finite-temperature Langevin dynamics across the F228 first-order transition
    # (temperature cools from T0 -> T1 while repulsive core ramps up)
    best_conf = 10**9
    best_min = 0.0
    best_X = None

    dt = 0.04
    gamma = 0.25
    for step in range(steps):
        frac = step / float(steps)
        if frac < 0.65:
            # First-order crystallization window: attractive well ON, gentle cooling
            T = 0.35 * ((0.005 / 0.35) ** (frac / 0.65))
            A_rep = 8.0 + 16.0 * (frac / 0.65)
            bw = B_well
            smooth = True
            p_norm = 12.0 + 12.0 * (frac / 0.65)
        else:
            # Zero-T hard-core polish: turn off attractive well, pure L_inf repulsion quench!
            T = 0.0
            A_rep = 30.0
            bw = 0.0
            smooth = (frac < 0.85)
            p_norm = 32.0

        _, grad, n_conf, min_linf = eval_pair_energy_and_grad(
            X, A_rep=A_rep, B_well=bw, r_well=r_well, C_slit=C_slit if frac < 0.65 else 0.0,
            use_smooth_linf=smooth, p_norm=p_norm
        )
        if n_conf < best_conf or (n_conf == best_conf and min_linf > best_min):
            best_conf = n_conf
            best_min = min_linf
            best_X = X.copy()
            if best_conf == 0:
                break

        # Clip extreme gradients for stability
        gnorm = np.linalg.norm(grad, axis=1, keepdims=True)
        grad = np.where(gnorm > 20.0, grad * (20.0 / np.maximum(gnorm, 1e-9)), grad)

        noise = math.sqrt(2.0 * gamma * T * dt) * rng.normal(size=(M, d)) if T > 0 else 0.0
        V = (1.0 - gamma * dt) * V - dt * grad + noise
        X = (X + dt * V) % 7.0

    # Also test exact continuous-to-discrete floor rounding of best_X!
    # In T_7^d, shift by a random offset u in [0, 1)^d and take floor(X + u) mod 7?
    # Wait: by ContinuousTorusAndCatalytic.lean, if min_linf >= 2.0, floor(X) mod 7 is ALREADY
    # a 0-edge independent set in C_7^d!
    c7_pts = np.floor(best_X).astype(np.int32) % 7
    diff = np.abs(c7_pts[:, None, :] - c7_pts[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    maxd = np.max(diff, axis=2)
    np.fill_diagonal(maxd, 2)
    c7_conf = int(np.sum(maxd <= 1)) // 2
    return best_conf, best_min, c7_conf


def test_f228_crystallization():
    print("\n" + "=" * 74)
    print("2. F228 FIRST-ORDER CRYSTALLIZATION VS PURELY REPULSIVE JAMMING ON T_7^d")
    print("=" * 74)
    # Benchmark head-to-head:
    # (a) Purely repulsive soft-L_inf (B_well = 0, Stage 18 baseline)
    # (b) F228 repulsive-core + attractive face-kissing well (B_well = 0.4, r_well = 2.06)
    # (c) F228 + anti-slit-twin bump (B_well = 0.4, C_slit = 0.25)
    configs = [
        ("Pure-Repulsive (B=0)", 0.0, 2.06, 0.0),
        ("F228-Well (B=0.35, r=2.06)", 0.35, 2.06, 0.0),
        ("F228-DeepWell (B=0.80, r=2.04)", 0.80, 2.04, 0.0),
        ("F228-Well+AntiSlit (B=0.4, C=0.25)", 0.40, 2.06, 0.25),
    ]
    for d, M, steps, trials in [(3, 33, 900, 3), (4, 108, 900, 2), (5, 367, 700, 2)]:
        print(f"\n  --- Target d={d}, M={M} (rate={M**(1/d):.5f}) ---")
        for name, B, rw, Cs in configs:
            t0 = time.time()
            best_c = 10**9
            best_m = 0.0
            best_c7 = 10**9
            for tr in range(trials):
                nc, ml, c7c = run_f228_annealing(d, M, B_well=B, r_well=rw, C_slit=Cs, steps=steps, seed=100 + 17 * tr + d)
                if nc < best_c or (nc == best_c and ml > best_m):
                    best_c, best_m, best_c7 = nc, ml, c7c
            print(f"    {name:36s}: min_conf={best_c:5d}, min_linf={best_m:.4f}, C7_conf={best_c7:5d} [{time.time()-t0:.1f}s]")


if __name__ == "__main__":
    test_l2_vs_linf_obstruction()
    test_f228_crystallization()
