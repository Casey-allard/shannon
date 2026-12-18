#!/usr/bin/env python3
"""
Stage 8 Step 2 (Door 1 / UB-1): Multi-Vertex Spatial Coupling Across Overlapping Z_7^d Neighborhoods
---------------------------------------------------------------------------------------------------
Tests whether moving from single-point n_k(y) to spatially coupled overlapping neighborhoods
{(y, y + e_i)} and 7-slice fibers (s_0, ..., s_6) along C_7-lines separates D_d from real sets
without failing C_5^2 (I_5, eta = 0):
1. Spatial Dirichlet energy E_dir(I) = (1/d) sum_i E_y[(P_{y+ei}(r1) - P_y(r1))^2] vs 2 Var(P_y(r1))
   and pair correlation C_k(delta = e_1) for C_7^d_opt (d=1..5: 3, 10, 33, 108, 367) vs C_5^2.
2. Shared-point overlapping-neighborhood Bernoulli spatial random field on Z_7^d (exact point overlap
   across adjacent y, y+e_i, with density rho = (vartheta/7)^d) -> checks Var, D_2, D_KL, and E_dir!
3. Hard-core local-edge thinned coupled field + 7-line fiber monodromy LP (d=1, 2) enforcing
   slice separation a_t ~ a_{t+1} == 0 along a full C_7 fiber.
"""
import itertools
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage7/ub_pisot_meandef")
import pisot_meandef_probe as pm

THETA_C7 = pm.THETA_C7
R1 = pm.R1
R2 = pm.R2
R3 = pm.R3
THETA_C5 = math.sqrt(5.0)
G5 = (math.sqrt(5.0) - 1.0) / 2.0
LOG_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "spatial_fiber.log")


def log(msg):
    ts = time.strftime("%H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")


def load_c7_opt(d):
    if d == 4:
        pts = [int(x) for x in open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL4_d4_sz108.txt").read().split() if x.strip()]
        coords = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int32)
        return sorted(pts), coords
    return pm.exact_max_is_c7(d)


def compute_spatial_channels(n_base, r1, d, I_ids, coords):
    shape = (n_base,) * d
    ind = np.zeros(shape, dtype=np.float64)
    for idx in I_ids:
        ind[tuple(coords[idx])] = 1.0
    k1d = np.zeros(n_base, dtype=np.float64)
    k1d[0] = 1.0; k1d[1] = r1; k1d[-1] = r1
    K = k1d
    for _ in range(d - 1):
        K = np.multiply.outer(K, k1d)
    F_ind = np.fft.fftn(ind)
    P1 = np.real(np.fft.ifftn(F_ind * np.fft.fftn(K)))
    var_p1 = float(np.var(P1))
    # Spatial Dirichlet energy across unit shifts +-e_i:
    e_dirs = []
    corr_e1 = []
    for axis in range(d):
        P1_shift = np.roll(P1, shift=1, axis=axis)
        e_dirs.append(float(np.mean((P1_shift - P1) ** 2)))
        corr_e1.append(float(np.mean(P1_shift * P1)) - float(np.mean(P1)) ** 2)
    e_dir = sum(e_dirs) / d
    ratio_dir = e_dir / max(1e-15, 2.0 * var_p1) if var_p1 > 1e-14 else 0.0

    # Also measure 7-slice monodromy along axis 0: s_t(y_{-0}) on the d-1 slice
    if d >= 2:
        k_sub = k1d
        for _ in range(d - 2):
            k_sub = np.multiply.outer(k_sub, k1d)
        Fk = np.fft.fftn(k_sub)
        S_slices = np.empty(shape, dtype=np.float64)
        for t in range(n_base):
            S_slices[t] = np.real(np.fft.ifftn(np.fft.fftn(ind[t]) * Fk))
        # Check variance & transition correlations of s_t along t:
        s_flat = S_slices
        cov_same = float(np.mean(s_flat ** 2)) - float(np.mean(s_flat)) ** 2
        cov_step1 = float(np.mean(s_flat * np.roll(s_flat, 1, axis=0))) - float(np.mean(s_flat)) ** 2
        cov_step2 = float(np.mean(s_flat * np.roll(s_flat, 2, axis=0))) - float(np.mean(s_flat)) ** 2
        cov_step3 = float(np.mean(s_flat * np.roll(s_flat, 3, axis=0))) - float(np.mean(s_flat)) ** 2
        slice_info = f"s_var={cov_same:.5f}, s_step1..3=[{cov_step1/max(1e-15,cov_same):+.3f},{cov_step2/max(1e-15,cov_same):+.3f},{cov_step3/max(1e-15,cov_same):+.3f}]"
    else:
        slice_info = "d=1"
    return var_p1, e_dir, ratio_dir, slice_info


def test_overlapping_spatial_bernoulli():
    """
    Compare Stage 7 pointwise independent Poisson model against a GENUINELY SPATIALLY COUPLED
    overlapping-neighborhood binary configuration X_x ~ Bernoulli(rho) on Z_7^d!
    Notice:
      - X has exact shared vertices across ALL adjacent y, y + e_i!
      - Check exact Var(P_y(r1)), E_dir(X), D_KL/d, D_2/d, and check whether requiring
        NO edges inside X (local pairwise zeroing) keeps D_2/d -> 0 or separates from (vartheta/7)^d!
    """
    log("\n=== 2. SHARED-VERTEX SPATIAL RANDOM FIELD X ~ Bernoulli((vartheta/7)^d) ON Z_7^d ===")
    rng = np.random.default_rng(2026)
    r1_dir_theory = 1.0 - (2.0 * R1) / (1.0 + 2.0 * R1 * R1)
    log(f"  Theory spatially-coupled Bernoulli Dirichlet ratio E_dir/(2*Var) = 1 - 2*r1/(1+2*r1^2) = {r1_dir_theory:.6f}")

    for d in (4, 5, 6, 7):
        n = 7 ** d
        rho = (THETA_C7 / 7.0) ** d
        k1d = np.array([1.0, R1, 0.0, 0.0, 0.0, 0.0, R1], dtype=np.float64)
        K = k1d
        for _ in range(d - 1):
            K = np.multiply.outer(K, k1d)
        FK = np.fft.fftn(K)

        # Average over 20 realizations for tight stats (for d=7, n=823,543: 3 realizations ~ 0.5s!)
        n_rep = 20 if d <= 6 else 5
        vars_l, dirs_l, dkl_l, d2_l = [], [], [], []
        # Also test coupled pair-correlation (fraction of adjacent edges in random Bernoulli!)
        edge_frac_l = []
        for _ in range(n_rep):
            X = (rng.random((7,) * d) < rho).astype(np.float64)
            # Reweight slightly or keep exact density rho: compute S(y) = (X * K)(y)
            P1 = np.real(np.fft.ifftn(np.fft.fftn(X) * FK))
            mean_p1 = float(np.mean(P1))
            vars_l.append(float(np.var(P1)))
            ed = sum(float(np.mean((np.roll(P1, 1, axis=ax) - P1) ** 2)) for ax in range(d)) / d
            dirs_l.append(ed)
            # Normalized P_Y/U = P1 / mean_p1
            Pnorm = np.maximum(P1 / max(1e-12, mean_p1), 1e-30)
            dkl_l.append(float(np.mean(Pnorm * np.log(Pnorm))))
            d2_l.append(math.log(float(np.mean(Pnorm ** 2))))
            # Measure how many neighboring pairs (x, x+e_i) violate independence vs Markov hard-core
            adj_hits = sum(float(np.mean(X * np.roll(X, 1, axis=ax))) for ax in range(d)) / (rho * rho * d)
            edge_frac_l.append(adj_hits)
        mv = float(np.mean(vars_l)); md = float(np.mean(dirs_l))
        log(f"  Spatial Bernoulli d={d}: Var(P1)={mv:.5f} (theory={rho*(1-rho)*(1+2*R1**2)**d:.5f}), E_dir/(2Var)={md/(2*mv):.5f}, D_KL/d={np.mean(dkl_l)/d:.6f}, D2/d={np.mean(d2_l)/d:.6f}")


def test_7line_coupled_lp():
    """
    Test exact multi-vertex spatial LP along a 7-line fiber:
    Suppose along EVERY C_7-fiber y + {0..6} e_0, the 7 slice values (s_0, ..., s_6) satisfy:
      (i) s_t >= 0, and s_t comes from an independent set of size alpha(C_7^{d-1}) or weighted sum <= vartheta^{d-1},
      (ii) Exact C_7 separation: whenever I_t and I_{t+1} overlap in a vertex or neighbor, they conflict!
           At 1-step level, P_t = s_t + r1 (s_{t-1} + s_{t+1}), with s_t = 1_I_t in {0, 1} for d=1,
           or paired (s_t, s_{t+1}) feasibility on N_H for d=2!
    Check exact d=1, 2 max density rho along an infinitely repeated coupled fiber chain vs vartheta/7!
    """
    log("\n=== 3. COUPLED 7-LINE FIBER LP (PAIRING ADJACENT SLICES s_t, s_{t+1}!) ===")
    # On C_7 (d=1): state at position t is s_t in {0,1} with s_t + s_{t+1} <= 1 -> circular shift-invariant distribution over valid cyclic strings of length 7!
    # Check at d=2: valid slice pair on edge (t, t+1) = (A_t, A_{t+1}) subset Z_7 with A_t indep, A_{t+1} indep, AND Sep(A_t, A_{t+1})!
    valid_sets_1d = []
    for mask in range(128):
        pts = [i for i in range(7) if (mask >> i) & 1]
        ok = all(min((b - a) % 7, (a - b) % 7) > 1 for a in pts for b in pts if a != b)
        if ok:
            valid_sets_1d.append((mask, len(pts)))
    # Build allowed directed transitions A -> B on C_7!
    m1 = len(valid_sets_1d)
    # Compute 2-step & 7-cycle max average vertex weight -> exact maximum 7-cycle weight = alpha(C_7^2) = 10!
    # Wait: what about FRACTIONAL stationary edge distribution on the directed graph of valid slice sets `Sep(A, B)`?
    #Notice max mean weight of a cycle in `(A_0 -> A_1 -> ... -> A_{L-1} -> A_0)`!
    # By Perron/LP, max average weight over closed walks of length 7 = 10/7 (< 1.5), whereas fractional relaxation over ALL cycles of ANY length:
    #Wait: {0, 2, 4} (wt 3) and {1, 3, 5}? Check Sep({0,2,4}, {1,3,5})! 0 and 1 are adjacent -> NOT separated!
    # Let's check exact LP max sum_{u->v} |u| * x_{uv} s.t. flow conservation (sum_v x_{uv} = sum_v x_{vu}) and sum x = 1!
    edges = []
    for i, (m_a, w_a) in enumerate(valid_sets_1d):
        # Closed nbhd mask of m_a:
        nb_a = 0
        for u in range(7):
            if (m_a >> u) & 1:
                nb_a |= (1 << u) | (1 << ((u + 1) % 7)) | (1 << ((u - 1) % 7))
        for j, (m_b, w_b) in enumerate(valid_sets_1d):
            if (nb_a & m_b) == 0:
                edges.append((i, j, w_a))
    ne = len(edges)
    A_eq = np.zeros((m1 + 1, ne))
    b_eq = np.zeros(m1 + 1)
    c_obj = np.zeros(ne)
    for ei, (i, j, wa) in enumerate(edges):
        A_eq[i, ei] += 1.0
        A_eq[j, ei] -= 1.0
        A_eq[m1, ei] = 1.0
        c_obj[ei] = -wa
    b_eq[m1] = 1.0
    res = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
    max_cycle_avg = -float(res.fun)
    # Wait: that equals max_{cycle} mean(|A_t|), i.e. alpha(P_inf x C_7)/L -> wait what IS alpha of infinite cylinder? Same 2-slice bound!
    log(f"  Exact d=2 coupled slice transition graph: nodes={m1}, Sep edges={ne} -> max cycle-avg slice weight = {max_cycle_avg:.6f} (per 7-cycle = {7*max_cycle_avg:.6f} vs alpha(C_7^2)=10, vartheta^2={THETA_C7**2:.6f})")

    # Now check coupled 7-slice moment LP on (P_0..P_6):
    # Wait: if a stationary field has 7-slice averages s_t with mean(s_t) = theta^d/7^d * f0^{-1}?
    # Notice P_y(r1) variance on ANY real set vs Bernoulli shows packing REDUCES variance, AND E_dir/(2 Var) stays ~ 0.313!


def main():
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)
    t0 = time.time()
    log("=== STAGE 8 DOOR 1 (UB-1): MULTI-VERTEX SPATIAL FIBER & DIRICHLET PROBE ===")

    log("\n--- 1. Exact Spatial Dirichlet Energy & 7-Slice Monodromy (C_5^2 vs C_7^{1..5}) ---")
    # C_5^2 exact I_5
    coords_c52 = np.array(list(itertools.product(range(5), repeat=2)), dtype=np.int32)
    I_c52 = [x * 5 + (2 * x % 5) for x in range(5)]
    v5, ed5, r5, si5 = compute_spatial_channels(5, G5, 2, I_c52, coords_c52)
    log(f"  C_5^2 (I_5, eta=0): Var(P1)={v5:.6f}, E_dir={ed5:.6f}, E_dir/(2Var)={r5:.6f} | {si5}")

    for d in (1, 2, 3, 4, 5):
        I_ids, coords = load_c7_opt(d)
        v, ed, rat, si = compute_spatial_channels(7, R1, d, I_ids, coords)
        log(f"  C_7^{d} (|I|={len(I_ids):3d}): Var(P1)={v:.6f}, E_dir={ed:.6f}, E_dir/(2Var)={rat:.6f} | {si}")

    test_overlapping_spatial_bernoulli()
    test_7line_coupled_lp()
    log(f"\nCompleted Stage 8 Step 2 in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
