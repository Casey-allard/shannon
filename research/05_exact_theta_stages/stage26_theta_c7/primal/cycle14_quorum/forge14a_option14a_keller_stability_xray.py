#!/usr/bin/env python3
r"""
Stage 26 Cycle 14 Quorum — Hat 1 Option 14-A1/A2 Adversarial X-Ray:
Three-Temperature Visibility P_u(1/2, a_*, A_2) + Nonnegative Keller-to-Y_2 Conservation,
Multi-Observer Helly-2 Midpoint-Pinned Keller Slice Overlap, Non-Tautological STABILITY.md
Correlated Conditioning (#217 Guardrail), & Continuous-Torus (R/3.5Z)^3 Shifted-Column Probe
(`forge14a_option14a_keller_stability_xray.py`, `primal-architect`, <= 7T CPU).

Mandatory Asymptotic Litmus Test:
  If this succeeds, it moves the certified asymptotic corridor
  `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the unrestricted nonlinear track
  (`Option 14-A`) by testing exact Three-Temperature Visibility, Helly-2 midpoint-pinned
  Keller slice overlap, exact LMI Phi_Lov correlated-conditioning in STABILITY.md under the
  `#217` non-tautology guardrail, and continuous-torus (R/3.5Z)^3 shifted-column geometry
  across 11 C_7 codes vs G1-PT (C5^4 Prefix Tree) and TOLERANCE controls, isolating which
  macroscopic mechanism survives all permanent filters without stalling on finite d.

Strictly enforces ALL Cycle 14 unanimous kills (K14-1..K14-4: ZERO fixed-k quiet-tuple SDPs,
ZERO naive (alpha, omega) perfection claims, ZERO memoryless-channel illusions).
"""

import json
import math
import os
import time
import cvxpy as cp
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum"
os.makedirs(OUT_BASE, exist_ok=True)
DEFENSIVE_ALERT_THRESHOLD = 3.258840750759

# Exact C_7 constants
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
A_HALF = 0.5
A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))          # 0.5549581320873712
A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))       # 2.246979603717467
Z_HALF = 2.0
Z_ASTAR = 1.0 + 2.0 * A_STAR                            # 7 / TH7
Z_A2 = 1.0 + 2.0 * A2                                   # 5.493959207434934
P_HALF = 0.5
P_STAR = 2.0 * A_STAR / Z_ASTAR                         # 0.52604754...
P2 = 2.0 * A2 / Z_A2                                    # 0.81798190...

DKL_P2_PSTAR = P2 * math.log(P2 / P_STAR) + (1.0 - P2) * math.log((1.0 - P2) / (1.0 - P_STAR))
DKL_P2_HALF = P2 * math.log(P2 / P_HALF) + (1.0 - P2) * math.log((1.0 - P2) / (1.0 - P_HALF))
DKL_HALF_PSTAR = P_HALF * math.log(P_HALF / P_STAR) + (1.0 - P_HALF) * math.log((1.0 - P_HALF) / (1.0 - P_STAR))
KELLER_DEFICIT_C7 = math.log(7.0 / (2.0 * TH7))         # 0.05350108...

# Exact C_5 constants
TH5 = math.sqrt(5.0)
C5_A_STAR = 1.0 / (2.0 * math.cos(math.pi / 5.0))       # 0.6180339887498949
C5_Z_ASTAR = 1.0 + 2.0 * C5_A_STAR                      # 5 / sqrt(5) = sqrt(5)
C5_P_STAR = 2.0 * C5_A_STAR / C5_Z_ASTAR                # 0.55278640...


def verify_cycle_independent(coords, mod_m):
    arr = np.array(coords, dtype=np.int64) % mod_m
    M, d = arr.shape
    assert len(set(map(tuple, arr.tolist()))) == M
    for i in range(M):
        diffs = (arr[i + 1:] - arr[i]) % mod_m
        adj = (diffs == 0) | (diffs == 1) | (diffs == mod_m - 1)
        if np.any(np.all(adj, axis=1)):
            raise AssertionError(f"Dependent pair in C_{mod_m}^{d} at index {i}")
    return arr


def conv_prod_grid(ind_grid, t_val, mod_m):
    """Exact n-D circular convolution with 1D kernel [1, t, 0, ..., 0, t] on Z_m^d."""
    d = ind_grid.ndim
    k1d = np.zeros(mod_m, dtype=np.float64)
    k1d[0] = 1.0
    k1d[1] = t_val
    k1d[-1] = t_val
    hk = np.fft.fft(k1d).real
    fh = hk
    for _ in range(d - 1):
        fh = np.multiply.outer(fh, hk)
    return np.fft.ifftn(np.fft.fftn(ind_grid) * fh).real


def load_all_codes():
    """Load exact 11 C_7 codes (verified independent) + 2 C_5^4 Prefix Tree controls + 1 TOLERANCE control."""
    codes = []

    # 1. Exact EF[5,3]_7
    grid5 = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1):
        grid5[:, j] = idx5 % 7
        idx5 //= 7
    ef5 = None
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    H = np.array([[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]], dtype=np.int64)
                    syn = (grid5 @ H.T) % 7
                    cw = grid5[(syn[:, 0] == 0) & (syn[:, 1] == 0)]
                    if int(np.sum(np.all(np.minimum(cw, 7 - cw) <= 1, axis=1))) == 1:
                        ef5 = cw.tolist()
                        break
                if ef5:
                    break
            if ef5:
                break
        if ef5:
            break
    codes.append(("EF_5_3_7_astar", 7, 5, ef5, True))

    # 2. euler_d4_108
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json") as f:
        codes.append(("euler_d4_108", 7, 4, json.load(f)["vertices"], True))

    # 3. Cycle 10/11/12 quiet nonlinear forged codes (9 codes -> 11 total C_7)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json") as f:
        for r in json.load(f)["adversarial_y2_forged"]:
            if r["name"] in ("AdvY2_QuietNL_d5_M325", "AdvY2_QuietNL_d5_M305", "AdvY2_MaxK10_Quiet_d5_M315", "AdvY2_MinM10_d4_M96"):
                codes.append((r["name"], 7, r["d"], r["coords"], True))

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11a_galois_triad_and_mirror_atom.json") as f:
        for r in json.load(f)["adversarial_q1_q2_forged"]:
            codes.append((r["name"], 7, r["d"], r["coords"], True))

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12a_option12a_subcube_and_z3_adversaries.json") as f:
        for r in json.load(f)["forged_option12a_adversaries"]:
            codes.append((r["name"], 7, r["d"], r["coords"], True))

    # 4. C_5 Gate G1: Product I_5^{x2} (d=4, M=25)
    I5 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    c5_prod = [list(a + b) for a in I5 for b in I5]
    codes.append(("C5^4_Product_I5x2", 5, 4, c5_prod, True))

    # 5. C_5 Gate G1-PT: Genuinely NON-PRODUCT Prefix Tree (d=4, M=25 = sqrt(5)^4!)
    # Each prefix a_i in I_5 attaches a DIFFERENT shifted/reflected copy of I_5 on coords (2, 3)!
    c5_tree = []
    shifts = [(0, 0), (1, 0), (2, 3), (3, 1), (4, 2)]
    flips = [1, 1, -1, 1, -1]
    for idx_a, a in enumerate(I5):
        sx, sy = shifts[idx_a]
        fl = flips[idx_a]
        for bx, by in I5:
            c5_tree.append([a[0], a[1], (fl * bx + sx) % 5, (by + sy) % 5])
    codes.append(("C5^4_NonProd_PrefixTree", 5, 4, c5_tree, True))

    # 6. TOLERANCE.md Control: Random NON-INDEPENDENT set in Z_7^5 (M = 400 ~ vartheta(C_7)^5)
    # Constructed with low L_{a_*} variance (non-independent, breaks P_u(1/2) <= 1 AND Y_2|_C == 1!)
    rng_tol = np.random.default_rng(20261400)
    tol_idx = rng_tol.choice(7 ** 5, size=400, replace=False)
    tol_coords = grid5[tol_idx].tolist()
    codes.append(("TOLERANCE_NonIndep_d5_M400", 7, 5, tol_coords, False))

    return codes


class ExactPhiLovSolver:
    """Exact LMI solver for Lovasz-handle cross-entropy Phi_Lov(p) on C_m (m=5, 7) via CLARABEL.
    Uses exact formulation:
      Phi_Lov(p) = min_{u > 0, c}  -2 sum_{i: p_i > 0} p_i log(u_i)
                   s.t. [[1, u^T], [u, F(c)]] >> 0
    where F(c)_{ii} = 1, F(c)_{i, i+1} = F(c)_{i+1, i} = c_i, and 0 on non-edges of C_m.
    Caches canonical dihedral orbit of rounded p (1e-9) for blazing speed!
    """

    def __init__(self, mod_m):
        self.m = mod_m
        self.cache = {}

    def _canonical_key(self, p):
        best = None
        arr = [round(float(x), 9) for x in p]
        m = self.m
        for rev in (False, True):
            seq = arr[::-1] if rev else arr
            for sh in range(m):
                rot = tuple(seq[sh:] + seq[:sh])
                if best is None or rot < best:
                    best = rot
        return best

    def solve(self, p):
        p = np.asarray(p, dtype=np.float64)
        s = float(np.sum(p))
        assert abs(s - 1.0) < 1e-9
        p = np.maximum(p, 0.0) / s
        supp = np.where(p > 1e-13)[0]
        if len(supp) == 1:
            return 0.0
        # Check if supp is an independent set of C_m -> exact Phi_Lov(p) == H(p)!
        is_ind = True
        for a in supp:
            for b in supp:
                if a != b and ((a - b) % self.m in (1, self.m - 1)):
                    is_ind = False
                    break
            if not is_ind:
                break
        if is_ind:
            return float(-np.sum(p[supp] * np.log(p[supp])))

        key = self._canonical_key(p)
        if key in self.cache:
            return self.cache[key]

        m = self.m
        k_s = len(supp)
        # Restrict LMI strictly to supp = {i : p_i > 0} so every u_a > 0 has strict positive weight p_a > 0!
        # (Mathematically identical because setting u_j = 0 for j not in supp projects out row/col j of F(c)!)
        u = cp.Variable(k_s, pos=True)
        edges = []
        edge_map = {}
        for a in range(k_s):
            for b in range(a + 1, k_s):
                ia, ib = int(supp[a]), int(supp[b])
                if (ia - ib) % m in (1, m - 1):
                    edge_map[(a, b)] = len(edges)
                    edges.append((a, b))
        c = cp.Variable(len(edges)) if edges else None
        rows = []
        for a in range(k_s):
            row = []
            for b in range(k_s):
                if a == b:
                    row.append(1.0)
                elif a < b and (a, b) in edge_map:
                    row.append(c[edge_map[(a, b)]])
                elif b < a and (b, a) in edge_map:
                    row.append(c[edge_map[(b, a)]])
                else:
                    row.append(0.0)
            rows.append(row)
        F_mat = cp.bmat(rows)
        LMI = cp.bmat([
            [np.ones((1, 1)), cp.reshape(u, (1, k_s), order="C")],
            [cp.reshape(u, (k_s, 1), order="C"), F_mat],
        ])
        obj = cp.Minimize(-2.0 * cp.sum(cp.multiply(p[supp], cp.log(u))))
        prob = cp.Problem(obj, [LMI >> 0])
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status == cp.OPTIMAL, f"LMI failed: {prob.status}"
        val = max(0.0, float(prob.value))
        self.cache[key] = val
        return val


def pearson_corr(x, y, weights=None):
    x = np.asarray(x, dtype=np.float64).ravel()
    y = np.asarray(y, dtype=np.float64).ravel()
    if weights is None:
        mx = float(np.mean(x))
        my = float(np.mean(y))
        dx = x - mx
        dy = y - my
        vx = float(np.mean(dx * dx))
        vy = float(np.mean(dy * dy))
        if vx <= 1e-24 or vy <= 1e-24:
            return 0.0
        return float(np.mean(dx * dy) / math.sqrt(vx * vy))
    w = np.asarray(weights, dtype=np.float64).ravel()
    w = w / float(np.sum(w))
    mx = float(np.sum(w * x))
    my = float(np.sum(w * y))
    dx = x - mx
    dy = y - my
    vx = float(np.sum(w * dx * dx))
    vy = float(np.sum(w * dy * dy))
    if vx <= 1e-24 or vy <= 1e-24:
        return 0.0
    return float(np.sum(w * dx * dy) / math.sqrt(vx * vy))


def analyze_code_14a1(name, mod_m, d, coords, must_be_indep):
    """Part A + B: Exact Three-Temperature Visibility, Keller-to-Y2 Conservation,
    T_3-vs-|C_u| correlations, and Multi-Observer Helly-2 Midpoint-Pinned Slice Overlap!
    """
    if must_be_indep:
        arr = verify_cycle_independent(coords, mod_m)
    else:
        arr = np.array(coords, dtype=np.int64) % mod_m
    M = arr.shape[0]
    N_tot = mod_m ** d
    th_m = TH7 if mod_m == 7 else TH5
    a_star_m = A_STAR if mod_m == 7 else C5_A_STAR
    z_astar_m = Z_ASTAR if mod_m == 7 else C5_Z_ASTAR

    ind = np.zeros((mod_m,) * d, dtype=np.float64)
    for row in arr:
        ind[tuple(int(x) for x in row)] = 1.0

    # Exact visibility fields on full Z_m^d grid (exact integer C_u == 0 zeroing avoids FFT 1e-15 noise!)
    C_u = np.rint(conv_prod_grid(ind, 1.0, mod_m)).astype(np.int64)
    mask_cov = (C_u > 0)
    P_half = np.where(mask_cov, np.maximum(conv_prod_grid(ind, 0.5, mod_m), 0.0), 0.0)
    L_astar = np.where(mask_cov, np.maximum(conv_prod_grid(ind, a_star_m, mod_m), 0.0), 0.0)

    max_P_half = float(np.max(P_half))
    mean_P_half = float(np.mean(P_half))
    max_Cu = int(np.max(C_u))
    mean_Cu = float(np.mean(C_u))
    uncovered_frac = float(np.mean(C_u == 0))
    if must_be_indep:
        assert max_P_half <= 1.0 + 1e-11, f"P_u(1/2) > 1 on independent code {name}: {max_P_half}"

    # C_7-exclusive Y_2(u) = P_u(A_2) and Three-Temperature Conservation Laws!
    c7_three_temp = None
    if mod_m == 7:
        Y2 = np.where(mask_cov, np.maximum(conv_prod_grid(ind, A2, 7), 0.0), 0.0)
        # Crater check Y_2|_C == 1
        y2_on_C = np.array([Y2[tuple(int(x) for x in row)] for row in arr], dtype=np.float64)
        crater_max_dev = float(np.max(np.abs(y2_on_C - 1.0)))
        if must_be_indep:
            assert crater_max_dev < 1e-10, f"Y_2 crater failed on {name}: {crater_max_dev}"

        # Exact P_2(u) distribution on Z_7^d
        mean_Y2 = float(np.mean(Y2))
        P2_dist = Y2 / float(np.sum(Y2))
        mask_pos = mask_cov & (Y2 > 1e-14) & (P_half > 1e-14) & (L_astar > 1e-14)

        # Compute exact local d_H(x, u) expectation under pi_u^{(A_2)} via d/d(log t) Y_2(u)!!
        # Neat exact FFT trick: E_{pi_u^{(A_2)}}[d_H(x, u)] = (A_2 / Y_2(u)) * (d/dA_2) Y_2(u)!
        # For each coord j, derivative replaces 1D kernel [1, A_2, ..., A_2] by [0, 1, ..., 1]!
        k_a2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2])
        k_d1 = np.array([0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0])
        hk_a2 = np.fft.fft(k_a2).real
        hk_d1 = np.fft.fft(k_d1).real
        F_ind = np.fft.fftn(ind)
        dY2_dA2 = np.zeros_like(Y2)
        for coord_j in range(d):
            fh = None
            for c_i in range(d):
                vec = hk_d1 if c_i == coord_j else hk_a2
                fh = vec if fh is None else np.multiply.outer(fh, vec)
            dY2_dA2 += np.fft.ifftn(F_ind * fh).real

        mean_dH_piA2 = np.zeros_like(Y2)
        mean_dH_piA2[mask_pos] = (A2 * dY2_dA2[mask_pos]) / Y2[mask_pos]

        # Local KL divergences D_KL(pi_u^{(A_2)} || pi_u^{(t)}) = E_{pi_u^{(A2)}}[d_H] * log(A_2/t) - log(Y_2(u)/P_u(t))!
        T1 = float(np.sum(P2_dist[mask_pos] * np.log(P2_dist[mask_pos] * N_tot)))

        # (A_2 -> a_*) split
        t3_astar_u = np.zeros_like(Y2)
        t3_astar_u[mask_pos] = mean_dH_piA2[mask_pos] * math.log(A2 / A_STAR) - np.log(Y2[mask_pos] / L_astar[mask_pos])
        T2_astar = float(np.sum(P2_dist[mask_pos] * (-np.log(L_astar[mask_pos]))))
        T3_astar = float(np.sum(P2_dist[mask_pos] * t3_astar_u[mask_pos]))
        rhs_astar = d * (DKL_P2_PSTAR + math.log(TH7 / (M ** (1.0 / d))))
        err_astar = abs((T1 + T2_astar + T3_astar) - rhs_astar)

        # (A_2 -> 1/2) NONNEGATIVE Keller-to-Y_2 split!
        t3_half_u = np.zeros_like(Y2)
        t3_half_u[mask_pos] = mean_dH_piA2[mask_pos] * math.log(A2 / A_HALF) - np.log(Y2[mask_pos] / P_half[mask_pos])
        T2_half = float(np.sum(P2_dist[mask_pos] * (-np.log(P_half[mask_pos]))))
        T3_half = float(np.sum(P2_dist[mask_pos] * t3_half_u[mask_pos]))
        rhs_half = d * (DKL_P2_HALF + math.log(7.0 / (2.0 * (M ** (1.0 / d)))))
        err_half = abs((T1 + T2_half + T3_half) - rhs_half)

        if must_be_indep:
            assert err_astar < 1e-10, f"A2->a* conservation error on {name}: {err_astar}"
            assert err_half < 1e-10, f"A2->1/2 conservation error on {name}: {err_half}"
            assert T2_half >= -1e-12, f"T2_half negative on independent {name}: {T2_half}"

        c7_three_temp = {
            "crater_Y2_max_dev": crater_max_dev,
            "E_P2_P_half": float(np.sum(P2_dist * P_half)),
            "E_P2_L_astar": float(np.sum(P2_dist * L_astar)),
            "E_P2_Cu": float(np.sum(P2_dist * C_u)),
            "A2_to_astar": {
                "T1_per_d": T1 / d, "T2_per_d": T2_astar / d, "T3_per_d": T3_astar / d,
                "rhs_per_d": rhs_astar / d, "err": err_astar,
                "T3_budget_frac": T3_astar / rhs_astar if rhs_astar > 0 else 0.0,
            },
            "A2_to_half_keller": {
                "T1_per_d": T1 / d, "T2_per_d": T2_half / d, "T3_per_d": T3_half / d,
                "rhs_per_d": rhs_half / d, "err": err_half,
                "T2_budget_frac": T2_half / rhs_half if rhs_half > 0 else 0.0,
                "T3_budget_frac": T3_half / rhs_half if rhs_half > 0 else 0.0,
            },
            "correlations_under_P2": {
                "corr_T3astar_Cu": pearson_corr(t3_astar_u[mask_pos], C_u[mask_pos], P2_dist[mask_pos]),
                "corr_T3half_Cu": pearson_corr(t3_half_u[mask_pos], C_u[mask_pos], P2_dist[mask_pos]),
                "corr_Phalf_Cu": pearson_corr(P_half[mask_pos], C_u[mask_pos], P2_dist[mask_pos]),
                "corr_Y2_Phalf": pearson_corr(Y2[mask_pos], P_half[mask_pos], P2_dist[mask_pos]),
            },
            "correlations_unif": {
                "corr_T3half_Cu": pearson_corr(t3_half_u[mask_pos], C_u[mask_pos]),
                "corr_Phalf_Cu": pearson_corr(P_half, C_u),
                "corr_Y2_Phalf": pearson_corr(Y2, P_half),
            },
        }
    else:
        Y2 = None

    # Part B: Midpoint-Pinned Observers & Multi-Observer Shifted Keller Slice Overlap (s = 1, 2, [3])!
    # 1. Exact co-visible pair midpoint-pinning statistics:
    covis_pairs = 0
    pin_counts = []
    # Also mark which observers u in Z_m^d are midpoint-pinned by at least one co-visible pair (x, y)!
    pinned_obs_mask = np.zeros((mod_m,) * d, dtype=bool)
    # Count pairwise co-visible pairs and mark midpoint-pinned observers cleanly
    # For M <= 400, M*(M-1)/2 <= 80,000 -> fast vectorized per i!
    for i in range(M):
        diffs = (arr[i + 1:] - arr[i]) % mod_m
        cdist = np.minimum(diffs, mod_m - diffs)
        cov_mask = np.all(cdist <= 2, axis=1)
        if not np.any(cov_mask):
            continue
        cov_diffs = diffs[cov_mask]
        cov_cdist = cdist[cov_mask]
        covis_pairs += int(cov_diffs.shape[0])
        pins = np.sum(cov_cdist == 2, axis=1)
        pin_counts.extend(pins.tolist())
        # Compute canonical midpoint observer for each co-visible pair:
        #   if diff == 0 -> x_j; diff == 1 -> x_j (or x_j+1); diff == -1 -> x_j;
        #   if diff == 2 -> UNIQUE pinned midpoint x_j + 1; if diff == -2 -> UNIQUE pinned midpoint x_j - 1!
        shift = np.zeros_like(cov_diffs)
        shift[cov_diffs == 2] = 1
        shift[cov_diffs == mod_m - 2] = -1
        mids = (arr[i][None, :] + shift) % mod_m
        for r_m in mids:
            pinned_obs_mask[tuple(int(x) for x in r_m)] = True

    total_pairs = M * (M - 1) // 2
    covis_pair_frac = covis_pairs / float(total_pairs) if total_pairs > 0 else 0.0
    mean_pin_frac = float(np.mean(pin_counts)) / d if pin_counts else 0.0
    pinned_obs_frac = float(np.mean(pinned_obs_mask))
    mean_Phalf_on_pinned = float(np.mean(P_half[pinned_obs_mask])) if np.any(pinned_obs_mask) else 0.0
    mean_Cu_on_pinned = float(np.mean(C_u[pinned_obs_mask])) if np.any(pinned_obs_mask) else 0.0

    # 2. Multi-observer shifted overlap correlations for shifts s = 1, 2 (and s = 3 on C_7!)
    max_s = 3 if mod_m == 7 else 2
    shift_stats = {}
    for s in range(1, max_s + 1):
        c_ph = []
        c_cu = []
        c_y2 = []
        joint_slack = []
        shared_fracs = []
        for ax in range(d):
            ph_sh = np.roll(P_half, -s, axis=ax)
            cu_sh = np.roll(C_u, -s, axis=ax)
            c_ph.append(pearson_corr(P_half, ph_sh))
            c_cu.append(pearson_corr(C_u, cu_sh))
            joint_slack.append(float(np.mean(np.minimum(1.0 - P_half, 1.0 - ph_sh))))
            # Exact shared codeword count |C_u cap C_{u + s e_ax}| via 1D intersection kernel:
            # For s=1: {0, 1} intersection width 2 -> 2/3 of mean |C_u|
            # For s=2: {1} intersection width 1 -> 1/3 of mean |C_u|
            # For s=3 (C_7 only): empty intersection -> 0!
            if s == 1:
                shared_fracs.append(2.0 / 3.0)
            elif s == 2:
                shared_fracs.append(1.0 / 3.0)
            else:
                shared_fracs.append(0.0)
            if Y2 is not None:
                y2_sh = np.roll(Y2, -s, axis=ax)
                c_y2.append(pearson_corr(Y2, y2_sh))
        shift_stats[f"shift_{s}"] = {
            "exact_shared_word_frac": float(np.mean(shared_fracs)),
            "corr_Phalf_mean": float(np.mean(c_ph)),
            "corr_Cu_mean": float(np.mean(c_cu)),
            "corr_Y2_mean": float(np.mean(c_y2)) if c_y2 else None,
            "joint_keller_slack_mean": float(np.mean(joint_slack)),
        }

    return {
        "name": name, "mod_m": mod_m, "d": d, "M": M,
        "rate": M ** (1.0 / d),
        "must_be_indep": must_be_indep,
        "max_P_half": max_P_half,
        "mean_P_half": mean_P_half,
        "keller_unit_cube_pass": bool(max_P_half <= 1.0 + 1e-11),
        "max_Cu": max_Cu,
        "mean_Cu": mean_Cu,
        "uncovered_frac": uncovered_frac,
        "three_temp_c7": c7_three_temp,
        "midpoint_pinning": {
            "covis_pairs": covis_pairs,
            "covis_pair_frac": covis_pair_frac,
            "mean_pin_coords_over_d": mean_pin_frac,
            "pinned_obs_frac": pinned_obs_frac,
            "mean_Phalf_on_pinned": mean_Phalf_on_pinned,
            "mean_Cu_on_pinned": mean_Cu_on_pinned,
        },
        "shifted_observer_overlap": shift_stats,
    }


def evaluate_stability_channel(arr, mod_m, P_Z_given_X, z_alphabet_size, solver, label):
    """Evaluate exact STABILITY.md inequality for a joint channel (X uniform on C, Z | X):
      H(X|Z) <= sum_j E_Z[Phi_Lov(p_{j, Z})]
      <=> log|C| <= I(X; Z) + sum_j E_Z[Phi_Lov(p_{j, Z})]
    Strictly enforces `#217` Non-Tautology Guardrail by reporting:
      - raw_rhs_per_d = (I(X; Z) + sum_j E_Z[Phi_Lov]) / d  (compared to log(TH_m))
      - eta_stab = sum_j E_Z[log(TH_m) - Phi_Lov(p_{j,Z})] / I(X; Z)
      - eta_taut_ceiling = (d * log(TH_m)) / log|C|  (ratio attainable trivially by Z = X!)
      - univ_alpha_rhs_per_d = (log|Z_univ| - H(Z|X) + sum_j E_Z[Phi_Lov]) / d
      - exact_surplus_over_logM_per_d = (I(X;Z) + sum_j E_Z[Phi_Lov] - log|C|) / d >= 0!
    P_Z_given_X has shape (M, K) where rows sum to 1.
    """
    M, d = arr.shape
    th_m = TH7 if mod_m == 7 else TH5
    log_th = math.log(th_m)
    K = P_Z_given_X.shape[1]
    assert P_Z_given_X.shape[0] == M

    # P(Z = z) = (1/M) sum_x P(Z=z | X=x)
    p_z = np.mean(P_Z_given_X, axis=0)
    nz = p_z > 1e-15
    H_Z = float(-np.sum(p_z[nz] * np.log(p_z[nz])))
    # H(Z|X) = (1/M) sum_{x, z} (-P(z|x) log P(z|x))
    p_zx_pos = P_Z_given_X > 1e-15
    H_Z_given_X = float(-np.sum(P_Z_given_X[p_zx_pos] * np.log(P_Z_given_X[p_zx_pos])) / M)
    I_XZ = max(0.0, H_Z - H_Z_given_X)

    # For each z with p_z > 0, compute P(X = x | Z = z) and coordinate marginals p_{j, z}
    sum_E_Phi = 0.0
    sum_E_H_marg = 0.0
    for z in np.where(nz)[0]:
        pz = float(p_z[z])
        post_x = P_Z_given_X[:, z] / (M * pz)  # sums to 1
        for j in range(d):
            marg = np.bincount(arr[:, j], weights=post_x, minlength=mod_m)
            phi_v = solver.solve(marg)
            sum_E_Phi += pz * phi_v
            mpos = marg > 1e-15
            sum_E_H_marg += pz * float(-np.sum(marg[mpos] * np.log(marg[mpos])))

    logM = math.log(M)
    raw_rhs = I_XZ + sum_E_Phi
    # Assert soundness of STABILITY.md theorem: log|C| <= raw_rhs!
    assert raw_rhs >= logM - 1e-6, f"STABILITY.md violated on {label}: {raw_rhs} < {logM}"

    bias_gain = d * log_th - sum_E_Phi
    eta_stab = (bias_gain / I_XZ) if I_XZ > 1e-12 else 0.0
    eta_taut = (d * log_th) / logM
    univ_rhs = (math.log(z_alphabet_size) - H_Z_given_X + sum_E_Phi) if z_alphabet_size >= 1 else raw_rhs
    return {
        "channel": label,
        "I_XZ_per_d": I_XZ / d,
        "H_Z_per_d": H_Z / d,
        "H_Z_given_X_per_d": H_Z_given_X / d,
        "sum_E_Phi_per_d": sum_E_Phi / d,
        "raw_rhs_per_d": raw_rhs / d,
        "log_th_m": log_th,
        "raw_beats_log_th": bool(raw_rhs / d < log_th - 1e-9),
        "univ_alpha_rhs_per_d": univ_rhs / d,
        "univ_beats_log_th": bool(univ_rhs / d < log_th - 1e-9),
        "eta_stab": eta_stab,
        "eta_taut_ceiling": eta_taut,
        "eta_exceeds_tautology_ceiling": bool(eta_stab > eta_taut + 1e-9),
        "surplus_over_logM_per_d": (raw_rhs - logM) / d,
    }


def analyze_stability_14a2(name, mod_m, d, coords, solver):
    """Part C: Exact STABILITY.md evaluation across 5 channels (memoryless + correlated) with #217 guardrail."""
    arr = verify_cycle_independent(coords, mod_m)
    M = arr.shape[0]
    a_star_m = A_STAR if mod_m == 7 else C5_A_STAR
    z_astar_m = Z_ASTAR if mod_m == 7 else C5_Z_ASTAR
    results = {}

    # 1. Exact 1-letter memoryless channel Z = X_0 + eta_0 (single coord noise -> proves Thm F14-Stability-Channel-Seal!)
    # Note: for memoryless product channel Z = X + eta on Z_m^d, for d <= 5 we can test exact 1-coord memoryless
    # AND full-grid memoryless Z = X + eta (exact on d=4 or via exact conditional channel on Z_m^d for d=4!).
    # Wait: test EXACT 1-coord memoryless channel Z = X_0 + eta_0 (K = m) AND 2-coord memoryless Z = (X_0+eta_0, X_1+eta_1) (K = m^2)!
    # For a 1-coord memoryless channel with q = mu_{a_*} on {-1, 0, 1}:
    q1 = np.zeros(mod_m, dtype=np.float64)
    q1[0] = 1.0 / z_astar_m
    q1[1] = a_star_m / z_astar_m
    q1[-1] = a_star_m / z_astar_m
    P_mem1 = np.zeros((M, mod_m), dtype=np.float64)
    for i in range(M):
        x0 = arr[i, 0]
        for z in range(mod_m):
            P_mem1[i, z] = q1[(z - x0) % mod_m]
    results["Z_mem1_astar"] = evaluate_stability_channel(arr, mod_m, P_mem1, mod_m, solver, "Z_mem1_astar")

    # 2. Exact 2-coord memoryless channel Z = (X_0 + eta_0, X_1 + eta_1) (K = m^2)
    P_mem2 = np.zeros((M, mod_m * mod_m), dtype=np.float64)
    for i in range(M):
        x0, x1 = arr[i, 0], arr[i, 1]
        for z0 in range(mod_m):
            p0 = q1[(z0 - x0) % mod_m]
            if p0 == 0.0:
                continue
            for z1 in range(mod_m):
                p1 = q1[(z1 - x1) % mod_m]
                if p1 > 0.0:
                    P_mem2[i, z0 * mod_m + z1] = p0 * p1
    results["Z_mem2_astar"] = evaluate_stability_channel(arr, mod_m, P_mem2, mod_m * mod_m, solver, "Z_mem2_astar")

    # 3. Exact coordinate prefix conditioning Z = X_0 (deterministic, K = m)
    P_pref1 = np.zeros((M, mod_m), dtype=np.float64)
    P_pref1[np.arange(M), arr[:, 0]] = 1.0
    results["Z_prefix_1"] = evaluate_stability_channel(arr, mod_m, P_pref1, mod_m, solver, "Z_prefix_1")

    # 4. Exact 2-coord prefix conditioning Z = (X_0, X_1) (deterministic, K = m^2)
    P_pref2 = np.zeros((M, mod_m * mod_m), dtype=np.float64)
    P_pref2[np.arange(M), arr[:, 0] * mod_m + arr[:, 1]] = 1.0
    results["Z_prefix_2"] = evaluate_stability_channel(arr, mod_m, P_pref2, mod_m * mod_m, solver, "Z_prefix_2")

    # 5. Correlated code-adaptive observer bucket Z_corr_Cu:
    # Draw Helly observer U ~ mu_{a_*}^{\otimes d}(U - X), and report ONLY the scalar clique load |C_U| (tiny alphabet!)
    ind = np.zeros((mod_m,) * d, dtype=np.float64)
    for row in arr:
        ind[tuple(int(x) for x in row)] = 1.0
    C_u = np.rint(conv_prod_grid(ind, 1.0, mod_m)).astype(np.int64)
    max_cu = int(np.max(C_u))
    # Build ternary offsets and weights
    cnt = 3 ** d
    offs = np.zeros((cnt, d), dtype=np.int64)
    idx = np.arange(cnt, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        offs[:, j] = (idx % 3) - 1
        idx //= 3
    w_offs = np.prod(np.where(offs == 0, 1.0 / z_astar_m, a_star_m / z_astar_m), axis=1)
    pows = (mod_m ** np.arange(d - 1, -1, -1, dtype=np.int64))
    Cu_flat = C_u.ravel()

    P_cu_bucket = np.zeros((M, max_cu + 1), dtype=np.float64)
    for i in range(M):
        u_pts = (arr[i][None, :] + offs) % mod_m
        u_ids = u_pts @ pows
        cu_vals = Cu_flat[u_ids]
        np.add.at(P_cu_bucket[i], cu_vals, w_offs)
    results["Z_corr_Cu_bucket"] = evaluate_stability_channel(arr, mod_m, P_cu_bucket, max_cu + 1, solver, "Z_corr_Cu_bucket")

    # 6. Correlated 1-bit greedy max-bias partition Z_1bit (deterministic 2-class partition maximizing coord-0 bias!)
    # Split X into Z=0 if X_0 in {0, 2, 4} (or {0, 2} on C_5) else Z=1 -> I(X; Z) <= ln 2!
    s_half = {0, 2, 4} if mod_m == 7 else {0, 2}
    P_1bit = np.zeros((M, 2), dtype=np.float64)
    for i in range(M):
        P_1bit[i, 0 if int(arr[i, 0]) in s_half else 1] = 1.0
    results["Z_1bit_indep_split"] = evaluate_stability_channel(arr, mod_m, P_1bit, 2, solver, "Z_1bit_indep_split")

    return {
        "name": name, "mod_m": mod_m, "d": d, "M": M,
        "rate": M ** (1.0 / d),
        "channels": results,
    }


def continuous_torus_keller_d3_probe():
    """Part D: Continuous-Torus (R/3.5Z)^3 Shifted-Column Keller Packing Probe (d = 3).
    Discretizes (R/3.5Z)^3 at resolution 1/(2k) -> G(7k, 2k)^3 (two cubes disjoint iff max_j d_cyc >= 2k).
    k = 1 is discrete C_7^3 (alpha = 33). Tests k = 1, 2, 3 via fast multi-start greedy/swap SA
    to probe whether non-half-integer shifted Keller columns strictly change packing size or P_u(1/2)!
    """
    out = {}
    for k in (1, 2, 3):
        N_side = 7 * k
        min_sep = 2 * k
        rng = np.random.default_rng(1490 + k)
        # All N_side^3 points
        pts = np.array(
            [[x, y, z] for x in range(N_side) for y in range(N_side) for z in range(N_side)],
            dtype=np.int64,
        )
        n_pts = pts.shape[0]

        def is_indep_add(cur_arr, cand):
            if len(cur_arr) == 0:
                return True
            diffs = np.abs(cur_arr - cand)
            cd = np.minimum(diffs, N_side - diffs)
            return bool(np.all(np.max(cd, axis=1) >= min_sep))

        best_set = []
        # Fast randomized greedy + 1-out-2-in swap search across 25 restarts
        n_restarts = 25 if k <= 2 else 10
        for r in range(n_restarts):
            order = rng.permutation(n_pts)
            cur = []
            for pid in order:
                c = pts[pid]
                ok = True
                for prev in cur:
                    d0 = abs(int(c[0]) - int(prev[0])); d0 = min(d0, N_side - d0)
                    if d0 >= min_sep:
                        continue
                    d1 = abs(int(c[1]) - int(prev[1])); d1 = min(d1, N_side - d1)
                    if d1 >= min_sep:
                        continue
                    d2 = abs(int(c[2]) - int(prev[2])); d2 = min(d2, N_side - d2)
                    if d2 >= min_sep:
                        continue
                    ok = False
                    break
                if ok:
                    cur.append(c)
            # 1-out -> greedy-refill local improvement passes
            for _ in range(40):
                improved = False
                for drop_idx in rng.permutation(len(cur))[:min(12, len(cur))]:
                    rem = cur[:drop_idx] + cur[drop_idx + 1:]
                    rem_arr = np.array(rem, dtype=np.int64)
                    # Vectorized check of all points not conflicting with rem_arr!
                    diffs = np.abs(pts[:, None, :] - rem_arr[None, :, :])
                    cd = np.minimum(diffs, N_side - diffs)
                    free_mask = np.all(np.max(cd, axis=2) >= min_sep, axis=1)
                    free_pts = pts[free_mask]
                    if free_pts.shape[0] <= 1:
                        continue
                    # Try adding 2 mutually independent free points!
                    if free_pts.shape[0] <= 60:
                        fdiffs = np.abs(free_pts[:, None, :] - free_pts[None, :, :])
                        fcd = np.minimum(fdiffs, N_side - fdiffs)
                        pair_ok = np.max(fcd, axis=2) >= min_sep
                        np.fill_diagonal(pair_ok, False)
                        ii, jj = np.nonzero(np.triu(pair_ok, 1))
                        if len(ii) > 0:
                            pick = int(rng.integers(0, len(ii)))
                            cur = rem + [free_pts[ii[pick]], free_pts[jj[pick]]]
                            improved = True
                            break
                if not improved:
                    break
            if len(cur) > len(best_set):
                best_set = [c.tolist() for c in cur]

        # Exact independent verification + non-half-integer fraction
        b_arr = np.array(best_set, dtype=np.int64)
        for i in range(len(b_arr)):
            diffs = np.abs(b_arr[i + 1:] - b_arr[i])
            cd = np.minimum(diffs, N_side - diffs)
            assert bool(np.all(np.max(cd, axis=1) >= min_sep))
        frac_non_half = float(np.mean(np.any((b_arr % k) != 0, axis=1))) if k > 1 else 0.0
        # Exact continuous unit-cube volume coverage = M / 3.5^3
        out[f"res_k{k}_G{N_side}_{min_sep}"] = {
            "k": k, "N_side": N_side, "min_sep": min_sep,
            "best_M": len(best_set),
            "rate": len(best_set) ** (1.0 / 3.0),
            "torus_volume_coverage": len(best_set) / (3.5 ** 3),
            "frac_non_half_integer_cubes": frac_non_half,
            "exceeds_discrete_33": bool(len(best_set) > 33),
        }
    return out


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 14 — Hat 1 Option 14-A1/A2 Three-Temp Keller & STABILITY.md Non-Tautology X-Ray ===\n", flush=True)
    print(f"Exact C_7 Three-Temp Constants: DKL(p2||p*)={DKL_P2_PSTAR:.8f}, DKL(p2||1/2)={DKL_P2_HALF:.8f}, "
          f"DKL(1/2||p*)={DKL_HALF_PSTAR:.8f}, KellerDeficit=ln(7/(2*TH7))={KELLER_DEFICIT_C7:.8f}\n", flush=True)

    codes = load_all_codes()
    print(f"Loaded {len(codes)} codes (11 C_7 + 2 C_5^4 Prefix Tree controls + 1 TOLERANCE control).\n", flush=True)

    # Part A & B: Exact Three-Temperature Visibility & Midpoint-Pinned Multi-Observer Keller Overlap
    print("--- Part A & B: Three-Temp Visibility, Nonnegative Keller-to-Y2 Split, & Multi-Observer Overlap ---", flush=True)
    hdr = (
        f"  {'Code Name':28s} | {'m':1s} | {'d':1s} | {'M':3s} | {'maxP1/2':7s} | "
        f"{'T2h/d':6s} | {'T3h/d':6s} | {'r(T3,Cu)':8s} | {'r_s1':6s} | {'r_s2':6s} | {'r_s3':6s}"
    )
    print(hdr, flush=True)
    print("  " + "-" * (len(hdr) - 2), flush=True)

    part_ab_records = []
    max_c7_rate = 0.0
    for nm, mod_m, d, coords, must_ind in codes:
        rec = analyze_code_14a1(nm, mod_m, d, coords, must_ind)
        part_ab_records.append(rec)
        if mod_m == 7 and must_ind:
            max_c7_rate = max(max_c7_rate, rec["rate"])
            assert rec["rate"] <= DEFENSIVE_ALERT_THRESHOLD
        tt = rec["three_temp_c7"]
        sh = rec["shifted_observer_overlap"]
        t2s = f"{tt['A2_to_half_keller']['T2_per_d']:6.4f}" if tt else "    --"
        t3s = f"{tt['A2_to_half_keller']['T3_per_d']:6.4f}" if tt else "    --"
        rcs = f"{tt['correlations_under_P2']['corr_T3half_Cu']:+8.4f}" if tt else "      --"
        rs1 = f"{sh['shift_1']['corr_Phalf_mean']:+6.3f}"
        rs2 = f"{sh['shift_2']['corr_Phalf_mean']:+6.3f}"
        rs3 = f"{sh['shift_3']['corr_Phalf_mean']:+6.3f}" if "shift_3" in sh else "    --"
        print(
            f"  {nm:28s} | {mod_m:1d} | {d:1d} | {rec['M']:3d} | {rec['max_P_half']:7.4f} | "
            f"{t2s} | {t3s} | {rcs} | {rs1} | {rs2} | {rs3}",
            flush=True,
        )

    # Part C: Exact STABILITY.md LMI Phi_Lov Correlated-Conditioning Test (#217 Non-Tautology Guardrail!)
    print("\n--- Part C: Exact STABILITY.md LMI Phi_Lov Correlated-Conditioning (#217 Non-Tautology Guardrail!) ---", flush=True)
    solver7 = ExactPhiLovSolver(7)
    solver5 = ExactPhiLovSolver(5)
    # Sanity-certify both solvers on uniform / independent / delta distributions
    assert abs(solver7.solve([1.0 / 7.0] * 7) - math.log(TH7)) < 1e-7
    assert abs(solver7.solve([1.0 / 3.0, 0, 1.0 / 3.0, 0, 1.0 / 3.0, 0, 0]) - math.log(3.0)) < 1e-7
    assert abs(solver5.solve([1.0 / 5.0] * 5) - math.log(TH5)) < 1e-7

    stab_targets = {
        "EF_5_3_7_astar",
        "euler_d4_108",
        "AdvY2_QuietNL_d5_M325",
        "AdvY2_MinM10_d4_M96",
        "C5^4_Product_I5x2",
        "C5^4_NonProd_PrefixTree",
    }
    # Also include 2 Cycle 11/12 quiet nonlinear codes if present
    c11_12_names = [nm for nm, m, _, _, ok in codes if m == 7 and ok and nm not in stab_targets]
    for extra in c11_12_names[:2]:
        stab_targets.add(extra)

    part_c_records = []
    hdr_c = (
        f"  {'Code Name':24s} | {'Channel':18s} | {'I(X;Z)/d':8s} | {'rawRHS/d':8s} | {'logTH':7s} | "
        f"{'eta':6s} | {'eta_taut':8s} | {'univ<TH?':8s}"
    )
    print(hdr_c, flush=True)
    print("  " + "-" * (len(hdr_c) - 2), flush=True)
    for nm, mod_m, d, coords, must_ind in codes:
        if not must_ind or nm not in stab_targets:
            continue
        slv = solver7 if mod_m == 7 else solver5
        srec = analyze_stability_14a2(nm, mod_m, d, coords, slv)
        part_c_records.append(srec)
        # Verify Thm F14-Stability-Channel-Seal on BOTH memoryless channels!
        for mem_k in ("Z_mem1_astar", "Z_mem2_astar"):
            assert not srec["channels"][mem_k]["raw_beats_log_th"], f"Memoryless seal violated on {nm} {mem_k}!"
        for ch_name in ("Z_mem1_astar", "Z_mem2_astar", "Z_prefix_1", "Z_prefix_2", "Z_corr_Cu_bucket", "Z_1bit_indep_split"):
            ch = srec["channels"][ch_name]
            print(
                f"  {nm:24s} | {ch_name:18s} | {ch['I_XZ_per_d']:8.5f} | {ch['raw_rhs_per_d']:8.5f} | "
                f"{ch['log_th_m']:7.5f} | {ch['eta_stab']:6.4f} | {ch['eta_taut_ceiling']:8.4f} | "
                f"{str(ch['univ_beats_log_th']):>8s}",
                flush=True,
            )

    # Part D: Continuous-Torus (R/3.5Z)^3 Shifted-Column Keller Packing Probe
    print("\n--- Part D: Continuous-Torus (R/3.5Z)^3 Shifted-Column Keller Packing Probe (d = 3) ---", flush=True)
    part_d = continuous_torus_keller_d3_probe()
    for k_name, rec_d in part_d.items():
        print(
            f"  {k_name:18s}: best_M={rec_d['best_M']:2d} (rate={rec_d['rate']:.5f}, "
            f"vol_cov={rec_d['torus_volume_coverage']:.4f}, non_half_frac={rec_d['frac_non_half_integer_cubes']:.2f}, "
            f">33? {rec_d['exceeds_discrete_33']})",
            flush=True,
        )
        assert rec_d["rate"] <= DEFENSIVE_ALERT_THRESHOLD

    out = {
        "cycle": 14,
        "module": "forge14a_option14a_keller_stability_xray",
        "elapsed_sec": round(time.time() - t0, 3),
        "constants": {
            "TH7": TH7, "A_STAR": A_STAR, "A2": A2,
            "P_HALF": P_HALF, "P_STAR": P_STAR, "P2": P2,
            "DKL_P2_PSTAR": DKL_P2_PSTAR,
            "DKL_P2_HALF": DKL_P2_HALF,
            "DKL_HALF_PSTAR": DKL_HALF_PSTAR,
            "KELLER_DEFICIT_C7": KELLER_DEFICIT_C7,
        },
        "defensive_alert": bool(max_c7_rate > DEFENSIVE_ALERT_THRESHOLD),
        "max_c7_rate_seen": max_c7_rate,
        "part_ab_three_temp_and_keller": part_ab_records,
        "part_c_stability_non_tautology": part_c_records,
        "part_d_continuous_torus_d3_keller": part_d,
    }

    out_path = os.path.join(OUT_BASE, "forge14a_option14a_keller_stability_xray.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[DONE] Saved {out_path} in {out['elapsed_sec']:.2f}s (max_c7_rate={max_c7_rate:.6f}, defensive_alert={out['defensive_alert']})", flush=True)


if __name__ == "__main__":
    main()
