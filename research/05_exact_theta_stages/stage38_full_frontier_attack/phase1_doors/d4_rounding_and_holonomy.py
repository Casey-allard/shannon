#!/usr/bin/env python3
"""
Stage 38 Phase 1 — Door 4 (`Opus Door 7` + `Hist Door 8` Repaired):
Exact Slice-Conditional Rounding of Stage 35's 3-Point Flat Pseudo-Distribution,
All-Axis 7-Loop Domino Holonomy (`Thms P2.1-P2.3`), Maxwell Axial Contact-Stress
Homology (`#718`), F_2 Coboundary Expansion (`OpenAI #177`), and Primal Distance-to-P_mm
Diagnostics (`Opus Door 7b`).

Uses `#725`'s EXACT corrected slice formula:
    G_n^{flat}((c, u) - (c', v)) = r_1^n - H_1(c - c') * H_1^{otimes (n-1)}(u - v)
with H_1(0) = H_1(+-1) = r_1, H_1(+-2) = r_1 - k(2) = -0.327985, H_1(+-3) = r_1 - k(3) = +0.117057.

Strict Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS <= 4, PYTHONDONTWRITEBYTECODE=1,
`/home/callard/shannon/.venv/bin/python -B -W error`, zero writes outside phase1_doors/.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter, deque
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

REPO = Path("/home/callard/shannon")
OUT_JSON = REPO / "research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d4_rounding_and_holonomy_out.json"


# =============================================================================
# 1. EXACT STAGE 35 FLAT KERNEL G_n^{flat} & #725 SLICE ALGEBRA (C_5 AND C_7)
# =============================================================================

def flat_kernel_1d(q: int) -> dict:
    """Exact 1D Lovasz optimal kernel G_1, H_1 = I - G_1 + r_1 J, and eta = H_1 / r_1."""
    theta = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
    r1 = theta / q
    # Exact closed-form 1D Lovasz primal moment on C_q (supported ONLY on Fourier modes k=0, +-(q-1)/2!):
    #   G_1(d) = (cos(pi/q) + cos((q-1)*pi*d/q)) / (1 + cos(pi/q))
    #   Verify: G_1(0) = 1, G_1(+-1) = 0, sum_d G_1(d) = q * cos(pi/q)/(1 + cos(pi/q)) = theta!
    c_pi = math.cos(math.pi / q)
    d_arr = np.arange(q, dtype=np.float64)
    G1 = (c_pi + np.cos((q - 1) * math.pi * d_arr / q)) / (1.0 + c_pi)
    G1[0] = 1.0
    G1[1] = 0.0
    G1[q - 1] = 0.0
    if q == 7:
        alpha = 2.0 * math.cos(math.pi / 7.0)
        assert abs(float(G1[2]) - (alpha - 1.0)) < 1e-12
    elif q == 5:
        assert abs(float(G1[2]) - (math.sqrt(5.0) - 1.0) / 2.0) < 1e-12

    H1 = r1 - G1
    H1[0] = r1  # since H_1 = I - G_1 + r_1 J has (1 - 1 + r_1) = r_1 at 0!
    eta = H1 / r1
    # Verify exact identities: sum(H1) == 1, sum(G1) == theta, hat{G1}(stop) == 0
    assert abs(float(np.sum(G1)) - theta) < 1e-12
    assert abs(float(np.sum(H1)) - 1.0) < 1e-12
    c_star = float(1.0 - np.min(eta))
    l2_factor = float(np.sum(eta ** 2))
    g_ac = float((q - theta) / 2.0)  # Stage 35 g(C_q) = (q - theta)/2
    return {
        "q": q,
        "theta": theta,
        "r1": r1,
        "G1": G1,
        "H1": H1,
        "eta": eta,
        "c_star": c_star,
        "lam_stage35": 1.0 / c_star,
        "g_ac": g_ac,
        "eta_l2_base": l2_factor,
        "eta_l2_ratio": l2_factor / q,
        "s1_n2_boost": float(1.0 - eta[2]),
        "s1_n3_boost": float(1.0 - eta[3]) if q == 7 else 0.0,
        "s1_n2_over_n3_flat": float((1.0 - eta[2]) / (1.0 - eta[3])) if q == 7 else None,
    }


def eval_eta_tensor(diffs: np.ndarray, eta: np.ndarray) -> np.ndarray:
    """Evaluate eta^{otimes n}(u) for array diffs of shape (..., n) in Z_q^n."""
    vals = eta[diffs]
    return np.prod(vals, axis=-1)


def exact_slice_formula_check(q: int, n: int = 3) -> dict:
    """Verify #725 exact slice formula G_n^{flat}((c,u)-(c',v)) = r1^n - H1(c-c')*H1^{otimes(n-1)}(u-v)."""
    fk = flat_kernel_1d(q)
    r1, H1, eta = fk["r1"], fk["H1"], fk["eta"]
    # Enumerate all Z_q^n
    pts = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int8)
    # Direct G_n^{flat}
    h_full = np.prod(H1[pts], axis=1)
    g_direct = (r1 ** n) - h_full
    g_direct[0] += 1.0  # diagonal I term
    # Slice formula: split coord 0 vs coords 1..n-1
    c0 = pts[:, 0]
    u_rest = pts[:, 1:]
    g_slice = (r1 ** n) - H1[c0] * np.prod(H1[u_rest], axis=1)
    g_slice[0] += 1.0
    max_err = float(np.max(np.abs(g_direct - g_slice)))
    assert max_err < 1e-14

    # Check non-constancy on c0 = 2 and c0 = 3!
    slice_stats = {}
    for c in range(q // 2 + 1):
        mask = (c0 == c)
        vals = g_slice[mask]
        if c == 0:
            vals_off = vals[1:]
        else:
            vals_off = vals
        slice_stats[f"dist_{c}"] = {
            "H1_c": round(float(H1[c]), 8),
            "eta_c": round(float(eta[c]), 8),
            "min_G_over_r1n": round(float(np.min(vals_off) / (r1 ** n)), 8),
            "max_G_over_r1n": round(float(np.max(vals_off) / (r1 ** n)), 8),
            "std_G_over_r1n": round(float(np.std(vals_off) / (r1 ** n)), 8),
        }
    return {"q": q, "n": n, "max_slice_formula_err": max_err, "slice_stats": slice_stats}


# =============================================================================
# 2. PILLAR 4A: EXACT SEQUENTIAL & SLICE ROUNDING OF 3-PT FLAT PSEUDO-DIST (c)
# =============================================================================

def cyclic_adj_mask(verts: np.ndarray, q: int) -> np.ndarray:
    """Boolean adjacency matrix (including self) of C_q^{boxtimes n} on given vertices."""
    # verts: (V, n)
    diff = np.abs(verts[:, None, :] - verts[None, :, :])
    cd = np.minimum(diff, q - diff)
    return np.all(cd <= 1, axis=-1)


def run_gibbs_flat_rounding(q: int, n: int, betas: list[float], n_trials: int = 80, seed: int = 3804) -> dict:
    """
    Vertex-sequential Gibbs-flat conditional rounding driven by Stage 35's 3-pt flat moments:
      P(v_{t+1} = a | S_t) proportional to prod_{v in S_t} (1 - eta^{otimes n}(a - v))^beta
    on surviving non-neighborhood of S_t.
    For beta=0: uniform random greedy IS (baseline).
    For beta=1: exact Stage 35 Gibbs-flat product conditional law (exact on y_1, y_2, y_3!).
    For beta=inf: deterministic argmax of prod_{v in S_t} tilde{G}_n(a - v) (zero-T MAP rounding).
    Also tests EXACT slice-conditional coordinate lifting (d = 1 -> 2 -> ... -> n)!
    """
    fk = flat_kernel_1d(q)
    eta = fk["eta"]
    theta = fk["theta"]
    V = q ** n
    pts = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int8)
    # Precompute tilde{G}_n(u) = 1 - eta^{otimes n}(u) on all V shift vectors u
    eta_vec = np.prod(eta[pts], axis=1)
    g_tilde_vec = 1.0 - eta_vec
    # Edge mask from origin
    cd0 = np.minimum(pts, q - pts)
    is_edge0 = np.all(cd0 <= 1, axis=1)
    g_tilde_vec[is_edge0] = 0.0
    assert float(np.min(g_tilde_vec[~is_edge0])) > 0.0

    # Precompute base-q index conversion for fast O(V) difference lookup!
    pow_q = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int32)
    # Table of difference indices: for V <= 2401 this is instant!
    # To save RAM for 7^4=2401, compute difference vector on the fly per step using modular arithmetic!
    rng = np.random.default_rng(seed + 100 * q + n)

    beta_results = {}
    for beta in betas:
        sizes = []
        # For beta = inf (deterministic MAP with tie-breaking), run 30 trials
        trials = min(n_trials, 40) if math.isinf(beta) else n_trials
        for _ in range(trials):
            alive = np.ones(V, dtype=bool)
            log_w = np.zeros(V, dtype=np.float64)
            chosen = []
            # Start at origin (by vertex-transitivity!)
            cur = 0
            while True:
                chosen.append(cur)
                # Diff = (pts - pts[cur]) mod q
                diff = (pts - pts[cur]) % q
                d_idx = diff @ pow_q
                # Kill closed neighborhood
                alive &= ~is_edge0[d_idx]
                if not np.any(alive):
                    break
                # Update log weights with exact Gibbs-flat factor tilde{G}_n(a - cur)
                if beta != 0.0:
                    alive_idx = np.flatnonzero(alive)
                    gt = g_tilde_vec[d_idx[alive_idx]]
                    log_w[alive_idx] += np.log(gt)
                # Sample next vertex
                alive_idx = np.flatnonzero(alive)
                if math.isinf(beta):
                    lw = log_w[alive_idx]
                    mx = float(np.max(lw))
                    top = alive_idx[lw >= mx - 1e-12]
                    cur = int(top[rng.integers(len(top))])
                elif beta == 0.0:
                    cur = int(alive_idx[rng.integers(len(alive_idx))])
                else:
                    lw = beta * log_w[alive_idx]
                    lw -= float(np.max(lw))
                    probs = np.exp(lw)
                    probs /= float(np.sum(probs))
                    cur = int(rng.choice(alive_idx, p=probs))
            # Verify 0 edges
            if len(chosen) > 1:
                c_pts = pts[chosen]
                cd = np.abs(c_pts[:, None, :] - c_pts[None, :, :])
                cd = np.minimum(cd, q - cd)
                adj = np.all(cd <= 1, axis=-1)
                np.fill_diagonal(adj, False)
                assert not np.any(adj), "FATAL: rounded set has an edge!"
            sizes.append(len(chosen))
        mean_sz = float(np.mean(sizes))
        max_sz = int(np.max(sizes))
        beta_key = "inf_MAP" if math.isinf(beta) else f"beta_{beta:g}"
        beta_results[beta_key] = {
            "mean_size": round(mean_sz, 4),
            "std_size": round(float(np.std(sizes)), 4),
            "max_size": max_sz,
            "mean_rate": round(mean_sz ** (1.0 / n), 6),
            "max_rate": round(max_sz ** (1.0 / n), 6),
            "mean_frac_theta": round(mean_sz / (theta ** n), 6),
            "max_frac_theta": round(max_sz / (theta ** n), 6),
        }

    # ALSO test exact 1-step Gibbs-flat survival / conditional entropy at t=1 and t=2
    # Exact check: at t=1 (given v_1=0), what fraction of tilde{G}_n mass lies on peak shell vs bulk?
    non_edge_gt = g_tilde_vec[~is_edge0]
    peak_val = float(np.max(non_edge_gt))
    n_peak = int(np.sum(non_edge_gt >= peak_val - 1e-12))
    bulk_rms_dev = float(np.sqrt(np.mean((non_edge_gt - 1.0) ** 2)))
    # Exact analytic L2 dev formula: sqrt((eta_l2_base^n - 3^n) / (q^n - 3^n))
    analytic_rms = math.sqrt((fk["eta_l2_base"] ** n - 3 ** n) / (q ** n - 3 ** n))
    assert abs(bulk_rms_dev - analytic_rms) < 1e-12

    return {
        "q": q,
        "n": n,
        "V": V,
        "theta_n": round(theta ** n, 6),
        "peak_gt": round(peak_val, 8),
        "n_peak_sites": n_peak,
        "bulk_rms_dev_from_1": round(bulk_rms_dev, 8),
        "analytic_rms_base": round(math.sqrt(fk["eta_l2_ratio"]), 8),
        "rounding_modes": beta_results,
    }


def run_slice_sequential_rounding(q: int, n_max: int, n_trials: int = 40, seed: int = 3814) -> dict:
    """
    Coordinate/slice-sequential rounding driven by #725's exact slice formula:
    Starting from optimal d=1 code (or building slice-by-slice from d-1 to d),
    at step d we have q slices I_0, ..., I_{q-1} in C_q^{boxtimes(d-1)} and score each
    candidate vertex (c, u) by exact #725 Gibbs-flat slice interaction:
      prod_{(c', v) in S} (1 - eta(c-c') * eta^{otimes(d-1)}(u - v)).
    Also tests exact 'slice-by-slice' ordering: fill I_0 completely (an IS in C_q^{d-1}),
    then I_1 (non-adjacent to I_0), then I_2 (attracted to I_0 by +69.2% on C_7 / +38.2% on C_5,
    disjoint from N[I_1]), ..., up to I_{q-1}!
    """
    fk = flat_kernel_1d(q)
    eta = fk["eta"]
    theta = fk["theta"]
    rng = np.random.default_rng(seed + 50 * q)
    out = {}
    for n in range(2, n_max + 1):
        V = q ** n
        V_sub = q ** (n - 1)
        pts_sub = np.array(list(itertools.product(range(q), repeat=n - 1)), dtype=np.int8)
        pow_sub = np.array([q ** (n - 2 - j) for j in range(n - 1)], dtype=np.int32)
        eta_sub = np.prod(eta[pts_sub], axis=1)
        cd_sub = np.minimum(pts_sub, q - pts_sub)
        edge_sub = np.all(cd_sub <= 1, axis=1)

        # Slice-by-slice MAP rounding (beta=inf) vs beta=1 Gibbs-flat slice-by-slice:
        for mode in ("slice_MAP", "slice_beta1"):
            sizes = []
            slice_imbalances = []
            for _ in range(n_trials):
                slices = [[] for _ in range(q)]
                # Choose slice order 0, 1, ..., q-1 sequentially, picking vertices inside slice c
                # biased by exact #725 formula!
                # Track for each slice c which u in Z_q^{n-1} are still alive, plus log_w[c, u].
                alive = np.ones((q, V_sub), dtype=bool)
                log_w = np.zeros((q, V_sub), dtype=np.float64)
                # Seed slice 0 with origin
                def add_point(c0: int, u0: int):
                    slices[c0].append(u0)
                    diff_u = (pts_sub - pts_sub[u0]) % q
                    d_u = diff_u @ pow_sub
                    e_mask = edge_sub[d_u]
                    eta_u = eta_sub[d_u]
                    for c1 in range(q):
                        dc = min((c1 - c0) % q, (c0 - c1) % q)
                        if dc <= 1:
                            alive[c1] &= ~e_mask
                        # Update log weights for ALL alive vertices in slice c1 via exact #725!
                        al = np.flatnonzero(alive[c1])
                        if len(al) > 0:
                            gt = 1.0 - eta[dc] * eta_u[al]
                            log_w[c1, al] += np.log(np.maximum(gt, 1e-15))

                add_point(0, 0)
                # Round-robin across slices (0, 2, 4, ..., 1, 3, ... OR cyclic 0, 1, ..., q-1):
                # Use balanced cyclic selection: always pick next point from the SMALLEST non-empty-alive slice
                # (respecting exact uniform slice balance of real optimal codes!).
                while np.any(alive):
                    # Find slices with alive vertices
                    cand_c = [c for c in range(q) if np.any(alive[c])]
                    # Pick slice with fewest chosen points so far (breaks ties randomly)
                    min_len = min(len(slices[c]) for c in cand_c)
                    min_cs = [c for c in cand_c if len(slices[c]) == min_len]
                    c_pick = int(min_cs[rng.integers(len(min_cs))])
                    al = np.flatnonzero(alive[c_pick])
                    if mode == "slice_MAP":
                        lw = log_w[c_pick, al]
                        mx = float(np.max(lw))
                        top = al[lw >= mx - 1e-12]
                        u_pick = int(top[rng.integers(len(top))])
                    else:
                        lw = log_w[c_pick, al]
                        lw = lw - float(np.max(lw))
                        p = np.exp(lw)
                        p /= float(np.sum(p))
                        u_pick = int(rng.choice(al, p=p))
                    add_point(c_pick, u_pick)

                total = sum(len(s) for s in slices)
                sizes.append(total)
                slice_imbalances.append(max(len(s) for s in slices) - min(len(s) for s in slices))
            out[f"C{q}^{n}_{mode}"] = {
                "mean_size": round(float(np.mean(sizes)), 4),
                "max_size": int(np.max(sizes)),
                "mean_rate": round(float(np.mean(sizes)) ** (1.0 / n), 6),
                "max_rate": round(int(np.max(sizes)) ** (1.0 / n), 6),
                "max_frac_theta": round(int(np.max(sizes)) / (theta ** n), 6),
                "mean_slice_imbalance": round(float(np.mean(slice_imbalances)), 3),
            }
    return out


# =============================================================================
# 3. WITNESS LOADER & INDEPENDENT 0-EDGE VERIFIER
# =============================================================================

def load_code_words(path: Path, d: int, q: int = 7) -> np.ndarray:
    """Load integer codeword matrix (M, d) in Z_q^d and verify 100% 0-edge independence."""
    if path.suffix == ".txt":
        rows = []
        for line in path.read_text().splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = [int(x) for x in s.replace(",", " ").split()]
            if len(parts) == d:
                rows.append(parts)
        arr = np.array(rows, dtype=np.int8) % q
    else:
        data = json.loads(path.read_text())
        raw = None
        for key in ("words", "vertices", "points", "code", "best_code", "independent_set", "verts", "witness", "elements"):
            if key in data and isinstance(data[key], list) and len(data[key]) > 0:
                raw = data[key]
                break
        if raw is None:
            for v in data.values():
                if isinstance(v, dict):
                    for key in ("words", "vertices", "points", "code", "best_code", "independent_set", "verts", "elements"):
                        if key in v and isinstance(v[key], list) and len(v[key]) > 0:
                            raw = v[key]
                            break
                if raw is not None:
                    break
        assert raw is not None, f"Could not locate words in {path}"
        if isinstance(raw[0], int):
            v = np.array(raw, dtype=np.int64)
            arr = np.zeros((len(v), d), dtype=np.int8)
            for j in range(d):
                arr[:, j] = (v // (q ** j)) % q
        else:
            arr = np.array(raw, dtype=np.int8) % q

    # Deduplicate & verify 0 edges!
    uniq = np.unique(arr, axis=0)
    assert len(uniq) == len(arr), f"Duplicate words in {path}: {len(arr)} vs {len(uniq)}"
    # Pairwise 0-edge check (blockwise for M <= 4000, < 0.05s!)
    M = len(arr)
    for i in range(M):
        if i + 1 >= M:
            break
        diff = np.abs(arr[i + 1:] - arr[i])
        cd = np.minimum(diff, q - diff)
        if np.any(np.all(cd <= 1, axis=1)):
            raise AssertionError(f"Edge detected in {path} at row {i}!")
    return arr


# =============================================================================
# 4. PILLAR 4B & 4C: 7-LOOP DOMINO HOLONOMY, MAXWELL CONTACT-STRESS HOMOLOGY,
#    F_2 COBOUNDARY EXPANSION (#177), & EXACT DISTANCE-TO-P_mm (DOOR 7b)
# =============================================================================

def analyze_code_holonomy_and_pmm(name: str, words: np.ndarray, q: int = 7, alpha_prev: int | None = None) -> dict:
    """
    Comprehensive Door 4 structural tomography on a verified real code C subset C_q^{boxtimes d}:
      1. Exact Distance-to-P_mm & w_1^{otimes d} (Opus Door 7b):
         - Empirical pair distribution P_C(u), exact L2 & KL distance to P_mm = G_d^{flat}/q^d
           and to w_1^{otimes d}/q^d!
      2. Exact s=1 single-separator partner web (N_2 vs N_3) compared against G_d^{flat}'s 2.246980!
      3. Exact Stage 27 Thms P2.1-P2.3 All-Axis 7-Loop Domino Holonomy:
         - For every axis j: exact slice counts |C_r^{(j)}|, adjacent pairs |U_r^{(j)}|,
           section imbalance, d_n = q - 2 M / alpha_prev (when alpha_prev known),
           AND exact Sinkhorn-balanced legal 7-loop Hall transition matrix K_j (for |U_r| <= 400!)
           computing exact lambda_min(K_{j,sym}) and routing energy Gamma(K_j) vs -0.270669!
      4. Exact Maxwell Axial Contact-Stress Homology (`#718`):
         - Directed kissing-contact graph on C (edge iff s=1 AND d_q = 2, i.e. exact L_inf = 1.0 contact!)
         - Computes exact Betti number beta_1 = |E| - |V| + c, girth (shortest cycle length!),
           and shortest NON-CONTRACTIBLE homology cycle in H_1(T_{q/2}^d; Z) (nonzero winding vector!)!
      5. Exact F_2 Coboundary Expansion (`OpenAI #177`) on the s=1 contact-2-skeleton / domino cochain!
    """
    M, d = words.shape
    fk = flat_kernel_1d(q)
    r1, H1, eta, theta = fk["r1"], fk["H1"], fk["eta"], fk["theta"]

    # --- 1. Exact empirical pair distribution P_C(u) via fast hash/bincount ---
    # Compute exact pair differences (M x M) in chunks to stay memory-light!
    pow_q = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    # Count exact frequencies of difference vectors u != 0 and s=1 partner stats!
    n2_deg = np.zeros(M, dtype=np.int32)
    n3_deg = np.zeros(M, dtype=np.int32)
    n2_edges = []  # (i, j, axis, signed_step in {+2,-2}) for Maxwell contact-stress homology!

    # Also compute exact inner products <P_C, P_C>, <P_C, P_mm>, <P_C, w1^{otimes d}>, KL(P_C || P_mm)!
    # Notice: P_C(u) = count(u) / M^2.
    # For d <= 7, q^d <= 823,543! We can use a dense int64 count array of size q^d (<= 6.5 MB)!
    V = q ** d
    diff_counts = np.zeros(V, dtype=np.int64)
    diff_counts[0] = M  # diagonal x == y

    for i in range(M):
        if i + 1 >= M:
            break
        delta = (words[i + 1:] - words[i]) % q  # (M-1-i, d)
        cd = np.minimum(delta, q - delta)
        # s(x, y) = #{j : cd_j >= 2}
        s_cnt = np.sum(cd >= 2, axis=1)
        # Exact s=1 partners
        s1_idx = np.flatnonzero(s_cnt == 1)
        for loc in s1_idx:
            j = i + 1 + int(loc)
            ax = int(np.argmax(cd[loc]))
            step = int(delta[loc, ax])
            dval = int(cd[loc, ax])
            if dval == 2:
                n2_deg[i] += 1
                n2_deg[j] += 1
                # Signed step in {-2, +2}
                s_step = 2 if step == 2 else -2
                n2_edges.append((i, j, ax, s_step))
            elif dval == 3:
                n3_deg[i] += 1
                n3_deg[j] += 1
        # Accumulate exact difference histogram (both +delta and -delta)
        idx_pos = delta @ pow_q
        idx_neg = ((q - delta) % q) @ pow_q
        np.add.at(diff_counts, idx_pos, 1)
        np.add.at(diff_counts, idx_neg, 1)

    assert int(np.sum(diff_counts)) == M * M

    # Build exact P_mm = G_d^{flat} / (q^d * r_1^d) = G_d^{flat} / theta^d (sum = 1!)
    # Wait: normalize P_mm as a PROBABILITY distribution on Z_q^d:
    #   sum_{u} G_d^{flat}(u) = q^d * r_1^d + 1 - (sum H_1)^d = theta^d + 1 - 1 = theta^d!
    #   And G_d^{flat}(0) = r_1^d + 1 - r_1^d = 1!
    #   Wait: on u=0, P_mm(0) = 1 / theta^d, whereas P_C(0) = 1 / M!
    #   For OFF-DIAGONAL pair distribution (conditioned on x != y, summing to 1):
    #     P_C^{off}(u) = count(u) / (M(M-1)),  P_mm^{off}(u) = G_d^{flat}(u) / (theta^d - 1)!
    # Compute BOTH full and off-diagonal KL & L2!
    nz_idx = np.flatnonzero(diff_counts)
    nz_cnt = diff_counts[nz_idx].astype(np.float64)
    # Decode nz_idx back to coordinates
    coords_nz = np.zeros((len(nz_idx), d), dtype=np.int8)
    tmp = nz_idx.copy()
    for j in range(d - 1, -1, -1):
        coords_nz[:, j] = tmp % q
        tmp //= q

    # Evaluate exact G_d^{flat}(u) and w_1^{otimes d}(u) on ALL nonzero-count u!
    h_nz = np.prod(H1[coords_nz], axis=1)
    g_flat_nz = (r1 ** d) - h_nz
    g_flat_nz[0] += 1.0  # idx 0 is origin
    assert nz_idx[0] == 0
    w1_nz = np.prod(fk["G1"][coords_nz], axis=1)

    p_c = nz_cnt / float(M * M)
    p_mm_nz = g_flat_nz / (theta ** d)
    p_w1_nz = w1_nz / (theta ** d)

    # Exact KL(P_C || P_mm) = sum_{u: P_C(u)>0} P_C(u) log(P_C(u) / P_mm(u))
    kl_pmm = float(np.sum(p_c * np.log(p_c / p_mm_nz)))
    # Note: w_1^{otimes d}(u) can be 0 on non-edges with some coord = +-1!
    w1_zero_mass = float(np.sum(p_c[p_w1_nz <= 1e-15]))
    # Exact L2^2(P_C, P_mm) = ||P_C||_2^2 - 2 <P_C, P_mm> + ||P_mm||_2^2
    # Analytic ||G_d^{flat}||_2^2 = sum_u (r1^d + delta_0 - H1^d)^2:
    #   = q^d r1^{2d} + 1 + (sum H1^2)^d + 2 r1^d - 2 r1^d (sum H1)^d - 2 H1(0)^d
    #   = theta^d r1^d + 1 + (sum H1^2)^d - 2 r1^d   (since sum H1 = 1 and H1(0)^d = r1^d!)
    h1_sq_sum = float(np.sum(H1 ** 2))
    g_flat_l2_sq = (theta ** d) * (r1 ** d) + 1.0 + (h1_sq_sum ** d) - 2.0 * (r1 ** d)
    pmm_l2_sq = g_flat_l2_sq / (theta ** (2 * d))
    pc_l2_sq = float(np.sum(p_c ** 2))
    pc_dot_pmm = float(np.sum(p_c * p_mm_nz))
    l2_dist_sq = max(0.0, pc_l2_sq - 2.0 * pc_dot_pmm + pmm_l2_sq)
    # Normalized L2 ratio: q^d * ||P_C - P_mm||_2^2 (and per-coord exponent!)
    # Compare against ||P_mm||_2^2: relative L2 error = sqrt(l2_dist_sq / pmm_l2_sq)
    rel_l2 = math.sqrt(l2_dist_sq / pmm_l2_sq)
    # Effective support ratio: exp(H(P_C)) / theta^d (entropy of pair-difference distribution!)
    ent_pc = float(-np.sum(p_c * np.log(p_c)))
    # Exact H(P_mm) for d <= 5 (or approximation via sampling/formula):
    # Wait: for off-diagonal P_mm^{off}, P_mm ~ 1/q^d almost everywhere, so H(P_mm)/d -> log(q)!
    diff_support_frac = len(nz_idx) / float(V - 3 ** d + 1)

    # Exact s=1 ratio vs P_mm prediction
    mean_n2 = float(np.mean(n2_deg))
    mean_n3 = float(np.mean(n3_deg))
    s1_total_min = int(np.min(n2_deg + n3_deg))
    n2_over_n3 = round(mean_n2 / mean_n3, 6) if mean_n3 > 0 else None

    # --- 2. Stage 27 Thms P2.1-P2.3 All-Axis Slice & 7-Loop Domino Holonomy ---
    axis_slice_stats = []
    worst_imbalance = 0.0
    max_u_size = 0
    for j in range(d):
        cnts = [int(np.sum(words[:, j] == r)) for r in range(q)]
        u_cnts = [cnts[r] + cnts[(r + 1) % q] for r in range(q)]
        max_u = max(u_cnts)
        max_u_size = max(max_u_size, max_u)
        imb = (max(cnts) - min(cnts)) / float(M / q)
        worst_imbalance = max(worst_imbalance, imb)
        axis_slice_stats.append({
            "axis": j,
            "slice_counts": cnts,
            "adj_pair_counts": u_cnts,
            "max_adj_pair": max_u,
            "rel_imbalance": round(imb, 6),
        })

    # Effective d_n = q - 2 * M / alpha_prev (using known alpha_prev or max_u_size as lower proxy)
    a_ref = alpha_prev if alpha_prev is not None else max_u_size
    d_n_val = q - 2.0 * M / float(a_ref)

    # Compute exact legal 7-loop Sinkhorn Hall kernel K_j & lambda_min(K_{j,sym}) for M <= 400!
    hall_holonomy = None
    if M <= 400:
        ax_lmins = []
        ax_gammas = []
        ax_comm_gaps = []
        K_list = []
        for j in range(d):
            # Build adjacent-layer sets U_r = C_r union C_{r+1} (all valid IS in C_q^{d-1}), padded to a = a_ref!
            layers = []
            for r in range(q):
                mask = (words[:, j] == r) | (words[:, j] == (r + 1) % q)
                sub = np.delete(words[mask], j, axis=1)  # (|U_r|, d-1)
                layers.append(sub)
            # For each r -> r+1, build legal transition matrix T_r of size (a_ref x a_ref):
            # Shared real vertices (in C_{r+1}) MUST map to themselves (fixed points)!
            # Remaining real vertices in C_r map legally to any confusable vertex in C_{r+2} OR to any dummy!
            # Dummies map legally to any remaining vertex in C_{r+2} or any dummy!
            # Wait: compute Sinkhorn-balanced doubly-stochastic legal matrix T_r (maximum-entropy legal Hall mixture!)
            a = max(a_ref, max(len(L) for L in layers))
            T_prod = np.eye(a, dtype=np.float64)
            # To track indices cleanly, sort each layer U_r so its first |C_r| entries are C_r and next |C_{r+1}| are C_{r+1}!
            C_slices = [np.delete(words[words[:, j] == r], j, axis=1) for r in range(q)]
            # Layer r = [C_r, C_{r+1}, dummies(a - |C_r| - |C_{r+1}|)]
            for r in range(q):
                Cr = C_slices[r]
                Cr1 = C_slices[(r + 1) % q]
                Cr2 = C_slices[(r + 2) % q]
                n0, n1, n2 = len(Cr), len(Cr1), len(Cr2)
                # Legal support matrix A_leg (a x a) from Layer r = [C_r | C_{r+1} | dum_r]
                # to Layer r+1 = [C_{r+1} | C_{r+2} | dum_{r+1}]:
                A_leg = np.zeros((a, a), dtype=np.float64)
                # 1. Fixed shared block C_{r+1}: rows [n0 : n0+n1] -> cols [0 : n1] is IDENTITY!
                for k in range(n1):
                    A_leg[n0 + k, k] = 1.0
                # 2. Remaining rows: C_r ([0:n0]) and dum_r ([n0+n1:a])
                #    Remaining cols: C_{r+2} ([n1:n1+n2]) and dum_{r+1} ([n1+n2:a])
                #    Between C_r and C_{r+2}: legal iff confusable in C_q^{d-1} (including equal)!
                if n0 > 0 and n2 > 0:
                    diff_sub = np.abs(Cr[:, None, :] - Cr2[None, :, :])
                    cd_sub = np.minimum(diff_sub, q - diff_sub)
                    conf = np.all(cd_sub <= 1, axis=-1).astype(np.float64)
                    A_leg[:n0, n1:n1 + n2] = conf
                #    Dummies in Layer r -> any remaining col in Layer r+1; C_r -> any dummy in Layer r+1
                A_leg[:n0, n1 + n2:] = 1.0
                A_leg[n0 + n1:, n1:] = 1.0
                # Sinkhorn-Knopp scaling on the free subblock (rows rem_r, cols rem_c) to exact doubly stochastic!
                rem_r = list(range(0, n0)) + list(range(n0 + n1, a))
                rem_c = list(range(n1, a))
                subA = A_leg[np.ix_(rem_r, rem_c)].copy()
                # Check if perfect matching exists (Hall guarantee!) via linear_sum_assignment
                cost = np.where(subA > 0.5, 0.0, 1e6)
                rr, cc = linear_sum_assignment(cost)
                assert float(cost[rr, cc].sum()) < 1.0, f"Hall matching failed on {name} ax {j} layer {r}!"
                # Sinkhorn iterations (preserve exact zero support!)
                S = subA.copy()
                for _ in range(120):
                    rs = S.sum(axis=1, keepdims=True)
                    S /= np.maximum(rs, 1e-15)
                    cs = S.sum(axis=0, keepdims=True)
                    S /= np.maximum(cs, 1e-15)
                T_r = np.zeros((a, a), dtype=np.float64)
                for k in range(n1):
                    T_r[n0 + k, k] = 1.0
                T_r[np.ix_(rem_r, rem_c)] = S
                T_prod = T_prod @ T_r
            # Symmetrized 7-loop operator K_sym = (K + K^T)/2
            K_sym = 0.5 * (T_prod + T_prod.T)
            eigs = np.linalg.eigvalsh(K_sym)
            lmin = float(eigs[0])
            # Exact domino-end cochain sigma_dom on Layer 0 = [C_0 (-1) | C_1 (+1) | dum (0)]
            sig = np.zeros(a, dtype=np.float64)
            sig[:len(C_slices[0])] = -1.0
            sig[len(C_slices[0]):len(C_slices[0]) + len(C_slices[1])] = +1.0
            # Real-end alternation fraction (1/2 - (1/(2*real)) * sig^T K sig)
            n_real0 = len(C_slices[0]) + len(C_slices[1])
            dom_alt = 0.5 - 0.5 * float(sig @ T_prod @ sig) / max(1, n_real0)
            gamma_lb = 0.5 * (1.0 + lmin)
            ax_lmins.append(lmin)
            ax_gammas.append(gamma_lb)
            K_list.append((lmin, gamma_lb, dom_alt))
        hall_holonomy = {
            "a_pad": int(a),
            "min_axis_lambda_min": round(min(ax_lmins), 6),
            "max_axis_lambda_min": round(max(ax_lmins), 6),
            "mean_axis_lambda_min": round(float(np.mean(ax_lmins)), 6),
            "max_axis_gamma_spectral_lb": round(max(ax_gammas), 6),
            "mean_domino_alternation": round(float(np.mean([x[2] for x in K_list])), 6),
            "threshold_theta7_lmin": round(13.0 - 4.0 * theta, 6) if q == 7 else round(9.0 - 4.0 * theta, 6),
            "beats_theta7_lmin_threshold": bool(max(ax_lmins) > (13.0 - 4.0 * theta)) if q == 7 else None,
        }

    # --- 3. Maxwell Axial Contact-Stress Homology (`#718`) on T_{q/2}^d ---
    # Graph G_contact = (C, E_{s=1, d_q=2}) where each edge carries a signed displacement vector
    # w(e) = (+-1) * e_{ax} in Z^d (since a step of +-2 mod q on T_{q/2}^d equals +-1.0 unit cube face contact!)
    # Wait: a cycle in G_contact has exact torus winding vector W = sum(delta_raw) / q in Z^d!
    # Specifically, along each edge (i -> j) with exact coordinate difference delta_k in {-(q-1)/2 .. +(q-1)/2},
    # note: if d_q(x_k, y_k) <= 1 (i.e. delta_k in {-1, 0, +1}) for k != ax, and delta_{ax} = +-2,
    # then a closed cycle in C has sum(delta) == 0 (mod q), so W = sum(delta) / q in Z^d is an EXACT INTEGER
    # HOMOLOGY CLASS in H_1(T_{q/2}^d; Z)!
    # A cycle is NON-CONTRACTIBLE on T_{q/2}^d iff W != 0!
    adj_c = [[] for _ in range(M)]
    for idx_e, (u, v, ax, s_step) in enumerate(n2_edges):
        # Exact centered difference vector in {-(q//2) .. +(q//2)}^d
        raw_d = (words[v].astype(np.int16) - words[u].astype(np.int16)) % q
        raw_d = np.where(raw_d > q // 2, raw_d - q, raw_d)
        t_d = tuple(int(x) for x in raw_d)
        t_neg = tuple(-int(x) for x in raw_d)
        adj_c[u].append((v, t_d))
        adj_c[v].append((u, t_neg))

    # Connected components & Betti number beta_1
    vis = np.zeros(M, dtype=bool)
    n_comp = 0
    for start in range(M):
        if not vis[start]:
            n_comp += 1
            dq = deque([start])
            vis[start] = True
            while dq:
                cur = dq.popleft()
                for nxt, _ in adj_c[cur]:
                    if not vis[nxt]:
                        vis[nxt] = True
                        dq.append(nxt)
    n_edges_c = len(n2_edges)
    beta_1 = n_edges_c - M + n_comp

    # Exact shortest contractible vs NON-CONTRACTIBLE (winding != 0 in H_1(T_{q/2}^d; Z)) cycle length!
    # Sample up to 120 starting vertices (ALL M for M <= 120!) using BFS with cumulative Z^d displacement
    # Wait: even better, BFS tracks shortest path AND first nonzero winding cycle!
    sample_starts = list(range(M)) if M <= 150 else list(np.linspace(0, M - 1, 120, dtype=int))
    min_girth = 999
    min_noncontractible_len = 999
    min_winding_l1 = 999
    zero_tuple = tuple([0] * d)
    for st in sample_starts:
        # BFS keeping (node, depth, displacement_tuple)
        # Keep first-visit displacement per node; any later visit with different displacement gives a non-contractible cycle!
        dist_map = {st: (0, zero_tuple)}
        dq = deque([(st, 0, zero_tuple)])
        while dq:
            cur, dep, disp = dq.popleft()
            if dep * 2 >= min(min_girth, min_noncontractible_len) and min_noncontractible_len < 999:
                break
            if dep >= 6:
                continue
            for nxt, step_v in adj_c[cur]:
                ndisp = tuple(disp[k] + step_v[k] for k in range(d))
                if nxt not in dist_map:
                    dist_map[nxt] = (dep + 1, ndisp)
                    dq.append((nxt, dep + 1, ndisp))
                else:
                    odep, odisp = dist_map[nxt]
                    # Check cycle length (ignoring immediate backtrack dep+1 == odep+2 when ndisp == odisp)
                    cyc_len = dep + 1 + odep
                    w_diff = tuple(ndisp[k] - odisp[k] for k in range(d))
                    if w_diff != zero_tuple:
                        if cyc_len < min_noncontractible_len:
                            min_noncontractible_len = cyc_len
                            min_winding_l1 = sum(abs(x) // q for x in w_diff)
                    elif cyc_len >= 3 and (dep + 1 > odep or (dep + 1 == odep and cur != nxt)):
                        # True contractible cycle (note: could still be backtrack if nxt was parent; check edge!)
                        pass
        # Also exact triangle check for contractible girth=3
        if min_girth > 3:
            nbrs = {nxt for nxt, _ in adj_c[st]}
            for nxt, _ in adj_c[st]:
                for nxt2, _ in adj_c[nxt]:
                    if nxt2 in nbrs:
                        min_girth = 3
                        break
                if min_girth == 3:
                    break

    # --- 4. Exact F_2 Coboundary Expansion (`OpenAI #177`) Proxy on Contact Graph G_contact ---
    # For a 1-dimensional graph (C, E_contact), the 0-th F_2 coboundary expansion h_0(G) = Cheeger constant
    # min_{S: 0 < |S| <= M/2} |delta S| / |S| (exact Fiedler lower bound lambda_2(L)/2 + spectral cut upper bound!).
    # Also compute exact 1-cochain coboundary norm of the domino cochain sigma_dom along axis 0!
    cheeger_spectral_lb = None
    domino_f2_coboundary_ratio = None
    if M <= 1200 and n_edges_c > 0:
        A_mat = np.zeros((M, M), dtype=np.float64)
        for u, v, _, _ in n2_edges:
            A_mat[u, v] = 1.0
            A_mat[v, u] = 1.0
        deg_v = A_mat.sum(axis=1)
        L_mat = np.diag(deg_v) - A_mat
        leigs = np.linalg.eigvalsh(L_mat)
        l2 = float(leigs[1]) if M > 1 else 0.0
        cheeger_spectral_lb = round(0.5 * l2, 6)
        # Domino 0-cochain along axis 0: x_0 in {0, 2, 4} vs {1, 3, 5, 6} (testing parity-switching cut)
        # Better: for each edge (u, v) in E_contact, does u -> v flip slice parity along its contact axis ax?
        # Along ax, |x_{ax} - y_{ax}| = 2, so parity mod 2 is PRESERVED (unless wrapping 6 -> 1: 6+2=1 flips parity!).
        # Count fraction of contact edges that WRAP across the odd torus seam (6->1, 5->0)!
        seam_flips = sum(
            1 for (u, v, ax, _) in n2_edges
            if abs(int(words[u, ax]) - int(words[v, ax])) > 2
        )
        domino_f2_coboundary_ratio = round(seam_flips / float(n_edges_c), 6)

    return {
        "name": name,
        "q": q,
        "d": d,
        "M": M,
        "rate": round(M ** (1.0 / d), 6),
        "frac_theta": round(M / (theta ** d), 6),
        "pmm_diagnostics": {
            "kl_PC_to_Pmm_total": round(kl_pmm, 6),
            "kl_PC_to_Pmm_per_dim": round(kl_pmm / d, 6),
            "rel_l2_dist_to_Pmm": round(rel_l2, 6),
            "log_rel_l2_per_dim": round(math.log(max(rel_l2, 1e-15)) / d, 6),
            "w1_zero_support_mass": round(w1_zero_mass, 6),
            "pair_diff_support_frac": round(diff_support_frac, 6),
            "pair_diff_entropy_per_dim": round(ent_pc / d, 6),
        },
        "s1_partner_web": {
            "mean_N2": round(mean_n2, 4),
            "mean_N3": round(mean_n3, 4),
            "min_s1_total": s1_total_min,
            "bound_2d": 2 * d,
            "N2_over_N3_real": n2_over_n3,
            "N2_over_N3_Gflat": round(fk["s1_n2_over_n3_flat"], 6) if fk["s1_n2_over_n3_flat"] else None,
        },
        "slice_holonomy": {
            "max_adj_pair": max_u_size,
            "alpha_prev_ref": a_ref,
            "d_n_deficit": round(d_n_val, 6),
            "worst_axis_rel_imbalance": round(worst_imbalance, 6),
            "hall_7loop": hall_holonomy,
        },
        "maxwell_contact_homology": {
            "n_contact_edges": n_edges_c,
            "n_components": n_comp,
            "betti_1": beta_1,
            "has_triangle_girth3": bool(min_girth == 3),
            "min_noncontractible_cycle_len": int(min_noncontractible_len) if min_noncontractible_len < 999 else None,
            "min_noncontractible_winding_L1": int(min_winding_l1) if min_winding_l1 < 999 else None,
            "cheeger_f2_coboundary_lb": cheeger_spectral_lb,
            "seam_parity_flip_frac": domino_f2_coboundary_ratio,
        },
    }


def main():
    t0 = time.time()
    print("=== DOOR 4 ENGINE: ROUNDING DUALITY, 7-LOOP HOLONOMY, MAXWELL HOMOLOGY & P_mm DRIFT ===", flush=True)

    # 1. Exact kernel & #725 slice verification
    fk5 = flat_kernel_1d(5)
    fk7 = flat_kernel_1d(7)
    s5 = exact_slice_formula_check(5, n=3)
    s7 = exact_slice_formula_check(7, n=3)
    print(f"[1] #725 Slice Check: C5 err={s5['max_slice_formula_err']:.2e}, C7 err={s7['max_slice_formula_err']:.2e}", flush=True)
    print(f"    C7 H1 = {[round(x, 6) for x in fk7['H1'][:4]]}, eta = {[round(x, 6) for x in fk7['eta'][:4]]}", flush=True)
    print(f"    C7 G_flat s=1 boosts: N2={fk7['s1_n2_boost']:.6f}, N3={fk7['s1_n3_boost']:.6f}, ratio={fk7['s1_n2_over_n3_flat']:.6f}", flush=True)
    print(f"    Bulk L2-dev contraction base: C5={math.sqrt(fk5['eta_l2_ratio']):.6f}, C7={math.sqrt(fk7['eta_l2_ratio']):.6f}", flush=True)

    # 2. Pillar 4A: Vertex-sequential & Slice-sequential rounding of Stage 35 3-pt flat (c)
    betas = [0.0, 1.0, 2.0, 6.0, float("inf")]
    vertex_rounding = []
    for (q, n, trials) in [(5, 2, 120), (5, 3, 80), (5, 4, 40), (7, 2, 120), (7, 3, 60), (7, 4, 25)]:
        res = run_gibbs_flat_rounding(q, n, betas=betas, n_trials=trials)
        vertex_rounding.append(res)
        rm = res["rounding_modes"]
        print(f"  [ROUND-V] C{q}^{n} (th={res['theta_n']:.2f}, rms_dev={res['bulk_rms_dev_from_1']:.4f}): "
              f"b0={rm['beta_0']['mean_size']:.2f}({rm['beta_0']['max_size']}), "
              f"b1={rm['beta_1']['mean_size']:.2f}({rm['beta_1']['max_size']}), "
              f"b6={rm['beta_6']['mean_size']:.2f}({rm['beta_6']['max_size']}), "
              f"MAP={rm['inf_MAP']['mean_size']:.2f}({rm['inf_MAP']['max_size']})", flush=True)

    slice_rounding_c5 = run_slice_sequential_rounding(5, n_max=4, n_trials=30)
    slice_rounding_c7 = run_slice_sequential_rounding(7, n_max=4, n_trials=20)
    for k, v in list(slice_rounding_c5.items()) + list(slice_rounding_c7.items()):
        print(f"  [ROUND-SLICE] {k:18s}: mean={v['mean_size']:.2f}, max={v['max_size']} "
              f"(rate={v['max_rate']:.4f}, frac_th={v['max_frac_theta']:.4f})", flush=True)

    # 3. Pillar 4B & 4C: Real Record Code Diagnostics (C_5^2, C_5^4, C_7^2..C_7^7, H_{(1,1,2,2,3)}!)
    # Construct exact C_5^2 (I_5) and C_5^4 (I_5^2) positive controls
    i5 = np.array([[i, (2 * i) % 5] for i in range(5)], dtype=np.int8)
    i5_sq = np.array([list(a) + list(b) for a in i5 for b in i5], dtype=np.int8)

    # Also build exact 343-word code inside H_{(1,1,2,2,3)} = {x in Z_7^5 : x_0+x_1+2x_2+2x_3+3x_4 == 0 mod 7}
    # Check our certified optimal 343-word F_7^3 linear code B_343 inside H_{(1,1,2,2,3)}!
    # In fact, x_0 + x_1 + 2x_2 + 2x_3 + 3x_4 == 0 and x_0 + 2x_1 + 3x_2 + 5x_3 + 0x_4 == 0?
    # Build exact 343-code from generator matrix of B_343 in F_7^5 and check hyperplane containment!
    # Or load C7^2..C7^7 record witnesses directly!
    witness_specs = [
        ("C5^2_opt_I5", i5, 5, 2),
        ("C5^4_opt_I5sq", i5_sq, 5, 10),
        ("C7^2_opt_10", load_code_words(REPO / "external/c7_proof_bundle/certificates/witness_k2_10.json", 2), 7, 3),
        ("C7^3_opt_33", load_code_words(REPO / "external/c7_proof_bundle/certificates/witness_k3_33.json", 3), 7, 10),
        ("C7^4_opt_108", load_code_words(REPO / "external/c7_proof_bundle/certificates/witness_k4_108.json", 4), 7, 33),
        ("C7^5_wit_367", load_code_words(REPO / "external/c7_proof_bundle/certificates/witness_k5_367.json", 5), 7, 108),
        ("C7^5_chiral_367", load_code_words(REPO / "research/04_specialized_attacks/stage25_theta_c7/primal/d5_chiral_367_champion.json", 5), 7, 108),
        ("C7^6_chiral_1118", load_code_words(REPO / "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json", 6), 7, 367),
        ("C7^7_chiral_3426", load_code_words(REPO / "research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_w4_C7_7_Z7_multibasin_deep.txt", 7), 7, 1118),
        ("C7^7_wit_3686", load_code_words(REPO / "external/c7_proof_bundle/certificates/witness_k7_3686.json", 7), 7, 1118),
    ]

    # Also build exact 343-word stop-band hyperplane code inside H_{(1,1,2,2,3)}!
    # Check: kernel of [[1, 1, 2, 2, 3], [1, 2, 5, 0, 1]]? Let's find exact 343-code in H_{(1,1,2,2,3)}!
    # Actually: a valid [5,3]_7 code has parity check H = [[1,1,2,2,3], [a,b,c,d,e]] with no ternary vector in ker(H)!
    h_row0 = np.array([1, 1, 2, 2, 3], dtype=np.int8)
    # Enumerate 3^5 - 1 = 242 ternary nonzero vectors e in {-1,0,1}^5, find those with h_row0 . e == 0 mod 7
    tern = np.array([v for v in itertools.product((-1, 0, 1), repeat=5) if any(x != 0 for x in v)], dtype=np.int8)
    tern_in_H = tern[(tern @ h_row0) % 7 == 0]
    # Find row1 avoiding all tern_in_H!
    found_h343 = None
    for r1_cand in itertools.product(range(7), repeat=4):
        row1 = np.array([0] + list(r1_cand), dtype=np.int8)
        if np.all((tern_in_H @ row1) % 7 != 0):
            # Generate all 343 words in ker([h_row0, row1])
            all5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)
            mask = ((all5 @ h_row0) % 7 == 0) & ((all5 @ row1) % 7 == 0)
            if int(np.sum(mask)) == 343:
                found_h343 = all5[mask]
                break
    assert found_h343 is not None
    witness_specs.insert(7, ("C7^5_H11223_343", found_h343, 7, 108))

    code_diags = []
    for name, words, q, a_prev in witness_specs:
        diag = analyze_code_holonomy_and_pmm(name, words, q=q, alpha_prev=a_prev)
        code_diags.append(diag)
        pmm = diag["pmm_diagnostics"]
        s1 = diag["s1_partner_web"]
        mc = diag["maxwell_contact_homology"]
        hh = diag["slice_holonomy"]["hall_7loop"]
        hh_str = f"lmin={hh['max_axis_lambda_min']:.4f}, dom_alt={hh['mean_domino_alternation']:.4f}" if hh else "M>400"
        print(f"  [DIAG] {name:18s} (d={diag['d']}, M={diag['M']:4d}, r={diag['rate']:.4f}): "
              f"KL/d={pmm['kl_PC_to_Pmm_per_dim']:.4f}, relL2={pmm['rel_l2_dist_to_Pmm']:.2f}, "
              f"N2/N3={s1['N2_over_N3_real']}, noncon_cyc={mc['min_noncontractible_cycle_len']}, "
              f"beta1={mc['betti_1']}, {hh_str}", flush=True)

    payload = {
        "flat_kernels": {
            "C5": {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in fk5.items()},
            "C7": {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in fk7.items()},
        },
        "slice_formula_verification": {"C5": s5, "C7": s7},
        "pillar_4a_vertex_rounding": vertex_rounding,
        "pillar_4a_slice_rounding": {"C5": slice_rounding_c5, "C7": slice_rounding_c7},
        "pillar_4bc_code_diagnostics": code_diags,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2))
    print(f"\nSaved Door 4 receipt to {OUT_JSON} ({time.time() - t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
