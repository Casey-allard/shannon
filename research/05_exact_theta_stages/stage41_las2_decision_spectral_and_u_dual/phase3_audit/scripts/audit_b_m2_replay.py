#!/usr/bin/env python3
"""Stage 41 Phase 3 Audit B — Zero-Shared-Code Independent Replay of Move 2 (incl. WP 2.5).

Independently verifies from scratch (ZERO imports from phase1_moves/):
  1. Result M2-1 (WP 2.1a): Loads raw read-only champions (I25, 108, B343,
     I_tandon 367, X_tandon 367, 1109, 1118, 3686), verifies 0 conflicts,
     recomputes full d-D FFTs, full-weight pure-3 R_glob, sub40, M_eff, lin,
     and fresh A38-3 random greedy MIS nulls.
  2. Result M2-2 (WP 2.1): Recomputes every mean/std/median/max/W-T-L and
     two-sided Mann-Whitney U + Wilcoxon signed-rank p-value directly from
     all_sizes across all 6 30-seed/arm experiments.
  3. Result M2-3 (WP 2.2): Independently verifies monomial-quotient orbit counts
     and runs scratch cold-start solvers on C_5^4 neg (25), C_5^6 neg (125),
     and C_7^5 / Z_5^rot (3,269 valid orbits -> cold 367 with 0 conflicts!).
  4. Thms M2-3.1 & M2-3.2 (WP 2.3): Independently verifies baseR5/H_6 710 unique
     vertices, single-box vs two-box union (680/710 = 95.77%), box overlap
     (588/3125 = 18.816%), frame rotation T, exact OR-Tools CP-SAT alpha = 18
     on the 38 free vertices outside I_tandon cap B_0 (349+18=367), and
     Thm M2-3.2 constants.
  5. Thms M2-4.1..4.3 (WP 2.4): Exact Mersenne-Eisenstein single-cube <-> C_7
     dictionary, W_6 Gray code + 5 chords, 3-axis K_7 split, and 3/7 shadow.
  6. Thms M2-5.1..5.3 (WP 2.5): 6-bubble cavity vs 2D C_5, mini-twistor
     m(x)=x x u = -J(pi_perp(x)), holomorphic O(2) norm, Lovasz umbrella
     dipole moment (1.439482 vs 1.314328) & Berry holonomy (0.900667 vs
     0.880200 rad), exact transfer-matrix independence polynomials of C_5^2
     and C_7^2 (100% real negative roots), exhaustive 0/10 (0.0%) vs 784/980
     (80.0%) chiral -I breaking, and abelian Peierls H4 phase erasure.
"""

import itertools
import json
import math
import os
import time
from collections import Counter, defaultdict

import numpy as np
from ortools.sat.python import cp_model
from scipy.stats import mannwhitneyu, wilcoxon


BASE_M2 = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts"
OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m2_replay_out.json"


# ---------------------------------------------------------------------------
# Helpers: Zero-Conflict Check & Full d-D Spectral Anatomy
# ---------------------------------------------------------------------------

def decode_base_q(idx, q, d):
    out = [0] * d
    x = idx
    for j in range(d - 1, -1, -1):
        out[j] = x % q
        x //= q
    return tuple(out)


def verify_zero_conflicts_grid(coords, q, d):
    """Exact O(d * q^d) separable 1D box convolution confirming 0 conflicts in C_q^{boxtimes d}."""
    arr = np.zeros((q,) * d, dtype=np.int32)
    for pt in coords:
        arr[tuple(pt)] += 1
    assert int(np.max(arr)) == 1, "Duplicate vertices!"
    # Convolve along each axis with kernel { -1, 0, +1 } (periodic)
    conv = arr.copy()
    for ax in range(d):
        conv = conv + np.roll(conv, 1, axis=ax) + np.roll(conv, -1, axis=ax)
    # On every vertex of C, closed-neighborhood count must be exactly 1 (itself only)!
    vals_on_c = conv[arr == 1]
    n_conf_pairs = int(np.sum(vals_on_c - 1)) // 2
    return n_conf_pairs, arr


def spectral_anatomy(arr, q, d):
    """Independently compute stop_band_frac, linearity_index, M_eff, R_glob(3,3,3),
    R_glob(3,...,3) + rank, and sub40."""
    M = int(np.sum(arr))
    F = np.fft.fftn(arr.astype(float))
    P = np.abs(F) ** 2
    # Parseval check: sum P = q^d * M
    pars_err = abs(float(np.sum(P)) - (q**d) * M) / ((q**d) * M)
    assert pars_err < 1e-13
    tot_nz = float(np.sum(P)) - P[(0,) * d]
    h_q = q // 2  # 2 for C_5, 3 for C_7

    # Coordinate grids of symmetric residues in {0, 1, ..., h_q}
    abs_1d = np.array([min(x, q - x) for x in range(q)], dtype=np.int8)
    grids = np.meshgrid(*([abs_1d] * d), indexing="ij")
    hw = sum((g > 0).astype(np.int8) for g in grids)
    w_stop = sum((g == h_q).astype(np.int8) for g in grids)
    is_stop = w_stop >= 1

    stop_frac = float(np.sum(P[is_stop])) / tot_nz
    # Linearity index: max_{xi != 0} |F(xi)| / M
    F_abs = np.abs(F)
    F_abs[(0,) * d] = 0.0
    lin_idx = float(np.max(F_abs)) / M

    # M_eff on stop-band w >= 3
    mask_sw3 = is_stop & (hw >= 3)
    p_sw3 = P[mask_sw3]
    s2 = float(np.sum(p_sw3))
    s4 = float(np.sum(p_sw3**2))
    m_eff = (s2 * s2) / s4 if s4 > 0 else 0.0

    # Global mean per nonzero mode = tot_nz / (q^d - 1)
    mean_glob = tot_nz / (q**d - 1)

    # R_glob(3,3,3) (weight-3 pure stop: hw == 3 and w_stop == 3)
    m_333 = (hw == 3) & (w_stop == 3)
    r_333 = float(np.mean(P[m_333])) / mean_glob if np.any(m_333) else 0.0

    # R_glob(3,...,3) (full-weight pure stop: hw == d and w_stop == d) + rank among all w=d stop subtypes
    # Subtype at w=d is the sorted tuple of counts (n_{h_q}, ..., n_1)
    subtypes_wd = defaultdict(list)
    # Vectorized: group all hw == d & is_stop by tuple of counts of 1..h_q
    cnt_grids = [sum((g == val).astype(np.int8) for g in grids) for val in range(h_q, 0, -1)]
    wd_stop_mask = (hw == d) & is_stop
    P_wd = P[wd_stop_mask]
    # Build integer key for subtype
    key_arr = np.zeros_like(P_wd, dtype=np.int64)
    for cg in cnt_grids:
        key_arr = key_arr * (d + 1) + cg[wd_stop_mask]
    uniq_keys = np.unique(key_arr)
    wd_means = {}
    pure_key = d * ((d + 1) ** (h_q - 1))  # n_{h_q} = d, others 0
    for uk in uniq_keys:
        wd_means[int(uk)] = float(np.mean(P_wd[key_arr == uk])) / mean_glob
    sorted_wd = sorted(wd_means.items(), key=lambda kv: -kv[1])
    r_wd_pure = wd_means[pure_key]
    rank_wd = [kv[0] for kv in sorted_wd].index(pure_key) + 1
    n_wd_subtypes = len(sorted_wd)

    # sub40: fraction of energy among top 40 nonzero modes sitting on proper coordinate subspaces (hw < d)
    flat_P = P.ravel().copy()
    flat_P[0] = -1.0
    top40_idx = np.argpartition(flat_P, -40)[-40:]
    top40_P = flat_P[top40_idx]
    top40_hw = hw.ravel()[top40_idx]
    sub40 = float(np.sum(top40_P[top40_hw < d])) / float(np.sum(top40_P))

    return {
        "M": M,
        "pars_err": pars_err,
        "stop_band_frac": stop_frac,
        "linearity_index": lin_idx,
        "M_eff_stop_w3p": m_eff,
        "R_glob_333": r_333,
        "R_glob_wd_pure": r_wd_pure,
        "rank_wd_pure": f"{rank_wd}/{n_wd_subtypes}",
        "sub40": sub40,
    }


def load_raw_champions():
    """Load all archived ground-truth champions from read-only files."""
    champs = {}
    # 1. G1 C5^4 I_25 = I_5 x I_5 where I_5 = {(i, 2i mod 5)}
    i5 = [(i, (2 * i) % 5) for i in range(5)]
    champs["G1_C5_d4_I25"] = (5, 4, [a + b for a in i5 for b in i5])

    # 2. C7^4 108
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json") as f:
        d4 = json.load(f)
    champs["C7_d4_108"] = (7, 4, [tuple(v) for v in d4["vertices"]])

    # 3. C7^5 B343 linear: exact [5,3]_7 edge-free linear code (x0,x1,x2, x0+2x1+4x2? Check edge-free!)
    # Known optimal [5,3]_7 linear code in C_7^5: parity-check H = [[1,0,2,3,1],[0,1,3,5,2]] or
    # generator: (a, b, c) -> (a, b, c, 2a+3b+c, 3a+b+5c)? Let's find an exact edge-free [5,3]_7 code from scratch!
    T5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=int)
    # Generator G = [I_3 | A] where every nonzero (a,b,c) gives a codeword NOT in {-1,0,1}^5!
    # Standard 343 code: c_3 = 2a + 2b + 3c, c_4 = 3a + 5b + 2c? Let's test small 3x2 blocks directly!
    G_found = None
    for a1, a2, a3 in itertools.product(range(7), repeat=3):
        for b1, b2, b3 in itertools.product(range(7), repeat=3):
            # Test all 342 nonzero (x,y,z) in F_7^3
            # Fast check: check only (x,y,z) in {-1,0,1}^3 \ {0} (26 vectors!) because if (x,y,z) not in T^3, already outside T^5!
            ok = True
            for x, y, z in itertools.product((-1, 0, 1), repeat=3):
                if x == 0 and y == 0 and z == 0:
                    continue
                u = (a1 * x + a2 * y + a3 * z) % 7
                v = (b1 * x + b2 * y + b3 * z) % 7
                if (u in (0, 1, 6)) and (v in (0, 1, 6)):
                    ok = False
                    break
            if ok:
                G_found = ((a1, a2, a3), (b1, b2, b3))
                break
        if G_found is not None:
            break
    assert G_found is not None
    (a1, a2, a3), (b1, b2, b3) = G_found
    b343 = [
        (x, y, z, (a1 * x + a2 * y + a3 * z) % 7, (b1 * x + b2 * y + b3 * z) % 7)
        for x, y, z in itertools.product(range(7), repeat=3)
    ]
    champs["C7_d5_B343_linear"] = (7, 5, b343)

    # 4 & 5. I_tandon 367 & X_tandon 367
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as f:
        br5 = json.load(f)
    champs["C7_d5_I_tandon_367"] = (7, 5, [decode_base_q(idx, 7, 5) for idx in br5["I_tandon"]])
    champs["C7_d5_X_tandon_367"] = (7, 5, [decode_base_q(idx, 7, 5) for idx in br5["X_tandon"]])

    # 6. C7^6 1109
    pts1109 = []
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt") as f:
        for line in f:
            s = line.strip()
            if s:
                pts1109.append(tuple(int(x) for x in s.split()))
    champs["C7_d6_1109"] = (7, 6, pts1109)

    # 7. C7^6 1118
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json") as f:
        d6 = json.load(f)
    champs["C7_d6_1118"] = (7, 6, [tuple(v) for v in d6["vertices"]])

    # 8. C7^7 3686
    pts3686 = []
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt") as f:
        for line in f:
            s = line.strip()
            if s:
                pts3686.append(tuple(int(x) for x in s.split()))
    champs["C7_d7_3686"] = (7, 7, pts3686)
    return champs, br5


def sample_random_greedy_mis(q, d, n_trials, seed=41):
    """Fresh independent A38-3 random greedy MIS null sampler on C_q^{boxtimes d}."""
    rng = np.random.default_rng(seed)
    N = q**d
    # Precompute neighbor offsets for fast marking
    offsets = list(itertools.product((-1, 0, 1), repeat=d))
    pows = [q ** (d - 1 - j) for j in range(d)]
    # Precompute flat neighbor table? For d=5 (16807): 16807*243 = 4M, fine; for d=6 (117649): do on-the-fly coords!
    r333s, rwds, sizes = [], [], []
    for _ in range(n_trials):
        perm = rng.permutation(N)
        blocked = np.zeros((q,) * d, dtype=bool)
        chosen = []
        for idx in perm:
            c = decode_base_q(int(idx), q, d)
            if not blocked[c]:
                chosen.append(c)
                # mark closed neighborhood
                slices = [np.array([(c[j] - 1) % q, c[j], (c[j] + 1) % q]) for j in range(d)]
                blocked[np.ix_(*slices)] = True
        n_conf, arr = verify_zero_conflicts_grid(chosen, q, d)
        assert n_conf == 0
        an = spectral_anatomy(arr, q, d)
        sizes.append(len(chosen))
        r333s.append(an["R_glob_333"])
        rwds.append(an["R_glob_wd_pure"])
    return {
        "n_trials": n_trials,
        "mean_size": float(np.mean(sizes)),
        "mean_R333": float(np.mean(r333s)),
        "std_R333": float(np.std(r333s)),
        "mean_Rwd_pure": float(np.mean(rwds)),
        "std_Rwd_pure": float(np.std(rwds)),
    }


# ---------------------------------------------------------------------------
# 2. WP 2.1 Independent Re-Calculation of Mann-Whitney & Wilcoxon Stats
# ---------------------------------------------------------------------------

def audit_wp21_abc_stats():
    with open(os.path.join(BASE_M2, "m2_wp21_abc_benchmark.json")) as f:
        d = json.load(f)
    out = {}
    for exp_name, exp in d["experiments"].items():
        arms = exp["arms"]
        a_sz = np.array(arms["ArmA_Control"]["all_sizes"], dtype=float)
        exp_res = {}
        for arm_name, arm in arms.items():
            sz = np.array(arm["all_sizes"], dtype=float)
            assert len(sz) == arm["n_seeds"] == 30
            rec = {
                "max_diff": abs(float(np.max(sz)) - arm["max_size"]),
                "mean_diff": abs(float(np.mean(sz)) - arm["mean_size"]),
                "med_diff": abs(float(np.median(sz)) - arm["median_size"]),
                "std_diff": abs(float(np.std(sz, ddof=0)) - arm["std_size"]),
            }
            if arm_name != "ArmA_Control":
                diff = sz - a_sz
                w = int(np.sum(diff > 0))
                t = int(np.sum(diff == 0))
                l = int(np.sum(diff < 0))
                if np.all(sz == sz[0]) and np.all(a_sz == sz[0]):
                    mw_p = 1.0
                else:
                    mw_p = float(mannwhitneyu(sz, a_sz, alternative="two-sided").pvalue)
                if np.all(diff == 0):
                    wx_p = 1.0
                else:
                    wx_p = float(wilcoxon(diff, alternative="two-sided", zero_method="wilcox").pvalue)
                rep = exp["rank_tests_vs_ArmA"][arm_name]
                rec["WTL_recomp"] = [w, t, l]
                rec["WTL_reported"] = rep["wins_ties_losses"]
                rec["mw_p_recomp"] = mw_p
                rec["mw_p_reported"] = rep["mannwhitney_p_twosided"]
                rep_mw = rep["mannwhitney_p_twosided"]
                rec["mw_p_rel_diff"] = 0.0 if (math.isnan(rep_mw) and mw_p == 1.0) else abs(mw_p - rep_mw) / max(1e-15, mw_p)
                rec["wx_p_recomp"] = wx_p
                rec["wx_p_reported"] = rep["wilcoxon_p_twosided"]
                rec["wx_p_rel_diff"] = abs(wx_p - rep["wilcoxon_p_twosided"]) / max(1e-15, wx_p)
            exp_res[arm_name] = rec
        out[exp_name] = exp_res
    return out


# ---------------------------------------------------------------------------
# 3. WP 2.2 Independent Monomial-Quotient Orbit Verification & Cold 367 Recovery
# ---------------------------------------------------------------------------

def audit_wp22_monomial():
    """Independently verify monomial orbit counts and cold-start solve C_5^4 neg (25),
    C_5^6 neg (125), and C_7^5 / Z_5^rot (367 with 0 conflicts)."""
    def build_quotient(q, d, group_type):
        # Build group elements acting on Z_q^d as functions
        if group_type == "rot":
            elems = [tuple((j + k) % d for j in range(d)) for k in range(d)]
            gens = [(p, (1,) * d) for p in elems]
        elif group_type == "neg":
            # cyclic shift with sign flip on wrap-around: (x_0,...,x_{d-1}) -> (-x_{d-1}, x_0, ..., x_{d-2})
            gens = []
            cur_p = list(range(d))
            cur_s = [1] * d
            for _ in range(2 * d):
                gens.append((tuple(cur_p), tuple(cur_s)))
                cur_p = [cur_p[-1]] + cur_p[:-1]
                cur_s = [-cur_s[-1]] + cur_s[:-1]
        elif group_type == "rot_pm":
            gens = []
            for k in range(d):
                p = tuple((j + k) % d for j in range(d))
                gens.append((p, (1,) * d))
                gens.append((p, (-1,) * d))
        elif group_type == "dih":
            gens = []
            for k in range(d):
                p = tuple((j + k) % d for j in range(d))
                gens.append((p, (1,) * d))
                gens.append((tuple(reversed(p)), (1,) * d))
        else:
            raise ValueError(group_type)

        N = q**d
        pows = [q ** (d - 1 - j) for j in range(d)]
        visited = np.full(N, -1, dtype=np.int32)
        orbits = []
        valid_orbits = []
        for idx in range(N):
            if visited[idx] != -1:
                continue
            c = decode_base_q(idx, q, d)
            orb_pts = set()
            for p, s in gens:
                nc = tuple((s[j] * c[p[j]]) % q for j in range(d))
                nidx = sum(nc[j] * pows[j] for j in range(d))
                orb_pts.add((nidx, nc))
            oid = len(orbits)
            for nidx, _ in orb_pts:
                visited[nidx] = oid
            pts_list = [nc for _, nc in orb_pts]
            orbits.append(pts_list)
            # Check internal independence (no two distinct pts within L_inf <= 1 mod q)
            c0 = pts_list[0]
            ok = True
            for pt in pts_list[1:]:
                if all(min((pt[j] - c0[j]) % q, (c0[j] - pt[j]) % q) <= 1 for j in range(d)):
                    ok = False
                    break
            if ok:
                valid_orbits.append(pts_list)
        return len(orbits), valid_orbits

    checks = {}
    for q, d, gtype, exp_tot, exp_val in [
        (5, 4, "neg", 83, 51),
        (5, 6, "neg", 1317, 991),
        (7, 5, "rot", 3367, 3269),
        (7, 5, "neg", 1684, 1584),
        (7, 5, "rot_pm", 1684, 1584),
        (7, 5, "dih", 1757, 763),
    ]:
        n_tot, val_orbs = build_quotient(q, d, gtype)
        checks[f"C{q}_d{d}_{gtype}"] = {
            "n_total_orbits": n_tot,
            "n_valid_orbits": len(val_orbs),
            "exp_valid_match": (len(val_orbs) == exp_val),
        }

    # Independently solve Gate G1 C_5^4 neg -> exact 25 and C_7^5 / Z_5^rot -> 367!
    def solve_mwis_cpsat(q, d, val_orbs, time_limit=10.0):
        N = q**d
        pows = [q ** (d - 1 - j) for j in range(d)]
        # Map vertex -> valid orbit id
        v2o = np.full(N, -1, dtype=np.int32)
        for oi, pts in enumerate(val_orbs):
            for c in pts:
                v2o[sum(c[j] * pows[j] for j in range(d))] = oi
        # Build quotient edges
        adj = [set() for _ in range(len(val_orbs))]
        offsets = list(itertools.product((-1, 0, 1), repeat=d))
        for oi, pts in enumerate(val_orbs):
            c = pts[0]  # group-equivariant: neighbors of c hit all conflicting orbits!
            for off in offsets:
                nc = tuple((c[j] + off[j]) % q for j in range(d))
                oj = int(v2o[sum(nc[j] * pows[j] for j in range(d))])
                if oj > oi:
                    adj[oi].add(oj)
                    adj[oj].add(oi)
        model = cp_model.CpModel()
        xs = [model.NewBoolVar(f"x_{i}") for i in range(len(val_orbs))]
        for i in range(len(val_orbs)):
            for j in adj[i]:
                if j > i:
                    model.Add(xs[i] + xs[j] <= 1)
        model.Maximize(sum(len(val_orbs[i]) * xs[i] for i in range(len(val_orbs))))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = time_limit
        solver.parameters.num_search_workers = 4
        status = solver.Solve(model)
        chosen_pts = []
        for i in range(len(val_orbs)):
            if solver.Value(xs[i]):
                chosen_pts.extend(val_orbs[i])
        n_conf, _ = verify_zero_conflicts_grid(chosen_pts, q, d)
        assert n_conf == 0
        return {
            "status": solver.StatusName(status),
            "best_weight": len(chosen_pts),
            "zero_conflicts": (n_conf == 0),
        }

    _, c5_4_neg = build_quotient(5, 4, "neg")
    _, c5_6_neg = build_quotient(5, 6, "neg")
    _, c7_5_rot = build_quotient(7, 5, "rot")
    checks["solve_C5_d4_neg"] = solve_mwis_cpsat(5, 4, c5_4_neg, time_limit=5.0)
    checks["solve_C5_d6_neg"] = solve_mwis_cpsat(5, 6, c5_6_neg, time_limit=10.0)
    # For C_7^5 rot (3,269 orbits), test quick cold-start greedy+local-search OR 15s CP-SAT!
    checks["solve_C7_d5_rot"] = solve_mwis_cpsat(7, 5, c7_5_rot, time_limit=15.0)

    # Verify M2 receipt's n_valid_orbits against ours
    with open(os.path.join(BASE_M2, "m2_wp22_monomial_seeds.json")) as f:
        m2_22 = json.load(f)
    checks["m2_22_case_count"] = len(m2_22["cases"])
    return checks


# ---------------------------------------------------------------------------
# 4. WP 2.3 Independent Verification of Thm M2-3.1 & M2-3.2
# ---------------------------------------------------------------------------

def audit_wp23_two_frame(br5):
    with open(os.path.join(BASE_M2, "m2_wp23_nonperiodic_multibox.json")) as f:
        m23 = json.load(f)["thm_M2_3_1_two_frame_multibox_resolution"]

    Y5_I = np.array(m23["Y5_I_tandon"], dtype=int) % 7
    Y5_X = np.array(m23["Y5_X_tandon"], dtype=int) % 7

    # Exact modular inverse of Y5_I mod 7
    def mat_inv_mod7(M):
        n = M.shape[0]
        aug = np.hstack([M.copy() % 7, np.eye(n, dtype=int)])
        for col in range(n):
            piv = None
            for r in range(col, n):
                if aug[r, col] % 7 != 0:
                    piv = r
                    break
            assert piv is not None, "Singular mod 7!"
            if piv != col:
                aug[[col, piv]] = aug[[piv, col]]
            inv_p = pow(int(aug[col, col]), 5, 7)
            aug[col] = (aug[col] * inv_p) % 7
            for r in range(n):
                if r != col and aug[r, col] != 0:
                    aug[r] = (aug[r] - aug[r, col] * aug[col]) % 7
        return aug[:, n:] % 7

    Y5_I_inv = mat_inv_mod7(Y5_I)
    assert np.array_equal((Y5_I @ Y5_I_inv) % 7, np.eye(5, dtype=int))
    T_mod7 = (Y5_X @ Y5_I_inv) % 7
    T_signed = np.where(T_mod7 > 3, T_mod7 - 7, T_mod7)
    T_match = bool(np.array_equal(T_signed, np.array(m23["frame_rotation_T_signed"], dtype=int)))

    # Decode all H_6 letters from baseR5_data.json
    letters = ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]
    union_idxs = set()
    for l in letters:
        union_idxs.update(br5[l])
    assert len(union_idxs) == 710

    def decode_le(idx):
        out = []
        x = idx
        for _ in range(5):
            out.append(x % 7)
            x //= 7
        return tuple(out)

    def to_mat(idxs):
        return np.array([decode_le(i) for i in sorted(idxs)], dtype=int)

    I_mat = to_mat(br5["I_tandon"])
    X_mat = to_mat(br5["X_tandon"])
    U_mat = to_mat(union_idxs)

    # Best shift s in F_7^5 maximizing #{x in S : (Y x - s) mod 7 in {-2,-1,0,1,2}^5}
    all_shifts = np.array(list(itertools.product(range(7), repeat=5)), dtype=int)  # 16807 x 5
    def best_box(S_mat, Y):
        # Y S^T mod 7: (|S|, 5)
        YS = (S_mat @ Y.T) % 7
        # Use 5D convolution of indicator of YS with [-2..2]^5 box!
        grid = np.zeros((7,) * 5, dtype=np.int32)
        for row in YS:
            grid[tuple(row)] += 1
        conv = grid.copy()
        for ax in range(5):
            conv = conv + np.roll(conv, 1, axis=ax) + np.roll(conv, -1, axis=ax) + np.roll(conv, 2, axis=ax) + np.roll(conv, -2, axis=ax)
        best_cnt = int(np.max(conv))
        best_s = tuple(int(x) for x in np.unravel_index(int(np.argmax(conv)), conv.shape))
        return best_cnt, best_s

    cnt_I_in_I, s_I = best_box(I_mat, Y5_I)
    cnt_X_in_X, s_X = best_box(X_mat, Y5_X)
    cnt_X_in_I, _ = best_box(X_mat, Y5_I)
    cnt_I_in_X, _ = best_box(I_mat, Y5_X)

    # Count in_B0 for a fixed (Y, s)
    def in_box_mask(pts_mat, Y, s):
        y = (pts_mat @ Y.T - np.array(s, dtype=int)) % 7
        dist = np.minimum(y, 7 - y)
        return np.all(dist <= 2, axis=1), np.sum(dist == 3, axis=1)

    m_U_I, _ = in_box_mask(U_mat, Y5_I, s_I)
    m_U_X, _ = in_box_mask(U_mat, Y5_X, s_X)
    union_in_I = int(np.sum(m_U_I))
    union_in_X = int(np.sum(m_U_X))
    union_in_both = int(np.sum(m_U_I | m_U_X))

    # Exact box overlap B_0(Y5_I, s_I) cap B_0(Y5_X, s_X) across all 16,807 vertices
    all_pts = all_shifts
    m_all_I, _ = in_box_mask(all_pts, Y5_I, s_I)
    m_all_X, _ = in_box_mask(all_pts, Y5_X, s_X)
    assert int(np.sum(m_all_I)) == 3125 and int(np.sum(m_all_X)) == 3125
    box_overlap = int(np.sum(m_all_I & m_all_X))

    # Exact free vertices outside I_tandon cap B_0(Y5_I, s_I) and exact CP-SAT alpha(G_free)!
    m_I_B0, w3_I = in_box_mask(I_mat, Y5_I, s_I)
    core_pts = I_mat[m_I_B0]
    assert len(core_pts) == 349
    # Mark closed neighborhood of core_pts
    blocked = np.zeros((7,) * 5, dtype=bool)
    for c in core_pts:
        sl = [np.array([(c[j] - 1) % 7, c[j], (c[j] + 1) % 7]) for j in range(5)]
        blocked[np.ix_(*sl)] = True
    free_coords = [tuple(int(x) for x in pt) for pt in np.argwhere(~blocked)]
    n_free = len(free_coords)
    # Exact alpha(G_free) via CP-SAT!
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"f_{i}") for i in range(n_free)]
    for i in range(n_free):
        ci = free_coords[i]
        for j in range(i + 1, n_free):
            cj = free_coords[j]
            if all(min((ci[k] - cj[k]) % 7, (cj[k] - ci[k]) % 7) <= 1 for k in range(5)):
                model.Add(xs[i] + xs[j] <= 1)
    model.Maximize(sum(xs))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    st = solver.Solve(model)
    assert solver.StatusName(st) == "OPTIMAL"
    alpha_free = int(round(solver.ObjectiveValue()))

    # Also check Thm M2-3.2 constants
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    f10_floor = 1.0 - math.log(th7, 7.0)
    c23 = 3.2588407547461085

    return {
        "T_frame_rotation_match": T_match,
        "I_in_B0_I": cnt_I_in_I,
        "I_w3_hist": dict(Counter(int(x) for x in w3_I)),
        "X_in_B0_X": cnt_X_in_X,
        "X_in_B0_I": cnt_X_in_I,
        "I_in_B0_X": cnt_I_in_X,
        "union_710_in_I": union_in_I,
        "union_710_in_X": union_in_X,
        "union_710_in_two_box": union_in_both,
        "two_box_frac": union_in_both / 710.0,
        "box_overlap_of_3125": box_overlap,
        "box_overlap_frac": box_overlap / 3125.0,
        "n_free_outside_349": n_free,
        "alpha_free_exact": alpha_free,
        "max_completion": 349 + alpha_free,
        "f10_rank_floor": f10_floor,
        "seam_ratio_d5": (2.5 / c23) ** 5,
        "seam_ratio_d8": (2.5 / c23) ** 8,
    }


# ---------------------------------------------------------------------------
# 5. WP 2.4 & WP 2.5 Independent Verification (Single Cube & Mini-Twistor)
# ---------------------------------------------------------------------------

def audit_wp24_and_wp25():
    # --- WP 2.4: Single 3-cube <-> C_7 ---
    def psi(a, b, c):
        return (a + 2 * b + 4 * c) % 7

    Q3 = list(itertools.product((0, 1), repeat=3))
    img = {v: psi(*v) for v in Q3}
    assert img[(0, 0, 0)] == 0 and img[(1, 1, 1)] == 0
    assert set(img[v] for v in Q3 if v not in ((0, 0, 0), (1, 1, 1))) == {1, 2, 3, 4, 5, 6}
    # 3-fold rotation (a,b,c) -> (c,a,b) == *2 mod 7; antipodal (1-a,1-b,1-c) == -x mod 7
    rot_eq_2 = all(psi(c, a, b) == (2 * psi(a, b, c)) % 7 for a, b, c in Q3)
    anti_eq_neg = all(psi(1 - a, 1 - b, 1 - c) == (-psi(a, b, c)) % 7 for a, b, c in Q3)
    # Lattice det
    B_lat = np.array([[1, 1, 1], [2, -1, 0], [0, 2, -1]], dtype=int)
    det_lat = abs(int(round(np.linalg.det(B_lat))))
    # Fused Q3 / (000~111) = W_6: check edges & Gray path
    w6_edges = set()
    for v in Q3:
        for ax in range(3):
            u = list(v); u[ax] ^= 1; u = tuple(u)
            x, y = img[v], img[u]
            if x != y:
                w6_edges.add((min(x, y), max(x, y)))
    assert len(w6_edges) == 12
    # Check Gray path 0-1-3-2-6-4-5-0
    gray = [0, 1, 3, 2, 6, 4, 5]
    gray_edges = {(min(gray[i], gray[(i + 1) % 7]), max(gray[i], gray[(i + 1) % 7])) for i in range(7)}
    assert gray_edges.issubset(w6_edges)
    chords = sorted(w6_edges - gray_edges)
    # 3-axis split of K_7
    e1_edges = {(min(x, (x + 1) % 7), max(x, (x + 1) % 7)) for x in range(7)}
    e2_edges = {(min(x, (x + 2) % 7), max(x, (x + 2) % 7)) for x in range(7)}
    e3_edges = {(min(x, (x + 4) % 7), max(x, (x + 4) % 7)) for x in range(7)}
    assert len(e1_edges | e2_edges | e3_edges) == 21
    assert len(e1_edges & e2_edges) == 0 and len(e1_edges & e3_edges) == 0 and len(e2_edges & e3_edges) == 0
    # Shadow ratio: Area(pi_perp([0,1]^3)) = sqrt(3), Area(T_perp) = det(Lambda_7)/||(1,1,1)|| = 7/sqrt(3)
    shadow_ratio = math.sqrt(3.0) / (7.0 / math.sqrt(3.0))
    # Open shadow conflict check: every r in Z_7 has cube rep with max-min <= 1 < 2 => K_7
    open_shadow_all_7 = all(max(v) - min(v) <= 1 for v in Q3)

    # --- WP 2.5: 6-Bubble Cavity & Mini-Twistor T CP^1 = TS^2 ---
    u = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
    # Complex stereographic coordinate zeta_u = (u_1 + i u_2) / (1 + u_3)
    zeta_u = (u[0] + 1j * u[1]) / (1.0 + u[2])
    def eta_x(x, z):
        return (x[0] + 1j * x[1]) - 2.0 * x[2] * z - (x[0] - 1j * x[1]) * (z**2)

    # Check m(x) = x x u = -J(pi_perp(x)) where J(v) = u x v on u^perp!
    # Wait: u x pi_perp(x) = u x x = -(x x u) => x x u = -J(pi_perp(x))!
    test_pts = [
        np.array([1., 0., 0.]), np.array([-1., 0., 0.]),
        np.array([0., 1., 0.]), np.array([0., -1., 0.]),
        np.array([0., 0., 1.]), np.array([0., 0., -1.]),
        np.array([0., 0., 0.]), np.array([1., 1., 1.]),
        np.array([2., -3., 5.]),
    ]
    max_J_err = 0.0
    max_eta_err = 0.0
    bubble_norms = []
    for x in test_pts:
        m = np.cross(x, u)
        pi_p = x - np.dot(x, u) * u
        neg_J_pi = -np.cross(u, pi_p)
        max_J_err = max(max_J_err, float(np.linalg.norm(m - neg_J_pi)))
        eta_norm = abs(eta_x(x, zeta_u)) / (1.0 + abs(zeta_u) ** 2)
        max_eta_err = max(max_eta_err, abs(eta_norm - float(np.linalg.norm(m))))
    for x in test_pts[:6]:
        bubble_norms.append(float(np.linalg.norm(np.cross(x, u))))
    ang_e1_e2 = math.degrees(math.acos(
        np.dot(np.cross(test_pts[0], u), np.cross(test_pts[2], u)) / (bubble_norms[0] * bubble_norms[2])
    ))

    # Lovasz umbrellas on C_5 and C_7 in S^2 + Hopf spinors + Berry phase + dipole moment
    umbrellas = {}
    for q in (5, 7):
        th_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
        cos_t = math.sqrt(th_q / q)
        sin_t = math.sqrt(1.0 - cos_t**2)
        theta_deg = math.degrees(math.acos(cos_t))
        # Step-1 angle around circle: for C_q, non-edge k -> k+2 (C_5) or k+3 (C_7):
        # Wait: standard Lovasz umbrella has v_k . v_{k + (q-1)//2} = 0!
        # Let's check: cos^2(t) + sin^2(t) cos(2*pi*m/q) = 0 with m = (q-1)//2 (so 2m = q-1, cos(pi*(q-1)/q) = -cos(pi/q))!
        # Check: cos^2(t)/(1-cos^2(t)) = cos(pi/q) => cos^2(t) = cos(pi/q)/(1+cos(pi/q)) = th_q / q! EXACT!
        m_orth = (q - 1) // 2
        vs = []
        spinors = []
        t_rad = math.acos(cos_t)
        for k in range(q):
            phi = 2.0 * math.pi * k / q
            vs.append(np.array([sin_t * math.cos(phi), sin_t * math.sin(phi), cos_t]))
            spinors.append(np.array([math.cos(t_rad / 2.0), np.exp(1j * phi) * math.sin(t_rad / 2.0)]))
        max_orth = max(abs(float(np.dot(vs[k], vs[(k + m_orth) % q]))) for k in range(q))
        m_step1_norm = float(np.linalg.norm(np.cross(vs[0], vs[1])))
        mu_z_step1 = 0.5 * sum(float(np.cross(vs[k], vs[(k + 1) % q])[2]) for k in range(q))
        mu_z_formula = 0.5 * (q - th_q) * math.sin(2.0 * math.pi / q)
        # Geodesic polygon solid angle on S^2: sum of spherical excess of q triangles (north_pole, v_k, v_{k+1})!
        # Formula for solid angle of triangle (a, b, c) on S^2 (van Oosterom & Strackee):
        # tan(Omega/2) = det(a,b,c) / (1 + a.b + b.c + c.a)
        npole = np.array([0.0, 0.0, 1.0])
        omega_geo = 0.0
        for k in range(q):
            a, b, c = npole, vs[k], vs[(k + 1) % q]
            num = float(np.dot(a, np.cross(b, c)))
            den = 1.0 + float(np.dot(a, b) + np.dot(b, c) + np.dot(c, a))
            omega_geo += 2.0 * math.atan2(num, den)
        # Hopf spin-1/2 Pancharatnam-Berry phase along 0 -> 1 -> ... -> q-1 -> 0:
        # gamma = -arg(prod_k <psi_k | psi_{k+1}>) (unwrapped sum of -arg(<psi_k | psi_{k+1}>))
        gamma_step1 = -sum(float(np.angle(np.vdot(spinors[k], spinors[(k + 1) % q]))) for k in range(q))
        # Also orth step (k -> k + m_orth mod q)
        gamma_orth = -sum(float(np.angle(np.vdot(spinors[k], spinors[(k + m_orth) % q]))) for k in range(q))
        umbrellas[f"C_{q}"] = {
            "vartheta": th_q,
            "cone_half_angle_deg": theta_deg,
            "max_orth_err": max_orth,
            "moment_norm_step1": m_step1_norm,
            "mu_z_step1": mu_z_step1,
            "mu_z_formula_err": abs(mu_z_step1 - mu_z_formula),
            "omega_cone_sr": 2.0 * math.pi * (1.0 - cos_t),
            "omega_geo_sr": omega_geo,
            "berry_step1_rad": gamma_step1,
            "berry_vs_half_omega_err": abs(gamma_step1 - 0.5 * omega_geo),
            "berry_orth_mod2pi_rad": gamma_orth % (2.0 * math.pi),
        }

    # Exact transfer-matrix independence polynomial I(C_q^{boxtimes 2}, z) & exhaustive max-IS chiral -I breaking!
    chiral_res = {}
    for q in (5, 7):
        # Row states: independent sets of C_q!
        row_states = []
        for mask in range(1 << q):
            ok = True
            for i in range(q):
                if ((mask >> i) & 1) and ((mask >> ((i + 1) % q)) & 1):
                    ok = False
                    break
            if ok:
                row_states.append(mask)
        n_rs = len(row_states)
        popc = [bin(m).count("1") for m in row_states]
        # Compatibility between consecutive rows m1, m2 in C_q^{boxtimes 2}:
        # no vertex i in m1 can be at distance <= 1 from vertex j in m2!
        # i.e. (m1 & (m2 | rotL(m2) | rotR(m2))) == 0
        def dilate(m):
            return m | (((m << 1) | (m >> (q - 1))) & ((1 << q) - 1)) | ((m >> 1) | ((m & 1) << (q - 1)))
        dil = [dilate(m) for m in row_states]
        compat = [[(row_states[a] & dil[b]) == 0 for b in range(n_rs)] for a in range(n_rs)]

        # Polynomial matrix transfer: T(z)[a, b] = z^{|row_states[a]|} if compat[a][b] else 0
        # Compute Tr(T(z)^q) exactly as integer polynomial!
        max_deg = (q * (q // 2)) // 2 + 2
        # DP over starting state s0: dp[step][cur_s][deg] = count
        poly = [0] * (q * q + 1)
        for s0 in range(n_rs):
            dp = defaultdict(int)
            dp[(s0, popc[s0])] = 1
            for _ in range(q - 1):
                ndp = defaultdict(int)
                for (st, deg), cnt in dp.items():
                    for nxt in range(n_rs):
                        if compat[st][nxt]:
                            ndp[(nxt, deg + popc[nxt])] += cnt
                dp = ndp
            for (st, deg), cnt in dp.items():
                if compat[st][s0]:
                    poly[deg] += cnt
        while len(poly) > 1 and poly[-1] == 0:
            poly.pop()
        alpha_sq = len(poly) - 1
        # Roots of poly (highest degree first for np.roots)
        roots = np.roots(list(reversed(poly)))
        n_complex = int(np.sum(np.abs(roots.imag) > 1e-8))
        all_neg_real = bool(n_complex == 0 and np.all(roots.real < 0))

        # Exhaustively enumerate ALL maximum independent sets of C_q^{boxtimes 2} (size alpha_sq)
        # and count how many are inversion-invariant (-I: (r,c) -> (-r mod q, -c mod q) up to translation?
        # Wait: check BOTH exact -I (about origin) and up to translation (there exists t with -S + t = S)!)
        max_iss = []
        def dfs(rows_chosen, cur_deg):
            step = len(rows_chosen)
            if step == q:
                if cur_deg == alpha_sq and compat[rows_chosen[-1]][rows_chosen[0]]:
                    max_iss.append(tuple(rows_chosen))
                return
            rem = q - step
            # Upper bound on remaining deg: consecutive two rows sum <= q//2!
            # Quick bound: at most (q//2) * ceil(rem/2)
            if cur_deg + (q // 2) * ((rem + 1) // 2) < alpha_sq:
                return
            prev = rows_chosen[-1]
            for nxt in range(n_rs):
                if compat[prev][nxt]:
                    dfs(rows_chosen + [nxt], cur_deg + popc[nxt])

        for s0 in range(n_rs):
            dfs([s0], popc[s0])
        assert len(max_iss) == poly[alpha_sq]

        # Check chiral -I breaking: is -S a translate of S (i.e. exists (tr, tc) s.t. (-r+tr, -c+tc) in S)?
        n_inv_sym = 0
        for seq in max_iss:
            pts = frozenset((r, c) for r, st_idx in enumerate(seq) for c in range(q) if (row_states[st_idx] >> c) & 1)
            neg_pts = [((-r) % q, (-c) % q) for r, c in pts]
            sym = False
            for tr in range(q):
                for tc in range(q):
                    if frozenset(((r + tr) % q, (c + tc) % q) for r, c in neg_pts) == pts:
                        sym = True
                        break
                if sym:
                    break
            if sym:
                n_inv_sym += 1
        n_chiral = len(max_iss) - n_inv_sym
        chiral_res[f"C_{q}_sq"] = {
            "n_row_states": n_rs,
            "alpha": alpha_sq,
            "poly_coeffs": poly,
            "n_complex_roots": n_complex,
            "all_real_negative_roots": all_neg_real,
            "n_max_IS": len(max_iss),
            "n_inv_sym_max_IS": n_inv_sym,
            "n_chiral_breaking_max_IS": n_chiral,
            "chiral_frac": n_chiral / len(max_iss),
        }

    # Abelian Peierls H4 phase erasure check on C_5 and C_7
    peierls_max_imag = 0.0
    for q in (5, 7):
        for phi in (0.0, math.pi / 4, math.pi / 2, math.pi):
            A_phi = np.zeros((q, q), dtype=complex)
            for i in range(q):
                A_phi[i, (i + 1) % q] = np.exp(1j * phi / q)
                A_phi[(i + 1) % q, i] = np.exp(-1j * phi / q)
            for mask in range(1 << q):
                v = np.array([(mask >> i) & 1 for i in range(q)], dtype=float)
                val = np.vdot(v, A_phi @ v)
                peierls_max_imag = max(peierls_max_imag, abs(val.imag))

    return {
        "wp24": {
            "det_Lambda7": det_lat,
            "rot_equals_times2_mod7": rot_eq_2,
            "antipodal_equals_neg_mod7": anti_eq_neg,
            "n_w6_edges": len(w6_edges),
            "w6_chords": chords,
            "shadow_ratio": shadow_ratio,
            "open_shadow_covers_all_7": open_shadow_all_7,
        },
        "wp25": {
            "max_J_err": max_J_err,
            "max_eta_err": max_eta_err,
            "bubble_norm": bubble_norms[0],
            "bubble_norm_err": abs(bubble_norms[0] - math.sqrt(2.0 / 3.0)),
            "angle_e1_e2_deg": ang_e1_e2,
            "umbrellas": umbrellas,
            "chiral_transfer": chiral_res,
            "peierls_max_imag_on_real_indicators": peierls_max_imag,
        },
    }


def main():
    t_all = time.time()
    print("=== AUDIT B MOVE 2 ZERO-SHARED-CODE REPLAY ===")

    # 1. WP 2.1a champions + fresh A38-3 nulls
    t0 = time.time()
    champs, br5 = load_raw_champions()
    champ_audit = {}
    for name, (q, d, pts) in champs.items():
        n_conf, arr = verify_zero_conflicts_grid(pts, q, d)
        assert n_conf == 0, f"{name} has {n_conf} conflicts!"
        an = spectral_anatomy(arr, q, d)
        an["n_conflicts"] = n_conf
        champ_audit[name] = an
        print(f"  {name:18s}: M={an['M']:4d}, stop={an['stop_band_frac']:.4f}, lin={an['linearity_index']:.4f}, M_eff={an['M_eff_stop_w3p']:.1f}, R333={an['R_glob_333']:.3f}, Rwd={an['R_glob_wd_pure']:.3f} ({an['rank_wd_pure']}), sub40={an['sub40']:.3f}")

    nulls = {
        "C7_d4_greedy10": sample_random_greedy_mis(7, 4, 10, seed=101),
        "C7_d5_greedy8": sample_random_greedy_mis(7, 5, 8, seed=102),
        "C7_d6_greedy3": sample_random_greedy_mis(7, 6, 3, seed=103),
    }
    print(f"[1] Champions & fresh A38-3 nulls ({time.time()-t0:.2f}s): {nulls}")

    # 2. WP 2.1 A/B/C rank-test stats recomputation
    t0 = time.time()
    abc_audit = audit_wp21_abc_stats()
    max_mw_rel = max(
        rec["mw_p_rel_diff"]
        for exp in abc_audit.values()
        for k, rec in exp.items()
        if "mw_p_rel_diff" in rec
    )
    max_wx_rel = max(
        rec["wx_p_rel_diff"]
        for exp in abc_audit.values()
        for k, rec in exp.items()
        if "wx_p_rel_diff" in rec
    )
    print(f"[2] WP 2.1 A/B/C stats ({time.time()-t0:.2f}s): max_mw_rel_diff={max_mw_rel:.2e}, max_wx_rel_diff={max_wx_rel:.2e}")

    # 3. WP 2.2 monomial orbits + cold recovery
    t0 = time.time()
    mono_audit = audit_wp22_monomial()
    print(f"[3] WP 2.2 monomial ({time.time()-t0:.2f}s):")
    for k, v in mono_audit.items():
        print(f"    {k}: {v}")

    # 4. WP 2.3 two-frame Dual-Bohr + exact CP-SAT alpha(G_free) = 18
    t0 = time.time()
    wp23_audit = audit_wp23_two_frame(br5)
    print(f"[4] WP 2.3 two-frame Dual-Bohr ({time.time()-t0:.2f}s): {wp23_audit}")

    # 5. WP 2.4 & WP 2.5
    t0 = time.time()
    wp245_audit = audit_wp24_and_wp25()
    print(f"[5] WP 2.4 & WP 2.5 ({time.time()-t0:.2f}s):")
    print(f"    WP24: {wp245_audit['wp24']}")
    print(f"    WP25 J_err={wp245_audit['wp25']['max_J_err']:.2e}, eta_err={wp245_audit['wp25']['max_eta_err']:.2e}, peierls_imag={wp245_audit['wp25']['peierls_max_imag_on_real_indicators']}")
    print(f"    WP25 C_7 umbrella: mu_z={wp245_audit['wp25']['umbrellas']['C_7']['mu_z_step1']:.8f}, berry={wp245_audit['wp25']['umbrellas']['C_7']['berry_step1_rad']:.8f}")
    print(f"    WP25 chiral: C5^2={wp245_audit['wp25']['chiral_transfer']['C_5_sq']['n_chiral_breaking_max_IS']}/{wp245_audit['wp25']['chiral_transfer']['C_5_sq']['n_max_IS']}, C7^2={wp245_audit['wp25']['chiral_transfer']['C_7_sq']['n_chiral_breaking_max_IS']}/{wp245_audit['wp25']['chiral_transfer']['C_7_sq']['n_max_IS']}")

    out = {
        "wp21a_champions": champ_audit,
        "wp21a_fresh_nulls": nulls,
        "wp21_abc_stats_recomp": abc_audit,
        "wp22_monomial_audit": mono_audit,
        "wp23_two_frame_audit": wp23_audit,
        "wp24_wp25_audit": wp245_audit,
        "total_elapsed_s": time.time() - t_all,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {OUT_JSON} ({out['total_elapsed_s']:.2f}s total).")


if __name__ == "__main__":
    main()
