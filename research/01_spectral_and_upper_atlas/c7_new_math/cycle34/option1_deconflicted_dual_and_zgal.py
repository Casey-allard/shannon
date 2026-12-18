#!/home/callard/shannon/.venv/bin/python
"""Cycle 34 — Option 1 Track 1B:
1. Conditional-Overlap Deconflicted Subcode Dual LP (attacking W2-22 & overlapping Branch-3 codes)
2. Exact Z_Gal = {n1>=1, n2>=1, n3>=1} Idempotence Audit on I_2..I_5, I_7, and k=3 Boolean exhaustion.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle34")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)


def f7_nullspace(H: np.ndarray) -> np.ndarray:
    m, n = H.shape
    A = (H.copy() % 7).astype(int)
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        pivots.append(c)
        r += 1
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for f_col in free:
        vec = np.zeros(n, dtype=int)
        vec[f_col] = 1
        for row_idx, p_col in enumerate(pivots):
            vec[p_col] = (-A[row_idx, f_col]) % 7
        basis.append(vec)
    return np.array(basis, dtype=int) if basis else np.zeros((0, n), dtype=int)


def solve_conditional_dual_lp(
    H_sub: np.ndarray,
    free_coords: list[int],
    objective_weights_on_U_sub: np.ndarray | None = None,
) -> dict:
    """Solve d_sub on U_sub = null(H_sub) <= F_7^{n_s} satisfying:
      - d(0) = 1
      - d(u) = 0 ONLY when u has a non-edge coordinate OUTSIDE `free_coords`!
        (Coordinates in `free_coords` are allowed ANY value mod 7, i.e. d need NOT vanish when u_free >= 2!)
      - FFT(d) >= 0 on Z_7^{dim_sub}.
    If objective_weights_on_U_sub is None, maximize sum_{u in allowed} d(u).
    Otherwise maximize sum_{u in allowed} obj_w[u] * d(u) (= d_hat(0) of global Hadamard product!).
    """
    m_s, n_s = H_sub.shape
    B = f7_nullspace(H_sub) if m_s > 0 else np.eye(n_s, dtype=int)
    dim = B.shape[0]
    coeffs = np.array(list(itertools.product(range(7), repeat=dim)), dtype=int)
    U_pts = (coeffs @ B) % 7
    N_U = len(U_pts)
    req_coords = [c for c in range(n_s) if c not in free_coords]
    # Allowed nonzero support: all coords in req_coords lie in {0, 1, 6}!
    if req_coords:
        req_pts = U_pts[:, req_coords]
        is_allowed = np.all((req_pts == 0) | (req_pts == 1) | (req_pts == 6), axis=1)
    else:
        is_allowed = np.ones(N_U, dtype=bool)
    is_allowed[0] = False

    c_tuples = [tuple(c) for c in coeffs]
    c_to_idx = {ct: i for i, ct in enumerate(c_tuples)}

    pairs = []
    seen = {0}
    for i in range(N_U):
        if is_allowed[i] and i not in seen:
            j = c_to_idx[tuple((-x) % 7 for x in c_tuples[i])]
            seen.add(i); seen.add(j)
            pairs.append((i, j))

    chi_reps = []
    chi_seen = set()
    for idx, c in enumerate(c_tuples):
        if idx in chi_seen:
            continue
        chi_seen.add(idx)
        chi_seen.add(c_to_idx[tuple((-x) % 7 for x in c)])
        chi_reps.append(coeffs[idx])
    chi_mat = np.array(chi_reps, dtype=int)
    cos_tab = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
    n_chi = len(chi_mat)
    n_p = len(pairs)

    if objective_weights_on_U_sub is None:
        objective_weights_on_U_sub = np.ones(N_U, dtype=float)

    A_ub = np.zeros((n_chi, n_p))
    obj_c = np.zeros(n_p)
    for p_idx, (i, j) in enumerate(pairs):
        ci = coeffs[i]
        vals = cos_tab[(chi_mat @ ci) % 7]
        if i == j:
            A_ub[:, p_idx] = -vals
            obj_c[p_idx] = objective_weights_on_U_sub[i]
        else:
            A_ub[:, p_idx] = -2.0 * vals
            obj_c[p_idx] = objective_weights_on_U_sub[i] + objective_weights_on_U_sub[j]

    # Notice: maximize obj_c @ x => minimize -obj_c @ x, s.t. 1 + A_ub' x >= 0 => A_ub x <= 1
    res = linprog(-obj_c, A_ub=A_ub, b_ub=np.ones(n_chi), bounds=(-1.0, 1.0), method="highs")
    assert res.success, f"LP failed: {res.message}"
    d_vec = np.zeros(N_U)
    d_vec[0] = 1.0
    for p_idx, (i, j) in enumerate(pairs):
        d_vec[i] = res.x[p_idx]
        d_vec[j] = res.x[p_idx]
    min_d_hat = float(np.min(1.0 - A_ub @ res.x))
    assert min_d_hat >= -1e-8
    d_hat0 = float(objective_weights_on_U_sub[0] - res.fun)
    return {
        "n": n_s,
        "dim": dim,
        "size_U": N_U,
        "n_vars": n_p,
        "d_dual": d_vec,
        "U_pts": U_pts,
        "theta_ub_if_unweighted": float(N_U) / d_hat0,
        "d_hat0": d_hat0,
        "min_d_hat": min_d_hat,
    }


def test_deconflicted_overlap_dual() -> dict:
    """Test Conditional-Overlap Deconflicted Dual on:
      1) H_ov6 (dim=4, n=6, overlap [2,3])
      2) True 100% active-free overlapping 12-coord code H_ov12_af (search multiplier perms of H1)
      3) Original H_ov12 (dim=8, n=12, overlap [5,6])
    """
    results = {}

    # 1. H_ov6: Ha=[1,1,2,4] on [0..3], Hb=[2,4,1,3] on [2..5]
    Ha = np.array([[1, 1, 2, 4]], dtype=int)
    Hb = np.array([[2, 4, 1, 3]], dtype=int)
    H_ov6 = np.zeros((2, 6), dtype=int)
    H_ov6[0, 0:4] = Ha
    H_ov6[1, 2:6] = Hb
    B6 = f7_nullspace(H_ov6)
    coeffs6 = np.array(list(itertools.product(range(7), repeat=4)), dtype=int)
    U6 = (coeffs6 @ B6) % 7
    E6 = U6[np.all((U6 == 0) | (U6 == 1) | (U6 == 6), axis=1)]

    # Standard d_a (zero on all non-edges of [0..3])
    da_std = solve_conditional_dual_lp(Ha, free_coords=[])
    map_da = {tuple(u): float(da_std["d_dual"][i]) for i, u in enumerate(da_std["U_pts"])}
    # Build induced weights on U_b for conditional dual d_b^{cond} (free_coords = [0, 1] inside [2,3,4,5]!):
    # Maximize sum_{x in E6} da(x[0:4]) * db_cond(x[2:6])!
    # Wait: group E6 by x[2:6] tuple!
    db_template = solve_conditional_dual_lp(Hb, free_coords=[0, 1])  # just to get U_pts index
    idx_b = {tuple(u): i for i, u in enumerate(db_template["U_pts"])}
    w_for_b = np.zeros(len(db_template["U_pts"]))
    for x in E6:
        w_for_b[idx_b[tuple(x[2:6])]] += map_da[tuple(x[0:4])]
    db_cond = solve_conditional_dual_lp(Hb, free_coords=[0, 1], objective_weights_on_U_sub=w_for_b)
    th_deconf6 = (7 ** 4) / db_cond["d_hat0"]

    # Also test exact alternating optimization (d_a^{cond on [2,3]} <-> d_b^{cond on [0,1]}? No, can't free BOTH on overlap simultaneously!)
    # Wait: WHAT IF on overlap O=[2,3], d_a frees [2] and d_b frees [3] (half-free!!)?!
    # CHECK THAT! If x_2 >= 2: d_b vanishes (since [3] only freed, coord 2 is checked by d_b!).
    # If x_3 >= 2: d_a vanishes (since [2] only freed, coord 3 is checked by d_a!).
    # So EVERY coordinate in [0..5] is checked by AT LEAST ONE of (d_a^{free 3}, d_b^{free 2})!!
    da_f3 = solve_conditional_dual_lp(Ha, free_coords=[3])
    map_da_f3 = {tuple(u): float(da_f3["d_dual"][i]) for i, u in enumerate(da_f3["U_pts"])}
    w_for_b_f0 = np.zeros(len(db_template["U_pts"]))
    for x in E6:
        w_for_b_f0[idx_b[tuple(x[2:6])]] += map_da_f3[tuple(x[0:4])]
    db_f0 = solve_conditional_dual_lp(Hb, free_coords=[0], objective_weights_on_U_sub=w_for_b_f0)
    th_split6 = (7 ** 4) / db_f0["d_hat0"]
    print(f"[H_ov6] exact={743.6180**(1/6):.6f} | SingleBlk=3.245784 | Hadamard=3.186190 | "
          f"CondFullO={th_deconf6**(1/6):.6f} | SplitHalfO={th_split6**(1/6):.6f}")
    results["H_ov6"] = {
        "cond_fullO_rate": th_deconf6 ** (1.0 / 6.0),
        "split_halfO_rate": th_split6 ** (1.0 / 6.0),
    }

    # 2. Construct true 100% active-free overlapping 12-coord code using H1 + permuted/scaled H1 on [5..11]
    H1 = np.array([[2, 2, 0, 0, 4, 1, 0], [3, 4, 4, 2, 1, 0, 1]], dtype=int)
    c4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=int)[1:]
    # Try col flips/scales on second H1 to make H_ov12_af 100% active-free and min_wt >= 4!
    H_ov12_af = None
    best_af_info = None
    rng = np.random.default_rng(7)
    for trial in range(40):
        # Multiply columns of H1 by random nonzero F_7^* scalars (preserving active-freeness of block 2!)
        # Wait: scaling a column by c in F_7^* changes +-3 -> +-3*c (NOT preserving +-3)!
        # ONLY scaling by +-1 (i.e. {1, 6}) and permuting columns preserves active-freeness of H1!
        perm = rng.permutation(7)
        signs = rng.choice([1, 6], size=7)
        H2 = (H1[:, perm] * signs[None, :]) % 7
        Hc = np.zeros((4, 12), dtype=int)
        Hc[0:2, 0:7] = H1
        Hc[2:4, 5:12] = H2
        dv = (c4 @ Hc) % 7
        m_wt = int(np.min(np.sum(dv != 0, axis=1)))
        is_af = bool(np.all(np.any((dv == 3) | (dv == 4), axis=1)))
        if is_af and m_wt >= 4:
            H_ov12_af = Hc
            H2_best = H2
            best_af_info = {"trial": trial, "min_wt": m_wt, "active_free": True, "perm": perm.tolist(), "signs": signs.tolist()}
            break
    if H_ov12_af is None:
        # fallback to original H1 + H1
        H2_best = H1.copy()
        H_ov12_af = np.zeros((4, 12), dtype=int)
        H_ov12_af[0:2, 0:7] = H1
        H_ov12_af[2:4, 5:12] = H2_best
        best_af_info = {"trial": -1, "min_wt": 4, "active_free": False}

    # Enumerate ALL edges E12 of H_ov12_af inside {-1, 0, 1}^{12}
    edges_3_12 = np.array(list(itertools.product((6, 0, 1), repeat=12)), dtype=int)
    E12 = edges_3_12[np.all((edges_3_12 @ H_ov12_af.T) % 7 == 0, axis=1)]

    # Solve standard d1 on H1 ([0..6]) and conditional d2 on H2_best ([5..11])
    d1_std = solve_conditional_dual_lp(H1, free_coords=[])
    d2_std = solve_conditional_dual_lp(H2_best, free_coords=[])
    map_d1 = {tuple(u): float(d1_std["d_dual"][i]) for i, u in enumerate(d1_std["U_pts"])}
    map_d2 = {tuple(u): float(d2_std["d_dual"][i]) for i, u in enumerate(d2_std["U_pts"])}

    # Raw Hadamard
    raw_sum = sum(map_d1[tuple(x[0:7])] * map_d2[tuple(x[5:12])] for x in E12)
    raw_ub_rate = ((7 ** 8) / raw_sum) ** (1.0 / 12.0)

    # Conditional Full-O: d1_std on [0..6], d2_cond with free_coords=[0, 1] on [5..11]!
    idx_u2 = {tuple(u): i for i, u in enumerate(d2_std["U_pts"])}
    w_for_d2 = np.zeros(len(d2_std["U_pts"]))
    for x in E12:
        w_for_d2[idx_u2[tuple(x[5:12])]] += map_d1[tuple(x[0:7])]
    d2_cond = solve_conditional_dual_lp(H2_best, free_coords=[0, 1], objective_weights_on_U_sub=w_for_d2)
    cond_ub_rate = ((7 ** 8) / d2_cond["d_hat0"]) ** (1.0 / 12.0)

    # Alternating refinement: fix d2_cond, optimize d1 with free_coords=[]! (keeps O=[5,6] checked by d1!)
    map_d2c = {tuple(u): float(d2_cond["d_dual"][i]) for i, u in enumerate(d2_cond["U_pts"])}
    idx_u1 = {tuple(u): i for i, u in enumerate(d1_std["U_pts"])}
    w_for_d1 = np.zeros(len(d1_std["U_pts"]))
    for x in E12:
        w_for_d1[idx_u1[tuple(x[0:7])]] += map_d2c[tuple(x[5:12])]
    d1_ref = solve_conditional_dual_lp(H1, free_coords=[], objective_weights_on_U_sub=w_for_d1)
    alt_ub_rate = ((7 ** 8) / d1_ref["d_hat0"]) ** (1.0 / 12.0)

    # Split Half-O: d1 frees coord 6 (overlap[1]), d2 frees coord 0 (overlap[0])!
    d1_f6 = solve_conditional_dual_lp(H1, free_coords=[6])
    map_d1f6 = {tuple(u): float(d1_f6["d_dual"][i]) for i, u in enumerate(d1_f6["U_pts"])}
    w_for_d2_f0 = np.zeros(len(d2_std["U_pts"]))
    for x in E12:
        w_for_d2_f0[idx_u2[tuple(x[5:12])]] += map_d1f6[tuple(x[0:7])]
    d2_f0 = solve_conditional_dual_lp(H2_best, free_coords=[0], objective_weights_on_U_sub=w_for_d2_f0)
    split_ub_rate = ((7 ** 8) / d2_f0["d_hat0"]) ** (1.0 / 12.0)

    single_blk_rate = (d1_std["theta_ub_if_unweighted"] * (TH7 ** 5)) ** (1.0 / 12.0)
    print(f"[H_ov12_af] info={best_af_info} |E12|={len(E12)-1} | SingleBlk={single_blk_rate:.6f} | "
          f"RawHad={raw_ub_rate:.6f} | CondFullO={cond_ub_rate:.6f} | Alt={alt_ub_rate:.6f} | SplitHalfO={split_ub_rate:.6f}")

    results["H_ov12_af"] = {
        **best_af_info,
        "num_edges": int(len(E12) - 1),
        "single_block_rate": single_blk_rate,
        "raw_hadamard_rate": raw_ub_rate,
        "cond_fullO_rate": cond_ub_rate,
        "alt_refined_rate": alt_ub_rate,
        "split_halfO_rate": split_ub_rate,
        "strictly_beats_single_block": min(cond_ub_rate, alt_ub_rate, split_ub_rate) < single_blk_rate - 1e-6,
    }
    return results


def zgal_idempotence_audit() -> dict:
    """Audit Z_Gal = {n1>=1, n2>=1, n3>=1} mass fraction on I_2, I_3, I_4, I_5, I_7,
    and k=3 Boolean Z_Gal exhaustion.
    """
    out = {}
    for fn, label in [
        ("witness_k2_10.json", "I2_10"),
        ("witness_k3_33.json", "I3_33"),
        ("witness_k4_108.json", "I4_108"),
        ("witness_k5_367.json", "I5_367"),
        ("witness_k7_3686.json", "I7_3686"),
    ]:
        with open(CERT_DIR / fn) as f:
            words = np.array(json.load(f)["words"], dtype=int)
        k = words.shape[1]
        N = 7 ** k
        M = len(words)
        f_arr = np.zeros((7,) * k, dtype=float)
        for w in words:
            f_arr[tuple(w)] = 1.0
        f_hat = np.fft.fftn(f_arr)
        mu = (np.abs(f_hat) ** 2) / (N * M)
        # Orbit grids in vectorized way
        grids = np.indices((7,) * k)
        orb = np.minimum(grids, 7 - grids)
        has1 = np.any(orb == 1, axis=0)
        has2 = np.any(orb == 2, axis=0)
        has3 = np.any(orb == 3, axis=0)
        is_zero = np.all(orb == 0, axis=0)
        is_zgal = has1 & has2 & has3
        is_z_only = has3 & (~is_zgal)
        is_zc_nz = (~has3) & (~is_zero)

        m0 = float(np.sum(mu[is_zero]))
        m_zgal = float(np.sum(mu[is_zgal]))
        m_z_non_gal = float(np.sum(mu[is_z_only]))
        m_zc_nz = float(np.sum(mu[is_zc_nz]))
        out[label] = {
            "k": k,
            "M": M,
            "rate": M ** (1.0 / k),
            "m0": m0,
            "m_Z_Gal": m_zgal,
            "m_Z_non_Gal": m_z_non_gal,
            "m_Zc_nz": m_zc_nz,
            "Z_Gal_card_frac": float(np.mean(is_zgal)),
        }
        print(f"  [Z_Gal {label}] m0={m0:.5f}  m_Z_Gal={m_zgal:.5f}  m_Z_nonGal={m_z_non_gal:.5f}  m_Zc_nz={m_zc_nz:.5f}")

    # k=3 Boolean test: Z_Gal has ONLY 48 frequencies!
    # Check if ANY non-trivial Boolean set I subset Z_7^3 has supp(f_hat) subset {0} U Z_Gal!
    # Build cos/sin basis of {0} U Z_Gal (invariant up to Galois sigma_2, sigma_3 too!) -> wait:
    # A real function f: Z_7^3 -> R has f_hat supported on {0} U Z_Gal iff f is orthogonal to ALL 343 - 49 = 294 frequencies in Z_Gal^c!
    # Solve MILP/LP feasibility for f in [0,1]^{343}, sum f = M_target, f_hat[omega] == 0 for omega not in {0} U Z_Gal:
    # Actually check max ||f_proj||_2 or exact integer MILP via scipy.optimize.milp!
    from scipy.optimize import milp, LinearConstraint, Bounds
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)
    orb3 = np.minimum(pts3, 7 - pts3)
    in_zgal_or_0 = np.array([
        np.all(o == 0) or (np.any(o == 1) and np.any(o == 2) and np.any(o == 3))
        for o in orb3
    ])
    bad_freqs = pts3[~in_zgal_or_0]  # 294 frequencies!
    # Real and imag DFT rows for bad_freqs (take cos and sin, using x ~ -x symmetry -> 147 cos + 147 sin = 294 real constraints)
    ang = (2.0 * math.pi / 7.0) * (bad_freqs @ pts3.T)
    A_cos = np.cos(ang)
    A_sin = np.sin(ang)
    # Remove trivial zero rows (like sin(0))
    A_null = np.vstack([A_cos, A_sin])
    # Rank reduction via SVD to keep linearly independent null constraints (294 rows)
    U_s, s_s, Vt_s = np.linalg.svd(A_null, full_matrices=False)
    A_eq_gal = Vt_s[s_s > 1e-8]
    # Test MILP: max sum(f) s.t. A_eq_gal @ f == 0, f in {0, 1}^{343}, f[0]=1, sum f <= 342
    # Wait: IS constraint too? First test ANY non-trivial Boolean set at ALL, WITH and WITHOUT IS constraint!
    c_obj = -np.ones(343)
    # Also add f[0] == 1, sum f <= 342
    A_rows = [A_eq_gal]
    b_lo = [np.zeros(len(A_eq_gal))]
    b_hi = [np.zeros(len(A_eq_gal))]
    row_f0 = np.zeros((1, 343)); row_f0[0, 0] = 1.0
    row_sum = np.ones((1, 343))
    A_tot = np.vstack([A_eq_gal, row_f0, row_sum])
    lo_tot = np.concatenate([np.zeros(len(A_eq_gal)), [1.0, 1.0]])
    hi_tot = np.concatenate([np.zeros(len(A_eq_gal)), [1.0, 342.0]])
    res_milp = milp(
        c=c_obj,
        integrality=np.ones(343),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A_tot, lo_tot, hi_tot),
    )
    max_bool_zgal_only = int(round(-res_milp.fun)) if res_milp.success else 0
    # Now ALSO add clique/edge constraints for C_7^3: f[u] + f[v] <= 1 for u ~ v in C_7^3
    edge_rows = []
    for i, u in enumerate(pts3):
        for d in itertools.product((-1, 0, 1), repeat=3):
            if d == (0, 0, 0):
                continue
            v = (int((u[0] + d[0]) % 7), int((u[1] + d[1]) % 7), int((u[2] + d[2]) % 7))
            j = v[0] * 49 + v[1] * 7 + v[2]
            if i < j:
                er = np.zeros(343); er[i] = 1.0; er[j] = 1.0
                edge_rows.append(er)
    A_edges = np.array(edge_rows)
    A_tot_is = np.vstack([A_tot, A_edges])
    lo_is = np.concatenate([lo_tot, np.zeros(len(A_edges))])
    hi_is = np.concatenate([hi_tot, np.ones(len(A_edges))])
    res_milp_is = milp(
        c=c_obj,
        integrality=np.ones(343),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A_tot_is, lo_is, hi_is),
    )
    max_is_zgal = int(round(-res_milp_is.fun)) if res_milp_is.success else 0
    print(f"  [k=3 Boolean Z_Gal exhaustion] max_any_Boolean_set_in_Z_Gal={max_bool_zgal_only} (success={res_milp.success}), "
          f"max_IS_in_Z_Gal={max_is_zgal} (success={res_milp_is.success})")
    out["k3_boolean_zgal"] = {
        "zgal_freq_count": int(np.sum(in_zgal_or_0)) - 1,
        "max_any_boolean_set": max_bool_zgal_only,
        "any_boolean_feasible": bool(res_milp.success),
        "max_is_in_zgal": max_is_zgal,
        "is_in_zgal_feasible": bool(res_milp_is.success),
    }
    return out


def main():
    t0 = time.time()
    print("=== Cycle 34 Track 1B: Deconflicted Subcode Dual & Z_Gal Idempotence Audit ===")
    part1 = test_deconflicted_overlap_dual()
    part2 = zgal_idempotence_audit()
    out = {"deconflicted_dual": part1, "zgal_idempotence": part2, "elapsed_sec": time.time() - t0}
    with open(OUT_DIR / "option1_deconflicted_dual_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved option1_deconflicted_dual_results.json in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
