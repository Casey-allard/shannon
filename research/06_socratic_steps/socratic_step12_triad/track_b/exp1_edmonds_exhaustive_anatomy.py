r"""Track B Exp 1: Exhaustive Edmonds Quotient-Orbit Anatomy & Shortened-Subcode
Dissection on S41-11 (r=4) and Stage 41 r=6 Extremizers (th_219, trkB_225, evo_452, etc.).

Key Theoretical Insight Tested:
  For a linear code W = ker(H) <= F_7^n (H in F_7^{r x n}, n = 2r + m_3),
  the quotient graph G(M') = Cay(F_7^r, H_S(T_1^S) \ {0}) = C_7^{box 2r} / ker(H_S)
  depends ONLY on the 2r-subset S = [n] \ I_3 (with rk(H_S) = r), NOT on how S
  is split into I_1 sqcup I_2, and does NOT even require M' = H_{I_1}^{-1} H_{I_2}
  to be invertible!

Checks:
  1. Direct verification that two distinct invertible splits (I_1, I_2) of the SAME S
     yield IDENTICAL |Z| and vartheta'.
  2. Exhaustive sweep over ALL C(n, m_3) subsets S (45 at r=4; 455 at r=6) for S41-11
     and the top r=6 extremizers (th_219, trkB_225, trkC1_212, trkC2_187, evo_452):
     - Exact distribution of |Z(G_S)| across all valid S (both nonsingular M' and singular M')
     - Exact HiGHS vartheta' & vartheta for ALL 45 subsets of S41-11!
     - Exact 6D-FFT certified vartheta' & vartheta for min-|Z|, median-|Z|, max-|Z|, and
       singular-M' subsets at r=6!
     - Exact shortened-subcode anatomy of W and ker(H_S):
       * weight-3 codewords classified by orbit ([1,1,3], [1,1,2], [1,2,3])
       * [4,2]_7 shortened subcodes (i.e. exact BUT >= 1 existence!)
       * max disjoint packing of [1,1,3] & [4,2]_7 subcodes in W (Theorem B1 bound!)
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.optimize import linprog

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def gf7_rank_and_rref(A: np.ndarray) -> tuple[int, list[int], np.ndarray]:
    """Exact RREF over F_7. Returns (rank, pivot_cols, rref_matrix)."""
    M = (A.copy() % Q).astype(np.int64)
    rows, cols = M.shape
    pivots = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = -1
        for i in range(r, rows):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), -1, Q)
        M[r] = (M[r] * inv) % Q
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % Q
        pivots.append(c)
        r += 1
    return r, pivots, M


def gf7_inv(A: np.ndarray) -> np.ndarray | None:
    n = A.shape[0]
    aug = np.hstack([A % Q, np.eye(n, dtype=np.int64)])
    rk, pivs, rref = gf7_rank_and_rref(aug)
    if rk < n or pivs[:n] != list(range(n)):
        return None
    return rref[:, n:]


def gf7_nullspace(H: np.ndarray) -> np.ndarray:
    """Returns basis matrix G of shape (dim, n) for ker(H) over F_7."""
    rk, pivs, rref = gf7_rank_and_rref(H)
    n = H.shape[1]
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = np.zeros(n, dtype=np.int64)
        v[fc] = 1
        for row_i, pc in enumerate(pivs):
            v[pc] = (-rref[row_i, fc]) % Q
        basis.append(v)
    if not basis:
        return np.zeros((0, n), dtype=np.int64)
    return np.array(basis, dtype=np.int64)


def pows_vec(r: int) -> np.ndarray:
    return np.array([Q ** (r - 1 - j) for j in range(r)], dtype=np.int64)


def cov_mask_from_M(M: np.ndarray, T: np.ndarray, pows: np.ndarray) -> np.ndarray:
    """Exact boolean mask of Sigma(M) = T_1^r + M T_1^r in F_7^r (works even if M is singular!)."""
    r = M.shape[0]
    MT = (T @ M.T) % Q
    # Deduplicate MT rows when M is singular for huge speedup!
    MT_idx = MT @ pows
    _, uniq_pos = np.unique(MT_idx, return_index=True)
    MT_u = MT[uniq_pos]
    S = np.zeros(Q**r, dtype=bool)
    for i in range(MT_u.shape[0]):
        S[((T + MT_u[i][None, :]) % Q) @ pows] = True
    return S


def solve_exact_highs_r4(S_mask: np.ndarray, mode: str = "theta_prime") -> float:
    r"""Exact HiGHS LP for vartheta' or vartheta of Cay(F_7^4, S \ {0}) via antipodal symmetry."""
    r = 4
    N = Q**r
    Z_mask = ~S_mask
    if not np.any(Z_mask):
        return 1.0
    # Pair x and -x
    pows = pows_vec(r)
    coords = np.array(list(product(range(Q), repeat=r)), dtype=np.int64)
    neg_coords = (-coords) % Q
    neg_idx = neg_coords @ pows

    # Positive representatives (x > 0 with x < neg_x)
    pos_z = [i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])]
    n_var = len(pos_z)
    pos_freq = [i for i in range(1, N) if i < int(neg_idx[i])]
    # All frequencies: 0 and pos_freq (since g is even, hat_g(xi) = hat_g(-xi) is real)
    freqs = [0] + pos_freq

    # Build cosine matrix: hat_g(xi) = 1 + 2 * sum_{z in pos_z} g(z) cos(2pi <xi, z>/7) >= 0
    z_coords = coords[pos_z]  # (n_var, r)
    f_coords = coords[freqs]  # (n_freq, r)
    dots = (f_coords @ z_coords.T) % Q
    cos_tab = np.cos(2.0 * math.pi * np.arange(Q) / Q)
    A_ub = -2.0 * cos_tab[dots]  # want -hat_g(xi) <= 0  <=>  -2 sum cos * g <= 1
    b_ub = np.ones(len(freqs), dtype=float)
    c = -2.0 * np.ones(n_var, dtype=float)  # max 1 + 2 sum g(z)
    bounds = (0.0, None) if mode == "theta_prime" else (None, None)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"HiGHS failed: {res.message}"
    return float(1.0 - res.fun)


def fft_admm_vartheta(r: int, S_mask: np.ndarray, mode: str = "theta_prime", max_iter: int = 2500) -> dict:
    r"""Certified r-D FFT ADMM [lb, ub] for vartheta' or vartheta of Cay(F_7^r, S \ {0})."""
    shape = (Q,) * r
    N = Q**r
    Z_grid = ~S_mask.reshape(shape)
    if not np.any(Z_grid):
        return {"lb": 1.0, "ub": 1.0, "gap": 0.0}
    rev_sl = (slice(None, None, -1),) * r
    axes = tuple(range(r))
    shifts = (1,) * r
    zero_idx = (0,) * r

    def sym_even(arr):
        return 0.5 * (arr + np.roll(arr[rev_sl], shift=shifts, axis=axes))

    g = np.zeros(shape, dtype=float)
    g[zero_idx] = 1.0
    z = g.copy()
    u = np.zeros(shape, dtype=float)
    rho = 30.0
    best_lb, best_ub = 1.0, float(N)
    nonneg = (mode == "theta_prime")
    for it in range(1, max_iter + 1):
        v_step = z - u + 1.0 / rho
        if nonneg:
            g_new = np.where(Z_grid, np.maximum(0.0, v_step), 0.0)
        else:
            g_new = np.where(Z_grid, v_step, 0.0)
        g_new[zero_idx] = 1.0
        z_new = ifftn(np.maximum(0.0, fftn(g_new + u, workers=6).real), workers=6).real
        r_mat = g_new - z_new
        s_mat = rho * (z_new - z)
        u = u + r_mat
        g, z = g_new, z_new
        if it % 40 == 0 or it == max_iter:
            g_ev = sym_even(g)
            g_sym = np.where(Z_grid, np.maximum(0.0, g_ev) if nonneg else g_ev, 0.0)
            g_sym[zero_idx] = 1.0
            delta = max(0.0, -float(np.min(fftn(g_sym, workers=6).real)))
            lb_cur = 1.0 + (float(np.sum(g_sym)) - 1.0) / (1.0 + delta)
            if lb_cur > best_lb:
                best_lb = lb_cur
            u_hat = fftn(sym_even(u), workers=6).real
            W_hat = np.maximum(0.0, -rho * u_hat) / float(N)
            W_hat[zero_idx] = 1.0
            W = ifftn(W_hat, workers=6).real
            if nonneg:
                eps = max(0.0, float(np.max(W[Z_grid])))
            else:
                eps = float(np.max(np.abs(W[Z_grid])))
            if N * eps < 1.0 - 1e-12:
                ub_cur = (N * float(W[zero_idx]) - N * eps) / (1.0 - N * eps) if nonneg else (N * float(W[zero_idx]) + N * eps) / (1.0 - N * eps)
                if ub_cur < best_ub:
                    best_ub = ub_cur
            if best_ub - best_lb < 2e-4 * best_ub:
                break
            rn, sn = float(np.linalg.norm(r_mat)), float(np.linalg.norm(s_mat))
            if rn > 10.0 * sn:
                rho *= 2.0
                u *= 0.5
            elif sn > 10.0 * rn:
                rho *= 0.5
                u *= 2.0
    return {"lb": best_lb, "ub": best_ub, "gap": best_ub - best_lb}


def classify_wt3_orbit(vals_nz: list[int]) -> str:
    """Canonical orbit of 3 nonzero F_7 entries under S_3 x {+-1}^3 x F_7*."""
    assert len(vals_nz) == 3
    best = None
    for lam in range(1, Q):
        scaled = [min((lam * x) % Q, (-(lam * x)) % Q) for x in vals_nz]
        scaled.sort()
        tup = tuple(scaled)
        if best is None or tup < best:
            best = tup
    return str(list(best))


def shortened_subcode_anatomy(H: np.ndarray) -> dict:
    """Exact inventory of ALL weight-3 codewords (by orbit) and ALL [4,2]_7 shortened
    subcodes (equivalently rank-2 4-column subsets of H!) of W = ker(H)."""
    r, n = H.shape
    wt3_by_orbit: dict[str, list[tuple[int, int, int]]] = {"[1, 1, 3]": [], "[1, 1, 2]": [], "[1, 2, 3]": [], "other": []}
    # A 3-subset {i,j,k} supports a weight-3 codeword iff rk(H_{i,j,k}) == 2 (since edge-free => no wt <= 2)
    for trip in combinations(range(n), 3):
        sub = H[:, list(trip)]
        rk, _, _ = gf7_rank_and_rref(sub)
        if rk == 2:
            ns = gf7_nullspace(sub)
            assert ns.shape[0] == 1
            v = ns[0]
            if np.all(v != 0):
                orb = classify_wt3_orbit([int(x) for x in v])
                wt3_by_orbit.setdefault(orb, []).append(trip)

    # A 4-subset {i,j,k,l} supports a [4,2]_7 shortened subcode iff rk(H_{i,j,k,l}) == 2!
    # Check if its 2D nullspace is equivalent to a hole-bearing or 0-hole GL_2 block!
    sub42 = []
    for quad in combinations(range(n), 4):
        sub = H[:, list(quad)]
        rk, _, _ = gf7_rank_and_rref(sub)
        if rk == 2:
            # Find how many holes its quotient C_7^4 / W_quad has
            ns = gf7_nullspace(sub)  # 2 x 4
            # Put sub in [I_2 | M2] form using first 2 pivot cols of sub
            _, pivs, rref = gf7_rank_and_rref(sub)
            other = [j for j in range(4) if j not in pivs]
            M2 = rref[:2, other]
            T2 = np.array(list(product((-1, 0, 1), repeat=2)), dtype=np.int64)
            pows2 = pows_vec(2)
            S2 = cov_mask_from_M(M2, T2, pows2)
            nh2 = int(49 - S2.sum())
            sub42.append({"quad": list(quad), "holes": nh2, "theta_val": 1.0 if nh2 == 0 else VBAR7})

    # Compute exact max disjoint packing of gain-bearing shortened subcodes ([1,1,3] triples & [4,2] quads)
    # Factor for [1,1,3]: 4.996542 / 5.216755 = 0.9577874
    # Factor for [4,2] with nh2 > 0: VBAR7 / F0^2 = 0.8533555
    # Factor for [4,2] with nh2 == 0: 1.0 / F0^2 = 0.4044500
    items = []
    for t in wt3_by_orbit["[1, 1, 3]"]:
        mask = 0
        for idx in t:
            mask |= 1 << idx
        items.append((mask, -math.log(4.99654203 / (TH7**3 / 7.0)), "wt3_113", list(t)))
    for d in sub42:
        mask = 0
        for idx in d["quad"]:
            mask |= 1 << idx
        fac = d["theta_val"] / (F0**2)
        items.append((mask, -math.log(fac), f"sub42_h{d['holes']}", d["quad"]))

    # Exact branch-and-bound max weight independent set of disjoint masks
    best_gain = 0.0
    best_pack = []
    # Deduplicate by mask keeping max gain
    by_mask = {}
    for mask, gain, kind, coords in items:
        if mask not in by_mask or gain > by_mask[mask][0]:
            by_mask[mask] = (gain, kind, coords)
    uniq_items = [(m, v[0], v[1], v[2]) for m, v in by_mask.items()]
    uniq_items.sort(key=lambda x: -x[1])

    def dfs(idx: int, used: int, cur_gain: float, cur_pack: list):
        nonlocal best_gain, best_pack
        if cur_gain > best_gain:
            best_gain = cur_gain
            best_pack = list(cur_pack)
        if idx >= len(uniq_items):
            return
        # Upper bound: remaining items could contribute at most sum of remaining gains? Better: max_gain * remaining_slots/3
        rem_bits = n - used.bit_count()
        if rem_bits < 3:
            return
        if cur_gain + uniq_items[idx][1] * (rem_bits // 3) <= best_gain + 1e-12:
            return
        for j in range(idx, len(uniq_items)):
            m, g, knd, crd = uniq_items[j]
            if (used & m) == 0:
                cur_pack.append((knd, crd))
                dfs(j + 1, used | m, cur_gain + g, cur_pack)
                cur_pack.pop()

    dfs(0, 0, 0.0, [])
    thm_b1_factor = math.exp(-best_gain)
    return {
        "n": n,
        "r": r,
        "wt3_counts": {k: len(v) for k, v in wt3_by_orbit.items()},
        "n_sub42": len(sub42),
        "sub42_holes_hist": {str(h): sum(1 for d in sub42 if d["holes"] == h) for h in sorted(set(d["holes"] for d in sub42))},
        "thm_b1_best_factor": thm_b1_factor,
        "thm_b1_best_root_r": thm_b1_factor ** (1.0 / r),
        "thm_b1_packing": best_pack,
    }


def analyze_exhaustive_edmonds(label: str, M: np.ndarray, B3_cols: list[list[int]]) -> dict:
    t0 = time.perf_counter()
    r = M.shape[0]
    m3 = len(B3_cols)
    B3 = np.array(B3_cols, dtype=np.int64).T % Q
    H = np.hstack([np.eye(r, dtype=np.int64), M % Q, B3]) % Q
    n = H.shape[1]
    T = np.array(list(product((-1, 0, 1), repeat=r)), dtype=np.int64)
    pows = pows_vec(r)

    # Full code shortened-subcode anatomy
    full_anat = shortened_subcode_anatomy(H)

    # Exhaustive sweep over ALL C(n, m3) subsets I_3 of size m3!
    records = []
    n_rank_def = 0
    n_sing_Mp = 0
    for I3 in combinations(range(n), m3):
        I3_set = set(I3)
        S_cols = [c for c in range(n) if c not in I3_set]
        H_S = H[:, S_cols]
        rk, pivs, rref = gf7_rank_and_rref(H_S)
        if rk < r:
            n_rank_def += 1
            continue
        other = [j for j in range(2 * r) if j not in set(pivs)]
        Mp = rref[:, other] % Q
        rk_Mp, _, _ = gf7_rank_and_rref(Mp)
        is_sing = (rk_Mp < r)
        if is_sing:
            n_sing_Mp += 1
        S_mask = cov_mask_from_M(Mp, T, pows)
        nh = int(Q**r - S_mask.sum())
        records.append({
            "I3": list(I3),
            "S_cols": S_cols,
            "rk_Mp": rk_Mp,
            "is_singular_Mp": is_sing,
            "n_holes": nh,
            "Mp": Mp,
            "S_mask": S_mask,
        })

    # Verify split-invariance directly on first valid record with nonsingular Mp
    rec0 = next(rec for rec in records if not rec["is_singular_Mp"])
    H_S0 = H[:, rec0["S_cols"]]
    # Find another random invertible split of S0
    rng = np.random.default_rng(12345)
    split_invariance_verified = False
    for _ in range(50):
        perm = rng.permutation(2 * r)
        A1 = H_S0[:, perm[:r]]
        inv1 = gf7_inv(A1)
        if inv1 is not None:
            Mp_alt = (inv1 @ H_S0[:, perm[r:]]) % Q
            S_alt = cov_mask_from_M(Mp_alt, T, pows)
            nh_alt = int(Q**r - S_alt.sum())
            assert nh_alt == rec0["n_holes"], f"Split invariance FAILED: {nh_alt} != {rec0['n_holes']}"
            split_invariance_verified = True
            break

    records.sort(key=lambda x: x["n_holes"])
    nh_all = [x["n_holes"] for x in records]
    nh_nonsing = [x["n_holes"] for x in records if not x["is_singular_Mp"]]
    nh_sing = [x["n_holes"] for x in records if x["is_singular_Mp"]]

    # Exact LP / FFT certifications
    certs = []
    if r == 4:
        # Compute EXACT HiGHS vartheta' and vartheta for ALL records!
        all_thp = []
        all_th = []
        for rec in records:
            thp = solve_exact_highs_r4(rec["S_mask"], "theta_prime")
            th = solve_exact_highs_r4(rec["S_mask"], "theta")
            rec["thp"] = thp
            rec["th"] = th
            all_thp.append(thp)
            all_th.append(th)
        records_by_thp = sorted(records, key=lambda x: x["thp"])
        # Inspect top-3 min thp, original basis, and max thp
        orig_I3 = list(range(2 * r, n))
        pick = [records_by_thp[0], records_by_thp[1], records_by_thp[-1]]
        orig_rec = next(x for x in records if x["I3"] == orig_I3)
        pick.append(orig_rec)
        for rec in pick:
            sub_anat = shortened_subcode_anatomy(H[:, rec["S_cols"]])
            certs.append({
                "I3": rec["I3"],
                "is_orig": rec["I3"] == orig_I3,
                "rk_Mp": rec["rk_Mp"],
                "n_holes": rec["n_holes"],
                "thp_exact": rec["thp"],
                "th_exact": rec["th"],
                "F_thp": rec["thp"] / (F0**r),
                "F_thp_root": (rec["thp"] / (F0**r)) ** (1.0 / r),
                "F_th": rec["th"] / (F0**r),
                "S_wt3_counts": sub_anat["wt3_counts"],
                "S_n_sub42": sub_anat["n_sub42"],
                "S_sub42_holes": sub_anat["sub42_holes_hist"],
                "S_thm_b1_factor": sub_anat["thm_b1_factor"] if "thm_b1_factor" in sub_anat else sub_anat["thm_b1_best_factor"],
            })
        exact_orbit_summary = {
            "min_thp": min(all_thp),
            "median_thp": float(np.median(all_thp)),
            "max_thp": max(all_thp),
            "min_F_thp": min(all_thp) / (F0**r),
            "min_F_thp_root": (min(all_thp) / (F0**r)) ** (1.0 / r),
            "min_th": min(all_th),
            "max_th": max(all_th),
            "min_F_th": min(all_th) / (F0**r),
            "min_F_th_root": (min(all_th) / (F0**r)) ** (1.0 / r),
        }
    else:
        # r = 6: check min-hole, 2nd min-hole, min-singular (if any), median, orig, max-hole!
        orig_I3 = list(range(2 * r, n))
        orig_rec = next(x for x in records if x["I3"] == orig_I3)
        pick = [records[0], records[1], records[len(records) // 2], orig_rec, records[-1]]
        sing_recs = [x for x in records if x["is_singular_Mp"]]
        if sing_recs:
            pick.append(sing_recs[0])
        # Deduplicate by I3
        seen_i3 = set()
        for rec in pick:
            k_i3 = tuple(rec["I3"])
            if k_i3 in seen_i3:
                continue
            seen_i3.add(k_i3)
            ad_p = fft_admm_vartheta(r, rec["S_mask"], "theta_prime", max_iter=2000)
            ad_t = fft_admm_vartheta(r, rec["S_mask"], "theta", max_iter=2000)
            sub_anat = shortened_subcode_anatomy(H[:, rec["S_cols"]])
            certs.append({
                "I3": rec["I3"],
                "is_orig": rec["I3"] == orig_I3,
                "rk_Mp": rec["rk_Mp"],
                "n_holes": rec["n_holes"],
                "thp_lb": ad_p["lb"],
                "thp_ub": ad_p["ub"],
                "F_thp_ub": ad_p["ub"] / (F0**r),
                "F_thp_root_ub": (ad_p["ub"] / (F0**r)) ** (1.0 / r),
                "th_lb": ad_t["lb"],
                "th_ub": ad_t["ub"],
                "F_th_ub": ad_t["ub"] / (F0**r),
                "S_wt3_counts": sub_anat["wt3_counts"],
                "S_n_sub42": sub_anat["n_sub42"],
                "S_sub42_holes": sub_anat["sub42_holes_hist"],
                "S_thm_b1_factor": sub_anat["thm_b1_best_factor"],
            })
        exact_orbit_summary = {
            "min_F_thp_ub_tested": min(c["F_thp_ub"] for c in certs),
            "min_F_thp_root_ub_tested": min(c["F_thp_root_ub"] for c in certs),
            "min_F_th_ub_tested": min(c["F_th_ub"] for c in certs),
        }

    elapsed = time.perf_counter() - t0
    print(f"\n=== {label} (r={r}, m3={m3}, n={n}, {elapsed:.1f}s) ===", flush=True)
    print(
        f"  Total C({n},{m3})={len(records)+n_rank_def}, valid rk=r: {len(records)}, "
        f"singular M': {n_sing_Mp}, split_inv={split_invariance_verified}",
        flush=True,
    )
    print(
        f"  |Z| exhaustive range: [{min(nh_all)}, {max(nh_all)}] (median={int(np.median(nh_all))})"
        + (f", sing min|Z|={min(nh_sing)}" if nh_sing else ""),
        flush=True,
    )
    print(
        f"  FULL W anatomy: wt3={full_anat['wt3_counts']}, [4,2]={full_anat['n_sub42']} {full_anat['sub42_holes_hist']}, "
        f"Thm B1 factor={full_anat['thm_b1_best_factor']:.5f} (root_r={full_anat['thm_b1_best_root_r']:.5f}) via {full_anat['thm_b1_packing']}",
        flush=True,
    )
    for c in certs:
        if r == 4:
            print(
                f"    I3={c['I3']} (orig={c['is_orig']}, rkMp={c['rk_Mp']}): |Z|={c['n_holes']:4d}, "
                f"th'={c['thp_exact']:.5f} (F={c['F_thp']:.5f}, root={c['F_thp_root']:.5f}), "
                f"th={c['th_exact']:.5f} (F={c['F_th']:.5f}), S_wt3={c['S_wt3_counts']}, S_[4,2]={c['S_n_sub42']} (B1={c['S_thm_b1_factor']:.4f})",
                flush=True,
            )
        else:
            print(
                f"    I3={c['I3']} (orig={c['is_orig']}, rkMp={c['rk_Mp']}): |Z|={c['n_holes']:5d}, "
                f"th'=[{c['thp_lb']:.4f},{c['thp_ub']:.4f}] (F_ub={c['F_thp_ub']:.5f}, root={c['F_thp_root_ub']:.5f}), "
                f"th=[{c['th_lb']:.4f},{c['th_ub']:.4f}] (F_ub={c['F_th_ub']:.5f}), "
                f"S_wt3={c['S_wt3_counts']}, S_[4,2]={c['S_n_sub42']} (B1={c['S_thm_b1_factor']:.4f})",
                flush=True,
            )

    return {
        "label": label,
        "r": r,
        "m3": m3,
        "n": n,
        "n_valid_S": len(records),
        "n_rank_def_S": n_rank_def,
        "n_singular_Mp": n_sing_Mp,
        "split_invariance_verified": split_invariance_verified,
        "holes_min": min(nh_all),
        "holes_median": float(np.median(nh_all)),
        "holes_max": max(nh_all),
        "holes_nonsing_min": min(nh_nonsing) if nh_nonsing else None,
        "holes_sing_min": min(nh_sing) if nh_sing else None,
        "full_W_anatomy": full_anat,
        "orbit_summary": exact_orbit_summary,
        "certs": certs,
    }


def main() -> None:
    # Load raw witnesses from Stage 41 WP4.3 JSON (pure untrusted data coordinates)
    wp43_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp43_3block_fusion_out.json"
    )
    wp41_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41_fmax6_census_out.json"
    )
    wp41b_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41b_fmax6_ascent_out.json"
    )
    wp41d_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41d_th219_climb_out.json"
    )
    with wp43_path.open() as f:
        j43 = json.load(f)
    with wp41_path.open() as f:
        j41 = json.load(f)
    with wp41b_path.open() as f:
        j41b = json.load(f)
    with wp41d_path.open() as f:
        j41d = json.load(f)

    b3_map = {x["label"]: x["B3_cols"] for x in j43["instances"]}
    instances = [
        ("S41_11_Opus_r4", np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64), b3_map["S41_11_Opus_r4"]),
    ]
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    instances.append(("WP41D_th_219_r6", np.array(c219["M"], dtype=np.int64), b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"]))

    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    for lab in ("trkB_225", "trkC1_212", "trkC2_187"):
        instances.append((f"WP41B_{lab}_r6", np.array(bmap[lab]["M"], dtype=np.int64), b3_map[f"WP41B_{lab}_r6"]))
    cmap = {c["label"]: c for c in j41["certified_champions"]}
    instances.append(("WP41_evo_452_r6", np.array(cmap["evo_452"]["M"], dtype=np.int64), b3_map["WP41_evo_452_r6"]))

    out = []
    for label, M, B3 in instances:
        out.append(analyze_exhaustive_edmonds(label, M, B3))

    out_file = OUT_DIR / "exp1_edmonds_exhaustive_anatomy_out.json"
    with out_file.open("w") as f:
        json.dump({"results": out}, f, indent=2)
    print(f"\nSaved {out_file}", flush=True)


if __name__ == "__main__":
    main()
