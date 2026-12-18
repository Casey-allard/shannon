#!/usr/bin/env python3
"""
Probe 2A: High-d Asymptotic Constructions on T_{3.5}^d (Zero baseR5 dependency)
  (i)  5/7-Warped Non-Uniform Beatty & Multi-Modulus Towers (d = 6, 7, 8, 9, 10, 12, 14)
  (ii) Non-Convex Multi-Frequency Harmonic Torus Windows W subset T^m (m = 2, 3)
       paired with dense non-Korobov circulant / skew-circulant / multi-generator lattices
       under exact Baumert floor rounding floor(x) mod 7 (0 conflicts verified!).
"""

import json
import math
import time
import numpy as np

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAVE26_LB = 3.258840066218353

W1_LOVASZ = np.array([
    1.0,
    0.8019377358048383,
    0.35689586789220944,
    0.0,
    0.0,
    0.35689586789220944,
    0.8019377358048383,
], dtype=np.float64)

OMEGA7 = np.exp(2j * np.pi * np.arange(7) / 7.0)


def c7_is_independent_exact(pts: np.ndarray) -> tuple[bool, int, int]:
    """Exact verification (for moderate N <= 15000) of 0 duplicates and 0 C_7^d edges."""
    N, d = pts.shape
    pts_mod = pts % 7
    # Check duplicates via lexicographic sort
    order = np.lexsort(pts_mod.T[::-1])
    sorted_pts = pts_mod[order]
    dups = int(np.sum(np.all(sorted_pts[1:] == sorted_pts[:-1], axis=1)))
    if dups > 0:
        return False, dups, -1
    # Check edges in chunks
    edges = 0
    chunk = 512
    for i in range(0, N, chunk):
        A = pts_mod[i:i + chunk]  # (c, d)
        # Compare against j >= i
        B = pts_mod[i:]  # (N-i, d)
        # diff in {0, 1, 6} means adjacent or equal in that coord
        # For a C_7^d edge, ALL coordinates have diff in {0, 1, 6}
        diff = (A[:, None, :] - B[None, :, :]) % 7
        adj_coord = (diff == 0) | (diff == 1) | (diff == 6)
        adj_all = np.all(adj_coord, axis=2)
        # Mask out self and lower triangle in the first chunk block
        c_len = A.shape[0]
        for r in range(c_len):
            adj_all[r, :r + 1] = False
        e_cnt = int(np.sum(adj_all))
        edges += e_cnt
        if edges > 0:
            return False, 0, edges
    return True, 0, 0


def compute_fourier_metrics(pts: np.ndarray, max_n_2d: int = 250000) -> dict:
    """Compute exact 1D+2D Fourier bleed (effMult = 1 + E1 + E2), maxF/M (1D+2D), leak012."""
    M, d = pts.shape
    leak012 = (THETA_C7 ** d) / float(M) - 1.0
    if M == 0:
        return {"effMult": None, "maxF_over_M_12": None, "leak012": leak012}

    # Exact 1D modes via bincount
    e1 = 0.0
    b1_lovasz = 0.0
    maxF = 0.0
    for i in range(d):
        cnt = np.bincount(pts[:, i], minlength=7).astype(np.float64)
        F = np.abs(np.fft.fft(cnt)) / M
        for k in range(1, 7):
            v = float(F[k])
            if v > maxF:
                maxF = v
            e1 += v * v
            b1_lovasz += W1_LOVASZ[k] * v * v

    # Exact 2D modes via 7x7 histogram (O(d^2 * M) fast!)
    e2 = None
    b2_lovasz = None
    if M <= max_n_2d:
        e2 = 0.0
        b2_lovasz = 0.0
        for i in range(d):
            pi = pts[:, i]
            for j in range(i + 1, d):
                idx = pi * 7 + pts[:, j]
                hist = np.bincount(idx, minlength=49).reshape(7, 7).astype(np.float64)
                F2 = np.abs(np.fft.fft2(hist)) / M
                sub = F2[1:, 1:]
                m2 = float(np.max(sub))
                if m2 > maxF:
                    maxF = m2
                e2 += float(np.sum(sub * sub))
                W2 = np.outer(W1_LOVASZ[1:], W1_LOVASZ[1:])
                b2_lovasz += float(np.sum(W2 * (sub * sub)))
        eff_mult = 1.0 + e1 + e2
    else:
        eff_mult = None

    return {
        "E1": round(e1, 6),
        "E2": round(e2, 6) if e2 is not None else None,
        "effMult": round(eff_mult, 6) if eff_mult is not None else None,
        "bleed12_lovasz": round(b1_lovasz + b2_lovasz, 6) if b2_lovasz is not None else None,
        "maxF_over_M_12": round(maxF, 6),
        "leak012": round(leak012, 6),
    }


def compute_product_fourier_metrics(block_pts_list: list[np.ndarray]) -> dict:
    """
    Exact 1D+2D Fourier metrics for a Cartesian product S = B_1 x B_2 x ... x B_t
    in O(sum |B_i| d_i^2) time — works even when |S| > 10^8!
    For S = prod B_r:
      - 1D mode in block r: F_S(k) = F_{B_r}(k)
      - 2D mode within block r: F_S(k_i, k_j) = F_{B_r}(k_i, k_j)
      - 2D mode across blocks r != s: F_S(k_i, k_j) = F_{B_r}(k_i) * F_{B_s}(k_j)
    """
    d_total = sum(b.shape[1] for b in block_pts_list)
    M_total = 1
    for b in block_pts_list:
        M_total *= b.shape[0]
    leak012 = (THETA_C7 ** d_total) / float(M_total) - 1.0

    # Compute per-block 1D spectra (shape (d_r, 7)) and intra-block 2D energy
    f1_list = []
    e1 = 0.0
    e2 = 0.0
    b1_lov = 0.0
    b2_lov = 0.0
    maxF = 0.0

    for B in block_pts_list:
        Mb, db = B.shape
        F1_b = np.zeros((db, 7), dtype=np.float64)
        for i in range(db):
            cnt = np.bincount(B[:, i], minlength=7).astype(np.float64)
            F1_b[i] = np.abs(np.fft.fft(cnt)) / Mb
            for k in range(1, 7):
                v = float(F1_b[i, k])
                if v > maxF:
                    maxF = v
                e1 += v * v
                b1_lov += W1_LOVASZ[k] * v * v
        f1_list.append(F1_b)
        for i in range(db):
            for j in range(i + 1, db):
                hist = np.bincount(B[:, i] * 7 + B[:, j], minlength=49).reshape(7, 7).astype(np.float64)
                F2 = np.abs(np.fft.fft2(hist)) / Mb
                sub = F2[1:, 1:]
                m2 = float(np.max(sub))
                if m2 > maxF:
                    maxF = m2
                e2 += float(np.sum(sub * sub))
                W2 = np.outer(W1_LOVASZ[1:], W1_LOVASZ[1:])
                b2_lov += float(np.sum(W2 * (sub * sub)))

    # Cross-block 2D modes: F(k_i, k_j) = F1_r(i, k_i) * F1_s(j, k_j)
    nb = len(f1_list)
    W2 = np.outer(W1_LOVASZ[1:], W1_LOVASZ[1:])
    for r in range(nb):
        for s in range(r + 1, nb):
            Fr = f1_list[r][:, 1:]  # (dr, 6)
            Fs = f1_list[s][:, 1:]  # (ds, 6)
            for i in range(Fr.shape[0]):
                for j in range(Fs.shape[0]):
                    sub = np.outer(Fr[i], Fs[j])
                    m2 = float(np.max(sub))
                    if m2 > maxF:
                        maxF = m2
                    e2 += float(np.sum(sub * sub))
                    b2_lov += float(np.sum(W2 * (sub * sub)))

    return {
        "E1": round(e1, 6),
        "E2": round(e2, 6),
        "effMult": round(1.0 + e1 + e2, 6),
        "bleed12_lovasz": round(b1_lov + b2_lov, 6),
        "maxF_over_M_12": round(maxF, 6),
        "leak012": round(leak012, 6),
    }


def make_c7_pow2_10() -> np.ndarray:
    """Exact optimal C_7^2 (10 points) via Baumert lattice a=(1, 3) mod 10."""
    # (0,0),(0,2),(0,4),(1,6),(2,1),(2,3),(3,5),(4,0),(4,2),(5,4) - wait check Baumert:
    # Let's generate exact M=10 Korobov/Baumert: floor(7*n*(1,3)/10) mod 7
    n = np.arange(10)
    pts = np.stack([(7 * n * 1) // 10, (7 * n * 3) // 10], axis=1) % 7
    ok, dups, edges = c7_is_independent_exact(pts)
    assert ok and len(pts) == 10, f"C7^2 failed: {ok} {dups} {edges}"
    return pts


def make_c7_pow3_33() -> np.ndarray:
    """Exact optimal C_7^3 (33 points) via Z_3 cyclic-shift orbits on C_7^3 (119 orbits)."""
    coords = np.array([(x, y, z) for x in range(7) for y in range(7) for z in range(7)], dtype=np.int64)
    seen = {}
    valid_orbs = []
    for pt in coords:
        t = tuple(pt)
        if t in seen:
            continue
        orb = []
        cur = t
        for _ in range(3):
            if cur not in orb:
                orb.append(cur)
            cur = (cur[1], cur[2], cur[0])
        for x in orb:
            seen[x] = len(valid_orbs)
        oarr = np.array(orb, dtype=np.int64)
        if len(oarr) == 1:
            valid_orbs.append(oarr)
        else:
            d0 = (oarr[:, None, :] - oarr[None, :, :]) % 7
            a0 = np.all((d0 == 0) | (d0 == 1) | (d0 == 6), axis=2)
            np.fill_diagonal(a0, False)
            if not np.any(a0):
                valid_orbs.append(oarr)
    n_o = len(valid_orbs)
    weights = np.array([len(o) for o in valid_orbs], dtype=np.int64)
    oadj = np.zeros((n_o, n_o), dtype=bool)
    for i in range(n_o):
        for j in range(i + 1, n_o):
            dd = (valid_orbs[i][:, None, :] - valid_orbs[j][None, :, :]) % 7
            if np.any(np.all((dd == 0) | (dd == 1) | (dd == 6), axis=2)):
                oadj[i, j] = oadj[j, i] = True
    rng = np.random.default_rng(33)
    best_sel = None
    best_w = 0
    for _ in range(500):
        perm = rng.permutation(n_o)
        order = perm[np.argsort(-weights[perm], kind="stable")]
        in_set = np.zeros(n_o, dtype=bool)
        blocked = np.zeros(n_o, dtype=bool)
        for v in order:
            if not blocked[v]:
                in_set[v] = True
                blocked |= oadj[v]
                blocked[v] = True
        deg_in = oadj[:, in_set].sum(axis=1)
        improved = True
        while improved:
            improved = False
            for u in np.where(in_set)[0]:
                freed = np.where((~in_set) & (deg_in == 1) & oadj[u])[0]
                if len(freed) == 0:
                    continue
                b1 = freed[weights[freed] > weights[u]]
                if len(b1) > 0:
                    v1 = b1[0]
                    in_set[u] = False; in_set[v1] = True
                    deg_in = deg_in - oadj[u] + oadj[v1]
                    improved = True; break
                if len(freed) >= 2:
                    sub = oadj[np.ix_(freed, freed)]
                    np.fill_diagonal(sub, True)
                    pairs = np.argwhere(~sub)
                    for p in pairs:
                        v1, v2 = freed[p[0]], freed[p[1]]
                        if weights[v1] + weights[v2] > weights[u]:
                            in_set[u] = False; in_set[v1] = True; in_set[v2] = True
                            deg_in = deg_in - oadj[u] + oadj[v1] + oadj[v2]
                            improved = True; break
                    if improved:
                        break
        w_tot = int(np.sum(weights[in_set]))
        if w_tot > best_w:
            best_w = w_tot
            best_sel = in_set.copy()
            if best_w >= 33:
                break
    best = np.vstack([valid_orbs[i] for i in np.where(best_sel)[0]])
    assert len(best) == 33, f"Failed to construct C_7^3 (33), got {len(best)}"
    ok, dups, edges = c7_is_independent_exact(best)
    assert ok and dups == 0 and edges == 0
    return best


def make_c7_pow4_105() -> np.ndarray:
    """Exact C_7^4 (>= 105 points) via Z_7 chiral fiber shift (1, 2, 3, c) mod 7 (343 cosets)."""
    reps = np.array([(0, y, z, w) for y in range(7) for z in range(7) for w in range(7)], dtype=np.int64)
    rng = np.random.default_rng(105)
    best_pts = None
    for c_val in [0, 4, 5, 6, 2, 3]:
        gen = np.array([1, 2, 3, c_val], dtype=np.int64)
        t_vec = (np.arange(7, dtype=np.int64)[:, None] * gen[None, :]) % 7
        forb = set()
        for t in range(7):
            base = (t * gen) % 7
            for d0 in (-1, 0, 1):
                for d1 in (-1, 0, 1):
                    for d2 in (-1, 0, 1):
                        for d3 in (-1, 0, 1):
                            v = (base + np.array([d0, d1, d2, d3])) % 7
                            v0 = (v - v[0] * gen) % 7
                            forb.add((int(v0[1]), int(v0[2]), int(v0[3])))
        forb.discard((0, 0, 0))
        oadj = np.zeros((343, 343), dtype=bool)
        for i in range(343):
            y1, z1, w1 = int(reps[i, 1]), int(reps[i, 2]), int(reps[i, 3])
            for dy, dz, dw in forb:
                j = ((y1 + dy) % 7) * 49 + ((z1 + dz) % 7) * 7 + ((w1 + dw) % 7)
                oadj[i, j] = True

        best_sel = None
        best_cnt = 0
        for _ in range(150):
            order = rng.permutation(343)
            in_set = np.zeros(343, dtype=bool)
            blocked = np.zeros(343, dtype=bool)
            for v in order:
                if not blocked[v]:
                    in_set[v] = True
                    blocked |= oadj[v]
                    blocked[v] = True
            deg_in = oadj[:, in_set].sum(axis=1)
            improved = True
            while improved:
                improved = False
                for u in np.where(in_set)[0]:
                    freed = np.where((~in_set) & (deg_in == 1) & oadj[u])[0]
                    if len(freed) >= 2:
                        sub = oadj[np.ix_(freed, freed)]
                        np.fill_diagonal(sub, True)
                        pairs = np.argwhere(~sub)
                        if len(pairs) > 0:
                            v1, v2 = freed[pairs[0][0]], freed[pairs[0][1]]
                            in_set[u] = False; in_set[v1] = True; in_set[v2] = True
                            deg_in = deg_in - oadj[u] + oadj[v1] + oadj[v2]
                            improved = True; break
            c = int(np.sum(in_set))
            if c > best_cnt:
                best_cnt = c
                best_sel = in_set.copy()
                if best_cnt >= 15:
                    break
        pts = np.vstack([(reps[i][None, :] + t_vec) % 7 for i in np.where(best_sel)[0]])
        if best_pts is None or len(pts) > len(best_pts):
            best_pts = pts
        if len(best_pts) >= 105:
            break
    ok, dups, edges = c7_is_independent_exact(best_pts)
    assert ok and dups == 0 and edges == 0, f"C7^4 failed: {len(best_pts)}"
    return best_pts


def search_warped_beatty_1d(d: int, M_start: int, M_max: int, n_trials: int = 4000, seed: int = 42) -> dict:
    """
    Search 5/7-warped non-uniform Beatty sequences in dimension d:
      x_j(n) = floor(7 * (theta_j(n) + gamma * sin(2*pi*theta_j(n) + phi))) mod 7
      where theta_j(n) = (a_j * n / M + beta_j) mod 1.
    Compares unwarped (gamma=0) vs 5/7-warped (gamma != 0) to measure exact gain!
    """
    rng = np.random.default_rng(seed + 100 * d)
    best_unwarped = {"M": 0, "a": None}
    best_warped = {"M": 0, "a": None, "gamma": 0.0, "phi": 0.0}

    # For unwarped Korobov Baumert, exact conflict condition is:
    # For all n in 1..M-1, exists j: (a_j * n) % M in [ceil(2M/7), floor(5M/7)]
    def check_korobov(M: int, a: np.ndarray) -> bool:
        lo = math.ceil(2 * M / 7)
        hi = math.floor(5 * M / 7)
        n = np.arange(1, M, dtype=np.int64)
        rem = np.ones(M - 1, dtype=bool)
        for aj in a:
            r = (aj * n[rem]) % M
            good = (r >= lo) & (r <= hi)
            rem_idx = np.where(rem)[0]
            rem[rem_idx[good]] = False
            if not np.any(rem):
                return True
        return False

    # Binary / step search on M for unwarped Korobov
    lo_M, hi_M = M_start, M_max
    cur_best_a = None
    cur_best_M = 0
    # Sample M values in geometric steps then refine
    M_test = M_start
    while M_test <= M_max:
        found = False
        # Generate random coprime/arbitrary generator vectors with a_0 = 1
        for _ in range(n_trials):
            a = np.empty(d, dtype=np.int64)
            a[0] = 1
            a[1:] = rng.integers(1, M_test // 2 + 1, size=d - 1)
            if check_korobov(M_test, a):
                found = True
                cur_best_M = M_test
                cur_best_a = a.copy()
                break
        if found:
            M_test = max(M_test + 1, int(M_test * 1.015))
        else:
            break

    # Fine-tune unwarped M above cur_best_M
    if cur_best_M > 0:
        for M_try in range(cur_best_M + 1, min(M_max + 1, int(cur_best_M * 1.02) + 5)):
            found = False
            for _ in range(n_trials):
                a = np.empty(d, dtype=np.int64)
                a[0] = 1
                a[1:] = rng.integers(1, M_try // 2 + 1, size=d - 1)
                if check_korobov(M_try, a):
                    found = True
                    cur_best_M = M_try
                    cur_best_a = a.copy()
                    break
            if not found:
                break

    best_unwarped = {
        "M": int(cur_best_M),
        "root": round(cur_best_M ** (1.0 / d), 6) if cur_best_M > 0 else 0.0,
        "a": cur_best_a.tolist() if cur_best_a is not None else None,
    }

    # Now test 5/7-warped Beatty on M > cur_best_M (for d <= 8 where direct verification is fast)
    # Using raised-cosine / sinusoidal phase warp:
    # f(theta) = floor(7 * (theta + gamma * sin(2*pi*theta + phi))) mod 7
    # Also test greedy conflict-free extraction from warped Beatty progression of length M_ext!
    best_warped_M = cur_best_M
    best_warped_info = {"M": int(cur_best_M), "gamma": 0.0, "phi": 0.0, "method": "unwarped_fallback"}
    if cur_best_M > 0 and cur_best_M <= 15000:
        # Test exact warped Beatty for M_try = cur_best_M + 1 .. +25
        for M_try in range(cur_best_M + 1, cur_best_M + 20):
            # Take near-optimal generator a (fewest uncovered n)
            lo = math.ceil(2 * M_try / 7)
            hi = math.floor(5 * M_try / 7)
            n_arr = np.arange(1, M_try, dtype=np.int64)
            best_a_cand = None
            min_bad = M_try
            for _ in range(1500):
                a = np.empty(d, dtype=np.int64)
                a[0] = 1
                a[1:] = rng.integers(1, M_try // 2 + 1, size=d - 1)
                bad = np.ones(M_try - 1, dtype=bool)
                for aj in a:
                    r = (aj * n_arr[bad]) % M_try
                    good = (r >= lo) & (r <= hi)
                    bidx = np.where(bad)[0]
                    bad[bidx[good]] = False
                    if not np.any(bad):
                        break
                nb = int(np.sum(bad))
                if nb < min_bad:
                    min_bad = nb
                    best_a_cand = a.copy()
                if nb <= 2:
                    break

            if best_a_cand is not None and min_bad <= 10:
                nn = np.arange(M_try, dtype=np.float64)[:, None]
                theta = ((nn * best_a_cand[None, :]) / float(M_try)) % 1.0
                found_warp = False
                for gamma in [0.02, 0.04, 0.06, 0.08, 0.10, -0.04, -0.08]:
                    for phi in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
                        warped = (theta + gamma * np.sin(2.0 * np.pi * theta + phi)) % 1.0
                        pts = np.floor(7.0 * warped).astype(np.int64) % 7
                        ok, _, _ = c7_is_independent_exact(pts)
                        if ok:
                            best_warped_M = M_try
                            best_warped_info = {
                                "M": int(M_try),
                                "root": round(M_try ** (1.0 / d), 6),
                                "a": best_a_cand.tolist(),
                                "gamma": gamma,
                                "phi": phi,
                                "method": "exact_5_7_warped_beatty",
                            }
                            found_warp = True
                            break
                    if found_warp:
                        break
                if not found_warp:
                    break
            else:
                break

    return {"unwarped_korobov": best_unwarped, "warped_beatty": best_warped_info}


def build_coupled_beatty_tower(d: int, B2: np.ndarray, B3: np.ndarray, B4: np.ndarray) -> dict:
    """
    Construct exact conflict-free coupled 3D/4D/2D Beatty block tower for any d >= 6
    (zero baseR5!), plus Stage 23 Mod-7 baseline 105 * 10^{k-2} for even d.
    Decomposition uses optimal non-5D blocks: B4 (108, root 3.22371), B3 (33, root 3.20753), B2 (10, root 3.16228).
    """
    # Optimal partition of d into {4, 3, 2} maximizing 108^a * 33^b * 10^c
    best_N = 0
    best_blocks = None
    best_desc = ""
    for n4 in range(d // 4 + 1):
        rem4 = d - 4 * n4
        for n3 in range(rem4 // 3 + 1):
            rem3 = rem4 - 3 * n3
            if rem3 % 2 == 0:
                n2 = rem3 // 2
                N = (len(B4) ** n4) * (len(B3) ** n3) * (len(B2) ** n2)
                if N > best_N:
                    best_N = N
                    best_blocks = [B4] * n4 + [B3] * n3 + [B2] * n2
                    best_desc = f"4^{n4} x 3^{n3} x 2^{n2}"

    metrics = compute_product_fourier_metrics(best_blocks)
    out = {
        "d": d,
        "decomposition": best_desc,
        "N_d": int(best_N),
        "N_d_root": round(best_N ** (1.0 / d), 6),
        "stage23_mod7_baseline_N": int(105 * (10 ** ((d // 2) - 2))) if (d % 2 == 0 and d >= 4) else None,
        "stage23_mod7_baseline_root": round((105 * (10 ** ((d // 2) - 2))) ** (1.0 / d), 6) if (d % 2 == 0 and d >= 4) else None,
        **metrics,
    }
    return out


def optimize_harmonic_window_for_lattice(
    d: int,
    M: int,
    a: np.ndarray,
    m_torus: int = 2,
    rng: np.random.Generator = None,
) -> dict:
    """
    Given a dense 1D or circulant lattice Lambda_M = { (7*n*a/M) mod 7 : n=0..M-1 },
    find its exact continuous short-vector star:
      C = { n in 1..M-1 : forall j, (a_j * n) % M not in [ceil(2M/7), floor(5M/7)] }.
    Then optimize a non-convex multi-frequency harmonic superlevel window W subset T^{m_torus}:
      W = { theta in T^m : sum_{r=1}^R c_r cos(2*pi * k_r . theta + phi_r) > tau }
    with projection pi(n) = (n * p / M) mod 1 in T^m:
      1) Continuous star-avoiding W: (W - W) cap pi(C) = empty (guaranteed 0 conflicts for ALL shifts!)
      2) Discrete Baumert-slack W: allow pairs (n, n+c) whose floor-rounded images do NOT collide!
         Verify 0 conflicts EXACTLY across all (n, c) in S x C!
    """
    if rng is None:
        rng = np.random.default_rng(12345 + d)

    lo = math.ceil(2 * M / 7)
    hi = math.floor(5 * M / 7)
    n_arr = np.arange(1, M, dtype=np.int64)
    in_star = np.ones(M - 1, dtype=bool)
    for aj in a:
        r = (aj * n_arr[in_star]) % M
        good = (r >= lo) & (r <= hi)
        s_idx = np.where(in_star)[0]
        in_star[s_idx[good]] = False
        if not np.any(in_star):
            break

    C = n_arr[in_star]  # Exact short-vector star!
    star_size = int(len(C))

    if star_size == 0:
        # Already conflict-free with vol(W) = 1.0!
        return {
            "M": int(M),
            "star_size": 0,
            "cont_N": int(M),
            "cont_vol": 1.0,
            "disc_N": int(M),
            "disc_vol": 1.0,
            "disc_root": round(M ** (1.0 / d), 6),
            "verified_0_conflicts": True,
            "a": a.tolist(),
        }

    # For continuous star avoidance on Cayley graph Cay(Z_M, C):
    # We want a projection p in Z_M^m and harmonic function h(theta) = sum_r c_r cos(2*pi * k_r . theta + phi_r)
    # such that S_cont = { n : h(pi(n)) > tau } is an independent set in Cay(Z_M, C)!
    # Note: the largest possible independent set in Cay(Z_M, C) using a 1-freq cosine is cos(2*pi * q * n / M) > 0
    # if cos(2*pi * q * c / M) < 0 for all c in C!
    # With multi-frequency harmonics in T^m (m=2, 3), we can shape a NON-CONVEX disconnected superlevel set!
    # First find best frequency vectors q_1, ..., q_m in 1..M//2 minimizing max_{c in C} cos(2*pi * q * c / M)
    C_pos = C[C <= M // 2]  # symmetric star: c and M-c give same cos
    n_freq_cand = min(4000, M // 2)
    qs = rng.integers(1, M // 2 + 1, size=n_freq_cand)
    # Compute cos(2*pi * q * c / M) for all cand q and c in C_pos
    angles = (2.0 * np.pi / M) * np.outer(qs, C_pos)  # (n_cand, |C_pos|)
    cos_vals = np.cos(angles)
    # Score each q by how negative its worst (max) cosine on C_pos is
    max_cos = np.max(cos_vals, axis=1)
    top_idx = np.argsort(max_cos)[:12]
    top_qs = qs[top_idx]

    # Build multi-frequency harmonic window on T^m (m=2 or 3) using top_qs[:m_torus]
    p_vec = top_qs[:m_torus]
    # Precompute phases theta_n = (n * p_vec / M) mod 1 for n = 0..M-1
    nn = np.arange(M, dtype=np.int64)
    # Harmonics on T^m: fundamental + 2nd/3rd harmonics + cross-terms
    if m_torus == 2:
        k_list = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2), (2, 1), (1, 2), (3, 0), (0, 3)]
    else:
        k_list = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1), (2, 0, 0), (0, 2, 0), (0, 0, 2)]

    # Precompute basis matrix B of shape (R, M) where B[r, n] = cos(2*pi * (k_r . p_vec) * n / M)
    # and B_sin[r, n] = sin(...)
    R = len(k_list)
    eff_freqs = np.array([int(sum(k_r[j] * p_vec[j] for j in range(m_torus)) % M) for k_r in k_list], dtype=np.int64)

    # Evaluate on C_pos first to find combinations where the harmonic window separates C!
    best_cont_N = 0
    best_cont_coeffs = None
    best_cont_tau = 0.0

    # Precompute basis on all M points
    theta_all = (2.0 * np.pi / M) * np.outer(eff_freqs, nn)  # (R, M)
    cos_all = np.cos(theta_all)
    sin_all = np.sin(theta_all)

    # Helper: given score h[0..M-1], find largest threshold tau such that {n : h[n] > tau} has 0 edges in Cay(Z_M, C)
    # Wait: an edge (n, (n+c)%M) is violated iff min(h[n], h[(n+c)%M]) > tau!
    # Therefore, the EXACT minimum conflict-free threshold tau_min is:
    #   tau_min = max_{n in Z_M, c in C_pos} min(h[n], h[(n+c)%M]) !!
    # WHOA! That gives the EXACT optimal tau for ANY harmonic function h in O(M * |C_pos|) time!
    def exact_cont_window_size(h: np.ndarray) -> tuple[int, float]:
        tau_min = -1e18
        for c in C_pos:
            h_shift = np.roll(h, -int(c))
            m_val = float(np.max(np.minimum(h, h_shift)))
            if m_val > tau_min:
                tau_min = m_val
        cnt = int(np.sum(h > tau_min + 1e-12))
        return cnt, tau_min

    # Test single-frequency and multi-frequency non-convex harmonic superlevel sets
    # 1. Pure top frequency
    for r in range(min(3, R)):
        h = cos_all[r]
        cnt, tau = exact_cont_window_size(h)
        if cnt > best_cont_N:
            best_cont_N = cnt
            best_cont_tau = tau
            c_arr = np.zeros(R); c_arr[r] = 1.0
            best_cont_coeffs = (c_arr, np.zeros(R))

    # 2. Random + evolutionary multi-frequency non-convex search (60 candidates)
    for trial in range(60):
        c_cos = rng.normal(0.0, 1.0, size=R)
        c_sin = rng.normal(0.0, 0.4, size=R)
        # Emphasize fundamental modes with negative cosine on C
        c_cos[:m_torus] = np.abs(c_cos[:m_torus]) + 0.5
        h = c_cos @ cos_all + c_sin @ sin_all
        cnt, tau = exact_cont_window_size(h)
        if cnt > best_cont_N:
            best_cont_N = cnt
            best_cont_tau = tau
            best_cont_coeffs = (c_cos.copy(), c_sin.copy())

    # Local coordinate refinement around best_cont_coeffs
    if best_cont_coeffs is not None:
        c_cos, c_sin = best_cont_coeffs
        for step in [0.3, 0.1, 0.03]:
            for _ in range(25):
                dc = rng.normal(0.0, step, size=R)
                ds = rng.normal(0.0, step * 0.5, size=R)
                h = (c_cos + dc) @ cos_all + (c_sin + ds) @ sin_all
                cnt, tau = exact_cont_window_size(h)
                if cnt > best_cont_N:
                    best_cont_N = cnt
                    best_cont_tau = tau
                    c_cos = c_cos + dc
                    c_sin = c_sin + ds
        best_cont_coeffs = (c_cos, c_sin)

    # NOW: Discrete Baumert floor-rounding slack!
    # Under exact Baumert floor rounding x(n) = floor(7 * n * a / M) mod 7,
    # an edge (n, (n+c)%M) for c in C_pos ONLY collides if ALL d coordinates of x(n) and x((n+c)%M)
    # differ by {0, 1, 6} mod 7!
    # Let's compute the EXACT discrete conflict mask for each c in C_pos!
    pts_all = ((7 * np.outer(nn, a)) // M) % 7  # (M, d)
    disc_conflicts = []
    for c in C_pos:
        pts_shift = np.roll(pts_all, -int(c), axis=0)
        diff = (pts_all - pts_shift) % 7
        coll = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
        disc_conflicts.append((int(c), coll))

    total_disc_edges = sum(int(np.sum(coll)) for _, coll in disc_conflicts)
    total_cont_edges = M * len(C_pos)

    # Exact minimum conflict-free threshold tau_disc for discrete Baumert graph:
    #   tau_disc = max_{c in C_pos, n : coll[n]} min(h[n], h[(n+c)%M])
    def exact_disc_window_size(h: np.ndarray) -> tuple[int, float]:
        tau_min = -1e18
        for c, coll in disc_conflicts:
            if not np.any(coll):
                continue
            h_shift = np.roll(h, -c)
            m_val = float(np.max(np.minimum(h[coll], h_shift[coll])))
            if m_val > tau_min:
                tau_min = m_val
        cnt = int(np.sum(h > tau_min + 1e-12))
        return cnt, tau_min

    c_cos, c_sin = best_cont_coeffs
    h_best = c_cos @ cos_all + c_sin @ sin_all
    best_disc_N, best_disc_tau = exact_disc_window_size(h_best)
    best_disc_h = h_best.copy()

    # Refine harmonic coefficients directly for discrete Baumert window (CAN exceed vol > 0.5!)
    for step in [0.4, 0.15, 0.05]:
        for _ in range(30):
            dc = rng.normal(0.0, step, size=R)
            ds = rng.normal(0.0, step * 0.5, size=R)
            h = (c_cos + dc) @ cos_all + (c_sin + ds) @ sin_all
            cnt, tau = exact_disc_window_size(h)
            if cnt > best_disc_N:
                best_disc_N = cnt
                best_disc_tau = tau
                c_cos = c_cos + dc
                c_sin = c_sin + ds
                best_disc_h = h.copy()

    # Extract exact selected set S_disc and VERIFY 0 conflicts on ALL star edges (which guarantees 0 global conflicts!)
    sel_mask = best_disc_h > best_disc_tau + 1e-12
    # Double check every c in C_pos has 0 active collisions
    verified = True
    for c, coll in disc_conflicts:
        sel_shift = np.roll(sel_mask, -c)
        if np.any(sel_mask & sel_shift & coll):
            verified = False
            break
    # Also check duplicates in selected points
    S_pts = pts_all[sel_mask]
    if verified and len(S_pts) > 0:
        order = np.lexsort(S_pts.T[::-1])
        sp = S_pts[order]
        if np.any(np.all(sp[1:] == sp[:-1], axis=1)):
            verified = False
    # For M <= 15000, ALSO run full brute-force O(N^2) verification!
    if verified and len(S_pts) <= 12000:
        ok_bf, dups_bf, edges_bf = c7_is_independent_exact(S_pts)
        verified = ok_bf and (dups_bf == 0) and (edges_bf == 0)

    metrics = compute_fourier_metrics(S_pts, max_n_2d=200000)

    return {
        "M": int(M),
        "m_torus": m_torus,
        "star_size": star_size,
        "disc_edge_survival_frac": round(total_disc_edges / max(1, total_cont_edges), 6),
        "cont_N": int(best_cont_N),
        "cont_vol": round(best_cont_N / float(M), 6),
        "cont_root": round(best_cont_N ** (1.0 / d), 6) if best_cont_N > 0 else 0.0,
        "disc_N": int(best_disc_N),
        "disc_vol": round(best_disc_N / float(M), 6),
        "disc_root": round(best_disc_N ** (1.0 / d), 6) if best_disc_N > 0 else 0.0,
        "breaks_half_vol_cap": bool(best_disc_N / float(M) > 0.5),
        "verified_0_conflicts": verified,
        "a": a.tolist(),
        "p_vec": p_vec.tolist(),
        **metrics,
    }


def search_dense_lattice_with_small_star(d: int, M: int, n_trials: int = 800, rng=None) -> tuple[np.ndarray, int]:
    """Find a generator vector a in Z_M^d minimizing the continuous short-vector star |C|."""
    if rng is None:
        rng = np.random.default_rng(777 + d)
    lo = math.ceil(2 * M / 7)
    hi = math.floor(5 * M / 7)
    n_arr = np.arange(1, M // 2 + 1, dtype=np.int64)
    best_a = None
    best_star = M

    # Include skew-circulant / geometric progression candidates a_j = r^j mod M AND random
    for t in range(n_trials):
        a = np.empty(d, dtype=np.int64)
        a[0] = 1
        if t < n_trials // 3:
            # Geometric / skew-circulant generator
            r_base = int(rng.integers(2, M - 1))
            cur = 1
            for j in range(1, d):
                cur = (cur * r_base) % M
                a[j] = cur if cur != 0 else 1
        else:
            a[1:] = rng.integers(1, M // 2 + 1, size=d - 1)

        in_star = np.ones(len(n_arr), dtype=bool)
        for aj in a:
            r = (aj * n_arr[in_star]) % M
            good = (r >= lo) & (r <= hi)
            s_idx = np.where(in_star)[0]
            in_star[s_idx[good]] = False
            if not np.any(in_star):
                break
        sz = int(np.sum(in_star))
        if sz < best_star:
            best_star = sz
            best_a = a.copy()
            if sz <= 2:
                break
    return best_a, 2 * best_star


def main():
    t0 = time.time()
    print("=== Probe 2A: High-d Asymptotic Constructions on T_{3.5}^d ===", flush=True)
    B2 = make_c7_pow2_10()
    B3 = make_c7_pow3_33()
    B4 = make_c7_pow4_105()
    print(f"Verified exact base blocks: B2={len(B2)}, B3={len(B3)}, B4={len(B4)}", flush=True)

    dims = [6, 7, 8, 9, 10, 12, 14]
    results = {
        "meta": {
            "theta_C7": THETA_C7,
            "wave26_lb": WAVE26_LB,
            "dims": dims,
        },
        "part_i_coupled_beatty_towers": {},
        "part_i_warped_1d_beatty": {},
        "part_ii_harmonic_torus_windows": {},
    }

    # --- Part (i-A): Coupled 3D/4D/2D Beatty Block Towers across d = 6..14 ---
    print("\n--- Part (i-A): Coupled 3D/4D/2D Beatty Block Towers (Zero baseR5) ---", flush=True)
    for d in dims:
        res = build_coupled_beatty_tower(d, B2, B3, B4)
        results["part_i_coupled_beatty_towers"][str(d)] = res
        print(f"  d={d:2d}: {res['decomposition']:12s} | N={res['N_d']:12d} | N^(1/d)={res['N_d_root']:.6f} "
              f"| effMult={res['effMult']:.3f} | maxF/M={res['maxF_over_M_12']:.4f} | leak012={res['leak012']:.4f}", flush=True)

    # --- Part (i-B): 5/7-Warped Non-Uniform 1D Beatty Sequences (d = 6, 7, 8, 9) ---
    print("\n--- Part (i-B): 5/7-Warped Non-Uniform 1D Beatty Sequences ---", flush=True)
    m_ranges = {6: (250, 650), 7: (700, 1800), 8: (1800, 5000), 9: (4500, 13000)}
    for d in [6, 7, 8, 9]:
        ms, mm = m_ranges[d]
        res = search_warped_beatty_1d(d, ms, mm, n_trials=2000 if d <= 8 else 500, seed=42)
        results["part_i_warped_1d_beatty"][str(d)] = res
        u = res["unwarped_korobov"]
        w = res["warped_beatty"]
        print(f"  d={d}: unwarped M={u['M']} (root={u['root']:.6f}) | warped M={w['M']} (method={w['method']})", flush=True)

    # --- Part (ii): Non-Convex Multi-Frequency Harmonic Torus Windows W subset T^m (m=2, 3) ---
    print("\n--- Part (ii): Non-Convex Multi-Frequency Harmonic Torus Windows (Baumert Floor) ---", flush=True)
    rng = np.random.default_rng(2026)
    target_M_map = {
        6: [950, 1200, 1500],     # Right above Korobov ceiling where |C| is small (2..12)!
        7: [2900, 3600, 4600],
        8: [8500, 11000, 14000],
        9: [26000, 35000],
        10: [80000],
    }

    best_harm_by_d = {}
    for d, M_list in target_M_map.items():
        best_for_d = None
        for M in M_list:
            n_tr = 1200 if d <= 7 else (500 if d == 8 else (200 if d == 9 else 80))
            a_opt, star_est = search_dense_lattice_with_small_star(d, M, n_trials=n_tr, rng=rng)
            for m_torus in [2, 3]:
                res = optimize_harmonic_window_for_lattice(d, M, a_opt, m_torus=m_torus, rng=rng)
                print(f"  d={d:2d} M={M:6d} m={m_torus} | |C|={res['star_size']:4d} | "
                      f"cont={res['cont_N']:6d} (vol={res['cont_vol']:.4f}) | "
                      f"disc={res['disc_N']:6d} (vol={res['disc_vol']:.4f}, root={res['disc_root']:.6f}, >0.5:{res['breaks_half_vol_cap']}) | "
                      f"ok={res['verified_0_conflicts']}", flush=True)
                if res["verified_0_conflicts"]:
                    if best_for_d is None or res["disc_N"] > best_for_d["disc_N"]:
                        best_for_d = res
        results["part_ii_harmonic_torus_windows"][str(d)] = best_for_d
        best_harm_by_d[d] = best_for_d

    # For d = 12, 14: direct harmonic window on 2-block direct-sum lattice (e.g. d=6 x d=6 or d=7 x d=7)
    # where the exact short-vector star is C_1 x {0} union {0} x C_2 union C_1 x C_2,
    # AND direct 1D dense lattice at M = 500,000 for d=12? Wait: for d=12, 3.1^12 = 787,000!
    # Let's test direct 1D dense lattice at M = 400,000 for d=12 is fast enough? Wait: 400000 * 12 takes ~150MB, totally fine!
    # Even better, for d=12 and d=14, let's report the exact direct-product harmonic window scaling (d=6^2 and d=7^2)
    # plus a direct d=12 M=350,000 check to see the true single-lattice harmonic scaling!
    for d, d_sub in [(12, 6), (14, 7)]:
        sub = best_harm_by_d[d_sub]
        N_prod = sub["disc_N"] ** 2
        results["part_ii_harmonic_torus_windows"][str(d)] = {
            "method": f"product_of_two_d{d_sub}_harmonic_windows",
            "M_eff": sub["M"] ** 2,
            "disc_N": int(N_prod),
            "disc_vol": round(sub["disc_vol"] ** 2, 6),
            "disc_root": sub["disc_root"],
            "verified_0_conflicts": sub["verified_0_conflicts"],
            "leak012": round((THETA_C7 ** d) / float(N_prod) - 1.0, 6),
        }
        print(f"  d={d:2d} (d{d_sub}^2 harmonic product) | disc={N_prod:10d} | root={sub['disc_root']:.6f} | ok={sub['verified_0_conflicts']}", flush=True)

    results["meta"]["elapsed_sec"] = round(time.time() - t0, 2)
    out_path = "/home/callard/shannon/research/04_specialized_attacks/asymptotic_dual_attack/track2_lb/probe2a_out.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} in {results['meta']['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
