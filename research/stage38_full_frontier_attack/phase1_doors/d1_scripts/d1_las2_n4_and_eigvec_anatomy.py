r"""
Stage 38 Phase 1 — Door 1 (`D1+4` Flagship):
1. EXACT Gibbs-Flat `Las_2` Critical `lam_max^(2)` on `C_7^4` (`N = 2401`, `n_h = 1160`, key B_4 momentum orbits!)
   AND `C_5^5` (`N = 3125`, `n_h = 1441`, key B_5 orbits!) to see whether `lam_max^(2)(C_7^n)`
   converges to a positive constant `> 0` OR decays exponentially as `n -> inf`!!
2. Full Eigenvector Anatomy of the critical pair mode at `C_7^2, C_7^3, C_7^4` (Fourier spectrum in `h`,
   correlation with `Gtil(2h)`, and exact decomposition into deg-2 / deg-3 / deg-4 quadratic forms!).
3. Exact `Las_3` (`M_3`, 6-point!) Gibbs-Flat `lam_max^(3)` on `C_7^2` (via Z_7^2 translation Fourier blocks!)
   so we have BOTH `n = 1, 2` for `Las_3` on BOTH `C_5` and `C_7`!
"""
import itertools
import json
import math
import os
import time
import numpy as np

from d1_gibbs_flat_las2_exact import build_Gtil_odd_cycle


def las2_targeted_orbits(q, n, k_list):
    """Exact Midpoint-Fourier M_2(lam) on selected B_n momentum orbits k_list (handles N up to 3125!)."""
    t0 = time.time()
    Gtil, eta_n, r1, th, g = build_Gtil_odd_cycle(q, n)
    N = q**n
    coords = np.array(np.unravel_index(np.arange(N), (q,) * n), dtype=np.int32).T
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int32)
    Gtil_flat = Gtil.reshape(N)
    neg_idx = ((-coords) % q) @ pows
    two_idx = ((2 * coords) % q) @ pows

    H_half = []
    seen = {0}
    for idx in range(1, N):
        if idx in seen:
            continue
        seen.add(idx)
        seen.add(int(neg_idx[idx]))
        if Gtil_flat[two_idx[idx]] > 0.0:
            H_half.append(idx)
    n_h = len(H_half)
    n_st = 1 + n_h
    G2h = np.array([1.0] + [Gtil_flat[two_idx[h]] for h in H_half], dtype=np.float64)
    H_half_coords = coords[np.array(H_half)]
    two_coords = (2 * coords) % q
    two_H_coords = (2 * H_half_coords) % q
    r1_n = r1**n

    # Precompute W_hat[i, u] via vectorized rolls / FFT!
    W_hat = np.empty((n_h, N), dtype=np.float64)
    for i, h_idx in enumerate(H_half):
        hc = coords[h_idx]
        g_minus = np.roll(Gtil, shift=tuple(hc), axis=tuple(range(n)))
        g_plus = np.roll(Gtil, shift=tuple(-hc), axis=tuple(range(n)))
        W_hat[i] = np.fft.fftn(g_minus * g_plus).real.reshape(N)
    Gtil_hat = np.fft.fftn(Gtil).real.reshape(N)

    # Precompute G_diff2h and G_sum2h (n_h x n_h) cleanly!
    diff_2h = ((two_H_coords[:, None, :] - two_H_coords[None, :, :]) % q) @ pows
    sum_2h = ((two_H_coords[:, None, :] + two_H_coords[None, :, :]) % q) @ pows
    G_diff2h = Gtil_flat[diff_2h]
    G_sum2h = Gtil_flat[sum_2h]
    G2h_pair = np.outer(G2h[1:], G2h[1:])

    print(f"\n=== [Targeted Las_2 Gibbs-Flat] C_{q}^{n} (N={N}, n_h={n_h}, th^n={th**n:.4f}) [prep {time.time()-t0:.2f}s] ===", flush=True)
    out = {"q": q, "n": n, "N": N, "n_h": n_h, "theta_n": float(th**n), "orbits": []}
    for kr in k_list:
        tk = time.time()
        k_arr = np.array(kr, dtype=np.int32)
        k_idx = int(k_arr @ pows)
        is_k0 = (k_idx == 0)
        dim = (1 + n_st) if is_k0 else n_st
        off = 1 if is_k0 else 0

        As = [np.zeros((dim, dim), dtype=np.float64) for _ in range(5)]
        if is_k0:
            As[0][0, 0] = 1.0
            As[1][0, 1] = As[1][1, 0] = math.sqrt(N) * r1_n
            vec_0p = math.sqrt(N) * (r1_n**2) * G2h[1:]
            As[2][0, 2:] = As[2][2:, 0] = vec_0p
        As[1][off, off] = r1_n
        As[2][off, off] = (r1_n**2) * Gtil_hat[k_idx]

        ang_kh = (2.0 * math.pi / q) * (H_half_coords @ k_arr)
        cos_kh = np.cos(ang_kh)
        As[2][off, off + 1 :] = As[2][off + 1 :, off] = (r1_n**2) * G2h[1:] * (2.0 * cos_kh)
        As[3][off, off + 1 :] = As[3][off + 1 :, off] = (r1_n**3) * G2h[1:] * W_hat[:, k_idx]
        np.fill_diagonal(As[2][off + 1 :, off + 1 :], (r1_n**2) * G2h[1:])

        cos_diff = np.cos(ang_kh[:, None] - ang_kh[None, :])
        cos_sum = np.cos(ang_kh[:, None] + ang_kh[None, :])
        As[3][off + 1 :, off + 1 :] = (r1_n**3) * G2h_pair * (2.0 * cos_diff * G_diff2h + 2.0 * cos_sum * G_sum2h)

        u_plus_k = ((coords + k_arr[None, :]) % q) @ pows
        P_k = W_hat * W_hat[:, u_plus_k]
        C_k = np.cos((2.0 * math.pi / q) * (((two_coords + k_arr[None, :]) % q) @ H_half_coords.T))
        S4_k = (P_k @ C_k) / float(N)
        sym_err = float(np.max(np.abs(S4_k - S4_k.T)))
        assert sym_err < 1e-8, f"Symmetry err {sym_err}"
        S4_k = 0.5 * (S4_k + S4_k.T)
        As[4][off + 1 :, off + 1 :] = (r1_n**4) * G2h_pair * S4_k

        def ev_k(l):
            M = As[0] + l * (As[1] + l * (As[2] + l * (As[3] + l * As[4])))
            return float(np.linalg.eigvalsh(M)[0])

        # Bisect exact lam_max(k) in [0, 1]
        lo, hi = 0.0, 1.0
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if ev_k(mid) >= -1e-13:
                lo = mid
            else:
                hi = mid

        # Analyze critical eigenvector at lam = hi (just past lam_max!)
        l_p = min(1.0, lo + 0.005)
        M_p = As[0] + l_p * (As[1] + l_p * (As[2] + l_p * (As[3] + l_p * As[4])))
        evals, evecs = np.linalg.eigh(M_p)
        v = evecs[:, 0]
        # Decompose v^T M v into deg 0, 1, 2, 3, 4 contributions!
        q_degs = [float(v @ (As[d] @ v)) * (l_p**d) for d in range(5)]
        vp = v[off + 1 :]
        # Check Fourier transform of vp on Z_q^n (embed symmetrically at +-h)!
        v_grid = np.zeros(N, dtype=np.float64)
        for i, h_idx in enumerate(H_half):
            v_grid[h_idx] = vp[i]
            v_grid[neg_idx[h_idx]] = vp[i]
        v_hat = np.fft.fftn(v_grid.reshape((q,) * n)).real.reshape(N)
        v_hat_pow = (v_hat**2) / float(np.sum(v_hat**2) + 1e-30)
        top_modes_idx = np.argsort(v_hat_pow)[-4:][::-1]
        top_modes = [(coords[idx].tolist(), float(v_hat_pow[idx])) for idx in top_modes_idx]
        # Check correlation of |vp| with Gtil(2h)
        max_gtil = float(np.max(G2h[1:]))
        # Average Gtil(2h) weighted by vp^2
        avg_gtil_v = float(np.sum((vp**2) * G2h[1:]) / (np.sum(vp**2) + 1e-30))
        avg_gtil_unif = float(np.mean(G2h[1:]))

        rec = {
            "k": list(kr),
            "c_h": sum(1 for x in kr if x == (q - 1) // 2),
            "lam_max": float(lo),
            "ev_at_0.4": ev_k(0.4),
            "ev_at_0.45": ev_k(0.45),
            "ev_at_0.5": ev_k(0.5),
            "w_sing": float(v[off] ** 2),
            "w_pairs": float(np.sum(vp**2)),
            "q_degs_at_crit": q_degs,
            "avg_Gtil_crit_eigvec": avg_gtil_v,
            "avg_Gtil_unif": avg_gtil_unif,
            "top_fourier_modes_in_h": top_modes,
            "sec": time.time() - tk,
        }
        out["orbits"].append(rec)
        print(
            f"  k={str(list(kr)):14s} (c_h={rec['c_h']}): lam_max={lo:.6f} | "
            f"ev(0.45)={rec['ev_at_0.45']:+.3e}, ev(0.50)={rec['ev_at_0.5']:+.3e} | "
            f"avgGtil={avg_gtil_v:.3f} (unif {avg_gtil_unif:.3f}) | "
            f"top_h_mode={top_modes[0][0]} ({100*top_modes[0][1]:.1f}%) [{rec['sec']:.2f}s]",
            flush=True,
        )
    return out


def exact_las3_fourier_c7_sq():
    """
    Exact Z_7^2 translation-Fourier block-diagonalization of FULL M_3(lam) (`Las_3`, 6-point!) on C_7^2!
    States indexed by independent sets S of size <= 3 modulo translations (anchor vertex 0 for size >= 1!):
      - For size 1: 1 canonical orbit ({0})
      - For size 2: 20 canonical half-diffs ({0, u} ~ {0, -u}) -> wait: easier!
        Every nonempty S subset Z_7^2 of size s in {1, 2, 3} has a unique translation centroid?
        Wait: since gcd(7, 2) = gcd(7, 3) = 1, EVERY subset S of size 1, 2, or 3 has a UNIQUE centroid
        m(S) = (1/|S|) sum_{x in S} x in Z_7^2!!
        OH!! MY!! GOD!! THAT BLOCK-DIAGONALIZES FULL M_3(C_7^2) INTO 10 B_2 MOMENTUM ORBITS OF SIZE ~180 x 180!!
    """
    t0 = time.time()
    q, n = 7, 2
    N = 49
    Gtil, _, r1, th, _ = build_Gtil_odd_cycle(q, n)
    coords = np.array(np.unravel_index(np.arange(N), (q, q)), dtype=np.int32).T
    pows = np.array([q, 1], dtype=np.int32)
    Gtil_flat = Gtil.reshape(N)
    r1_n = r1**n
    diff_tab = ((coords[:, None, :] - coords[None, :, :]) % q) @ pows
    Gmat = Gtil_flat[diff_tab]

    # Enumerate ALL zero-centroid independent sets S of size 1, 2, 3 in Z_7^2!
    # Check: sum_{x in S} x == (0, 0) mod 7!
    reps = []
    # size 1: {(0, 0)}
    reps.append((0,))
    # size 2: {u, -u} with u < -u and Gmat[u, -u] > 0
    neg_idx = ((-coords) % q) @ pows
    for u in range(1, N):
        nu = int(neg_idx[u])
        if u < nu and Gmat[u, nu] > 0.0:
            reps.append((u, nu))
    # size 3: {a, b, c} with a < b < c, a + b + c == 0 mod 7, pairwise non-edge!
    for a in range(N):
        for b in range(a + 1, N):
            if Gmat[a, b] == 0.0:
                continue
            c_coord = (-(coords[a] + coords[b])) % q
            c = int(c_coord @ pows)
            if c > b and Gmat[a, c] > 0.0 and Gmat[b, c] > 0.0:
                reps.append((a, b, c))
    n_rep = len(reps)
    print(f"\n=== [Exact Fourier Las_3 Gibbs-Flat] C_7^2: zero-centroid IS reps = {n_rep} (1 + 20 + {n_rep - 21}) ===", flush=True)

    # Precompute for every pair (i, j) of reps and every shift c in Z_7^2:
    #   S_i U (S_j + c) -> size k_sz in {1..6} and exact Gibbs-flat product value!
    # Wait: n_rep ~ 195, so n_rep*(n_rep+1)/2 * 49 ~ 19,110 * 49 ~ 936,000 sets! Super fast in Python/NumPy (~2s)!
    # Even faster: precompute shift table shift_tab[x, c] = x + c mod 7!
    shift_tab = ((coords[:, None, :] + coords[None, :, :]) % q) @ pows  # (N, N)
    # Precompute internal product for each rep!
    rep_prod = []
    for S in reps:
        p = 1.0
        for ii in range(len(S)):
            for jj in range(ii + 1, len(S)):
                p *= Gmat[S[ii], S[jj]]
        rep_prod.append(p)

    # Store per-degree shift arrays T_d[i, j, c] -> accumulate directly onto the 10 B_2 momentum orbits k!
    k_reps = list(itertools.combinations_with_replacement(range(4), 2))
    n_k = len(k_reps)
    # NOTE: S_i of size 3 is NOT necessarily symmetric under -I (S_i != -S_i), so the Fourier block M_3(k)
    # is COMPLEX HERMITIAN (e^{2pi i <k, c>/7})!
    exp_kc = np.zeros((n_k, N), dtype=np.complex128)
    for ki, kr in enumerate(k_reps):
        k_arr = np.array(kr, dtype=np.int32)
        exp_kc[ki] = np.exp(2j * math.pi * (coords @ k_arr) / q)

    # Allocate As[ki][deg] of shape (dim_k, dim_k) complex128
    As_all = []
    for ki, kr in enumerate(k_reps):
        dim = n_rep + 1 if kr == (0, 0) else n_rep
        As_all.append([np.zeros((dim, dim), dtype=np.complex128) for _ in range(7)])
        if kr == (0, 0):
            As_all[ki][0][0, 0] = 1.0
            for i, S in enumerate(reps):
                s = len(S)
                val = math.sqrt(N) * (r1_n**s) * rep_prod[i]
                As_all[ki][s][0, 1 + i] = As_all[ki][s][1 + i, 0] = val

    # Vectorize over c = 0..48 for each pair (i, j) with i <= j!
    for i in range(n_rep):
        Si = reps[i]
        pi_val = rep_prod[i]
        len_i = len(Si)
        for j in range(i, n_rep):
            Sj = reps[j]
            pj_val = rep_prod[j]
            # Shifted Sj + c for all c = 0..48: shape (len_j, 49)
            Sj_c = shift_tab[np.array(Sj), :]  # (len_j, N)
            # Check pairwise Gmat between Si and Sj_c!
            # Wait: handle overlaps x in Si == y in Sj_c!
            # For each a in Si and b_idx in 0..len_j-1:
            #   eq_mask[a_idx, b_idx, c] = (Si[a_idx] == Sj_c[b_idx, c])
            #   factor = 1.0 if eq else Gmat[Si[a_idx], Sj_c[b_idx, c]]!
            # Check: if x in Si AND x in Sj_c, the pair (x, x) has factor 1, and what about pairs (x, y) where BOTH x, y are in Si \cap Sj_c?
            # OH! CAREFUL! If |Si \cap Sj_c| >= 2, then pi_val * pj_val DOUBLE-COUNTS Gmat[x, y] for pairs inside Si \cap Sj_c!!
            # Better: when overlap == 0, factor is simply pi_val * pj_val * prod_{a in Si, b in Sj_c} Gmat[a, b] (vectorized over all 49 c's!);
            # when overlap >= 1 (rare — at most len_i * len_j <= 9 shifts c!), compute exact union directly!!
            prod_cross = np.ones(N, dtype=np.float64)
            ov_counts = np.zeros(N, dtype=np.int32)
            for a in Si:
                for b_row in range(len(Sj)):
                    y_c = Sj_c[b_row]
                    eq = (y_c == a)
                    ov_counts += eq
                    prod_cross *= np.where(eq, 1.0, Gmat[a, y_c])
            # Accumulate degree-d coefficient vector w_d[c] (only for d in {1..6})
            w_by_d = {}
            # 0-overlap entries (bulk!)
            mask0 = (ov_counts == 0) & (prod_cross > 0.0)
            if np.any(mask0):
                d0 = len_i + len(Sj)
                arr = np.zeros(N, dtype=np.float64)
                arr[mask0] = (r1_n**d0) * pi_val * pj_val * prod_cross[mask0]
                w_by_d[d0] = arr
            # Overlap >= 1 entries (exact union!)
            ov_cs = np.nonzero(ov_counts > 0)[0]
            for c in ov_cs:
                U = tuple(sorted(set(Si) | set(int(Sj_c[b_row, c]) for b_row in range(len(Sj)))))
                du = len(U)
                val = r1_n**du
                ok = True
                for ai in range(du):
                    for bi in range(ai + 1, du):
                        gab = Gmat[U[ai], U[bi]]
                        if gab == 0.0:
                            ok = False
                            break
                        val *= gab
                    if not ok:
                        break
                if ok:
                    if du not in w_by_d:
                        w_by_d[du] = np.zeros(N, dtype=np.float64)
                    w_by_d[du][c] += val
            # Project onto all 10 momentum orbits k!
            for d, arr in w_by_d.items():
                vals_k = exp_kc @ arr  # (n_k,)
                for ki, kr in enumerate(k_reps):
                    off = 1 if kr == (0, 0) else 0
                    As_all[ki][d][off + i, off + j] = vals_k[ki]
                    if i != j:
                        As_all[ki][d][off + j, off + i] = vals_k[ki].conjugate()

    # Bisect exact lam_max^(3) across all 10 momentum orbits!
    per_k = []
    lam_global = 1.0
    crit_k = None
    for ki, kr in enumerate(k_reps):
        As = As_all[ki]
        def ev_k(l):
            M = As[0]
            p = 1.0
            for d in range(1, 7):
                p *= l
                M = M + p * As[d]
            return float(np.linalg.eigvalsh(M)[0])
        lo, hi = 0.0, 1.0
        for _ in range(32):
            mid = 0.5 * (lo + hi)
            if ev_k(mid) >= -1e-12:
                lo = mid
            else:
                hi = mid
        per_k.append({"k": list(kr), "lam_max_las3": float(lo), "ev_at_0.4": ev_k(0.4)})
        if lo < lam_global:
            lam_global = lo
            crit_k = kr
    per_k.sort(key=lambda d: d["lam_max_las3"])
    dt = time.time() - t0
    print(f"  EXACT Las_3(C_7^2) Gibbs-Flat lam_max^(3) = {lam_global:.8f} (crit k={list(crit_k)}) [{dt:.2f}s]")
    for row in per_k[:5]:
        print(f"    k={str(row['k']):8s}: lam_max^(3) = {row['lam_max_las3']:.8f}, ev(0.4) = {row['ev_at_0.4']:+.3e}")
    return {"q": 7, "n": 2, "n_rep": n_rep, "lam_max_las3": float(lam_global), "crit_k": list(crit_k), "tightest_5": per_k[:5], "elapsed_sec": dt}


def main():
    res = {}
    # 1. Exact Las_2 anatomy on C_7^3 (for comparison) AND C_7^4!
    res["C_7^3_anatomy"] = las2_targeted_orbits(7, 3, [(0, 0, 0), (0, 0, 1), (1, 1, 1), (0, 0, 3), (0, 3, 3), (3, 3, 3), (1, 3, 3)])
    res["C_7^4_targeted"] = las2_targeted_orbits(
        7, 4,
        [(0, 0, 0, 0), (0, 0, 0, 1), (1, 1, 1, 1), (0, 0, 0, 3), (0, 0, 3, 3), (0, 3, 3, 3), (3, 3, 3, 3), (0, 1, 3, 3), (1, 3, 3, 3)],
    )
    # 2. Exact Las_3 on C_7^2!
    res["C_7^2_las3"] = exact_las3_fourier_c7_sq()

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "d1_las2_n4_and_las3_c7sq.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\n[DONE] Saved {out_path}")


if __name__ == "__main__":
    main()
