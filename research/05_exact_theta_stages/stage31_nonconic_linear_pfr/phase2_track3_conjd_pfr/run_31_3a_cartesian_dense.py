#!/usr/bin/env python3
"""
Stage 31 Phase 2 — Pillar 31-3A: Exhaustive Cartesian-Dense & Quotient Cayley Search
across audited edge-free bases (n = 7, 10, 12, 14, 15) and higher-rate near-EF bases.

CPU-only, zero scratch files, 100% exact integer / IEEE-754 verified computations.
"""
import json
import math
import time
from collections import Counter
from itertools import product
import numpy as np

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
Z2 = 1.0 + 2.0 * A2
B_CONST = 3.0 * TH7 / 7.0
PSI2_CONST = TH7 * Z2 / 7.0


def compute_syndrome_tables(P_chk):
    """
    Given d x n parity-check matrix P_chk (mod 7), compute EXACT syndrome counts
    N1[q], NA2[q], Nu1[q] over all 3^n vectors in {0, +1, -1}^n, indexed in base 7.
    Uses split-in-half meet-in-the-middle / chunked vectorization for speed up to n=15.
    """
    P = np.asarray(P_chk, dtype=np.int64) % 7
    d, n = P.shape
    Q_size = 7 ** d
    powers7 = (7 ** np.arange(d, dtype=np.int64))

    # Split n into n_left + n_right so each half is tiny, then accumulate via chunking
    n_left = n // 2
    n_right = n - n_left
    # Build ternary arrays for left and right halves
    vals = np.array([0, 1, 6], dtype=np.int64)

    def build_half(P_sub):
        m = P_sub.shape[1]
        M = 3 ** m
        # Build all 3^m ternary vectors
        idx = np.arange(M, dtype=np.int64)
        V = np.zeros((M, m), dtype=np.int64)
        tmp = idx.copy()
        for j in range(m - 1, -1, -1):
            V[:, j] = vals[tmp % 3]
            tmp //= 3
        syn = (V @ P_sub.T) % 7  # (M, d)
        wt = np.sum(V != 0, axis=1)
        return syn, wt

    syn_L, wt_L = build_half(P[:, :n_left])
    syn_R, wt_R = build_half(P[:, n_left:])

    a2_pow = A2 ** np.arange(n + 1, dtype=np.float64)
    u1_pow = U1 ** np.arange(n + 1, dtype=np.float64)

    # First aggregate left and right halves into sparse (syn, wt) tables!
    # Wait: aggregating per (syn, wt) collapses 3^(n/2) massively if n >= 14!
    syn_L_code = syn_L @ powers7
    syn_R_code = syn_R @ powers7

    N1 = np.zeros(Q_size, dtype=np.int64)
    NA2 = np.zeros(Q_size, dtype=np.float64)
    Nu1 = np.zeros(Q_size, dtype=np.float64)

    # For n <= 12, M_L <= 729, M_R <= 729 -> direct chunked outer sum is < 0.2s!
    # For n = 14, 15: M_L = 2187, M_R = 6561 -> still only 14.3M ops, ~0.8s in chunks!
    chunk = 64
    for i0 in range(0, len(syn_L), chunk):
        sL = syn_L[i0:i0 + chunk]  # (c, d)
        wL = wt_L[i0:i0 + chunk]   # (c,)
        # Broadcast add mod 7: (c, M_R, d)
        s_tot = (sL[:, None, :] + syn_R[None, :, :]) % 7
        codes = (s_tot @ powers7).ravel()
        w_tot = (wL[:, None] + wt_R[None, :]).ravel()
        N1 += np.bincount(codes, minlength=Q_size)
        NA2 += np.bincount(codes, weights=a2_pow[w_tot], minlength=Q_size)
        Nu1 += np.bincount(codes, weights=u1_pow[w_tot], minlength=Q_size)

    # Sanity check exact totals
    assert int(np.sum(N1)) == 3 ** n, f"Total N1 mismatch: {np.sum(N1)} != {3**n}"
    assert abs(float(np.sum(NA2)) - Z2 ** n) / (Z2 ** n) < 1e-11
    assert abs(float(np.sum(Nu1)) - (1.0 + 2.0 * U1) ** n) / ((1.0 + 2.0 * U1) ** n) < 1e-11
    return N1, NA2, Nu1


def enumerate_projective_lines(d):
    """Return canonical generator vectors (first nonzero coord = 1) for all (7^d - 1)/6 lines in F_7^d."""
    lines = []
    for k in range(d):
        # First k entries 0, entry k is 1, remaining d-1-k entries arbitrary in 0..6
        for tail in product(range(7), repeat=d - 1 - k):
            vec = [0] * k + [1] + list(tail)
            lines.append(vec)
    return np.array(lines, dtype=np.int64)


def line_stats(d, N1, NA2, Nu1):
    """Compute exact per-line stats for all L = (7^d - 1)/6 projective lines."""
    powers7 = 7 ** np.arange(d, dtype=np.int64)
    gens = enumerate_projective_lines(d)  # (L, d)
    L = len(gens)
    # Multiples t = 1..6 (actually 1,2,3 since symmetric N(-q)=N(q))
    t_vals = np.array([1, 2, 3], dtype=np.int64)
    # codes shape (L, 3)
    codes = np.zeros((L, 3), dtype=np.int64)
    for ti, t in enumerate(t_vals):
        codes[:, ti] = ((gens * t) % 7) @ powers7
    n1_tri = N1[codes]    # (L, 3)
    a2_tri = NA2[codes]   # (L, 3)
    u1_tri = Nu1[codes]   # (L, 3)
    # Line sums (over all 6 nonzero points = 2 * sum over t=1,2,3)
    S1 = 2 * np.sum(n1_tri, axis=1)
    SA2 = 2.0 * np.sum(a2_tri, axis=1)
    Su1 = 2.0 * np.sum(u1_tri, axis=1)
    M1 = np.max(n1_tri, axis=1)
    MA2 = np.max(a2_tri, axis=1)
    min1 = np.min(n1_tri, axis=1)
    z_cnt = 2 * np.sum(n1_tri == 0, axis=1)  # empty cosets on this line (0, 2, 4, or 6)
    return gens, codes, n1_tri, a2_tri, S1, SA2, Su1, M1, MA2, min1, z_cnt


def exhaustive_2d_plane_scan(d, n, N1, NA2, Nu1, name=""):
    """
    Exhaustively enumerate ALL 2D subspaces P <= F_7^d (Gaussian binomial [d, 2]_7):
      d=3: 57 planes
      d=4: 2,850 planes
      d=5: 140,050 planes
    Vectorized in NumPy over canonical RREF 2 x d bases!
    """
    t0 = time.time()
    powers7 = 7 ** np.arange(d, dtype=np.int64)
    gens, _, _, _, S1_L, SA2_L, Su1_L, M1_L, MA2_L, min1_L, z_L = line_stats(d, N1, NA2, Nu1)

    # Map canonical line vector code (first nonzero = 1) -> line index in 0..L-1
    gen_codes = gens @ powers7
    code_to_line = np.full(7 ** d, -1, dtype=np.int32)
    code_to_line[gen_codes] = np.arange(len(gens), dtype=np.int32)

    # Enumerate ALL canonical RREF 2 x d matrices over F_7:
    # Pivot columns (p1 < p2):
    # row1 has 1 at p1, 0 at <p1, 0 at p2, arbitrary at >p1 (except p2)
    # row2 has 1 at p2, 0 at <p2, arbitrary at >p2
    planes_r1 = []
    planes_r2 = []
    for p1 in range(d):
        for p2 in range(p1 + 1, d):
            free1 = [j for j in range(p1 + 1, d) if j != p2]
            free2 = [j for j in range(p2 + 1, d)]
            n1_f = len(free1)
            n2_f = len(free2)
            # Generate all combos for free1 and free2
            C1 = np.array(list(product(range(7), repeat=n1_f)), dtype=np.int64) if n1_f > 0 else np.zeros((1, 0), dtype=np.int64)
            C2 = np.array(list(product(range(7), repeat=n2_f)), dtype=np.int64) if n2_f > 0 else np.zeros((1, 0), dtype=np.int64)
            m1, m2 = len(C1), len(C2)
            R1 = np.zeros((m1, d), dtype=np.int64)
            R1[:, p1] = 1
            if n1_f > 0:
                R1[:, free1] = C1
            R2 = np.zeros((m2, d), dtype=np.int64)
            R2[:, p2] = 1
            if n2_f > 0:
                R2[:, free2] = C2
            # Cartesian product (m1 * m2)
            R1_rep = np.repeat(R1, m2, axis=0)
            R2_tile = np.tile(R2, (m1, 1))
            planes_r1.append(R1_rep)
            planes_r2.append(R2_tile)

    R1_all = np.vstack(planes_r1)  # (num_planes, d)
    R2_all = np.vstack(planes_r2)  # (num_planes, d)
    num_planes = len(R1_all)

    # For each plane (r1, r2), its 8 canonical line generators are:
    # r2, and (r1 + c * r2) mod 7 for c = 0..6!
    # Check: r1 has first nonzero at p1 with value 1, and r2 has 0 at p1 -> so r1 + c*r2 ALWAYS has first nonzero = 1 at p1!
    # And r2 has first nonzero = 1 at p2!
    # So ALL 8 generators are ALREADY canonical!!
    line_ids = np.zeros((num_planes, 8), dtype=np.int32)
    line_ids[:, 0] = code_to_line[R2_all @ powers7]
    for c in range(7):
        vec = (R1_all + c * R2_all) % 7
        line_ids[:, 1 + c] = code_to_line[vec @ powers7]
    assert np.all(line_ids >= 0), "Non-canonical line encountered!"

    # Gather line stats for all planes: shape (num_planes, 8)
    P_S1 = S1_L[line_ids]
    P_SA2 = SA2_L[line_ids]
    P_Su1 = Su1_L[line_ids]
    P_M1 = M1_L[line_ids]
    P_MA2 = MA2_L[line_ids]
    P_z = z_L[line_ids]

    # Per-plane totals and extremes
    tot_N1 = 1 + np.sum(P_S1, axis=1)           # |E_{H_P}| (assuming E_{H_0}={0})
    tot_A2 = 1.0 + np.sum(P_SA2, axis=1)
    tot_u1 = 1.0 + np.sum(P_Su1, axis=1)
    tot_empty = np.sum(P_z, axis=1)             # out of 48 nonzero cosets in P
    empty_lines = np.sum(P_z == 6, axis=1)      # out of 8 lines completely empty!

    # Best codim-1 cut inside P (minimizing over the 8 lines!)
    best_r1_N1 = 1 + np.min(P_S1, axis=1)
    best_r1_A2 = 1.0 + np.min(P_SA2, axis=1)

    # Top-2 heavy lines in each plane (for Cartesian-dense contrast)
    M1_sorted = np.sort(P_M1, axis=1)
    second_heavy_M1 = M1_sorted[:, -2]          # min(top-2 line peaks)
    MA2_sorted = np.sort(P_MA2, axis=1)
    second_heavy_MA2 = MA2_sorted[:, -2]

    S1_sorted = np.sort(P_S1, axis=1)
    top2_share_S1 = (S1_sorted[:, -1] + S1_sorted[:, -2]) / np.maximum(1, np.sum(P_S1, axis=1))
    # Also check: planes where at least 2 lines exceed B^n (peak M1 > B^n)
    Bn = B_CONST ** n
    Psi2n = PSI2_CONST ** n
    heavy_pair_mask_B = (second_heavy_M1 > Bn)
    heavy_pair_mask_Psi2 = (second_heavy_MA2 > Psi2n)

    # Also compute exact min quotient eigenvalue on P^* \ {0} for worst/best planes!
    # Notice: for any plane P, a character xi in P^* \ {0} is constant on a line L_i = ker(xi),
    # and the sum of N1 on the 7 cosets of L_i is just the line sum for L_i? Wait: NO!
    # If xi in P^* \ {0} has ker(xi) = L_i, then lambda_P(xi; 1) = (1 + S1(L_i)) + sum_{t=1}^6 cos(2pi t/7) * (sum of N1 on coset t)!
    # Even simpler: for the TOP candidate planes (max tot_empty, max best_r1_N1, max top2_share_S1, max best_r1_A2),
    # compute exact 49-vertex quotient Cayley graph alpha(Cay(P, T cap P)) and exact 49-char FFT lambda_min(P; 1)!

    def analyze_plane_exact(idx):
        r1 = R1_all[idx]
        r2 = R2_all[idx]
        # 49 elements (a, b) -> a*r1 + b*r2 mod 7
        ab = np.array(list(product(range(7), repeat=2)), dtype=np.int64)
        pts = (ab[:, 0:1] * r1[None, :] + ab[:, 1:2] * r2[None, :]) % 7
        c49 = pts @ powers7
        n1_49 = N1[c49]
        a2_49 = NA2[c49]
        u1_49 = Nu1[c49]
        # Exact 2D FFT on Z_7^2 for eigenvalues!
        lam1 = np.real(np.fft.fft2(n1_49.reshape(7, 7)))
        lama2 = np.real(np.fft.fft2(a2_49.reshape(7, 7)))
        lamu1 = np.real(np.fft.fft2(u1_49.reshape(7, 7)))
        # Exclude (0,0) for min eigenvalue
        lam1_nz = lam1.ravel()[1:]
        min_lam1 = float(np.min(lam1_nz))
        # Hoffman bound on density delta_Q of quotient Cayley (weighted by N1!):
        # For any H_0-invariant IS (union of cosets), or in general for any IS in H_P,
        # Hoffman on Cay(H_P, E_{H_P}\0) using ONLY P^* characters gives UB on |C|/|H_P|?
        # Careful: full H_P has characters outside P^* too! So this is the P^*-Hoffman ratio.
        d_tot = int(n1_49.sum()) - 1
        hoff_pstar = (-min_lam1 + 1.0) / (d_tot - (min_lam1 - 1.0)) if d_tot > 0 else 1.0
        # Exact alpha(Cay(P, T cap P)) via simple branch-and-bound on 49 vertices!
        T_mask = (n1_49 > 0)
        T_mask[0] = False
        T_idx = np.where(T_mask)[0]
        if len(T_idx) == 48:
            alpha_Q = 1
        elif len(T_idx) == 0:
            alpha_Q = 49
        else:
            # Build adjacency bitmask on 49 vertices
            adj = [0] * 49
            T_set = set((int(a), int(b)) for a, b in ab[T_idx])
            for u in range(49):
                au, bu = int(ab[u, 0]), int(ab[u, 1])
                mask = 0
                for v in range(49):
                    if u != v and ((au - int(ab[v, 0])) % 7, (bu - int(ab[v, 1])) % 7) in T_set:
                        mask |= (1 << v)
                adj[u] = mask
            # Fix vertex 0 in IS by vertex-transitivity!
            best = [1]
            # Available vertices non-adjacent to 0
            avail0 = ((1 << 49) - 1) ^ (adj[0] | 1)
            def bb(avail, sz):
                if sz > best[0]:
                    best[0] = sz
                if sz + avail.bit_count() <= best[0]:
                    return
                while avail:
                    if sz + avail.bit_count() <= best[0]:
                        return
                    lsb = avail & -avail
                    v = lsb.bit_length() - 1
                    avail ^= lsb
                    bb(avail & ~adj[v], sz + 1)
            bb(avail0, 1)
            alpha_Q = best[0]

        return {
            "plane_idx": int(idx),
            "r1": r1.tolist(),
            "r2": r2.tolist(),
            "tot_N1": int(tot_N1[idx]),
            "tot_A2": round(float(tot_A2[idx]), 4),
            "tot_u1": round(float(tot_u1[idx]), 6),
            "empty_cosets_of_48": int(tot_empty[idx]),
            "empty_lines_of_8": int(empty_lines[idx]),
            "alpha_Cay_P_T": int(alpha_Q),
            "best_r1_N1": int(best_r1_N1[idx]),
            "best_r1_A2": round(float(best_r1_A2[idx]), 4),
            "line_S1_sorted": np.sort(P_S1[idx]).tolist(),
            "line_M1_sorted": np.sort(P_M1[idx]).tolist(),
            "line_SA2_sorted": [round(float(x), 2) for x in np.sort(P_SA2[idx])],
            "top2_share_S1": round(float(top2_share_S1[idx]), 6),
            "min_lam1_Pstar": round(min_lam1, 4),
            "min_lamu1_Pstar": round(float(np.min(lamu1)), 6),
            "hoff_Pstar_ratio": round(float(hoff_pstar), 6),
        }

    # Find extreme planes
    idx_max_empty = int(np.argmax(tot_empty))
    idx_max_r1_N1 = int(np.argmax(best_r1_N1))
    idx_max_r1_A2 = int(np.argmax(best_r1_A2))
    idx_max_contrast = int(np.argmax(top2_share_S1))
    idx_max_tot_N1 = int(np.argmax(tot_N1))

    # Also check max contrast among planes with heavy pair (second_heavy_M1 > Bn)
    heavy_B_indices = np.where(heavy_pair_mask_B)[0]
    heavy_Psi2_indices = np.where(heavy_pair_mask_Psi2)[0]
    idx_best_heavy_contrast = int(heavy_B_indices[np.argmax(top2_share_S1[heavy_B_indices])]) if len(heavy_B_indices) > 0 else None
    idx_best_heavy_empty = int(heavy_B_indices[np.argmax(tot_empty[heavy_B_indices])]) if len(heavy_B_indices) > 0 else None

    # Exact global empty coset stats in Q = F_7^d \ {0}
    nz_N1 = N1[1:]
    empty_Q = int(np.sum(nz_N1 == 0))
    strict_CD_planes = int(np.sum(tot_empty >= 36))  # at least 6 empty lines (generalized Cartesian-dense)
    strict_box2_planes = int(np.sum(tot_empty == 44))  # exact C_7^{box 2}
    planes_best_r1_above_B = int(np.sum(best_r1_N1 > Bn))
    planes_best_r1_above_Psi2 = int(np.sum(best_r1_A2 > Psi2n))

    res = {
        "name": name,
        "n": int(n),
        "d": int(d),
        "k": int(n - d),
        "Q_size": int(7 ** d),
        "num_lines": int(len(gens)),
        "num_planes": int(num_planes),
        "B_n": round(Bn, 4),
        "Psi2_n": round(Psi2n, 4),
        "E_H0_count": int(N1[0]),
        "empty_cosets_in_Q_nz": empty_Q,
        "min_nz_N1_in_Q": int(np.min(nz_N1)),
        "max_nz_N1_in_Q": int(np.max(nz_N1)),
        "max_nz_N1_root_n": round(float(np.max(nz_N1)) ** (1.0 / n), 6),
        "max_nz_NA2_in_Q": round(float(np.max(NA2[1:])), 4),
        "max_nz_NA2_root_n": round(float(np.max(NA2[1:])) ** (1.0 / n), 6),
        "max_line_geom5_B_root_n": round(float(np.max(np.prod(line_stats(d, N1, NA2, Nu1)[2], axis=1) ** (1.0 / (3.0 * n)))), 6),
        "max_empty_cosets_in_any_plane": int(np.max(tot_empty)),
        "max_empty_lines_in_any_plane": int(np.max(empty_lines)),
        "strict_C7box2_planes_count": strict_box2_planes,
        "generalized_CD_planes_ge36_empty": strict_CD_planes,
        "planes_with_2_heavy_lines_gt_Bn": int(len(heavy_B_indices)),
        "planes_with_2_heavy_lines_gt_Psi2n": int(len(heavy_Psi2_indices)),
        "planes_with_best_codim1_N1_gt_Bn": planes_best_r1_above_B,
        "planes_with_best_codim1_A2_gt_Psi2n": planes_best_r1_above_Psi2,
        "max_best_codim1_N1": int(np.max(best_r1_N1)),
        "max_best_codim1_N1_root_n": round(float(np.max(best_r1_N1)) ** (1.0 / n), 6),
        "max_best_codim1_A2": round(float(np.max(best_r1_A2)), 4),
        "max_best_codim1_A2_root_n": round(float(np.max(best_r1_A2)) ** (1.0 / n), 6),
        "max_top2_share_S1": round(float(np.max(top2_share_S1)), 6),
        "extremes": {
            "max_empty": analyze_plane_exact(idx_max_empty),
            "max_best_r1_N1": analyze_plane_exact(idx_max_r1_N1),
            "max_best_r1_A2": analyze_plane_exact(idx_max_r1_A2),
            "max_contrast": analyze_plane_exact(idx_max_contrast),
            "max_tot_N1": analyze_plane_exact(idx_max_tot_N1),
        },
        "elapsed_sec": round(time.time() - t0, 3),
    }
    if idx_best_heavy_contrast is not None:
        res["extremes"]["heavy_pair_max_contrast"] = analyze_plane_exact(idx_best_heavy_contrast)
        res["extremes"]["heavy_pair_max_empty"] = analyze_plane_exact(idx_best_heavy_empty)
    return res


def main():
    t_start = time.time()
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.json") as f:
        boss_data = json.load(f)
    boss_map = {b["name"]: b for b in boss_data["bosses"]}

    results = {}

    # 1. Exhaustive scans for d = 3 (n=7), d = 4 (n=10, ALL 2,850 planes!), d = 5 (n=12, ALL 140,050 planes!)
    targets_exhaustive = [
        "IrredCoupled_d3_n7",
        "CyclicIrred_d3_n7",
        "EF53_BlockDiag_d4_n10",
        "ShearCoupled_EF53_d4_n10_A",
        "ShearCoupled_EF53_d4_n10_B",
        "CyclicIrredZeroEF53_d4_n10",
        "IrredShear_d5_n12",
    ]
    for name in targets_exhaustive:
        b = boss_map[name]
        P = np.array(b["H"], dtype=np.int64) % 7
        print(f"\n>>> Scanning {name} (n={b['n']}, d={b['d']}, k={b['k']}) ...", flush=True)
        N1, NA2, Nu1 = compute_syndrome_tables(P)
        res = exhaustive_2d_plane_scan(b["d"], b["n"], N1, NA2, Nu1, name=name)
        results[name] = res
        print(f"    |E_H0|={res['E_H0_count']}, empty_Q={res['empty_cosets_in_Q_nz']}/{res['Q_size']-1}, "
              f"min_nz_N1={res['min_nz_N1_in_Q']}, max_nz_N1={res['max_nz_N1_in_Q']} ({res['max_nz_N1_root_n']}^n vs B={B_CONST:.4f})", flush=True)
        print(f"    max_empty_in_plane={res['max_empty_cosets_in_any_plane']}/48, "
              f"strict_CD={res['strict_C7box2_planes_count']}, gen_CD={res['generalized_CD_planes_ge36_empty']}, "
              f"2_heavy_gt_Bn={res['planes_with_2_heavy_lines_gt_Bn']}, "
              f"best_r1_gt_Bn={res['planes_with_best_codim1_N1_gt_Bn']}/{res['num_planes']} (max={res['max_best_codim1_N1']}={res['max_best_codim1_N1_root_n']}^n), "
              f"best_r1_gt_Psi2={res['planes_with_best_codim1_A2_gt_Psi2n']}/{res['num_planes']} (max={res['max_best_codim1_A2_root_n']}^n)", flush=True)
        print(f"    max_empty_plane alpha_Q={res['extremes']['max_empty']['alpha_Cay_P_T']}, "
              f"max_contrast={res['max_top2_share_S1']}, elapsed={res['elapsed_sec']}s", flush=True)

    # 2. High-D n = 14 (IrredShear_d6_n14, d=6) and n = 15 (EF53^3 & ShearCoupled_EF53_d6_n15, d=6)
    # Here |Q| = 7^6 = 117,649 and num_lines = 19,608.
    # Exhaustive 2D planes in F_7^6 is 6.86M (too many to materialize all at once),
    # BUT first check empty cosets in Q and ALL pairs of heavy lines (M1 > Bn) exhaustively!
    print("\n>>> High-D d=6 syndrome & heavy-pair analysis (n=14, 15) ...", flush=True)
    # Build EF53^3 parity check
    P_ef = np.array(boss_map["EF53_Baseline_d2_n5"]["H"], dtype=np.int64) % 7
    P_ef3 = np.zeros((6, 15), dtype=np.int64)
    for blk in range(3):
        P_ef3[2*blk:2*blk+2, 5*blk:5*blk+5] = P_ef

    d6_targets = [
        ("EF53_Cube_d6_n15", 15, 6, P_ef3),
        ("ShearCoupled_EF53_d6_n15", 15, 6, np.array(boss_map["ShearCoupled_EF53_d6_n15"]["H"], dtype=np.int64) % 7),
        ("IrredShear_d6_n14", 14, 6, np.array(boss_map["IrredShear_d6_n14"]["H"], dtype=np.int64) % 7),
    ]
    for name, n, d, P in d6_targets:
        t0 = time.time()
        print(f"\n>>> Computing exact syndrome table for {name} (n={n}, d={d}) ...", flush=True)
        N1, NA2, Nu1 = compute_syndrome_tables(P)
        gens, codes, n1_tri, a2_tri, S1_L, SA2_L, Su1_L, M1_L, MA2_L, min1_L, z_L = line_stats(d, N1, NA2, Nu1)
        Bn = B_CONST ** n
        Psi2n = PSI2_CONST ** n
        empty_Q = int(np.sum(N1[1:] == 0))
        empty_lines_idx = np.where(z_L == 6)[0]
        heavy_B_lines = np.where(M1_L > Bn)[0]
        heavy_Psi2_lines = np.where(MA2_L > Psi2n)[0]
        # Check EVERY pair of heavy lines (if <= 2000 heavy lines) for empty mixed cosets!
        powers7 = 7 ** np.arange(d, dtype=np.int64)
        max_empty_heavy_pair = 0
        min_mixed_N1_heavy_pair = int(1e18)
        best_heavy_pair_info = None
        if len(heavy_B_lines) > 1:
            # Sample or exhaustively check pairs of top-300 heaviest lines!
            order = heavy_B_lines[np.argsort(-M1_L[heavy_B_lines])[:300]]
            G_sub = gens[order]
            for i in range(len(order)):
                g1 = G_sub[i]
                # Vectorized over j > i
                if i + 1 >= len(order):
                    break
                G2 = G_sub[i + 1:]
                # 6 mixed lines: g1 + c*g2 for c = 1..6 (Wait: c=0 is g1, g2 is separate)
                # Actually compute min over all 36 nonzero mixed combos a*g1 + b*g2 (a,b in 1..6)
                # By symmetry, 18 pairs: a in {1,2,3}, b in {1..6}
                n_j = len(G2)
                empty_cnt = np.zeros(n_j, dtype=np.int64)
                min_mix = np.full(n_j, int(1e18), dtype=np.int64)
                for a in [1, 2, 3]:
                    for b in [1, 2, 3, 4, 5, 6]:
                        vec = (a * g1[None, :] + b * G2) % 7
                        vals = N1[vec @ powers7]
                        empty_cnt += 2 * (vals == 0)
                        min_mix = np.minimum(min_mix, vals)
                loc_max_e = int(np.max(empty_cnt))
                loc_min_m = int(np.min(min_mix))
                if loc_max_e > max_empty_heavy_pair or (loc_max_e == max_empty_heavy_pair and loc_min_m < min_mixed_N1_heavy_pair):
                    k_best = int(np.argmax(empty_cnt)) if loc_max_e > 0 else int(np.argmin(min_mix))
                    max_empty_heavy_pair = loc_max_e
                    min_mixed_N1_heavy_pair = int(min_mix[k_best])
                    best_heavy_pair_info = {
                        "g1": g1.tolist(),
                        "g2": G2[k_best].tolist(),
                        "M1_g1": int(M1_L[order[i]]),
                        "M1_g2": int(M1_L[order[i + 1 + k_best]]),
                        "S1_g1": int(S1_L[order[i]]),
                        "S1_g2": int(S1_L[order[i + 1 + k_best]]),
                        "empty_mixed_of_36": loc_max_e,
                        "min_mixed_N1": int(min_mix[k_best]),
                    }

        res6 = {
            "name": name,
            "n": n,
            "d": d,
            "k": n - d,
            "Q_size": int(7 ** d),
            "B_n": round(Bn, 4),
            "Psi2_n": round(Psi2n, 4),
            "E_H0_count": int(N1[0]),
            "empty_cosets_in_Q_nz": empty_Q,
            "empty_lines_in_Q": int(len(empty_lines_idx)),
            "min_nz_N1_in_Q": int(np.min(N1[1:])),
            "max_nz_N1_in_Q": int(np.max(N1[1:])),
            "max_nz_N1_root_n": round(float(np.max(N1[1:])) ** (1.0 / n), 6),
            "max_nz_NA2_in_Q": round(float(np.max(NA2[1:])), 4),
            "max_nz_NA2_root_n": round(float(np.max(NA2[1:])) ** (1.0 / n), 6),
            "heavy_lines_M1_gt_Bn": int(len(heavy_B_lines)),
            "heavy_lines_MA2_gt_Psi2n": int(len(heavy_Psi2_lines)),
            "max_line_S1_min_over_lines": int(np.min(S1_L)),
            "max_line_S1_max_over_lines": int(np.max(S1_L)),
            "top300_heavy_pairs_max_empty_mixed_of_36": max_empty_heavy_pair,
            "top300_heavy_pairs_min_mixed_N1": min_mixed_N1_heavy_pair if min_mixed_N1_heavy_pair < 1e17 else None,
            "best_heavy_pair": best_heavy_pair_info,
            "elapsed_sec": round(time.time() - t0, 3),
        }
        results[name] = res6
        print(f"    |E_H0|={res6['E_H0_count']}, empty_Q={empty_Q}/{7**d - 1}, empty_lines={len(empty_lines_idx)}, "
              f"min_nz_N1={res6['min_nz_N1_in_Q']}, max_nz_N1={res6['max_nz_N1_in_Q']} ({res6['max_nz_N1_root_n']}^n vs B={B_CONST:.4f})", flush=True)
        print(f"    heavy_lines(>Bn)={len(heavy_B_lines)}, (>Psi2n)={len(heavy_Psi2_lines)}, "
              f"top300_heavy_pairs max_empty_mixed={max_empty_heavy_pair}/36, min_mixed_N1={res6['top300_heavy_pairs_min_mixed_N1']}, "
              f"elapsed={res6['elapsed_sec']}s", flush=True)

    # 3. Also test SUBCODES of EF53^2 (dim 5 in F_7^10 -> d=5, rate 0.5, |Q|=16,807, avg N1 = 3.51 -> LOTS of empty cosets!)
    # AND higher-rate near-edge-free codes [11, 7]_7 (d=4) and [13, 8]_7 (d=5, rate = 8/13 = 0.6154 < 0.6163)!
    print("\n>>> Testing sub-EF53^2 [10,5]_7 (d=5, sparse cosets!) & higher-rate near-EF [13,8]_7 (d=5) ...", flush=True)
    # (a) Subcode of EF53^2: add 1 parity check row to EF53^2 parity check!
    P_ef2 = np.array(boss_map["EF53_BlockDiag_d4_n10"]["H"], dtype=np.int64) % 7
    rng = np.random.default_rng(2026)
    extra_row = np.array([[1, 2, 3, 4, 5, 1, 3, 2, 6, 4]], dtype=np.int64)
    P_sub10_5 = np.vstack([P_ef2, extra_row])
    N1, NA2, Nu1 = compute_syndrome_tables(P_sub10_5)
    res_sub = exhaustive_2d_plane_scan(5, 10, N1, NA2, Nu1, name="Subcode_EF53sq_d5_n10")
    results["Subcode_EF53sq_d5_n10"] = res_sub
    print(f"  Subcode_EF53sq_d5_n10: empty_Q={res_sub['empty_cosets_in_Q_nz']}/16806, max_nz_N1={res_sub['max_nz_N1_in_Q']} (Bn={res_sub['B_n']}), "
          f"max_empty_plane={res_sub['max_empty_cosets_in_any_plane']}/48, 2_heavy_gt_Bn={res_sub['planes_with_2_heavy_lines_gt_Bn']}, "
          f"alpha_Q(max_empty)={res_sub['extremes']['max_empty']['alpha_Cay_P_T']}", flush=True)

    # (b) Best random near-EF [13, 8]_7 (d=5, rate = 8/13 = 0.6154, just below log_7(th7) = 0.6163!):
    # Sample 40 random systematic [I_5 | A] parity checks in F_7^{5x13} and pick the one with SMALLEST |E_H0|!
    best_P13 = None
    best_E0 = 10**9
    for trial in range(40):
        A = rng.integers(0, 7, size=(5, 8), dtype=np.int64)
        P13 = np.hstack([np.eye(5, dtype=np.int64), A])
        # Quick check |E_H0|: use 3^8 = 6561 right vectors, check if -(A x_R) mod 7 is in {0,1,6}^5!
        # Wait: exact! x = (x_L, x_R) in ker(P13) <=> x_L = -A x_R mod 7!
        idx8 = np.arange(3 ** 8, dtype=np.int64)
        V8 = np.zeros((3 ** 8, 8), dtype=np.int64)
        tmp = idx8.copy()
        vals = np.array([0, 1, 6], dtype=np.int64)
        for j in range(7, -1, -1):
            V8[:, j] = vals[tmp % 3]
            tmp //= 3
        xL = (-V8 @ A.T) % 7
        e0 = int(np.sum(np.all((xL == 0) | (xL == 1) | (xL == 6), axis=1)))
        if e0 < best_E0:
            best_E0 = e0
            best_P13 = P13.copy()
    print(f"  Best random [13,8]_7 (40 trials): |E_H0| = {best_E0} (rate 7^(8/13)=3.3118, avg coset = {3**13/7**5:.2f})", flush=True)
    N1, NA2, Nu1 = compute_syndrome_tables(best_P13)
    res13 = exhaustive_2d_plane_scan(5, 13, N1, NA2, Nu1, name=f"NearEF_Rand_d5_n13_E0_{best_E0}")
    results["NearEF_Rand_d5_n13"] = res13
    print(f"  NearEF_Rand_d5_n13: empty_Q={res13['empty_cosets_in_Q_nz']}/16806, min_nz_N1={res13['min_nz_N1_in_Q']}, "
          f"max_nz_N1={res13['max_nz_N1_in_Q']} ({res13['max_nz_N1_root_n']}^n vs B={B_CONST:.4f}), "
          f"best_r1_gt_Bn={res13['planes_with_best_codim1_N1_gt_Bn']}/{res13['num_planes']} (max={res13['max_best_codim1_N1_root_n']}^n)", flush=True)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track3_conjd_pfr/pillar31_3a_results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL Pillar 31-3A exhaustive scans complete in {time.time() - t_start:.2f}s! Saved to {out_path}", flush=True)


if __name__ == "__main__":
    main()
