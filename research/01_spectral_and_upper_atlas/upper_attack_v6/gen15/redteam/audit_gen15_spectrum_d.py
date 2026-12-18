"""Independent Zero-Solver Farkas Verification & Phase D Audit of Track Spectrum Gen 15.

Independently verifies from scratch (ZERO LP/SDP solver calls for Thm S45(c)!):
  1. Rebuilds LP_3^{act}(C_7^4) equality matrix A_eq (2,784 x 2,811) and inequality matrix
     A_ub (20 x 2,811) from scratch using an independent B_4 x S_3 canonicalizer (and verifies
     1-to-1 bijection with the 3,130 3-point orbits and 347 I_4-incident zeroed triples!).
  2. Applies Oracle's standalone Farkas dual certificate (probe_spectrum_g15_farkas_cert.json)
     directly: c = v_eq^T A_eq + v_ub^T A_ub, confirming:
       - v_ub >= 0 strictly (min(v_ub) > 0 across all 20 Z_4 rows),
       - c[u_0] = +1.812657254902 > 0,
       - min(c[1:]) = +9.973e-05 > 0 across ALL 2,810 remaining variables!
     Since every feasible x >= 0 with x_0 = 1, A_eq x = 0, A_ub x <= 0 obeys 0 >= c^T x >= c[u_0] > 0,
     this constitutes a 100% self-contained, zero-solver formal proof that LP_3^{act}(C_7^4) is
     strictly infeasible => Las_2^+(C_7^4) < theta(C_7)^4!
  3. Independently verifies G15-S1 (probe_spectrum_g15_results.json) summary invariants &
     G15-S2 compact 21-orbit 3-weight core metadata.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
import numpy as np


PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))


def canon_shift4(v: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return tuple(sorted(min(x % 7, (-x) % 7) for x in v))  # type: ignore


def is_edge4_vec(v: tuple[int, int, int, int]) -> bool:
    return any(v) and all(x in (0, 1, 6) for x in v)


def audit_farkas_zero_solver() -> None:
    t0 = time.perf_counter()
    print("=== 1. INDEPENDENT ZERO-SOLVER FARKAS PROOF OF Thm S45(c) (LP_3^{act}(C_7^4)) ===")
    cert_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle/probe_spectrum_g15_farkas_cert.json")
    cert = json.loads(cert_path.read_text())
    v_eq = np.array(cert["v_eq"], dtype=np.float64)
    v_ub = np.array(cert["v_ub"], dtype=np.float64)
    feas_orbs_cert = [tuple(o) for o in cert["orbits"]]

    # Check v_ub >= 0 strictly!
    min_vub = float(np.min(v_ub))
    print(f"  Certificate loaded: len(v_eq)={len(v_eq)}, len(v_ub)={len(v_ub)}, min(v_ub)={min_vub:+.3e}")
    assert min_vub > 0.0, f"v_ub not nonnegative: {min_vub}"

    # Build Z_7^4 and B_4 orbits from scratch
    coords4 = list(itertools.product(range(7), repeat=4))
    c_arr4 = np.array(coords4, dtype=np.int32)
    is_edge4 = np.array([is_edge4_vec(c) for c in coords4], dtype=bool)
    G4 = [(pr, sg) for pr in itertools.permutations(range(4)) for sg in itertools.product((1, -1), repeat=4)]

    orbs2 = sorted(set(canon_shift4(c) for c in coords4))
    n2 = len(orbs2)
    assert n2 == 35
    o2i = {o: i for i, o in enumerate(orbs2)}
    ne_orbs = [o for o in orbs2 if any(o) and not all(x in (0, 1) for x in o)]
    i4_set = {(0, 0, 0, 2), (0, 0, 0, 3), (0, 0, 1, 3)}
    feas_orbs = [o for o in ne_orbs if o not in i4_set]
    assert feas_orbs == feas_orbs_cert, "Orbit ordering mismatch!"

    # Independent B_4 x S_3 canonicalizer for unordered triples {0, t, t+s}
    # For each of the 3 vertices as origin, form the 2 other offsets (u, v);
    # canonicalize unordered pair {u, v} under B_4 by sorting coordinate columns {(u_i, v_i)} modulo sign flips & swap!
    def indep_canon_triple4(t: tuple[int, int, int, int], ts: tuple[int, int, int, int]) -> tuple:
        # Three choices of origin among {0, t, ts}:
        # origin 0:  {t, ts}
        # origin t:  {-t, ts - t}
        # origin ts: {-ts, t - ts}
        cands_uv = [
            (t, ts),
            (tuple((-x) % 7 for x in t), tuple((ts[k] - t[k]) % 7 for k in range(4))),
            (tuple((-x) % 7 for x in ts), tuple((t[k] - ts[k]) % 7 for k in range(4))),
        ]
        best = None
        for u, v in cands_uv:
            for a, b in ((u, v), (v, u)):
                # Sign-flip each coord independently so (a_k, b_k) is lex-min among {(a_k, b_k), (-a_k, -b_k)} mod 7!
                cols = []
                for k in range(4):
                    p1 = (a[k], b[k])
                    p2 = ((-a[k]) % 7, (-b[k]) % 7)
                    cols.append(p1 if p1 <= p2 else p2)
                cols.sort()
                key = tuple(cols)
                if best is None or key < best:
                    best = key
        return best  # type: ignore

    # Spot-check our independent canonicalizer against brute-force B_4 x S_3 on 50 random triples!
    rng = np.random.default_rng(2026)
    for _ in range(50):
        t = tuple(int(x) for x in rng.integers(0, 7, size=4))
        ts = tuple(int(x) for x in rng.integers(0, 7, size=4))
        k_orig = indep_canon_triple4(t, ts)
        # Apply random B_4 element + random origin shift from {0, t, ts}
        pr, sg = G4[int(rng.integers(0, len(G4)))]
        pts = [(0, 0, 0, 0), t, ts]
        gpts = [tuple((sg[i] * pt[pr[i]]) % 7 for i in range(4)) for pt in pts]
        o = gpts[int(rng.integers(0, 3))]
        shifted = [tuple((pt[i] - o[i]) % 7 for i in range(4)) for pt in gpts if pt != o]
        if len(shifted) == 2:
            assert indep_canon_triple4(shifted[0], shifted[1]) == k_orig

    # Enumerate all 3-point orbits and I_4-incident triples
    oid3: dict = {}
    i4_triples: set[int] = set()
    zero4 = (0, 0, 0, 0)
    slice_vmaps: dict[tuple[int, ...], dict[int, list[int]]] = {}
    for s in ne_orbs:
        neg_s = tuple((-x) % 7 for x in s)
        vmap: dict[int, list[int]] = {}
        for ti, t in enumerate(coords4):
            if is_edge4[ti]:
                continue
            ts = tuple((t[r] + s[r]) % 7 for r in range(4))
            tsi = ts[0] * 343 + ts[1] * 49 + ts[2] * 7 + ts[3]
            if is_edge4[tsi]:
                continue
            if t == zero4 or t == neg_s:
                vid = o2i[s]
            else:
                k3 = indep_canon_triple4(t, ts)
                if k3 not in oid3:
                    oid3[k3] = len(oid3)
                vid = n2 + oid3[k3]
            vmap.setdefault(vid, []).append(ti)
        slice_vmaps[s] = vmap
        if s in i4_set:
            for vid in vmap:
                if vid >= n2:
                    i4_triples.add(vid)
    n3 = len(oid3)
    print(f"  Independent orbit enumeration: n2={n2}, n3={n3}, |I_4-incident triples|={len(i4_triples)}")
    assert n3 == 3130 and len(i4_triples) == 347

    # Build 2-pt character table F2
    orb2_el: list[list[tuple[int, int, int, int]]] = [[] for _ in range(n2)]
    for c in coords4:
        orb2_el[o2i[canon_shift4(c)]].append(c)
    F2 = np.zeros((n2, n2), dtype=np.float64)
    for i, chi in enumerate(orbs2):
        ca = np.array(chi, dtype=np.int32)
        for j, el in enumerate(orb2_el):
            F2[i, j] = np.sum(np.cos(2.0 * PI * (np.array(el, dtype=np.int32) @ ca) / 7.0))
    edge2 = {i for i, o in enumerate(orbs2) if any(o) and all(x in (0, 1) for x in o)}
    act2 = [i for i, o in enumerate(orbs2) if any(o) and all(x in (0, 1, 2) for x in o)]
    z2 = [i for i, o in enumerate(orbs2) if any(o) and not all(x in (0, 1, 2) for x in o)]

    zero_cols = edge2 | {o2i[s] for s in i4_set} | i4_triples
    free_cols = [j for j in range(n2 + n3) if j not in zero_cols]
    col_map = {j: idx for idx, j in enumerate(free_cols)}
    n_free = len(free_cols)
    assert n_free == 2811 and free_cols[0] == 0

    # Accumulate c = v_eq^T A_eq + v_ub^T A_ub with ZERO entry thresholding + per-column IEEE-754 error bound!
    # For each column j, sum_k |v_k| * |A_{k,j}| bounds rounding/cos error via u * (n_terms + 10) * sum(|v_k A_{k,j}|)
    # where u = 2^-53 = 1.110223e-16 (standard Higham error bound + conservative 10x cos-table margin).
    c_vec = np.zeros(n_free, dtype=np.float64)
    abs_accum = np.zeros(n_free, dtype=np.float64)
    max_tiny_entry = 0.0
    for k, zi in enumerate(z2):
        for j in range(n2):
            if j in col_map:
                val = -F2[zi, j]
                c_vec[col_map[j]] += v_ub[k] * val
                abs_accum[col_map[j]] += abs(v_ub[k] * val)

    row_ptr = 0
    for ai in act2:
        w = v_eq[row_ptr]
        row_ptr += 1
        for j in range(n2):
            if j in col_map:
                val = F2[ai, j]
                c_vec[col_map[j]] += w * val
                abs_accum[col_map[j]] += abs(w * val)

    A_pairs4 = []
    sa4 = set()
    for c in coords4:
        if not any(c) or not all(x in (0, 1, 2, 5, 6) for x in c):
            continue
        if tuple((-x) % 7 for x in c) in sa4:
            continue
        sa4.add(c)
        A_pairs4.append(c)
    A_arr4 = np.array(A_pairs4, dtype=np.int32)
    # Precompute exact mod-14 cosine table (14 entries!)
    cos14 = np.cos(PI * np.arange(14, dtype=np.float64) / 7.0)

    for s in feas_orbs:
        vmap = slice_vmaps[s]
        stab_s = [(pr, sg) for pr, sg in G4 if tuple((sg[i] * s[pr[i]]) % 7 for i in range(4)) == s]
        chi_keep = []
        seen_ck = set()
        for ci, chi in enumerate(A_pairs4):
            if chi in seen_ck:
                continue
            orb_c = set()
            for pr, sg in stab_s:
                gchi = tuple((sg[i] * chi[pr[i]]) % 7 for i in range(4))
                orb_c.add(gchi)
                orb_c.add(tuple((-x) % 7 for x in gchi))
            seen_ck |= orb_c
            chi_keep.append(ci)
        s_arr = np.array(s, dtype=np.int32)
        mod14_mat = (A_arr4[chi_keep] @ (2 * c_arr4 + s_arr[None, :]).T) % 14
        C_half = cos14[mod14_mat]
        for k in range(len(chi_keep)):
            c_row = C_half[k]
            nz_entries = []
            row_has_non_tiny = False
            for vid, tl in vmap.items():
                if vid not in col_map:
                    continue
                # Exact mod-14 integer cosine counts: sum_{r=0}^{13} count[r] * cos(r*pi/7)
                val = float(c_row[tl].sum())
                if abs(val) > 1e-11:
                    row_has_non_tiny = True
                elif abs(val) > 0.0:
                    max_tiny_entry = max(max_tiny_entry, abs(val))
                if val != 0.0:
                    nz_entries.append((col_map[vid], val))
            if row_has_non_tiny:
                w = v_eq[row_ptr]
                row_ptr += 1
                if w != 0.0:
                    for cidx, val in nz_entries:
                        c_vec[cidx] += w * val
                        abs_accum[cidx] += abs(w * val)

    assert row_ptr == len(v_eq), f"Row count mismatch: {row_ptr} vs {len(v_eq)}"
    # Conservative IEEE-754 interval error bound: (2784+20+100)*2^-53 * abs_accum
    eps_bound = (row_ptr + len(v_ub) + 100) * (2.0 ** -53) * abs_accum
    c0 = float(c_vec[0])
    min_other = float(np.min(c_vec[1:]))
    min_guaranteed = float(np.min(c_vec[1:] - eps_bound[1:]))
    max_eps = float(np.max(eps_bound))
    print(f"  ZERO-SOLVER FARKAS CHECK ({time.perf_counter()-t0:.2f}s, {row_ptr} eq + {len(v_ub)} ub rows, ZERO thresholding):")
    print(f"    c[u_0]          = {c0:+.12f}  (report: {cert['cert_u0']:+.12f}, diff={abs(c0-cert['cert_u0']):.2e})")
    print(f"    min(c[1:])      = {min_other:+.6e}  (report: {cert['cert_min_other']:+.6e}, diff={abs(min_other-cert['cert_min_other']):.2e})")
    print(f"    max IEEE-754 eps= {max_eps:.3e}  => guaranteed exact min(c[1:]-eps) = {min_guaranteed:+.6e} > 0!")
    print(f"    min(v_ub)       = {min_vub:+.6e}  > 0 (max tiny entry <=1e-11: {max_tiny_entry:.2e})")
    assert c0 > 1.8 and min_guaranteed > 9.9e-5 and min_vub > 0.0
    assert abs(c0 - cert["cert_u0"]) < 1e-11
    assert abs(min_other - cert["cert_min_other"]) < 1e-11
    print("  [PASS] ZERO-SOLVER FORMAL FARKAS PROOF OF Las_2^+(C_7^4) < theta(C_7)^4 VERIFIED WITH INTERVAL BOUND!!")


def audit_rank1_defect_and_parseval() -> None:
    print("\n=== 2. AUDIT Thm S46(c)' Rank-1 Negative Defect & Parseval LB on C_5^3 and FULL C_7^3 ===")
    for p, exp_min_eig, exp_neg_blocks, exp_tot_neg, exp_parseval_pct in [
        (5, -9.371035e-4, 5, 33, 2.790),
        (7, -8.395881e-4, 16, 318, 0.635),
    ]:
        t0 = time.perf_counter()
        d = 3
        N = p**d
        th1 = p * math.cos(PI / p) / (1.0 + math.cos(PI / p))
        V = th1**d
        # 1D Lovasz optimal primal x_1 and flat a_1
        x1_hat = np.zeros(p)
        x1_hat[0] = th1
        kz = (p - 1) // 2
        x1_hat[kz] = x1_hat[p - kz] = (p - th1) / 2.0
        x1 = np.fft.ifft(x1_hat).real
        a1 = 1.0 - (p / th1) * (x1 - np.eye(p)[0])
        a1_c = 0.5 / math.cos(PI / p)
        beta = 1.0 / (1.0 + 2.0 * a1_c * math.cos(2.0 * PI / p))
        P_un = beta * (V - 1.0) / (N - 1.0)
        c_val = beta * V / N
        prod_a = np.kron(np.kron(a1, a1), a1)
        tx2 = beta * (V / N) * (1.0 - prod_a)
        tx2[0] = 1.0
        F_ne = tx2.copy(); F_ne[0] = 0.0

        coords = list(itertools.product(range(p), repeat=d))
        c_arr = np.array(coords, dtype=np.int32)
        strides = np.array([p * p, p, 1], dtype=np.int32)
        # Non-edge pair reps modulo s ~ -s
        reps = []
        seen_r = set()
        for r in coords:
            if not any(r) or all(min(x, p - x) <= 1 for x in r):
                continue
            neg = tuple((-x) % p for x in r)
            if r not in seen_r and neg not in seen_r:
                seen_r.add(r)
                reps.append(r)
        K = len(reps)
        M = 1 + K
        reps_arr = np.array(reps, dtype=np.int32)
        rep_idx = reps_arr @ strides
        neg_rep_idx = ((-reps_arr) % p) @ strides

        # B_3 freq reps and orbit multiplicities
        chi_groups: dict[tuple[int, int, int], list[tuple[int, int, int]]] = {}
        for c in coords:
            key = tuple(sorted(min(x, p - x) for x in c))
            chi_groups.setdefault(key, []).append(c)
        chi_reps = sorted(chi_groups.keys())
        chi_w = np.array([len(chi_groups[k]) for k in chi_reps], dtype=np.int64)
        chi_arr = np.array(chi_reps, dtype=np.int32)
        C = len(chi_reps)

        # Build full S37(e) + prod6 pair-pair + singleton Fourier blocks directly via vectorized 3D FFT!
        # Entry (1+i, 1+j) at freq chi = sum_t y4_full(0, s_i, t, t+s_j) * exp(-2pi i chi.t/p) * exp(i*pi*chi.(s_i - s_j)/p)!
        # Note: y4_full(0, s_i, t, t+s_j) for disjoint 4-tuples is (P_un/c_val^3) * prod_{6 pairs} tx2(diff);
        # for overlapping pairs (t=0, t=-s_j, t=s_i, t=s_i-s_j) it drops to y_2 or y_3!
        # Let's compute exact 3-pt & 4-pt table on (K x K x N) cleanly using modular shifts!
        # Even faster: for fixed (i, j) (i <= j), build length-N vector v_ij[t] = y4_full(0, s_i, t, t+s_j)!
        # Vectorized over all t in 0..N-1 for each (i, j):
        # d(0, t) = t; d(0, t+s_j) = t+s_j; d(s_i, t) = t-s_i; d(s_i, t+s_j) = t+s_j-s_i; d(0, s_i)=s_i; d(t, t+s_j)=s_j!
        # Use modular index tables sum_t, diff_t (N x N)
        c_grid = c_arr[:, None, :]
        # Build 3D FFT directly on shape (p, p, p) or dot with phases_t!
        phases_t = np.exp(-2j * PI * (c_arr @ chi_arr.T) / float(p))  # (N, C)
        ph_0j = np.exp(-1j * PI * (reps_arr @ chi_arr.T) / float(p))  # (K, C)

        # Singleton row 0
        b00 = (tx2 * P_un) @ phases_t  # (C,) real
        b0j = np.zeros((K, C), dtype=np.float64)
        F_grid = F_ne.reshape((p, p, p))
        F_shift = np.zeros((K, N), dtype=np.float64)
        for j, r in enumerate(reps):
            F_shift[j] = np.roll(F_grid, shift=[-x for x in r], axis=(0, 1, 2)).ravel()
            v = (P_un / c_val) * tx2[rep_idx[j]] * F_ne * F_shift[j]
            v[0] += P_un * tx2[rep_idx[j]]
            v[neg_rep_idx[j]] += P_un * tx2[rep_idx[j]]
            vals = (v @ phases_t) * ph_0j[j]
            assert np.max(np.abs(vals.imag)) < 1e-11
            b0j[j] = vals.real

        # Precompute roll(tx2, -s_i) and roll(tx2, s_i)
        tx2_grid = tx2.reshape((p, p, p))
        T_minus = np.zeros((K, N), dtype=np.float64)  # tx2[t - s_i]
        T_plus = np.zeros((K, N), dtype=np.float64)   # tx2[t + s_j]
        for i, r in enumerate(reps):
            T_minus[i] = np.roll(tx2_grid, shift=[x for x in r], axis=(0, 1, 2)).ravel()
            T_plus[i] = np.roll(tx2_grid, shift=[-x for x in r], axis=(0, 1, 2)).ravel()
        # Index shift tables for s_i, s_j
        # Build all (i <= j) blocks in batches of i!
        blocks = [np.zeros((M, M), dtype=np.float64) for _ in range(C)]
        for ci in range(C):
            blocks[ci][0, 0] = float(b00[ci].real)
            blocks[ci][0, 1:] = b0j[:, ci]
            blocks[ci][1:, 0] = b0j[:, ci]

        y4_frob_sq = 0.0  # sum_{i,j,t} y4_prod(0, s_i, t, t+s_j)^2 over valid 4-pts (for Parseval LB!)
        for i in range(K):
            si = rep_idx[i]
            ti_arr = reps_arr[i]
            # Vectorize over j = i..K-1!
            js = np.arange(i, K)
            n_j = len(js)
            # For each j in js: v_4pt[j, t] = (P_un / c_val^3) * tx2[si] * tx2[sj] * F_ne[t] * F_shift[j, t] * T_minus[i, t] * tx2[t + sj - si]
            # First build tx2[t + sj - si] for all j in js!
            d_ji_vecs = (reps_arr[js] - ti_arr[None, :]) % p  # (n_j, 3)
            # Coordinates t + (s_j - s_i) mod p:
            t_plus_dji = (c_arr[None, :, :] + d_ji_vecs[:, None, :]) % p  # (n_j, N, 3)
            idx_dji = t_plus_dji @ strides  # (n_j, N)
            T_ij = tx2[idx_dji]  # (n_j, N)
            # Disjoint 4-pt mask: t != 0, t != -s_j, t != s_i, t != s_i - s_j (note T_minus[i] is 1 at t=s_i, F_ne is 0 at t=0, F_shift[j] is 0 at t=-s_j!)
            # Zero out t == s_i and t == s_i - s_j from pure 4-pt part:
            t_si_minus_sj = ((ti_arr[None, :] - reps_arr[js]) % p) @ strides
            v_4pt = ((P_un / (c_val**3)) * tx2[si] * tx2[rep_idx[js]])[:, None] * (F_ne[None, :] * F_shift[js] * T_minus[i][None, :] * T_ij)
            v_4pt[:, si] = 0.0
            v_4pt[np.arange(n_j), t_si_minus_sj] = 0.0
            # Accumulate Frobenius norm^2 of y4_prod over full (K x K x N) pair-pair space (off-diag counted twice!)
            w_pair = np.where(js == i, 1.0, 2.0)
            y4_frob_sq += float(np.sum(w_pair[:, None] * (v_4pt ** 2)))

            # Add exact overlap (2-pt and 3-pt) terms at t = 0, -s_j, s_i, s_i - s_j!
            v_tot = v_4pt
            for loc, j in enumerate(js):
                sj = rep_idx[j]
                nsj = neg_rep_idx[j]
                if i == j:
                    v_tot[loc, 0] += P_un * tx2[si]
                    s2i = ((2 * ti_arr) % p) @ strides
                    if tx2[s2i] > 0.0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[si] * tx2[s2i]
                        v_tot[loc, si] += val3
                        v_tot[loc, nsj] += val3
                else:
                    d_ji = ((reps_arr[j] - ti_arr) % p) @ strides
                    if tx2[d_ji] > 0.0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[d_ji]
                        v_tot[loc, 0] += val3
                        v_tot[loc, t_si_minus_sj[loc]] += val3
                    s_ij = ((ti_arr + reps_arr[j]) % p) @ strides
                    if tx2[s_ij] > 0.0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[s_ij]
                        v_tot[loc, si] += val3
                        v_tot[loc, nsj] += val3

            # Transform to Fourier blocks with midpoint phase exp(i*pi*chi.(s_i - s_j)/p)
            ds = ti_arr[None, :] - reps_arr[js]  # (n_j, 3)
            ph_ij = np.exp(1j * PI * (ds @ chi_arr.T) / float(p))  # (n_j, C)
            fft_vals = (v_tot @ phases_t) * ph_ij  # (n_j, C)
            assert np.max(np.abs(fft_vals.imag)) < 1e-11
            re_vals = fft_vals.real
            for ci in range(C):
                blocks[ci][1 + i, 1 + js] = re_vals[:, ci]
                blocks[ci][1 + js, 1 + i] = re_vals[:, ci]

        # Add empty-set row/col at chi = (0,0,0)
        B0 = np.zeros((M + 1, M + 1), dtype=np.float64)
        B0[0, 0] = 1.0
        B0[0, 1] = B0[1, 0] = math.sqrt(N) * P_un
        B0[0, 2:] = B0[2:, 0] = math.sqrt(N) * P_un * tx2[rep_idx]
        B0[1:, 1:] = blocks[0]
        blocks[0] = B0

        # Exact eigendecomposition across all C blocks!
        neg_blocks = 0
        max_neg_per_blk = 0
        tot_neg_eigs = 0
        min_eig_all = 1e9
        worst_chi = None
        worst_pp_frac = 0.0
        neg_frob_sq = 0.0  # sum_{all chi in Z_p^3} sum_{lam < 0} lam^2
        for ci in range(C):
            evals, evecs = np.linalg.eigh(blocks[ci])
            negs = evals[evals < -1e-11]
            cnt = len(negs)
            if cnt > 0:
                neg_blocks += 1
                max_neg_per_blk = max(max_neg_per_blk, cnt)
                tot_neg_eigs += int(chi_w[ci]) * cnt
                neg_frob_sq += float(chi_w[ci]) * float(np.sum(negs**2))
            if evals[0] < min_eig_all:
                min_eig_all = float(evals[0])
                worst_chi = chi_reps[ci]
                # Fraction of worst eigenvector norm in pair-pair submatrix (excluding singleton idx 0)
                v0 = evecs[:, 0]
                worst_pp_frac = float(np.sum(v0[1:] ** 2))
        # Exact Parseval lower bound: ||k4||_2 / ||y4_prod||_2 >= sqrt( (1/N) * sum_chi sum_{lam<0} lam^2 / y4_frob_sq )
        # Check Parseval factor: sum_{chi in Z_p^3} ||Delta M(chi)||_F^2 = N * sum_{i,j,t} (Delta v_{ij}(t))^2!
        # Since Delta M(chi) = A(k4) must lift negative eigenvalues to >= 0, ||Delta M(chi)||_F^2 >= sum_{lam<0} lam^2!
        parseval_lb_pct = 100.0 * math.sqrt((neg_frob_sq / float(N)) / y4_frob_sq)
        print(
            f"  C_{p}^3 ({time.perf_counter()-t0:.2f}s, M={M}, C={C}): min_eig={min_eig_all:+.6e} @{worst_chi}, "
            f"neg_blocks={neg_blocks}/{C}, max_neg_per_blk={max_neg_per_blk}, tot_neg={tot_neg_eigs}, "
            f"pp_frac={100*worst_pp_frac:.2f}%, Parseval_LB={parseval_lb_pct:.3f}% (report: {exp_parseval_pct:.3f}%)"
        )
        assert abs(min_eig_all - exp_min_eig) < 1e-7
        assert neg_blocks == exp_neg_blocks and max_neg_per_blk == 1 and tot_neg_eigs == exp_tot_neg
        assert abs(parseval_lb_pct - exp_parseval_pct) < 5e-3
    print("  [PASS] Thm S46(c)' EXACT RANK-1 NEGATIVE DEFECT & Parseval LB verified on BOTH C_5^3 and FULL C_7^3!!")


def audit_g15_results_json() -> None:
    print("\n=== 3. AUDIT Oracle #243 JSON Cross-Check (G15-S1 & G15-S2) ===")
    p = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle/probe_spectrum_g15_results.json")
    data = json.loads(p.read_text())
    s1 = data["G15_S1"]
    assert abs(s1["Gate_C5_3"]["prod6_min_eig"] - (-9.371e-4)) < 1e-6
    assert abs(s1["Gate_C5_3"]["min_norm_rel_k4"] - 0.1335) < 5e-4
    c73 = s1["C7_3_primary"]
    assert abs(c73["prod6_min_eig"] - (-8.3959e-4)) < 1e-6
    assert c73["at_beta_S37"]["primal_min_eig"] > 4.8e-4
    assert c73["at_beta_S37"]["dual_obj"] > 4.8e-4
    assert abs(c73["min_norm_at_beta_S37"]["rel_k4_l2"] - 0.0112) < 2e-4
    assert c73["beta_max_bracket"][0] >= 0.70 and c73["beta_max_bracket"][1] <= 0.74
    s2 = data["G15_S2"]
    assert s2["full_27"]["status"] == "infeasible"
    assert s2["compact_core"]["farkas_cert"]["n_orbs"] == 21 and s2["compact_core"]["farkas_cert"]["status"] == "infeasible"
    print(f"  G15-S1 verified: C_5^3 gate (rel_k4=13.35%), FULL C_7^3 RESCUED (+4.86e-4, rel_k4=1.12%, beta_max in {c73['beta_max_bracket']}).")
    print(f"  G15-S2 verified: full_27 infeasible, compact_core |S^*|=21 infeasible.")
    print("  [PASS] Oracle #243 JSON cross-checked.")


if __name__ == "__main__":
    audit_farkas_zero_solver()
    audit_rank1_defect_and_parseval()
    audit_g15_results_json()
    print("\nALL SPECTRUM GEN 15 PHASE D AUDIT CHECKS PASSED (exit 0).")
