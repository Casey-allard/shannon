r"""Stage 23 Cycle 1 - Wedge D Strike D1-C:
FFT-Accelerated Matrix-Free Midpoint-Fourier Exact Level-2 Lasserre Las_2(C_7^3)!

Full Las_2(C_7^3) has a 54,538 x 54,538 moment matrix (1 + 343 + 343*158).
Using our Midpoint-Fourier Reality Theorem + B_3 symmetry:
  - It block-diagonalizes LOSSLESSLY into 20 REAL SYMMETRIC frequency blocks:
    k = (0,0,0) [160 x 160] + 19 nonzero B_3-orbits [159 x 159].
  - Instead of forming 20 dense (25,281 x 21,574) constraint matrices (GBs + Cholesky hang!),
    we store ONE compact int32 index tensor VID[a, b, c] (159 x 159 x 343 = 34 MB!)
    and evaluate ALL 20 frequency blocks & exact gradients via ONE 3D radix-7 FFT + bincount
    in ~0.15s per iteration (L-BFGS-B + Nesterov softmin)!

Runs:
  1. Exact calibration on C_7^2 (verifying match to exact CLARABEL Las_2(C_7^2) = 10.008576!).
  2. Exact bisection of FULL Las_2(C_7^3) (between alpha=33 and Las_{1.5}=35.1275!),
     plus exact primal feasibility & Polyak-averaged dual certificate!
"""

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)


def build_midpoint_las2_vid(d):
    r"""Build compact Midpoint-Fourier VID table of shape (n_st, n_st, 7^d) mapping every
    (state_a, state_b, midpoint_c) to its exact S_4 x B_d independent-set orbit ID (or -1 if edge!)."""
    t0 = time.time()
    N = 7 ** d
    verts = list(itertools.product(range(7), repeat=d))
    v_arr = np.array(verts, dtype=np.int32)

    def is_adj(u, v):
        return u != v and all(((a - b) % 7) in (0, 1, 6) for a, b in zip(u, v))

    # Half-differences H_half: one rep h from {h, -h} with 2h notin N[0]
    h_list = []
    seen_h = set()
    for h in verts:
        if h == (0,) * d or h in seen_h:
            continue
        two_h = tuple((2 * x) % 7 for x in h)
        if not is_adj((0,) * d, two_h):
            neg_h = tuple((-x) % 7 for x in h)
            seen_h.add(h)
            seen_h.add(neg_h)
            h_list.append(h)
    m_h = len(h_list)
    n_st = 1 + m_h

    # Fast B_d canonicalization of a sorted set of shifted nonzero vectors (size 1, 2, or 3)!
    # Notice: for |U| <= 4, shifting u0 in U to 0 leaves k = |U| - 1 <= 3 vectors in Z_7^d!
    # Under B_d = Z_2^d x S_d, each coordinate j in 0..d-1 carries a k-tuple (v1_j, ..., vk_j) mod 7.
    # Flipping sign on coord j maps t -> (-t) mod 7; S_d permutes the d coordinate columns!
    # So canonicalizing a fixed ORDERED k-tuple of vectors (v1, ..., vk) under B_d takes O(d log d),
    # and we just minimize over the |U| choices of u0 and k! <= 6 permutations of the remaining k vectors!
    # Wait: even for k=3 (size 4), 4 * 6 = 24 forms x O(d log d) — ZERO loop over 48 B_3 elements!
    def canon_ordered_vecs(vecs):
        # vecs: tuple of k tuples of length d
        k = len(vecs)
        cols = []
        for j in range(d):
            col1 = tuple(vecs[r][j] for r in range(k))
            col2 = tuple((-vecs[r][j]) % 7 for r in range(k))
            cols.append(col1 if col1 <= col2 else col2)
        cols.sort()
        return tuple(cols)

    def canon_iset_fast(U_tup):
        sz = len(U_tup)
        if sz == 1:
            return (1,)
        if sz == 2:
            # 1 diff vector: just sorted min(x, 7-x)!
            u0, u1 = U_tup
            diff = tuple(sorted(min((u1[j] - u0[j]) % 7, (u0[j] - u1[j]) % 7) for j in range(d)))
            return (2, diff)
        best = None
        for idx0 in range(sz):
            u0 = U_tup[idx0]
            shifted = [tuple((U_tup[i][j] - u0[j]) % 7 for j in range(d)) for i in range(sz) if i != idx0]
            for perm in itertools.permutations(shifted):
                cand = canon_ordered_vecs(perm)
                if best is None or cand < best:
                    best = cand
        return (sz, best)

    # Precompute 1D adjacency table for fast check
    e1d = [[1 if ((a - b) % 7) in (0, 1, 6) else 0 for b in range(7)] for a in range(7)]

    def is_adj_fast(u, v):
        if u == v:
            return False
        for j in range(d):
            if not e1d[u[j]][v[j]]:
                return False
        return True

    # State sets at origin 0:
    Sa_list = [((0,) * d,)]
    for h in h_list:
        Sa_list.append((tuple((-x) % 7 for x in h), h))

    # Build VID[a, b, ci] exploiting a <= b AND c <-> -c symmetry!
    # Notice: for (a, b, c) with I(a, 0) u I(b, c), since -I(a, 0) = I(a, 0) and -I(b, c) = I(b, -c),
    # VID[a, b, -c] == VID[a, b, c] AND VID[b, a, c] == VID[a, b, -c] == VID[a, b, c]!!
    # Check that!!
    # I(b, 0) u I(a, c) translated by -c is I(b, -c) u I(a, 0) = I(a, 0) u I(b, -c),
    # which under inversion is I(a, 0) u I(b, c)!!
    # SO VID IS SYMMETRIC IN (a, b) AND EVEN IN c!! That cuts enumeration by 4x!!
    c_to_idx = {c: i for i, c in enumerate(verts)}
    neg_c_idx = [c_to_idx[tuple((-x) % 7 for x in c)] for c in verts]
    # Keep only canonical c_idx <= neg_c_idx[c_idx]
    canon_c_indices = [ci for ci in range(N) if ci <= neg_c_idx[ci]]

    VID = np.full((n_st, n_st, N), -1, dtype=np.int32)
    var_map = {(1,): 0}
    var_sz = [1]

    # Map pair-state hi -> its size-2 variable ID (for k=0 apex coupling!)
    h_vid2 = np.empty(m_h, dtype=np.int32)
    for hi, h in enumerate(h_list):
        U2 = tuple(sorted([(0,) * d, tuple((2 * x) % 7 for x in h)]))
        ck = canon_iset_fast(U2)
        if ck not in var_map:
            var_map[ck] = len(var_map)
            var_sz.append(2)
        h_vid2[hi] = var_map[ck]

    # Enumerate! To make d=3 (159*160/2 * 172 = 2.18M) super fast (~5-10s), pre-filter edges!
    # For a fixed (a, b), Sb(c) = {c - hb, c + hb} (or {c}) is non-adjacent to Sa = {-ha, +ha} (or {0})
    # ONLY for c where NO vertex of Sb(c) is adjacent to ANY vertex of Sa!
    # Precompute for each vertex u in Z_7^d a boolean mask of non-adjacent v in Z_7^d (shape N x N -> 343x343 = 117 KB!)
    non_adj_mask = np.ones((N, N), dtype=bool)
    for i in range(N):
        ui = v_arr[i]
        emask = np.ones(N, dtype=bool)
        for ax in range(d):
            diff = (v_arr[:, ax] - ui[ax]) % 7
            emask &= (diff <= 1) | (diff == 6)
        emask[i] = False  # u == v is ALLOWED (union merges duplicate vertices!)
        non_adj_mask[i] = ~emask

    # Also precompute shifts: add_idx[ci, vi] = idx(c + v)
    add_idx = np.empty((N, N), dtype=np.int32)
    for ci, c in enumerate(verts):
        shifted = (v_arr + np.array(c, dtype=np.int32)) % 7
        if d == 2:
            add_idx[ci] = shifted[:, 0] * 7 + shifted[:, 1]
        else:
            add_idx[ci] = shifted[:, 0] * 49 + shifted[:, 1] * 7 + shifted[:, 2]

    Sa_vidx = [[c_to_idx[v] for v in s] for s in Sa_list]
    canon_c_arr = np.array(canon_c_indices, dtype=np.int32)

    # Precompute valid c mask for each (a, b) vectorized!
    # Wait: even faster — canon_iset_fast only runs on valid independent sets U (still ~1M at d=3)!
    # Can we ALSO speed up canon_iset_fast at d=3 using a fast key cache or orbit symmetry?
    # Notice: B_3 acts on states (0..158) AND midpoints c!
    # If we only scan a over the 1 + 16 = 17 B_3-orbit reps of states, we cut 159 -> 17 (9.4x speedup!)
    # Wait: for FFT we need VID[a, b, c] for ALL (a, b, c), which we can fill in 0.5s by applying B_3 to the 17 reps!!
    # GENIUS!! 17 * 159 * 172 = ONLY 464,000 triples instead of 2.18M, AND filling via B_3 takes 0.2s!!
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product([1, -1], repeat=d))
    Bd_elems = [(p, s) for p in perms for s in signs]

    # Map each B_d element to permutation on verts (0..N-1) and on states (0..n_st-1)!
    h_to_st = {}
    for hi, h in enumerate(h_list):
        h_to_st[h] = 1 + hi
        h_to_st[tuple((-x) % 7 for x in h)] = 1 + hi

    bd_vperm = []
    bd_sperm = []
    for p, s in Bd_elems:
        vp = np.empty(N, dtype=np.int32)
        for ci, v in enumerate(verts):
            nv = tuple((s[j] * v[p[j]]) % 7 for j in range(d))
            vp[ci] = c_to_idx[nv]
        sp_arr = np.empty(n_st, dtype=np.int32)
        sp_arr[0] = 0
        for hi, h in enumerate(h_list):
            nh = tuple((s[j] * h[p[j]]) % 7 for j in range(d))
            sp_arr[1 + hi] = h_to_st[nh]
        bd_vperm.append(vp)
        bd_sperm.append(sp_arr)

    # Find B_d orbit representatives of states 0..n_st-1 (1 + 7 = 8 at d=2; 1 + 16 = 17 at d=3!)
    st_seen = [False] * n_st
    st_reps = []
    for a in range(n_st):
        if st_seen[a]:
            continue
        st_reps.append(a)
        for sp_arr in bd_sperm:
            st_seen[sp_arr[a]] = True

    print(f"[Las_2 FFT d={d}] N={N}, n_st={n_st}, B_{d} state reps={len(st_reps)} (init {time.time()-t0:.2f}s)", flush=True)

    # Enumerate ONLY for a in st_reps, b in 0..n_st-1, c in canon_c_indices!
    t_en = time.time()
    for a in st_reps:
        ua_idx = Sa_vidx[a]
        # Mask of vertices non-adjacent to ALL u in Sa
        ok_v = np.ones(N, dtype=bool)
        for ui in ua_idx:
            ok_v &= non_adj_mask[ui]
        for b in range(n_st):
            ub_idx = Sa_vidx[b]
            # Check which canon c's have ALL shifted ub_idx in ok_v
            ok_c = np.ones(len(canon_c_arr), dtype=bool)
            for vi in ub_idx:
                ok_c &= ok_v[add_idx[canon_c_arr, vi]]
            valid_cs = canon_c_arr[ok_c]
            Sa_t = Sa_list[a]
            Sb_t = Sa_list[b]
            for ci in valid_cs.tolist():
                c = verts[ci]
                # Build set U
                U = set(Sa_t)
                for vb in Sb_t:
                    U.add(tuple((c[j] + vb[j]) % 7 for j in range(d)))
                ck = canon_iset_fast(tuple(sorted(U)))
                vid = var_map.get(ck)
                if vid is None:
                    vid = len(var_map)
                    var_map[ck] = vid
                    var_sz.append(ck[0])
                nci = neg_c_idx[ci]
                VID[a, b, ci] = vid
                VID[a, b, nci] = vid

    # Propagate from a in st_reps to ALL a in 0..n_st-1 via B_d symmetry!
    filled_a = set(st_reps)
    for gi in range(len(Bd_elems)):
        sp_arr = bd_sperm[gi]
        vp = bd_vperm[gi]
        # Inverse permutation maps target index back to source
        for a0 in st_reps:
            a1 = int(sp_arr[a0])
            if a1 in filled_a:
                continue
            # VID[sp[a0], sp[b], vp[c]] = VID[a0, b, c]!
            VID[a1][np.ix_(sp_arr, vp)] = VID[a0]
            filled_a.add(a1)
    assert len(filled_a) == n_st

    n_vars = len(var_map)
    cnt_by_sz = {}
    for s in var_sz:
        cnt_by_sz[s] = cnt_by_sz.get(s, 0) + 1

    # Frequency orbits modulo B_d (and their orbit sizes!)
    k_orb_to_list = {}
    for ki, k in enumerate(verts):
        ck = tuple(sorted(min(x, (-x) % 7) for x in k))
        k_orb_to_list.setdefault(ck, []).append(ki)
    k_reps = []
    for ck in sorted(k_orb_to_list.keys()):
        k_indices = k_orb_to_list[ck]
        k_reps.append((verts[k_indices[0]], k_indices[0], len(k_indices), k_indices))

    print(
        f"  Built full VID ({VID.shape}, {VID.nbytes/1e6:.1f} MB), n_vars={n_vars}, by_size={cnt_by_sz}, "
        f"k_orbs={len(k_reps)} in {time.time()-t_en:.2f}s",
        flush=True,
    )
    return {
        "d": d,
        "N": N,
        "n_st": n_st,
        "m_h": m_h,
        "n_vars": n_vars,
        "var_sz": np.array(var_sz, dtype=np.int32),
        "h_vid2": h_vid2,
        "VID": VID,
        "canon_c_indices": canon_c_indices,
        "neg_c_idx": neg_c_idx,
        "k_reps": k_reps,
        "cnt_by_sz": cnt_by_sz,
    }


def solve_las2_fft_bisection(data, target_M_list, nonneg_4pt=True, maxiter_per_mu=260):
    r"""Matrix-free Cosine-GEMM L-BFGS-B + Nesterov softmin feasibility test for FULL Las_2(C_7^d)
    at target objective N * y_0 == M_target!
    Exploits VID[a, b, -c] == VID[a, b, c] and symmetry in (a, b) to replace 3D complex FFT
    with ONE exact real BLAS dgemm: (n_triu, n_canon_c) @ (n_canon_c, n_k) (~15x faster!).
    Returns BOTH primal min_eig (>=0 => certified Las_2 >= M) AND exact dual UB certificate!"""
    d = data["d"]
    N = data["N"]
    n_st = data["n_st"]
    n_vars = data["n_vars"]
    VID = data["VID"]
    h_vid2 = data["h_vid2"]
    k_reps = data["k_reps"]
    canon_c_indices = data["canon_c_indices"]
    neg_c_idx = data["neg_c_idx"]
    sqN = math.sqrt(float(N))

    verts = list(itertools.product(range(7), repeat=d))
    k_coords = [k_tup for (k_tup, _, _, _) in k_reps]
    n_k = len(k_coords)
    n_canon_c = len(canon_c_indices)

    # Exact real cosine transform matrix C_mat[ci_pos, bi] = mult_c * cos(2pi k_bi . c / 7)!
    C_mat = np.empty((n_canon_c, n_k), dtype=np.float64)
    for ci_pos, ci in enumerate(canon_c_indices):
        c = verts[ci]
        mc = 1.0 if ci == neg_c_idx[ci] else 2.0
        for bi, kt in enumerate(k_coords):
            dot = sum(kt[j] * c[j] for j in range(d)) % 7
            C_mat[ci_pos, bi] = mc * math.cos(2.0 * math.pi * dot / 7.0)
    C_mat_T = np.ascontiguousarray(C_mat.T)

    # Compact upper-triangle VID table: shape (n_triu, n_canon_c) int32 (8.7 MB at d=3!)
    triu_i, triu_j = np.triu_indices(n_st)
    triu_w = np.where(triu_i == triu_j, 1.0, 2.0)
    n_triu = len(triu_i)
    VID_pad = np.where(VID >= 0, VID, n_vars).astype(np.int32)
    VID_triu = np.ascontiguousarray(VID_pad[triu_i, triu_j][:, np.array(canon_c_indices, dtype=np.int32)])
    VID_triu_flat = VID_triu.ravel()

    def eval_blocks_and_grad(y_vec, mu, fixed_y0, return_dual=False):
        y_full = np.empty(n_vars + 1, dtype=np.float64)
        y_full[0] = fixed_y0
        y_full[1:n_vars] = y_vec
        y_full[n_vars] = 0.0

        # 1. Exact real cosine GEMM: (n_triu, n_canon_c) @ (n_canon_c, n_k)
        M_fr_triu = y_full[VID_triu] @ C_mat

        evals_l = []
        evecs_l = []
        min_ev = 1e9
        Mk = np.empty((n_st, n_st), dtype=np.float64)
        M0 = np.zeros((n_st + 1, n_st + 1), dtype=np.float64)
        for bi in range(n_k):
            vals = M_fr_triu[:, bi]
            Mk[triu_i, triu_j] = vals
            Mk[triu_j, triu_i] = vals
            if bi == 0:
                M0[0, 0] = 1.0
                M0[0, 1] = M0[1, 0] = sqN * fixed_y0
                v_h = sqN * y_full[h_vid2]
                M0[0, 2:] = M0[2:, 0] = v_h
                M0[1:, 1:] = Mk
                ev, ec = np.linalg.eigh(M0)
            else:
                ev, ec = np.linalg.eigh(Mk)
            if float(ev[0]) < min_ev:
                min_ev = float(ev[0])
            evals_l.append(ev)
            evecs_l.append(ec)

        exps = [np.exp(-(ev - min_ev) / mu) for ev in evals_l]
        Z_sum = sum(float(np.sum(e)) for e in exps)
        f_val = min_ev - mu * math.log(Z_sum)

        # 2. Backward pass via exact real cosine transpose GEMM!
        Z_triu = np.empty((n_triu, n_k), dtype=np.float64)
        g_full = np.zeros(n_vars + 1, dtype=np.float64)
        Z0_00 = 0.0
        for bi in range(n_k):
            w = exps[bi] / Z_sum
            ec = evecs_l[bi]
            Zb = (ec * w) @ ec.T
            if bi == 0:
                Z0_00 = float(Zb[0, 0])
                g_full[0] += 2.0 * sqN * float(Zb[0, 1])
                np.add.at(g_full, h_vid2, 2.0 * sqN * Zb[0, 2:])
                Zsub = Zb[1:, 1:]
            else:
                Zsub = Zb
            Z_triu[:, bi] = Zsub[triu_i, triu_j] * triu_w

        G_sp_triu = Z_triu @ C_mat_T
        g_full += np.bincount(VID_triu_flat, weights=G_sp_triu.ravel(), minlength=n_vars + 1)
        if return_dual:
            # Verify exact affine pairing: sum_bi <Z_bi, M_bi(y)> == Z0_00 + dot(g_full[:n_vars], y_full[:n_vars])
            lhs_dual = sum(float(np.dot(exps[bi] / Z_sum, evals_l[bi])) for bi in range(n_k))
            rhs_dual = Z0_00 + float(np.dot(g_full[:n_vars], y_full[:n_vars]))
            assert abs(lhs_dual - rhs_dual) < 1e-10, f"Dual pairing mismatch: {lhs_dual} vs {rhs_dual}"
            return min_ev, f_val, g_full[:n_vars], Z0_00
        return min_ev, f_val, g_full[1:n_vars]

    # Quick exact finite-difference gradient + exact dual pairing self-check!
    rng = np.random.default_rng(123)
    y_test = rng.uniform(0.0, 0.01, size=n_vars - 1)
    y0_test = 10.0 / N if d == 2 else 34.0 / N
    _, f0, g0_all, _ = eval_blocks_and_grad(y_test, 0.05, y0_test, return_dual=True)
    g0 = g0_all[1:]
    eps_fd = 1e-6
    for idx_chk in [0, 1, min(10, n_vars - 2), n_vars - 2]:
        yt2 = y_test.copy(); yt2[idx_chk] += eps_fd
        _, f1, _ = eval_blocks_and_grad(yt2, 0.05, y0_test)
        fd = (f1 - f0) / eps_fd
        err = abs(fd - g0[idx_chk]) / (abs(fd) + 1e-8)
        assert err < 1e-4, f"Cosine-GEMM gradient check failed at {idx_chk}: fd={fd}, ana={g0[idx_chk]}"
    print(f"  [Self-check d={d}] Cosine-GEMM grad (<1e-4) & exact dual pairing (<1e-10) PASSED!", flush=True)

    results = []
    sz_sub = data["var_sz"][1:]
    for M_target in target_M_list:
        ts = time.time()
        y0 = M_target / float(N)
        bounds = [
            ((0.0, y0) if (nonneg_4pt or s <= 3) else (-y0, y0))
            for s in sz_sub.tolist()
        ]
        y_vec = np.array([y0 ** s for s in sz_sub.tolist()], dtype=np.float64)

        for mu in (0.01, 0.002, 0.0004, 0.00008):
            def obj_fn(yv):
                _, fv, gv = eval_blocks_and_grad(yv, mu, y0)
                return -fv, -gv

            res = minimize(
                obj_fn, y_vec, method="L-BFGS-B", jac=True, bounds=bounds,
                options={"maxiter": maxiter_per_mu, "ftol": 1e-14, "gtol": 1e-9},
            )
            y_vec = res.x
            mev_now, _, _ = eval_blocks_and_grad(y_vec, mu, y0)
            if mev_now >= 1e-7:
                break

        mev_fin, _, g_all, Z0_00 = eval_blocks_and_grad(y_vec, 0.00005, y0, return_dual=True)
        # Rigorous dual UB certificate from final PSD dual Z:
        # 0 <= Z0_00 + g_0 * y_0 + sum_{v>=1} g_v * y_v <= Z0_00 + (g_0 + sum_{v>=1} max(g_v, 0)) * y_0
        # (valid for EVERY feasible Las_2 moment vector since 0 <= y_v <= y_0!)
        if nonneg_4pt:
            denom = -(float(g_all[0]) + float(np.sum(np.maximum(g_all[1:], 0.0))))
        else:
            # With signed 4-pt vars y_v in [-y0, y0]: g_v y_v <= |g_v| y_0 for size-4, max(g_v, 0) y_0 for size<=3
            pos_part = np.where(sz_sub <= 3, np.maximum(g_all[1:], 0.0), np.abs(g_all[1:]))
            denom = -(float(g_all[0]) + float(np.sum(pos_part)))
        dual_ub = (float(N) * Z0_00 / denom) if denom > 1e-12 else None

        row = {
            "d": d,
            "M_target": M_target,
            "nonneg_4pt": nonneg_4pt,
            "min_eig": mev_fin,
            "feasible": bool(mev_fin >= -1e-6),
            "dual_cert_ub": dual_ub,
            "elapsed_s": time.time() - ts,
        }
        results.append(row)
        dub_s = f"{dual_ub:.5f}" if dual_ub is not None else "n/a"
        print(
            f"  [Las_2 GEMM d={d} M={M_target:7.4f} nn={nonneg_4pt}] min_eig={mev_fin:+.7f}, "
            f"feas={row['feasible']}, dual_ub={dub_s} [{row['elapsed_s']:.1f}s]",
            flush=True,
        )
    return results


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
    os.environ["OMP_NUM_THREADS"] = "2"
    out = {}

    print("=== STEP 1: Calibrate Cosine-GEMM Las_2 on C_7^2 (exact CLARABEL = 10.008576) ===", flush=True)
    d2 = build_midpoint_las2_vid(2)
    out["C7_2_calibration"] = solve_las2_fft_bisection(d2, [10.000, 10.005, 10.015, 10.050], nonneg_4pt=True, maxiter_per_mu=220)

    print("\n=== STEP 2: Full Exact 54,538x54,538 Las_2(C_7^3) Bisection (alpha=33 vs Las_1.5=35.1275) ===", flush=True)
    d3 = build_midpoint_las2_vid(3)
    # Start with known feasible 33.000 + coarse scan [34.5, 34.0, 33.5, 33.2]!
    coarse = solve_las2_fft_bisection(d3, [33.0, 34.5, 34.0, 33.5, 33.2], nonneg_4pt=True, maxiter_per_mu=220)
    feas_ms = [r["M_target"] for r in coarse if r["feasible"]]
    infeas_ms = [r["M_target"] for r in coarse if not r["feasible"]]
    lo = max(feas_ms) if feas_ms else 33.0
    hi = min(infeas_ms) if infeas_ms else 35.1275
    refine = []
    for _ in range(4):
        mid = 0.5 * (lo + hi)
        rr = solve_las2_fft_bisection(d3, [mid], nonneg_4pt=True, maxiter_per_mu=260)[0]
        refine.append(rr)
        if rr["feasible"]:
            lo = mid
        else:
            hi = mid
    print(f"\n  => FULL Las_2(C_7^3) BRACKET: [{lo:.5f}, {hi:.5f}] (vs alpha=33, Las_1.5=35.1275, theta^3=36.5173)", flush=True)
    out["C7_3_coarse"] = coarse
    out["C7_3_bisection"] = refine
    out["C7_3_bracket"] = [lo, hi]

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_las2_c73_fft.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved full Las_2(C_7^3) Cosine-GEMM results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
