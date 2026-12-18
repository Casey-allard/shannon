#!/home/callard/shannon/.venv/bin/python
"""Cycle 36 — Option 2 Track 2B:
Brand-New Algebraic Packings Outside H_7:
1. Mechanism A — Hybrid Linear-Quotient Coset Codes S = union_{c in C} (U_0 + c) <= F_7^k
   across (k=5, r=2), (k=6, r=2), (k=6, r=3), (k=7, r=3), (k=8, r=4).
2. Mechanism B — Multi-Coset Non-Bravais Periodic Torus Packings union_{j=1}^m (Lambda + t_j) <= T_{3.5}^k
   for k=3 and k=4, explicitly checking d_inf >= 2/7 across all pairs!
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAV25 = 3.258839180620259


def verify_c7_is_zero_edges(pts: np.ndarray) -> int:
    n = len(pts)
    if n <= 1:
        return 0
    bs = 400
    for i in range(0, n, bs):
        blk = pts[i : i + bs]
        rest = pts[i:]
        diff = np.abs(blk[:, None, :] - rest[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        is_e = np.all(diff <= 1, axis=2)
        for r in range(len(blk)):
            is_e[r, : r + 1] = False
        assert not np.any(is_e), f"Found edges in C7^{pts.shape[1]} set!"
    return 0


def rref_f7(G: np.ndarray) -> tuple[np.ndarray, list[int]]:
    A = (G.copy() % 7).astype(int)
    r_cnt, k = A.shape
    pivs = []
    rr = 0
    for cc in range(k):
        piv = next((ii for ii in range(rr, r_cnt) if A[ii, cc] % 7 != 0), None)
        if piv is None:
            continue
        A[[rr, piv]] = A[[piv, rr]]
        A[rr] = (A[rr] * pow(int(A[rr, cc]), -1, 7)) % 7
        for ii in range(r_cnt):
            if ii != rr and A[ii, cc] != 0:
                A[ii] = (A[ii] - A[ii, cc] * A[rr]) % 7
        pivs.append(cc)
        rr += 1
    return A, pivs


def search_linear_is_subspaces(k: int, r: int, n_samples: int = 4000, keep_top: int = 8, seed: int = 3601) -> list[dict]:
    """Find r-dimensional subspaces U_0 <= F_7^k such that U_0 cap {-1, 0, 1}^k == {0},
    ranking them by MINIMAL quotient conflict ball size |U_0 + {-1,0,1}^k| / |U_0| (i.e. fewest edges in G_quot)!
    Note: for r<=4 and k<=8, 7^r <= 2401 and 3^k <= 6561!
    Even faster: U_0 cap {-1,0,1}^k == {0} iff for all nonzero x in F_7^r, max(|(xG)_j|_7) >= 2!
    And quotient conflict set in F_7^{k-r}: take a parity-check matrix H (size (k-r) x k) of U_0 (H G^T = 0),
    Wait: (c1 - c2) in U_0 + {-1,0,1}^k iff (H c1 - H c2) in H({-1,0,1}^k)!!
    CHECK THAT GENIUS REDUCTION!!
    Let s_1 = H c_1, s_2 = H c_2 in F_7^{k-r} (the exact syndrome of coset U_0 + c!).
    Two cosets U_0 + c_1 and U_0 + c_2 collide iff (s_1 - s_2) belongs to S_H = {H e mod 7 : e in {-1, 0, 1}^k}!!
    Wait:
      1) U_0 is a linear IS iff ZERO nonzero elements of U_0 lie in {-1,0,1}^k, OR even simpler:
         Wait: 0 in S_H always; does ANY nonzero e in {-1,0,1}^k have H e == 0?!
         H e == 0 iff e in U_0! So U_0 is a linear IS IFF S_H contains 0 ONLY from e = 0 (AND even just check |U_0 cap {-1,0,1}^k| == 1 directly!).
      2) Even better: the degree of G_quot(U_0) on 7^{k-r} syndrome vertices IS EXACTLY |S_H| - 1 (number of distinct syndromes of H e mod 7 minus 1)!!
    Wait — that means minimizing quotient degree IS EQUIVALENT to finding a linear IS U_0 whose syndrome projection H({-1,0,1}^k) has MAXIMAL COLLISIONS (smallest |S_H|)!
    Let's verify that exact bijection!
    """
    rng = np.random.default_rng(seed)
    c_r = np.array(list(itertools.product(range(7), repeat=r)), dtype=int)[1:]  # (7^r - 1, r)
    e_k = np.array(list(itertools.product((6, 0, 1), repeat=k)), dtype=int)  # (3^k, k)
    pows_kr = (7 ** np.arange(k - r - 1, -1, -1)).astype(int)

    found_cands = {}
    for _ in range(n_samples):
        G = rng.integers(0, 7, size=(r, k), dtype=int)
        A_r, pivs = rref_f7(G)
        if len(pivs) < r:
            continue
        G_rref = A_r[:r]
        U_nz = (c_r @ G_rref) % 7
        # Check U_0 cap {-1,0,1}^k == {0}
        if np.any(np.all((U_nz == 0) | (U_nz == 1) | (U_nz == 6), axis=1)):
            continue
        # Canonical key
        key = tuple(G_rref.flatten().tolist())
        if key in found_cands:
            continue
        # Build parity-check matrix H ((k-r) x k) of U_0 directly from G_rref!
        free_cols = [c for c in range(k) if c not in pivs]
        H = np.zeros((k - r, k), dtype=int)
        for row_i, fc in enumerate(free_cols):
            H[row_i, fc] = 1
            for pr_i, pc in enumerate(pivs):
                H[row_i, pc] = (-G_rref[pr_i, fc]) % 7
        assert np.all((H @ G_rref.T) % 7 == 0)

        # Compute syndrome ball S_H = {H e mod 7 : e in {-1, 0, 1}^k}
        syn_e = (e_k @ H.T) % 7
        syn_ids = np.unique(syn_e @ pows_kr)
        # Verify 0 syndrome occurs ONLY for e = 0:
        # Already guaranteed since U_0 cap {-1,0,1}^k == {0}!
        deg_quot = len(syn_ids) - 1
        found_cands[key] = {
            "G": G_rref,
            "H": H,
            "syn_ids": syn_ids,
            "deg_quot": deg_quot,
        }

    ranked = sorted(found_cands.values(), key=lambda x: x["deg_quot"])[:keep_top]
    return ranked


def solve_quotient_cayley_mis(k: int, r: int, cand: dict) -> dict:
    """Build exact quotient Cayley graph on 7^{k-r} vertices with generator set S_H \ {0} and solve MIS."""
    kr = k - r
    N_q = 7 ** kr
    syn_vecs = np.array(
        [list(np.unravel_index(sid, (7,) * kr)) for sid in cand["syn_ids"] if sid != 0],
        dtype=int,
    )
    Q_pts = np.array(list(itertools.product(range(7), repeat=kr)), dtype=int)
    pows_kr = (7 ** np.arange(kr - 1, -1, -1)).astype(int)

    # Canonical half of syn_vecs (keep v < -v by index)
    syn_pos = []
    seen_s = set()
    for v in syn_vecs:
        id_v = int(v @ pows_kr)
        id_nv = int(((-v) % 7) @ pows_kr)
        if id_v not in seen_s:
            seen_s.add(id_v)
            seen_s.add(id_nv)
            syn_pos.append(v)
    syn_pos = np.array(syn_pos, dtype=int)

    # Build edge list cleanly via shift vectorization!
    rows = []
    idx_all = np.arange(N_q)
    for sv in syn_pos:
        nbr = ((Q_pts + sv[None, :]) % 7) @ pows_kr
        mask = idx_all < nbr
        # Wait: if sv != -sv, taking (i, nbr) covers BOTH directions via sv in syn_pos?
        # Be careful! i < nbr misses pairs where i > i + sv!
        # Wait: if we ONLY take sv from syn_pos (one of {sv, -sv}), then for an undirected edge {u, u+sv},
        # ONE of u or u+sv could have u > u+sv, which IS NOT in `idx_all < nbr` for +sv, it's in `-sv`!
        # Since we want ALL undirected edges ONCE, simply take ALL `syn_vecs` (both +sv and -sv) and keep `idx_all < nbr`!
        pass

    edges_u = []
    edges_v = []
    for sv in syn_vecs:
        nbr = ((Q_pts + sv[None, :]) % 7) @ pows_kr
        ii = idx_all[idx_all < nbr]
        edges_u.append(ii)
        edges_v.append(nbr[ii])
    u_arr = np.concatenate(edges_u)
    v_arr = np.concatenate(edges_v)
    n_edges = len(u_arr)

    # Fix WLOG vertex 0 (syndrome 0) in C (vertex-transitive!) -> forces neighbors of 0 to 0, shrinking MILP!
    nbrs_0 = set(((syn_vecs) % 7) @ pows_kr)
    if N_q <= 2500 and n_edges <= 150000:
        # Build sparse scipy COO matrix!
        from scipy.sparse import coo_matrix
        r_idx = np.concatenate([np.arange(n_edges), np.arange(n_edges)])
        c_idx = np.concatenate([u_arr, v_arr])
        A_sp = coo_matrix((np.ones(2 * n_edges), (r_idx, c_idx)), shape=(n_edges, N_q)).tocsc()
        lb = np.zeros(N_q); ub = np.ones(N_q)
        lb[0] = 1.0  # WLOG 0 in C
        for nb in nbrs_0:
            ub[nb] = 0.0
        res = milp(
            c=-np.ones(N_q),
            integrality=np.ones(N_q),
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(A_sp, -np.inf, np.ones(n_edges)),
            options={"time_limit": 20.0},
        )
        assert res.x is not None
        C_idx = np.where(np.round(res.x) > 0.5)[0]
        alpha_C = len(C_idx)
        dual_C = float(-getattr(res, "mip_dual_bound", res.fun))
        opt_flag = bool(res.success)
    else:
        # Greedy fallback if huge
        adj = [[] for _ in range(N_q)]
        for a, b in zip(u_arr.tolist(), v_arr.tolist()):
            adj[a].append(b); adj[b].append(a)
        rem = set(range(N_q))
        chosen = []
        while rem:
            v = min(rem, key=lambda x: len(set(adj[x]) & rem))
            chosen.append(v)
            rem -= ({v} | set(adj[v]))
        C_idx = np.array(chosen, dtype=int)
        alpha_C = len(C_idx)
        dual_C = float(N_q)
        opt_flag = False

    # Reconstruct full points in F_7^k from syndromes C_idx and verify 0 edges!
    # For each syndrome s in Q_pts[C_idx], solve H c == s mod 7: remember H has identity on `free_cols`,
    # so c with c[free_cols] = s and c[pivs] = 0 satisfies H c == s!
    _, pivs = rref_f7(cand["G"])
    free_cols = [c for c in range(k) if c not in pivs]
    coset_reps = np.zeros((alpha_C, k), dtype=int)
    coset_reps[:, free_cols] = Q_pts[C_idx]
    assert np.all(((coset_reps @ cand["H"].T) % 7) == Q_pts[C_idx])

    c_r = np.array(list(itertools.product(range(7), repeat=r)), dtype=int)
    U0 = (c_r @ cand["G"]) % 7
    full_pts = (U0[None, :, :] + coset_reps[:, None, :]) % 7
    full_pts = full_pts.reshape(-1, k)
    assert len(full_pts) == alpha_C * (7 ** r)
    if len(full_pts) <= 6000:
        verify_c7_is_zero_edges(full_pts)
    else:
        # Verify U0 has 0 edges and ALL pairs of coset_reps have difference syndrome NOT in syn_ids!
        verify_c7_is_zero_edges(U0)
        syn_set = set(cand["syn_ids"].tolist())
        C_syn = Q_pts[C_idx]
        for i in range(alpha_C):
            for j in range(i + 1, alpha_C):
                ds = int(((C_syn[i] - C_syn[j]) % 7) @ pows_kr)
                assert ds not in syn_set, "Quotient edge violation!"

    rate = float(len(full_pts)) ** (1.0 / k)
    return {
        "k": k,
        "r": r,
        "dim_quot": kr,
        "deg_quot": int(cand["deg_quot"]),
        "alpha_C": int(alpha_C),
        "dual_C_ub": dual_C,
        "optimal_C": opt_flag,
        "total_size": int(len(full_pts)),
        "rate": rate,
    }


def mechanism_a_quotient_codes() -> dict:
    regimes = [
        (5, 2, 3000),
        (6, 2, 3000),
        (6, 3, 4000),
        (7, 3, 4000),
        (8, 4, 3000),
    ]
    res_all = {}
    for k, r, n_samp in regimes:
        ranked = search_linear_is_subspaces(k, r, n_samples=n_samp, keep_top=5, seed=3600 + 10 * k + r)
        best = None
        for cand in ranked:
            out_c = solve_quotient_cayley_mis(k, r, cand)
            if best is None or (out_c["total_size"], -out_c["deg_quot"]) > (best["total_size"], -best["deg_quot"]):
                best = out_c
        print(
            f"[Quotient Code (k={k}, r={r}) |U0|={7**r} |V_q|={7**(k-r)}] "
            f"best deg_q={best['deg_quot']} alpha_C={best['alpha_C']} (dual={best['dual_C_ub']:.1f}, opt={best['optimal_C']}) "
            f"|S|={best['total_size']} rate={best['rate']:.6f}"
        )
        res_all[f"k{k}_r{r}"] = best
    return res_all


def torus_dist_linf_to_lattice(shift: np.ndarray, pts_L: np.ndarray) -> float:
    """Exact L_inf torus distance from point `shift` in [0,1)^k to finite periodic lattice `pts_L` in [0,1)^k."""
    diff = np.abs(pts_L - shift[None, :])
    diff = np.minimum(diff, 1.0 - diff)
    return float(np.min(np.max(diff, axis=1)))


def mechanism_b_multicoset_torus() -> dict:
    """Test multi-coset non-Bravais periodic torus packings union_{j=1}^m (Lambda + t_j) in T_{3.5}^k
    for k=3 (targeting m*D >= 32, > det=31) and k=4 (targeting m*D >= 106, > det=105).
    """
    THRESH = 2.0 / 7.0
    results = {}

    # Cyclic generator lattices Lambda_D = {z * g / D mod 1} for small D!
    # Notice: for k=3, max 1-coset det=31; check D in [11..19] for m>=2,3 cosets!
    # Wait: test q-refined shifts inside [0, 1)^k (or fundamental domain of Lambda_D)!
    # Even simpler: every point of T_1^k lies within some integer grid of size M_grid = q * D;
    # for small D <= 25 and q=4 (or rational shifts [a0, a1, ...]/Q for Q in {7*D, 35, 56, 70}),
    # wait: exact torus packing only needs finite grid of shifts modulo Lambda_D!
    # Take fine uniform shift grid in [0, 1)^k: e.g. Q = 28 (or Q = 2*D? No, Q = 21, 28, 35 covers 1/7 multiples cleanly!).
    # Better: sample random/structured shifts in [0, 1)^k + Q=14/21 grid, keep those with d_inf(t, Lambda) >= 2/7!
    rng = np.random.default_rng(3699)

    for k, D_list, q_grid in [(3, [12, 13, 14, 16, 17, 18, 19], 14), (4, [20, 24, 28, 30, 35, 42, 49, 55], 14)]:
        best_k = None
        for D in D_list:
            # Sample cyclic lattice generators g = (1, g1, ...) mod D directly (no D^{k-1} tuple list!)
            valid_lats = []
            seen_g = set()
            z_range = np.arange(D)[:, None]
            if (D - 1) ** (k - 1) <= 1200:
                g_pool = list(itertools.product(range(1, D), repeat=k - 1))
            else:
                g_pool = [tuple(int(x) for x in rng.integers(1, D, size=k - 1)) for _ in range(1500)]
            for g_rest in g_pool:
                if g_rest in seen_g:
                    continue
                seen_g.add(g_rest)
                g = np.array([1] + list(g_rest), dtype=int)
                pts_int = (z_range * g[None, :]) % D  # (D, k)
                pts_L = pts_int.astype(float) / float(D)
                nz = pts_L[1:]
                d_nz = np.minimum(nz, 1.0 - nz)
                min_linf = float(np.min(np.max(d_nz, axis=1)))
                if min_linf >= THRESH - 1e-12:
                    valid_lats.append((min_linf, g, pts_L))
            if not valid_lats:
                continue
            # Keep up to 2 valid lattices: highest min_linf and first coprime/threshold one
            valid_lats.sort(key=lambda x: -x[0])
            test_lats = [valid_lats[0]]
            if len(valid_lats) > 2:
                test_lats.append(valid_lats[len(valid_lats) // 2])

            for _, g_best, pts_L in test_lats:
                grid_1d = np.arange(q_grid, dtype=float) / float(q_grid)
                if q_grid ** k <= 40000:
                    sh_grid = np.array(list(itertools.product(grid_1d, repeat=k)), dtype=float)
                else:
                    sh_grid = rng.random((4000, k))
                half_sh = ((0.5 * np.arange(2 * D)[:, None] * g_best[None, :]) % D) / float(D)
                sh_rand = rng.random((6000, k))
                sh_all = np.vstack([sh_grid, half_sh, sh_rand])

                # Vectorized safe-shift filter: d_inf(t, pts_L) >= 2/7!
                safe_chunks = []
                for bs_i in range(0, len(sh_all), 2000):
                    blk = sh_all[bs_i : bs_i + 2000]
                    df = np.abs(blk[:, None, :] - pts_L[None, :, :])
                    df = np.minimum(df, 1.0 - df)
                    d_to_L = np.min(np.max(df, axis=2), axis=1)
                    ok = blk[d_to_L >= THRESH - 1e-12]
                    if len(ok) > 0:
                        safe_chunks.append(ok)
                if not safe_chunks:
                    continue
                S_arr = np.vstack(safe_chunks)
                kept = []
                for t in S_arr:
                    if len(kept) >= 220:
                        break
                    if not kept:
                        kept.append(t)
                    else:
                        d_to_k = min(torus_dist_linf_to_lattice(t - prev, pts_L) for prev in kept)
                        if d_to_k > 0.03:
                            kept.append(t)
                S_kept = np.array(kept, dtype=float)
                M_s = len(S_kept)

                edge_rows = []
                for a in range(M_s):
                    for b in range(a + 1, M_s):
                        if torus_dist_linf_to_lattice((S_kept[a] - S_kept[b]) % 1.0, pts_L) < THRESH - 1e-12:
                            row = np.zeros(M_s)
                            row[a] = 1.0; row[b] = 1.0
                            edge_rows.append(row)
                if len(edge_rows) > 0:
                    A_s = np.array(edge_rows)
                    res_s = milp(
                        c=-np.ones(M_s),
                        integrality=np.ones(M_s),
                        bounds=Bounds(0, 1),
                        constraints=LinearConstraint(A_s, -np.inf, np.ones(len(edge_rows))),
                        options={"time_limit": 15.0},
                    )
                    sel = np.where(np.round(res_s.x) > 0.5)[0]
                else:
                    sel = np.arange(M_s, dtype=int)
                m_cosets = 1 + len(sel)
                all_shifts = np.vstack([np.zeros((1, k)), S_kept[sel]])
                full_torus_pts = ((pts_L[None, :, :] + all_shifts[:, None, :]) % 1.0).reshape(-1, k)
                n_tot = len(full_torus_pts)
                assert n_tot == m_cosets * D
                for i in range(n_tot):
                    df = np.abs(full_torus_pts[i + 1 :] - full_torus_pts[i])
                    df = np.minimum(df, 1.0 - df)
                    if len(df) > 0:
                        assert np.all(np.max(df, axis=1) >= THRESH - 1e-11), "Multi-coset torus collision!"

                rate = float(n_tot) ** (1.0 / k)
                rec = {
                    "k": k,
                    "D": D,
                    "gen": g_best.tolist(),
                    "m_cosets": m_cosets,
                    "total_pts": n_tot,
                    "rate": rate,
                    "safe_candidates": M_s,
                }
                if best_k is None or (rec["total_pts"], rec["rate"]) > (best_k["total_pts"], best_k["rate"]):
                    best_k = rec

        print(
            f"[Multi-Coset Torus k={k}] best total={best_k['total_pts']} "
            f"(m={best_k['m_cosets']} x D={best_k['D']}, gen={best_k['gen']}) | rate={best_k['rate']:.6f}"
        )
        results[f"k{k}"] = best_k
    return results


def main():
    t0 = time.time()
    ma = mechanism_a_quotient_codes()
    mb = mechanism_b_multicoset_torus()
    out = {
        "cycle": 36,
        "track": "Option 2 Track 2B — Hybrid Quotient-Coset Codes & Multi-Coset Torus Packings",
        "elapsed_s": time.time() - t0,
        "mechanism_a_quotient_codes": ma,
        "mechanism_b_multicoset_torus": mb,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p = OUT_DIR / "option2_multicoset_torus_and_quotient_results.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"Saved {p} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
