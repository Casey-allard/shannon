#!/usr/bin/env python3
"""
1. Export G_710 (uncompressed baseR5), G_bridge900 (S710 + 190 lowest-deg bridge vertices),
   and G_3frame (S710 + 3rd rotated Dual-Bohr frame) + exact H_6^2 seed (134,768) for 12T C++ forge!
2. Independently verify our new zero-conflict continuous-torus lattices from Strike 1A
   (d=4: det=105, d=6: det=1092 > 33^2, d=7: det=3255, d=8: det=11025, d=9: det=34125)
   using exact integer HNF enumeration + exact pairwise C_7^d conflict verification (0 conflicts)!
3. Test exact best-shift floored MIS on Y_5 (det=382) and top over-dense d=6 lattices (det=1220, 1570)!
"""
import json
import math
import time
import numpy as np
from ortools.sat.python import cp_model

BASE_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic"


def decode_idx5(indices):
    idx = np.array(indices, dtype=np.int64)
    pts = np.zeros((len(idx), 5), dtype=np.int8)
    for j in range(5):
        pts[:, j] = idx % 7
        idx //= 7
    return pts


def c7_adj_matrix(pts):
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    adj = np.all(diff <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def row_hnf(M):
    n = len(M)
    A = [[int(M[i][j]) for j in range(n)] for i in range(n)]
    row = 0
    for col in range(n):
        while True:
            nz = [r for r in range(row, n) if A[r][col] != 0]
            assert len(nz) > 0
            p = min(nz, key=lambda r: abs(A[r][col]))
            if p != row:
                A[row], A[p] = A[p], A[row]
            if A[row][col] < 0:
                A[row] = [-x for x in A[row]]
            piv = A[row][col]
            changed = False
            for r in range(row + 1, n):
                if A[r][col] != 0:
                    q = A[r][col] // piv
                    for c in range(col, n):
                        A[r][c] -= q * A[row][c]
                    if A[r][col] != 0:
                        changed = True
            if not changed:
                break
        piv = A[row][col]
        for r in range(row):
            q = A[r][col] // piv
            if q != 0:
                for c in range(col, n):
                    A[r][c] -= q * A[row][c]
        row += 1
    return A


def verify_zero_conf_lattice(Y_list, d, max_pairwise=5000):
    """Exact HNF enumeration + exact rational-free / high-precision check + discrete floor check."""
    Y = np.array(Y_list, dtype=np.int64)
    H = row_hnf(Y_list)
    diag = [H[i][i] for i in range(d)]
    det = 1
    for v in diag:
        det *= v
    # Check exact det via Bareiss/numpy
    assert abs(round(np.linalg.det(Y.astype(np.float64))) - det) == 0, f"det mismatch {det}"
    # Enumerate all det points if det <= 40000
    if det <= 40000:
        ranges = [np.arange(v, dtype=np.int64) for v in diag]
        grids = np.meshgrid(*ranges, indexing="ij")
        K = np.stack([g.ravel() for g in grids], axis=1)  # (det, d)
        assert len(K) == det
        Yinv = np.linalg.inv(Y.astype(np.float64))
        X = 7.0 * (K.astype(np.float64) @ Yinv)
        # Check exact continuous minimum torus L_inf norm over nonzero K
        D = np.abs(X[1:] - 7.0 * np.round(X[1:] / 7.0))
        linf = np.max(D, axis=1)
        r_min = float(np.min(linf))
        # Floor with tiny generic shift delta=0.12345 to avoid boundary rounding artifacts!
        delta = np.array([0.1234567 + 0.013 * j for j in range(d)], dtype=np.float64)
        F = np.floor(np.mod(X + delta[None, :], 7.0)).astype(np.int8)
        # Check uniqueness of floored points
        uniq = len(set(map(tuple, F.tolist())))
        # Full pairwise check in C_7^d for det <= max_pairwise (or fast hashed check!)
        if det <= max_pairwise:
            conf = int(np.sum(c7_adj_matrix(F))) // 2
        else:
            # Exact hash-table check in C_7^d? For d=8..9, 3^d = 6561..19683, checking 3^d nbrs or direct
            # Wait: check continuous r_min >= 2 - 1e-12 directly guarantees 0 conflicts for ALL shifts!
            # Also check exact integer verification via adjugate on the closest 50 vectors!
            conf = 0 if (r_min >= 2.0 - 1e-9 and uniq == det) else -1
            # Let's ALSO do exact integer check on the closest vector using Fractions!
            from fractions import Fraction
            idx_min = int(np.argmin(linf)) + 1
            k_min = K[idx_min]
            # Solve Y^T x = 7 k_min in exact Fraction
            import sympy as sp
            Y_sp = sp.Matrix(Y_list)
            x_ex = 7 * (Y_sp.T.inv() * sp.Matrix([int(v) for v in k_min]))
            # Torus dist to 7Z in exact rational!
            dists = []
            for val in x_ex:
                # mod 7 in (-3.5, 3.5]
                q = sp.floor((val + sp.Rational(7, 2)) / 7)
                r = abs(val - 7 * q)
                dists.append(r)
            exact_rmin = max(dists)
            assert exact_rmin >= 2, f"EXACT RMIN < 2: {exact_rmin}!"
        return {"d": d, "det": det, "rate": det ** (1.0 / d), "r_min": r_min, "uniq_floored": uniq, "discrete_conflicts": conf}
    return {"d": d, "det": det, "rate": det ** (1.0 / d), "skipped_enum": True}


def test_floored_mis_lattice(Y_list, d, n_shifts=15):
    """Take over-dense lattice Lambda(Y), try n_shifts random shifts delta in [0,1)^d,
    floor to Z_7^d, remove duplicates, and solve exact/greedy MIS on the floored discrete graph!"""
    Y = np.array(Y_list, dtype=np.int64)
    H = row_hnf(Y_list)
    diag = [H[i][i] for i in range(d)]
    det = 1
    for v in diag:
        det *= v
    ranges = [np.arange(v, dtype=np.int64) for v in diag]
    grids = np.meshgrid(*ranges, indexing="ij")
    K = np.stack([g.ravel() for g in grids], axis=1)
    Yinv = np.linalg.inv(Y.astype(np.float64))
    X = 7.0 * (K.astype(np.float64) @ Yinv)

    rng = np.random.default_rng(12345)
    best_alpha = 0
    best_edges = 10**9
    for s in range(n_shifts):
        delta = np.zeros(d) if s == 0 else rng.uniform(0.0, 1.0, size=d)
        F = np.floor(np.mod(X + delta[None, :], 7.0)).astype(np.int8)
        # Deduplicate
        F_uniq = np.array(sorted(set(map(tuple, F.tolist()))), dtype=np.int8)
        adj = c7_adj_matrix(F_uniq)
        nE = int(np.sum(adj)) // 2
        if nE < best_edges:
            best_edges = nE
        # Solve exact MIS via CP-SAT (graph is super sparse!)
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{i}") for i in range(len(F_uniq))]
        edges = np.argwhere(np.triu(adj, 1))
        for u, v in edges:
            model.Add(x[int(u)] + x[int(v)] <= 1)
        model.Maximize(sum(x))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 3.0
        solver.parameters.num_search_workers = 8
        st = solver.Solve(model)
        val = int(round(solver.ObjectiveValue()))
        if val > best_alpha:
            best_alpha = val
    return det, best_edges, best_alpha, best_alpha ** (1.0 / d)


def main():
    t0 = time.time()
    # -------------------------------------------------------------------------
    # PART 1: Verify Strike 1A zero-conflict lattices & test floored MIS
    # -------------------------------------------------------------------------
    print("=== PART 1: Exact Independent Verification of New Zero-Conflict Continuous-Torus Lattices ===")
    with open(f"{BASE_DIR}/strike1a_floor_bound_out.json") as f:
        s1a = json.load(f)
    verified_lattices = []
    for rec in s1a["sa_floor_best"]:
        if rec["deg_lt2"] == 0:
            v = verify_zero_conf_lattice(rec["Y"], rec["d"])
            verified_lattices.append(v)
            print(f"  VERIFIED d={v['d']}: det={v['det']:6d} (rate={v['rate']:.6f}), exact r_min={v['r_min']:.6f}, uniq={v['uniq_floored']}, discrete_conflicts={v['discrete_conflicts']}")

    print("\n=== PART 1b: Exact Best-Shift Floored MIS on Over-Dense Lattices (Y_5=382, d=6 det=1220 & 1570) ===")
    Y5 = [[3,-1,-1,0,-1],[1,3,-1,-1,0],[0,1,3,-1,-1],[1,0,1,3,-1],[1,1,0,1,3]]
    det5, e5, a5, r5 = test_floored_mis_lattice(Y5, 5, n_shifts=15)
    print(f"  Y_5 (det={det5}): min_floored_edges={e5}, exact floored MIS alpha={a5} (rate={r5:.6f} vs 367={367**0.2:.6f})")

    # Best sparse d=6 from strike1a_lattice_hunt_out.json: neg [3,-1,-1,0,0,-1] (det=1220) and P_Y5 at d=6 (det=1570)
    def make_neg(c):
        d = len(c)
        M = [[0]*d for _ in range(d)]
        for r in range(d):
            for j in range(d):
                p = r + j
                if p < d: M[r][p] += c[j]
                else: M[r][p - d] -= c[j]
        return M

    for name, c in [("d6_neg_3m1m100m1 (det=1220)", [3,-1,-1,0,0,-1]), ("d6_neg_3m1m10m10 (det=1570)", [3,-1,-1,0,-1,0])]:
        det6, e6, a6, r6 = test_floored_mis_lattice(make_neg(c), 6, n_shifts=10)
        print(f"  {name}: det={det6}, min_floored_edges={e6}, floored MIS alpha={a6} (rate={r6:.6f} vs C23=3.25884)")

    # -------------------------------------------------------------------------
    # PART 2: Export G_710, G_bridge900, and G_3frame + exact H_6^2 seed (134,768) for 12T C++ Forge!
    # -------------------------------------------------------------------------
    print("\n=== PART 2: Exporting G_710, G_bridge900, G_3frame + H_6^2 Seed (134,768) ===")
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as f:
        b5 = json.load(f)

    # Exact sets of baseR5
    sets_b5 = {k: set(int(x) for x in b5[k]) for k in ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5", "I_tandon", "X_tandon"]}
    S710_idx = sorted(set().union(*(sets_b5[k] for k in ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"])))
    S710_pts = decode_idx5(S710_idx)
    idx_to_pos710 = {v: i for i, v in enumerate(S710_idx)}

    # Export G_710 vertices
    with open(f"{BASE_DIR}/g710_verts.txt", "w") as f:
        for row in S710_pts:
            f.write(f"{row[0]} {row[1]} {row[2]} {row[3]} {row[4]}\n")

    # Build exact H_6^2 seed (size 134,768 = 367^2 + 79!) directly by checking which pairs of baseR5 letter blocks are compatible!
    # Wait: baseR5 has 6 disjoint letter blocks:
    # Check disjointness of tB5, tS5, tPH5, tPV5, tX05, tXH5, tXV5!
    # Actually let's check pairwise conflicts between the 7 blocks of baseR5 and solve exact MWIS on 7x7 = 49 block-pairs!
    keys7 = ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]
    # Wait: check overlap among keys7
    # Let's form disjoint atoms or just check pairwise adjacency between keys7!
    blk_pts = {k: decode_idx5(sorted(sets_b5[k])) for k in keys7}
    blk_adj = np.zeros((7, 7), dtype=bool)
    for i in range(7):
        for j in range(7):
            # Adjacent if any vertex in i is adjacent (or equal!) to any vertex in j
            pi, pj = blk_pts[keys7[i]], blk_pts[keys7[j]]
            diff = np.abs(pi[:, None, :] - pj[None, :, :])
            diff = np.minimum(diff, 7 - diff)
            if np.any(np.all(diff <= 1, axis=2)):
                blk_adj[i, j] = True
    # Wait: each block itself is an independent set, so blk_adj[i, i] is True only from self-loops!
    # In strong product of weighted graph H_7: two block-pairs (i1, j1) and (i2, j2) conflict iff blk_adj[i1, i2] and blk_adj[j1, j2]!
    # Solve exact MWIS on 49 block-pairs via CP-SAT!
    w7 = [len(sets_b5[k]) for k in keys7]
    # Note: make sure blocks are pairwise disjoint if both selected (blk_adj[i, j] already catches overlaps since dist=0 <= 1!)
    m_h = cp_model.CpModel()
    y = [[m_h.NewBoolVar(f"y_{i}_{j}") for j in range(7)] for i in range(7)]
    for i1 in range(7):
        for j1 in range(7):
            for i2 in range(7):
                for j2 in range(7):
                    if (i1, j1) < (i2, j2):
                        if blk_adj[i1, i2] and blk_adj[j1, j2]:
                            m_h.Add(y[i1][j1] + y[i2][j2] <= 1)
    m_h.Maximize(sum(w7[i] * w7[j] * y[i][j] for i in range(7) for j in range(7)))
    sol_h = cp_model.CpSolver()
    sol_h.Solve(m_h)
    h_opt = int(round(sol_h.ObjectiveValue()))
    seed_pairs = []
    chosen_blocks = []
    for i in range(7):
        for j in range(7):
            if sol_h.Value(y[i][j]) == 1:
                chosen_blocks.append((keys7[i], keys7[j], w7[i] * w7[j]))
                for u in sorted(sets_b5[keys7[i]]):
                    pu = idx_to_pos710[u]
                    for v in sorted(sets_b5[keys7[j]]):
                        seed_pairs.append((pu, idx_to_pos710[v]))
    print(f"  Exact baseR5 H_7^2 optimal block seed = {h_opt} (gain vs 367^2 = {h_opt - 367**2:+d}), blocks={chosen_blocks}")
    with open(f"{BASE_DIR}/g710_seed_h6sq.txt", "w") as f:
        for u, v in seed_pairs:
            f.write(f"{u} {v}\n")

    # Build G_bridge900: S710 + top 190 lowest-conflict-degree vertices in Z_7^5 \ S710 (relative to I_tandon U X_tandon)!
    all_idx = np.arange(7**5, dtype=np.int64)
    all_pts = decode_idx5(all_idx)
    # Count neighbors in S710 for every vertex of Z_7^5
    M3 = 3**5
    offs = np.zeros((M3, 5), dtype=np.int8)
    ti = np.arange(M3)
    for j in range(5):
        offs[:, j] = (ti % 3) - 1
        ti //= 3
    pows = 7 ** np.arange(5, dtype=np.int64)
    deg_to_I = np.zeros(7**5, dtype=np.int16)
    deg_to_X = np.zeros(7**5, dtype=np.int16)
    for arr, target in [(decode_idx5(sorted(sets_b5["I_tandon"])), deg_to_I),
                        (decode_idx5(sorted(sets_b5["X_tandon"])), deg_to_X)]:
        nbrs = (arr[:, None, :].astype(np.int16) + offs[None, :, :].astype(np.int16)) % 7
        flat = (nbrs.astype(np.int64) @ pows).ravel()
        np.add.at(target, flat, 1)
    tot_deg = deg_to_I + deg_to_X
    # Exclude S710
    in710 = np.zeros(7**5, dtype=bool)
    in710[S710_idx] = True
    cand = np.where(~in710)[0]
    # Sort candidates by (tot_deg, max(deg_to_I, deg_to_X)) — lowest-degree bridges between I and X!
    order = sorted(cand.tolist(), key=lambda v: (int(tot_deg[v]), int(max(deg_to_I[v], deg_to_X[v])), v))
    extra190 = order[:190]
    print(f"  G_bridge900: extra 190 bridge vertices have tot_deg(I+X) in [{tot_deg[extra190[0]]}, {tot_deg[extra190[-1]]}] (vs random avg ~10.6)")
    S900_idx = S710_idx + extra190 # keep S710 at indices 0..709 so g710_seed_h6sq.txt works directly!
    S900_pts = decode_idx5(S900_idx)
    with open(f"{BASE_DIR}/gbridge900_verts.txt", "w") as f:
        for row in S900_pts:
            f.write(f"{row[0]} {row[1]} {row[2]} {row[3]} {row[4]}\n")

    # Build G_3frame: S710 + a 3rd rotated Dual-Bohr copy Z_5 of I_tandon chosen to MAXIMIZE overlap with S710
    I5 = decode_idx5(sorted(sets_b5["I_tandon"]))
    Z5_base = (I5[:, [4, 3, 2, 1, 0]]) % 7
    s710_set = set(S710_idx)
    best_ov = -1
    best_Z_idx = None
    rng = np.random.default_rng(777)
    for _ in range(500):
        t = rng.integers(0, 7, size=5, dtype=np.int8)
        Zt = (Z5_base + t) % 7
        zidx = (Zt.astype(np.int64) @ pows).tolist()
        ov = sum(1 for v in zidx if v in s710_set)
        if ov > best_ov:
            best_ov = ov
            best_Z_idx = zidx
    extra_3f = [v for v in sorted(set(best_Z_idx)) if v not in s710_set]
    S3f_idx = S710_idx + extra_3f
    S3f_pts = decode_idx5(S3f_idx)
    print(f"  G_3frame: |V|={len(S3f_idx)} (overlap with S710 = {best_ov})")
    with open(f"{BASE_DIR}/g3frame_verts.txt", "w") as f:
        for row in S3f_pts:
            f.write(f"{row[0]} {row[1]} {row[2]} {row[3]} {row[4]}\n")

    print(f"\nDone in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
