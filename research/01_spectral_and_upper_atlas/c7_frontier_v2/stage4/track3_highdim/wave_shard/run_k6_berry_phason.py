#!/usr/bin/env python3
"""
Shard B — Attack 1: Antiferromagnetic Berry-Phase Circulant Crystals & Phason-SAT on G_{sigma^2}^(5) (K6).

Exact 2-Coset Equivalence:
  A subset V(G_{sigma^2}^(5)) is independent of size a  <=>  U_2 = A U sigma^2(A) is independent of size 2a in C_7^{box 5},
  lifting to 5 * a^2 in C_7^{box 10}. Target: a >= 165 => 5 * 165^2 = 136,125 (rate 3.261333 > 3.258839).

Berry-Phase Soliton Construction:
  For any 5x5 circulant dual matrix M = circ(c0,c1,c2,c3,c4) with EVEN row sum s = sum(c_i) != 0
  and EVEN determinant 2N = |det(M)| in [320, 440]:
  - Lambda_full = {x in T_7^5 : M x in 7 Z^5} has 2N points and is sigma-invariant.
  - Because s is even, parity(sum(m_i)) where m = M x / 7 is well-defined on T_7^5 and sigma-invariant!
  - Thus Lambda_0 = {x in Lambda_full : sum(m_i) == 0 mod 2} is an exact sigma-invariant index-2 sublattice (N points).
  - For any odd-coset vector w in Lambda_full \ Lambda_0, let delta = centered_mod7(sum(w_i)) / 5.
    Then w_tilde = w - delta * (1,1,1,1,1) has exact zero sum mod 7, so sigma^2(phi) - phi = w_tilde has an
    EXACT 1-parameter family of solutions phi(alpha) = phi_0 + alpha*(1,1,1,1,1)!
  - Then A_cont = Lambda_0 + phi(alpha) satisfies:
      A_cont U sigma^2(A_cont) = (Lambda_0 + phi) U (Lambda_0 + phi + w - delta*1),
    which matches the full 2N-point crystal Lambda_full + phi up to tiny L_inf error |delta| = 7/(5|s|)!
    Zero sigma-invariance obstruction (breaks the 2/5 = 146 ceiling up to N ~ 180..200)!
"""
import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/wave_shard")
POW7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
ALL_PTS = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int32)  # (16807, 5)
CUBE_OFFSETS = np.array(list(itertools.product([0, 1], repeat=5)), dtype=np.int32)  # (32, 5)
SIG2_PERM = [2, 3, 4, 0, 1]
SIGM2_PERM = [3, 4, 0, 1, 2]
TARGET_A = 165


def build_valid_k6_mask():
    """Valid vertices u in Z_7^5 where u - sigma^2(u) not in {-1,0,1}^5 (exact count = 16,450)."""
    diff = (ALL_PTS - ALL_PTS[:, SIG2_PERM]) % 7
    diff_c = np.where(diff > 3, diff - 7, diff)
    invalid = np.all(np.abs(diff_c) <= 1, axis=1)
    valid_mask = ~invalid
    assert int(valid_mask.sum()) == 16450
    return valid_mask


def hnf_upper_5x5(M_in):
    A = [[int(M_in[r][c]) for c in range(5)] for r in range(5)]
    r = 0
    for c in range(5):
        while True:
            piv = -1
            min_abs = None
            for i in range(r, 5):
                val = abs(A[i][c])
                if val > 0 and (piv == -1 or val < min_abs):
                    piv = i
                    min_abs = val
            if piv == -1:
                raise ValueError("Singular matrix")
            if piv != r:
                A[r], A[piv] = A[piv], A[r]
            if A[r][c] < 0:
                for j in range(c, 5):
                    A[r][j] = -A[r][j]
            any_nz = False
            for i in range(r + 1, 5):
                if A[i][c] != 0:
                    q = A[i][c] // A[r][c]
                    for j in range(c, 5):
                        A[i][j] -= q * A[r][j]
                    if A[i][c] != 0:
                        any_nz = True
            if not any_nz:
                break
        for i in range(r):
            q = A[i][c] // A[r][c]
            for j in range(c, 5):
                A[i][j] -= q * A[r][j]
        r += 1
    det = 1
    for i in range(5):
        det *= A[i][i]
    return A, det


def enumerate_lattice_hnf(M_in):
    H, det = hnf_upper_5x5(M_in)
    d0, d1, d2, d3, d4 = H[0][0], H[1][1], H[2][2], H[3][3], H[4][4]
    pts = []
    for m4 in range(d4):
        x4 = 7.0 * m4 / d4
        for m3 in range(d3):
            x3 = (7.0 * m3 - H[3][4] * x4) / d3
            for m2 in range(d2):
                x2 = (7.0 * m2 - H[2][3] * x3 - H[2][4] * x4) / d2
                for m1 in range(d1):
                    x1 = (7.0 * m1 - H[1][2] * x2 - H[1][3] * x3 - H[1][4] * x4) / d1
                    for m0 in range(d0):
                        x0 = (7.0 * m0 - H[0][1] * x1 - H[0][2] * x2 - H[0][3] * x3 - H[0][4] * x4) / d0
                        pts.append([x0 % 7.0, x1 % 7.0, x2 % 7.0, x3 % 7.0, x4 % 7.0])
    return np.array(pts, dtype=np.float64), det


def torus_linf_to_zero(pts):
    d = np.minimum(pts, 7.0 - pts)
    return d.max(axis=1)


def solve_sigma2_shift(w_tilde):
    """Solve phi[sig2(i)] - phi[i] = w_tilde[i] (for sum(w_tilde) == 0 mod 7) with phi[0] = 0."""
    phi = np.zeros(5, dtype=np.float64)
    # 0 -> 2 -> 4 -> 1 -> 3 -> 0
    phi[2] = phi[0] + w_tilde[0]
    phi[4] = phi[2] + w_tilde[2]
    phi[1] = phi[4] + w_tilde[4]
    phi[3] = phi[1] + w_tilde[1]
    # Check closure: (phi[0] - phi[3]) - w_tilde[3] == 0 mod 7
    err = abs(((phi[0] - phi[3] - w_tilde[3] + 3.5) % 7.0) - 3.5)
    assert err < 1e-6, f"Closure error {err} for w_tilde={w_tilde}"
    return phi % 7.0


def build_k6_subgraph_adj(v_ids):
    """Exact induced adjacency matrix of G_{sigma^2}^(5) on vertex id list v_ids."""
    pts = ALL_PTS[v_ids]  # (n, 5)
    pts_s2 = pts[:, SIG2_PERM]
    pts_sm2 = pts[:, SIGM2_PERM]

    def close_mat(A, B):
        diff = (A[:, None, :] - B[None, :, :]) % 7
        diff_c = np.where(diff > 3, diff - 7, diff)
        return np.all(np.abs(diff_c) <= 1, axis=2)

    adj = close_mat(pts, pts) | close_mat(pts, pts_s2) | close_mat(pts, pts_sm2)
    np.fill_diagonal(adj, False)
    return adj


def extract_cliques_and_edges(adj_mat):
    uncovered = np.triu(adj_mat, k=1).copy()
    cliques = []
    degs = adj_mat.sum(axis=1)
    order = np.argsort(-degs)
    for u in order:
        nbrs = np.flatnonzero(uncovered[u])
        if len(nbrs) == 0:
            continue
        for w in nbrs:
            if not uncovered[u, w]:
                continue
            cand = np.flatnonzero(adj_mat[u] & adj_mat[w])
            if len(cand) == 0:
                continue
            clique = [int(u), int(w)]
            if len(cand) > 1:
                cand = cand[np.argsort(-degs[cand])]
            for z in cand:
                if all(adj_mat[z, c] for c in clique):
                    clique.append(int(z))
            if len(clique) >= 3:
                cliques.append(clique)
                for i in range(len(clique)):
                    ci = clique[i]
                    for j in range(i + 1, len(clique)):
                        cj = clique[j]
                        if ci < cj:
                            uncovered[ci, cj] = False
                        else:
                            uncovered[cj, ci] = False
    rem_u, rem_v = np.nonzero(uncovered)
    edges = list(zip(rem_u.tolist(), rem_v.tolist()))
    return cliques, edges


def solve_k6_mis_cpsat(v_ids, time_limit=10.0, num_workers=16, warm_set=None, bonus_out_set=None, lb_hint=0):
    if len(v_ids) == 0:
        return [], "OPTIMAL", 0.0
    t0 = time.time()
    adj = build_k6_subgraph_adj(v_ids)
    cliques, edges = extract_cliques_and_edges(adj)

    model = cp_model.CpModel()
    n = len(v_ids)
    x = [model.NewBoolVar(f"x{i}") for i in range(n)]
    for cl in cliques:
        model.Add(sum(x[i] for i in cl) <= 1)
    for u, w in edges:
        model.Add(x[u] + x[w] <= 1)
    if lb_hint > 0:
        model.Add(sum(x) >= lb_hint)
    if warm_set is not None:
        for i, vid in enumerate(v_ids):
            model.AddHint(x[i], 1 if int(vid) in warm_set else 0)
    if bonus_out_set is not None:
        SCALE = 10000
        coeffs = [SCALE + (0 if int(vid) in bonus_out_set else 1) for vid in v_ids]
        model.Maximize(sum(c * xi for c, xi in zip(coeffs, x)))
    else:
        model.Maximize(sum(x))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = num_workers
    solver.parameters.linearization_level = 0
    status = solver.Solve(model)
    elapsed = time.time() - t0
    st = solver.StatusName(status)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = [int(v_ids[i]) for i in range(n) if solver.Value(x[i]) == 1]
        return sol, st, elapsed
    return [], st, elapsed


def verify_k6_witness(sol_ids):
    """Exact independent integer verification via 2-Coset Equivalence: |A U sigma^2(A)| == 2|A| and zero edges in C_7^5."""
    sol_ids = sorted(set(int(x) for x in sol_ids))
    A = ALL_PTS[sol_ids]
    a = len(A)
    A2 = A[:, SIG2_PERM]
    # Check disjointness and exact union size 2a
    U2_ids = set(sol_ids) | set((A2 @ POW7).tolist())
    assert len(U2_ids) == 2 * a, f"Overlap between A and sigma^2(A): {len(U2_ids)} != {2*a}"
    U2 = np.vstack([A, A2])
    diff = (U2[:, None, :] - U2[None, :, :]) % 7
    diff_c = np.where(diff > 3, diff - 7, diff)
    adj = np.all(np.abs(diff_c) <= 1, axis=2)
    np.fill_diagonal(adj, False)
    assert not np.any(adj), f"C_7^5 edge collision inside A U sigma^2(A)!"
    N10 = 5 * a * a
    return {"a": a, "N10": N10, "rate10": N10 ** 0.1, "certified_2coset": True}


def save_k6_breakthrough_if_any(sol_ids, label):
    if len(sol_ids) >= TARGET_A:
        info = verify_k6_witness(sol_ids)
        out = OUT_DIR / f"witness_K6_d10_a{info['a']}.json"
        with open(out, "w") as f:
            json.dump({
                "label": label,
                "verified": info,
                "vertices_ids": sorted(int(x) for x in sol_ids),
                "vertices_Z7_5": ALL_PTS[sorted(sol_ids)].tolist(),
            }, f, indent=2)
        print(f"\n*** K6 BREAKTHROUGH VERIFIED & SAVED: {out} | a={info['a']} -> N10={info['N10']} (rate={info['rate10']:.9f} > 3.258839181) ***\n", flush=True)
        return True
    return False


def scan_berry_phase_circulants():
    """
    Scan ALL 5x5 circulant integer matrices M = circ(c0,c1,c2,c3,c4) with c_i in [-4..4],
    EVEN row sum |s| >= 4, EVEN determinant 2N in [320, 440], maximizing exact r_K6(Lambda_0 + phi).
    """
    t0 = time.time()
    rng_c = np.arange(-4, 5, dtype=np.int32)
    grid = np.array(list(itertools.product(rng_c, repeat=5)), dtype=np.int32)  # (59049, 5)
    # Row sum s = sum(c)
    s = grid.sum(axis=1)
    # Keep even s with s >= 4 (sign symmetry covers s <= -4!)
    mask = (s >= 4) & ((s % 2) == 0)
    grid = grid[mask]
    s = s[mask]

    # Exact determinant of 5x5 circulant: s * prod_{k=1..4} (sum_j c_j * omega_5^{j*k})
    om = np.exp(2j * np.pi * np.arange(5) / 5.0)
    # Evaluate at k=1 and k=2; norm is |P(w)|^2 * |P(w^2)|^2!
    P1 = grid @ (om ** 1)
    P2 = grid @ (om ** 2)
    dets = np.rint(s * (np.abs(P1) ** 2) * (np.abs(P2) ** 2)).astype(np.int64)

    keep = (dets >= 320) & (dets <= 440) & ((dets % 2) == 0)
    grid = grid[keep]
    dets = dets[keep]
    s = s[keep]

    # Deduplicate up to cyclic shift and reversal (reversal preserves circulant det & r_min!)
    seen = set()
    uniq = []
    for row, det, sv in zip(grid, dets, s):
        t = tuple(int(x) for x in row)
        equivs = []
        for sh in range(5):
            r1 = tuple(t[(i + sh) % 5] for i in range(5))
            r2 = tuple(r1[::-1])
            equivs.append(r1)
            equivs.append(r2)
        canon = min(equivs)
        if canon not in seen:
            seen.add(canon)
            uniq.append((canon, int(det), int(sv)))

    print(f"[Berry-Phase Scan] Found {len(uniq)} unique circulant duals (c in [-4..4], even s>=4, even det in [320,440]) in {time.time()-t0:.2f}s", flush=True)

    cands = []
    for c, det, sv in uniq:
        M = [[c[(j - i) % 5] for j in range(5)] for i in range(5)]
        pts, det_chk = enumerate_lattice_hnf(M)
        assert det_chk == det
        # r_min of superlattice Lambda_full (skip index 0 which is 0)
        d0 = torus_linf_to_zero(pts[1:])
        rmin_full = float(d0.min())
        if rmin_full < 1.85:
            continue

        # Partition into even-parity Lambda_0 and odd-parity coset Lambda_1 via m = M x / 7
        M_arr = np.array(M, dtype=np.float64)
        m_int = np.rint((pts @ M_arr.T) / 7.0).astype(np.int64)
        # Verify exactness
        err = np.max(np.abs((pts @ M_arr.T) / 7.0 - m_int))
        assert err < 1e-5
        parity = (m_int.sum(axis=1)) % 2
        L0 = pts[parity == 0]
        L1 = pts[parity == 1]
        N = len(L0)
        assert N == det // 2 and len(L1) == N

        # Pick odd-coset vector w in L1 minimizing Berry-phase drift |delta| = |centered_mod7(sum(w))| / 5!
        w_sums = L1.sum(axis=1) % 7.0
        w_centered = np.where(w_sums > 3.5, w_sums - 7.0, w_sums)
        best_wi = int(np.argmin(np.abs(w_centered)))
        w = L1[best_wi]
        delta = float(w_centered[best_wi]) / 5.0
        w_tilde = w - delta

        # Exact solution phi0 of sigma^2(phi0) - phi0 = w_tilde!
        phi0 = solve_sigma2_shift(w_tilde)

        # Compute exact continuous r_K6 of (L0 + phi0) U sigma^2(L0 + phi0)
        # Since L0 is sigma^2-invariant, sigma^2(L0 + phi0) = L0 + phi0 + w_tilde.
        # Pairwise distances inside L0 + phi0 are >= r_min(L0) >= rmin_full.
        # Cross distances between L0 + phi0 and L0 + phi0 + w_tilde equal min_{p in L0} ||p - w_tilde||_inf!
        diff_cross = (L0 - w_tilde[None, :]) % 7.0
        r_cross = float(torus_linf_to_zero(diff_cross).min())
        r_self = float(torus_linf_to_zero(L0[1:]).min())
        r_k6 = min(r_self, r_cross)

        cands.append({
            "c": list(c),
            "det": det,
            "N": N,
            "s": sv,
            "rmin_full": round(rmin_full, 5),
            "r_self": round(r_self, 5),
            "r_cross": round(r_cross, 5),
            "r_k6": round(r_k6, 5),
            "delta": round(delta, 5),
            "phi0": phi0.tolist(),
            "L0": L0,
        })

    cands.sort(key=lambda x: (-x["r_k6"], -x["N"]))
    print(f"[Berry-Phase Scan] {len(cands)} superlattices passed rmin_full >= 1.85! Top 15 by exact r_K6:", flush=True)
    for i, cd in enumerate(cands[:15], 1):
        print(
            f"  {i:2d}. N={cd['N']:3d} (2N={cd['det']:3d}) s={cd['s']:2d} c={cd['c']} "
            f"r_full={cd['rmin_full']:.4f} r_self={cd['r_self']:.4f} r_cross={cd['r_cross']:.4f} "
            f"r_K6={cd['r_k6']:.4f} delta={cd['delta']:+.4f}",
            flush=True,
        )
    return cands


def build_phason_candidates_k6(L0, phi, K, valid_mask):
    q = (L0 + phi[None, :]) % 7.0
    base = np.floor(q).astype(np.int32)
    frac = q - base
    d = np.where(CUBE_OFFSETS[None, :, :] == 0, frac[:, None, :], 1.0 - frac[:, None, :])
    linf = d.max(axis=2)
    l2 = (d * d).sum(axis=2)
    score = linf * 100.0 + l2
    topk_idx = np.argpartition(score, K - 1, axis=1)[:, :K]
    verts = (base[:, None, :] + CUBE_OFFSETS[topk_idx]) % 7
    ids = np.unique((verts @ POW7).ravel())
    return ids[valid_mask[ids]]


def main():
    t_start = time.time()
    valid_mask = build_valid_k6_mask()
    cands = scan_berry_phase_circulants()

    # Run Phason-SAT (K=2, 4, 8) on top 25 Berry-Phase crystals (sweeping diagonal gauge alpha!)
    print("\n=== SHARD B ATTACK 1: Phason-SAT on Top Berry-Phase K6 Crystals ===", flush=True)
    results = []
    best_overall_sol = []
    best_overall_label = ""

    for idx, cd in enumerate(cands[:25], 1):
        L0 = cd["L0"]
        phi0 = np.array(cd["phi0"], dtype=np.float64)

        # Quick diagonal gauge sweep alpha in [0, 1) (7 values) at K=2
        best_a2, best_sol2, best_alpha = 0, [], 0.0
        for alpha in np.linspace(0.0, 0.9, 7):
            phi = (phi0 + alpha) % 7.0
            U2 = build_phason_candidates_k6(L0, phi, K=2, valid_mask=valid_mask)
            sol2, st2, _ = solve_k6_mis_cpsat(U2, time_limit=2.0, num_workers=10)
            if len(sol2) > best_a2:
                best_a2 = len(sol2)
                best_sol2 = sol2
                best_alpha = float(alpha)

        phi_best = (phi0 + best_alpha) % 7.0
        U4 = build_phason_candidates_k6(L0, phi_best, K=4, valid_mask=valid_mask)
        sol4, st4, el4 = solve_k6_mis_cpsat(U4, time_limit=8.0, num_workers=10, warm_set=set(best_sol2))
        best_sol = sol4 if len(sol4) >= len(best_sol2) else best_sol2

        a8, st8, el8 = 0, "-", 0.0
        if len(best_sol) >= 145:
            U8 = build_phason_candidates_k6(L0, phi_best, K=8, valid_mask=valid_mask)
            sol8, st8, el8 = solve_k6_mis_cpsat(U8, time_limit=15.0, num_workers=10, warm_set=set(best_sol))
            a8 = len(sol8)
            if a8 > len(best_sol):
                best_sol = sol8

        ver = verify_k6_witness(best_sol)
        save_k6_breakthrough_if_any(best_sol, f"BerryPhason_{cd['c']}_N{cd['N']}")
        if len(best_sol) > len(best_overall_sol):
            best_overall_sol = best_sol
            best_overall_label = f"c={cd['c']}_N{cd['N']}"

        rec = {
            "idx": idx,
            "N": cd["N"],
            "det": cd["det"],
            "s": cd["s"],
            "c": cd["c"],
            "r_k6": cd["r_k6"],
            "delta": cd["delta"],
            "best_alpha": round(best_alpha, 4),
            "a_K2": best_a2,
            "a_K4": len(sol4),
            "st_K4": st4,
            "a_K8": a8,
            "st_K8": st8,
            "best_a": len(best_sol),
            "N10": ver["N10"],
            "rate10": round(ver["rate10"], 6),
        }
        results.append(rec)
        print(
            f"[{idx:2d}/25] N={cd['N']:3d} s={cd['s']:2d} c={cd['c']} r_K6={cd['r_k6']:.4f} "
            f"-> K2={best_a2:3d} K4={len(sol4):3d}({st4[:3]}) K8={a8:3d}({st8[:3]}) "
            f"| best_a={len(best_sol):3d} (N10={ver['N10']}, rate={ver['rate10']:.5f}) [{el4+el8:.1f}s]",
            flush=True,
        )

    out_json = OUT_DIR / "k6_berry_phason_results.json"
    with open(out_json, "w") as f:
        json.dump({
            "results": results,
            "best_a": len(best_overall_sol),
            "best_label": best_overall_label,
            "best_sol": best_overall_sol,
        }, f, indent=2)
    print(f"\n[Berry-Phase K6 DONE] Best a = {len(best_overall_sol)} ({best_overall_label}) | elapsed={time.time()-t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
