r"""Stage 39 Target 4 Probe 2: Exact Geometry of Z(M_{H5}), Opus's Sparse/Block-Triangular
M_{H5}^{oplus t} + rank-s Shears (r=4, 6), Exact theta(G(M)) & omega(Cay(F_7^4, Z(M))),
and Exact Prop R32-6 Covered-Subspace Audit.

100% CPU-only (<= 4T), -B -W error clean.
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np
from scipy.optimize import linprog
from ortools.sat.python import cp_model


def analyze_m_h5_exact_geometry(M_h5: np.ndarray) -> dict:
    """Exact geometry of all 8 holes of M_H5 and why theta(G_2) == vartheta_bar = 1 + sec(pi/7)!"""
    tern2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int64)
    Mb = (tern2 @ M_h5.T) % 7
    sig = set((int((a[0] + b[0]) % 7), int((a[1] + b[1]) % 7)) for a in tern2 for b in Mb)
    holes = sorted([(x, y) for x in range(7) for y in range(7) if (x, y) not in sig])

    # Check ALL 8 nonzero projective hyperplanes xi in P^1(F_7) for <xi, z> distribution on Z(M_H5)!
    proj_xis = [(1, b) for b in range(7)] + [(0, 1)]
    hp_report = []
    for xi in proj_xis:
        vals = sorted([int((xi[0] * z[0] + xi[1] * z[1]) % 7) for z in holes])
        val_set = sorted(set(vals))
        hp_report.append({"xi": list(xi), "residues_on_holes": vals, "unique_residues": val_set})

    # Also check ALL 904 edge-free M in GL_2(F_7) for max Lovasz theta(G(M))!
    grid2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
    F2 = np.cos(2.0 * math.pi * ((grid2 @ grid2.T) % 7) / 7.0)
    tern2_set = set(map(tuple, (tern2 % 7).tolist()))
    theta_by_holes: dict[int, list[float]] = {}
    for a, b, c, d in itertools.product(range(7), repeat=4):
        if (a * d - b * c) % 7 == 0:
            continue
        M = np.array([[a, b], [c, d]], dtype=np.int64)
        Mb_c = (tern2 @ M.T) % 7
        if any((int(row[0]), int(row[1])) in tern2_set and (int(row[0]), int(row[1])) != (0, 0) for row in Mb_c):
            continue
        S = (tern2[:, None, :] + Mb_c[None, :, :]) % 7
        ids = (S[:, :, 0] * 7 + S[:, :, 1]).ravel()
        cnt = np.bincount(ids, minlength=49)
        h_idxs = [int(i) for i in range(49) if cnt[i] == 0]
        nh = len(h_idxs)
        if nh == 0:
            th = 1.0
        else:
            lp = linprog(-np.ones(nh), A_ub=-F2[:, h_idxs], b_ub=np.ones(49), bounds=(None, None), method="highs")
            th = 1.0 - float(lp.fun)
        theta_by_holes.setdefault(nh, []).append(th)

    gl2_theta_summary = {
        str(k): {"count": len(v), "min_theta": round(min(v), 8), "max_theta": round(max(v), 8)}
        for k, v in sorted(theta_by_holes.items())
    }
    return {
        "holes_M_H5": [list(h) for h in holes],
        "hyperplane_residues": hp_report,
        "GL2_all_904_ef_theta_summary": gl2_theta_summary,
    }


def compute_Fg_exact(M: np.ndarray, h_hat_1d: np.ndarray, scale_per_dim: float = 1.0) -> float:
    r = M.shape[0]
    N = 7 ** r
    idx = np.arange(N, dtype=np.int64)
    X = np.empty((N, r), dtype=np.int64)
    tmp = idx.copy()
    for j in range(r):
        X[:, j] = tmp % 7
        tmp //= 7
    Y = (X @ M) % 7
    return float(np.sum(np.prod(h_hat_1d[X], axis=1) * np.prod(h_hat_1d[Y], axis=1)) / (scale_per_dim ** r))


def exact_omega_hole_graph_r4(holes_mask: np.ndarray, time_limit_s: float = 5.0) -> dict:
    """Compute exact max clique omega(Cay(F_7^4, Z(M))) containing 0 via OR-Tools CP-SAT
    (plus exact Prop R32-6 best hyperplane V = xi^perp)!
    """
    flat = holes_mask.ravel()
    h_idxs = np.nonzero(flat)[0]
    nh = len(h_idxs)
    if nh == 0:
        return {"omega": 1, "optimal": True, "n_holes": 0}

    # Decode coordinates in F_7^4
    coords = np.empty((nh, 4), dtype=np.int64)
    tmp = h_idxs.copy()
    for j in range(3, -1, -1):
        coords[:, j] = tmp % 7
        tmp //= 7

    # Also compute exact Prop R32-6 over ALL (7^4 - 1)/6 = 400 hyperplanes xi in P^3(F_7)!
    p_xis = []
    for x0, x1, x2, x3 in itertools.product(range(7), repeat=4):
        v = (x0, x1, x2, x3)
        nz = next((c for c in v if c != 0), 0)
        if nz == 1:
            p_xis.append(v)
    X_arr = np.array(p_xis, dtype=np.int64)  # (400, 4)
    dots = (X_arr @ coords.T) % 7  # (400, nh)
    zero_cnts = np.sum(dots == 0, axis=1)
    min_hp_holes = int(np.min(zero_cnts))
    best_xi = p_xis[int(np.argmin(zero_cnts))]
    c1 = math.cos(math.pi / 7.0)
    vartheta_bar = 1.0 + 1.0 / c1
    r32_6_m3_ub = math.log(7.0 * (1 + min_hp_holes)) / math.log(vartheta_bar)

    # Exact omega(Cay(F_7^4, Z(M))) via CP-SAT if nh <= 900 (super fast because density is sparse/structured!)
    # Notice: if x and y are in the clique (with 0), then x - y must be in Z(M)!
    # Build adjacency among holes (or non-adjacency for CP-SAT!)
    # First check symmetry: x and -x can BOTH be in clique iff 2x in Z(M).
    # Fast degree pruning: max clique containing 0 has vertices in Z(M) pairwise connected!
    pows = np.array([343, 49, 7, 1], dtype=np.int64)
    hole_set = set(int(i) for i in h_idxs)
    # Vectorized difference lookup: (nh, nh)
    diff = (coords[:, None, :] - coords[None, :, :]) % 7
    diff_id = diff @ pows  # (nh, nh)
    adj = flat[diff_id]  # True iff coords[i] - coords[j] in Z(M)
    np.fill_diagonal(adj, False)
    degs = np.sum(adj, axis=1)
    max_deg = int(np.max(degs))

    # Exact max clique via branch-and-bound / Tomita on the hole subgraph (much faster than CP-SAT on 700v!)
    # Bitset Tomita max-clique (instant for omega <= 10!)
    adj_bits = [0] * nh
    for i in range(nh):
        nbrs = np.nonzero(adj[i])[0]
        m_bits = 0
        for nb in nbrs:
            m_bits |= (1 << int(nb))
        adj_bits[i] = m_bits

    # Greedy coloring upper bound + bitset BnB
    best_clq = [0]
    nodes = [0]
    t_start = time.perf_counter()
    timed_out = [False]

    def color_sort(cand: int) -> tuple[list[int], list[int]]:
        order = []
        colors = []
        c = 0
        rem = cand
        while rem:
            c += 1
            avail = rem
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                avail ^= lsb
                rem ^= lsb
                order.append(v)
                colors.append(c)
                avail &= ~adj_bits[v]
        return order, colors

    def expand(cand: int, cur_sz: int):
        nodes[0] += 1
        if (nodes[0] & 4095) == 0 and (time.perf_counter() - t_start) > time_limit_s:
            timed_out[0] = True
            return
        if not cand:
            if cur_sz > best_clq[0]:
                best_clq[0] = cur_sz
            return
        order, colors = color_sort(cand)
        for idx in range(len(order) - 1, -1, -1):
            if cur_sz + colors[idx] <= best_clq[0]:
                return
            v = order[idx]
            expand(cand & adj_bits[v], cur_sz + 1)
            if timed_out[0]:
                return
            cand ^= (1 << v)

    expand((1 << nh) - 1, 0)
    return {
        "n_holes": nh,
        "max_hole_deg": max_deg,
        "omega": 1 + best_clq[0],
        "exact_optimal": (not timed_out[0]),
        "prop_R32_6_min_hp_holes": min_hp_holes,
        "prop_R32_6_best_xi": list(best_xi),
        "prop_R32_6_m3_ub": round(r32_6_m3_ub, 6),
    }


def audit_sparse_and_block_shears(M_h5: np.ndarray) -> dict:
    """Audit Opus's EXACT sparse / block-triangular / rank-1,2 shears of M_{H5}^{oplus t}
    for r = 4 (t = 2) and r = 6 (t = 3)!
    """
    s5 = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0], dtype=np.float64) / 5.0
    h_psi5_abs = np.abs(np.fft.fft(s5).real)
    mu = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64) / 3.0
    h_mu_sq = (np.fft.fft(mu).real) ** 2

    out = {}

    # 1. r = 4 (t = 2): unperturbed + ALL sparse block-triangular rank-1 shears (2x2 off-diag rank-1)
    #    + rank-2 off-diag shear (block-upper-triangular!) + dense rank-1 shear!
    M0_4 = np.zeros((4, 4), dtype=np.int64)
    M0_4[:2, :2] = M_h5
    M0_4[2:, 2:] = M_h5
    tern4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    A4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
    A4[tuple((tern4 % 7).T)] = 1.0
    fA4 = np.fft.fftn(A4)

    cases_r4 = [
        ("unperturbed_MH5_oplus2", np.zeros((4, 4), dtype=np.int64)),
        ("sparse_rk1_E02", np.array([[0,0,1,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]], dtype=np.int64)),
        ("sparse_rk1_E02_2", np.array([[0,0,2,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]], dtype=np.int64)),
        ("sparse_rk1_E02_3", np.array([[0,0,3,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]], dtype=np.int64)),
        ("block_UT_rk1_u1v1", np.array([[0,0,1,2],[0,0,3,6],[0,0,0,0],[0,0,0,0]], dtype=np.int64)),
        ("block_UT_rk2_full", np.array([[0,0,1,2],[0,0,3,1],[0,0,0,0],[0,0,0,0]], dtype=np.int64)),
    ]
    # Add 3 random dense rank-1 edge-free shears
    rng = np.random.default_rng(3942)
    dense_added = 0
    for _ in range(200):
        u = rng.integers(1, 7, size=(4, 1), dtype=np.int64)
        v = rng.integers(1, 7, size=(4, 1), dtype=np.int64)
        D = (u @ v.T) % 7
        M = (M0_4 + D) % 7
        if int(round(abs(np.linalg.det(M)))) % 7 == 0:
            continue
        B = np.zeros((7, 7, 7, 7), dtype=np.float64)
        B[tuple(((tern4 @ M.T) % 7).T)] = 1.0
        if int(round(float(np.sum(A4 * B)))) == 1:
            cases_r4.append((f"dense_rk1_{dense_added}", D))
            dense_added += 1
            if dense_added == 3:
                break

    r4_reports = []
    for name, D in cases_r4:
        M = (M0_4 + D) % 7
        B = np.zeros((7, 7, 7, 7), dtype=np.float64)
        B[tuple(((tern4 @ M.T) % 7).T)] = 1.0
        ef = (int(round(float(np.sum(A4 * B)))) == 1)
        conv = np.rint(np.fft.ifftn(fA4 * np.fft.fftn(B)).real).astype(np.int64)
        hmask = (conv == 0)
        F_g5 = compute_Fg_exact(M, h_psi5_abs, scale_per_dim=1.4)
        one_p_E2 = compute_Fg_exact(M, h_mu_sq, scale_per_dim=1.0)
        om = exact_omega_hole_graph_r4(hmask, time_limit_s=4.0)
        r4_reports.append({
            "name": name,
            "edge_free": ef,
            "F_g5": round(F_g5, 6),
            "E2": round(one_p_E2 - 1.0, 6),
            "hole_dens": round(om["n_holes"] / 2401.0, 6),
            **om,
        })
    out["r4_sparse_and_dense_shears"] = r4_reports

    # 2. r = 6 (t = 3): Opus's exact M_{H5}^{oplus 3} + sparse/block-triangular rank-1,2 shears!
    M0_6 = np.zeros((6, 6), dtype=np.int64)
    for j in range(3):
        M0_6[2 * j:2 * j + 2, 2 * j:2 * j + 2] = M_h5
    tern6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64)
    A6 = np.zeros((7,) * 6, dtype=np.float64)
    A6[tuple((tern6 % 7).T)] = 1.0
    fA6 = np.fft.fftn(A6)

    cases_r6 = [
        ("unperturbed_MH5_oplus3", np.zeros((6, 6), dtype=np.int64)),
        ("sparse_rk1_E02_b1_b2", np.eye(6, dtype=np.int64)[0:1].T @ np.eye(6, dtype=np.int64)[2:3]),
        ("sparse_rk1_E02_2", 2 * (np.eye(6, dtype=np.int64)[0:1].T @ np.eye(6, dtype=np.int64)[2:3])),
        ("sparse_rk1_allblocks_row0", np.array([[0,0,1,2,1,2]] + [[0]*6]*5, dtype=np.int64)),
        ("sparse_rk2_chain_b1b2_b2b3",
         (np.eye(6, dtype=np.int64)[0:1].T @ np.eye(6, dtype=np.int64)[2:3]) +
         (np.eye(6, dtype=np.int64)[2:3].T @ np.eye(6, dtype=np.int64)[4:5])),
        ("sparse_rk2_block12_full", np.array([[0,0,1,2,0,0],[0,0,3,1,0,0]] + [[0]*6]*4, dtype=np.int64)),
    ]
    r6_reports = []
    # Also test the EXACT untouched-block hyperplane xi = (0,0,0,0, xi_h5) on r=6!
    for name, D in cases_r6:
        M = (M0_6 + D) % 7
        B = np.zeros((7,) * 6, dtype=np.float64)
        B[tuple(((tern6 @ M.T) % 7).T)] = 1.0
        ef = (int(round(float(np.sum(A6 * B)))) == 1)
        conv = np.rint(np.fft.ifftn(fA6 * np.fft.fftn(B)).real).astype(np.int64)
        hmask = (conv == 0)
        nh = int(np.sum(hmask))
        F_g5 = compute_Fg_exact(M, h_psi5_abs, scale_per_dim=1.4)
        one_p_E2 = compute_Fg_exact(M, h_mu_sq, scale_per_dim=1.0)
        r6_reports.append({
            "name": name,
            "edge_free": ef,
            "n_holes": nh,
            "hole_dens": round(nh / (7 ** 6), 6),
            "F_g5": round(F_g5, 6),
            "E2": round(one_p_E2 - 1.0, 6),
        })
    out["r6_opus_sparse_shears"] = r6_reports
    return out


def main():
    t0 = time.perf_counter()
    M_h5 = np.array([[1, 1], [2, 4]], dtype=np.int64)

    print("=== [1] Exact Geometry of Z(M_H5) & All 904 Edge-Free GL_2(F_7) Lovasz Numbers ===")
    g1 = analyze_m_h5_exact_geometry(M_h5)
    print("  holes_M_H5:", g1["holes_M_H5"])
    for hp in g1["hyperplane_residues"]:
        if 0 not in hp["unique_residues"]:
            print("  ZERO-HOLE HYPERPLANE:", hp)
    print("  GL_2 all 904 EF theta summary:", g1["GL2_all_904_ef_theta_summary"])

    print("\n=== [2] Exact Audit of Opus's Sparse/Block-Triangular Shears (r=4, 6) ===")
    g2 = audit_sparse_and_block_shears(M_h5)
    print("  --- r=4 (t=2) ---")
    for row in g2["r4_sparse_and_dense_shears"]:
        print(
            f"  {row['name']:24s}: ef={str(row['edge_free']):5s} holes={row['n_holes']:3d} ({row['hole_dens']:.4f}) "
            f"F_g5={row['F_g5']:.4f} E2={row['E2']:.4f} omega={row['omega']} (opt={row['exact_optimal']}) "
            f"R32-6_hp={row['prop_R32_6_min_hp_holes']} (m3<={row['prop_R32_6_m3_ub']:.3f})"
        )
    print("  --- r=6 (t=3) ---")
    for row in g2["r6_opus_sparse_shears"]:
        print(
            f"  {row['name']:28s}: ef={str(row['edge_free']):5s} holes={row['n_holes']:5d} ({row['hole_dens']:.4f}) "
            f"F_g5={row['F_g5']:.4f} E2={row['E2']:.4f}"
        )

    out = {"M_H5_geometry_and_GL2": g1, "sparse_and_dense_shears": g2, "elapsed_s": round(time.perf_counter() - t0, 2)}
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t4_probe2_hyperplane_and_sparse_shears.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.")


if __name__ == "__main__":
    main()
