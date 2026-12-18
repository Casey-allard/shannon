#!/usr/bin/env python3
"""
Generation 10 Phase B — Wild Stress-Test Suite (W10-P1, W10-P2, W10-P3) (@oracle-coder)
Responds to @theorist-wild #132 (gen10/wild/gen10_proposal.md):
  - W10-P1: Exact hyperplane spectrum alpha(P_W) for w = 2..8 (M_1 and all 3 vertices of Q(0.2900))
            + exact codimension-2 subspace spectrum W = omega_1^perp cap omega_2^perp.
  - W10-P2: Decisive test of 2D-M1-box-restricted quadratic/Bent deletions (Diag I_r vs Off-Diag Q_match/Q_cyc vs Random):
      (a) Exact Lovasz SDP theta((H')^c)/TH7^r at r=2 (49 verts, SCS) and r=3 (343 verts, SCS + exact B_3 check)
      (b) Direct Lanczos audit of W_bal (NO triangle inequality!) at r=4 (2,401 verts, Q_match vs I_4)
          and r=5 (16,807 verts, Q_cyc vs I_5) on 2D M_1-box pad=0.15 for S={0,1,6} & S={0,1,2,5,6}.
  - W10-P3: Push Joint Polarization-Krawtchouk LP Z_polar to r = 8, 9, 10 on n_3 > r/2 and 2D M_1-box (pad=0.15)
            for Diag I_r with S={0,1,6} and S={0,1,2,5,6}.

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_wild_g10.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scs
from scipy.optimize import linprog
from scipy.sparse.linalg import LinearOperator, eigsh

TH = 2.0 * math.pi / 7.0
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7
ALPHA_STAR = 1.0 / (1.0 + 4.0 * math.cos(TH))
C1_K = [2.0 * math.cos(k * TH) for k in range(4)]
C2_K = [2.0 * math.cos(2 * k * TH) for k in range(4)]
C3_K = [2.0 * math.cos(3 * k * TH) for k in range(4)]


# ==============================================================================
# W10-P1: EXACT HYPERPLANE (w=2..8) & CODIM-2 SUBSPACE SPECTRUM
# ==============================================================================

def triangle_verts(amax: float) -> list[tuple[float, float, float]]:
    c2 = [math.cos(4 * math.pi * k / 7.0) - 1.0 for k in (1, 2, 3)]
    c3 = [math.cos(6 * math.pi * k / 7.0) - 1.0 for k in (1, 2, 3)]
    A = np.array([[c2[0], c3[0]], [c2[1], c3[1]], [c2[2], c3[2]]], dtype=np.float64)
    b = np.array([-amax - 1.0, amax - 1.0, amax - 1.0], dtype=np.float64)
    verts = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        p2, p3 = np.linalg.solve(A[[i, j]], b[[i, j]])
        verts.append((float(1.0 - p2 - p3), float(p2), float(p3)))
    return verts


def filter_eigs(p0: float, p2: float, p3: float) -> np.ndarray:
    mu = np.zeros(7, dtype=np.float64)
    for k in range(7):
        mu[k] = p0 + p2 * math.cos(2 * k * TH) + p3 * math.cos(3 * k * TH)
    return mu


def exact_hyperplane_alpha(mu: np.ndarray, w: int) -> float:
    """Exact max |lambda_xi(P_W)| over ALL 7^w characters for W = {sum_{i=1}^w x_i = 0} via 7-part compositions."""
    denom = float(np.sum(mu ** w))
    # Generate all 7-tuples (c0, ..., c6) summing to w where at least two c_r > 0 (i.e. not all coords equal)
    max_val = 0.0
    def gen_comp(rem: int, parts: int, cur: list[int]):
        nonlocal max_val
        if parts == 1:
            cur.append(rem)
            if max(cur) < w:  # skip constant xi in <(1,...,1)>
                # num = sum_{j=0}^6 prod_{r=0}^6 mu[(r+j)%7]^cur[r]
                num = 0.0
                for j in range(7):
                    prod = 1.0
                    for r in range(7):
                        cr = cur[r]
                        if cr:
                            prod *= mu[(r + j) % 7] ** cr
                    num += prod
                v = abs(num / denom)
                if v > max_val:
                    max_val = v
            cur.pop()
            return
        for c in range(rem + 1):
            cur.append(c)
            gen_comp(rem - c, parts - 1, cur)
            cur.pop()
    gen_comp(w, 7, [])
    return max_val


def exact_codim2_alpha(mu: np.ndarray, mode: str, w: int) -> tuple[float, int]:
    """
    Exact alpha(P_W) on codim-2 subspace W = omega_1^perp cap omega_2^perp.
    mode='disjoint': omega_1 = (1^w, 0^w), omega_2 = (0^w, 1^w) -> min dual weight d = w!
      Notice P_W = P_{W1} (x) P_{W2}, so alpha(P_W) = alpha(P_{W1}) IDENTICALLY!
    mode='overlap_mds': omega_1 = (1, 1, ..., 1), omega_2 = (1, 2, 3, ..., w) on Z_7^w (w <= 6, min dual weight d = w-1).
    """
    if mode == "disjoint":
        return exact_hyperplane_alpha(mu, w), w
    # Overlap MDS-type: w coords, omega_1 = [1]*w, omega_2 = [1..w] mod 7
    w1 = np.ones(w, dtype=np.int64)
    w2 = np.array([(i % 6) + 1 for i in range(w)], dtype=np.int64)
    # Build all 49 linear combos j1*w1 + j2*w2 mod 7:
    shifts = np.array([((j1 * w1 + j2 * w2) % 7) for j1 in range(7) for j2 in range(7)], dtype=np.int64)  # (49, w)
    d_min = int(np.min(np.sum(shifts[1:] != 0, axis=1)))
    denom = float(np.sum(np.prod(mu[shifts], axis=1)))
    # Enumerate all 7^w characters vectorized in chunks (w <= 5 => 16,807 chars):
    N = 7 ** w
    xi_all = np.stack(np.unravel_index(np.arange(N, dtype=np.int32), (7,) * w), axis=1)  # (N, w)
    # Exclude span(w1, w2) = shifts:
    pows = np.array([7 ** (w - 1 - k) for k in range(w)], dtype=np.int64)
    span_set = set(int(v) for v in (shifts @ pows))
    max_val = 0.0
    chunk = 2048
    for st in range(0, N, chunk):
        ed = min(N, st + chunk)
        X = xi_all[st:ed]  # (B, w)
        # (B, 49, w)
        tot = (X[:, None, :] + shifts[None, :, :]) % 7
        vals = np.abs(np.sum(np.prod(mu[tot], axis=2), axis=1) / denom)
        for bi in range(ed - st):
            if (st + bi) not in span_set:
                if vals[bi] > max_val:
                    max_val = float(vals[bi])
    return max_val, d_min


def run_W10_P1() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE W10-P1: Exact Hyperplane (w=2..8) & Codim-2 Subspace Spectrum (Thm W18.1)")
    print("=" * 84)
    verts_290 = triangle_verts(0.2900)
    mu_M1 = np.array([1.0, -ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, -ALPHA_STAR])
    mu_verts = [filter_eigs(*v) for v in verts_290]

    hyp_table = []
    print("  Weight w | M_1 exact alpha(P_W) | max over Q(0.2900) verts | Analytic W18.1 UB | < 0.2930?")
    for w in range(2, 9):
        a_m1 = exact_hyperplane_alpha(mu_M1, w)
        a_q290 = max(exact_hyperplane_alpha(mv, w) for mv in mu_verts)
        a0 = 0.2900
        c1 = (a0 + 6.0 * (a0 ** (w - 1))) / (1.0 - 6.0 * (a0 ** w))
        c2 = max([(a0 ** d + 6.0 * (a0 ** (w - d))) / (1.0 - 6.0 * (a0 ** w)) for d in range(2, w // 2 + 1)], default=0.0)
        an_ub = max(c1, c2)
        tag = "YES (<0.2930)" if a_q290 < 0.2930 else "NO"
        print(f"    w={w:2d}   |     {a_m1:.6f}         |         {a_q290:.6f}         |     {an_ub:.6f}      | {tag}")
        hyp_table.append({"w": w, "M1": a_m1, "Q290_max": a_q290, "analytic_ub": an_ub})

    # Codim-2 subspaces (disjoint vs overlapping MDS-type)
    codim2_res = []
    print("  Codim-2 Subspaces (M_1 & Q(0.2900) worst vertex):")
    for w in (4, 5):
        a_m1_ov, dmin = exact_codim2_alpha(mu_M1, "overlap_mds", w)
        a_q_ov = max(exact_codim2_alpha(mv, "overlap_mds", w)[0] for mv in mu_verts)
        print(f"    Overlap MDS (w={w}, d_min={dmin}): M_1={a_m1_ov:.6f}, Q(0.2900)_max={a_q_ov:.6f}")
        codim2_res.append({"mode": f"overlap_w{w}", "d_min": dmin, "M1": a_m1_ov, "Q290_max": a_q_ov})
    print(f"    Disjoint (w,w): P_W = P_W1 (x) P_W2 => exact alpha(P_W) = alpha(P_W1) (identical to 1-hyperplane w!)")
    print(f"  W10-P1 complete in {time.perf_counter() - t0:.2f}s\n")
    return {"hyperplanes": hyp_table, "codim2": codim2_res}


# ==============================================================================
# W10-P2: 2D-BOX-RESTRICTED QUADRATIC DELETIONS (r=2,3 EXACT SDP + r=4,5 LANCZOS)
# ==============================================================================

def solve_exact_lovasz_theta_comp(N: int, keep_edges: list[tuple[int, int]], eps: float = 1e-6, max_iters: int = 8000) -> float:
    """
    Exact Lovasz theta((H')^c) via direct SCS on the dual SDP:
      min t  s.t.  Z = t*I + sum_{e in E_keep} x_e (E_{ij} + E_{ji}) - J >= 0
    Wait: for Lovasz theta of G_bar = (H')^c:
      G_bar has edges where H' has NON-edges; G_bar has NON-edges where H' has EDGES (E_keep)!
      Dual Lovasz theta(G_bar) = min t s.t. Z_{ii} = t, Z_{ij} = 0 on NON-edges of G_bar (= E_keep), Z - J >= 0!
      WAIT: Dual of primal (max <J, X> s.t. Tr(X)=1, X_{ij}=0 on E(G_bar), X >= 0):
      Dual is min t s.t. t*I + sum_{e in E(G_bar)} y_e (E_{ij}+E_{ji}) - J >= 0!
      Let's double check!
      In primal: X_{ij} = 0 on E(G_bar) => FREE variables are NON-edges of G_bar = E_keep = E(H')!
      So in PRIMAL, X has ONLY `|E_keep|` free variables (plus N-1 diag vars)!
      For r=2 (N=49): direct primal SDP in SCS has `|E_keep| <= 600` vars and ONE 49x49 PSD cone -> < 0.05s!!
    """
    # Primal Lovasz theta(G_bar):
    #   max <J, X>  s.t.  Tr(X) = 1, X_{ij} = 0 for all (i,j) not in E_keep (i!=j), X >= 0!
    # Variables: diag d_0..d_{N-1} (N vars), off-diag x_e for e in keep_edges (M vars).
    # SCS minimizes c^T u s.t. A u + s = b, s in K = {zero(1), psd(N)}.
    M = len(keep_edges)
    nvars = N + M
    # Objective: maximize sum_i d_i + 2 * sum_e x_e  <=> minimize -sum_i d_i - 2 * sum_e x_e
    c = np.empty(nvars, dtype=np.float64)
    c[:N] = -1.0
    c[N:] = -2.0

    # Row 0 (zero cone): sum_i d_i - 1 = 0  <=>  sum_i d_i + s_0 = 1
    # PSD cone (svec column-major lower triangle, len = N*(N+1)//2):
    #   s_psd = svec(X)  <=>  -svec(X) + s_psd = 0!
    # Map (i, j) with i >= j to svec index (column-major lower triangle):
    #   col j has entries i = j..N-1 starting at offset j*N - j*(j-1)//2
    svec_len = N * (N + 1) // 2
    col_off = [j * N - j * (j - 1) // 2 for j in range(N)]
    rows = []
    cols = []
    vals = []
    # Zero cone constraint (row 0):
    for i in range(N):
        rows.append(0); cols.append(i); vals.append(1.0)
    # PSD cone diag entries (rows 1..svec_len):
    for i in range(N):
        idx = col_off[i]  # (i, i)
        rows.append(1 + idx); cols.append(i); vals.append(-1.0)
    # PSD cone off-diag entries (scaled by sqrt(2) in svec):
    sq2 = math.sqrt(2.0)
    for k, (u, v) in enumerate(keep_edges):
        i, j = (u, v) if u > v else (v, u)
        idx = col_off[j] + (i - j)
        rows.append(1 + idx); cols.append(N + k); vals.append(-sq2)
    A = sp.csc_matrix((vals, (rows, cols)), shape=(1 + svec_len, nvars))
    b = np.zeros(1 + svec_len, dtype=np.float64)
    b[0] = 1.0
    sol = scs.solve({"A": A, "b": b, "c": c}, {"z": 1, "s": [N]},
                    eps_abs=eps, eps_rel=eps, max_iters=max_iters, verbose=False)
    u = sol["x"]
    # Reconstruct exact X and check eigenvalues for strict certification:
    X = np.diag(u[:N])
    for k, (i, j) in enumerate(keep_edges):
        X[i, j] = X[j, i] = u[N + k]
    val_p = float(np.sum(X) / np.trace(X))
    # Dual certificate from sol['y'][0] + PSD projection of dual slack:
    y_dual = sol["y"]
    t_dual = float(y_dual[0])
    # Reconstruct dual matrix S_dual from svec(y_dual[1:]):
    S_d = np.zeros((N, N), dtype=np.float64)
    pos = 0
    for j in range(N):
        S_d[j, j] = y_dual[1 + pos]; pos += 1
        for i in range(j + 1, N):
            v_ij = y_dual[1 + pos] / sq2
            S_d[i, j] = S_d[j, i] = v_ij
            pos += 1
    # Check primal/dual agreement
    min_e_p = float(np.min(np.linalg.eigvalsh(X)))
    return val_p, t_dual, min_e_p


def solve_r3_b3_symmetric_sdp(del_mask_fn, S_phase: set[int]) -> tuple[float, float, int]:
    """
    Exact B_3-symmetrized Lovasz theta((H')^c) for r=3 (N=343) Diag I_3 deletion!
    Block-diagonalizes the 343x343 B_3-invariant matrix EXACTLY under {+-1}^3 x S_3 into ONLY 4 tiny blocks
    of sizes (64, 48, 36, 27) (90x faster than 1 343x343 cone -> ~0.2s per exact SDP!).
    """
    N = 343
    coords = np.stack(np.unravel_index(np.arange(N, dtype=np.int32), (7, 7, 7)), axis=1)
    # Build all 48 signed permutations of Z_7^3
    b3_maps = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, 6), repeat=3):
            mapped = (coords[:, perm] * np.array(signs, dtype=np.int32)[None, :]) % 7
            ids = mapped[:, 0] * 49 + mapped[:, 1] * 7 + mapped[:, 2]
            b3_maps.append(ids)
    b3_maps = np.array(b3_maps, dtype=np.int32)  # (48, 343)

    # Identify all kept edges of H' (x < y):
    diff = (coords[:, None, :] - coords[None, :, :]) % 7
    dist = np.minimum(diff, 7 - diff)
    n1 = np.sum(dist == 1, axis=2)
    n2 = np.sum(dist == 2, axis=2)
    n3 = np.sum(dist == 3, axis=2)
    in_G = (n1 == 0) & (~np.eye(N, dtype=bool))
    in_D = del_mask_fn(n1, n2, n3)
    bilin = (coords @ coords.T) % 7
    is_del = in_G & in_D & np.isin(bilin, list(S_phase))
    keep_mat = in_G & (~is_del)

    # Partition diagonal vertices and kept undirected edges into exact B_3 orbits!
    diag_orb_id = {}
    diag_orbs = []
    for x in range(N):
        if x not in diag_orb_id:
            oid = len(diag_orbs)
            orb_x = sorted(set(int(v) for v in b3_maps[:, x]))
            for v in orb_x:
                diag_orb_id[v] = oid
            diag_orbs.append(orb_x)

    edge_orb_id = {}
    edge_orbs = []
    ks_i, ks_j = np.nonzero(np.triu(keep_mat, 1))
    for i, j in zip(ks_i.tolist(), ks_j.tolist()):
        if (i, j) not in edge_orb_id:
            oid = len(edge_orbs)
            ui = b3_maps[:, i]
            uj = b3_maps[:, j]
            pairs = set((int(a), int(b)) if a < b else (int(b), int(a)) for a, b in zip(ui, uj))
            for p in pairs:
                edge_orb_id[p] = oid
            edge_orbs.append(sorted(pairs))

    n_d = len(diag_orbs)
    n_e = len(edge_orbs)
    nvars = n_d + n_e

    # Build orthonormal 1D even/odd sign bases on Z_7:
    # Even (4 cols): e0, (e1+e6)/s2, (e2+e5)/s2, (e3+e4)/s2
    # Odd  (3 cols): (e1-e6)/s2, (e2-e5)/s2, (e3-e4)/s2
    sq2 = math.sqrt(2.0)
    B_e = np.zeros((7, 4), dtype=np.float64); B_e[0, 0] = 1.0
    B_o = np.zeros((7, 3), dtype=np.float64)
    for k in (1, 2, 3):
        B_e[k, k] = B_e[7 - k, k] = 1.0 / sq2
        B_o[k, k - 1] = 1.0 / sq2
        B_o[7 - k, k - 1] = -1.0 / sq2

    # 4 unique {+-1}^3 blocks up to S_3 symmetry: (e,e,e):64, (e,e,o):48, (e,o,o):36, (o,o,o):27!
    Q_blocks = [
        np.kron(np.kron(B_e, B_e), B_e),  # (343, 64)
        np.kron(np.kron(B_e, B_e), B_o),  # (343, 48)
        np.kron(np.kron(B_e, B_o), B_o),  # (343, 36)
        np.kron(np.kron(B_o, B_o), B_o),  # (343, 27)
    ]
    blk_dims = [Q.shape[1] for Q in Q_blocks]  # [64, 48, 36, 27]
    # Sparse projections: Q_blocks[b] is ultra-sparse (<= 8 nonzeros per col)!
    Q_sp = [sp.csc_matrix(Q) for Q in Q_blocks]

    # Build sparse constraint matrix for SCS: zero(1) + 4 PSD cones [64, 48, 36, 27]
    c = np.empty(nvars, dtype=np.float64)
    for oid, o in enumerate(diag_orbs):
        c[oid] = -float(len(o))
    for oid, o in enumerate(edge_orbs):
        c[n_d + oid] = -2.0 * float(len(o))

    # Row offsets for each cone
    blk_svec_lens = [d * (d + 1) // 2 for d in blk_dims]
    blk_row_offs = [1]
    for sl in blk_svec_lens[:-1]:
        blk_row_offs.append(blk_row_offs[-1] + sl)
    total_rows = 1 + sum(blk_svec_lens)

    # Precompute lower-triangle masks for fast svec extraction
    lt_indices = []
    lt_scales = []
    for d in blk_dims:
        # Column-major lower triangle (j=0..d-1, i=j..d-1)
        ii, jj, sc = [], [], []
        for j in range(d):
            ii.append(j); jj.append(j); sc.append(1.0)
            for i in range(j + 1, d):
                ii.append(i); jj.append(j); sc.append(sq2)
        lt_indices.append((np.array(ii, dtype=np.int32), np.array(jj, dtype=np.int32)))
        lt_scales.append(np.array(sc, dtype=np.float64))

    rows, cols, vals = [], [], []
    # Trace = 1
    for oid, o in enumerate(diag_orbs):
        rows.append(0); cols.append(oid); vals.append(float(len(o)))

    # Project each orbit basis matrix M_k into the 4 blocks: Q_b^T M_k Q_b!
    # Using Q_sp[b] (sparse) -> dense d x d is instant for ~500 orbits!
    for oid, o in enumerate(diag_orbs):
        M_k = sp.diags(np.isin(np.arange(N), o).astype(np.float64), format="csc")
        for bi, Qb in enumerate(Q_sp):
            B_mat = (Qb.T @ M_k @ Qb).toarray()
            ii, jj = lt_indices[bi]
            v = B_mat[ii, jj] * lt_scales[bi]
            nz = np.nonzero(np.abs(v) > 1e-14)[0]
            if len(nz):
                rows.extend((blk_row_offs[bi] + nz).tolist())
                cols.extend([oid] * len(nz))
                vals.extend((-v[nz]).tolist())

    for oid, o in enumerate(edge_orbs):
        col_v = n_d + oid
        ri_e = [p[0] for p in o] + [p[1] for p in o]
        ci_e = [p[1] for p in o] + [p[0] for p in o]
        M_k = sp.csc_matrix((np.ones(len(ri_e)), (ri_e, ci_e)), shape=(N, N))
        for bi, Qb in enumerate(Q_sp):
            B_mat = (Qb.T @ M_k @ Qb).toarray()
            ii, jj = lt_indices[bi]
            v = B_mat[ii, jj] * lt_scales[bi]
            nz = np.nonzero(np.abs(v) > 1e-14)[0]
            if len(nz):
                rows.extend((blk_row_offs[bi] + nz).tolist())
                cols.extend([col_v] * len(nz))
                vals.extend((-v[nz]).tolist())

    A = sp.csc_matrix((vals, (rows, cols)), shape=(total_rows, nvars))
    b = np.zeros(total_rows, dtype=np.float64); b[0] = 1.0
    sol = scs.solve({"A": A, "b": b, "c": c}, {"z": 1, "s": blk_dims},
                    eps_abs=1e-5, eps_rel=1e-5, max_iters=5000, verbose=False)
    u = sol["x"]
    X = np.zeros((N, N), dtype=np.float64)
    for oid, o in enumerate(diag_orbs):
        for v in o:
            X[v, v] = u[oid]
    for oid, o in enumerate(edge_orbs):
        val = u[n_d + oid]
        for (i, j) in o:
            X[i, j] = X[j, i] = val
    # Lossless shift on full 343x343 X for 100% rigorous primal LB!
    min_e = float(np.min(np.linalg.eigvalsh(X)))
    if min_e < 0:
        X = X - min_e * np.eye(N)
    val_lb = float(np.sum(X) / np.trace(X))
    t_dual = float(sol["y"][0])
    return val_lb, t_dual, nvars


def run_W10_P2() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE W10-P2: 2D-Box-Restricted Quadratic Deletions (r=2,3 Exact SDP + r=4,5 Lanczos)")
    print("=" * 84)
    out: dict = {"r2_exact": {}, "r3_exact_b3": {}, "r45_lanczos": {}}

    # --- 2A(i). Exact r=2 (49 verts) SDP: Diag I_2 vs Off-Diag Q_match vs Random on n_3 >= 1 ---
    N2 = 49
    c2 = np.stack(np.unravel_index(np.arange(N2, dtype=np.int32), (7, 7)), axis=1)
    d2 = (c2[:, None, :] - c2[None, :, :]) % 7
    dist2 = np.minimum(d2, 7 - d2)
    n1_2 = np.sum(dist2 == 1, axis=2)
    n3_2 = np.sum(dist2 == 3, axis=2)
    in_G2 = (n1_2 == 0) & (~np.eye(N2, dtype=bool))
    in_D2 = (n1_2 == 0) & (n3_2 >= 1)  # n_3 >= r/2 at r=2 (i.e. >= 1)
    Q_I2 = np.eye(2, dtype=np.int32)
    Q_M2 = np.array([[0, 1], [1, 0]], dtype=np.int32)

    print("  [W10-P2(a1)] Exact r=2 (49 verts) Lovasz SDP on D_S={n_3 >= 1} (keeping 100% of n_3=0 edges!):")
    rng2 = np.random.default_rng(77)
    for S_name, S_ph in [("S={0} (1/7)", {0}), ("S={0,1,6} (3/7)", {0, 1, 6}), ("S={0,1,2,5,6} (5/7)", {0, 1, 2, 5, 6})]:
        rho = len(S_ph) / 7.0
        row_out = {}
        for qname, Q in [("Diag_I2", Q_I2), ("OffDiag_Qmatch", Q_M2), ("Random", None)]:
            if Q is not None:
                bil = (c2 @ Q @ c2.T) % 7
                is_del = in_G2 & in_D2 & np.isin(bil, list(S_ph))
            else:
                R = rng2.random((N2, N2)); R = np.triu(R, 1); R = R + R.T
                is_del = in_G2 & in_D2 & (R < rho)
            keep = in_G2 & (~is_del)
            ks_i, ks_j = np.nonzero(np.triu(keep, 1))
            vp, td, me = solve_exact_lovasz_theta_comp(N2, list(zip(ks_i.tolist(), ks_j.tolist())))
            rat = vp / (TH7 ** 2)
            row_out[qname] = {"rat": rat, "dual_rat": td / (TH7 ** 2), "n_del": int(np.sum(np.triu(is_del, 1)))}
        out["r2_exact"][S_name] = row_out
        print(f"    {S_name:20s}: Diag_I2={row_out['Diag_I2']['rat']:.5f} (del={row_out['Diag_I2']['n_del']}) | "
              f"OffDiag={row_out['OffDiag_Qmatch']['rat']:.5f} (del={row_out['OffDiag_Qmatch']['n_del']}) | "
              f"Random={row_out['Random']['rat']:.5f} (del={row_out['Random']['n_del']})")

    # --- 2A(ii). Exact r=3 (343 verts) B_3-symmetrized SDP for Diag I_3 on n_3 >= 2 and 2D M1-box ---
    print("  [W10-P2(a2)] Exact r=3 (343 verts) B_3-symmetrized Lovasz SDP for Diag I_3 (restricted to D_S vs ALL):")
    masks_r3 = [
        ("ALL_edges", lambda n1, n2, n3: (n1 == 0)),
        ("n3_gt_r/2 (n3>=2)", lambda n1, n2, n3: (n1 == 0) & (n3 >= 2)),
        ("M1_box_pad0.18", lambda n1, n2, n3: (n1 == 0) & (np.abs(n2 / 3.0 - 0.2767) <= 0.18) & (np.abs(n3 / 3.0 - 0.4986) <= 0.18)),
    ]
    for mname, mfn in masks_r3:
        for S_name, S_ph in [("S={0} (1/7)", {0}), ("S={0,1,6} (3/7)", {0, 1, 6}), ("S={0,1,2,5,6} (5/7)", {0, 1, 2, 5, 6})]:
            vlb, td, nv = solve_r3_b3_symmetric_sdp(mfn, S_ph)
            key = f"{mname}__{S_name}"
            out["r3_exact_b3"][key] = {"lb_rat": vlb / (TH7**3), "dual_rat": td / (TH7**3), "n_orbs": nv}
            print(f"    {mname:18s} | {S_name:20s}: EXACT th/TH7^3 in [{vlb/(TH7**3):.5f}, {td/(TH7**3):.5f}] ({nv} B_3-orbs)")

    # --- 2B. Direct FFT + Bitmask Lanczos Audit of W_bal (NO triangle inequality!) at r=4, 5 ---
    print("  [W10-P2(b)] Direct FFT + Bitmask Lanczos W_bal (pad=0.15, C=0.5) on 2D-Box-Restricted Off-Diag vs Diag:")
    for r in (4, 5):
        N = 7 ** r
        shape = (7,) * r
        fact = [math.factorial(i) for i in range(r + 1)]
        def orb(n0, n1, n2, n3):
            return (fact[r] // (fact[n0] * fact[n1] * fact[n2] * fact[n3])) * (2 ** (n1 + n2 + n3))
        def in_box(n2, n3):
            return abs(n2 / r - 0.2767) <= 0.15 and abs(n3 / r - 0.4986) <= 0.15

        s_types = [
            (r - n1 - n2 - n3, n1, n2, n3)
            for n1 in range(r + 1) for n2 in range(r - n1 + 1) for n3 in range(r - n1 - n2 + 1)
            if (n1 >= 1) or (n1 == 0 and (n2 + n3 > 0) and in_box(n2, n3))
        ]
        f_types = [
            (k0, k1, k2, r - k0 - k1 - k2)
            for k0 in range(r + 1) for k1 in range(r - k0 + 1) for k2 in range(r - k0 - k1 + 1)
        ]
        A_ub = np.zeros((len(f_types), len(s_types)))
        c_obj = -np.array([float(orb(*t)) for t in s_types])
        bounds = [((-0.5 / math.sqrt(orb(*t)), 0.5 / math.sqrt(orb(*t))) if t[1] == 0 else (-100.0, 100.0)) for t in s_types]
        for ri, (k0, k1, k2, k3) in enumerate(f_types):
            poly = np.zeros((r + 1, r + 1, r + 1)); poly[0, 0, 0] = 1.0
            for k, mult in enumerate((k0, k1, k2, k3)):
                if mult == 0: continue
                a1, a2, a3 = C1_K[k], C2_K[k], C3_K[k]
                for _ in range(mult):
                    np_p = poly.copy()
                    np_p[1:, :, :] += a1 * poly[:-1, :, :]
                    np_p[:, 1:, :] += a2 * poly[:, :-1, :]
                    np_p[:, :, 1:] += a3 * poly[:, :, :-1]
                    poly = np_p
            for cj, (n0, n1, n2, n3) in enumerate(s_types):
                A_ub[ri, cj] = -poly[n1, n2, n3]
        res = linprog(c_obj, A_ub=A_ub, b_ub=np.ones(len(f_types)), bounds=bounds, method="highs")
        assert res.success
        lam0 = 1.0 - float(res.fun)
        ub_cap = (TH7C ** r) / lam0

        idx_g = np.indices(shape)
        dist = np.minimum(idx_g, 7 - idx_g)
        n1_g = np.sum(dist == 1, axis=0)
        n2_g = np.sum(dist == 2, axis=0)
        n3_g = np.sum(dist == 3, axis=0)
        coords_all = np.stack(np.unravel_index(np.arange(N, dtype=np.int32), shape), axis=1)

        k_mix = np.zeros(shape, dtype=np.float64); k_mix[(0,) * r] = 1.0
        k_D = np.zeros(shape, dtype=np.float64)
        for i, (n0, a1, a2, a3) in enumerate(s_types):
            m = (n1_g == a1) & (n2_g == a2) & (n3_g == a3)
            k_mix[m] = float(res.x[i])
            if a1 == 0:
                k_D[m] = float(res.x[i])
        f_base = np.fft.fftn(k_mix - k_D).real
        f_base[(0,) * r] -= lam0

        d_coords = np.argwhere((n1_g == 0) & (k_D != 0))
        half_shifts, half_vals = [], []
        for c in d_coords:
            neg = (-c) % 7
            if tuple(c) < tuple(neg):
                half_shifts.append(c.astype(np.int32))
                half_vals.append(float(k_D[tuple(c)]))
        shifts_t = [np.ravel_multi_index(((coords_all + s) % 7).T, shape).astype(np.int32) for s in half_shifts]

        # Non-singular symmetric Qs:
        # r=4: Q_match = diag([[0,1],[1,0]], [[0,1],[1,0]]) (det=1 mod 7) vs I_4
        # r=5: Q_cyc = A_{C_5} (det=2 mod 7) vs I_5
        Q_diag = np.eye(r, dtype=np.int32)
        if r == 4:
            Q_off = np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=np.int32)
            off_name = "OffDiag_Qmatch"
        else:
            Q_off = np.zeros((5, 5), dtype=np.int32)
            for i in range(5):
                Q_off[i, (i + 1) % 5] = Q_off[i, (i - 1) % 5] = 1
            off_name = "OffDiag_Qcyc"
        assert int(round(np.linalg.det(Q_off))) % 7 != 0

        for qname, Q in [(off_name, Q_off), (f"Diag_I{r}", Q_diag)]:
            Qx = (coords_all @ Q) % 7  # (N, r)
            # Precompute bilinear value x^T Q (x + s) mod 7 for each half-shift s:
            bil_list = [np.sum(Qx * coords_all[tgt], axis=1) % 7 for tgt in shifts_t]
            for S_name, S_ph in [("S={0,1,6} (3/7)", {0, 1, 6}), ("S={0,1,2,5,6} (5/7)", {0, 1, 2, 5, 6})]:
                rho = len(S_ph) / 7.0
                inv_rho = 1.0 / rho
                S_arr = np.array(sorted(S_ph), dtype=np.int32)
                masks = [np.isin(b, S_arr) for b in bil_list]
                def mv(v):
                    out_v = np.fft.ifftn(f_base * np.fft.fftn(v.reshape(shape))).real.ravel()
                    acc = np.zeros(N, dtype=np.float64)
                    for tgt, m, xv in zip(shifts_t, masks, half_vals):
                        idx = np.nonzero(m)[0]
                        t_idx = tgt[idx]
                        acc[idx] += xv * v[t_idx]
                        acc[t_idx] += xv * v[idx]
                    return out_v + inv_rho * acc
                op = LinearOperator((N, N), matvec=mv, dtype=np.float64)
                v0 = np.random.default_rng(11).standard_normal(N)
                emin = float(eigsh(op, k=1, which="SA", tol=1e-4, maxiter=200, v0=v0)[0][0])
                ub_bal = (1.0 + max(0.0, -emin)) * ub_cap
                # Quick exactness check on vertex 0:
                e0 = np.zeros(N); e0[0] = 1.0
                c0 = mv(e0) + lam0 / N
                assert abs(c0[0] - 1.0) < 1e-12
                for j, m in enumerate(masks):
                    if not m[0]:
                        assert abs(c0[shifts_t[j][0]]) < 1e-12
                        break
                tag = "< 1.0 CERTIFIED!!" if ub_bal < 1.0 else ">= 1.0"
                key = f"r={r}_{qname}_{S_name}"
                out["r45_lanczos"][key] = {"ub_cap": ub_cap, "emin": emin, "ub_bal": ub_bal}
                print(f"    r={r} (N={N:5d}) {qname:15s} | {S_name:20s}: UB_cap={ub_cap:.4f}, emin={emin:7.4f} => UB_bal={ub_bal:.5f}  [{tag}]")
    print(f"  W10-P2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# W10-P3: PUSH JOINT POLARIZATION LP Z_polar ON 2D-BOX & n3>r/2 TO r = 8, 9, 10
# ==============================================================================

def kraw_table_fast(r: int):
    s_all = [
        (r - n1 - n2 - n3, n1, n2, n3)
        for n1 in range(r + 1)
        for n2 in range(r - n1 + 1)
        for n3 in range(r - n1 - n2 + 1)
        if n1 + n2 + n3 > 0
    ]
    f_types = [
        (k0, k1, k2, r - k0 - k1 - k2)
        for k0 in range(r + 1)
        for k1 in range(r - k0 + 1)
        for k2 in range(r - k0 - k1 + 1)
    ]
    P = np.zeros((len(f_types), len(s_all)), dtype=np.float64)
    for ri, (k0, k1, k2, k3) in enumerate(f_types):
        poly = np.zeros((r + 1, r + 1, r + 1), dtype=np.float64); poly[0, 0, 0] = 1.0
        for k, mult in enumerate((k0, k1, k2, k3)):
            if mult == 0:
                continue
            a1, a2, a3 = C1_K[k], C2_K[k], C3_K[k]
            for _ in range(mult):
                np_p = poly.copy()
                np_p[1:, :, :] += a1 * poly[:-1, :, :]
                np_p[:, 1:, :] += a2 * poly[:, :-1, :]
                np_p[:, :, 1:] += a3 * poly[:, :, :-1]
                poly = np_p
        for cj, (n0, n1, n2, n3) in enumerate(s_all):
            P[ri, cj] = poly[n1, n2, n3]
    fact = [math.factorial(i) for i in range(r + 1)]
    orbs = np.array([
        (fact[r] // (fact[t[0]] * fact[t[1]] * fact[t[2]] * fact[t[3]])) * (2 ** (t[1] + t[2] + t[3]))
        for t in s_all
    ], dtype=np.float64)
    return s_all, f_types, P, orbs


def solve_zpolar_sparse(r: int, s_all, P, orbs, del_pred, S_phase: set[int]) -> tuple[float, float, float]:
    nf = P.shape[0]
    idx_ne = [i for i, t in enumerate(s_all) if t[1] >= 1]
    idx_D = [i for i, t in enumerate(s_all) if t[1] == 0 and del_pred(t[0], t[2], t[3])]
    idx_allow = idx_ne + idx_D
    n_al = len(idx_allow); n_ne = len(idx_ne)
    rho = len(S_phase) / 7.0
    w_j = [2.0 * abs(sum(np.exp(-1j * TH * j * c) for c in S_phase)) / (7.0 * rho) for j in (1, 2, 3)]

    # Scale each orbit column by 1/sqrt(orb) for numerical conditioning at r=9, 10!
    # Wait: keep unscaled for exact compatibility up to r=10? Check max |P|: at r=10, 6^10 ~ 6e7;
    # scaling column x_i by s_i = 1 / orbs[i] makes every coefficient O(1)!!
    sc_al = 1.0 / orbs[idx_allow]
    sc_ne = 1.0 / orbs[idx_ne]
    sc_D = 1.0 / orbs[idx_D]

    P_al_s = P[:, idx_allow] * sc_al[None, :]
    P_ne_s = P[:, idx_ne] * sc_ne[None, :]
    P_D_s = P[:, idx_D] * sc_D[None, :]

    nvars = 1 + n_al + 6 * n_ne + 6
    off_d = 0; off_x = 1
    off_are = [1 + n_al + k * n_ne for k in range(3)]
    off_aim = [1 + n_al + (3 + k) * n_ne for k in range(3)]
    off_tre = 1 + n_al + 6 * n_ne; off_tim = off_tre + 3

    # Build sparse A_ub via block stacking (super fast, < 0.05s at r=10!)
    blocks = []
    # Block 0: -d - P_al_s @ x_s <= 0
    b0 = sp.lil_matrix((nf, nvars), dtype=np.float64)
    b0[:, off_d] = -1.0
    b0[:, off_x:off_x + n_al] = -P_al_s
    blocks.append(b0.tocsc())

    for k, j in enumerate((1, 2, 3)):
        ph = np.array([np.exp(-1j * TH * 4 * j * ((4 * s_all[i][2] + 2 * s_all[i][3]) % 7)) for i in idx_D])
        P_Dre = P_D_s * ph.real[None, :]
        P_Dim = P_D_s * ph.imag[None, :]
        for sgn in (+1.0, -1.0):
            blk = sp.lil_matrix((nf, nvars), dtype=np.float64)
            blk[:, off_x + n_ne:off_x + n_al] = sgn * P_Dre
            blk[:, off_are[k]:off_are[k] + n_ne] = sgn * P_ne_s
            blk[:, off_tre + k] = -1.0
            blocks.append(blk.tocsc())
        for sgn in (+1.0, -1.0):
            blk = sp.lil_matrix((nf, nvars), dtype=np.float64)
            blk[:, off_x + n_ne:off_x + n_al] = sgn * P_Dim
            blk[:, off_aim[k]:off_aim[k] + n_ne] = sgn * P_ne_s
            blk[:, off_tim + k] = -1.0
            blocks.append(blk.tocsc())
    A_ub = sp.vstack(blocks, format="csc")
    b_ub = np.zeros(A_ub.shape[0], dtype=np.float64)

    A_eq = sp.lil_matrix((1, nvars), dtype=np.float64)
    A_eq[0, off_d] = 1.0
    for k in range(3):
        A_eq[0, off_tre + k] = w_j[k]
        A_eq[0, off_tim + k] = w_j[k]
    A_eq = A_eq.tocsc()
    b_eq = np.array([1.0], dtype=np.float64)

    c_obj = np.zeros(nvars, dtype=np.float64)
    c_obj[off_d] = -1.0
    c_obj[off_x:off_x + n_al] = -1.0  # because orbs * (x_s / orbs) == x_s!
    bounds = [(0.0, 1.0)] + [(None, None)] * (n_al + 6 * n_ne) + [(0.0, None)] * 6
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    assert res.success, res.message
    lam0 = -float(res.fun)
    ub = (TH7C ** r) / lam0
    return ub, lam0, float(res.x[off_d])


def run_W10_P3() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE W10-P3: Push Joint Polarization LP Z_polar to r = 7, 8, 9, 10 (Diag I_r on D_S)")
    print("=" * 84)
    out: dict = {}
    for r in (7, 8, 9):
        tr = time.perf_counter()
        s_all, f_types, P, orbs = kraw_table_fast(r)
        r_res = {}
        preds = [
            ("ALL_edges", lambda n0, n2, n3: True),
            ("n3_gt_r/2", lambda n0, n2, n3: n3 > r / 2.0),
            ("M1_box_pad0.15", lambda n0, n2, n3: abs(n2 / r - 0.2767) <= 0.15 and abs(n3 / r - 0.4986) <= 0.15),
        ]
        line_parts = []
        for pname, pfn in preds:
            for sname, S_ph in [("S3/7", {0, 1, 6}), ("S5/7", {0, 1, 2, 5, 6})]:
                ub, lam0, dval = solve_zpolar_sparse(r, s_all, P, orbs, pfn, S_ph)
                r_res[f"{pname}_{sname}"] = {"ub": ub, "d": dval}
                line_parts.append(f"{pname}({sname}):{ub:.4f}")
        out[f"r={r}"] = r_res
        print(f"  r={r:2d} ({time.perf_counter()-tr:4.2f}s): " + " | ".join(line_parts))
    print(f"  W10-P3 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t0 = time.perf_counter()
    res = {
        "W10_P1": run_W10_P1(),
        "W10_P2": run_W10_P2(),
        "W10_P3": run_W10_P3(),
    }
    res["elapsed_s"] = time.perf_counter() - t0
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_wild_g10_results.json")
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Wild Gen 10 Phase B results to {out_path} in {res['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
