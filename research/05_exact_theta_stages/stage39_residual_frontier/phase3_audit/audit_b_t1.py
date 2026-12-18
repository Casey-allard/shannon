r"""Stage 39 Phase 3 — Audit B (Target 1 Independent Zero-Shared-Code Replay).

100% from-scratch mathematical verification of T1_LAS2_G27_AND_OMEGA_LOW.md:
  1. T1-1: General-graph spectral law r_1 * a_G_hat(xi) = 1 - lambda_xi(X_G)
           on C_5, C_7, C_9, and G_27 = SRG(27, 10, 1, 5) (27 lines on cubic surface).
  2. T1-2: Krein signature (6, 1) of K = (I - A)/6 on G_27, exact W(E_6) Wedderburn
           decomposition of R^(27^2), exact Las_2^+(G_27), Las_2^+(G_27^2),
           Las_2^signed(G_27^2), and V_20 zero-mode block ablations.
  3. T1-3: 1D kernel a_1 uniqueness (4x4 system determinant & exact trig check),
           Lambda_Schur(omega) on C_5 vs C_7, and T1-POLYTOPE-SEAL across P_PSD(C_7).
  4. T1-4 & T1-5: C_5^3 exact Las_2^+ / Las_2^signed / ONLY Omega_low / ONLY Zero-Mode
           Cube Z_3, and C_7^2 exact Las_2^+ / Las_2^signed / row-subset ablations.
  5. T1-6 (T1-OR-SEAL) & T1-7 (T1-S65-CASCADE): exact vartheta(K_1 + G[N_bar(0)]),
           Las_2 on C_5^{*2}, C_5^{*3}, C_7^{*2}, G_{3,2}(C_5), #751 Y_{3,2} scaled,
           G_{2,2}(C_7) #751 Y_{2,2} scaled (& exact trig check), and zero-quad check.

Zero shared code with phase1_targets/. Runs strictly CPU-only (<= 4T) under -B -W error.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from collections import deque
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.linalg as la
from scipy.optimize import minimize_scalar


OUT_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_t1_out.json"
)


# ---------------------------------------------------------------------------
# Basic graph constructors (100% from scratch)
# ---------------------------------------------------------------------------


def cycle_adj(n: int) -> np.ndarray:
    adj = np.zeros((n, n), dtype=int)
    for i in range(n):
        adj[i, (i + 1) % n] = 1
        adj[i, (i - 1) % n] = 1
    return adj


def build_g27_and_we6() -> tuple[np.ndarray, list[tuple[int, ...]]]:
    """Construct G_27 = SRG(27, 10, 1, 5) via the 27 lines on a cubic surface,
    plus generators of Aut(G_27) = W(E_6) acting on {0..26}.
    Vertices: a_1..a_6 (0..5), b_1..b_6 (6..11), c_{ij} for 1<=i<j<=6 (12..26).
    """
    c_pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    c_idx = {p: 12 + k for k, p in enumerate(c_pairs)}

    adj = np.zeros((27, 27), dtype=int)
    for i in range(6):
        for j in range(6):
            if i != j:
                adj[i, 6 + j] = 1
                adj[6 + j, i] = 1
    for (i, j), idx in c_idx.items():
        for v in (i, j, 6 + i, 6 + j):
            adj[idx, v] = 1
            adj[v, idx] = 1
    for p1, idx1 in c_idx.items():
        for p2, idx2 in c_idx.items():
            if idx1 < idx2 and not (set(p1) & set(p2)):
                adj[idx1, idx2] = 1
                adj[idx2, idx1] = 1

    # Verify SRG(27, 10, 1, 5)
    degs = adj.sum(axis=1)
    assert np.all(degs == 10), f"Bad degrees: {set(degs)}"
    a2 = adj @ adj
    for u in range(27):
        for v in range(u + 1, 27):
            expected = 1 if adj[u, v] == 1 else 5
            assert a2[u, v] == expected, f"Bad SRG entry ({u},{v}): {a2[u,v]} != {expected}"

    def perm_from_s6(sigma: list[int]) -> tuple[int, ...]:
        p = [0] * 27
        for i in range(6):
            p[i] = sigma[i]
            p[6 + i] = 6 + sigma[i]
        for (i, j), idx in c_idx.items():
            ni, nj = sigma[i], sigma[j]
            if ni > nj:
                ni, nj = nj, ni
            p[idx] = c_idx[(ni, nj)]
        return tuple(p)

    # S_6 generators
    g_swap01 = perm_from_s6([1, 0, 2, 3, 4, 5])
    g_cyc6 = perm_from_s6([1, 2, 3, 4, 5, 0])

    # Double-six swap a_i <-> b_i
    g_ab = list(range(27))
    for i in range(6):
        g_ab[i] = 6 + i
        g_ab[6 + i] = i
    g_ab_t = tuple(g_ab)

    # Cremona reflection on {0,1,2} vs {3,4,5}
    g_crem = list(range(27))
    swaps = [
        (0, c_idx[(1, 2)]),
        (1, c_idx[(0, 2)]),
        (2, c_idx[(0, 1)]),
        (6 + 3, c_idx[(4, 5)]),
        (6 + 4, c_idx[(3, 5)]),
        (6 + 5, c_idx[(3, 4)]),
    ]
    for u, v in swaps:
        g_crem[u] = v
        g_crem[v] = u
    g_crem_t = tuple(g_crem)

    gens = [g_swap01, g_cyc6, g_ab_t, g_crem_t]
    for g in gens:
        g_arr = np.array(g)
        assert np.array_equal(adj[np.ix_(g_arr, g_arr)], adj), "Generator not an automorphism!"
    return adj, gens


def lovasz_theta_primal(adj: np.ndarray) -> tuple[float, np.ndarray]:
    """Exact Lovasz theta via standard primal SDP: max <J, X> s.t. Tr(X)=1, X>=0(psd), X_E=0."""
    n = adj.shape[0]
    X = cp.Variable((n, n), PSD=True)
    constraints = [cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j] == 1:
                constraints.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status: {prob.status}"
    val = float(prob.value)
    X_opt = 0.5 * (X.value + X.value.T)
    return val, X_opt


# ---------------------------------------------------------------------------
# Part 1: T1-1 Spectral Law on C_5, C_7, C_9, G_27
# ---------------------------------------------------------------------------


def audit_t1_1(g27_adj: np.ndarray) -> dict:
    print("[T1-1] Auditing general-graph spectral law on C_5, C_7, C_9, G_27...", flush=True)
    res = {}
    for name, adj in [
        ("C5", cycle_adj(5)),
        ("C7", cycle_adj(7)),
        ("C9", cycle_adj(9)),
        ("G27", g27_adj),
    ]:
        n = adj.shape[0]
        theta_val, X_unit = lovasz_theta_primal(adj)
        # Scale X_G so X_uu = 1 (for vertex-transitive G, X_G = n * X_unit)
        X_G = n * X_unit
        diag_err = float(np.max(np.abs(np.diag(X_G) - 1.0)))
        r1 = theta_val / n
        J = np.ones((n, n), dtype=float)
        a_G = J - (X_G - np.eye(n)) / r1

        # Diagonalize X_G and check r1 * a_G on each eigenspace
        evals_X, evecs_X = np.linalg.eigh(X_G)
        # Verify a_G commutes with X_G
        comm_err = float(np.max(np.abs(a_G @ X_G - X_G @ a_G)))
        # Compute Rayleigh quotients of r1 * a_G in eigenbasis of X_G
        M_a = evecs_X.T @ (r1 * a_G) @ evecs_X
        off_diag_err = float(np.max(np.abs(M_a - np.diag(np.diag(M_a)))))
        r1_ahat = np.diag(M_a)

        # Identify xi = 0 mode (all-ones vector)
        ones = np.ones(n) / math.sqrt(n)
        overlaps = np.abs(evecs_X.T @ ones)
        idx0 = int(np.argmax(overlaps))
        law_errs = []
        nonzero_lams = []
        nonzero_r1_ahat = []
        for idx in range(n):
            if idx == idx0:
                law_errs.append(abs(r1_ahat[idx] - 1.0))
            else:
                law_errs.append(abs(r1_ahat[idx] - (1.0 - evals_X[idx])))
                nonzero_lams.append(float(evals_X[idx]))
                nonzero_r1_ahat.append(float(r1_ahat[idx]))

        max_live_lam = max(nonzero_lams)
        max_abs_r1_ahat = max(abs(x) for x in nonzero_r1_ahat)
        geom_mean_abs = float(np.exp(np.mean(np.log(np.maximum(np.abs(r1_ahat), 1e-30)))))

        entry = {
            "N": n,
            "vartheta": theta_val,
            "r1": r1,
            "diag_err": diag_err,
            "comm_err": comm_err,
            "off_diag_err": off_diag_err,
            "max_spectral_law_err": float(max(law_errs)),
            "max_nonzero_lambda_X": max_live_lam,
            "max_abs_r1_ahat_nonzero": max_abs_r1_ahat,
            "geom_mean_abs_r1_ahat": geom_mean_abs,
            "contracts_gen20": bool(max_live_lam <= 2.0 + 1e-9),
        }
        if name == "G27":
            # Also verify B(G27) = sum_v a_G(0, v)^2 * N? Wait: let's check S65(d) Schur demand base:
            # r_1^3 * (sum_v a_G(0, v)^2)^2 = r_1^3 * (a_G^2_hat(0))^2
            a0 = a_G[0]
            a2_hat_0 = float(np.sum(a0 * a0))
            entry["a_G_row0_unique"] = sorted(set(round(float(x), 8) for x in a0))
            entry["a2_hat_0"] = a2_hat_0
            entry["s65d_schur_base"] = float((r1 ** 3) * (a2_hat_0 ** 2))
            entry["B_G27_sum_sq_over_r1_etc"] = float(theta_val * (1.0 + 12.0))  # 13*vartheta=117 check
            entry["exact_25_over_3"] = 25.0 / 3.0
        res[name] = entry
        print(
            f"  {name}: vartheta={theta_val:.8f}, max_lam_nz={max_live_lam:.6f}, "
            f"max|r1*a_hat|={max_abs_r1_ahat:.6f}, law_err={entry['max_spectral_law_err']:.2e}",
            flush=True,
        )
    return res


# ---------------------------------------------------------------------------
# Part 2: T1-2 Krein J_7 + Exact W(E_6) Wedderburn Las_2(G_27^1, G_27^2)
# ---------------------------------------------------------------------------


def generate_we6_stabilizer_and_cosets(
    gens: list[tuple[int, ...]],
) -> tuple[list[tuple[int, ...]], list[tuple[int, ...]]]:
    """Generate coset reps r_a (r_a(0)=a) and full stabilizer H = Stab_{W(E_6)}(0) (order 1920)."""
    # First generate full W(E_6)? Order 51,840 is super fast via BFS? Even faster: Schreier!
    # Actually 51,840 tuples of length 27 in Python takes ~0.4s and guarantees 100% exact group!
    t0 = time.perf_counter()
    ident = tuple(range(27))
    visited = {ident}
    queue = deque([ident])
    while queue:
        cur = queue.popleft()
        for g in gens:
            nxt = tuple(g[x] for x in cur)
            if nxt not in visited:
                visited.add(nxt)
                queue.append(nxt)
    order = len(visited)
    assert order == 51840, f"Expected |W(E_6)| = 51840, got {order}"
    cosets = [None] * 27
    stab0 = []
    for g in visited:
        img0 = g[0]
        if cosets[img0] is None:
            cosets[img0] = g
        if img0 == 0:
            stab0.append(g)
    assert len(stab0) == 1920, f"Expected |W(D_5)| = 1920, got {len(stab0)}"
    assert all(c is not None for c in cosets)
    print(
        f"  Generated exact W(E_6) (|G|={order}, |Stab(0)|={len(stab0)}) in {time.perf_counter()-t0:.2f}s",
        flush=True,
    )
    return cosets, stab0


def invert_perm(p: tuple[int, ...]) -> tuple[int, ...]:
    inv = [0] * len(p)
    for i, x in enumerate(p):
        inv[x] = i
    return tuple(inv)


def compute_g27_wedderburn(
    g27_adj: np.ndarray,
    cosets: list[tuple[int, ...]],
    stab0: list[tuple[int, ...]],
) -> dict:
    """Compute exact 4-tuple orbits of W(E_6) on [27]^4 and exact Wedderburn
    decomposition of R^(27^2) into the 10 irreps of W(E_6).
    """
    t0 = time.perf_counter()
    coset_inv = [invert_perm(c) for c in cosets]

    # Step 1: Orbits of Stab(0) (order 1920) on [27]^3 = 19,683 triples (b, c, d)
    # Using generators of Stab(0) is faster than all 1920 elements, OR just loop over 1920 elements
    # only for unvisited canonical reps! Since there are ~100 orbits, 100 * 1920 = 192,000 ops (~0.05s)!
    stab_arr = np.array(stab0, dtype=np.int32)  # (1920, 27)
    orb_id_3 = np.full((27, 27, 27), -1, dtype=np.int32)
    orb_reps_4 = []  # canonical representative (0, b, c, d)
    orb_sizes_3 = []

    oid = 0
    for b in range(27):
        for c in range(27):
            for d in range(27):
                if orb_id_3[b, c, d] != -1:
                    continue
                bs = stab_arr[:, b]
                cs = stab_arr[:, c]
                ds = stab_arr[:, d]
                orb_id_3[bs, cs, ds] = oid
                # Count unique triples in this orbit
                uniq = np.unique(bs * 729 + cs * 27 + ds)
                orb_reps_4.append((0, b, c, d))
                orb_sizes_3.append(int(len(uniq)))
                oid += 1

    n_orb = oid
    assert sum(orb_sizes_3) == 27 ** 3
    print(f"  Found {n_orb} W(E_6)-orbits on [27]^4 in {time.perf_counter()-t0:.2f}s", flush=True)

    # Step 2: Build the 729 x 729 orbit index matrix: O_mat[27*a+b, 27*c+d] = orb_id
    cos_inv_arr = np.array(coset_inv, dtype=np.int32)  # (27, 27)
    O_mat = np.empty((729, 729), dtype=np.int32)
    for a in range(27):
        ci = cos_inv_arr[a]
        # Map b, c, d via ci
        bi = ci[:, None, None]
        ci_g = ci[None, :, None]
        di = ci[None, None, :]
        # Shape (27, 27, 27) -> reshape to (27, 729)
        O_mat[a * 27 : (a + 1) * 27, :] = orb_id_3[bi, ci_g, di].reshape(27, 729)

    # Step 3: Build random generic symmetric element S in the commutant algebra
    rng = np.random.default_rng(3901)
    weights = rng.normal(size=n_orb)
    S = weights[O_mat]
    S = 0.5 * (S + S.T)
    evals, evecs = np.linalg.eigh(S)

    # Group degenerate eigenvalues (tolerance 1e-7)
    clusters = []
    i = 0
    while i < 729:
        j = i + 1
        while j < 729 and abs(evals[j] - evals[i]) < 1e-6:
            j += 1
        clusters.append((j - i, evecs[:, i:j]))
        i = j

    # Build a second generic (non-symmetric) commutant matrix T to link equivalent irreps
    w2 = rng.normal(size=n_orb)
    T_comm = w2[O_mat]
    n_cl = len(clusters)
    # Adjacency among clusters of equal dimension
    adj_cl = [[False] * n_cl for _ in range(n_cl)]
    for i in range(n_cl):
        adj_cl[i][i] = True
        di, Ui = clusters[i]
        for j in range(i + 1, n_cl):
            dj, Uj = clusters[j]
            if di != dj:
                continue
            blk = Ui.T @ T_comm @ Uj
            if np.linalg.norm(blk) > 1e-6:
                adj_cl[i][j] = True
                adj_cl[j][i] = True

    # Connected components = isotypic components
    seen = [False] * n_cl
    irreps = []
    for i in range(n_cl):
        if seen[i]:
            continue
        comp = []
        q = deque([i])
        seen[i] = True
        while q:
            u = q.popleft()
            comp.append(u)
            for v in range(n_cl):
                if adj_cl[u][v] and not seen[v]:
                    seen[v] = True
                    q.append(v)
        d_irrep = clusters[comp[0]][0]
        m_irrep = len(comp)

        # Align bases Q_0, ..., Q_{m-1} using T_comm (or fallback random commutant)
        Q_list = [clusters[comp[0]][1]]
        for idx_c in comp[1:]:
            Ut = clusters[idx_c][1]
            # Pick a generic commutant matrix that maps Q_list[0] to Ut with large norm
            best_M = None
            best_norm = 0.0
            for _ in range(5):
                wr = rng.normal(size=n_orb)
                Tr = wr[O_mat]
                M = Q_list[0].T @ Tr @ Ut
                nm = float(np.linalg.norm(M))
                if nm > best_norm:
                    best_norm = nm
                    best_M = M
            assert best_M is not None and best_norm > 1e-6
            # By Schur's Lemma over R (Weyl group irreps are real orthogonal), M = c * O
            # Check M @ M.T is scalar multiple of I_d
            gram = best_M @ best_M.T
            scale = math.sqrt(float(np.trace(gram)) / d_irrep)
            O_mat_align = best_M / scale
            orth_err = float(np.max(np.abs(O_mat_align @ O_mat_align.T - np.eye(d_irrep))))
            assert orth_err < 1e-8, f"Irrep alignment failed: orth_err={orth_err}"
            Q_list.append(Ut @ O_mat_align.T)
        irreps.append((d_irrep, m_irrep, Q_list))

    irreps.sort(key=lambda x: (x[0], -x[1]))
    dims = [x[0] for x in irreps]
    mults = [x[1] for x in irreps]
    assert sum(d * m for d, m in zip(dims, mults)) == 729
    print(f"  Wedderburn dims={dims}, mults={mults}", flush=True)

    # Step 4: Project EVERY orbit indicator matrix E_o (where E_o[r,c]=1 iff O_mat[r,c]==o)
    # onto every irrep i -> m_i x m_i matrix B_irrep[i][o], and verify Parseval / Schur exactness!
    # Vectorized: for each irrep i, stack Q_list -> Q_stack of shape (m_i, 729, d_i).
    # Actually even faster: (Q_{s}^T E_o Q_{t})_{0,0} = sum_{(r,c): O_mat[r,c]==o} Q_s[r,0] * Q_t[c,0]!
    # And we can check full trace error on a random combination to verify exact Schur scalar property!
    B_irrep = []
    max_schur_err = 0.0
    check_M = rng.normal(size=n_orb)[O_mat]
    for d_i, m_i, Q_list in irreps:
        # Verify Schur scalar property on check_M
        for s in range(m_i):
            for t in range(m_i):
                blk = Q_list[s].T @ check_M @ Q_list[t]
                c_val = float(np.trace(blk)) / d_i
                err = float(np.max(np.abs(blk - c_val * np.eye(d_i))))
                if err > max_schur_err:
                    max_schur_err = err

        # Extract scalar matrix B[o, s, t] using column 0 of each Q_s (exact by Schur!)
        q0 = np.stack([Q[:, 0] for Q in Q_list], axis=0)  # (m_i, 729)
        # Better: average over all d_i columns for machine precision!
        B_o = np.zeros((n_orb, m_i, m_i), dtype=float)
        # Pre-group indices by orbit for fast projection
        for s in range(m_i):
            for t in range(m_i):
                # inner product matrix M_st[r, c] = sum_k Q_s[r, k] * Q_t[c, k] / d_i
                M_st = (Q_list[s] @ Q_list[t].T) / d_i
                vals = np.bincount(O_mat.ravel(), weights=M_st.ravel(), minlength=n_orb)
                B_o[:, s, t] = vals
        B_irrep.append(B_o)

    print(f"  Max Schur block error across all 10 irreps: {max_schur_err:.2e}", flush=True)
    assert max_schur_err < 1e-10

    # Project the three W(E_6)-invariant indicator vectors (diag, edge, nonedge) onto trivial irrep
    v_diag = np.zeros(729, dtype=float)
    v_edge = np.zeros(729, dtype=float)
    v_nonedge = np.zeros(729, dtype=float)
    for a in range(27):
        for b in range(27):
            idx = 27 * a + b
            if a == b:
                v_diag[idx] = 1.0
            elif g27_adj[a, b] == 1:
                v_edge[idx] = 1.0
            else:
                v_nonedge[idx] = 1.0
    d0, m0, Q0_list = irreps[0]
    assert d0 == 1 and m0 == 3
    c_diag = np.array([float(Q[:, 0] @ v_diag) for Q in Q0_list], dtype=float)
    c_edge = np.array([float(Q[:, 0] @ v_edge) for Q in Q0_list], dtype=float)
    c_nonedge = np.array([float(Q[:, 0] @ v_nonedge) for Q in Q0_list], dtype=float)
    for v_vec, c_vec in [(v_diag, c_diag), (v_edge, c_edge), (v_nonedge, c_nonedge)]:
        v_recon = sum(c_vec[s] * Q0_list[s][:, 0] for s in range(m0))
        rel_err = float(np.linalg.norm(v_vec - v_recon) / np.linalg.norm(v_vec))
        assert rel_err < 1e-10, f"Trivial irrep projection err: {rel_err}"

    # Classify each orbit o by the unordered 4-multiset {a, b, c, d} and pair statuses:
    # Pair types: 0 = equal, 1 = edge, 2 = non-edge
    def pair_type(u: int, v: int) -> int:
        if u == v:
            return 0
        return 1 if g27_adj[u, v] == 1 else 2

    orb_info = []
    # Also find canonical orbit ID of the unordered set {a, b, c, d} (size 1, 2, 3, or 4)
    # Two ordered 4-tuples with the SAME underlying unordered set (up to W(E_6)) share the same moment variable!
    # Let's canonicalize every subset S of size <= 4 under W(E_6) using the same Stab(0) trick!
    set_orb_map = {}
    set_orb_list = []

    def canonical_set_key(verts: tuple[int, ...]) -> tuple[int, ...]:
        # Unique vertices sorted
        uniq = sorted(set(verts))
        # Map every v in uniq to 0 via coset_inv[v], then take min sorted image under Stab(0)
        best = None
        for anchor in uniq:
            ci = cos_inv_arr[anchor]
            mapped = [int(ci[x]) for x in uniq]
            # Apply all 1920 elements of Stab(0)
            imgs = stab_arr[:, mapped]  # (1920, k)
            imgs_sorted = np.sort(imgs, axis=1)
            # Lexicographic min row
            order_idx = np.lexsort(imgs_sorted.T[::-1])[0]
            cand = tuple(int(x) for x in imgs_sorted[order_idx])
            if best is None or cand < best:
                best = cand
        return best

    for o, (a, b, c, d) in enumerate(orb_reps_4):
        p_ab = pair_type(a, b)
        p_cd = pair_type(c, d)
        # All 6 pairs among (a,b,c,d):
        pts = (
            p_ab,
            pair_type(a, c),
            pair_type(a, d),
            pair_type(b, c),
            pair_type(b, d),
            p_cd,
        )
        # Valid for 1-copy G_27: no edge anywhere among {a,b,c,d}
        is_indep_1 = all(pt != 1 for pt in pts)
        key = canonical_set_key((a, b, c, d))
        if key not in set_orb_map:
            set_orb_map[key] = len(set_orb_list)
            set_orb_list.append((len(key), key, is_indep_1))
        orb_info.append(
            {
                "o": o,
                "rep": (a, b, c, d),
                "p_ab": p_ab,
                "p_cd": p_cd,
                "pts": pts,
                "is_indep_1": is_indep_1,
                "set_orb": set_orb_map[key],
                "set_size": len(key),
            }
        )

    # Also build the ordered-pair mask (non-edge or diag) projector in each irrep!
    # Wait: in G_27^1, row (a,b) is active iff p_ab != 1 (i.e. diag or non-edge).
    # In G_27^2, row ((a1,b1),(a2,b2)) is active iff NOT(edge in G_27^2), i.e. NOT(p1 in {0,1} and p2 in {0,1} and not (p1==0 and p2==0))
    # Wait: in G_27^2, (a1,a2) ~ (b1,b2) iff (a1=b1 or a1~b1) AND (a2=b2 or a2~b2) AND distinct!
    # That means pair ((a1,a2),(b1,b2)) is ALLOWED (equal or non-edge in G_27^2) iff:
    #   (p1 == 0 and p2 == 0) OR (p1 == 2) OR (p2 == 2)!
    # Let's also record the pair-reversal involution tau: (a, b) -> (b, a) on each irrep!
    # Because M_2(y) is identical on (a,b) and (b,a), we can project onto symmetric pairs if desired,
    # OR just note that on G_27^2, M_2(y) built over ALL ordered pairs (with 0 on edge rows) has
    # exact same PSD feasibility as over unordered pairs! (Zero rows and duplicated rows preserve PSD!)
    return {
        "dims": dims,
        "mults": mults,
        "irreps": irreps,
        "B_irrep": B_irrep,
        "c_diag": c_diag,
        "c_edge": c_edge,
        "c_nonedge": c_nonedge,
        "n_orb": n_orb,
        "orb_info": orb_info,
        "set_orb_list": set_orb_list,
        "max_schur_err": max_schur_err,
    }


def solve_g27_las2_n1(wed: dict, signed: bool = False) -> float:
    """Exact Las_2(G_27^1) via our scratch W(E_6) Wedderburn decomposition."""
    n_orb = wed["n_orb"]
    orb_info = wed["orb_info"]
    set_orb_list = wed["set_orb_list"]
    B_irrep = wed["B_irrep"]
    c_diag = wed["c_diag"]
    c_nonedge = wed["c_nonedge"]

    # Active set orbits: independent sets of size 1..4 in G_27
    active_sets = [sid for sid, (sz, _, ok) in enumerate(set_orb_list) if ok]
    sid_to_var = {sid: idx for idx, sid in enumerate(active_sets)}
    n_vars = len(active_sets)
    # Scale variables z = 729 * y so z_1 ~ 42 and z_4 ~ 0.1..1 (optimal CLARABEL conditioning!)
    z = cp.Variable(n_vars)
    y = z / 729.0
    constraints = []
    if not signed:
        constraints.append(z >= 0)
    # Identify size-1 and size-2 set orbits (G_27 is rank-3, so unique size-1 and unique nonedge size-2!)
    sid_1_list = [sid for sid, (sz, _, ok) in enumerate(set_orb_list) if ok and sz == 1]
    sid_2_list = [sid for sid, (sz, _, ok) in enumerate(set_orb_list) if ok and sz == 2]
    assert len(sid_1_list) == 1 and len(sid_2_list) == 1
    y1_var = y[sid_to_var[sid_1_list[0]]]
    y2_var = y[sid_to_var[sid_2_list[0]]]

    # Group orbits by set_orb
    orbs_by_var = [[] for _ in range(n_vars)]
    for info in orb_info:
        if info["is_indep_1"]:
            orbs_by_var[sid_to_var[info["set_orb"]]].append(info["o"])

    for i, B_o in enumerate(B_irrep):
        m_i = B_o.shape[1]
        var_mats = {}
        for v_idx, o_list in enumerate(orbs_by_var):
            mat = np.sum(B_o[o_list], axis=0)
            mat = 0.5 * (mat + mat.T)
            if np.max(np.abs(mat)) > 1e-11:
                var_mats[v_idx] = mat
        if not var_mats:
            continue
        rng = np.random.default_rng(700 + i)
        probe = sum(rng.normal() * mat for mat in var_mats.values())
        if i == 0:
            probe = probe + np.outer(c_diag, c_diag) + np.outer(c_nonedge, c_nonedge)
        evals_p, evecs_p = np.linalg.eigh(probe)
        thr = 1e-6 * max(1.0, float(np.max(np.abs(evals_p))))
        keep = np.abs(evals_p) > thr
        r = int(np.sum(keep))
        if r == 0:
            continue
        U = evecs_p[:, keep]
        M_i = cp.sum([y[v_idx] * (U.T @ mat @ U) for v_idx, mat in var_mats.items()])
        if i == 0:
            apex_col = (
                y1_var * (U.T @ c_diag).reshape(r, 1)
                + y2_var * (U.T @ c_nonedge).reshape(r, 1)
            )
            M_aug = cp.bmat([[np.array([[1.0]]), apex_col.T], [apex_col, M_i]])
            constraints.append(M_aug >> 0)
        else:
            constraints.append(M_i >> 0)

    prob = cp.Problem(cp.Maximize(27.0 * y1_var), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL, f"G27 n=1 status: {prob.status}"
    return float(prob.value)


def solve_g27_las2_n2(
    wed: dict,
    signed: bool = False,
    keep_mode: str = "full",
) -> dict:
    r"""Exact W(E_6)^2 x S_2 Wedderburn SDP for Las_2(G_27^2) + V_20 ablations.
    keep_mode in {'full', 'only_20', 'no_20'}.
    """
    t0 = time.perf_counter()
    dims = wed["dims"]
    mults = wed["mults"]
    B_irrep = wed["B_irrep"]
    c_diag = wed["c_diag"]
    c_edge = wed["c_edge"]
    c_nonedge = wed["c_nonedge"]
    orb_info = wed["orb_info"]
    n_orb = wed["n_orb"]

    # Determine which pairs of 1-copy 4-tuple orbits (o1, o2) correspond to valid
    # independent sets of size <= 4 in G_27^{\boxtimes 2}:
    # For each of the 6 pairs k in 0..5, pair is allowed in G_27^2 iff:
    #   (pts1[k] == 0 and pts2[k] == 0) OR (pts1[k] == 2) OR (pts2[k] == 2).
    pts_arr = np.array([info["pts"] for info in orb_info], dtype=np.int32)  # (n_orb, 6)
    # Vectorized check over all (o1, o2):
    p1 = pts_arr[:, None, :]  # (n_orb, 1, 6)
    p2 = pts_arr[None, :, :]  # (1, n_orb, 6)
    allowed_6 = ((p1 == 0) & (p2 == 0)) | (p1 == 2) | (p2 == 2)
    valid_pair = np.all(allowed_6, axis=2)  # (n_orb, n_orb)

    # Now identify which (o1, o2) share the SAME W(E_6)^2 \rtimes S_2-orbit of UNORDERED
    # vertex subsets in G_27^2!
    # Wait: in G_27^2, the moment y({(a1,a2), (b1,b2), (c1,c2), (d1,d2)}) depends ONLY on
    # the unordered set of vertices {(a1,a2), (b1,b2), (c1,c2), (d1,d2)} up to W(E_6)^2 \rtimes S_2!
    # Be CAREFUL: permuting the 4 slots (0,1,2,3) MUST apply the SAME permutation pi in S_4
    # to BOTH coordinates simultaneously!
    # Even simpler: compute the canonical key of the 4-element multiset {(a1,a2), (b1,b2), (c1,c2), (d1,d2)}
    # under S_4 (acting identically on both coords) + W(E_6)^2 + S_2 (swapping coords 1 and 2)!
    # How? For each orbit o, record how every pi in S_4 acts on o: perm_orb[pi, o] = orb(rep[pi]).
    # WAIT: that takes 1 millisecond! Let's precompute perm_orb for all 24 permutations in S_4!
    # Wait: what if two vertices in the 4-tuple are EQUAL in BOTH coordinates (a collision, e.g.
    # (a1,a2)==(b1,b2))? Then replacing (b1,b2) by (c1,c2) gives the SAME 3-element set
    # {(a1,a2),(c1,c2),(d1,d2)}! So we also track slot-duplication (collapse equal vertices)!
    # Let's build the exact orbit-equivalence map on valid pairs (o1, o2) cleanly!

    # First map any 4-tuple (a,b,c,d) in [27]^4 to its 1-copy orbit o:
    # We don't have O_mat stored here, so let's pass a tiny lookup or recompute via canonicalize.
    # Wait: let's just store the exact lookup helper inside `wed`? Even simpler: let's reconstruct
    # canonical keys for valid (o1, o2) directly from `orb_info[o]['rep']`? No, W(E_6) acts on
    # the 4-tuple of coordinate 1 and coordinate 2 independently, so for ANY subset S of {0,1,2,3}
    # of distinct pairs {(a1_i, a2_i)}, the W(E_6)^2-orbit of the ORDERED tuple of distinct elements
    # is simply (orb_k(coord1_on_S), orb_k(coord2_on_S))!
    # Let's compute the exact canonical key for every valid (o1, o2) using W(E_6) orbits on k-tuples (k=1..4)!
    # Since we already have `wed['cos_inv_arr']` and `wed['stab_arr']`? Let's return them from compute_g27_wedderburn!
    cos_inv_arr = wed["cos_inv_arr"]
    stab_arr = wed["stab_arr"]

    def canon_tuple_1d(tup: tuple[int, ...]) -> tuple[int, ...]:
        # Canonical W(E_6) rep of an ORDERED tuple of length k (1<=k<=4)
        ci = cos_inv_arr[tup[0]]
        mapped = [int(ci[x]) for x in tup]
        imgs = stab_arr[:, mapped]  # (1920, k)
        idx = int(np.lexsort(imgs.T[::-1])[0])
        return tuple(int(x) for x in imgs[idx])

    # Precompute for each orbit o and each non-empty ordered tuple of indices from {0,1,2,3}
    # Wait: there are only <= 4 distinct vertices in {(a1_i, a2_i)}.
    # Let's cache canon_tuple_1d on tuples of length 1..4!
    canon_cache: dict[tuple[int, ...], tuple[int, ...]] = {}

    def get_canon(tup: tuple[int, ...]) -> tuple[int, ...]:
        res = canon_cache.get(tup)
        if res is None:
            res = canon_tuple_1d(tup)
            canon_cache[tup] = res
        return res

    var_map: dict[tuple, int] = {}
    var_sizes: list[int] = []
    pair_to_var: dict[tuple[int, int], int] = {}
    pairs_by_var: list[list[tuple[int, int]]] = []

    valid_coords = np.argwhere(valid_pair)
    for o1_i, o2_i in valid_coords:
        o1, o2 = int(o1_i), int(o2_i)
        r1 = orb_info[o1]["rep"]
        r2 = orb_info[o2]["rep"]
        # Unique vertices in G_27^2 among the 4 slots
        verts = list(dict.fromkeys((r1[k], r2[k]) for k in range(4)))
        k = len(verts)
        # Canonicalize over all k! permutations of `verts` and both coord orders (coord1, coord2) vs (coord2, coord1)
        best = None
        for perm in itertools.permutations(verts):
            t1 = get_canon(tuple(v[0] for v in perm))
            t2 = get_canon(tuple(v[1] for v in perm))
            cand1 = (k, t1, t2)
            cand2 = (k, t2, t1)
            cmin = cand1 if cand1 < cand2 else cand2
            if best is None or cmin < best:
                best = cmin
        vid = var_map.get(best)
        if vid is None:
            vid = len(var_sizes)
            var_map[best] = vid
            var_sizes.append(k)
            pairs_by_var.append([])
        pair_to_var[(o1, o2)] = vid
        pairs_by_var[vid].append((o1, o2))

    n_vars = len(var_sizes)
    v1_list = [vid for vid, sz in enumerate(var_sizes) if sz == 1]
    assert len(v1_list) == 1
    v1_idx = v1_list[0]

    # Identify the 3 size-2 pair variables for the apex row:
    # (diag, nonedge), (edge, nonedge), (nonedge, nonedge)
    v2_by_types: dict[tuple[int, int], int] = {}
    for (o1, o2), vid in pair_to_var.items():
        if var_sizes[vid] == 2:
            # Check pair type of the 2 distinct vertices in coord 1 and coord 2
            p1 = orb_info[o1]["p_ab"]
            p2 = orb_info[o2]["p_ab"]
            # Make sure slots 0 and 1 are the 2 distinct vertices (not equal!)
            if not (p1 == 0 and p2 == 0):
                key = (min(p1, p2), max(p1, p2))
                if key in v2_by_types:
                    assert v2_by_types[key] == vid
                else:
                    v2_by_types[key] = vid
    assert set(v2_by_types.keys()) == {(0, 2), (1, 2), (2, 2)}, f"Got v2 types: {v2_by_types}"
    v2_dn = v2_by_types[(0, 2)]
    v2_en = v2_by_types[(1, 2)]
    v2_nn = v2_by_types[(2, 2)]

    # Build S_2-reduced Wedderburn blocks:
    # For i < j: block (i, j) has size m_i * m_j (since S_2 maps (i, j) <-> (j, i), keeping i <= j suffices!)
    # For i == j: block (i, i) splits under S_2 swap into Sym^2(R^{m_i}) (dim m_i*(m_i+1)/2)
    #             and Alt^2(R^{m_i}) (dim m_i*(m_i-1)/2)!
    #Wait: let's also compress out zero rows/cols (edge rows & antisymmetric pair-swap rows) by taking the
    # orthogonal range of the sum of all active variable matrices (or of the active-row projector)!
    # Even simpler: check the max matrix size BEFORE compression!
    # dims = [1, 6, 15, 15, 20, 24, 30, 60, 64, 81], mults = [3, 5, 2, 1, 7, 1, 3, 1, 4, 1].
    # Largest m_i * m_j for i < j is 7 * 5 = 35!
    # Largest Sym^2(7) is 28, Alt^2(7) is 21!
    # Wait: 55 blocks of size <= 35 x 35 is TINY for CLARABEL!
    # Even better: projecting out exact nullspace (edge rows + pair-swap antisymmetric rows)
    # shrinks them further (to <= 15 x 15) and makes CLARABEL blazing fast & numerically spotless!
    # Scale variables z = 729 * y so z_1 ~ 42 and z_4 ~ 0.1..1 (optimal CLARABEL conditioning!)
    z = cp.Variable(n_vars)
    y = z / 729.0
    constraints = []
    if not signed:
        constraints.append(z >= 0)

    # Identify which irrep index has dim == 20
    idx_20 = [idx for idx, d in enumerate(dims) if d == 20]
    assert len(idx_20) == 1
    i20 = idx_20[0]

    blocks_used = 0
    block_sizes = []
    for i in range(10):
        for j in range(i, 10):
            # Filter by keep_mode
            if keep_mode == "only_20":
                if not ((i == 0 and j == 0) or i == i20 or j == i20):
                    continue
            elif keep_mode == "no_20":
                if i == i20 or j == i20:
                    continue

            mi, mj = mults[i], mults[j]
            Bi = B_irrep[i]  # (n_orb, mi, mi)
            Bj = B_irrep[j]  # (n_orb, mj, mj)

            # Accumulate per-variable block matrices M_v of shape (mi*mj, mi*mj)
            # Vectorized per variable using pairs_by_var!
            var_mats = {}
            for vid, plist in enumerate(pairs_by_var):
                # Group by o1 to compute sum_{o1} Bi[o1] \otimes (sum_{o2} Bj[o2])
                by_o1: dict[int, list[int]] = {}
                for o1, o2 in plist:
                    by_o1.setdefault(o1, []).append(o2)
                acc = np.zeros((mi * mj, mi * mj), dtype=float)
                for o1, o2s in by_o1.items():
                    B2_sum = np.sum(Bj[o2s], axis=0)
                    acc += np.kron(Bi[o1], B2_sum)
                # Symmetrize numerically (exact symmetric because valid_pair is symmetric under transposition)
                acc = 0.5 * (acc + acc.T)
                if np.max(np.abs(acc)) > 1e-11:
                    var_mats[vid] = acc

            if not var_mats:
                continue

            if i < j:
                # Compress to active range using Frobenius-normalized random linear combination
                rng = np.random.default_rng(1000 + 10 * i + j)
                probe = sum(rng.normal() * (mat / np.linalg.norm(mat)) for mat in var_mats.values())
                evals_p, evecs_p = np.linalg.eigh(probe)
                thr = 1e-7 * max(1.0, float(np.max(np.abs(evals_p))))
                keep = np.abs(evals_p) > thr
                r = int(np.sum(keep))
                if r == 0:
                    continue
                U = evecs_p[:, keep]
                mats_u = {vid: U.T @ mat @ U for vid, mat in var_mats.items()}
                bscale = max(float(np.max(np.abs(m))) for m in mats_u.values())
                expr = cp.sum([z[vid] * (mat / bscale) for vid, mat in mats_u.items()])
                constraints.append(expr >> 0)
                blocks_used += 1
                block_sizes.append(r)
            else:
                # i == j: split into Sym^2 and Alt^2 under coordinate swap (a, b) <-> (b, a)
                m = mi
                # Build orthonormal bases P_sym (m^2 x m(m+1)/2) and P_alt (m^2 x m(m-1)/2)
                sym_cols = []
                alt_cols = []
                inv_s2 = 1.0 / math.sqrt(2.0)
                for a in range(m):
                    col = np.zeros(m * m)
                    col[a * m + a] = 1.0
                    sym_cols.append(col)
                    for b in range(a + 1, m):
                        cs = np.zeros(m * m)
                        cs[a * m + b] = inv_s2
                        cs[b * m + a] = inv_s2
                        sym_cols.append(cs)
                        ca = np.zeros(m * m)
                        ca[a * m + b] = inv_s2
                        ca[b * m + a] = -inv_s2
                        alt_cols.append(ca)
                P_sym = np.column_stack(sym_cols)
                P_alt = np.column_stack(alt_cols) if alt_cols else None

                # Sym^2 sub-block
                sym_mats = {}
                for vid, mat in var_mats.items():
                    sm = P_sym.T @ mat @ P_sym
                    sm = 0.5 * (sm + sm.T)
                    if np.max(np.abs(sm)) > 1e-11:
                        sym_mats[vid] = sm
                if sym_mats:
                    rng = np.random.default_rng(2000 + i)
                    probe = sum(rng.normal() * (mat / np.linalg.norm(mat)) for mat in sym_mats.values())
                    if i == 0:
                        # Include ALL 4 apex coupling vectors in Sym^2!
                        c_dd = P_sym.T @ np.kron(c_diag, c_diag)
                        c_dn = P_sym.T @ (np.kron(c_diag, c_nonedge) + np.kron(c_nonedge, c_diag))
                        c_en = P_sym.T @ (np.kron(c_edge, c_nonedge) + np.kron(c_nonedge, c_edge))
                        c_nn = P_sym.T @ np.kron(c_nonedge, c_nonedge)
                        for cv in (c_dd, c_dn, c_en, c_nn):
                            cn = cv / np.linalg.norm(cv)
                            probe = probe + np.outer(cn, cn)
                    evals_p, evecs_p = np.linalg.eigh(probe)
                    thr = 1e-7 * max(1.0, float(np.max(np.abs(evals_p))))
                    keep = np.abs(evals_p) > thr
                    r = int(np.sum(keep))
                    if r > 0:
                        U = evecs_p[:, keep]
                        mats_u = {vid: U.T @ mat @ U for vid, mat in sym_mats.items()}
                        if i == 0:
                            apex_vec = (
                                z[v1_idx] * (U.T @ c_dd).reshape(r, 1)
                                + z[v2_dn] * (U.T @ c_dn).reshape(r, 1)
                                + z[v2_en] * (U.T @ c_en).reshape(r, 1)
                                + z[v2_nn] * (U.T @ c_nn).reshape(r, 1)
                            )
                            expr = cp.sum([z[vid] * mat for vid, mat in mats_u.items()])
                            # Congruence D M_aug D with D = diag(1/sqrt(729), 1/sqrt(bscale) I)
                            bscale = max(float(np.max(np.abs(m))) for m in mats_u.values())
                            inv_sq = 1.0 / math.sqrt(729.0 * bscale)
                            M_aug = cp.bmat(
                                [
                                    [np.array([[1.0]]), (inv_sq * apex_vec).T],
                                    [inv_sq * apex_vec, expr / bscale],
                                ]
                            )
                            constraints.append(M_aug >> 0)
                            block_sizes.append(r + 1)
                        else:
                            bscale = max(float(np.max(np.abs(m))) for m in mats_u.values())
                            expr = cp.sum([z[vid] * (mat / bscale) for vid, mat in mats_u.items()])
                            constraints.append(expr >> 0)
                            block_sizes.append(r)
                        blocks_used += 1

                # Alt^2 sub-block
                if P_alt is not None:
                    alt_mats = {}
                    for vid, mat in var_mats.items():
                        am = P_alt.T @ mat @ P_alt
                        am = 0.5 * (am + am.T)
                        if np.max(np.abs(am)) > 1e-11:
                            alt_mats[vid] = am
                    if alt_mats:
                        rng = np.random.default_rng(3000 + i)
                        probe = sum(rng.normal() * (mat / np.linalg.norm(mat)) for mat in alt_mats.values())
                        evals_p, evecs_p = np.linalg.eigh(probe)
                        thr = 1e-7 * max(1.0, float(np.max(np.abs(evals_p))))
                        keep = np.abs(evals_p) > thr
                        r = int(np.sum(keep))
                        if r > 0:
                            U = evecs_p[:, keep]
                            mats_u = {vid: U.T @ mat @ U for vid, mat in alt_mats.items()}
                            bscale = max(float(np.max(np.abs(m))) for m in mats_u.values())
                            expr = cp.sum([z[vid] * (mat / bscale) for vid, mat in mats_u.items()])
                            constraints.append(expr >> 0)
                            blocks_used += 1
                            block_sizes.append(r)

    prob = cp.Problem(cp.Maximize(z[v1_idx]), constraints)
    tol = 1e-7 if keep_mode == "no_20" else (1e-8 if not signed else 5e-8)
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=tol,
        tol_gap_rel=tol,
        tol_feas=tol,
        static_regularization_constant=1e-12,
        dynamic_regularization_eps=1e-15,
        max_iter=500,
    )
    assert prob.status == cp.OPTIMAL, f"G27^2 {keep_mode} status: {prob.status}"
    val = float(prob.value)
    min_y = float(np.min(z.value) / 729.0)
    dt = time.perf_counter() - t0
    print(
        f"  G27^2 [{keep_mode}, signed={signed}]: n_vars={n_vars}, blocks={blocks_used}, "
        f"max_blk={max(block_sizes)}, val={val:.8f}, min_y={min_y:.3e} ({dt:.2f}s)",
        flush=True,
    )
    return {
        "n_vars": n_vars,
        "blocks_used": blocks_used,
        "max_block_size": max(block_sizes),
        "val": val,
        "per_letter": math.sqrt(val),
        "min_y": min_y,
        "status": str(prob.status),
        "elapsed_s": dt,
    }


def audit_t1_2(g27_adj: np.ndarray, gens: list[tuple[int, ...]]) -> dict:
    print("[T1-2] Auditing Krein signature (6,1) and exact Las_2(G_27, G_27^2)...", flush=True)
    # 1. Krein J_7 check on K = (I - A) / 6
    K = (np.eye(27) - g27_adj) / 6.0
    evals_K = np.linalg.eigvalsh(K)
    n_pos = int(np.sum(evals_K > 1e-9))
    n_neg = int(np.sum(evals_K < -1e-9))
    n_zero = int(np.sum(np.abs(evals_K) <= 1e-9))
    assert (n_pos, n_neg, n_zero) == (6, 1, 20)
    # Check K|_{I,I} = (1/6) I_6 on the independent set I = {a_0..a_5} = {0..5}
    I6 = list(range(6))
    assert np.all(g27_adj[np.ix_(I6, I6)] == 0)
    k_is_err = float(np.max(np.abs(K[np.ix_(I6, I6)] - np.eye(6) / 6.0)))
    assert k_is_err < 1e-15

    # Check exact Krein J_7 factorization K = B^T J_7 B
    evals_s, evecs_s = np.linalg.eigh(K)
    idx_neg = np.where(evals_s < -1e-9)[0]
    idx_pos = np.where(evals_s > 1e-9)[0]
    B_rows = [math.sqrt(abs(evals_s[idx_neg[0]])) * evecs_s[:, idx_neg[0]]]
    for idx in idx_pos:
        B_rows.append(math.sqrt(evals_s[idx]) * evecs_s[:, idx])
    B = np.vstack(B_rows)  # (7, 27)
    J7 = np.diag([-1.0] + [1.0] * 6)
    krein_err = float(np.max(np.abs(B.T @ J7 @ B - K)))
    assert krein_err < 1e-14

    # 2. Exact W(E_6) Wedderburn decomposition and Las_2 solves
    cosets, stab0 = generate_we6_stabilizer_and_cosets(gens)
    wed = compute_g27_wedderburn(g27_adj, cosets, stab0)
    wed["cos_inv_arr"] = np.array([invert_perm(c) for c in cosets], dtype=np.int32)
    wed["stab_arr"] = np.array(stab0, dtype=np.int32)

    n1_pos = solve_g27_las2_n1(wed, signed=False)
    n1_sgn = solve_g27_las2_n1(wed, signed=True)
    print(f"  G27^1: Las_2^+={n1_pos:.8f}, Las_2^signed={n1_sgn:.8f}", flush=True)

    n2_full_pos = solve_g27_las2_n2(wed, signed=False, keep_mode="full")
    n2_full_sgn = solve_g27_las2_n2(wed, signed=True, keep_mode="full")
    n2_only20 = solve_g27_las2_n2(wed, signed=False, keep_mode="only_20")
    n2_no20 = solve_g27_las2_n2(wed, signed=False, keep_mode="no_20")

    return {
        "krein_signature": [n_pos, n_neg, n_zero],
        "krein_evals_unique": sorted(set(round(float(e), 8) for e in evals_K)),
        "krein_factorization_err": krein_err,
        "K_on_I6_err": k_is_err,
        "wedderburn_dims": wed["dims"],
        "wedderburn_mults": wed["mults"],
        "wedderburn_max_schur_err": wed["max_schur_err"],
        "G27_n1_pos": n1_pos,
        "G27_n1_signed": n1_sgn,
        "G27_n2_full_pos": n2_full_pos,
        "G27_n2_full_signed": n2_full_sgn,
        "G27_n2_only_20_pos": n2_only20,
        "G27_n2_no_20_pos": n2_no20,
    }


# ---------------------------------------------------------------------------
# Part 3: T1-3 a_1 Uniqueness, Lambda_Schur, and T1-POLYTOPE-SEAL
# ---------------------------------------------------------------------------


def audit_t1_3() -> dict:
    print("[T1-3] Auditing a_1 uniqueness, Lambda_Schur(omega), and T1-POLYTOPE-SEAL...", flush=True)
    # 1. Exact a_1 uniqueness 4x4 linear system on C_7
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    r1_7 = th7 / 7.0
    # b = (b0, b1, b2, b3):
    # Eq 0: b0 = 1
    # Eq 1: b1 = 1
    # Eq 2: b0 + 2*b1*cos(2pi/7) + 2*b2*cos(4pi/7) + 2*b3*cos(6pi/7) = 1 / r1
    # Eq 3: b0 + 2*b1*cos(4pi/7) + 2*b2*cos(8pi/7) + 2*b3*cos(12pi/7) = 1 / r1
    A4 = np.array(
        [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [1.0, 2 * math.cos(2 * math.pi / 7), 2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)],
            [1.0, 2 * math.cos(4 * math.pi / 7), 2 * math.cos(8 * math.pi / 7), 2 * math.cos(12 * math.pi / 7)],
        ],
        dtype=float,
    )
    rhs4 = np.array([1.0, 1.0, 1.0 / r1_7, 1.0 / r1_7], dtype=float)
    det_A4 = float(np.linalg.det(A4))
    b_sol = np.linalg.solve(A4, rhs4)

    # Compare against exact Lovasz kernel a_1 on C_7
    # X_7 = (1, 0, x2, x3, x3, x2, 0) with X_hat(1) = X_hat(2) = 0
    M_x = np.array(
        [
            [2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)],
            [2 * math.cos(8 * math.pi / 7), 2 * math.cos(12 * math.pi / 7)],
        ]
    )
    x2_opt, x3_opt = np.linalg.solve(M_x, np.array([-1.0, -1.0]))
    assert abs((1.0 + 2 * x2_opt + 2 * x3_opt) - th7) < 1e-13
    a1_exact = np.array([1.0, 1.0, 1.0 - x2_opt / r1_7, 1.0 - x3_opt / r1_7])
    a1_err = float(np.max(np.abs(b_sol - a1_exact)))

    # CHECK THE CLOSED-FORM TRIG FORMULA FOR det_A4!
    trig_claimed_in_t1 = -(3.0 + 2.0 * math.cos(2.0 * math.pi / 7.0))
    trig_true = -(2.0 + 2.0 * math.cos(math.pi / 7.0))
    print(
        f"  det(A4) = {det_A4:.10f} | T1 claimed -(3+2cos(2pi/7)) = {trig_claimed_in_t1:.10f} "
        f"| TRUE -(2+2cos(pi/7)) = {trig_true:.10f}",
        flush=True,
    )

    # 2. Lambda_Schur(omega) on C_5 and C_7
    def schur_profile(q: int) -> dict:
        th = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
        r1 = th / q
        h = (q - 1) // 2
        # Solve X_hat(c) = 0 for c = 1..h-1
        mat = np.array(
            [[2 * math.cos(2 * math.pi * c * d / q) for d in range(2, h + 1)] for c in range(1, h)],
            dtype=float,
        )
        xs = np.linalg.solve(mat, -np.ones(h - 1))
        X_vec = np.zeros(q)
        X_vec[0] = 1.0
        for idx, d in enumerate(range(2, h + 1)):
            X_vec[d] = xs[idx]
            X_vec[q - d] = xs[idx]
        a_vec = np.ones(q)
        for d in range(2, q - 1):
            a_vec[d] = 1.0 - X_vec[d] / r1
        a2_hat = np.real(np.fft.fft(a_vec ** 2))
        bases = [float((r1 ** 3) * (a2_hat[c] ** 2)) for c in range(h + 1)]
        lam0 = math.log(bases[0])
        lam_unif_1 = float(np.mean([math.log(bases[c]) for c in range(1, h + 1)]))
        omega_c_unif = None
        if lam0 > 0 and lam_unif_1 < 0:
            omega_c_unif = lam0 / (lam0 - lam_unif_1)
        return {
            "vartheta": th,
            "r1": r1,
            "single_freq_bases": bases,
            "Lambda_Schur_0": lam0,
            "Lambda_Schur_unif_1": lam_unif_1,
            "omega_c_unif": omega_c_unif,
        }

    schur_c5 = schur_profile(5)
    schur_c7 = schur_profile(7)
    lam_max_c7_1 = math.log(max(schur_c7["single_freq_bases"][1:]))
    omega_c_max_c7 = schur_c7["Lambda_Schur_0"] / (schur_c7["Lambda_Schur_0"] - lam_max_c7_1)
    schur_c7["omega_c_worst_c1"] = omega_c_max_c7

    # 3. T1-POLYTOPE-SEAL across P_PSD(C_7)
    # P_PSD(C_7): X = (1, 0, x2, x3, x3, x2, 0) with X_hat(c) >= 0 for c=0,1,2,3.
    # For a given theta = 1 + 2*x2 + 2*x3, x3 = (theta - 1)/2 - x2.
    # Let's compute exact feasible interval [x2_lo(theta), x2_hi(theta)] and minimize s0 = r1^3 * a2_hat(0)^2!
    c12 = 2 * math.cos(4 * math.pi / 7)
    c13 = 2 * math.cos(6 * math.pi / 7)
    c22 = 2 * math.cos(8 * math.pi / 7)
    c23 = 2 * math.cos(12 * math.pi / 7)
    c32 = 2 * math.cos(12 * math.pi / 7)
    c33 = 2 * math.cos(18 * math.pi / 7)

    def min_s0_at_theta(theta: float) -> tuple[float, float, float]:
        t = (theta - 1.0) / 2.0  # x2 + x3 = t
        # Constraints: 1 + c_k2 * x2 + c_k3 * (t - x2) >= 0  for k=1,2,3
        # => (c_k2 - c_k3) * x2 >= -(1 + c_k3 * t)
        lo, hi = -1e9, 1e9
        for ck2, ck3 in [(c12, c13), (c22, c23), (c32, c33)]:
            a = ck2 - ck3
            b = -(1.0 + ck3 * t)
            if a > 0:
                lo = max(lo, b / a)
            else:
                hi = min(hi, b / a)
        assert lo <= hi + 1e-12, f"Infeasible theta={theta}: [{lo}, {hi}]"
        hi = max(lo, hi)
        r1 = theta / 7.0

        def s0_of_x2(x2: float) -> float:
            x3 = t - x2
            a2_hat0 = 3.0 + 2.0 * (1.0 - x2 / r1) ** 2 + 2.0 * (1.0 - x3 / r1) ** 2
            return (r1 ** 3) * (a2_hat0 ** 2)

        # Quadratic in x2 with unconstrained min at x2 = x3 = t/2
        x2_star = min(max(0.5 * t, lo), hi)
        return s0_of_x2(x2_star), x2_star, lo

    c1_floor = 3.2588407547461085
    # Minimize over theta in [c1_floor, th7]
    res_corridor = minimize_scalar(
        lambda th: min_s0_at_theta(th)[0], bounds=(c1_floor, th7), method="bounded", options={"xatol": 1e-13}
    )
    s0_c1, x2_c1, lo_c1 = min_s0_at_theta(c1_floor)
    # Find theta_crit where min_s0_at_theta(theta) == 1.0 via bisection
    th_lo, th_hi = 1.0, th7
    for _ in range(80):
        mid = 0.5 * (th_lo + th_hi)
        if min_s0_at_theta(mid)[0] < 1.0:
            th_lo = mid
        else:
            th_hi = mid
    theta_crit = 0.5 * (th_lo + th_hi)

    print(
        f"  T1-POLYTOPE-SEAL: theta_crit={theta_crit:.8f}, min_s0_at_C1={s0_c1:.8f} "
        f"(min_over_corridor={res_corridor.fun:.8f} at theta={res_corridor.x:.8f}, "
        f"Lambda_Schur(0)={math.log(s0_c1):.6f})",
        flush=True,
    )
    return {
        "det_A4": det_A4,
        "t1_claimed_trig_det": trig_claimed_in_t1,
        "true_trig_det_minus_2_plus_2cos_pi7": trig_true,
        "trig_det_discrepancy": abs(det_A4 - trig_claimed_in_t1),
        "a1_recovery_err": a1_err,
        "schur_C5": schur_c5,
        "schur_C7": schur_c7,
        "theta_crit": theta_crit,
        "min_s0_C1_corridor": float(res_corridor.fun),
        "min_s0_at_C1_floor": s0_c1,
        "min_Lambda_Schur_0_C1": math.log(float(res_corridor.fun)),
        "attained_on_Xhat1_zero_boundary": bool(abs(x2_c1 - lo_c1) < 1e-12),
    }


# ---------------------------------------------------------------------------
# Part 4 & 5: Generic Fourier-Reduced Las_2 Engine for Cayley Graphs on Z_p^n
# (Covers C_5^3, C_7^2, C_5^{*2}, C_5^{*3}, C_7^{*2}, G_{3,2}(C_5), G_{2,2}(C_7))
# ---------------------------------------------------------------------------


_CAYLEY_MODEL_CACHE: dict[tuple, dict] = {}


def _wedderburn_reduce_perm_group(R: int, perms: list[list[int]], seed: int) -> list[tuple[int, int, list[np.ndarray]]]:
    """Exact Wedderburn block-diagonalization of R^R under a finite permutation group `perms`.
    Returns list of (d_irrep, m_irrep, Q_list) where Q_list has m_irrep orthonormal (R, d_irrep)
    matrices aligned so any group-equivariant symmetric matrix M projects to I_{d_i} x M^{(i)}.
    """
    if len(perms) <= 1 or R <= 2:
        return [(1, R, [np.eye(R)[:, [k]] for k in range(R)])]

    rng = np.random.default_rng(seed)
    W = rng.normal(size=(R, R))
    W = 0.5 * (W + W.T)
    S = np.zeros((R, R), dtype=float)
    W2 = rng.normal(size=(R, R))
    T_comm = np.zeros((R, R), dtype=float)
    for perm in perms:
        p_arr = np.array(perm, dtype=np.int32)
        S += W[np.ix_(p_arr, p_arr)]
        T_comm += W2[np.ix_(p_arr, p_arr)]
    S /= len(perms)
    T_comm /= len(perms)
    S = 0.5 * (S + S.T)

    evals, evecs = np.linalg.eigh(S)
    clusters = []
    i = 0
    while i < R:
        j = i + 1
        while j < R and abs(evals[j] - evals[i]) < 1e-6:
            j += 1
        clusters.append((j - i, evecs[:, i:j]))
        i = j

    n_cl = len(clusters)
    adj_cl = [[False] * n_cl for _ in range(n_cl)]
    for i in range(n_cl):
        adj_cl[i][i] = True
        di, Ui = clusters[i]
        for j in range(i + 1, n_cl):
            dj, Uj = clusters[j]
            if di != dj:
                continue
            if np.linalg.norm(Ui.T @ T_comm @ Uj) > 1e-6:
                adj_cl[i][j] = True
                adj_cl[j][i] = True

    seen = [False] * n_cl
    irreps = []
    for i in range(n_cl):
        if seen[i]:
            continue
        comp = []
        q = deque([i])
        seen[i] = True
        while q:
            u = q.popleft()
            comp.append(u)
            for v in range(n_cl):
                if adj_cl[u][v] and not seen[v]:
                    seen[v] = True
                    q.append(v)
        d_i = clusters[comp[0]][0]
        m_i = len(comp)
        Q_list = [clusters[comp[0]][1]]
        aligned_ok = True
        for idx_c in comp[1:]:
            Ut = clusters[idx_c][1]
            best_M = None
            best_norm = 0.0
            for _ in range(5):
                Wr = rng.normal(size=(R, R))
                Tr = np.zeros((R, R), dtype=float)
                for perm in perms:
                    p_arr = np.array(perm, dtype=np.int32)
                    Tr += Wr[np.ix_(p_arr, p_arr)]
                Tr /= len(perms)
                M = Q_list[0].T @ Tr @ Ut
                nm = float(np.linalg.norm(M))
                if nm > best_norm:
                    best_norm = nm
                    best_M = M
            if best_M is None or best_norm < 1e-6:
                aligned_ok = False
                break
            gram = best_M @ best_M.T
            scale = math.sqrt(float(np.trace(gram)) / d_i)
            O_al = best_M / scale
            if float(np.max(np.abs(O_al @ O_al.T - np.eye(d_i)))) > 1e-7:
                aligned_ok = False
                break
            Q_list.append(Ut @ O_al.T)
        if aligned_ok:
            irreps.append((d_i, m_i, Q_list))
        else:
            # Safe fallback: keep entire isotypic subspace as a single block
            U_iso = np.hstack([clusters[idx_c][1] for idx_c in comp])
            irreps.append((1, U_iso.shape[1], [U_iso[:, [k]] for k in range(U_iso.shape[1])]))
    return irreps


def _get_cayley_model(p: int, n: int, is_nonedge_fn, row_filter_fn=None) -> dict:
    elems = list(itertools.product(range(p), repeat=n))
    inv2 = (p + 1) // 2
    nonedge_tuple = tuple(e for e in elems if any(x != 0 for x in e) and is_nonedge_fn(e))
    row_tuple = tuple(
        e for e in nonedge_tuple
        if tuple((x * inv2) % p for x in e) < tuple(((-x) * inv2) % p for x in e)
        and (row_filter_fn is None or row_filter_fn(e))
    )
    cache_key = (p, n, nonedge_tuple, row_tuple)
    if cache_key in _CAYLEY_MODEL_CACHE:
        return _CAYLEY_MODEL_CACHE[cache_key]

    elem_to_idx = {e: i for i, e in enumerate(elems)}
    nonedge_set = set(nonedge_tuple)

    def add_e(a, b):
        return tuple((x + y) % p for x, y in zip(a, b))

    def sub_e(a, b):
        return tuple((x - y) % p for x, y in zip(a, b))

    def neg_e(a):
        return tuple((-x) % p for x in a)

    half_steps = sorted(tuple((x * inv2) % p for x in e) for e in row_tuple)
    n_h = len(half_steps)

    def bn_key(vec):
        return tuple(sorted(min(c, p - c) for c in vec))

    freq_orbits: dict[tuple, tuple] = {}
    for e in elems:
        k = bn_key(e)
        if k not in freq_orbits:
            freq_orbits[k] = e

    bn_perms = list(itertools.permutations(range(n)))
    bn_signs = list(itertools.product((1, -1), repeat=n))
    bn_group = [(perm, signs) for perm in bn_perms for signs in bn_signs]

    def apply_bn(vec, perm, signs):
        return tuple((signs[k] * vec[perm[k]]) % p for k in range(n))

    canon_cache: dict[tuple, tuple] = {}

    def canon_is(verts_tuple: tuple[tuple[int, ...], ...]) -> tuple:
        uniq = tuple(sorted(set(verts_tuple)))
        k = len(uniq)
        if k == 1:
            return (1,)
        res = canon_cache.get(uniq)
        if res is not None:
            return res
        best = None
        for anchor in uniq:
            shifted = [sub_e(v, anchor) for v in uniq if v != anchor]
            for perm, signs in bn_group:
                cand = tuple(sorted(apply_bn(v, perm, signs) for v in shifted))
                if best is None or cand < best:
                    best = cand
        res = (k, best)
        canon_cache[uniq] = res
        return res

    def is_valid_is(verts_tuple: tuple[tuple[int, ...], ...]) -> bool:
        uniq = list(set(verts_tuple))
        m = len(uniq)
        for a in range(m):
            for b in range(a + 1, m):
                if sub_e(uniq[a], uniq[b]) not in nonedge_set:
                    return False
        return True

    row_pairs = [(tuple([0] * n), tuple([0] * n))] + [(neg_e(h), h) for h in half_steps]
    R = len(row_pairs)

    var_map: dict[tuple, int] = {}
    var_sizes: list[int] = []
    diff_to_var: dict[tuple[int, ...], int] = {}

    def get_var(key: tuple) -> int:
        vid = var_map.get(key)
        if vid is None:
            vid = len(var_sizes)
            var_map[key] = vid
            var_sizes.append(key[0])
        return vid

    v1_idx = get_var((1,))
    for e in sorted(nonedge_set):
        diff_to_var[e] = get_var(canon_is((tuple([0] * n), e)))

    entries_by_pair: list[tuple[int, int, list[tuple[int, int]]]] = []
    for r1 in range(R):
        u1, v1 = row_pairs[r1]
        for r2 in range(r1, R):
            u2, v2 = row_pairs[r2]
            t_vids = []
            for t_idx, t in enumerate(elems):
                quad = (u1, v1, add_e(t, u2), add_e(t, v2))
                if is_valid_is(quad):
                    vid = get_var(canon_is(quad))
                    t_vids.append((t_idx, vid))
            if t_vids:
                entries_by_pair.append((r1, r2, t_vids))

    # Precompute stabilizer H_chi Wedderburn reductions for each frequency orbit!
    hs_to_row = {h: 1 + idx for idx, h in enumerate(half_steps)}
    elems_arr = np.array(elems, dtype=float)
    freq_data: dict[tuple, dict] = {}
    for f_idx, (fk, chi) in enumerate(sorted(freq_orbits.items())):
        chi_neg = neg_e(chi)
        # Stabilizer H_chi = {g in B_n : g(chi) in {chi, -chi}} acting on rows 0..R-1
        h_perms = []
        for perm, signs in bn_group:
            gchi = apply_bn(chi, perm, signs)
            if gchi == chi or gchi == chi_neg:
                rperm = [0] * R
                for r_i, h in enumerate(half_steps, start=1):
                    gh = apply_bn(h, perm, signs)
                    ngh = neg_e(gh)
                    rperm[r_i] = hs_to_row[gh if gh < ngh else ngh]
                h_perms.append(rperm)
        irreps = _wedderburn_reduce_perm_group(R, h_perms, seed=4000 + f_idx)

        # Precompute per-variable matrices M_chi[vid] projected onto each irrep!
        chi_arr = np.array(chi, dtype=float)
        phases = np.cos(2.0 * math.pi * (elems_arr @ chi_arr) / p)
        var_mats_full: dict[int, np.ndarray] = {}
        for r1, r2, t_vids in entries_by_pair:
            acc_v: dict[int, float] = {}
            for t_idx, vid in t_vids:
                ph = float(phases[t_idx])
                if abs(ph) > 1e-14:
                    acc_v[vid] = acc_v.get(vid, 0.0) + ph
            for vid, coef in acc_v.items():
                if abs(coef) > 1e-13:
                    mat = var_mats_full.get(vid)
                    if mat is None:
                        mat = np.zeros((R, R), dtype=float)
                        var_mats_full[vid] = mat
                    mat[r1, r2] += coef
                    if r1 != r2:
                        mat[r2, r1] += coef

        # Project onto each Wedderburn block
        blocks = []
        triv_blk_idx = None
        for b_i, (d_i, m_i, Q_list) in enumerate(irreps):
            Q_stack = np.stack(Q_list, axis=0)  # (m_i, R, d_i)
            # Check if this is the trivial irrep at chi == 0 (contains e_0)
            if all(c == 0 for c in chi) and d_i == 1:
                e0_proj = sum(float(Q_list[s][0, 0]) ** 2 for s in range(m_i))
                if abs(e0_proj - 1.0) < 1e-8:
                    triv_blk_idx = b_i
            blk_mats = {}
            for vid, M in var_mats_full.items():
                # B[s, t] = (1/d_i) * sum_k Q_s[:,k]^T M Q_t[:,k]
                # Vectorized: MQ = einsum('ab,mbk->mak', M, Q_stack), B = einsum('sak,tak->st', Q_stack, MQ) / d_i
                MQ = np.einsum("ab,tbk->tak", M, Q_stack)
                Bm = np.einsum("sak,tak->st", Q_stack, MQ) / d_i
                Bm = 0.5 * (Bm + Bm.T)
                if np.max(np.abs(Bm)) > 1e-11:
                    blk_mats[vid] = Bm
            blocks.append((d_i, m_i, Q_list, blk_mats))

        if all(c == 0 for c in chi):
            assert triv_blk_idx is not None, "Failed to locate trivial irrep at chi=0"
        freq_data[fk] = {
            "chi": chi,
            "blocks": blocks,
            "triv_blk_idx": triv_blk_idx,
        }

    model = {
        "p": p,
        "n": n,
        "N": p ** n,
        "elems": elems,
        "elem_to_idx": elem_to_idx,
        "half_steps": half_steps,
        "n_h": n_h,
        "R": R,
        "n_vars": len(var_sizes),
        "v1_idx": v1_idx,
        "diff_to_var": diff_to_var,
        "freq_data": freq_data,
    }
    _CAYLEY_MODEL_CACHE[cache_key] = model
    return model


def solve_cayley_las2(
    p: int,
    n: int,
    is_nonedge_fn,
    *,
    signed: bool = False,
    upper_bound_y: float | None = None,
    freq_filter_fn=None,
    row_filter_fn=None,
    fixed_y2_scale_profile: np.ndarray | None = None,
    fixed_y2_offdiag_scale_profile: np.ndarray | None = None,
    fixed_y2_exact_profile: np.ndarray | None = None,
) -> dict:
    """Exact Z_p^n-invariant Las_2 SDP via Fourier + H_chi Wedderburn block-diagonalization."""
    t0 = time.perf_counter()
    model = _get_cayley_model(p, n, is_nonedge_fn, row_filter_fn=row_filter_fn)
    N = model["N"]
    n_vars = model["n_vars"]
    v1_idx = model["v1_idx"]
    half_steps = model["half_steps"]
    diff_to_var = model["diff_to_var"]
    elem_to_idx = model["elem_to_idx"]
    R = model["R"]

    def add_e(a, b):
        return tuple((x + y) % p for x, y in zip(a, b))

    z = cp.Variable(n_vars)  # z = N * y
    constraints = []
    if not signed:
        constraints.append(z >= 0)
    if upper_bound_y is not None:
        constraints.append(z <= N * upper_bound_y)
        if signed:
            constraints.append(z >= -N * upper_bound_y)

    if fixed_y2_scale_profile is not None:
        alpha_scale = cp.Variable(nonneg=True)
        constraints.append(z[v1_idx] == alpha_scale * (N * float(fixed_y2_scale_profile[0])))
        seen_v2 = set()
        for e, vid in diff_to_var.items():
            if vid not in seen_v2:
                seen_v2.add(vid)
                val = float(fixed_y2_scale_profile[elem_to_idx[e]])
                constraints.append(z[vid] == alpha_scale * (N * val))
    if fixed_y2_offdiag_scale_profile is not None:
        alpha_off = cp.Variable(nonneg=True)
        seen_v2 = set()
        for e, vid in diff_to_var.items():
            if vid not in seen_v2:
                seen_v2.add(vid)
                val = float(fixed_y2_offdiag_scale_profile[elem_to_idx[e]])
                constraints.append(z[vid] == alpha_off * (N * val))
    if fixed_y2_exact_profile is not None:
        constraints.append(z[v1_idx] == N * float(fixed_y2_exact_profile[0]))
        seen_v2 = set()
        for e, vid in diff_to_var.items():
            if vid not in seen_v2:
                seen_v2.add(vid)
                val = float(fixed_y2_exact_profile[elem_to_idx[e]])
                constraints.append(z[vid] == N * val)

    n_freq_used = 0
    psd_meta = []
    for fk, fdata in sorted(model["freq_data"].items()):
        chi = fdata["chi"]
        if freq_filter_fn is not None and not freq_filter_fn(chi):
            continue
        n_freq_used += 1
        is_zero = all(c == 0 for c in chi)
        triv_idx = fdata["triv_blk_idx"]

        for b_i, (d_i, m_i, Q_list, blk_mats) in enumerate(fdata["blocks"]):
            if not blk_mats and not (is_zero and b_i == triv_idx):
                continue
            M_blk = cp.sum([z[vid] * mat for vid, mat in blk_mats.items()]) if blk_mats else np.zeros((m_i, m_i))
            if is_zero and b_i == triv_idx:
                row_vids = [v1_idx] + [diff_to_var[add_e(h, h)] for h in half_steps]
                Q_triv = np.column_stack([Q[:, 0] for Q in Q_list])  # (R, m_i)
                apex_terms = {}
                for r_i, vid in enumerate(row_vids):
                    apex_terms[vid] = apex_terms.get(vid, np.zeros(m_i)) + Q_triv[r_i]
                apex_vec = cp.sum([z[vid] * vec for vid, vec in apex_terms.items()])
                M_aug = cp.bmat(
                    [
                        [np.array([[1.0]]), cp.reshape(apex_vec, (1, m_i), order="C")],
                        [cp.reshape(apex_vec, (m_i, 1), order="C"), M_blk],
                    ]
                )
                c_psd = M_aug >> 0
                constraints.append(c_psd)
                psd_meta.append(("apex", c_psd, blk_mats, apex_terms))
            else:
                c_psd = M_blk >> 0
                constraints.append(c_psd)
                psd_meta.append(("reg", c_psd, blk_mats, None))

    prob = cp.Problem(cp.Maximize(z[v1_idx]), constraints)
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=1e-6,
        tol_gap_rel=1e-6,
        tol_feas=1e-6,
        static_regularization_constant=1e-11,
        dynamic_regularization_eps=1e-14,
        max_iter=500,
    )
    val = float(prob.value) if prob.value is not None else float("nan")
    dual_Z00 = None
    min_Z_eig = None
    dual_slack_viol = None
    if prob.status == cp.OPTIMAL and upper_bound_y is None and fixed_y2_scale_profile is None and fixed_y2_offdiag_scale_profile is None and fixed_y2_exact_profile is None:
        grad_z = np.zeros(n_vars, dtype=float)
        min_ev = 1e9
        for kind, c_psd, bm, at in psd_meta:
            Z = 0.5 * (c_psd.dual_value + c_psd.dual_value.T)
            ev0 = float(np.linalg.eigvalsh(Z)[0])
            if ev0 < min_ev:
                min_ev = ev0
            if kind == "apex":
                dual_Z00 = float(Z[0, 0])
                Z11 = Z[1:, 1:]
                z01 = Z[0, 1:]
                for vid, mat in bm.items():
                    grad_z[vid] += float(np.sum(Z11 * mat))
                for vid, vec in at.items():
                    grad_z[vid] += 2.0 * float(z01 @ vec)
            else:
                for vid, mat in bm.items():
                    grad_z[vid] += float(np.sum(Z * mat))
        s_vec = -grad_z
        s_vec[v1_idx] -= 1.0
        min_Z_eig = min_ev
        dual_slack_viol = float(np.max(np.abs(s_vec))) if signed else float(max(0.0, -np.min(s_vec)))

    return {
        "status": str(prob.status),
        "val": val,
        "dual_Z00": dual_Z00,
        "min_Z_eig": min_Z_eig,
        "dual_slack_viol": dual_slack_viol,
        "n_vars": n_vars,
        "n_half_steps": model["n_h"],
        "n_freq_blocks": n_freq_used,
        "elapsed_s": time.perf_counter() - t0,
    }


def is_strong_nonedge(p: int, e: tuple[int, ...]) -> bool:
    return any(min(x, p - x) >= 2 for x in e)


def is_or_nonedge(p: int, e: tuple[int, ...]) -> bool:
    return all(min(x, p - x) != 1 for x in e) and any(x != 0 for x in e)


def k_ne_count(p: int, e: tuple[int, ...]) -> int:
    return sum(1 for x in e if min(x, p - x) >= 2)


def build_751_Y_n_2_profile(p: int, n: int) -> np.ndarray:
    r"""Build exact #751 Y_{n,2} = (1/th)*Y_1^{\otimes n} + ((th-1)/th)*Y_tilde_1^{\otimes n}
    on Z_p^n, indexed in itertools.product(range(p), repeat=n) order.
    Here Y_1 = X_1 / p (with X_1(0)=1, X_1(edge)=0, sum X_1 = th),
    Y_tilde_1 = (I - (X_1 - I)/(th - 1)) / p.
    """
    th = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
    h = (p - 1) // 2
    mat = np.array(
        [[2 * math.cos(2 * math.pi * c * d / p) for d in range(2, h + 1)] for c in range(1, h)],
        dtype=float,
    )
    xs = np.linalg.solve(mat, -np.ones(h - 1))
    X1 = np.zeros(p, dtype=float)
    X1[0] = 1.0
    for idx, d in enumerate(range(2, h + 1)):
        X1[d] = xs[idx]
        X1[p - d] = xs[idx]
    Y1 = X1 / p
    I1 = np.zeros(p, dtype=float)
    I1[0] = 1.0
    Yt1 = (I1 - (X1 - I1) / (th - 1.0)) / p

    # Verify Yt1 is PSD (all Fourier coeffs >= 0) and Y1(0) == Yt1(0) == 1/p
    assert np.min(np.real(np.fft.fft(Yt1))) > -1e-12
    assert abs(Y1[0] - 1.0 / p) < 1e-14 and abs(Yt1[0] - 1.0 / p) < 1e-14

    elems = list(itertools.product(range(p), repeat=n))
    prof = np.zeros(len(elems), dtype=float)
    for idx, e in enumerate(elems):
        p1 = 1.0
        pt = 1.0
        for x in e:
            p1 *= Y1[x]
            pt *= Yt1[x]
        prof[idx] = (1.0 / th) * p1 + ((th - 1.0) / th) * pt
    # Verify k_ne == 1 pairs vanish identically!
    for idx, e in enumerate(elems):
        if k_ne_count(p, e) == 1 and all(min(x, p - x) != 1 for x in e):
            assert abs(prof[idx]) < 1e-14, f"Y_{{n,2}} nonzero on k_ne=1 pair {e}: {prof[idx]}"
    return prof


def audit_t1_4_and_t1_5() -> dict:
    print("[T1-4/5] Auditing C_5^3 Omega_low vs Z_3 and C_7^2 row-subset ablations...", flush=True)
    # Sanity check 1-copy Las_2(C_5) = 2.0, Las_2(C_7) = 3.0
    c5_1 = solve_cayley_las2(5, 1, lambda e: is_strong_nonedge(5, e))
    c7_1 = solve_cayley_las2(7, 1, lambda e: is_strong_nonedge(7, e))
    assert abs(c5_1["val"] - 2.0) < 1e-6, f"Sanity C_5^1 failed: {c5_1['val']}"
    assert abs(c7_1["val"] - 3.0) < 1e-6, f"Sanity C_7^1 failed: {c7_1['val']}"
    print(f"  Sanity: Las_2(C_5)={c5_1['val']:.8f}, Las_2(C_7)={c7_1['val']:.8f}", flush=True)

    # T1-4: C_5^3
    c5_3_full_pos = solve_cayley_las2(5, 3, lambda e: is_strong_nonedge(5, e), signed=False)
    c5_3_full_sgn = solve_cayley_las2(5, 3, lambda e: is_strong_nonedge(5, e), signed=True)
    c5_3_omlow_bigbox = solve_cayley_las2(
        5, 3, lambda e: is_strong_nonedge(5, e), signed=False, upper_bound_y=5.0,
        freq_filter_fn=lambda chi: sum(1 for c in chi if c != 0) <= 1,
    )
    c5_3_omlow_pos = solve_cayley_las2(
        5, 3, lambda e: is_strong_nonedge(5, e), signed=False, upper_bound_y=1.0,
        freq_filter_fn=lambda chi: sum(1 for c in chi if c != 0) <= 1,
    )
    c5_3_omlow_sgn = solve_cayley_las2(
        5, 3, lambda e: is_strong_nonedge(5, e), signed=True, upper_bound_y=1.0,
        freq_filter_fn=lambda chi: sum(1 for c in chi if c != 0) <= 1,
    )
    c5_3_z3_pos = solve_cayley_las2(
        5, 3, lambda e: is_strong_nonedge(5, e), signed=False,
        freq_filter_fn=lambda chi: all(min(c, 5 - c) <= 1 for c in chi),
    )
    print(
        f"  C_5^3: Full^+={c5_3_full_pos['val']:.6f}, Full^sgn={c5_3_full_sgn['val']:.6f}, "
        f"OmLow(y<=5)={c5_3_omlow_bigbox['val']:.2f}, OmLow^+(y<=1)={c5_3_omlow_pos['val']:.5f}, "
        f"OmLow^sgn(|y|<=1)={c5_3_omlow_sgn['val']:.5f}, Z_3^+={c5_3_z3_pos['val']:.5f}",
        flush=True,
    )

    # T1-5: C_7^2 full + row-subset ablations
    c7_2_full_pos = solve_cayley_las2(7, 2, lambda e: is_strong_nonedge(7, e), signed=False)
    c7_2_full_sgn = solve_cayley_las2(7, 2, lambda e: is_strong_nonedge(7, e), signed=True)
    c7_2_kne1 = solve_cayley_las2(
        7, 2, lambda e: is_strong_nonedge(7, e), signed=False,
        row_filter_fn=lambda e: k_ne_count(7, e) == 1,
    )
    c7_2_or_rows = solve_cayley_las2(
        7, 2, lambda e: is_strong_nonedge(7, e), signed=False,
        row_filter_fn=lambda e: all(min(x, 7 - x) != 1 for x in e),
    )
    c7_2_kne2 = solve_cayley_las2(
        7, 2, lambda e: is_strong_nonedge(7, e), signed=False,
        row_filter_fn=lambda e: k_ne_count(7, e) == 2,
    )
    c7_2_mixed = solve_cayley_las2(
        7, 2, lambda e: is_strong_nonedge(7, e), signed=False,
        row_filter_fn=lambda e: any(min(x, 7 - x) == 1 for x in e),
    )
    print(
        f"  C_7^2: Full^+={c7_2_full_pos['val']:.7f}, Full^sgn={c7_2_full_sgn['val']:.7f}, "
        f"k_ne=1={c7_2_kne1['val']:.6f}, OR={c7_2_or_rows['val']:.6f}, "
        f"k_ne=2={c7_2_kne2['val']:.6f}, mixed={c7_2_mixed['val']:.6f}",
        flush=True,
    )

    return {
        "sanity_C5_1": c5_1["val"],
        "sanity_C7_1": c7_1["val"],
        "C5_3_full_pos": c5_3_full_pos,
        "C5_3_full_signed": c5_3_full_sgn,
        "C5_3_omlow_y_le_5": c5_3_omlow_bigbox,
        "C5_3_omlow_pos_y_le_1": c5_3_omlow_pos,
        "C5_3_omlow_signed_box1": c5_3_omlow_sgn,
        "C5_3_Z3_pos": c5_3_z3_pos,
        "C7_2_full_pos": c7_2_full_pos,
        "C7_2_full_signed": c7_2_full_sgn,
        "C7_2_only_kne1_pos": c7_2_kne1,
        "C7_2_only_OR_rows_pos": c7_2_or_rows,
        "C7_2_only_kne2_pos": c7_2_kne2,
        "C7_2_only_mixed_edge_pos": c7_2_mixed,
    }


def audit_t1_6_and_t1_7(g27_adj: np.ndarray) -> dict:
    print("[T1-6/7] Auditing T1-OR-SEAL and T1-S65-CASCADE...", flush=True)
    # 1. Exact vartheta(K_1 + G[N_bar(0)]) on C_5, C_7, G_27
    non_nb_thetas = {}
    for name, adj in [("C5", cycle_adj(5)), ("C7", cycle_adj(7)), ("G27", g27_adj)]:
        keep = [0] + [v for v in range(1, adj.shape[0]) if adj[0, v] == 0]
        sub = adj[np.ix_(keep, keep)]
        th_sub, _ = lovasz_theta_primal(sub)
        non_nb_thetas[name] = {"size": len(keep), "vartheta": th_sub}
        print(f"  K_1 + {name}[N_bar(0)]: size={len(keep)}, vartheta={th_sub:.8f}", flush=True)

    # 2. Signed Las_2 on C_5^{*2}, C_5^{*3}, C_7^{*2} (plus k_ne >= 2 variants)
    c5_or2 = solve_cayley_las2(5, 2, lambda e: is_or_nonedge(5, e), signed=True)
    c5_or2_k2 = solve_cayley_las2(5, 2, lambda e: is_or_nonedge(5, e) and k_ne_count(5, e) >= 2, signed=True)
    c5_or3 = solve_cayley_las2(5, 3, lambda e: is_or_nonedge(5, e), signed=True)
    c5_or3_k2 = solve_cayley_las2(5, 3, lambda e: is_or_nonedge(5, e) and k_ne_count(5, e) >= 2, signed=True)
    c7_or2 = solve_cayley_las2(7, 2, lambda e: is_or_nonedge(7, e), signed=True)
    c7_or2_k2 = solve_cayley_las2(7, 2, lambda e: is_or_nonedge(7, e) and k_ne_count(7, e) >= 2, signed=True)

    print(
        f"  OR-SEAL signed: C5*2={c5_or2['val']:.6f} (k>=2: {c5_or2_k2['val']:.6f}), "
        f"C5*3={c5_or3['val']:.6f} (k>=2: {c5_or3_k2['val']:.6f}), "
        f"C7*2={c7_or2['val']:.6f} (k>=2: {c7_or2_k2['val']:.6f})",
        flush=True,
    )

    # 3. G_{3,2}(C_5) and #751 Y_{3,2} scaled (BOTH coupled (y1,y2)=a*Y AND y1-free offdiag y2=a*Y!)
    g32_c5_pos = solve_cayley_las2(5, 3, lambda e: k_ne_count(5, e) >= 2, signed=False)
    g32_c5_sgn = solve_cayley_las2(5, 3, lambda e: k_ne_count(5, e) >= 2, signed=True)
    y32_c5_prof = build_751_Y_n_2_profile(5, 3)
    g32_c5_y32_coupled_sgn = solve_cayley_las2(
        5, 3, lambda e: k_ne_count(5, e) >= 2, signed=True, fixed_y2_scale_profile=y32_c5_prof
    )
    g32_c5_y32_offdiag_sgn = solve_cayley_las2(
        5, 3, lambda e: k_ne_count(5, e) >= 2, signed=True, fixed_y2_offdiag_scale_profile=y32_c5_prof
    )
    g32_c5_y32_offdiag_pos = solve_cayley_las2(
        5, 3, lambda e: k_ne_count(5, e) >= 2, signed=False, fixed_y2_offdiag_scale_profile=y32_c5_prof
    )

    # 4. G_{2,2}(C_7) and #751 Y_{2,2} scaled (coupled vs y1-free offdiag) & unscaled
    g22_c7_sgn = solve_cayley_las2(7, 2, lambda e: k_ne_count(7, e) >= 2, signed=True)
    y22_c7_prof = build_751_Y_n_2_profile(7, 2)
    g22_c7_y22_coupled_sgn = solve_cayley_las2(
        7, 2, lambda e: k_ne_count(7, e) >= 2, signed=True, fixed_y2_scale_profile=y22_c7_prof
    )
    g22_c7_y22_offdiag_sgn = solve_cayley_las2(
        7, 2, lambda e: k_ne_count(7, e) >= 2, signed=True, fixed_y2_offdiag_scale_profile=y22_c7_prof
    )
    g22_c7_y22_exact_sgn = solve_cayley_las2(
        7, 2, lambda e: k_ne_count(7, e) >= 2, signed=True, fixed_y2_exact_profile=y22_c7_prof * (3.3176672073940954)
    )

    trig_y22_claimed = 2.0 + 2.0 * math.cos(2.0 * math.pi / 7.0)
    trig_y22_true = 1.0 + 2.0 * math.cos(math.pi / 7.0)

    print(
        f"  G_{{3,2}}(C_5): pos={g32_c5_pos['val']:.6f}, sgn={g32_c5_sgn['val']:.6f}, "
        f"Y_32_coupled={g32_c5_y32_coupled_sgn['val']:.6f}, "
        f"Y_32_y1free_offdiag(sgn)={g32_c5_y32_offdiag_sgn['val']:.8f}, (pos)={g32_c5_y32_offdiag_pos['val']:.8f}",
        flush=True,
    )
    print(
        f"  G_{{2,2}}(C_7): free={g22_c7_sgn['val']:.6f}, Y_22_coupled={g22_c7_y22_coupled_sgn['val']:.6f}, "
        f"Y_22_y1free_offdiag={g22_c7_y22_offdiag_sgn['val']:.8f} "
        f"(T1 claimed 2+2cos(2pi/7)={trig_y22_claimed:.8f}, TRUE 1+2cos(pi/7)={trig_y22_true:.8f}), "
        f"Y_22_exact={g22_c7_y22_exact_sgn['status']}",
        flush=True,
    )

    # 5. Exhaustive T1-S65-CASCADE zero-quad check on G_{3,2}(C_5) and G_{3,2}(C_7)
    cascade_check = {}
    for p in (5, 7):
        # All k_ne = 2 pairs u = (u1, u2, e3) with u1, u2 non-edges in C_p, e3 in {0, 1, p-1}
        ne_1d = [x for x in range(p) if min(x, p - x) >= 2]
        e3_set = [0, 1, p - 1]
        u_list = [(u1, u2, e3) for u1 in ne_1d for u2 in ne_1d for e3 in e3_set]
        valid_quads = 0
        for u in u_list:
            for t1 in range(p):
                for t2 in range(p):
                    t = (t1, t2, 0)
                    tu = ((t1 + u[0]) % p, (t2 + u[1]) % p, u[2])
                    verts = [(0, 0, 0), u, t, tu]
                    if len(set(verts)) < 4:
                        continue
                    ok = True
                    for a in range(4):
                        for b in range(a + 1, 4):
                            diff = tuple((verts[a][k] - verts[b][k]) % p for k in range(3))
                            if k_ne_count(p, diff) < 2:
                                ok = False
                                break
                        if not ok:
                            break
                    if ok:
                        valid_quads += 1
        cascade_check[f"G_3_2_C{p}"] = {
            "n_kne2_pairs_tested": len(u_list),
            "valid_H12_4IS_quads": valid_quads,
        }
        print(
            f"  S65-CASCADE G_{{3,2}}(C_{p}): tested {len(u_list)} pairs -> {valid_quads} valid H_{{1,2}} 4-ISs",
            flush=True,
        )

    return {
        "non_nb_thetas": non_nb_thetas,
        "C5_or2_signed": c5_or2,
        "C5_or2_kne2_signed": c5_or2_k2,
        "C5_or3_signed": c5_or3,
        "C5_or3_kne2_signed": c5_or3_k2,
        "C7_or2_signed": c7_or2,
        "C7_or2_kne2_signed": c7_or2_k2,
        "G32_C5_pos": g32_c5_pos,
        "G32_C5_signed": g32_c5_sgn,
        "G32_C5_Y32_coupled_signed": g32_c5_y32_coupled_sgn,
        "G32_C5_Y32_y1free_offdiag_signed": g32_c5_y32_offdiag_sgn,
        "G32_C5_Y32_y1free_offdiag_pos": g32_c5_y32_offdiag_pos,
        "G22_C7_free_signed": g22_c7_sgn,
        "G22_C7_Y22_coupled_signed": g22_c7_y22_coupled_sgn,
        "G22_C7_Y22_y1free_offdiag_signed": g22_c7_y22_offdiag_sgn,
        "G22_C7_Y22_exact_status": g22_c7_y22_exact_sgn["status"],
        "Y22_trig_claimed_2_plus_2cos_2pi7": trig_y22_claimed,
        "Y22_trig_true_1_plus_2cos_pi7": trig_y22_true,
        "Y22_trig_discrepancy": abs(g22_c7_y22_offdiag_sgn["val"] - trig_y22_claimed),
        "cascade_zero_quad_check": cascade_check,
    }


def main() -> None:
    t_all = time.perf_counter()
    g27_adj, gens = build_g27_and_we6()
    out = {
        "T1_1": audit_t1_1(g27_adj),
        "T1_2": audit_t1_2(g27_adj, gens),
        "T1_3": audit_t1_3(),
        "T1_4_5": audit_t1_4_and_t1_5(),
        "T1_6_7": audit_t1_6_and_t1_7(g27_adj),
        "total_elapsed_s": time.perf_counter() - t_all,
    }
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"[DONE] Saved {OUT_PATH} in {out['total_elapsed_s']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
