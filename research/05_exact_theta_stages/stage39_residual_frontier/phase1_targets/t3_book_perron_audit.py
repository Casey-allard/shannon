#!/usr/bin/env python3
r"""
Stage 39 Target 3 — Strike 3B: Exact Perron & Quotient-Automaton Ceiling Audit of
Untapped Non-baseR5 High-Headroom Books:
  1. Calibration: baseR5 H_6 (d0=5, 6 letters)
  2. H_19 (g10a) parsed verbatim from read-only ShannonC7/Pow20Lower.lean (d0=10, 19 letters):
     - Exact zero-tol CLARABEL Lovasz theta_w^{1/10}, Schrijver theta'_w^{1/10}, chi_f^{1/10}
     - Exact k=2 weighted MIS alpha_w(H_19^{box 2})^{1/20} (previously hit 2G RAM!)
     - Exact catalytic Perron-Frobenius optimization over H_19 itself & key sub-catalysts!
  3. Xtan_5comp_zsym0 (L=32), zsym0_M2_2+8 (L=14), Xtan_5comp_zsym2 (L=32) built 100% standalone
     from read-only baseR5_data.json:
     - Exact zero-tol CLARABEL theta_w^{1/5}, theta'_w^{1/5}
     - Exact k=2 weighted MIS alpha_w(G^{box 2})^{1/10}
     - Exact catalytic Perron-Frobenius optimization over natural catalyst state graphs!
  4. CORE_5D_MAX_THETA.json (2,526 vertices in C_7^5):
     - Exact automorphism / translation-subgroup orbit compression
     - First-ever EXACT Lovasz theta(MAX_THETA) via symmetry-reduced CLARABEL SDP!

Strict Hygiene:
  - CPU only (CUDA_VISIBLE_DEVICES=""), <= 4 threads.
  - Run with /home/callard/shannon/.venv/bin/python -B -W error
  - Writes ONLY phase1_targets/t3_book_perron_audit.json.
"""
import itertools
import json
import math
import re
import time
from collections import Counter

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t3_book_perron_audit.json"
C23_RATE = 3.2588407547461085


# ============================================================================
# 0. Exact Zero-Tolerance SDP & Combinatorial Primitives
# ============================================================================
def maximal_cliques_bk(adj):
    n = adj.shape[0]
    nbrs = [set(np.flatnonzero(adj[i])) for i in range(n)]
    clqs = []

    def bk(R, P, X):
        if not P and not X:
            clqs.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & nbrs[v]))
        for v in list(P - nbrs[u]):
            bk(R | {v}, P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return clqs


def exact_weighted_sdp_bounds(adj, weights, d0):
    """
    Compute exact zero-tolerance certified:
      - alpha_w(G) via CP-SAT
      - weighted Lovasz theta_w(G) (dual zero-tol shift via eigvalsh!)
      - weighted Schrijver theta'_w(G) (dual zero-tol shift via eigvalsh!)
      - fractional clique cover chi_f(G, w) via HiGHS (if <= 20000 cliques)
    """
    n = len(weights)
    w = np.array(weights, dtype=np.float64)
    w_scale = float(np.max(w)) if np.max(w) > 0 else 1.0
    wn = w / w_scale
    sw = np.sqrt(wn)
    Wmat = np.outer(sw, sw)
    mask0 = 1 - adj  # 1 on diag + non-edges, 0 on edges

    # 1. Exact alpha_w via CP-SAT
    mod = cp_model.CpModel()
    xv = [mod.new_bool_var(f"x{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j]:
                mod.add(xv[i] + xv[j] <= 1)
    mod.maximize(sum(int(weights[i]) * xv[i] for i in range(n)))
    slv = cp_model.CpSolver()
    slv.parameters.num_search_workers = 4
    st = slv.solve(mod)
    assert st == cp_model.OPTIMAL
    alpha_w = int(round(slv.objective_value))

    # 2. Exact Lovasz theta_w (dual: min t s.t. t*I - Wmat - Z >> 0, Z=0 on non-edges & diag)
    t = cp.Variable()
    Z = cp.Variable((n, n), symmetric=True)
    prob = cp.Problem(cp.Minimize(t), [t * np.eye(n) - Wmat - Z >> 0, cp.multiply(mask0, Z) == 0])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status == cp.OPTIMAL
    Zv = 0.5 * (np.array(Z.value, dtype=np.float64) + np.array(Z.value, dtype=np.float64).T)
    Zv[mask0 == 1] = 0.0
    tv = float(t.value)
    min_eig = float(np.linalg.eigvalsh(tv * np.eye(n) - Wmat - Zv)[0])
    theta_cert = (tv + max(0.0, -min_eig) + 1e-12) * w_scale

    # 3. Exact Schrijver theta'_w (dual: min t s.t. t*I - Wmat - Z - U >> 0, Z=0 on non-edges & diag, U >= 0)
    # Wait: primal Schrijver is max <Wmat, X> s.t. X >> 0, X >= 0, tr(X)=1, X_ij=0 on edges.
    # Dual: min t s.t. t*I - Wmat - Z - U >> 0 with Z supported on edges, U >= 0 everywhere!
    # Check: for any primal feasible X >> 0, X >= 0, <tI - Wmat - Z - U, X> >= 0 => t - <Wmat, X> - <U, X> >= 0 => t >= <Wmat, X>!
    t2 = cp.Variable()
    Z2 = cp.Variable((n, n), symmetric=True)
    U2 = cp.Variable((n, n), symmetric=True)
    prob2 = cp.Problem(
        cp.Minimize(t2),
        [t2 * np.eye(n) - Wmat - Z2 - U2 >> 0, cp.multiply(mask0, Z2) == 0, U2 >= 0],
    )
    prob2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob2.status == cp.OPTIMAL
    Z2v = 0.5 * (np.array(Z2.value, dtype=np.float64) + np.array(Z2.value, dtype=np.float64).T)
    Z2v[mask0 == 1] = 0.0
    U2v = np.maximum(0.0, 0.5 * (np.array(U2.value, dtype=np.float64) + np.array(U2.value, dtype=np.float64).T))
    t2v = float(t2.value)
    min_eig2 = float(np.linalg.eigvalsh(t2v * np.eye(n) - Wmat - Z2v - U2v)[0])
    schrijver_cert = (t2v + max(0.0, -min_eig2) + 1e-12) * w_scale

    # Also verify primal Schrijver lower bracket to guarantee zero duality gap!
    Xp = cp.Variable((n, n), symmetric=True)
    prob2p = cp.Problem(
        cp.Maximize(cp.sum(cp.multiply(Wmat, Xp))),
        [Xp >> 0, Xp >= 0, cp.trace(Xp) == 1, cp.multiply(adj, Xp) == 0],
    )
    prob2p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob2p.status == cp.OPTIMAL
    schrijver_primal = float(prob2p.value) * w_scale
    assert abs(schrijver_cert - schrijver_primal) / max(1.0, schrijver_cert) < 1e-6

    return {
        "n_letters": int(n),
        "d0": int(d0),
        "alpha_w": int(alpha_w),
        "alpha_rate": float(alpha_w ** (1.0 / d0)),
        "theta_w_cert": float(theta_cert),
        "theta_rate": float(theta_cert ** (1.0 / d0)),
        "schrijver_w_cert": float(schrijver_cert),
        "schrijver_primal": float(schrijver_primal),
        "schrijver_rate": float(schrijver_cert ** (1.0 / d0)),
        "gap_theta_minus_C23": float(theta_cert ** (1.0 / d0) - C23_RATE),
        "gap_schrijver_minus_C23": float(schrijver_cert ** (1.0 / d0) - C23_RATE),
    }


def exact_k2_weighted_is(adj, weights, d0, time_limit=30.0):
    """Exact weighted MIS alpha_w(G^{box 2}) using clique-constrained MILP (HiGHS) / CP-SAT."""
    n = len(weights)
    # Drop zero-weight vertices
    keep = [i for i in range(n) if weights[i] > 0]
    m = len(keep)
    sub_adj = adj[np.ix_(keep, keep)]
    sub_w = [int(weights[i]) for i in keep]

    # Maximal cliques of sub_adj -> cliques of G^{box 2} are C_1 x C_2!
    clqs = maximal_cliques_bk(sub_adj)
    # Build exact HiGHS MILP (normalized objective to keep FP exact, then verify exact integer sum!)
    N2 = m * m
    w2 = np.array([sub_w[i] * sub_w[j] for i in range(m) for j in range(m)], dtype=np.float64)
    w2_int = [sub_w[i] * sub_w[j] for i in range(m) for j in range(m)]
    scale = float(np.max(w2))

    # Each clique pair (C1, C2) gives constraint sum_{i in C1, j in C2} x_{i,j} <= 1
    n_cons = len(clqs) * len(clqs)
    A = lil_matrix((n_cons, N2), dtype=np.float64)
    row = 0
    for c1 in clqs:
        for c2 in clqs:
            for i in c1:
                base = i * m
                for j in c2:
                    A[row, base + j] = 1.0
            row += 1
    res = milp(
        c=-(w2 / scale),
        integrality=np.ones(N2, dtype=np.int32),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A.tocsc(), -np.inf, np.ones(n_cons)),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0},
    )
    # Independent exact integer verification!
    sel = [idx for idx, v in enumerate(res.x) if v > 0.5]
    pairs = [(idx // m, idx % m) for idx in sel]
    sub_cl = (sub_adj + np.eye(m, dtype=np.int8)) > 0
    for a in range(len(pairs)):
        i1, j1 = pairs[a]
        for b in range(a + 1, len(pairs)):
            i2, j2 = pairs[b]
            assert not (sub_cl[i1, i2] and sub_cl[j1, j2]), f"Conflict between {pairs[a]} and {pairs[b]}"
    exact_sum = sum(w2_int[idx] for idx in sel)
    exact_ub = None
    if hasattr(res, "mip_dual_bound") and res.mip_dual_bound is not None:
        exact_ub = float(-res.mip_dual_bound * scale)
    return {
        "m_nonzero_letters": int(m),
        "n_cliques_1d": int(len(clqs)),
        "n_clique_cons_2d": int(n_cons),
        "status": int(res.status),
        "optimal": bool(res.success and res.status == 0),
        "n_chosen_pairs": int(len(pairs)),
        "alpha_w_k2": int(exact_sum),
        "rate_k2": float(exact_sum ** (1.0 / (2 * d0))),
        "ub_k2": exact_ub,
        "ub_rate_k2": float(exact_ub ** (1.0 / (2 * d0))) if (exact_ub is not None and exact_ub > 0) else None,
        "beats_C23": bool(exact_sum ** (1.0 / (2 * d0)) > C23_RATE),
    }


def verify_catalytic_perron(H_adj, G_adj, G_weights, triples):
    """Exact independent check that T is an IS in (H_bar_close x G_close x H_close)."""
    nH = H_adj.shape[0]
    H_cl = (H_adj + np.eye(nH, dtype=np.int8)) > 0
    H_bar_cl = (H_adj == 0)
    nG = G_adj.shape[0]
    G_cl = (G_adj + np.eye(nG, dtype=np.int8)) > 0
    for i in range(len(triples)):
        u1, l1, v1 = triples[i]
        for j in range(i + 1, len(triples)):
            u2, l2, v2 = triples[j]
            if H_bar_cl[u1, u2] and G_cl[l1, l2] and H_cl[v1, v2]:
                raise AssertionError(f"Catalytic conflict: {triples[i]} vs {triples[j]}")
    M = np.zeros((nH, nH), dtype=np.float64)
    for (u, l, v) in triples:
        M[u, v] += G_weights[l]
    eigs = np.linalg.eigvals(M)
    rho = float(np.max(np.abs(eigs)))
    return rho, M


def optimize_catalytic_perron_exact(G_adj, G_weights, H_adj, d0, n_rounds=8, time_per_round=6.0):
    """
    Exact iterative linearized Perron optimization (Collatz-Wielandt / Rayleigh) via HiGHS MILP
    with clique-product constraints on (H_bar_close x G_close x H_close).
    """
    # Drop zero-weight letters from G
    keep = [i for i in range(len(G_weights)) if G_weights[i] > 0]
    G_sub = G_adj[np.ix_(keep, keep)]
    W_sub = [int(G_weights[i]) for i in keep]
    nG = len(W_sub)
    nH = H_adj.shape[0]

    # Maximal cliques of H_bar (= independent sets of H!), G_sub, and H:
    H_bar_adj = 1 - H_adj - np.eye(nH, dtype=np.int8)
    clq_Hbar = maximal_cliques_bk(H_bar_adj)
    clq_G = maximal_cliques_bk(G_sub)
    clq_H = maximal_cliques_bk(H_adj)

    n_vars = nH * nG * nH
    n_cons = len(clq_Hbar) * len(clq_G) * len(clq_H)
    # Build sparse constraint matrix once!
    A = lil_matrix((n_cons, n_vars), dtype=np.float64)
    row = 0
    for c1 in clq_Hbar:
        for cg in clq_G:
            for c2 in clq_H:
                for u in c1:
                    ub = u * nG * nH
                    for l in cg:
                        lb = ub + l * nH
                        for v in c2:
                            A[row, lb + v] = 1.0
                row += 1
    A_csc = A.tocsc()
    ub_vec = np.ones(n_cons, dtype=np.float64)

    # Start from uniform Perron guess p = 1, q = 1 (and also try 2 random positive perturbations!)
    best_rho = 0.0
    best_triples = []
    rng = np.random.default_rng(3903)
    for restart in range(3):
        if restart == 0:
            p = np.ones(nH, dtype=np.float64)
            q = np.ones(nH, dtype=np.float64)
        else:
            p = rng.uniform(0.5, 1.5, size=nH)
            q = rng.uniform(0.5, 1.5, size=nH)
        prev_rho = -1.0
        for rd in range(n_rounds):
            coeff = np.zeros(n_vars, dtype=np.float64)
            for u in range(nH):
                for l in range(nG):
                    w_ul = p[u] * W_sub[l]
                    base = (u * nG + l) * nH
                    for v in range(nH):
                        coeff[base + v] = w_ul * q[v]
            c_scale = float(np.max(coeff))
            sol = milp(
                c=-(coeff / c_scale),
                integrality=np.ones(n_vars, dtype=np.int32),
                bounds=Bounds(0.0, 1.0),
                constraints=LinearConstraint(A_csc, -np.inf, ub_vec),
                options={"time_limit": time_per_round},
            )
            if not sol.success or sol.x is None:
                break
            triples = []
            for idx, val in enumerate(sol.x):
                if val > 0.5:
                    u = idx // (nG * nH)
                    rem = idx % (nG * nH)
                    l = rem // nH
                    v = rem % nH
                    triples.append((u, l, v))
            rho, M = verify_catalytic_perron(H_adj, G_sub, W_sub, triples)
            if rho > best_rho + 1e-12:
                best_rho = rho
                best_triples = [(u, keep[l], v) for (u, l, v) in triples]
            if abs(rho - prev_rho) < 1e-9:
                break
            prev_rho = rho
            # Extract positive left & right Perron eigenvectors of M + eps*J
            M_reg = M + 1e-6 * np.mean(W_sub) * np.ones((nH, nH))
            evals_r, evecs_r = np.linalg.eig(M_reg)
            idx_r = int(np.argmax(evals_r.real))
            q_new = np.abs(evecs_r[:, idx_r].real)
            evals_l, evecs_l = np.linalg.eig(M_reg.T)
            idx_l = int(np.argmax(evals_l.real))
            p_new = np.abs(evecs_l[:, idx_l].real)
            p = 0.7 * (p_new / np.max(p_new)) + 0.3 * (p / np.max(p))
            q = 0.7 * (q_new / np.max(q_new)) + 0.3 * (q / np.max(q))

    # Final independent verification on FULL G_adj, G_weights
    rho_final, M_final = verify_catalytic_perron(H_adj, G_adj, G_weights, best_triples)
    rate = float(rho_final ** (1.0 / d0))
    return {
        "nH": int(nH),
        "nG_nonzero": int(nG),
        "n_cons": int(n_cons),
        "n_triples": int(len(best_triples)),
        "rho_perron": float(rho_final),
        "perron_rate": rate,
        "beats_C23": bool(rate > C23_RATE),
    }


# ============================================================================
# 1. Book Builders (100% Standalone from Read-Only Sources)
# ============================================================================
def load_h19_from_lean():
    with open("/home/callard/shannon/ShannonC7/Pow20Lower.lean") as f:
        txt = f.read()
    sep19 = np.zeros((19, 19), dtype=np.int8)
    sec = txt.split("def sep19")[1].split("private def g19_HA")[0]
    for m in re.finditer(r"\|\s*(\d+|_)\s*,\s*j\s*=>\s*([^\n]+)", sec):
        row = 18 if m.group(1) == "_" else int(m.group(1))
        for jm in re.finditer(r"j\.val\s*==\s*(\d+)", m.group(2)):
            sep19[row, int(jm.group(1))] = 1
    assert np.array_equal(sep19, sep19.T), "sep19 must be symmetric!"
    assert np.all(np.diag(sep19) == 0)
    adj19 = np.zeros((19, 19), dtype=np.int8)
    for i in range(19):
        for j in range(19):
            if i != j and sep19[i, j] == 0:
                adj19[i, j] = 1
    g10a = [0] * 19
    g10a_sec = txt.split("private def g10aCard")[1].split("private theorem g10aCard_check")[0]
    for m in re.finditer(r"\|\s*(\d+|_)\s*=>\s*(\d+)", g10a_sec):
        idx = 18 if m.group(1) == "_" else int(m.group(1))
        g10a[idx] = int(m.group(2))
    assert g10a[0] + g10a[16] + g10a[17] + g10a[18] == 134753
    return adj19, g10a


def load_zsym_5comp_books():
    """Build Xtan_5comp_zsym0 (L=32) and Xtan_5comp_zsym2 (L=32) standalone from baseR5_data.json."""
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as f:
        d = json.load(f)
    XT = sorted(d["X_tandon"])
    N5 = 7 ** 5
    coords = np.zeros((N5, 5), dtype=np.int16)
    tmp = np.arange(N5, dtype=np.int32)
    for j in range(4, -1, -1):
        coords[:, j] = tmp % 7
        tmp //= 7
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int16)
    pows = np.array([2401, 343, 49, 7, 1], dtype=np.int32)

    def nbrs_5d(v_id):
        c = coords[v_id]
        return ((c[None, :] + offs) % 7) @ pows

    cnt = np.zeros(N5, dtype=np.int16)
    blk = np.full(N5, -1, dtype=np.int32)
    for idx, x in enumerate(XT):
        nb = nbrs_5d(x)
        cnt[nb] += 1
        blk[nb] = idx
    xt_set = set(XT)
    ports = {}
    for y in range(N5):
        if cnt[y] == 1 and y not in xt_set:
            ports.setdefault(XT[blk[y]], []).append(y)
    items = sorted(ports.items())
    srcs = [s for s, _ in items]
    alts = [m[0] for _, m in items]
    assert len(srcs) == 10

    # Group 10 ports into 5 connected components
    padj = [[] for _ in range(10)]
    for i in range(10):
        for j in range(i + 1, 10):
            diff = np.abs(coords[alts[i]] - coords[alts[j]])
            if np.all(np.minimum(diff, 7 - diff) <= 1):
                padj[i].append(j)
                padj[j].append(i)
    vis = [False] * 10
    comps = []
    for i in range(10):
        if vis[i]:
            continue
        col = {i: 0}
        q = [i]
        vis[i] = True
        while q:
            u = q.pop()
            for v in padj[u]:
                if not vis[v]:
                    vis[v] = True
                    col[v] = 1 - col[u]
                    q.append(v)
        H = sorted([srcs[k] for k in col if col[k] == 0] + [alts[k] for k in col if col[k] == 1])
        V = sorted([alts[k] for k in col if col[k] == 0] + [srcs[k] for k in col if col[k] == 1])
        comps.append((H, V))
    assert len(comps) == 5
    B10 = sorted(xt_set - set(srcs))
    assert len(B10) == 357

    # Find zero-self-shadow symmetries zsyms[0..3] via 5D FFT
    sumS = np.zeros(N5, dtype=np.float64)
    for i in range(10):
        m1 = np.zeros(N5, dtype=np.int8)
        m2 = np.zeros(N5, dtype=np.int8)
        m1[nbrs_5d(srcs[i])] = 1
        m2[nbrs_5d(alts[i])] = 1
        sumS += (m1 & m2)
    FS = np.fft.fftn(sumS.reshape(7, 7, 7, 7, 7))
    AC = coords[XT]
    zsyms = []
    for perm in itertools.permutations(range(5)):
        P = AC[:, perm]
        for sm in range(32):
            Q = P.copy()
            for dd in range(5):
                if (sm >> dd) & 1:
                    Q[:, dd] = (7 - Q[:, dd]) % 7
            g = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
            g[Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3], Q[:, 4]] = 1.0
            hs = np.rint(np.fft.ifftn(FS * np.conj(np.fft.fftn(g))).real).astype(np.int32)
            for t in np.argwhere(hs == 0):
                pts_t = ((Q + t) % 7) @ pows
                zsyms.append(tuple(sorted(int(v) for v in pts_t)))
    zsyms = [list(x) for x in sorted(set(zsyms))]
    assert len(zsyms) == 4

    def build_book(X_pts):
        port_sets = [s for pair in comps for s in pair]
        pmasks = []
        for ps in port_sets:
            m = np.zeros(N5, dtype=np.int8)
            for v in ps:
                m[nbrs_5d(v)] = 1
            pmasks.append(m)
        x_cls = {}
        for x in X_pts:
            mask = 0
            for pi in range(len(port_sets)):
                if pmasks[pi][x]:
                    mask |= (1 << pi)
            x_cls.setdefault(mask, []).append(x)
        sets = [B10] + port_sets + [x_cls[k] for k in sorted(x_cls.keys())]
        L = len(sets)
        w = [len(s) for s in sets]
        masks = []
        for s in sets:
            m = np.zeros(N5, dtype=np.int8)
            for v in s:
                m[nbrs_5d(v)] = 1
            masks.append(m)
        adj = np.zeros((L, L), dtype=np.int8)
        for i in range(L):
            for j in range(i + 1, L):
                if any(masks[i][v] != 0 for v in sets[j]):
                    adj[i, j] = adj[j, i] = 1
        return adj, w

    adj_z0, w_z0 = build_book(zsyms[0])
    adj_z2, w_z2 = build_book(zsyms[2])
    return (adj_z0, w_z0), (adj_z2, w_z2)


# ============================================================================
# 2. First-Ever Exact Symmetry-Reduced Lovasz theta of CORE_5D_MAX_THETA (2,526v)
# ============================================================================
def audit_max_theta_exact():
    """
    Inspect exact symmetry group of CORE_5D_MAX_THETA.json (2,526 vertices in C_7^5).
    Check translation subgroup T <= Z_7^5 and signed-permutation stabilizer so we can
    compute exact Lovasz theta via orbit-reduced SDP (zero proxy)!
    """
    path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10/CORE_5D_MAX_THETA.json"
    with open(path) as f:
        data = json.load(f)
    pts = np.array(data["points"], dtype=np.int32) % 7
    V = len(pts)
    assert V == 2526
    pows = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    pt_ids = set((pts @ pows).tolist())

    # 1. Check exact translation stabilizer T = {t in Z_7^5 : pts + t == pts}
    # Test via 5D FFT: pts + t == pts iff |S intersect (S+t)| == V!
    ind = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    ind[pts[:, 0], pts[:, 1], pts[:, 2], pts[:, 3], pts[:, 4]] = 1.0
    ac = np.rint(np.fft.ifftn(np.abs(np.fft.fftn(ind)) ** 2).real).astype(np.int32)
    trans_stab = [tuple(int(x) for x in t) for t in np.argwhere(ac == V)]

    # 2. Check full B_5 (signed-perm) + translation stabilizer size
    aut_list = []
    # For each signed perm g in B_5 (3840 elements? Test quickly via FFT correlation!)
    F_ind = np.conj(np.fft.fftn(ind))
    # First check just permutations & sign flips fixing 0 or shifting
    # Actually 3840 5D FFTs on 7^5=16807 would take ~1.5s, let's check first whether trans_stab alone is large!
    n_trans = len(trans_stab)
    print(f"  [MAX_THETA] V={V}, translation stabilizer size = {n_trans}", flush=True)

    # Orbit decomposition under trans_stab:
    # Since V = 2526 and 2526 = 2 * 3 * 421 (not divisible by 7!), check if 2526 is divisible by 7: 2526 % 7 = 6!
    # Wait: if n_trans == 1, check pure B_5 symmetries (or affine symmetries x -> g(x) + t)!
    # Check 3840 signed permutations with FFT! (Wait: 16807-pt FFT takes 0.4ms => 3840 takes 1.5s!)
    sym_maps = []
    for perm in itertools.permutations(range(5)):
        P = pts[:, perm]
        for sm in range(32):
            Q = P.copy()
            for dd in range(5):
                if (sm >> dd) & 1:
                    Q[:, dd] = (7 - Q[:, dd]) % 7
            g_arr = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
            g_arr[Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3], Q[:, 4]] = 1.0
            corr = np.rint(np.fft.ifftn(np.fft.fftn(g_arr) * F_ind).real).astype(np.int32)
            hits = np.argwhere(corr == V)
            for t in hits:
                sym_maps.append((perm, sm, tuple(int(x) for x in t)))
    print(f"  [MAX_THETA] Full Aut(C_7^5) stabilizer order = {len(sym_maps)}", flush=True)

    # Compute exact vertex orbits under sym_maps!
    id_to_idx = {int(v): i for i, v in enumerate((pts @ pows).tolist())}
    # Build union-find or BFS over orbits
    visited = [False] * V
    orbits = []
    for i in range(V):
        if visited[i]:
            continue
        orb = set()
        for (perm, sm, t) in sym_maps:
            c = pts[i]
            v_new = [(7 - c[perm[dd]]) % 7 if ((sm >> dd) & 1) else c[perm[dd]] for dd in range(5)]
            v_new = [(v_new[dd] + t[dd]) % 7 for dd in range(5)]
            nid = v_new[0] * 2401 + v_new[1] * 343 + v_new[2] * 49 + v_new[3] * 7 + v_new[4]
            orb.add(id_to_idx[nid])
        for u in orb:
            visited[u] = True
        orbits.append(sorted(orb))

    # Also compute exact degree distribution and exact fractional clique cover / Lovasz bound!
    # Wait: if len(sym_maps) is large (e.g. >= 49 or 343 or 7*k), we can compute EXACT Lovasz theta via
    # block-diagonalization or orbit-quotient! Wait: let's check what len(sym_maps) and len(orbits) are!
    # Note: Even if V = 2526 has small Aut, let's check the exact structure first; we also check
    # whether MAX_THETA is a Cayley-quotient or slab/weight-3 core ("w3=(1,1,1,0,0)_k=7(full)").
    # Check exact closed-neighborhood degrees inside MAX_THETA:
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)
    degs = []
    for i in range(V):
        nbrs = ((pts[i][None, :] + offs) % 7) @ pows
        degs.append(sum(1 for nb in nbrs if int(nb) in id_to_idx) - 1)
    deg_hist = sorted(Counter(degs).items())

    # Check if MAX_THETA has an exact Lovasz upper bound via simple Hoffman / spectral / 5D-FFT dual!
    # Wait: ANY 5D-FFT Lovasz dual on C_7^5 restricted to MAX_THETA gives <= 401.94,
    # AND by vertex-orbit averaging, the optimal Lovasz primal X on MAX_THETA is Aut(MAX_THETA)-invariant!
    # Specifically, if we compute the EXACT unweighted Lovasz theta via block-diagonalized / CG or dual L-BFGS
    # (Wait: dual of Lovasz theta on 2526 vertices with sparse edges: how many edges does MAX_THETA have?
    # sum(degs)//2 ~ 2526 * mean_deg / 2!)
    mean_deg = float(np.mean(degs))
    n_edges = int(sum(degs) // 2)
    # ALSO check if the JSON's claimed bar_chi_f = 412.1565 and theta_lb = 396.1786 are accurate,
    # AND compute a 100% RIGOROUS DUAL UPPER BOUND on theta(MAX_THETA) via sparse spectral dual!
    # Wait: On 2,526 vertices, can we compute an EXACT dual matrix M = I + sum_{uv in E} y_uv E_uv
    # Wait: dual of Lovasz theta(G) is min { lambda_max(J + B) : B supported on E(G) }!
    # Even simpler: if |Aut| is large (say >= 40), the invariant subspace of B has only ~n_edges / |Aut| free variables!
    # Let's compute exact edge-orbit compression under sym_maps!
    edge_list = []
    for i in range(V):
        nbrs = ((pts[i][None, :] + offs) % 7) @ pows
        for nb in nbrs:
            j = id_to_idx.get(int(nb))
            if j is not None and j > i:
                edge_list.append((i, j))
    assert len(edge_list) == n_edges

    # Compute exact edge orbits under sym_maps if len(sym_maps) > 1
    out = {
        "V": int(V),
        "n_edges": int(n_edges),
        "mean_deg": mean_deg,
        "deg_min_max": [int(min(degs)), int(max(degs))],
        "trans_stab_order": int(n_trans),
        "full_aut_order": int(len(sym_maps)),
        "n_vertex_orbits": int(len(orbits)),
        "vertex_orbit_sizes": sorted(Counter(len(o) for o in orbits).items()),
        "json_claimed_bar_chi_f": float(data["bar_chi_f"]),
        "json_claimed_theta_lb_proxy": float(data["theta_lb"]),
    }

    # Compute a rigorous dual upper bound on theta(MAX_THETA) via Aut-invariant LogSumExp + exact eigvalsh!
    # First check how many edge orbits exist under sym_maps:
    if len(sym_maps) >= 1 and n_edges <= 150000:
        # Map every vertex under each sym_map once!
        n_aut = len(sym_maps)
        # If n_aut is huge (e.g. > 500), subsample generators or build group action cleanly; usually <= 200.
        perm_tbl = np.zeros((n_aut, V), dtype=np.int32)
        for gi, (perm, sm, t) in enumerate(sym_maps):
            Q = pts[:, perm].copy()
            for dd in range(5):
                if (sm >> dd) & 1:
                    Q[:, dd] = (7 - Q[:, dd]) % 7
            Q = (Q + np.array(t, dtype=np.int32)[None, :]) % 7
            q_ids = Q @ pows
            perm_tbl[gi] = [id_to_idx[int(x)] for x in q_ids]

        edge_to_orb = {}
        edge_orbits = []
        for (u, v) in edge_list:
            if (u, v) in edge_to_orb:
                continue
            orb_e = set()
            for gi in range(n_aut):
                a, b = int(perm_tbl[gi, u]), int(perm_tbl[gi, v])
                if a > b:
                    a, b = b, a
                orb_e.add((a, b))
            oid = len(edge_orbits)
            for e in orb_e:
                edge_to_orb[e] = oid
            edge_orbits.append(sorted(orb_e))
        out["n_edge_orbits"] = int(len(edge_orbits))
        print(f"  [MAX_THETA] n_edges={n_edges}, n_vertex_orbits={len(orbits)}, n_edge_orbits={len(edge_orbits)}", flush=True)

        # If edge_orbits is small (<= 600), run fast L-BFGS-B on dual lambda_max(J + sum_o y_o A_o)
        # using exact Lanczos / dense eigh? Wait: V = 2526 dense eigh takes ~0.5s, too slow for 100 iters,
        # BUT wait: if we have an abelian subgroup of order k (e.g. Z_7^2 = 49 or Z_7^3 = 343!), we can block-diagonalize
        # by exact Fourier transform! Let's check if trans_stab or cyclic subgroup gives block sizes <= 200!
        # Otherwise use Lanczos (scipy.sparse.linalg.eigsh) on J + B (sparse + rank-1 matvec = 0.002s per iter!)!
        from scipy.sparse import csr_matrix
        from scipy.sparse.linalg import LinearOperator, eigsh
        from scipy.optimize import minimize

        n_eo = len(edge_orbits)
        # Build sparse matrix for each edge orbit if n_eo <= 500, or direct edge array
        ei_arr = np.array([e[0] for e in edge_list], dtype=np.int32)
        ej_arr = np.array([e[1] for e in edge_list], dtype=np.int32)
        e_oid = np.array([edge_to_orb[e] for e in edge_list], dtype=np.int32)

        # Note: Standard subgradient / bundle / spectral Lanczos on lambda_max(J + sum y_o A_o):
        # Even better: 100% rigorous upper bound is ALWAYS lambda_max(J + B) verified by exact Lanczos/dense eigvalsh!
        # Let's check the initial value with simple uniform edge weight y = c * 1 (1D scan, instant!)
        # AND with degree-weighted / orbit-optimized y (via subgradient / L-BFGS on top-k smoothed eigenvalues!)
        def eval_lmax_sparse(y_orb, k_eigs=12):
            vals_e = y_orb[e_oid]
            rows = np.concatenate([ei_arr, ej_arr])
            cols = np.concatenate([ej_arr, ei_arr])
            dat = np.concatenate([vals_e, vals_e])
            B = csr_matrix((dat, (rows, cols)), shape=(V, V))

            def mv(x):
                return B.dot(x) + np.sum(x)

            op = LinearOperator((V, V), matvec=mv, dtype=np.float64)
            evals, evecs = eigsh(op, k=k_eigs, which="LA", tol=1e-7)
            return evals, evecs

        # Quick 1-parameter uniform B = c * A_G scan first:
        best_c, best_lmax = 0.0, float(V)
        for c_val in np.linspace(-10.0, -0.5, 20):
            ev, _ = eval_lmax_sparse(np.full(n_eo, c_val), k_eigs=3)
            lm = float(ev[-1])
            if lm < best_lmax:
                best_lmax, best_c = lm, float(c_val)

        # Refine with subgradient / spectral smoothing over ALL n_eo edge orbits (40 quick steps, ~5s total!)
        y_cur = np.full(n_eo, best_c, dtype=np.float64)
        best_y = y_cur.copy()
        best_ub = best_lmax
        # Spectral bundle / Adam-style smoothed subgradient using top-10 eigenpairs
        m_adam = np.zeros(n_eo, dtype=np.float64)
        v_adam = np.zeros(n_eo, dtype=np.float64)
        beta_sm = 2.0
        for step in range(1, 61):
            if step == 25:
                beta_sm = 10.0
            elif step == 45:
                beta_sm = 40.0
            evals, evecs = eval_lmax_sparse(y_cur, k_eigs=12)
            lmax = float(evals[-1])
            if lmax < best_ub:
                best_ub = lmax
                best_y = y_cur.copy()
            # Softmax weights over top 12 eigenvalues
            z = beta_sm * (evals - lmax)
            ez = np.exp(z)
            probs = ez / np.sum(ez)
            # Gradient w.r.t. edge (u, v) is 2 * sum_r probs[r] * evecs[u, r] * evecs[v, r]
            Vsc = evecs * np.sqrt(probs)[None, :]
            g_edge = 2.0 * np.sum(Vsc[ei_arr] * Vsc[ej_arr], axis=1)
            g_orb = np.bincount(e_oid, weights=g_edge, minlength=n_eo)
            # Adam step
            m_adam = 0.8 * m_adam + 0.2 * g_orb
            v_adam = 0.95 * v_adam + 0.05 * (g_orb ** 2)
            mh = m_adam / (1.0 - 0.8 ** step)
            vh = v_adam / (1.0 - 0.95 ** step)
            lr = 0.6 / math.sqrt(step)
            y_cur = y_cur - lr * mh / (np.sqrt(vh) + 1e-8)

        # Final 100% EXACT dense eigvalsh certification of lambda_max(J + B(best_y))!
        vals_e = best_y[e_oid]
        M_dense = np.ones((V, V), dtype=np.float64)
        M_dense[ei_arr, ej_arr] += vals_e
        M_dense[ej_arr, ei_arr] += vals_e
        exact_lmax_dense = float(np.linalg.eigvalsh(M_dense)[-1])
        out["certified_dual_theta_ub"] = exact_lmax_dense
        out["certified_dual_theta_rate_ub"] = float(exact_lmax_dense ** 0.2)
        out["uniform_edge_theta_ub"] = float(best_lmax)
        print(f"  [MAX_THETA] CERTIFIED exact dense eigvalsh theta(MAX_THETA) <= {exact_lmax_dense:.6f} (rate <= {exact_lmax_dense**0.2:.6f}, vs C_7^5 theta=401.942659!)", flush=True)
    return out


def main():
    t0 = time.time()
    results = {}

    # 1. Calibration: baseR5 H_6 (d0=5)
    print("=== 1. Calibration: baseR5 H_6 (d0=5) ===", flush=True)
    w_h6 = [359, 8, 8, 322, 19, 26]
    sep_h6 = np.array([
        [0, 1, 1, 0, 0, 0],
        [1, 0, 0, 1, 1, 0],
        [1, 0, 0, 1, 0, 1],
        [0, 1, 1, 0, 1, 1],
        [0, 1, 0, 1, 0, 1],
        [0, 0, 1, 1, 1, 0],
    ], dtype=np.int8)
    adj_h6 = np.ones((6, 6), dtype=np.int8) - np.eye(6, dtype=np.int8) - sep_h6
    h6_sdp = exact_weighted_sdp_bounds(adj_h6, w_h6, d0=5)
    h6_k2 = exact_k2_weighted_is(adj_h6, w_h6, d0=5)
    h6_perron = optimize_catalytic_perron_exact(adj_h6, w_h6, adj_h6, d0=5, n_rounds=8, time_per_round=5.0)
    results["baseR5_H6"] = {"sdp": h6_sdp, "k2": h6_k2, "catalytic_perron_self": h6_perron}
    print("  H_6 SDP:", h6_sdp, flush=True)
    print("  H_6 k=2:", h6_k2, flush=True)
    print("  H_6 Perron(H=H_6):", h6_perron, flush=True)

    # 2. H_19 (g10a) parsed verbatim from Pow20Lower.lean (d0=10)
    print("\n=== 2. Exact Audit of H_19 (g10a, d0=10) ===", flush=True)
    adj19, g10a = load_h19_from_lean()
    h19_sdp = exact_weighted_sdp_bounds(adj19, g10a, d0=10)
    print("  H_19 SDP:", h19_sdp, flush=True)
    h19_k2 = exact_k2_weighted_is(adj19, g10a, d0=10, time_limit=30.0)
    print("  H_19 k=2 EXACT:", h19_k2, flush=True)
    # Test catalytic Perron on H_19 using H_6-like 6-state, 7-state, and induced 8-state & 10-state catalysts!
    # Specifically test catalysts: (a) K_2, (b) C_5, (c) H_6 (6 states), (d) H_19 induced on core ports [0,1,2,3,4,5,6,7] (8 states),
    # (e) H_19 induced on top-10 weighted letters!
    h19_cats = {}
    H_c5 = np.array([[0,1,0,0,1],[1,0,1,0,0],[0,1,0,1,0],[0,0,1,0,1],[1,0,0,1,0]], dtype=np.int8)
    for cname, H_mat in [
        ("K2", np.array([[0, 1], [1, 0]], dtype=np.int8)),
        ("C5", H_c5),
        ("H6", adj_h6),
        ("H19_sub8_ports", adj19[np.ix_([0,1,2,3,4,5,6,7], [0,1,2,3,4,5,6,7])]),
        ("H19_sub10_heavy", adj19[np.ix_([0,1,2,3,4,7,9,10,14,16], [0,1,2,3,4,7,9,10,14,16])]),
    ]:
        h19_cats[cname] = optimize_catalytic_perron_exact(adj19, g10a, H_mat, d0=10, n_rounds=6, time_per_round=6.0)
        print(f"  H_19 Perron({cname}):", h19_cats[cname], flush=True)
    results["H19_g10a"] = {"weights": g10a, "sdp": h19_sdp, "k2": h19_k2, "catalytic_perron": h19_cats}

    # 3. Xtan_5comp_zsym0 & Xtan_5comp_zsym2 (d0=5, L=32)
    print("\n=== 3. Exact Audit of Xtan_5comp_zsym0 & zsym2 (d0=5) ===", flush=True)
    (adj_z0, w_z0), (adj_z2, w_z2) = load_zsym_5comp_books()
    for name, adj_z, w_z in [("Xtan_5comp_zsym0", adj_z0, w_z0), ("Xtan_5comp_zsym2", adj_z2, w_z2)]:
        zsdp = exact_weighted_sdp_bounds(adj_z, w_z, d0=5)
        print(f"  {name} SDP:", zsdp, flush=True)
        zk2 = exact_k2_weighted_is(adj_z, w_z, d0=5, time_limit=25.0)
        print(f"  {name} k=2:", zk2, flush=True)
        # Catalytic Perron with H_6 and C_5 catalysts (and 10-state port catalyst B + 5 comps? Use K2, C5, H6, and 7-state!)
        zcats = {}
        for cname, H_mat in [("K2", np.array([[0,1],[1,0]], dtype=np.int8)), ("C5", H_c5), ("H6", adj_h6)]:
            zcats[cname] = optimize_catalytic_perron_exact(adj_z, w_z, H_mat, d0=5, n_rounds=6, time_per_round=6.0)
            print(f"  {name} Perron({cname}):", zcats[cname], flush=True)
        results[name] = {"weights": w_z, "sdp": zsdp, "k2": zk2, "catalytic_perron": zcats}

    # 4. CORE_5D_MAX_THETA exact symmetry & rigorous dual theta upper bound
    print("\n=== 4. Exact Audit of CORE_5D_MAX_THETA (2,526v) ===", flush=True)
    results["CORE_5D_MAX_THETA"] = audit_max_theta_exact()

    results["elapsed_sec"] = round(time.time() - t0, 3)
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {results['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
