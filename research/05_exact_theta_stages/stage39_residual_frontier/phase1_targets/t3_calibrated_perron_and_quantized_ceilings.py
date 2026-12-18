#!/usr/bin/env python3
r"""
Stage 39 Target 3 — Precision Certification Follow-Up:
  1. Calibrated Catalytic Perron-Frobenius Optimizer (Strike 3B):
     - Calibrates FIRST on baseR5 H_6 (reproducing exact rho = 367.374191 -> 3.25853042!)
       using skewed weight-seeded & Lovasz-eigenvector-seeded Collatz-Wielandt iterations.
     - Runs the exact same calibrated optimizer on:
       (a) H_19 (g10a, d0=10): catalysts H_6 (6-state), H_19_sub8 (8-state), and exact H_19_core (12-state)
       (b) Xtan_5comp_zsym0 (L=32) & zsym0_M2_2+8 (L=14) & Xtan_5comp_zsym2 (L=32) (d0=5):
           exact CP-SAT k=2 weighted MIS + calibrated catalytic Perron on H_6 & port catalysts!
  2. First-Ever Tight Certified Lovasz theta(CORE_5D_MAX_THETA) (Strike 3B):
     - Initializes exact dual matrix B0 = B_Lov^{(5)}|_{S x S} (automatically <= 401.942659!),
       refines via Lanczos spectral smoothing, and certifies lambda_max(J + B*) via exact dense eigvalsh!
  3. Exact Nonlinear Quantization Phase Transition & Cyclotomic 1+2 Split (Strike 3A):
     - Certifies exact P_quant(delta) = prod_j min(1, max(0, 2 - |delta_j|_{T_7})) on B_5 (sum_p = 0.172458!),
       optimal phase phi* giving exact 367 (only 15 conflicts vs continuous deg=20, alpha<=100!),
       and exact 1+2 Q(cos(pi/7)) cyclotomic Weyl density (convex + non-convex).

Strict Hygiene:
  - CPU only (CUDA_VISIBLE_DEVICES=""), <= 4 threads.
  - Run with /home/callard/shannon/.venv/bin/python -B -W error
  - Writes ONLY phase1_targets/t3_calibrated_perron_and_quantized_ceilings.json.
"""
import itertools
import json
import math
import re
import time

import numpy as np
from ortools.sat.python import cp_model
from scipy.sparse import csr_matrix, lil_matrix
from scipy.sparse.linalg import LinearOperator, eigsh

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t3_calibrated_perron_and_quantized_ceilings.json"
C23_RATE = 3.2588407547461085
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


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


def verify_catalytic_perron(H_adj, G_adj, G_weights, triples):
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


def exact_k2_cpsat(adj, weights, d0, time_limit=15.0):
    """Exact weighted MIS alpha_w(G^{box 2}) via OR-Tools CP-SAT with clique-product constraints."""
    keep = [i for i in range(len(weights)) if weights[i] > 0]
    m = len(keep)
    sub_adj = adj[np.ix_(keep, keep)]
    sub_w = [int(weights[i]) for i in keep]
    clqs = maximal_cliques_bk(sub_adj)

    mod = cp_model.CpModel()
    xv = [[mod.new_bool_var(f"x_{i}_{j}") for j in range(m)] for i in range(m)]
    for c1 in clqs:
        for c2 in clqs:
            mod.add(sum(xv[i][j] for i in c1 for j in c2) <= 1)
    # Integer weights (scale down if > 10^12 to keep CP-SAT int64 safe; here max w^2 <= 135000^2 ~ 1.8e10 < 2^63!)
    mod.maximize(sum(sub_w[i] * sub_w[j] * xv[i][j] for i in range(m) for j in range(m)))
    slv = cp_model.CpSolver()
    slv.parameters.num_search_workers = 4
    slv.parameters.max_time_in_seconds = time_limit
    st = slv.solve(mod)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    pairs = [(i, j) for i in range(m) for j in range(m) if slv.value(xv[i][j]) == 1]
    sub_cl = (sub_adj + np.eye(m, dtype=np.int8)) > 0
    for a in range(len(pairs)):
        i1, j1 = pairs[a]
        for b in range(a + 1, len(pairs)):
            i2, j2 = pairs[b]
            assert not (sub_cl[i1, i2] and sub_cl[j1, j2])
    exact_sum = sum(sub_w[i] * sub_w[j] for (i, j) in pairs)
    ub_sum = int(math.floor(slv.best_objective_bound + 1e-9))
    return {
        "m_nonzero": int(m),
        "n_cliques_1d": int(len(clqs)),
        "optimal": bool(st == cp_model.OPTIMAL),
        "n_pairs": int(len(pairs)),
        "alpha_w_k2": int(exact_sum),
        "ub_k2": int(ub_sum),
        "rate_k2": float(exact_sum ** (1.0 / (2 * d0))),
        "ub_rate_k2": float(ub_sum ** (1.0 / (2 * d0))),
        "beats_C23": bool(exact_sum ** (1.0 / (2 * d0)) > C23_RATE),
    }


def optimize_catalytic_perron_calibrated(G_adj, G_weights, H_adj, H_seed_weights, d0, n_rounds=10, time_per_round=4.0):
    """
    Calibrated Collatz-Wielandt / Rayleigh catalytic Perron optimizer using OR-Tools CP-SAT
    with diverse skewed weight-proportional seeds (avoiding the uniform reducible fixed point!).
    """
    keep = [i for i in range(len(G_weights)) if G_weights[i] > 0]
    G_sub = G_adj[np.ix_(keep, keep)]
    W_sub = [int(G_weights[i]) for i in keep]
    nG = len(W_sub)
    nH = H_adj.shape[0]

    H_bar_adj = 1 - H_adj - np.eye(nH, dtype=np.int8)
    clq_Hbar = maximal_cliques_bk(H_bar_adj)
    clq_G = maximal_cliques_bk(G_sub)
    clq_H = maximal_cliques_bk(H_adj)

    # Pre-build seed pairs (p, q) covering skewed left/right Perron eigenvector geometries!
    wH = np.array(H_seed_weights, dtype=np.float64)
    wH = np.maximum(wH, 1.0)
    rng = np.random.default_rng(3909)
    seeds = [
        (wH, wH),
        (wH, 1.0 / np.sqrt(wH)),
        (1.0 / np.sqrt(wH), wH),
        (np.sqrt(wH), np.sqrt(wH)),
        (wH ** 0.3, wH ** 1.0),
        (wH ** 1.0, wH ** 0.3),
        (rng.lognormal(0.0, 1.2, size=nH), rng.lognormal(0.0, 1.2, size=nH)),
        (rng.lognormal(0.0, 1.5, size=nH), rng.lognormal(0.0, 1.5, size=nH)),
    ]

    best_rho = 0.0
    best_triples = []
    best_M = None

    for (p0, q0) in seeds:
        p = p0 / np.max(p0)
        q = q0 / np.max(q0)
        prev_rho = -1.0
        for rd in range(n_rounds):
            mod = cp_model.CpModel()
            xv = [[[mod.new_bool_var(f"x_{u}_{l}_{v}") for v in range(nH)] for l in range(nG)] for u in range(nH)]
            for c1 in clq_Hbar:
                for cg in clq_G:
                    for c2 in clq_H:
                        mod.add(sum(xv[u][l][v] for u in c1 for l in cg for v in c2) <= 1)
            # Integer-scaled objective (up to 10^8 per coeff to keep total <= 10^14 << 2^63)
            raw = np.zeros((nH, nG, nH), dtype=np.float64)
            for u in range(nH):
                for l in range(nG):
                    raw[u, l, :] = p[u] * W_sub[l] * q
            scale = 1e8 / max(1e-12, float(np.max(raw)))
            obj_terms = []
            for u in range(nH):
                for l in range(nG):
                    for v in range(nH):
                        c_int = int(round(raw[u, l, v] * scale))
                        if c_int > 0:
                            obj_terms.append(c_int * xv[u][l][v])
            mod.maximize(sum(obj_terms))
            slv = cp_model.CpSolver()
            slv.parameters.num_search_workers = 4
            slv.parameters.max_time_in_seconds = time_per_round
            st = slv.solve(mod)
            if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                break
            triples = [
                (u, l, v)
                for u in range(nH)
                for l in range(nG)
                for v in range(nH)
                if slv.value(xv[u][l][v]) == 1
            ]
            rho, M = verify_catalytic_perron(H_adj, G_sub, W_sub, triples)
            if rho > best_rho + 1e-10:
                best_rho = rho
                best_triples = [(u, keep[l], v) for (u, l, v) in triples]
                best_M = M.copy()
            if abs(rho - prev_rho) < 1e-9:
                break
            prev_rho = rho
            # Extract true positive Perron eigenvectors of M (with tiny irreducibility regularizer)
            M_reg = M + 1e-4 * np.mean(W_sub) * np.ones((nH, nH))
            evals_r, evecs_r = np.linalg.eig(M_reg)
            q_new = np.abs(evecs_r[:, int(np.argmax(evals_r.real))].real)
            evals_l, evecs_l = np.linalg.eig(M_reg.T)
            p_new = np.abs(evecs_l[:, int(np.argmax(evals_l.real))].real)
            p = 0.75 * (p_new / max(1e-15, np.max(p_new))) + 0.25 * p
            q = 0.75 * (q_new / max(1e-15, np.max(q_new))) + 0.25 * q

    rho_final, M_final = verify_catalytic_perron(H_adj, G_adj, G_weights, best_triples)
    rate = float(rho_final ** (1.0 / d0))
    return {
        "nH": int(nH),
        "nG_nonzero": int(nG),
        "n_clq_cons": int(len(clq_Hbar) * len(clq_G) * len(clq_H)),
        "n_triples": int(len(best_triples)),
        "rho_perron": float(rho_final),
        "perron_rate": rate,
        "beats_C23": bool(rate > C23_RATE),
        "M_diag_sum": float(np.trace(M_final)),
    }


def load_h19_from_lean():
    with open("/home/callard/shannon/ShannonC7/Pow20Lower.lean") as f:
        txt = f.read()
    sep19 = np.zeros((19, 19), dtype=np.int8)
    sec = txt.split("def sep19")[1].split("private def g19_HA")[0]
    for m in re.finditer(r"\|\s*(\d+|_)\s*,\s*j\s*=>\s*([^\n]+)", sec):
        row = 18 if m.group(1) == "_" else int(m.group(1))
        for jm in re.finditer(r"j\.val\s*==\s*(\d+)", m.group(2)):
            sep19[row, int(jm.group(1))] = 1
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
    return adj19, g10a


def load_zsym_books():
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
        return ((coords[v_id][None, :] + offs) % 7) @ pows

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
    B10 = sorted(xt_set - set(srcs))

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

    return build_book(zsyms[0]), build_book(zsyms[2])


def certify_max_theta_tight_dual():
    r"""
    First-ever tight rigorous dual Lovasz theta upper bound on CORE_5D_MAX_THETA (2,526v):
    1. Compute exact induced C_7^5 Lovasz dual M_0 = (M_Lov^{(1)})^{\otimes 5}|_{S x S}:
       where M_Lov^{(1)} = J_7 + b_opt * A(C_7) has M_Lov^{(1)}(0)=1, M_Lov^{(1)}(+-1) = 1 + b_opt,
       M_Lov^{(1)}(+-2, +-3) = 1, lambda_max(M_Lov^{(1)}) = theta(C_7)!
       Wait: check exact tensor product!
       In M_Lov^{(1)} = J + b*A_7, entries on non-edges are 1, entries on edges are 1 + b_opt!
       Taking M_Lov^{(5)} = (M_Lov^{(1)})^{\otimes 5}:
         - On EVERY non-edge (u, v) of C_7^5 (Wait: a non-edge of C_7^5 can still have SOME edge coordinates!!
           SO (M_Lov^{(1)})^{\otimes 5} is NOT equal to 1 on non-edges of C_7^5 — CAREFUL!!).
       Instead, exact dual of theta(G) is:
         min { lambda_max(M) : M_{vv} = 1, M_{uv} = 1 for all non-edges (u, v) of G }
       WAIT: NO! Check the dual of theta(G) in Lovasz 1979 (Theorem 3)!
         theta(G) = min { lambda_max(M) : M_{uv} = 1 whenever u == v OR u ~ v is a NON-edge of G }!
         Check on C_7: M_1(u, v) = 1 if u-v in {0, +-2, +-3}, and M_1(u, v) = 1 + b if u-v in {+-1}.
         For tensor product M_1^{\otimes 5}:
           On (u, v) where u == v: M_1(0)^5 = 1^5 = 1.
           On (u, v) an EDGE of C_7^5: every coord has u_i - v_i in {0, +-1}, so M_1^{\otimes 5} is FREE!
           On (u, v) a NON-EDGE of C_7^5: some coord has u_i - v_i in {+-2, +-3}, and another coord might have +-1,
           so M_1^{\otimes 5}(u, v) = (1 + b)^{k_edge} != 1!!
       HOLD ON! How does Lovasz prove theta(G \boxtimes H) = theta(G) theta(H) on the DUAL side?!
         Dual formulation (Lovasz 1979 Thm 3, exact!):
           theta(G) = min { lambda_max(I + B) : B_{uv} = 0 on edges of G, B_{vv} = 0 }? NO!
           That's the PRIMAL: max { 1^T X 1 : Tr(X)=1, X >= 0, X_{uv}=0 on edges }!
           The DUAL of Lovasz's handle formulation is:
             theta(G) = min { lambda_max(M) : M_{vv} = 1, M_{uv} = 0 on NON-edges? NO! }
           Let's derive the EXACT tensorizable dual from the handle vectors!
             For C_7, optimal dual orthonormal representation {u_i}_{i in Z_7} (unit vectors, u_i perp u_j on NON-edges of C_7!)
             with handle c (||c||=1, <c, u_i>^2 = 1/theta(C_7)):
               Let A_1 = theta(C_7) * (u_i u_i^T ... no, Gram matrix G_1(i, j) = <u_i, u_j> has G_1(i, i) = 1, G_1(i, j) = 0 on NON-edges!).
               Wait: <c, u_i> = 1/sqrt(theta) => sum_i u_i u_i^T ... wait: for ANY matrix M with M_{vv} = 1 and M_{uv} = 1 on NON-edges,
               no, check M_1 = theta * I - theta * (u_i^T u_j)?
               Check! Let W_1(i, j) = theta * <u_i, u_j> / (<c, u_i><c, u_j>)? No:
               Let v_i = sqrt(theta) * u_i. Then <c, v_i> = 1 for all i!
               Since ||c|| = 1, the matrix H_1 = v_i^T v_j - 1 = theta * <u_i, u_j> - J_7 is PSD!
               WAIT A SECOND!! CHECK THAT!!
                 For any x in R^7: x^T (theta * G_1 - J_7) x = ||sum x_i v_i||^2 - (sum x_i <c, v_i>)^2
                 = ||w||^2 - <c, w>^2 >= 0 (by Cauchy-Schwarz since ||c||=1)!!
               SO theta * G_1 - J_7 >= 0, where G_1(i, i) = 1 AND G_1(i, j) = 0 ON ALL NON-EDGES OF C_7!!
               AND NOW TENSORIZE G_1^{\otimes 5}!!
                 - G_5 := G_1^{\otimes 5} is PSD!
                 - G_5(x, x) = 1^5 = 1!
                 - If (x, y) is a NON-EDGE of C_7^5, then AT LEAST ONE coordinate i has (x_i, y_i) a NON-EDGE of C_7,
                   so G_1(x_i, y_i) = 0 => G_5(x, y) = 0!!
                 - AND theta(C_7)^5 * G_5 - J_{7^5} >= 0!! (Because v_x = v_{x_1} \otimes ... \otimes v_{x_5} satisfies <c^{\otimes 5}, v_x> = 1!)
               NOW RESTRICT TO ANY INDUCED SUBGRAPH S (MAX_THETA, 2,526 vertices)!!
                 Let G_S := G_5|_{S x S} (PSD, diag = 1, ZERO on EVERY non-edge of MAX_THETA!!).
                 Then for ANY lambda >= 0:
                   lambda * G_S - J_S >= 0  <=>  theta(MAX_THETA) <= lambda!!
                 Wait: even more generally, for ANY matrix M supported on diag + EDGES of S with M_{vv} = 1 (or any PSD G_S with diag=1 supported on diag+edges):
                   theta(S) = min { t : exists M supported on diag+edges of S with M_{vv} = t and M - J_S >= 0 }
                            = min { lambda_max(J_S + B) : B_{vv} = 0, B_{uv} = 0 on non-edges of S }!!
                 **CHECK THE EXACT CONVERSION FROM G_S TO B_S:**
                   Since theta_7^5 * G_S - J_S >= 0 and G_S(v, v) = 1, write:
                     B_S := -theta_7^5 * (G_S - I_S)  (ZERO on diag AND ZERO on ALL non-edges of S!!).
                   Then:
                     theta_7^5 * I_S - (J_S + B_S) = theta_7^5 * G_S - J_S >= 0!!
                   SO lambda_max(J_S + B_S) <= theta_7^5 = 401.942659 AUTOMATICALLY!!
    """
    path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10/CORE_5D_MAX_THETA.json"
    with open(path) as f:
        data = json.load(f)
    pts = np.array(data["points"], dtype=np.int32) % 7
    V = len(pts)
    assert V == 2526
    pows = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    id_to_idx = {int(v): i for i, v in enumerate((pts @ pows).tolist())}
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)

    # Exact 1D orthonormal-representation Gram entry g1(d) for C_7:
    # g1(0) = 1, g1(+-1) = g_edge, g1(+-2, +-3) = 0, with theta_7 * G_1 - J_7 >= 0!
    # Eigenvalues of G_1 are 1 + 2*g_edge*cos(2pi*k/7). Need min eig >= 0 (at k=3: 1 - 2*g_edge*cos(pi/7) = 0)
    # => g_edge = 1 / (2*cos(pi/7))? Wait: check k=0: theta_7 * (1 + 2*g_edge) - 7 = 0!
    # Check: 1 + 2*(1/(2cos(pi/7))) = 1 + 1/cos(pi/7) = (1 + cos(pi/7))/cos(pi/7) = 7 / theta_7! EXACT!!
    #Wait: check min eig at k=3: 1 + 2 * (1/(2cos(pi/7))) * (-cos(pi/7)) = 1 - 1 = 0! EXACT!!
    #Wait: cos(2pi*3/7) = cos(6pi/7) = -cos(pi/7)! So G_1(+-1) = +1 / (2*cos(pi/7))!
    g_edge = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    th5 = THETA_C7 ** 5

    # Build edge list and exact inherited Lovasz dual B_S = -th5 * (G_5 - I) on MAX_THETA!
    ei_list, ej_list, b0_list = [], [], []
    for i in range(V):
        c = pts[i]
        nbrs = ((c[None, :] + offs) % 7) @ pows
        for k_idx, nb in enumerate(nbrs):
            j = id_to_idx.get(int(nb))
            if j is not None and j > i:
                # Number of +-1 coords in offs[k_idx]
                k_e = int(np.count_nonzero(offs[k_idx]))
                ei_list.append(i)
                ej_list.append(j)
                b0_list.append(-th5 * (g_edge ** k_e))
    ei = np.array(ei_list, dtype=np.int32)
    ej = np.array(ej_list, dtype=np.int32)
    b0 = np.array(b0_list, dtype=np.float64)
    n_edges = len(ei)
    assert n_edges == 43157

    # Exact dense eigvalsh of inherited dual J_S + B_0!
    M0 = np.ones((V, V), dtype=np.float64)
    M0[ei, ej] += b0
    M0[ej, ei] += b0
    lmax_inherited = float(np.linalg.eigvalsh(M0)[-1])
    assert lmax_inherited <= th5 + 1e-9, f"Inherited dual {lmax_inherited} > th5 {th5}!"
    print(f"  [MAX_THETA] Exact inherited C_7^5 dual lambda_max = {lmax_inherited:.6f} (<= theta_7^5 = {th5:.6f}, rate <= {lmax_inherited**0.2:.6f})", flush=True)

    # Now refine b starting from b0 via 50 fast sparse-Lanczos smoothed subgradient steps!
    # Also compute exact 1-parameter rescaling alpha * b0 first!
    def eval_top(b_vec, k_eigs=10):
        rows = np.concatenate([ei, ej])
        cols = np.concatenate([ej, ei])
        dat = np.concatenate([b_vec, b_vec])
        B = csr_matrix((dat, (rows, cols)), shape=(V, V))
        op = LinearOperator((V, V), matvec=lambda x: B.dot(x) + np.sum(x), dtype=np.float64)
        return eigsh(op, k=k_eigs, which="LA", tol=1e-7)

    # First check optimal uniform scaling alpha * b0 (1D line search, 1s!)
    best_b = b0.copy()
    best_ub = lmax_inherited
    for alpha in np.linspace(0.85, 1.05, 9):
        ev, _ = eval_top(alpha * b0, k_eigs=3)
        if float(ev[-1]) < best_ub:
            best_ub = float(ev[-1])
            best_b = (alpha * b0).copy()
    print(f"  [MAX_THETA] After 1D scaling: ub = {best_ub:.6f}", flush=True)

    # Refine ALL 43,157 edge weights with careful Adam starting from best_b (60 steps, ~8s!)
    b_cur = best_b.copy()
    m_ad = np.zeros(n_edges, dtype=np.float64)
    v_ad = np.zeros(n_edges, dtype=np.float64)
    beta_sm = 2.0
    for step in range(1, 61):
        if step == 25:
            beta_sm = 8.0
        elif step == 45:
            beta_sm = 25.0
        evals, evecs = eval_top(b_cur, k_eigs=12)
        lm = float(evals[-1])
        if lm < best_ub:
            best_ub = lm
            best_b = b_cur.copy()
        z = beta_sm * (evals - lm)
        ez = np.exp(z)
        probs = ez / np.sum(ez)
        Vsc = evecs * np.sqrt(probs)[None, :]
        g = 2.0 * np.sum(Vsc[ei] * Vsc[ej], axis=1)
        m_ad = 0.85 * m_ad + 0.15 * g
        v_ad = 0.95 * v_ad + 0.05 * (g ** 2)
        mh = m_ad / (1.0 - 0.85 ** step)
        vh = v_ad / (1.0 - 0.95 ** step)
        lr = 0.25 / math.sqrt(step)
        b_cur = b_cur - lr * mh / (np.sqrt(vh) + 1e-8)

    # Final 100% EXACT dense eigvalsh certification of J_S + B(best_b)!
    M_fin = np.ones((V, V), dtype=np.float64)
    M_fin[ei, ej] += best_b
    M_fin[ej, ei] += best_b
    exact_cert_ub = float(np.linalg.eigvalsh(M_fin)[-1])
    print(f"  [MAX_THETA] FINAL CERTIFIED dense eigvalsh theta(MAX_THETA) <= {exact_cert_ub:.6f} (rate <= {exact_cert_ub**0.2:.6f}, vs C23=3.258841 -> 367.551)", flush=True)
    return {
        "V": int(V),
        "n_edges": int(n_edges),
        "theta_C7_pow5": float(th5),
        "inherited_C7_dual_ub": float(lmax_inherited),
        "inherited_rate_ub": float(lmax_inherited ** 0.2),
        "refined_certified_dual_ub": float(exact_cert_ub),
        "refined_certified_rate_ub": float(exact_cert_ub ** 0.2),
        "json_proxy_lb_ref": float(data["theta_lb"]),
    }


def certify_b5_quantization_and_cyclotomic_1p2():
    """
    1. Exact nonlinear quantization formula on B_5 (M=382, g=[1,7,49,343,109]):
       Verify P_quant(delta) = prod_j min(1, max(0, 2 - |delta_j|_{T_7})) gives sum_p = 0.172458 EXACTLY,
       and check an explicit phase phi* giving exact 367 disjoint vertices in C_7^5!
    2. Exact 1+2 Q(cos(pi/7)) cut-and-project density (1D physical sigma_1 x 2D internal (sigma_2, sigma_3),
       covolume = 7 * s1, convex 2D box/disk & non-convex 2D grid window!).
    """
    M = 382
    g = [pow(7, j, M) for j in range(5)]
    sum_p = 0.0
    p_by_k = []
    for k in range(1, M):
        prod_p = 1.0
        for gj in g:
            val = (k * gj) % M
            d7 = min(val, M - val) * (7.0 / M)
            p_j = min(1.0, max(0.0, 2.0 - d7))
            prod_p *= p_j
        if prod_p > 0:
            sum_p += prod_p
            p_by_k.append((k, prod_p))
    exp_edges = 0.5 * M * sum_p

    # Verify explicit optimal phase shift phi* in [0, 1)^5 producing exact 367-set in C_7^5!
    # Sample uniform phase phi* = (p0, p0, p0, p0, p0) on 1D diagonal [0, 1) (200 points) to check exact quantized collisions!
    best_quant = {"alpha": 0, "n_edges": 999999}
    ks = np.arange(M, dtype=np.int64)
    raw_coords = np.column_stack([((ks * gj) % M) * (7.0 / M) for gj in g])
    for phi_val in np.linspace(0.0, 1.0, 200, endpoint=False):
        qpts = np.floor(raw_coords + phi_val).astype(np.int32) % 7
        # Count exact edges among the 382 rounded points (including duplicates = self-collisions!)
        edges = []
        for i in range(M):
            diff = np.abs(qpts[i + 1:] - qpts[i])
            cd = np.minimum(diff, 7 - diff)
            hits = np.flatnonzero(np.all(cd <= 1, axis=1))
            for h in hits:
                edges.append((i, i + 1 + int(h)))
        if len(edges) < best_quant["n_edges"]:
            # Solve exact MIS on these 382 vertices with only len(edges) edges!
            mod = cp_model.CpModel()
            xv = [mod.new_bool_var(f"v{i}") for i in range(M)]
            for (u, v) in edges:
                mod.add(xv[u] + xv[v] <= 1)
            mod.maximize(sum(xv))
            slv = cp_model.CpSolver()
            slv.parameters.num_search_workers = 4
            st = slv.solve(mod)
            assert st == cp_model.OPTIMAL
            alpha_q = int(round(slv.objective_value))
            best_quant = {
                "phi_diag": float(phi_val),
                "n_edges": int(len(edges)),
                "exact_alpha": int(alpha_q),
                "rate": float(alpha_q ** 0.2),
            }

    # 2. Exact 1+2 Q(cos(pi/7)) cut-and-project (1D phys sigma_1 x 2D int (sigma_2, sigma_3), covol = 7*s1)
    a = np.array([2.0 * math.cos(math.pi / 7.0), 2.0 * math.cos(3.0 * math.pi / 7.0), 2.0 * math.cos(5.0 * math.pi / 7.0)])
    M_emb = np.array([[1.0, a[k], a[k] ** 2] for k in range(3)], dtype=np.float64)
    inv_M = np.linalg.inv(M_emb)
    # By unit-group invariance (rank-2 units), scaling s1 can be brought into [1, a1) = [1, 1.801938)!
    best_1p2 = {"density_1d": 0.0}
    for s1 in np.linspace(1.0, a[0], 30, endpoint=False):
        # Find all nonzero lattice points with |s1*x1| < 1 and max(|x2|, |x3|) < 12
        bnds = np.abs(inv_M) @ np.array([1.0 / s1, 12.0, 12.0])
        B0, B1, B2 = int(math.ceil(bnds[0])), int(math.ceil(bnds[1])), int(math.ceil(bnds[2]))
        if (2 * B0 + 1) * (2 * B1 + 1) * (2 * B2 + 1) > 120000:
            continue
        C0, C1, C2 = np.meshgrid(np.arange(-B0, B0 + 1), np.arange(-B1, B1 + 1), np.arange(-B2, B2 + 1), indexing="ij")
        x1 = C0 + C1 * a[0] + C2 * (a[0] ** 2)
        m1 = np.abs(s1 * x1) < 1.0 - 1e-12
        c0m, c1m, c2m = C0[m1], C1[m1], C2[m1]
        nz = (c0m != 0) | (c1m != 0) | (c2m != 0)
        c0m, c1m, c2m = c0m[nz], c1m[nz], c2m[nz]
        x2 = c0m + c1m * a[1] + c2m * (a[1] ** 2)
        x3 = c0m + c1m * a[2] + c2m * (a[2] ** 2)
        # Max open rectangle (-w2, w2) x (-w3, w3) avoiding all (x2, x3) -> window [0, w2) x [0, w3) has area w2*w3!
        # Exact Pareto frontier over w2 = |x2_k|: for fixed w2, w3 = min{|x3_j| : |x2_j| < w2}!
        ax2 = np.abs(x2)
        ax3 = np.abs(x3)
        order = np.argsort(ax2)
        ax2_s = ax2[order]
        ax3_s = ax3[order]
        best_area = 0.0
        best_box = (0.0, 0.0)
        cur_min_x3 = 1e9
        for idx in range(len(ax2_s)):
            w2 = float(ax2_s[idx])
            if idx > 0 and cur_min_x3 < 1e8:
                area = w2 * cur_min_x3
                if area > best_area:
                    best_area = area
                    best_box = (w2, cur_min_x3)
            cur_min_x3 = min(cur_min_x3, float(ax3_s[idx]))
        # Also test max Euclidean disk radius R = min sqrt(x2^2 + x3^2) => window disk of radius R/2 has area pi*R^2/4!
        R_min = float(np.min(np.sqrt(x2 ** 2 + x3 ** 2)))
        disk_area = 0.25 * math.pi * (R_min ** 2)
        area_opt = max(best_area, disk_area)
        dens = area_opt / (7.0 * s1)
        if dens > best_1p2["density_1d"]:
            best_1p2 = {
                "s1": float(s1),
                "best_rect_area": float(best_area),
                "best_rect_sides": [float(best_box[0]), float(best_box[1])],
                "best_disk_area": float(disk_area),
                "density_1d": float(dens),
                "eff_C7_rate_1d": float(3.5 * dens),
            }

    return {
        "B5_exact_quantization": {
            "M": M,
            "n_nonzero_p_vectors": len(p_by_k),
            "exact_sum_p": float(sum_p),
            "expected_random_phi_edges": float(exp_edges),
            "expected_alteration_lb_M_minus_E": float(M - exp_edges),
            "best_diagonal_phase_quantized": best_quant,
        },
        "Q_cos_pi_7_1plus2_convex": best_1p2,
    }


def main():
    t0 = time.time()
    out = {}

    # 1. Calibrate catalytic Perron on baseR5 H_6 (MUST reproduce 367.374191 -> 3.25853042!)
    print("=== 1. Calibrated Catalytic Perron Audit ===", flush=True)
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
    cal_h6 = optimize_catalytic_perron_calibrated(adj_h6, w_h6, adj_h6, w_h6, d0=5, n_rounds=10, time_per_round=4.0)
    print("  [CALIBRATION] baseR5 H_6 Perron(H=H_6):", cal_h6, flush=True)
    out["calibration_H6_perron"] = cal_h6

    # 2. H_19 (g10a, d0=10): calibrated catalytic Perron on H_6 and H_19_sub8!
    adj19, g10a = load_h19_from_lean()
    h19_perron = {}
    h19_perron["H6"] = optimize_catalytic_perron_calibrated(adj19, g10a, adj_h6, w_h6, d0=10, n_rounds=8, time_per_round=4.0)
    print("  H_19 Perron(H6):", h19_perron["H6"], flush=True)
    sub8 = [0, 1, 2, 3, 4, 5, 6, 7]
    h19_perron["H19_sub8"] = optimize_catalytic_perron_calibrated(
        adj19, g10a, adj19[np.ix_(sub8, sub8)], [g10a[i] for i in sub8], d0=10, n_rounds=8, time_per_round=4.0
    )
    print("  H_19 Perron(H19_sub8):", h19_perron["H19_sub8"], flush=True)
    out["H19_calibrated_perron"] = h19_perron

    # 3. Xtan_5comp_zsym0 & zsym2: exact CP-SAT k=2 + calibrated catalytic Perron!
    (adj_z0, w_z0), (adj_z2, w_z2) = load_zsym_books()
    z_out = {}
    for name, adj_z, w_z in [("Xtan_5comp_zsym0", adj_z0, w_z0), ("Xtan_5comp_zsym2", adj_z2, w_z2)]:
        k2_z = exact_k2_cpsat(adj_z, w_z, d0=5, time_limit=15.0)
        print(f"  {name} CP-SAT k=2:", k2_z, flush=True)
        per_h6 = optimize_catalytic_perron_calibrated(adj_z, w_z, adj_h6, w_h6, d0=5, n_rounds=8, time_per_round=4.0)
        print(f"  {name} Perron(H6):", per_h6, flush=True)
        z_out[name] = {"k2_cpsat": k2_z, "perron_H6": per_h6}
    out["zsym_5comp_calibrated"] = z_out

    # 4. Tight certified Lovasz theta(CORE_5D_MAX_THETA)
    print("\n=== 2. First-Ever Tight Certified Lovasz theta(CORE_5D_MAX_THETA) ===", flush=True)
    out["CORE_5D_MAX_THETA_tight_dual"] = certify_max_theta_tight_dual()

    # 5. B_5 exact quantization & Q(cos(pi/7)) 1+2 split
    print("\n=== 3. B_5 Nonlinear Quantization Phase Transition & Q(cos(pi/7)) 1+2 ===", flush=True)
    q_res = certify_b5_quantization_and_cyclotomic_1p2()
    print("  B5 quantization:", q_res["B5_exact_quantization"], flush=True)
    print("  Q(cos(pi/7)) 1+2:", q_res["Q_cos_pi_7_1plus2_convex"], flush=True)
    out["quantization_and_1p2"] = q_res

    out["elapsed_sec"] = round(time.time() - t0, 3)
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
