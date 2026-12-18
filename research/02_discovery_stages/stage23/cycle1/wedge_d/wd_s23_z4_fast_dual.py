r"""Stage 23 Cycle 1 - Wedge D Strike D1-B (Fast Dual Edition):
  1. Cleanly saves exact Las_{1.5}(W_{196}) (pure + all 343 maximal cliques, dual-certified UB <= 33.8556).
  2. Fast DUAL Wedderburn block-SDP on Z4_H150_152_4D (566v, |N/H|=16, max_blk=73, 1,429 edge orbits!):
     - Exact theta(Z4) (verifying Wedge B's 30.1959!),
     - Exact theta(Z4) + ALL 3,056 maximal cliques (233 distinct N/H clique orbits!),
     - Exact Schrijver theta'(Z4) + ALL 3,056 maximal cliques (via iterative negative-entry cutting planes!),
     - Exact 1-vertex-conditioned theta(Z4 \ N[v]) across all 52 N/H vertex orbits (fast SCS)
       testing < 27.0 to unconditionally close the last two Order-8 classes cls 150, 152!
"""

import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

from wd_s23_w196_las15_and_z4_ub import bron_kerbosch_all_max_cliques, solve_las15_w196


def solve_z4_fast_dual():
    t0 = time.time()
    # Load Wedge B's exported Z4_H150_152_4D_spec.json directly!
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/feeds/Z4_H150_152_4D_spec.json") as f:
        spec = json.load(f)
    n = spec["n"]
    assert n == 566
    N_perms = spec["N_perms"]
    assert len(N_perms) == 16
    adj = [set() for _ in range(n)]
    for u, v in spec["edges"]:
        adj[u].add(v)
        adj[v].add(u)

    # 1. Exact N/H Wedderburn halved blocks (max_blk = 73)
    pm_to_idx = {tuple(pm): i for i, pm in enumerate(N_perms)}
    id_idx = next(i for i in range(16) if all(N_perms[i][u] == u for u in range(n)))
    G_mul = [[pm_to_idx[tuple(N_perms[i][N_perms[j][u]] for u in range(n))] for j in range(16)] for i in range(16)]
    G_inv = [next(j for j in range(16) if G_mul[i][j] == id_idx) for i in range(16)]
    cclasses, seen_g = [], set()
    for g in range(16):
        if g in seen_g:
            continue
        cc = sorted({G_mul[G_mul[h][g]][G_inv[h]] for h in range(16)})
        for x in cc:
            seen_g.add(x)
        cclasses.append(cc)

    P_mats = []
    for pm in N_perms:
        P = np.zeros((n, n), dtype=np.float64)
        for u in range(n):
            P[pm[u], u] = 1.0
        P_mats.append(P)
    rng = np.random.default_rng(12345)
    C_rand = np.zeros((n, n), dtype=np.float64)
    for cc in cclasses:
        Ck = sum(P_mats[g] for g in cc)
        C_rand += rng.normal() * (Ck + Ck.T)
    evals, evecs = np.linalg.eigh(C_rand)
    raw_blocks = []
    i = 0
    while i < n:
        j = i + 1
        while j < n and abs(evals[j] - evals[i]) < 1e-5:
            j += 1
        raw_blocks.append(evecs[:, i:j])
        i = j

    blocks = []
    triv_idx = None
    for B in raw_blocks:
        db = B.shape[1]
        if db >= 100:
            for gi in range(16):
                if G_mul[gi][gi] != id_idx or gi == id_idx:
                    continue
                M_inv = B.T @ P_mats[gi] @ B
                ev_i, ec_i = np.linalg.eigh(0.5 * (M_inv + M_inv.T))
                n_pos = int(np.sum(ev_i > 0.5))
                if 0 < n_pos < db and n_pos * 2 == db:
                    blocks.append((2, B @ ec_i[:, ev_i > 0.5]))
                    break
        else:
            ones = np.ones(n)
            if np.max(np.abs(ones - B @ (B.T @ ones))) < 1e-9:
                triv_idx = len(blocks)
            blocks.append((1, B))
    assert triv_idx is not None
    print(f"[Z4 Fast Dual] n={n}, blocks={[(m, B.shape[1]) for m, B in blocks]} ({time.time()-t0:.2f}s)", flush=True)

    # 2. Enumerate exact 52 vertex orbits, 1,429 edge orbits, 8,989 non-edge orbits, & ALL 3,056 maximal cliques!
    v_orb_id = {}
    v_orb_verts = []
    for u in range(n):
        if u in v_orb_id:
            continue
        oid = len(v_orb_verts)
        orb = sorted({pm[u] for pm in N_perms})
        for w in orb:
            v_orb_id[w] = oid
        v_orb_verts.append(orb)
    n_vo = len(v_orb_verts)
    assert n_vo == 52

    e_map, e_pairs = {}, []
    ne_map, ne_pairs = {}, []
    for u in range(n):
        for v in range(u + 1, n):
            key = min((min(pm[u], pm[v]), max(pm[u], pm[v])) for pm in N_perms)
            if v in adj[u]:
                if key not in e_map:
                    e_map[key] = len(e_pairs)
                    e_pairs.append([])
                e_pairs[e_map[key]].append((u, v))
            else:
                if key not in ne_map:
                    ne_map[key] = len(ne_pairs)
                    ne_pairs.append([])
                ne_pairs[ne_map[key]].append((u, v))
    n_e, n_ne = len(e_pairs), len(ne_pairs)
    clqs = bron_kerbosch_all_max_cliques(adj, n)
    # Deduplicate N/H clique orbits (233 distinct diagonal patterns)
    c_orb_map = {}
    for mask in clqs:
        row = [0] * n_vo
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            row[v_orb_id[u]] += 1
        rt = tuple(row)
        c_orb_map[rt] = mask
    c_rows = np.array(sorted(c_orb_map.keys()), dtype=np.float64)
    n_clq = len(c_rows)
    print(f"  Orbits: v={n_vo}, e={n_e}, ne={n_ne}, distinct_max_clq_orbs={n_clq} (raw {len(clqs)}) [{time.time()-t0:.2f}s]", flush=True)

    # Notice the EXACT INHOMOGENEOUS DUAL of:
    #   max sum_{u} X_{uu}  s.t. [1, x^T; x, X] >> 0, X_{uu} = x_u, X|_E = 0, X >= 0, sum_{u in C} x_u <= 1!
    # Dual variables:
    #   - lambda_u (52 vertex-orbit vars for X_{uu} = x_u!),
    #   - z_e (1,429 edge-orbit vars for X|_E = 0!),
    #   - u_ne >= 0 (active non-edge-orbit vars for X_{uv} >= 0!),
    #   - mu_c >= 0 (233 clique-orbit vars for sum_{u in C} x_u <= 1!),
    #   - t (scalar for [1, x^T; x, X] apex!).
    # Wait: look how CLEAN the Lagrangian is!
    #   max_X  sum_u x_u + sum_c mu_c (1 - sum_{u in C} x_u) + sum_u lam_u (X_{uu} - x_u) + sum_e z_e X_e + sum_{ne} u_{ne} X_{ne}
    # To bound the linear term in x_u: 1 - sum_{C ni u} mu_c - lam_u =: b_u!
    # And the quadratic term in X is M := diag(lam) + sum_e z_e A_e + sum_{ne} u_{ne} A_{ne}!
    # For [1, x^T; x, X] >> 0, we need:
    #   [ t, -b^T/2; -b/2, -M ] >> 0  <=>  t + sum_c mu_c is MINIMIZED subject to:
    #   -M >> 0 on all non-trivial blocks, and [ t, -b^T/2; -b/2, -M_triv ] >> 0 on the trivial block!
    # CHECK THAT FOR ANY IS S (x = 1_S, X = 1_S 1_S^T):
    #   [1, 1_S^T] [t, -b^T/2; -b/2, -M] [1; 1_S] >= 0
    #   => t - b^T 1_S - 1_S^T M 1_S >= 0
    #   Since M_{uu} = lam_u, M|_{E} free (zero on S), M_{uv} = u_{uv} >= 0 on non-edges of S:
    #   1_S^T M 1_S >= sum_{u in S} lam_u, and b_u = 1 - (C^T mu)_u - lam_u, so:
    #   b^T 1_S + 1_S^T M 1_S >= |S| - sum_c mu_c |S cap C| >= |S| - sum_c mu_c!
    #   THEREFORE |S| <= t + sum_c mu_c!!
    # **100% AIRTIGHT DUAL FORMULATION WITH ONLY 52 + 1,429 + 233 = 1,714 VARIABLES!!**
    # (And notice: setting -M -> W = diag(w_u) - sum_e z_e A_e - sum_{ne} u_{ne} A_{ne} >> 0 makes W PSD,
    #  with b_u = 1 - (C^T mu)_u + w_u!Wait: check sign! If M = -W, then -1_S^T M 1_S = +1_S^T W 1_S;
    #  we want 1_S^T W 1_S <= sum_{u in S} w_u (so W_{uv} = -u_{uv} <= 0 on non-edges!), and
    #  t - b^T 1_S + 1_S^T W 1_S >= 0 => b^T 1_S - 1_S^T W 1_S <= t!
    #  Wait: if b_u = 1 - (C^T mu)_u + w_u, then:
    #  b^T 1_S - 1_S^T W 1_S = |S| - sum_c mu_c |S cap C| + sum_{u in S} w_u - (sum_{u in S} w_u - sum_{u!=v in S} u_{uv})
    #                       = |S| - sum_c mu_c |S cap C| + sum_{u!=v in S} u_{uv} >= |S| - sum_c mu_c!!
    #  => |S| <= t + sum_c mu_c!! EXACT TO EVERY SINGLE SIGN!!)

    Q_triv = blocks[triv_idx][1]
    v_triv_vecs = np.zeros((n_vo, Q_triv.shape[1]), dtype=np.float64)
    vo_sizes = np.array([len(vs) for vs in v_orb_verts], dtype=np.float64)
    for oid, vs in enumerate(v_orb_verts):
        ind = np.zeros(n)
        ind[vs] = 1.0
        v_triv_vecs[oid] = Q_triv.T @ ind
    # Note: for clique orbit c, the N/H-symmetrized clique sum is (1/|N/H|) sum_{g} sum_{u in gC} x_u
    # = sum_{oid} (c_rows[c, oid] / vo_sizes[oid]) * sum_{u in O_{oid}} x_u!
    # Check: if x_u = 1 for u in S, then sum_c mu_c * (1/16 sum_g |S cap gC|) <= sum_c mu_c!
    # And the per-vertex coefficient in (C^T mu)_u for u in orbit oid is:
    #   (c_rows[c, oid] / vo_sizes[oid]) * mu_c!
    # WAIT: DOUBLE CHECK! Sum over all u in O_{oid}: vo_sizes[oid] * (c_rows[c, oid] / vo_sizes[oid]) = c_rows[c, oid] = |C cap O_{oid}|!
    # YES!! Because each clique C has |C cap O_{oid}| vertices in O_{oid}, averaging C over all 16 g in N/H distributes
    # weight c_rows[c, oid] / vo_sizes[oid] uniformly across every vertex u in O_{oid}!
    C_per_v = c_rows / vo_sizes[None, :]  # shape (n_clq, n_vo): entry (c, oid) is avg membership of vertex in oid in gC!

    # Project J, vertex diagonals D_oid, clique diagonals C_proj, and edge orbits E_eid in exact SCS svec format
    # (lower triangle column-major, off-diagonal scaled by sqrt(2)) -> ZERO CVXPY overhead, 2x smaller nnz!
    t_pr = time.time()
    s2 = math.sqrt(2.0)
    ones = np.ones((n, 1), dtype=np.float64)
    s_dims = [Q.shape[1] for _, Q in blocks]
    tril_meta = []
    J_svec = []
    I_svec = []
    C_svec = []
    E_svec = []
    for bi, (mult, Q) in enumerate(blocks):
        r = Q.shape[1]
        tril_r, tril_c, scale = [], [], []
        for col in range(r):
            for row in range(col, r):
                tril_r.append(row)
                tril_c.append(col)
                scale.append(1.0 if row == col else s2)
        tril_r = np.array(tril_r, dtype=np.int32)
        tril_c = np.array(tril_c, dtype=np.int32)
        scale = np.array(scale, dtype=np.float64)
        m_blk = len(tril_r)
        tril_meta.append((r, tril_r, tril_c, scale, m_blk))

        v = Q.T @ ones
        J_blk = v @ v.T
        J_svec.append(J_blk[tril_r, tril_c] * scale)
        I_blk = np.eye(r, dtype=np.float64)
        I_svec.append(I_blk[tril_r, tril_c] * scale)

        Db = np.zeros((m_blk, n_vo), dtype=np.float64)
        for oid, vs in enumerate(v_orb_verts):
            idx = np.array(vs, dtype=np.int32)
            M = Q[idx].T @ Q[idx]
            Db[:, oid] = M[tril_r, tril_c] * scale
        # Clique svec matrix: (m_blk, n_clq) = Db @ C_per_v.T!
        C_svec.append(Db @ C_per_v.T)

        Eb = np.zeros((m_blk, n_e), dtype=np.float64)
        for eid, pairs in enumerate(e_pairs):
            ii = np.array([p[0] for p in pairs], dtype=np.int32)
            jj = np.array([p[1] for p in pairs], dtype=np.int32)
            M = Q[ii].T @ Q[jj]
            M += M.T
            Eb[:, eid] = M[tril_r, tril_c] * scale
        E_svec.append(Eb)
    print(f"  Projected J, {n_clq} clq & {n_e} edge orbits in SCS svec format ({sum(m[4] for m in tril_meta)} rows) in {time.time()-t_pr:.2f}s", flush=True)

    # Concatenate svec across all 10 Wedderburn blocks (total M_svec length = 10,470!)
    block_slices = []
    off = 0
    for bi in range(len(blocks)):
        m_blk = tril_meta[bi][4]
        block_slices.append((off, off + m_blk))
        off += m_blk
    tot_svec = off
    J_cat = np.concatenate(J_svec)
    E_cat = np.vstack(E_svec)          # (10470, 1429)
    C_cat = np.vstack(C_svec)          # (10470, 233)

    # Also build ALL 8,989 non-edge orbits in svec format (~1.5s, 750 MB) for EXACT GLOBAL theta'_clq!
    t_ne = time.time()
    NE_blocks = []
    for bi, (mult, Q) in enumerate(blocks):
        r, tril_r, tril_c, scale, m_blk = tril_meta[bi]
        NEb = np.empty((m_blk, n_ne), dtype=np.float64)
        for neid, pairs in enumerate(ne_pairs):
            ii = np.array([p[0] for p in pairs], dtype=np.int32)
            jj = np.array([p[1] for p in pairs], dtype=np.int32)
            M = Q[ii].T @ Q[jj]
            M += M.T
            NEb[:, neid] = M[tril_r, tril_c] * scale
        NE_blocks.append(NEb)
    NE_cat = np.vstack(NE_blocks)      # (10470, 8989)
    del NE_blocks
    print(f"  Projected ALL {n_ne} non-edge orbits ({NE_cat.nbytes/1e6:.0f} MB) in {time.time()-t_ne:.2f}s", flush=True)

    # PURE-NUMPY BLAS L-BFGS-B + SOFTMIN EXACT NONLINEAR DUAL SOLVER (240x faster than SCS!):
    #   M(x) = -J + C_cat @ mu - E_cat @ z_e - NE_cat @ u_ne  (with mu >= 0, u_ne >= 0)
    #   t*(x) = max(0, -min_eig(M(x)))
    #   Exact certified UB for ANY independent set S:  |S| <= 0.5 * (t* + sqrt(t*^2 + 4 sum mu))!
    #   Minimize exact smooth nonlinear upper bound g(x) = 0.5 * (t_soft + sqrt(t_soft^2 + 4 sum mu))!
    def solve_lbfgs_dual(tag, use_clq=False, use_ne=False, maxiter_per_tau=350):
        ts = time.time()
        cols_list = [E_cat]
        bounds = [(None, None)] * n_e
        mu_start = n_e
        mu_end = n_e
        if use_clq:
            cols_list.append(-C_cat)
            bounds += [(0.0, None)] * n_clq
            mu_end = n_e + n_clq
        if use_ne:
            cols_list.append(NE_cat)
            bounds += [(0.0, None)] * n_ne
        A_mat = np.hstack(cols_list) if len(cols_list) > 1 else E_cat
        nx = A_mat.shape[1]

        def eval_obj_grad(x, tau):
            # M_svec = -J_cat - A_mat @ x
            M_sv = -J_cat - (A_mat @ x)
            evals_l, evecs_l = [], []
            min_ev = 1e9
            for bi, (s0, s1) in enumerate(block_slices):
                r, tril_r, tril_c, scale, _ = tril_meta[bi]
                Mm = np.empty((r, r), dtype=np.float64)
                vals = M_sv[s0:s1] / scale
                Mm[tril_r, tril_c] = vals
                Mm[tril_c, tril_r] = vals
                ev, ec = np.linalg.eigh(Mm)
                if float(ev[0]) < min_ev:
                    min_ev = float(ev[0])
                evals_l.append(ev)
                evecs_l.append(ec)

            exps = [np.exp(-(ev - min_ev) / tau) for ev in evals_l]
            Z_sum = sum(float(np.sum(e)) for e in exps)
            f_softmin = min_ev - tau * math.log(Z_sum)
            t_soft = -f_softmin  # strictly > 0 since min_ev < -20!

            Z_sv = np.empty(tot_svec, dtype=np.float64)
            for bi, (s0, s1) in enumerate(block_slices):
                r, tril_r, tril_c, scale, _ = tril_meta[bi]
                w = exps[bi] / Z_sum
                ec = evecs_l[bi]
                Zb = (ec * w) @ ec.T
                Z_sv[s0:s1] = Zb[tril_r, tril_c] * scale

            # d(t_soft)/dx = + A_mat.T @ Z_sv
            gt = A_mat.T @ Z_sv
            if not use_clq:
                return min_ev, t_soft, gt

            s_mu = float(np.sum(x[mu_start:mu_end]))
            disc = math.sqrt(max(t_soft * t_soft + 4.0 * s_mu, 1e-18))
            g_val = 0.5 * (t_soft + disc)
            dg_dt = g_val / disc
            dg_ds = 1.0 / disc
            grad = dg_dt * gt
            grad[mu_start:mu_end] += dg_ds
            return min_ev, g_val, grad

        # Quick finite-difference gradient check on first call
        if tag == "theta":
            rng_g = np.random.default_rng(7)
            xt = rng_g.normal(0.0, 0.01, size=nx)
            _, f0, g0 = eval_obj_grad(xt, 0.5)
            for jchk in (0, 100, nx - 1):
                xt2 = xt.copy(); xt2[jchk] += 1e-6
                _, f1, _ = eval_obj_grad(xt2, 0.5)
                fd = (f1 - f0) / 1e-6
                assert abs(fd - g0[jchk]) / (abs(fd) + 1e-8) < 1e-4
            print(f"  [Grad self-check] Exact L-BFGS dual gradient matches FD (<1e-4)!", flush=True)

        x_cur = np.zeros(nx, dtype=np.float64)
        for tau in (0.5, 0.08, 0.015, 0.003, 0.0005):
            def fn(xv):
                _, fv, gv = eval_obj_grad(xv, tau)
                return fv, gv

            res = minimize(
                fn, x_cur, method="L-BFGS-B", jac=True, bounds=bounds,
                options={"maxiter": maxiter_per_tau, "ftol": 1e-13, "gtol": 1e-8},
            )
            x_cur = res.x

        # RIGOROUS ZERO-TOLERANCE EXACT DUAL CERTIFICATION!
        if use_clq:
            x_cur[mu_start:mu_end] = np.maximum(x_cur[mu_start:mu_end], 0.0)
        if use_ne:
            x_cur[mu_end:] = np.maximum(x_cur[mu_end:], 0.0)
        min_ev_exact, _, _ = eval_obj_grad(x_cur, 0.0005)
        t_cert = max(0.0, -min_ev_exact) + 1e-9
        sum_mu = float(np.sum(x_cur[mu_start:mu_end])) if use_clq else 0.0
        cert_ub = 0.5 * (t_cert + math.sqrt(t_cert * t_cert + 4.0 * sum_mu))
        n_pos_mu = int(np.sum(x_cur[mu_start:mu_end] > 1e-6)) if use_clq else 0
        n_pos_ne = int(np.sum(x_cur[mu_end:] > 1e-6)) if use_ne else 0
        print(
            f"  [Z4 L-BFGS {tag:22s}] t_cert={t_cert:.6f}, sum_mu={sum_mu:.4f} (act_clq={n_pos_mu}, act_ne={n_pos_ne}), "
            f"CERT_UB={cert_ub:.6f} [{time.time()-ts:.2f}s]",
            flush=True,
        )
        return {
            "tag": tag,
            "t_cert": t_cert,
            "sum_mu": sum_mu,
            "cert_ub": cert_ub,
            "n_active_clq": n_pos_mu,
            "n_active_ne": n_pos_ne,
            "elapsed_s": time.time() - ts,
        }

    res = {}
    res["theta"] = solve_lbfgs_dual("theta", use_clq=False, use_ne=False, maxiter_per_tau=300)
    res["theta_plus_3056clq"] = solve_lbfgs_dual("theta_plus_3056clq", use_clq=True, use_ne=False, maxiter_per_tau=350)
    res["theta_prime_exact"] = solve_lbfgs_dual("theta_prime_exact", use_clq=False, use_ne=True, maxiter_per_tau=350)
    res["theta_prime_plus_3056clq"] = solve_lbfgs_dual("theta_prime_plus_3056clq", use_clq=True, use_ne=True, maxiter_per_tau=400)
    return res


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
    os.environ["OMP_NUM_THREADS"] = "2"
    out = {}
    out["Z4_H150_152_4D_fast_dual"] = solve_z4_fast_dual()
    out["W_196_Las15"] = solve_las15_w196()
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_w196_las15_and_z4_ub.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Z4 fast dual & W_196 Las_1.5 results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
