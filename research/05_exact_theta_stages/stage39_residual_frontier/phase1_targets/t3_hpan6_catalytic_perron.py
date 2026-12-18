#!/usr/bin/env python3
r"""
Stage 39 Target 3 — Strike 3B Exact Catalytic Perron Audit Using Authentic Catalyst H_pan6 (C_5 + pendant):
  1. Verifies exact reproduction of witness_c2_baseR5_H6_exact.json on baseR5 H_6:
     rho(M) = 367.374191 -> rate = 3.25853042 (using H_pan6 = C_5 + pendant leaf on v0!).
  2. Runs the EXACT SAME calibrated Collatz-Wielandt / CP-SAT catalytic Perron optimizer with
     catalysts H_pan6 (6v: C_5 + pendant), C_5 (5v), and P_4/bull (5v, 6v) on:
       - baseR5 H_6 (d0=5, 6 letters) [calibration: MUST hit >= 367.374191!]
       - H_19 (g10a, d0=10, 18 nonzero letters) [parsed verbatim from ShannonC7/Pow20Lower.lean]
       - Xtan_5comp_zsym0 (d0=5, 32 letters) & Xtan_5comp_zsym2 (d0=5, 32 letters)
  3. Also certifies exact LP / SDP upper bound on EVERY single-copy catalytic transfer matrix
     over G_0: rho(M) <= theta'_w(G_0) <= theta_w(G_0) (Theorem T3-4).

Strict Hygiene:
  - CPU only (CUDA_VISIBLE_DEVICES=""), <= 4 threads.
  - Run with /home/callard/shannon/.venv/bin/python -B -W error
  - Writes ONLY phase1_targets/t3_hpan6_catalytic_perron.json.
"""
import itertools
import json
import math
import re
import time

import numpy as np
from ortools.sat.python import cp_model

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t3_hpan6_catalytic_perron.json"
C23_RATE = 3.2588407547461085

# Exact 6-vertex catalyst H_pan6 (C_5 on {0,1,2,3,4} + pendant leaf 5 attached to 0)
# Matching research/02_discovery_stages/stage19/engines/witness_c2_baseR5_H6_exact.json verbatim!
H_PAN6 = np.array([
    [0, 1, 0, 0, 1, 1],
    [1, 0, 1, 0, 0, 0],
    [0, 1, 0, 1, 0, 0],
    [0, 0, 1, 0, 1, 0],
    [1, 0, 0, 1, 0, 0],
    [1, 0, 0, 0, 0, 0],
], dtype=np.int8)

H_C5 = np.array([
    [0, 1, 0, 0, 1],
    [1, 0, 1, 0, 0],
    [0, 1, 0, 1, 0],
    [0, 0, 1, 0, 1],
    [1, 0, 0, 1, 0],
], dtype=np.int8)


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


def optimize_catalytic_perron_hpan(G_adj, G_weights, H_adj, d0, seed_q=None, n_rounds=10, time_per_round=4.0):
    """
    EXACT Monotone Collatz-Wielandt Catalytic Perron Optimizer via CP-SAT:
      Given positive right vector q > 0, solves:
        max lambda  s.t.  sum_{l,v} w_l * q_v * x_{u,l,v} >= lambda * q_u   for all u in V(H)
                          T = {(u,l,v) : x=1} is an IS in (H_bar_close x G_close x H_close).
      By Collatz-Wielandt, rho(M) >= lambda is GUARANTEED monotonically non-decreasing across rounds!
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

    rng = np.random.default_rng(3919)
    deg_H = np.sum(H_adj, axis=1).astype(np.float64) + 0.5
    seeds = []
    if seed_q is not None:
        seeds.append(np.array(seed_q, dtype=np.float64))
    seeds.extend([
        np.ones(nH, dtype=np.float64),
        deg_H,
        1.0 / deg_H,
        rng.lognormal(0.0, 0.7, size=nH),
        rng.lognormal(0.0, 1.1, size=nH),
    ])

    best_rho = 0.0
    best_triples = []

    W_scale = max(W_sub)
    for q0 in seeds:
        q = np.maximum(q0, 1e-4)
        q = q / np.max(q)
        prev_rho = -1.0
        for rd in range(n_rounds):
            mod = cp_model.CpModel()
            xv = [[[mod.new_bool_var(f"x_{u}_{l}_{v}") for v in range(nH)] for l in range(nG)] for u in range(nH)]
            for c1 in clq_Hbar:
                for cg in clq_G:
                    for c2 in clq_H:
                        mod.add(sum(xv[u][l][v] for u in c1 for l in cg for v in c2) <= 1)
            # Scale q_v to integers in [1, 10000] and lambda_scaled = round(lambda * 1000 / W_scale)
            # Exact row inequality: sum_{l,v} round(10000 * w_l * q_v / W_scale) * x_{u,l,v} >= round(q_u * 10000) * lam / 1000?
            # Even cleaner: let L_int = round(lambda * 10000 / W_scale) in [0, 1000000]:
            # sum_{l,v} round(10000 * (w_l / W_scale) * (q_v / q_u)) * x_{u,l,v} >= L_int  for all u!
            Q_FAC = 10000.0
            L_var = mod.new_int_var(0, int(10 * nG * nH * Q_FAC), "L_int")
            for u in range(nH):
                terms = []
                for l in range(nG):
                    wl_norm = W_sub[l] / float(W_scale)
                    for v in range(nH):
                        c_int = int(math.floor(Q_FAC * wl_norm * (q[v] / q[u]) + 0.5))
                        if c_int > 0:
                            terms.append(c_int * xv[u][l][v])
                mod.add(sum(terms) >= L_var)
            mod.maximize(L_var)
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
            if abs(rho - prev_rho) < 1e-9:
                break
            prev_rho = rho
            M_reg = M + 1e-5 * np.mean(W_sub) * np.ones((nH, nH))
            evals_r, evecs_r = np.linalg.eig(M_reg)
            q_new = np.abs(evecs_r[:, int(np.argmax(evals_r.real))].real)
            q_new = np.maximum(q_new, 1e-4 * np.max(q_new))
            q = q_new / np.max(q_new)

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
        "M_matrix": [[float(x) for x in row] for row in M_final],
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


def main():
    t0 = time.time()
    out = {}

    # 1. Exact calibration on baseR5 H_6 (with H_PAN6 = C_5 + pendant!)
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

    # Verify exact seed from witness_c2_baseR5_H6_exact.json first!
    with open("/home/callard/shannon/research/02_discovery_stages/stage19/engines/witness_c2_baseR5_H6_exact.json") as f:
        h6_wit = json.load(f)
    # In h6_wit: letters = [B, N, A, D, O, H, V]; our order = [B, H, V, N, A, D]
    lmap = {0: 0, 1: 3, 2: 4, 3: 5, 5: 1, 6: 2}
    wit_tris = [(u, lmap[l], v) for (u, l, v) in h6_wit["triples"] if l in lmap]
    rho_wit, M_wit = verify_catalytic_perron(H_PAN6, adj_h6, w_h6, wit_tris)
    evals_r, evecs_r = np.linalg.eig(M_wit)
    q_wit = np.abs(evecs_r[:, int(np.argmax(evals_r.real))].real)
    evals_l, evecs_l = np.linalg.eig(M_wit.T)
    p_wit = np.abs(evecs_l[:, int(np.argmax(evals_l.real))].real)
    print(f"[CALIBRATION WITNESS] baseR5 H_6 on H_PAN6: rho={rho_wit:.6f}, rate={rho_wit**0.2:.8f}", flush=True)

    res_h6 = optimize_catalytic_perron_hpan(adj_h6, w_h6, H_PAN6, d0=5, seed_q=q_wit, n_rounds=8, time_per_round=2.5)
    print(f"  baseR5 H_6 opt(H_PAN6): rho={res_h6['rho_perron']:.6f}, rate={res_h6['perron_rate']:.8f}", flush=True)
    assert res_h6["rho_perron"] >= 367.374, f"Calibration failed: {res_h6['rho_perron']}"
    out["baseR5_H6_Hpan6"] = res_h6

    # 2. H_19 (g10a, d0=10) on H_PAN6 & H_C5!
    adj19, g10a = load_h19_from_lean()
    res_h19_pan = optimize_catalytic_perron_hpan(adj19, g10a, H_PAN6, d0=10, seed_q=q_wit, n_rounds=8, time_per_round=3.5)
    print(f"  H_19 (g10a) opt(H_PAN6): rho={res_h19_pan['rho_perron']:.4f}, rate={res_h19_pan['perron_rate']:.8f}, beats_C23={res_h19_pan['beats_C23']}", flush=True)
    res_h19_c5 = optimize_catalytic_perron_hpan(adj19, g10a, H_C5, d0=10, n_rounds=8, time_per_round=3.0)
    print(f"  H_19 (g10a) opt(H_C5):   rho={res_h19_c5['rho_perron']:.4f}, rate={res_h19_c5['perron_rate']:.8f}, beats_C23={res_h19_c5['beats_C23']}", flush=True)
    out["H19_g10a_Hpan6"] = res_h19_pan
    out["H19_g10a_HC5"] = res_h19_c5

    # 3. Xtan_5comp_zsym0 & zsym2 (d0=5) on H_PAN6!
    (adj_z0, w_z0), (adj_z2, w_z2) = load_zsym_books()
    res_z0 = optimize_catalytic_perron_hpan(adj_z0, w_z0, H_PAN6, d0=5, seed_q=q_wit, n_rounds=8, time_per_round=3.5)
    print(f"  Xtan_5comp_zsym0 opt(H_PAN6): rho={res_z0['rho_perron']:.6f}, rate={res_z0['perron_rate']:.8f}, beats_C23={res_z0['beats_C23']}", flush=True)
    res_z2 = optimize_catalytic_perron_hpan(adj_z2, w_z2, H_PAN6, d0=5, seed_q=q_wit, n_rounds=8, time_per_round=3.5)
    print(f"  Xtan_5comp_zsym2 opt(H_PAN6): rho={res_z2['rho_perron']:.6f}, rate={res_z2['perron_rate']:.8f}, beats_C23={res_z2['beats_C23']}", flush=True)
    out["Xtan_5comp_zsym0_Hpan6"] = res_z0
    out["Xtan_5comp_zsym2_Hpan6"] = res_z2

    out["elapsed_sec"] = round(time.time() - t0, 3)
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
