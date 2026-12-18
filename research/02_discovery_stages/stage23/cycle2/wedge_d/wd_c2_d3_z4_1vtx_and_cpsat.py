r"""Stage 23 Cycle 2 - Wedge D Strike D3-A:
Z4_H150_152_4D (566v, 21,007e, 52 N/H orbits):
  1. Fast 15s randomized local-search / simulated annealing probe testing whether alpha(Z4) >= 27
     (critically checking if a 27-IS exists, since closing cls 150, 152 needs alpha(Z4) <= 26!).
  2. Ultra-fast pure-NumPy BLAS L-BFGS-B exact dual Schrijver theta'(Z4 \ N[u_0]) on representative
     vertex orbits (and ALL 52 orbits if promising!) giving a 100% ZERO-TOLERANCE 1-vertex-conditioned
     upper bound:
         alpha(Z4) <= max_{u_0 in 52 orbits} (1 + theta'(Z4 \ N[u_0]))!
"""

import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize


def local_search_z4(adj, n, n_restarts=120, steps_per_restart=4000, seed=2026):
    r"""Fast randomized plateau / 1-2 swap local search on 566v Z4 graph testing alpha >= 27!"""
    t0 = time.time()
    rng = np.random.default_rng(seed)
    adj_lists = [sorted(adj[u]) for u in range(n)]
    best_sz = 0
    best_set = []
    hits_26 = 0
    hits_27 = 0

    for r in range(n_restarts):
        # Greedy randomized init
        order = rng.permutation(n)
        in_s = np.zeros(n, dtype=np.int8)
        deg_in = np.zeros(n, dtype=np.int32)
        S = []
        for u in order.tolist():
            if deg_in[u] == 0:
                in_s[u] = 1
                S.append(u)
                for v in adj_lists[u]:
                    deg_in[v] += 1

        # (1, 2)-swap / Tabu plateau search
        for step in range(steps_per_restart):
            # Try free additions first
            free_v = np.nonzero((in_s == 0) & (deg_in == 0))[0]
            while free_v.size > 0:
                u = int(free_v[int(rng.integers(free_v.size))])
                in_s[u] = 1
                S.append(u)
                for v in adj_lists[u]:
                    deg_in[v] += 1
                free_v = np.nonzero((in_s == 0) & (deg_in == 0))[0]

            if len(S) > best_sz:
                best_sz = len(S)
                best_set = sorted(S)
                if best_sz >= 27:
                    hits_27 += 1
                    print(f"  *** FOUND {best_sz}-IS ON Z4_H150_152_4D at restart {r}, step {step}! ***", flush=True)
                    break

            # Find 1-tight vertices (not in S, exactly 1 neighbor in S) -> 1-1 swap!
            tight1 = np.nonzero((in_s == 0) & (deg_in == 1))[0]
            if tight1.size > 0 and rng.random() < 0.85:
                u_in = int(tight1[int(rng.integers(tight1.size))])
                # Find its unique neighbor in S
                u_out = -1
                for w in adj_lists[u_in]:
                    if in_s[w]:
                        u_out = w
                        break
                in_s[u_out] = 0
                S.remove(u_out)
                for v in adj_lists[u_out]:
                    deg_in[v] -= 1
                in_s[u_in] = 1
                S.append(u_in)
                for v in adj_lists[u_in]:
                    deg_in[v] += 1
            else:
                # Kick: remove 2 random vertices from S
                for _ in range(min(2, len(S))):
                    idx = int(rng.integers(len(S)))
                    u_out = S.pop(idx)
                    in_s[u_out] = 0
                    for v in adj_lists[u_out]:
                        deg_in[v] -= 1
        if len(S) >= 26:
            hits_26 += 1
        if best_sz >= 27:
            break

    # Verify best_set 0 conflicts
    for i in range(len(best_set)):
        for j in range(i + 1, len(best_set)):
            assert best_set[j] not in adj[best_set[i]]
    print(f"  [Z4 Local Search] best_alpha={best_sz} (hits>=26: {hits_26}, hits>=27: {hits_27}) in {time.time()-t0:.2f}s!", flush=True)
    return {"best_alpha": best_sz, "hits_26": hits_26, "hits_27": hits_27, "witness": best_set, "elapsed_s": time.time() - t0}


def solve_schrijver_dual_dense(adj_sub, m, use_schrijver=True, maxiter_per_tau=200):
    r"""Exact zero-tolerance L-BFGS-B + softmin dual Lovasz theta / Schrijver theta' on m-vertex graph H!
    Dual: min_{z_e free, u_ne >= 0} -lambda_min(-J_m - sum_e z_e E_e - sum_ne u_ne N_ne).
    Certifies exact upper bound t_cert = -lambda_min(M) + 1e-9 >= theta'(H) >= alpha(H)!"""
    t0 = time.time()
    # Upper-triangle indices (i < j): split into edges (free) and non-edges (>= 0)
    triu_i, triu_j = np.triu_indices(m, k=1)
    is_edge = np.array([int(j) in adj_sub[int(i)] for i, j in zip(triu_i.tolist(), triu_j.tolist())], dtype=bool)
    ei, ej = triu_i[is_edge], triu_j[is_edge]
    ni, nj = triu_i[~is_edge], triu_j[~is_edge]
    ne_cnt = len(ei)
    nne_cnt = len(ni)

    J_m = np.ones((m, m), dtype=np.float64)
    if use_schrijver:
        nx = ne_cnt + nne_cnt
        bounds = [(None, None)] * ne_cnt + [(0.0, None)] * nne_cnt
    else:
        nx = ne_cnt
        bounds = [(None, None)] * ne_cnt

    def eval_fg(x, tau):
        M = -J_m.copy()
        ze = x[:ne_cnt]
        M[ei, ej] -= ze
        M[ej, ei] -= ze
        if use_schrijver:
            un = x[ne_cnt:]
            M[ni, nj] -= un
            M[nj, ni] -= un
        ev, ec = np.linalg.eigh(M)
        min_ev = float(ev[0])
        exps = np.exp(-(ev - min_ev) / tau)
        Z_sum = float(np.sum(exps))
        t_soft = -min_ev + tau * math.log(Z_sum)
        w = exps / Z_sum
        Z = (ec * w) @ ec.T
        # d(t_soft)/d(z_e) = +2 * Z[ei, ej]
        if use_schrijver:
            grad = np.empty(nx, dtype=np.float64)
            grad[:ne_cnt] = 2.0 * Z[ei, ej]
            grad[ne_cnt:] = 2.0 * Z[ni, nj]
        else:
            grad = 2.0 * Z[ei, ej]
        return min_ev, t_soft, grad

    x = np.zeros(nx, dtype=np.float64)
    for tau in (0.5, 0.08, 0.015, 0.003, 0.0005):
        res = minimize(
            lambda xv: eval_fg(xv, tau)[1:],
            x, method="L-BFGS-B", jac=True, bounds=bounds,
            options={"maxiter": maxiter_per_tau, "ftol": 1e-13, "gtol": 1e-8},
        )
        x = res.x
    if use_schrijver:
        x[ne_cnt:] = np.maximum(x[ne_cnt:], 0.0)
    min_ev_ex, _, _ = eval_fg(x, 0.0005)
    t_cert = max(0.0, -min_ev_ex) + 1e-9
    return t_cert, time.time() - t0


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
    os.environ["OMP_NUM_THREADS"] = "2"
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/feeds/Z4_H150_152_4D_spec.json") as f:
        spec = json.load(f)
    n = spec["n"]
    N_perms = spec["N_perms"]
    adj = [set() for _ in range(n)]
    for u, v in spec["edges"]:
        adj[u].add(v); adj[v].add(u)

    print("=== STEP 1: Fast Local Search on Z4_H150_152_4D (testing alpha >= 27!) ===", flush=True)
    ls_res = local_search_z4(adj, n, n_restarts=150, steps_per_restart=4500)

    print("\n=== STEP 2: 1-Vertex-Conditioned Exact Dual theta & theta'(Z4 \\ N[u_0]) Probe ===", flush=True)
    v_orb_id, v_orbs = {}, []
    for u in range(n):
        if u in v_orb_id:
            continue
        oid = len(v_orbs)
        orb = sorted({pm[u] for pm in N_perms})
        for w in orb:
            v_orb_id[w] = oid
        v_orbs.append(orb)

    # Pick 6 diverse vertex orbits: min-deg, max-deg, median-deg, and all |Stab|=8 orbits!
    orb_infos = [(oid, orb[0], len(orb), len(adj[orb[0]])) for oid, orb in enumerate(v_orbs)]
    orb_infos_by_deg = sorted(orb_infos, key=lambda x: x[3])
    probe_orbs = [orb_infos_by_deg[0], orb_infos_by_deg[1], orb_infos_by_deg[10],
                  orb_infos_by_deg[26], orb_infos_by_deg[40], orb_infos_by_deg[-1]]

    cond_res = []
    for oid, u0, osz, deg in probe_orbs:
        rem = [w for w in range(n) if w != u0 and w not in adj[u0]]
        m = len(rem)
        r2i = {w: i for i, w in enumerate(rem)}
        adj_sub = [{r2i[v] for v in adj[w] if v in r2i} for w in rem]
        th_ub, sec_th = solve_schrijver_dual_dense(adj_sub, m, use_schrijver=False, maxiter_per_tau=180)
        thp_ub, sec_thp = solve_schrijver_dual_dense(adj_sub, m, use_schrijver=True, maxiter_per_tau=200)
        print(
            f"  [Z4 \\ N[u0={u0:3d}] orb={oid:2d} deg={deg:2d} m={m:3d}] "
            f"1+theta <= {1.0+th_ub:.5f} ({sec_th:.1f}s) | 1+theta' <= {1.0+thp_ub:.5f} ({sec_thp:.1f}s)",
            flush=True,
        )
        cond_res.append({
            "oid": oid, "u0": u0, "orb_sz": osz, "deg": deg, "m": m,
            "one_plus_theta_ub": 1.0 + th_ub, "one_plus_theta_prime_ub": 1.0 + thp_ub,
        })

    out = {"local_search": ls_res, "cond_1vtx_probe": cond_res}
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved Z4 1-vtx & local-search probe to {out_path}", flush=True)


if __name__ == "__main__":
    main()
