r"""Stage 23 Cycle 2 - Wedge D Probe 2 (Target D2):
Exact Frequency-Orbit & Stab_{B_2}(k)-Irrep Dual Anatomy of Las_2(C_7^2) (= 10.008576)!

Extracts:
  1. Exact dual trace weight Tr(Z_k) across all 10 B_2 frequency orbits k of Las_2(C_7^2).
  2. Exact Stab_{B_2}(k) Wedderburn decomposition of each 21x21 frequency block (showing which
     Stab-irreps carry 99%+ of the dual bound 11.0069 -> 10.0086!).
  3. Exact frequency-ablation table (solving Las_2(C_7^2) using ONLY k=0 + top-1/2/3/4/5 k-orbits,
     and ONLY Stab-trivial blocks!) to guide our exact Stab_{B_3}(k) CPU_DENSE solve of Las_2(C_7^3) < 34.0
     and Stab_{B_4}(k) probe of Las_2(C_7^4) (< 112?!)!
"""

import itertools
import json
import math
import os
import time
import numpy as np
import cvxpy as cp


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
    os.environ["OMP_NUM_THREADS"] = "2"
    t0 = time.time()
    p = 7
    N = 49
    verts = list(itertools.product(range(7), repeat=2))

    def is_adj(u, v):
        return u != v and all(((u[j] - v[j]) % 7) in (0, 1, 6) for j in range(2))

    h_list, seen = [], set()
    for h in verts:
        if h == (0, 0) or h in seen:
            continue
        if not is_adj((0, 0), ((2 * h[0]) % 7, (2 * h[1]) % 7)):
            seen.add(h); seen.add(((-h[0]) % 7, (-h[1]) % 7)); h_list.append(h)
    Sa = [((0, 0),)] + [(((-h[0]) % 7, (-h[1]) % 7), h) for h in h_list]
    n_st = len(Sa)  # 21
    h_to_st = {(0, 0): 0}
    for hi, h in enumerate(h_list):
        h_to_st[h] = 1 + hi
        h_to_st[((-h[0]) % 7, (-h[1]) % 7)] = 1 + hi

    perms = list(itertools.permutations(range(2)))
    signs = list(itertools.product([1, -1], repeat=2))
    B2 = [(pr, sg) for pr in perms for sg in signs]

    def canon_iset(U):
        U_s = tuple(sorted(U))
        best = None
        for u0 in U_s:
            sh = [((u[0] - u0[0]) % 7, (u[1] - u0[1]) % 7) for u in U_s]
            for pr, sg in B2:
                img = tuple(sorted(((sg[0]*x[pr[0]]) % 7, (sg[1]*x[pr[1]]) % 7) for x in sh))
                if best is None or img < best:
                    best = img
        return (len(U_s), best)

    var_map = {canon_iset([(0, 0)]): 0}
    h_vid2 = []
    for h in h_list:
        ck = canon_iset([(0, 0), ((2 * h[0]) % 7, (2 * h[1]) % 7)])
        if ck not in var_map:
            var_map[ck] = len(var_map)
        h_vid2.append(var_map[ck])

    VID = np.full((n_st, n_st, N), -1, dtype=np.int32)
    for a in range(n_st):
        for b in range(n_st):
            for ci, c in enumerate(verts):
                Sb_c = [((c[0] + v[0]) % 7, (c[1] + v[1]) % 7) for v in Sa[b]]
                if any(is_adj(u, v) for u in Sa[a] for v in Sb_c):
                    continue
                ck = canon_iset(set(Sa[a]) | set(Sb_c))
                if ck not in var_map:
                    var_map[ck] = len(var_map)
                VID[a, b, ci] = var_map[ck]
    n_vars = len(var_map)

    # All 10 B_2 frequency orbits
    k_orbs = {}
    for k in verts:
        ck = tuple(sorted(min(x, (-x) % 7) for x in k))
        k_orbs.setdefault(ck, []).append(k)
    k_list = sorted(k_orbs.keys())  # canonical reps!

    # Precompute A_blk for each of the 10 frequency orbits
    A_blks = {}
    for ck in k_list:
        k = ck
        cos_c = np.array([math.cos(2.0 * math.pi * ((k[0]*c[0] + k[1]*c[1]) % 7) / 7.0) for c in verts])
        A = np.zeros((n_st * n_st, n_vars), dtype=np.float64)
        for a in range(n_st):
            for b in range(n_st):
                for ci in range(N):
                    vid = VID[a, b, ci]
                    if vid >= 0:
                        A[a * n_st + b, vid] += cos_c[ci]
        A_blks[ck] = A

    sqN = math.sqrt(float(N))

    def solve_subset(active_ks, stab_triv_only=False):
        y = cp.Variable(n_vars, nonneg=True)
        cons = []
        for ck in active_ks:
            k = ck
            Mk = cp.reshape(A_blks[ck] @ y, (n_st, n_st), order="C")
            if stab_triv_only:
                # Project onto Stab_{B_2}(k)-invariant states (remember +-k is same since M is even in c!)
                # Wait: Stab_pm(k) = {g in B_2 : g(k) in {k, -k}}!
                stab = []
                for pr, sg in B2:
                    gk = ((sg[0]*k[pr[0]]) % 7, (sg[1]*k[pr[1]]) % 7)
                    if gk == k or gk == ((-k[0]) % 7, (-k[1]) % 7):
                        stab.append((pr, sg))
                # Orbits of states under stab
                st_orbs, seen_s = [], set()
                for a in range(n_st):
                    if a in seen_s:
                        continue
                    h0 = (0, 0) if a == 0 else h_list[a - 1]
                    orb = sorted({h_to_st[((sg[0]*h0[pr[0]]) % 7, (sg[1]*h0[pr[1]]) % 7)] for pr, sg in stab})
                    for u in orb:
                        seen_s.add(u)
                    st_orbs.append(orb)
                Q = np.zeros((n_st, len(st_orbs)), dtype=np.float64)
                for oi, orb in enumerate(st_orbs):
                    Q[orb, oi] = 1.0 / math.sqrt(len(orb))
                Mk_r = Q.T @ Mk @ Q
                if ck == (0, 0):
                    v_ap = cp.hstack([sqN * y[0], sqN * y[h_vid2]])
                    v_r = v_ap @ Q
                    M0 = cp.bmat([[np.array([[1.0]]), v_r[None, :]], [v_r[:, None], Mk_r]])
                    cons.append(0.5 * (M0 + M0.T) >> 0)
                else:
                    cons.append(0.5 * (Mk_r + Mk_r.T) >> 0)
            else:
                if ck == (0, 0):
                    v_ap = cp.hstack([sqN * y[0], sqN * y[h_vid2]])
                    M0 = cp.bmat([[np.array([[1.0]]), v_ap[None, :]], [v_ap[:, None], Mk]])
                    cons.append(0.5 * (M0 + M0.T) >> 0)
                else:
                    cons.append(0.5 * (Mk + Mk.T) >> 0)
        prob = cp.Problem(cp.Maximize(N * y[0]), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
        traces = []
        for idx, ck in enumerate(active_ks):
            Z = cons[idx].dual_value
            traces.append((str(ck), float(np.trace(Z)), int(Z.shape[0])))
        return float(prob.value), traces

    full_val, full_traces = solve_subset(k_list, stab_triv_only=False)
    print(f"=== FULL Las_2(C_7^2) = {full_val:.6f} (10 frequency blocks) ===", flush=True)
    tot_tr = sum(t[1] for t in full_traces)
    for ks, tr, dim in sorted(full_traces, key=lambda x: -x[1]):
        print(f"  k={ks:8s} (dim={dim:2d}): dual_trace={tr:8.4f} ({100*tr/tot_tr:5.1f}%)", flush=True)

    # Test Stab_{B_2}(k)-TRIVIAL ONLY across all 10 frequency orbits!!
    triv_val, triv_traces = solve_subset(k_list, stab_triv_only=True)
    print(f"\n=== Stab_pm(k)-TRIVIAL-ONLY Las_2(C_7^2) = {triv_val:.6f} (block dims={[t[2] for t in triv_traces]}) ===", flush=True)

    # Test frequency-orbit subsets:
    # 1. c_3 = 0 frequencies ONLY ({0,1,2}^2: 6 orbits!)
    k_c3_0 = [k for k in k_list if 3 not in k]
    v_c3_0, _ = solve_subset(k_c3_0, stab_triv_only=False)
    # 2. c_3 <= 1 frequencies (9 orbits, dropping ONLY (3,3)!)
    k_c3_1 = [k for k in k_list if k.count(3) <= 1]
    v_c3_1, _ = solve_subset(k_c3_1, stab_triv_only=False)
    # 3. Top-K frequency orbits by dual trace!
    ranked_k = [eval(ks) for ks, _, _ in sorted(full_traces, key=lambda x: -x[1])]
    if (0, 0) in ranked_k:
        ranked_k.remove((0, 0))
    ranked_k = [(0, 0)] + ranked_k
    ablation = {}
    for m in (1, 2, 3, 4, 5, 6, 8, 10):
        vm, _ = solve_subset(ranked_k[:m], stab_triv_only=False)
        ablation[f"top_{m}"] = {"ks": [str(x) for x in ranked_k[:m]], "val": vm}
        print(f"  Top-{m:2d} k-orbits ({[str(x) for x in ranked_k[:m]]}): Las_2 = {vm:.6f}", flush=True)

    print(f"  c_3 == 0 k-orbits ONLY ({len(k_c3_0)} blks): Las_2 = {v_c3_0:.6f}", flush=True)
    print(f"  c_3 <= 1 k-orbits ONLY ({len(k_c3_1)} blks): Las_2 = {v_c3_1:.6f}", flush=True)

    out = {
        "full_val": full_val,
        "full_dual_traces": full_traces,
        "stab_triv_only_val": triv_val,
        "stab_triv_dims": [(t[0], t[2]) for t in triv_traces],
        "c3_eq_0_val": v_c3_0,
        "c3_le_1_val": v_c3_1,
        "top_k_ablation": ablation,
        "elapsed_s": time.time() - t0,
    }
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d2_las2_d2_freq_ablation.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved Las_2(C_7^2) dual anatomy to {out_path}", flush=True)


if __name__ == "__main__":
    main()
