#!/usr/bin/env python3
r"""
Stage 35 Phase 2 — Track 35-T3 Script 3 (WP3.2 Non-Centrosymmetric Partial-Flip Quotient Attack from [spark S1]):
Consumes Track 35-T2's exact exported quotient graphs (`phase2_track2/quotients/`):
  1. d6_F33_ltimes_L1_ord42 (N=2,177, E=618,401, dens=0.2611, th_w in [1277.5, 1281.6], target=1,198)
  2. d5_F32_ord6            (N=2,443, E=243,040, dens=0.0815, th_w <= 399.58, target=368)
  3. d5_F41_ord8            (N=1,911, E=201,243, dens=0.1103, th_w <= 395.36, target=368)
  4. d6_F33_ord6            (N=17,759, dens=0.0367, target=1,198)
  5. d7_F33m1_ltimes_L1_ord42 (N=16,219, -I=False, target=3,904)

Runs BOTH compiled C++ OpenMP weighted DLS + cluster-tunneling (`<= 6T`) AND exact greedy clique-cover CP-SAT
(on all compact quotients N <= 2,500), independently lifting EVERY winning orbit set via the affine generators
back to full C_7^{\boxtimes n} and 100% pairwise verifying zero conflicts!

CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, temp files cleaned immediately.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
from ortools.sat.python import cp_model

from run_35_t3_wp31_q343_exact import TH_C7, verify_c7_independent
from run_35_t3_wp31_primal_sweep import run_cpp_dls

QUOT_DIR = "/home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/phase2_track2/quotients"


def expand_orbit(rep, generators):
    """Exact BFS orbit expansion of a single vector rep under affine maps x -> (M x + v) mod 7."""
    seen = {tuple(int(x) for x in rep)}
    q = [tuple(int(x) for x in rep)]
    mats = [(np.array(g["M"], dtype=np.int64), np.array(g["v"], dtype=np.int64)) for g in generators]
    while q:
        cur = q.pop()
        cv = np.array(cur, dtype=np.int64)
        for M, v in mats:
            nxt = tuple(((M @ cv + v) % 7).tolist())
            if nxt not in seen:
                seen.add(nxt); q.append(nxt)
    return sorted(seen)


def lift_and_verify_quotient(n, generators, canon_reps, weights, selected_ids):
    pts = []
    tot_w = 0
    for idx in selected_ids:
        orb = expand_orbit(canon_reps[idx], generators)
        assert len(orb) == weights[idx], f"Orbit size {len(orb)} != weight {weights[idx]}!"
        pts.extend(orb)
        tot_w += weights[idx]
    arr = np.array(pts, dtype=np.int64)
    # Verify all distinct and zero C_7^{\boxtimes n} edges!
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    assert len(np.unique(arr @ p7)) == tot_w, "Duplicate lifted points!"
    assert verify_c7_independent(arr), f"PAIRWISE C_7^{n} VERIFICATION FAILED!"
    return tot_w, arr


def clique_cover_cpsat_weighted(V, weights, edges, warm_ids, time_limit=30.0):
    """Greedy edge-covering maximal clique cover + weighted OR-Tools CP-SAT."""
    t0 = time.time()
    adj = np.zeros((V, V), dtype=bool)
    for u, v in edges:
        adj[u, v] = True; adj[v, u] = True
    uncov = adj.copy()
    cliques = []
    while True:
        degs = uncov.sum(axis=1)
        u = int(np.argmax(degs))
        if degs[u] == 0:
            break
        nbrs_u = np.where(uncov[u])[0]
        v = int(nbrs_u[np.argmax(degs[nbrs_u])])
        clq = [u, v]
        cand = np.where(adj[u] & adj[v])[0]
        while len(cand) > 0:
            sub = uncov[np.ix_(cand, clq)].sum(axis=1)
            w = int(cand[np.argmax(sub)])
            clq.append(w)
            cand = cand[adj[w, cand]]
        cliques.append(clq)
        idx = np.array(clq)
        uncov[np.ix_(idx, idx)] = False

    max_clq = max((len(c) for c in cliques), default=0)
    model = cp_model.CpModel()
    y = [model.NewBoolVar(f"y{i}") for i in range(V)]
    for clq in cliques:
        model.Add(sum(y[i] for i in clq) <= 1)
    for i in warm_ids:
        model.AddHint(y[i], 1)
    model.Maximize(sum(int(weights[i]) * y[i] for i in range(V)))
    sv = cp_model.CpSolver()
    sv.parameters.num_search_workers = 6
    sv.parameters.max_time_in_seconds = time_limit
    st = sv.Solve(model)
    lb = int(round(sv.ObjectiveValue()))
    ub = int(round(sv.BestObjectiveBound()))
    sel = [i for i in range(V) if sv.Value(y[i]) == 1]
    return lb, ub, sv.StatusName(st), sel, len(cliques), max_clq, round(time.time() - t0, 2)


def solve_exported_quotient(fname, dls_restarts, dls_iters, cpsat_sec=0.0):
    t0 = time.time()
    path = os.path.join(QUOT_DIR, fname)
    with open(path) as f:
        data = json.load(f)
    meta = data["meta"]
    name = meta["name"]; n = meta["n"]; V = meta["N_orb"]
    weights = data["weights"]; canon_reps = data["canon_reps"]; generators = data["generators"]
    target = meta["target_c23"]

    edges = []
    if "upper_adj" in data and data["upper_adj"] is not None:
        for u, nbrs in enumerate(data["upper_adj"]):
            for v in nbrs:
                edges.append((u, int(v)))
    else:
        # Reconstruct edges fast from canon_reps + generators!
        p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
        T_n = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
        T_n = T_n[np.any(T_n != 0, axis=1)]
        pt_to_orb = -np.ones(7 ** n, dtype=np.int32)
        for oid in range(V):
            for pt in expand_orbit(canon_reps[oid], generators):
                pt_to_orb[int(np.array(pt, dtype=np.int64) @ p7)] = oid
        for oid in range(V):
            v0 = np.array(canon_reps[oid], dtype=np.int64)
            nbr_ids = np.unique(pt_to_orb[((v0[None, :] + T_n) % 7) @ p7])
            for nid in nbr_ids:
                if int(nid) > oid:
                    edges.append((oid, int(nid)))

    print(f"\n=== [{name}] n={n}, |G|={meta['order']}, -I={meta['has_minusI']}, V={V}, E={len(edges)}, th_w_ub={meta.get('th_w_exact_ub')}, target={target} ===", flush=True)
    bw, dls_sel = run_cpp_dls(V, weights, edges, [], dls_restarts, dls_iters, threads=6, target_w=target, seed=35800 + n * 100 + meta["order"])
    ver_w, _ = lift_and_verify_quotient(n, generators, canon_reps, weights, dls_sel)
    assert ver_w == bw
    print(f"  [C++ DLS] VERIFIED |I| = {bw} (rate={bw**(1/n):.5f}, ratio={bw/TH_C7**n:.4f} vs req {target/TH_C7**n:.4f}) ({time.time()-t0:.2f}s)", flush=True)

    best_w, best_sel = bw, dls_sel
    cp_info = None
    if cpsat_sec > 0 and V <= 2500:
        lb, ub, st, sel, n_clq, max_clq, el_cp = clique_cover_cpsat_weighted(V, weights, edges, dls_sel, time_limit=cpsat_sec)
        ver_cp, _ = lift_and_verify_quotient(n, generators, canon_reps, weights, sel)
        assert ver_cp == lb
        if lb > best_w:
            best_w, best_sel = lb, sel
        print(f"  [CP-SAT CLIQUE] cliques={n_clq} (max={max_clq}) | alpha_w in [{lb}, {ub}] ({st}) => VERIFIED |I|={best_w} (rate={best_w**(1/n):.5f}, ratio={best_w/TH_C7**n:.4f}) ({el_cp}s)", flush=True)
        cp_info = {"n_cliques": n_clq, "max_clique": max_clq, "lb": lb, "ub": ub, "status": st, "elapsed_sec": el_cp}

    return {
        "name": name, "n": n, "order": meta["order"], "has_minusI": meta["has_minusI"],
        "V_orb": V, "n_edges": len(edges), "dens": round(2.0 * len(edges) / max(1, V * (V - 1)), 5),
        "th_w_exact_ub": meta.get("th_w_exact_ub"), "target_c23": target,
        "dls_verified_size": bw, "best_verified_size": best_w,
        "best_rate": round(best_w ** (1.0 / n), 6),
        "ratio_to_th_n": round(best_w / (TH_C7 ** n), 6),
        "required_ratio_c23": round(target / (TH_C7 ** n), 6),
        "breaks_corridor": bool(best_w >= target),
        "cpsat": cp_info,
        "best_selected_orbit_ids": best_sel,
        "elapsed_sec": round(time.time() - t0, 2),
    }


def solve_d7_f33m1_ltimes_l1():
    """Reconstruct & run C++ DLS on Track 35-T2's non-product n=7 survivor d7_F33m1_ltimes_L1_ord42 (N=16,219)."""
    t0 = time.time()
    n = 7
    N = 7 ** 7
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    # Generators: g1 = T_3 (+) C_3 (+) (-1) on (x0,x1,x2 | x3,x4,x5 | x6):
    #   T_3(x0,x1,x2) = (-x2, x0, x1); C_3(x3,x4,x5) = (x5, x3, x4); (-1)(x6) = -x6
    #   g2 = translation by L_1 = (0,0,0,1,2,4,0)
    M1 = np.array([
        [0, 0, 6, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 1, 0],
        [0, 0, 0, 1, 0, 0, 0],
        [0, 0, 0, 0, 1, 0, 0],
        [0, 0, 0, 0, 0, 0, 6],
    ], dtype=np.int64)
    v1 = np.zeros(7, dtype=np.int64)
    M2 = np.eye(7, dtype=np.int64)
    v2 = np.array([0, 0, 0, 1, 2, 4, 0], dtype=np.int64)
    gens = [{"M": M1.tolist(), "v": v1.tolist()}, {"M": M2.tolist(), "v": v2.tolist()}]

    # Vectorized orbit construction on 7^7 = 823,543!
    pts = np.array(list(product(range(7), repeat=7)), dtype=np.int64)
    p_g1 = ((pts @ M1.T) % 7) @ p7
    p_g2 = ((pts + v2[None, :]) % 7) @ p7
    orb_id = -np.ones(N, dtype=np.int32)
    surv_reps = []
    surv_w = []
    pt_to_surv = -np.ones(N, dtype=np.int32)
    for u in range(N):
        if orb_id[u] != -1: continue
        # BFS
        q = [u]; orb_id[u] = 0; o = [u]
        while q:
            cur = q.pop()
            for nxt in (int(p_g1[cur]), int(p_g2[cur])):
                if orb_id[nxt] == -1:
                    orb_id[nxt] = 0; q.append(nxt); o.append(nxt)
        # Check internal independence of orbit o from rep o[0]!
        if len(o) == 1:
            ok = True
        else:
            v0 = pts[o[0]]
            d = np.abs(pts[o[1:]] - v0[None, :])
            d = np.minimum(d, 7 - d)
            ok = (int(d.max(axis=1).min()) >= 2)
        if ok:
            sid = len(surv_reps)
            surv_reps.append(pts[o[0]].tolist())
            surv_w.append(len(o))
            for x in o: pt_to_surv[x] = sid
    V = len(surv_reps)
    print(f"\n=== [d7_F33m1_ltimes_L1_ord42] n=7, V_surv={V} (expected 16219), build={time.time()-t0:.2f}s ===", flush=True)
    # Build edges!
    T7 = np.array(list(product([0, 1, 6], repeat=7)), dtype=np.int64)
    T7 = T7[np.any(T7 != 0, axis=1)]
    edges = []
    for sid in range(V):
        v0 = np.array(surv_reps[sid], dtype=np.int64)
        nbrs = np.unique(pt_to_surv[((v0[None, :] + T7) % 7) @ p7])
        for nid in nbrs:
            if int(nid) > sid:
                edges.append((sid, int(nid)))
    dens = 2.0 * len(edges) / max(1, V * (V - 1))
    print(f"  edges={len(edges)}, dens={dens:.5f} ({time.time()-t0:.2f}s); running C++ DLS...", flush=True)
    bw, sel = run_cpp_dls(V, surv_w, edges, [], restarts=18, iters=30000, threads=6, target_w=3904, seed=35991)
    ver_w, _ = lift_and_verify_quotient(7, gens, surv_reps, surv_w, sel)
    assert ver_w == bw
    el = round(time.time() - t0, 2)
    print(f"  [C++ DLS d7_F33m1_ltimes_L1_ord42] VERIFIED |I| = {bw} (rate={bw**(1/7):.5f}, ratio={bw/TH_C7**7:.4f} vs req {3904/TH_C7**7:.4f}) ({el}s)", flush=True)
    return {
        "name": "d7_F33m1_ltimes_L1_ord42", "n": 7, "order": 42, "has_minusI": False,
        "V_orb": V, "n_edges": len(edges), "dens": round(dens, 5),
        "target_c23": 3904, "dls_verified_size": bw, "best_verified_size": bw,
        "best_rate": round(bw ** (1.0 / 7.0), 6),
        "ratio_to_th_n": round(bw / (TH_C7 ** 7), 6),
        "required_ratio_c23": round(3904 / (TH_C7 ** 7), 6),
        "breaks_corridor": bool(bw >= 3904),
        "elapsed_sec": el,
    }


def main():
    t0 = time.time()
    out = {}
    out["d6_F33_ltimes_L1_ord42"] = solve_exported_quotient("d6_F33_ltimes_L1_ord42.json", 60, 100000, cpsat_sec=35.0)
    out["d5_F41_ord8"] = solve_exported_quotient("d5_F41_ord8.json", 60, 100000, cpsat_sec=25.0)
    out["d5_F32_ord6"] = solve_exported_quotient("d5_F32_ord6.json", 60, 100000, cpsat_sec=25.0)
    out["d6_F33_ord6"] = solve_exported_quotient("d6_F33_ord6.json", 24, 35000, cpsat_sec=0.0)
    out["d7_F33m1_ltimes_L1_ord42"] = solve_d7_f33m1_ltimes_l1()

    d = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(d, "wp32_partial_flips_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
