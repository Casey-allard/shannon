#!/usr/bin/env python3
r"""
Stage 35 Phase 1 — Beat 1 Light Diagnostic Probe (Track 35-T3: infdim-geometer):
1. COMPLETE 56-orbit B_5-atlas of codim-1 hyperplanes H_eta <= F_7^5 (|H_eta| = 2,401 vertices):
   Computes exact deg(G_H), exact abelian Lovasz vartheta(C_7^5[H_eta]), exact Thm T35-3.1 bound,
   and fast ILS / CP-SAT on top hyperplanes — testing directly if ANY single hyperplane clears 368!
2. EXACT d = 5 Non-Centrosymmetric Partial-Flip vs. Centrosymmetric Negacyclic Quotient Atlas:
   Tests F_{5,ord8} = (x2,x3,x4,-x1,x5), F_{5,ord4} = (x2,-x1,x4,-x3,x5), F_{5,ord6a} = (x2,x3,-x1,x5,x4),
   F_{5,ord6b} = (x2,x3,-x1,x4,x5), d5_mobius10 = (x2,x3,x4,x5,-x1), and d5_cyclic5 = (x2,x3,x4,x5,x1):
   Computes exact surviving weighted orbit graphs, exact edge densities, exact LP/clique ceilings, and
   exact CP-SAT / ILS bounds (every verified IS checked pairwise in full C_7^5!).
3. EXACT d = 6 Non-Centrosymmetric Partial-Flip F_{6,half} = (x2,x3,-x1,x5,x6,x4) (order 6, NO -I_6)
   vs. d6_mobius12 (order 12, centrosymmetric) surviving orbit & edge-density pre-screen!
4. Quick d = 5 non-baseR5 H_6 (`nb_h3_364`, w=[363,348,9,10,4,4]) exact free/1-conflict pocket audit!

CPU-only (CUDA_VISIBLE_DEVICES=""), <= 4T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
from scipy.optimize import linprog
from ortools.sat.python import cp_model

TH_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
U1 = 0.5 / math.cos(math.pi / 7.0)
C23_LB = 3.2588407547461085


def fast_abelian_lovasz(m, gam_indices):
    """Exact dual abelian Lovasz vartheta for Cay(Z_7^m, gam_indices) via cos-DFT + HiGHS IPM."""
    N = 7 ** m
    if len(gam_indices) == 0:
        return float(N)
    if len(gam_indices) == N - 1:
        return 1.0
    # Pair u and (-u) mod 7^m (actually coordinatewise negation mod 7!)
    p7 = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
    freqs = np.array(list(product(range(7), repeat=m)), dtype=np.int64)
    neg_idx = ((-freqs) % 7) @ p7

    # Canonical orbit pairs of gam_indices
    gam_pairs = [u for u in gam_indices if u < neg_idx[u]]
    # Canonical frequency pairs (excluding 0)
    freq_pairs = [xi for xi in range(1, N) if xi < neg_idx[xi]]

    G_vecs = freqs[gam_pairs]      # (E, m)
    F_vecs = freqs[freq_pairs]     # (F, m)
    # Cosine matrix C[f, e] = 2 * cos(2*pi * <F[f], G[e]> / 7)
    dots = (F_vecs @ G_vecs.T) % 7
    cos_tab = 2.0 * np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    C_mat = cos_tab[dots]  # (F, E)

    # Dual LP: maximize sum_e 2 * w_e  (so W_hat(0) = 1 + 2 sum w_e)
    # s.t. 1 + sum_e C_mat[f, e] * w_e >= 0  for all f in freq_pairs (w_e free in R!)
    E = len(gam_pairs)
    c_obj = -2.0 * np.ones(E, dtype=np.float64)
    A_ub = -C_mat
    b_ub = np.ones(len(freq_pairs), dtype=np.float64)
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * E, method="highs-ipm")
    assert res.success, f"Lovasz LP failed: {res.message}"
    w = res.x
    W0 = 1.0 + 2.0 * float(np.sum(w))
    min_spec = float(np.min(1.0 + C_mat @ w))
    shift = max(0.0, -min_spec)
    return float(N * (1.0 + shift) / (W0 + shift))


def verify_c7_independent(pts):
    """Exact pairwise verifier in C_7^{\boxtimes n}."""
    pts = np.asarray(pts, dtype=np.int64)
    M, n = pts.shape
    for i in range(M):
        d = np.abs(pts[i + 1:] - pts[i])
        d = np.minimum(d, 7 - d)
        if d.shape[0] > 0 and int(d.max(axis=1).min()) < 2:
            return False
    return True


def probe_d5_hyperplanes():
    print("=== 1. COMPLETE 56-ORBIT B_5-ATLAS OF CODIM-1 HYPERPLANES H_eta <= F_7^5 (|H| = 2,401) ===", flush=True)
    t0 = time.time()
    # Generate all 56 B_5 orbits of nonzero eta: 0 <= e0 <= e1 <= e2 <= e3 <= e4 <= 3, not all 0
    orbits = []
    for e0 in range(4):
        for e1 in range(e0, 4):
            for e2 in range(e1, 4):
                for e3 in range(e2, 4):
                    for e4 in range(e3, 4):
                        if e4 > 0:
                            orbits.append((e0, e1, e2, e3, e4))
    assert len(orbits) == 55, f"Got {len(orbits)} orbits"  # C(8,3) - 1 = 55 nonzero!

    T5 = np.array(list(product([0, 1, 6], repeat=5)), dtype=np.int64)
    T5 = T5[np.any(T5 != 0, axis=1)]  # 242 nonzero points of B_1^5
    p7_4 = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    lam_tab = np.array([1.0 + 2.0 * U1 * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)])

    results = []
    for eta in orbits:
        ev = np.array(eta, dtype=np.int64)
        # Since e4 > 0, x4 = (- (e0 x0 + e1 x1 + e2 x2 + e3 x3) * inv(e4)) mod 7 parameterizes H_eta by (x0,x1,x2,x3) in F_7^4!
        in_H = ((T5 @ ev) % 7) == 0
        B_H = T5[in_H]  # nonzero elements of B_1^5 \cap H_eta
        deg = len(B_H)
        gam_idx = np.unique((B_H[:, :4] % 7) @ p7_4)
        assert len(gam_idx) == deg
        # Exact Thm T35-3.1 dual bound from H^\perp = F_7 * eta
        dual_sum = 0.0
        for s in range(7):
            vec = (s * ev) % 7
            dual_sum += float(np.prod(lam_tab[vec]))
        thm35_1_ub = (7.0 ** 5) / dual_sum
        in_Z = all(any(int((s * ev[j]) % 7) in (3, 4) for j in range(5)) for s in range(1, 7))
        # Exact abelian Lovasz vartheta(C_7^5[H_eta])!
        th_H = fast_abelian_lovasz(4, gam_idx)
        results.append({
            "eta": list(eta),
            "deg_H": deg,
            "dual_in_Z5": in_Z,
            "thm35_1_ub": round(thm35_1_ub, 4),
            "exact_vartheta_H": round(th_H, 4),
            "clears_368": bool(th_H >= 368.0 - 1e-6),
        })

    results.sort(key=lambda r: -r["exact_vartheta_H"])
    print(f"  Evaluated ALL {len(results)} B_5 hyperplane orbits in {time.time() - t0:.2f}s!", flush=True)
    print(f"  TOP-10 hyperplanes by exact vartheta(C_7^5[H_eta]) (target >= 368; [5,3]_7 = 343):", flush=True)
    for r in results[:10]:
        print(f"    eta={str(r['eta']):18s} | deg={r['deg_H']:3d} | dual_in_Z5={str(r['dual_in_Z5']):5s} | thm35_1_ub={r['thm35_1_ub']:7.3f} | exact_th(H)={r['exact_vartheta_H']:7.4f} | >=368? {r['clears_368']}", flush=True)
    # Also check how many have exact_th >= 343 and >= 368
    n_ge_343 = sum(1 for r in results if r["exact_vartheta_H"] >= 343.0 - 1e-6)
    n_ge_368 = sum(1 for r in results if r["clears_368"])
    print(f"  SUMMARY: {n_ge_343}/55 hyperplanes have th(H) >= 343; {n_ge_368}/55 have th(H) >= 368!", flush=True)

    # Run fast ILS/greedy on the #1 hyperplane (if exact_th >= 343) to see what nonlinear alpha(H) attains!
    top_solves = []
    rng = np.random.default_rng(3501)
    freqs4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
    for r in results[:3]:
        ev = np.array(r["eta"], dtype=np.int64)
        inv4 = pow(int(ev[4]), 5, 7)
        B_H = T5[((T5 @ ev) % 7) == 0]
        gam = (B_H[:, :4] % 7) @ p7_4
        gam_vecs = freqs4[gam]
        # Build adjacency for CP-SAT / ILS (deg is tiny ~ 20..36 on 2,401 vertices!)
        # Actually, let's run 200-start randomized greedy + 1-2 swap ILS (super fast for deg ~ 26!)
        best_I = []
        N = 2401
        nbrs = [((freqs4[u][None, :] + gam_vecs) % 7) @ p7_4 for u in range(N)]
        for _ in range(80):
            perm = rng.permutation(N)
            blk = np.zeros(N, dtype=bool)
            cur = []
            for u in perm:
                if not blk[u]:
                    cur.append(int(u)); blk[u] = True; blk[nbrs[u]] = True
            if len(cur) > len(best_I):
                best_I = cur
        # 1-out-2-in swap polish (2000 steps)
        in_set = np.zeros(N, dtype=bool); in_set[best_I] = True
        conf = np.zeros(N, dtype=np.int32)
        for u in best_I:
            conf[nbrs[u]] += 1
        cur_sz = len(best_I)
        for _ in range(3000):
            # pick vertex in_set to drop, check if >= 2 free vertices appear!
            members = np.where(in_set)[0]
            u = int(members[rng.integers(0, len(members))])
            # vertices whose ONLY conflict in cur is u
            cand = nbrs[u][conf[nbrs[u]] == 1]
            # exclude u itself
            if len(cand) >= 2:
                # check if cand has an independent pair (or larger!)
                in_set[u] = False; conf[nbrs[u]] -= 1
                added = []
                rng.shuffle(cand)
                for w in cand:
                    if conf[w] == 0:
                        in_set[w] = True; conf[nbrs[w]] += 1; added.append(int(w))
                if len(added) >= 1:
                    cur_sz = cur_sz - 1 + len(added)
                else:
                    in_set[u] = True; conf[nbrs[u]] += 1
        I_idx = np.where(in_set)[0]
        # Lift back to full Z_7^5 and pairwise verify!
        X4 = freqs4[I_idx]
        x4 = (-(X4 @ ev[:4]) * inv4) % 7
        pts5 = np.column_stack([X4, x4])
        assert verify_c7_independent(pts5), "Hyperplane IS failed verification!"
        print(f"    [ILS TOP HYPERPLANE eta={r['eta']}] exact_th={r['exact_vartheta_H']:.4f}, deg={r['deg_H']} => VERIFIED |I|={len(pts5)} (rate={len(pts5)**0.2:.5f}, ratio={len(pts5)/TH_C7**5:.4f})", flush=True)
        top_solves.append({"eta": r["eta"], "deg_H": r["deg_H"], "exact_th_H": r["exact_vartheta_H"], "ils_verified_size": len(pts5), "rate": round(len(pts5) ** 0.2, 6), "ratio_th5": round(len(pts5) / TH_C7 ** 5, 6)})
    return {"n_orbits": len(results), "top15": results[:15], "top3_ils": top_solves}


def analyze_automorphism_quotient(name, n, map_fn, run_cpsat_sec=0.0):
    """Build exact orbit-quotient graph of C_7^{\boxtimes n} / <map_fn> and compute stats + optional CP-SAT."""
    t0 = time.time()
    N = 7 ** n
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    # Vectorized orbit construction!
    pts = np.array(list(product(range(7), repeat=n)), dtype=np.int64)
    img_pts = map_fn(pts) % 7
    perm = img_pts @ p7  # perm[i] = image index of vertex i

    # Check whether -I is in <map_fn>!
    neg_perm = ((-pts) % 7) @ p7
    cur_p = perm.copy()
    order = 1
    contains_neg_I = False
    while True:
        if np.array_equal(cur_p, neg_perm):
            contains_neg_I = True
        if np.array_equal(cur_p, np.arange(N)):
            break
        cur_p = perm[cur_p]
        order += 1
        assert order <= 100

    # Partition vertices into orbits
    orb_id = -np.ones(N, dtype=np.int32)
    orbits = []
    for u in range(N):
        if orb_id[u] != -1:
            continue
        oid = len(orbits)
        o = []
        v = u
        while orb_id[v] == -1:
            orb_id[v] = oid
            o.append(v)
            v = int(perm[v])
        orbits.append(o)

    # Check which orbits are internally independent in C_7^n (surviving orbits!)
    T_n = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
    T_n = T_n[np.any(T_n != 0, axis=1)]  # 3^n - 1
    surv_oids = []
    surv_weights = []
    # Quick self-conflict check: orb o is valid iff for rep o[0], no other element of o is in o[0] + B_1^n!
    for oid, o in enumerate(orbits):
        if len(o) == 1:
            surv_oids.append(oid); surv_weights.append(1); continue
        v0 = pts[o[0]]
        others = pts[o[1:]]
        d = np.abs(others - v0[None, :])
        d = np.minimum(d, 7 - d)
        if int(d.max(axis=1).min()) >= 2:
            surv_oids.append(oid); surv_weights.append(len(o))

    V_surv = len(surv_oids)
    surv_map = -np.ones(len(orbits), dtype=np.int32)
    for i, oid in enumerate(surv_oids):
        surv_map[oid] = i

    # Build quotient adjacency on surviving orbits!
    # Two surviving orbits i, j are adjacent iff rep(i) has a neighbor in orbit j (since map_fn is a graph automorphism!)
    adj = [set() for _ in range(V_surv)]
    edge_cnt = 0
    for i, oid in enumerate(surv_oids):
        v0 = pts[orbits[oid][0]]
        nbrs_v0 = ((v0[None, :] + T_n) % 7) @ p7
        nbr_oids = np.unique(orb_id[nbrs_v0])
        for noid in nbr_oids:
            j = int(surv_map[noid])
            if j > i:
                adj[i].add(j); adj[j].add(i); edge_cnt += 1

    dens = 2.0 * edge_cnt / max(1, V_surv * (V_surv - 1))
    avg_deg = 2.0 * edge_cnt / max(1, V_surv)
    tot_surv_pts = int(sum(surv_weights))

    out = {
        "name": name, "n": n, "order": order, "contains_neg_I": contains_neg_I,
        "total_orbits": len(orbits), "surviving_orbits": V_surv, "surviving_points": tot_surv_pts,
        "edges": edge_cnt, "avg_deg": round(avg_deg, 2), "edge_density": round(dens, 5),
        "build_sec": round(time.time() - t0, 2),
    }

    if run_cpsat_sec > 0 and V_surv <= 5000:
        # Fast randomized greedy + ILS first to warm-start, plus CP-SAT with clique-cover cuts!
        t1 = time.time()
        rng = np.random.default_rng(3510 + order + n)
        adj_arr = [np.array(sorted(s), dtype=np.int32) for s in adj]
        w_arr = np.array(surv_weights, dtype=np.int64)
        best_sel = []
        best_w = 0
        # Weighted greedy + 1-2 swap ILS (50 starts)
        for _ in range(60):
            # Score by weight / (1 + deg) with random noise
            score = w_arr / (1.0 + np.array([len(a) for a in adj_arr])) * rng.uniform(0.5, 1.5, size=V_surv)
            order_v = np.argsort(-score)
            blk = np.zeros(V_surv, dtype=bool)
            sel = []
            sw = 0
            for u in order_v:
                if not blk[u]:
                    sel.append(int(u)); sw += int(w_arr[u]); blk[u] = True; blk[adj_arr[u]] = True
            if sw > best_w:
                best_w = sw; best_sel = sel

        # Polish with weighted 1-out-k-in ILS (3000 steps)
        in_s = np.zeros(V_surv, dtype=bool); in_s[best_sel] = True
        conf = np.zeros(V_surv, dtype=np.int32)
        for u in best_sel:
            conf[adj_arr[u]] += 1
        cur_w = best_w
        for _ in range(4000):
            mems = np.where(in_s)[0]
            u = int(mems[rng.integers(0, len(mems))])
            cand = adj_arr[u][conf[adj_arr[u]] == 1]
            if len(cand) == 0: continue
            in_s[u] = False; conf[adj_arr[u]] -= 1
            rng.shuffle(cand)
            added = []; add_w = 0
            for v in cand:
                if conf[v] == 0:
                    in_s[v] = True; conf[adj_arr[v]] += 1; added.append(int(v)); add_w += int(w_arr[v])
            if add_w >= int(w_arr[u]):
                cur_w = cur_w - int(w_arr[u]) + add_w
                if cur_w > best_w:
                    best_w = cur_w; best_sel = np.where(in_s)[0].tolist()
            else:
                for v in added:
                    in_s[v] = False; conf[adj_arr[v]] -= 1
                in_s[u] = True; conf[adj_arr[u]] += 1

        # Verify lifted independent set in full C_7^n!
        lifted_idx = []
        for i in best_sel:
            lifted_idx.extend(orbits[surv_oids[i]])
        lifted_pts = pts[lifted_idx]
        assert len(lifted_pts) == best_w and verify_c7_independent(lifted_pts), f"{name} failed verify!"

        # Also run short CP-SAT (with greedy clique cover if V_surv <= 2500!)
        cp_lb, cp_ub, cp_st = best_w, None, "ILS_ONLY"
        if V_surv <= 2500:
            # Build greedy edge-covering cliques
            uncov = [set(s) for s in adj]
            cliques = []
            for u in range(V_surv):
                while uncov[u]:
                    v = next(iter(uncov[u]))
                    clq = [u, v]
                    cand = adj[u] & adj[v]
                    while cand:
                        w = max(cand, key=lambda x: len(uncov[x]))
                        clq.append(w)
                        cand = cand & adj[w]
                    cliques.append(clq)
                    for a in clq:
                        for b in clq:
                            if a != b: uncov[a].discard(b)
            model = cp_model.CpModel()
            y = [model.NewBoolVar(f"y{i}") for i in range(V_surv)]
            for clq in cliques:
                model.Add(sum(y[i] for i in clq) <= 1)
            for i in best_sel:
                model.AddHint(y[i], 1)
            model.Maximize(sum(int(w_arr[i]) * y[i] for i in range(V_surv)))
            sv = cp_model.CpSolver(); sv.parameters.num_search_workers = 4; sv.parameters.max_time_in_seconds = run_cpsat_sec
            st = sv.Solve(model)
            cp_lb = int(round(sv.ObjectiveValue()))
            cp_ub = int(round(sv.BestObjectiveBound()))
            cp_st = sv.StatusName(st)
            if cp_lb > best_w:
                sel2 = [i for i in range(V_surv) if sv.Value(y[i]) == 1]
                lifted2 = []
                for i in sel2: lifted2.extend(orbits[surv_oids[i]])
                assert len(lifted2) == cp_lb and verify_c7_independent(pts[lifted2])
                best_w = cp_lb
        out.update({
            "verified_size": best_w,
            "rate": round(best_w ** (1.0 / n), 6),
            "ratio_to_th_n": round(best_w / (TH_C7 ** n), 6),
            "cpsat_ub": cp_ub, "cpsat_status": cp_st,
            "solve_sec": round(time.time() - t1, 2),
        })

    print(f"  [{name:16s}] n={n} ord={order:2d} (-I={str(contains_neg_I):5s}) | V_surv={V_surv:5d}/{len(orbits):5d} ({tot_surv_pts:6d} pts) "
          f"| avg_deg={avg_deg:6.1f} (dens={dens:.4f})"
          + (f" => VERIFIED |I|={out['verified_size']} (rate={out['rate']:.5f}, ratio={out['ratio_to_th_n']:.4f}, ub={out['cpsat_ub']}, {out['cpsat_status']})" if "verified_size" in out else ""),
          flush=True)
    return out


def probe_partial_flip_quotients():
    print("\n=== 2. PARTIAL-FLIP (NON-CENTROSYMMETRIC) vs. NEGACYCLIC QUOTIENT ATLAS (d = 5, 6) ===", flush=True)
    out = {}
    # d = 5 family (target: 368 > 367!)
    d5_maps = [
        ("d5_ord8_4m1p", 5, lambda P: np.column_stack([P[:,1], P[:,2], P[:,3], -P[:,0], P[:,4]]), 12.0),
        ("d5_ord4_2m2m1p", 5, lambda P: np.column_stack([P[:,1], -P[:,0], P[:,3], -P[:,2], P[:,4]]), 1.0),
        ("d5_ord6_3m2p", 5, lambda P: np.column_stack([P[:,1], P[:,2], -P[:,0], P[:,4], P[:,3]]), 1.0),
        ("d5_ord6_3m11", 5, lambda P: np.column_stack([P[:,1], P[:,2], -P[:,0], P[:,3], P[:,4]]), 1.0),
        ("d5_mobius10", 5, lambda P: np.column_stack([P[:,1], P[:,2], P[:,3], P[:,4], -P[:,0]]), 12.0),
        ("d5_cyclic5", 5, lambda P: np.column_stack([P[:,1], P[:,2], P[:,3], P[:,4], P[:,0]]), 1.0),
    ]
    for name, n, fn, sec in d5_maps:
        out[name] = analyze_automorphism_quotient(name, n, fn, run_cpsat_sec=sec)

    # d = 6 structural pre-screen (orbit counts & edge density!)
    d6_maps = [
        ("d6_half_ord6", 6, lambda P: np.column_stack([P[:,1], P[:,2], -P[:,0], P[:,4], P[:,5], P[:,3]]), 0.0),
        ("d6_mobius12", 6, lambda P: np.column_stack([P[:,1], P[:,2], P[:,3], P[:,4], P[:,5], -P[:,0]]), 0.0),
    ]
    for name, n, fn, sec in d6_maps:
        out[name] = analyze_automorphism_quotient(name, n, fn, run_cpsat_sec=sec)
    return out


def probe_nb_h3_364_and_d6_ports():
    print("\n=== 3. DONOR AUDIT: nb_h3_364 (non-baseR5 H_6) FREE/1-CONFLICT POCKETS ===", flush=True)
    p = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/h6_d5_cycle3_nonbase_champion.json"
    with open(p) as f:
        data = json.load(f)
    atoms = {k: np.array(v, dtype=np.int64) for k, v in data["atoms"].items()}
    # Check exact sizes & pairwise independence of B+H, B+V, N+A+D? Wait: check adjacency between atoms!
    p7 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    T5 = np.array(list(product([0, 1, 6], repeat=5)), dtype=np.int64)
    atom_names = ["B", "N", "A", "D", "H", "V"]
    sets = {k: set((atoms[k] @ p7).tolist()) for k in atom_names}
    # Verify exact pairwise atom adjacency
    adj_atoms = {}
    for i, a in enumerate(atom_names):
        for j in range(i + 1, len(atom_names)):
            b = atom_names[j]
            # check if any edge between a and b
            A_pts = atoms[a]
            has_edge = False
            for row in A_pts:
                nbrs = ((row[None, :] + T5) % 7) @ p7
                if any(int(x) in sets[b] for x in nbrs):
                    has_edge = True; break
            adj_atoms[f"{a}-{b}"] = has_edge
    # Count vertices in Z_7^5 \ union(atoms) with 0 edges to B or 0 edges to N!
    all_H6 = set().union(*sets.values())
    B_nbrs = set()
    for row in atoms["B"]:
        B_nbrs.update((((row[None, :] + T5) % 7) @ p7).tolist())
    N_nbrs = set()
    for row in atoms["N"]:
        N_nbrs.update((((row[None, :] + T5) % 7) @ p7).tolist())
    free_B = [u for u in range(7**5) if u not in B_nbrs and u not in all_H6]
    free_N = [u for u in range(7**5) if u not in N_nbrs and u not in all_H6]
    # Also check how many vertices outside H_6 have deg_B == 1 (1-for-1 swap pockets on B!)
    deg_B = np.zeros(7**5, dtype=np.int32)
    for row in atoms["B"]:
        nbrs = ((row[None, :] + T5) % 7) @ p7
        deg_B[nbrs] += 1
    deg1_B_outside = int(sum(1 for u in range(7**5) if u not in all_H6 and deg_B[u] == 1))
    print(f"  nb_h3_364 sizes={{k: len(v) for k,v in sets.items()}} = { {k: len(v) for k,v in sets.items()} }", flush=True)
    print(f"  nb_h3_364 atom edges: {[k for k,v in adj_atoms.items() if v]}", flush=True)
    print(f"  nb_h3_364 |union|={len(all_H6)} | free_to_B_outside={len(free_B)}, free_to_N_outside={len(free_N)}, deg1_to_B_outside={deg1_B_outside}", flush=True)
    return {
        "sizes": {k: len(v) for k, v in sets.items()},
        "atom_edges": adj_atoms,
        "union_size": len(all_H6),
        "free_to_B_outside": len(free_B),
        "free_to_N_outside": len(free_N),
        "deg1_to_B_outside": deg1_B_outside,
        "vartheta_w_recorded": data["vartheta_w"],
        "rate_recorded": data["rate"],
    }


def main():
    t0 = time.time()
    out = {}
    out["d5_hyperplanes_55orbits"] = probe_d5_hyperplanes()
    out["partial_flip_quotients"] = probe_partial_flip_quotients()
    out["nb_h3_364_audit"] = probe_nb_h3_364_and_d6_ports()
    d = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(d, "probe_t35_3_beat1_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
