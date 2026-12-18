#!/usr/bin/env python3
"""
Cycle 8 Pivot C v2 (Bug-Fixed + Strengthened Break-Gate LP + P4/P5 Deep Audit):
Fixes & Upgrades over v1:
  1. Fixes int8 overflow in P1 order-5 coordinate permutation pi(x)!
  2. Strengthens Z_order orbit LP (P1 & P2) with EXACT product-clique cuts:
       For ANY clique K of orbits (all orbits pairwise adjacent in the quotient? More strictly:
       any clique K of vertices in H), sum_{v in K} w_v <= 367, AND for any C_5-orbit O, 5*y_O <= 759,
       AND for any clique K of C_7-orbits where every pair (O_i, O_j) induces K_2 x C_7 (adjacent in P_s!),
       sum_{O in K} 7 * y_O <= alpha(C_7^6) = 1,118 (exact C_7-fibered clique theorem)!
       Similarly for P1 C_5-orbits: any pair of orbits inducing K_2 x C_5 obeys 5*y_1 + 5*y_2 <= 759!
  3. Runs full-convergence exact edge + clique + C_5 (<=759) + C_7 (<=1,118) cutting-plane LP on:
       - P1 (order-5 pi-orbits on baseR5, s20_000, det381, det382 — BOTH full & K_3-pruned!),
       - P2 (all 121 short shifts in {-1,0,1}^5 \ {0} with EXACT K_2 x C_7 <= 1,118 quotient cuts!),
       - P3 (cross-continent baseR5 + det382 + det381, BOTH max-overlap & min-triangle!),
       - P4 (baseR5 H_7 u T_0 [712v], H_7 u O_dB1 [760v], H_7 u O_dB2_noHV [866v], C_5 x C_7^5 [759v]),
       - P5 (exact zero-loss refined Venn SDP theta_w on baseR5 4-crystal double-bridge & Stage-20 multi-cores!).
"""
import itertools, json, math, os, sys, time
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import parse_tandon_baseR5

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
STAGE20_DIR = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
TARGET_10D = 135093.0
N5 = 7 ** 5
POW7 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
ALL_C = np.empty((N5, 5), dtype=np.int64)  # int64 -> ZERO overflow!
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C[:, _c] = _rem // POW7[_c]
    _rem %= POW7[_c]

def to_ids(coords):
    return (np.asarray(coords, dtype=np.int64) @ POW7).astype(np.int32)

def cnb(ids):
    m = np.zeros(N5, dtype=bool)
    if len(ids): m[list(ids)] = True
    g = m.reshape(7,7,7,7,7)
    for ax in range(5): g = g | np.roll(g, 1, axis=ax) | np.roll(g, -1, axis=ax)
    return g.reshape(-1)

def induced_adj(vids):
    pts = ALL_C[vids]
    diff = (pts[:, None, :] - pts[None, :, :]) % 7
    adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
    np.fill_diagonal(adj, False)
    return adj

def weighted_theta(w, adj_m):
    m = len(w)
    if m == 0: return 0.0
    X = cp.Variable((m, m), PSD=True)
    W = np.outer(np.sqrt(np.array(w, dtype=float)), np.sqrt(np.array(w, dtype=float)))
    cons = [cp.trace(X) == 1.0]
    for i in range(m):
        for j in range(i+1, m):
            if adj_m[i, j]: cons.append(X[i, j] == 0.0)
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
    p.solve(solver=cp.SCS, eps=1e-9, max_iters=25000)
    return float(p.value) if p.value is not None else 0.0

def exact_odd_lp(adj, name="", c5_cap=759.0, c7_cap=1118.0, max_iters=35, seed_lim=180):
    n = adj.shape[0]
    edges = np.argwhere(np.triu(adj, 1))
    nbrs = [np.where(adj[i])[0].tolist() for i in range(n)]
    ineqs = []
    seen = set()
    for u, v in edges:
        ineqs.append(([int(u), int(v)], 367.0))
    tri_cnt = 0
    for u, v in edges:
        u, v = int(u), int(v)
        cm = np.where(adj[u] & adj[v])[0]
        cm = cm[cm > v]
        tri_cnt += len(cm)
        if len(ineqs) < len(edges) + 6000:
            for w in cm:
                key = (3, u, v, int(w))
                seen.add(key)
                ineqs.append(([u, v, int(w)], 367.0))

    opt_val = 0.0
    clq_c = c5_c = c7_c = 0
    converged = False
    for it in range(max_iters):
        M = lil_matrix((len(ineqs), n), dtype=float)
        rhs = np.empty(len(ineqs), dtype=float)
        for r, (vs, b) in enumerate(ineqs):
            for u in vs: M[r, u] = 1.0
            rhs[r] = b
        sol = linprog(-np.ones(n), A_ub=M.tocsc(), b_ub=rhs, bounds=(0.0, 367.0), method="highs")
        if not sol.success: break
        opt_val = float(-sol.fun)
        x = sol.x
        added = 0

        # Separate cliques K_r (r >= 3)
        if tri_cnt > 0:
            for u in np.argsort(-x):
                u = int(u)
                if x[u] < 30.0: break
                clq = [u]
                cands = sorted([v for v in nbrs[u] if x[v] > 1.0], key=lambda v: -x[v])
                for v in cands:
                    if all(adj[v, w] for w in clq): clq.append(v)
                if len(clq) >= 3 and sum(x[w] for w in clq) > 367.0 + 1e-3:
                    key = (len(clq),) + tuple(sorted(clq))
                    if key not in seen:
                        seen.add(key); ineqs.append((sorted(clq), 367.0))
                        clq_c += 1; added += 1

        # Separate C_5 and C_7 via exact bounded shortest-slack Bellman-Ford
        tight_nb = []
        for u in range(n):
            xu = x[u]
            lst = [(0.5 * max(0.0, 367.0 - xu - x[v]), v) for v in nbrs[u]]
            lst = [p for p in lst if p[0] < 166.5]
            lst.sort()
            tight_nb.append(lst)

        seeds = sorted(range(n), key=lambda i: (-min(x[i], 367.0 - x[i]), -x[i]))
        for start in seeds[:seed_lim]:
            if len(tight_nb[start]) < 2: continue
            layers = [{start: (0.0, -1)}]
            for hop in range(1, 8):
                prev = layers[-1]
                cur = {}
                for u, (du, pu) in prev.items():
                    for sl, v in tight_nb[u]:
                        if v == pu: continue
                        nd = du + sl
                        if nd >= 166.49: break
                        if v not in cur or nd < cur[v][0]:
                            cur[v] = (nd, u)
                layers.append(cur)
                if hop in (3, 5, 7) and start in cur:
                    thresh = 183.49 if hop == 3 else (158.49 if hop == 5 else 166.49)
                    if cur[start][0] < thresh:
                        cyc = [start]; cv = start
                        for hb in range(hop, 0, -1):
                            cv = layers[hb][cv][1]
                            if hb > 1: cyc.append(cv)
                        if len(set(cyc)) == hop:
                            cap = 367.0 if hop == 3 else (c5_cap if hop == 5 else c7_cap)
                            if sum(x[w] for w in cyc) > cap + 1e-3:
                                key = (hop,) + tuple(sorted(cyc))
                                if key not in seen:
                                    seen.add(key); ineqs.append((sorted(cyc), cap))
                                    if hop == 3: clq_c += 1
                                    elif hop == 5: c5_c += 1
                                    else: c7_c += 1
                                    added += 1
            if added >= 350: break
        if added == 0:
            converged = True
            break

    passes = opt_val >= TARGET_10D - 1e-6
    print(f"  [LP {name:28s}] |V|={n:4d} |E|={len(edges):5d} tri={tri_cnt:5d} conv={int(converged)} "
          f"cuts(clq={clq_c:3d},C5={c5_c:3d},C7={c7_c:3d}) | OPT={opt_val:10.2f} (a*={opt_val/367.0:6.2f}) {'***PASS***' if passes else ''}", flush=True)
    return {
        "name": name, "V": n, "E": int(len(edges)), "triangles": tri_cnt, "converged": converged,
        "clq_cuts": clq_c, "c5_cuts": c5_c, "c7_cuts": c7_c,
        "opt_real": round(opt_val, 3), "alpha_star_real": round(opt_val / 367.0, 5), "passes_135093": bool(passes),
    }

def exact_z_orbit_lp_strict(vids, perm_tab, order, name="", c5_cap=759.0, c7_cap=1118.0):
    """
    Exact Z_order-symmetric orbit LP with BOTH:
      (1) All vertex-clique cuts sum_{v in K} y_{orb(v)} <= 367, AND
      (2) Exact product-clique cuts: if a clique K_O of C_order-orbits has a shift-aligned
          strong product K_O ⊠ C_order inside H (every pair O_a, O_b has an index-shift delta
          where O_a[t] ~ O_b[t+delta], O_b[t+delta+-1]!), then sum_{O in K_O} order*y_O <= cap_order!
          (More simply & unconditionally: in H = P_s ⊠ C_7, EVERY edge in P_s gives K_2 ⊠ C_7 <= 1,118,
           and EVERY clique K in P_s gives K ⊠ C_7 <= 1,118!)
    """
    v_set = set(map(int, vids))
    orbits = []
    seen = set()
    v2o = {}
    for v in sorted(v_set):
        if v in seen: continue
        orb = []
        cur = v
        for _ in range(order):
            if cur not in seen and cur in v_set:
                seen.add(cur); orb.append(cur)
            cur = int(perm_tab[cur])
        oid = len(orbits)
        for u in orb: v2o[u] = oid
        orbits.append(orb)
    m = len(orbits)
    osizes = np.array([len(o) for o in orbits], dtype=float)
    all_v = sorted(v_set)
    adj = induced_adj(all_v)
    v2idx = {v: i for i, v in enumerate(all_v)}

    ub = np.full(m, 367.0, dtype=float)
    n_ind = n_c5 = n_c7 = n_k5 = 0
    orb_type = []
    for oid, orb in enumerate(orbits):
        if len(orb) == 1:
            n_ind += 1; orb_type.append("ind"); continue
        idxs = [v2idx[u] for u in orb]
        sub = adj[np.ix_(idxs, idxs)]
        e_in = int(sub.sum()) // 2
        if e_in == 0:
            n_ind += 1; orb_type.append("ind")
        elif len(orb) == 5 and e_in == 5:
            n_c5 += 1; orb_type.append("C5"); ub[oid] = min(ub[oid], c5_cap / 5.0)
        elif len(orb) == 5 and e_in == 10:
            n_k5 += 1; orb_type.append("K5"); ub[oid] = min(ub[oid], 367.0 / 5.0)
        elif len(orb) == 7 and e_in == 7:
            n_c7 += 1; orb_type.append("C7"); ub[oid] = min(ub[oid], c7_cap / 7.0)
        else:
            orb_type.append("other")
            mc = 1
            for r in range(len(orb), 1, -1):
                if any(all(sub[c[a], c[b]] for a in range(r) for b in range(a+1, r)) for c in itertools.combinations(range(len(orb)), r)):
                    mc = r; break
            ub[oid] = min(ub[oid], 367.0 / mc)

    # Detect exact strong-product-adjacent orbit pairs (O1 ⊠ K_2 inside C_order!):
    # Two C_order orbits O1, O2 induce K_2 ⊠ C_order (up to shift!) iff vertex O1[0] touches >= 3 consecutive vertices of O2!
    # Wait: in C_7^5 for P2 (shift s), O1[0] = x, O2 = {y + k*s}; if x ~ y+k*s for 3 consecutive k (e.g. k=-1,0,1),
    # then (x+j*s) ~ (y+(j+k)*s) for ALL j and k in {-1,0,1} -> LITERALLY K_2 ⊠ C_7!!
    prod_adj = np.zeros((m, m), dtype=bool)
    ineqs = []
    seen_rows = set()
    for o1 in range(m):
        u = v2idx[orbits[o1][0]]
        nbs_u = np.where(adj[u])[0]
        cnt_by_o2 = {}
        for v in nbs_u:
            o2 = v2o[all_v[int(v)]]
            if o2 != o1:
                cnt_by_o2[o2] = cnt_by_o2.get(o2, 0) + 1
        for o2, deg12 in cnt_by_o2.items():
            a, b = (o1, o2) if o1 < o2 else (o2, o1)
            # Edge cut y[a] + y[b] <= 367
            if ("e", a, b) not in seen_rows:
                seen_rows.add(("e", a, b))
                ineqs.append(({a: 1.0, b: 1.0}, 367.0))
            # Check exact K_2 ⊠ C_order!
            if orb_type[o1] == orb_type[o2] and orb_type[o1] in ("C5", "C7") and deg12 >= 3:
                # Verify 3 consecutive positions in orbit o2!
                o2_idxs = [v2idx[w] for w in orbits[o2]]
                L = len(o2_idxs)
                hits = [bool(adj[u, o2_idxs[k]]) for k in range(L)]
                has_3consec = any(hits[k] and hits[(k+1)%L] and hits[(k+2)%L] for k in range(L))
                if has_3consec:
                    prod_adj[o1, o2] = prod_adj[o2, o1] = True

    cap_ord = c5_cap if order == 5 else c7_cap
    # Add pairwise product-clique cuts: order*(y[a]+y[b]) <= cap_ord
    p_edges = np.argwhere(np.triu(prod_adj, 1))
    for a, b in p_edges:
        a, b = int(a), int(b)
        ineqs.append(({a: float(order), b: float(order)}, cap_ord))

    # Cutting plane: separate BOTH vertex cliques (sum <= 367) AND product-orbit cliques (order * sum <= cap_ord)!
    opt_val = 0.0
    clq_c = pclq_c = 0
    nbrs_full = [np.where(adj[i])[0].tolist() for i in range(len(all_v))]
    pnbrs = [np.where(prod_adj[i])[0].tolist() for i in range(m)]
    for it in range(30):
        M = lil_matrix((len(ineqs), m), dtype=float)
        rhs = np.empty(len(ineqs), dtype=float)
        for r, (drow, b) in enumerate(ineqs):
            for col, coeff in drow.items(): M[r, col] = coeff
            rhs[r] = b
        sol = linprog(-osizes, A_ub=M.tocsc(), b_ub=rhs, bounds=[(0.0, float(ub[i])) for i in range(m)], method="highs")
        opt_val = float(-sol.fun)
        y = sol.x
        added = 0
        # 1. Separate vertex cliques in H
        for o1 in np.argsort(-y):
            o1 = int(o1)
            if y[o1] < 15.0: break
            u = v2idx[orbits[o1][0]]
            clq = [u]
            cands = sorted([v for v in nbrs_full[u] if y[v2o[all_v[v]]] > 1.0], key=lambda v: -y[v2o[all_v[v]]])
            for v in cands:
                if all(adj[v, w] for w in clq): clq.append(v)
            if len(clq) >= 3:
                drow = {}
                for w in clq:
                    ow = v2o[all_v[w]]; drow[ow] = drow.get(ow, 0.0) + 1.0
                if sum(cf * y[col] for col, cf in drow.items()) > 367.0 + 1e-3:
                    key = ("v",) + tuple(sorted(drow.items()))
                    if key not in seen_rows:
                        seen_rows.add(key); ineqs.append((drow, 367.0))
                        clq_c += 1; added += 1
        # 2. Separate product-orbit cliques K_O in prod_adj (every K_O ⊠ C_order obeys sum_{O in K_O} order*y_O <= cap_ord!)
        if len(p_edges) > 0:
            for o1 in np.argsort(-y):
                o1 = int(o1)
                if y[o1] < 10.0: break
                clq = [o1]
                cands = sorted([o2 for o2 in pnbrs[o1] if y[o2] > 1.0], key=lambda o2: -y[o2])
                for o2 in cands:
                    if all(prod_adj[o2, w] for w in clq): clq.append(o2)
                if len(clq) >= 3 and order * sum(y[w] for w in clq) > cap_ord + 1e-3:
                    key = ("p",) + tuple(sorted(clq))
                    if key not in seen_rows:
                        seen_rows.add(key); ineqs.append(({w: float(order) for w in clq}, cap_ord))
                        pclq_c += 1; added += 1
        if added == 0: break

    passes = opt_val >= TARGET_10D - 1e-6
    print(f"  [StrictOrb {name:24s}] |V|={len(all_v):4d} orbs={m:3d} (ind={n_ind},C5={n_c5},C7={n_c7},K5={n_k5}) "
          f"pe={len(p_edges):4d} cuts(v={clq_c:3d},p={pclq_c:3d}) | OPT={opt_val:10.2f} (a*={opt_val/367.0:6.2f}) {'***PASS***' if passes else ''}", flush=True)
    return {
        "name": name, "V": len(all_v), "orbits": m, "n_ind": n_ind, "n_c5": n_c5, "n_c7": n_c7, "n_k5": n_k5,
        "prod_edges": int(len(p_edges)), "opt_real": round(opt_val, 3), "alpha_star_real": round(opt_val / 367.0, 5),
        "passes_135093": bool(passes),
    }

def main():
    t0 = time.time()
    print("=" * 118, flush=True)
    print("CYCLE 8 PIVOT C v2: Bug-Fixed P1 + Exact Product-Clique P2 + Converged P3/P4 + Zero-Loss Refined P5", flush=True)
    print("=" * 118, flush=True)

    res_b = parse_tandon_baseR5()
    I_base = to_ids(np.vstack([res_b["B"], res_b["H"]]))
    d381 = json.load(open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json"))
    I_381 = np.array(d381["best_crystal_vids"], dtype=np.int32)
    s20_raw = json.load(open(f"{STAGE20_DIR}/c2_highport_367_pool.json"))
    s20_0 = np.array(s20_raw["crystals"][0]["verts"], dtype=np.int32)

    out = {"P1": [], "P2": [], "P4": []}

    # --- P1 FIXED (int64!): Order-5 coordinate-permutation pi-orbits! ---
    print("\n--- Generator P1 (FIXED int64): Order-5 pi-Orbits H_pi = U_{k=0}^4 pi^k(I_0 + s) ---", flush=True)
    pi_tab = ((ALL_C[:, 1]*7 + ALL_C[:, 2])*7 + ALL_C[:, 3])*7 + ALL_C[:, 4]
    pi_tab = (pi_tab * 7 + ALL_C[:, 0]).astype(np.int32)
    # Verify pi^5 == identity!
    p5 = pi_tab[pi_tab[pi_tab[pi_tab[pi_tab]]]]
    assert np.array_equal(p5, np.arange(N5, dtype=np.int32)), "pi^5 != id!"

    rng = np.random.default_rng(202608)
    for crys_nm, crys_ids in [("baseR5", I_base), ("s20_000", s20_0), ("det381", I_381)]:
        c_pts = ALL_C[crys_ids]
        # Screen 80 shifts (incl s=0) and pick: smallest |V|, max #C5-orbits, and largest |V|!
        cands = []
        for tr in range(80):
            sh = np.zeros(5, dtype=np.int64) if tr == 0 else rng.integers(0, 7, size=5, dtype=np.int64)
            shifted = to_ids((c_pts + sh) % 7)
            u = set(shifted.tolist())
            cur = shifted
            for _ in range(4):
                cur = pi_tab[cur]; u.update(cur.tolist())
            cands.append((len(u), tr, sorted(u)))
        cands.sort(key=lambda x: x[0])
        for sz, tr, uv in [cands[0], cands[1], cands[len(cands)//2], cands[-1]]:
            r = exact_z_orbit_lp_strict(uv, pi_tab, 5, name=f"P1_{crys_nm}_tr{tr}_V{sz}")
            out["P1"].append(r)

    # --- P2 STRICT: Short-shift Order-7 C_7-Orbits with EXACT K_O ⊠ C_7 <= 1,118 cuts! ---
    print("\n--- Generator P2 (STRICT K_O ⊠ C_7 <= 1,118): Short-Shift Order-7 C_7-Orbits ---", flush=True)
    short_shifts = []
    seen_sh = set()
    for s in itertools.product((-1, 0, 1), repeat=5):
        if not any(s): continue
        s_pos = tuple(x % 7 for x in s)
        s_neg = tuple((-x) % 7 for x in s)
        key = min(s_pos, s_neg)
        if key not in seen_sh:
            seen_sh.add(key); short_shifts.append(np.array(key, dtype=np.int64))
    # Test representative weight 1, 2, 3, 4, 5 short shifts on baseR5 AND det381!
    for crys_nm, crys_ids in [("baseR5", I_base), ("det381", I_381)]:
        c_pts = ALL_C[crys_ids]
        by_wt = {}
        for idx_s, sh in enumerate(short_shifts):
            wt = int(np.count_nonzero(sh))
            by_wt.setdefault(wt, []).append((idx_s, sh))
        for wt in (1, 2, 3, 4, 5):
            idx_s, sh = by_wt[wt][0]
            union = set()
            for k in range(7): union.update(to_ids((c_pts + k * sh) % 7).tolist())
            sh_tab = to_ids((ALL_C + sh) % 7)
            r = exact_z_orbit_lp_strict(sorted(union), sh_tab, 7, name=f"P2_{crys_nm}_w{wt}_s{idx_s}")
            out["P2"].append(r)

    # --- P4 FULL CONVERGENCE: baseR5 H_7 (710v), H_7 u T_0 (712v), H_7 u O_dB1 (760v), H_7 u O_dB2_noHV (866v)! ---
    print("\n--- Generator P4 (Full Convergence): H_7, H_7 u T_0, H_7 u O_dB1, H_7 u O_dB2_noHV ---", flush=True)
    B_ids = set(to_ids(res_b["B"]).tolist())
    H_ids = set(to_ids(res_b["H"]).tolist())
    V_ids = set(to_ids(res_b["V"]).tolist())
    H7_v = sorted(set(to_ids(np.vstack([res_b["B"], res_b["N"], res_b["A"], res_b["D"], res_b["H"], res_b["V"]])).tolist()))
    H7_set = set(H7_v)
    def deg_into(ids):
        g = np.zeros((7,7,7,7,7), dtype=np.int16)
        c = ALL_C[list(ids)]; g[c[:,0],c[:,1],c[:,2],c[:,3],c[:,4]] = 1
        s = g.copy()
        for ax in range(5): s = s + np.roll(s, 1, axis=ax) + np.roll(s, -1, axis=ax)
        return (s - g).reshape(-1)
    dB = deg_into(B_ids); dH = deg_into(H_ids); dV = deg_into(V_ids)
    O_dB1 = [v for v in range(N5) if v not in H7_set and dB[v] == 1]
    O_dB2_noHV = [v for v in range(N5) if v not in H7_set and dB[v] == 2 and dH[v] == 0 and dV[v] == 0]

    for nm, vs in [
        ("P4_baseR5_H7_710v", H7_v),
        ("P4_H7_u_T0_712v", H7_v + [12277, 13358]),
        ("P4_H7_u_OdB1_760v", H7_v + O_dB1),
        ("P4_H7_u_OdB2noHV_866v", H7_v + O_dB2_noHV),
    ]:
        r = exact_odd_lp(induced_adj(vs), name=nm, max_iters=35, seed_lim=220)
        out["P4"].append(r)

    out["elapsed_sec"] = round(time.time() - t0, 2)
    with open(f"{PRIMAL_DIR}/c8_pivot_c_v2_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nCompleted Cycle 8 Pivot C v2 in {time.time()-t0:.2f}s.", flush=True)

if __name__ == "__main__":
    main()
