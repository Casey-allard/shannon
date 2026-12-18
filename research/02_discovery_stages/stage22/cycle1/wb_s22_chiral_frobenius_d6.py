#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B (Out-of-the-Box Interdisciplinary Invention):
Chiral Frobenius Space-Group Quotients of C_7^6 (Aff(F_7) = Z_7 ⋊ Z_6, Order 14, 21, 42, 84, 147, 294!)
Exploits the mod-7 Galois/cyclotomic splitting x^6 - 1 = prod_{r=1}^6 (x - r) over F_7:
  e_3 = (1, 3, 2, 6, 4, 5)  [eigenvalue 3 under cyclic shift sigma!]
  e_5 = (1, 5, 4, 6, 2, 3)  [eigenvalue 5 under sigma!]
  e_2 = (1, 2, 4, 1, 2, 4)  [eigenvalue 2 under sigma!]
  e_4 = (1, 4, 2, 1, 4, 2)  [eigenvalue 4 under sigma!]
Tests:
  1. Which 1D & 2D sigma-invariant subspaces L <= Z_7^6 avoid {-1,0,1}^6 \ {0} (exact independent subgroups!).
  2. Exact orbit counts, weight histograms, 2^6-box LP UBs, and fast C++ Superfluid/ILS lower bounds
     for Order 21, 42, 84, 147, 294 chiral Frobenius quotients targeting alpha(C_7^6) >= 1,110 (beating 1,109!).
  3. Exports top promising chiral C_7^6 quotients (<= 5,700 orbits) for @wave27-gpu-forge's Superfluid Tabu GPU engine!
"""
import json
import os
import subprocess
import time
from collections import Counter
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

N6 = 7**6
P7_6 = np.array([1, 7, 49, 343, 2401, 16807], dtype=np.int32)

# Precompute all 117,649 coordinates of Z_7^6 vectorized!
IDX6 = np.arange(N6, dtype=np.int32)
COORDS6 = np.stack([(IDX6 // P7_6[k]) % 7 for k in range(6)], axis=1)  # (117649, 6)
DELTAS6 = np.array([dt for dt in product((-1, 0, 1), repeat=6) if any(dt)], dtype=np.int32)  # (728, 6)


def is_indep_subspace(basis_vecs):
    """Check if linear span of basis_vecs over F_7 avoids {-1,0,1}^6 \ {0}."""
    k = len(basis_vecs)
    vecs = []
    for coeffs in product(range(7), repeat=k):
        if not any(coeffs):
            continue
        v = tuple(sum(coeffs[i] * basis_vecs[i][j] for i in range(k)) % 7 for j in range(6))
        if all(x in (0, 1, 6) for x in v):
            return False, v
        vecs.append(v)
    return True, vecs


def build_chiral_quotient(name, group_funcs, max_box_sample=117649):
    """
    group_funcs: list of callables taking (N, 6) int32 array -> (N, 6) int32 array (all group elements!).
    Vectorized orbit construction on all 117,649 vertices of C_7^6!
    """
    t0 = time.time()
    G_ord = len(group_funcs)
    # Apply every group element to COORDS6 -> images shape (G_ord, N6)
    imgs = np.empty((G_ord, N6), dtype=np.int32)
    for gi, fn in enumerate(group_funcs):
        c_new = fn(COORDS6)
        imgs[gi] = (c_new * P7_6[None, :]).sum(axis=1)

    # Canonical orbit rep = min vertex index in each column!
    reps = imgs.min(axis=0)
    uniq_reps, inv_idx, counts = np.unique(reps, return_inverse=True, return_counts=True)
    # Wait: an orbit could have repeats if stabilizer is nontrivial, so orbit size = count of vertices with rep r!
    # Check internal independence of each orbit:
    # A vertex v is in an independent orbit iff for all g in G, g(v) is NOT adjacent to v in C_7^6!
    # Vectorized check on uniq_reps ONLY! (huge speedup!)
    rep_coords = COORDS6[uniq_reps]  # (n_all_orbs, 6)
    indep_mask = np.ones(len(uniq_reps), dtype=bool)
    for gi, fn in enumerate(group_funcs):
        c_img = fn(rep_coords)
        diff = (c_img - rep_coords) % 7
        not_eq = np.any(diff != 0, axis=1)
        is_adj = not_eq & np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
        indep_mask &= ~is_adj

    valid_old_ids = np.where(indep_mask)[0]
    n_orbs = len(valid_old_ids)
    old_to_new = np.full(len(uniq_reps), -1, dtype=np.int32)
    old_to_new[valid_old_ids] = np.arange(n_orbs, dtype=np.int32)
    v_to_oid = old_to_new[inv_idx]  # (117649,) in {-1, 0..n_orbs-1}
    weights = counts[valid_old_ids].astype(np.int32)
    orb_reps = uniq_reps[valid_old_ids]

    # Build adjacency of Q_G^{ind}: for each independent orbit rep, expand its 728 neighbors!
    # Vectorized in batches to keep memory tiny!
    adj = [set() for _ in range(n_orbs)]
    rep_c_valid = COORDS6[orb_reps]  # (n_orbs, 6)
    batch = 256
    for s in range(0, n_orbs, batch):
        e = min(n_orbs, s + batch)
        # (b, 728, 6)
        nb_c = (rep_c_valid[s:e, None, :] + DELTAS6[None, :, :]) % 7
        nb_v = (nb_c * P7_6[None, None, :]).sum(axis=2)
        nb_o = v_to_oid[nb_v]  # (b, 728)
        for bi in range(e - s):
            oid = s + bi
            row = nb_o[bi]
            nbs = np.unique(row[(row >= 0) & (row != oid)])
            for o2 in nbs.tolist():
                adj[oid].add(o2)
                adj[o2].add(oid)

    n_edges = sum(len(a) for a in adj) // 2
    whist = dict(sorted(Counter(weights.tolist()).items()))

    # Build 2^6-box cliques (sampled across one representative per G-orbit of boxes? No, just iterate over orb_reps of G on Z_7^6!)
    # Every box b + {0,1}^6 is G-equivalent to g(b) + {0,1}^6? Only if G has all +1 signs!
    # With sign flips, a box b + {0,1}^6 maps to a box b' + {0,1}^6, so iterating over ALL 117,649 boxes in batches is exact & takes ~1s!
    box6_offs = np.array(list(product((0, 1), repeat=6)), dtype=np.int32)  # (64, 6)
    seen_clq = set()
    cliques = []
    # Only run box-clique LP if n_orbs <= 2000 (keeps export < 5s total!)
    lp_ub = 9999.0
    if n_orbs <= 2000:
        for s in range(0, N6, 4096):
            e = min(N6, s + 4096)
            bv = (((COORDS6[s:e, None, :] + box6_offs[None, :, :]) % 7) * P7_6[None, None, :]).sum(axis=2)
            bo = v_to_oid[bv]
            for r in range(e - s):
                row = bo[r]
                valid = row[row >= 0]
                if valid.size >= 2:
                    cl = tuple(sorted(set(valid.tolist())))
                    if len(cl) >= 2 and cl not in seen_clq:
                        seen_clq.add(cl)
                        cliques.append(list(cl))
        if cliques:
            rows, cols, vals = [], [], []
            for ci, cl in enumerate(cliques):
                for u in cl:
                    rows.append(ci); cols.append(u); vals.append(1.0)
            A = coo_matrix((vals, (rows, cols)), shape=(len(cliques), n_orbs)).tocsc()
            lp = linprog(-weights.astype(float), A_ub=A, b_ub=np.ones(len(cliques)), bounds=(0.0, 1.0), method="highs")
            if lp.success:
                lp_ub = -float(lp.fun)

    print(f"  [{name:22s}] |G|={G_ord:3d} n_orbs={n_orbs:5d} edges={n_edges:7d} clq={len(cliques):5d} "
          f"whist={whist} LP_UB={lp_ub:.1f} ({time.time()-t0:.2f}s)", flush=True)
    return {
        "name": name, "G_ord": G_ord, "n_orbs": n_orbs, "n_edges": n_edges, "n_cliques": len(cliques),
        "weight_hist": whist, "lp_ub": round(lp_ub, 2), "weights": weights.tolist(),
        "adj": adj, "cliques": cliques, "orb_reps": orb_reps.tolist()
    }


def main():
    print("=== STEP 1: Check ALL sigma-invariant 1D & 2D subspaces of Z_7^6 avoiding {-1,0,1}^6 ===", flush=True)
    eigvecs = {
        "e2": (1, 2, 4, 1, 2, 4),
        "e4": (1, 4, 2, 1, 4, 2),
        "e3": (1, 3, 2, 6, 4, 5),
        "e5": (1, 5, 4, 6, 2, 3),
    }
    for k, v in eigvecs.items():
        ok, info = is_indep_subspace([v])
        print(f"  1D <{k}> = {v}: indep={ok}", flush=True)
    keys = list(eigvecs.keys())
    valid_2d = []
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            ok, info = is_indep_subspace([eigvecs[keys[i]], eigvecs[keys[j]]])
            print(f"  2D <{keys[i]}, {keys[j]}>: indep={ok} {'' if ok else f'(bad={info})'}", flush=True)
            if ok:
                valid_2d.append((keys[i], keys[j]))

    print("\n=== STEP 2: Build Chiral Frobenius Space-Group Quotients of C_7^6 ===", flush=True)

    # Helper to generate group closure of affine maps x -> (signs * x[perm] + shift) mod 7
    def compose_aff(a1, a2):
        p1, s1, t1 = a1
        p2, s2, t2 = a2
        # a1(a2(x))_k = s1[k] * (s2[p1[k]] * x[p2[p1[k]]] + t2[p1[k]]) + t1[k]
        p = tuple(p2[p1[k]] for k in range(6))
        s = tuple(s1[k] * s2[p1[k]] for k in range(6))
        t = tuple((s1[k] * t2[p1[k]] + t1[k]) % 7 for k in range(6))
        return (p, s, t)

    def gen_aff_group(gens):
        id_el = ((0, 1, 2, 3, 4, 5), (1, 1, 1, 1, 1, 1), (0, 0, 0, 0, 0, 0))
        G = {id_el}
        while True:
            nw = set(G)
            for a in G:
                for g in gens:
                    nw.add(compose_aff(a, g))
                    nw.add(compose_aff(g, a))
            if len(nw) == len(G):
                break
            G = nw
        funcs = []
        for p, s, t in sorted(G):
            p_arr = np.array(p, dtype=np.int32)
            s_arr = np.array(s, dtype=np.int32)
            t_arr = np.array(t, dtype=np.int32)
            funcs.append(lambda C, pa=p_arr, sa=s_arr, ta=t_arr: (C[:, pa] * sa[None, :] + ta[None, :]) % 7)
        return sorted(G), funcs

    id_p = (0, 1, 2, 3, 4, 5)
    pos_s = (1, 1, 1, 1, 1, 1)
    neg_s = (-1, -1, -1, -1, -1, -1)
    sig_p = (1, 2, 3, 4, 5, 0)
    sig2_p = (2, 3, 4, 5, 0, 1)
    sig3_p = (3, 4, 5, 0, 1, 2)
    # Also 3-cycle (1,2,0,4,5,3) for e2/e4
    cyc3_p = (1, 2, 0, 4, 5, 3)

    T_e3 = (id_p, pos_s, eigvecs["e3"])
    T_e5 = (id_p, pos_s, eigvecs["e5"])
    T_e2 = (id_p, pos_s, eigvecs["e2"])
    S_sig = (sig_p, pos_s, (0, 0, 0, 0, 0, 0))
    S_nsig = (sig_p, neg_s, (0, 0, 0, 0, 0, 0))
    S_sig2 = (sig2_p, pos_s, (0, 0, 0, 0, 0, 0))
    S_neg = (id_p, neg_s, (0, 0, 0, 0, 0, 0))
    S_nsig3 = (sig3_p, neg_s, (0, 0, 0, 0, 0, 0))
    # Twisted 6-cycle (x0..x5) -> (x1,x2,x3,x4,x5,-x0) of order 12 on v=(1,3,2,6,4,5)?
    # Check: (3,2,6,4,5,-1) = (3,2,6,4,5,6) != 3*v! Wait: for (x1,x2,x3,x4,x5,-x0), v=(1,2,4,-1,-2,-4)?
    # (2,4,-1,-2,-4,-1) no. What about v=(1,3,2,-1,-3,-2) under (x1,x2,x3,x4,x5,x0)? That IS e3!

    candidates = [
        ("F21_e3_sig2",       [T_e3, S_sig2]),
        ("F42_e3_sig",        [T_e3, S_sig]),
        ("F42_e3_nsig",       [T_e3, S_nsig]),
        ("F42_e3_sig2_neg",   [T_e3, S_sig2, S_neg]),
        ("F84_e3_sig_neg",    [T_e3, S_sig, S_neg]),
        ("F21_e2_sig2",       [T_e2, S_sig2]),
        ("F42_e2_sig",        [T_e2, S_sig]),
        ("F42_e2_nsig",       [T_e2, S_nsig]),
    ]
    for k1, k2 in valid_2d:
        T1 = (id_p, pos_s, eigvecs[k1])
        T2 = (id_p, pos_s, eigvecs[k2])
        candidates.append((f"L49_{k1}_{k2}", [T1, T2]))
        candidates.append((f"F147_{k1}_{k2}_sig2", [T1, T2, S_sig2]))
        candidates.append((f"F294_{k1}_{k2}_sig", [T1, T2, S_sig]))
        candidates.append((f"F294_{k1}_{k2}_nsig", [T1, T2, S_nsig]))

    # Check if there's an Order-14 / Order-21 / Order-42 chiral feed worth exporting for @wave27-gpu-forge!
    feed_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/chiral_c7_pow6_feeds"
    os.makedirs(feed_dir, exist_ok=True)
    summary = []
    for name, gens in candidates:
        G_elems, funcs = gen_aff_group(gens)
        info = build_chiral_quotient(name, funcs)
        # Export any quotient with LP_UB >= 1110 (or n_orbs <= 6000 and LP_UB >= 1110)!
        if info["lp_ub"] >= 1110.0 and info["n_orbs"] <= 6000:
            qpath = os.path.join(feed_dir, name + ".qgraph")
            edges = [(u, v) for u in range(info["n_orbs"]) for v in sorted(info["adj"][u]) if u < v]
            with open(qpath, "w") as f:
                f.write(f"{info['n_orbs']} {len(edges)} {len(info['cliques'])} {info['G_ord']}\n")
                f.write(" ".join(map(str, info["weights"])) + "\n")
                for u, v in edges:
                    f.write(f"{u} {v}\n")
                for cl in info["cliques"]:
                    f.write(f"{len(cl)} " + " ".join(map(str, cl)) + "\n")
            mpath = os.path.join(feed_dir, name + ".meta.json")
            with open(mpath, "w") as f:
                json.dump({
                    "name": name, "d": 6, "G_ord": info["G_ord"], "n_orbs": info["n_orbs"],
                    "n_edges": len(edges), "n_cliques": len(info["cliques"]),
                    "weight_hist": info["weight_hist"], "lp_ub": info["lp_ub"],
                    "orbit_reps": info["orb_reps"], "orbit_sizes": info["weights"],
                    "G_elements": [{"perm": list(p), "signs": list(s), "shift": list(t)} for p, s, t in G_elems],
                }, f, indent=2)
            print(f"    -> EXPORTED {name} (LP_UB={info['lp_ub']}) -> {qpath}", flush=True)
        summary.append({k: info[k] for k in ("name", "G_ord", "n_orbs", "n_edges", "n_cliques", "weight_hist", "lp_ub")})

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_chiral_frobenius_d6.json"
    with open(out_p, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSAVED -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
