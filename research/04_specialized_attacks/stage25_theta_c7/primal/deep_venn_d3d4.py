#!/usr/bin/env python3
"""
deep_venn_d3d4.py
Deep Multi-Pocket Split-Port Venn (V_r) + Balanced-Swap H_6 Synthesis via Exact CP-SAT
Repair on C_7^d \ F_split for d = 3 (343v) and d = 4 (2,401v)!

Targets:
  - d = 3: Break past h=2 (33.3931) -> h >= 5..8 via V_r (shrinking F_split by r x),
           lifting V_r(3) ⊠ V_r(3) directly past d = 6 > 1,109!
  - d = 4: Break past h=4 (108.4893) -> h >= 10..20 via V_r,
           lifting V_r(3) ⊠ V_r(4) toward d = 7 > 3,686 and V_r(4)^2 toward d = 8 > 12,143!
"""
import itertools
import json
import sys
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

from split_port_venn_extractor import (
    make_space,
    closed_nbrs_set,
    connected_swap_pockets,
    lovasz_theta_weighted,
    exact_strong_product_alpha,
    build_exact_venn_graph,
    evaluate_h6_baseline,
    fft_best_i3_shifts,
    generate_local_pocket_swaps,
    load_witness_verts,
)

def repair_i3_cpsat(d, M_target, F_forbid_mask, U_any_mask, hint_I3, coords, bits, pow7, time_limit=1.0, seed=42):
    """
    Solve exact CP-SAT for I_3 on C_7^d \ F_forbid_mask using exact 2^d-hypercube clique encoding!
    Objective: maximize 100000 * |I_3| - 10 * |I_3 cap U_any| (exact Balanced-Swap + Cross-Pocket objective!).
    """
    N = len(coords)
    U = np.where(~F_forbid_mask)[0].astype(np.int32)
    m = len(U)
    if m < M_target:
        return None, 0, "TOO_SMALL"

    # Build exact 2^d-hypercube cliques covering all edges in C_7^d[U]
    c_coords = (coords[U][:, None, :] - bits[None, :, :]) % 7
    cube_ids = (c_coords * pow7[None, None, :]).sum(axis=2)  # (m, 2^d)
    cubes = {}
    for i in range(m):
        row = cube_ids[i]
        for b in range(len(bits)):
            cid = int(row[b])
            lst = cubes.get(cid)
            if lst is None:
                cubes[cid] = [i]
            else:
                lst.append(i)

    uniq_cliques = set()
    for lst in cubes.values():
        if len(lst) >= 2:
            uniq_cliques.add(tuple(lst))

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(m)]
    for clq in uniq_cliques:
        if len(clq) == 2:
            model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
        else:
            model.AddAtMostOne([x[i] for i in clq])

    if hint_I3 is not None:
        hset = set(hint_I3)
        for i, u in enumerate(U):
            model.AddHint(x[i], 1 if int(u) in hset else 0)

    coeffs = [100000 - (10 if U_any_mask[u] else 0) for u in U]
    model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(time_limit)
    solver.parameters.num_search_workers = 4
    solver.parameters.random_seed = int(seed)
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
        st_str = "OPT" if st == cp_model.OPTIMAL else "FEAS"
        return chosen, len(chosen), st_str
    return None, 0, "FAIL"

def verify_and_build_product_witness(d1, champ1, d2, champ2, support):
    """Build exact concrete independent set in C_7^{d1+d2} from support of G1 ⊠ G2 and verify 0 conflicts!"""
    d = d1 + d2
    pow7_1 = [7 ** (d1 - 1 - c) for c in range(d1)]
    pow7_2 = [7 ** (d2 - 1 - c) for c in range(d2)]
    pow7_d = [7 ** (d - 1 - c) for c in range(d)]

    def to_coords(v, dd, p7):
        res = []
        x = v
        for c in range(dd):
            res.append(x // p7[c])
            x %= p7[c]
        return tuple(res)

    names1 = champ1["atom_names"]
    names2 = champ2["atom_names"]
    atoms1 = {nm: [to_coords(v, d1, pow7_1) for v in champ1["atoms"][nm]] for nm in names1}
    atoms2 = {nm: [to_coords(v, d2, pow7_2) for v in champ2["atoms"][nm]] for nm in names2}

    verts = []
    for (i, j) in support:
        a1 = atoms1[names1[i]]
        a2 = atoms2[names2[j]]
        for c1 in a1:
            for c2 in a2:
                verts.append(c1 + c2)

    # Zero-trust verification: no duplicates, no conflicts!
    arr = np.array(verts, dtype=np.int8)
    uniq = set(verts)
    assert len(uniq) == len(verts), f"Duplicate vertices! {len(uniq)} vs {len(verts)}"
    # Fast conflict check in chunks
    m = len(arr)
    for i in range(0, m, 256):
        ch = arr[i:i+256]
        diff = np.abs(ch[:, None, :] - arr[None, :, :])
        dist = np.minimum(diff, 7 - diff)
        cl = np.all(dist <= 1, axis=2)
        for r in range(len(ch)):
            cl[r, i + r] = False
        assert not np.any(cl), "CONFLICT DETECTED in product witness!"
    # Min 1D slice
    min1d = min(int(np.sum(arr[:, c] == r)) for c in range(d) for r in range(7))
    # Compute translation-invariant chirality via FFT (for d <= 7; for d=8 skip full FFT or compute raw)
    raw_inv = 0
    vset = uniq
    for v in verts:
        nv = tuple((7 - x) % 7 for x in v)
        if nv in vset:
            raw_inv += 1
    return verts, min1d, raw_inv

def deep_search_dim(d, pool_sets, label, out_json, cpsat_tlim=0.8, n_pairs=45, seed=100):
    t0 = time.time()
    rng = np.random.default_rng(seed)
    N, pow7, coords, offs, bits = make_space(d)
    M = max(len(s) for s in pool_sets)
    max_sets = [sorted(s) for s in pool_sets if len(s) == M]
    print(f"\n[deep_venn_d3d4] === {label}: d={d}, M={M}, base_sets={len(max_sets)} ===", flush=True)

    # Generate rich multi-pocket swap sets!
    expanded = list(max_sets)
    for base in max_sets[: min(4, len(max_sets))]:
        swaps = generate_local_pocket_swaps(base, d, coords, offs, pow7, rng, n_swaps=160)
        expanded.extend(swaps)

    # Also build explicit multi-pocket swaps by taking r disjoint (1,1) swaps from base0!
    base0 = max_sets[0]
    in_S = np.zeros(N, dtype=np.bool_)
    blk = np.zeros(N, dtype=np.int16)
    for v in base0:
        in_S[v] = True
        nb = ((coords[v] + offs) % 7 * pow7).sum(axis=1)
        blk[nb] += 1
    # Find all single (u -> v) moves
    single_swaps = []
    t1 = np.where((~in_S) & (blk == 1))[0]
    for v in t1:
        nb_v = ((coords[v] + offs) % 7 * pow7).sum(axis=1)
        bl = nb_v[in_S[nb_v]]
        if len(bl) == 1:
            single_swaps.append((int(bl[0]), int(v)))
    print(f"  base0 has {len(single_swaps)} single (1,1) plateau swaps", flush=True)

    # Greedily combine k = 2..12 MUTUALLY NON-CONFLICTING (1,1) swaps into clean r-pocket sets!
    for k_want in range(2, min(14, len(single_swaps) + 1)):
        for trial in range(12):
            perm = rng.permutation(len(single_swaps))
            used_u = set()
            chosen_v = []
            chosen_u = []
            for idx in perm:
                u, v = single_swaps[idx]
                if u in used_u:
                    continue
                # Check v doesn't conflict with any already chosen v'
                ok = True
                cv = coords[v]
                for v2 in chosen_v:
                    diff = np.abs(cv - coords[v2])
                    if np.all(np.minimum(diff, 7 - diff) <= 1):
                        ok = False
                        break
                if ok:
                    used_u.add(u)
                    chosen_u.append(u)
                    chosen_v.append(v)
                    if len(chosen_v) == k_want:
                        break
            if len(chosen_v) >= 2:
                I2 = sorted((set(base0) - used_u) | set(chosen_v))
                expanded.append(I2)

    # Deduplicate pairs (I1, I2) and decompose into pockets!
    pairs = []
    seen_p = set()
    for I1 in max_sets[: min(2, len(max_sets))]:
        s1 = set(I1)
        for I2 in expanded:
            if I1 == I2:
                continue
            h = len(s1 - set(I2))
            if h < 2 or h > (14 if d == 3 else 24):
                continue
            B, pockets = connected_swap_pockets(I1, I2, coords)
            if not pockets:
                continue
            key = (len(B), tuple(sorted(len(p[0]) for p in pockets)), tuple(pockets[0][0][:2]), tuple(pockets[-1][0][:2]))
            if key in seen_p:
                continue
            seen_p.add(key)
            # Compute exact |F_split| volume!
            F_split = np.zeros(N, dtype=np.bool_)
            U_any = np.zeros(N, dtype=np.bool_)
            for Hi, Vi in pockets:
                nH = closed_nbrs_set(Hi, coords, offs, pow7)
                nV = closed_nbrs_set(Vi, coords, offs, pow7)
                F_split |= (nH & nV)
                U_any |= (nH | nV)
            pairs.append((h, len(pockets), int(F_split.sum()), I1, I2, B, pockets, F_split, U_any))

    # Score pairs by HIGH h and LOW |F_split|! (Also include pure H_6 r=1 AND multi-pocket r>=2!)
    pairs.sort(key=lambda p: (-p[0] + p[2] / (18.0 if d == 3 else 90.0)))
    # Select diverse mix across h values
    by_h = {}
    for p in pairs:
        by_h.setdefault(p[0], []).append(p)
    selected = []
    for h_val in sorted(by_h.keys(), reverse=True):
        # Take top 5 lowest-|F_split| pairs for each h
        lst = sorted(by_h[h_val], key=lambda p: (p[2], -p[1]))
        selected.extend(lst[:5])
    selected = selected[:n_pairs]
    print(f"  Built {len(pairs)} unique multi-pocket pairs across h in {sorted(by_h.keys())}; repairing top {len(selected)} via CP-SAT...", flush=True)

    # Orientation-diverse candidate I_3 pool for FFT warm-start hint
    i3_cands = list(max_sets[:4])
    c0 = coords[np.asarray(max_sets[0], dtype=np.int32)]
    for _ in range(10):
        perm = rng.permutation(d)
        signs = rng.choice([-1, 1], size=d)
        cc = (c0[:, perm] * signs[None, :]) % 7
        i3_cands.append(sorted(int(v) for v in (cc * pow7[None, :]).sum(axis=1)))

    best_venn = None
    best_h6 = None
    best_sq = 0
    best_sq_rec = None
    records = []

    for idx_p, (h_tot, r, f_sz, I1, I2, B, pockets, F_split, U_any) in enumerate(selected):
        # 1. Fast FFT shift hint (even before CP-SAT!)
        top_shifts, _, _ = fft_best_i3_shifts(pockets, i3_cands, d, coords, offs, pow7, top_k=2)
        hint_I3 = [v for v in top_shifts[0][3] if not F_split[v]] if top_shifts else None

        # 2. Exact CP-SAT repair of I_3 on C_7^d \ F_split!
        I3_rep, sz3, st = repair_i3_cpsat(
            d, M, F_split, U_any, hint_I3, coords, bits, pow7,
            time_limit=cpsat_tlim, seed=seed + idx_p * 37
        )
        # Also evaluate the raw FFT shift (zero-deletion V_r keeps full size M even with hits!)
        eval_list = []
        if I3_rep is not None and sz3 >= M - 2:
            eval_list.append(("cpsat_Fsplit", I3_rep, st))
        if top_shifts:
            eval_list.append(("fft_raw", top_shifts[0][3], "FFT"))

        # Also test strict H_6 repair on C_7^d \ F_{H6} for moderate h <= 8!
        if h_tot <= (8 if d == 3 else 12):
            H_all = [v for Hi, _ in pockets for v in Hi]
            V_all = [v for _, Vi in pockets for v in Vi]
            F_h6 = closed_nbrs_set(H_all, coords, offs, pow7) & closed_nbrs_set(V_all, coords, offs, pow7)
            if int(F_h6.sum()) < N * 0.45:
                I3_h6, sz3_h6, st_h6 = repair_i3_cpsat(
                    d, M, F_h6, U_any, None, coords, bits, pow7,
                    time_limit=cpsat_tlim * 0.7, seed=seed + idx_p * 97 + 1
                )
                if I3_h6 is not None and sz3_h6 >= M - 1:
                    eval_list.append(("cpsat_FH6", I3_h6, st_h6))

        for src, I3, st_tag in eval_list:
            n_g, names, edges, weights, atoms = build_exact_venn_graph(B, pockets, I3, coords, offs, pow7, merge_cap=18)
            th_v = lovasz_theta_weighted(n_g, edges, weights)
            th_h6, w_h6, hits_h6 = evaluate_h6_baseline(B, pockets, I3, coords, offs, pow7)
            rec = {
                "d": int(d), "M": int(M), "src": src, "st": st_tag,
                "r_pockets": int(r), "pocket_sizes": [int(len(pk[0])) for pk in pockets],
                "h_total": int(h_tot), "i3_size": int(len(I3)), "f_split_vol": int(f_sz),
                "n_atoms": int(n_g), "atom_names": names,
                "atom_weights": [int(w) for w in weights],
                "edges": [[int(u), int(v)] for u, v in edges],
                "vartheta_w": float(th_v), "rate": float(th_v ** (1.0 / d)),
                "gain": float(th_v - M),
                "h6_vartheta_w": float(th_h6), "h6_weights": [int(w) for w in w_h6],
                "h6_hits": int(hits_h6),
            }
            records.append(rec)

            # Check concrete square alpha_w(G^2) whenever vartheta_w is promising!
            if best_venn is None or th_v > best_venn["vartheta_w"] - 0.15:
                sq_val, sq_sup, is_opt = exact_strong_product_alpha(
                    n_g, edges, weights, n_g, edges, weights, time_limit=2.0
                )
                rec["alpha_w_square"] = int(sq_val)
                rec["alpha_w_square_opt"] = bool(is_opt)
                if sq_val > best_sq:
                    best_sq = sq_val
                    best_sq_rec = dict(rec)
                    best_sq_rec["atoms"] = {nm: [int(v) for v in vs] for nm, vs in atoms}
                    best_sq_rec["alpha_w_square_support"] = [[int(i), int(j)] for i, j in sq_sup]
                    print(f"  [pair {idx_p:2d} {src:12s}] *** NEW BEST G^2 = {sq_val} (vs {M*M}) *** "
                          f"V_{r}(h={h_tot},|I3|={len(I3)},nv={n_g}) th={th_v:.6f} (r={rec['rate']:.6f}) H6={th_h6:.4f}(hits={hits_h6})",
                          flush=True)

            if best_venn is None or th_v > best_venn["vartheta_w"]:
                best_venn = dict(rec)
                best_venn["atoms"] = {nm: [int(v) for v in vs] for nm, vs in atoms}
                print(f"  [pair {idx_p:2d} {src:12s}] NEW BEST THETA V_{r}(h={h_tot},pk={rec['pocket_sizes']},|I3|={len(I3)},nv={n_g}): "
                      f"th={th_v:.6f} (r={rec['rate']:.6f}, +{th_v-M:.4f}) vs H6={th_h6:.6f}(hits={hits_h6})", flush=True)

            if best_h6 is None or th_h6 > best_h6["h6_vartheta_w"]:
                best_h6 = dict(rec)

    records.sort(key=lambda x: -x["vartheta_w"])
    out = {
        "label": label, "d": int(d), "M": int(M),
        "elapsed_sec": round(time.time() - t0, 2),
        "champion_theta": best_venn,
        "champion_square": best_sq_rec,
        "best_h6": best_h6,
        "top10": records[:10],
    }
    with open(out_json, "w") as f:
        json.dump(out, f)
    print(f"[deep_venn_d3d4] Done {label} in {time.time()-t0:.1f}s | best_theta={best_venn['vartheta_w']:.6f} | best_G^2={best_sq}", flush=True)
    return out

def main():
    p3 = load_witness_verts("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json", 3)
    p3 += load_witness_verts("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/h6_d3_champion.json", 3)
    out3 = deep_search_dim(3, p3, "d3_deep_venn", "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/venn_d3_deep.json",
                           cpsat_tlim=0.5, n_pairs=45, seed=301)

    p4 = load_witness_verts("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json", 4)
    p4 += load_witness_verts("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/h6_d4_champion.json", 4)
    out4 = deep_search_dim(4, p4, "d4_deep_venn", "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/venn_d4_deep.json",
                           cpsat_tlim=1.2, n_pairs=35, seed=401)

    # Cross-product V(3) ⊠ V(4) -> C_7^7, V(3) ⊠ V(3) -> C_7^6, V(4) ⊠ V(4) -> C_7^8!
    c3 = out3["champion_square"] or out3["champion_theta"]
    c4 = out4["champion_square"] or out4["champion_theta"]
    c3_th = out3["champion_theta"]
    c4_th = out4["champion_theta"]

    print("\n=== EXACT STRONG-PRODUCT LIFTS (d=6, d=7, d=8) ===", flush=True)
    for tag, d1, g1, d2, g2, save_path in [
        ("d6_V3xV3_sq", 3, c3, 3, c3, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_venn_champion.json"),
        ("d6_V3xV3_th", 3, c3_th, 3, c3_th, None),
        ("d7_V3xV4_sq", 3, c3, 4, c4, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d7_venn_champion.json"),
        ("d7_V3xV4_th", 3, c3_th, 4, c4_th, None),
        ("d8_V4xV4_sq", 4, c4, 4, c4, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d8_venn_champion.json"),
    ]:
        val, sup, is_opt = exact_strong_product_alpha(
            g1["n_atoms"], [tuple(e) for e in g1["edges"]], g1["atom_weights"],
            g2["n_atoms"], [tuple(e) for e in g2["edges"]], g2["atom_weights"],
            time_limit=10.0,
        )
        rate = val ** (1.0 / (d1 + d2))
        print(f"  {tag:14s}: alpha_w = {val:6d} (r = {rate:.6f}, opt={is_opt}, |support|={len(sup)})", flush=True)
        if save_path and val > (1095 if d1 + d2 == 6 else (3570 if d1 + d2 == 7 else 11664)):
            verts, min1d, raw_inv = verify_and_build_product_witness(d1, g1, d2, g2, sup)
            with open(save_path, "w") as f:
                json.dump({
                    "d": d1 + d2, "size": len(verts), "rate": rate,
                    "min_1d_slice": min1d, "raw_inv": raw_inv,
                    "source": tag,
                    "vertices": [list(v) for v in verts],
                }, f)
            print(f"    -> CERTIFIED & SAVED {save_path} (|S|={len(verts)}, min1d={min1d}, raw_inv={raw_inv})!", flush=True)

if __name__ == "__main__":
    main()
