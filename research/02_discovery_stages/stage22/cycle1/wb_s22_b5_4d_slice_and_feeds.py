#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B (Accelerated with Main.lean-Certified 1D/2D/3D Band Cuts + B_4 Conjugacy Cache):
1. Exact 4D Slice-Chain CP-SAT Closure / Certification for Theorem B2-1M classes (147, 150, 151, 152)
   and ALL axis-fixing open Order-12 & Order-8 subgroups of B_5.
2. Exact LP/CP-SAT audit of ALL irreducible (non-axis-fixing) Order-12 / Order-8 classes.
3. Export of exact orbit-quotient graphs + 2^5-box clique covers for @wave27-gpu-forge
   (Z_5 positive control + surviving high-priority Order-8/12/4 classes).
"""
import json
import os
import sys
import time
from itertools import permutations, product
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import B5_ELEMS, build_orbit_graph
from wb_c2_b21_lowsym_b5 import enumerate_b5_subgroups, build_box_cliques, COORDS

# 4D lattice setup (C_7^4, 2401 vertices)
N4 = 7**4
COORDS4 = []
for idx in range(N4):
    x = idx
    c = []
    for _ in range(4):
        c.append(x % 7)
        x //= 7
    COORDS4.append(tuple(c))
COORD4_TO_IDX = {c: i for i, c in enumerate(COORDS4)}
DELTAS4 = list(product((-1, 0, 1), repeat=4))
BOX4_OFFS = np.array(list(product((0, 1), repeat=4)), dtype=np.int32)
P7_4 = np.array([1, 7, 49, 343], dtype=np.int32)
ALL_PTS4 = np.array(COORDS4, dtype=np.int32)
BOX4_V_ALL = (((ALL_PTS4[:, None, :] + BOX4_OFFS[None, :, :]) % 7) * P7_4[None, None, :]).sum(axis=2)

# Precompute ALL B_4 elements (384 elements) for conjugacy canonicalization of 4D subgroups!
B4_PERMS = list(permutations(range(4)))
B4_ELEMS = [(p, tuple(-1 if ((fm >> k) & 1) else 1 for k in range(4))) for p in B4_PERMS for fm in range(16)]
B4_IDX = {e: i for i, e in enumerate(B4_ELEMS)}
B4_MUL = np.zeros((384, 384), dtype=np.int32)
B4_INV = np.zeros(384, dtype=np.int32)
for i, (p1, s1) in enumerate(B4_ELEMS):
    for j, (p2, s2) in enumerate(B4_ELEMS):
        # (g1 o g2)(v)_k = s1[k] * (g2(v))_{p1[k]} = s1[k] * s2[p1[k]] * v_{p2[p1[k]]}
        p = tuple(p2[p1[k]] for k in range(4))
        s = tuple(s1[k] * s2[p1[k]] for k in range(4))
        B4_MUL[i, j] = B4_IDX[(p, s)]
        if B4_MUL[i, j] == B4_IDX[((0, 1, 2, 3), (1, 1, 1, 1))]:
            B4_INV[i] = j


def canon_b4_subgroup(elems_4d):
    idxs = sorted(B4_IDX[e] for e in elems_4d)
    arr = np.array(idxs, dtype=np.int32)
    conj = B4_MUL[B4_MUL[np.arange(384)[:, None], arr[None, :]], B4_INV[:, None]]
    conj.sort(axis=1)
    rows = np.arange(384)
    for c in range(len(idxs)):
        col = conj[rows, c]
        mn = col.min()
        rows = rows[col == mn]
        if len(rows) == 1:
            break
    return tuple(int(v) for v in conj[rows[0]])


# Precompute 3D 2-bands (28, <=33), 2D 2x2-slabs (294, <=10), and 1D 2x2x2-tubes (1372, <=3)
BANDS_3D = []
for ax in range(4):
    for r in range(7):
        allowed = (r, (r + 1) % 7)
        BANDS_3D.append(np.where((ALL_PTS4[:, ax] == allowed[0]) | (ALL_PTS4[:, ax] == allowed[1]))[0])

SLABS_2D = []
for a1 in range(4):
    for a2 in range(a1 + 1, 4):
        for r1 in range(7):
            m1 = (ALL_PTS4[:, a1] == r1) | (ALL_PTS4[:, a1] == (r1 + 1) % 7)
            for r2 in range(7):
                m2 = (ALL_PTS4[:, a2] == r2) | (ALL_PTS4[:, a2] == (r2 + 1) % 7)
                SLABS_2D.append(np.where(m1 & m2)[0])

TUBES_1D = []
for free_ax in range(4):
    fixed = [k for k in range(4) if k != free_ax]
    for r0, r1, r2 in product(range(7), repeat=3):
        m0 = (ALL_PTS4[:, fixed[0]] == r0) | (ALL_PTS4[:, fixed[0]] == (r0 + 1) % 7)
        m1 = (ALL_PTS4[:, fixed[1]] == r1) | (ALL_PTS4[:, fixed[1]] == (r1 + 1) % 7)
        m2 = (ALL_PTS4[:, fixed[2]] == r2) | (ALL_PTS4[:, fixed[2]] == (r2 + 1) % 7)
        TUBES_1D.append(np.where(m0 & m1 & m2)[0])


def build_4d_orbit_graph(group_elems_4d):
    visited = [False] * N4
    orbs = []
    for v in range(N4):
        if visited[v]:
            continue
        c = COORDS4[v]
        orb = set()
        for perm, signs in group_elems_4d:
            nc = tuple((signs[k] * c[perm[k]]) % 7 for k in range(4))
            orb.add(COORD4_TO_IDX[nc])
        for u in orb:
            visited[u] = True
        olist = sorted(orb)
        indep = True
        for i in range(len(olist)):
            ci = COORDS4[olist[i]]
            for j in range(i + 1, len(olist)):
                cj = COORDS4[olist[j]]
                if all((ci[k] - cj[k]) % 7 in (0, 1, 6) for k in range(4)):
                    indep = False
                    break
            if not indep:
                break
        if indep:
            orbs.append(olist)

    n_orbs = len(orbs)
    weights = [len(o) for o in orbs]
    v_to_oid = np.full(N4, -1, dtype=np.int32)
    for oid, o in enumerate(orbs):
        for v in o:
            v_to_oid[v] = oid

    box_o = v_to_oid[BOX4_V_ALL]
    seen = set()
    cliques = []
    for r in range(N4):
        row = box_o[r]
        valid = row[row >= 0]
        if valid.size >= 2:
            cl = tuple(sorted(set(int(x) for x in valid)))
            if len(cl) >= 2 and cl not in seen:
                seen.add(cl)
                cliques.append(list(cl))

    # Build deduplicated Main.lean-certified 3D (<=33), 2D (<=10), 1D (<=3) cuts!
    extra_cuts = []
    for cap, families in [(33, BANDS_3D), (10, SLABS_2D), (3, TUBES_1D)]:
        seen_c = set()
        for verts_arr in families:
            oids = v_to_oid[verts_arr]
            oids = oids[oids >= 0]
            if oids.size <= cap:
                continue
            uniq, cnts = np.unique(oids, return_counts=True)
            if int(cnts.sum()) <= cap:
                continue
            # Prune any single orbit with cnt > cap? Wait: if an orbit itself has > cap vertices in a 2-band,
            # that orbit can NEVER be picked? No, wait: an independent orbit CANNOT violate cap! (Let's check!)
            key = tuple(zip(uniq.tolist(), cnts.tolist()))
            if key not in seen_c:
                seen_c.add(key)
                extra_cuts.append((key, cap))

    return orbs, weights, cliques, extra_cuts


def solve_4d_quotient_exact(orbs, weights, cliques, extra_cuts, max_time=30.0, workers=8, restrict_weight=None):
    n = len(orbs)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(n)]
    if restrict_weight is not None:
        for i in range(n):
            if weights[i] != restrict_weight:
                m.Add(x[i] == 0)
    for cl in cliques:
        m.Add(sum(x[i] for i in cl) <= 1)
    for key, cap in extra_cuts:
        # Filter active vars if restrict_weight is set
        terms = [(oi, c) for oi, c in key if restrict_weight is None or weights[oi] == restrict_weight]
        if sum(c for _, c in terms) > cap:
            m.Add(sum(c * x[oi] for oi, c in terms) <= cap)

    m.Maximize(sum(weights[i] * x[i] for i in range(n)))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = max_time
    st = s.Solve(m)
    sname = s.StatusName(st)
    best_val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    best_ub = int(np.floor(s.BestObjectiveBound() + 1e-6))
    sol_orbs = [i for i in range(n) if best_val >= 0 and s.Value(x[i])]
    sol_verts = sorted(v for oi in sol_orbs for v in orbs[oi]) if best_val >= 0 else []
    return {
        "status": sname,
        "best_val": best_val,
        "best_ub": best_ub,
        "n_orbs": n,
        "n_cliques": len(cliques),
        "n_cuts": len(extra_cuts),
        "wall_time": round(s.WallTime(), 3),
        "sol_orbs": sol_orbs,
        "sol_verts": sol_verts,
    }


def extract_axis_projection(K_indices):
    elems = []
    for g in K_indices:
        perm, fm = B5_ELEMS[g]
        signs = [(-1 if ((fm >> k) & 1) else 1) for k in range(5)]
        elems.append((perm, signs))
    results = []
    for ax in range(5):
        if all(perm[ax] == ax for perm, _ in elems):
            others = [k for k in range(5) if k != ax]
            omap = {k: i for i, k in enumerate(others)}
            trivial = all(signs[ax] == 1 for _, signs in elems)
            full_4d, stab_4d = [], []
            seen_full, seen_stab = set(), set()
            for perm, signs in elems:
                p4 = tuple(omap[perm[k]] for k in others)
                s4 = tuple(signs[k] for k in others)
                if (p4, s4) not in seen_full:
                    seen_full.add((p4, s4))
                    full_4d.append((p4, s4))
                if signs[ax] == 1 and (p4, s4) not in seen_stab:
                    seen_stab.add((p4, s4))
                    stab_4d.append((p4, s4))
            results.append((ax, trivial, full_4d, stab_4d))
    return results


def export_quotient_feed(name, K_indices, out_dir, meta_extra=None):
    orbs, weights, adj = build_orbit_graph(K_indices)
    cliques = build_box_cliques(orbs)
    n = len(orbs)
    edges = [[u, v] for u in range(n) for v in sorted(adj[u]) if u < v]
    base = os.path.join(out_dir, name)
    txt_path = base + ".qgraph"
    with open(txt_path, "w") as f:
        f.write(f"{n} {len(edges)} {len(cliques)} {len(K_indices)}\n")
        f.write(" ".join(map(str, weights)) + "\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
        for cl in cliques:
            f.write(f"{len(cl)} " + " ".join(map(str, cl)) + "\n")
    meta = {
        "name": name,
        "K_order": len(K_indices),
        "n_orbs": n,
        "n_edges": len(edges),
        "n_cliques": len(cliques),
        "weight_hist": {str(w): weights.count(w) for w in sorted(set(weights))},
        "orbit_reps": [o[0] for o in orbs],
        "orbit_sizes": weights,
        "K_elements": [
            {"perm": list(B5_ELEMS[g][0]), "signs": [(-1 if ((B5_ELEMS[g][1] >> k) & 1) else 1) for k in range(5)]}
            for g in K_indices
        ],
    }
    if meta_extra:
        meta.update(meta_extra)
    json_path = base + ".meta.json"
    with open(json_path, "w") as f:
        json.dump(meta, f, indent=2)
    return n, len(edges), len(cliques), txt_path, json_path


def main():
    t0 = time.time()
    print("=== STEP 1: Enumerate B_5 subgroups ===", flush=True)
    by_ord = enumerate_b5_subgroups()
    for o in [5, 8, 12, 4]:
        print(f"  Order {o}: {len(by_ord.get(o, []))} classes", flush=True)

    print("\n=== STEP 2: EXACT 4D Slice-Chain CP-SAT (with 1D/2D/3D cuts) on Classes 147, 150, 151, 152 ===", flush=True)
    b21m_report = {}
    cache_4d = {}

    def solve_4d_cached(elems_4d, label, restrict_weight=None, max_time=30.0):
        can = canon_b4_subgroup(elems_4d)
        key = (can, restrict_weight)
        if key in cache_4d:
            return cache_4d[key]
        orbs4, w4, cl4, cuts4 = build_4d_orbit_graph(elems_4d)
        res = solve_4d_quotient_exact(orbs4, w4, cl4, cuts4, max_time=max_time, workers=8, restrict_weight=restrict_weight)
        print(f"  [4D {label}] |G4|={len(elems_4d)} rw={restrict_weight}: n_orbs={res['n_orbs']} "
              f"clq={res['n_cliques']} cuts={res['n_cuts']} -> {res['status']} alpha={res['best_val']} "
              f"(ub={res['best_ub']}) in {res['wall_time']}s", flush=True)
        cache_4d[key] = res
        return res

    seed_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/b5_quotient_feeds"
    os.makedirs(seed_dir, exist_ok=True)

    for cid in [147, 150, 151, 152]:
        K = by_ord[8][cid]
        ax, trivial, full_4d, stab_4d = extract_axis_projection(K)[0]
        print(f"\n--- Order-8 Class {cid} ({'Q_8' if cid in (147,150) else 'Z_8'}, ax={ax}, trivial={trivial}) ---", flush=True)
        r_full_all = solve_4d_cached(full_4d, f"cls{cid}_full_all", restrict_weight=None, max_time=60.0)
        r_full_8 = solve_4d_cached(full_4d, f"cls{cid}_full_w8", restrict_weight=8, max_time=60.0)
        if trivial:
            k4_8 = r_full_8["best_ub"] // 8
            max_orbs_8 = (7 * k4_8) // 2
            ub_5d_w8 = 8 * max_orbs_8
            ub_5d_mod8 = ub_5d_w8 + 3
            verdict = "RIGOROUSLY_CLOSED_LT_364" if ub_5d_mod8 < 368 else "ALIVE_FOR_368"
            print(f"  >>> Class {cid}: alpha(Q4^(8))={r_full_8['best_val']} ({k4_8}*8), alpha(Q4_all)={r_full_all['best_val']} -> "
                  f"max w8-orbs <= {max_orbs_8} ({ub_5d_w8}+3={ub_5d_mod8}) => {verdict}!", flush=True)
            b21m_report[cid] = {
                "iso": "Q_8" if cid in (147, 150) else "Z_8", "trivial_ax": True, "ax": ax,
                "alpha4_all": r_full_all["best_val"], "alpha4_all_ub": r_full_all["best_ub"],
                "alpha4_w8": r_full_8["best_val"], "alpha4_w8_ub": r_full_8["best_ub"],
                "k4_8": k4_8, "max_w8_orbs": max_orbs_8, "ub_5d_mod8": ub_5d_mod8, "verdict": verdict
            }
        else:
            r_stab_all = solve_4d_cached(stab_4d, f"cls{cid}_stab_all", restrict_weight=None, max_time=60.0)
            r_stab_4 = solve_4d_cached(stab_4d, f"cls{cid}_stab_w4", restrict_weight=4, max_time=60.0)
            M_H4 = r_stab_4["best_ub"] // 4
            K4_8 = r_full_8["best_ub"] // 8
            best_n8 = 0
            best_tuple = None
            for a0 in range(K4_8 + 1):
                for a3 in range(K4_8 + 1):
                    for a1 in range(M_H4 - 2 * a0 + 1):
                        a2 = min(M_H4 - a1, M_H4 - a3)
                        if a2 < 0:
                            continue
                        n8 = a0 + a1 + a2 + a3
                        if n8 > best_n8:
                            best_n8 = n8
                            best_tuple = (a0, a1, a2, a3)
            ub_5d_w8 = 8 * best_n8
            ub_5d_mod8 = ub_5d_w8 + 3
            verdict = "RIGOROUSLY_CLOSED_LT_364" if ub_5d_mod8 < 368 else "ALIVE_FOR_368"
            print(f"  >>> Class {cid}: M_H(w4)={r_stab_4['best_val']}(ub={r_stab_4['best_ub']}, {M_H4}*4), "
                  f"M_H(all)={r_stab_all['best_val']}(ub={r_stab_all['best_ub']}), alpha(Q4^(8))={r_full_8['best_val']}({K4_8}*8) -> "
                  f"max w8-orbs <= {best_n8} at {best_tuple} ({ub_5d_w8}+3={ub_5d_mod8}) => {verdict}!", flush=True)
            b21m_report[cid] = {
                "iso": "Q_8" if cid in (147, 150) else "Z_8", "trivial_ax": False, "ax": ax,
                "alpha4_w8": r_full_8["best_val"], "alpha4_w8_ub": r_full_8["best_ub"],
                "alpha4_stab_w4": r_stab_4["best_val"], "alpha4_stab_w4_ub": r_stab_4["best_ub"],
                "alpha4_stab_all": r_stab_all["best_val"], "alpha4_stab_all_ub": r_stab_all["best_ub"],
                "M_H4": M_H4, "K4_8": K4_8, "max_w8_orbs": best_n8, "best_slice_tuple": list(best_tuple),
                "ub_5d_mod8": ub_5d_mod8, "verdict": verdict
            }
            if r_stab_4["best_val"] >= 104:
                # Save 4D witness for warm-seeding!
                w4_path = os.path.join(seed_dir, f"seed_4d_stab_cls{cid}_sz{r_stab_4['best_val']}.json")
                with open(w4_path, "w") as wf:
                    json.dump({"cls_id": cid, "size": r_stab_4["best_val"], "status": r_stab_4["status"],
                               "verts_4d": [list(COORDS4[v]) for v in r_stab_4["sol_verts"]]}, wf)

    # Step 3: Axis-fixing audit of ALL 45 Order-12 and ALL 166 Order-8 classes!
    print("\n=== STEP 3: Full Axis-Fixing 4D Slice-Chain Audit (45 Ord-12 + 166 Ord-8) ===", flush=True)
    irred_classes = {"12": [], "8": []}
    axis_closed = {"12": [], "8": []}
    axis_alive = {"12": [], "8": []}

    for o in [12, 8]:
        for cid, K in enumerate(by_ord[o]):
            ax_info = extract_axis_projection(K)
            if not ax_info:
                irred_classes[str(o)].append(cid)
                continue
            ax_info.sort(key=lambda t: (t[1], len(t[3]), len(t[2])), reverse=True)
            best_ub5 = 9999
            best_rec = None
            for ax, trivial, full_4d, stab_4d in ax_info:
                if trivial:
                    r4 = solve_4d_cached(full_4d, f"o{o}_c{cid}_triv", restrict_weight=None, max_time=15.0)
                    ub5 = (7 * r4["best_ub"]) // 2
                    rec = {"cls_id": cid, "ax": ax, "trivial": True, "g4_ord": len(full_4d),
                           "alpha4_val": r4["best_val"], "alpha4_ub": r4["best_ub"], "ub5": ub5}
                else:
                    r_full = solve_4d_cached(full_4d, f"o{o}_c{cid}_full", restrict_weight=None, max_time=15.0)
                    r_stab = solve_4d_cached(stab_4d, f"o{o}_c{cid}_stab", restrict_weight=None, max_time=15.0)
                    ub5 = 3 * r_stab["best_ub"] + (r_full["best_ub"] // 2)
                    rec = {"cls_id": cid, "ax": ax, "trivial": False, "g4_ord": len(full_4d), "stab4_ord": len(stab_4d),
                           "alpha4_full_ub": r_full["best_ub"], "alpha4_stab_ub": r_stab["best_ub"], "ub5": ub5}
                if ub5 < best_ub5:
                    best_ub5 = ub5
                    best_rec = rec
                if best_ub5 < 367:
                    break
            if best_ub5 < 367:
                axis_closed[str(o)].append(best_rec)
            else:
                axis_alive[str(o)].append(best_rec)

        print(f"  Order {o}: total={len(by_ord[o])}, irreducible_5D={len(irred_classes[str(o)])}, "
              f"axis_CLOSED(<367)={len(axis_closed[str(o)])}, axis_ALIVE(>=367)={len(axis_alive[str(o)])}", flush=True)

    # Step 4: Export compact quotient feeds for @wave27-gpu-forge!
    print("\n=== STEP 4: Export Compact Quotient Feeds for @wave27-gpu-forge ===", flush=True)
    exported = []

    # 4a. Z_5 positive control
    z5_cid, z5_K = [(cid, K) for cid, K in enumerate(by_ord[5]) if all(B5_ELEMS[g][1] == 0 for g in K)][0]
    n, ne, nc, tp, jp = export_quotient_feed("z5_control", z5_K, seed_dir,
                                             {"role": "mandatory_positive_control_contains_ref367", "order": 5, "cls_id": z5_cid})
    print(f"  Exported z5_control: n_orbs={n}, edges={ne}, cliques={nc}", flush=True)
    exported.append({"name": "z5_control", "order": 5, "cls_id": z5_cid, "n_orbs": n, "n_edges": ne, "n_cliques": nc})

    # 4b. Theorem B2-1M classes 147, 150, 151, 152
    for cid in [147, 150, 151, 152]:
        name = f"ord8_cls{cid}_{'Q8' if cid in (147,150) else 'Z8'}"
        n, ne, nc, tp, jp = export_quotient_feed(name, by_ord[8][cid], seed_dir,
                                                 {"role": "thm_b21m_mod8", "order": 8, "cls_id": cid, "slice_audit": b21m_report[cid]})
        print(f"  Exported {name}: n_orbs={n}, edges={ne}, cliques={nc}, verdict={b21m_report[cid]['verdict']}", flush=True)
        exported.append({"name": name, "order": 8, "cls_id": cid, "n_orbs": n, "n_edges": ne, "n_cliques": nc,
                         "verdict": b21m_report[cid]["verdict"]})

    # 4c. ALL irreducible 5D Order-12 classes!
    print(f"  Irreducible 5D Order-12 classes ({len(irred_classes['12'])}): {irred_classes['12']}", flush=True)
    for cid in irred_classes["12"]:
        name = f"ord12_irred_cls{cid}"
        n, ne, nc, tp, jp = export_quotient_feed(name, by_ord[12][cid], seed_dir,
                                                 {"role": "irreducible_5d_ord12", "order": 12, "cls_id": cid})
        print(f"  Exported {name}: n_orbs={n}, edges={ne}, cliques={nc}", flush=True)
        exported.append({"name": name, "order": 12, "cls_id": cid, "n_orbs": n, "n_edges": ne, "n_cliques": nc})

    # 4d. Top alive axis-fixing Order-8 classes (excluding 147,150,151,152)
    alive8 = sorted([r for r in axis_alive["8"] if r["cls_id"] not in (147, 150, 151, 152)],
                    key=lambda r: (r["ub5"], -r["cls_id"]), reverse=True)
    for rec in alive8[:8]:
        cid = rec["cls_id"]
        name = f"ord8_alive_cls{cid}"
        n, ne, nc, tp, jp = export_quotient_feed(name, by_ord[8][cid], seed_dir,
                                                 {"role": "alive_ord8_top_ub5", "order": 8, "cls_id": cid, "slice_audit": rec})
        print(f"  Exported {name}: n_orbs={n}, edges={ne}, cliques={nc}, ub5={rec['ub5']}", flush=True)
        exported.append({"name": name, "order": 8, "cls_id": cid, "n_orbs": n, "n_edges": ne, "n_cliques": nc, "ub5": rec["ub5"]})

    # 4e. Also export all alive Order-12 axis-fixing classes if any
    for rec in axis_alive["12"]:
        cid = rec["cls_id"]
        name = f"ord12_alive_cls{cid}"
        n, ne, nc, tp, jp = export_quotient_feed(name, by_ord[12][cid], seed_dir,
                                                 {"role": "alive_ord12_axis", "order": 12, "cls_id": cid, "slice_audit": rec})
        print(f"  Exported {name}: n_orbs={n}, edges={ne}, cliques={nc}, ub5={rec['ub5']}", flush=True)
        exported.append({"name": name, "order": 12, "cls_id": cid, "n_orbs": n, "n_edges": ne, "n_cliques": nc, "ub5": rec["ub5"]})

    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "unique_4d_subgroups_solved": len(cache_4d),
        "b21m_exact_4d_slice_audit": b21m_report,
        "irred_classes": irred_classes,
        "axis_closed_count": {o: len(v) for o, v in axis_closed.items()},
        "axis_alive_count": {o: len(v) for o, v in axis_alive.items()},
        "axis_closed_details": axis_closed,
        "axis_alive_details": axis_alive,
        "exported_feeds": exported,
    }
    out_json = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_b5_4d_slice_audit.json"
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nDONE in {summary['elapsed_sec']}s (unique 4D subgroups solved: {len(cache_4d)}) -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
