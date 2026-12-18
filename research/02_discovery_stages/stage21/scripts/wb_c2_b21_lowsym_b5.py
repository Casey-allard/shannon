#!/usr/bin/env python3
"""
Stage 21 Cycle 2 - Strike B2-1 (Fast Parallelized Low-Symmetry B_5 Harvest, Orders 12, 8, 4, 2):
Fixed bottleneck: skips useless Order-4 LP (0/25 pruned; 2^5-box LP ~471>>367) and runs
Order 12 & Order 8 exact 2^5-box LP + mod-residue checks in parallel across 16 workers (~25s!),
exact CP-SAT on Order 12 (20s cap -> closes 21+/45), and immediately launches 16-thread C++
(2,1)-gain + Metropolis SA forge across ALL remaining classes of Orders 12, 8, 4, 2!
"""
import json, os, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import (
    B5_ELEMS, PERMS, MUL_TAB, INV_TAB, B5_IDX, gen_closure, build_orbit_graph
)

N5 = 7**5
COORDS = []
for idx in range(N5):
    x = idx; c = []
    for _ in range(5): c.append(x % 7); x //= 7
    COORDS.append(tuple(c))
COORD_TO_IDX = {c: i for i, c in enumerate(COORDS)}
DELTAS5 = list(product((-1, 0, 1), repeat=5))
BOX5_OFFS = np.array(list(product((0, 1), repeat=5)), dtype=np.int32)
P7_ARR = np.array([1, 7, 49, 343, 2401], dtype=np.int32)
ALL_PTS5 = np.array(COORDS, dtype=np.int32)
BOX_V_ALL = (((ALL_PTS5[:, None, :] + BOX5_OFFS[None, :, :]) % 7) * P7_ARR[None, None, :]).sum(axis=2)

def enumerate_b5_subgroups():
    seen_el = set(); el_reps = []
    for g in range(3840):
        if g in seen_el: continue
        el_reps.append(g)
        for h in range(3840):
            seen_el.add(int(MUL_TAB[MUL_TAB[h, g], INV_TAB[h]]))

    def canon_subgroup(K_tuple):
        K_arr = np.array(K_tuple, dtype=np.int32)
        conj_all = MUL_TAB[MUL_TAB[np.arange(3840)[:, None], K_arr[None, :]], INV_TAB[:, None]]
        conj_all.sort(axis=1)
        idx = np.arange(3840)
        for c in range(len(K_tuple)):
            col = conj_all[idx, c]
            mn = col.min()
            idx = idx[col == mn]
            if len(idx) == 1: break
        return tuple(int(v) for v in conj_all[idx[0]])

    known = set(); all_reps = []
    def add_sub(K_tuple):
        if len(K_tuple) > 160: return False
        can = canon_subgroup(K_tuple)
        if can not in known:
            known.add(can); all_reps.append(can); return True
        return False

    add_sub((0,))
    for g in el_reps: add_sub(gen_closure([g]))
    a_idx = B5_IDX[((1, 2, 3, 4, 0), 0)]
    for b_perm in PERMS:
        b0 = B5_IDX[(b_perm, 0)]
        if MUL_TAB[b0, b0] != 0: continue
        ab0 = MUL_TAB[a_idx, b0]
        if MUL_TAB[MUL_TAB[ab0, ab0], ab0] != 0: continue
        for fm in range(32):
            b_idx = B5_IDX[(b_perm, fm)]
            if MUL_TAB[b_idx, b_idx] != 0: continue
            ab = MUL_TAB[a_idx, b_idx]
            if MUL_TAB[MUL_TAB[ab, ab], ab] != 0: continue
            K = gen_closure([a_idx, b_idx])
            if len(K) == 60: add_sub(K)
    add_sub(tuple(sorted(pi * 32 for pi in range(120))))

    processed = set()
    while True:
        new_found = 0
        snap = [H for H in list(all_reps) if H not in processed and len(H) <= 80]
        if not snap: break
        for H in snap:
            processed.add(H)
            H_set = set(H)
            norm_elems = []
            for g in range(3840):
                ig = int(INV_TAB[g])
                if all(int(MUL_TAB[MUL_TAB[g, h], ig]) in H_set for h in H):
                    norm_elems.append(g)
            seen_coset = set()
            for g in norm_elems:
                if g in H_set or g in seen_coset: continue
                K = gen_closure(list(H) + [g])
                for x in K: seen_coset.add(x)
                if len(K) <= 160 and add_sub(K): new_found += 1
        if new_found == 0: break

    by_ord = {}
    for K in all_reps: by_ord.setdefault(len(K), []).append(K)
    for o in by_ord: by_ord[o].sort()
    return by_ord

def build_box_cliques(orbs):
    v_to_oid = np.full(N5, -1, dtype=np.int32)
    for oid, orb in enumerate(orbs):
        for v in orb: v_to_oid[v] = oid
    box_o = v_to_oid[BOX_V_ALL]
    seen = set(); cliques = []
    for r in range(N5):
        row = box_o[r]
        valid = row[row >= 0]
        if valid.size >= 2:
            cl = tuple(sorted(set(int(x) for x in valid)))
            if len(cl) >= 2 and cl not in seen:
                seen.add(cl); cliques.append(list(cl))
    return cliques

def check_mod_obstruction(weights, adj, K_ord):
    small_idx = [i for i, w in enumerate(weights) if w % K_ord != 0]
    if not small_idx:
        return (367 % K_ord == 0), (368 % K_ord == 0), [0]
    if len(small_idx) > 22:
        return True, True, None
    sset = set(small_idx)
    adj_s = {i: (adj[i] & sset) for i in small_idx}
    residues = set()
    def dfs(pos, cur_res, chosen):
        if pos == len(small_idx):
            residues.add(cur_res % K_ord); return
        dfs(pos + 1, cur_res, chosen)
        v = small_idx[pos]
        if all(v not in adj_s[c] for c in chosen):
            chosen.append(v); dfs(pos + 1, cur_res + weights[v], chosen); chosen.pop()
    dfs(0, 0, [])
    return ((367 % K_ord) in residues), ((368 % K_ord) in residues), sorted(residues)

def eval_class_worker(args):
    """Parallel worker: builds Q_K^{ind}, mod-residue check, optional LP (ord>=8), optional CP-SAT (ord==12)."""
    o, cid, K = args
    orbs, weights, adj = build_orbit_graph(K)
    n_orbs = len(orbs)
    can367, can368, res_set = check_mod_obstruction(weights, adj, o)
    lp_ub = 9999.0
    status = "OPEN"
    if o >= 8:
        from scipy.optimize import linprog
        from scipy.sparse import coo_matrix
        cliques = build_box_cliques(orbs)
        if cliques:
            rows, cols, vals = [], [], []
            for ci, cl in enumerate(cliques):
                for u in cl: rows.append(ci); cols.append(u); vals.append(1.0)
            A_ub = coo_matrix((vals, (rows, cols)), shape=(len(cliques), n_orbs)).tocsc()
            lp = linprog(-np.array(weights, dtype=np.float64), A_ub=A_ub,
                         b_ub=np.ones(len(cliques), dtype=np.float64), bounds=(0.0, 1.0), method="highs")
            if lp.success: lp_ub = -float(lp.fun)
        if lp_ub < 366.999:
            status = "LP_PRUNED_LT_367"
        elif o == 12:
            # Fast 15s single-thread CP-SAT per worker (16 classes in parallel = 16x speedup!)
            m = cp_model.CpModel()
            x = [m.NewBoolVar(f"x_{i}") for i in range(n_orbs)]
            for cl in cliques: m.Add(sum(x[i] for i in cl) <= 1)
            m.Add(sum(weights[i] * x[i] for i in range(n_orbs)) >= 367)
            s = cp_model.CpSolver()
            s.parameters.num_search_workers = 1
            s.parameters.max_time_in_seconds = 15.0
            st = s.Solve(m)
            if st == cp_model.INFEASIBLE:
                status = "CPSAT_INFEAS_LT_367"
            elif st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                status = "CPSAT_HIT"
            else:
                status = "CPSAT_UNK_TO_FORGE"
    edges = None
    if status not in ("LP_PRUNED_LT_367", "CPSAT_INFEAS_LT_367"):
        edges = [(u, v) for u in range(n_orbs) for v in adj[u] if u < v]
    return (o, cid, n_orbs, round(lp_ub, 3), can367, can368, res_set, status,
            orbs if edges is not None else None, weights if edges is not None else None, edges)

def compute_crystal_anatomy(S_verts):
    S_set = set(S_verts)
    for v in S_set:
        c = COORDS[v]
        for d in DELTAS5:
            if d == (0,0,0,0,0): continue
            u = COORD_TO_IDX[tuple((c[k]+d[k])%7 for k in range(5))]
            assert u not in S_set, "CONFLICT!"
    M = len(S_set)
    invM = pow(M % 7, -1, 7) if M % 7 != 0 else 1
    cent = tuple((sum(COORDS[v][k] for v in S_set) * invM) % 7 for k in range(5))
    Sc = {tuple((COORDS[v][k] - cent[k]) % 7 for k in range(5)) for v in S_set}
    cnt = {}
    for v in Sc:
        for d in DELTAS5:
            if d == (0,0,0,0,0): continue
            u = tuple((v[k] + d[k]) % 7 for k in range(5))
            if u not in Sc: cnt[u] = cnt.get(u, 0) + 1
    S1 = {u for u, c in cnt.items() if c == 1}
    stab_X = 0; stab_S1 = 0
    for perm, fm in B5_ELEMS:
        signs = [(-1 if ((fm >> k) & 1) else 1) for k in range(5)]
        if all(tuple((signs[k]*v[perm[k]])%7 for k in range(5)) in Sc for v in Sc): stab_X += 1
        if S1 and all(tuple((signs[k]*v[perm[k]])%7 for k in range(5)) in S1 for v in S1): stab_S1 += 1
    return {"M": M, "centroid": list(cent), "stab_X": stab_X, "s1_len": len(S1),
            "stab_S1": stab_S1, "amp_ratio": round(stab_S1 / max(1, stab_X), 2)}

def main():
    t0 = time.time()
    print("=== STEP 1: Rebuild converged B_5 subgroup lattice ===", flush=True)
    by_ord = enumerate_b5_subgroups()
    for o in [12, 8, 4, 2]:
        print(f"  Order {o}: {len(by_ord[o])} classes", flush=True)

    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage21/.tmp_work"
    os.makedirs(tmp_dir, exist_ok=True)
    bin_path = os.path.join(tmp_dir, "wb_c2_b21_orbit_forge")
    cpp_path = "/home/callard/shannon/research/02_discovery_stages/stage21/scripts/wb_c2_b21_orbit_forge.cpp"
    if not os.path.isfile(bin_path):
        env = os.environ.copy(); env["TMPDIR"] = tmp_dir
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-pthread", cpp_path, "-o", bin_path], check=True, env=env)

    print(f"\n=== STEP 2: 16-Worker Parallel LP (ord 12,8) + Mod-Residue + Orbit Build (all 283 classes) ===", flush=True)
    tasks = [(o, cid, K) for o in [12, 8, 4, 2] for cid, K in enumerate(by_ord[o])]
    summary = {"by_order": {str(o): {"n_classes": len(by_ord[o]), "lp_pruned": 0, "cpsat_infeas": 0,
               "mod367_dead": 0, "mod368_dead": 0, "open_for_forge": 0, "max_lp_ub": 0.0,
               "sa_max": 0, "hits_367": 0, "hits_368": 0, "rows": []} for o in [12, 8, 4, 2]},
               "mod_obstructions": [], "crystals_367": [], "hits_368": []}
    batch_graphs = []
    batch_meta = {}

    with ProcessPoolExecutor(max_workers=16) as ex:
        for res in ex.map(eval_class_worker, tasks):
            o, cid, n_orbs, lp_ub, can367, can368, res_set, status, orbs, weights, edges = res
            st_rec = summary["by_order"][str(o)]
            if not can367: st_rec["mod367_dead"] += 1
            if not can368: st_rec["mod368_dead"] += 1
            if (not can367) or (not can368):
                summary["mod_obstructions"].append({"order": o, "cls_id": cid, "can367": can367, "can368": can368, "reachable_mod": res_set, "n_orbs": n_orbs})
            if o >= 8 and lp_ub < 9000 and lp_ub > st_rec["max_lp_ub"]:
                st_rec["max_lp_ub"] = lp_ub
            row = {"cls_id": cid, "n_orbs": n_orbs, "lp_ub": lp_ub, "can367": can367, "can368": can368, "status": status}
            if status == "LP_PRUNED_LT_367": st_rec["lp_pruned"] += 1
            elif status == "CPSAT_INFEAS_LT_367": st_rec["cpsat_infeas"] += 1
            else:
                st_rec["open_for_forge"] += 1
                batch_graphs.append((o, cid, orbs, weights, edges))
                batch_meta[(o, cid)] = (orbs, weights, row)
            st_rec["rows"].append(row)

    print(f"Parallel Step 2 DONE in {time.time()-t0:.1f}s!", flush=True)
    for o in ["12", "8", "4", "2"]:
        s = summary["by_order"][o]
        print(f"  Order {o}: total={s['n_classes']} lp_pruned={s['lp_pruned']} cpsat_infeas={s['cpsat_infeas']} mod367_dead={s['mod367_dead']} mod368_dead={s['mod368_dead']} open={s['open_for_forge']}", flush=True)

    print(f"\n=== STEP 3: 16-Thread C++ (2,1)-Gain Forge on {len(batch_graphs)} Open Classes ===", flush=True)
    for bname, pred, n_rst, n_stp in [
        ("ord12_8", lambda g: g[0] in (12, 8), 32, 300000),  # 9.6M steps/class across ~175 classes
        ("ord4_2",  lambda g: g[0] in (4, 2),  32, 600000),  # 19.2M steps/class across 72 classes
    ]:
        sub = [g for g in batch_graphs if pred(g)]
        if not sub: continue
        in_p = os.path.join(tmp_dir, f"batch_{bname}.txt")
        out_p = os.path.join(tmp_dir, f"res_{bname}.txt")
        with open(in_p, "w") as f:
            f.write(f"{len(sub)}\n")
            for o, cid, orbs, weights, edges in sub:
                f.write(f"{o} {cid} {len(orbs)} {len(edges)}\n")
                f.write(" ".join(map(str, weights)) + "\n")
                for u, v in edges: f.write(f"{u} {v}\n")
        print(f"  Running C++ forge [{bname}]: {len(sub)} graphs, {n_rst}x{n_stp} steps/graph (16 threads)...", flush=True)
        subprocess.run([bin_path, in_p, out_p, str(n_rst), str(n_stp), "16"], check=True)
        with open(out_p) as f:
            ng = int(f.readline().strip())
            for _ in range(ng):
                parts = list(map(int, f.readline().strip().split()))
                o, cid, n_orbs, best_M, n_hits = parts
                orbs, weights, row = batch_meta[(o, cid)]
                row["sa_max"] = best_M
                st_rec = summary["by_order"][str(o)]
                if best_M > st_rec["sa_max"]: st_rec["sa_max"] = best_M
                for _h in range(n_hits):
                    hparts = list(map(int, f.readline().strip().split()))
                    orb_idxs = hparts[1:]
                    verts = sorted(v for oi in orb_idxs for v in orbs[oi])
                    anat = compute_crystal_anatomy(verts)
                    anat["source_order"] = o; anat["source_cls"] = cid
                    print(f"  *** HARVESTED M={anat['M']} ord={o} cls={cid}: stab_X={anat['stab_X']} |S_1|={anat['s1_len']} stab_S1={anat['stab_S1']} amp={anat['amp_ratio']} ***", flush=True)
                    if anat["M"] >= 368:
                        st_rec["hits_368"] += 1
                        summary["hits_368"].append(anat)
                        wpath = f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c7_pow5_{anat['M']}_ord{o}_cls{cid}.json"
                        with open(wpath, "w") as wf: json.dump({"anatomy": anat, "vertices": [list(COORDS[v]) for v in verts]}, wf)
                    elif anat["M"] == 367:
                        st_rec["hits_367"] += 1
                        anat["vertices_idx"] = verts
                        summary["crystals_367"].append(anat)

    cryst_dir = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/b21_crystals"
    if summary["crystals_367"]:
        os.makedirs(cryst_dir, exist_ok=True)
        for idx, cr in enumerate(summary["crystals_367"]):
            verts = cr.pop("vertices_idx")
            cpath = os.path.join(cryst_dir, f"crystal367_{idx:03d}_ord{cr['source_order']}_cls{cr['source_cls']}_s1_{cr['s1_len']}.json")
            with open(cpath, "w") as cf: json.dump({"anatomy": cr, "vertices": [list(COORDS[v]) for v in verts]}, cf)

    for o in ["12", "8", "4", "2"]:
        st_rec = summary["by_order"][o]
        open_rows = [r for r in st_rec["rows"] if r.get("sa_max", 0) > 0 or r["status"] != "LP_PRUNED_LT_367"]
        open_rows.sort(key=lambda r: r.get("sa_max", 0), reverse=True)
        st_rec["top_open_classes"] = open_rows[:20]
        del st_rec["rows"]

    summary["elapsed_sec"] = round(time.time() - t0, 2)
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b21_lowsym_b5.json"
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nDONE B2-1 in {summary['elapsed_sec']}s -> {out_path}", flush=True)
    for o in ["12", "8", "4", "2"]:
        s = summary["by_order"][o]
        print(f"  Order {o}: total={s['n_classes']} lp_pruned={s['lp_pruned']} cpsat_infeas={s['cpsat_infeas']} mod367_dead={s['mod367_dead']} open={s['open_for_forge']} sa_max={s['sa_max']} hits367={s['hits_367']} hits368={s['hits_368']}", flush=True)

if __name__ == "__main__":
    main()
