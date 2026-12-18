#!/usr/bin/env python3
"""Round 2b A1 -> A2 Completion:
1) Bragg-subspace k=1,2,3 coset MWIS orthogonal to A1's emergent (0,1,3)x(2,4,5) modes.
2) Optimal torus snapping + exact CP-SAT core extraction + multi-choice/void CP-SAT completion of d6_1115_a2k1_spec.
"""
import itertools
import os
import random
import subprocess
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

from track1_groups import _nullspace_f7, _rref_f7
from solve_mwis import solve_graph
from decode_coset_and_check import decode_coset_solution
from verify_witness import save_witness, verify_points

BASE = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits"
ENGINE = os.path.join(BASE, "a2_engine")
FAST = os.path.join(BASE, "coset_fast")
RES = os.path.join(BASE, "results")
CLOUD_PATH = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/runs/d6_1115_a2k1_spec_best_cloud.txt"


def part1_bragg_cosets():
    print("\n=== Round 2b Part 1: Bragg-Subspace Cosets Orthog to A1 Modes ===")
    # k1=[0,0,1,0,6,3], k2=[3,1,0,1,0,0], k3=[3,1,6,1,1,4] (note k3 = k2 - k1 mod 7, rank=2)
    P_base = [[0, 0, 1, 0, 6, 3], [3, 1, 0, 1, 0, 0]]
    ns = _nullspace_f7(P_base, 6)  # 4 basis vectors
    print(f"Nullspace dim={len(ns)}: {ns}")

    def is_indep_L(G_rows):
        k = len(G_rows)
        for coeffs in itertools.product(range(7), repeat=k):
            if all(c == 0 for c in coeffs):
                continue
            v = [sum(coeffs[r] * G_rows[r][j] for r in range(k)) % 7 for j in range(6)]
            if all(x in (0, 1, 6) for x in v):
                return False
        return True

    def make_P_from_G(G_rows):
        # L^\perp = nullspace of G_rows
        P_rows = _nullspace_f7(G_rows, 6)
        return [x for row in P_rows for x in row]

    # 1A) Test ALL independent k=1 lines in Null(k1, k2, k3) (sample / screen up to 400 lines by low phi2 / mixed {1,2,3})
    k1_cands = []
    seen_canon = set()
    for coeffs in itertools.product(range(7), repeat=4):
        if all(c == 0 for c in coeffs):
            continue
        # normalize first nonzero coeff to 1
        fnz = next(c for c in coeffs if c != 0)
        if fnz != 1:
            continue
        v = [sum(coeffs[r] * ns[r][j] for r in range(4)) % 7 for j in range(6)]
        if is_indep_L([v]):
            # canonicalize up to D_7 wr S_6 equivalence (sorted min(x, 7-x) after scaling to max count or 1)
            # Wait: check all multiples 1..6 for min sorted abs tuple just to dedup!
            best_c = None
            for m in range(1, 7):
                t = tuple(sorted(min((m * x) % 7, 7 - ((m * x) % 7)) for x in v))
                if best_c is None or t < best_c:
                    best_c = t
            if best_c not in seen_canon:
                seen_canon.add(best_c)
                k1_cands.append((best_c, v))
    print(f"Distinct D7wrS6-classes of k=1 inside Null(k1,k2,k3): {len(k1_cands)}")
    # Prioritize full-support mixed {1,2,3} vectors (all coords nonzero, contains 1, 2, 3)
    k1_cands.sort(key=lambda item: (item[0].count(0), -len(set(item[0]) - {0}), item[0]))
    best_k1_m = 0
    for idx, (canon, v) in enumerate(k1_cands[:12]):
        P_flat = make_P_from_G([v])
        pfile = os.path.join(RES, f"r2b_k1_{idx}.P")
        gfile = os.path.join(RES, f"r2b_k1_{idx}.a2gr")
        rfile = os.path.join(RES, f"r2b_k1_{idx}.reps")
        open(pfile, "w").write(" ".join(str(x) for x in P_flat) + "\n")
        gp = subprocess.run([ENGINE, "coset_graph", "6", "1", pfile, gfile, "10"], capture_output=True, text=True, check=True)
        deg = [kv.split("=")[1] for kv in gp.stdout.split() if kv.startswith("deg_sp=")][0]
        ip = subprocess.run([FAST, "solve_a2gr", gfile, "4000", str(4100 + idx), rfile, "10"], capture_output=True, text=True, check=True)
        wt = int([kv.split("=")[1] for kv in ip.stdout.split() if kv.startswith("best_wt=")][0])
        print(f"  [Bragg k=1 #{idx:2d}] v={v} canon={list(canon)} deg={deg} -> M={wt} ({wt//7} cosets)")
        os.remove(gfile)
        if wt > best_k1_m:
            best_k1_m = wt
            if wt >= 1092:
                sol = [int(x) for x in open(rfile).read().split()]
                decode_coset_solution(6, 1, P_flat, sol, os.path.join(RES, f"decoded_r2b_k1_M{wt}"), meta={"v": v})

    # 1B) Test k=2 sublattices inside Null(k1, k2, k3):
    # Specifically test the explicit coupled (0,1,3)x(2,4,5) sublattice L0=<[1,2,0,2,0,0],[0,0,5,0,1,1]> + random pairs from k1_cands!
    k2_cands = [
        ("coupled_013x245", [[1, 2, 0, 2, 0, 0], [0, 0, 5, 0, 1, 1]]),
    ]
    # Also test pairs orthogonal to k1,k2 + one additional A1 mode ([0,0,1,0,3,1], [1,1,0,4,0,0], [1,4,0,6,0,0], [0,0,3,0,6,6])!
    extra_modes = [[0, 0, 1, 0, 3, 1], [1, 1, 0, 4, 0, 0], [1, 4, 0, 6, 0, 0], [0, 0, 3, 0, 6, 6]]
    for ei, em in enumerate(extra_modes):
        # Nullspace of P_base + [em] has dim 3 -> test 2D subspaces inside it
        ns3 = _nullspace_f7(P_base + [em], 6)
        if len(ns3) == 3:
            for a in range(3):
                for b in range(a + 1, 3):
                    G2 = [ns3[a], ns3[b]]
                    if is_indep_L(G2):
                        k2_cands.append((f"extra{ei}_{a}{b}", G2))
    # Add random independent pairs from ns
    rng = random.Random(77)
    all_v = [v for _, v in k1_cands]
    trials = 0
    while len(k2_cands) < 16 and trials < 2000 and len(all_v) >= 2:
        trials += 1
        u, w = rng.sample(all_v, 2)
        if is_indep_L([u, w]):
            k2_cands.append((f"rand_{trials}", [u, w]))

    best_k2_m = 0
    for idx, (tag, G2) in enumerate(k2_cands):
        P_flat = make_P_from_G(G2)
        pfile = os.path.join(RES, f"r2b_k2_{idx}.P")
        gfile = os.path.join(RES, f"r2b_k2_{idx}.a2gr")
        open(pfile, "w").write(" ".join(str(x) for x in P_flat) + "\n")
        gp = subprocess.run([ENGINE, "coset_graph", "6", "2", pfile, gfile, "10"], capture_output=True, text=True, check=True)
        deg = [kv.split("=")[1] for kv in gp.stdout.split() if kv.startswith("deg_sp=")][0]
        res = solve_graph(gfile, time_limit=10.0, workers=10, verbose=False)
        wt = res["obj"]
        print(f"  [Bragg k=2 {tag:16s}] deg={deg} -> M={wt} ({wt//49} cosets, ub={res['bound']}, {res['status']})")
        os.remove(gfile)
        if wt > best_k2_m:
            best_k2_m = wt
            if wt >= 1078:
                decode_coset_solution(6, 2, P_flat, res["selected_reps"], os.path.join(RES, f"decoded_r2b_k2_M{wt}"), meta={"G": G2})

    # 1C) Check k=3 sublattices inside Null(k1, k2, k3) (dim=4 -> hyperplanes of dim=3 inside dim=4!)
    k3_valid = 0
    best_k3_m = 0
    for c4 in itertools.product(range(7), repeat=4):
        if all(x == 0 for x in c4):
            continue
        fnz = next(x for x in c4 if x != 0)
        if fnz != 1:
            continue
        # Hyperplane in ns coordinates: sum c4[i]*alpha[i] == 0
        # Map back to 6D: P_extra row? Actually G3 = nullspace of [k1, k2, extra_mode_in_ns]
        # Build G3 directly as 3 combinations of ns orthogonal to c4:
        ns_coeffs = _nullspace_f7([list(c4)], 4)
        G3 = [[sum(row[i] * ns[i][j] for i in range(4)) % 7 for j in range(6)] for row in ns_coeffs]
        if is_indep_L(G3):
            k3_valid += 1
            P_flat = make_P_from_G(G3)
            pfile = os.path.join(RES, f"r2b_k3_{k3_valid}.P")
            gfile = os.path.join(RES, f"r2b_k3_{k3_valid}.a2gr")
            open(pfile, "w").write(" ".join(str(x) for x in P_flat) + "\n")
            subprocess.run([ENGINE, "coset_graph", "6", "3", pfile, gfile, "10"], capture_output=True, text=True, check=True)
            res = solve_graph(gfile, time_limit=5.0, workers=10, verbose=False)
            wt = res["obj"]
            if wt > best_k3_m:
                best_k3_m = wt
                print(f"  [Bragg k=3 #{k3_valid}] NEW BEST M={wt} ({wt//343} cosets, ub={res['bound']})")
            os.remove(gfile)
            if k3_valid >= 10:
                break
    print(f"Bragg k=3 valid tested: {k3_valid}, best M={best_k3_m}")
    print(f"Part 1 Summary: k=1 best={best_k1_m}, k=2 best={best_k2_m}, k=3 best={best_k3_m}")


def part2_snap_and_cpsat():
    print("\n=== Round 2b Part 2: Optimal Snapping + Exact CP-SAT Completion of d6_1115_a2k1_spec ===")
    pts_f = np.loadtxt(CLOUD_PATH)
    n_pts, d = pts_f.shape
    assert n_pts == 1115 and d == 6
    pow7 = np.array([7**i for i in range(d)], dtype=np.int32)
    N = 7**d
    deltas = np.array(list(itertools.product((0, 1, 6), repeat=d)), dtype=np.int32)
    # Remove (0,0,0,0,0,0) for open neighbors
    nz_deltas = deltas[np.any(deltas != 0, axis=1)]

    # Fast shift search using presence grid of size 117,649!
    rng = np.random.default_rng(2026)
    best_score = (10**9, 10**9)  # (edges + dups, edges)
    best_sh = None
    best_ints = None
    t0 = time.time()
    for t in range(1500):
        sh = np.zeros(6) if t == 0 else rng.uniform(0.0, 7.0, size=6)
        snapped = np.mod(np.round(pts_f + sh).astype(np.int32), 7)
        idxs = snapped @ pow7
        uniq_idxs, counts = np.unique(idxs, return_counts=True)
        dups = int(n_pts - len(uniq_idxs))
        if dups > 30:
            continue
        present = np.zeros(N, dtype=np.uint8)
        present[uniq_idxs] = 1
        # Count edges via neighbor offsets on uniq_idxs
        u_pts = snapped[np.unique(idxs, return_index=True)[1]]
        nbr_pts = (u_pts[:, None, :] + nz_deltas[None, :, :]) % 7
        nbr_idxs = nbr_pts @ pow7
        edges = int(present[nbr_idxs].sum()) // 2
        sc = (edges + dups, edges, dups)
        if sc < best_score:
            best_score = sc
            best_sh = sh
            best_ints = u_pts
            best_uniq = uniq_idxs
            if t > 0:
                print(f"  [Snap t={t:4d}] uniq={len(uniq_idxs)} dups={dups} edges={edges}")
    print(f"Best snap in {time.time()-t0:.2f}s: uniq={len(best_uniq)}, dups={best_score[2]}, edges={best_score[1]}")

    # Build exact conflict graph among best_uniq vertices and extract EXACT MAXIMUM conflict-free core S_core via CP-SAT!
    nu_s = len(best_uniq)
    pos_map = np.full(N, -1, dtype=np.int32)
    pos_map[best_uniq] = np.arange(nu_s, dtype=np.int32)
    nbr_pts = (best_ints[:, None, :] + nz_deltas[None, :, :]) % 7
    nbr_idxs = nbr_pts @ pow7
    m_core = cp_model.CpModel()
    xc = [m_core.NewBoolVar(f"c_{i}") for i in range(nu_s)]
    edge_pairs = []
    for i in range(nu_s):
        hit = pos_map[nbr_idxs[i]]
        for j in hit[hit > i]:
            m_core.AddBoolOr([xc[i].Not(), xc[int(j)].Not()])
            edge_pairs.append((i, int(j)))
    m_core.Maximize(sum(xc))
    s_core_solver = cp_model.CpSolver()
    s_core_solver.parameters.num_search_workers = 10
    s_core_solver.parameters.max_time_in_seconds = 10.0
    st = s_core_solver.Solve(m_core)
    core_indices = [i for i in range(nu_s) if s_core_solver.Value(xc[i]) == 1]
    core_v = set(int(best_uniq[i]) for i in core_indices)
    peeled_v = [int(best_uniq[i]) for i in range(nu_s) if s_core_solver.Value(xc[i]) == 0]
    print(f"Exact max conflict-free core S_core: |S_core|={len(core_v)} (peeled {len(peeled_v)} verts, status={s_core_solver.StatusName(st)})")

    # Verify S_core has 0 edges
    core_pts = [list(map(int, best_ints[i])) for i in core_indices]
    _, n_core, e_core = verify_points(core_pts, 6)
    assert e_core == 0

    # Step 2B: Multi-strategy Exact CP-SAT completion on S_core!
    # Strategy A: Check pure unblocked void of S_core (should be small or empty? Check!)
    closed_deltas = deltas
    all_pts_arr = np.array(core_pts, dtype=np.int32)
    blocked = np.zeros(N, dtype=np.int32)
    for u in core_v:
        pt = np.array([(u // pow7[k]) % 7 for k in range(6)], dtype=np.int32)
        zs = ((pt[None, :] + closed_deltas) % 7) @ pow7
        blocked[zs] += 1
    void_U = np.where(blocked == 0)[0]
    print(f"Pure unblocked void of S_core: |void_U|={len(void_U)}")

    best_total = len(core_v)
    best_final_set = set(core_v)

    if len(void_U) > 0:
        # Pack max IS in void_U!
        u_arr = np.array([[(v // pow7[k]) % 7 for k in range(6)] for v in void_U], dtype=np.int32)
        umap = np.full(N, -1, dtype=np.int32)
        umap[void_U] = np.arange(len(void_U), dtype=np.int32)
        mv = cp_model.CpModel()
        xv = [mv.NewBoolVar(f"v_{i}") for i in range(len(void_U))]
        for i in range(len(void_U)):
            h = umap[((u_arr[i][None, :] + nz_deltas) % 7) @ pow7]
            for j in h[h > i]:
                mv.AddBoolOr([xv[i].Not(), xv[int(j)].Not()])
        mv.Maximize(sum(xv))
        sv = cp_model.CpSolver()
        sv.parameters.num_search_workers = 10
        sv.parameters.max_time_in_seconds = 10.0
        sv.Solve(mv)
        added = [int(void_U[i]) for i in range(len(void_U)) if sv.Value(xv[i]) == 1]
        print(f"  Void fill added +{len(added)} -> M={len(core_v)+len(added)}")
        if len(core_v) + len(added) > best_total:
            best_total = len(core_v) + len(added)
            best_final_set = core_v | set(added)
            for v in added:
                pt = np.array([(v // pow7[k]) % 7 for k in range(6)], dtype=np.int32)
                blocked[((pt[None, :] + closed_deltas) % 7) @ pow7] += 1

    # Strategy B: Targeted CP-SAT around peeled_v!
    # Unfreeze the ~180..260 vertices of S_core closest to peeled_v + ALL local multi-snaps + unblocked voids!
    cur_set = set(best_final_set)
    rng_py = random.Random(99)
    for rnd in range(20):
        cur_list = list(cur_set)
        if rnd < 8 and peeled_v:
            # Center around a peeled conflict vertex!
            pv = peeled_v[rnd % len(peeled_v)]
            cpt = [(pv // int(pow7[k])) % 7 for k in range(6)]
            k_unf = 220 + 15 * (rnd % 4)
            scored = []
            for u in cur_list:
                d2 = sum(min(abs((u // int(pow7[k])) % 7 - cpt[k]), 7 - abs((u // int(pow7[k])) % 7 - cpt[k])) ** 2 for k in range(6))
                scored.append((d2, u))
            scored.sort()
            unfrozen = [u for _, u in scored[:k_unf]]
        elif rnd % 2 == 0:
            # Random 1-slice or 2-slice on ax=5 (free axis!) or random axis
            ax = 5 if rnd % 4 == 0 else rng_py.randrange(6)
            s0 = rng_py.randrange(7)
            unfrozen = [u for u in cur_list if ((u // int(pow7[ax])) % 7) == s0]
            if len(unfrozen) > 280:
                unfrozen = rng_py.sample(unfrozen, 280)
        else:
            unfrozen = rng_py.sample(cur_list, 220)

        unfrozen_set = set(unfrozen)
        for u in unfrozen:
            pt = np.array([(u // pow7[k]) % 7 for k in range(6)], dtype=np.int32)
            blocked[((pt[None, :] + closed_deltas) % 7) @ pow7] -= 1

        U = np.where(blocked == 0)[0]
        nu = len(U)
        if nu > 4500:
            # Too big for 5s CP-SAT; restore & skip
            for u in unfrozen:
                pt = np.array([(u // pow7[k]) % 7 for k in range(6)], dtype=np.int32)
                blocked[((pt[None, :] + closed_deltas) % 7) @ pow7] += 1
            continue

        u_arr = np.array([[(v // pow7[k]) % 7 for k in range(6)] for v in U], dtype=np.int32)
        umap = np.full(N, -1, dtype=np.int32)
        umap[U] = np.arange(nu, dtype=np.int32)
        mc = cp_model.CpModel()
        x = [mc.NewBoolVar(f"x_{i}") for i in range(nu)]
        e_sub = 0
        for i in range(nu):
            h = umap[((u_arr[i][None, :] + nz_deltas) % 7) @ pow7]
            for j in h[h > i]:
                mc.AddBoolOr([x[i].Not(), x[int(j)].Not()])
                e_sub += 1
        mc.Maximize(sum(x))
        for i, v in enumerate(U):
            mc.AddHint(x[i], 1 if int(v) in unfrozen_set else 0)
        sc = cp_model.CpSolver()
        sc.parameters.num_search_workers = 10
        sc.parameters.max_time_in_seconds = 5.0
        st_c = sc.Solve(mc)
        accepted = False
        if st_c in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            new_sub = [int(U[i]) for i in range(nu) if sc.Value(x[i]) == 1]
            if len(new_sub) >= len(unfrozen):
                for v in new_sub:
                    pt = np.array([(v // pow7[k]) % 7 for k in range(6)], dtype=np.int32)
                    blocked[((pt[None, :] + closed_deltas) % 7) @ pow7] += 1
                cur_set = (cur_set - unfrozen_set) | set(new_sub)
                accepted = True
                if len(cur_set) > best_total:
                    best_total = len(cur_set)
                    best_final_set = set(cur_set)
                    print(f"  [Snap-LNS rnd={rnd:2d} IMPROVED!] unf={len(unfrozen)}->{len(new_sub)} |U|={nu} e={e_sub} {sc.StatusName(st_c)} => M={best_total}")
                else:
                    print(f"  [Snap-LNS rnd={rnd:2d}] unf={len(unfrozen)}->{len(new_sub)} |U|={nu} e={e_sub} {sc.StatusName(st_c)} M={best_total}")
        if not accepted:
            for u in unfrozen:
                pt = np.array([(u // pow7[k]) % 7 for k in range(6)], dtype=np.int32)
                blocked[((pt[None, :] + closed_deltas) % 7) @ pow7] += 1

    final_pts = [[(v // int(pow7[k])) % 7 for k in range(6)] for v in sorted(best_final_set)]
    txt_p, _ = save_witness(
        final_pts, 6, os.path.join(RES, f"decoded_r2b_a1snap_M{best_total}"),
        meta={"source": CLOUD_PATH, "snap_uniq": len(best_uniq), "snap_edges": best_score[1], "core": len(core_v)},
    )
    print(f"Part 2 Final Verified Witness: d=6 M={best_total} edges=0 -> {txt_p}")


if __name__ == "__main__":
    part1_bragg_cosets()
    part2_snap_and_cpsat()
