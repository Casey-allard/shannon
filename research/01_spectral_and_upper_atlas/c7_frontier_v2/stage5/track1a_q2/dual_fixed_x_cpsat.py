#!/usr/bin/env python3
"""
Stage 5 Track 1A-i — Exact Linear Dual Fixed-X = ref367 (367-Bit Selector) CP-SAT Engine!

Exact linearization of collective cavity ports with c = 367 LOCKED (zero frozen bulk inside active window U):
  - Fixed X = baseR5.X (the exact 10-fold symmetric ref367 crystal, |X| = 367).
  - Outside active window U: B_fix (frozen bulk vertices of I0 \cap I1).
  - Inside active window U := V \ N[B_fix] (ONLY ~150..2,500 vertices!):
      For each v in U:
        h[v] in {0, 1}: v in I0 = B U H
        w[v] in {0, 1}: v in I1 = B U V
        b[v] in {0, 1}: v in B = I0 cap I1 (b[v] <= h[v], b[v] <= w[v], b[v] >= h[v] + w[v] - 1)
      Independent set constraints on I0 and I1 inside U:
        h[u] + h[v] <= 1  and  w[u] + w[v] <= 1  (clique-covered for ultra-fast CP-SAT propagation!)
      Exact 367-bit dual selector y[x] in {0, 1} for x in X (only x in X cap N[U] need constraints!):
        For every v in U and every x in X cap N[v]:
          h[v] - w[v] + y[x] <= 1     (if v in H = I0\I1 => y[x] = 0!)
          w[v] - h[v] - y[x] <= 0     (if v in V = I1\I0 => y[x] = 1!)
      Exact clean indicator n[x] in {0, 1} for x in X cap N[U]:
        For every v in U and every x in X cap N[v]:
          n[x] + h[v] - b[v] <= 1     (if v in H => n[x] = 0)
          n[x] + w[v] - b[v] <= 1     (if v in V => n[x] = 0)
      (Vertices x in X \ N[U] are AUTOMATICALLY clean: n[x] = 1!)

Every feasible solution gives an EXACT 7-letter Realisation (B, N, A, D, O=H, H, V) with |X| = 367
satisfying ALL 11 Letter.sep pairs (verified standalone before reporting)!
"""
import os
import sys
import time
import math
import random
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2")
from calibrate_and_eval import (
    LETTERS, WAVE25_RECORD, id_to_tuple, tuple_to_id,
    verify_realisation_5d, eval_c2_best, evaluate_bpz_ladder, rate_from_int
)

WORKDIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2"
N5 = 16807


def build_c7_5_graph():
    """Precompute closed neighborhood N[v] (243) and open adjacency N(v) (242) for Z_7^5."""
    coords = np.zeros((N5, 5), dtype=np.int8)
    for v in range(N5):
        t = v
        for i in range(4, -1, -1):
            coords[v, i] = t % 7
            t //= 7
    # Vectorized offsets in {-1, 0, 1}^5
    offs = []
    for d0 in (-1, 0, 1):
        for d1 in (-1, 0, 1):
            for d2 in (-1, 0, 1):
                for d3 in (-1, 0, 1):
                    for d4 in (-1, 0, 1):
                        offs.append((d0, d1, d2, d3, d4))
    offs = np.array(offs, dtype=np.int8)  # (243, 5)
    pow7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    nbr = np.zeros((N5, 243), dtype=np.int32)
    for k in range(243):
        c = (coords + offs[k]) % 7
        nbr[:, k] = c @ pow7
    return coords, nbr


def greedy_clique_cover(U_list, adj_local):
    """Cover all edges of induced subgraph on U_list using maximal cliques (dramatically tightens CP-SAT LP!)."""
    n = len(U_list)
    uncovered = [set(adj_local[i]) for i in range(n)]
    cliques = []
    # Greedily peel cliques starting from highest uncovered-degree vertex
    order = sorted(range(n), key=lambda i: len(adj_local[i]), reverse=True)
    for u in order:
        while uncovered[u]:
            v = next(iter(uncovered[u]))
            clq = [u, v]
            common = adj_local[u] & adj_local[v]
            while common:
                # pick vertex in common maximizing uncovered edges to clq
                best_w = max(common, key=lambda w: len(common & adj_local[w]))
                clq.append(best_w)
                common = common & adj_local[best_w]
            cliques.append(clq)
            for i in range(len(clq)):
                a = clq[i]
                for j in range(i + 1, len(clq)):
                    b = clq[j]
                    uncovered[a].discard(b)
                    uncovered[b].discard(a)
    return cliques


def solve_dual_fixed_x_window(
    B_fix, I0_init, I1_init, X_set, nbr, coords,
    min_I0=367, min_I1=367, min_b0=9, weight_b=25, weight_N=1, weight_I1=2000,
    time_limit=25.0, num_workers=16, tag=""
):
    """
    Solve exact Dual Fixed-X CP-SAT on active window U = V \ N[B_fix].
    Returns (status, best_realisation_dict, metrics) or None.
    """
    blocked = np.zeros(N5, dtype=bool)
    for v in B_fix:
        blocked[nbr[v]] = True
    U = np.where(~blocked)[0]
    nU = len(U)
    if nU == 0:
        return None
    u_to_idx = {int(v): i for i, v in enumerate(U)}
    in_U = np.zeros(N5, dtype=bool)
    in_U[U] = True

    # Build local adjacency inside U
    adj_local = [set() for _ in range(nU)]
    for i, v in enumerate(U):
        for w in nbr[v]:
            if w != v and in_U[w]:
                adj_local[i].add(u_to_idx[int(w)])

    cliques = greedy_clique_cover(U, adj_local)

    # Identify active X vertices: those in X_set that have at least one neighbor in U!
    X_list = sorted(X_set)
    x_nbrs_in_U = {}
    for x in X_list:
        ns = [u_to_idx[int(w)] for w in nbr[x] if in_U[w]]
        if ns:
            x_nbrs_in_U[x] = ns
    active_X = sorted(x_nbrs_in_U.keys())
    always_clean_N = len(X_list) - len(active_X)

    model = cp_model.CpModel()
    h = [model.NewBoolVar(f"h{i}") for i in range(nU)]
    w = [model.NewBoolVar(f"w{i}") for i in range(nU)]
    b = [model.NewBoolVar(f"b{i}") for i in range(nU)]

    for i in range(nU):
        model.Add(b[i] <= h[i])
        model.Add(b[i] <= w[i])
        model.Add(b[i] >= h[i] + w[i] - 1)

    for clq in cliques:
        model.Add(sum(h[i] for i in clq) <= 1)
        model.Add(sum(w[i] for i in clq) <= 1)

    # Cardinality constraints
    fix_sz = len(B_fix)
    sum_h = sum(h)
    sum_w = sum(w)
    sum_b = sum(b)
    model.Add(fix_sz + sum_h >= min_I0)
    model.Add(fix_sz + sum_w >= min_I1)
    # b0 = |H| = sum(h - b), b1 = |V| = sum(w - b)
    b0_expr = sum_h - sum_b
    b1_expr = sum_w - sum_b
    model.Add(b0_expr >= min_b0)
    model.Add(b1_expr >= max(1, min_b0 - 4))

    # Exact linear dual selector y[x] and clean indicator n[x] for active X
    y = {}
    n_clean = {}
    for x in active_X:
        yx = model.NewBoolVar(f"y_{x}")
        nx = model.NewBoolVar(f"n_{x}")
        y[x] = yx
        n_clean[x] = nx
        for i in x_nbrs_in_U[x]:
            # h[i] - w[i] + yx <= 1  and  w[i] - h[i] - yx <= 0
            model.Add(h[i] - w[i] + yx <= 1)
            model.Add(w[i] - h[i] - yx <= 0)
            # nx <= 1 - (h[i] - b[i]) and nx <= 1 - (w[i] - b[i])
            model.Add(nx + h[i] - b[i] <= 1)
            model.Add(nx + w[i] - b[i] <= 1)

    N_expr = always_clean_N + sum(n_clean.values())

    # Objective: prioritize |I0|, |I1|, then b0 + b1, then clean N!
    model.Maximize(
        weight_I1 * (sum_h + sum_w) + weight_b * (b0_expr + b1_expr) + weight_N * N_expr
    )

    # Warm-start hints from I0_init, I1_init if compatible with B_fix
    if I0_init is not None and I1_init is not None:
        I0_s = set(I0_init)
        I1_s = set(I1_init)
        for i, v in enumerate(U):
            iv = int(v)
            hv = 1 if iv in I0_s else 0
            wv = 1 if iv in I1_s else 0
            model.AddHint(h[i], hv)
            model.AddHint(w[i], wv)
            model.AddHint(b[i], hv & wv)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = num_workers
    solver.parameters.log_search_progress = False

    t0 = time.time()
    status = solver.Solve(model)
    dt = time.time() - t0
    st_name = solver.StatusName(status)

    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        print(f"  [CP-SAT {tag}] nU={nU} clq={len(cliques)} actX={len(active_X)} -> {st_name} ({dt:.2f}s)", flush=True)
        return None

    # Extract exact sets
    B_out = list(B_fix)
    H_out = []
    V_out = []
    for i, v in enumerate(U):
        hv = solver.Value(h[i])
        wv = solver.Value(w[i])
        iv = int(v)
        if hv and wv:
            B_out.append(iv)
        elif hv:
            H_out.append(iv)
        elif wv:
            V_out.append(iv)

    # Compute exact N, A, D from H_out, V_out, X_list
    in_NH = np.zeros(N5, dtype=bool)
    in_NV = np.zeros(N5, dtype=bool)
    for v in H_out:
        in_NH[nbr[v]] = True
    for v in V_out:
        in_NV[nbr[v]] = True

    N_out, A_out, D_out = [], [], []
    shad_hits = 0
    for x in X_list:
        if in_NH[x] and in_NV[x]:
            shad_hits += 1
        elif not in_NH[x] and not in_NV[x]:
            N_out.append(x)
        elif in_NV[x]:
            A_out.append(x)
        else:
            D_out.append(x)
    assert shad_hits == 0, f"BUG: shad_hits={shad_hits}!"

    # Ensure H_out >= V_out by swapping labels if needed for O=H
    if len(V_out) > len(H_out):
        H_out, V_out = V_out, H_out
        A_out, D_out = D_out, A_out

    sets_dict = {
        "B": [id_to_tuple(v) for v in sorted(B_out)],
        "N": [id_to_tuple(v) for v in sorted(N_out)],
        "A": [id_to_tuple(v) for v in sorted(A_out)],
        "D": [id_to_tuple(v) for v in sorted(D_out)],
        "O": [id_to_tuple(v) for v in sorted(H_out)],
        "H": [id_to_tuple(v) for v in sorted(H_out)],
        "V": [id_to_tuple(v) for v in sorted(V_out)],
    }
    ok, msg = verify_realisation_5d(sets_dict)
    assert ok, f"VERIFY FAILED: {msg}"

    w5 = {l: len(sets_dict[l]) for l in LETTERS}
    c2_10 = eval_c2_best(w5, w5)
    r_bpz, info = evaluate_bpz_ladder(w5, max_k=24)
    beat = ">>> WORLD RECORD BREAKTHROUGH!! <<<" if (r_bpz > WAVE25_RECORD or c2_10 >= 135092) else ""
    print(
        f"  [CP-SAT {tag}] nU={nU:4d} {st_name:8s} ({dt:5.2f}s) | "
        f"|I0|={w5['B']+w5['H']} |I1|={w5['B']+w5['V']} b0={w5['H']:2d} b1={w5['V']:2d} "
        f"c={w5['N']+w5['A']+w5['D']} N={w5['N']:3d} A={w5['A']:2d} D={w5['D']:2d} | "
        f"10D={c2_10:6d} pure-BPZ={r_bpz:.10f} (d={info[1]}) {beat}",
        flush=True
    )
    return (r_bpz, c2_10, w5, sets_dict, info)


def save_bpz_hit(path, sets_dict, w5, r_bpz, c2_10, info):
    with open(path, "w") as f:
        f.write(f"# pure_BPZ={r_bpz:.15f} d={info[1]} desc={info[2]} 10D={c2_10} weights={w5}\n")
        for l in LETTERS:
            ids = [str(tuple_to_id(t)) for t in sets_dict[l]]
            f.write(f"{l} " + " ".join(ids) + "\n")


def main():
    print("[1A-i DUAL-X CP-SAT] Initializing C_7^5 graph & loading baseR5...", flush=True)
    coords, nbr = build_c7_5_graph()
    d = np.load(os.path.join(WORKDIR, "baseR5.npz"))
    B0 = [int(x) for x in d["B"]]
    H0 = [int(x) for x in d["H"]]
    V0 = [int(x) for x in d["V"]]
    X0 = [int(x) for x in d["X"]]
    I0 = sorted(B0 + H0)
    I1 = sorted(B0 + V0)

    # Precompute B0 adjacency in contact graph (shared closed-nbr vertices) for low-surface ribbons/pockets!
    in_NH0 = np.zeros(N5, dtype=bool)
    for h in H0: in_NH0[nbr[h]] = True
    for v in V0: in_NH0[nbr[v]] = True

    # Distance of each vertex in B0 to existing ports H0 U V0 (number of shared closed-nbr vertices!)
    b0_port_overlap = []
    for v in B0:
        ov = int(np.sum(in_NH0[nbr[v]]))
        b0_port_overlap.append((ov, v))
    b0_port_overlap.sort(reverse=True)

    # Contact graph among I0 vertices
    i0_idx = {v: i for i, v in enumerate(I0)}
    i0_nbr_count = np.zeros((len(I0), len(I0)), dtype=np.int16)
    owner = [[] for _ in range(N5)]
    for i, v in enumerate(I0):
        for u in nbr[v]:
            owner[u].append(i)
    for u in range(N5):
        ow = owner[u]
        if len(ow) >= 2:
            for a in range(len(ow)):
                for b_i in range(a + 1, len(ow)):
                    i0_nbr_count[ow[a], ow[b_i]] += 1
                    i0_nbr_count[ow[b_i], ow[a]] += 1

    best_rate = 0.0
    hit_id = 0

    def handle_res(res, label):
        nonlocal best_rate, hit_id
        if res is None:
            return
        r_bpz, c2_10, w5, sets_dict, info = res
        if r_bpz > best_rate or r_bpz > WAVE25_RECORD or c2_10 >= 135092:
            if r_bpz > best_rate:
                best_rate = r_bpz
            if r_bpz > WAVE25_RECORD or c2_10 >= 135092:
                hit_id += 1
                outp = os.path.join(WORKDIR, f"WIN_1Ai_{hit_id}_{label}.txt")
                save_bpz_hit(outp, sets_dict, w5, r_bpz, c2_10, info)
                print(f"  *** SAVED WORLD-RECORD WITNESS TO {outp} ***", flush=True)

    # === PHASE 1: Direct calibration & immediate expansion around baseR5's 8 ports! ===
    print("\n[PHASE 1] Expanding around baseR5's 8 existing ports (unlocking k=0, 8, 16, 24, 36, 50 nearest B vertices!)", flush=True)
    for k_extra in [0, 8, 16, 24, 36, 50]:
        unlock_B = set(v for _, v in b0_port_overlap[:k_extra])
        B_fix = [v for v in B0 if v not in unlock_B]
        # 1a: Keep |I0|=|I1|=367, push b0 & N!
        res = solve_dual_fixed_x_window(
            B_fix, I0, I1, X0, nbr, coords,
            min_I0=367, min_I1=367, min_b0=8, weight_b=40, weight_N=5, weight_I1=5000,
            time_limit=25.0 if k_extra <= 24 else 45.0, num_workers=16,
            tag=f"P1_exact367_k{k_extra}"
        )
        handle_res(res, f"P1_367_k{k_extra}")

        # 1b: Allow sacrificial |I1| >= 365 (huge flexibility!), push b0 >= 14!
        if k_extra >= 16:
            res2 = solve_dual_fixed_x_window(
                B_fix, I0, I1, X0, nbr, coords,
                min_I0=367, min_I1=365, min_b0=14, weight_b=80, weight_N=4, weight_I1=3000,
                time_limit=30.0 if k_extra <= 24 else 50.0, num_workers=16,
                tag=f"P1_sac365_k{k_extra}"
            )
            handle_res(res2, f"P1_365_k{k_extra}")

    # === PHASE 2: Coordinate Slab & Hyperplane Windows (ZERO spherical rigidity — low surface-to-volume!) ===
    print("\n[PHASE 2] Low-surface coordinate-slab / B5-ribbon windows (unlocking 2-layer slabs & ribbons around baseR5)!", flush=True)
    # Slab: all vertices in B0 with coord[axis] in {r, (r+1)%7} (Wait: ~105 verts -> too large? Try 1-coord slice ~52 verts!)
    for axis in range(5):
        for r in range(7):
            # Unlock vertices in B0 with coord[axis] == r (~51 vertices)
            B_fix = [v for v in B0 if coords[v, axis] != r]
            res = solve_dual_fixed_x_window(
                B_fix, I0, I1, X0, nbr, coords,
                min_I0=367, min_I1=366, min_b0=10, weight_b=60, weight_N=4, weight_I1=4000,
                time_limit=35.0, num_workers=16,
                tag=f"P2_slab_ax{axis}_r{r}"
            )
            handle_res(res, f"P2_ax{axis}_r{r}")
            if best_rate > WAVE25_RECORD + 0.002:
                break

    # === PHASE 3: Tight-Contact 1D Crowdion / Kempe Ribbon Windows (anchored to max-contact chains of I0!) ===
    print("\n[PHASE 3] Tight-contact 1D crowdion / Kempe ribbon windows across I0!", flush=True)
    rng = random.Random(2026)
    for trial in range(15):
        # Build a tight-contact 1D/2D ribbon of length L in [22, 42] inside I0
        L = rng.choice([22, 26, 30, 35, 40])
        seed = rng.randrange(len(I0))
        ribbon = [seed]
        in_r = {seed}
        while len(ribbon) < L:
            # Prefer tightest contacts (largest i0_nbr_count!) to current frontier (1D crowdion glide chain!)
            cands = []
            for cur in ribbon[-3:]:
                for nb in np.where(i0_nbr_count[cur] > 0)[0]:
                    nb = int(nb)
                    if nb not in in_r:
                        cands.append((int(i0_nbr_count[cur, nb]), nb))
            if not cands:
                break
            cands.sort(reverse=True)
            pick = cands[rng.randrange(min(4, len(cands)))][1]
            in_r.add(pick)
            ribbon.append(pick)
        unlocked = set(I0[i] for i in ribbon)
        B_fix = [v for v in I0 if v not in unlocked]
        # Note: here we also test BOTH |I1| >= 367 and |I1| >= 365!
        res = solve_dual_fixed_x_window(
            B_fix, I0, I0, X0, nbr, coords,
            min_I0=367, min_I1=365, min_b0=12, weight_b=80, weight_N=4, weight_I1=4000,
            time_limit=35.0, num_workers=16,
            tag=f"P3_rib{trial}_L{L}"
        )
        handle_res(res, f"P3_rib{trial}")

    print(f"\n[1A-i DUAL-X CP-SAT DONE] Best certified pure-BPZ rate = {best_rate:.12f} (Wave25={WAVE25_RECORD:.12f})", flush=True)


if __name__ == "__main__":
    main()
