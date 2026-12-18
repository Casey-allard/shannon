#!/usr/bin/env python3
"""
Cycle 4 Strike B1-Gold:
  Coupled Global 1-Slice (x_a = r_a, |U|~510, ZERO truncation) + 2x3 Torus Tube +
  Port/D-Anchored Fiber-Column EXACT CP-SAT with **EXACT N-indicator variables**
  on the 3 Stage-20 non-baseR5 high-port goldmine seeds (NEVER before attacked with
  coupled 5-slice exact CP-SAT!):
    1. witness_c2_baseR5X_self_b6.json  : h=6, w6=[361, 339, 10, 18, 6, 6] (|S|=740)
       -> Target: N >= 345 (abs_S3b BREAK!), N >= 343 w/ Vec4 BREAK, OR h >= 7, N >= 335 BREAK!
    2. witness_c2_nonbaseR5_orb0_b5_r0.json : h=5, w6=[362, 342, 5, 20, 5, 5] (|S|=739, theta_r5=3.259488!)
       -> Target: trim D: 20 -> 9 => N >= 353 (abs_S3b BREAK!), OR h >= 6, N >= 345 BREAK!
    3. witness_c2_nonbaseR5_orb0_b5_r1.json : h=5, w6=[362, 342, 5, 20, 5, 5] (|S|=739)

  Evaluates every improvement under BOTH exact s2a, exact pure abstract S3b+C2, AND
  exact 16,807-translation Wave26 Vec4 (`audit_suite.project_h6_wave26_vec4_lower_bound`)!
"""
import itertools, json, os, sys, time
import multiprocessing as mp
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from c5_c7_5_Q_gradient_lns import (
    MODS, STRIDES, POW7, N_TOT, BITS6, OFFS6,
    exact_Q, verify_c5_c7_5, build_cliques_fast,
)
from audit_suite import (
    project_h6_s2a_concrete_lower_bound,
    project_h6_wave26_vec4_lower_bound,
)

CERTIFIED_THETA_C7_LOWER = 3.258840066218353

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
STAGE20_DIR = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
N5 = 7 ** 5
N6 = N_TOT
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)


def ids_of(coords):
    return (coords.astype(np.int64) * STRIDES[None, :]).sum(axis=1)


def ids5_of(coords5):
    return (coords5.astype(np.int64) * POW7[None, :]).sum(axis=1)


def to_coords_batch(uids):
    u = np.asarray(uids, dtype=np.int64)
    out = np.empty((len(u), 6), dtype=np.int8)
    rem = u.copy()
    for c in range(6):
        out[:, c] = (rem // STRIDES[c]).astype(np.int8)
        rem %= STRIDES[c]
    return out


def load_stage20_h6_as_c5(path):
    """Load Stage-20 witness JSON (top-level keys B,N,A,D,H,V) into verified C_5 x C_7^5."""
    d = json.load(open(path))
    at = {k: np.array(d[k], dtype=np.int8) for k in ("B", "N", "A", "D", "H", "V")}
    # Try both A/D orientations (canonical: A sep H -> S2 = N u A, S3 = D; alt: S2 = N u D, S3 = A)
    for s2_k, s3_k in [("A", "D"), ("D", "A")]:
        S2 = np.vstack([at["N"], at[s2_k]]) if len(at[s2_k]) > 0 else at["N"]
        S3 = at[s3_k]
        pts = []
        for t, arr in [(0, at["B"]), (1, at["H"]), (2, S2), (3, S3), (4, at["V"])]:
            for row in arr:
                pts.append([t] + row.tolist())
        if verify_c5_c7_5(pts):
            return pts
    raise ValueError(f"Could not embed {path} into C_5 x C_7^5!")


def best_translation_vec4(atoms):
    """Compute exact best-shift Vec4 over ALL 16,807 translations in C_7^5 via 5D FFT (<0.02s)."""
    nbN = np.zeros(N5, dtype=np.bool_)
    for row in atoms["N"]:
        r = np.array(row, dtype=np.int8)
        nbN[ids5_of((r[None, :] + OFFS5) % 7)] = True
    nbAD = np.zeros(N5, dtype=np.bool_)
    for row in atoms["A"] + atoms["D"]:
        r = np.array(row, dtype=np.int8)
        nbAD[ids5_of((r[None, :] + OFFS5) % 7)] = True

    sig = (nbN.astype(np.int8) * 2 + nbAD.astype(np.int8)).reshape((7, 7, 7, 7, 7))
    # Find translation maximizing avoid_B = count(x in B + t : sig(x) < 2) via FFT!
    avoid_grid = (sig < 2).astype(np.float64)
    B_grid = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    for row in atoms["B"]:
        B_grid[tuple(row)] = 1.0
    ov = np.rint(np.fft.ifftn(np.fft.fftn(avoid_grid) * np.conj(np.fft.fftn(B_grid))).real).astype(np.int64)
    best_t = np.array(np.unravel_index(int(np.argmax(ov)), (7, 7, 7, 7, 7)), dtype=np.int8)
    best_avoid_B = int(ov.max())

    # Compute exact Vec4 for each letter at best_t
    v5 = {}
    for k in ("B", "N", "A", "D", "H", "V"):
        cnt = [0, 0, 0, 0]
        for row in atoms[k]:
            sh = tuple(int((row[j] + best_t[j]) % 7) for j in range(5))
            cnt[int(sig[sh])] += 1
        v5[k] = tuple(cnt)
    v5["O"] = (0, 0, 0, 0)
    return v5, best_avoid_B


def eval_c5_full(S_arr, run_vec4=False):
    slices = [S_arr[S_arr[:, 0] == t, 1:] for t in range(5)]
    cnts = [len(s) for s in slices]
    _, u = exact_Q(cnts)
    B = slices[u]
    H = slices[(u + 1) % 5]
    S2 = slices[(u + 2) % 5]
    S3 = slices[(u + 3) % 5]
    V = slices[(u + 4) % 5]
    I3 = np.vstack([S2, S3]) if (len(S2) > 0 and len(S3) > 0) else (
        S2 if len(S2) > 0 else (S3 if len(S3) > 0 else np.zeros((0, 5), dtype=np.int8))
    )
    nbH = np.zeros(N5, dtype=np.bool_)
    for row in H:
        nbH[ids5_of((row[None, :] + OFFS5) % 7)] = True
    nbV = np.zeros(N5, dtype=np.bool_)
    for row in V:
        nbV[ids5_of((row[None, :] + OFFS5) % 7)] = True
    i3_ids = ids5_of(I3) if len(I3) else np.zeros(0, dtype=np.int64)
    hits = int(np.count_nonzero(nbH[i3_ids] & nbV[i3_ids]))
    assert hits == 0, f"hits={hits}"
    N_mask = (~nbH[i3_ids]) & (~nbV[i3_ids])
    A_mask = (~nbH[i3_ids]) & nbV[i3_ids]
    D_mask = nbH[i3_ids] & (~nbV[i3_ids])
    w6 = [len(B), int(N_mask.sum()), int(A_mask.sum()), int(D_mask.sum()), len(H), len(V)]
    atoms = {
        "B": B.tolist(), "N": I3[N_mask].tolist(), "A": I3[A_mask].tolist(),
        "D": I3[D_mask].tolist(), "H": H.tolist(), "V": V.tolist(),
    }
    s2a_res = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
    r_s2a = float(s2a_res["best_rate"])
    r_s3b = r_s2a
    r_w26 = r_s2a
    avoid_B = 0
    brk = bool(s2a_res["breaks_certified_Theta_C7_record"])
    if r_s2a >= 3.2580 or run_vec4:
        w_dict = {"B": w6[0], "N": w6[1], "A": w6[2], "D": w6[3], "O": 0, "H": w6[4], "V": w6[5]}
        v5 = None
        if run_vec4 or r_s2a >= 3.25845:
            v5, avoid_B = best_translation_vec4(atoms)
        w26 = project_h6_wave26_vec4_lower_bound(w_dict, v5, d_base=5, max_chain_k=9)
        r_s3b = float(w26["pure_abstract_S3b_C2_rate"])
        r_w26 = float(w26["wave26_vec4_rate"])
        if bool(w26["STOP_COND_breaks_Theta_C7_record"]) or max(r_s3b, r_w26) > CERTIFIED_THETA_C7_LOWER:
            brk = True
    return w6, r_s2a, r_s3b, r_w26, avoid_B, brk, atoms


def worker_gold(args):
    wid, label, strategy, init_pts, t_budget, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    S_arr = np.array(init_pts, dtype=np.int8)
    blk = np.zeros(N6, dtype=np.int16)
    blk_s1 = np.zeros(N5, dtype=np.int16)
    blk_s4 = np.zeros(N5, dtype=np.int16)
    c5_cnt = np.zeros(5, dtype=np.int32)

    def add_one(row):
        nb = (row[None, :] + OFFS6) % MODS[None, :]
        blk[ids_of(nb)] += 1
        t = int(row[0])
        c5_cnt[t] += 1
        if t == 1:
            blk_s1[ids5_of((row[1:][None, :] + OFFS5) % 7)] += 1
        elif t == 4:
            blk_s4[ids5_of((row[1:][None, :] + OFFS5) % 7)] += 1

    def rem_one_fast(row):
        nb = (row[None, :] + OFFS6) % MODS[None, :]
        nb_ids = ids_of(nb)
        blk[nb_ids] -= 1
        t = int(row[0])
        c5_cnt[t] -= 1
        if t == 1:
            blk_s1[ids5_of((row[1:][None, :] + OFFS5) % 7)] -= 1
        elif t == 4:
            blk_s4[ids5_of((row[1:][None, :] + OFFS5) % 7)] -= 1
        return nb_ids[blk[nb_ids] == 0]

    for row in S_arr:
        add_one(row)

    w6_0, rs2_0, rs3_0, rw26_0, av_0, brk_0, at_0 = eval_c5_full(S_arr, run_vec4=True)
    best_rate = max(rs2_0, rs3_0, rw26_0)
    best_s2a, best_s3b, best_w26, best_av = rs2_0, rs3_0, rw26_0, av_0
    best_w6 = list(w6_0)
    best_atoms = at_0
    best_pts = S_arr.tolist()
    best_brk = brk_0
    init_h = min(w6_0[4], w6_0[5])

    print(
        f"  [W{wid:02d} {label:13s} {strategy:10s}] init w6={w6_0} |S|={len(S_arr)} "
        f"s2a={rs2_0:.7f} s3b={rs3_0:.7f} w26={rw26_0:.7f} avB={av_0}",
        flush=True,
    )

    pen = np.zeros(N6, dtype=np.int16)
    iters = 0
    opt_cnt = 0
    phase = "melt" if strategy == "melt_climb" else "main"
    phase_steps = 0
    best_N_seen = w6_0[1]
    best_h_at_367 = init_h
    max_S_seen = len(S_arr)

    while time.time() - t0 < t_budget:
        iters += 1
        phase_steps += 1
        M_tot = len(S_arr)
        cur_M = min(int(c5_cnt[0] + c5_cnt[1]), int(c5_cnt[0] + c5_cnt[4]), int(c5_cnt[2] + c5_cnt[3]))
        cur_h = min(int(c5_cnt[1]), int(c5_cnt[4]))

        if strategy == "melt_climb":
            if phase == "melt" and (M_tot >= 743 or phase_steps >= 22):
                phase = "polarize"
                phase_steps = 0
            elif phase == "polarize" and phase_steps >= 35:
                phase = "melt"
                phase_steps = 0

        # Cavity selection:
        # 42% Global 1-Slice x_a = r_a (|U| ~ 510, ZERO truncation!)
        # 26% 2x3 Torus Tube
        # 32% Port/Boundary-Anchored Fiber Column Ball (focused on H, V, A, D!)
        rm = rng.random()
        if rm < 0.42:
            ax = int(rng.integers(1, 6))
            val = int(rng.integers(0, 7))
            dropped_idx = np.flatnonzero(S_arr[:, ax] == val)
        elif rm < 0.68:
            a, b = rng.choice([1, 2, 3, 4, 5], size=2, replace=False)
            v, w = int(rng.integers(0, 7)), int(rng.integers(0, 7))
            ma = (S_arr[:, a] == v) | (S_arr[:, a] == (v + 1) % 7)
            mb = (S_arr[:, b] == w) | (S_arr[:, b] == (w + 1) % 7) | (S_arr[:, b] == (w + 2) % 7)
            dropped_idx = np.flatnonzero(ma & mb)
        else:
            # Anchor specifically on H, V, OR A/D boundary vertices!
            if rng.random() < 0.72:
                # Pick either a port vertex (slice 1 or 4) OR an A/D vertex (slice 2/3 hit by H or V!)
                s23_idx = np.flatnonzero((S_arr[:, 0] == 2) | (S_arr[:, 0] == 3))
                ad_idx = [i for i in s23_idx if blk_s1[int(ids5_of(S_arr[i:i+1, 1:])[0])] > 0 or blk_s4[int(ids5_of(S_arr[i:i+1, 1:])[0])] > 0]
                p_idx = np.flatnonzero((S_arr[:, 0] == 1) | (S_arr[:, 0] == 4)).tolist()
                pool_c = ad_idx + p_idx
                center = S_arr[int(rng.choice(pool_c))] if pool_c else S_arr[int(rng.integers(0, M_tot))]
            else:
                center = S_arr[int(rng.integers(0, M_tot))]
            diff = np.abs(S_arr.astype(np.int16) - center[None, :].astype(np.int16))
            dist = np.minimum(diff, MODS[None, :] - diff)
            sc = dist[:, 1:].sum(axis=1) * 5 + dist[:, 1:].max(axis=1) * 3 + rng.random(M_tot) * 0.5
            kd = int(rng.integers(75, 118))
            dropped_idx = np.argpartition(sc, min(kd, M_tot - 1))[:min(kd, M_tot - 1)]

        if len(dropped_idx) < 12:
            continue

        drop_mask = np.zeros(M_tot, dtype=np.bool_)
        drop_mask[dropped_idx] = True
        dropped_coords = S_arr[dropped_idx]
        kept_coords = S_arr[~drop_mask]
        k_drop = len(dropped_coords)

        freed_chunks = []
        for row in dropped_coords:
            z = rem_one_fast(row)
            if len(z) > 0:
                freed_chunks.append(z)
        kept_cnts = c5_cnt.copy()
        U = np.concatenate(freed_chunks) if freed_chunks else np.zeros(0, dtype=np.int64)

        if len(U) > 760:
            drop_ids = set(int(z) for z in ids_of(dropped_coords))
            uc_all = to_coords_batch(U)
            is_port = (uc_all[:, 0] == 1) | (uc_all[:, 0] == 4)
            must_keep = np.array([int(u) for i, u in enumerate(U) if (int(u) in drop_ids) or is_port[i]], dtype=np.int64)
            must_set = set(int(z) for z in must_keep)
            extras = np.array([int(u) for u in U if int(u) not in must_set], dtype=np.int64)
            keep_n = max(10, 760 - len(must_keep))
            if len(extras) > keep_n:
                extras = rng.choice(extras, size=keep_n, replace=False)
            U = np.concatenate([must_keep, extras])

        m = len(U)
        if m <= k_drop:
            for row in dropped_coords:
                add_one(row)
            continue

        u_coords = to_coords_batch(U)
        uniq_clq = build_cliques_fast(u_coords)

        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in uniq_clq:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        u_by_slice = [[] for _ in range(5)]
        for i in range(m):
            u_by_slice[int(u_coords[i, 0])].append(x[i])
        s_vars = []
        for t in range(5):
            lo = int(kept_cnts[t])
            sv = model.NewIntVar(lo, lo + len(u_by_slice[t]), f"s{t}")
            model.Add(sv == lo + sum(u_by_slice[t]))
            s_vars.append(sv)

        S_tot_v = model.NewIntVar(0, 1000, "Stot")
        model.Add(S_tot_v == s_vars[0] + s_vars[1] + s_vars[2] + s_vars[3] + s_vars[4])
        M_min_v = model.NewIntVar(0, 500, "Mmin")
        model.Add(M_min_v <= s_vars[0] + s_vars[1])
        model.Add(M_min_v <= s_vars[0] + s_vars[4])
        model.Add(M_min_v <= s_vars[2] + s_vars[3])
        h_min = model.NewIntVar(0, 200, "h_min")
        model.Add(h_min <= s_vars[1])
        model.Add(h_min <= s_vars[4])

        # EXACT N-count inside CP-SAT!
        # 1) Kept I_3 vertices that are currently unblocked by kept H,V may get blocked by NEW H,V in U!
        # 2) New I_3 candidates in U that are unblocked by kept H,V may get blocked by NEW H,V in U!
        port_u_idx = [i for i in range(m) if int(u_coords[i, 0]) in (1, 4)]
        port_u_c5 = u_coords[port_u_idx, 1:] if port_u_idx else np.zeros((0, 5), dtype=np.int8)

        # Build exact N indicators for U's I_3 candidates (unblocked by kept H,V)
        exact_N_terms = []
        # Part A: New I_3 candidates in U
        s23_u_idx = [i for i in range(m) if int(u_coords[i, 0]) in (2, 3)]
        if s23_u_idx:
            s23_c5 = u_coords[s23_u_idx, 1:]
            s23_ids5 = ids5_of(s23_c5)
            # Precompute adjacency matrix to port_u_c5
            if len(port_u_idx) > 0:
                dp = np.abs(s23_c5[:, None, :].astype(np.int16) - port_u_c5[None, :, :].astype(np.int16))
                dp = np.minimum(dp, 7 - dp)
                hit_p = (dp.max(axis=2) <= 1)
            else:
                hit_p = np.zeros((len(s23_u_idx), 0), dtype=np.bool_)
            for loc_i, i in enumerate(s23_u_idx):
                v5 = int(s23_ids5[loc_i])
                if blk_s1[v5] > 0 or blk_s4[v5] > 0:
                    continue
                nbr_p = [port_u_idx[j] for j in np.flatnonzero(hit_p[loc_i])]
                if not nbr_p:
                    exact_N_terms.append(x[i])
                else:
                    zi = model.NewBoolVar(f"zn{i}")
                    model.Add(zi <= x[i])
                    for pj in nbr_p:
                        model.Add(zi + x[pj] <= 1)
                    exact_N_terms.append(zi)

        # Part B: KEPT I_3 vertices that are unblocked by kept H,V — track if NEW port_u_idx hits them!
        if len(port_u_idx) > 0:
            kept_s23 = kept_coords[(kept_coords[:, 0] == 2) | (kept_coords[:, 0] == 3), 1:]
            if len(kept_s23) > 0:
                k23_ids5 = ids5_of(kept_s23)
                unblk_mask = (blk_s1[k23_ids5] == 0) & (blk_s4[k23_ids5] == 0)
                k23_clean = kept_s23[unblk_mask]
                if len(k23_clean) > 0:
                    dk = np.abs(k23_clean[:, None, :].astype(np.int16) - port_u_c5[None, :, :].astype(np.int16))
                    dk = np.minimum(dk, 7 - dk)
                    khit = (dk.max(axis=2) <= 1)
                    any_hit = np.flatnonzero(khit.any(axis=1))
                    # Only vertices reachable by >=1 candidate port need a boolean var!
                    for ki in any_hit:
                        nbr_p = [port_u_idx[j] for j in np.flatnonzero(khit[ki])]
                        zk = model.NewBoolVar(f"zk{ki}")
                        for pj in nbr_p:
                            model.Add(zk + x[pj] <= 1)
                        exact_N_terms.append(zk)

        drop_id_set = set(int(z) for z in ids_of(dropped_coords))
        tie_terms = [
            ((0 if int(U[i]) in drop_id_set else 5) - (1 if int(pen[int(U[i])]) > 20 else 0)) * x[i]
            for i in range(m)
        ]

        if strategy == "exact_N":
            # Lock M_min == 367 and h_min >= init_h, strictly maximize EXACT |N| (plus bonus for h_min > init_h)!
            model.Add(M_min_v >= 367)
            model.Add(h_min >= init_h)
            model.Maximize(h_min * 60000 + sum(exact_N_terms) * 5000 + S_tot_v * 2000 + sum(tie_terms))
        elif strategy == "exact_h":
            # Lock M_min == 367, maximize h_min AND exact |N|!
            model.Add(M_min_v >= 367)
            model.Add(h_min >= cur_h)
            model.Maximize(h_min * 80000 + sum(exact_N_terms) * 2500 + S_tot_v * 5000 + sum(tie_terms))
        elif strategy == "h_and_N_soft":
            # Allow h to trade slightly or jump up with M_min == 367!
            # Remember #48: (h=5, N>=353), (h=6, N>=345), (h=7, N>=335), (h=8, N>=324)!
            # Linearized breakthrough score: 10 * h + N (slope ~ -9..10 N per +1 h!!)
            model.Add(M_min_v >= 367)
            model.Add(h_min >= max(4, init_h - 1))
            model.Maximize((h_min * 10 + sum(exact_N_terms)) * 4000 + S_tot_v * 1500 + sum(tie_terms))
        else:  # melt_climb
            if phase == "melt":
                model.Add(M_min_v >= 362)
                model.Add(S_tot_v >= M_tot)
                model.Maximize(S_tot_v * 50000 + M_min_v * 4000 + sum(exact_N_terms) * 300 + sum(tie_terms))
            else:
                model.Add(S_tot_v >= min(M_tot, 742))
                model.Add(M_min_v >= cur_M)
                model.Maximize(M_min_v * 60000 + (h_min * 10 + sum(exact_N_terms)) * 2000 + S_tot_v * 5000 + sum(tie_terms))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 1.65
        solver.parameters.num_search_workers = 1
        st = solver.Solve(model)

        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL:
                opt_cnt += 1
            chosen_idx = [i for i in range(m) if solver.Value(x[i]) == 1]
            new_coords = u_coords[chosen_idx]
            S_arr = np.vstack([kept_coords, new_coords]) if len(new_coords) > 0 else kept_coords
            for row in new_coords:
                add_one(row)
            pen[ids_of(new_coords)] += 1
        else:
            for row in dropped_coords:
                add_one(row)
            continue

        if iters % 40 == 0:
            pen >>= 1

        new_S = len(S_arr)
        new_M = min(int(c5_cnt[0] + c5_cnt[1]), int(c5_cnt[0] + c5_cnt[4]), int(c5_cnt[2] + c5_cnt[3]))
        new_h = min(int(c5_cnt[1]), int(c5_cnt[4]))
        if new_S > max_S_seen:
            max_S_seen = new_S
            print(f"  [{time.time()-t0:5.1f}s] W{wid:02d} ({label:12s} {strategy:9s}) |S|={new_S} (cnts={c5_cnt.tolist()}, M={new_M}, it={iters})", flush=True)

        if new_M >= 366:
            w6, rs2, rs3, rw26, avB, brk, ats = eval_c5_full(S_arr, run_vec4=False)
            rmax = max(rs2, rs3, rw26)
            if (w6[1] > best_N_seen and min(w6[4], w6[5]) >= init_h) or (new_M >= 367 and new_h > best_h_at_367) or rmax > best_rate + 1e-8 or brk:
                # Re-eval with full Vec4 whenever improving!
                w6, rs2, rs3, rw26, avB, brk, ats = eval_c5_full(S_arr, run_vec4=True)
                rmax = max(rs2, rs3, rw26)
                if min(w6[4], w6[5]) >= init_h and w6[1] > best_N_seen:
                    best_N_seen = w6[1]
                if new_M >= 367 and new_h > best_h_at_367:
                    best_h_at_367 = new_h
                if rmax > best_rate + 1e-9 or brk:
                    best_rate = rmax
                    best_s2a, best_s3b, best_w26, best_av = rs2, rs3, rw26, avB
                    best_w6 = list(w6)
                    best_atoms = ats
                    best_pts = S_arr.tolist()
                    best_brk = brk
                print(
                    f"  [{time.time()-t0:5.1f}s] W{wid:02d} ({label:12s} {strategy:9s}) "
                    f"*** HIT w6={w6} |S|={new_S} | s2a={rs2:.8f} s3b={rs3:.8f} w26={rw26:.8f} avB={avB} | BRK={brk} (it={iters}, OPT={opt_cnt}) ***",
                    flush=True,
                )
                if brk:
                    out = {
                        "worker": wid, "label": label, "strategy": strategy,
                        "w6": w6, "s2a_rate": rs2, "abs_s3b_rate": rs3, "wave26_vec4_rate": rw26,
                        "avoid_B": avB, "breaks_certified_Theta_C7_record": True,
                        "total_c5_size": new_S, "c5_slices": c5_cnt.tolist(),
                        "atoms": ats, "c5_vertices": S_arr.tolist(),
                    }
                    with open(f"{PRIMAL_DIR}/WORLD_RECORD_B1GOLD_W{wid:02d}.json", "w") as f:
                        json.dump(out, f)
                    break

    assert verify_c5_c7_5(best_pts)
    return {
        "wid": wid, "label": label, "strategy": strategy,
        "w6": best_w6, "best_rate": best_rate, "s2a": best_s2a, "abs_s3b": best_s3b,
        "wave26_vec4": best_w26, "avoid_B": best_av, "breaks_record": best_brk,
        "max_S": max_S_seen, "best_h_at_367": best_h_at_367,
        "iters": iters, "opt_cnt": opt_cnt,
        "atoms": best_atoms, "c5_vertices": best_pts,
    }


def main():
    t_budget = float(sys.argv[1]) if len(sys.argv) > 1 else 150.0
    t0 = time.time()
    print(f"=== CYCLE 4 STRIKE B1-GOLD: EXACT-N COUPLED 5-SLICE CP-SAT ON STAGE-20 h=6 & h=5 SEEDS (12T x {t_budget:.0f}s) ===", flush=True)

    pts_b6 = load_stage20_h6_as_c5(f"{STAGE20_DIR}/witness_c2_baseR5X_self_b6.json")
    pts_b5_r0 = load_stage20_h6_as_c5(f"{STAGE20_DIR}/witness_c2_nonbaseR5_orb0_b5_r0.json")
    pts_b5_r1 = load_stage20_h6_as_c5(f"{STAGE20_DIR}/witness_c2_nonbaseR5_orb0_b5_r1.json")
    print(f"  Verified C_5 x C_7^5 embeddings: b6(|S|={len(pts_b6)}), b5_r0(|S|={len(pts_b5_r0)}), b5_r1(|S|={len(pts_b5_r1)})", flush=True)

    jobs = [
        # 6 workers on h=6 [361, 339, 10, 18, 6, 6] (closest to 3.258840!)
        (0,  "s20_b6",    "exact_N",      pts_b6,    t_budget, 20267000),
        (1,  "s20_b6",    "exact_N",      pts_b6,    t_budget, 20267011),
        (2,  "s20_b6",    "h_and_N_soft", pts_b6,    t_budget, 20267022),
        (3,  "s20_b6",    "exact_h",      pts_b6,    t_budget, 20267033),
        (4,  "s20_b6",    "melt_climb",   pts_b6,    t_budget, 20267044),
        (5,  "s20_b6",    "melt_climb",   pts_b6,    t_budget, 20267055),
        # 3 workers on h=5 r0 [362, 342, 5, 20, 5, 5] (theta_r5=3.259488!)
        (6,  "s20_b5_r0", "exact_N",      pts_b5_r0, t_budget, 20267066),
        (7,  "s20_b5_r0", "h_and_N_soft", pts_b5_r0, t_budget, 20267077),
        (8,  "s20_b5_r0", "melt_climb",   pts_b5_r0, t_budget, 20267088),
        # 3 workers on h=5 r1 [362, 342, 5, 20, 5, 5]
        (9,  "s20_b5_r1", "exact_N",      pts_b5_r1, t_budget, 20267099),
        (10, "s20_b5_r1", "h_and_N_soft", pts_b5_r1, t_budget, 20267110),
        (11, "s20_b5_r1", "melt_climb",   pts_b5_r1, t_budget, 20267121),
    ]

    with mp.Pool(processes=12) as pool:
        results = pool.map(worker_gold, jobs)

    results.sort(key=lambda r: (-r["best_rate"], -r["max_S"]))
    print(f"\n=== STRIKE B1-GOLD RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in results:
        print(
            f"  W{r['wid']:02d} ({r['label']:9s} {r['strategy']:12s}): w6={str(r['w6']):26s} | "
            f"s2a={r['s2a']:.8f} s3b={r['abs_s3b']:.8f} w26={r['wave26_vec4']:.8f} avB={r['avoid_B']:2d} | "
            f"maxS={r['max_S']} BRK={r['breaks_record']} (it={r['iters']} OPT={r['opt_cnt']})",
            flush=True,
        )

    best = results[0]
    out_champ = {
        "source": f"Cycle4_B1Gold_{best['label']}_{best['strategy']}",
        "w6": best["w6"],
        "s2a_rate": best["s2a"],
        "abs_s3b_rate": best["abs_s3b"],
        "wave26_vec4_rate": best["wave26_vec4"],
        "avoid_B": best["avoid_B"],
        "breaks_certified_Theta_C7_record": best["breaks_record"],
        "atoms": best["atoms"],
        "c5_vertices": best["c5_vertices"],
        "all_workers": [{k: v for k, v in r.items() if k not in ("atoms", "c5_vertices")} for r in results],
    }
    with open(f"{PRIMAL_DIR}/h6_d5_b1gold_champion.json", "w") as f:
        json.dump(out_champ, f)
    print(f"[Strike B1-Gold] Saved champion (rate={best['best_rate']:.8f}, w6={best['w6']}) -> {PRIMAL_DIR}/h6_d5_b1gold_champion.json", flush=True)


if __name__ == "__main__":
    main()
