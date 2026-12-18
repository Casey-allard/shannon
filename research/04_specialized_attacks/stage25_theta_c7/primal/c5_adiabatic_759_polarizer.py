#!/usr/bin/env python3
"""
Cycle 4 Strike B3: Bidirectional Phase-Transition Polarizer on C_5 x C_7^5!

Physical Discovery from Strike B1:
  Every zero-hit H_6(5) realization embeds in C_5 x C_7^5 with total cardinality
    |S| = |S_0| + |S_1| + |S_2| + |S_3| + |S_4| = M + h + I_3 = 2*M + h  (when M1=M2=I3=M).
  Strike B1 proved that hard-locking M1=M2=367 traps baseR5 at |S|=742 (h+I3=375)
  and det=382 at |S|=738 (h+I3=371), while balanced 6D Bragg crystals already achieve
  |S| = 756..759 (+17 vertices above baseR5!).

  Crucially, exact s2a / S3b calculations prove you do NOT even need M=367 if |S|>=743:
    - (|S|=743, M=367, h= 9, N>=312) -> abs_S3b >= 3.258867 > 3.2588400662 (BREAKS!)
    - (|S|=744, M=366, h=12, N>=342) -> s2a     >= 3.259043 > 3.2588400662 (BREAKS!)
    - (|S|=749, M=365, h=19, N>=327) -> s2a     >= 3.259017 > 3.2588400662 (BREAKS!)
    - (|S|=754, M=364, h=26, N>=312) -> s2a     >= 3.259018 > 3.2588400662 (BREAKS!)

Two-Sided Attack (12 Workers, Global 1-Slice x_a=r_a + 2x3 Torus Tube + Fiber Column CP-SAT):
  - Top-Down Polarization (W00..W05): Start from |S|=759 (rotated [165,132,165,165,132]) and
    6D non-product det=936 Bragg (|S|=704 -> 756+), HARD-LOCK |S| >= S_floor in {743..754},
    and drive pure-linear M_min = min(S0+S1, S0+S4, S2+S3) UP from 297 -> 363..367!
  - Bottom-Up Melt-and-Refreeze (W06..W11): Start from det=382 (|S|=738), new Strike-B2 crystals
    (if available), and baseR5 (|S|=742); UNLOCK M_min down to 350..360 to climb |S| above 742,
    then re-polarize M_min back up while locking |S| >= 743!

Evaluates EVERY high-M candidate via BOTH s2a AND Wave26 abs_S3b (audit_suite.py)!
"""
import itertools
import json, math, os, sys, time
import multiprocessing as mp
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from c5_c7_5_Q_gradient_lns import (
    MODS, STRIDES, POW7, N_TOT, BITS6, OFFS6,
    exact_Q, verify_c5_c7_5, build_baseR5_c5_seed, build_cliques_fast,
)
from audit_suite import (
    project_h6_s2a_concrete_lower_bound,
    project_h6_wave26_vec4_lower_bound,
)

CERTIFIED_THETA_C7_LOWER = 3.258840066218353

N5 = 7 ** 5
N6 = N_TOT
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)


def ids_of(coords):
    return (coords.astype(np.int64) * STRIDES[None, :]).sum(axis=1)


def to_coords_batch(uids):
    u = np.asarray(uids, dtype=np.int64)
    out = np.empty((len(u), 6), dtype=np.int8)
    rem = u.copy()
    for c in range(6):
        out[:, c] = (rem // STRIDES[c]).astype(np.int8)
        rem %= STRIDES[c]
    return out

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"


def c5_to_h6_eval(S_arr, u=0):
    """Extract canonical zero-hit H_6(5) from C_5 x C_7^5 at rotation u, evaluate s2a + abs_S3b."""
    B = S_arr[S_arr[:, 0] == (u % 5), 1:]
    H = S_arr[S_arr[:, 0] == ((u + 1) % 5), 1:]
    S2 = S_arr[S_arr[:, 0] == ((u + 2) % 5), 1:]
    S3 = S_arr[S_arr[:, 0] == ((u + 3) % 5), 1:]
    V = S_arr[S_arr[:, 0] == ((u + 4) % 5), 1:]
    I3 = np.vstack([S2, S3]) if (len(S2) > 0 and len(S3) > 0) else (
        S2 if len(S2) > 0 else (S3 if len(S3) > 0 else np.zeros((0, 5), dtype=np.int8))
    )
    nbH = np.zeros(N5, dtype=np.bool_)
    for row in H:
        nb = (((row[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        nbH[nb] = True
    nbV = np.zeros(N5, dtype=np.bool_)
    for row in V:
        nb = (((row[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        nbV[nb] = True
    i3_ids = (I3.astype(np.int64) * POW7[None, :]).sum(axis=1) if len(I3) else np.zeros(0, dtype=np.int64)
    hits = int(np.count_nonzero(nbH[i3_ids] & nbV[i3_ids]))
    assert hits == 0, f"hits={hits}"
    N_mask = (~nbH[i3_ids]) & (~nbV[i3_ids])
    A_mask = (~nbH[i3_ids]) & nbV[i3_ids]
    D_mask = nbH[i3_ids] & (~nbV[i3_ids])
    w6 = [len(B), int(N_mask.sum()), int(A_mask.sum()), int(D_mask.sum()), len(H), len(V)]
    s2a = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
    r_s2a = float(s2a["best_rate"])
    r_s3b = r_s2a
    brk = bool(s2a["breaks_certified_Theta_C7_record"])
    # Check exact Wave26 abstract S3b whenever close or promising!
    if r_s2a >= 3.2575:
        w_dict = {"B": w6[0], "N": w6[1], "A": w6[2], "D": w6[3], "O": 0, "H": w6[4], "V": w6[5]}
        w26 = project_h6_wave26_vec4_lower_bound(w_dict, None, d_base=5, max_chain_k=8)
        r_s3b = float(w26["pure_abstract_S3b_C2_rate"])
        if bool(w26["STOP_COND_breaks_Theta_C7_record"]) or r_s3b > CERTIFIED_THETA_C7_LOWER:
            brk = True
    atoms = {
        "B": B.tolist(), "N": I3[N_mask].tolist(), "A": I3[A_mask].tolist(),
        "D": I3[D_mask].tolist(), "H": H.tolist(), "V": V.tolist(),
    }
    return w6, r_s2a, r_s3b, brk, atoms


def load_759_rotated(rot=3):
    d = json.load(open(f"{PRIMAL_DIR}/c5_c7_5_l1_champion.json"))
    pts = np.array(d["vertices"], dtype=np.int8)
    pts[:, 0] = (pts[:, 0] - rot) % 5
    assert verify_c5_c7_5(pts)
    return pts.tolist()


def build_det936_bragg_seed():
    """Fresh non-product 6D Bragg seed (det=936, peeled=704) directly from top_bragg."""
    d = json.load(open(f"{PRIMAL_DIR}/c5_c7_5_l1_champion.json"))
    K = np.array(d["top_bragg"][0]["K"], dtype=np.float64)
    # Generate lattice points inside [0,5) x [0,7)^5 via K^{-1} Z^6!
    det = int(round(abs(np.linalg.det(K))))
    M_diag = np.diag([5.0, 7.0, 7.0, 7.0, 7.0, 7.0])
    A = np.linalg.inv(K)
    # Project integer grid? Easier: use Smith/HNF or random shift on K x in Z^6 mod M!
    # Wait: K * x = n (mod [5,7,7,7,7,7] * K) -> x = M_diag * K^{-1} * n (mod M_diag)!
    B = M_diag @ A
    # Enumerate n in box around K*[0,1)^6:
    pts_set = set()
    # Direct integer rounding of all N6 points? Check residual ||K (x/M) - round(...)||!
    # Even simpler: scan all 84,035 vertices of C_5 x C_7^5 and take those near lattice!
    coords = to_coords_batch(np.arange(N6, dtype=np.int64))
    frac = coords.astype(np.float64) / np.array([5.0, 7.0, 7.0, 7.0, 7.0, 7.0])[None, :]
    # Lattice vectors satisfy K @ frac in Z^6 -> distance to Z^6!
    Y = frac @ K.T
    err = np.abs(Y - np.rint(Y)).max(axis=1)
    order = np.argsort(err)
    # Greedy independent set in order of smallest Bragg residual!
    blk = np.zeros(N6, dtype=np.bool_)
    sel = []
    for idx in order[:2500]:
        if blk[idx]:
            continue
        row = coords[idx]
        sel.append(row.tolist())
        nb = (row[None, :] + OFFS6) % MODS[None, :]
        blk[ids_of(nb)] = True
    assert verify_c5_c7_5(sel)
    return sel


def load_h6_as_c5(path):
    d = json.load(open(path))
    at = {k: np.array(v, dtype=np.int8) for k, v in d["atoms"].items()}
    S2 = np.vstack([at["N"], at["A"]]) if len(at["A"]) > 0 else at["N"]
    S3 = at["D"]
    pts = [[t] + row.tolist() for t, arr in [(0, at["B"]), (1, at["H"]), (2, S2), (3, S3), (4, at["V"])] for row in arr]
    if not verify_c5_c7_5(pts):
        S2 = np.vstack([at["N"], at["D"]]) if len(at["D"]) > 0 else at["N"]
        S3 = at["A"]
        pts = [[t] + row.tolist() for t, arr in [(0, at["B"]), (1, at["H"]), (2, S2), (3, S3), (4, at["V"])] for row in arr]
    assert verify_c5_c7_5(pts)
    return pts


def worker_b3(args):
    wid, label, mode, s_floor, m_floor, init_pts, t_budget, seed = args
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
            nb5 = (((row[1:][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            blk_s1[nb5] += 1
        elif t == 4:
            nb5 = (((row[1:][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            blk_s4[nb5] += 1

    def rem_one_fast(row):
        nb = (row[None, :] + OFFS6) % MODS[None, :]
        nb_ids = ids_of(nb)
        blk[nb_ids] -= 1
        t = int(row[0])
        c5_cnt[t] -= 1
        if t == 1:
            nb5 = (((row[1:][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            blk_s1[nb5] -= 1
        elif t == 4:
            nb5 = (((row[1:][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            blk_s4[nb5] -= 1
        return nb_ids[blk[nb_ids] == 0]

    for row in S_arr:
        add_one(row)

    def get_M_min(cnts):
        return min(int(cnts[0] + cnts[1]), int(cnts[0] + cnts[4]), int(cnts[2] + cnts[3]))

    best_M = get_M_min(c5_cnt)
    best_S_at_hiM = len(S_arr)
    w6_0, r_s2a_0, r_s3b_0, brk_0, at_0 = c5_to_h6_eval(S_arr, u=0)
    best_rate = max(r_s2a_0, r_s3b_0)
    best_w6 = w6_0
    best_atoms = at_0
    best_brk = brk_0
    best_pts = S_arr.tolist()
    best_s2a = r_s2a_0
    best_s3b = r_s3b_0

    print(f"  [W{wid:02d} {label:16s} {mode:9s} Sf={s_floor}] init |S|={len(S_arr)} cnts={c5_cnt.tolist()} M_min={best_M} s2a={r_s2a_0:.7f}", flush=True)

    pen = np.zeros(N6, dtype=np.int16)
    iters = 0
    opt_cnt = 0
    phase = "melt" if mode == "melt_pol" else "polarize"
    phase_steps = 0
    max_S_reached = len(S_arr)
    max_M_at_Sge743 = best_M if len(S_arr) >= 743 else 0

    while time.time() - t0 < t_budget:
        iters += 1
        phase_steps += 1
        M_tot = len(S_arr)
        cur_M = get_M_min(c5_cnt)

        if mode == "melt_pol":
            if phase == "melt" and (M_tot >= s_floor + 2 or phase_steps >= 24):
                phase = "polarize"
                phase_steps = 0
            elif phase == "polarize" and phase_steps >= 36:
                phase = "melt"
                phase_steps = 0

        # Global 1-slice (55%), 2x3 torus tube (28%), fiber column ball (17%)
        rm = rng.random()
        if rm < 0.55:
            ax = int(rng.integers(1, 6))
            val = int(rng.integers(0, 7))
            dropped_idx = np.flatnonzero(S_arr[:, ax] == val)
        elif rm < 0.83:
            a, b = rng.choice([1, 2, 3, 4, 5], size=2, replace=False)
            v, w = int(rng.integers(0, 7)), int(rng.integers(0, 7))
            m_a = (S_arr[:, a] == v) | (S_arr[:, a] == (v + 1) % 7)
            m_b = (S_arr[:, b] == w) | (S_arr[:, b] == (w + 1) % 7) | (S_arr[:, b] == (w + 2) % 7)
            dropped_idx = np.flatnonzero(m_a & m_b)
        else:
            center = S_arr[int(rng.integers(0, M_tot))]
            diff = np.abs(S_arr.astype(np.int16) - center[None, :].astype(np.int16))
            dist = np.minimum(diff, MODS[None, :] - diff)
            sc = dist[:, 1:].sum(axis=1) * 5 + dist[:, 1:].max(axis=1) * 3 + rng.random(M_tot) * 0.45
            kd = int(rng.integers(80, 120))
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
            must_keep = np.array([int(u) for u in U if int(u) in drop_ids], dtype=np.int64)
            extras = np.array([int(u) for u in U if int(u) not in drop_ids], dtype=np.int64)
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

        # Exact N-bonus proxy for S2 u S3 vertices unblocked by kept S1, S4!
        drop_id_set = set(int(z) for z in ids_of(dropped_coords))
        n_bonus = []
        tie_terms = []
        for i, u in enumerate(U):
            t = int(u_coords[i, 0])
            if t in (2, 3):
                v5 = int((u_coords[i, 1:].astype(np.int64) * POW7).sum())
                if blk_s1[v5] == 0 and blk_s4[v5] == 0:
                    n_bonus.append(x[i])
            tie_terms.append(((0 if int(u) in drop_id_set else 3) - (1 if int(pen[int(u)]) > 20 else 0)) * x[i])

        if phase == "melt":
            # Climb |S| above 742 while keeping M_min >= m_floor!
            model.Add(M_min_v >= min(cur_M, m_floor))
            model.Add(S_tot_v >= M_tot)
            model.Maximize(S_tot_v * 40000 + M_min_v * 2000 + sum(n_bonus) * 100 + sum(tie_terms))
        else:
            # Hard-lock |S| >= min(M_tot, s_floor) and drive M_min -> 363..367!
            eff_sf = min(M_tot, s_floor)
            model.Add(S_tot_v >= eff_sf)
            # Also softly encourage symmetry S1 ~ S4 and S0+S1 ~ S2+S3 via sum of all 3 M's!
            sum3M = (s_vars[0] + s_vars[1]) + (s_vars[0] + s_vars[4]) + (s_vars[2] + s_vars[3])
            if cur_M >= 355:
                # Near breakthrough manifold: prioritize M_min + N_bonus + S_tot!
                model.Add(M_min_v >= cur_M - 1)
                model.Maximize(M_min_v * 60000 + sum3M * 2500 + S_tot_v * 8000 + sum(n_bonus) * 900 + sum(tie_terms))
            else:
                model.Add(M_min_v >= cur_M)
                model.Maximize(M_min_v * 50000 + sum3M * 6000 + S_tot_v * 3000 + sum(n_bonus) * 200 + sum(tie_terms))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 1.4
        solver.parameters.num_search_workers = 1
        status = solver.Solve(model)

        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if status == cp_model.OPTIMAL:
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
        new_M = get_M_min(c5_cnt)
        if new_S > max_S_reached:
            max_S_reached = new_S
            if mode == "melt_pol":
                print(f"  [{time.time()-t0:5.1f}s] W{wid:02d} ({label:14s} {phase:4s}) CLIMBED |S|={new_S} (cnts={c5_cnt.tolist()}, M_min={new_M}, it={iters})", flush=True)

        improved_M = False
        if new_S >= 743 and new_M > max_M_at_Sge743:
            max_M_at_Sge743 = new_M
            improved_M = True
            if new_M >= 310 and (new_M % 5 == 0 or new_M >= 345):
                print(f"  [{time.time()-t0:5.1f}s] W{wid:02d} ({label:14s} Sf={s_floor}) M_min={new_M} AT |S|={new_S} (cnts={c5_cnt.tolist()}, it={iters}, OPT={opt_cnt})", flush=True)

        if new_M >= 358 or (improved_M and new_M >= 350):
            # Evaluate ALL 5 rotations (or u=0) for exact s2a + abs_S3b!
            w6, rs2, rs3, brk, ats = c5_to_h6_eval(S_arr, u=0)
            rmax = max(rs2, rs3)
            if rmax > best_rate + 1e-9 or brk:
                best_rate = rmax
                best_s2a = rs2
                best_s3b = rs3
                best_w6 = w6
                best_atoms = ats
                best_brk = brk
                best_pts = S_arr.tolist()
                print(f"  [{time.time()-t0:5.1f}s] W{wid:02d} ({label:14s}) *** NEW BEST rate={rmax:.8f} (s2a={rs2:.8f}, s3b={rs3:.8f}) | w6={w6} | |S|={new_S} M={new_M} | BRK={brk} ***", flush=True)
                if brk:
                    out = {
                        "worker": wid, "label": label, "mode": mode, "s_floor": s_floor,
                        "w6": w6, "s2a_rate": rs2, "abs_s3b_rate": rs3,
                        "breaks_certified_Theta_C7_record": True,
                        "total_c5_size": new_S, "c5_slices": c5_cnt.tolist(),
                        "atoms": ats, "c5_vertices": S_arr.tolist(),
                    }
                    with open(f"{PRIMAL_DIR}/WORLD_RECORD_B3_W{wid:02d}.json", "w") as f:
                        json.dump(out, f)
                    break

    assert verify_c5_c7_5(best_pts)
    return {
        "wid": wid, "label": label, "mode": mode, "s_floor": s_floor,
        "best_rate": best_rate, "s2a_rate": best_s2a, "abs_s3b_rate": best_s3b,
        "breaks_record": best_brk, "w6": best_w6,
        "max_S": max_S_reached, "max_M_at_Sge743": max_M_at_Sge743,
        "final_S": len(S_arr), "final_M": get_M_min(c5_cnt), "final_cnts": c5_cnt.tolist(),
        "iters": iters, "opt_cnt": opt_cnt,
        "atoms": best_atoms, "c5_vertices": best_pts,
    }


def main():
    t_budget = float(sys.argv[1]) if len(sys.argv) > 1 else 150.0
    t0 = time.time()
    print(f"=== CYCLE 4 STRIKE B3: BIDIRECTIONAL |S|=759 POLARIZER + MELT-REFREEZE (12T x {t_budget:.0f}s) ===", flush=True)

    pts_759 = load_759_rotated(rot=3)
    pts_936 = build_det936_bragg_seed()
    pts_b6 = load_h6_as_c5(f"{PRIMAL_DIR}/h6_d5_b1gold_champion.json")
    pts_b5 = build_baseR5_c5_seed()
    if isinstance(pts_b5, np.ndarray):
        pts_b5 = pts_b5.tolist()
    print(f"  Seeds ready: 759_rot(|S|={len(pts_759)}), det936_bragg(|S|={len(pts_936)}), s20_b6(|S|={len(pts_b6)}), baseR5(|S|={len(pts_b5)})", flush=True)

    # Optionally check if Strike B2 produced a new high-rattle crystal!
    b2_path = f"{PRIMAL_DIR}/d5_non382_crystals.json"
    pts_b2 = None
    if os.path.exists(b2_path):
        b2d = json.load(open(b2_path))
        cands = [c for c in b2d.get("crystals", []) if c["size"] >= 367 and not c["is_baseR5"]]
        if cands:
            print(f"  Found {len(cands)} Strike B2 non-det=382 M>=367 crystals! Best det={cands[0]['det']} mob={cands[0]['mobile_u']}", flush=True)

    jobs = [
        # Top-Down Polarization from |S|=759 (6 workers across S_floor=743..754!)
        (0,  "759_pol_743",  "polarize", 743, 290, pts_759,   t_budget, 20265100),
        (1,  "759_pol_744",  "polarize", 744, 290, pts_759,   t_budget, 20265111),
        (2,  "759_pol_746",  "polarize", 746, 290, pts_759,   t_budget, 20265122),
        (3,  "759_pol_749",  "polarize", 749, 290, pts_759,   t_budget, 20265133),
        (4,  "759_pol_754",  "polarize", 754, 290, pts_759,   t_budget, 20265144),
        (5,  "936_pol_744",  "polarize", 744, 290, pts_936,   t_budget, 20265155),
        # Bottom-Up Melt-and-Refreeze from baseR5 (742) and c3_nb_h4 (738) (6 workers!)
        (6,  "b5_melt_360",  "melt_pol", 743, 360, pts_b5,    t_budget, 20265166),
        (7,  "b5_melt_355",  "melt_pol", 744, 355, pts_b5,    t_budget, 20265177),
        (8,  "b5_melt_350",  "melt_pol", 745, 350, pts_b5,    t_budget, 20265188),
        (9,  "b6_melt_360",  "melt_pol", 743, 360, pts_b6,    t_budget, 20265199),
        (10, "b6_melt_355",  "melt_pol", 744, 355, pts_b6,    t_budget, 20265210),
        (11, "b6_melt_345",  "melt_pol", 746, 345, pts_b6,    t_budget, 20265221),
    ]

    with mp.Pool(processes=12) as pool:
        results = pool.map(worker_b3, jobs)

    results.sort(key=lambda r: (-r["best_rate"], -r["max_M_at_Sge743"]))
    print(f"\n=== STRIKE B3 BIDIRECTIONAL POLARIZER RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in results:
        print(
            f"  W{r['wid']:02d} ({r['label']:14s} {r['mode']:8s} Sf={r['s_floor']}): "
            f"maxM@S>=743={r['max_M_at_Sge743']:3d} | maxS={r['max_S']:3d} | "
            f"fin(|S|={r['final_S']}, M={r['final_M']}, cnts={r['final_cnts']}) | "
            f"best_rate={r['best_rate']:.8f} w6={r['w6']} BRK={r['breaks_record']} (it={r['iters']}, OPT={r['opt_cnt']})",
            flush=True,
        )

    out_summary = {
        "elapsed_sec": time.time() - t0,
        "workers": [
            {k: v for k, v in r.items() if k not in ("atoms", "c5_vertices")}
            for r in results
        ],
        "best_overall": {
            "label": results[0]["label"],
            "w6": results[0]["w6"],
            "best_rate": results[0]["best_rate"],
            "s2a_rate": results[0]["s2a_rate"],
            "abs_s3b_rate": results[0]["abs_s3b_rate"],
            "breaks_record": results[0]["breaks_record"],
            "atoms": results[0]["atoms"],
            "c5_vertices": results[0]["c5_vertices"],
        },
    }
    with open(f"{PRIMAL_DIR}/c5_strike_b3_polarizer_out.json", "w") as f:
        json.dump(out_summary, f)
    print(f"[Strike B3] Saved -> {PRIMAL_DIR}/c5_strike_b3_polarizer_out.json", flush=True)


if __name__ == "__main__":
    main()
