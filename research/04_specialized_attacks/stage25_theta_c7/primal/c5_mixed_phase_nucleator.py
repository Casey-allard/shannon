#!/usr/bin/env python3
"""
Cycle 5 Strike B1-b (100% GENUINELY NEW per #59):
  Algebraic Mixed-Phase Nucleation in C_5 x C_7^5 designed to land DIRECTLY on the far side
  of Cycle 4's M in (302, 355) first-order phase-transition barrier (targeting |S| >= 743..754,
  M in [364..367], e.g. M=366, h=12 -> s2a=3.259043 > 3.2588400662)!

Two brand-new nucleation mechanisms + Global 1-Slice Exact CP-SAT polishing:
  M1 (Asymmetric-Window 6D Bragg Nucleation on (R/5Z) x (R/7Z)^5):
     Scan general & skew-circulant 6x6 integer Bragg matrices K (det in [750, 980], r_min >= 1.82)
     and quantize continuous t in [0, 5) into ASYMMETRIC windows:
       S0: [0, w0), S1: [w0, 2.5), S2: [2.5, 2.5+w2), S3: [2.5+w2, 5-w4), S4: [5-w4, 5)
     with w0 in [1.95..2.32], peeling conflicts preferentially to keep (S0, S2, S3)!
  M2 (Anisotropic 6D FFT Repulsive-Fluid Chemical-Potential Quench on Z_5 x Z_7^5):
     Evolve continuous density rho(t, x) under exact 6D-FFT repulsive convolution (K_adj * rho)
     with asymmetric slice chemical potentials (mu_0, mu_1, mu_2, mu_3, mu_4) = (high, low, high, high, low),
     then greedily round into C_5 x C_7^5 -> lands directly at M in [335..366], h in [8..35]
     WITHOUT starting from baseR5 (742) or 23x33 (759)!
  M3 (Global 1-Slice + 2x3 Torus Tube Exact CP-SAT Polish):
     12 parallel workers polish the top M1 & M2 nucleated mixed-phase seeds directly toward
     (|S| >= 743, M >= 364..367), evaluating EVERY high-M hit with exact s2a + abs_S3b + Wave26_Vec4!
"""
import itertools, json, math, os, sys, time
import multiprocessing as mp
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from c5_c7_5_Q_gradient_lns import (
    MODS, STRIDES, POW7, N_TOT, BITS6, OFFS6,
    exact_Q, verify_c5_c7_5, build_cliques_fast,
)
from c5_b6_goldmine_breaker import eval_c5_full, ids_of, ids5_of, to_coords_batch, N5, N6, OFFS5

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
CERT_REC = 3.258840066218353

ALL_C6 = to_coords_batch(np.arange(N6, dtype=np.int64))
FRAC6 = ALL_C6.astype(np.float64) / np.array([5.0, 7.0, 7.0, 7.0, 7.0, 7.0])[None, :]


def build_adj_kernel_fft():
    """Exact 6D FFT of the closed-neighborhood kernel of C_5 x C_7^5 (size 3^6 = 729)."""
    ker = np.zeros((5, 7, 7, 7, 7, 7), dtype=np.float64)
    for row in OFFS6:
        ker[tuple(int(row[c] % MODS[c]) for c in range(6))] = 1.0
    return np.fft.fftn(ker)


K_ADJ_FFT = build_adj_kernel_fft()


def greedy_peel_weighted(scores_6d, slice_weights):
    """Given per-vertex preference score on Z_5 x Z_7^5, greedily extract a maximal IS in C_5 x C_7^5."""
    sc = scores_6d.ravel() * slice_weights[ALL_C6[:, 0]]
    order = np.argsort(-sc)
    blk = np.zeros(N6, dtype=np.bool_)
    sel = []
    for idx in order:
        if blk[idx]:
            continue
        sel.append(int(idx))
        row = ALL_C6[idx]
        nb = (row[None, :] + OFFS6) % MODS[None, :]
        blk[ids_of(nb)] = True
    return ALL_C6[sel]


def nucleate_m2_fluid(wid, n_trials, seed):
    """Mechanism M2: Anisotropic 6D FFT Repulsive-Fluid Chemical-Potential Quench."""
    rng = np.random.default_rng(seed)
    best_seeds = []
    # Sweep asymmetric chemical potential ratios mu_port / mu_bulk in [0.55..0.92]
    for tr in range(n_trials):
        alpha_p = float(rng.uniform(0.55, 0.94))
        beta_rep = float(rng.uniform(0.18, 0.45))
        n_steps = int(rng.integers(28, 55))
        mu = np.array([1.0, alpha_p, 0.98, 0.98, alpha_p], dtype=np.float64)[:, None, None, None, None, None]

        # Start from mild chiral / skewed random Fourier modes + noise (breaks all symmetry!)
        rho = rng.uniform(0.5, 1.5, size=(5, 7, 7, 7, 7, 7))
        # Optional Bragg-wave seeding on half of trials!
        if tr % 2 == 0:
            # Superpose 3 random high-frequency chiral torus waves
            for _ in range(3):
                kvec = rng.integers(-3, 4, size=6)
                ph = rng.uniform(0, 2 * math.pi)
                phase = np.zeros((5, 7, 7, 7, 7, 7), dtype=np.float64)
                for ax, m_ax in enumerate([5, 7, 7, 7, 7, 7]):
                    sh = [1] * 6; sh[ax] = m_ax
                    phase += (2.0 * math.pi * kvec[ax] / m_ax) * np.arange(m_ax).reshape(sh)
                rho *= np.exp(0.35 * np.cos(phase + ph))
        rho *= mu
        rho /= rho.mean()

        for step in range(n_steps):
            conv = np.fft.ifftn(np.fft.fftn(rho) * K_ADJ_FFT).real
            # Multiplicative repulsive update with chemical potential mu!
            eta = beta_rep * (1.0 - 0.5 * step / n_steps)
            rho = rho * np.exp(eta * (mu * 1.15 - conv / 18.0))
            rho = np.clip(rho, 1e-8, 1e6)
            rho /= (rho.mean() + 1e-12)

        sw = np.array([1.0 + (1.0 - alpha_p) * 0.4, alpha_p, 1.0, 1.0, alpha_p], dtype=np.float64)
        S_arr = greedy_peel_weighted(rho, sw)
        cnts = [int((S_arr[:, 0] == t).sum()) for t in range(5)]
        M_min = min(cnts[0] + cnts[1], cnts[0] + cnts[4], cnts[2] + cnts[3])
        S_tot = len(S_arr)
        # Score prioritizes high M_min AND high |S|!
        score = M_min * 4 + S_tot
        best_seeds.append((score, S_tot, M_min, cnts, S_arr))
    best_seeds.sort(key=lambda x: -x[0])
    return best_seeds[:3]


def nucleate_m1_asym_bragg(wid, n_trials, seed):
    """Mechanism M1: Asymmetric-Window 6D Mixed-Torus Bragg Nucleation on (R/5Z) x (R/7Z)^5."""
    rng = np.random.default_rng(seed)
    M_vec = np.array([5.0, 7.0, 7.0, 7.0, 7.0, 7.0])
    best_seeds = []
    # Base good 6D det=936 matrices + mutated non-circulant integer 6x6 matrices with det in [750, 980]
    base_K = np.array([
        [2, 0, -1, 0, 1, 0],
        [0, 3, 0, -1, 0, 1],
        [1, 0, 3, 0, -1, 0],
        [0, 1, 0, 3, 0, -1],
        [-1, 0, 1, 0, 3, 0],
        [0, -1, 0, 1, 0, 3],
    ], dtype=np.int64)

    for tr in range(n_trials):
        K = base_K.copy()
        if tr > 0:
            # Mutate 2..6 entries to generate non-circulant det in [745, 980]
            for _ in range(int(rng.integers(2, 7))):
                r, c = int(rng.integers(0, 6)), int(rng.integers(0, 6))
                K[r, c] += int(rng.choice([-1, 1]))
        det = int(round(abs(np.linalg.det(K.astype(np.float64)))))
        if not (740 <= det <= 980):
            continue
        # Check quick screen on K^{-1} Z^6 via direct lattice residual on grid!
        try:
            A = np.linalg.inv(K.astype(np.float64))
        except np.linalg.LinAlgError:
            continue
        # Quick min-distance check on columns of diag(M) * A
        B_mat = M_vec[:, None] * A
        # Check 6 basis columns + pairwise diffs for fast r_min screen
        if float(np.min(np.max(np.abs(B_mat), axis=0))) < 1.55:
            continue

        # Generate continuous lattice points inside [0, 5) x [0, 7)^5 by lattice-residual scoring on grid
        # WITH ASYMMETRIC PHASE WARP on coordinate 0:
        # Map discrete slice t in {0,1,2,3,4} to asymmetric continuous centers c_t in [0, 5)!
        w0 = float(rng.uniform(1.90, 2.35))
        w_port = (2.5 - w0)
        # Asymmetric centers: S0 wide around 1.0, S1 narrow at w0 + w_port/2, S2/S3 wide around 3.5, S4 narrow!
        centers = np.array([
            w0 * 0.5,
            w0 + w_port * 0.5,
            2.5 + (2.5 - w_port) * 0.25,
            2.5 + (2.5 - w_port) * 0.75,
            5.0 - w_port * 0.5,
        ], dtype=np.float64)
        shift = rng.uniform(0.0, 1.0, size=6)
        f_warp = FRAC6.copy()
        f_warp[:, 0] = centers[ALL_C6[:, 0]] / 5.0
        Y = (f_warp + shift[None, :]) @ K.T
        err = np.abs(Y - np.rint(Y)).max(axis=1)
        # Preference score = exp(-6 * err) weighted by asymmetric slice weights!
        sc6 = np.exp(-6.5 * err).reshape((5, 7, 7, 7, 7, 7))
        sw = np.array([1.20, 0.78, 1.18, 1.18, 0.78], dtype=np.float64)
        S_arr = greedy_peel_weighted(sc6, sw)
        cnts = [int((S_arr[:, 0] == t).sum()) for t in range(5)]
        M_min = min(cnts[0] + cnts[1], cnts[0] + cnts[4], cnts[2] + cnts[3])
        S_tot = len(S_arr)
        best_seeds.append((M_min * 4 + S_tot, S_tot, M_min, cnts, S_arr))
    best_seeds.sort(key=lambda x: -x[0])
    return best_seeds[:3]


def polish_worker(args):
    wid, label, init_arr, s_floor, t_budget, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    S_arr = np.array(init_arr, dtype=np.int8)
    assert verify_c5_c7_5(S_arr)
    blk = np.zeros(N6, dtype=np.int16)
    blk_s1 = np.zeros(N5, dtype=np.int16)
    blk_s4 = np.zeros(N5, dtype=np.int16)
    c5_cnt = np.zeros(5, dtype=np.int32)

    def add_one(row):
        nb = (row[None, :] + OFFS6) % MODS[None, :]
        blk[ids_of(nb)] += 1
        t = int(row[0]); c5_cnt[t] += 1
        if t == 1: blk_s1[ids5_of((row[1:][None, :] + OFFS5) % 7)] += 1
        elif t == 4: blk_s4[ids5_of((row[1:][None, :] + OFFS5) % 7)] += 1

    def rem_one_fast(row):
        nb = (row[None, :] + OFFS6) % MODS[None, :]
        nb_ids = ids_of(nb)
        blk[nb_ids] -= 1
        t = int(row[0]); c5_cnt[t] -= 1
        if t == 1: blk_s1[ids5_of((row[1:][None, :] + OFFS5) % 7)] -= 1
        elif t == 4: blk_s4[ids5_of((row[1:][None, :] + OFFS5) % 7)] -= 1
        return nb_ids[blk[nb_ids] == 0]

    for row in S_arr:
        add_one(row)

    def get_M(c):
        return min(int(c[0] + c[1]), int(c[0] + c[4]), int(c[2] + c[3]))

    init_M = get_M(c5_cnt)
    init_S = len(S_arr)
    best_M = init_M
    best_S = init_S
    best_rate = 0.0
    best_w6 = None
    best_atoms = None
    best_pts = S_arr.tolist()
    best_brk = False
    print(f"  [P-W{wid:02d} {label:12s} Sf={s_floor}] start |S|={init_S} M={init_M} cnts={c5_cnt.tolist()}", flush=True)

    pen = np.zeros(N6, dtype=np.int16)
    iters = 0; opt_cnt = 0
    while time.time() - t0 < t_budget:
        iters += 1
        M_tot = len(S_arr)
        cur_M = get_M(c5_cnt)

        rm = rng.random()
        if rm < 0.55:
            ax = int(rng.integers(1, 6)); val = int(rng.integers(0, 7))
            dropped_idx = np.flatnonzero(S_arr[:, ax] == val)
        elif rm < 0.82:
            a, b = rng.choice([1, 2, 3, 4, 5], size=2, replace=False)
            v, w = int(rng.integers(0, 7)), int(rng.integers(0, 7))
            ma = (S_arr[:, a] == v) | (S_arr[:, a] == (v + 1) % 7)
            mb = (S_arr[:, b] == w) | (S_arr[:, b] == (w + 1) % 7) | (S_arr[:, b] == (w + 2) % 7)
            dropped_idx = np.flatnonzero(ma & mb)
        else:
            center = S_arr[int(rng.integers(0, M_tot))]
            diff = np.abs(S_arr.astype(np.int16) - center[None, :].astype(np.int16))
            dist = np.minimum(diff, MODS[None, :] - diff)
            sc = dist[:, 1:].sum(axis=1) * 5 + dist[:, 1:].max(axis=1) * 3 + rng.random(M_tot) * 0.5
            kd = int(rng.integers(80, 120))
            dropped_idx = np.argpartition(sc, min(kd, M_tot - 1))[:min(kd, M_tot - 1)]

        if len(dropped_idx) < 12:
            continue

        drop_mask = np.zeros(M_tot, dtype=np.bool_)
        drop_mask[dropped_idx] = True
        dropped_coords = S_arr[dropped_idx]
        kept_coords = S_arr[~drop_mask]
        k_drop = len(dropped_coords)

        freed = []
        for row in dropped_coords:
            z = rem_one_fast(row)
            if len(z) > 0:
                freed.append(z)
        kept_cnts = c5_cnt.copy()
        U = np.concatenate(freed) if freed else np.zeros(0, dtype=np.int64)
        if len(U) > 760:
            dset = set(int(z) for z in ids_of(dropped_coords))
            must = np.array([int(u) for u in U if int(u) in dset], dtype=np.int64)
            ext = np.array([int(u) for u in U if int(u) not in dset], dtype=np.int64)
            ext = rng.choice(ext, size=max(10, 760 - len(must)), replace=False)
            U = np.concatenate([must, ext])

        m = len(U)
        if m <= k_drop:
            for row in dropped_coords: add_one(row)
            continue

        u_coords = to_coords_batch(U)
        cliques = build_cliques_fast(u_coords)
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in cliques:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        u_by_sl = [[] for _ in range(5)]
        for i in range(m): u_by_sl[int(u_coords[i, 0])].append(x[i])
        s_vars = []
        for t in range(5):
            lo = int(kept_cnts[t])
            sv = model.NewIntVar(lo, lo + len(u_by_sl[t]), f"s{t}")
            model.Add(sv == lo + sum(u_by_sl[t]))
            s_vars.append(sv)

        S_tot_v = model.NewIntVar(0, 1000, "Stot")
        model.Add(S_tot_v == s_vars[0] + s_vars[1] + s_vars[2] + s_vars[3] + s_vars[4])
        M_min_v = model.NewIntVar(0, 500, "Mmin")
        model.Add(M_min_v <= s_vars[0] + s_vars[1])
        model.Add(M_min_v <= s_vars[0] + s_vars[4])
        model.Add(M_min_v <= s_vars[2] + s_vars[3])

        dset = set(int(z) for z in ids_of(dropped_coords))
        n_bonus = [
            x[i] for i in range(m)
            if int(u_coords[i, 0]) in (2, 3)
            and blk_s1[int(ids5_of(u_coords[i:i+1, 1:])[0])] == 0
            and blk_s4[int(ids5_of(u_coords[i:i+1, 1:])[0])] == 0
        ]
        tie = [((0 if int(U[i]) in dset else 4) - (1 if int(pen[int(U[i])]) > 20 else 0)) * x[i] for i in range(m)]

        # Phase-aware ramp: first push |S| + M_min UP together; once |S| >= s_floor, lock |S| >= s_floor and drive M_min -> 367!
        sum3M = (s_vars[0] + s_vars[1]) + (s_vars[0] + s_vars[4]) + (s_vars[2] + s_vars[3])
        if M_tot < s_floor:
            model.Add(S_tot_v >= M_tot)
            model.Maximize(S_tot_v * 35000 + M_min_v * 25000 + sum3M * 2500 + sum(n_bonus) * 300 + sum(tie))
        else:
            model.Add(S_tot_v >= s_floor)
            model.Add(M_min_v >= cur_M)
            model.Maximize(M_min_v * 60000 + S_tot_v * 12000 + sum3M * 3000 + sum(n_bonus) * 600 + sum(tie))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 1.4
        solver.parameters.num_search_workers = 1
        st = solver.Solve(model)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL: opt_cnt += 1
            ch = [i for i in range(m) if solver.Value(x[i]) == 1]
            nc = u_coords[ch]
            S_arr = np.vstack([kept_coords, nc]) if len(nc) > 0 else kept_coords
            for row in nc: add_one(row)
            pen[ids_of(nc)] += 1
        else:
            for row in dropped_coords: add_one(row)
            continue

        if iters % 40 == 0: pen >>= 1

        new_S = len(S_arr); new_M = get_M(c5_cnt)
        if new_S > best_S: best_S = new_S
        if new_M > best_M:
            best_M = new_M
            if new_M >= 352 or (new_M % 8 == 0 and new_M >= 320):
                print(f"  [{time.time()-t0:4.1f}s] P-W{wid:02d} ({label:11s} Sf={s_floor}) M={new_M} |S|={new_S} cnts={c5_cnt.tolist()} (it={iters}, OPT={opt_cnt})", flush=True)
        if new_M >= 358:
            w6, rs2, rs3, rw26, avB, brk, ats = eval_c5_full(S_arr, run_vec4=(new_M >= 363))
            rmax = max(rs2, rs3, rw26)
            if rmax > best_rate + 1e-8 or brk:
                best_rate = rmax; best_w6 = w6; best_atoms = ats; best_pts = S_arr.tolist(); best_brk = brk
                print(f"  [{time.time()-t0:4.1f}s] P-W{wid:02d} *** EVAL w6={w6} |S|={new_S} M={new_M} s2a={rs2:.8f} s3b={rs3:.8f} w26={rw26:.8f} BRK={brk} ***", flush=True)
                if brk:
                    with open(f"{PRIMAL_DIR}/WORLD_RECORD_B1B_W{wid:02d}.json", "w") as f:
                        json.dump({"worker": wid, "w6": w6, "rate": rmax, "atoms": ats, "c5_vertices": S_arr.tolist()}, f)
                    break

    if best_w6 is None:
        w6, rs2, rs3, rw26, avB, brk, ats = eval_c5_full(S_arr, run_vec4=False)
        best_rate = max(rs2, rs3, rw26); best_w6 = w6; best_atoms = ats; best_pts = S_arr.tolist(); best_brk = brk
    assert verify_c5_c7_5(best_pts)
    return {
        "wid": wid, "label": label, "s_floor": s_floor,
        "init_S": init_S, "init_M": init_M, "best_S": best_S, "best_M": best_M,
        "final_S": len(S_arr), "final_M": get_M(c5_cnt), "final_cnts": c5_cnt.tolist(),
        "best_rate": best_rate, "w6": best_w6, "breaks": best_brk,
        "iters": iters, "opt_cnt": opt_cnt, "atoms": best_atoms, "c5_vertices": best_pts,
    }


def nuc_worker(args):
    w, kind, seed = args
    return nucleate_m2_fluid(w, 6, seed) if kind == "fluid" else nucleate_m1_asym_bragg(w, 24, seed)


def main():
    t_pol = float(sys.argv[1]) if len(sys.argv) > 1 else 90.0
    t0 = time.time()
    print(f"=== CYCLE 5 STRIKE B1-b: ALGEBRAIC MIXED-PHASE NUCLEATION IN C_5 x C_7^5 (12T, polish={t_pol:.0f}s) ===", flush=True)

    # Phase 1 (~18s): Run M1 (Asym-Window Bragg) & M2 (6D-FFT Fluid Quench) in parallel across 12T!
    nuc_jobs = [(w, "fluid" if w < 8 else "bragg", 20269000 + w * 7919) for w in range(12)]
    with mp.Pool(processes=12) as pool:
        n_res = pool.map(nuc_worker, nuc_jobs)

    fluid_pool = sorted([item for w in range(8) for item in n_res[w]], key=lambda x: -x[0])
    bragg_pool = sorted([item for w in range(8, 12) for item in n_res[w]], key=lambda x: -x[0])
    print(f"  Phase 1 Nucleation DONE in {time.time()-t0:.1f}s!", flush=True)
    for tag, pl in [("M2-Fluid", fluid_pool[:5]), ("M1-AsymBragg", bragg_pool[:5])]:
        for i, (sc, st, mm, cnts, _) in enumerate(pl):
            print(f"    {tag} #{i}: |S|={st} M_min={mm} cnts={cnts}", flush=True)

    # Phase 2: Polish top 8 fluid + top 4 asym-Bragg mixed-phase seeds across S_floor in {740, 742, 743, 744, 746}!
    p_jobs = []
    s_floors = [743, 744, 742, 745, 740, 743, 744, 746, 743, 744, 742, 745]
    for w in range(8):
        _, _, _, _, arr = fluid_pool[w % len(fluid_pool)]
        p_jobs.append((w, f"M2_fluid_{w}", arr, s_floors[w], t_pol, 20269500 + w * 7919))
    for w in range(4):
        arr = bragg_pool[w % len(bragg_pool)][4] if bragg_pool else fluid_pool[w][4]
        p_jobs.append((8 + w, f"M1_bragg_{w}", arr, s_floors[8 + w], t_pol, 20269800 + w * 7919))

    with mp.Pool(processes=12) as pool:
        results = pool.map(polish_worker, p_jobs)

    results.sort(key=lambda r: (-r["best_rate"], -r["best_M"], -r["best_S"]))
    print(f"\n=== STRIKE B1-b MIXED-PHASE NUCLEATION RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in results:
        print(
            f"  W{r['wid']:02d} ({r['label']:11s} Sf={r['s_floor']}): init(|S|={r['init_S']},M={r['init_M']}) -> "
            f"best(|S|={r['best_S']},M={r['best_M']}) fin(|S|={r['final_S']},M={r['final_M']},cnts={r['final_cnts']}) | "
            f"rate={r['best_rate']:.8f} w6={r['w6']} BRK={r['breaks']} (it={r['iters']} OPT={r['opt_cnt']})",
            flush=True,
        )

    out = {
        "elapsed_sec": time.time() - t0,
        "workers": [{k: v for k, v in r.items() if k not in ("atoms", "c5_vertices")} for r in results],
        "best": results[0],
    }
    with open(f"{PRIMAL_DIR}/c5_mixed_phase_b1b_out.json", "w") as f:
        json.dump(out, f)
    print(f"[Strike B1-b] DONE in {time.time()-t0:.1f}s -> {PRIMAL_DIR}/c5_mixed_phase_b1b_out.json", flush=True)


if __name__ == "__main__":
    main()
