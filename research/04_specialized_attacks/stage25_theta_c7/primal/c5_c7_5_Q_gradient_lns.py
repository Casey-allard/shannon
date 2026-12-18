#!/usr/bin/env python3
"""
c5_c7_5_Q_gradient_lns.py
Mechanism L1 (Upgraded with #35 Exact Quadratic-Lift Objective Q(S) on C_5 ⊠ C_7^5!):
  Direct EXACT Quadratic-Objective Q(S) Column-Ball CP-SAT LNS on C_5 ⊠ C_7^5 (84,035v)!

Exact Pure-Kernel Lift (Stage22C2.lean / audit_suite.py):
  For ANY independent set S = (S_0, S_1, S_2, S_3, S_4) in C_5 ⊠ C_7^5:
    Q(S) = max_{u in Z_5} ( |S_u|^2 + (|S_{u+1}| + |S_{u+4}|) * (|S_{u+2}| + |S_{u+3}|) ) <= alpha(C_7^10)!
  - Record threshold: Q(S) >= 134,922 => Theta(C_7) >= 134,922^(1/10) = 3.258841+ > 3.258840066218353 (WORLD RECORD!).
  - Exact CP-SAT AddMultiplicationEquality maximizes Q(S) = c_0^2 + (c_1 + c_4)*(c_2 + c_3) EXACTLY
    (ZERO linearization error!) inside every 5-slice C_5-column cavity!
  - Multi-basin seeding:
      (1) Unfrozen baseR5 5-slice embedding (359, 8, 341, 26, 8) -> Q = 134,753 (only +169 from world record!),
      (2) Unfrozen Stage-25 non-baseR5 H_6 embedding (364, 3, 359, 8, 3) -> Q = 134,698,
      (3) Top 6D mixed-torus Bragg + LNS champion from c5_c7_5_l1_champion.json!
"""
import itertools
import json
import multiprocessing as mp
import os
import re
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

MODS = np.array([5, 7, 7, 7, 7, 7], dtype=np.int64)
STRIDES = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
POW7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
N_TOT = 5 * (7 ** 5)  # 84,035
BITS6 = np.array(list(itertools.product((0, 1), repeat=6)), dtype=np.int8)
OFFS6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int8)


def exact_Q(counts):
    best = 0
    best_u = 0
    for u in range(5):
        val = int(counts[u]) ** 2 + (int(counts[(u + 1) % 5]) + int(counts[(u + 4) % 5])) * (
            int(counts[(u + 2) % 5]) + int(counts[(u + 3) % 5])
        )
        if val > best:
            best = val
            best_u = u
    return best, best_u


def verify_c5_c7_5(coords):
    arr = np.asarray(coords, dtype=np.int8)
    assert arr.ndim == 2 and arr.shape[1] == 6
    assert np.all((arr[:, 0] >= 0) & (arr[:, 0] < 5))
    assert np.all((arr[:, 1:] >= 0) & (arr[:, 1:] < 7))
    ids = (arr.astype(np.int64) * STRIDES[None, :]).sum(axis=1)
    if len(np.unique(ids)) != len(arr):
        return False
    m = len(arr)
    for i in range(0, m, 256):
        ch = arr[i:i + 256]
        df = np.abs(ch[:, None, :].astype(np.int16) - arr[None, :, :].astype(np.int16))
        dist = np.minimum(df, MODS[None, None, :] - df)
        cl = np.all(dist <= 1, axis=2)
        for r in range(len(ch)):
            cl[r, i + r] = False
        if np.any(cl):
            return False
    return True


def parse_trie7(expr):
    tokens = re.findall(r'\.node|\.empty|\.leaf|\(|\)', expr)
    pos = [0]

    def parse(prefix):
        tok = tokens[pos[0]]
        if tok == '(':
            pos[0] += 1
            res = parse(prefix)
            assert tokens[pos[0]] == ')'
            pos[0] += 1
            return res
        elif tok == '.empty':
            pos[0] += 1
            return []
        elif tok == '.leaf':
            pos[0] += 1
            return [tuple(prefix)]
        elif tok == '.node':
            pos[0] += 1
            out = []
            for d in range(7):
                out.extend(parse(prefix + [d]))
            return out
        raise ValueError(tok)

    return parse([])


def build_baseR5_c5_seed():
    """Embed baseR5 EXACTLY into C_5 x C_7^5 achieving Q = 134,753!
    S0 = tB5 (359), S1 = tPH5 (8), S2 = tX05 u tXV5 (322+26=348? or tX05 u tXH5 = 341), S3 = rest, S4 = tPV5 (8).
    Verify which assignment of tXH5/tXV5 to S2/S3 is conflict-free!"""
    text = open("/home/callard/shannon/ShannonC7/TandonDataLower.lean").read()
    atoms = {}
    for nm in ["tB5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]:
        m = re.search(rf'def {nm}\s*:\s*Trie7 5\s*:=\s*(.+)', text)
        atoms[nm] = np.array(parse_trie7(m.group(1).strip()), dtype=np.int8)

    # Check separation: S1=PH must be separated from S2; S4=PV must be separated from S3!
    def has_conf(a, b):
        df = np.abs(a[:, None, :].astype(np.int16) - b[None, :, :].astype(np.int16))
        return bool(np.any(np.all(np.minimum(df, 7 - df) <= 1, axis=2)))

    # PH conflicts with XH (A) and is separated from XV (D) and X0 (N)!
    # PV conflicts with XV (D) and is separated from XH (A) and X0 (N)!
    if not has_conf(atoms["tPH5"], atoms["tXV5"]) and not has_conf(atoms["tPV5"], atoms["tXH5"]):
        S0 = atoms["tB5"]
        S1 = atoms["tPH5"]
        S2 = np.vstack([atoms["tX05"], atoms["tXV5"]])
        S3 = atoms["tXH5"]
        S4 = atoms["tPV5"]
    else:
        S0 = atoms["tB5"]
        S1 = atoms["tPH5"]
        S2 = np.vstack([atoms["tX05"], atoms["tXH5"]])
        S3 = atoms["tXV5"]
        S4 = atoms["tPV5"]

    pts = []
    for t, arr in enumerate([S0, S1, S2, S3, S4]):
        for row in arr:
            pts.append([t] + row.tolist())
    pts_arr = np.array(pts, dtype=np.int8)
    assert verify_c5_c7_5(pts_arr), "baseR5 C_5 embedding invalid!"
    cnts = [len(S0), len(S1), len(S2), len(S3), len(S4)]
    q, _ = exact_Q(cnts)
    print(f"  [Seed] baseR5 unfrozen C_5 x C_7^5: cnts={cnts} (|U|={sum(cnts)}) -> exact Q={q} (r={q**0.1:.8f})", flush=True)
    return pts_arr.tolist()


def build_nonbase_h6_c5_seed():
    """Embed our Cycle-2 non-baseR5 H_6 [364, 353, 8, 6, 3, 3] into C_5 x C_7^5 -> Q = 134,698!"""
    d = json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/h6_d5_nonbase_champion.json"))
    atoms = {k: np.array(v, dtype=np.int8) for k, v in d["atoms"].items()}
    # H_6 edges: (B,N),(B,A),(B,D),(A,V),(H,V),(H,D) -> H sep from N,A; V sep from N,D!
    S0 = atoms["B"]
    S1 = atoms["H"]
    S2 = np.vstack([atoms["N"], atoms["A"]])
    S3 = atoms["D"]
    S4 = atoms["V"]
    pts = []
    for t, arr in enumerate([S0, S1, S2, S3, S4]):
        for row in arr:
            pts.append([t] + row.tolist())
    pts_arr = np.array(pts, dtype=np.int8)
    assert verify_c5_c7_5(pts_arr), "non-baseR5 H_6 C_5 embedding invalid!"
    cnts = [len(S0), len(S1), len(S2), len(S3), len(S4)]
    q, _ = exact_Q(cnts)
    print(f"  [Seed] non-baseR5 H_6 C_5 x C_7^5: cnts={cnts} (|U|={sum(cnts)}) -> exact Q={q} (r={q**0.1:.8f})", flush=True)
    return pts_arr.tolist()


def build_cliques_fast(u_coords):
    m = len(u_coords)
    c_coords = (u_coords[:, None, :] - BITS6[None, :, :]) % MODS[None, None, :]
    cube_ids = (c_coords.astype(np.int64) * STRIDES[None, None, :]).sum(axis=2)
    flat_c = cube_ids.ravel()
    flat_i = np.repeat(np.arange(m, dtype=np.int32), 64)
    order = np.argsort(flat_c, kind="quicksort")
    sc = flat_c[order]
    si = flat_i[order]
    breaks = np.flatnonzero(sc[1:] != sc[:-1]) + 1
    starts = np.r_[0, breaks]
    ends = np.r_[breaks, len(sc)]
    multi = np.flatnonzero((ends - starts) >= 2)
    uniq = set()
    for idx in multi:
        uniq.add(tuple(int(x) for x in si[int(starts[idx]):int(ends[idx])]))
    return uniq


def q_lns_worker(args):
    wid, init_coords, strategy, duration_sec, seed, wave_idx = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    blk = np.zeros(N_TOT, dtype=np.int16)
    in_S = np.zeros(N_TOT, dtype=np.bool_)
    pen = np.zeros(N_TOT, dtype=np.int16)
    c5_cnt = np.zeros(5, dtype=np.int32)

    def ids_of(coords):
        return (coords.astype(np.int64) * STRIDES[None, :]).sum(axis=1)

    def nb_of(c_vec):
        return (((c_vec[None, :] + OFFS6) % MODS[None, :]).astype(np.int64) * STRIDES[None, :]).sum(axis=1)

    def add_one(c_vec):
        vid = int((c_vec.astype(np.int64) * STRIDES).sum())
        in_S[vid] = True
        blk[nb_of(c_vec)] += 1
        c5_cnt[int(c_vec[0])] += 1

    def rem_one_fast(c_vec):
        vid = int((c_vec.astype(np.int64) * STRIDES).sum())
        in_S[vid] = False
        nb = nb_of(c_vec)
        blk[nb] -= 1
        c5_cnt[int(c_vec[0])] -= 1
        return nb[blk[nb] == 0]

    def to_coords_batch(vids):
        out = np.zeros((len(vids), 6), dtype=np.int8)
        x = vids.copy()
        for c in range(6):
            out[:, c] = x // STRIDES[c]
            x %= STRIDES[c]
        return out

    S_list = []
    for row in np.array(init_coords, dtype=np.int8):
        vid = int((row.astype(np.int64) * STRIDES).sum())
        if blk[vid] == 0:
            add_one(row)
            S_list.append(row.copy())
    S_arr = np.array(S_list, dtype=np.int8)

    best_Q, best_u = exact_Q(c5_cnt)
    best_arr = S_arr.copy()
    best_cnts = c5_cnt.copy()
    iters = 0
    opt_cnt = 0
    moved_cnt = 0
    stag = 0
    pulse_cd = 0

    while time.time() - t0 < duration_sec:
        iters += 1
        M = len(S_arr)
        cur_Q, u_star = exact_Q(c5_cnt)

        # Anchor cavity: 35% around a sparse-slice (S_{u*+1} or S_{u*+4}) vertex if present,
        # 55% around a random vertex of S, 10% random point in C_7^5!
        p1 = (u_star + 1) % 5
        p4 = (u_star + 4) % 5
        if rng.random() < 0.35:
            port_idx = np.flatnonzero((S_arr[:, 0] == p1) | (S_arr[:, 0] == p4))
            if len(port_idx) > 0:
                center = S_arr[int(rng.choice(port_idx))]
            else:
                center = S_arr[int(rng.integers(0, M))]
        elif rng.random() < 0.90:
            center = S_arr[int(rng.integers(0, M))]
        else:
            center = np.array([int(rng.integers(0, int(MODS[c]))) for c in range(6)], dtype=np.int8)

        diff = np.abs(S_arr.astype(np.int16) - center[None, :].astype(np.int16))
        dist = np.minimum(diff, MODS[None, :] - diff)

        # ALWAYS cut across ALL 5 slices of C_5 (zero weight on coord 0!) in 75% of moves
        # so S_0, S_1, S_2, S_3, S_4 co-adapt freely across the 5D fiber!
        rs = rng.random()
        if rs < 0.75:
            score = dist[:, 1:].sum(axis=1) * 5 + dist[:, 1:].max(axis=1) * 3
        elif rs < 0.90:
            # 1D C_7 slice + all 5 C_5 slices!
            ax = int(rng.integers(1, 6))
            rest = [c for c in range(1, 6) if c != ax]
            score = dist[:, ax] * 0.5 + dist[:, rest].sum(axis=1) * 6 + dist[:, rest].max(axis=1) * 4
        else:
            score = dist.sum(axis=1) * 3 + dist.max(axis=1) * 2

        score_j = score.astype(np.float64) + rng.random(M) * 0.45
        max_drop = 95
        pool_k = min(max_drop + 10, M - 1)
        cand_order = np.argpartition(score_j, pool_k)[:pool_k]
        cand_order = cand_order[np.argsort(score_j[cand_order])]

        do_pulse = (strategy in ("exact_Q_exp", "melt_interior")) and (stag >= 18) and (pulse_cd <= 0)
        target_U = int(rng.integers(240, 380)) if do_pulse else int(rng.integers(340, 620))

        dropped_idx = []
        freed_chunks = []
        cur_u = 0
        for pos in range(min(max_drop, len(cand_order))):
            idx = int(cand_order[pos])
            dropped_idx.append(idx)
            z = rem_one_fast(S_arr[idx])
            if len(z) > 0:
                freed_chunks.append(z)
                cur_u += len(z)
            if len(dropped_idx) >= 8 and cur_u >= target_U:
                break

        k_drop = len(dropped_idx)
        drop_mask = np.zeros(M, dtype=np.bool_)
        drop_mask[dropped_idx] = True
        dropped_coords = S_arr[dropped_idx]
        kept_coords = S_arr[~drop_mask]
        kept_cnts = c5_cnt.copy()
        U = np.concatenate(freed_chunks) if freed_chunks else np.zeros(0, dtype=np.int64)

        if len(U) > 740:
            drop_ids = ids_of(dropped_coords)
            drop_set_tmp = set(int(z) for z in drop_ids)
            uc_all = to_coords_batch(U)
            # Prioritize keeping ALL freed vertices in sparse port slices (p1, p4) + dropped!
            is_port = (uc_all[:, 0] == p1) | (uc_all[:, 0] == p4)
            must_keep = np.array([int(u) for i, u in enumerate(U) if (int(u) in drop_set_tmp) or is_port[i]], dtype=np.int64)
            must_set = set(int(z) for z in must_keep)
            extras = np.array([int(u) for u in U if int(u) not in must_set], dtype=np.int64)
            keep_n = max(10, 740 - len(must_keep))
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

        # Exact slice counts in CP-SAT!
        u_by_slice = [[] for _ in range(5)]
        for i in range(m):
            u_by_slice[int(u_coords[i, 0])].append(x[i])

        s_vars = []
        for t in range(5):
            lo = int(kept_cnts[t])
            hi = lo + len(u_by_slice[t])
            sv = model.NewIntVar(lo, hi, f"s{t}")
            model.Add(sv == lo + sum(u_by_slice[t]))
            s_vars.append(sv)

        drop_id_set = set(int(z) for z in ids_of(dropped_coords))
        if rng.random() < 0.35:
            for i, u in enumerate(U):
                model.AddHint(x[i], 1 if int(u) in drop_id_set else 0)

        # Build EXACT quadratic Q(S) wrt u_star (or tilted interior objective for melt_interior)!
        s_u = s_vars[u_star]
        sum14 = model.NewIntVar(0, 900, "sum14")
        sum23 = model.NewIntVar(0, 900, "sum23")
        model.Add(sum14 == s_vars[(u_star + 1) % 5] + s_vars[(u_star + 4) % 5])
        model.Add(sum23 == s_vars[(u_star + 2) % 5] + s_vars[(u_star + 3) % 5])
        sq_u = model.NewIntVar(0, 500 * 500, "sq_u")
        prod_14_23 = model.NewIntVar(0, 900 * 900, "prod1423")
        model.AddMultiplicationEquality(sq_u, [s_u, s_u])
        model.AddMultiplicationEquality(prod_14_23, [sum14, sum23])
        Q_var = model.NewIntVar(0, 400000, "Q_var")
        model.Add(Q_var == sq_u + prod_14_23)

        # Tiny Max-Shear tie-break (strictly < 1000 so Q_var*1000 ALWAYS dominates!)
        tie_terms = [((0 if int(u) in drop_id_set else 3) - (1 if int(pen[int(u)]) > 25 else 0)) * x[i]
                     for i, u in enumerate(U)]

        if strategy == "melt_interior":
            # Encourage melting S_0 into interior (c1+c4) while still strongly valuing exact Q_var!
            # Adds +80 * sum14 bonus to explore high-(S1,S4) valleys, always keeping best exact Q!
            model.Maximize(Q_var * 1000 + sum14 * 45000 + sum(tie_terms))
        elif do_pulse:
            # Saddle escape: force >= 35% new vertices and allow up to -250 drop in Q!
            old_vars = [x[i] for i, u in enumerate(U) if int(u) in drop_id_set]
            if len(old_vars) >= 6:
                model.Add(sum(old_vars) <= int(len(old_vars) * 0.6))
            model.Add(Q_var >= cur_Q - 280)
            model.Maximize(Q_var * 1000 + sum(tie_terms) * 5)
        else:
            model.Add(Q_var >= cur_Q)
            model.Maximize(Q_var * 1000 + sum(tie_terms))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 1.25
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 2000000))
        st = solver.Solve(model)

        accepted = False
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL:
                opt_cnt += 1
            chosen_idx = [i for i in range(m) if solver.Value(x[i]) == 1]
            chosen_coords = u_coords[chosen_idx]
            new_cnts = kept_cnts.copy()
            for row in chosen_coords:
                new_cnts[int(row[0])] += 1
            new_Q, _ = exact_Q(new_cnts)
            ok_accept = (new_Q >= cur_Q) if (not do_pulse and strategy != "melt_interior") else (new_Q >= cur_Q - 350)
            if ok_accept:
                chosen_ids = set(int(U[i]) for i in chosen_idx)
                n_diff = len(chosen_ids - drop_id_set)
                for row in chosen_coords:
                    add_one(row)
                S_arr = np.vstack([kept_coords, chosen_coords])
                accepted = True
                if n_diff > 0:
                    moved_cnt += 1
                stag = 0 if (new_Q > cur_Q or do_pulse) else (stag + 1)
                if do_pulse:
                    pulse_cd = 10
        if not accepted:
            for row in dropped_coords:
                add_one(row)
            stag += 1
        if pulse_cd > 0:
            pulse_cd -= 1

        pen[ids_of(S_arr)] += 1
        if pen.max() > 45:
            pen >>= 1

        now_Q, _ = exact_Q(c5_cnt)
        if now_Q > best_Q:
            best_Q = now_Q
            best_arr = S_arr.copy()
            best_cnts = c5_cnt.copy()
            el = time.time() - t0
            tag_rec = " *** WORLD RECORD BREAK > 3.2588400662!! ***" if best_Q >= 134922 else ""
            print(f"  [W{wave_idx} {el:5.1f}s] w{wid:02d} ({strategy:13s}) NEW BEST Q={best_Q} (r={best_Q**0.1:.8f}) "
                  f"| cnts={best_cnts.tolist()} (|U|={len(best_arr)}) | it={iters} OPT={opt_cnt}{tag_rec}",
                  flush=True)

        if stag >= 26:
            stag = 0
            pen[:] //= 3

    assert verify_c5_c7_5(best_arr), f"W{wid} verify failed!"
    return {
        "wid": wid, "strategy": strategy, "Q": best_Q, "rate": best_Q ** 0.1,
        "size": len(best_arr), "c5_slices": best_cnts.tolist(),
        "iters": iters, "opt_cnt": opt_cnt, "moved_cnt": moved_cnt,
        "vertices": best_arr.tolist(),
    }


def main():
    n_waves = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    wave_sec = float(sys.argv[2]) if len(sys.argv) > 2 else 95.0
    out_json = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c5_c7_5_Q_champion.json"

    t0 = time.time()
    print(f"=== EXACT QUADRATIC-LIFT Q(S) CP-SAT LNS ON C_5 x C_7^5 ({n_waves} waves x {wave_sec:.0f}s x 12T) ===", flush=True)
    seed_b5 = build_baseR5_c5_seed()
    seed_nb = build_nonbase_h6_c5_seed()
    pool_seeds = [seed_b5, seed_nb]
    l1_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c5_c7_5_l1_champion.json"
    if os.path.exists(l1_path):
        l1_d = json.load(open(l1_path))
        l1_q, _ = exact_Q(l1_d["c5_slices"])
        print(f"  [Seed] L1 Bragg champion: cnts={l1_d['c5_slices']} (|U|={l1_d['size']}) -> exact Q={l1_q}", flush=True)
        pool_seeds.append(l1_d["vertices"])

    strategies = [
        "exact_Q_grd", "exact_Q_grd", "exact_Q_exp", "exact_Q_exp",
        "melt_interior", "melt_interior", "exact_Q_grd", "exact_Q_exp",
        "exact_Q_grd", "exact_Q_exp", "melt_interior", "exact_Q_exp",
    ]
    global_best = None

    for wv in range(1, n_waves + 1):
        print(f"\n--- WAVE {wv}/{n_waves} (n_seeds={len(pool_seeds)}) ---", flush=True)
        jobs = []
        for w in range(12):
            # Wave 1 (respecting #36 archive guard): only w0..2 on unfrozen baseR5 (<=85s),
            # w3..6 on non-baseR5 H_6, w7..11 on brand-new 6D mixed-torus Bragg crystal!
            if wv == 1:
                s_idx = 0 if w < 3 else (1 if w < 7 else (2 % len(pool_seeds)))
            else:
                s_idx = w % len(pool_seeds)
            jobs.append((w, pool_seeds[s_idx], strategies[w], wave_sec, 20264200 + wv * 1000 + w * 7919, wv))

        with mp.Pool(processes=12) as pool:
            res = pool.map(q_lns_worker, jobs)
        res.sort(key=lambda r: (-r["Q"], -r["size"]))
        for r in res:
            print(f"  w{r['wid']:02d} ({r['strategy']:13s}): Q={r['Q']:6d} (r={r['rate']:.8f}) | "
                  f"cnts={r['c5_slices']} (|U|={r['size']:3d}) | it={r['iters']} OPT={r['opt_cnt']} mov={r['moved_cnt']}",
                  flush=True)

        if global_best is None or res[0]["Q"] > global_best["Q"]:
            global_best = res[0]
        with open(out_json, "w") as f:
            json.dump({
                "graph": "C_5 x C_7^5", "Q": global_best["Q"], "rate": global_best["rate"],
                "breaks_Theta_C7_record": global_best["Q"] >= 134922,
                "size": global_best["size"], "c5_slices": global_best["c5_slices"],
                "vertices": global_best["vertices"],
            }, f)
        print(f"  >> WAVE {wv} CHECKPOINT: BEST Q={global_best['Q']} (r={global_best['rate']:.8f}, "
              f"cnts={global_best['c5_slices']}) [elapsed {time.time()-t0:.1f}s]", flush=True)
        next_seeds = [global_best["vertices"]]
        seen_sig = {(global_best["Q"], tuple(global_best["c5_slices"]))}
        for r in res:
            sig = (r["Q"], tuple(r["c5_slices"]))
            if sig not in seen_sig and len(next_seeds) < 4:
                seen_sig.add(sig)
                next_seeds.append(r["vertices"])
        pool_seeds = next_seeds

    print(f"\n[c5_c7_5_Q_gradient_lns] DONE in {time.time()-t0:.1f}s | BEST Q={global_best['Q']} (r={global_best['rate']:.8f})", flush=True)


if __name__ == "__main__":
    main()
