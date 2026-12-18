#!/usr/bin/env python3
"""
Cycle 5 PRIORITY #0 — ESCAPE L1 PHASE 5 (12-THREAD EXACT CP-SAT FOR 10D RECORD BREAK!):
  Proved in Phase 4 that for R10A (Wave26's 10D base w10=[129601,105709,12236,16744,5152,5152]):
    Using baseR5_X's 2 clean self-ports Hx={u1,u2} subset N, Vx={w1,w2} subset A:
      - Vx subset A is separated from BOTH H and N => (Vx, y) has ZERO conflicts with H_10!
      - Hx subset N only double-hits when y in N[H] cap N[V]!
      - Therefore ANY independent set Y in C_7^5 \ ((N[Hx] cap N[Vx]) u (N[H] cap N[V]))
        (15,607 legal vertices for h_x=2; 15,747 for h_x=1!) of size |Y| = 367 IMMEDIATELY gives
        a 100% VALID, ZERO-DOUBLE-HIT 10D H_6(10) realization R10A* with:
          |X_10| = 134,689 + h_x^2  (+1 or +4!),
          N_10  >= 105,709 + up to +130,
          strictly beating R10A's s2a (3.25880479 -> 3.258810+) & abs_S3b (3.25881533 -> 3.258821+)
          => STRICTLY BREAKING 3.258840066218353 THROUGH Wave26Lower!

  Even stronger: we ALSO optimize soft-dh (allowing 1..4 double-hits if |Y|=367 + high N_gain
  STILL strictly beats R10A's s2a = 3.25880479!), AND test decoupling Y_L and Y_R!
  12 CPU workers run Global 2-Slice + 2x3-Tube + Deep 5D-Ball CP-SAT on G_clean = C_7^5[dh==0]!
"""
import itertools, json, sys, time
import multiprocessing as mp
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from escape_l1_10d_scan import (
    parse_tandon_baseR5, ids5, closed_nb_mask, eval_cartesian_X10_against_HV10,
    ALL_C5, N5, POW7, OFFS5, PRIMAL_DIR, CERT_REC,
)
from escape_l1_phase4_x10star import compute_exact_y_10d_costs
from d5_det381_breaker import nb_of, verify_indep5, build_cliques5
from audit_suite import project_h6_s2a_concrete_lower_bound, project_h6_wave26_vec4_lower_bound


def worker_y_cpsat(args):
    wid, cfg_name, Hx_list, Vx_list, mode, allow_soft, init_vids, t_budget, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()
    R = parse_tandon_baseR5()
    X5 = np.vstack([R["N"], R["A"], R["D"]])
    Hx = np.array(Hx_list, dtype=np.int8)
    Vx = np.array(Vx_list, dtype=np.int8)
    forbid_y, dh, ng, ag, dg = compute_exact_y_10d_costs(R, Hx, Vx, mode=mode)

    # Legal pool: if not allow_soft, strictly dh == 0 (and not forbid_y); else not forbid_y!
    legal = (~forbid_y) & (dh == 0) if not allow_soft else (~forbid_y)

    in_S = np.zeros(N5, dtype=np.bool_)
    blk = np.zeros(N5, dtype=np.int16)
    for v in init_vids:
        if legal[v] and blk[v] == 0:
            in_S[v] = True
            blk[nb_of(int(v))] += 1

    # Greedy fill remaining legal vertices
    for v in np.flatnonzero(legal & (blk == 0)):
        if blk[v] == 0:
            in_S[v] = True
            blk[nb_of(int(v))] += 1

    def score_cur():
        vids = np.flatnonzero(in_S)
        sz = len(vids)
        tot_dh = int(dh[vids].sum())
        tot_ng = int(ng[vids].sum())
        # Net 10D gain: each Y vertex adds 2*h_x verts to X_10; each dh subtracts 1!
        # Wait: exact X_10 size = (367-h)^2 + 2*h*|Y| - tot_dh (Wait: |Y| contributes 2*h to X_10 when |Y|<=367!)
        net_x10 = (367 - len(Hx)) ** 2 + 2 * len(Hx) * sz - tot_dh
        return sz, tot_dh, tot_ng, net_x10

    best_sz, best_dh, best_ng, best_nx = score_cur()
    best_vids = np.flatnonzero(in_S).tolist()
    print(f"  [Y-W{wid:02d} {cfg_name:9s} {'soft' if allow_soft else 'HARD'}] init |Y|={best_sz} dh={best_dh} ng={best_ng} netX10={best_nx}", flush=True)

    pen = np.zeros(N5, dtype=np.int16)
    iters = 0; opt_cnt = 0
    while time.time() - t0 < t_budget:
        iters += 1
        S_ids = np.flatnonzero(in_S)
        M = len(S_ids)
        S_coords = ALL_C5[S_ids]

        rm = rng.random()
        if rm < 0.45:
            # 2-Slice slab x_a in {v, v+1}
            ax = int(rng.integers(0, 5)); v0 = int(rng.integers(0, 7))
            drop_ids = S_ids[(S_coords[:, ax] == v0) | (S_coords[:, ax] == (v0 + 1) % 7)]
        elif rm < 0.72:
            # 2x3 Torus Tube
            a, b = rng.choice(5, size=2, replace=False)
            v, w = int(rng.integers(0, 7)), int(rng.integers(0, 7))
            ma = (S_coords[:, a] == v) | (S_coords[:, a] == (v + 1) % 7)
            mb = (S_coords[:, b] == w) | (S_coords[:, b] == (w + 1) % 7) | (S_coords[:, b] == (w + 2) % 7)
            drop_ids = S_ids[ma & mb]
        else:
            # Ball anchored on dh>0 vertex (if soft) or random vertex
            if allow_soft and rng.random() < 0.65:
                bad_in = S_ids[dh[S_ids] > 0]
                center = ALL_C5[int(rng.choice(bad_in))] if len(bad_in) > 0 else S_coords[int(rng.integers(0, M))]
            else:
                center = S_coords[int(rng.integers(0, M))]
            diff = np.abs(S_coords.astype(np.int16) - center[None, :].astype(np.int16))
            dist = np.minimum(diff, 7 - diff)
            sc = dist.sum(axis=1) * 4 + dist.max(axis=1) * 3 + rng.random(M) * 0.6
            kd = int(rng.integers(65, 118))
            drop_ids = S_ids[np.argpartition(sc, min(kd, M - 1))[:min(kd, M - 1)]]

        if len(drop_ids) < 10:
            continue

        freed = []
        for v in drop_ids:
            in_S[v] = False
            nb = nb_of(int(v))
            blk[nb] -= 1
            z = nb[(blk[nb] == 0) & legal[nb]]
            if len(z) > 0:
                freed.append(z)
        U = np.concatenate(freed) if freed else np.zeros(0, dtype=np.int64)
        k_drop = len(drop_ids)
        if len(U) <= k_drop:
            for v in drop_ids:
                in_S[v] = True; blk[nb_of(int(v))] += 1
            continue
        if len(U) > 640:
            dset = set(int(z) for z in drop_ids)
            must = np.array([int(u) for u in U if int(u) in dset], dtype=np.int64)
            ext = np.array([int(u) for u in U if int(u) not in dset], dtype=np.int64)
            ext = rng.choice(ext, size=max(10, 640 - len(must)), replace=False)
            U = np.concatenate([must, ext])

        m = len(U)
        cliques = build_cliques5(ALL_C5[U])
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in cliques:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        dset = set(int(z) for z in drop_ids)
        h_x = len(Hx)
        if not allow_soft:
            model.Add(sum(x) >= k_drop)
            obj = sum((20000 + int(ng[int(U[i])]) * 180 + (0 if int(U[i]) in dset else 35) - min(30, int(pen[int(U[i])]))) * x[i] for i in range(m))
        else:
            # Maximize exact net_X10 = 2*h_x*|Y| - dh + N_gain!
            prev_net_drop = 2 * h_x * k_drop - int(dh[drop_ids].sum())
            model.Add(sum((2 * h_x - int(dh[int(U[i])])) * x[i] for i in range(m)) >= prev_net_drop)
            obj = sum(((2 * h_x - int(dh[int(U[i])])) * 10000 + int(ng[int(U[i])]) * 300 + (0 if int(U[i]) in dset else 40) - min(30, int(pen[int(U[i])]))) * x[i] for i in range(m))
        model.Maximize(obj)

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 1.2
        solver.parameters.num_search_workers = 1
        st = solver.Solve(model)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL: opt_cnt += 1
            ch = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
            for v in ch:
                in_S[v] = True; blk[nb_of(v)] += 1; pen[v] += 1
        else:
            for v in drop_ids:
                in_S[v] = True; blk[nb_of(int(v))] += 1
            continue

        if iters % 40 == 0: pen >>= 1

        sz, cur_dh, cur_ng, cur_nx = score_cur()
        if (cur_nx > best_nx) or (cur_nx == best_nx and cur_ng > best_ng):
            best_sz, best_dh, best_ng, best_nx = sz, cur_dh, cur_ng, cur_nx
            best_vids = np.flatnonzero(in_S).tolist()
            print(f"  [{time.time()-t0:4.1f}s] Y-W{wid:02d} ({cfg_name:8s} {'soft' if allow_soft else 'HARD'}) *** NEW BEST |Y|={sz} dh={cur_dh} ng={cur_ng} netX10={cur_nx} (it={iters}, OPT={opt_cnt}) ***", flush=True)
            if cur_nx > 134689:
                print(f"  !!! NET X_10 = {cur_nx} > 134,689 ACHIEVED IN Y-W{wid:02d} ({cfg_name}) !!!", flush=True)

    assert verify_indep5(best_vids)
    # Full exact 10D evaluation of this Y!
    Y = ALL_C5[best_vids]
    nbHx = closed_nb_mask(ids5(Hx)); nbVx = closed_nb_mask(ids5(Vx))
    hx_set = set(int(z) for z in ids5(Hx))
    Bx = np.array([row for row in X5 if int(ids5(row[None, :])[0]) not in hx_set], dtype=np.int8)
    y_ids = ids5(Y)
    assert int(np.count_nonzero(forbid_y[y_ids])) == 0
    Ny = Y[(~nbHx[y_ids]) & (~nbVx[y_ids])]
    Ay = Y[(~nbHx[y_ids]) & nbVx[y_ids]]
    Dy = Y[nbHx[y_ids] & (~nbVx[y_ids])]
    H10 = [(R["H"], R["N"]), (R["N"], R["H"])] if mode == "R10A" else [(R["H"], R["N"]), (R["N"], R["V"])]
    V10 = [(R["V"], R["N"]), (R["N"], R["V"])] if mode == "R10A" else [(R["V"], R["N"]), (R["N"], R["H"])]
    if mode == "R10A":
        X10_blk = [(Bx, Bx), (Hx, np.vstack([Ny, Ay])), (Vx, Dy), (Dy, Hx), (Ay, Vx), (Ny, Hx)]
    else:
        X10_blk = [(Bx, Bx), (Hx, np.vstack([Ny, Dy])), (Vx, Ay), (Dy, Vx), (Ay, Hx), (Ny, Vx)]
    ev = eval_cartesian_X10_against_HV10(X10_blk, H10, V10, f"W{wid:02d}_{cfg_name}", 129601, 5152, 5152)
    return {
        "wid": wid, "cfg": cfg_name, "allow_soft": allow_soft,
        "Y_size": best_sz, "dh": best_dh, "ng": best_ng, "netX10": best_nx,
        "iters": iters, "opt_cnt": opt_cnt, "eval_10d": ev,
        "Y_vertices": Y.tolist(),
    }


def main():
    t_sec = float(sys.argv[1]) if len(sys.argv) > 1 else 55.0
    t0 = time.time()
    print(f"=== CYCLE 5 ESCAPE L1 PHASE 5: 12-THREAD EXACT CP-SAT FOR 10D SELF-PORT Y ({t_sec:.0f}s) ===", flush=True)
    R = parse_tandon_baseR5()
    X5 = np.vstack([R["N"], R["A"], R["D"]])
    IH5 = np.vstack([R["B"], R["H"]])
    u1, w1 = [4, 3, 6, 4, 1], [5, 3, 6, 4, 2]
    u2, w2 = [5, 1, 4, 3, 6], [5, 0, 5, 3, 6]

    # Seed from Bx (365v ALREADY 100% inside dh==0!!), plus shifted X5 and IH5!
    x5_ids = ids5(X5).tolist()
    ih5_ids = ids5(IH5).tolist()
    jobs = [
        # 4 workers on P2_R10A HARD (dh == 0 strictly, target |Y| = 367 -> netX10 = 134,693!)
        (0,  "P2_R10A",  [u1, u2], [w1, w2], "R10A", False, x5_ids,  t_sec, 20261100),
        (1,  "P2_R10A",  [u1, u2], [w1, w2], "R10A", False, x5_ids,  t_sec, 20261111),
        (2,  "P2_R10A",  [u1, u2], [w1, w2], "R10A", False, ih5_ids, t_sec, 20261122),
        # 3 workers on P2_R10A SOFT (maximize netX10 = 133225 + 4*|Y| - dh + N_gain!)
        (3,  "P2_R10A",  [u1, u2], [w1, w2], "R10A", True,  x5_ids,  t_sec, 20261133),
        (4,  "P2_R10A",  [u1, u2], [w1, w2], "R10A", True,  x5_ids,  t_sec, 20261144),
        (5,  "P2_R10A",  [u1, u2], [w1, w2], "R10A", True,  ih5_ids, t_sec, 20261155),
        # 3 workers on P1a_R10A (h_x = 1, 15,747 legal verts! Target |Y| = 367 -> netX10 = 134,690!)
        (6,  "P1a_R10A", [u1],     [w1],     "R10A", False, x5_ids,  t_sec, 20261166),
        (7,  "P1a_R10A", [u1],     [w1],     "R10A", False, x5_ids,  t_sec, 20261177),
        (8,  "P1a_R10A", [u1],     [w1],     "R10A", True,  x5_ids,  t_sec, 20261188),
        # 3 workers on P1b_R10A (h_x = 1, 15,711 legal verts!)
        (9,  "P1b_R10A", [u2],     [w2],     "R10A", False, x5_ids,  t_sec, 20261199),
        (10, "P1b_R10A", [u2],     [w2],     "R10A", False, x5_ids,  t_sec, 20261210),
        (11, "P1b_R10A", [u2],     [w2],     "R10A", True,  x5_ids,  t_sec, 20261221),
    ]

    with mp.Pool(processes=12) as pool:
        results = pool.map(worker_y_cpsat, jobs)

    results.sort(key=lambda r: (-r["eval_10d"]["abs_s3b"], -r["netX10"]))
    print(f"\n=== ESCAPE L1 PHASE 5 RESULTS ({time.time()-t0:.1f}s) | R10A baseline s2a=3.25880479, abs_S3b=3.25881533 ===", flush=True)
    for r in results:
        ev = r["eval_10d"]
        beats_r10a = (ev["s2a"] > 3.25880479 + 1e-8) or (ev["abs_s3b"] > 3.25881533 + 1e-8)
        print(
            f"  Y-W{r['wid']:02d} ({r['cfg']:8s} {'soft' if r['allow_soft'] else 'HARD'}): "
            f"|Y|={r['Y_size']} dh={r['dh']:2d} netX10={r['netX10']:,} | w10={ev['w10']} | "
            f"s2a={ev['s2a']:.8f} abs_S3b={ev['abs_s3b']:.8f} | BEATS_R10A={beats_r10a} BRK={ev['breaks']} "
            f"(it={r['iters']} OPT={r['opt_cnt']})",
            flush=True,
        )

    out = {
        "elapsed_sec": time.time() - t0,
        "r10a_baseline": {"w10": [129601, 105709, 12236, 16744, 5152, 5152], "s2a": 3.25880479, "abs_s3b": 3.25881533},
        "workers": [{k: v for k, v in r.items() if k != "Y_vertices"} for r in results],
        "best_worker": results[0],
    }
    with open(f"{PRIMAL_DIR}/escape_l1_phase5_out.json", "w") as f:
        json.dump(out, f)
    print(f"[Escape L1 Phase 5] Saved -> {PRIMAL_DIR}/escape_l1_phase5_out.json", flush=True)


if __name__ == "__main__":
    main()
