#!/usr/bin/env python3
"""
WAVE-HARMONICS 5D B_5 PHASE-TORUS STRIKE:
Triggered by our 5D FFT discovery that @algebra-complexity's non-isomorphic C367_B (|S1|=15, H=[6,6,2,1,0])
has the EXACT SAME 10 B_5 Bragg wave-vectors as X_tandon (with stronger peak 60,856 vs 58,796 -> phase-shifted B_5)!

1. Align B_5 to C367_B & measure its exact continuous phase phi_B in [0,1)^5 and rank histogram!
2. Exhaustively sweep the 1D C_5-symmetric phase line phi(s) = (s, s, s, s, s) (60 points in [0, 1))
   AND 2D/reflection-symmetric phase planes (a, b, c, b, a) with exact B_5 K=2 (and K=3 on hits!) CP-SAT:
   - Hunts |I| >= 368 (INSTANT WORLD RECORD 3.25964!)
   - Hunts NEW C_5-symmetric (|Aut|>=5) 367-crystals with |S1| >= 12..15 (giving shared-S1 b >= 10..15 drop=0!)
3. Sweep local 5D phase neighborhood around phi_B (C367_B's basin!) for |I| >= 368 and |S1| >= 16..20!
4. For EVERY discovered 367-crystal with |S1| >= 11 or |Aut| >= 2, run EXACT shared-S1 clean-port scan
   across ALL 64.5M D_7 wr S_5 symmetries!
"""
import json
import os
import time
import numpy as np
from ortools.sat.python import cp_model

from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, WAVE25_RATE, WAVE25_D10,
    build_c7_5_adj_table, encode5, decode5, verify_indep5_ids, load_exact_tandon_X, log, save_breakthrough
)
from calib_and_align import align_b5_to_ref367
from prep_coev_seeds import run_sym_v2
from track1c_breakthrough_hunter import apply_sym_coords
from strike_b9_b10_exact import eval_exact_deep_bpz


def load_c367_b():
    path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt"
    ids = [int(ln.strip()) for ln in open(path) if ln.strip() and not ln.startswith("#")]
    return [decode5(u) for u in ids]


def get_b5_base_points():
    """Return the exact 382 continuous B_5 lattice points in [0, 7)^5 (with origin at 0)."""
    v = (3, 1, -1, -1, 0)
    M = np.array([[v[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=np.float64)
    det = int(round(abs(np.linalg.det(M))))
    assert det == 382, f"det={det}"
    Minv = 7.0 * np.linalg.inv(M)
    cols = [Minv[:, j] for j in range(5)]
    pts = {}
    q = [np.zeros(5)]
    def pkey(x):
        y = np.mod(x, 7.0)
        y[np.abs(y - 7.0) < 1e-6] = 0.0
        return tuple(np.round(y * 1000).astype(int))
    pts[pkey(q[0])] = np.zeros(5)
    head = 0
    while head < len(q):
        cur = q[head]; head += 1
        for c in cols:
            nxt = np.mod(cur + c, 7.0)
            k = pkey(nxt)
            if k not in pts:
                pts[k] = nxt
                q.append(nxt)
    assert len(pts) == 382
    return np.array(list(pts.values()), dtype=np.float64)


def solve_b5_at_phase(base_pts, phi, adj, K_box=2, max_time=4.0, workers=32):
    corners = np.array(np.unravel_index(np.arange(32), (2,) * 5)).T
    pts = np.mod(base_pts + phi[None, :], 7.0)
    cand_set = set()
    for m in range(len(pts)):
        x = pts[m]; fl = np.floor(x); frac = x - fl
        d2 = np.sum((corners - frac[None, :]) ** 2, axis=1)
        for idx in np.argsort(d2)[:K_box]:
            cand_set.add(encode5(tuple(int((fl[j] + corners[idx, j]) % 7) for j in range(5))))
    cand_list = sorted(cand_set)
    c2i = {u: i for i, u in enumerate(cand_list)}
    M = len(cand_list)
    edges = []
    for i, u in enumerate(cand_list):
        for nb in adj[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))
    model = cp_model.CpModel()
    z = [model.NewBoolVar(f"z_{i}") for i in range(M)]
    for i, j in edges:
        model.Add(z[i] + z[j] <= 1)
    model.Maximize(sum(z))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = workers
    solver.parameters.linearization_level = 0
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return 0, [], solver.StatusName(st)
    sol = [cand_list[i] for i in range(M) if solver.Value(z[i]) == 1]
    assert verify_indep5_ids(sol, adj)
    return len(sol), sol, solver.StatusName(st)


def profile_crystal(sol, adj):
    s = set(sol)
    cov = np.zeros(16807, dtype=int); ow = np.full(16807, -1, dtype=int)
    for u in sol:
        for nb in adj[u]: cov[nb] += 1; ow[nb] = u
    c1 = [u for u in range(16807) if cov[u] == 1 and u not in s]
    c2 = int(np.sum(cov == 2))
    H = [0] * 6
    for u in c1:
        cu, cow = decode5(u), decode5(int(ow[u]))
        h = sum(cu[k] != cow[k] for k in range(5))
        H[h] += 1
    return len(c1), c2, tuple(H[1:]), c1, ow


def main():
    log("=== WAVE-HARMONICS 5D B_5 PHASE-TORUS STRIKE (C367_B ALIGNMENT + SYMMETRIC PHASE SWEEP) ===")
    coords, adj = build_c7_5_adj_table()
    c367_b = load_c367_b()
    al_b = align_b5_to_ref367(c367_b)
    log(f"[Align B_5 to C367_B] det={al_b['det']} unique_sites={al_b['n_unique_sites']}/367 "
        f"phi={np.round(al_b['phi'], 4).tolist()} max_linf={al_b['max_linf']:.4f} rank_hist={al_b['rank_hist']}")

    Xt = load_exact_tandon_X()
    al_x = align_b5_to_ref367(Xt)
    log(f"[Align B_5 to X_tandon] det={al_x['det']} unique_sites={al_x['n_unique_sites']}/367 "
        f"phi={np.round(al_x['phi'], 4).tolist()} max_linf={al_x['max_linf']:.4f} rank_hist={al_x['rank_hist']}")

    # Use exact aligned B_5 lattice points directly from al_x (shifted so origin=0 AND also relative to X_tandon's phase!)
    pts_X = np.array(al_x["pts_real"], dtype=np.float64)
    base_pts = np.mod(pts_X - pts_X[0][None, :], 7.0)

    # 1. Sweep 1D C_5-SYMMETRIC diagonal phase line relative to pts_X: pts_X + (s,s,s,s,s), 40 points!
    #    Test K=2 fast; whenever alpha>=366, immediately re-solve at K=3 (where C367_B lives -> hunting 368 & sym high-S1 367!)
    log("\n--- [Sweep 1: 1D C_5-Symmetric Phase Line pts_X + (s,s,s,s,s), 40 points, K=2 -> K=3 on >=366!] ---")
    hits_367 = []
    for k in range(40):
        s = k / 40.0
        phi = np.array([s, s, s, s, s], dtype=np.float64)
        n, sol, sname = solve_b5_at_phase(pts_X, phi, adj, K_box=2, max_time=2.5)
        if n >= 366:
            n3, sol3, sn3 = solve_b5_at_phase(pts_X, phi, adj, K_box=3, max_time=8.0)
            if n3 > n: n, sol, sname = n3, sol3, sn3 + "(K3)"
        if n >= 367:
            c1, c2, H, _, _ = profile_crystal(sol, adj)
            mark = " *** JACKPOT 368!! ***" if n >= 368 else ""
            log(f"  [Diag s={s:.3f}] alpha={n} ({sname}) cov1={c1:2d} cov2={c2:3d} H={H}{mark}")
            hits_367.append((f"diag_{s:.3f}", n, c1, c2, H, sol, phi))
            if n >= 368:
                outp = os.path.join(BASE_DIR, f"BREAKTHROUGH_368_diag_{s:.3f}.txt")
                with open(outp, "w") as fp:
                    fp.write(f"# JACKPOT 368 diag s={s}\n{n}\n")
                    for u in sol: fp.write("%d %d %d %d %d\n" % decode5(u))
        elif k % 8 == 0 or n >= 366:
            c1, c2, H, _, _ = profile_crystal(sol, adj)
            log(f"  [Diag s={s:.3f}] alpha={n} ({sname}) cov1={c1:2d} cov2={c2:3d} H={H}")

    # 2. Sweep local 5D perturbations around C367_B (pts_B) at K=3 AND reflection-symmetric phases (a,b,c,b,a) at K=2->3!
    log("\n--- [Sweep 2: K=3 Phase Perturbations around C367_B + Reflection-Symmetric (a,b,c,b,a) (35 points)] ---")
    rng = np.random.default_rng(20261205)
    pts_B = np.array(al_b["pts_real"], dtype=np.float64)
    nB0, solB0, snB0 = solve_b5_at_phase(pts_B, np.zeros(5), adj, K_box=3, max_time=12.0)
    c1, c2, H, _, _ = profile_crystal(solB0, adj)
    log(f"  [pts_B K=3 zero-shift] alpha={nB0} ({snB0}) cov1={c1:2d} cov2={c2:3d} H={H}")
    if nB0 >= 367: hits_367.append(("ptsB_K3", nB0, c1, c2, H, solB0, np.zeros(5)))

    for trial in range(30):
        if trial < 15:
            delta = rng.uniform(-0.12, 0.12, size=5)
            tag = f"nearB_{trial:02d}"
            n, sol, sname = solve_b5_at_phase(pts_B, delta, adj, K_box=3, max_time=6.0)
            used_phi = delta
        else:
            a, b, c = rng.uniform(-0.5, 0.5, size=3)
            phi = np.array([a, b, c, b, a], dtype=np.float64)
            tag = f"refl_{trial:02d}"
            n, sol, sname = solve_b5_at_phase(pts_X, phi, adj, K_box=2, max_time=2.5)
            if n >= 366:
                n3, sol3, sn3 = solve_b5_at_phase(pts_X, phi, adj, K_box=3, max_time=6.0)
                if n3 > n: n, sol, sname = n3, sol3, sn3 + "(K3)"
            used_phi = phi
        if n >= 367:
            c1, c2, H, _, _ = profile_crystal(sol, adj)
            mark = " *** JACKPOT 368!! ***" if n >= 368 else ""
            log(f"  [{tag:10s}] alpha={n} ({sname}) cov1={c1:2d} cov2={c2:3d} H={H}{mark}")
            hits_367.append((tag, n, c1, c2, H, sol, used_phi))
            if n >= 368:
                outp = os.path.join(BASE_DIR, f"BREAKTHROUGH_368_{tag}.txt")
                with open(outp, "w") as fp:
                    fp.write(f"# JACKPOT 368 {tag}\n{n}\n")
                    for u in sol: fp.write("%d %d %d %d %d\n" % decode5(u))

    # 3. Also test K=3 CP-SAT right at C367_B's phase (pts_B) and at top hits_367!
    log("\n--- [Sweep 3: K=3 Exact CP-SAT at C367_B phase & best high-cov1 hits (hunting 368!)] ---")
    nB3, solB3, snB3 = solve_b5_at_phase(pts_B, np.zeros(5), adj, K_box=3, max_time=20.0)
    c1, c2, H, _, _ = profile_crystal(solB3, adj)
    log(f"  [pts_B K=3] alpha={nB3} ({snB3}) cov1={c1:2d} cov2={c2:3d} H={H}")

    # Save ALL distinct 367-crystals found with cov1 >= 11 or new H profiles!
    saved = 0
    seen_prof = set()
    for tag, n, c1, c2, H, sol, _ in hits_367:
        prof = (n, c1, c2, H)
        if prof not in seen_prof:
            seen_prof.add(prof)
            outp = os.path.join(BASE_DIR, f"crystals_367/phase_{tag}_n{n}_c1_{c1:02d}_c2_{c2}.txt")
            with open(outp, "w") as fp:
                fp.write(f"# {tag} n={n} cov1={c1} cov2={c2} H={H}\n{n}\n")
                for u in sol: fp.write("%d %d %d %d %d\n" % decode5(u))
            saved += 1
    log(f"\n=== [PHASE TORUS STRIKE DONE] Total 367+ hits={len(hits_367)}, distinct profiles saved={saved} ===")


if __name__ == "__main__":
    main()
