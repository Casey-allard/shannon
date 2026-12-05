#!/usr/bin/env python3
"""
FAST BREAKTHROUGH STRIKE:
1. Run exact CP-SAT on ALL distinct min_drop <= 3 symmetries of X_tandon (with B_5 aligned to X_tandon + cnt<=3!)
   against q2_b01 (b=9, forb=1098, min_drop=1!) and q2_b02 (b=10, forb=1240, min_drop=2!)!
2. ALSO generate 100 diverse 367-vertex B_5 crystals via K=2..3 phason CP-SAT and scan ALL 64.5M symmetries
   of EVERY ONE (6.45 BILLION 367-sets!) against q2_b01 (b=9) and q2_b02 (b=10) looking for ZERO-DROP (c=367)!!
"""
import json
import os
import time
import numpy as np
from ortools.sat.python import cp_model

from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, WAVE25_RATE, WAVE25_D10,
    build_c7_5_adj_table, encode5, decode5, verify_indep5_ids,
    load_exact_tandon_X, log, save_breakthrough
)
from calib_and_align import align_b5_to_ref367
from run_stage2_3_pipeline import load_cand_file
from track1c_breakthrough_hunter import run_sym_scan, apply_sym_coords
from strike_b9_b10_exact import eval_exact_deep_bpz


def solve_X_cpsat_full_soft(P0_ids, P1_ids, pts_real_X, X_ref_coords, perm, signs, shift,
                            adj_table, K_box=5, max_cnt=3, max_time=15.0):
    """Exact CP-SAT on rotated T(B_5_X) K_box + ALL cnt<=max_cnt vertices around T(X_ref) avoiding F_forb!"""
    m0 = np.zeros(16807, dtype=bool)
    for u in P0_ids: m0[adj_table[u]] = True
    m1 = np.zeros(16807, dtype=bool)
    for u in P1_ids: m1[adj_table[u]] = True
    forb = m0 & m1
    union = m0 | m1

    rot_ref = apply_sym_coords(X_ref_coords, perm, signs, shift)
    rot_ref_ids = [encode5(v) for v in rot_ref]
    cov = np.zeros(16807, dtype=np.int16)
    for u in rot_ref_ids:
        cov[adj_table[u]] += 1

    sgn = np.array([1.0 if s == 1 else -1.0 for s in signs], dtype=np.float64)
    sh = np.array(shift, dtype=np.float64)
    rot_pts = np.zeros_like(pts_real_X)
    for j in range(5):
        rot_pts[:, j] = (sgn[j] * pts_real_X[:, perm[j]] + sh[j]) % 7.0

    corners = np.array(np.unravel_index(np.arange(32), (2,) * 5)).T
    cand_set = set()
    for u in rot_ref_ids:
        if not forb[u]:
            cand_set.add(u)
    for u in np.where(cov <= max_cnt)[0]:
        if not forb[u]:
            cand_set.add(int(u))
    for m in range(len(rot_pts)):
        x = rot_pts[m]
        fl = np.floor(x)
        frac = x - fl
        d2 = np.sum((corners - frac[None, :]) ** 2, axis=1)
        for idx in np.argsort(d2)[:K_box]:
            v = tuple(int((fl[j] + corners[idx, j]) % 7) for j in range(5))
            vid = encode5(v)
            if not forb[vid]:
                cand_set.add(vid)

    cand_list = sorted(cand_set)
    c2i = {u: i for i, u in enumerate(cand_list)}
    M = len(cand_list)
    edges = []
    for i, u in enumerate(cand_list):
        for nb in adj_table[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))

    model = cp_model.CpModel()
    z = [model.NewBoolVar(f"x_{i}") for i in range(M)]
    for i, j in edges:
        model.Add(z[i] + z[j] <= 1)

    # First check feasibility of |X| >= 367 directly with hint!
    model.Add(sum(z) >= 367)
    model.Maximize(sum((1001 if not union[cand_list[i]] else 1000) * z[i] for i in range(M)))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = 32
    solver.parameters.linearization_level = 0
    st = solver.Solve(model)
    sname = solver.StatusName(st)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, sname, M
    X_ids = [cand_list[i] for i in range(M) if solver.Value(z[i]) == 1]
    assert verify_indep5_ids(X_ids, adj_table)
    return X_ids, sname, M


def generate_diverse_367_crystals(pts_real, base_ids, adj_table, n_target=60):
    """Generate diverse 367-vertex independent sets on B_5 K=2 (764 verts, 0.1s each!)"""
    corners = np.array(np.unravel_index(np.arange(32), (2,) * 5)).T
    cand_set = set(base_ids)
    for m in range(len(pts_real)):
        x = pts_real[m]; fl = np.floor(x); frac = x - fl
        d2 = np.sum((corners - frac[None, :]) ** 2, axis=1)
        for idx in np.argsort(d2)[:2]:
            cand_set.add(encode5(tuple(int((fl[j] + corners[idx, j]) % 7) for j in range(5))))
    cand_list = sorted(cand_set)
    c2i = {u: i for i, u in enumerate(cand_list)}
    M = len(cand_list)
    edges = []
    for i, u in enumerate(cand_list):
        for nb in adj_table[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))

    model = cp_model.CpModel()
    z = [model.NewBoolVar(f"z_{i}") for i in range(M)]
    for i, j in edges:
        model.Add(z[i] + z[j] <= 1)
    model.Add(sum(z) >= 367)

    rng = np.random.default_rng(20261205)
    crystals = []
    for k in range(n_target):
        # Random linear weights to hit different 367-vertex corners!
        w = rng.integers(-10, 11, size=M)
        model.Maximize(sum(int(w[i]) * z[i] for i in range(M)))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 1.5
        solver.parameters.num_search_workers = 16
        solver.parameters.linearization_level = 0
        st = solver.Solve(model)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            break
        sol = [cand_list[i] for i in range(M) if solver.Value(z[i]) == 1]
        assert len(sol) >= 367 and verify_indep5_ids(sol, adj_table)
        crystals.append([decode5(u) for u in sol])
        # Exclude exact same solution (force >= 2 differences)
        sol_idx = [c2i[u] for u in sol]
        model.Add(sum(z[i] for i in sol_idx) <= len(sol_idx) - 2)
    return crystals


def main():
    log("=== URGENT BREAKTHROUGH STRIKE: X_tandon min_drop=1/2 CP-SAT + 60-CRYSTAL 3.8B-SYMMETRY SCAN ===")
    coords, adj_table = build_c7_5_adj_table()
    al = json.load(open(ALIGN_JSON))
    pts_real_orig = np.array(al["pts_real"], dtype=np.float64)
    I_orig_ids = [encode5(tuple(v)) for v in al["I_orig"]]
    X_tandon = load_exact_tandon_X()
    al_X = align_b5_to_ref367(X_tandon)
    pts_real_X = np.array(al_X["pts_real"], dtype=np.float64)
    log(f"[Align B_5 to X_tandon] det={al_X['det']}, unique_sites={al_X['n_unique_sites']}/367, rank_hist={al_X['rank_hist']}")

    # 1. Exact CP-SAT c>=367 strike on X_tandon min_drop=1 (b=9) and min_drop=2 (b=10)!
    for fname in ["q2_b01_a367_367_b9.txt", "q2_b02_a367_367_b10.txt"]:
        fpath = os.path.join(BASE_DIR, "cands", fname)
        _, sets = load_cand_file(fpath)
        I0_ids = [encode5(v) for v in sets[0]]
        I1_ids = [encode5(v) for v in sets[1]]
        s0, s1 = set(sets[0]), set(sets[1])
        B_set = s0 & s1
        P0_c = sorted(s0 - B_set); P1_c = sorted(s1 - B_set)
        P0_ids = [encode5(v) for v in P0_c]; P1_ids = [encode5(v) for v in P1_c]

        summ, hits = run_sym_scan(2, len(B_set), [P0_c, P1_c], X_tandon, max_drop=3)
        log(f"\n[Strike {fname} with X_tandon] {summ}, hits={len(hits)}")
        seen_X = set()
        for hi, h in enumerate(hits):
            if h["D1"] == 0: continue
            rot_X = tuple(sorted(apply_sym_coords(X_tandon, h["perm"], h["signs"], h["shift"])))
            if rot_X in seen_X:
                continue
            seen_X.add(rot_X)
            for K_box, mcnt, tmax in [(4, 2, 10.0), (5, 3, 25.0)]:
                X_ids, sname, nV = solve_X_cpsat_full_soft(
                    P0_ids, P1_ids, pts_real_X, X_tandon,
                    h["perm"], h["signs"], h["shift"], adj_table, K_box=K_box, max_cnt=mcnt, max_time=tmax
                )
                log(f"  distinct_hit #{len(seen_X)} (raw dr={h['drop']} N={h['N']}) [K={K_box},cnt<={mcnt},V={nV}]: {sname} c={len(X_ids) if X_ids else 0}")
                if X_ids is not None and len(X_ids) >= 367:
                    m0 = np.zeros(16807, dtype=bool)
                    for u in P0_ids: m0[adj_table[u]] = True
                    m1 = np.zeros(16807, dtype=bool)
                    for u in P1_ids: m1[adj_table[u]] = True
                    nN = sum(1 for x in X_ids if not m0[x] and not m1[x])
                    nA = sum(1 for x in X_ids if m1[x] and not m0[x])
                    nD = sum(1 for x in X_ids if m0[x] and not m1[x])
                    assert sum(1 for x in X_ids if m0[x] and m1[x]) == 0
                    w5 = [len(B_set), nN, nA, nD, len(P0_c), len(P0_c), len(P1_c)]
                    i10 = len(B_set)**2 + len(P0_c)*(2*nN + nA + nD) + len(P1_c)*(nA + nD)
                    bpz_r, bpz_d = eval_exact_deep_bpz(w5)
                    log(f"  *** BOOM!! c=367 ACHIEVED!! w5={w5} I10={i10} deep_BPZ={bpz_r:.9f} [{bpz_d}] ***")
                    if bpz_r > WAVE25_RATE or i10 >= WAVE25_D10:
                        ev = {
                            "w5": w5, "a0": len(I0_ids), "a1": len(I1_ids), "c": len(X_ids), "drop": 0,
                            "I10_sym": i10, "I10_asym": i10, "rate_10": i10 ** 0.1,
                            "bpz_rate": bpz_r, "bpz_desc": bpz_d, "theta_rate": bpz_r,
                            "BEATS_WAVE25": True, "I0_ids": I0_ids, "I1_ids": I1_ids, "X_ids": X_ids
                        }
                        save_breakthrough(f"WINNER_{fname.replace('.txt','')}_h{len(seen_X)}", ev)
                    break

    # 2. Generate 60 diverse 367-crystals from B_5 K=2 (on BOTH I_orig AND X_tandon!) and scan 64.5M symmetries EACH!
    log("\n--- Generating diverse 367-crystals on B_5(I_orig) & B_5(X_tandon) for multi-billion symmetry scan ---")
    c_orig = generate_diverse_367_crystals(pts_real_orig, I_orig_ids, adj_table, n_target=40)
    c_Xt   = generate_diverse_367_crystals(pts_real_X, [encode5(v) for v in X_tandon], adj_table, n_target=40)
    all_crystals = c_orig + c_Xt
    log(f"Generated {len(all_crystals)} distinct 367-crystals ({len(c_orig)} from I_orig, {len(c_Xt)} from X_tandon)!")

    for fname in ["q2_b01_a367_367_b9.txt", "q2_b02_a367_367_b10.txt"]:
        fpath = os.path.join(BASE_DIR, "cands", fname)
        _, sets = load_cand_file(fpath)
        I0_ids = [encode5(v) for v in sets[0]]; I1_ids = [encode5(v) for v in sets[1]]
        s0, s1 = set(sets[0]), set(sets[1]); B_set = s0 & s1
        P0_c = sorted(s0 - B_set); P1_c = sorted(s1 - B_set)
        best_dr = 999
        zero_found = 0
        for ci, cr in enumerate(all_crystals):
            summ, hits = run_sym_scan(2, len(B_set), [P0_c, P1_c], cr, max_drop=1)
            dr = int(summ["min_drop"])
            if dr < best_dr:
                best_dr = dr
                log(f"  [{fname}] crystal #{ci}: NEW MIN_DROP={dr}, zero_drop={summ['zero_drop_hits']}")
            if int(summ["zero_drop_hits"]) > 0:
                zero_found += 1
                for h in hits[:3]:
                    if h["drop"] == 0:
                        X_c = apply_sym_coords(cr, h["perm"], h["signs"], h["shift"])
                        X_ids = [encode5(v) for v in X_c]
                        assert verify_indep5_ids(X_ids, adj_table)
                        w5 = [len(B_set), h["N"], h["counts"][2], h["counts"][1], len(P0_c), len(P0_c), len(P1_c)]
                        i10 = len(B_set)**2 + len(P0_c)*(2*h["N"] + h["counts"][2] + h["counts"][1]) + len(P1_c)*(h["counts"][2] + h["counts"][1])
                        bpz_r, bpz_d = eval_exact_deep_bpz(w5)
                        log(f"  *** ZERO-DROP 367-CRYSTAL HIT!! {fname} crystal #{ci}: w5={w5} I10={i10} deep_BPZ={bpz_r:.9f} [{bpz_d}] ***")
                        if bpz_r > WAVE25_RATE or i10 >= WAVE25_D10:
                            ev = {
                                "w5": w5, "a0": len(I0_ids), "a1": len(I1_ids), "c": 367, "drop": 0,
                                "I10_sym": i10, "I10_asym": i10, "rate_10": i10 ** 0.1,
                                "bpz_rate": bpz_r, "bpz_desc": bpz_d, "theta_rate": bpz_r,
                                "BEATS_WAVE25": True, "I0_ids": I0_ids, "I1_ids": I1_ids, "X_ids": X_ids
                            }
                            save_breakthrough(f"ZERODROP_{fname.replace('.txt','')}_c{ci}", ev)
        log(f"[{fname} 80-crystal 5.16B-symmetry scan DONE] best_min_drop={best_dr}, zero_drop_crystals={zero_found}")


if __name__ == "__main__":
    main()
