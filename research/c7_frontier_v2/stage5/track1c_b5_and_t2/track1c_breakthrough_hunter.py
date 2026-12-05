#!/usr/bin/env python3
"""
STAGE 5 TRACK 1C — MASTER COUPLED B_5-REPLICA + 64.5M-AUTOMORPHISM BREAKTHROUGH HUNTER!
Combines:
  1. Exact B_5 K=2 (764 verts, 0.1s OPTIMAL!) & K=3 (1,146 verts) coupled 2-replica & 3-replica CP-SAT
     (including spatial-localized shadow-minimizing collective cavity moves + Hamming-4/5 diagonal shifts!)
  2. Blazing-fast C++20/OpenMP exhaustive 64,538,880-automorphism D_7 wr S_5 scanner (`sym_scan_x`, 0.08s/call!)
  3. Instant B_5 phason X-repair (turning drop=1..4 into drop=0, c=367 on rotated T(B_5)!)
  4. Exact Lean 4 pure-BPZ (S2a/S3b/K4a) + LB-S3-1 (I_10^asym) + LB-AC4 (I_3^dec) scoring & zero-edge verification!
"""
import json
import math
import os
import subprocess
import sys
import time
from datetime import datetime
import numpy as np
from ortools.sat.python import cp_model

from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, WAVE25_RATE, WAVE25_D10,
    build_c7_5_adj_table, build_b5_candidates, encode5, decode5,
    verify_indep5_ids, evaluate_triple, eval_pure_bpz_tower, log, save_breakthrough
)
from calib_and_align import score_q3_lb_ac4

SYM_SCAN_BIN = os.path.join(BASE_DIR, "sym_scan_x")
WAVE25_D15 = 49652960


def apply_sym_coords(coords, perm, signs, shift):
    out = []
    for v in coords:
        out.append(tuple((signs[j] * v[perm[j]] + shift[j]) % 7 for j in range(5)))
    return out


def run_sym_scan(q, nB, P_lists_coords, ref_coords, max_drop=2):
    """Call C++20/OpenMP exhaustive 64,538,880-automorphism scanner (`sym_scan_x`)."""
    in_path = os.path.join(BASE_DIR, "sym_scan_tmp.txt")
    with open(in_path, "w") as fp:
        fp.write(f"{q} {nB} " + " ".join(str(len(P)) for P in P_lists_coords) + "\n")
        fp.write(f"{len(ref_coords)}\n")
        for v in ref_coords:
            fp.write(f"{v[0]} {v[1]} {v[2]} {v[3]} {v[4]}\n")
        for P in P_lists_coords:
            for v in P:
                fp.write(f"{v[0]} {v[1]} {v[2]} {v[3]} {v[4]}\n")
    proc = subprocess.run([SYM_SCAN_BIN, in_path, str(max_drop)], capture_output=True, text=True, check=True)
    summary = {}
    hits = []
    for line in proc.stdout.splitlines():
        if line.startswith("SUMMARY "):
            for tok in line.split()[1:]:
                k, v = tok.split("=")
                summary[k] = v
        elif line.startswith("HIT "):
            parts = line.split()
            h = {}
            for tok in parts[2:]:
                k, v = tok.split("=")
                if k in ("cnts", "perm", "signs", "shift"):
                    h[k] = [int(x) for x in v.split(",")]
                else:
                    h[k] = int(v)
            hits.append(h)
    return summary, hits


def repair_X_on_rotated_B5(forb_mask, union_mask, pts_real, perm, signs, shift, adj_table, K_box=3, max_time=4.0):
    """
    Given a near-miss symmetry (perm, signs, shift) with drop=1..4 on T(ref367),
    build T(B_5)'s K_box candidates AVOIDING forb_mask completely, and solve CP-SAT MaxIS
    maximizing 100*|X| + |N| (where N avoids union_mask)!
    """
    # Transform continuous B_5 lattice pts_real under the same (perm, signs, shift)
    sgn = np.array([1.0 if s == 1 else -1.0 for s in signs], dtype=np.float64)
    sh = np.array(shift, dtype=np.float64)
    rot_pts = np.zeros_like(pts_real)
    for j in range(5):
        rot_pts[:, j] = (sgn[j] * pts_real[:, perm[j]] + sh[j]) % 7.0

    corners = np.array(np.unravel_index(np.arange(32), (2,) * 5)).T
    cand_set = set()
    for m in range(len(rot_pts)):
        x = rot_pts[m]
        fl = np.floor(x)
        frac = x - fl
        d2 = np.sum((corners - frac[None, :]) ** 2, axis=1)
        for idx in np.argsort(d2)[:K_box]:
            v = tuple(int((fl[j] + corners[idx, j]) % 7) for j in range(5))
            vid = encode5(v)
            if not forb_mask[vid]:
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
    # Maximize 100*|X| + |N|
    model.Maximize(sum((101 if not union_mask[cand_list[i]] else 100) * z[i] for i in range(M)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = 16
    solver.parameters.linearization_level = 0
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None
    X_ids = [cand_list[i] for i in range(M) if solver.Value(z[i]) == 1]
    assert verify_indep5_ids(X_ids, adj_table)
    return X_ids


def analyze_k2_structure_and_solve_q2(I0_ids, ref_coords, pts_real, cand_ids, adj_table,
                                      min_a1, target_b0, shadow_weight=1, seed_center=None,
                                      exclude_sets=None, max_time=6.0, workers=32):
    """
    Find a collective I1 subset cand_ids with |I1| >= min_a1 and |I0 \ I1| == target_b0 (or >= target_b0)
    DIRECTLY MINIMIZING the exact double-shadow |N[P0] cap N[P1]| (via fast proxy or exact grid subset)!
    """
    sI0 = set(I0_ids)
    cand_list = sorted(set(cand_ids) | sI0)
    c2i = {u: i for i, u in enumerate(cand_list)}
    M = len(cand_list)
    I0_idx = [c2i[u] for u in I0_ids]
    ext_idx = [i for i, u in enumerate(cand_list) if u not in sI0]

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

    model.Add(sum(z) >= min_a1)
    b0_expr = sum(1 - z[i] for i in I0_idx)
    model.Add(b0_expr == target_b0)

    # Exclude previously found P0 subsets to diversify!
    if exclude_sets:
        for prev_p0 in exclude_sets:
            # Force at least 2 differences from previous P0
            prev_idx = [c2i[u] for u in prev_p0 if u in c2i]
            if prev_idx:
                model.Add(sum(1 - z[i] for i in prev_idx) <= len(prev_idx) - 2)

    # Objective: localize ports near seed_center (maximizing shadow self-overlap!)
    # AND/OR minimize pairwise Hamming-1/2 overlap!
    obj_terms = []
    if seed_center is not None:
        sc = np.array(seed_center, dtype=np.int32)
        for i in I0_idx:
            v = np.array(decode5(cand_list[i]), dtype=np.int32)
            d = np.abs(v - sc)
            td = np.minimum(d, 7 - d)
            dist2 = int(np.sum(td * td))
            # Penalize dropping far from seed_center -> keep P0 spatially localized!
            obj_terms.append(-dist2 * (1 - z[i]))
        for i in ext_idx:
            v = np.array(decode5(cand_list[i]), dtype=np.int32)
            d = np.abs(v - sc)
            td = np.minimum(d, 7 - d)
            dist2 = int(np.sum(td * td))
            obj_terms.append(-dist2 * z[i])
        model.Maximize(sum(obj_terms))
    else:
        # Minimize exact number of adjacent (P0, P1) pairs weighted by their double-shadow 2^k * 3^(5-k)!!
        # Every pair (i in I0, j in ext) with i~j has weight 2^k * 3^(5-k) if z[i]=0 AND z[j]=1!
        # Even cleaner: for each (i in I0, j in ext) edge in C_7^5, introduce y_ij >= (1 - z[i]) + z[j] - 1 = z[j] - z[i]!
        # Wait: since (i, j) is an edge, z[i] + z[j] <= 1 ALREADY means z[j] == 1 => z[i] == 0!!
        # OMG!! READ THAT AGAIN!!
        # Because (i, j) is an EDGE in C_7^5, whenever z[j] == 1, z[i] MUST BE 0 (i.e. i is AUTOMATICALLY in P0!!)!
        # So for EVERY ext vertex j, its EXACT adjacent-pair shadow sum against I0 is JUST A LINEAR CONSTANT:
        #   cost(j) = sum_{i in N[j] cap I0} |N[i] cap N[j]| !!
        # NO QUADRATIC VARIABLES NEEDED AT ALL!! PURE LINEAR OBJECTIVE!!
        ext_costs = []
        for j in ext_idx:
            uj = cand_list[j]
            cj = decode5(uj)
            c_val = 0
            for nb in adj_table[uj]:
                nb_int = int(nb)
                if nb_int in sI0:
                    ci_coord = decode5(nb_int)
                    k_ham = sum(1 for a, b in zip(cj, ci_coord) if a != b)
                    c_val += (1 << k_ham) * (3 ** (5 - k_ham))
            ext_costs.append((-c_val) * z[j])
        model.Maximize(sum(ext_costs))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = workers
    solver.parameters.linearization_level = 0
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None
    I1_ids = [cand_list[i] for i in range(M) if solver.Value(z[i]) == 1]
    assert verify_indep5_ids(I1_ids, adj_table)
    return I1_ids


def solve_q3_coupled_replicas(I0_ids, cand_ids, adj_table, min_a1, min_a2, target_b0,
                              seed_center=None, max_time=10.0, workers=32):
    """
    Coupled 3-replica B_5 phason CP-SAT: Fix I0 = ref367 (367), find TWO distinct collective
    cavity replicas I1 (size >= min_a1) and I2 (size >= min_a2) sharing bulk B = I0 cap I1 cap I2
    of size 367 - target_b0, forcing P1 != P2 (minimal overlap between P1 and P2 so triple-shadow is TINY!)
    """
    sI0 = set(I0_ids)
    cand_list = sorted(set(cand_ids) | sI0)
    c2i = {u: i for i, u in enumerate(cand_list)}
    M = len(cand_list)
    I0_idx = [c2i[u] for u in I0_ids]
    ext_idx = [i for i, u in enumerate(cand_list) if u not in sI0]

    edges = []
    for i, u in enumerate(cand_list):
        for nb in adj_table[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))

    model = cp_model.CpModel()
    z1 = [model.NewBoolVar(f"z1_{i}") for i in range(M)]
    z2 = [model.NewBoolVar(f"z2_{i}") for i in range(M)]
    inB = [model.NewBoolVar(f"B_{i}") for i in range(len(I0_idx))]

    for i, j in edges:
        model.Add(z1[i] + z1[j] <= 1)
        model.Add(z2[i] + z2[j] <= 1)

    # inB[k] = 1 iff z1[I0_idx[k]] == 1 AND z2[I0_idx[k]] == 1
    for k, ci in enumerate(I0_idx):
        model.Add(inB[k] <= z1[ci])
        model.Add(inB[k] <= z2[ci])
        model.Add(inB[k] >= z1[ci] + z2[ci] - 1)

    # Disjointness on P1 vs P2 external vertices (strongly suppresses triple shadow!)
    # Allow at most small overlap between P1 \ I0 and P2 \ I0
    ov = []
    for i in ext_idx:
        o = model.NewBoolVar(f"ov_{i}")
        model.Add(o >= z1[i] + z2[i] - 1)
        ov.append(o)
    model.Add(sum(ov) <= max(2, target_b0 // 6))

    # Also discourage P1, P2 from keeping the same I0 vertex outside B (want distinct cavity states!)
    # Notice if ci in I0 has z1[ci]=1, z2[ci]=0 then ci in P1 and ci not in B -> legal!
    model.Add(sum(z1) >= min_a1)
    model.Add(sum(z2) >= min_a2)
    # |B| = 367 - target_b0  <=>  sum(inB) == 367 - target_b0
    model.Add(sum(inB) == len(I0_idx) - target_b0)

    # Objective: localize around seed_center if given, plus penalize overlap and high Hamming-1 shadow!
    terms = []
    if seed_center is not None:
        sc = np.array(seed_center, dtype=np.int32)
        for k, ci in enumerate(I0_idx):
            v = np.array(decode5(cand_list[ci]), dtype=np.int32)
            d = np.minimum(np.abs(v - sc), 7 - np.abs(v - sc))
            dist2 = int(np.sum(d * d))
            terms.append(-dist2 * (1 - inB[k]))
    for i in ext_idx:
        uj = cand_list[i]
        cj = decode5(uj)
        c_val = 0
        for nb in adj_table[uj]:
            if int(nb) in sI0:
                ci_c = decode5(int(nb))
                kh = sum(1 for a, b in zip(cj, ci_c) if a != b)
                c_val += (1 << kh) * (3 ** (5 - kh)) // 16
        terms.append(-c_val * (z1[i] + z2[i]))
    terms.append(-50 * sum(ov))
    model.Maximize(sum(terms))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = workers
    solver.parameters.linearization_level = 0
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None
    I1_ids = [cand_list[i] for i in range(M) if solver.Value(z1[i]) == 1]
    I2_ids = [cand_list[i] for i in range(M) if solver.Value(z2[i]) == 1]
    assert verify_indep5_ids(I1_ids, adj_table) and verify_indep5_ids(I2_ids, adj_table)
    return I1_ids, I2_ids


def save_q3_breakthrough(tag, I0_ids, I1_ids, I2_ids, X_ids, sc3):
    path = os.path.join(BASE_DIR, f"BREAKTHROUGH_Q3_{tag}.json")
    out = {
        "tag": tag, "score_q3": sc3,
        "I0_coords": [decode5(u) for u in I0_ids],
        "I1_coords": [decode5(u) for u in I1_ids],
        "I2_coords": [decode5(u) for u in I2_ids],
        "X_coords": [decode5(u) for u in X_ids],
    }
    with open(path, "w") as fp:
        json.dump(out, fp)
    log(f"*** Q3 BREAKTHROUGH SAVED TO {path}: I15_ac4={sc3['I15_ac4']} (rate={sc3['rate_15']:.9f} > {WAVE25_RATE}) ***")


def main():
    t_start = time.time()
    log("=== STAGE 5 TRACK 1C: MASTER COUPLED B_5-REPLICA + 64.5M-SYMMETRY BREAKTHROUGH HUNTER ===")
    coords, adj_table = build_c7_5_adj_table()
    al = json.load(open(ALIGN_JSON))
    pts_real = np.array(al["pts_real"], dtype=np.float64)
    ref_coords = [tuple(v) for v in al["I_orig"]]
    I0_ids = [encode5(v) for v in ref_coords]
    I0_base = sorted(set(tuple(v) for v in al["B_tandon"]) | set(tuple(v) for v in al["PH_tandon"]))
    I1_base = sorted(set(tuple(v) for v in al["B_tandon"]) | set(tuple(v) for v in al["PV_tandon"]))

    # Quick calibration of sym_scan_x on baseR5!
    P0_base = sorted(set(I0_base) - set(I1_base))
    P1_base = sorted(set(I1_base) - set(I0_base))
    summ_b, hits_b = run_sym_scan(2, 359, [P0_base, P1_base], ref_coords, max_drop=0)
    log(f"[Calib sym_scan_x on baseR5] {summ_b}")
    if hits_b:
        h0 = hits_b[0]
        X_best = apply_sym_coords(ref_coords, h0["perm"], h0["signs"], h0["shift"])
        ev0 = evaluate_triple([encode5(v) for v in I0_base], [encode5(v) for v in I1_base],
                              [encode5(v) for v in X_best], adj_table)
        log(f"  baseR5 BEST 64.5M sym X: w5={ev0['w5']} I10={ev0['I10_asym']} pure_BPZ={ev0['bpz_rate']:.9f} [{ev0['bpz_desc']}] ceil={ev0['theta_rate']:.7f}")
        if ev0["BEATS_WAVE25"]:
            save_breakthrough("baseR5_best64M_X", ev0)

    cand_K2 = build_b5_candidates(pts_real, 2, I0_ids)
    cand_K3 = build_b5_candidates(pts_real, 3, I0_ids)

    # Identify the 15 vacancy centers of B_5 for spatial-localized seeding!
    assigned = set(al["assigned_sites"])
    vac_centers = [tuple(int(round(c)) % 7 for c in pts_real[m]) for m in range(len(pts_real)) if m not in assigned]
    log(f"[B_5 Vacancies] Found {len(vac_centers)} vacancy centers; |K2|={len(cand_K2)}, |K3|={len(cand_K3)}")

    best_bpz = 0.0
    best_i10 = 0
    best_i15 = 0

    # =========================================================================
    # PHASE 1: q = 2 COLLECTIVE B_5-REPLICA + 64.5M-SYM SCAN + X-REPAIR
    # =========================================================================
    log("=== [PHASE 1] q = 2 Coupled K=2/K=3 B_5-Replica + 64.5M-Symmetry Scan + B_5 X-Repair ===")
    q2_targets = [
        # (K_tag, cands, min_a1, target_b0, n_seeds)
        ("K2", cand_K2, 367, 8,  4),
        ("K2", cand_K2, 367, 9,  4),
        ("K2", cand_K2, 367, 10, 6),
        ("K2", cand_K2, 367, 11, 6),
        ("K2", cand_K2, 367, 12, 8),
        ("K2", cand_K2, 367, 14, 6),
        ("K2", cand_K2, 367, 16, 6),
        ("K2", cand_K2, 367, 18, 4),
        ("K2", cand_K2, 367, 20, 3),
        ("K2", cand_K2, 366, 12, 5),
        ("K2", cand_K2, 366, 14, 5),
        ("K2", cand_K2, 366, 16, 5),
        ("K2", cand_K2, 366, 20, 4),
        ("K2", cand_K2, 365, 16, 5),
        ("K2", cand_K2, 365, 18, 5),
        ("K2", cand_K2, 365, 22, 4),
        ("K2", cand_K2, 364, 20, 4),
        ("K2", cand_K2, 364, 26, 4),
        ("K3", cand_K3, 367, 10, 4),
        ("K3", cand_K3, 367, 12, 4),
        ("K3", cand_K3, 367, 14, 4),
        ("K3", cand_K3, 366, 14, 4),
        ("K3", cand_K3, 365, 18, 4),
    ]

    for ktag, cands, ma1, tb0, n_seeds in q2_targets:
        excl = []
        for s_idx in range(n_seeds):
            sc = None if s_idx == 0 else vac_centers[(s_idx * 3) % len(vac_centers)]
            I1_ids = analyze_k2_structure_and_solve_q2(
                I0_ids, ref_coords, pts_real, cands, adj_table,
                min_a1=ma1, target_b0=tb0, seed_center=sc, exclude_sets=excl,
                max_time=4.0 if ktag == "K2" else 8.0, workers=32
            )
            if I1_ids is None:
                break
            s0, s1 = set(I0_ids), set(I1_ids)
            B_set = s0 & s1
            P0_ids = sorted(s0 - B_set)
            P1_ids = sorted(s1 - B_set)
            excl.append(P0_ids)
            P0_c = [decode5(u) for u in P0_ids]
            P1_c = [decode5(u) for u in P1_ids]

            summ, hits = run_sym_scan(2, len(B_set), [P0_c, P1_c], ref_coords, max_drop=3)
            n_forb = int(summ["n_forb"])
            min_dr = int(summ["min_drop"])
            z_hits = int(summ["zero_drop_hits"])

            if hits:
                # Evaluate top 3 symmetry hits on exact Lean pure-BPZ + I10_asym!
                best_ev = None
                for h in hits[:3]:
                    X_c = apply_sym_coords(ref_coords, h["perm"], h["signs"], h["shift"])
                    X_ids = [encode5(v) for v in X_c]
                    ev = evaluate_triple(I0_ids, I1_ids, X_ids, adj_table)
                    # If drop in 1..3 and potential is promising, run instant B_5 X-repair!
                    if 1 <= ev["drop"] <= 3:
                        m0 = np.zeros(16807, dtype=bool)
                        for u in P0_ids: m0[adj_table[u]] = True
                        m1 = np.zeros(16807, dtype=bool)
                        for u in P1_ids: m1[adj_table[u]] = True
                        X_rep = repair_X_on_rotated_B5(
                            m0 & m1, m0 | m1, pts_real, h["perm"], h["signs"], h["shift"],
                            adj_table, K_box=3, max_time=2.5
                        )
                        if X_rep is not None:
                            ev_r = evaluate_triple(I0_ids, I1_ids, X_rep, adj_table)
                            if ev_r["bpz_rate"] > ev["bpz_rate"] or ev_r["I10_asym"] > ev["I10_asym"]:
                                ev = ev_r
                                ev["X_ids"] = X_rep
                                ev["repaired"] = True
                    if best_ev is None or ev["bpz_rate"] > best_ev["bpz_rate"] or ev["I10_asym"] > best_ev["I10_asym"]:
                        best_ev = ev
                        best_ev["I0_ids"] = I0_ids
                        best_ev["I1_ids"] = I1_ids
                        if "X_ids" not in best_ev:
                            best_ev["X_ids"] = X_ids

                rep_str = " [X-REP]" if best_ev.get("repaired") else ""
                flag = " *** BEATS WAVE25!! ***" if best_ev["BEATS_WAVE25"] else ""
                if best_ev["bpz_rate"] > best_bpz or best_ev["I10_asym"] > best_i10 or s_idx == 0 or best_ev["BEATS_WAVE25"]:
                    log(f"  [q2 {ktag} a1={ma1} b0={tb0:2d} s={s_idx}] forb={n_forb:4d} z0={z_hits:5d} minDr={min_dr} | "
                        f"w5={best_ev['w5']} c={best_ev['c']} I10={best_ev['I10_asym']} "
                        f"BPZ={best_ev['bpz_rate']:.9f} [{best_ev['bpz_desc']}] ceil={best_ev['theta_rate']:.7f}{rep_str}{flag}")
                best_bpz = max(best_bpz, best_ev["bpz_rate"])
                best_i10 = max(best_i10, best_ev["I10_asym"])
                if best_ev["BEATS_WAVE25"]:
                    save_breakthrough(f"q2_{ktag}_a{ma1}_b{tb0}_s{s_idx}", best_ev)
            else:
                if s_idx == 0:
                    log(f"  [q2 {ktag} a1={ma1} b0={tb0:2d} s={s_idx}] forb={n_forb:4d} minDr={min_dr} (no hit <=3 drop)")

    # =========================================================================
    # PHASE 2: q = 3 COUPLED 3-REPLICA B_5 PHASON + 64.5M-SYM LB-AC4 HUNT!
    # =========================================================================
    log("=== [PHASE 2] q = 3 Coupled 3-Replica B_5 Phason + 64.5M-Symmetry LB-AC4 Hunt (target >= 49,652,960) ===")
    q3_targets = [
        ("K2", cand_K2, 367, 367, 16, 4),
        ("K2", cand_K2, 367, 367, 18, 4),
        ("K2", cand_K2, 367, 367, 20, 4),
        ("K2", cand_K2, 366, 366, 18, 5),
        ("K2", cand_K2, 366, 366, 20, 5),
        ("K2", cand_K2, 366, 366, 22, 5),
        ("K2", cand_K2, 366, 366, 24, 5),
        ("K2", cand_K2, 365, 365, 22, 5),
        ("K2", cand_K2, 365, 365, 24, 5),
        ("K2", cand_K2, 365, 365, 26, 6),
        ("K2", cand_K2, 365, 365, 28, 6),
        ("K2", cand_K2, 365, 365, 30, 5),
        ("K2", cand_K2, 366, 365, 24, 5),
        ("K2", cand_K2, 366, 365, 26, 5),
        ("K3", cand_K3, 366, 366, 20, 3),
        ("K3", cand_K3, 365, 365, 26, 3),
    ]
    for ktag, cands, ma1, ma2, tb0, n_seeds in q3_targets:
        for s_idx in range(n_seeds):
            sc = None if s_idx == 0 else vac_centers[(s_idx * 4 + tb0) % len(vac_centers)]
            res = solve_q3_coupled_replicas(
                I0_ids, cands, adj_table, ma1, ma2, tb0,
                seed_center=sc, max_time=6.0 if ktag == "K2" else 12.0, workers=32
            )
            if res is None:
                continue
            I1_ids, I2_ids = res
            s0, s1, s2 = set(I0_ids), set(I1_ids), set(I2_ids)
            B_set = s0 & s1 & s2
            Ps_ids = [sorted(s - B_set) for s in (s0, s1, s2)]
            Ps_ids.sort(key=len, reverse=True)
            Ps_c = [[decode5(u) for u in P] for P in Ps_ids]

            summ, hits = run_sym_scan(3, len(B_set), Ps_c, ref_coords, max_drop=2)
            n_forb = int(summ["n_forb"])
            z_hits = int(summ["zero_drop_hits"])
            if hits:
                h = hits[0]
                X_c = apply_sym_coords(ref_coords, h["perm"], h["signs"], h["shift"])
                X_ids = [encode5(v) for v in X_c]
                sc3 = score_q3_lb_ac4(I0_ids, I1_ids, I2_ids, X_ids, adj_table)
                # Try X-repair if drop == 1..2!
                if 1 <= sc3["drop"] <= 2:
                    ms = [np.zeros(16807, dtype=bool) for _ in range(3)]
                    for r in range(3):
                        for u in Ps_ids[r]: ms[r][adj_table[u]] = True
                    X_rep = repair_X_on_rotated_B5(
                        ms[0] & ms[1] & ms[2], ms[0] | ms[1] | ms[2], pts_real,
                        h["perm"], h["signs"], h["shift"], adj_table, K_box=3, max_time=2.5
                    )
                    if X_rep is not None:
                        sc3_r = score_q3_lb_ac4(I0_ids, I1_ids, I2_ids, X_rep, adj_table)
                        if sc3_r["I15_ac4"] > sc3["I15_ac4"]:
                            sc3 = sc3_r
                            X_ids = X_rep
                flag = " *** BEATS WAVE25 (15D)!! ***" if sc3["I15_ac4"] >= WAVE25_D15 else ""
                if sc3["I15_ac4"] > best_i15 or s_idx == 0 or sc3["I15_ac4"] >= WAVE25_D15:
                    log(f"  [q3 {ktag} a=({ma1},{ma2}) b={sc3['b']} s={s_idx}] forb3={n_forb:4d} z0={z_hits:6d} | "
                        f"B={sc3['B']} N={sc3['N']} D1={sc3['D1']} D2={sc3['D2']} dr={sc3['drop']} "
                        f"I15_ac4={sc3['I15_ac4']} (r15={sc3['rate_15']:.8f}) I10_q3={sc3['I10_q3']}{flag}")
                best_i15 = max(best_i15, sc3["I15_ac4"])
                if sc3["I15_ac4"] >= WAVE25_D15:
                    save_q3_breakthrough(f"{ktag}_a{ma1}_{ma2}_b{tb0}_s{s_idx}", I0_ids, I1_ids, I2_ids, X_ids, sc3)

    log(f"=== TRACK 1C MASTER HUNT COMPLETE ({time.time()-t_start:.1f}s): "
        f"best_BPZ={best_bpz:.9f}, best_I10={best_i10}, best_I15={best_i15} (Wave25={WAVE25_RATE} / {WAVE25_D10} / {WAVE25_D15}) ===")


if __name__ == "__main__":
    main()
