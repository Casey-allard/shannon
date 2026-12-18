#!/usr/bin/env python3
"""
Stage 5 Track 1C — Stage 2+3 Pipeline:
  1. Reads ALL shadow-minimized Q2 & Q3 champions from `cands/*.txt`
  2. Runs exhaustive 64,538,880-automorphism `sym_scan_x` on EVERY candidate (top 8 X seeds!)
  3. Runs 32-core O(243) `x_polish_turbo` starting from those top 8 global X seeds (zero-drop X repair!)
  4. Evaluates exact Lean 4 pure-BPZ (S2a/S3b/K4a), I10_asym (>= 135,092), and LB-AC4 (>= 49,652,960)!
  5. Independently zero-edge verifies & saves ANY breakthrough beating Wave25Lower (3.258839180620259)!
"""
import glob
import json
import math
import os
import subprocess
import time
import numpy as np

from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, WAVE25_RATE, WAVE25_D10,
    build_c7_5_adj_table, encode5, decode5, verify_indep5_ids,
    evaluate_triple, log, save_breakthrough
)
from calib_and_align import score_q3_lb_ac4
from track1c_breakthrough_hunter import run_sym_scan, apply_sym_coords, save_q3_breakthrough, WAVE25_D15

CAND_DIR = os.path.join(BASE_DIR, "cands")
X_POLISH_BIN = os.path.join(BASE_DIR, "x_polish_turbo")


def load_cand_file(path):
    lines = [l.strip() for l in open(path) if l.strip()]
    header = lines[0]
    sets = []
    idx = 1
    while idx < len(lines):
        parts = lines[idx].split()
        n = int(parts[1])
        idx += 1
        pts = []
        for _ in range(n):
            pts.append(tuple(int(x) for x in lines[idx].split()))
            idx += 1
        sets.append(pts)
    return header, sets


def run_x_polish(q, nB, P_lists_coords, x_seed_lists, run_s=5.0, out_x_path=None):
    in_path = os.path.join(BASE_DIR, "x_polish_in.txt")
    with open(in_path, "w") as fp:
        fp.write(f"{q} {nB} " + " ".join(str(len(P)) for P in P_lists_coords) + "\n")
        for P in P_lists_coords:
            for v in P:
                fp.write(f"{v[0]} {v[1]} {v[2]} {v[3]} {v[4]}\n")
        fp.write(f"{len(x_seed_lists)}\n")
        for xs in x_seed_lists:
            fp.write(f"{len(xs)}\n")
            for v in xs:
                fp.write(f"{v[0]} {v[1]} {v[2]} {v[3]} {v[4]}\n")
    cmd = [X_POLISH_BIN, in_path, str(run_s)]
    if out_x_path:
        cmd.append(out_x_path)
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    res = {}
    for line in proc.stdout.splitlines():
        if line.startswith("RESULT "):
            for tok in line.split()[1:]:
                k, v = tok.split("=")
                res[k] = v
    X_coords = []
    if out_x_path and os.path.exists(out_x_path):
        xl = [l.strip() for l in open(out_x_path) if l.strip()]
        n = int(xl[0])
        for i in range(1, n + 1):
            X_coords.append(tuple(int(c) for c in xl[i].split()))
    return res, X_coords


def main():
    log("=== STAGE 5 TRACK 1C: STAGE 2+3 (64.5M SYM-SCAN + TURBO X-REPAIR) ON ALL SHADOW CHAMPIONS ===")
    coords, adj_table = build_c7_5_adj_table()
    al = json.load(open(ALIGN_JSON))
    ref_coords = [tuple(v) for v in al["I_orig"]]

    # Also test baseR5 itself with x_polish_turbo (can X-flex alone push baseR5 N=322 -> 335+?)!
    I0_base = sorted(set(tuple(v) for v in al["B_tandon"]) | set(tuple(v) for v in al["PH_tandon"]))
    I1_base = sorted(set(tuple(v) for v in al["B_tandon"]) | set(tuple(v) for v in al["PV_tandon"]))
    P0_b = sorted(set(I0_base) - set(I1_base))
    P1_b = sorted(set(I1_base) - set(I0_base))
    summ_b, hits_b = run_sym_scan(2, 359, [P0_b, P1_b], ref_coords, max_drop=3)
    seeds_b = [apply_sym_coords(ref_coords, h["perm"], h["signs"], h["shift"]) for h in hits_b[:8]]
    out_xb = os.path.join(BASE_DIR, "x_repaired_tmp.txt")
    res_b, X_b = run_x_polish(2, 359, [P0_b, P1_b], seeds_b, run_s=5.0, out_x_path=out_xb)
    ev_b = evaluate_triple([encode5(v) for v in I0_base], [encode5(v) for v in I1_base], [encode5(v) for v in X_b], adj_table)
    log(f"[baseR5 X-Polish Test] raw minDr={summ_b['min_drop']} -> X-repaired: w5={ev_b['w5']} c={ev_b['c']} drop={ev_b['drop']} "
        f"I10={ev_b['I10_asym']} BPZ={ev_b['bpz_rate']:.9f} [{ev_b['bpz_desc']}] ceil={ev_b['theta_rate']:.7f}")
    if ev_b["BEATS_WAVE25"]:
        ev_b["I0_ids"] = [encode5(v) for v in I0_base]
        ev_b["I1_ids"] = [encode5(v) for v in I1_base]
        ev_b["X_ids"] = [encode5(v) for v in X_b]
        save_breakthrough("baseR5_X_repaired", ev_b)

    files = sorted(glob.glob(os.path.join(CAND_DIR, "*.txt")))
    log(f"Found {len(files)} shadow-minimized candidate files in {CAND_DIR}")

    best_bpz = ev_b["bpz_rate"]
    best_i10 = ev_b["I10_asym"]
    best_i15 = 0

    for fpath in files:
        fname = os.path.basename(fpath)
        header, sets = load_cand_file(fpath)
        q = len(sets)
        if q not in (2, 3):
            continue
        # Verify independence
        ids_list = [[encode5(v) for v in s] for s in sets]
        for ids in ids_list:
            assert verify_indep5_ids(ids, adj_table), f"Invalid IS in {fname}"

        s_sets = [set(s) for s in sets]
        B_set = s_sets[0].copy()
        for r in range(1, q):
            B_set &= s_sets[r]
        P_lists = [sorted(s - B_set) for s in s_sets]
        # Order ports descending so b0 >= b1 [>= b2]
        order = sorted(range(q), key=lambda r: len(P_lists[r]), reverse=True)
        P_lists = [P_lists[r] for r in order]
        ids_list = [ids_list[r] for r in order]

        # Run 64.5M symmetry scan with generous max_drop=35 so we ALWAYS get top 8 seeds!
        summ, hits = run_sym_scan(q, len(B_set), P_lists, ref_coords, max_drop=35)
        if not hits:
            summ, hits = run_sym_scan(q, len(B_set), P_lists, ref_coords, max_drop=80)
        x_seeds = [apply_sym_coords(ref_coords, h["perm"], h["signs"], h["shift"]) for h in hits[:8]]
        if not x_seeds:
            x_seeds = [ref_coords]

        res_x, X_rep = run_x_polish(q, len(B_set), P_lists, x_seeds, run_s=4.0, out_x_path=out_xb)
        X_rep_ids = [encode5(v) for v in X_rep]
        assert verify_indep5_ids(X_rep_ids, adj_table)

        if q == 2:
            ev = evaluate_triple(ids_list[0], ids_list[1], X_rep_ids, adj_table)
            flag = " *** BEATS WAVE25!! ***" if ev["BEATS_WAVE25"] else ""
            log(f"  [{fname:26s}] forb={summ['n_forb']:4s} minDr={summ['min_drop']:2s} -> "
                f"w5={ev['w5']} a=({ev['a0']},{ev['a1']}) c={ev['c']}(dr={ev['drop']}) "
                f"I10={ev['I10_asym']} BPZ={ev['bpz_rate']:.9f} [{ev['bpz_desc']}] ceil={ev['theta_rate']:.7f}{flag}")
            best_bpz = max(best_bpz, ev["bpz_rate"])
            best_i10 = max(best_i10, ev["I10_asym"])
            if ev["BEATS_WAVE25"]:
                ev["I0_ids"] = ids_list[0]; ev["I1_ids"] = ids_list[1]; ev["X_ids"] = X_rep_ids
                save_breakthrough(fname.replace(".txt", ""), ev)
        else:
            sc3 = score_q3_lb_ac4(ids_list[0], ids_list[1], ids_list[2], X_rep_ids, adj_table)
            flag = " *** BEATS WAVE25 (15D)!! ***" if sc3["I15_ac4"] >= WAVE25_D15 else ""
            log(f"  [{fname:26s}] forb3={summ['n_forb']:4s} minDr={summ['min_drop']:2s} -> "
                f"B={sc3['B']} b={sc3['b']} c={len(X_rep_ids)}(dr={sc3['drop']}) N={sc3['N']} D1={sc3['D1']} D2={sc3['D2']} "
                f"I15_ac4={sc3['I15_ac4']} (r15={sc3['rate_15']:.8f}) I10_q3={sc3['I10_q3']}{flag}")
            best_i15 = max(best_i15, sc3["I15_ac4"])
            if sc3["I15_ac4"] >= WAVE25_D15:
                save_q3_breakthrough(fname.replace(".txt", ""), ids_list[0], ids_list[1], ids_list[2], X_rep_ids, sc3)

    log(f"=== STAGE 2+3 COMPLETE: best_BPZ={best_bpz:.9f}, best_I10={best_i10}, best_I15={best_i15} (Wave25={WAVE25_RATE} / {WAVE25_D10} / {WAVE25_D15}) ===")


if __name__ == "__main__":
    main()
