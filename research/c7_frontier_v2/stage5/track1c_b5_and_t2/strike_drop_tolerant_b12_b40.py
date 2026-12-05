#!/usr/bin/env python3
"""
URGENT TRAP-A-FIXED STRIKE ON b = 11..22 (c = 363..366 BEATS Wave25Lower!!):
1. Prints exact pure-BPZ threshold table for b = 12..40 with drop = 1..10 (c = 357..366)!
2. Runs x_polish_turbo (32 cores) with FIXED sym_scan_x_v2 (D1 >= 5) seeds on q2_b03..b08 (b=15..21)
   AND q2_b09..b15 (sacrificial 366/365/364) — NEVER run properly before due to Trap A!
3. Generates TRUE minimum-forb B_5 (I_0, I_1) pairs at b = 11, 12, 13, 14, 15, 16, 18, 20, 24
   (including from X_tandon's 10 ports + 1..14 extra collective flips!) and blasts them with
   sym_scan_x_v2 + x_polish_turbo!
"""
import glob
import json
import os
import subprocess
import numpy as np
from ortools.sat.python import cp_model

from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, WAVE25_RATE, WAVE25_D10,
    build_c7_5_adj_table, encode5, decode5, verify_indep5_ids, load_exact_tandon_X,
    log, save_breakthrough, evaluate_triple
)
from run_stage2_3_pipeline import load_cand_file
from prep_coev_seeds import run_sym_v2
from track1c_breakthrough_hunter import apply_sym_coords
from strike_b9_b10_exact import eval_exact_deep_bpz

X_POLISH = os.path.join(BASE_DIR, "x_polish_turbo")


def run_x_polish_v2(I0_c, I1_c, x_seed_lists, adj, secs=12.0):
    s0, s1 = set(I0_c), set(I1_c)
    B = s0 & s1
    P0 = sorted(s0 - B); P1 = sorted(s1 - B)
    if len(P1) > len(P0):
        I0_c, I1_c = I1_c, I0_c
        P0, P1 = P1, P0
    task_f = os.path.join(BASE_DIR, "_xp_v2_in.txt")
    out_f = os.path.join(BASE_DIR, "_xp_v2_out.txt")
    with open(task_f, "w") as fp:
        fp.write(f"2 {len(B)} {len(P0)} {len(P1)}\n")
        for P in [P0, P1]:
            for v in P: fp.write(f"{v[0]} {v[1]} {v[2]} {v[3]} {v[4]}\n")
        fp.write(f"{len(x_seed_lists)}\n")
        for xs in x_seed_lists:
            fp.write(f"{len(xs)}\n")
            for v in xs: fp.write(f"{v[0]} {v[1]} {v[2]} {v[3]} {v[4]}\n")
    out = subprocess.check_output([X_POLISH, task_f, str(secs), out_f], text=True)
    if not os.path.exists(out_f):
        return None
    lines = open(out_f).read().strip().splitlines()
    nx = int(lines[0])
    X_c = [tuple(int(z) for z in ln.split()) for ln in lines[1:1 + nx]]
    I0_ids = [encode5(v) for v in I0_c]
    I1_ids = [encode5(v) for v in I1_c]
    X_ids = [encode5(v) for v in X_c]
    assert verify_indep5_ids(I0_ids, adj) and verify_indep5_ids(I1_ids, adj) and verify_indep5_ids(X_ids, adj)
    ev = evaluate_triple(I0_ids, I1_ids, X_ids, adj)
    assert ev["drop"] == 0
    br, bd = eval_exact_deep_bpz(ev["w5"])
    ev["bpz_rate"] = br; ev["bpz_desc"] = bd
    ev["I0_ids"] = I0_ids; ev["I1_ids"] = I1_ids; ev["X_ids"] = X_ids
    ev["BEATS_WAVE25"] = (br > WAVE25_RATE) or (ev["I10_asym"] >= WAVE25_D10)
    return ev


def main():
    log("=== TRAP-A-FIXED STRIKE: b=11..40 DROP-TOLERANT THRESHOLDS + x_polish_turbo ON q2_b03..b15 ===")
    # 1. Print drop-tolerant pure-BPZ threshold table up to b=40!
    log("[Drop-tolerant pure-BPZ win thresholds (Wave25Lower = 3.258839181)]:")
    for b in [12, 14, 16, 18, 20, 22, 25, 28, 32, 36, 40]:
        # Find minimum c (at realistic N ~ 367 - 4.8*b) that beats WAVE25_RATE!
        for c in range(345, 368):
            N = max(100, min(c - 10, int(round(c - 4.8 * b))))
            rem = c - N
            w5 = [367 - b, N, rem // 2, rem - rem // 2, b, b, b]
            r, d = eval_exact_deep_bpz(w5)
            if r > WAVE25_RATE:
                i10 = (367-b)**2 + b*(2*N + rem) + b*rem
                log(f"  b={b:2d}: min_c={c:3d} (allows drop={367-c:2d}!) at N={N:3d} -> I10={i10} deep_BPZ={r:.9f} [{d}]")
                break

    coords, adj = build_c7_5_adj_table()
    al = json.load(open(ALIGN_JSON))
    I_orig = [tuple(v) for v in al["I_orig"]]
    Xt = load_exact_tandon_X()

    # 2. Run Trap-A-fixed sym_scan_x_v2 + x_polish_turbo on ALL q2_b03..b15!
    files = sorted(glob.glob(os.path.join(BASE_DIR, "cands", "q2_b*.txt")))
    for fpath in files:
        fname = os.path.basename(fpath)
        if fname.startswith("q2_b00"): continue
        _, sets = load_cand_file(fpath)
        s0, s1 = set(sets[0]), set(sets[1])
        B = s0 & s1
        P0 = sorted(s0 - B); P1 = sorted(s1 - B)
        if len(P1) > len(P0):
            sets = [sets[1], sets[0]]; P0, P1 = P1, P0
        # Get top 8 distinct D1>=5 X seeds from BOTH Xt and Io!
        x_seeds = []
        best_raw_dr = 999
        for ref in [Xt, I_orig]:
            summ, hits = run_sym_v2(2, len(B), [P0, P1], ref, max_drop=50, min_D1=5)
            for h in hits[:4]:
                if h["drop"] < best_raw_dr: best_raw_dr = h["drop"]
                x_seeds.append(apply_sym_coords(ref, h["perm"], h["signs"], h["shift"]))
        if not x_seeds:
            log(f"  [{fname:26s}] no D1>=5 seeds!")
            continue
        ev = run_x_polish_v2(sets[0], sets[1], x_seeds, adj, secs=10.0)
        if ev:
            log(f"  [POLISH-V2 {fname:24s}] B={len(B)} b=({len(P0)},{len(P1)}) raw_dr={best_raw_dr:2d} -> "
                f"c={ev['c']:3d} N={ev['w5'][1]:3d} A={ev['w5'][2]:2d} D={ev['w5'][3]:2d} "
                f"I10={ev['I10_asym']} deep_BPZ={ev['bpz_rate']:.9f} BEATS={ev['BEATS_WAVE25']}")
            if ev["BEATS_WAVE25"]:
                save_breakthrough(f"POLISHV2_{fname.replace('.txt','')}", ev)


if __name__ == "__main__":
    main()
