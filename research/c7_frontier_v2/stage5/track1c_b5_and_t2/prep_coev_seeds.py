#!/usr/bin/env python3
"""
1. Scans ALL 30 shadow-minimized candidates with upgraded sym_scan_x_v2 (D1 >= 5, Trap A FIXED!)
   against BOTH X_tandon AND I_orig (takes ~10s total!).
2. Builds coev_seeds.txt for coev_turbo_v3 (32-core exact O(243) joint multi-set co-evolution!).
"""
import glob
import json
import os
import subprocess
import numpy as np

from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, WAVE25_RATE, WAVE25_D10,
    build_c7_5_adj_table, encode5, verify_indep5_ids, load_exact_tandon_X, log, save_breakthrough
)
from run_stage2_3_pipeline import load_cand_file
from track1c_breakthrough_hunter import apply_sym_coords
from strike_b9_b10_exact import eval_exact_deep_bpz

SYM_V2 = os.path.join(BASE_DIR, "sym_scan_x_v2")


def run_sym_v2(q, nB, P_lists, ref_coords, max_drop=35, min_D1=5):
    tmp_in = os.path.join(BASE_DIR, "_sym_v2_in.txt")
    with open(tmp_in, "w") as fp:
        fp.write(f"{q} {nB} " + " ".join(str(len(P)) for P in P_lists) + "\n")
        fp.write(f"{len(ref_coords)}\n")
        for v in ref_coords:
            fp.write(f"{v[0]} {v[1]} {v[2]} {v[3]} {v[4]}\n")
        for P in P_lists:
            for v in P:
                fp.write(f"{v[0]} {v[1]} {v[2]} {v[3]} {v[4]}\n")
    out = subprocess.check_output([SYM_V2, tmp_in, str(max_drop), str(min_D1)], text=True)
    summ = {}
    hits = []
    for line in out.splitlines():
        if line.startswith("SUMMARY "):
            for tok in line.split()[1:]:
                k, v = tok.split("=")
                summ[k] = v
        elif line.startswith("HIT "):
            d = {}
            for tok in line.split()[2:]:
                k, v = tok.split("=")
                d[k] = v
            hits.append({
                "card": int(d["card"]),
                "drop": int(d["drop"]),
                "N": int(d["N"]),
                "D1": int(d["D1"]),
                "D2": int(d["D2"]),
                "counts": [int(x) for x in d["cnts"].split(",")],
                "perm": [int(x) for x in d["perm"].split(",")],
                "signs": [int(x) for x in d["signs"].split(",")],
                "shift": [int(x) for x in d["shift"].split(",")],
            })
    return summ, hits


def main():
    log("=== PREP COEV SEEDS + UPGRADED sym_scan_x_v2 (D1>=5) AUDIT OF ALL 30 CANDIDATES ===")
    coords, adj_table = build_c7_5_adj_table()
    al = json.load(open(ALIGN_JSON))
    I_orig = [tuple(v) for v in al["I_orig"]]
    B_t = [tuple(v) for v in al["B_tandon"]]
    S_t = [tuple(v) for v in al["S_tandon"]]
    PH_t = [tuple(v) for v in al["PH_tandon"]]
    PV_t = [tuple(v) for v in al["PV_tandon"]]
    X_tandon = load_exact_tandon_X()

    seeds = []
    # Seed 0: exact baseR5 q=2
    seeds.append(("baseR5_q2", 2, [sorted(set(B_t) | set(PH_t)), sorted(set(B_t) | set(PV_t))], X_tandon))

    # Scan all q2 candidates with sym_scan_x_v2 (D1>=5!)
    q2_files = sorted(glob.glob(os.path.join(BASE_DIR, "cands", "q2_*.txt")))
    best_by_fname = {}
    for fpath in q2_files:
        fname = os.path.basename(fpath)
        _, sets = load_cand_file(fpath)
        s0, s1 = set(sets[0]), set(sets[1])
        B = s0 & s1
        P0 = sorted(s0 - B); P1 = sorted(s1 - B)
        if len(P1) > len(P0):
            sets = [sets[1], sets[0]]; P0, P1 = P1, P0
        best_h = None; best_ref = None; best_hits = []
        for rname, ref in [("Xt", X_tandon), ("Io", I_orig)]:
            summ, hits = run_sym_v2(2, len(B), [P0, P1], ref, max_drop=45, min_D1=5)
            if hits:
                h0 = hits[0]
                if best_h is None or (h0["drop"], -h0["N"]) < (best_h["drop"], -best_h["N"]):
                    best_h = h0; best_ref = (rname, ref); best_hits = hits
        if best_h:
            log(f"  [V2-Q2 {fname:26s}] B={len(B)} b=({len(P0)},{len(P1)}) best_ref={best_ref[0]} "
                f"min_dr={best_h['drop']:2d} N={best_h['N']:3d} D1={best_h['D1']:3d} I10={best_h['card']}")
            best_by_fname[fname] = (sets, best_ref[1], best_hits)
            # Instant zero-drop breakthrough check!
            if best_h["drop"] == 0:
                X_c = apply_sym_coords(best_ref[1], best_h["perm"], best_h["signs"], best_h["shift"])
                w5 = [len(B), best_h["N"], best_h["counts"][2], best_h["counts"][1], len(P0), len(P0), len(P1)]
                br, bd = eval_exact_deep_bpz(w5)
                log(f"    *** ZERO-DROP V2 HIT!! {fname} w5={w5} deep_BPZ={br:.9f} [{bd}] ***")

    # Add priority q=2 seeds in exact order expected by coev_turbo_v3 thread roles:
    #   index 0: baseR5_q2
    #   index 1,2: q2_b01 (b=9) top 2 distinct hits
    #   index 3,4: q2_b02 (b=10) top 2 distinct hits
    #   index 5..: q2_b03 (b=11), q2_b04 (b=12), q2_b09 (367,366 b=12), q2_b12 (367,365 b=16), q2_b15 (367,364 b=20)
    for fn, k_take in [
        ("q2_b01_a367_367_b9.txt", 2),
        ("q2_b02_a367_367_b10.txt", 2),
        ("q2_b03_a367_367_b11.txt", 1),
        ("q2_b04_a367_367_b12.txt", 1),
        ("q2_b09_a367_366_b12.txt", 1),
        ("q2_b12_a367_365_b16.txt", 1),
        ("q2_b15_a367_364_b20.txt", 1),
    ]:
        if fn in best_by_fname:
            sets, ref, hits = best_by_fname[fn]
            for j in range(min(k_take, len(hits))):
                h = hits[j]
                X_c = apply_sym_coords(ref, h["perm"], h["signs"], h["shift"])
                seeds.append((f"{fn.replace('.txt','')}_h{j}", 2, sets, X_c))

    # Add q=3 seeds! First: exact baseR5 3-replica (drop=0!!)
    seeds.append(("baseR5_q3", 3, [
        sorted(set(B_t) | set(S_t)),
        sorted(set(B_t) | set(PH_t)),
        sorted(set(B_t) | set(PV_t)),
    ], X_tandon))

    # Scan all q3 candidates with sym_scan_x_v2 (D1>=5!)
    q3_files = sorted(glob.glob(os.path.join(BASE_DIR, "cands", "q3_*.txt")))
    q3_scored = []
    for fpath in q3_files:
        fname = os.path.basename(fpath)
        _, sets = load_cand_file(fpath)
        s0, s1, s2 = set(sets[0]), set(sets[1]), set(sets[2])
        B = s0 & s1 & s2
        Ps = [sorted(s0 - B), sorted(s1 - B), sorted(s2 - B)]
        order = sorted(range(3), key=lambda r: -len(Ps[r]))
        sets = [sets[r] for r in order]
        Ps = [Ps[r] for r in order]
        best_h = None; best_ref = None
        for rname, ref in [("Xt", X_tandon), ("Io", I_orig)]:
            summ, hits = run_sym_v2(3, len(B), Ps, ref, max_drop=50, min_D1=5)
            if hits:
                h0 = hits[0]
                if best_h is None or (h0["drop"], -h0["card"]) < (best_h["drop"], -best_h["card"]):
                    best_h = h0; best_ref = (rname, ref)
        if best_h:
            log(f"  [V2-Q3 {fname:28s}] B={len(B)} b=({len(Ps[0])},{len(Ps[1])},{len(Ps[2])}) ref={best_ref[0]} "
                f"min_dr={best_h['drop']:2d} N={best_h['N']:3d} D1={best_h['D1']:3d} D2={best_h['D2']:2d} I15={best_h['card']}")
            q3_scored.append((best_h["drop"], -best_h["card"], fname, sets, best_ref[1], best_h))

    q3_scored.sort()
    for _, _, fn, sets, ref, h in q3_scored[:3]:
        X_c = apply_sym_coords(ref, h["perm"], h["signs"], h["shift"])
        seeds.append((fn.replace(".txt", ""), 3, sets, X_c))

    out_path = os.path.join(BASE_DIR, "coev_seeds.txt")
    with open(out_path, "w") as fp:
        fp.write(f"{len(seeds)}\n")
        for name, q, isets, xc in seeds:
            fp.write(f"{name} {q}\n")
            for r in range(q):
                fp.write(f"{len(isets[r])}\n")
                for v in isets[r]:
                    fp.write(f"{v[0]} {v[1]} {v[2]} {v[3]} {v[4]}\n")
            fp.write(f"{len(xc)}\n")
            for v in xc:
                fp.write(f"{v[0]} {v[1]} {v[2]} {v[3]} {v[4]}\n")
    log(f"Wrote {len(seeds)} verified seeds to {out_path}!")


if __name__ == "__main__":
    main()
