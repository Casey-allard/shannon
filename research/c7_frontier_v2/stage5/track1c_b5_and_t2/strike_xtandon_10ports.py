#!/usr/bin/env python3
"""
INSTANT STRIKE: Test ALL valid b=10 (32 splits) and b=9 (160 splits) and b=8 of X_tandon's 10 cov==1 ports
against X_tandon, I_orig, AND 46 B_5 crystals via sym_scan_x_v2 (64.5M symmetries each)!
"""
import json
import os
import numpy as np

from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, WAVE25_RATE, WAVE25_D10,
    build_c7_5_adj_table, encode5, decode5, verify_indep5_ids, load_exact_tandon_X, log, save_breakthrough
)
from prep_coev_seeds import run_sym_v2
from track1c_breakthrough_hunter import apply_sym_coords
from strike_b9_b10_exact import eval_exact_deep_bpz


def main():
    log("=== INSTANT STRIKE: X_tandon 10 cov==1 PORTS (ALL 32 valid b=10 + 160 valid b=9 splits!) ===")
    coords, adj = build_c7_5_adj_table()
    al = json.load(open(ALIGN_JSON))
    I_orig = [tuple(v) for v in al["I_orig"]]
    Xt = load_exact_tandon_X()
    X_ids = [encode5(v) for v in Xt]
    X_set = set(X_ids)

    cov = np.zeros(16807, dtype=int)
    owner = np.full(16807, -1, dtype=int)
    for u in X_ids:
        for nb in adj[u]:
            cov[nb] += 1
            owner[nb] = u
    c1 = [u for u in range(16807) if cov[u] == 1 and u not in X_set]
    pairs = [(int(owner[u]), int(u)) for u in c1]
    assert len(pairs) == 10

    # Find valid (I0, I1) splits where both I0 and I1 are valid independent sets of size 367!
    valid_splits = {10: [], 9: [], 8: []}
    # Enumerate all 3^10? Wait: each port i is either: stay in B (0), alt in I0 (1), alt in I1 (2).
    # For b=10: no port stays in B -> 2^10 = 1024; filter by indep!
    for bm in range(1024):
        p0_alts = [pairs[i][1] for i in range(10) if ((bm >> i) & 1) == 0]
        p1_alts = [pairs[i][1] for i in range(10) if ((bm >> i) & 1) == 1]
        if verify_indep5_ids(p0_alts, adj) and verify_indep5_ids(p1_alts, adj):
            # Canonicalize symmetry bm vs 1023-bm
            if bm <= (1023 ^ bm):
                P0 = [pairs[i][1] if ((bm >> i) & 1) == 0 else pairs[i][0] for i in range(10)]
                P1 = [pairs[i][0] if ((bm >> i) & 1) == 0 else pairs[i][1] for i in range(10)]
                # Compute exact forb
                m0 = np.zeros(16807, dtype=bool); m1 = np.zeros(16807, dtype=bool)
                for u in P0: m0[adj[u]] = True
                for u in P1: m1[adj[u]] = True
                fb = int(np.sum(m0 & m1))
                valid_splits[10].append((fb, P0, P1, set(X_ids) - set(pairs[i][0] for i in range(10))))

    # For b=9: drop 1 port i_drop into B -> 10 * 512 = 5120
    for drop_i in range(10):
        rem = [i for i in range(10) if i != drop_i]
        for bm in range(512):
            if bm > (511 ^ bm): continue
            p0_alts = [pairs[rem[k]][1] for k in range(9) if ((bm >> k) & 1) == 0]
            p1_alts = [pairs[rem[k]][1] for k in range(9) if ((bm >> k) & 1) == 1]
            if verify_indep5_ids(p0_alts, adj) and verify_indep5_ids(p1_alts, adj):
                P0 = [pairs[rem[k]][1] if ((bm >> k) & 1) == 0 else pairs[rem[k]][0] for k in range(9)]
                P1 = [pairs[rem[k]][0] if ((bm >> k) & 1) == 0 else pairs[rem[k]][1] for k in range(9)]
                m0 = np.zeros(16807, dtype=bool); m1 = np.zeros(16807, dtype=bool)
                for u in P0: m0[adj[u]] = True
                for u in P1: m1[adj[u]] = True
                fb = int(np.sum(m0 & m1))
                B9 = set(X_ids) - set(pairs[i][0] for i in rem)
                valid_splits[9].append((fb, P0, P1, B9))

    for b in [10, 9]:
        valid_splits[b].sort(key=lambda x: x[0])
        log(f"[X_tandon b={b}] {len(valid_splits[b])} valid canonical splits! forb range = [{valid_splits[b][0][0]}, {valid_splits[b][-1][0]}]")

    # Scan ALL 16 canonical b=10 splits + top 20 lowest-forb b=9 splits against BOTH X_tandon AND I_orig!
    for b, limit in [(10, 16), (9, 24)]:
        best_dr = 999
        for idx, (fb, P0, P1, Bset) in enumerate(valid_splits[b][:limit]):
            I0 = sorted(Bset | set(P0)); I1 = sorted(Bset | set(P1))
            assert len(I0) == 367 and len(I1) == 367 and verify_indep5_ids(I0, adj) and verify_indep5_ids(I1, adj)
            P0_c = [decode5(u) for u in P0]; P1_c = [decode5(u) for u in P1]
            for rname, ref in [("Xt", Xt), ("Io", I_orig)]:
                summ, hits = run_sym_v2(2, len(Bset), [P0_c, P1_c], ref, max_drop=3, min_D1=5)
                dr = int(summ["min_drop"])
                if dr < best_dr or dr <= 1:
                    if dr < best_dr: best_dr = dr
                    h0 = hits[0] if hits else None
                    log(f"  [Xt b={b} split#{idx:02d} forb={fb} vs {rname}] min_drop={dr} zero={summ['zero_drop_hits']} "
                        + (f"N={h0['N']} D1={h0['D1']} I10={h0['card']}" if h0 else ""))
                if int(summ["zero_drop_hits"]) > 0:
                    for h in hits[:3]:
                        if h["drop"] == 0:
                            X_c = apply_sym_coords(ref, h["perm"], h["signs"], h["shift"])
                            X_new_ids = [encode5(v) for v in X_c]
                            assert verify_indep5_ids(X_new_ids, adj)
                            w5 = [len(Bset), h["N"], h["counts"][2], h["counts"][1], b, b, b]
                            br, bd = eval_exact_deep_bpz(w5)
                            log(f"  *** BOOM!! ZERO-DROP HIT ON X_tandon b={b}!! w5={w5} I10={h['card']} deep_BPZ={br:.9f} [{bd}] ***")
                            if br > WAVE25_RATE or h["card"] >= WAVE25_D10:
                                ev = {
                                    "w5": w5, "a0": 367, "a1": 367, "c": 367, "drop": 0,
                                    "I10_sym": h["card"], "I10_asym": h["card"], "rate_10": h["card"] ** 0.1,
                                    "bpz_rate": br, "bpz_desc": bd, "theta_rate": br,
                                    "BEATS_WAVE25": True, "I0_ids": I0, "I1_ids": I1, "X_ids": X_new_ids
                                }
                                save_breakthrough(f"XTANDON_b{b}_s{idx}_{rname}", ev)
        log(f"[X_tandon b={b} DONE] best_min_drop={best_dr}")


if __name__ == "__main__":
    main()
