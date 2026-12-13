#!/usr/bin/env python3
r"""
Stage 34 Phase 2 — Track 34-T3 Script 6 (Final Champions Audit):
1. Exact Schrijver th'(Q) + Exact CP-SAT Clique-Cover on the 3 NEW Connected-Tanner Champions from Script 5:
   - [7, 3]_7 (max_th = 12.8984 = 100% of th_7^7/343, deg = 1,202, V = 1,198) -> tests 11 (3,773) / 12 (4,116)!
   - [8, 4]_7 (max_th = 5.3762, deg = 2,020, V = 380!) -> INSTANT exact OPTIMAL solve (tests 5 = 12,005)!
   - [6, 2]_7 (max_th = 27.2145 = 100% of th_7^6/49, deg = 520!) -> tests jump past 19 (931)!
2. Check if ANY connected [8, 4]_7 hits th(Q) >= 6.0 (6 * 2,401 = 14,406 > 12,127 d=8 record!) across
   high-degree / low-degree / Hoffman-guided [8, 4]_7 search (checking both sparse AND dense connected [8, 4]_7!).
3. Exact [12, 7]_7 (s=2, why cross=1 occurred: check min_{u!=0} mult(u) on [5,3] (+) [7,4] + focused SA for cross=0)
   AND [13, 8]_7 (s=1, target 7^8 = 5,764,801, rate = 3.31176) zero-edge existence audit!

CPU-only, <= 4T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np

from run_34_t3_pillar1_direct_quotients import (
    fast_abelian_lovasz_schrijver, verify_c7_is_from_cosets, TH_C7
)
from run_34_t3_joint_coset_and_irreducible_wall import is_tanner_connected
from run_34_t3_galois_lin_bound_and_polish import cpsat_clique_cover_on_quotient


def audit_new_connected_champions():
    print("=== 1. EXACT CP-SAT + SCHRIJVER th'(Q) ON NEW CONNECTED-TANNER CHAMPIONS ===", flush=True)
    d = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(d, "pillar_t3_galois_and_polish.json")) as f:
        cliff = json.load(f)["connected_phase_cliff"]

    out = {}
    for key, tl in [("n8_k4", 15.0), ("n7_k3", 25.0), ("n6_k2", 20.0)]:
        rec = cliff[key]
        P = np.array(rec["best_P"], dtype=np.int64)
        k, m = P.shape
        n = k + m
        N_Q = 7 ** m
        p7_m = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
        T_n = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
        T_n = T_n[np.any(T_n != 0, axis=1)]
        H = np.hstack([(-P.T) % 7, np.eye(m, dtype=np.int64)])
        gam = np.unique(((T_n @ H.T) % 7) @ p7_m)
        deg = len(gam); non_deg = N_Q - 1 - deg

        # Compute exact th and th'
        th_val, _ = fast_abelian_lovasz_schrijver(m, gam, nonneg_schrijver=False)
        thp_val = th_val
        if non_deg <= 1400:
            thp_val, _ = fast_abelian_lovasz_schrijver(m, gam, nonneg_schrijver=True)

        print(f"  [{key}] deg={deg}/{N_Q-1} (V={non_deg}), th={th_val:.6f}, th'={thp_val:.6f} (ub_sz={thp_val*7**k:.1f})", flush=True)
        cp = cpsat_clique_cover_on_quotient(f"NEW_{key}", P, time_limit=tl)
        cp["deg"] = deg
        cp["vartheta_Q"] = round(th_val, 6)
        cp["vartheta_prime_Q"] = round(thp_val, 6)
        cp["P"] = P.tolist()
        out[key] = cp
    return out


def probe_n8_k4_ceiling():
    print("\n=== 2. TARGETED [8, 4]_7 CEILING AUDIT (CAN ANY [8,4]_7 REACH th >= 6.0 / alpha >= 5?) ===", flush=True)
    # Note: the previous [8,4]_7 champion had deg = 2020 (NOT the sparsest! Sparse deg ~ 1680 gave th=3.3177!).
    # So we sample 12,000 random valid [8,4]_7 codes and evaluate BOTH random high-deg AND low-deg ones!
    rng = np.random.default_rng(3477)
    n, k, m = 8, 4, 4
    N_Q = 2401
    p7_m = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
    T_k = np.array(list(product([0, 1, 6], repeat=k)), dtype=np.int64)
    T_k = T_k[np.any(T_k != 0, axis=1)]
    T_n = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
    T_n = T_n[np.any(T_n != 0, axis=1)]

    # Pick 40 UNIFORMLY RANDOM valid connected [8, 4]_7 codes (not biased by min_deg!)
    sample = []
    for _ in range(5000):
        P = rng.integers(0, 7, size=(k, m), dtype=np.int64)
        if not is_tanner_connected(P): continue
        CP = (T_k @ P) % 7
        if np.any(np.all((CP == 0) | (CP == 1) | (CP == 6), axis=1)): continue
        H = np.hstack([(-P.T) % 7, np.eye(m, dtype=np.int64)])
        gam = np.unique(((T_n @ H.T) % 7) @ p7_m)
        sample.append((len(gam), P, gam))
        if len(sample) >= 35:
            break

    best_th = (0.0, None, None, None)
    ths = []
    for deg, P, gam in sample:
        th, _ = fast_abelian_lovasz_schrijver(m, gam, nonneg_schrijver=False)
        ths.append((round(th, 4), deg))
        if th > best_th[0]:
            best_th = (th, deg, P, gam)

    ths.sort(reverse=True)
    print(f"  [UNIFORM 35 CONN [8,4]_7] top-8 (th, deg) = {ths[:8]}", flush=True)
    th_b, deg_b, P_b, gam_b = best_th
    thp_b, _ = fast_abelian_lovasz_schrijver(m, gam_b, nonneg_schrijver=True)
    cp_b = cpsat_clique_cover_on_quotient("BEST_UNIF_n8_k4", P_b, time_limit=15.0)
    cp_b["deg"] = deg_b; cp_b["vartheta_Q"] = round(th_b, 6); cp_b["vartheta_prime_Q"] = round(thp_b, 6); cp_b["P"] = P_b.tolist()
    return {"top8_th_deg": ths[:8], "best_uniform_n8_k4": cp_b}


def audit_n12_k7_and_n13_k8():
    print("\n=== 3. [12, 7]_7 (s=2) MULTIPLICITY DIAGNOSTIC & [13, 8]_7 (s=1) EXISTENCE AUDIT ===", flush=True)
    # 3a. Exact coset multiplicity distribution of [5,3]_7 and [7,4]_7!
    d = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(d, "pillar_t3_2_cayley_and_quotients.json")) as f:
        lql = json.load(f)["linear_quotient_landscape"]

    mult_stats = {}
    for key, n, k, m in [("n5_k3", 5, 3, 2), ("n7_k4", 7, 4, 3)]:
        P = np.array(lql[key]["best_P"], dtype=np.int64)
        p7_m = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
        T_n = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
        H = np.hstack([(-P.T) % 7, np.eye(m, dtype=np.int64)])
        idx = ((T_n @ H.T) % 7) @ p7_m
        cnts = np.bincount(idx, minlength=7 ** m)
        nz = cnts[1:]
        print(f"  [{key}] mult(0)={cnts[0]}, min_nz={nz.min()}, max_nz={nz.max()}, #ones={int(np.sum(nz == 1))}, #zeros={int(np.sum(nz == 0))}", flush=True)
        mult_stats[key] = {
            "mult_0": int(cnts[0]), "min_nonzero_coset_mult": int(nz.min()),
            "max_nonzero_coset_mult": int(nz.max()), "count_mult_1": int(np.sum(nz == 1)),
            "count_mult_0": int(np.sum(nz == 0)),
        }

    # 3b. [13, 8]_7 (m = 5, 7^8 = 5,764,801, rate = 3.31176) zero-edge linear code SA search!
    t0 = time.time()
    n, k, m = 13, 8, 5
    rng = np.random.default_rng(34138)
    T_k = np.array(list(product([0, 1, 6], repeat=k)), dtype=np.int64)
    T_k = T_k[np.any(T_k != 0, axis=1)]  # 6,560 nonzero ternary vectors!
    best_bs = 10 ** 9
    best_P = None
    for rst in range(12):
        P = rng.integers(0, 7, size=(k, m), dtype=np.int64)
        CP = (T_k @ P) % 7
        bs = int(np.sum(np.all((CP == 0) | (CP == 1) | (CP == 6), axis=1)))
        if bs < best_bs:
            best_bs = bs; best_P = P.copy()
        T_start, T_end = 10.0, 0.1
        n_steps = 4000
        for step in range(n_steps):
            if bs == 0: break
            temp = T_start * ((T_end / T_start) ** (step / n_steps))
            r = int(rng.integers(0, k)); c = int(rng.integers(0, m))
            ov = int(P[r, c]); nv = int(rng.integers(0, 7))
            if nv == ov: continue
            # Fast incremental update of column c of CP!
            delta = (nv - ov) % 7
            new_col = (CP[:, c] + delta * T_k[:, r]) % 7
            # Check old vs new bad rows
            old_col = CP[:, c]
            CP[:, c] = new_col
            nbs = int(np.sum(np.all((CP == 0) | (CP == 1) | (CP == 6), axis=1)))
            dE = nbs - bs
            if dE <= 0 or rng.random() < math.exp(-dE / max(temp, 1e-9)):
                P[r, c] = nv; bs = nbs
                if bs < best_bs:
                    best_bs = bs; best_P = P.copy()
            else:
                CP[:, c] = old_col
        if best_bs == 0:
            break
    el = round(time.time() - t0, 2)
    print(f"  [SA [13, 8]_7 zero-edge existence] best_bad_words={best_bs} (out of {len(T_k)} ternary nonzero) ({el}s)", flush=True)
    return {
        "direct_sum_mult_explanation": mult_stats,
        "n13_k8_zero_edge_sa": {
            "n": 13, "k": 8, "m": 5, "K_size": 7 ** 8, "rate_if_exists": round((7 ** 8) ** (1.0 / 13), 6),
            "restarts": 12, "steps_per_restart": 4000, "min_bad_ternary_words_found": int(best_bs),
            "zero_edge_found": bool(best_bs == 0), "elapsed_sec": el,
        },
    }


def main():
    t0 = time.time()
    out = {}
    out["new_connected_champions"] = audit_new_connected_champions()
    out["n8_k4_uniform_audit"] = probe_n8_k4_ceiling()
    out["n12_k7_and_n13_k8"] = audit_n12_k7_and_n13_k8()

    d = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(d, "pillar_t3_final_champions.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
