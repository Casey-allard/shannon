"""
run_ac10.py — Stage 4 Track 3B Flagship: AC-10 (P_17 + tau' in C_7^5 -> d=10, 34,095 active vars).
Target: a_0^2 + 16 * a_Q * a_N >= 135,092 (rate > 3.258839180620259).

Combines:
  1. Lifted AC-8 -> AC-10 crystal seeds (via x_4 in {0, 2, 5}, 100% invariant under x_4 -> -x_4!) + random starts
  2. Zero-A0 Two-Partition Flagship: (0, 92, 92) -> 135,424 (+33.62 Lovasz headroom, zero A0 orbit rigidity!)
  3. Balanced Three-Partition Flagship: (107, 88, 88), (96, 89, 89), (80, 90, 90), (80, 88, 92), (88, 90, 90), (89, 90, 90)
  4. C++20 Parallel Exact Detailed-Balance SA + Tabu Dislocation-Glide + OR-Tools CP-SAT LNS Polish
  5. 100% Independent Zero-Edge Verification directly on all 17 vertex sets in Z_7^5!
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from track3_driver import (
    THRESH_RATE,
    TRACK_DIR,
    build_p17_equivariant_csr,
    cpsat_lns_polish,
    i32p,
    load_lib,
    log,
    run_fixed_tuple_sa,
    run_fixed_tuple_tabu,
    verify_p17_witness_from_scratch,
)

RESULTS_PATH = TRACK_DIR / "ac10_results.json"
POW5 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)


def save_witness_if_record(tag: str, ver: Dict) -> None:
    out_p = TRACK_DIR / f"WITNESS_RECORD_{tag}.json"
    out_p.write_text(json.dumps(ver, indent=2))
    log(f"*** WORLD RECORD AC-10 WITNESS SAVED TO {out_p} ***")


def lift_ac8_seed_to_ac10(lib, g10: Dict) -> Tuple[np.ndarray, np.ndarray]:
    """
    Build two exact zero-edge AC-10 crystal seeds by solving easy AC-8 (d=4, 4,700 vars)
    and lifting x_4 in {0, 2, 5} (which is independent in C_7 AND invariant under x_4 -> -x_4!).
    Returns (seed_3part_S, seed_2part_noA0_S).
    """
    log("\n--- Building Lifted AC-8 -> AC-10 Crystal Seeds (x_4 in {0, 2, 5}) ---")
    g8 = build_p17_equivariant_csr(d=4)
    N8 = g8["N_tot"]
    ns8 = g8["n_small"]
    n0_8, off1_8, off3_8 = g8["n0"], g8["off1"], g8["off3"]

    def lift_S8(S8: np.ndarray) -> np.ndarray:
        out_ids = []
        v2o = g10["vert_to_orb"]
        o2a1 = g10["orig_to_a1"]
        o2a3 = g10["orig_to_a3"]
        off1_10, off3_10 = g10["off1"], g10["off3"]
        for v in S8.tolist():
            if v < n0_8:
                orb4 = g8["orbits_ok"][v]
                c4 = g8["coords"][orb4]
                for x4 in (0, 2, 5):
                    c5 = np.column_stack([c4, np.full(len(c4), x4, dtype=np.int32)])
                    ids5 = (c5 @ POW5).astype(np.int32)
                    orbs5 = np.unique(v2o[ids5])
                    for oi in orbs5:
                        if oi >= 0:
                            out_ids.append(int(oi))
            elif v < off3_8:
                c4 = g8["coords"][g8["a1_orig"][v - off1_8]]
                for x4 in (0, 2, 5):
                    id5 = int(np.sum(np.append(c4, x4) * POW5))
                    a1i = int(o2a1[id5])
                    if a1i >= 0:
                        out_ids.append(off1_10 + a1i)
            else:
                c4 = g8["coords"][g8["a3_orig"][v - off3_8]]
                for x4 in (0, 2, 5):
                    id5 = int(np.sum(np.append(c4, x4) * POW5))
                    a3i = int(o2a3[id5])
                    if a3i >= 0:
                        out_ids.append(off3_10 + a3i)
        return np.unique(np.array(out_ids, dtype=np.int32))

    # 1. Solve quick 3-part AC-8 at (24, 25, 25) -> lifts to (72, 75, 75) in AC-10!
    seed_3p = np.zeros(0, dtype=np.int32)
    for k0, k1, k3 in [(3, 27, 27), (3, 25, 25), (3, 23, 23)]:
        e, S8 = run_fixed_tuple_sa(
            lib, N8, g8["row_ptr"], g8["col_idx"], g8["part_id"],
            [ns8, off1_8, off3_8], [n0_8, off3_8, N8], [k0, k1, k3],
            n_restarts=12, steps_per_restart=4_000_000,
            T_start=0.80, T_end=0.04, n_cycles=2,
            local_slide_prob=0.55, bucket_prob=0.35, base_seed=810000 + k1 * 17,
        )
        if e > 0:
            e2, S8_2 = run_fixed_tuple_tabu(
                lib, N8, g8["row_ptr"], g8["col_idx"], g8["part_id"],
                [ns8, off1_8, off3_8], [n0_8, off3_8, N8], [k0, k1, k3],
                n_restarts=12, iters_per_restart=250_000, tabu_base=10, kick_patience=20_000,
                init_S=S8, base_seed=811000 + k1 * 17,
            )
            if e2 < e:
                e, S8 = e2, S8_2
        log(f"  [AC-8 seed 3p ({8*k0},{k1},{k3})] E={e} (d=8 yield={64*k0*k0+16*k1*k3})")
        if e == 0:
            ver8 = verify_p17_witness_from_scratch(g8, S8)
            log(f"    -> AC-8 VERIFIED: valid={ver8['valid']} ({ver8['a0']},{ver8['aQ']},{ver8['aN']}) yield={ver8['yield_2d']} rate={ver8['rate']:.6f}")
            if ver8["valid"] and ver8["rate"] > THRESH_RATE:
                save_witness_if_record(f"AC8_seed_{ver8['a0']}_{ver8['aQ']}_{ver8['aN']}", ver8)
            seed_3p = lift_S8(S8)
            ver10 = verify_p17_witness_from_scratch(g10, seed_3p)
            log(f"    -> LIFTED TO AC-10: valid={ver10['valid']} ({ver10['a0']},{ver10['aQ']},{ver10['aN']}) yield={ver10['yield_2d']:,}")
            break

    # 2. Solve quick 2-part (A0=0) AC-8 at (0, 27, 27) / (0, 26, 26) -> lifts to (0, 81, 81) / (0, 78, 78)!
    pid2_8 = np.clip(g8["part_id"] - 1, 0, 1).astype(np.int32)
    seed_2p = np.zeros(0, dtype=np.int32)
    for k1, k3 in [(28, 29), (27, 27), (25, 25)]:
        e, S8 = run_fixed_tuple_sa(
            lib, N8, g8["row_ptr"], g8["col_idx"], pid2_8,
            [off1_8, off3_8], [off3_8, N8], [k1, k3],
            n_restarts=12, steps_per_restart=4_000_000,
            T_start=0.80, T_end=0.04, n_cycles=2,
            local_slide_prob=0.55, bucket_prob=0.35, base_seed=820000 + k1 * 23,
        )
        if e > 0:
            e2, S8_2 = run_fixed_tuple_tabu(
                lib, N8, g8["row_ptr"], g8["col_idx"], pid2_8,
                [off1_8, off3_8], [off3_8, N8], [k1, k3],
                n_restarts=12, iters_per_restart=250_000, tabu_base=10, kick_patience=20_000,
                init_S=S8, base_seed=821000 + k1 * 23,
            )
            if e2 < e:
                e, S8 = e2, S8_2
        log(f"  [AC-8 seed 2p (0,{k1},{k3})] E={e} (d=8 yield={16*k1*k3})")
        if e == 0:
            ver8 = verify_p17_witness_from_scratch(g8, S8)
            log(f"    -> AC-8 2p VERIFIED: valid={ver8['valid']} ({ver8['a0']},{ver8['aQ']},{ver8['aN']}) yield={ver8['yield_2d']} rate={ver8['rate']:.6f}")
            if ver8["valid"] and ver8["rate"] > THRESH_RATE:
                save_witness_if_record(f"AC8_2p_{ver8['aQ']}_{ver8['aN']}", ver8)
            seed_2p = lift_S8(S8)
            ver10 = verify_p17_witness_from_scratch(g10, seed_2p)
            log(f"    -> LIFTED 2p TO AC-10: valid={ver10['valid']} ({ver10['a0']},{ver10['aQ']},{ver10['aN']}) yield={ver10['yield_2d']:,}")
            break

    return seed_3p, seed_2p


def run_ac10_tuple(
    lib, g10: Dict, tag: str, k0: int, kQ: int, kN: int,
    fixed_verts: Optional[List[int]] = None,
    init_S: Optional[np.ndarray] = None,
    n_restarts: int = 12, sa_steps: int = 12_000_000, tabu_iters: int = 350_000,
    seed_base: int = 900000,
) -> Dict:
    t0 = time.time()
    N = g10["N_tot"]
    ns = g10["n_small"]
    n0, off1, off3 = g10["n0"], g10["off1"], g10["off3"]
    rp, ci = g10["row_ptr"], g10["col_idx"]
    wts = g10["weight"]
    fixed_arr = np.array(fixed_verts, dtype=np.int32) if fixed_verts else None
    fixed_w0 = int(sum(wts[v] for v in (fixed_verts or [])))
    a0_tot = fixed_w0 + 8 * k0
    y10 = a0_tot * a0_tot + 16 * kQ * kN
    rate = y10 ** 0.1

    if k0 == 0 and not fixed_verts:
        # Clean 2-partition symmetric mode (A0 = empty!)
        pid = np.clip(g10["part_id"] - 1, 0, 1).astype(np.int32)
        plo, phi, tk = [off1, off3], [off3, N], [kQ, kN]
        min_t = [kQ, kN]
    else:
        pid = g10["part_id"]
        plo, phi, tk = [ns, off1, off3], [n0, off3, N], [k0, kQ, kN]
        min_t = [a0_tot, kQ, kN]

    e_sa, S_sa = run_fixed_tuple_sa(
        lib, N, rp, ci, pid, plo, phi, tk,
        n_restarts=n_restarts, steps_per_restart=sa_steps,
        T_start=0.80, T_end=0.04, n_cycles=2,
        local_slide_prob=0.55, bucket_prob=0.35,
        fixed_S=fixed_arr, init_S=init_S, base_seed=seed_base,
    )
    e_tb, S_tb = run_fixed_tuple_tabu(
        lib, N, rp, ci, pid, plo, phi, tk,
        n_restarts=n_restarts, iters_per_restart=tabu_iters,
        tabu_base=14, kick_patience=30_000,
        fixed_S=fixed_arr, init_S=S_sa if e_sa <= 35 else init_S,
        base_seed=seed_base + 5000,
    )
    e_cur, S_cur = (e_sa, S_sa) if e_sa <= e_tb else (e_tb, S_tb)

    if e_cur > 0 and e_cur <= 22:
        e_cp, S_cp = cpsat_lns_polish(
            N, rp, ci, S_cur, pid, wts, plo, phi, fixed_verts=fixed_verts,
            n_free_extra=35, n_rounds=6, time_per_round=4.0,
            min_targets=min_t, seed=seed_base + 9000,
        )
        if e_cp == 0:
            # Verify counts meet target
            ver_cp = verify_p17_witness_from_scratch(g10, S_cp)
            if ver_cp["valid"] and ver_cp["yield_2d"] >= y10:
                e_cur, S_cur = 0, S_cp
                log(f"  *** [{tag}] CP-SAT LNS REPAIRED TO ZERO-EDGE yield={ver_cp['yield_2d']:,}!! ***")

    dt = time.time() - t0
    log(
        f"[AC-10 {tag}] target=({a0_tot},{kQ},{kN}) yield={y10:,} ({rate:.6f}) | "
        f"SA_E={e_sa}, Tabu_E={e_tb}, best_E={e_cur} in {dt:.1f}s"
    )
    rec = {
        "tag": tag, "a0": a0_tot, "aQ": kQ, "aN": kN, "yield_10": y10, "rate": rate,
        "SA_E": e_sa, "Tabu_E": e_tb, "best_E": e_cur, "elapsed_s": round(dt, 2), "valid": False,
    }
    if e_cur == 0:
        ver = verify_p17_witness_from_scratch(g10, S_cur)
        rec["valid"] = ver["valid"]
        rec["verified_yield"] = ver["yield_2d"]
        rec["verified_rate"] = ver["rate"]
        log(f"  *** [AC-10 {tag}] 100% INDEPENDENT VERIFY: valid={ver['valid']} ({ver['a0']},{ver['aQ']},{ver['aN']}) yield={ver['yield_2d']:,} rate={ver['rate']:.6f} ***")
        if ver["valid"] and ver["rate"] > THRESH_RATE:
            save_witness_if_record(f"AC10_{tag}", ver)
    return rec, S_cur


def main() -> None:
    log("\n================ TRACK 3B FLAGSHIP: AC-10 (P_17 + tau' in C_7^5 -> d=10) ================")
    lib = load_lib(n_threads=6)
    g10 = build_p17_equivariant_csr(d=5)

    seed_3p, seed_2p = lift_ac8_seed_to_ac10(lib, g10)
    all_res = []

    # 1. TWO-PARTITION (A0 = 0) LADDER: warm-up -> (0, 88, 88) -> (0, 92, 92) [WIN!] -> (0, 88, 96) [WIN!]
    log("\n--- AC-10 Strike 1: Zero-A0 Two-Partition Ladder (+33.62 Lovasz Headroom!) ---")
    cur_2p = seed_2p if len(seed_2p) > 0 else None
    for tag, kQ, kN, rest, steps, iters in [
        ("2p_0_84_84", 84, 84, 12, 8_000_000, 250_000),
        ("2p_0_88_88", 88, 88, 12, 12_000_000, 350_000),
        ("2p_0_92_92_WIN", 92, 92, 18, 20_000_000, 500_000),
        ("2p_0_90_94_WIN", 90, 94, 18, 20_000_000, 500_000),
        ("2p_0_88_96_WIN", 88, 96, 12, 15_000_000, 400_000),
    ]:
        rec, S_out = run_ac10_tuple(
            lib, g10, tag, 0, kQ, kN, fixed_verts=None, init_S=cur_2p,
            n_restarts=rest, sa_steps=steps, tabu_iters=iters, seed_base=910000 + kQ * 100 + kN,
        )
        all_res.append(rec)
        RESULTS_PATH.write_text(json.dumps(all_res, indent=2))
        if rec["best_E"] == 0:
            cur_2p = S_out

    # 2. THREE-PARTITION BALANCED LADDER: warm-up -> highest-headroom WIN tuples!
    log("\n--- AC-10 Strike 2: Three-Partition Balanced Flagship (+33.2 to +33.9 Headroom!) ---")
    cur_3p = seed_3p if len(seed_3p) > 0 else None
    for tag, k0, kQ, kN, fverts, rest, steps, iters in [
        ("3p_80_84_84", 10, 84, 84, None, 12, 10_000_000, 300_000),
        ("3p_80_88_88", 10, 88, 88, None, 12, 14_000_000, 400_000),
        ("3p_107_88_88_WIN", 13, 88, 88, [0, 1], 18, 22_000_000, 500_000),
        ("3p_96_89_89_WIN", 12, 89, 89, None, 18, 22_000_000, 500_000),
        ("3p_80_90_90_WIN", 10, 90, 90, None, 18, 22_000_000, 500_000),
        ("3p_80_88_92_WIN", 10, 88, 92, None, 12, 18_000_000, 450_000),
        ("3p_88_90_90_WIN", 11, 90, 90, None, 18, 22_000_000, 500_000),
        ("3p_89_90_90_WIN", 11, 90, 90, [0], 18, 22_000_000, 500_000),
    ]:
        rec, S_out = run_ac10_tuple(
            lib, g10, tag, k0, kQ, kN, fixed_verts=fverts, init_S=cur_3p,
            n_restarts=rest, sa_steps=steps, tabu_iters=iters, seed_base=930000 + k0 * 1000 + kQ * 10 + kN,
        )
        all_res.append(rec)
        RESULTS_PATH.write_text(json.dumps(all_res, indent=2))
        if rec["best_E"] == 0 and fverts is None:
            cur_3p = S_out

    log(f"\n=== Track 3B (AC-10) Complete! Saved to {RESULTS_PATH} ===")


if __name__ == "__main__":
    main()
