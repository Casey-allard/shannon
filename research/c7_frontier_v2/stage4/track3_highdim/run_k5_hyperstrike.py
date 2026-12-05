"""
run_k5_hyperstrike.py — Stage 4 Track 3C: Deep K5 Hyper-Strike (d=9, target b >= 113 -> 41,471 [3.258988]).
Attacks our closest Track 3 target (already at b=106 in 15s and quotient k=16 E=1 / k=17 E=2!):
  1. Part 1: Full-5D 2,401-vert translation quotients G_v^{(5)} / <w> across diverse weight-4/5 v's
     and optimal w's (checking exact non-degeneracy via 4D clique/alpha check, targeting k=16 [b=112]
     -> unroll to 16,807 verts + CP-SAT LNS to b>=113, AND k=17 [b=119 -> 43,673]!).
  2. Part 2: Complete sweep of ALL 15 weight-5 K5 shift vectors v in full 16,807-vert G_v^{(5)}!
  3. Part 3: Deep 40M-step SA + 1M-iter Tabu + CP-SAT LNS on the top 3 K5 shift vectors!
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from track3_driver import (
    THRESH_RATE,
    TRACK_DIR,
    build_cayley_z7_5_csr,
    cpsat_lns_polish,
    i32p,
    load_lib,
    log,
    run_fixed_tuple_sa,
    run_fixed_tuple_tabu,
    verify_c7_indset_coords,
    verify_sep_coords,
)

POW5 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
POW4 = np.array([7**3, 7**2, 7, 1], dtype=np.int32)
RESULTS_PATH = TRACK_DIR / "k5_hyperstrike_results.json"


def verify_k5_exact(v_shift: List[int], B0_coords: np.ndarray) -> Dict:
    v = np.array(v_shift, dtype=np.int32) % 7
    B0 = np.ascontiguousarray(B0_coords, dtype=np.int32) % 7
    e0, u0 = verify_c7_indset_coords(B0)
    sep2 = verify_sep_coords(B0, (B0 + 2 * v[None, :]) % 7)
    sep3 = verify_sep_coords(B0, (B0 + 3 * v[None, :]) % 7)
    valid = (e0 == 0 and u0 == len(B0) and sep2 == 0 and sep3 == 0)
    b = len(B0)
    n9 = 367 * b
    rate = n9 ** (1.0 / 9.0)
    return {
        "valid": valid, "e0": e0, "uniq": u0, "sep2": sep2, "sep3": sep3,
        "b": b, "N_d9": n9, "rate": rate, "beats_record": (valid and rate > THRESH_RATE),
    }


def save_win(tag: str, v: List[int], ver: Dict, coords_list) -> None:
    p = TRACK_DIR / f"WITNESS_RECORD_{tag}.json"
    p.write_text(json.dumps({"type": "K5", "tag": tag, "v": v, "ver": ver, "B0_coords": coords_list}, indent=2))
    log(f"*** WORLD RECORD K5 WITNESS SAVED TO {p} (b={ver['b']}, N9={ver['N_d9']}, rate={ver['rate']:.6f}) ***")


def build_trans_quotient_csr(v: List[int], w: List[int]) -> Tuple[np.ndarray, np.ndarray, np.ndarray, int, List[int]]:
    """
    Build exact 2,401-vert Cayley quotient G_v^{(5)} / <w> on Z_7^4.
    Returns (qrp, qci, q_coords_2401, j0, other_axes).
    """
    v_arr = np.array(v, dtype=np.int32) % 7
    w_arr = np.array(w, dtype=np.int32) % 7
    j0 = int(np.nonzero(w_arr)[0][0])
    # Normalize w so w[j0] == 1 mod 7
    inv = pow(int(w_arr[j0]), 5, 7)
    w_arr = (w_arr * inv) % 7
    assert w_arr[j0] == 1
    other = [j for j in range(5) if j != j0]

    box = np.indices((3, 3, 3, 3, 3)).reshape(5, -1).T.astype(np.int32) - 1
    ind5 = np.zeros(16807, dtype=np.uint8)
    for mult in (0, 2, 5, 3, 4):
        sh = (box + mult * v_arr[None, :]) % 7
        ind5[sh @ POW5] = 1
    ind5[0] = 0
    # Verify zero self-loops for <w>
    for k in range(1, 7):
        kw = (k * w_arr) % 7
        assert ind5[int(kw @ POW5)] == 0, f"Self-loop in <w> for v={v}, w={w}!"

    coords5 = np.indices((7, 7, 7, 7, 7)).reshape(5, -1).T.astype(np.int32)
    sv = coords5[ind5 == 1]
    proj = (sv[:, other] - sv[:, j0 : j0 + 1] * w_arr[None, other]) % 7
    qind = np.zeros(2401, dtype=np.uint8)
    qind[proj @ POW4] = 1
    qind[0] = 0

    coords4 = np.indices((7, 7, 7, 7)).reshape(4, -1).T.astype(np.int32)
    offsets4 = coords4[qind == 1]
    qdeg = len(offsets4)
    nb = (coords4[:, None, :] + offsets4[None, :, :]) % 7
    nb_ids = np.sum(nb * POW4[None, None, :], axis=2, dtype=np.int32)
    nb_ids.sort(axis=1)
    qrp = np.arange(2402, dtype=np.int32) * qdeg
    qci = np.ascontiguousarray(nb_ids.ravel(), dtype=np.int32)
    return qrp, qci, coords4, j0, other


def unroll_quotient_to_5d(S4: np.ndarray, coords4: np.ndarray, w: List[int], j0: int, other: List[int]) -> np.ndarray:
    """Expand a size-k quotient set in Z_7^4 into exact size-7k vertices in Z_7^5."""
    w_arr = np.array(w, dtype=np.int32) % 7
    inv = pow(int(w_arr[j0]), 5, 7)
    w_arr = (w_arr * inv) % 7
    pts5 = []
    for idx in S4.tolist():
        c4 = coords4[idx]
        base = np.zeros(5, dtype=np.int32)
        for ii, ax in enumerate(other):
            base[ax] = c4[ii]
        for k in range(7):
            pts5.append((base + k * w_arr) % 7)
    pts5_arr = np.array(pts5, dtype=np.int32)
    return (pts5_arr @ POW5).astype(np.int32)


def enumerate_weight5_v() -> List[List[int]]:
    coords = np.indices((7, 7, 7, 7, 7)).reshape(5, -1).T.astype(np.int32)
    seen = set()
    out = []
    for row in coords:
        if np.any(row == 0):
            continue
        r2 = np.minimum((2 * row) % 7, 7 - (2 * row) % 7)
        r3 = np.minimum((3 * row) % 7, 7 - (3 * row) % 7)
        if np.max(r2) < 2 or np.max(r3) < 2:
            continue
        can = tuple(sorted(int(min(x, 7 - x)) for x in row))
        if can not in seen:
            seen.add(can)
            out.append(list(can))
    return out


def select_best_full5d_quotients(v_list: List[List[int]]) -> List[Tuple[int, List[int], List[int]]]:
    """For each weight-5 v, find top full-support (all 5 coords nonzero or weight-4) w with lowest qdeg AND high qdeg diversity."""
    coords5 = np.indices((7, 7, 7, 7, 7)).reshape(5, -1).T.astype(np.int32)
    box = np.indices((3, 3, 3, 3, 3)).reshape(5, -1).T.astype(np.int32) - 1
    dirs_w = []
    for row in coords5:
        nz = np.nonzero(row)[0]
        if len(nz) > 0 and row[nz[0]] == 1 and len(nz) >= 4:
            dirs_w.append(row)
    dirs_w = np.array(dirs_w, dtype=np.int32)
    w_mults = np.empty((len(dirs_w), 6), dtype=np.int32)
    for k in range(1, 7):
        w_mults[:, k - 1] = ((k * dirs_w) % 7) @ POW5

    picks = []
    for v in v_list:
        v_arr = np.array(v, dtype=np.int32)
        ind = np.zeros(16807, dtype=np.uint8)
        for mult in (0, 2, 5, 3, 4):
            sh = (box + mult * v_arr[None, :]) % 7
            ind[sh @ POW5] = 1
        ind[0] = 0
        valid_w = np.all(ind[w_mults] == 0, axis=1)
        # Filter out degenerate w where (v - k*w) mod 7 has Hamming weight <= 2 for any k in 0..6
        # (since weight-1 v-kw collapses G_v/<w> into K_7 x (C_7^4/<w'>) which is provably <= 15!)
        for k in range(1, 7):
            diff_vk = (v_arr[None, :] - k * dirs_w) % 7
            hw = np.sum(diff_vk != 0, axis=1)
            valid_w &= (hw >= 3)
        vw_idx = np.nonzero(valid_w)[0]
        if len(vw_idx) == 0:
            continue
        fI = np.fft.fftn(ind.reshape(7, 7, 7, 7, 7).astype(np.float64))
        A = np.rint(np.fft.ifftn(np.abs(fI) ** 2).real).astype(np.int64).ravel()
        ov = np.sum(A[w_mults[vw_idx]], axis=1)
        order = np.argsort(ov)[::-1]
        sv = coords5[ind == 1]
        w = dirs_w[vw_idx[order[0]]]
        j0 = int(np.nonzero(w)[0][0])
        other = [j for j in range(5) if j != j0]
        proj = (sv[:, other] - sv[:, j0 : j0 + 1] * w[None, other]) % 7
        qind = np.zeros(2401, dtype=np.uint8)
        qind[proj @ POW4] = 1
        qind[0] = 0
        qdeg = int(qind.sum())
        picks.append((qdeg, v, w.tolist()))
    picks.sort()
    return picks


def main() -> None:
    t0 = time.time()
    lib = load_lib(n_threads=6)
    w5_vs = enumerate_weight5_v()
    log(f"\n================ TRACK 3C: K5 HYPER-STRIKE ({len(w5_vs)} weight-5 shifts!) ================")
    res = {"quotients": [], "weight5_full": [], "deep_polish": []}

    # PART 1: Strictly non-degenerate (min_k Hamming(v-kw) >= 3) 2,401-vert quotients G_v / <w>
    log("\n--- Part 1: Non-Degenerate Full-5D 2,401-vert Quotients G_v^{(5)} / <w> (target k=16 -> b=112, k=17 -> b=119!) ---")
    q_cands = select_best_full5d_quotients(w5_vs)[:8]

    pid4 = np.zeros(2401, dtype=np.int32)
    wts4 = np.ones(2401, dtype=np.int32)
    for qi, (qdeg, v, w) in enumerate(q_cands):
        qrp, qci, coords4, j0, other = build_trans_quotient_csr(v, w)
        e_sa, S_sa = run_fixed_tuple_sa(
            lib, 2401, qrp, qci, pid4, [0], [2401], [16],
            n_restarts=12, steps_per_restart=5_000_000,
            T_start=0.80, T_end=0.04, n_cycles=2,
            local_slide_prob=0.55, bucket_prob=0.35, base_seed=310000 + qi * 101,
        )
        e_tb, S_tb = run_fixed_tuple_tabu(
            lib, 2401, qrp, qci, pid4, [0], [2401], [16],
            n_restarts=12, iters_per_restart=300_000,
            tabu_base=10, kick_patience=20_000,
            init_S=S_sa if e_sa > 0 else None, base_seed=320000 + qi * 101,
        )
        e16, S16 = (e_sa, S_sa) if e_sa <= e_tb else (e_tb, S_tb)
        if e16 > 0 and e16 <= 2:
            e_cp, S_cp = cpsat_lns_polish(
                2401, qrp, qci, S16, pid4, wts4, [0], [2401],
                n_free_extra=12, n_rounds=6, time_per_round=3.0, min_targets=[16], seed=330000 + qi,
            )
            if e_cp == 0 and len(S_cp) >= 16:
                e16, S16 = 0, S_cp

        log(f"  [Q{qi:02d}] v={v} w={w} qdeg={len(qci)//2401} | k=16 (b=112): SA_E={e_sa}, Tabu_E={e_tb}, best_E={e16}")
        rec = {"v": v, "w": w, "qdeg": len(qci) // 2401, "k16_E": e16}

        if e16 == 0:
            # UNROLL b=112 into full 16,807-vert G_v^{(5)} and try to push 112 -> 113+!!
            log(f"  *** HIT k=16 (b=112) ON v={v} w={w}!! Testing k=17 AND unrolling to 16,807 verts for b>=113!! ***")
            e17, S17 = run_fixed_tuple_sa(
                lib, 2401, qrp, qci, pid4, [0], [2401], [17],
                n_restarts=18, steps_per_restart=8_000_000, T_start=0.80, T_end=0.04, n_cycles=2,
                local_slide_prob=0.55, bucket_prob=0.35, init_S=S16, base_seed=340000 + qi,
            )
            log(f"    -> k=17 (b=119): SA_E={e17}")
            rec["k17_E"] = e17
            rp5, ci5, coords5 = build_cayley_z7_5_csr(v)
            if e17 == 0:
                ids119 = unroll_quotient_to_5d(S17, coords4, w, j0, other)
                ver = verify_k5_exact(v, coords5[ids119])
                log(f"    -> VERIFIED k=17 b={ver['b']} N9={ver['N_d9']} rate={ver['rate']:.6f} valid={ver['valid']}")
                if ver["beats_record"]:
                    save_win(f"K5_Q17_b{ver['b']}", v, ver, coords5[ids119].tolist())

            ids112 = unroll_quotient_to_5d(S16, coords4, w, j0, other)
            ver112 = verify_k5_exact(v, coords5[ids112])
            log(f"    -> Unrolled 112 verified: valid={ver112['valid']} b={ver112['b']}! Launching 16,807-vert LNS+Tabu+SA for b=113..115!")
            pid5 = np.zeros(16807, dtype=np.int32)
            wts5 = np.ones(16807, dtype=np.int32)
            e_lns, S_lns = cpsat_lns_polish(
                16807, rp5, ci5, ids112, pid5, wts5, [0], [16807],
                n_free_extra=35, n_rounds=16, time_per_round=4.0, seed=350000 + qi,
            )
            log(f"    -> Unrolled CP-SAT LNS: E={e_lns}, b={len(S_lns)}")
            if e_lns == 0 and len(S_lns) >= 113:
                ver = verify_k5_exact(v, coords5[S_lns])
                if ver["beats_record"]:
                    save_win(f"K5_unroll_b{ver['b']}", v, ver, coords5[S_lns].tolist())
            for tb in (113, 114, 115):
                e5, S5 = run_fixed_tuple_tabu(
                    lib, 16807, rp5, ci5, pid5, [0], [16807], [tb],
                    n_restarts=18, iters_per_restart=600_000, tabu_base=14, kick_patience=30_000,
                    init_S=S_lns if e_lns == 0 else ids112, base_seed=360000 + tb * 17 + qi,
                )
                log(f"    -> Unrolled Tabu b={tb}: E={e5}")
                if e5 == 0:
                    ver = verify_k5_exact(v, coords5[S5])
                    if ver["beats_record"]:
                        save_win(f"K5_unroll_tabu_b{ver['b']}", v, ver, coords5[S5].tolist())
        res["quotients"].append(rec)
        RESULTS_PATH.write_text(json.dumps(res, indent=2))

    # PART 2: Complete sweep of ALL 15 weight-5 K5 shift vectors v in full 16,807-vert G_v^{(5)}!
    log(f"\n--- Part 2: Complete Sweep of ALL {len(w5_vs)} Weight-5 K5 Shifts in Full 16,807-vert G_v^(5) ---")
    pid5 = np.zeros(16807, dtype=np.int32)
    wts5 = np.ones(16807, dtype=np.int32)
    w5_rank = []
    for vi, v in enumerate(w5_vs):
        rp5, ci5, coords5 = build_cayley_z7_5_csr(v)
        deg = int(rp5[1])
        # Probe at b=110 directly (12 restarts x 10M SA + Tabu!)
        e_sa, S_sa = run_fixed_tuple_sa(
            lib, 16807, rp5, ci5, pid5, [0], [16807], [110],
            n_restarts=12, steps_per_restart=10_000_000,
            T_start=0.80, T_end=0.04, n_cycles=2,
            local_slide_prob=0.55, bucket_prob=0.35, base_seed=410000 + vi * 131,
        )
        e_tb, S_tb = run_fixed_tuple_tabu(
            lib, 16807, rp5, ci5, pid5, [0], [16807], [110],
            n_restarts=12, iters_per_restart=400_000,
            tabu_base=14, kick_patience=25_000,
            init_S=S_sa, base_seed=420000 + vi * 131,
        )
        eb, Sb = (e_sa, S_sa) if e_sa <= e_tb else (e_tb, S_tb)
        log(f"  [W5-{vi:02d}] v={v} deg={deg} | b=110: SA_E={e_sa}, Tabu_E={e_tb}, best_E={eb} (b-E={110-eb})")
        rec = {"v": v, "deg": deg, "b110_SA_E": e_sa, "b110_Tabu_E": e_tb, "b110_E": eb}
        res["weight5_full"].append(rec)
        w5_rank.append((eb, deg, v, Sb))
        RESULTS_PATH.write_text(json.dumps(res, indent=2))

    # PART 3: Deep Strike (40M-step SA + 1M-iter Tabu + CP-SAT LNS) on TOP 3 Weight-5 K5 Shifts!
    w5_rank.sort(key=lambda x: (x[0], x[1]))
    log("\n--- Part 3: Deep 40M-step SA + 1M-iter Tabu + CP-SAT LNS on Top 3 Weight-5 K5 Shifts ---")
    for rank_i, (eb0, deg, v, S_init) in enumerate(w5_rank[:3]):
        rp5, ci5, coords5 = build_cayley_z7_5_csr(v)
        log(f"\n  [DEEP #{rank_i+1}] v={v} deg={deg} (b=110 had E={eb0})")
        for tb in (110, 112, 113):
            e_sa, S_sa = run_fixed_tuple_sa(
                lib, 16807, rp5, ci5, pid5, [0], [16807], [tb],
                n_restarts=18, steps_per_restart=35_000_000,
                T_start=0.85, T_end=0.035, n_cycles=3,
                local_slide_prob=0.55, bucket_prob=0.35, init_S=S_init, base_seed=510000 + rank_i * 1000 + tb,
            )
            e_tb, S_tb = run_fixed_tuple_tabu(
                lib, 16807, rp5, ci5, pid5, [0], [16807], [tb],
                n_restarts=18, iters_per_restart=1_000_000,
                tabu_base=14, kick_patience=40_000,
                init_S=S_sa, base_seed=520000 + rank_i * 1000 + tb,
            )
            eb, Sb = (e_sa, S_sa) if e_sa <= e_tb else (e_tb, S_tb)
            if eb > 0 and eb <= 8:
                e_cp, S_cp = cpsat_lns_polish(
                    16807, rp5, ci5, Sb, pid5, wts5, [0], [16807],
                    n_free_extra=35, n_rounds=10, time_per_round=4.0, min_targets=[tb], seed=530000 + tb,
                )
                if e_cp == 0 and len(S_cp) >= tb:
                    eb, Sb = 0, S_cp
            log(f"    [DEEP v={v} b={tb}] SA_E={e_sa}, Tabu_E={e_tb}, best_E={eb} (b-E={tb-eb})")
            res["deep_polish"].append({"v": v, "b": tb, "SA_E": e_sa, "Tabu_E": e_tb, "best_E": eb})
            RESULTS_PATH.write_text(json.dumps(res, indent=2))
            if eb == 0:
                S_init = Sb
                ver = verify_k5_exact(v, coords5[Sb])
                log(f"    *** VERIFIED ZERO-EDGE b={ver['b']} N9={ver['N_d9']} rate={ver['rate']:.6f} valid={ver['valid']} ***")
                if ver["beats_record"]:
                    save_win(f"K5_deep_b{ver['b']}", v, ver, coords5[Sb].tolist())
            elif eb >= 6 and tb < 113:
                break

    log(f"\n=== Track 3C K5 Hyper-Strike Complete in {time.time()-t0:.1f}s! ===")


if __name__ == "__main__":
    main()
