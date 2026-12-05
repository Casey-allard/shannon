"""
run_k5_k6.py — Stage 4 Track 3A: Direct-Hit LB Compute on K5 (d=9, target b>=113 -> 41,471)
and K6 (d=10, target a>=165 -> 136,125).

Uses:
  1. K5 Symmetry Quotients (order-5 sigma, order-10 -sigma, order-6 T3+(-I2), order-7 translation)
     with C++20 Detailed-Balance SA + TabuMIS + OR-Tools CP-SAT!
  2. Full 16,807-vert K5 across top diverse shift vectors (warm-started from exact ref367 b=103 crystal!)
     with C++20 Detailed-Balance SA + TabuMIS + CP-SAT LNS Polish!
  3. Full 16,450-vert K6 (G_{sigma^2}^{(5)}) warm-started from exact ref367 a=146 crystal + random starts
     with C++20 Detailed-Balance SA + TabuMIS + CP-SAT LNS Polish!
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from ortools.sat.python import cp_model

from track3_driver import (
    REF367_PATH,
    THRESH_RATE,
    TRACK_DIR,
    build_cayley_z7_5_csr,
    build_k6_sigma2_csr,
    c7_dist,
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
RESULTS_PATH = TRACK_DIR / "k5_k6_results.json"


def load_ref367() -> np.ndarray:
    data = np.load(REF367_PATH)
    pts = np.rint(2.0 * data["X"]).astype(np.int32) % 7
    assert pts.shape == (367, 5)
    return pts


def verify_k5_witness_exact(v_shift: List[int], B0_coords: np.ndarray) -> Dict:
    """100% independent verification of K5 witness C_7[b,...,b] -> C_7^5 paired with ref367 in C_7^9."""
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
        "valid": valid,
        "e0": e0, "uniq": u0, "sep2": sep2, "sep3": sep3,
        "b": b, "N_d9": n9, "rate": rate, "beats_record": (valid and rate > THRESH_RATE),
    }


def verify_k6_witness_exact(A_coords: np.ndarray) -> Dict:
    """100% independent verification of K6 witness A in G_{sigma^2}^{(5)} -> 5*a^2 in C_7^10."""
    A = np.ascontiguousarray(A_coords, dtype=np.int32) % 7
    e0, u0 = verify_c7_indset_coords(A)
    A2 = A[:, [2, 3, 4, 0, 1]]
    sep2 = verify_sep_coords(A, A2)
    valid = (e0 == 0 and u0 == len(A) and sep2 == 0)
    a = len(A)
    n10 = 5 * a * a
    rate = n10 ** (1.0 / 10.0)
    return {
        "valid": valid,
        "e0": e0, "uniq": u0, "sep2": sep2,
        "a": a, "N_d10": n10, "rate": rate, "beats_record": (valid and rate > THRESH_RATE),
    }


def save_witness_if_record(tag: str, payload: Dict) -> None:
    out_p = TRACK_DIR / f"WITNESS_RECORD_{tag}.json"
    out_p.write_text(json.dumps(payload, indent=2))
    log(f"*** WORLD RECORD WITNESS SAVED TO {out_p} ***")


# -------------------------------------------------------------------------
# PART 1: K5 Symmetry Quotients (order-5 sigma, order-10 -sigma, order-6 T3+(-I2), order-7 cosets)
# -------------------------------------------------------------------------
def build_quotient_csr(
    rp: np.ndarray, ci: np.ndarray, coords: np.ndarray, orb_fn, order: int
) -> Tuple[np.ndarray, np.ndarray, List[List[int]], np.ndarray]:
    """Build exact conflict-free orbit quotient graph of a 16,807-vert CSR graph under orb_fn of given order."""
    N = len(coords)
    # Build permutation image table
    im = (orb_fn(coords) % 7) @ POW5
    seen = np.zeros(N, dtype=np.bool_)
    orbits_ok: List[List[int]] = []
    # Fast adjacency lookup using CSR binary search
    for u in range(N):
        if seen[u]:
            continue
        orb = []
        cur = u
        for _ in range(order):
            if not seen[cur]:
                seen[cur] = True
                orb.append(int(cur))
            cur = int(im[cur])
        orb.sort()
        # Check internal independence inside orb
        ok = True
        for i in range(len(orb)):
            x = orb[i]
            nbs = ci[rp[x] : rp[x + 1]]
            for j in range(i + 1, len(orb)):
                y = orb[j]
                idx = int(np.searchsorted(nbs, y))
                if idx < len(nbs) and nbs[idx] == y:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            orbits_ok.append(orb)

    orbits_ok.sort(key=lambda o: (len(o), o[0]))
    M = len(orbits_ok)
    v2o = np.full(N, -1, dtype=np.int32)
    weights = np.empty(M, dtype=np.int32)
    for oi, orb in enumerate(orbits_ok):
        weights[oi] = len(orb)
        for x in orb:
            v2o[x] = oi

    qrp = np.zeros(M + 1, dtype=np.int32)
    cols = []
    for oi, orb in enumerate(orbits_ok):
        # By automorphism symmetry, neighbors of orb[0] hit ALL conflicting orbits!
        # Wait: verify! If x in orb_i ~ y in orb_j, applying g maps x->orb[0] and y->y' in orb_j!
        # Still take union over orb for 100% safety if orb_fn is partial; fast since len(orb)<=10!
        nb_all = np.concatenate([ci[rp[x] : rp[x + 1]] for x in orb])
        oh = v2o[nb_all]
        oh = np.unique(oh[(oh >= 0) & (oh != oi)])
        cols.append(oh.astype(np.int32))
        qrp[oi + 1] = qrp[oi] + len(oh)
    qci = np.ascontiguousarray(np.concatenate(cols) if cols else np.zeros(0, dtype=np.int32), dtype=np.int32)
    return qrp, qci, orbits_ok, weights


def run_k5_quotients(lib) -> Dict:
    log("\n================ TRACK 3A PART 1: K5 SYMMETRY QUOTIENTS ================")
    out = {}

    quotient_specs = [
        ("K5_v11111_sigma5", [1, 1, 1, 1, 1], lambda c: c[:, [1, 2, 3, 4, 0]], 5, 23),
        ("K5_v11111_negsigma10", [1, 1, 1, 1, 1], lambda c: (-c[:, [1, 2, 3, 4, 0]]) % 7, 10, 12),
        ("K5_v00011_T3negI2_6", [0, 0, 0, 1, 1], lambda c: np.column_stack([c[:, 1], c[:, 2], (-c[:, 0]) % 7, (-c[:, 3]) % 7, (-c[:, 4]) % 7]), 6, 19),
        ("K5_v00111_negC2_2", [0, 0, 1, 1, 1], lambda c: np.column_stack([c[:, 1], (-c[:, 0]) % 7, c[:, 3], c[:, 4], c[:, 2]]), 12, 10),
        ("K5_v01111_T4_8", [0, 1, 1, 1, 1], lambda c: np.column_stack([(-c[:, 0]) % 7, c[:, 2], c[:, 3], c[:, 4], c[:, 1]]), 4, 29),
        # Translation quotients G_v / <w> (size 2,401 -> need 17 orbits = 119!)
        ("K5_v03460_trans_11111", [0, 3, 4, 6, 0], lambda c: (c + np.array([1, 1, 1, 1, 1], dtype=np.int32)) % 7, 7, 17),
        ("K5_v03460_trans_12312", [0, 3, 4, 6, 0], lambda c: (c + np.array([1, 2, 3, 1, 2], dtype=np.int32)) % 7, 7, 17),
        ("K5_v00011_trans_12312", [0, 0, 0, 1, 1], lambda c: (c + np.array([1, 2, 3, 1, 2], dtype=np.int32)) % 7, 7, 17),
        ("K5_v11111_trans_12345", [1, 1, 1, 1, 1], lambda c: (c + np.array([1, 2, 3, 4, 5], dtype=np.int32)) % 7, 7, 17),
        ("K5_v11111_trans_01235", [1, 1, 1, 1, 1], lambda c: (c + np.array([0, 1, 2, 3, 5], dtype=np.int32)) % 7, 7, 17),
    ]

    for name, v, fn, order, k_win in quotient_specs:
        t0 = time.time()
        rp, ci, coords = build_cayley_z7_5_csr(v)
        qrp, qci, orbs, wts = build_quotient_csr(rp, ci, coords, fn, order)
        M = len(orbs)
        if M == 0:
            log(f"[{name}] 0 conflict-free orbits — skipped.")
            continue
        # Only take full-size orbits (size == order) for uniform fixed-tuple search
        full_lo = int(np.searchsorted(wts, order))
        n_full = M - full_lo
        avg_deg = float(len(qci)) / max(1, M)
        log(f"[{name}] v={v} order={order} | M={M} (full={n_full}) avg_deg={avg_deg:.1f} | win_k={k_win} (-> b={k_win*order})")
        if n_full < k_win:
            continue

        pid = np.zeros(M, dtype=np.int32)
        best_zero_k = 0
        # Fast probe at k_win - 1 first; only escalate to k_win if k_win - 1 hits E <= 1!
        for tk in [max(1, k_win - 1), k_win]:
            e_sa, S_sa = run_fixed_tuple_sa(
                lib, M, qrp, qci, pid, [full_lo], [M], [tk],
                n_restarts=6, steps_per_restart=2_500_000,
                T_start=0.80, T_end=0.04, n_cycles=2,
                local_slide_prob=0.55, bucket_prob=0.35,
                base_seed=510000 + tk * 97 + abs(hash(name)) % 10000,
            )
            e_tb, S_tb = run_fixed_tuple_tabu(
                lib, M, qrp, qci, pid, [full_lo], [M], [tk],
                n_restarts=6, iters_per_restart=150_000,
                tabu_base=10, kick_patience=15_000,
                init_S=S_sa if e_sa > 0 else None,
                base_seed=520000 + tk * 97 + abs(hash(name)) % 10000,
            )
            e_best, S_best = (e_sa, S_sa) if e_sa <= e_tb else (e_tb, S_tb)
            if e_best > 0 and e_best <= 3:
                e_cp, S_cp = cpsat_lns_polish(
                    M, qrp, qci, S_best, pid, wts, [full_lo], [M],
                    n_free_extra=min(40, tk), n_rounds=3, time_per_round=2.5,
                    min_targets=[tk * order],
                )
                if e_cp == 0 and len(S_cp) >= tk:
                    e_best, S_best = 0, S_cp

            log(f"  [{name}] k={tk} (b={tk*order}) -> SA_E={e_sa}, Tabu_E={e_tb}, best_E={e_best} (zero_est={(tk-e_best)*order})")
            if e_best == 0:
                best_zero_k = len(S_best)
                verts = [x for oi in S_best.tolist() for x in orbs[oi]]
                ver = verify_k5_witness_exact(v, coords[verts])
                log(f"    -> VERIFIED ZERO-EDGE: valid={ver['valid']} b={ver['b']} N9={ver['N_d9']} rate={ver['rate']:.6f}")
                if ver["beats_record"]:
                    save_witness_if_record(name, {"type": "K5_quotient", "name": name, "v": v, "ver": ver, "B0_coords": coords[verts].tolist()})
            elif e_best >= 2:
                break
        out[name] = {"v": v, "order": order, "M": M, "n_full": n_full, "best_zero_b": best_zero_k * order, "elapsed_s": round(time.time() - t0, 2)}
    return out


# -------------------------------------------------------------------------
# PART 2: Full 16,807-vert K5 Strike (warm-started from ref367 b=103 crystal + random!)
# -------------------------------------------------------------------------
def get_ref367_k5_seed(v_shift: List[int]) -> np.ndarray:
    """Compute exact Max-IS of G_v[ref367] (takes ~0.5s) as a crystalline warm-start for full K5."""
    pts = load_ref367()
    v = np.array(v_shift, dtype=np.int32) % 7
    shifts = [(m * v) % 7 for m in (2, 5, 3, 4)]
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(len(pts))]
    for i in range(len(pts)):
        diff = (pts[i + 1 :] - pts[i]) % 7
        adj = np.zeros(len(diff), dtype=np.bool_)
        for sh in shifts:
            d = (diff - sh) % 7
            cd = np.minimum(d, 7 - d)
            adj |= np.all(cd <= 1, axis=1)
        for j_off in np.nonzero(adj)[0]:
            model.Add(x[i] + x[i + 1 + int(j_off)] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 5.0
    solver.parameters.num_search_workers = 4
    solver.parameters.linearization_level = 0
    st = solver.Solve(model)
    chosen = [i for i in range(len(pts)) if solver.Value(x[i]) == 1]
    ids = (pts[chosen] @ POW5).astype(np.int32)
    return ids


def run_k5_full(lib) -> Dict:
    log("\n================ TRACK 3A PART 2: FULL 16,807-VERT K5 STRIKE ================")
    out = {}
    targets_v = [
        ("K5_v03460_bragg", [0, 3, 4, 6, 0]),
        ("K5_v00011_lowdeg", [0, 0, 0, 1, 1]),
        ("K5_v00111", [0, 0, 1, 1, 1]),
        ("K5_v11111_sym", [1, 1, 1, 1, 1]),
        ("K5_v01111", [0, 1, 1, 1, 1]),
        ("K5_v11112", [1, 1, 1, 1, 2]),
    ]
    pid = np.zeros(16807, dtype=np.int32)
    wts = np.ones(16807, dtype=np.int32)

    for tag, v in targets_v:
        t0 = time.time()
        rp, ci, coords = build_cayley_z7_5_csr(v)
        seed_ids = get_ref367_k5_seed(v)
        log(f"\n[{tag}] v={v} deg={int(rp[1])} | ref367 crystal seed |S0|={len(seed_ids)}")

        # First test direct CP-SAT LNS expansion from seed_ids!
        e_lns, S_lns = cpsat_lns_polish(
            16807, rp, ci, seed_ids, pid, wts, [0], [16807],
            n_free_extra=20, n_rounds=8, time_per_round=3.0, seed=7001,
        )
        log(f"  [{tag}] CP-SAT LNS directly from ref367 seed: E={e_lns}, |S|={len(S_lns)} (b={len(S_lns)} -> N9={367*len(S_lns)})")
        best_b = len(S_lns) if e_lns == 0 else len(seed_ids)
        best_S = S_lns if e_lns == 0 else seed_ids

        # Escalate through target b = 109, 111, 113, 115 using Detailed-Balance SA + TabuMIS + CP-SAT LNS!
        for target_b in (109, 111, 113, 115):
            if target_b <= best_b:
                continue
            e_sa, S_sa = run_fixed_tuple_sa(
                lib, 16807, rp, ci, pid, [0], [16807], [target_b],
                n_restarts=12, steps_per_restart=8_000_000,
                T_start=0.80, T_end=0.04, n_cycles=2,
                local_slide_prob=0.55, bucket_prob=0.35,
                init_S=best_S, base_seed=610000 + target_b * 131 + sum(v) * 17,
            )
            e_tb, S_tb = run_fixed_tuple_tabu(
                lib, 16807, rp, ci, pid, [0], [16807], [target_b],
                n_restarts=12, iters_per_restart=350_000,
                tabu_base=12, kick_patience=25_000,
                init_S=S_sa if e_sa <= 25 else best_S,
                base_seed=620000 + target_b * 131 + sum(v) * 17,
            )
            e_cur, S_cur = (e_sa, S_sa) if e_sa <= e_tb else (e_tb, S_tb)
            log(f"  [{tag}] target b={target_b}: SA_E={e_sa}, Tabu_E={e_tb} (best_E={e_cur}, b-E={target_b-e_cur})")

            if e_cur > 0 and e_cur <= 18:
                e_cp, S_cp = cpsat_lns_polish(
                    16807, rp, ci, S_cur, pid, wts, [0], [16807],
                    n_free_extra=28, n_rounds=6, time_per_round=4.0,
                    min_targets=[target_b], seed=630000 + target_b,
                )
                if e_cp == 0 and len(S_cp) >= target_b:
                    e_cur, S_cur = 0, S_cp
                    log(f"    -> CP-SAT LNS REPAIRED TO ZERO-EDGE |S|={len(S_cur)}!!")

            if e_cur == 0:
                ver = verify_k5_witness_exact(v, coords[S_cur])
                log(f"  *** [{tag}] VERIFIED K5 b={ver['b']} N9={ver['N_d9']} rate={ver['rate']:.6f} valid={ver['valid']} ***")
                best_b = ver["b"]
                best_S = S_cur
                if ver["beats_record"]:
                    save_witness_if_record(f"{tag}_b{ver['b']}", {"type": "K5_full", "v": v, "ver": ver, "B0_coords": coords[S_cur].tolist()})
            elif e_cur >= 8:
                # Don't waste budget on target_b+2 if target_b already has >=8 conflicts
                break

        out[tag] = {"v": v, "deg": int(rp[1]), "seed_b": len(seed_ids), "best_zero_b": best_b, "N9": 367 * best_b, "elapsed_s": round(time.time() - t0, 2)}
    return out


# -------------------------------------------------------------------------
# PART 3: Full 16,450-vert K6 Strike (G_{sigma^2}^{(5)}, target a>=165 -> 136,125)
# -------------------------------------------------------------------------
def get_ref367_k6_seed(orig_to_c: np.ndarray) -> np.ndarray:
    """Build the exact a=146 sigma-invariant ref367 crystal seed inside compact K6 indices."""
    pts0 = load_ref367()
    signs = np.array([1, -1, 1, -1, 1], dtype=np.int32)
    u = np.array([0, 0, 0, 5, 2], dtype=np.int32)
    t = np.zeros(5, dtype=np.int32)
    t[2] = (t[0] + u[0]) % 7
    t[4] = (t[2] + u[2]) % 7
    t[1] = (t[4] + u[4]) % 7
    t[3] = (t[1] + u[1]) % 7
    S = ((pts0 * signs[None, :]) + t[None, :]) % 7
    S2 = S[:, [2, 3, 4, 0, 1]]
    ok = ~np.all(c7_dist(S, S2) <= 1, axis=1)
    Sv = S[ok]
    Sv2 = S2[ok]
    nv = len(Sv)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(nv)]
    for i in range(nv):
        c1 = np.all(c7_dist(Sv[i + 1 :], Sv2[i]) <= 1, axis=1)
        c2 = np.all(c7_dist(Sv2[i + 1 :], Sv[i]) <= 1, axis=1)
        for j_off in np.nonzero(c1 | c2)[0]:
            model.Add(x[i] + x[i + 1 + int(j_off)] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 5.0
    solver.parameters.num_search_workers = 4
    solver.Solve(model)
    chosen = Sv[[i for i in range(nv) if solver.Value(x[i]) == 1]]
    orig_ids = (chosen @ POW5).astype(np.int32)
    comp_ids = orig_to_c[orig_ids]
    assert np.all(comp_ids >= 0)
    return comp_ids


def run_k6_full(lib) -> Dict:
    log("\n================ TRACK 3A PART 3: FULL 16,450-VERT K6 STRIKE ================")
    t0 = time.time()
    rp, ci, vcoords, orig_to_c = build_k6_sigma2_csr()
    Nv = len(vcoords)
    pid = np.zeros(Nv, dtype=np.int32)
    wts = np.ones(Nv, dtype=np.int32)

    seed_c = get_ref367_k6_seed(orig_to_c)
    ver0 = verify_k6_witness_exact(vcoords[seed_c])
    log(f"[K6] Nv={Nv} | ref367 sigma-crystal seed a={ver0['a']} (valid={ver0['valid']}, 5*a^2={ver0['N_d10']:,})")

    # Try direct CP-SAT LNS climb from a=146 first!
    e_lns, S_lns = cpsat_lns_polish(
        Nv, rp, ci, seed_c, pid, wts, [0], [Nv],
        n_free_extra=35, n_rounds=10, time_per_round=3.5, seed=8001,
    )
    log(f"[K6] CP-SAT LNS from a=146 seed: E={e_lns}, a={len(S_lns)} (5*a^2={5*len(S_lns)**2:,})")
    best_a = len(S_lns) if e_lns == 0 else len(seed_c)
    best_S = S_lns if e_lns == 0 else seed_c

    # Progressive targets: 152 -> 156 -> 160 -> 163 -> 165 -> 167!
    for target_a in (152, 156, 160, 163, 165, 167):
        if target_a <= best_a:
            continue
        e_sa, S_sa = run_fixed_tuple_sa(
            lib, Nv, rp, ci, pid, [0], [Nv], [target_a],
            n_restarts=12, steps_per_restart=12_000_000,
            T_start=0.80, T_end=0.04, n_cycles=2,
            local_slide_prob=0.55, bucket_prob=0.35,
            init_S=best_S, base_seed=710000 + target_a * 137,
        )
        e_tb, S_tb = run_fixed_tuple_tabu(
            lib, Nv, rp, ci, pid, [0], [Nv], [target_a],
            n_restarts=12, iters_per_restart=400_000,
            tabu_base=14, kick_patience=30_000,
            init_S=S_sa if e_sa <= 25 else best_S,
            base_seed=720000 + target_a * 137,
        )
        e_cur, S_cur = (e_sa, S_sa) if e_sa <= e_tb else (e_tb, S_tb)
        log(f"  [K6] target a={target_a} (5*a^2={5*target_a**2:,}): SA_E={e_sa}, Tabu_E={e_tb} (best_E={e_cur}, a-E={target_a-e_cur})")

        if e_cur > 0 and e_cur <= 18:
            e_cp, S_cp = cpsat_lns_polish(
                Nv, rp, ci, S_cur, pid, wts, [0], [Nv],
                n_free_extra=35, n_rounds=8, time_per_round=4.0,
                min_targets=[target_a], seed=730000 + target_a,
            )
            if e_cp == 0 and len(S_cp) >= target_a:
                e_cur, S_cur = 0, S_cp
                log(f"    -> CP-SAT LNS REPAIRED K6 TO ZERO-EDGE a={len(S_cur)}!!")

        if e_cur == 0:
            ver = verify_k6_witness_exact(vcoords[S_cur])
            log(f"  *** [K6] VERIFIED ZERO-EDGE a={ver['a']} 5*a^2={ver['N_d10']:,} rate={ver['rate']:.6f} valid={ver['valid']} ***")
            best_a = ver["a"]
            best_S = S_cur
            if ver["beats_record"]:
                save_witness_if_record(f"K6_a{ver['a']}", {"type": "K6", "ver": ver, "A_coords": vcoords[S_cur].tolist()})
        elif e_cur >= 10:
            break

    return {"Nv": Nv, "seed_a": len(seed_c), "best_zero_a": best_a, "N10": 5 * best_a * best_a, "rate": (5 * best_a * best_a) ** 0.1, "elapsed_s": round(time.time() - t0, 2)}


def main() -> None:
    lib = load_lib(n_threads=6)
    res = {}
    res["k5_quotients"] = run_k5_quotients(lib)
    RESULTS_PATH.write_text(json.dumps(res, indent=2))
    res["k5_full"] = run_k5_full(lib)
    RESULTS_PATH.write_text(json.dumps(res, indent=2))
    res["k6_full"] = run_k6_full(lib)
    RESULTS_PATH.write_text(json.dumps(res, indent=2))
    log(f"\n=== Track 3A (K5 + K6) Complete! Saved to {RESULTS_PATH} ===")


if __name__ == "__main__":
    main()
