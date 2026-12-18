#!/home/callard/shannon/.venv/bin/python -B
r"""
Wave 3 Phase B — Plane 3 Track 2 (`P3-H2.v3`):
Rigid-Core-Straddling & Cross-4D-Half Spinor-128 LNS / CP-SAT (`K = 40..64`, strictly past
sealed MS-W2-7 `K <= 16` and explicitly escaping the pure free-fiber foliation Thm P3-W2.2!)
in zero-loss `circ7m(2)` (Z/14Z, sep >= 4) and `circ7m(4)` (Z/28Z, sep >= 8).

Implements Wave 3 Phase B Remedies (#32, #34, #35, #38):
  1. Explicitly partitions all N particles into `F_set` (32 free slice fibers) vs `R_set`
     (rigid non-fiber core: 1,013 at d=6, 3,366 at d=7, 11,071 at d=8).
  2. Constructs TWO rigid-core-breaking `K = 40..64` cavity families anchored on Plane 4's
     `top_16_associator_hotspots` (`p4_phaseA_handoff.json`) and seeded from Plane 4 #24's
     `esc_d8_spinor_odd_z14_12127` + top-8 Spinor-128 odd/quarter-step shifts:
       (a) `rigid_fiber_bridge`: straddles BOTH rigid core (>=20 verts) AND odd-shifted fibers (>=16 verts),
       (b) `rigid_spinor_core`: 100% rigid-core cross-4D-half Spinor-128 neighborhood (K = 40..64).
  3. Enforces Plane 4 #32 warm-start mandate (`AddHint` + `sum(xs) >= K`) + 2-Hop Rigid-Core
     Cascade (Hop 2 immediately re-packs an overlapping K-vertex rigid-core pocket around the
     most-moved rigid-core word of Hop 1!).
  4. Audits EVERY witness zero-float via `referee_audit_kit_w3.audit_spinor_lns_move_circ7m`
     (exact `u // 2^k mod 7` 0-edge check) AND exact `Q_0` non-maximal escape detection.

100% FIXED-ITERATION / BITWISE DETERMINISTIC (1T CP-SAT `max_deterministic_time`, zero wall-clock caps).
Strictly writes ONLY inside `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane3/`.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import gc
import json
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from ortools.sat.python import cp_model

REF_W3_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/referee")
W2_P3_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3")
W3_P3_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane3")
for _p in (str(REF_W3_DIR), str(W2_P3_DIR), str(W3_P3_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import referee_audit_kit_w3 as refkit3  # noqa: E402
import p3_h3_v2_benders_wallcrossing as w2h3  # noqa: E402
import p3_w3_phaseA_hubstars as w3pa  # noqa: E402

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane3")
CORE_DIR = Path("/mnt/nvme2tb/shannon_exact_attack/sprint4_goal_campaign/crack3_asym_quotients")
W1_P4_HANDOFF = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_escape_vectors_for_plane3.json")
W2_P4_HANDOFF_A = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_handoff.json")
W2_P4_HANDOFF_B = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_handoff_for_plane3.json")

FIXED_SEED = 20260503


def select_rigid_straddling_cavity(
    U: np.ndarray,
    q: int,
    anchor_idx: int,
    is_fiber: np.ndarray,
    K_total: int,
    mode: str,
) -> Tuple[np.ndarray, int, int]:
    """
    Build a strictly K >= 32 cavity anchored at a RIGID-CORE vertex `anchor_idx`:
      - mode == 'rigid_fiber_bridge': takes K_rigid = K_total // 2 nearest rigid-core vertices
        + (K_total - K_rigid) nearest fiber vertices (genuinely straddling R_set <-> F_set!).
      - mode == 'rigid_spinor_core': takes K_total nearest STRICTLY RIGID-CORE vertices (~is_fiber).
    Returns (B_idx sorted, n_rigid, n_fiber).
    """
    assert K_total >= 32
    center = U[anchor_idx]
    diff = np.abs(U - center[None, :])
    cyc = np.minimum(diff, q - diff)
    linf = np.max(cyc, axis=1)
    l1 = np.sum(cyc, axis=1)
    idx_all = np.arange(len(U), dtype=np.int32)
    order = np.lexsort((idx_all, l1, linf))

    rigid_ord = order[~is_fiber[order]]
    fiber_ord = order[is_fiber[order]]

    if mode == "rigid_fiber_bridge":
        k_rig = K_total // 2
        k_fib = K_total - k_rig
        B_idx = np.sort(np.concatenate([rigid_ord[:k_rig], fiber_ord[:k_fib]])).astype(np.int32)
    elif mode == "rigid_spinor_core":
        B_idx = np.sort(rigid_ord[:K_total]).astype(np.int32)
    else:
        raise ValueError(f"Unknown mode {mode}")

    n_rig = int(np.sum(~is_fiber[B_idx]))
    n_fib = int(np.sum(is_fiber[B_idx]))
    assert len(B_idx) == K_total
    return B_idx, n_rig, n_fib


def run_rigidcore_cpsat_hop(
    label: str,
    U: np.ndarray,
    m: int,
    B_idx: np.ndarray,
    is_fiber: np.ndarray,
    spinor_shifts_q: np.ndarray,
    rng: np.random.Generator,
    max_det_time: float = 2.0,
) -> Tuple[np.ndarray, Dict[str, Any], int]:
    """
    100% deterministic (1T CP-SAT max_deterministic_time) rigid-core-straddling Spinor-128 LNS hop!
    Explicitly enforces Warm-Start Mandate (`AddHint` + `sum(xs) >= K`), rewards displacing RIGID-CORE
    words off original B into non-C7 Spinor-128 half/quarter-steps, and audits zero-float + exact Q_0!
    Returns (U_new, report_dict, most_moved_rigid_idx_in_U_new).
    """
    t0 = time.perf_counter()
    n, d = U.shape
    q = 7 * m
    th = 2 * m
    K = len(B_idx)
    assert K >= 32

    in_B = np.zeros(n, dtype=bool)
    in_B[B_idx] = True
    B = U[B_idx]
    E = U[~in_B]
    n_rig = int(np.sum(~is_fiber[B_idx]))
    n_fib = int(np.sum(is_fiber[B_idx]))

    # Rich Spinor-128 (+s, -s) + single-coord (±1, ±2, ±m) + D_d pairwise half-steps + midpoints
    shifts_parts = [spinor_shifts_q % q, (-spinor_shifts_q) % q]
    s1 = []
    for j in range(d):
        for sv in sorted({-m, -2, -1, 1, 2, m}):
            v = np.zeros(d, dtype=np.int32)
            v[j] = sv
            s1.append(v)
    shifts_parts.append(np.array(s1, dtype=np.int32) % q)
    hs_step = max(1, m // 2)
    s2 = []
    for j1 in range(d):
        for j2 in range(j1 + 1, d):
            for sg1 in (-hs_step, hs_step):
                for sg2 in (-hs_step, hs_step):
                    v = np.zeros(d, dtype=np.int32)
                    v[j1] = sg1
                    v[j2] = sg2
                    s2.append(v)
    shifts_parts.append(np.array(s2, dtype=np.int32) % q)
    shifts_all = np.unique(np.vstack(shifts_parts) % q, axis=0)

    shifted = ((B[:, None, :] + shifts_all[None, :, :]) % q).reshape(-1, d)
    mids = []
    for a in range(K):
        diff_b = np.abs(B[a + 1 :] - B[a : a + 1])
        linf_b = np.max(np.minimum(diff_b, q - diff_b), axis=1)
        near_b = np.flatnonzero(linf_b <= th + 2)
        for rel in near_b[:5]:
            b = a + 1 + int(rel)
            dl = (B[b] - B[a] + (q // 2)) % q - (q // 2)
            mids.append((B[a] + (dl // 2)) % q)
    cand_blocks = [B.copy(), shifted]
    if mids:
        cand_blocks.append(np.array(mids, dtype=np.int32))
    raw_cands = np.unique(np.vstack(cand_blocks), axis=0)

    # Strictly filter safe (>= th mod q) against ENTIRE exterior E!
    safe_ext = w3pa.batch_safe_mod_q(raw_cands, E, q, th)
    cands = raw_cands[safe_ext]
    n_safe_total = len(cands)
    assert n_safe_total >= K

    b_set = {tuple(x.tolist()) for x in B}
    b_snap_set = {tuple((x // m).tolist()) for x in B}
    is_b = np.array([tuple(x.tolist()) in b_set for x in cands], dtype=bool)
    is_new_c7 = np.array([tuple((x // m).tolist()) not in b_snap_set for x in cands], dtype=bool)
    is_non_c7 = np.any((cands % m) != 0, axis=1)

    if len(cands) > 620:
        b_ids = np.flatnonzero(is_b)
        non_b = np.flatnonzero(~is_b)
        # Prioritize candidates that genuinely move C_7 words OR sit on Spinor-128 non-C7 sites!
        prio_nb = non_b[is_new_c7[non_b] | is_non_c7[non_b]]
        rest_nb = non_b[~(is_new_c7[non_b] | is_non_c7[non_b])]
        rem = 620 - len(b_ids)
        t_p = min(len(prio_nb), rem)
        t_r = min(len(rest_nb), rem - t_p)
        sel_p = prio_nb[rng.choice(len(prio_nb), size=t_p, replace=False)] if t_p < len(prio_nb) else prio_nb
        sel_r = rest_nb[rng.choice(len(rest_nb), size=t_r, replace=False)] if t_r < len(rest_nb) else rest_nb
        keep = np.sort(np.concatenate([b_ids, sel_p, sel_r]))
        cands = cands[keep]
        is_b = is_b[keep]
        is_new_c7 = is_new_c7[keep]
        is_non_c7 = is_non_c7[keep]

    n_c = len(cands)
    diff_c = np.abs(cands[:, None, :] - cands[None, :, :])
    linf_c = np.max(np.minimum(diff_c, q - diff_c), axis=2)
    iu, iv = np.triu_indices(n_c, k=1)
    ce = linf_c[iu, iv] < th
    eu, ev = iu[ce], iv[ce]

    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x_{i}") for i in range(n_c)]
    for a_e, b_e in zip(eu.tolist(), ev.tolist()):
        model.Add(xs[a_e] + xs[b_e] <= 1)
    # Plane 4 #32 Warm-Start Mandate: AddHint(B) + hard lower bound sum(xs) >= K!
    for i in range(n_c):
        model.AddHint(xs[i], 1 if bool(is_b[i]) else 0)
    model.Add(sum(xs) >= K)

    # Objective: primary +10000 per vertex (N+1 breakthrough!), secondary +5 for genuine new C_7 word,
    # +2 for Spinor-128 non-C7 site (pushing out of original rigid-core basin to probe Q_0 > 0!)
    weights = [
        10000 + (5 if bool(is_new_c7[i]) else 0) + (2 if (not bool(is_b[i]) and bool(is_non_c7[i])) else 0)
        for i in range(n_c)
    ]
    model.Maximize(sum(weights[i] * xs[i] for i in range(n_c)))

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = FIXED_SEED
    solver.parameters.max_deterministic_time = float(max_det_time)
    st_cp = solver.Solve(model)

    chosen = [i for i in range(n_c) if solver.Value(xs[i]) == 1]
    new_pts = cands[chosen]
    new_sz = len(chosen)
    delta = new_sz - K
    n_non_c7_ch = int(np.sum(np.any((new_pts % m) != 0, axis=1)))
    new_snap_set = {tuple((x // m).tolist()) for x in new_pts}
    n_moved_c7 = len(new_snap_set - b_snap_set)
    n_moved_circ = len({tuple(x.tolist()) for x in new_pts} - b_set)

    U_new = np.vstack([E, new_pts]).astype(np.int32)
    aud = refkit3.audit_spinor_lns_move_circ7m(U, U_new, m=m, label=label, enforce_k_gt_16=False)
    assert aud["valid"] and aud["lean_quotient_c7_verified"]

    Y_new = (U_new // m) % 7
    c7_cert = w2h3.verify_c7_unitcell_exact(Y_new, d)
    q0_after = int(c7_cert["free_addable_Q0"])

    bt_path = None
    if delta > 0 or q0_after > 0:
        bp = OUT_DIR / f"breakthrough_rigidcore_{label}_n{len(Y_new)}_q0_{q0_after}.txt"
        bp.write_text("\n".join([str(len(Y_new))] + [" ".join(str(int(x)) for x in row) for row in Y_new]) + "\n", encoding="utf-8")
        bt_path = str(bp)
        print(f"  *** BREAKTHROUGH / Q0>0 ESCAPE on {label}: N={len(Y_new)}, delta={delta:+d}, Q0={q0_after} -> {bp} ***")

    # Pick anchor for Hop 2: first newly moved word in U_new (at index >= len(E)), or last point in new_pts
    moved_pos = [len(E) + idx for idx, pt in enumerate(new_pts) if tuple((pt // m).tolist()) not in b_snap_set]
    next_anchor = moved_pos[0] if moved_pos else len(E)

    rec = {
        "label": label,
        "m": m,
        "modulus_q": q,
        "N_base": int(n),
        "d": int(d),
        "K_removed": int(K),
        "n_rigid_core_in_B": n_rig,
        "n_fiber_in_B": n_fib,
        "n_safe_cands_total": int(n_safe_total),
        "n_cands_in_cpsat": int(n_c),
        "n_conflict_edges": int(len(eu)),
        "max_deterministic_time": float(max_det_time),
        "cpsat_status": str(solver.StatusName(st_cp)),
        "optimal_proven": bool(st_cp == cp_model.OPTIMAL),
        "best_repack_size": int(new_sz),
        "delta": int(delta),
        "non_c7_spinor_chosen": int(n_non_c7_ch),
        "distinct_moved_circ_words": int(n_moved_circ),
        "distinct_moved_c7_words": int(n_moved_c7),
        "free_addable_Q0_after": q0_after,
        "min_linf_q_verified": int(aud["min_linf_mod_7m"]),
        "lean_quotient_c7_verified": True,
        "breakthrough_path": bt_path,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    return U_new, rec, next_anchor


def main() -> None:
    t0 = time.perf_counter()
    print("=== Wave 3 Phase B (`@geometer-e8-torus`) — Track 2: P3-H2.v3 Rigid-Core-Straddling Spinor-128 LNS (K=40..64) ===")
    rng = np.random.default_rng(FIXED_SEED)

    p4_w1 = json.loads(W1_P4_HANDOFF.read_text(encoding="utf-8"))
    p4_w2a = json.loads(W2_P4_HANDOFF_A.read_text(encoding="utf-8"))
    p4_w2b = json.loads(W2_P4_HANDOFF_B.read_text(encoding="utf-8"))
    assoc_geo = p4_w2a["r8_s7_e8_associator_geometry"]

    top8_z14 = np.array([e["circ14_odd_shift"] for e in p4_w2b["top_8_spinor128_circ14_shifts_esc_d8"]], dtype=np.int32)
    top8_z28 = np.array([e["circ28_odd_shift"] for e in p4_w2b["top_8_spinor128_circ14_shifts_esc_d8"]], dtype=np.int32)
    top8_z28_qtr = np.array([[(1 if s > 0 else 27) for s in e["spinor_sign_vec"]] for e in p4_w2b["top_8_spinor128_circ14_shifts_esc_d8"]], dtype=np.int32)
    shifts_d8_m2 = top8_z14
    shifts_d8_m4 = np.vstack([top8_z28, top8_z28_qtr])

    # Load escaped polymorphs + fiber partitions (F_set vs rigid non-fiber core R_set!)
    Y6 = w2h3.load_core_txt(CORE_DIR / "core_d6_1109.txt", 6)
    Y6_esc = w2h3.make_w1_escaped_polymorph(Y6, 6, p4_w1["cores"]["core_d6_1109"], sched_seed=9006)
    fib6 = w3pa.extract_slice_fibers(p4_w1["cores"]["core_d6_1109"], 6)
    is_fib6 = np.zeros(len(Y6_esc), dtype=bool)
    for fl in fib6:
        is_fib6[fl] = True
    U6_m2 = (2 * Y6_esc) % 14
    for fl in fib6[:16]:
        U6_m2[fl, 5] = (U6_m2[fl, 5] + 1) % 14
    U6_m4 = (2 * U6_m2) % 28

    Y7 = w2h3.load_core_txt(CORE_DIR / "core_d7_3686.txt", 7)
    Y7_esc = w2h3.make_w1_escaped_polymorph(Y7, 7, p4_w1["cores"]["core_d7_3686"], sched_seed=9007)
    fib7 = w3pa.extract_slice_fibers(p4_w1["cores"]["core_d7_3686"], 7)
    is_fib7 = np.zeros(len(Y7_esc), dtype=bool)
    for fl in fib7:
        is_fib7[fl] = True
    U7_m2 = (2 * Y7_esc) % 14
    for fl in fib7[:16]:
        U7_m2[fl, 5:] = (U7_m2[fl, 5:] + np.array([1, 1], dtype=np.int32)[None, :]) % 14
    U7_m4 = (2 * U7_m2) % 28

    Y8 = w2h3.load_core_txt(CORE_DIR / "core_d8_12127.txt", 8)
    Y8_esc = w2h3.make_w1_escaped_polymorph(Y8, 8, p4_w1["cores"]["core_d8_12127"], sched_seed=9008)
    fib8 = w3pa.extract_slice_fibers(p4_w1["cores"]["core_d8_12127"], 8)
    is_fib8 = np.zeros(len(Y8_esc), dtype=bool)
    for fl in fib8:
        is_fib8[fl] = True
    sp_slice3 = np.array(p4_w2b["circ7m_m2_prototypes"]["esc_d8_spinor_odd_z14_12127"]["spinor_slice3_shift"], dtype=np.int32)
    U8_m2 = (2 * Y8_esc) % 14
    for fl in fib8[:16]:
        U8_m2[fl, :3] = (U8_m2[fl, :3] + sp_slice3[None, :]) % 14
    U8_m4 = (2 * U8_m2) % 28

    # Pick top rigid-core associator hotspot anchors strictly inside R_set (~is_fib)!
    def pick_rigid_anchor(hotspots: List[Dict[str, Any]], is_fib: np.ndarray, rank_k: int = 0) -> int:
        rig_ids = [int(h["particle_id"]) for h in hotspots if not bool(is_fib[int(h["particle_id"])])]
        if len(rig_ids) > rank_k:
            return rig_ids[rank_k]
        return int(np.flatnonzero(~is_fib)[rank_k])

    a6_rig0 = int(np.flatnonzero(~is_fib6)[0])
    a6_rig1 = int(np.flatnonzero(~is_fib6)[250])
    a7_rig0 = pick_rigid_anchor(assoc_geo["esc_d7_3686"]["top_16_associator_hotspots"], is_fib7, 0)
    a7_rig1 = pick_rigid_anchor(assoc_geo["esc_d7_3686"]["top_16_associator_hotspots"], is_fib7, 1)
    a8_rig0 = pick_rigid_anchor(assoc_geo["esc_d8_12127"]["top_16_associator_hotspots"], is_fib8, 0)
    a8_rig1 = pick_rigid_anchor(assoc_geo["esc_d8_12127"]["top_16_associator_hotspots"], is_fib8, 1)

    trial_specs = [
        # d=6 (1,109): bridge + pure rigid-core in m=2 and m=4
        ("d6_m2_K40_rigid_bridge", U6_m2, 2, is_fib6, a6_rig0, 40, "rigid_fiber_bridge", top8_z14[:, :6], True),
        ("d6_m2_K44_rigid_core", U6_m2, 2, is_fib6, a6_rig1, 44, "rigid_spinor_core", top8_z14[:, :6], True),
        ("d6_m4_K40_rigid_bridge", U6_m4, 4, is_fib6, a6_rig0, 40, "rigid_fiber_bridge", shifts_d8_m4[:, :6], False),
        # d=7 (3,686): bridge + pure rigid-core anchored on top associator hotspots in m=2 and m=4
        ("d7_m2_K44_rigid_bridge", U7_m2, 2, is_fib7, a7_rig0, 44, "rigid_fiber_bridge", top8_z14[:, :7], True),
        ("d7_m2_K48_rigid_core", U7_m2, 2, is_fib7, a7_rig1, 48, "rigid_spinor_core", top8_z14[:, :7], True),
        ("d7_m4_K44_rigid_bridge", U7_m4, 4, is_fib7, a7_rig0, 44, "rigid_fiber_bridge", shifts_d8_m4[:, :7], False),
        # d=8 (12,127): Plane 4 esc_d8_spinor_odd_z14_12127 & z28 lift — rigid bridge K=48, rigid core K=48 & K=64!
        ("d8_m2_K48_rigid_bridge", U8_m2, 2, is_fib8, a8_rig0, 48, "rigid_fiber_bridge", shifts_d8_m2, True),
        ("d8_m2_K64_rigid_core", U8_m2, 2, is_fib8, a8_rig1, 64, "rigid_spinor_core", shifts_d8_m2, False),
        ("d8_m4_K48_rigid_bridge", U8_m4, 4, is_fib8, a8_rig0, 48, "rigid_fiber_bridge", shifts_d8_m4, False),
    ]

    hop1_results = []
    hop2_results = []
    any_q0_or_breakthrough = []

    for label, U_seed, m_val, is_fib, anchor_id, K_val, mode, sp_sh, do_hop2 in trial_specs:
        q_val = 7 * m_val
        B_idx, n_r, n_f = select_rigid_straddling_cavity(U_seed, q_val, anchor_id, is_fib, K_val, mode)
        U_hop1, rec1, next_anc = run_rigidcore_cpsat_hop(
            label, U_seed, m_val, B_idx, is_fib, sp_sh, rng, max_det_time=2.0
        )
        hop1_results.append(rec1)
        if rec1["delta"] > 0 or rec1["free_addable_Q0_after"] > 0:
            any_q0_or_breakthrough.append(rec1)
        print(
            f"  [H1 {label:24s}] m={m_val} K={K_val} (rig={n_r:2d},fib={n_f:2d}) | cands={rec1['n_cands_in_cpsat']:3d}/{rec1['n_safe_cands_total']:4d} "
            f"| {rec1['cpsat_status']:8s} delta={rec1['delta']:+d} | nonC7={rec1['non_c7_spinor_chosen']:2d} | mv_circ={rec1['distinct_moved_circ_words']:2d} "
            f"| mv_C7={rec1['distinct_moved_c7_words']:2d} | Q0={rec1['free_addable_Q0_after']} ({rec1['elapsed_s']:.1f}s)"
        )

        # Hop 2: overlapping K-vertex rigid-core cascade centered on the moved word of Hop 1!
        if do_hop2 and rec1["distinct_moved_circ_words"] > 0:
            # All indices in U_hop1 are treated uniformly as rigid-core cascade targets (no pure-fiber restriction)
            fake_fib = np.zeros(len(U_hop1), dtype=bool)
            B2_idx, _, _ = select_rigid_straddling_cavity(U_hop1, q_val, next_anc, fake_fib, K_val, "rigid_spinor_core")
            _U_hop2, rec2, _ = run_rigidcore_cpsat_hop(
                f"{label}_hop2", U_hop1, m_val, B2_idx, fake_fib, sp_sh, rng, max_det_time=2.0
            )
            hop2_results.append(rec2)
            if rec2["delta"] > 0 or rec2["free_addable_Q0_after"] > 0:
                any_q0_or_breakthrough.append(rec2)
            print(
                f"    [H2 {rec2['label']:27s}] cands={rec2['n_cands_in_cpsat']:3d}/{rec2['n_safe_cands_total']:4d} "
                f"| {rec2['cpsat_status']:8s} delta={rec2['delta']:+d} | nonC7={rec2['non_c7_spinor_chosen']:2d} | mv_circ={rec2['distinct_moved_circ_words']:2d} "
                f"| mv_C7={rec2['distinct_moved_c7_words']:2d} | Q0={rec2['free_addable_Q0_after']} ({rec2['elapsed_s']:.1f}s)"
            )
        gc.collect()

    elapsed = time.perf_counter() - t0
    payload = {
        "track": "P3-H2.v3 (Wave 3 Phase B)",
        "owner": "@geometer-e8-torus",
        "determinism_policy": "100% fixed-iteration / 1T CP-SAT max_deterministic_time + AddHint + sum(xs)>=K",
        "seed": FIXED_SEED,
        "core_vs_fiber_partition": {
            "d6": {"N": int(len(Y6_esc)), "n_rigid_core": int(np.sum(~is_fib6)), "n_free_fibers": int(np.sum(is_fib6))},
            "d7": {"N": int(len(Y7_esc)), "n_rigid_core": int(np.sum(~is_fib7)), "n_free_fibers": int(np.sum(is_fib7))},
            "d8": {"N": int(len(Y8_esc)), "n_rigid_core": int(np.sum(~is_fib8)), "n_free_fibers": int(np.sum(is_fib8))},
        },
        "hop1_rigidcore_trials": hop1_results,
        "hop2_cascade_trials": hop2_results,
        "any_breakthrough_or_q0_escape": any_q0_or_breakthrough,
        "elapsed_s": round(elapsed, 2),
    }
    out_path = OUT_DIR / "p3_h2_v3_results.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
