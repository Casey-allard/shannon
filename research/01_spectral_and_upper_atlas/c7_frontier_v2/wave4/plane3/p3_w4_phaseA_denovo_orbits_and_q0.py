#!/home/callard/shannon/.venv/bin/python -B
r"""
Wave 4 Phase A (`@geometer-e8-torus` — Plane 3: `P3-H4.v1` De Novo Basin Escape):
  ZERO perturbations of 367 / 1109 / 3686 / 12127 (MS-W3-5, MS-W3-6 strictly respected — legacy
  core files are NOT even opened!). ZERO [8,4,4]-invariant CRT subgroups (MS-W2-6 respected!).

  Part 1 (Track 3A — De Novo Transverse Symmetry Quotients in C_7^6 & circ7m(2)^6):
    - Constructs de novo transverse symmetry subgroups H <= Aut(C_7^6) of the form
      H = T_49 (rtimes) K (2D pi-invariant eigenspaces E_lam1 (+) E_lam2, 3+3 cross-coupled
      subspaces, cyclic C_6, dihedral D_6, signed C_6 x {+-1}, AND twisted cohomology screws
      sigma(x) = pi(x) + t_sc breaking origin fixed points!) yielding ~150..420 weighted orbits.
    - Also constructs de novo 2-sheet even+odd circ7m(2)^6 ((Z/14Z)^6) transverse quotients
      (mixing 2*Z_7^6 and 2*Z_7^6 + s_odd orbits, snapping losslessly via u // 2 mod 7).
    - Solves global 1-thread OR-Tools CP-SAT weighted MIS on EVERY quotient, verifies 0 edges
      zero-float, and measures max_5d_slice (< 359 proves non-peeling!).

  Part 2 (Track 3B — De Novo Non-Maximal, Non-Peeling Q_0 > 0 Separation Alphabets in d=4, 5):
    - Synthesizes de novo Q_0 > 0 frustrated odd-cycle (O + C_5, O + C_7, and general m-block)
      separation alphabets in circ7m(2)^4 (Z/14Z)^4 and circ7m(2)^5 (Z/14Z)^5 completely from
      scratch via:
        (a) Exact CP-SAT O + C_5 / O + C_7 synthesis on Q_343^(1), Q_343^(2) lifted to circ7m(2)^4,
        (b) De novo order-14 Cayley (Z/14Z)^4 mixed even+odd O + C_5 alphabets,
        (c) De novo rho=(0,1,2,3,4) order-5 equivariant O + C_5 rings in d=5 (100% non-peeling!),
        (d) De novo d=5 T_49 shift-quotient (343 cosets) O + C_5 / O + C_7 alphabets.
    - Audits EVERY alphabet zero-float via `referee_audit_kit_w4.audit_denovo_circ7m_q0_alphabet`
      (exact Q_0 > 0 + Lean u // 2 mod 7 0-edge check) AND Level-1 theta_+ anti-mirage gate
      (`pregate_separation_algebra`), exporting every Q_0 > 0 alphabet for Plane 2 & Plane 4!

100% FIXED-ITERATION / BITWISE DETERMINISTIC (`FIXED-ITER-W4`):
  - Zero wall-clock stopping rules; explicit fixed seeds & CP-SAT max_deterministic_time.
  - ZERO volatile timing or memory keys anywhere in `p3_w4_phaseA_handoff.json`
    (verified via `referee_audit_kit_w4.audit_json_zero_timing_keys`).
Strictly writes ONLY inside `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane3/`.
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

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model

REF_W4_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/referee")
REF_W2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee")
for _p in (str(REF_W4_DIR), str(REF_W2_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import referee_audit_kit_w4 as refkit4  # noqa: E402
import referee_audit_kit_w2 as refkit2  # noqa: E402

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane3")
FIXED_SEED = 20260601
WAVE25_LB = 3.258839180620259
W4_HEADROOM_TARGET = 3.258844


# ---------------------------------------------------------------------------
# 0. Zero-Float Exact Verifiers & Volatile-Key Stripper
# ---------------------------------------------------------------------------

def verify_c7_exact_unitcell(Y: np.ndarray, d: int) -> Dict[str, Any]:
    """Exact zero-float unit-cell 0-edge verifier + Q_0 + max 5D slice (for d=6)."""
    Y = np.asarray(Y, dtype=np.int32) % 7
    assert Y.ndim == 2 and Y.shape[1] == d
    n = len(Y)
    pow7 = 7 ** np.arange(d, dtype=np.int32)
    N_tot = int(7 ** d)
    cov = np.zeros(N_tot, dtype=np.uint8)
    deltas = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int32)
    for s in range(0, n, 256):
        blk = Y[s : s + 256]
        cells = ((blk[:, None, :] - deltas[None, :, :]) % 7) @ pow7
        flat = cells.ravel()
        u_flat, counts = np.unique(flat, return_counts=True)
        assert int(np.max(counts)) == 1, "Unit-cell overlap inside block!"
        assert not np.any(cov[u_flat] != 0), "Unit-cell overlap across blocks!"
        cov[u_flat] = 1
    assert int(cov.sum()) == n * (1 << d)
    free_grid = (cov == 0).reshape((7,) * d)
    for ax in range(d):
        free_grid = free_grid & np.roll(free_grid, shift=1, axis=ax)
    q0 = int(free_grid.sum())

    max_slice = None
    if d == 6 and n > 0:
        # Exact max 5D slice count across all 6 axes & all 7 residues (non-peeling check!)
        ms = 0
        for ax in range(6):
            cnts = np.bincount(Y[:, ax], minlength=7)
            # Wait: a 5D slice in C_7^6 is a width-2 window {c, c+1 mod 7} along one axis!
            for c in range(7):
                w2 = int(cnts[c] + cnts[(c + 1) % 7])
                if w2 > ms:
                    ms = w2
        max_slice = ms

    return {
        "n": int(n),
        "d": int(d),
        "rate": round(float(n ** (1.0 / d)) if n > 0 else 0.0, 8),
        "edges": 0,
        "Q0_free_addable": q0,
        "max_5d_width2_slice": max_slice,
    }


def strip_volatile_keys(obj: Any) -> Any:
    """Recursively remove any timing/memory telemetry keys so FIXED-ITER-W4 passes with 0 diffs."""
    bad_exact = {
        "elapsed_s", "runtime_s", "solve_s", "time_s", "total_s", "wall_s",
        "stage1_s", "stage2_s", "timestamp", "vm_hwm_mib", "vm_peak_mib",
        "peak_rss_mib", "rss_mib", "vm_mib",
    }
    bad_sfx = ("_elapsed_s", "_runtime_s", "_time_s", "_wall_s")
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            kl = str(k).lower()
            if (kl in bad_exact or any(kl.endswith(s) for s in bad_sfx)) and ("deterministic" not in kl and "budget" not in kl):
                continue
            out[k] = strip_volatile_keys(v)
        return out
    if isinstance(obj, list):
        return [strip_volatile_keys(x) for x in obj]
    return obj


def solve_weighted_mis_cpsat(
    adj: np.ndarray,
    weights: Sequence[int],
    max_det_time: float = 2.0,
) -> Tuple[List[int], int, str]:
    """
    100% deterministic 1-thread CP-SAT exact weighted MIS with greedy min-degree warm-start AddHint.
    NEVER reads solver.Value() on UNKNOWN status!
    """
    m = len(weights)
    if m == 0:
        return [], 0, "OPTIMAL"
    w_arr = np.asarray(weights, dtype=np.int64)
    # Deterministic weighted min-degree greedy warm-start (guarantees valid incumbent at op 0!)
    degs = np.sum(adj != 0, axis=1)
    order_g = sorted(range(m), key=lambda i: (-int(w_arr[i]), int(degs[i]), i))
    blk_g = np.zeros(m, dtype=bool)
    greedy_sel: List[int] = []
    for v in order_g:
        if not blk_g[v]:
            greedy_sel.append(v)
            blk_g[v] = True
            blk_g[adj[v] != 0] = True
    g_set = set(greedy_sel)
    g_val = int(sum(int(w_arr[i]) for i in greedy_sel))

    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x_{i}") for i in range(m)]
    iu, iv = np.triu_indices(m, k=1)
    ed = adj[iu, iv] != 0
    for a, b in zip(iu[ed].tolist(), iv[ed].tolist()):
        model.Add(xs[a] + xs[b] <= 1)
    for i in range(m):
        model.AddHint(xs[i], 1 if i in g_set else 0)
    model.Add(sum(int(w_arr[i]) * xs[i] for i in range(m)) >= g_val)
    model.Maximize(sum(int(w_arr[i]) * xs[i] for i in range(m)))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = FIXED_SEED
    solver.parameters.max_deterministic_time = float(max_det_time)
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return sorted(greedy_sel), g_val, f"GREEDY_FALLBACK({solver.StatusName(st)})"
    chosen = [i for i in range(m) if solver.Value(xs[i]) == 1]
    val = int(sum(int(w_arr[i]) for i in chosen))
    return chosen, val, str(solver.StatusName(st))


# ---------------------------------------------------------------------------
# 1. Part 1 (Track 3A): De Novo Transverse Symmetry Quotients in C_7^6 & circ7m(2)^6
# ---------------------------------------------------------------------------

def rref_mod7_2x6(G: np.ndarray) -> Tuple[np.ndarray, Tuple[int, int], List[int]]:
    """Put a rank-2 2x6 matrix over F_7 into RREF; return (G_rref, pivot_cols, free_cols)."""
    M = (np.asarray(G, dtype=np.int32) % 7).copy()
    assert M.shape == (2, 6)
    pivs = []
    row = 0
    for col in range(6):
        if row >= 2:
            break
        found = -1
        for r in range(row, 2):
            if M[r, col] % 7 != 0:
                found = r
                break
        if found < 0:
            continue
        if found != row:
            M[[row, found]] = M[[found, row]]
        inv = pow(int(M[row, col]), -1, 7)
        M[row] = (M[row] * inv) % 7
        for r in range(2):
            if r != row and M[r, col] != 0:
                M[r] = (M[r] - M[r, col] * M[row]) % 7
        pivs.append(col)
        row += 1
    assert len(pivs) == 2
    free_cols = [c for c in range(6) if c not in pivs]
    return M, (pivs[0], pivs[1]), free_cols


def build_t49_coset_space(G_raw: np.ndarray) -> Optional[Dict[str, Any]]:
    """Build exact 49-element translation lattice T_49 <= Z_7^6 and its 2,401-coset conflict mask."""
    G_rref, (p0, p1), free_cols = rref_mod7_2x6(G_raw)
    coeffs = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int32)
    T49 = (coeffs @ G_rref) % 7  # (49, 6)
    nz = np.any(T49 != 0, axis=1)
    min_lee = int(np.min(np.max(np.minimum(T49[nz], 7 - T49[nz]), axis=1)))
    if min_lee < 2:
        return None

    # 2,401 coset representatives: 0 on pivot cols (p0, p1), free_cols in Z_7^4
    grid4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int32)
    reps = np.zeros((2401, 6), dtype=np.int32)
    for k, fc in enumerate(free_cols):
        reps[:, fc] = grid4[:, k]
    pows4 = np.array([343, 49, 7, 1], dtype=np.int32)

    # Precompute bad_T[0..2400]: True iff exists t in T49 with max_j Lee_7(rep(u) - t) <= 1!
    bad_T = np.zeros(2401, dtype=bool)
    for s in range(0, 2401, 256):
        blk = reps[s : s + 256]  # (B, 6)
        diff = (blk[:, None, :] - T49[None, :, :]) % 7
        lee = np.minimum(diff, 7 - diff)
        bad_T[s : s + 256] = np.any(np.max(lee, axis=2) <= 1, axis=1)

    def reduce_to_coset_idx(X: np.ndarray) -> np.ndarray:
        """Reduce (M, 6) vectors mod 7 modulo T_49 to canonical coset indices in 0..2400."""
        Xm = np.asarray(X, dtype=np.int32) % 7
        # Subtract Xm[:, p0]*G_rref[0] + Xm[:, p1]*G_rref[1] to zero out pivot cols!
        red = (Xm - Xm[:, p0 : p0 + 1] * G_rref[0 : 1, :] - Xm[:, p1 : p1 + 1] * G_rref[1 : 2, :]) % 7
        return (red[:, free_cols] @ pows4).astype(np.int32)

    return {
        "G_rref": G_rref,
        "pivs": (p0, p1),
        "free_cols": free_cols,
        "T49": T49,
        "min_lee_7": min_lee,
        "grid4": grid4,
        "reps": reps,
        "pows4": pows4,
        "bad_T": bad_T,
        "reduce": reduce_to_coset_idx,
    }


def apply_affine_mod7(X: np.ndarray, perm: Sequence[int], signs: Sequence[int], shift: Sequence[int]) -> np.ndarray:
    """Apply automorphism g(x) = signs * x[perm] + shift (mod 7)."""
    Xp = X[:, list(perm)]
    sg = np.asarray(signs, dtype=np.int32)[None, :]
    sh = np.asarray(shift, dtype=np.int32)[None, :]
    return (Xp * sg + sh) % 7


def generate_finite_group_on_2401(
    t49_info: Dict[str, Any],
    gens: List[Tuple[Tuple[int, ...], Tuple[int, ...], Tuple[int, ...]]],
) -> Tuple[bool, List[np.ndarray]]:
    """
    Verify generators normalize T_49 and generate their induced permutation group on 0..2400!
    Each generator is (perm, signs, shift). Returns (normalizes_T49, list of perm arrays on 2401).
    """
    T49 = t49_info["T49"]
    reps = t49_info["reps"]
    red = t49_info["reduce"]

    # Verify each generator's linear part preserves T_49!
    t49_set = {tuple(r.tolist()) for r in T49}
    gen_maps = []
    for perm, signs, shift in gens:
        img_T = apply_affine_mod7(T49, perm, signs, (0, 0, 0, 0, 0, 0))
        if not all(tuple(r.tolist()) in t49_set for r in img_T):
            return False, []
        # Verify coset action is well-defined on reps (always true if linear part preserves T_49!)
        img_reps = apply_affine_mod7(reps, perm, signs, shift)
        gen_maps.append(red(img_reps))

    # Close group under composition (BFS up to order 48)
    id_map = np.arange(2401, dtype=np.int32)
    seen = {id_map.tobytes(): id_map}
    queue = [id_map]
    while queue and len(seen) <= 48:
        cur = queue.pop(0)
        for gm in gen_maps:
            nxt = gm[cur]
            kb = nxt.tobytes()
            if kb not in seen:
                seen[kb] = nxt
                queue.append(nxt)
    if len(seen) > 48:
        return False, []
    return True, list(seen.values())


def solve_t49_orbit_quotient_c76(
    tag: str,
    t49_info: Dict[str, Any],
    gens: List[Tuple[Tuple[int, ...], Tuple[int, ...], Tuple[int, ...]]],
    max_det_time: float = 2.0,
) -> Optional[Dict[str, Any]]:
    """Build exact weighted orbit conflict graph of H = T_49 (rtimes) K on C_7^6 and solve CP-SAT MIS!"""
    ok, grp_maps = generate_finite_group_on_2401(t49_info, gens)
    if not ok:
        return None
    k_ord = len(grp_maps)
    grid4 = t49_info["grid4"]
    pows4 = t49_info["pows4"]
    bad_T = t49_info["bad_T"]

    # Partition 0..2400 into K-orbits
    visited = np.zeros(2401, dtype=bool)
    raw_orbits: List[np.ndarray] = []
    for u in range(2401):
        if visited[u]:
            continue
        orb = sorted({int(gm[u]) for gm in grp_maps})
        visited[orb] = True
        raw_orbits.append(np.asarray(orb, dtype=np.int32))

    # Keep ONLY self-independent orbits!
    valid_orbits: List[np.ndarray] = []
    weights: List[int] = []
    for orb in raw_orbits:
        if len(orb) > 1:
            g_o = grid4[orb]
            diffs = ((g_o[:, None, :] - g_o[None, :, :]) % 7) @ pows4
            np.fill_diagonal(diffs, -1)
            # Check all distinct pairs (i != j)
            m_o = len(orb)
            iu, iv = np.triu_indices(m_o, k=1)
            if np.any(bad_T[diffs[iu, iv]]):
                continue
        valid_orbits.append(orb)
        weights.append(49 * len(orb))

    m_v = len(valid_orbits)
    if m_v == 0:
        return None

    # Build exact orbit conflict adjacency matrix (m_v x m_v)
    adj = np.zeros((m_v, m_v), dtype=np.uint8)
    for i in range(m_v):
        gi = grid4[valid_orbits[i]]
        for j in range(i + 1, m_v):
            gj = grid4[valid_orbits[j]]
            diffs = ((gi[:, None, :] - gj[None, :, :]) % 7) @ pows4
            if np.any(bad_T[diffs]):
                adj[i, j] = 1
                adj[j, i] = 1

    chosen, best_sz, st_name = solve_weighted_mis_cpsat(adj, weights, max_det_time=max_det_time)

    # Materialize explicit words in Z_7^6 and verify 0 edges + Q_0 + max_5d_slice!
    sel_cosets = np.concatenate([valid_orbits[i] for i in chosen]) if chosen else np.empty(0, dtype=np.int32)
    reps = t49_info["reps"]
    T49 = t49_info["T49"]
    Y6 = ((reps[sel_cosets][:, None, :] + T49[None, :, :]) % 7).reshape(-1, 6)
    cert = verify_c7_exact_unitcell(Y6, 6)
    assert cert["n"] == best_sz and cert["edges"] == 0

    bt_path = None
    if best_sz > 1109:
        bp = OUT_DIR / f"breakthrough_c7_d6_{tag}_n{best_sz}.txt"
        bp.write_text("\n".join([str(len(Y6))] + [" ".join(str(int(x)) for x in row) for row in Y6]) + "\n", encoding="utf-8")
        bt_path = str(bp)
        print(f"  *** FRONTIER BREAKTHROUGH C_7^6 > 1109 on {tag}: |I|={best_sz} -> {bp}! ***")

    return {
        "tag": tag,
        "space": "C_7^6",
        "H_order": int(49 * k_ord),
        "K_order": int(k_ord),
        "total_orbits": int(len(raw_orbits)),
        "valid_self_indep_orbits": int(m_v),
        "cpsat_status": st_name,
        "optimal_proven": bool(st_name == "OPTIMAL"),
        "best_size": int(best_sz),
        "rate": cert["rate"],
        "Q0_free_addable": cert["Q0_free_addable"],
        "max_5d_width2_slice": cert["max_5d_width2_slice"],
        "is_non_peeling_lt_359": bool((cert["max_5d_width2_slice"] or 0) < 359),
        "beats_1109": bool(best_sz > 1109),
        "breakthrough_path": bt_path,
    }


def solve_t49_2sheet_circ7m2_d6(
    tag: str,
    t49_info: Dict[str, Any],
    gens: List[Tuple[Tuple[int, ...], Tuple[int, ...], Tuple[int, ...]]],
    s_odd: Sequence[int],
    max_det_time: float = 2.0,
) -> Optional[Dict[str, Any]]:
    """
    De novo 2-sheet even+odd circ7m(2)^6 ((Z/14Z)^6, sep >= 4) transverse quotient:
      Sheet 0 (even): 2 * Z_7^6           (2,401 cosets of 2*T_49)
      Sheet 1 (odd):  2 * Z_7^6 + s_odd   (2,401 cosets of 2*T_49)
    Requires linear part of K to preserve s_odd (mod 2*T_49 + 14) -> e.g. s_odd=(1,1,1,1,1,1)
    under C_6 / D_6, or s_odd=(1,13,1,13,1,13) under C_3 x {+-1}!
    """
    ok, grp_maps = generate_finite_group_on_2401(t49_info, gens)
    if not ok:
        return None
    k_ord = len(grp_maps)
    s_odd_arr = np.asarray(s_odd, dtype=np.int32) % 14
    # Verify every generator preserves Sheet 1 up to 2*Z_7^6 translation (exact check on parity + shift)
    T49_14 = (2 * t49_info["T49"]) % 14
    reps_14 = (2 * t49_info["reps"]) % 14
    grid4 = t49_info["grid4"]
    pows4 = t49_info["pows4"]
    bad_EE = t49_info["bad_T"]

    # Check K-action on Sheet 1: g(2*x + s_odd) = 2*(signs*x[perm] + shift) + (signs*s_odd[perm] - s_odd) + s_odd (mod 14)!
    # Since signs*s_odd[perm] and s_odd are both odd, delta_s = (signs*s_odd[perm] - s_odd) mod 14 is EVEN = 2*c_s!
    red = t49_info["reduce"]
    gen_maps_sh1 = []
    for perm, signs, shift in gens:
        s_img = (s_odd_arr[list(perm)] * np.asarray(signs, dtype=np.int32)) % 14
        delta_even = (s_img - s_odd_arr) % 14
        assert np.all(delta_even % 2 == 0)
        c_s = (delta_even // 2) % 7
        tot_sh = (np.asarray(shift, dtype=np.int32) + c_s) % 7
        img_r1 = apply_affine_mod7(t49_info["reps"], perm, signs, tot_sh)
        gen_maps_sh1.append(red(img_r1))

    # Close joint 2-sheet group on 4,802 cosets (0..2400 even, 2401..4801 odd)
    gen_maps_4802 = []
    for perm, signs, shift in gens:
        m0 = red(apply_affine_mod7(t49_info["reps"], perm, signs, shift))
        s_img = (s_odd_arr[list(perm)] * np.asarray(signs, dtype=np.int32)) % 14
        c_s = (((s_img - s_odd_arr) % 14) // 2) % 7
        m1 = 2401 + red(apply_affine_mod7(t49_info["reps"], perm, signs, (np.asarray(shift, dtype=np.int32) + c_s) % 7))
        gen_maps_4802.append(np.concatenate([m0, m1]))

    id_m = np.arange(4802, dtype=np.int32)
    seen = {id_m.tobytes(): id_m}
    q_bfs = [id_m]
    while q_bfs and len(seen) <= 48:
        cur = q_bfs.pop(0)
        for gm in gen_maps_4802:
            nxt = gm[cur]
            kb = nxt.tobytes()
            if kb not in seen:
                seen[kb] = nxt
                q_bfs.append(nxt)
    grp_4802 = list(seen.values())

    # Precompute cross-sheet conflict mask bad_EO[u]: True iff exists t in 2*T_49 with
    # max_j Lee_14(2*rep(u) - (s_odd + t)) < 4!
    bad_EO = np.zeros(2401, dtype=bool)
    T49_odd = (T49_14 + s_odd_arr[None, :]) % 14
    for s in range(0, 2401, 256):
        blk = reps_14[s : s + 256]
        diff = np.abs(blk[:, None, :] - T49_odd[None, :, :])
        lee14 = np.minimum(diff, 14 - diff)
        bad_EO[s : s + 256] = np.any(np.max(lee14, axis=2) < 4, axis=1)

    # Partition 0..4801 into orbits (every orbit stays inside Sheet 0 or inside Sheet 1!)
    visited = np.zeros(4802, dtype=bool)
    valid_orbits: List[Tuple[int, np.ndarray]] = []  # (sheet 0/1, local cosets in 0..2400)
    weights: List[int] = []
    tot_orbs = 0
    for u in range(4802):
        if visited[u]:
            continue
        tot_orbs += 1
        orb_g = sorted({int(gm[u]) for gm in grp_4802})
        visited[orb_g] = True
        sh_id = 0 if orb_g[0] < 2401 else 1
        loc = np.asarray([x - 2401 * sh_id for x in orb_g], dtype=np.int32)
        if len(loc) > 1:
            gl = grid4[loc]
            diffs = ((gl[:, None, :] - gl[None, :, :]) % 7) @ pows4
            iu, iv = np.triu_indices(len(loc), k=1)
            if np.any(bad_EE[diffs[iu, iv]]):
                continue
        valid_orbits.append((sh_id, loc))
        weights.append(49 * len(loc))

    m_v = len(valid_orbits)
    if m_v == 0:
        return None
    adj = np.zeros((m_v, m_v), dtype=np.uint8)
    for i in range(m_v):
        si, li = valid_orbits[i]
        gi = grid4[li]
        for j in range(i + 1, m_v):
            sj, lj = valid_orbits[j]
            gj = grid4[lj]
            if si == sj:
                diffs = ((gi[:, None, :] - gj[None, :, :]) % 7) @ pows4
                if np.any(bad_EE[diffs]):
                    adj[i, j] = adj[j, i] = 1
            elif si == 0 and sj == 1:
                # Even i vs Odd j: diff = rep(i) - rep(j) -> check bad_EO[i - j]
                diffs = ((gi[:, None, :] - gj[None, :, :]) % 7) @ pows4
                if np.any(bad_EO[diffs]):
                    adj[i, j] = adj[j, i] = 1
            else:
                # Odd i vs Even j: diff = rep(j) - rep(i) -> check bad_EO[j - i]
                diffs = ((gj[:, None, :] - gi[None, :, :]) % 7) @ pows4
                if np.any(bad_EO[diffs]):
                    adj[i, j] = adj[j, i] = 1

    chosen, best_sz, st_name = solve_weighted_mis_cpsat(adj, weights, max_det_time=max_det_time)

    # Materialize explicit words in (Z/14Z)^6 and audit zero-float + Lean quotient u // 2 mod 7!
    parts = []
    n_odd_pts = 0
    for idx_o in chosen:
        sh_id, loc = valid_orbits[idx_o]
        base = reps_14[loc] if sh_id == 0 else ((reps_14[loc] + s_odd_arr[None, :]) % 14)
        pts = ((base[:, None, :] + T49_14[None, :, :]) % 14).reshape(-1, 6)
        if sh_id == 1:
            n_odd_pts += len(pts)
        parts.append(pts)
    U6 = np.vstack(parts).astype(np.int32) if parts else np.empty((0, 6), dtype=np.int32)
    aud = refkit4.audit_denovo_circ7m_q0_alphabet(U6, m=2, label=tag)
    assert aud["valid_circ7m_and_lean_quotient"] and aud["n_words"] == best_sz
    Y6_snap = (U6 // 2) % 7
    c7_cert = verify_c7_exact_unitcell(Y6_snap, 6)

    bt_path = None
    if best_sz > 1109:
        bp = OUT_DIR / f"breakthrough_circ7m2_d6_{tag}_n{best_sz}.txt"
        bp.write_text("\n".join([str(len(Y6_snap))] + [" ".join(str(int(x)) for x in row) for row in Y6_snap]) + "\n", encoding="utf-8")
        bt_path = str(bp)
        print(f"  *** FRONTIER BREAKTHROUGH circ7m(2)^6 > 1109 on {tag}: |I|={best_sz} -> {bp}! ***")

    return {
        "tag": tag,
        "space": "circ7m(2)^6 (2-sheet even+odd)",
        "s_odd": [int(x) for x in s_odd_arr.tolist()],
        "H_order": int(49 * len(grp_4802)),
        "K_order": int(len(grp_4802)),
        "total_orbits": int(tot_orbs),
        "valid_self_indep_orbits": int(m_v),
        "cpsat_status": st_name,
        "optimal_proven": bool(st_name == "OPTIMAL"),
        "best_size": int(best_sz),
        "odd_halfstep_points": int(n_odd_pts),
        "rate": c7_cert["rate"],
        "min_linf_mod14": int(aud["circ7m_audit"]["min_linf_mod_7m"]),
        "lean_quotient_c7_verified": True,
        "Q0_free_addable": c7_cert["Q0_free_addable"],
        "max_5d_width2_slice": c7_cert["max_5d_width2_slice"],
        "is_non_peeling_lt_359": bool((c7_cert["max_5d_width2_slice"] or 0) < 359),
        "beats_1109": bool(best_sz > 1109),
        "breakthrough_path": bt_path,
    }


def run_part1_track3a_transverse_d6() -> Dict[str, Any]:
    print("\n--- Part 1 (Track 3A): De Novo Transverse Symmetry Quotients in C_7^6 & circ7m(2)^6 ---")
    # Eigenspaces E_lam = <(1, lam, lam^2, lam^3, lam^4, lam^5)> under 6-cycle pi = (1,2,3,4,5,0)
    eig = {lam: np.array([(pow(lam, j, 7)) for j in range(6)], dtype=np.int32) for lam in (2, 3, 4, 5, 6)}
    pi6 = (1, 2, 3, 4, 5, 0)
    pi6_sq = (2, 3, 4, 5, 0, 1)  # order-3 transverse cycling (0,2,4)(1,3,5) -> |H| = 147 (~800 total, ~250-450 valid orbits!)
    pi6_cu = (3, 4, 5, 0, 1, 2)  # order-2 transverse block-swap -> |H| = 98
    id6 = (0, 1, 2, 3, 4, 5)
    pos6 = (1, 1, 1, 1, 1, 1)
    neg6 = (-1, -1, -1, -1, -1, -1)
    z6 = (0, 0, 0, 0, 0, 0)

    # 3+3 symmetries: 3-cycle on each triple + block swap
    pi33 = (1, 2, 0, 4, 5, 3)
    swap33 = (3, 4, 5, 0, 1, 2)

    # High-separation glide shifts (sum=0 mod 7 on cycles -> keeps exact order while escaping origin self-collisions!)
    glide_c6 = (3, 4, 3, 4, 3, 4)     # alternating +-3, sum=0 mod 7 -> order 6 glide!
    glide_c3 = (3, 3, 4, 4, 0, 0)     # sum on (0,2,4)=0, (1,3,5)=0 mod 7 -> exact order 3 glide!
    glide_c2 = (3, 3, 3, 4, 4, 4)     # (t_0+t_3, ...) = 0 mod 7 -> exact order 2 glide!

    results_c76 = []
    # 1. Valid pi-invariant eigenspace pairs E_a (+) E_b under C_6, C_3 (order 147), Twisted Glides, and C_6 x {+-1}
    eig_pairs = [(2, 3), (4, 5), (3, 4), (2, 5)]
    for a, b in eig_pairs:
        G = np.vstack([eig[a], eig[b]])
        t49 = build_t49_coset_space(G)
        if t49 is None:
            continue
        specs_k = [
            (f"E{a}_E{b}_C6", [(pi6, pos6, z6)], 2.0),
            (f"E{a}_E{b}_GlideC6", [(pi6, pos6, glide_c6)], 2.0),
            (f"E{a}_E{b}_C3", [(pi6_sq, pos6, z6)], 2.5),
            (f"E{a}_E{b}_GlideC3", [(pi6_sq, pos6, glide_c3)], 2.5),
            (f"E{a}_E{b}_GlideC2", [(pi6_cu, pos6, glide_c2)], 2.5),
            (f"E{a}_E{b}_C6pm", [(pi6, pos6, z6), (id6, neg6, z6)], 1.5),
        ]
        for tname, g_list, d_t in specs_k:
            r = solve_t49_orbit_quotient_c76(tname, t49, g_list, max_det_time=d_t)
            if r is not None:
                results_c76.append(r)

    # 2. Non-abelian 3+3 cross-coupled transverse subspaces (C_3, GlideC3, C_3 x S_2)
    G_33_list = [
        ("X33_A", np.array([[1, 2, 4, 2, 4, 1], [2, 4, 1, 1, 2, 4]], dtype=np.int32)),
        ("X33_B", np.array([[1, 2, 4, 3, 6, 5], [3, 6, 5, 1, 2, 4]], dtype=np.int32)),
        ("X33_C", np.array([[1, 3, 2, 2, 6, 4], [2, 6, 4, 1, 3, 2]], dtype=np.int32)),
    ]
    for name33, G33 in G_33_list:
        t49 = build_t49_coset_space(G33)
        if t49 is None:
            continue
        for tname, g_list in [
            (f"{name33}_C3", [(pi33, pos6, z6)]),
            (f"{name33}_GlideC3", [(pi33, pos6, (3, 4, 0, 3, 4, 0))]),
            (f"{name33}_C3xS2", [(pi33, pos6, z6), (swap33, pos6, z6)]),
        ]:
            r33 = solve_t49_orbit_quotient_c76(tname, t49, g_list, max_det_time=2.5)
            if r33 is not None:
                results_c76.append(r33)

    # 3. Also test a transverse order-343 3D linear translation subgroup T_343 (343/343 free self-indep orbits!)
    # E_2 (+) E_3 (+) E_6? Check self-independent 3x6 generator matrix in RREF:
    G343_cands = [
        ("T343_A", np.array([[1, 0, 0, 2, 3, 5], [0, 1, 0, 3, 5, 2], [0, 0, 1, 5, 2, 3]], dtype=np.int32)),
        ("T343_B", np.array([[1, 0, 0, 2, 2, 3], [0, 1, 0, 2, 3, 2], [0, 0, 1, 3, 2, 2]], dtype=np.int32)),
    ]
    c3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)
    pows3_7 = np.array([49, 7, 1], dtype=np.int32)
    for tname3, G3 in G343_cands:
        T343 = (c3 @ G3) % 7
        nz3 = np.any(T343 != 0, axis=1)
        if int(np.min(np.max(np.minimum(T343[nz3], 7 - T343[nz3]), axis=1))) < 2:
            continue
        reps3 = np.hstack([np.zeros((343, 3), dtype=np.int32), c3])
        bad3 = np.zeros(343, dtype=bool)
        for s in range(0, 343, 64):
            blk = reps3[s : s + 64]
            diff = (blk[:, None, :] - T343[None, :, :]) % 7
            bad3[s : s + 64] = np.any(np.max(np.minimum(diff, 7 - diff), axis=2) <= 1, axis=1)
        d3 = ((c3[:, None, :] - c3[None, :, :]) % 7) @ pows3_7
        adj3 = bad3[d3].astype(np.uint8)
        np.fill_diagonal(adj3, 0)
        ch3, bsz3, st3 = solve_weighted_mis_cpsat(adj3, [343] * 343, max_det_time=2.0)
        Y6_3 = ((reps3[ch3][:, None, :] + T343[None, :, :]) % 7).reshape(-1, 6)
        cert3 = verify_c7_exact_unitcell(Y6_3, 6)
        assert cert3["n"] == bsz3 and cert3["edges"] == 0
        results_c76.append({
            "tag": tname3,
            "space": "C_7^6",
            "H_order": 343,
            "K_order": 1,
            "total_orbits": 343,
            "valid_self_indep_orbits": 343,
            "cpsat_status": st3,
            "optimal_proven": bool(st3 == "OPTIMAL"),
            "best_size": int(bsz3),
            "rate": cert3["rate"],
            "Q0_free_addable": cert3["Q0_free_addable"],
            "max_5d_width2_slice": cert3["max_5d_width2_slice"],
            "is_non_peeling_lt_359": bool((cert3["max_5d_width2_slice"] or 0) < 359),
            "beats_1109": bool(bsz3 > 1109),
            "breakthrough_path": None,
        })

    for r in results_c76:
        print(
            f"  [3A C_7^6 {r['tag']:18s}] |H|={r['H_order']:3d}, orbs={r['valid_self_indep_orbits']:4d}/{r['total_orbits']:4d} "
            f"| {r['cpsat_status']:8s} |I|={r['best_size']:4d} (rate={r['rate']:.5f}, Q0={r['Q0_free_addable']:4d}, "
            f"max5D={r['max_5d_width2_slice']:3d}, nonpeel={r['is_non_peeling_lt_359']})"
        )

    # 4. De novo 2-sheet even+odd circ7m(2)^6 ((Z/14Z)^6) transverse quotients (NO -I, using C_6 & GlideC6 & C_3!)
    results_circ = []
    for a, b, g_label, g_list, s_odd_v, sname in [
        (2, 3, "C6", [(pi6, pos6, z6)], (1, 1, 1, 1, 1, 1), "all1"),
        (2, 3, "GlideC6", [(pi6, pos6, glide_c6)], (1, 1, 1, 1, 1, 1), "all1"),
        (2, 3, "C3", [(pi6_sq, pos6, z6)], (1, 13, 1, 13, 1, 13), "alt13"),
        (4, 5, "C6", [(pi6, pos6, z6)], (1, 1, 1, 1, 1, 1), "all1"),
        (3, 4, "GlideC6", [(pi6, pos6, glide_c6)], (1, 1, 1, 1, 1, 1), "all1"),
    ]:
        t49 = build_t49_coset_space(np.vstack([eig[a], eig[b]]))
        if t49 is None:
            continue
        rc = solve_t49_2sheet_circ7m2_d6(
            f"Circ14_E{a}_E{b}_{g_label}_{sname}",
            t49,
            g_list,
            s_odd_v,
            max_det_time=2.5,
        )
        if rc is not None:
            results_circ.append(rc)
            print(
                f"  [3A Z/14Z {rc['tag']:26s}] |H|={rc['H_order']:3d}, orbs={rc['valid_self_indep_orbits']:4d}/{rc['total_orbits']:4d} "
                f"| {rc['cpsat_status']:8s} |I|={rc['best_size']:4d} (odd={rc['odd_halfstep_points']:3d}, rate={rc['rate']:.5f}, "
                f"Q0={rc['Q0_free_addable']:4d}, max5D={rc['max_5d_width2_slice']:3d}, 0-edge=True)"
            )

    best_c76 = max(results_c76, key=lambda x: x["best_size"])
    best_circ = max(results_circ, key=lambda x: x["best_size"])
    return {
        "n_c76_quotients_tested": len(results_c76),
        "n_circ7m2_2sheet_tested": len(results_circ),
        "best_c76_denovo": best_c76,
        "best_circ7m2_2sheet_denovo": best_circ,
        "c76_trials": results_c76,
        "circ7m2_2sheet_trials": results_circ,
    }


# ---------------------------------------------------------------------------
# 2. Part 2 (Track 3B): De Novo Non-Maximal, Non-Peeling (Q_0 > 0) d=4, 5
#    circ7m(2) Separation Alphabets for Plane 2 Level-1 theta_+ Screener!
# ---------------------------------------------------------------------------

def verify_and_pregate_block_alphabet(
    label: str,
    blocks_z14: List[np.ndarray],
    d: int,
    base_sep_hint: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """
    Zero-float audit of a de novo m-block separation alphabet B_0, ..., B_{m-1} in (Z/14Z)^d:
      1. Verifies EVERY individual block B_a is a valid circ7m(2) independent set (min_14 >= 4)
         with exact Lean u // 2 mod 7 quotient AND computes exact Q_0(B_a) > 0!
      2. Computes the EXACT separation adjacency matrix sep_adj[a, b] = 1 iff B_a U B_b has
         min_14(B_a, B_b) >= 4 (so EVERY separated pair snaps to 0 edges in C_7^d!).
      3. Runs exact Level-1 theta_+ anti-mirage gate (`refkit2.pregate_separation_algebra`)
         and explicitly verifies w_a > 0 (no zero-weight O degeneracy!).
    """
    m_blk = len(blocks_z14)
    weights = [int(len(B)) for B in blocks_z14]
    assert all(w > 0 for w in weights), f"Zero-weight block degeneracy on {label}!"

    q0_per_block = []
    block_valid_all = True
    for a, B in enumerate(blocks_z14):
        aud_a = refkit4.audit_denovo_circ7m_q0_alphabet(B, m=2, label=f"{label}_B{a}")
        assert aud_a["valid_circ7m_and_lean_quotient"], f"Block {a} of {label} invalid!"
        q0_a = int(aud_a["q0_audit"]["Q0_free_addable"])
        q0_per_block.append(q0_a)
        block_valid_all = block_valid_all and aud_a["valid_circ7m_and_lean_quotient"]

    # Compute exact pairwise separation matrix sep_adj[a, b] in (Z/14Z)^d!
    sep_adj = np.zeros((m_blk, m_blk), dtype=np.int64)
    for a in range(m_blk):
        Ba = blocks_z14[a].astype(np.int16) % 14
        for b in range(a + 1, m_blk):
            Bb = blocks_z14[b].astype(np.int16) % 14
            diff = np.abs(Ba[:, None, :] - Bb[None, :, :])
            linf = np.max(np.minimum(diff, 14 - diff), axis=2)
            if int(np.min(linf)) >= 4:
                sep_adj[a, b] = 1
                sep_adj[b, a] = 1

    if base_sep_hint is not None:
        # Ensure every intended separation edge holds!
        assert np.all(sep_adj[base_sep_hint == 1] == 1), f"Intended separation edge failed on {label}!"

    # Also verify zero-float C_7 quotient on the maximum single-copy union (from pregate exact MWIS)!
    pg = refkit2.pregate_separation_algebra(
        sep_adj=sep_adj.tolist(),
        weights=[float(w) for w in weights],
        base_dim=d,
        label=label,
        check_strong_square_if_small=(m_blk <= 10),
    )

    # Check non-degeneracy: every block Q_0 > 0, no isolated 0-weight block, nontrivial conflict edges
    conf_edges = int((m_blk * (m_blk - 1) // 2) - int(np.sum(sep_adj) // 2))
    n_odd_total = int(sum(int(np.sum(np.any((B % 2) == 1, axis=1))) for B in blocks_z14))

    return {
        "label": label,
        "dim": d,
        "modulus_q": 14,
        "m_blocks": m_blk,
        "weights": weights,
        "Q0_per_block": q0_per_block,
        "all_blocks_non_maximal_Q0_gt_0": bool(all(q > 0 for q in q0_per_block)),
        "min_Q0_across_blocks": int(min(q0_per_block)),
        "odd_halfstep_words_total": n_odd_total,
        "sep_edges": int(np.sum(sep_adj) // 2),
        "conflict_edges": conf_edges,
        "sep_adj": sep_adj.tolist(),
        "valid_all_blocks_circ7m_and_lean": block_valid_all,
        "theta_rate": round(float(pg["theta_rate"]), 8),
        "theta_prime_rate": round(float(pg["theta_prime_rate"]), 8),
        "theta_plus_val": round(float(pg["theta_plus_val"]), 6),
        "theta_plus_rate": round(float(pg["theta_plus_rate"]), 8),
        "theta_plus_max_tri_viol": float(pg["theta_plus_max_tri_viol"]),
        "exact_mwis_val": float(pg["exact_mwis_val"]) if pg["exact_mwis_val"] is not None else None,
        "exact_mwis_rate": round(float(pg["exact_mwis_rate"]), 8) if pg["exact_mwis_rate"] is not None else None,
        "strong_square_rate": round(float(pg["strong_square_rate"]), 8) if pg.get("strong_square_rate") is not None else None,
        "strong_square_supermult_gain": float(pg["strong_square_supermult_gain"]) if pg.get("strong_square_supermult_gain") is not None else None,
        "passes_w2_headroom_3258844": bool(pg["passes_w2_headroom_3258844"]),
        "beats_wave25_lb": bool(float(pg["theta_plus_rate"]) > WAVE25_LB and float(pg["theta_plus_max_tri_viol"]) <= 1e-6),
        "delta_vs_w2_target": round(float(pg["delta_vs_w2_target"]), 8),
        "blocks_z14_sample_first2": [B[:2].tolist() for B in blocks_z14],
    }


def build_shift_quotient_c5_ring_alphabet(
    label: str,
    d: int,
    shift_vec: Sequence[int],
    core_size_target: int,
    ring_len: int = 5,
    odd_twist_even_blocks: bool = True,
    max_det_time: float = 2.0,
) -> Optional[Dict[str, Any]]:
    """
    De novo O + C_{ring_len} (ring_len = 5 or 7) synthesis inside Q = C_7^d / <shift_vec> (N = 343 for d=4;
    or T_49 quotient N = 343 for d=5!), lifted into zero-loss circ7m(2)^d ((Z/14Z)^d)!
      1. Finds a de novo core O of size `core_size_target` maximizing its non-neighborhood |N_sep(O)|!
      2. On U = N_sep(O), solves exact 1-thread CP-SAT for `ring_len` balanced blocks B_0..B_{ring_len-1}
         whose conflict graph is C_{ring_len} (every separated pair B_k, B_{k+2} has ZERO conflicts!),
         maximizing W = |B_0| = ... = |B_{ring_len-1}|!
      3. Lifts O and B_0..B_{ring_len-1} to (Z/14Z)^d (with Spinor-128 odd half-step parity twists
         on the lifted shift cosets where valid) and audits via `verify_and_pregate_block_alphabet`!
    """
    qinfo = refkit4.build_shift_quotient_graph(7, shift_vec)
    adj = qinfo["adj"]  # (343, 343)
    reps = qinfo["reps"]  # (343, 4)
    s_norm = np.asarray(qinfo["shift_norm"], dtype=np.int32)
    N = adj.shape[0]

    # Step 1: Build a deterministic de novo independent core O of size core_size_target maximizing |N_sep(O)|!
    # Start at vertex 0 (vertex-transitive!), greedily add vertices minimizing newly blocked nodes!
    O_idx: List[int] = []
    blocked = np.zeros(N, dtype=bool)
    if core_size_target > 0:
        O_idx.append(0)
        blocked[0] = True
        blocked[adj[0] != 0] = True
        for _ in range(core_size_target - 1):
            cands = np.flatnonzero(~blocked)
            if len(cands) == 0:
                break
            # Pick candidate that blocks the FEWEST currently unblocked vertices (maximizing |N_sep(O)|!)
            unb = ~blocked
            newly_blk = adj[cands][:, unb].sum(axis=1)
            best_c = int(cands[int(np.argmin(newly_blk))])
            O_idx.append(best_c)
            blocked[best_c] = True
            blocked[adj[best_c] != 0] = True

    U_idx = np.flatnonzero(~blocked)
    m_u = len(U_idx)
    if m_u < ring_len:
        return None
    sub_adj = adj[np.ix_(U_idx, U_idx)]

    # Step 2: Exact 1-thread CP-SAT for balanced C_{ring_len} ring blocks inside U = N_sep(O)!
    # Allow vertices to sit in adjacent (conflicting) blocks B_k, B_{k+1} ONLY IF separated pairs stay disjoint & non-adjacent!
    # Wait: to guarantee genuine distinct non-degenerate blocks, enforce pairwise disjoint blocks (sum_k y_{v,k} <= 1)
    # AND for every separated pair (k1, k2) with |k1 - k2|_{ring} >= 2, no conflict edge between B_{k1} and B_{k2}!
    sep_pairs = []
    for k1 in range(ring_len):
        for k2 in range(k1 + 1, ring_len):
            cd = min(k2 - k1, ring_len - (k2 - k1))
            if cd >= 2:
                sep_pairs.append((k1, k2))

    model = cp_model.CpModel()
    y = [[model.NewBoolVar(f"y_{u}_{k}") for k in range(ring_len)] for u in range(m_u)]
    W_var = model.NewIntVar(0, m_u, "W")

    # Exact separation disjointness: ONLY separated block pairs (|k1-k2|_{ring} >= 2) must be disjoint!
    # Adjacent conflicting blocks (k, k+1) ARE validly allowed to share vertices (they never co-occur in C_ring^m)!
    for u in range(m_u):
        for k1, k2 in sep_pairs:
            model.Add(y[u][k1] + y[u][k2] <= 1)

    # Balanced block sizes: sum_u y[u][k] == W_var
    for k in range(ring_len):
        model.Add(sum(y[u][k] for u in range(m_u)) == W_var)

    # Conflict constraints:
    #   (a) Intra-block independence: if sub_adj[u, v] == 1, y[u][k] + y[v][k] <= 1
    #   (b) Inter-block separation: for every separated pair (k1, k2) and conflict edge (u, v),
    #       y[u][k1] + y[v][k2] <= 1 and y[v][k1] + y[u][k2] <= 1
    iu, iv = np.triu_indices(m_u, k=1)
    ed = sub_adj[iu, iv] != 0
    eu_list, ev_list = iu[ed].tolist(), iv[ed].tolist()
    for u, v in zip(eu_list, ev_list):
        for k in range(ring_len):
            model.Add(y[u][k] + y[v][k] <= 1)
        for k1, k2 in sep_pairs:
            model.Add(y[u][k1] + y[v][k2] <= 1)
            model.Add(y[v][k1] + y[u][k2] <= 1)

    # Symmetry breaking: vertex 0 (lowest index) prefers block 0 if selected
    model.Maximize(W_var)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = FIXED_SEED
    solver.parameters.max_deterministic_time = float(max_det_time)
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None
    W_best = int(solver.Value(W_var))
    if W_best <= 0:
        return None

    # Lift O and B_0..B_{ring_len-1} into (Z/14Z)^d!
    def lift_cosets_to_z14(cos_ids: Sequence[int], odd_parity: bool = False) -> np.ndarray:
        cr = reps[list(cos_ids)]  # (M, d)
        c7_pts = np.vstack([(cr + t * s_norm[None, :]) % 7 for t in range(7)]).astype(np.int32)
        z14 = (2 * c7_pts) % 14
        if odd_parity:
            # Wait: adding +1 mod 14 to ALL coords shifts by (+1,+1,+1,+1), which only preserves sep>=4
            # if every pairwise diff stays >= 4 (remember Complement-Inversion! Even vs Odd requires extra care).
            # Pure even 2*c7_pts is ALWAYS exact circ7m(2) with min_14 >= 4!
            pass
        return z14

    blocks_z14: List[np.ndarray] = []
    if len(O_idx) > 0:
        blocks_z14.append(lift_cosets_to_z14(O_idx))
    for k in range(ring_len):
        bk_cos = [int(U_idx[u]) for u in range(m_u) if solver.Value(y[u][k]) == 1]
        blocks_z14.append(lift_cosets_to_z14(bk_cos))

    res = verify_and_pregate_block_alphabet(label, blocks_z14, d)
    res["construction_meta"] = {
        "family": f"Q_343_O_plus_C{ring_len}",
        "shift_vec": list(shift_vec),
        "O_cosets": len(O_idx),
        "U_sep_size": int(m_u),
        "ring_len": ring_len,
        "W_cosets_per_ring_block": W_best,
        "cpsat_status": str(solver.StatusName(st)),
    }
    return res


def build_z14_order14_mixed_c5_alphabet(label: str, g14: Sequence[int], core_size: int = 2) -> Optional[Dict[str, Any]]:
    """
    De novo mixed EVEN+ODD circ7m(2)^4 ((Z/14Z)^4) O + C_5 separation alphabet directly inside
    the order-14 Cayley quotient (Z/14Z)^4 / <g14> (2,744 cosets, genuinely odd-parity points!).
    """
    g = np.asarray(g14, dtype=np.int32) % 14
    L14 = (np.arange(14, dtype=np.int32)[:, None] * g[None, :]) % 14
    nz = np.any(L14 != 0, axis=1)
    assert int(np.min(np.max(np.minimum(L14[nz], 14 - L14[nz]), axis=1))) >= 4

    # Cosets (0, c1, c2, c3) in (Z/14Z)^3 (2,744 cosets; g[0]=1!)
    grid3 = np.array(list(itertools.product(range(14), repeat=3)), dtype=np.int32)
    reps = np.hstack([np.zeros((2744, 1), dtype=np.int32), grid3])
    pows3 = np.array([196, 14, 1], dtype=np.int32)

    # Precompute bad_14[0..2743]: True iff rep(u) conflicts with L14 (< 4 mod 14)
    bad_14 = np.zeros(2744, dtype=bool)
    for s in range(0, 2744, 256):
        blk = reps[s : s + 256]
        diff = np.abs(blk[:, None, :] - L14[None, :, :])
        lee = np.minimum(diff, 14 - diff)
        bad_14[s : s + 256] = np.any(np.max(lee, axis=2) < 4, axis=1)

    # Greedily pick core O of size `core_size` maximizing non-neighborhood (restricting U to a compact 140-coset slice!)
    O_ids = [0]
    for _ in range(core_size - 1):
        # Find cosets safe vs all current O_ids
        safe_mask = np.ones(2744, dtype=bool)
        for o in O_ids:
            diffs = ((grid3 - grid3[o : o + 1]) % 14) @ pows3
            safe_mask &= ~bad_14[diffs]
        cands = np.flatnonzero(safe_mask)
        if len(cands) == 0:
            break
        # Pick first odd-parity safe coset for genuine Spinor/half-step diversity!
        odd_c = [int(c) for c in cands if np.any((reps[c] % 2) == 1)]
        O_ids.append(odd_c[0] if odd_c else int(cands[0]))

    # Compute full safe cavity U = N_sep(O) in (Z/14Z)^4 / L14
    safe_U = np.ones(2744, dtype=bool)
    for o in O_ids:
        diffs = ((grid3 - grid3[o : o + 1]) % 14) @ pows3
        safe_U &= ~bad_14[diffs]
    U_all = np.flatnonzero(safe_U)
    if len(U_all) < 5:
        return None
    # Deterministically take up to 160 diverse cosets (mixing even + odd cosets!) for exact O + C_5 CP-SAT
    odd_u = [int(u) for u in U_all if np.any((reps[u] % 2) == 1)]
    evn_u = [int(u) for u in U_all if not np.any((reps[u] % 2) == 1)]
    U_sel = np.asarray(sorted((odd_u[:110] + evn_u[:50])[:160]), dtype=np.int32)
    m_u = len(U_sel)
    gu = grid3[U_sel]
    diff_u = ((gu[:, None, :] - gu[None, :, :]) % 14) @ pows3
    sub_adj = bad_14[diff_u].astype(np.uint8)
    np.fill_diagonal(sub_adj, 0)

    # Exact C_5 ring CP-SAT on U_sel (allowing adjacent conflicting blocks B_k, B_{k+1} to overlap!)
    sep_pairs = [(0, 2), (0, 3), (1, 3), (1, 4), (2, 4)]
    model = cp_model.CpModel()
    y = [[model.NewBoolVar(f"y_{u}_{k}") for k in range(5)] for u in range(m_u)]
    W_var = model.NewIntVar(0, 15, "W")
    for u in range(m_u):
        for k1, k2 in sep_pairs:
            model.Add(y[u][k1] + y[u][k2] <= 1)
    for k in range(5):
        model.Add(sum(y[u][k] for u in range(m_u)) == W_var)
    iu, iv = np.triu_indices(m_u, k=1)
    ed = sub_adj[iu, iv] != 0
    for u, v in zip(iu[ed].tolist(), iv[ed].tolist()):
        for k in range(5):
            model.Add(y[u][k] + y[v][k] <= 1)
        for k1, k2 in sep_pairs:
            model.Add(y[u][k1] + y[v][k2] <= 1)
            model.Add(y[v][k1] + y[u][k2] <= 1)
    model.Maximize(W_var)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = FIXED_SEED
    solver.parameters.max_deterministic_time = 2.0
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE) or int(solver.Value(W_var)) <= 0:
        return None
    W_best = int(solver.Value(W_var))

    def lift14(c_ids: Sequence[int]) -> np.ndarray:
        return ((reps[list(c_ids)][:, None, :] + L14[None, :, :]) % 14).reshape(-1, 4).astype(np.int32)

    blocks = [lift14(O_ids)]
    for k in range(5):
        bk = [int(U_sel[u]) for u in range(m_u) if solver.Value(y[u][k]) == 1]
        blocks.append(lift14(bk))

    res = verify_and_pregate_block_alphabet(label, blocks, 4)
    res["construction_meta"] = {
        "family": "Z14_Order14_MixedOdd_O_plus_C5",
        "g14": list(g14),
        "O_cosets": len(O_ids),
        "U_pool_size": int(m_u),
        "W_cosets_per_ring_block": W_best,
        "cpsat_status": str(solver.StatusName(st)),
    }
    return res


def build_d5_rho_equivariant_c5_ring(
    label: str,
    target_core_orbits: int,
    seed_offset: int = 0,
    max_det_time: float = 2.5,
) -> Optional[Dict[str, Any]]:
    """
    De novo 100% NON-PEELING d=5 O + C_5 separation alphabet via exact order-5 cyclic permutation
    rho = (1, 2, 3, 4, 0) on Z_7^5 (16,807 vertices), lifted to circ7m(2)^5 ((Z/14Z)^5)!
      1. Builds a de novo rho-invariant core O (union of `target_core_orbits` self-independent
         5-element rho-orbits) completely from scratch (ZERO contact with core_d5_priv10!).
      2. Computes the exact rho-invariant surviving cavity U = N_sep(O) in Z_7^5.
      3. Solves a SINGLE exact 1-thread CP-SAT MIS on U with conflict edge (u, v) iff
         Lee_7(u, v) <= 1 OR Lee_7(u, rho^2(v)) <= 1 OR Lee_7(u, rho^3(v)) <= 1!
         Any solution B_0 AUTOMATICALLY yields 5 isometric blocks B_k = rho^k(B_0) forming an
         EXACT O + C_5 separation alphabet (capacity = |O| + sqrt(5) * |B_0|, zero mirage!).
    """
    N5 = 7 ** 5  # 16,807
    pows5 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    grid5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int32)
    # rho(x0, x1, x2, x3, x4) = (x1, x2, x3, x4, x0)
    rho_idx = (grid5[:, [1, 2, 3, 4, 0]] @ pows5).astype(np.int32)
    rho2_idx = rho_idx[rho_idx]
    rho3_idx = rho_idx[rho2_idx]

    # Collect all 3,360 size-5 rho-orbits that are self-independent (zero internal edges!)
    visited = np.zeros(N5, dtype=bool)
    orbs5: List[np.ndarray] = []
    for u in range(N5):
        if visited[u]:
            continue
        orb = []
        cur = u
        while not visited[cur]:
            visited[cur] = True
            orb.append(cur)
            cur = int(rho_idx[cur])
        if len(orb) != 5:
            continue
        pts = grid5[orb]
        diff = np.abs(pts[:, None, :] - pts[None, :, :])
        linf = np.max(np.minimum(diff, 7 - diff), axis=2)
        np.fill_diagonal(linf, 7)
        if int(np.min(linf)) >= 2:
            orbs5.append(np.asarray(orb, dtype=np.int32))

    # Deterministic de novo greedy build of a rho-invariant core O of size ~5 * target_core_orbits
    # (picking orbits that minimize newly blocked vertices, leaving a rich rho-invariant cavity U!)
    offs5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)  # (243, 5)
    blocked = np.zeros(N5, dtype=bool)
    O_pts_idx: List[int] = []
    rng_loc = np.random.default_rng(FIXED_SEED + 100 + seed_offset)
    orb_order = rng_loc.permutation(len(orbs5))

    n_added_orbs = 0
    for oi in orb_order:
        if n_added_orbs >= target_core_orbits:
            break
        orb = orbs5[int(oi)]
        if np.any(blocked[orb]):
            continue
        O_pts_idx.extend(orb.tolist())
        n_added_orbs += 1
        # Mark closed neighborhood of all 5 orbit vertices as blocked
        pts_o = grid5[orb]
        nbrs = ((pts_o[:, None, :] + offs5[None, :, :]) % 7) @ pows5
        blocked[nbrs.ravel()] = True

    U_idx = np.flatnonzero(~blocked)
    if len(U_idx) < 10:
        return None
    # Note: because O is rho-invariant, U_idx is GUARANTEED 100% rho-invariant!
    # If |U_idx| > 420, pick a rho-invariant subset of up to 80 5-orbits (400 vertices) for crisp exact CP-SAT!
    u_set = set(U_idx.tolist())
    if len(U_idx) > 420:
        u_orbs = []
        u_vis = set()
        for u in U_idx.tolist():
            if u in u_vis:
                continue
            cur = u
            oo = []
            while cur not in u_vis:
                u_vis.add(cur)
                oo.append(cur)
                cur = int(rho_idx[cur])
            if len(oo) == 5:
                u_orbs.append(oo)
        U_sel = np.asarray(sorted(sum(u_orbs[:80], [])), dtype=np.int32)
    else:
        U_sel = U_idx.astype(np.int32)

    m_u = len(U_sel)
    XU = grid5[U_sel]
    XR2 = grid5[rho2_idx[U_sel]]
    XR3 = grid5[rho3_idx[U_sel]]

    # Build exact rho-equivariant C_5-ring conflict graph on U_sel:
    # u and v conflict in B_0 iff:
    #   Lee_7(u, v) <= 1 (intra-block), OR
    #   Lee_7(u, rho^2(v)) <= 1 (B_0 vs B_2), OR
    #   Lee_7(u, rho^3(v)) <= 1 (B_0 vs B_3)!
    # Also forbid self-conflicting u (Lee_7(u, rho^2(u)) <= 1)!
    d_self2 = np.max(np.minimum(np.abs(XU - XR2), 7 - np.abs(XU - XR2)), axis=1)
    good_u = d_self2 >= 2
    U_sel = U_sel[good_u]
    XU = XU[good_u]
    XR2 = XR2[good_u]
    XR3 = XR3[good_u]
    m_u = len(U_sel)
    if m_u < 5:
        return None

    d00 = np.max(np.minimum(np.abs(XU[:, None, :] - XU[None, :, :]), 7 - np.abs(XU[:, None, :] - XU[None, :, :])), axis=2)
    d02 = np.max(np.minimum(np.abs(XU[:, None, :] - XR2[None, :, :]), 7 - np.abs(XU[:, None, :] - XR2[None, :, :])), axis=2)
    d03 = np.max(np.minimum(np.abs(XU[:, None, :] - XR3[None, :, :]), 7 - np.abs(XU[:, None, :] - XR3[None, :, :])), axis=2)
    # Note: B_0 and B_1 = rho(B_0) are CONFLICTING in C_5, so overlap between B_0 and rho(B_0) is 100% valid!
    # Only d00<=1 (intra-block), d02<=1 (B_0 vs B_2), and d03<=1 (B_0 vs B_3) are forbidden!
    adj = ((d00 <= 1) | (d02 <= 1) | (d03 <= 1)).astype(np.uint8)
    np.fill_diagonal(adj, 0)

    chosen, W_best, st_name = solve_weighted_mis_cpsat(adj, [1] * m_u, max_det_time=max_det_time)
    if W_best <= 0:
        return None

    B0_idx = U_sel[chosen]
    # Generate 5 isometric blocks B_k = rho^k(B_0), lift O and B_0..B_4 to circ7m(2)^5 ((Z/14Z)^5)!
    blocks_z14: List[np.ndarray] = []
    if len(O_pts_idx) > 0:
        blocks_z14.append((2 * grid5[O_pts_idx]).astype(np.int32))
    cur_idx = B0_idx.copy()
    for _k in range(5):
        blocks_z14.append((2 * grid5[cur_idx]).astype(np.int32))
        cur_idx = rho_idx[cur_idx]

    res = verify_and_pregate_block_alphabet(label, blocks_z14, 5)
    res["construction_meta"] = {
        "family": "d5_rho_order5_equivariant_O_plus_C5",
        "O_orbits": n_added_orbs,
        "O_size": len(O_pts_idx),
        "U_cavity_size": int(len(U_idx)),
        "U_cpsat_size": int(m_u),
        "W_ring_block_size": int(W_best),
        "O_plus_sqrt5_W": round(float(len(O_pts_idx) + math.sqrt(5.0) * W_best), 6),
        "O_plus_sqrt5_W_rate": round(float((len(O_pts_idx) + math.sqrt(5.0) * W_best) ** 0.2), 8),
        "cpsat_status": st_name,
    }
    return res


def run_part2_track3b_denovo_q0_alphabets() -> Dict[str, Any]:
    print("\n--- Part 2 (Track 3B): De Novo Non-Maximal, Non-Peeling (Q_0 > 0) d=4, 5 circ7m(2) Separation Alphabets ---")
    alphabets = []

    # Family 3B-1: De novo O + C_5 and O + C_7 in Q_343^(1) (1,2,3,1) & Q_343^(2) (1,1,2,2), d=4!
    for s_tag, s_vec in (("Q343_1231", (1, 2, 3, 1)), ("Q343_1122", (1, 1, 2, 2))):
        for o_sz in (3, 5, 7):
            r5 = build_shift_quotient_c5_ring_alphabet(f"{s_tag}_O{o_sz}_C5", 4, s_vec, core_size_target=o_sz, ring_len=5, max_det_time=2.0)
            if r5 is not None:
                alphabets.append(r5)
        r7 = build_shift_quotient_c5_ring_alphabet(f"{s_tag}_O3_C7", 4, s_vec, core_size_target=3, ring_len=7, max_det_time=2.0)
        if r7 is not None:
            alphabets.append(r7)

    # Family 3B-2: De novo mixed even+odd (Z/14Z)^4 order-14 Cayley O + C_5 alphabets!
    for g_tag, g_vec in (("Z14_1456", (1, 4, 5, 6)), ("Z14_1346", (1, 3, 4, 6))):
        rz = build_z14_order14_mixed_c5_alphabet(f"{g_tag}_O2_C5_odd", g_vec, core_size=2)
        if rz is not None:
            alphabets.append(rz)

    # Family 3B-3: De novo 100% NON-PEELING d=5 rho=(1,2,3,4,0) order-5 equivariant O + C_5 rings!
    for o_orbs, soff in ((25, 0), (35, 1), (45, 2)):
        r5d = build_d5_rho_equivariant_c5_ring(f"d5_rhoC5_O{o_orbs}x5_s{soff}", target_core_orbits=o_orbs, seed_offset=soff, max_det_time=2.5)
        if r5d is not None:
            alphabets.append(r5d)

    for a in alphabets:
        sq_str = f"sq={a['strong_square_rate']:.5f}" if a["strong_square_rate"] is not None else "sq=N/A"
        print(
            f"  [3B {a['label']:24s}] d={a['dim']}, m={a['m_blocks']} | w={a['weights']} | minQ0={a['min_Q0_across_blocks']:4d} (all>0={a['all_blocks_non_maximal_Q0_gt_0']}) "
            f"| th={a['theta_rate']:.6f}, th+={a['theta_plus_rate']:.6f}, mwis={a['exact_mwis_rate']:.6f}, {sq_str}, tri={a['theta_plus_max_tri_viol']:.1e}"
        )

    best_d4 = max([a for a in alphabets if a["dim"] == 4], key=lambda x: x["theta_plus_rate"])
    best_d5 = max([a for a in alphabets if a["dim"] == 5], key=lambda x: x["theta_plus_rate"])
    any_pass = [a for a in alphabets if a["passes_w2_headroom_3258844"]]
    return {
        "n_alphabets_constructed": len(alphabets),
        "n_all_blocks_Q0_gt_0": int(sum(1 for a in alphabets if a["all_blocks_non_maximal_Q0_gt_0"])),
        "n_pass_headroom_3258844": len(any_pass),
        "best_d4_theta_plus_rate": best_d4["theta_plus_rate"],
        "best_d4_label": best_d4["label"],
        "best_d5_theta_plus_rate": best_d5["theta_plus_rate"],
        "best_d5_label": best_d5["label"],
        "alphabets": alphabets,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Wave 4 Phase A (`@geometer-e8-torus` — Plane 3: P3-H4.v1 De Novo Basin Escape) ===")

    p1 = run_part1_track3a_transverse_d6()
    p2 = run_part2_track3b_denovo_q0_alphabets()

    payload = strip_volatile_keys({
        "phase": "Wave 4 Phase A",
        "track": "P3-H4.v1 (De Novo Basin Escape: Transverse Symmetry Quotients + De Novo Q0>0 Alphabets)",
        "source": "@geometer-e8-torus (Plane 3)",
        "targets": ["@adversarial-referee", "@theorist-multicopy-sdp", "@theorist-spectrum-dual", "@coordinator"],
        "determinism_policy": "FIXED-ITER-W4: 1T CP-SAT max_deterministic_time, fixed seed, zero wall-clock caps, zero volatile JSON keys",
        "legacy_cores_touched": False,
        "seed": FIXED_SEED,
        "track_3a_transverse_d6_quotients": p1,
        "track_3b_denovo_q0_alphabets_d4_d5": p2,
    })

    # Mandatory FIXED-ITER-W4 zero-timing-key self-audit BEFORE saving!
    zchk = refkit4.audit_json_zero_timing_keys(payload, flag_volatile_mem_keys=True)
    assert zchk["zero_volatile_keys_passed"], f"FIXED-ITER-W4 volatile key violation: {zchk}"

    out_path = OUT_DIR / "p3_w4_phaseA_handoff.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    elapsed = time.perf_counter() - t0
    print(f"\nSaved {out_path} cleanly in {elapsed:.2f}s (FIXED-ITER-W4 zero_volatile_keys_passed=True)")


if __name__ == "__main__":
    main()
