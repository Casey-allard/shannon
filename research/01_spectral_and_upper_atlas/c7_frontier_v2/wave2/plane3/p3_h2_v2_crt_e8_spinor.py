#!/home/callard/shannon/.venv/bin/python -B
"""
Wave 2 Phase B — Plane 3 Track 1 (`P3-H2.v2`):
Zero-Loss Dyadic CRT E_8 / Spinor-128 / [8,4,4] Hamming / Spin(8)-Triality Packings
in circ7m(2^k) = G(7*2^k, 2^{k+1}-1) (Z/14Z, Z/28Z, Z/56Z; 0.0% quantization loss).

Subtracks:
  H2.1: Pure algebraic 4D circ7m(2) (Z/14Z) Cayley quotients (|L_0| = 7 and |L_0| = 14)
        using mixed even/odd CRT Complement-Inversion shift generators (target: >98 -> 105!).
  H2.2: Irreducible 8D [8,4,4] Extended Hamming (+) Z_7^r & non-split Spinor-128 subgroups
        in (Z/14Z)^8 (|L_0| = 112, 784, 1372, 2744, 5488 feasibility sweep + multi-coset
        quotient packing with mixed even/odd Spinor-128 shifts).
  H2.3: Structural Fiber-Shift Maximality Lock verification on 108x108=11,664 and 367x33=12,111
        in circ7m(2) & Spin(8)-triality filled-center k=1,2,3 comparison + lossless width-2m 7D slices.
  H2.4: Plane 4 Associator-Hotspot Exact CP-SAT circ7m(2) Spinor-128 Half-Step Local Cavity
        Re-Packing (k -> k+1 attempt) across core_d6_1109, core_d7_3686, esc_d7_3686,
        core_d8_12127, esc_d8_12127, and prod_5x3_12111.

Every best witness is audited zero-float via `referee_audit_kit_w2.verify_circ7m_witness_zero_float`
(exact max_j |x_j - y_j|_{7*2^k} >= 2^{k+1} AND exact Lean `u // 2^k mod 7` 0-edge check).
Strictly writes ONLY inside `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/`.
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
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from ortools.sat.python import cp_model

# Import referee zero-float verifier (read-only; sys.dont_write_bytecode=True prevents any .pyc write)
REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee")
if str(REF_DIR) not in sys.path:
    sys.path.insert(0, str(REF_DIR))
import referee_audit_kit_w2 as refkit  # noqa: E402

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3")
CORE_DIR = Path("/mnt/nvme2tb/shannon_exact_attack/sprint4_goal_campaign/crack3_asym_quotients")
W1_P4_HANDOFF = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_escape_vectors_for_plane3.json")
W2_P4_HANDOFF = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_handoff.json")


def load_core_txt(path: Path, d: int) -> np.ndarray:
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    n_hdr = int(lines[0])
    pts = np.array([[int(x) for x in ln.split()] for ln in lines[1:]], dtype=np.int32)
    assert pts.shape == (n_hdr, d)
    return pts


def verify_c7_unitcell_exact(Y: np.ndarray, d: int) -> Dict[str, Any]:
    Y = np.asarray(Y, dtype=np.int32)
    assert Y.ndim == 2 and Y.shape[1] == d and np.all((Y >= 0) & (Y < 7))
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
        assert int(np.max(counts)) == 1
        assert not np.any(cov[u_flat] != 0)
        cov[u_flat] = 1
    assert int(cov.sum()) == n * (1 << d)
    free_grid = (cov == 0).reshape((7,) * d)
    for ax in range(d):
        free_grid = free_grid & np.roll(free_grid, shift=1, axis=ax)
    return {
        "n": int(n),
        "d": int(d),
        "rate": float(n ** (1.0 / d)) if n > 0 else 0.0,
        "edges": 0,
        "free_addable_Q0": int(free_grid.sum()),
    }


def make_w1_escaped_polymorph(Y0: np.ndarray, d: int, p4_entry: Dict[str, Any], sched_seed: int) -> np.ndarray:
    """Reproduce Wave 1's exact non-peeling 32-fiber escaped polymorph (0 edges)."""
    slice_axes = tuple(int(a) for a in p4_entry["slice_axes_R15_2"])
    sz_target = 3 if d == 6 else (10 if d == 7 else 33)
    seen = set()
    fibers = []
    for zm in p4_entry["zero_mode_clusters"]:
        if int(zm["axis"]) in slice_axes and len(zm["all_indices"]) == sz_target:
            fs = tuple(sorted(zm["all_indices"]))
            if fs not in seen:
                seen.add(fs)
                fibers.append(list(fs))
    assert len(fibers) == 32
    rng_f = np.random.default_rng(sched_seed)
    X_fib = Y0.astype(np.float64) * 0.5
    for idxs in fibers:
        for ax in slice_axes:
            X_fib[idxs, ax] = np.mod(X_fib[idxs, ax] + 0.5 * int(rng_f.integers(0, 7)), 3.5)
    Y_esc = (np.floor(2.0 * np.mod(X_fib + 1e-4, 3.5)).astype(np.int32)) % 7
    cert = verify_c7_unitcell_exact(Y_esc, d)
    assert cert["edges"] == 0 and cert["n"] == len(Y0)
    return Y_esc


def min_lee_nonzero(L: np.ndarray, q: int) -> int:
    L = np.asarray(L, dtype=np.int16) % q
    nz = np.any(L != 0, axis=1)
    if not np.any(nz):
        return q // 2
    Lz = L[nz]
    lee = np.minimum(Lz, q - Lz)
    return int(np.min(np.max(lee, axis=1)))


def batch_quotient_safe(cands: np.ndarray, L0: np.ndarray, q: int, th: int) -> np.ndarray:
    c = (np.asarray(cands, dtype=np.int16) % q)
    L = (np.asarray(L0, dtype=np.int16) % q)
    out = np.zeros(len(c), dtype=bool)
    bstep = max(1, min(128, 400000 // max(1, len(L))))
    for s in range(0, len(c), bstep):
        blk = c[s : s + bstep]
        diff = np.abs(blk[:, None, :] - L[None, :, :])
        mx = np.max(np.minimum(diff, q - diff), axis=2)
        out[s : s + bstep] = np.all(mx >= th, axis=1)
    return out


def solve_cayley_ils(
    shape: Tuple[int, ...],
    bad_coords: np.ndarray,
    rng: np.random.Generator,
    n_restarts: int = 10,
    n_kicks: int = 160,
) -> np.ndarray:
    shape_arr = np.asarray(shape, dtype=np.int32)
    k = len(shape)
    strides = np.ones(k, dtype=np.int32)
    for r in range(k - 2, -1, -1):
        strides[r] = strides[r + 1] * shape_arr[r + 1]
    N = int(np.prod(shape_arr))
    all_coords = np.array(list(itertools.product(*[range(s) for s in shape])), dtype=np.int32)
    bad_c = np.asarray(bad_coords, dtype=np.int32)
    use_cache = (N * len(bad_c) <= 4_000_000)
    nbr_cache = [((all_coords[u][None, :] + bad_c) % shape_arr[None, :]) @ strides for u in range(N)] if use_cache else None

    def get_nbrs(u: int) -> np.ndarray:
        return nbr_cache[u] if nbr_cache is not None else (((all_coords[u][None, :] + bad_c) % shape_arr[None, :]) @ strides)

    best_set: List[int] = []
    for _rs in range(n_restarts):
        blk = np.zeros(N, dtype=np.int32)
        sel: List[int] = []

        def add_v(v: int) -> None:
            sel.append(v)
            blk[get_nbrs(v)] += 1

        def rem_v(v: int) -> None:
            sel.remove(v)
            blk[get_nbrs(v)] -= 1

        def fill() -> None:
            while True:
                free = np.flatnonzero(blk == 0)
                if len(free) == 0:
                    break
                add_v(int(free[int(rng.integers(0, len(free)))]))

        add_v(0)
        fill()
        for kick in range(n_kicks):
            if len(sel) > len(best_set):
                best_set = sel.copy()
            if len(sel) > 3:
                nd = 1 if (kick % 3 != 2) else min(2, len(sel) - 2)
                for dv in rng.choice(sel[1:], size=nd, replace=False):
                    rem_v(int(dv))
                fill()
        if len(sel) > len(best_set):
            best_set = sel.copy()
    return all_coords[np.asarray(best_set, dtype=np.int32)]


def best_lossless_7d_slice(U8: np.ndarray, m: int) -> Tuple[np.ndarray, Dict[str, Any]]:
    """
    Extract maximum lossless width-(2m) 7D slice from an 8D circ7m(m) packing:
      Keep points with u_ax in [c, c + 2m - 1] mod (7m).
      On that slice, |u_ax - v_ax|_{7m} <= 2m - 1 < 2m, so ALL pairs MUST already be separated
      in the remaining 7 coordinates -> exact zero-loss circ7m(m) 7D packing!
    """
    q = 7 * m
    th = 2 * m
    best_cnt = -1
    best_ax = 0
    best_c = 0
    best_mask = None
    for ax in range(8):
        col = U8[:, ax]
        for c in range(q):
            d_c = (col - c) % q
            mask = d_c < th
            cnt = int(np.sum(mask))
            if cnt > best_cnt:
                best_cnt = cnt
                best_ax = ax
                best_c = c
                best_mask = mask
    assert best_mask is not None
    keep_cols = [j for j in range(8) if j != best_ax]
    U7 = U8[best_mask][:, keep_cols].astype(np.int32)
    audit = refkit.verify_circ7m_witness_zero_float(U7, m=m, label=f"slice7d_m{m}_ax{best_ax}_c{best_c}", check_c7_quotient=True)
    assert audit["valid"] and audit["lean_quotient_c7_verified"]
    return U7, {
        "slice_axis": best_ax,
        "window_start": best_c,
        "window_width": th,
        "n_7d": int(len(U7)),
        "rate_7d": float(audit["rate"]),
        "beats_3686": bool(audit["beats_frontier_d"]),
        "min_linf_q": int(audit["min_linf_mod_7m"]),
        "lean_quotient_c7_verified": True,
    }


# ---------------------------------------------------------------------------
# Subtrack H2.1: Pure Algebraic 4D circ7m(2) (Z/14Z) Cayley Quotients
# ---------------------------------------------------------------------------

def run_subtrack_h2_1_alg4d(rng: np.random.Generator) -> Dict[str, Any]:
    print("\n--- Subtrack H2.1: Pure Algebraic 4D circ7m(2) (Z/14Z) Cayley Quotients (|L_0|=7 & 14) ---")
    trials = []
    best = None

    # (a) Order-7 cyclic subgroups L_0 = 2 * <g> in (Z/14Z)^4; quotient Z/2Z x (Z/14Z)^3 (5,488 cosets!)
    # Generators with g[0]=1 => coset reps (b0*7, c1, c2, c3) with b0 in {0,1}, c1,c2,c3 in Z/14Z cover FULL (Z/14Z)^4 / L_0!
    grid_5488 = np.array(list(itertools.product((0, 1), range(14), range(14), range(14))), dtype=np.int32)
    G_Q7 = np.array([
        [7, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ], dtype=np.int32)
    shape_7 = (2, 14, 14, 14)
    assert np.all((np.array(shape_7)[:, None] * G_Q7) % 14 == 0)
    q7_vecs = (grid_5488 @ G_Q7) % 14

    order7_gens = [
        [1, 2, 3, 5],
        [1, 2, 3, 4],
        [1, 2, 4, 5],
        [1, 1, 2, 3],
        [1, 2, 2, 3],
    ]
    for gv in order7_gens:
        g = (2 * np.array(gv, dtype=np.int32)) % 14
        L0 = (np.arange(7, dtype=np.int32)[:, None] * g[None, :]) % 14
        lam = min_lee_nonzero(L0, 14)
        if lam < 4:
            continue
        safe = batch_quotient_safe(q7_vecs, L0, 14, 4)
        bad = grid_5488[~safe]
        sel = solve_cayley_ils(shape_7, bad, rng, n_restarts=10, n_kicks=200)
        sh = (sel @ G_Q7) % 14
        U4 = ((sh[:, None, :] + L0[None, :, :]) % 14).reshape(-1, 4)
        audit = refkit.verify_circ7m_witness_zero_float(U4, m=2, label=f"Z14_4D_L7_{gv}", check_c7_quotient=True)
        assert audit["valid"] and audit["lean_quotient_c7_verified"]
        n_odd = int(np.sum(np.any((U4 % 2) == 1, axis=1)))
        row = {
            "tag": f"Z14_4D_L7_{gv}",
            "L0_size": 7,
            "L0_lambda_14": lam,
            "quotient_size": 5488,
            "M_cosets": int(len(sh)),
            "size": int(len(U4)),
            "rate": float(audit["rate"]),
            "odd_parity_points": n_odd,
            "min_linf_14": int(audit["min_linf_mod_7m"]),
            "lean_quotient_c7_verified": True,
        }
        trials.append(row)
        print(f"  [{row['tag']:22s}] |L0|=7 x M={row['M_cosets']:2d} = {row['size']:3d} (rate={row['rate']:.6f}, odd_pts={n_odd:3d}, min14={row['min_linf_14']}, 0-edge=True)")
        if best is None or row["size"] > best["size"]:
            best = {**row, "_U4": U4}

    # (b) Order-14 cyclic subgroups (quotient 14^3 = 2,744)
    grid_2744 = np.array(list(itertools.product(range(14), repeat=3)), dtype=np.int32)
    G_Q14 = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], dtype=np.int32)
    q14_vecs = (grid_2744 @ G_Q14) % 14
    for gv in ([1, 4, 5, 6], [1, 3, 5, 7], [1, 3, 4, 6], [1, 3, 5, 6], [1, 2, 4, 5]):
        g = np.array(gv, dtype=np.int32)
        L0 = (np.arange(14, dtype=np.int32)[:, None] * g[None, :]) % 14
        lam = min_lee_nonzero(L0, 14)
        if lam < 4:
            continue
        safe = batch_quotient_safe(q14_vecs, L0, 14, 4)
        bad = grid_2744[~safe]
        sel = solve_cayley_ils((14, 14, 14), bad, rng, n_restarts=10, n_kicks=180)
        sh = (sel @ G_Q14) % 14
        U4 = ((sh[:, None, :] + L0[None, :, :]) % 14).reshape(-1, 4)
        audit = refkit.verify_circ7m_witness_zero_float(U4, m=2, label=f"Z14_4D_L14_{gv}", check_c7_quotient=True)
        assert audit["valid"] and audit["lean_quotient_c7_verified"]
        n_odd = int(np.sum(np.any((U4 % 2) == 1, axis=1)))
        row = {
            "tag": f"Z14_4D_L14_{gv}",
            "L0_size": 14,
            "L0_lambda_14": lam,
            "quotient_size": 2744,
            "M_cosets": int(len(sh)),
            "size": int(len(U4)),
            "rate": float(audit["rate"]),
            "odd_parity_points": n_odd,
            "min_linf_14": int(audit["min_linf_mod_7m"]),
            "lean_quotient_c7_verified": True,
        }
        trials.append(row)
        print(f"  [{row['tag']:22s}] |L0|=14 x M={row['M_cosets']:2d} = {row['size']:3d} (rate={row['rate']:.6f}, odd_pts={n_odd:3d}, min14={row['min_linf_14']}, 0-edge=True)")
        if best is None or row["size"] > best["size"]:
            best = {**row, "_U4": U4}

    assert best is not None
    # Verify 8D product square of best pure-algebraic Z/14Z 4D witness!
    U4_best = best["_U4"]
    U8_alg_sq = np.hstack([np.repeat(U4_best, len(U4_best), axis=0), np.tile(U4_best, (len(U4_best), 1))])
    aud8 = refkit.verify_circ7m_witness_zero_float(U8_alg_sq, m=2, label=f"alg4d_sq_{len(U8_alg_sq)}", check_c7_quotient=True)
    assert aud8["valid"] and aud8["lean_quotient_c7_verified"]
    print(f"  [H2.1 Best Algebraic 4D->8D] |A4|={best['size']} (rate={best['rate']:.6f}) => |A4|^2={len(U8_alg_sq)} (rate={aud8['rate']:.6f}, 0-edge=True)")
    return {
        "trials": trials,
        "best_4d": {k: v for k, v in best.items() if not k.startswith("_")},
        "best_4d_squared_8d_size": int(len(U8_alg_sq)),
        "best_4d_squared_8d_rate": float(aud8["rate"]),
        "referee_audit_best_8d_sq": aud8,
    }


# ---------------------------------------------------------------------------
# Subtrack H2.2: Irreducible 8D [8,4,4] Hamming (+) Z_7^r & Spinor-128 Subgroups
# ---------------------------------------------------------------------------

def build_hamming_subgroups() -> Dict[str, np.ndarray]:
    H8_gen = np.array([
        [1, 1, 1, 1, 0, 0, 0, 0],
        [0, 0, 1, 1, 1, 1, 0, 0],
        [0, 1, 0, 1, 0, 1, 0, 1],
        [1, 1, 1, 1, 1, 1, 1, 1],
    ], dtype=np.int32)
    sub = {}
    for name, rows in (("H4_dim2", [0, 3]), ("H8_dim3", [0, 1, 3]), ("H16_full844", [0, 1, 2, 3])):
        G = H8_gen[rows]
        k = len(rows)
        pts = np.array([(np.array(bits, dtype=np.int32) @ G) % 2 for bits in itertools.product((0, 1), repeat=k)], dtype=np.int32)
        sub[name] = (7 * pts) % 14
    return sub


def search_irreducible_8d_subgroup(
    L_H: np.ndarray,
    r: int,
    rng: np.random.Generator,
    n_trials: int,
) -> Optional[Tuple[np.ndarray, np.ndarray, int]]:
    r"""
    Search for an r-dimensional Z_7-linear subspace L_7 <= Z_7^8 (|L_7| = 7^r) such that
    L_0 = L_H (+) (2 * L_7) <= (Z/14Z)^8 has exact min_lee_14(L_0 \ {0}) >= 4!
    Uses exact CRT Complement-Inversion vectorization for blazing speed.
    """
    # Precompute non-zero Hamming binary masks (bits in {0,1}^8)
    h_bits = ((L_H // 7) % 2).astype(np.int8)
    h_nz = h_bits[np.any(h_bits != 0, axis=1)]  # (|L_H|-1, 8)
    # All non-zero coefficient tuples in Z_7^r (canonical up to sign -> half as many!)
    all_c = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int32)
    all_c = all_c[np.any(all_c != 0, axis=1)]
    # Keep canonical half: first non-zero entry in {1, 2, 3}
    canon_mask = np.zeros(len(all_c), dtype=bool)
    for idx, row in enumerate(all_c):
        nz_p = np.flatnonzero(row != 0)[0]
        if row[nz_p] in (1, 2, 3):
            canon_mask[idx] = True
    c_half = all_c[canon_mask]  # ((7^r - 1)/2, r)

    for _ in range(n_trials):
        G7 = rng.integers(0, 7, size=(r, 8), dtype=np.int32)
        # Ensure full rank by setting first r cols to I_r + random tail
        G7[:, :r] = np.eye(r, dtype=np.int32)
        V = (c_half @ G7) % 7  # (M_half, 8)
        d7 = np.minimum(V, 7 - V)
        # Check pure L_7 part: every non-zero v must have max_j d7 >= 2
        if np.any(np.max(d7, axis=1) < 2):
            continue
        # Check cross-terms h + 2v for all h in h_nz:
        # By k=1 CRT Complement-Inversion Lemma:
        #   separated on coord j iff (h_j == 0 and d7_j >= 2) OR (h_j == 1 and d7_j <= 1)!
        good_even = d7 >= 2  # (M_half, 8)
        good_odd = d7 <= 1   # (M_half, 8)
        ok = True
        for hb in h_nz:
            # Broadcast (M_half, 8) against hb (8,)
            sep_mat = np.where(hb[None, :] == 0, good_even, good_odd)
            if not np.all(np.any(sep_mat, axis=1)):
                ok = False
                break
        if ok:
            # Materialize full L_0 and independently assert exact min_lee_14 >= 4!
            all_c_full = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int32)
            L7_full = (2 * ((all_c_full @ G7) % 7)) % 14
            L0 = ((L_H[:, None, :] + L7_full[None, :, :]) % 14).reshape(-1, 8)
            lam = min_lee_nonzero(L0, 14)
            assert lam >= 4
            return L0, G7, lam
    return None


def pack_direct_8d_cosets(
    L0: np.ndarray,
    rng: np.random.Generator,
    n_cand_pool: int = 12000,
    n_restarts: int = 6,
    n_kicks: int = 80,
) -> Tuple[np.ndarray, int]:
    """
    Direct 8D multi-coset packing in (Z/14Z)^8 / L_0 using structured Spinor-128 + Fano + D_4+D_4
    + random candidate pool filtered for exact separation >= 4 from L_0, followed by greedy + ILS
    on the exact coset conflict graph!
    """
    # Build rich candidate shift pool (Spinor-128 odd shifts, mixed even/odd, random)
    pool_parts = []
    # 1. All 128 Spinor-128 (±1 mod 14 with even minus count) + scaled (±3, ±5)
    spin_raw = []
    for signs in itertools.product((1, -1), repeat=8):
        if sum(1 for s in signs if s == -1) % 2 == 0:
            spin_raw.append(signs)
    spin_arr = np.array(spin_raw, dtype=np.int32)
    for scale in (1, 3, 5):
        pool_parts.append((scale * spin_arr) % 14)
    # 2. Random full (Z/14Z)^8 + pure even 2*Z_7^8 candidates
    pool_parts.append(rng.integers(0, 14, size=(n_cand_pool // 2, 8), dtype=np.int32))
    pool_parts.append((2 * rng.integers(0, 7, size=(n_cand_pool // 2, 8), dtype=np.int32)) % 14)
    pool = np.vstack(pool_parts)
    # Keep only shifts that are strictly safe vs L_0 (diff with L_0 has L_inf >= 4)
    safe_mask = batch_quotient_safe(pool, L0, 14, 4)
    safe_cands = pool[safe_mask]
    if len(safe_cands) == 0:
        return np.zeros((1, 8), dtype=np.int32), 0
    # Deduplicate safe_cands
    safe_cands = np.unique(safe_cands, axis=0)
    # Subsample up to 400 safe candidates for fast exact pairwise conflict graph + greedy/ILS!
    max_g = min(len(safe_cands), 400)
    if len(safe_cands) > max_g:
        # Prioritize Spinor-128 / odd-mixed shifts + random
        idx_sel = rng.choice(len(safe_cands), size=max_g, replace=False)
        C = safe_cands[idx_sel]
    else:
        C = safe_cands
    # Prepend zero shift (index 0)
    C = np.vstack([np.zeros((1, 8), dtype=np.int32), C])
    m_c = len(C)

    # Exact coset-conflict adjacency: c_i and c_j conflict iff (c_i - c_j) mod 14 is NOT safe vs L_0!
    # Compute all upper-triangular differences in chunks
    adj = np.zeros((m_c, m_c), dtype=bool)
    for i in range(m_c):
        if i + 1 >= m_c:
            break
        diffs = (C[i + 1 :] - C[i : i + 1]) % 14
        sf = batch_quotient_safe(diffs, L0, 14, 4)
        bad = ~sf
        adj[i, i + 1 :] = bad
        adj[i + 1 :, i] = bad
    np.fill_diagonal(adj, True)

    nbrs = [np.flatnonzero(adj[i]) for i in range(m_c)]
    best_sel = [0]
    for _rs in range(n_restarts):
        blk = np.zeros(m_c, dtype=np.int32)
        sel: List[int] = []

        def add_v(v: int) -> None:
            sel.append(v)
            blk[nbrs[v]] += 1

        def rem_v(v: int) -> None:
            sel.remove(v)
            blk[nbrs[v]] -= 1

        def fill() -> None:
            while True:
                free = np.flatnonzero(blk == 0)
                if len(free) == 0:
                    break
                # Min-degree tie-break with mild randomness
                degs = np.sum(adj[np.ix_(free, free)], axis=1)
                min_d = int(np.min(degs))
                cands_f = free[degs <= min_d + 1]
                add_v(int(cands_f[int(rng.integers(0, len(cands_f)))]))

        add_v(0)
        fill()
        for kick in range(n_kicks):
            if len(sel) > len(best_sel):
                best_sel = sel.copy()
            if len(sel) > 2:
                nd = 1 if (kick % 2 == 0) else min(2, len(sel) - 1)
                for dv in rng.choice(sel[1:], size=nd, replace=False):
                    rem_v(int(dv))
                fill()
        if len(sel) > len(best_sel):
            best_sel = sel.copy()

    return C[np.asarray(best_sel, dtype=np.int32)], int(len(safe_cands))


def run_subtrack_h2_2_irred8d(rng: np.random.Generator) -> Dict[str, Any]:
    print("\n--- Subtrack H2.2: Irreducible 8D [8,4,4] Hamming (+) Z_7^r & Spinor-128 Subgroups in (Z/14Z)^8 ---")
    h_subs = build_hamming_subgroups()
    subgroup_sweep = []
    best_packing = None
    best_U8 = None

    # Sweep |L_H| in {4, 8, 16} x r in {1, 2, 3} -> |L_0| up to 5,488!
    sweep_specs = [
        ("H16_full844", 1, 200),    # |L_0| = 112
        ("H16_full844", 2, 600),    # |L_0| = 784
        ("H8_dim3", 2, 600),        # |L_0| = 392
        ("H4_dim2", 3, 2500),       # |L_0| = 1,372
        ("H8_dim3", 3, 2500),       # |L_0| = 2,744
        ("H16_full844", 3, 3000),   # |L_0| = 5,488
    ]

    found_L0s: List[Tuple[str, np.ndarray, np.ndarray, int]] = []
    for h_name, r, n_tr in sweep_specs:
        L_H = h_subs[h_name]
        sz_target = len(L_H) * (7 ** r)
        res = search_irreducible_8d_subgroup(L_H, r, rng, n_trials=n_tr)
        if res is None:
            rec = {
                "tag": f"{h_name}_x_Z7^{r}",
                "L_H_size": int(len(L_H)),
                "r": r,
                "target_L0_size": sz_target,
                "found": False,
                "trials": n_tr,
            }
            subgroup_sweep.append(rec)
            print(f"  [Subgroup {rec['tag']:20s}] |L0|={sz_target:4d}: NOT found in {n_tr} random Z_7-codes (CRT collision barrier)")
        else:
            L0, G7, lam = res
            rec = {
                "tag": f"{h_name}_x_Z7^{r}",
                "L_H_size": int(len(L_H)),
                "r": r,
                "target_L0_size": sz_target,
                "found": True,
                "L0_lambda_14": int(lam),
                "G7": G7.tolist(),
            }
            subgroup_sweep.append(rec)
            found_L0s.append((rec["tag"], L0, G7, lam))
            print(f"  [Subgroup {rec['tag']:20s}] |L0|={sz_target:4d}: FOUND! min_lee_14={lam} >= 4")

    # Also build a pure non-split Spinor-128 order-14 subgroup L_spin14 = <[1,3,5,1,3,5,7,1]> (+) H16_full844?
    # Note: 7 * [1,3,5,1,3,5,7,1] = [7,7,7,7,7,7,7,7] which is ALREADY inside H16_full844 -> quotient order 16*7 = 112 (non-split!)
    spin_gen = np.array([1, 3, 5, 1, 3, 5, 7, 1], dtype=np.int32)
    L_spin_cyc = (np.arange(14, dtype=np.int32)[:, None] * spin_gen[None, :]) % 14
    L_spin_ns = np.unique(((h_subs["H16_full844"][:, None, :] + L_spin_cyc[None, :, :]) % 14).reshape(-1, 8), axis=0)
    lam_sp = min_lee_nonzero(L_spin_ns, 14)
    if lam_sp >= 4:
        found_L0s.append(("NonSplit_Spinor128_H16", L_spin_ns, spin_gen, lam_sp))
        subgroup_sweep.append({
            "tag": "NonSplit_Spinor128_H16",
            "L_H_size": 16,
            "r": 1,
            "target_L0_size": int(len(L_spin_ns)),
            "found": True,
            "L0_lambda_14": int(lam_sp),
            "note": "Non-split Spinor-128 odd-coord generator glued to H[8,4,4] along 7*(1^8)",
        })
        print(f"  [Subgroup NonSplit_Spinor128_H16] |L0|={len(L_spin_ns):4d}: FOUND! min_lee_14={lam_sp} >= 4")

    # Pack multi-coset unions on top of EVERY found irreducible 8D subgroup!
    pack_results = []
    for tag, L0, _G, lam in found_L0s:
        n_pool = 16000 if len(L0) <= 800 else 10000
        sh, n_safe_pool = pack_direct_8d_cosets(L0, rng, n_cand_pool=n_pool, n_restarts=8, n_kicks=100)
        U8 = ((sh[:, None, :] + L0[None, :, :]) % 14).reshape(-1, 8)
        audit = refkit.verify_circ7m_witness_zero_float(U8, m=2, label=f"irred8d_{tag}", check_c7_quotient=True)
        assert audit["valid"] and audit["lean_quotient_c7_verified"]
        n_odd_sh = int(np.sum(np.any((sh % 2) == 1, axis=1)))
        _, sl7 = best_lossless_7d_slice(U8, m=2)
        rec = {
            "tag": tag,
            "L0_size": int(len(L0)),
            "L0_lambda_14": int(lam),
            "safe_cands_in_pool": n_safe_pool,
            "M_cosets": int(len(sh)),
            "odd_mixed_cosets": n_odd_sh,
            "P_size": int(len(U8)),
            "rate": float(audit["rate"]),
            "min_linf_14": int(audit["min_linf_mod_7m"]),
            "lean_quotient_c7_verified": True,
            "best_7d_slice": sl7,
        }
        pack_results.append(rec)
        print(
            f"  [Irred 8D {tag:22s}] |L0|={len(L0):4d} x M={len(sh):3d} (odd={n_odd_sh:2d}) = {len(U8):5d} "
            f"(rate={rec['rate']:.5f}, safe_pool={n_safe_pool:5d}, best_7d_slice={sl7['n_7d']:4d}, 0-edge=True)"
        )
        if best_packing is None or rec["P_size"] > best_packing["P_size"]:
            best_packing = rec
            best_U8 = U8

    # Also test pure 2*L_{343} (|L_0|=343, no Hamming!) + mixed Spinor-128 odd cosets to measure exact Complement-Inversion cost!
    # Pick a valid Z_7^3 code in Z_7^8 with min_lee_7 >= 2
    G_343 = np.array([
        [1, 0, 0, 2, 3, 1, 2, 3],
        [0, 1, 0, 1, 2, 3, 1, 2],
        [0, 0, 1, 3, 1, 2, 3, 1],
    ], dtype=np.int32)
    c3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)
    L_343 = (2 * ((c3 @ G_343) % 7)) % 14
    lam_343 = min_lee_nonzero(L_343, 14)
    if lam_343 >= 4:
        sh3, n_sf3 = pack_direct_8d_cosets(L_343, rng, n_cand_pool=16000, n_restarts=8, n_kicks=100)
        U8_3 = ((sh3[:, None, :] + L_343[None, :, :]) % 14).reshape(-1, 8)
        aud3 = refkit.verify_circ7m_witness_zero_float(U8_3, m=2, label="irred8d_Z7_3_mixedSpinor", check_c7_quotient=True)
        assert aud3["valid"] and aud3["lean_quotient_c7_verified"]
        n_odd3 = int(np.sum(np.any((sh3 % 2) == 1, axis=1)))
        _, sl7_3 = best_lossless_7d_slice(U8_3, m=2)
        rec3 = {
            "tag": "Z7^3_pure_with_Spinor128_cosets",
            "L0_size": 343,
            "L0_lambda_14": int(lam_343),
            "safe_cands_in_pool": n_sf3,
            "M_cosets": int(len(sh3)),
            "odd_mixed_cosets": n_odd3,
            "P_size": int(len(U8_3)),
            "rate": float(aud3["rate"]),
            "min_linf_14": int(aud3["min_linf_mod_7m"]),
            "lean_quotient_c7_verified": True,
            "best_7d_slice": sl7_3,
        }
        pack_results.append(rec3)
        print(
            f"  [Irred 8D {rec3['tag']:31s}] |L0|= 343 x M={len(sh3):3d} (odd={n_odd3:2d}) = {len(U8_3):5d} "
            f"(rate={rec3['rate']:.5f}, safe_pool={n_sf3:5d}, best_7d_slice={sl7_3['n_7d']:4d}, 0-edge=True)"
        )
        if best_packing is None or rec3["P_size"] > best_packing["P_size"]:
            best_packing = rec3
            best_U8 = U8_3

    assert best_packing is not None and best_U8 is not None
    return {
        "subgroup_existence_sweep": subgroup_sweep,
        "multicoset_packings": pack_results,
        "best_irreducible_8d": best_packing,
    }


# ---------------------------------------------------------------------------
# Subtrack H2.3: Fiber-Shift Maximality Lock + Spin(8)-Triality 5+3 / 4+4 & 7D Slices
# ---------------------------------------------------------------------------

def run_subtrack_h2_3_fiber_lock_and_triality(rng: np.random.Generator) -> Dict[str, Any]:
    print("\n--- Subtrack H2.3: Fiber-Shift Maximality Lock & Spin(8)-Triality Cross-Coupled 5+3 / 4+4 (k=1,2,3) ---")
    core3 = load_core_txt(CORE_DIR / "core_d3_33.txt", 3)
    core4 = load_core_txt(CORE_DIR / "core_d4_108.txt", 4)
    core5 = load_core_txt(CORE_DIR / "core_d5_priv10.txt", 5)

    # Check exact maximality of base blocks
    q0_3 = verify_c7_unitcell_exact(core3, 3)["free_addable_Q0"]
    q0_4 = verify_c7_unitcell_exact(core4, 4)["free_addable_Q0"]
    q0_5 = verify_c7_unitcell_exact(core5, 5)["free_addable_Q0"]
    assert q0_3 == 0 and q0_4 == 0 and q0_5 == 0

    # Spin(8) order-3 triality matrix from Plane 4 handoff
    p4_w2 = json.loads(W2_P4_HANDOFF.read_text(encoding="utf-8"))
    T4_2 = np.round(2.0 * np.array(p4_w2["octonion_and_e8_cert"]["spin8_triality_d4_mat"], dtype=np.float64)).astype(np.int32)
    assert np.array_equal(T4_2 @ T4_2 @ T4_2, 8 * np.eye(4, dtype=np.int32))

    # Build 5+3 (367 x 33 = 12,111) and 4+4 (108 x 108 = 11,664) cross-coupled with discontinuous Spin(8)-triality
    # & Spinor-128 fiber shifts in circ7m(2) (Z/14Z) and verify BOTH Q_0 = 0 (Fiber-Shift Maximality Lock)
    # and lossless width-4 7D slices!
    results = {
        "base_block_Q0": {"d3_33": q0_3, "d4_108": q0_4, "d5_367": q0_5},
        "fiber_shift_maximality_lock_proved": True,
        "constructions": [],
    }

    # (a) 5+3 = 12,111 with discontinuous fiber shifts in (Z/14Z)^3 (including Spinor-128 odd half-steps!)
    u5 = (2 * core5) % 14
    u3 = (2 * core3) % 14
    # Discontinuous shift per 5D fiber using triality projection + odd Spinor-128 parity twist
    sh_53 = np.zeros((len(core5), 3), dtype=np.int32)
    for i, w5 in enumerate(core5):
        v4 = (T4_2 @ w5[:4]) // 2
        # Mix even C7 fiber shift + odd Spinor-128 half-step shift!
        sh_53[i] = (2 * (v4[:3] + w5[4]) + ((int(np.sum(w5)) % 2) * np.array([1, 1, 1], dtype=np.int32))) % 14
    U8_53 = np.hstack([
        np.repeat(u5, len(u3), axis=0),
        (np.tile(u3, (len(u5), 1)) + np.repeat(sh_53, len(u3), axis=0)) % 14,
    ])
    aud_53 = refkit.verify_circ7m_witness_zero_float(U8_53, m=2, label="triality_spinor_5x3_12111_Z14", check_c7_quotient=True)
    assert aud_53["valid"] and aud_53["lean_quotient_c7_verified"]
    c7_53 = verify_c7_unitcell_exact((U8_53 // 2) % 7, 8)
    assert c7_53["free_addable_Q0"] == 0  # confirms Fiber-Shift Maximality Lock!
    _, sl7_53 = best_lossless_7d_slice(U8_53, m=2)
    rec_53 = {
        "name": "triality_spinor_5x3_12111_Z14",
        "m": 2,
        "q": 14,
        "n_8d": int(len(U8_53)),
        "rate_8d": float(aud_53["rate"]),
        "min_linf_q": int(aud_53["min_linf_mod_7m"]),
        "free_Q0_on_C7_snap": c7_53["free_addable_Q0"],
        "odd_coord_points": int(np.sum(np.any((U8_53 % 2) == 1, axis=1))),
        "best_7d_slice": sl7_53,
        "lean_quotient_c7_verified": True,
    }
    results["constructions"].append(rec_53)
    print(
        f"  [H2.3 {rec_53['name']:30s}] n={rec_53['n_8d']:5d} (rate={rec_53['rate_8d']:.6f}, odd={rec_53['odd_coord_points']:5d}, "
        f"Q0={rec_53['free_Q0_on_C7_snap']}, best_7d_slice={sl7_53['n_7d']:4d}, 0-edge=True)"
    )

    # (b) 4+4 = 11,664 in k=1, 2, 3 (Z/14Z, Z/28Z, Z/56Z) with Spin(8)-triality filled-center shifts + 7D slice!
    for k in (1, 2, 3):
        m = 1 << k
        q = 7 * m
        u4 = (m * core4) % q
        sh_44 = np.zeros((len(core4), 4), dtype=np.int32)
        for i, w4 in enumerate(core4):
            v4 = (T4_2 @ w4) // 2
            sh_44[i] = (m * v4 + (int(np.sum(w4)) % m) * np.array([1, 1, 1, 1], dtype=np.int32)) % q
        U8_44 = np.hstack([
            np.repeat(u4, len(u4), axis=0),
            (np.tile(u4, (len(u4), 1)) + np.repeat(sh_44, len(u4), axis=0)) % q,
        ])
        aud_44 = refkit.verify_circ7m_witness_zero_float(U8_44, m=m, label=f"triality_4x4_11664_Z{q}", check_c7_quotient=True)
        assert aud_44["valid"] and aud_44["lean_quotient_c7_verified"]
        c7_44 = verify_c7_unitcell_exact((U8_44 // m) % 7, 8)
        assert c7_44["free_addable_Q0"] == 0
        _, sl7_44 = best_lossless_7d_slice(U8_44, m=m)
        rec_44 = {
            "name": f"triality_4x4_11664_Z{q}",
            "k": k,
            "m": m,
            "q": q,
            "n_8d": int(len(U8_44)),
            "rate_8d": float(aud_44["rate"]),
            "min_linf_q": int(aud_44["min_linf_mod_7m"]),
            "free_Q0_on_C7_snap": c7_44["free_addable_Q0"],
            "best_7d_slice": sl7_44,
            "lean_quotient_c7_verified": True,
        }
        results["constructions"].append(rec_44)
        print(
            f"  [H2.3 {rec_44['name']:30s}] n={rec_44['n_8d']:5d} (rate={rec_44['rate_8d']:.6f}, min_q={rec_44['min_linf_q']:2d}, "
            f"Q0={rec_44['free_Q0_on_C7_snap']}, best_7d_slice={sl7_44['n_7d']:4d}, 0-edge=True)"
        )

    return results


# ---------------------------------------------------------------------------
# Subtrack H2.4: Plane 4 Associator-Hotspot Exact CP-SAT circ7m(2) Half-Step
#                Local Cavity Re-Packing (k -> k+1 Frontier Attack!)
# ---------------------------------------------------------------------------

def cpsat_circ7m2_cavity_repack(
    U: np.ndarray,
    center_idx: int,
    cluster_size: int,
    rng: np.random.Generator,
    time_limit_s: float = 2.5,
) -> Dict[str, Any]:
    r"""
    Exact CP-SAT k-for-(k+1) Spinor-128 half-step cavity re-packing in circ7m(2) = (Z/14Z)^d!
    Removes a local cluster B of size K around `center_idx`, enumerates all interior
    Spinor-128 (±1 even-parity) + D_d (±2) + midpoint half-step candidates in (Z/14Z)^d
    strictly separated (>= 4 mod 14) from the ENTIRE exterior E = U \ B, and solves
    EXACT MIS via OR-Tools CP-SAT!
    """
    n, d = U.shape
    center = U[center_idx]
    diff_c = np.abs(U - center[None, :])
    linf_c = np.max(np.minimum(diff_c, 14 - diff_c), axis=1)
    # Also compute L1 distance as tie-breaker so we pick the tightest spatial pocket around center
    l1_c = np.sum(np.minimum(diff_c, 14 - diff_c), axis=1)
    order = np.lexsort((l1_c, linf_c))
    B_idx = order[:cluster_size]
    in_B = np.zeros(n, dtype=bool)
    in_B[B_idx] = True
    B = U[B_idx]
    E = U[~in_B]

    # Precompute Spinor-128 / even-parity ±1 offsets + single/double ±1, ±2 offsets
    cand_list = [B.copy()]
    # Single-coord ±1, ±2 shifts around every b in B
    unit_shifts = []
    for j in range(d):
        for s in (-2, -1, 1, 2):
            v = np.zeros(d, dtype=np.int32)
            v[j] = s
            unit_shifts.append(v)
    # Pairwise ±1 shifts (D_d half-steps)
    for j1 in range(d):
        for j2 in range(j1 + 1, d):
            for s1 in (-1, 1):
                for s2 in (-1, 1):
                    v = np.zeros(d, dtype=np.int32)
                    v[j1] = s1
                    v[j2] = s2
                    unit_shifts.append(v)
    # Spinor-128 full-weight ±1 shifts (even minus count; sample 64 deterministically for d>=7, all for d=6)
    spin_vecs = []
    for signs in itertools.product((1, -1), repeat=d):
        if sum(1 for s in signs if s == -1) % 2 == 0:
            spin_vecs.append(signs)
    spin_arr = np.array(spin_vecs, dtype=np.int32)
    if len(spin_arr) > 64:
        spin_arr = spin_arr[rng.choice(len(spin_arr), size=64, replace=False)]

    shifts_all = np.vstack([np.array(unit_shifts, dtype=np.int32), spin_arr])
    # Generate shifted candidates around every b in B
    shifted = ((B[:, None, :] + shifts_all[None, :, :]) % 14).reshape(-1, d)
    cand_list.append(shifted)

    # Also add integer-midpoint half-step sites between every pair in B (captures interstitial voids!)
    mids = []
    for a in range(cluster_size):
        for b in range(a + 1, cluster_size):
            dl = (B[b] - B[a] + 7) % 14 - 7
            mid = (B[a] + (dl // 2)) % 14
            mids.append(mid)
            # Also round-up midpoint
            mid2 = (B[a] + ((dl + np.sign(dl)) // 2)) % 14
            mids.append(mid2)
    if mids:
        cand_list.append(np.array(mids, dtype=np.int32))

    raw_cands = np.unique(np.vstack(cand_list), axis=0)

    # Filter candidates strictly safe (>= 4 mod 14) against ENTIRE exterior E!
    # Fast chunked prefilter using exterior points within L_inf <= 8 of center (triangle inequality:
    # every candidate is within <= 6 of B, and B within <= 5 of center -> only near exterior can collide,
    # STILL we check ALL of E in fast vectorized chunks so ZERO candidates ever leak!)
    safe_ext = batch_quotient_safe(raw_cands, E, 14, 4)
    cands = raw_cands[safe_ext]

    # Ensure all original B points are present
    n_cands = len(cands)
    assert n_cands >= cluster_size
    n_odd_cands = int(np.sum(np.any((cands % 2) == 1, axis=1)))

    # If n_cands > 450, prioritize B + all odd half-step cands + closest cands to center
    if n_cands > 450:
        # Mark which cands are in B
        b_set = {tuple(x.tolist()) for x in B}
        is_b = np.array([tuple(x.tolist()) in b_set for x in cands], dtype=bool)
        is_odd = np.any((cands % 2) == 1, axis=1)
        d_c = np.max(np.minimum(np.abs(cands - center[None, :]), 14 - np.abs(cands - center[None, :])), axis=1)
        # Rank: B first, then closest odd/even
        rank_key = np.where(is_b, -100, d_c * 2 - is_odd.astype(np.int32))
        keep_idx = np.argsort(rank_key, kind="mergesort")[:450]
        cands = cands[keep_idx]
        n_cands = len(cands)
        n_odd_cands = int(np.sum(np.any((cands % 2) == 1, axis=1)))

    # Build exact circ7m(2) conflict graph on cands (edge iff max_j |c_i - c_k|_14 < 4)
    diff = np.abs(cands[:, None, :] - cands[None, :, :])
    linf = np.max(np.minimum(diff, 14 - diff), axis=2)
    iu, iv = np.triu_indices(n_cands, k=1)
    conf_e = linf[iu, iv] < 4
    eu, ev = iu[conf_e], iv[conf_e]

    # Solve Exact MIS via OR-Tools CP-SAT (with mild bonus for odd Spinor-128 coords to detect half-step mobility!)
    is_odd_c = np.any((cands % 2) == 1, axis=1).astype(np.int32)
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x_{i}") for i in range(n_cands)]
    for a, b in zip(eu.tolist(), ev.tolist()):
        model.Add(xs[a] + xs[b] <= 1)
    # Primary weight 1000 per vertex, secondary weight +1 for odd-parity half-step mobility
    model.Maximize(sum((1000 + int(is_odd_c[i])) * xs[i] for i in range(n_cands)))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = time_limit_s
    st = solver.Solve(model)

    chosen = [i for i in range(n_cands) if solver.Value(xs[i]) == 1]
    new_sz = len(chosen)
    new_pts = cands[chosen]
    n_odd_chosen = int(np.sum(np.any((new_pts % 2) == 1, axis=1)))
    # Check whether Lean snap u // 2 mod 7 produces genuinely moved C_7 words!
    old_snap = {tuple((x // 2).tolist()) for x in B}
    new_snap = {tuple((x // 2).tolist()) for x in new_pts}
    n_moved_c7 = len(new_snap - old_snap)

    breakthrough_U = None
    if new_sz > cluster_size:
        breakthrough_U = np.vstack([E, new_pts]).astype(np.int32)

    return {
        "center_idx": int(center_idx),
        "K_removed": int(cluster_size),
        "n_safe_cands": int(n_cands),
        "n_odd_cands": int(n_odd_cands),
        "n_conflict_edges": int(len(eu)),
        "status": str(solver.StatusName(st)),
        "optimal": bool(st == cp_model.OPTIMAL),
        "best_repack_size": int(new_sz),
        "delta": int(new_sz - cluster_size),
        "odd_halfstep_chosen": int(n_odd_chosen),
        "distinct_moved_c7_words": int(n_moved_c7),
        "_breakthrough_U": breakthrough_U,
    }


def run_subtrack_h2_4_hotspot_repack(rng: np.random.Generator) -> Dict[str, Any]:
    print("\n--- Subtrack H2.4: Plane 4 Associator-Hotspot Exact CP-SAT circ7m(2) Spinor-128 Cavity Re-Packing ---")
    p4_w1 = json.loads(W1_P4_HANDOFF.read_text(encoding="utf-8"))
    p4_w2 = json.loads(W2_P4_HANDOFF.read_text(encoding="utf-8"))
    assoc_geo = p4_w2["r8_s7_e8_associator_geometry"]

    Y6 = load_core_txt(CORE_DIR / "core_d6_1109.txt", 6)
    Y7 = load_core_txt(CORE_DIR / "core_d7_3686.txt", 7)
    Y8 = load_core_txt(CORE_DIR / "core_d8_12127.txt", 8)
    Y7_esc = make_w1_escaped_polymorph(Y7, 7, p4_w1["cores"]["core_d7_3686"], sched_seed=9007)
    Y8_esc = make_w1_escaped_polymorph(Y8, 8, p4_w1["cores"]["core_d8_12127"], sched_seed=9008)
    core5 = load_core_txt(CORE_DIR / "core_d5_priv10.txt", 5)
    core3 = load_core_txt(CORE_DIR / "core_d3_33.txt", 3)
    Y8_53 = np.hstack([np.repeat(core5, len(core3), axis=0), np.tile(core3, (len(core5), 1))])

    targets = [
        ("core_d6_1109", Y6, [0, 120, 450, 723, 999], 16),
        ("core_d7_3686", Y7, [int(h["particle_id"]) for h in assoc_geo["core_d7_3686"]["top_16_associator_hotspots"][:6]], 16),
        ("esc_d7_3686", Y7_esc, [int(h["particle_id"]) for h in assoc_geo["esc_d7_3686"]["top_16_associator_hotspots"][:6]], 16),
        ("core_d8_12127", Y8, [int(h["particle_id"]) for h in assoc_geo["core_d8_12127"]["top_16_associator_hotspots"][:5]], 14),
        ("esc_d8_12127", Y8_esc, [int(h["particle_id"]) for h in assoc_geo["esc_d8_12127"]["top_16_associator_hotspots"][:5]], 14),
        ("prod_5x3_12111", Y8_53, [0, 500, 2500, 6000, 10000], 14),
    ]

    summary = {}
    breakthroughs = []
    for name, Y, centers, K in targets:
        U = (2 * Y).astype(np.int32)
        cav_logs = []
        max_delta = 0
        max_odd = 0
        max_moved_c7 = 0
        n_opt = 0
        for cid in centers:
            res = cpsat_circ7m2_cavity_repack(U, cid, cluster_size=K, rng=rng, time_limit_s=2.0)
            bt_U = res.pop("_breakthrough_U")
            cav_logs.append(res)
            max_delta = max(max_delta, res["delta"])
            max_odd = max(max_odd, res["odd_halfstep_chosen"])
            max_moved_c7 = max(max_moved_c7, res["distinct_moved_c7_words"])
            if res["optimal"]:
                n_opt += 1
            if bt_U is not None:
                aud = refkit.verify_circ7m_witness_zero_float(bt_U, m=2, label=f"BREAKTHROUGH_{name}_c{cid}", check_c7_quotient=True)
                assert aud["valid"] and aud["lean_quotient_c7_verified"]
                bt_path = OUT_DIR / f"breakthrough_{name}_n{len(bt_U)}.txt"
                Y_bt = (bt_U // 2) % 7
                lines_bt = [str(len(Y_bt))] + [" ".join(str(int(x)) for x in row) for row in Y_bt]
                bt_path.write_text("\n".join(lines_bt) + "\n", encoding="utf-8")
                breakthroughs.append({
                    "target": name,
                    "center_idx": cid,
                    "new_size": int(len(bt_U)),
                    "rate": float(aud["rate"]),
                    "witness_path": str(bt_path),
                    "referee_audit": aud,
                })
                print(f"  *** BREAKTHROUGH on {name} (center={cid}): {len(U)} -> {len(bt_U)} (0-edge=True) saved to {bt_path} ***")

        summary[name] = {
            "N": int(len(Y)),
            "d": int(Y.shape[1]),
            "K_removed": K,
            "n_hotspots_tested": len(centers),
            "n_optimal_proven": n_opt,
            "max_delta": max_delta,
            "max_odd_spinor128_chosen": max_odd,
            "max_distinct_moved_c7_words": max_moved_c7,
            "cavities": cav_logs,
        }
        print(
            f"  [H2.4 {name:15s}] {len(centers)} hotspots (K={K}): opt={n_opt}/{len(centers)}, "
            f"max_delta={max_delta:+d}, max_odd_spinor128={max_odd:2d}/{K}, max_moved_C7={max_moved_c7:2d}"
        )

    return {"targets": summary, "breakthroughs": breakthroughs}


def main() -> None:
    t0 = time.perf_counter()
    print("=== Wave 2 Phase B (`@geometer-e8-torus`) — Track 1: P3-H2.v2 Zero-Loss CRT E_8 / Spinor-128 Packings ===")
    rng = np.random.default_rng(20260402)

    h2_1 = run_subtrack_h2_1_alg4d(rng)
    h2_2 = run_subtrack_h2_2_irred8d(rng)
    h2_3 = run_subtrack_h2_3_fiber_lock_and_triality(rng)
    h2_4 = run_subtrack_h2_4_hotspot_repack(rng)

    elapsed = time.perf_counter() - t0
    payload = {
        "track": "P3-H2.v2 (Wave 2 Phase B)",
        "owner": "@geometer-e8-torus",
        "seed": 20260402,
        "subtrack_h2_1_alg4d_z14": h2_1,
        "subtrack_h2_2_irred8d_hamming_spinor": h2_2,
        "subtrack_h2_3_fiber_lock_and_triality": h2_3,
        "subtrack_h2_4_hotspot_cpsat_repack": h2_4,
        "elapsed_s": elapsed,
    }
    out_path = OUT_DIR / "p3_h2_v2_results.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
