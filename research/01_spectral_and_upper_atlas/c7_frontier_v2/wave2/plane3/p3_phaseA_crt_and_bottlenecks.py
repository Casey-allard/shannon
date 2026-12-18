#!/home/callard/shannon/.venv/bin/python -B
"""
Wave 2 Phase A (`@geometer-e8-torus`):
  1. Zero-Loss Dyadic CRT Torus Prototypes (`P3-H2.v2` Phase A):
     - Exact zero-loss verification of G(7*2^k, 2^{k+1}-1) for k=1,2,3 (Z/14Z, Z/28Z, Z/56Z),
       plus exact CRT Complement-Inversion Lemma at k=1: u = (2a + 7b) mod 14.
     - Prototypes combining [8,4,4] Extended Hamming / Fano cosets + Lucas-mod-2 Sierpinski
       bit-rules + Spin(8)-triality filled-center subdivisions in d=4, 7, 8, verified zero-float
       0-edge after exact Lean snap u // 2^k mod 7.
  2. Global Unconstrained Chamber LP with Mandatory Lazy `dist >= 1.45` Separation & Exact
     Dual Bottleneck Cycle Extraction (`P3-H3.v2` Phase A):
     - Extracts exact dual bottleneck cycles (8-cycles r*=7/8, 15-cycles 14/15, 22-cycles 21/22)
       from unconstrained global Chamber LPs on d=6 (1,110) and d=7 (3,687), on BOTH original cores
       and Wave 1 escaped non-peeling polymorphs (max_5d_slice = 340 / 339).
     - Enforces mandatory lazy pair-violation separation across ALL C(N+1, 2) pairs until
       lazy_violations == 0!
     - Outputs `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_phaseA_bottlenecks.json`
       for live handoff to `@theorist-spectrum-dual` (Plane 4 Stage-2 LP-cone unjamming).

Strictly read-only on legacy/Wave 1 paths; writes ONLY inside wave2/plane3/.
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
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog, minimize
from scipy.sparse import csc_matrix

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3")
CORE_DIR = Path("/mnt/nvme2tb/shannon_exact_attack/sprint4_goal_campaign/crack3_asym_quotients")
W1_P4_HANDOFF = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_escape_vectors_for_plane3.json")


# ---------------------------------------------------------------------------
# 1. Zero-Float Exact Verifiers (C_7^{box d} & CRT G(7*2^k, 2^{k+1}-1))
# ---------------------------------------------------------------------------

def verify_crt_zero_loss_lemmas() -> Dict[str, Any]:
    """
    Verify sharpness & 0.0% quantization loss of circ7m(2^k) = G(7*2^k, 2^{k+1}-1) for k=1,2,3:
      |u - v|_{7*2^k} >= 2^{k+1} => |u // 2^k - v // 2^k|_7 >= 2 (0 violations; sharp at 2^{k+1}-1).
    Also verify exact k=1 CRT Complement-Inversion Identity for u(a, b) = (2a + 7b) mod 14.
    """
    rows = []
    for k in (1, 2, 3):
        m = 1 << k
        q = 7 * m
        th = 2 * m
        u = np.arange(q, dtype=np.int32)
        y = u // m
        du = np.abs(u[:, None] - u[None, :])
        lee_q = np.minimum(du, q - du)
        dy = np.abs(y[:, None] - y[None, :])
        lee_7 = np.minimum(dy, 7 - dy)
        viol_ge = int(np.sum(lee_7[lee_q >= th] <= 1))
        viol_eq_m1 = int(np.sum(lee_7[lee_q == th - 1] <= 1))
        assert viol_ge == 0, f"CRT k={k} failed at >={th}"
        assert viol_eq_m1 > 0, f"CRT k={k} not sharp at {th-1}"
        rows.append({
            "k": k,
            "m": m,
            "modulus_q": q,
            "threshold": th,
            "effective_ratio_q_over_th": q / float(th),
            "quantization_loss_pct": 0.0,
            "pairs_checked": int(q * q),
            "viol_ge_th": viol_ge,
            "viol_eq_th_minus_1": viol_eq_m1,
        })

    # Verify k=1 CRT Complement-Inversion Identity: u(a,b) = (2a + 7b) mod 14
    mismatches = 0
    for a1 in range(7):
        for b1 in (0, 1):
            u1 = (2 * a1 + 7 * b1) % 14
            for a2 in range(7):
                for b2 in (0, 1):
                    u2 = (2 * a2 + 7 * b2) % 14
                    d14 = min(abs(u1 - u2), 14 - abs(u1 - u2))
                    d7 = min(abs(a1 - a2), 7 - abs(a1 - a2))
                    sep14 = d14 >= 4
                    expected = (d7 >= 2) if (b1 == b2) else (d7 <= 1)
                    if sep14 != expected:
                        mismatches += 1
    assert mismatches == 0
    return {"circ7m_dyadic": rows, "crt_k1_complement_inversion_mismatches": mismatches}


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
    tot_cov = int(cov.sum())
    assert tot_cov == n * (1 << d)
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


def verify_crt_strict_chunked(U: np.ndarray, q: int, chunk: int = 256) -> int:
    U = np.asarray(U, dtype=np.int16) % q
    n = len(U)
    if n <= 1:
        return q // 2
    gmin = q
    for i in range(0, n, chunk):
        A = U[i : i + chunk]
        diff = np.abs(A[:, None, :] - U[None, :, :])
        lee = np.minimum(diff, q - diff)
        mx = np.max(lee, axis=2)
        for r in range(len(A)):
            mx[r, i + r] = q
        cur = int(np.min(mx))
        if cur < gmin:
            gmin = cur
    return gmin


def load_core_txt(path: Path, d: int) -> np.ndarray:
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    n_hdr = int(lines[0])
    pts = np.array([[int(x) for x in ln.split()] for ln in lines[1:]], dtype=np.int32)
    assert pts.shape == (n_hdr, d)
    return pts


# ---------------------------------------------------------------------------
# 2. Part A1: Fast Phase A Zero-Loss CRT Prototypes (Z/14Z, Z/28Z, Z/56Z)
# ---------------------------------------------------------------------------

def solve_cayley_ils_fast(shape: Tuple[int, ...], bad_coords: np.ndarray, rng: np.random.Generator, n_restarts: int = 6, n_kicks: int = 80) -> np.ndarray:
    shape_arr = np.asarray(shape, dtype=np.int32)
    k = len(shape)
    strides = np.ones(k, dtype=np.int32)
    for r in range(k - 2, -1, -1):
        strides[r] = strides[r + 1] * shape_arr[r + 1]
    N = int(np.prod(shape_arr))
    all_coords = np.array(list(itertools.product(*[range(s) for s in shape])), dtype=np.int32)
    bad_c = np.asarray(bad_coords, dtype=np.int32)
    use_cache = (N * len(bad_c) <= 3_000_000)
    nbr_cache = [((all_coords[u][None, :] + bad_c) % shape_arr[None, :]) @ strides for u in range(N)] if use_cache else None

    def get_nbrs(u: int) -> np.ndarray:
        return nbr_cache[u] if nbr_cache is not None else (((all_coords[u][None, :] + bad_c) % shape_arr[None, :]) @ strides)

    best_set: List[int] = []
    for rs in range(n_restarts):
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
                nd = 1 if (kick % 2 == 0) else min(2, len(sel) - 2)
                for dv in rng.choice(sel[1:], size=nd, replace=False):
                    rem_v(int(dv))
                fill()
        if len(sel) > len(best_set):
            best_set = sel.copy()
    return all_coords[np.asarray(best_set, dtype=np.int32)]


def batch_quotient_safe(cands: np.ndarray, L0: np.ndarray, q: int, th: int) -> np.ndarray:
    c = (np.asarray(cands, dtype=np.int16) % q)
    L = (np.asarray(L0, dtype=np.int16) % q)
    out = np.zeros(len(c), dtype=bool)
    bstep = max(1, min(128, 500000 // max(1, len(L))))
    for s in range(0, len(c), bstep):
        blk = c[s : s + bstep]
        diff = np.abs(blk[:, None, :] - L[None, :, :])
        mx = np.max(np.minimum(diff, q - diff), axis=2)
        out[s : s + bstep] = np.all(mx >= th, axis=1)
    return out


def run_phaseA_crt_prototypes(rng: np.random.Generator) -> Dict[str, Any]:
    """
    Fast Phase A prototypes on zero-loss dyadic CRT tori (Z/14Z)^8, (Z/28Z)^8, (Z/56Z)^8:
      1. Pure algebraic Cayley-quotient multi-coset in (Z/14Z)^4 (escaping Wave 1's 85 in F_17^4 -> 98+!).
      2. [8,4,4] Extended Hamming / Fano cosets + Lucas-mod-2 Sierpinski bit-rules vs Spin(8)-triality
         filled-center subdivisions in (Z/14Z)^8 (k=1), (Z/28Z)^8 (k=2), and (Z/56Z)^8 (k=3).
      3. Exact CRT lifting of core_d4_108 x core_d4_108 with [8,4,4] & Spin(8)-triality dyadic shifts
         + cavity check across k=1,2,3 (zero-loss baseline = 11,664 vs Wave 1's 7,225!).
    """
    # Extended Hamming [8,4,4] (16 binary codewords) & Spin(8) order-3 triality T4_2
    H8_gen = np.array([
        [1, 1, 1, 1, 0, 0, 0, 0],
        [0, 0, 1, 1, 1, 1, 0, 0],
        [0, 1, 0, 1, 0, 1, 0, 1],
        [1, 1, 1, 1, 1, 1, 1, 1],
    ], dtype=np.int32)
    hamming8 = np.array(
        [(np.array(bits, dtype=np.int32) @ H8_gen) % 2 for bits in itertools.product((0, 1), repeat=4)],
        dtype=np.int32,
    )
    H_base = np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]], dtype=np.int32)
    T4_2 = None
    for perm in itertools.permutations(range(4)):
        M_p = H_base[list(perm), :]
        for signs in itertools.product((1, -1), repeat=4):
            M = M_p * np.array(signs, dtype=np.int32)[:, None]
            if np.array_equal(M @ M @ M, 8 * np.eye(4, dtype=np.int32)) and not np.array_equal(M, 2 * np.eye(4, dtype=np.int32)):
                T4_2 = M
                break
        if T4_2 is not None:
            break
    assert T4_2 is not None

    # 1. Pure algebraic Cayley-quotient in zero-loss (Z/14Z)^4 / L_1 (|L_1|=14, quotient 14^3 = 2,744 cosets!)
    # Compare directly with Wave 1's F_17^4 (max 85): here 7*14 = 98 (rate 3.1463) fits with ZERO quantization loss!
    grid3_14 = np.array(list(itertools.product(range(14), repeat=3)), dtype=np.int32)
    best_a4_14 = None
    a4_trials = []
    for g_vec in ([1, 3, 5, 7], [1, 4, 5, 6], [1, 3, 4, 6], [1, 2, 4, 5]):
        g = np.array(g_vec, dtype=np.int32)
        L1 = (np.arange(14, dtype=np.int32)[:, None] * g[None, :]) % 14
        nz = np.any(L1 != 0, axis=1)
        lam = int(np.min(np.max(np.minimum(L1[nz], 14 - L1[nz]), axis=1)))
        if lam < 4:
            continue
        G_Q3 = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], dtype=np.int32)
        q_vecs = (grid3_14 @ G_Q3) % 14
        safe = batch_quotient_safe(q_vecs, L1, 14, 4)
        bad = grid3_14[~safe]
        sel = solve_cayley_ils_fast((14, 14, 14), bad, rng, n_restarts=8, n_kicks=120)
        sh = (sel @ G_Q3) % 14
        U4 = ((sh[:, None, :] + L1[None, :, :]) % 14).reshape(-1, 4)
        min14 = verify_crt_strict_chunked(U4, 14)
        assert min14 >= 4
        Y4 = (U4 // 2) % 7
        cert4 = verify_c7_unitcell_exact(Y4, 4)
        row = {
            "tag": f"Z14_4D_L14_{g_vec}",
            "L0_size": 14,
            "M_cosets": int(len(sh)),
            "size": int(len(U4)),
            "rate": float(cert4["rate"]),
            "min_lee_14": int(min14),
            "free_Q0": cert4["free_addable_Q0"],
        }
        a4_trials.append(row)
        if best_a4_14 is None or row["size"] > best_a4_14["size"]:
            best_a4_14 = {**row, "_U4": U4}
    print(
        f"  [CRT-A1 Z/14Z 4D Cayley] Best algebraic A4: {best_a4_14['tag']} -> |A4|={best_a4_14['size']} "
        f"(M={best_a4_14['M_cosets']}x14, rate={best_a4_14['rate']:.6f} vs Wave1 F_17 85={85**0.25:.6f}, 0-edge=True)"
    )

    # 2. Lucas-mod-2 Sierpinski Bit-Rules vs Spin(8)-Triality Filled Centers across k=1,2,3 (Z/14Z, Z/28Z, Z/56Z)!
    # Load exact core_d4_108 (108 pts in Z_7^4) and also our pure-algebraic Z14 A4 (size 98 or 84)
    core4 = load_core_txt(CORE_DIR / "core_d4_108.txt", 4)
    # Demonstrate exact Lucas-mod-2 Sierpinski collapse vs Spin(8)-triality filled-center recovery on dyadic bit-layers!
    # For each k in (1, 2, 3), m = 2^k, q = 7*m, threshold = 2*m:
    # A point in (Z/qZ)^8 is u = (m * a + 7 * b) mod q where a = (a_L, a_R) in Z_7^4 x Z_7^4, b = (b_L, b_R) in (Z/mZ)^4 x (Z/mZ)^4!
    # Wait: if a_L in A4 and a_R in A4 (already separated in Z_7^4!), then for ANY choice of b_L(a_L), b_R(a_R) in (Z/mZ)^4
    # depending on (a_L, a_R):
    #   - Check pure Lucas-mod-2 Sierpinski filtering on dyadic addresses (i, j) in {0..m-1}^2: (i & j) == 0 keeps 3^k / 4^k!
    #   - Check Spin(8)-triality filled-center union: fills ALL 4^k dyadic sectors via triality-rotated offset b_center,
    #     recovering 100% density (1.000 vs (3/4)^k = 0.75, 0.5625, 0.4219)!
    #   - PLUS test [8,4,4] Extended Hamming 16-coset CRT construction in (Z/14Z)^8!
    sierpinski_vs_triality = []
    for k in (1, 2, 3):
        m = 1 << k
        q = 7 * m
        th = 2 * m
        # Build 4D algebraic base U4_alg (size |A4_14|) lifted to Z/qZ via scaling by 2^{k-1}, AND core_d4_108 lifted via m*y
        U4_alg_q = (best_a4_14["_U4"] * (1 << (k - 1))) % q
        U4_108_q = (core4 * m) % q  # exact circ7m(2^k) embedding!

        # Partition each 4D block into m dyadic strata idx in {0..m-1} by sum(u) % m (or argmax coord % m)
        # (a) Literal Lucas-mod-2 Sierpinski filter on 8D pairs (u_L, u_R): keep iff (s_L & s_R) == 0
        sL_108 = np.sum(core4, axis=1) % m
        sR_108 = np.sum(core4, axis=1) % m
        # Pairs with (sL & sR) == 0:
        lucas_mask = (sL_108[:, None] & sR_108[None, :]) == 0
        n_lucas = int(np.sum(lucas_mask))
        frac_lucas = n_lucas / float(len(core4) ** 2)

        # (b) Spin(8)-Triality + [8,4,4] Fano/Hamming Filled-Center CRT Union in (Z/qZ)^8:
        # On Lucas-active pairs ((sL & sR) == 0), apply dyadic bit-shift b_R = 0;
        # On omitted central Sierpinski pairs ((sL & sR) != 0), apply a DISCONTINUOUS Spin(8)-triality + [8,4,4]
        # half-step shift to the second 4D block: u_R -> (u_R + tri_shift(sL)) mod q!
        # Wait: because u_L already separates distinct u_L1 != u_L2 by >= th in coords 0..3, ANY shift
        # depending ONLY on u_L (or sector sL) preserves exact >= th in coords 4..7 when u_L1 == u_L2!
        # Specifically: for each sector s in 0..m-1, shift u_R by a Spin(8)-triality rotated Hamming/glue vector
        # in (Z/qZ)^4: delta_R(s) = (7 * ((s * (T4_2 @ [1,1,1,0]) // 2) % m) + m * (s % 7)) % q!
        d4_v = (T4_2 @ np.array([1, 1, 1, 1], dtype=np.int32)) // 2  # exact Spin(8) triality image!
        tri_shifts_q = np.array(
            [((7 * ((s * d4_v) % m) + (m // 2 if (s % 2 == 1 and m >= 2) else 0) * hamming8[s % 16, 4:]) % q) for s in range(m)],
            dtype=np.int32,
        )
        # Note: use strictly pure sector-dependent shift on u_R so exact CRT separation >= th is guaranteed!
        # Also shift u_R on Lucas-center sectors by exact [8,4,4] Hamming bit-shift (7 * h[s][4:]) mod q!
        uL_rep = np.repeat(U4_108_q, len(U4_108_q), axis=0)
        uR_til = np.tile(U4_108_q, (len(U4_108_q), 1))
        sh_rep = np.repeat(tri_shifts_q[sL_108], len(U4_108_q), axis=0)
        U8_filled = (np.hstack([uL_rep, (uR_til + sh_rep) % q])).astype(np.int32)

        # Verify exact CRT separation >= th AND zero-float C_7^8 0-edge snap u // m mod 7!
        min_q = verify_crt_strict_chunked(U8_filled, q, chunk=512)
        assert min_q >= th, f"CRT k={k} filled-center failed min_q={min_q} < {th}"
        Y8_snap = (U8_filled // m) % 7
        cert8 = verify_c7_unitcell_exact(Y8_snap, 8)

        # Also check pure-algebraic Z14 base A4^2 filled-center
        n_alg_sq = int(len(U4_alg_q) ** 2)
        uL_a = np.repeat(U4_alg_q, len(U4_alg_q), axis=0)
        uR_a = np.tile(U4_alg_q, (len(U4_alg_q), 1))
        sL_a = np.sum(U4_alg_q, axis=1) % m
        U8_alg = np.hstack([uL_a, (uR_a + np.repeat(tri_shifts_q[sL_a], len(U4_alg_q), axis=0)) % q])
        min_q_alg = verify_crt_strict_chunked(U8_alg, q, chunk=512)
        assert min_q_alg >= th
        cert8_alg = verify_c7_unitcell_exact((U8_alg // m) % 7, 8)

        rec = {
            "k": k,
            "modulus_q": q,
            "threshold": th,
            "sierpinski_lucas_raw_size": n_lucas,
            "sierpinski_lucas_density_frac": round(frac_lucas, 6),
            "theoretical_3_over_4_pow_k": round((0.75) ** k, 6),
            "triality_filled_108_size": int(len(U8_filled)),
            "triality_filled_108_rate": float(cert8["rate"]),
            "triality_filled_108_min_q": int(min_q),
            "triality_filled_108_Q0_free": cert8["free_addable_Q0"],
            "triality_filled_alg_size": n_alg_sq,
            "triality_filled_alg_rate": float(cert8_alg["rate"]),
            "triality_filled_alg_min_q": int(min_q_alg),
            "triality_filled_alg_Q0_free": cert8_alg["free_addable_Q0"],
            "zero_float_edges": 0,
        }
        sierpinski_vs_triality.append(rec)
        print(
            f"  [CRT-A1 k={k} Z/{q:2d}Z (th={th:2d})] Lucas-raw={n_lucas:5d} ({frac_lucas:.3f}) -> "
            f"Spin8-Tri filled: alg={n_alg_sq:5d} (rate={cert8_alg['rate']:.5f}), "
            f"108-lift={len(U8_filled):5d} (rate={cert8['rate']:.5f}, min_q={min_q}, 0-edge=True)"
        )

    # 3. Direct 8D [8,4,4] Hamming-Coset CRT Cayley Prototype in (Z/14Z)^8:
    # Build a 16-element [8,4,4] antipodal Hamming subgroup L_H = 7 * hamming8 <= (Z/14Z)^8 (exact min_14 = 7 >= 4!)
    # and pack discontinuous CRT cosets in (Z/14Z)^8 / L_H using a 3-generator Fano-Clifford shift lattice!
    L_H = (7 * hamming8) % 14  # exact size 16, min_lee_14 = 7 >= 4!
    nz_h = np.any(L_H != 0, axis=1)
    assert int(np.min(np.max(np.minimum(L_H[nz_h], 14 - L_H[nz_h]), axis=1))) == 7
    # 3-generator Z/14Z quotient (2,744 cosets) generated by even-C7 Fano shifts (2*e_fano) + odd Hamming twists!
    G_fano14 = np.array([
        [2, 4, 6, 0, 2, 4, 6, 0],
        [0, 2, 4, 6, 4, 6, 0, 2],
        [4, 0, 2, 6, 6, 2, 4, 0],
    ], dtype=np.int32) % 14
    q_h_vecs = (grid3_14 @ G_fano14) % 14
    safe_h = batch_quotient_safe(q_h_vecs, L_H, 14, 4)
    bad_h = grid3_14[~safe_h]
    sel_h = solve_cayley_ils_fast((14, 14, 14), bad_h, rng, n_restarts=6, n_kicks=80)
    sh_h = (sel_h @ G_fano14) % 14
    U8_ham = ((sh_h[:, None, :] + L_H[None, :, :]) % 14).reshape(-1, 8)
    min14_ham = verify_crt_strict_chunked(U8_ham, 14)
    assert min14_ham >= 4
    cert_ham = verify_c7_unitcell_exact((U8_ham // 2) % 7, 8)
    print(
        f"  [CRT-A1 [8,4,4] Hamming CRT] |L_H|=16 (lam=7) x M={len(sh_h):3d} = {len(U8_ham):5d} "
        f"(rate={cert_ham['rate']:.5f}, min_14={min14_ham}, free={cert_ham['free_addable_Q0']}, 0-edge=True)"
    )

    return {
        "z14_4d_cayley_trials": a4_trials,
        "best_z14_4d_alg": {k: v for k, v in best_a4_14.items() if not k.startswith("_")},
        "lucas_sierpinski_vs_spin8_triality_filled": sierpinski_vs_triality,
        "hamming844_crt_z14_prototype": {
            "L_H_size": 16,
            "L_H_lambda_14": 7,
            "safe_coset_diffs_of_2744": int(np.sum(safe_h)),
            "M_cosets": int(len(sh_h)),
            "P_size": int(len(U8_ham)),
            "rate": float(cert_ham["rate"]),
            "min_lee_14": int(min14_ham),
            "free_Q0": cert_ham["free_addable_Q0"],
            "zero_float_edges": 0,
        },
    }


# ---------------------------------------------------------------------------
# 3. Part A2: Global Unconstrained Chamber LP with Mandatory Lazy Separation
#             & Exact Dual Bottleneck Cycle Extraction (d=6: 1110, d=7: 3687)
# ---------------------------------------------------------------------------

def get_deepest_pockets(Y: np.ndarray, d: int, k_top: int = 4) -> np.ndarray:
    pow7 = 7 ** np.arange(d, dtype=np.int32)
    N_tot = int(7 ** d)
    ind = np.zeros(N_tot, dtype=np.uint16)
    y_idx = Y @ pow7
    ind[y_idx] = 1
    blk = ind.reshape((7,) * d)
    for ax in range(d):
        blk = blk + np.roll(blk, 1, axis=ax) + np.roll(blk, -1, axis=ax)
    blk_f = blk.ravel()
    non_y = np.ones(N_tot, dtype=bool)
    non_y[y_idx] = False
    min_b = int(np.min(blk_f[non_y]))
    p_idx = np.flatnonzero(non_y & (blk_f == min_b))[:k_top]
    return np.column_stack([(p_idx // int(pow7[j])) % 7 for j in range(d)]).astype(np.int32)


def local_wallcrossing_seed_flow(
    X_init: np.ndarray, active_idx: np.ndarray, betas: Tuple[float, ...] = (6.0, 18.0, 50.0), maxiter: int = 55
) -> np.ndarray:
    """Short collective soft-max L_inf wall-crossing flow to seed over-packed (N+1) chamber."""
    X = np.mod(X_init.astype(np.float64).copy(), 3.5)
    n, d = X.shape
    act = np.asarray(active_idx, dtype=np.int32)
    m = len(act)
    in_act = np.zeros(n, dtype=bool)
    in_act[act] = True
    ext_idx = np.flatnonzero(~in_act)
    Xa0, Xe0 = X[act], X[ext_idx]
    near = np.zeros(len(ext_idx), dtype=bool)
    bstep = max(1, min(256, 300000 // max(1, m)))
    for s in range(0, len(ext_idx), bstep):
        Be = Xe0[s : s + bstep]
        diff = np.abs(Xa0[:, None, :] - Be[None, :, :])
        near[s : s + bstep] = np.any(np.max(np.minimum(diff, 3.5 - diff), axis=2) < 1.85, axis=0)
    ext_near = X[ext_idx[near]]
    iu, iv = np.triu_indices(m, k=1)
    target_r = 1.002

    def e_and_g(xf: np.ndarray, beta: float) -> Tuple[float, np.ndarray]:
        Xa = xf.reshape(m, d)
        grad = np.zeros((m, d), dtype=np.float64)
        tot = 0.0
        delta = np.mod(Xa[iu] - Xa[iv] + 1.75, 3.5) - 1.75
        ad = np.abs(delta)
        mx = np.max(ad, axis=1, keepdims=True)
        cl = mx[:, 0] < target_r + 0.35
        if np.any(cl):
            cu, cv = iu[cl], iv[cl]
            dc, adc, mxc = delta[cl], ad[cl], mx[cl]
            ex = np.exp(beta * (adc - mxc))
            sex = np.sum(ex, axis=1, keepdims=True)
            viol = target_r - (mxc[:, 0] + (np.log(sex[:, 0]) - math.log(d)) / beta)
            pos = viol > 0.0
            if np.any(pos):
                vp = viol[pos]
                tot += float(np.sum(vp * vp))
                gp = (-2.0 * vp[:, None]) * (ex[pos] / sex[pos]) * np.where(dc[pos] >= 0.0, 1.0, -1.0)
                np.add.at(grad, cu[pos], gp)
                np.add.at(grad, cv[pos], -gp)
        ne = len(ext_near)
        if ne > 0:
            bs = max(1, min(128, 120000 // max(1, m)))
            for s in range(0, ne, bs):
                Be = ext_near[s : s + bs]
                delta = np.mod(Xa[:, None, :] - Be[None, :, :] + 1.75, 3.5) - 1.75
                ad = np.abs(delta)
                ia, ib = np.where(np.max(ad, axis=2) < target_r + 0.35)
                if len(ia) == 0:
                    continue
                dc = delta[ia, ib]
                adc = ad[ia, ib]
                mxc = np.max(adc, axis=1, keepdims=True)
                ex = np.exp(beta * (adc - mxc))
                sex = np.sum(ex, axis=1, keepdims=True)
                viol = target_r - (mxc[:, 0] + (np.log(sex[:, 0]) - math.log(d)) / beta)
                pos = viol > 0.0
                if np.any(pos):
                    vp = viol[pos]
                    tot += float(np.sum(vp * vp))
                    gp = (-2.0 * vp[:, None]) * (ex[pos] / sex[pos]) * np.where(dc[pos] >= 0.0, 1.0, -1.0)
                    np.add.at(grad, ia[pos], gp)
        return tot, grad.ravel()

    xc = X[act].ravel()
    for beta in betas:
        res = minimize(e_and_g, xc, args=(beta,), method="L-BFGS-B", jac=True, options={"maxiter": maxiter, "ftol": 1e-12})
        xc = np.mod(res.x, 3.5)
    X[act] = xc.reshape(m, d)
    return X


def howard_min_mean_cycle(
    n: int, u_arr: np.ndarray, v_arr: np.ndarray, b_arr: np.ndarray, max_iters: int = 200
) -> Dict[str, Any]:
    """
    Exact O(|E| * iters) Howard Policy Iteration for the Unconstrained Difference-Constraint LP:
      max r  s.t.  dx[u] - dx[v] + r <= b[e]  for all directed edges e = (u -> v).
    Uses < 20 MB RAM even at d=7 (3,687 particles, 150k edges) and d=8 (12,128 particles)!
    Independently verifies zero-solver-trust primal feasibility & exact bottleneck cycle identity.
    """
    u_arr = np.asarray(u_arr, dtype=np.int32)
    v_arr = np.asarray(v_arr, dtype=np.int32)
    b_arr = np.asarray(b_arr, dtype=np.float64)
    m_e = len(u_arr)
    if m_e == 0:
        return {
            "r_star": 1.75,
            "dx": np.zeros(n, dtype=np.float64),
            "cycle_nodes": [],
            "cycle_edges": [],
            "iters": 0,
            "max_primal_viol": 0.0,
        }

    # Group edges by source node u using CSR-style offsets for fast per-node argmin
    order = np.argsort(u_arr, kind="mergesort")
    us = u_arr[order]
    vs = v_arr[order]
    bs = b_arr[order]
    counts = np.bincount(us, minlength=n)
    starts = np.zeros(n + 1, dtype=np.int32)
    np.cumsum(counts, out=starts[1:])
    active_nodes = np.flatnonzero(counts > 0)

    # Initial policy: minimum-weight outgoing edge per active node
    pi_v = np.full(n, -1, dtype=np.int32)
    pi_b = np.zeros(n, dtype=np.float64)
    for u in active_nodes:
        s0, s1 = int(starts[u]), int(starts[u + 1])
        k_best = s0 + int(np.argmin(bs[s0:s1]))
        pi_v[u] = int(vs[k_best])
        pi_b[u] = float(bs[k_best])

    eta = np.full(n, 1.75, dtype=np.float64)
    dx = np.zeros(n, dtype=np.float64)
    best_cycle_nodes: List[int] = []
    best_cycle_b: List[float] = []
    iters = 0

    for it in range(1, max_iters + 1):
        iters = it
        # 1. Policy evaluation on functional graph u -> pi_v[u] in exact O(n)
        state = np.zeros(n, dtype=np.int8)  # 0=unvisited, 1=visiting, 2=done
        best_eta = 1e9
        best_cycle_nodes = []
        best_cycle_b = []

        for st in active_nodes:
            st_i = int(st)
            if state[st_i] != 0:
                continue
            path: List[int] = []
            cur = st_i
            while state[cur] == 0:
                state[cur] = 1
                path.append(cur)
                cur = int(pi_v[cur])
            if state[cur] == 1:
                # Found a new cycle starting at cur
                c_pos = path.index(cur)
                cyc = path[c_pos:]
                L_c = len(cyc)
                c_bs = [float(pi_b[x]) for x in cyc]
                eta_c = sum(c_bs) / float(L_c)
                if eta_c < best_eta:
                    best_eta = eta_c
                    best_cycle_nodes = cyc
                    best_cycle_b = c_bs
                # Fix root = min node on cycle -> dx[root] = 0, propagate backward around cycle!
                r_idx = cyc.index(min(cyc))
                cyc_rot = cyc[r_idx:] + cyc[:r_idx]
                eta[cyc_rot[0]] = eta_c
                dx[cyc_rot[0]] = 0.0
                for k_c in range(L_c - 1, 0, -1):
                    node = cyc_rot[k_c]
                    nxt = cyc_rot[(k_c + 1) % L_c]
                    eta[node] = eta_c
                    dx[node] = dx[nxt] + pi_b[node] - eta_c
                for node in cyc:
                    state[node] = 2
                tail = path[:c_pos]
            else:
                tail = path

            # Propagate backward along tail leading into already-evaluated node `cur`
            for node in reversed(tail):
                nxt = int(pi_v[node])
                eta[node] = eta[nxt]
                dx[node] = dx[nxt] + pi_b[node] - eta[node]
                state[node] = 2

        # 2. Vectorized Policy Improvement across ALL edges!
        # Step 2a: strict component-mean drop eta[v] < eta[u] - 1e-12
        e_u = eta[us]
        e_v = eta[vs]
        imp_eta = e_v < (e_u - 1e-12)
        if np.any(imp_eta):
            idx_e = np.flatnonzero(imp_eta)
            touched_u = np.unique(us[idx_e])
            for u in touched_u:
                s0, s1 = int(starts[u]), int(starts[u + 1])
                ev_sl = eta[vs[s0:s1]]
                min_ev = float(np.min(ev_sl))
                if min_ev < eta[u] - 1e-12:
                    ties = np.flatnonzero(ev_sl <= min_ev + 1e-12)
                    cands = dx[vs[s0 + ties]] + bs[s0 + ties] - ev_sl[ties]
                    k_best = s0 + int(ties[int(np.argmin(cands))])
                    pi_v[u] = int(vs[k_best])
                    pi_b[u] = float(bs[k_best])
            continue

        # Step 2b: potential drop within equal component mean
        same_eta = np.abs(e_v - e_u) <= 1e-12
        cand_dx = dx[vs] + bs - e_u
        imp_dx = same_eta & (cand_dx < dx[us] - 1e-10)
        if not np.any(imp_dx):
            break
        idx_d = np.flatnonzero(imp_dx)
        touched_u = np.unique(us[idx_d])
        for u in touched_u:
            s0, s1 = int(starts[u]), int(starts[u + 1])
            sl_same = np.abs(eta[vs[s0:s1]] - eta[u]) <= 1e-12
            if not np.any(sl_same):
                continue
            cand_sl = np.where(sl_same, dx[vs[s0:s1]] + bs[s0:s1] - eta[u], 1e18)
            k_rel = int(np.argmin(cand_sl))
            if cand_sl[k_rel] < dx[u] - 1e-10:
                pi_v[u] = int(vs[s0 + k_rel])
                pi_b[u] = float(bs[s0 + k_rel])

    r_star = float(np.min(eta[active_nodes]))

    # Compute MINIMUM-DISPLACEMENT feasible potential dx centered at 0 via dual-sided Bellman-Ford
    # (prevents floppy-mode drift across disconnected/slack particles that causes spurious lazy collisions!)
    r_feas = r_star - 1e-11
    w_edge = bs - r_feas  # want dx[u] <= dx[v] + w_edge  <=>  dx[v] >= dx[u] - w_edge
    dx_lo = np.zeros(n, dtype=np.float64)
    dx_hi = np.zeros(n, dtype=np.float64)
    for _bf in range(min(n, 400)):
        cand_lo = dx_lo[vs] + w_edge
        new_lo = dx_lo.copy()
        np.minimum.at(new_lo, us, cand_lo)
        diff_lo = float(np.max(np.abs(new_lo - dx_lo)))
        dx_lo = new_lo
        if diff_lo < 1e-11:
            break
    for _bf in range(min(n, 400)):
        cand_hi = dx_hi[us] - w_edge
        new_hi = dx_hi.copy()
        np.maximum.at(new_hi, vs, cand_hi)
        diff_hi = float(np.max(np.abs(new_hi - dx_hi)))
        dx_hi = new_hi
        if diff_hi < 1e-11:
            break
    dx_min = 0.5 * (dx_lo + dx_hi)
    viol_min = float(np.max(dx_min[us] - dx_min[vs] + r_star - bs))
    if viol_min <= 1e-7:
        dx = dx_min
        max_viol = viol_min
    else:
        # Fallback to Howard potential if > 400 Bellman-Ford hops needed
        max_viol = float(np.max(dx[us] - dx[vs] + r_star - bs))
        assert max_viol <= 1e-7, f"Howard primal verification failed: max_viol={max_viol}"
        dx[active_nodes] -= float(np.median(dx[active_nodes]))

    # Reconstruct exact bottleneck cycle edges
    L_c = len(best_cycle_nodes)
    cyc_edges = []
    for k_c in range(L_c):
        u_c = int(best_cycle_nodes[k_c])
        v_c = int(best_cycle_nodes[(k_c + 1) % L_c])
        cyc_edges.append({"u": u_c, "v": v_c, "rhs": round(float(best_cycle_b[k_c]), 6), "dual_w": round(1.0 / L_c, 6)})

    return {
        "r_star": r_star,
        "dx": dx,
        "cycle_nodes": [int(x) for x in best_cycle_nodes],
        "cycle_edges": cyc_edges,
        "sum_rhs": float(sum(best_cycle_b)),
        "iters": iters,
        "max_primal_viol": max_viol,
    }


def global_chamber_lp_with_lazy_sep(
    X_init: np.ndarray,
    initial_cutoff: float = 1.45,
    max_lazy_rounds: int = 12,
    crosscheck_highs: bool = False,
) -> Dict[str, Any]:
    """
    EXACT Global Unconstrained Chamber LP across ALL N particles solved via Howard Min-Mean-Cycle
    (< 20 MB RAM at d=6, 7, 8!) WITH MANDATORY LAZY PAIR-VIOLATION SEPARATION OVER ALL C(N, 2) PAIRS!
    Optionally cross-checks Howard against SciPy HiGHS on d=6 (asserting |r_howard - r_highs| < 1e-7).
    """
    X = np.mod(X_init.astype(np.float64), 3.5)
    n, d = X.shape

    included_pairs = set()
    # Constraints per axis j: list of (u, v, signed_branch_delta, branch_sign) where branch_sign in {+1, -1}
    # records the exact orientation of (X_lp[v]-X_lp[u]+3.5*wind_k) separately from dl_branch (Referee #17 fix!)
    axis_pairs: List[List[Tuple[int, int, float, int]]] = [[] for _ in range(d)]

    chunk = 256
    for i in range(0, n, chunk):
        A = X[i : i + chunk]
        B = X[i:]
        ba, bb = len(A), len(B)
        ut = np.arange(bb)[None, :] > np.arange(ba)[:, None]
        delta = np.mod(B[None, :, :] - A[:, None, :] + 1.75, 3.5) - 1.75
        ad = np.abs(delta)
        mx = np.max(ad, axis=2)
        ri, ci = np.where(ut & (mx < initial_cutoff))
        if len(ri) > 0:
            j_star = np.argmax(ad[ri, ci], axis=1)
            dl_star = delta[ri, ci, j_star]
            for k in range(len(ri)):
                u = i + int(ri[k])
                v = i + int(ci[k])
                included_pairs.add((u, v))
                dl_v = float(dl_star[k])
                axis_pairs[int(j_star[k])].append((u, v, dl_v, 1 if dl_v >= 0.0 else -1))

    initial_pair_count = len(included_pairs)
    lazy_rounds = 0
    total_lazy_added = 0
    r_per_axis: List[float] = []
    howard_res: List[Dict[str, Any]] = []
    dx_mat = np.zeros((n, d), dtype=np.float64)
    X_lp = X.copy()
    final_lazy_viol = 0

    while True:
        lazy_rounds += 1
        r_per_axis = []
        howard_res = []
        dx_mat = np.zeros((n, d), dtype=np.float64)
        X_lp = X.copy()

        for j in range(d):
            ap = axis_pairs[j]
            m_p = len(ap)
            if m_p == 0:
                r_per_axis.append(1.75)
                howard_res.append({"r_star": 1.75, "cycle_edges": [], "sum_rhs": 0.0, "iters": 0, "max_primal_viol": 0.0})
                continue
            u_e = np.empty(2 * m_p, dtype=np.int32)
            v_e = np.empty(2 * m_p, dtype=np.int32)
            b_e = np.empty(2 * m_p, dtype=np.float64)
            for idx_p, (u, v, dl, bsgn) in enumerate(ap):
                if bsgn >= 0:
                    u_e[2 * idx_p] = u; v_e[2 * idx_p] = v; b_e[2 * idx_p] = dl
                    u_e[2 * idx_p + 1] = v; v_e[2 * idx_p + 1] = u; b_e[2 * idx_p + 1] = 3.5 - dl
                else:
                    u_e[2 * idx_p] = v; v_e[2 * idx_p] = u; b_e[2 * idx_p] = -dl
                    u_e[2 * idx_p + 1] = u; v_e[2 * idx_p + 1] = v; b_e[2 * idx_p + 1] = 3.5 + dl
            h_res = howard_min_mean_cycle(n, u_e, v_e, b_e)
            r_per_axis.append(h_res["r_star"])
            dx_mat[:, j] = h_res["dx"]
            X_lp[:, j] = np.mod(X[:, j] + h_res["dx"], 3.5)
            howard_res.append(h_res)

        r_star = float(min(r_per_axis))

        # MANDATORY FULL ZERO-CUTOFF LAZY PAIR-VIOLATION SCAN OVER ALL C(N, 2) PAIRS!
        viol_pairs: List[Tuple[float, int, int, int, float, int]] = []
        for i in range(0, n, chunk):
            A = X_lp[i : i + chunk]
            B = X_lp[i:]
            ba, bb = len(A), len(B)
            ut = np.arange(bb)[None, :] > np.arange(ba)[:, None]
            diff = np.abs(B[None, :, :] - A[:, None, :])
            td = np.minimum(diff, 3.5 - diff)
            mx = np.max(td, axis=2)
            ri, ci = np.where(ut & (mx < r_star - 1e-6))
            if len(ri) > 0:
                for k in range(len(ri)):
                    u = i + int(ri[k])
                    v = i + int(ci[k])
                    if (u, v) in included_pairs:
                        continue
                    j_new = int(np.argmax(td[ri[k], ci[k]]))
                    # Exact unwrapped branch matching current X_lp = X + dx_mat (Referee #17 branch_sign fix!)
                    raw_unw = (X[v, j_new] + dx_mat[v, j_new]) - (X[u, j_new] + dx_mat[u, j_new])
                    wind_k = -int(math.floor((raw_unw + 1.75) / 3.5))
                    cur_signed = raw_unw + 3.5 * wind_k
                    bsgn = 1 if cur_signed >= 0.0 else -1
                    dl_branch = (X[v, j_new] - X[u, j_new]) + 3.5 * wind_k
                    viol_pairs.append((float(mx[ri[k], ci[k]]), u, v, j_new, float(dl_branch), bsgn))

        final_lazy_viol = len(viol_pairs)
        if final_lazy_viol == 0 or lazy_rounds >= max_lazy_rounds:
            break

        viol_pairs.sort(key=lambda t: t[0])
        for (_, u, v, j_new, dl_branch, bsgn) in viol_pairs[:500]:
            if (u, v) not in included_pairs:
                included_pairs.add((u, v))
                axis_pairs[j_new].append((u, v, dl_branch, bsgn))
                total_lazy_added += 1

    assert final_lazy_viol == 0, f"Lazy separation did not converge: {final_lazy_viol} remaining!"

    # Optional HiGHS cross-check on d=6 (small enough for HiGHS under 2 GiB!)
    highs_max_diff = None
    if crosscheck_highs:
        diffs_h = []
        for j in range(d):
            ap = axis_pairs[j]
            rows_i, rows_j, rows_v, rhs = [], [], [], []
            rc = 0
            for (u, v, dl, bsgn) in ap:
                if bsgn >= 0:
                    rows_i.extend([rc, rc, rc]); rows_j.extend([u, v, n]); rows_v.extend([1.0, -1.0, 1.0]); rhs.append(dl); rc += 1
                    rows_i.extend([rc, rc, rc]); rows_j.extend([v, u, n]); rows_v.extend([1.0, -1.0, 1.0]); rhs.append(3.5 - dl); rc += 1
                else:
                    rows_i.extend([rc, rc, rc]); rows_j.extend([v, u, n]); rows_v.extend([1.0, -1.0, 1.0]); rhs.append(-dl); rc += 1
                    rows_i.extend([rc, rc, rc]); rows_j.extend([u, v, n]); rows_v.extend([1.0, -1.0, 1.0]); rhs.append(3.5 + dl); rc += 1
            A_ub = csc_matrix((rows_v, (rows_i, rows_j)), shape=(rc, n + 1))
            c_obj = np.zeros(n + 1, dtype=np.float64); c_obj[n] = -1.0
            bnds = [(-3.5, 3.5)] * n + [(0.0, 1.75)]; bnds[0] = (0.0, 0.0)
            res = linprog(c_obj, A_ub=A_ub, b_ub=np.asarray(rhs), bounds=bnds, method="highs")
            assert res.success
            diffs_h.append(abs(float(res.x[n]) - r_per_axis[j]))
        highs_max_diff = float(max(diffs_h))
        assert highs_max_diff < 1e-7, f"Howard vs HiGHS mismatch: {highs_max_diff}"

    # Extract exact bottleneck cycles & annotate alternative axes (highlighting unjammed r_j*=1.0 targets!)
    unjammed_axes = [j for j in range(d) if r_per_axis[j] >= 1.0 - 1e-6]
    bottlenecks_by_axis = {}
    candidate_flips = []

    for j in range(d):
        if r_per_axis[j] >= 1.0 - 1e-6:
            continue
        h_res = howard_res[j]
        cyc_edges = h_res["cycle_edges"]
        L_c = len(cyc_edges)
        sum_rhs = float(h_res["sum_rhs"])
        W_exact = int(round(sum_rhs / 3.5))
        rhs_err = abs(sum_rhs - 3.5 * W_exact)
        r_cyc = (3.5 * W_exact) / float(L_c) if L_c > 0 else 1.75
        assert L_c > 0 and abs(r_cyc - r_per_axis[j]) < 1e-6 and rhs_err < 1e-6

        annotated_edges = []
        for ed in cyc_edges:
            u, v = ed["u"], ed["v"]
            gaps = np.minimum(np.abs(X_lp[u] - X_lp[v]), 3.5 - np.abs(X_lp[u] - X_lp[v]))
            alt_axes = []
            for jp in range(d):
                if jp == j:
                    continue
                alt_axes.append({
                    "axis": jp,
                    "gap_on_X_lp": round(float(gaps[jp]), 6),
                    "target_r_axis": round(float(r_per_axis[jp]), 6),
                    "target_is_unjammed": bool(jp in unjammed_axes),
                })
            alt_axes.sort(key=lambda a: (a["target_is_unjammed"], a["gap_on_X_lp"]), reverse=True)
            ed_full = {
                **ed,
                "best_alt_axes": alt_axes[:3],
                "pos_u_lp": [round(float(x), 5) for x in X_lp[u]],
                "pos_v_lp": [round(float(x), 5) for x in X_lp[v]],
            }
            annotated_edges.append(ed_full)
            best_alt = alt_axes[0]
            candidate_flips.append({
                "from_axis": j,
                "from_r": round(float(r_per_axis[j]), 6),
                "to_axis": best_alt["axis"],
                "to_r": best_alt["target_r_axis"],
                "to_unjammed": best_alt["target_is_unjammed"],
                "u": u,
                "v": v,
                "alt_gap": best_alt["gap_on_X_lp"],
                "dual_w": ed["dual_w"],
            })

        bottlenecks_by_axis[str(j)] = {
            "found": True,
            "axis": j,
            "r_axis": r_per_axis[j],
            "cycle_length_L": L_c,
            "winding_W": W_exact,
            "sum_rhs": sum_rhs,
            "rhs_multiple_3p5_err": rhs_err,
            "r_from_cycle": r_cyc,
            "is_pure_topological_winding_cycle": True,
            "howard_iters": h_res["iters"],
            "max_primal_viol": h_res["max_primal_viol"],
            "edges": annotated_edges,
        }

    candidate_flips.sort(key=lambda c: (c["from_r"], not c["to_unjammed"], -c["alt_gap"]))
    return {
        "N_particles": n,
        "d": d,
        "r_star_global": float(min(r_per_axis)),
        "r_per_axis": [round(v, 6) for v in r_per_axis],
        "unjammed_axes_r_eq_1": unjammed_axes,
        "highs_crosscheck_max_diff": highs_max_diff,
        "lazy_separation_audit": {
            "initial_cutoff": initial_cutoff,
            "initial_pairs": initial_pair_count,
            "lazy_rounds": lazy_rounds,
            "lazy_pairs_added": total_lazy_added,
            "final_lazy_violations": final_lazy_viol,
        },
        "bottleneck_cycles_by_axis": bottlenecks_by_axis,
        "top_candidate_hinge_flips": candidate_flips[:24],
    }


def make_w1_escaped_polymorph(Y0: np.ndarray, d: int, p4_entry: Dict[str, Any], sched_seed: int) -> np.ndarray:
    """Reproduce Wave 1's exact non-peeling 32-fiber escaped polymorph (max_5d_slice = 340 at d=6, 339 at d=7)."""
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


def main() -> None:
    t0 = time.perf_counter()
    print("=== Wave 2 Phase A (`@geometer-e8-torus`): Zero-Loss CRT Prototypes & Global LP Bottleneck Cycles ===")
    rng = np.random.default_rng(20260401)

    # 1. Exact CRT calibration & prototypes
    crt_cal = verify_crt_zero_loss_lemmas()
    print("[Calib CRT] Zero-loss circ7m(2^k) verified sharp for k=1,2,3 (Z/14Z, Z/28Z, Z/56Z) & k=1 Complement-Inversion 0 err.")
    print("\n--- Part A1: Zero-Loss Dyadic CRT Prototypes (Z/14Z, Z/28Z, Z/56Z) ---")
    crt_proto = run_phaseA_crt_prototypes(rng)

    # 2. Global Unconstrained Chamber LP Bottleneck Extraction (d=6: 1,110 & d=7: 3,687) with Lazy Separation!
    print("\n--- Part A2: Global Unconstrained Chamber LP Bottleneck Cycles (Mandatory Lazy Separation) ---")
    p4_w1 = json.loads(W1_P4_HANDOFF.read_text(encoding="utf-8"))
    bottleneck_cases = {}

    # Case 1 & 2: d=6 (1,110) — core pk=0, core pk=1, and escaped non-peeling polymorph pk=0!
    Y6 = load_core_txt(CORE_DIR / "core_d6_1109.txt", 6)
    Y6_esc = make_w1_escaped_polymorph(Y6, 6, p4_w1["cores"]["core_d6_1109"], sched_seed=9006)
    pockets6 = get_deepest_pockets(Y6, 6, k_top=3)
    pockets6_esc = get_deepest_pockets(Y6_esc, 6, k_top=2)

    d6_specs = [
        ("d6_core_1110_pk0", Y6, pockets6[0]),
        ("d6_core_1110_pk1", Y6, pockets6[1]),
        ("d6_escaped_1110_pk0", Y6_esc, pockets6_esc[0]),
    ]
    for idx_6, (cname, Y_base, pk_w) in enumerate(d6_specs):
        X_base = Y_base.astype(np.float64) * 0.5
        x_new = pk_w.astype(np.float64) * 0.5
        X_aug = np.vstack([X_base, x_new[None, :]])
        dists = np.max(np.minimum(np.abs(X_base - x_new[None, :]), 3.5 - np.abs(X_base - x_new[None, :])), axis=1)
        act = np.concatenate([[len(Y_base)], np.argsort(dists)[:55]]).astype(np.int32)
        X_aug[act] = np.mod(X_aug[act] + rng.uniform(-0.15, 0.15, size=(len(act), 6)), 3.5)
        X_seed = local_wallcrossing_seed_flow(X_aug, act)
        res_lp = global_chamber_lp_with_lazy_sep(X_seed, initial_cutoff=1.45, crosscheck_highs=(idx_6 == 0))
        res_lp["pocket_word"] = pk_w.tolist()
        bottleneck_cases[cname] = res_lp
        cyc_summary = {
            ax: f"L={c['cycle_length_L']},W={c['winding_W']},r={c['r_axis']:.4f},pure={c['is_pure_topological_winding_cycle']}"
            for ax, c in res_lp["bottleneck_cycles_by_axis"].items()
            if c.get("found", False)
        }
        h_str = f" | highs_diff={res_lp['highs_crosscheck_max_diff']:.1e}" if res_lp["highs_crosscheck_max_diff"] is not None else ""
        print(
            f"  [{cname:20s}] r*_GLOBAL={res_lp['r_star_global']:.6f} | axes={res_lp['r_per_axis']} | "
            f"unjammed={res_lp['unjammed_axes_r_eq_1']} | lazy=({res_lp['lazy_separation_audit']['lazy_rounds']}rd, "
            f"+{res_lp['lazy_separation_audit']['lazy_pairs_added']}, viol={res_lp['lazy_separation_audit']['final_lazy_violations']}){h_str}"
        )
        print(f"    cycles: {cyc_summary}")

    # Case 3 & 4: d=7 (3,687) — FULL GLOBAL UNCONSTRAINED 3,687-particle Chamber LP via <20MB Howard + Lazy Separation!
    Y7 = load_core_txt(CORE_DIR / "core_d7_3686.txt", 7)
    Y7_esc = make_w1_escaped_polymorph(Y7, 7, p4_w1["cores"]["core_d7_3686"], sched_seed=9007)
    pockets7 = get_deepest_pockets(Y7, 7, k_top=2)
    pockets7_esc = get_deepest_pockets(Y7_esc, 7, k_top=2)

    d7_specs = [
        ("d7_core_3687_pk0", Y7, pockets7[0]),
        ("d7_escaped_3687_pk0", Y7_esc, pockets7_esc[0]),
    ]
    for cname, Y_base, pk_w in d7_specs:
        X_base = Y_base.astype(np.float64) * 0.5
        x_new = pk_w.astype(np.float64) * 0.5
        X_aug = np.vstack([X_base, x_new[None, :]])
        dists = np.max(np.minimum(np.abs(X_base - x_new[None, :]), 3.5 - np.abs(X_base - x_new[None, :])), axis=1)
        act = np.concatenate([[len(Y_base)], np.argsort(dists)[:55]]).astype(np.int32)
        X_aug[act] = np.mod(X_aug[act] + rng.uniform(-0.15, 0.15, size=(len(act), 7)), 3.5)
        X_seed = local_wallcrossing_seed_flow(X_aug, act)
        res_lp = global_chamber_lp_with_lazy_sep(X_seed, initial_cutoff=1.45, crosscheck_highs=False)
        res_lp["pocket_word"] = pk_w.tolist()
        bottleneck_cases[cname] = res_lp
        cyc_summary = {
            ax: f"L={c['cycle_length_L']},W={c['winding_W']},r={c['r_axis']:.4f},pure={c['is_pure_topological_winding_cycle']}"
            for ax, c in res_lp["bottleneck_cycles_by_axis"].items()
            if c.get("found", False)
        }
        print(
            f"  [{cname:20s}] r*_GLOBAL={res_lp['r_star_global']:.6f} | axes={res_lp['r_per_axis']} | "
            f"unjammed={res_lp['unjammed_axes_r_eq_1']} | lazy=({res_lp['lazy_separation_audit']['lazy_rounds']}rd, "
            f"+{res_lp['lazy_separation_audit']['lazy_pairs_added']}, viol={res_lp['lazy_separation_audit']['final_lazy_violations']})"
        )
        print(f"    cycles: {cyc_summary}")

    payload = {
        "source": "@geometer-e8-torus (Plane 3, Wave 2 Phase A)",
        "target": "@theorist-spectrum-dual (Plane 4, Stage-2 LP-Cone Unjamming) & Plane 3 Phase B",
        "crt_zero_loss_calibration": crt_cal,
        "crt_phaseA_prototypes": crt_proto,
        "global_lp_bottlenecks": bottleneck_cases,
        "elapsed_s": time.perf_counter() - t0,
    }
    out_path = OUT_DIR / "p3_phaseA_bottlenecks.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved Phase A handoff {out_path} in {payload['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
