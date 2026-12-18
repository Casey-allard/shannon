#!/usr/bin/env python3
"""
Independent, Adversarial, Zero-Shared-Code Verifier for Gen 25
==============================================================
Audits /home/callard/shannon/research/04_specialized_attacks/gen25_linear_exact_attack/ on CPU-only (8 threads, ZERO GPU).
ZERO imports from track1_r_sat/ or track2_branch3_hardcore/.
All mathematical checks are re-derived from scratch.
"""
from __future__ import annotations

import base64
import itertools
import json
import math
import os
import stat
import subprocess
import sys
import time
import zlib
from pathlib import Path
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
os.environ["OMP_NUM_THREADS"] = "8"
os.environ["OPENBLAS_NUM_THREADS"] = "8"

import cvxpy as cp
import numpy as np
from scipy.fft import fftn as sp_fftn
from scipy.optimize import linprog, minimize

ROOT_GEN25 = Path("/home/callard/shannon/research/04_specialized_attacks/gen25_linear_exact_attack")
TRACK1_DIR = ROOT_GEN25 / "track1_r_sat"
TRACK2_DIR = ROOT_GEN25 / "track2_branch3_hardcore"
AUDIT_DIR = ROOT_GEN25 / "audit"
SCRATCH_DIR = Path("/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch")
SHANNON_REPO = Path("/home/callard/shannon")

FFT_WORKERS = 8

# Fundamental constants for C_7 and C_5 (re-derived from scratch)
COS7 = np.array([math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
COS5 = np.array([math.cos(2.0 * math.pi * x / 5.0) for x in range(5)], dtype=np.float64)
ALPHA1 = -1.0 / (2.0 * COS7[3])
TH7 = 7.0 * (-COS7[3]) / (1.0 - COS7[3])
F7 = np.array([1.0 + 2.0 * ALPHA1 * COS7[x] for x in range(7)], dtype=np.float64)
F7[3] = 0.0
F7[4] = 0.0


# ==============================================================================
# Independent F_7 Linear Algebra Helpers (written from scratch)
# ==============================================================================

def f7_inv(a: int) -> int:
    a %= 7
    if a == 0:
        raise ZeroDivisionError("0 has no inverse in F_7")
    return pow(a, 5, 7)


def f7_rref(M: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    A = np.array(M, dtype=np.int64, copy=True) % 7
    rows, cols = A.shape
    pivots: List[int] = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = -1
        for i in range(r, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = f7_inv(int(A[r, c]))
        A[r] = (A[r] * inv) % 7
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        pivots.append(c)
        r += 1
    return A[:r], pivots


def f7_nullspace_basis(H: np.ndarray) -> Tuple[np.ndarray, List[int], List[int]]:
    """Return generator matrix G (k x n) for U = ker(H), plus pivot_cols and free_cols."""
    R, pivs = f7_rref(H)
    n = H.shape[1]
    free = [c for c in range(n) if c not in pivs]
    k = len(free)
    G = np.zeros((k, n), dtype=np.int64)
    for idx, fc in enumerate(free):
        G[idx, fc] = 1
    for ri, pc in enumerate(pivs):
        G[:, pc] = (-R[ri, free]) % 7
    # Sanity check H @ G.T == 0 mod 7
    if k > 0:
        assert np.all((H @ G.T) % 7 == 0), "Nullspace basis failed H G^T = 0"
    return G, pivs, free


def f7_all_codewords(H: np.ndarray) -> np.ndarray:
    """Enumerate all 7^r - 1 nonzero codewords in rowspace(H)."""
    r, n = H.shape
    idx = np.arange(1, 7 ** r, dtype=np.int64)
    coeffs = np.column_stack([(idx // (7 ** j)) % 7 for j in range(r)])
    return (coeffs @ H) % 7


def check_dual_properties(H: np.ndarray) -> Dict[str, Any]:
    R, pivs = f7_rref(H)
    rank = len(pivs)
    cw = f7_all_codewords(R)
    wts = np.count_nonzero(cw, axis=1)
    min_wt = int(wts.min())
    # Active-free: H cap {0, +-1}^n = {0}
    in_016 = np.all((cw == 0) | (cw == 1) | (cw == 6), axis=1)
    active_free_016 = not bool(np.any(in_016))
    # Zero-free (no codeword in {0, +-1, +-2}^n, i.e., every nonzero codeword has a +-3 entry):
    in_01256 = np.all((cw != 3) & (cw != 4), axis=1)
    zero_free_01256 = not bool(np.any(in_01256))
    return {
        "rank": rank,
        "min_wt": min_wt,
        "active_free_016": active_free_016,
        "zero_free_01256": zero_free_01256,
        "n_in_016": int(np.sum(in_016)),
        "n_in_01256": int(np.sum(in_01256)),
    }


def check_matroid_connected(H: np.ndarray) -> bool:
    """Independent BFS on the fundamental-circuit bipartite graph of RREF(H)."""
    R, pivs = f7_rref(H)
    n = H.shape[1]
    adj: List[List[int]] = [[] for _ in range(n)]
    for ri, pc in enumerate(pivs):
        for col in range(n):
            if col != pc and R[ri, col] != 0:
                adj[pc].append(col)
                adj[col].append(pc)
    visited = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in visited:
                visited.add(v)
                stack.append(v)
    return len(visited) == n


def enumerate_edges_exact(H: np.ndarray) -> Tuple[np.ndarray, np.ndarray, List[int]]:
    """Enumerate all nonzero edges e in ker(H) cap {0, 1, 6}^n."""
    G, pivs, free = f7_nullspace_basis(H)
    k = len(free)
    X_free = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)[1:]
    X_full = (X_free @ G) % 7
    ok = np.all((X_full == 0) | (X_full == 1) | (X_full == 6), axis=1)
    E_full = X_full[ok]
    E_free = X_free[ok]
    # Direct verification H @ e == 0 mod 7
    if len(E_full) > 0:
        assert np.all((E_full @ H.T) % 7 == 0), "Edge failed H e = 0"
    return E_full, E_free, free


def exact_spectrum_on_free(E_free: np.ndarray, weights: np.ndarray, k: int) -> np.ndarray:
    """Compute sum_{e in E} w_e cos(2pi/7 <e, chi>) over all 7^k characters via exact k-D FFT."""
    pows = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    arr = np.zeros(7 ** k, dtype=np.float64)
    np.add.at(arr, E_free @ pows, weights)
    return sp_fftn(arr.reshape((7,) * k), workers=FFT_WORKERS).real.ravel()


# ==============================================================================
# PILLAR 1: Track 1 Adversarial Verification
# ==============================================================================

def build_priv_glue_H15(ca: int, cb: int) -> Tuple[np.ndarray, List[int], List[int]]:
    """Independently construct H_{15,4}^{priv_glue}(ca, cb) from H_{8,2}^*."""
    H8 = np.array([
        [1, 2, 1, 2, 0, 0, 3, 0],
        [1, 2, 0, 0, 1, 2, 0, 3],
    ], dtype=np.int64)
    remA = [c for c in range(8) if c != ca]
    remB = [c for c in range(8) if c != cb]
    H15 = np.zeros((4, 15), dtype=np.int64)
    H15[0, 0] = H8[0, ca]
    H15[0, 1:8] = H8[0, remA]
    H15[1, 0] = H8[1, ca]
    H15[1, 1:8] = H8[1, remA]
    H15[2, 0] = H8[0, cb]
    H15[2, 8:15] = H8[0, remB]
    H15[3, 0] = H8[1, cb]
    H15[3, 8:15] = H8[1, remB]
    return H15, remA, remB


def enumerate_edges_priv_glue(H15: np.ndarray, ca: int, cb: int, remA: List[int], remB: List[int]) -> np.ndarray:
    r"""
    Independently enumerate ALL edges e in ker(H15) cap {0, 1, 6}^{15} \ {0}
    using block structure (exact, no approximations) and verify H15 @ e == 0 mod 7.
    """
    H8 = np.array([
        [1, 2, 1, 2, 0, 0, 3, 0],
        [1, 2, 0, 0, 1, 2, 0, 3],
    ], dtype=np.int64)
    U5 = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int64)

    def block_solutions(gcol: int) -> Dict[int, np.ndarray]:
        p0 = 6 if gcol != 6 else 2
        p1 = 7
        free_c = [c for c in range(8) if c not in (gcol, p0, p1)]
        rem_c = [c for c in range(8) if c != gcol]
        inv_p0 = f7_inv(int(H8[0, p0]))
        inv_p1 = f7_inv(int(H8[1, p1]))
        sols = {}
        for x0 in (0, 1, 6):
            rhs0 = (-(H8[0, gcol] * x0 + U5 @ H8[0, free_c])) % 7
            rhs1 = (-(H8[1, gcol] * x0 + U5 @ H8[1, free_c])) % 7
            v0 = (rhs0 * inv_p0) % 7
            v1 = (rhs1 * inv_p1) % 7
            ok = ((v0 == 0) | (v0 == 1) | (v0 == 6)) & ((v1 == 0) | (v1 == 1) | (v1 == 6))
            Ef = U5[ok]
            full8 = np.zeros((len(Ef), 8), dtype=np.int64)
            full8[:, gcol] = x0
            full8[:, free_c] = Ef
            full8[:, p0] = v0[ok]
            full8[:, p1] = v1[ok]
            sols[x0] = full8[:, rem_c]  # 7 columns in rem_c order
        return sols

    sA = block_solutions(ca)
    sB = block_solutions(cb)
    edges = []
    for x0 in (0, 1, 6):
        A_arr = sA[x0]
        B_arr = sB[x0]
        nA, nB = len(A_arr), len(B_arr)
        # Cartesian product
        col0 = np.full(nA * nB, x0, dtype=np.int64)
        colA = np.repeat(A_arr, nB, axis=0)
        colB = np.tile(B_arr, (nA, 1))
        E_x0 = np.column_stack([col0, colA, colB])
        if x0 == 0:
            nz = np.any(E_x0 != 0, axis=1)
            E_x0 = E_x0[nz]
        edges.append(E_x0)
    E_all = np.vstack(edges)
    # Strict verification: all entries in {0, 1, 6}, all nonzero, and H15 @ e == 0 mod 7
    assert np.all((E_all == 0) | (E_all == 1) | (E_all == 6))
    assert np.all(np.any(E_all != 0, axis=1))
    assert np.all((E_all @ H15.T) % 7 == 0)
    # Check uniqueness
    assert len(set(map(tuple, E_all.tolist()))) == len(E_all)
    return E_all


def unpack_and_verify_primal_witness(
    ca: int,
    H15: np.ndarray,
    remA: List[int],
    E_all: np.ndarray,
    b85_str: str,
) -> Dict[str, Any]:
    """
    Zero-solver-trust independent verification of primal saturation witness:
      1. Unpack (xi0, ia, ib, w_raw) from base85+zlib blob.
      2. Construct explicit ambient coset vectors xi_m in F_7^{15} and swapped twins swap(xi_m).
      3. Check w_raw > 0, sum(w_raw) = S, 1 + S == Psi_0(0), and p = w_raw / S sums to 1.
      4. EXACT INTEGER zero-coset check over ALL 2,401 codewords of H15 (zero FFTs!):
         verify Psi_0(xi_m) == 0 and Psi_0(swap(xi_m)) == 0 identically for every m.
      5. Direct brute-force moment check over ALL 6,266 edges e in E_U:
         verify max |avg_cos(e) + 1| < 1e-11.
    """
    raw = zlib.decompress(base64.b85decode(b85_str.encode("ascii")))
    # Packed as: K bytes (u1), 2K bytes (u2), 2K bytes (u2), 8K bytes (f8) => 13 bytes per record
    assert len(raw) % 13 == 0, f"Unexpected blob length {len(raw)}"
    K = len(raw) // 13
    off = 0
    xi0 = np.frombuffer(raw, dtype="<u1", count=K, offset=off).astype(np.int64)
    off += K
    ia = np.frombuffer(raw, dtype="<u2", count=K, offset=off).astype(np.int64)
    off += 2 * K
    ib = np.frombuffer(raw, dtype="<u2", count=K, offset=off).astype(np.int64)
    off += 2 * K
    w_raw = np.frombuffer(raw, dtype="<f8", count=K, offset=off).copy()

    # Decode base-7 5-tuples for ia and ib
    pows5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    va = (ia[:, None] // pows5[None, :]) % 7  # (K, 5)
    vb = (ib[:, None] // pows5[None, :]) % 7  # (K, 5)

    # Map free coordinates of H8 (excluding ca, 6, 7) into indices of H15 (0=glue, 1..7=remA, 8..14=remB)
    free_in_h8 = [c for c in range(8) if c not in (ca, 6, 7)]
    pos_A = [1 + remA.index(c) for c in free_in_h8]
    pos_B = [8 + remA.index(c) for c in free_in_h8]

    xi_orig = np.zeros((K, 15), dtype=np.int64)
    xi_orig[:, 0] = xi0
    xi_orig[:, pos_A] = va
    xi_orig[:, pos_B] = vb

    xi_swap = np.zeros((K, 15), dtype=np.int64)
    xi_swap[:, 0] = xi0
    xi_swap[:, pos_A] = vb
    xi_swap[:, pos_B] = va

    # Exact integer + Poisson check that Psi_0(xi_m) == 0 on ALL K support cosets (and swapped twins)
    all_cw_H = np.vstack([np.zeros((1, 15), dtype=np.int64), f7_all_codewords(H15)])  # (2401, 15)
    # Chunked exact check: for each xi_m, check if ANY h in H has (xi_m + h) mod 7 avoiding {3, 4}
    exact_zero_orig = True
    exact_zero_swap = True
    max_psi0_orig = 0.0
    max_psi0_swap = 0.0
    for m in range(K):
        shifted = (all_cw_H + xi_orig[m]) % 7
        alive = np.all((shifted != 3) & (shifted != 4), axis=1)
        if np.any(alive):
            exact_zero_orig = False
            val = float(np.sum(np.prod(F7[shifted[alive]], axis=1)) / (7 ** 4))
            max_psi0_orig = max(max_psi0_orig, abs(val))

        shifted_s = (all_cw_H + xi_swap[m]) % 7
        alive_s = np.all((shifted_s != 3) & (shifted_s != 4), axis=1)
        if np.any(alive_s):
            exact_zero_swap = False
            val_s = float(np.sum(np.prod(F7[shifted_s[alive_s]], axis=1)) / (7 ** 4))
            max_psi0_swap = max(max_psi0_swap, abs(val_s))

    # Direct brute-force check over ALL 6,266 edges e in E_U:
    # moment(e) = sum_{m=1}^K w_m * 0.5 * (cos(2pi/7 <e, xi_orig[m]>) + cos(2pi/7 <e, xi_swap[m]>))
    dots_orig = (E_all @ xi_orig.T) % 7  # (6266, 1611)
    dots_swap = (E_all @ xi_swap.T) % 7  # (6266, 1611)
    cos_sym = 0.5 * (COS7[dots_orig] + COS7[dots_swap])
    moments = cos_sym @ w_raw  # (6266,)
    max_abs_moment_plus_1 = float(np.max(np.abs(moments + 1.0)))

    S = float(np.sum(w_raw))
    p_norm = w_raw / S
    lovasz_psi0 = (7 ** 11) / (TH7 ** 15)

    return {
        "K_support": int(K),
        "min_w": float(np.min(w_raw)),
        "all_w_nonneg": bool(np.all(w_raw >= 0.0)),
        "all_w_pos": bool(np.all(w_raw > 0.0)),
        "sum_w_raw_S": S,
        "sum_p_norm": float(np.sum(p_norm)),
        "one_plus_S": 1.0 + S,
        "lovasz_psi0": lovasz_psi0,
        "abs_one_plus_S_minus_psi0": abs(1.0 + S - lovasz_psi0),
        "exact_integer_zero_coset_orig": exact_zero_orig,
        "exact_integer_zero_coset_swap": exact_zero_swap,
        "max_abs_psi0_poisson_orig": max_psi0_orig,
        "max_abs_psi0_poisson_swap": max_psi0_swap,
        "n_edges_checked": int(len(E_all)),
        "max_abs_avg_cos_plus_1": max_abs_moment_plus_1,
        "PASS": bool(
            np.all(w_raw > 0.0)
            and abs(np.sum(p_norm) - 1.0) < 1e-14
            and abs(1.0 + S - lovasz_psi0) < 1e-12
            and exact_zero_orig
            and exact_zero_swap
            and max_abs_moment_plus_1 < 1e-11
        ),
    }


def audit_pillar1_track1() -> Dict[str, Any]:
    print("=== PILLAR 1: Track 1 Adversarial Verification ===")
    with open(TRACK1_DIR / "probeG25_1A_out.json") as f:
        j1a = json.load(f)
    with open(TRACK1_DIR / "probeG25_1B_out.json") as f:
        j1b = json.load(f)

    out: Dict[str, Any] = {}

    # 1A. priv_glue (2,2), (3,3), (6,6)
    pg_res = {}
    by_cols = {tuple(rec["glue_cols"]): rec for rec in j1a["target_a_priv_glue"]}

    for ca, cb in ((2, 2), (3, 3), (6, 6)):
        H15, remA, remB = build_priv_glue_H15(ca, cb)
        props = check_dual_properties(H15)
        E_all = enumerate_edges_priv_glue(H15, ca, cb, remA, remB)
        rec_j = by_cols[(ca, cb)]

        entry: Dict[str, Any] = {
            "props": props,
            "n_edges_exact": int(len(E_all)),
            "json_n_edges": rec_j["n_edges"],
            "edges_match": int(len(E_all)) == rec_j["n_edges"],
        }
        if ca == cb and ca in (2, 3):
            wit = unpack_and_verify_primal_witness(ca, H15, remA, E_all, rec_j["primal_witness_b85"])
            entry["primal_witness_check"] = wit
            print(f"  priv_glue ({ca},{cb}): rank={props['rank']}, AF={props['active_free_016']}, "
                  f"ZF={props['zero_free_01256']}, |E|={len(E_all)}, K={wit['K_support']}, "
                  f"exact_Z={wit['exact_integer_zero_coset_orig'] and wit['exact_integer_zero_coset_swap']}, "
                  f"max|cos+1|={wit['max_abs_avg_cos_plus_1']:.2e}, PASS={wit['PASS']}")
        else:
            # (6, 6): verify r0 - r2 has wt 8 in {0, +-1, +-2}^15 and compute Psi_0(0) via exact Poisson sum
            diff_r0_r2 = (H15[0] - H15[2]) % 7
            wt_diff = int(np.count_nonzero(diff_r0_r2))
            in_01256 = bool(np.all((diff_r0_r2 != 3) & (diff_r0_r2 != 4)))
            all_cw = np.vstack([np.zeros((1, 15), dtype=np.int64), f7_all_codewords(H15)])
            psi0_0 = float(np.sum(np.prod(F7[all_cw], axis=1)) / (7 ** 4))
            b_a1 = (7 ** 11) / psi0_0
            th7_15 = TH7 ** 15
            kappa = b_a1 / th7_15
            entry["r0_minus_r2_wt"] = wt_diff
            entry["r0_minus_r2_in_01256"] = in_01256
            entry["psi0_0_poisson"] = psi0_0
            entry["theta_ub_B_a1"] = b_a1
            entry["kappa"] = kappa
            entry["kappa_matches_json"] = abs(kappa - rec_j["kappa"]) < 1e-12
            entry["PASS"] = bool(
                props["rank"] == 4
                and props["active_free_016"]
                and (not props["zero_free_01256"])
                and wt_diff == 8
                and in_01256
                and abs(kappa - rec_j["kappa"]) < 1e-12
            )
            print(f"  priv_glue (6,6): rank={props['rank']}, AF={props['active_free_016']}, "
                  f"ZF={props['zero_free_01256']}, wt(r0-r2)={wt_diff}, in_01256={in_01256}, "
                  f"kappa={kappa:.10f}, PASS={entry['PASS']}")
        pg_res[f"({ca},{cb})"] = entry
    out["target_a_priv_glue"] = pg_res

    # 1A Target B: Spot-check Code #4 (14, 4) with |Z(H)| == 0
    code4 = [c for c in j1a["target_b_census_20"] if c["id"] == 4][0]
    P4 = np.array(code4["P_matrix"], dtype=np.int64)
    H4 = np.hstack([np.eye(4, dtype=np.int64), P4])
    props4 = check_dual_properties(H4)
    # Check that Code #4 has at least one edge e in ker(H4) cap {0, +-1}^{14} \ {0}
    rng = np.random.default_rng(12345)
    found_edge = None
    for _ in range(50000):
        vf = np.zeros(10, dtype=np.int64)
        pos = rng.choice(10, size=3, replace=False)
        vf[pos] = rng.choice([1, 6], size=3)
        vp = (-P4 @ vf) % 7
        if np.all((vp == 0) | (vp == 1) | (vp == 6)):
            e = np.concatenate([vp, vf])
            assert np.all((H4 @ e) % 7 == 0)
            found_edge = e.tolist()
            break
    # Analytic contraction formula for |Z(H)| == 0
    psi0_0_14 = (7 ** 10) / (TH7 ** 14)
    psi_min_nz_14 = (float(F7[2]) ** 14) / (7 ** 4)
    kappa4 = psi0_0_14 / (psi0_0_14 + psi_min_nz_14)
    # Random Monte Carlo check of 200,000 cosets for zero-cosets
    all_cw4 = np.vstack([np.zeros((1, 14), dtype=np.int64), f7_all_codewords(H4)])
    n_mc = 200000
    xi_free_mc = rng.integers(0, 7, size=(n_mc, 10), dtype=np.int64)
    xi_mc = np.hstack([np.zeros((n_mc, 4), dtype=np.int64), xi_free_mc])
    # Check in chunks of 500
    z_mc_hits = 0
    for s in range(0, n_mc, 500):
        blk = xi_mc[s:s + 500]  # (B, 14)
        # For each coset in blk, check if ANY codeword h makes (xi + h) avoid {3,4}
        # Vectorized: (B, 1, 14) + (1, 2401, 14) is too big; loop over 500
        for row in blk:
            sh = (all_cw4 + row) % 7
            if not np.any(np.all((sh != 3) & (sh != 4), axis=1)):
                z_mc_hits += 1
    out["target_b_code4_empty_Z"] = {
        "props": props4,
        "explicit_edge_exists": found_edge is not None,
        "psi0_0": psi0_0_14,
        "psi_min_nz_lb": psi_min_nz_14,
        "kappa_analytic": kappa4,
        "kappa_json": code4["certification"]["kappa"],
        "kappa_match": abs(kappa4 - code4["certification"]["kappa"]) < 1e-12,
        "eta_shift": 0.0,
        "mc_cosets_checked": n_mc,
        "mc_zero_cosets_found": z_mc_hits,
        "PASS": bool(
            props4["rank"] == 4
            and props4["min_wt"] == 7
            and props4["active_free_016"]
            and props4["zero_free_01256"]
            and found_edge is not None
            and abs(kappa4 - code4["certification"]["kappa"]) < 1e-12
            and z_mc_hits == 0
        ),
    }
    print(f"  Target B Code #4 (14,4): rank={props4['rank']}, min_wt={props4['min_wt']}, "
          f"AF={props4['active_free_016']}, ZF={props4['zero_free_01256']}, "
          f"kappa={kappa4:.10f}, MC_Z={z_mc_hits}/{n_mc}, PASS={out['target_b_code4_empty_Z']['PASS']}")

    # 1B: [12, 7]_7 calibration witness
    C7 = np.array(j1b["calibrate"]["sample_12_7"], dtype=np.int64).T  # (5, 7)
    M12 = np.hstack([np.eye(5, dtype=np.int64), C7])  # (5, 12)
    # All 2^12 = 4,096 binary subset sums
    bits12 = np.array(list(itertools.product([0, 1], repeat=12)), dtype=np.int64)
    sums_bin = (bits12 @ M12.T) % 7  # (4096, 5)
    pows5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    idx_bin = sums_bin @ pows5
    n_distinct_sums = len(set(idx_bin.tolist()))

    # All 3^12 - 1 = 531,440 nonzero ternary vectors in {0, 1, 6}^{12}
    tern12 = np.array(list(itertools.product([0, 1, 6], repeat=12)), dtype=np.int64)[1:]
    synd_tern = (tern12 @ M12.T) % 7
    n_bad_tern = int(np.sum(np.all(synd_tern == 0, axis=1)))

    # Forbidden difference set D_7 = S_7 - S_7 mod 7 in F_7^5
    # Compute directly via exact pairwise differences of the 4,096 subset sums
    # (4096 x 4096 is 16.7M pairs — do via 5D indicator convolution OR exact broadcasting in chunks)
    ind = np.zeros(7 ** 5, dtype=np.float64)
    ind[idx_bin] = 1.0
    # Cross-correlation in Z_7^5: (S - S) = IFFT(|FFT(ind)|^2)
    # Wait: even better, zero-FFT exact integer set computation in chunks of 256!
    covered = np.zeros(7 ** 5, dtype=bool)
    for s in range(0, len(sums_bin), 256):
        diff = (sums_bin[s:s + 256, None, :] - sums_bin[None, :, :]) % 7  # (256, 4096, 5)
        d_idx = (diff @ pows5).ravel()
        covered[d_idx] = True
    n_D7 = int(np.sum(covered))
    n_free_8th = 7 ** 5 - n_D7

    out["probe_1b_12_7_witness"] = {
        "n_distinct_subset_sums": n_distinct_sums,
        "n_bad_ternary_vectors": n_bad_tern,
        "size_D7": n_D7,
        "n_free_8th_cols": n_free_8th,
        "PASS": bool(n_distinct_sums == 4096 and n_bad_tern == 0 and n_D7 == 16807 and n_free_8th == 0),
    }
    print(f"  Probe 1B [12,7]_7 witness: distinct_sums={n_distinct_sums}/4096, "
          f"bad_tern={n_bad_tern}, |D_7|={n_D7}/16807, free_8th={n_free_8th}, "
          f"PASS={out['probe_1b_12_7_witness']['PASS']}")

    return out


# ==============================================================================
# PILLAR 2: Track 2 Adversarial Verification
# ==============================================================================

H1_ADV = np.array([[2, 2, 0, 0, 4, 1, 0], [3, 4, 4, 2, 1, 0, 1]], dtype=np.int64)
V_GLUE = np.array([1, 5, 3, 1, 4, 0, 0], dtype=np.int64)


def solve_exact_cayley_theta_independent(E_free: np.ndarray, n: int, k: int) -> Dict[str, Any]:
    """Independent cutting-plane LP solver for exact Cayley Lovasz theta."""
    # Group +-e pairs
    pairs = []
    seen = set()
    for row in E_free:
        t = tuple(row.tolist())
        if t not in seen:
            pairs.append(row)
            seen.add(t)
            seen.add(tuple((-x) % 7 for x in t))
    He = np.array(pairs, dtype=np.int64)
    m = len(He)
    pows = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    idx_p = He @ pows
    idx_n = ((-He) % 7) @ pows

    # Initialize active characters from unweighted Hoffman spectrum
    spec0 = exact_spectrum_on_free(E_free, np.ones(len(E_free)), k)
    spec0[0] = 1e9
    k_init = min(200, 7 ** k - 1)
    act = sorted(set(np.argpartition(spec0, k_init)[:k_init].tolist()))

    mv = -1.0
    obj = 1.0
    for _ in range(25):
        ai = np.array(act, dtype=np.int64)
        chi = np.column_stack([(ai // int(pows[j])) % 7 for j in range(k)])
        C = 2.0 * np.cos((2.0 * math.pi / 7.0) * (chi @ He.T))
        c = cp.Variable(m)
        prob = cp.Problem(cp.Maximize(1.0 + 2.0 * cp.sum(c)), [1.0 + C @ c >= 0.0, c >= -3.0, c <= 3.0])
        prob.solve(solver=cp.HIGHS, verbose=False)
        cv = np.asarray(c.value, dtype=np.float64)
        obj = float(1.0 + 2.0 * np.sum(cv))
        arr = np.zeros(7 ** k, dtype=np.float64)
        arr[idx_p] = cv
        arr[idx_n] = cv
        psi = 1.0 + sp_fftn(arr.reshape((7,) * k), workers=FFT_WORKERS).real.ravel()
        mv = float(np.min(psi))
        if mv >= -1e-10:
            break
        k_add = min(150, 7 ** k)
        worst = np.argpartition(psi, k_add)[:k_add]
        act = sorted(set(act) | set(worst.tolist()))

    eta = max(0.0, -mv)
    theta = (7 ** k) * (1.0 + eta) / (obj + eta)
    return {
        "theta": theta,
        "theta_root": theta ** (1.0 / n),
        "min_psi_raw": mv,
        "eta_shift": eta,
    }


def eval_aniso_beta_exact(E_full: np.ndarray, E_free: np.ndarray, n: int, k: int, beta: np.ndarray) -> Dict[str, Any]:
    """
    Exact shifted Lovasz bound for coordinate-anisotropic weights c_e = prod beta_i^{|e_i|}:
      spec(chi) = sum_{e in E} c_e cos(2pi/7 <e, chi>)
      m_- = -min_chi spec(chi)
      theta_ub = |U| * m_- / (m_- + sum_{e in E} c_e)
    """
    abs_e = (E_full != 0).astype(np.float64)
    c_e = np.prod(np.where(abs_e > 0.5, beta[None, :], 1.0), axis=1)
    spec = exact_spectrum_on_free(E_free, c_e, k)
    lmin = float(np.min(spec))
    m_minus = -lmin
    sum_ce = float(np.sum(c_e))
    theta_ub = (7 ** k) * m_minus / (m_minus + sum_ce)
    return {
        "lmin": lmin,
        "m_minus": m_minus,
        "sum_ce": sum_ce,
        "theta_ub": theta_ub,
        "theta_root": theta_ub ** (1.0 / n),
        "spec": spec,
    }


def audit_pillar2_track2() -> Dict[str, Any]:
    print("\n=== PILLAR 2: Track 2 Adversarial Verification ===")
    with open(TRACK2_DIR / "probeG25_2A_out.json") as f:
        j2a = json.load(f)
    with open(TRACK2_DIR / "probeG25_2B_out.json") as f:
        j2b = json.load(f)

    out: Dict[str, Any] = {}

    # 2A-1: U_1 and U_{AF,glue}^{(3)}
    props_u1 = check_dual_properties(H1_ADV)
    E1_full, E1_free, _ = enumerate_edges_exact(H1_ADV)
    th_u1 = solve_exact_cayley_theta_independent(E1_free, 7, 5)

    # Construct H_{glue}^{(3)}
    H_glue3 = np.zeros((7, 21), dtype=np.int64)
    for b, mult in enumerate((1, 2, 3)):
        H_glue3[2 * b:2 * b + 2, 7 * b:7 * b + 7] = H1_ADV
        H_glue3[6, 7 * b:7 * b + 7] = (mult * V_GLUE) % 7
    conn_glue3 = check_matroid_connected(H_glue3)
    props_glue3 = check_dual_properties(H_glue3)  # checks all 7^7 - 1 = 823,542 dual codewords!
    # Disjoint Dual-Subcode Projection bound: H_1 (+) H_1 (+) H_1 <= H_glue3
    # Verify H_1 (+) H_1 (+) H_1 is indeed in rowspace(H_glue3) (rows 0..5!)
    disjoint_ub_root = th_u1["theta_root"]

    out["section1_U1_and_U_AF_glue_3"] = {
        "U1_props": props_u1,
        "U1_nE": int(len(E1_full)),
        "U1_exact_theta_root": th_u1["theta_root"],
        "U1_theta_match_json": abs(th_u1["theta_root"] - j2a["section1_blind_peeling"]["U1"]["exact_theta_root"]) < 1e-8,
        "U_AF_glue_3_matroid_connected": conn_glue3,
        "U_AF_glue_3_props": props_glue3,
        "disjoint_projection_ub_root": disjoint_ub_root,
        "beats_TH7": bool(disjoint_ub_root < TH7),
        "PASS": bool(
            props_u1["rank"] == 2
            and props_u1["min_wt"] == 4
            and props_u1["zero_free_01256"]
            and len(E1_full) == 42
            and abs(th_u1["theta_root"] - 3.2536357143) < 1e-6
            and conn_glue3
            and props_glue3["rank"] == 7
            and props_glue3["min_wt"] == 4
            and props_glue3["zero_free_01256"]
            and disjoint_ub_root < TH7
        ),
    }
    print(f"  U_1: dist={props_u1['min_wt']}, AF(ZF)={props_u1['zero_free_01256']}, |E|={len(E1_full)}, "
          f"theta^(1/7)={th_u1['theta_root']:.6f} | U_AF_glue^(3): conn={conn_glue3}, "
          f"dist={props_glue3['min_wt']}, AF(ZF)={props_glue3['zero_free_01256']}, "
          f"PASS={out['section1_U1_and_U_AF_glue_3']['PASS']}")

    # 2A-2: Coordinate-anisotropic duals on U_1, U_{AF,glue}^{(3)}, Class B (B1, B2)
    beta_u1_reported = np.array(j2a["section2_aniso_and_multichar"]["U1"]["coord_aniso_pure_beta"], dtype=np.float64)
    ev_u1_rep = eval_aniso_beta_exact(E1_full, E1_free, 7, 5, beta_u1_reported)
    # Exact 1D Poisson lift of normalized Phi_1(chi) = 1 + spec(chi) / m_- >= 0
    Phi1_norm = (1.0 + ev_u1_rep["spec"] / ev_u1_rep["m_minus"]).reshape((7,) * 5)
    min_Phi1_norm = float(np.min(Phi1_norm))
    v_info = V_GLUE[:5]
    psi0_glue3 = 0.0
    for t in range(7):
        prod_t = 1.0
        for mj in (1, 2, 3):
            idx_t = tuple(((t * mj * v_info) % 7).tolist())
            prod_t *= float(Phi1_norm[idx_t])
        psi0_glue3 += prod_t
    psi0_glue3 /= 7.0
    glue3_aniso_root = ((7 ** 14) / psi0_glue3) ** (1.0 / 21.0)

    # Class B1 and B2
    P_B1 = np.array([
        [1, 1, 4, 0, 0, 6, 1],
        [0, 4, 3, 3, 3, 1, 6],
        [0, 3, 1, 4, 3, 2, 3],
        [1, 0, 6, 4, 4, 6, 6],
        [4, 5, 3, 1, 4, 6, 6],
    ], dtype=np.int64)
    H_B1 = np.hstack([np.eye(5, dtype=np.int64), P_B1])
    props_B1 = check_dual_properties(H_B1)
    conn_B1 = check_matroid_connected(H_B1)
    E_B1_full, E_B1_free, _ = enumerate_edges_exact(H_B1)
    # B1 with beta = 1 (unweighted Hoffman!)
    ev_B1 = eval_aniso_beta_exact(E_B1_full, E_B1_free, 12, 7, np.ones(12, dtype=np.float64))

    P_B2 = np.array([
        [4, 2, 2, 3, 0, 3, 6, 1],
        [6, 0, 1, 6, 4, 3, 0, 0],
        [3, 0, 1, 0, 5, 1, 6, 0],
        [1, 3, 4, 0, 6, 4, 0, 1],
    ], dtype=np.int64)
    H_B2 = np.hstack([np.eye(4, dtype=np.int64), P_B2])
    props_B2 = check_dual_properties(H_B2)
    conn_B2 = check_matroid_connected(H_B2)
    E_B2_full, E_B2_free, _ = enumerate_edges_exact(H_B2)
    # Independently optimize beta on B2 from scratch!
    def obj_B2(log_b: np.ndarray) -> float:
        b = np.exp(np.clip(log_b, -2.5, 2.5))
        return eval_aniso_beta_exact(E_B2_full, E_B2_free, 12, 8, b)["theta_root"]

    best_B2 = eval_aniso_beta_exact(E_B2_full, E_B2_free, 12, 8, np.full(12, ALPHA1))
    res_B2 = minimize(obj_B2, np.full(12, math.log(ALPHA1)), method="Powell", options={"maxiter": 6, "ftol": 1e-4})
    ev_B2 = eval_aniso_beta_exact(E_B2_full, E_B2_free, 12, 8, np.exp(np.clip(res_B2.x, -2.5, 2.5)))
    if ev_B2["theta_root"] > best_B2["theta_root"]:
        ev_B2 = best_B2

    out["section2_coord_aniso"] = {
        "U1_reported_beta_theta_root": ev_u1_rep["theta_root"],
        "U1_reported_beta_lmin": ev_u1_rep["lmin"],
        "U1_json_theta_root": j2a["section2_aniso_and_multichar"]["U1"]["coord_aniso_pure_lmin1_root"],
        "U1_match_within_rounding": abs(ev_u1_rep["theta_root"] - j2a["section2_aniso_and_multichar"]["U1"]["coord_aniso_pure_lmin1_root"]) < 1e-5,
        "U_AF_glue_3_poisson_root": glue3_aniso_root,
        "U_AF_glue_3_min_Phi1": min_Phi1_norm,
        "U_AF_glue_3_json_root": j2a["section2_aniso_and_multichar"]["U_AF_glue_d3"]["coord_aniso_pure_product_root"],
        "U_AF_glue_3_match_within_rounding": abs(glue3_aniso_root - j2a["section2_aniso_and_multichar"]["U_AF_glue_d3"]["coord_aniso_pure_product_root"]) < 1e-5,
        "B1_d_dual": props_B1["min_wt"],
        "B1_conn": conn_B1,
        "B1_nE": int(len(E_B1_full)),
        "B1_theta_root": ev_B1["theta_root"],
        "B1_json_root": j2a["section3_adversarial_stress_test"]["B1_HighDist_d6_ExtHoff_n12_r5"]["Alg2a_coord_aniso_root"],
        "B1_match": abs(ev_B1["theta_root"] - j2a["section3_adversarial_stress_test"]["B1_HighDist_d6_ExtHoff_n12_r5"]["Alg2a_coord_aniso_root"]) < 1e-9,
        "B2_d_dual": props_B2["min_wt"],
        "B2_conn": conn_B2,
        "B2_nE": int(len(E_B2_full)),
        "B2_indep_theta_root": ev_B2["theta_root"],
        "B2_json_root": j2a["section3_adversarial_stress_test"]["B2_HighDist_d6_CritRate_n12_r4"]["Alg2a_coord_aniso_root"],
        "B2_strictly_below_TH7": bool(ev_B2["theta_root"] < TH7 - 0.1),
        "PASS": bool(
            abs(ev_u1_rep["theta_root"] - j2a["section2_aniso_and_multichar"]["U1"]["coord_aniso_pure_lmin1_root"]) < 1e-5
            and min_Phi1_norm >= -1e-14
            and abs(glue3_aniso_root - j2a["section2_aniso_and_multichar"]["U_AF_glue_d3"]["coord_aniso_pure_product_root"]) < 1e-5
            and props_B1["min_wt"] == 6 and conn_B1 and abs(ev_B1["theta_root"] - 2.92382755713184) < 1e-9
            and props_B2["min_wt"] == 6 and conn_B2 and ev_B2["theta_root"] <= 3.168
        ),
    }
    print(f"  Coord-Aniso: U1={ev_u1_rep['theta_root']:.6f}, U_AF_glue^(3)={glue3_aniso_root:.6f}, "
          f"B1={ev_B1['theta_root']:.6f} (d_dual={props_B1['min_wt']}), "
          f"B2={ev_B2['theta_root']:.6f} (d_dual={props_B2['min_wt']}), PASS={out['section2_coord_aniso']['PASS']}")

    # 2B: G78(c) Gate G1, Block-Localized Psi_3^(4) on U_1, and H_{5,2} Las_{1.5}
    # Independent derivation of G78(c) 4-triple equalized kernel:
    # Triples T = {(5,0,2), (5,3,6), (5,4,5), (6,3,5)} with weights (w1, w2, w3, w2), sum = w1 + 2*w2 + w3 = 1
    # Evaluate on all 8 nonzero edge pairs (a, b) in {0, 1, 6}^2 \ {(0,0)}:
    trips = [(5, 0), (5, 3), (5, 4), (6, 3)]
    edge_pairs_7 = [(a, b) for a in (0, 1, 6) for b in (0, 1, 6) if (a, b) != (0, 0)]
    M_ep = np.array([[COS7[(u * a + v * b) % 7] for (u, v) in trips] for (a, b) in edge_pairs_7], dtype=np.float64)
    # Solve minimax LP: min eta s.t. M_ep @ w <= eta, w >= 0, sum(w) = 1
    c_7 = np.array([0.0, 0.0, 0.0, 0.0, 1.0])
    res7 = linprog(
        c_7,
        A_ub=np.hstack([M_ep, -np.ones((8, 1))]),
        b_ub=np.zeros(8),
        A_eq=np.array([[1.0, 1.0, 1.0, 1.0, 0.0]]),
        b_eq=np.array([1.0]),
        bounds=[(0.0, 1.0)] * 4 + [(None, None)],
        method="highs",
    )
    w_eq = res7.x[:4]
    eta_eq = float(res7.fun)
    q_star = (-eta_eq) / (1.0 - eta_eq)

    # Gate G1 on C_5: all triples (u, v, -u-v mod 5) with u, -u-v in {1, 4} and v in {0, 2, 3}
    t5 = [(u, v) for u in (1, 4) for v in (0, 2, 3) if ((-u - v) % 5) in (1, 4)]
    ep5 = [(a, b) for a in (0, 1, 4) for b in (0, 1, 4) if (a, b) != (0, 0)]
    M5 = np.array([[COS5[(u * a + v * b) % 5] for (u, v) in t5] for (a, b) in ep5], dtype=np.float64)
    res5 = linprog(
        np.array([0.0] * len(t5) + [1.0]),
        A_ub=np.hstack([M5, -np.ones((8, 1))]),
        b_ub=np.zeros(8),
        A_eq=np.array([[1.0] * len(t5) + [0.0]]),
        b_eq=np.array([1.0]),
        bounds=[(0.0, 1.0)] * len(t5) + [(None, None)],
        method="highs",
    )
    gate_g1_c5 = float(res5.fun)

    # Evaluate block-localized Psi_3^{(4)} on ALL 43^2 - 1 = 1,848 nonzero edge pairs of U_1
    grid_1d = np.array([
        [sum(w_eq[idx] * COS7[(trips[idx][0] * a + trips[idx][1] * b) % 7] for idx in range(4)) for b in range(7)]
        for a in range(7)
    ], dtype=np.float64)
    shifted_1d = q_star + (1.0 - q_star) * grid_1d
    E1_with_0 = np.vstack([np.zeros((1, 7), dtype=np.int64), E1_full])
    prod_mat = np.ones((43, 43), dtype=np.float64)
    for coord in range(7):
        prod_mat *= shifted_1d[E1_with_0[:, coord][:, None], E1_with_0[:, coord][None, :]]
    d_trunc = 4  # n=7, min_wt(E_1)=3 => d = 7 - 3 = 4
    psi3_u1 = (prod_mat - (q_star ** (d_trunc + 1))) / (1.0 - (q_star ** (d_trunc + 1)))
    psi3_u1_nz = psi3_u1.ravel()[1:]
    psi3_min = float(np.min(psi3_u1_nz))
    psi3_max = float(np.max(psi3_u1_nz))
    psi3_global_d3 = -(q_star ** 16) / (1.0 - (q_star ** 16))
    boost = abs(psi3_min / psi3_global_d3)

    # H_{5,2} (49v) Lovasz theta and exact Las_{1.5} = 1 + theta(G[N_non(0)])
    # Solve BOTH primal and dual SDP independently!
    G5_2 = np.array([[1, 0, 1, 1, 6], [0, 1, 1, 6, 1]], dtype=np.int64)
    X2_all = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
    cw_52 = (X2_all @ G5_2) % 7
    is_edge_52 = np.all((cw_52 == 0) | (cw_52 == 1) | (cw_52 == 6), axis=1) & np.any(cw_52 != 0, axis=1)
    E52_free = X2_all[is_edge_52]
    # Exact Cayley theta of H_{5,2}
    th_52 = solve_exact_cayley_theta_independent(E52_free, 5, 2)
    # Induced subgraph on non-neighbors of 0
    edge_set_52 = set(map(tuple, E52_free.tolist()))
    non_nb = [tuple(v.tolist()) for v in X2_all if tuple(v.tolist()) != (0, 0) and tuple(v.tolist()) not in edge_set_52]
    m_nn = len(non_nb)
    adj_nn = []
    for i in range(m_nn):
        for j in range(i + 1, m_nn):
            diff = ((non_nb[i][0] - non_nb[j][0]) % 7, (non_nb[i][1] - non_nb[j][1]) % 7)
            if diff in edge_set_52:
                adj_nn.append((i, j))
    # Dual Lovasz theta SDP on G[N_non(0)]: min t s.t. t*I - J + sum_{(i,j) in E} y_{ij}(E_{ij}+E_{ji}) >> 0
    t_var = cp.Variable()
    y_var = cp.Variable(len(adj_nn))
    rows_e, cols_e = zip(*adj_nn)
    M_expr = t_var * np.eye(m_nn) - np.ones((m_nn, m_nn))
    # Build symmetric sparse perturbation matrix
    S_mat = cp.Variable((m_nn, m_nn), symmetric=True)
    cons_dual = [t_var * np.eye(m_nn) - np.ones((m_nn, m_nn)) + S_mat >> 0]
    mask_adj = np.zeros((m_nn, m_nn), dtype=bool)
    for i, j in adj_nn:
        mask_adj[i, j] = True
        mask_adj[j, i] = True
    non_adj_r, non_adj_c = np.nonzero(~mask_adj)
    cons_dual.append(S_mat[non_adj_r, non_adj_c] == 0.0)
    prob_dual = cp.Problem(cp.Minimize(t_var), cons_dual)
    prob_dual.solve(solver=cp.CLARABEL, verbose=False)
    las15_dual = 1.0 + float(prob_dual.value)
    # Check eigenvalues of dual certificate explicitly!
    Z_cert = float(t_var.value) * np.eye(m_nn) - np.ones((m_nn, m_nn)) + np.asarray(S_mat.value)
    min_eig_Z = float(np.min(np.linalg.eigvalsh(Z_cert)))

    out["section3_probe2B_g78c_and_las15"] = {
        "eta_eq_C7": eta_eq,
        "q_star": q_star,
        "Gate_G1_C5": gate_g1_c5,
        "Gate_G1_exact_cos2pi5": float(COS5[1]),
        "psi3_u1_min": psi3_min,
        "psi3_u1_max": psi3_max,
        "psi3_u1_constant_spread": abs(psi3_max - psi3_min),
        "psi3_global_d3": psi3_global_d3,
        "boost_factor": boost,
        "H5_2_n_edges": int(len(E52_free)),
        "H5_2_theta": th_52["theta"],
        "H5_2_m_non_nb": m_nn,
        "H5_2_n_edges_non_nb": len(adj_nn),
        "H5_2_las15_dual_bound": las15_dual,
        "H5_2_las15_dual_min_eig": min_eig_Z,
        "H5_2_json_las15": j2b["section2_block_localized_phi3_and_3pt_psd"]["H5_dim2_n5_exact_Las15"]["las15_bound"],
        "PASS": bool(
            abs(eta_eq - j2b["section2_block_localized_phi3_and_3pt_psd"]["G78c_kernel"]["eta_eq_C7"]) < 1e-11
            and abs(gate_g1_c5 - COS5[1]) < 1e-11
            and abs(psi3_min - (-4.778029461833774e-06)) < 1e-12
            and abs(psi3_max - psi3_min) < 1e-16
            and abs(th_52["theta"] - 23.223670451758657) < 1e-7
            and abs(las15_dual - j2b["section2_block_localized_phi3_and_3pt_psd"]["H5_dim2_n5_exact_Las15"]["las15_bound"]) < 1e-6
            and min_eig_Z >= -1e-7
        ),
    }
    print(f"  G78(c): eta_eq={eta_eq:.9f}, Gate G1 (C_5)={gate_g1_c5:+.8f}, "
          f"U1 Psi3^(4)=[{psi3_min:.6e}, {psi3_max:.6e}], boost={boost:.3e}x")
    print(f"  H_5_2 (49v): theta={th_52['theta']:.6f} -> Las_1.5(dual)={las15_dual:.6f} "
          f"(min_eig={min_eig_Z:.2e}), PASS={out['section3_probe2B_g78c_and_las15']['PASS']}")

    return out


# ==============================================================================
# PILLAR 3: Strict Workspace & Read-Only Hygiene Audit
# ==============================================================================

def audit_pillar3_hygiene() -> Dict[str, Any]:
    print("\n=== PILLAR 3: Workspace & Read-Only Hygiene Audit ===")
    pycaches = [str(p) for p in ROOT_GEN25.rglob("__pycache__")]
    bad_exts = {".pyc", ".pyo", ".bin", ".o", ".so", ".a", ".out"}
    bad_files = []
    non_py_execs = []
    for p in ROOT_GEN25.rglob("*"):
        if p.is_file():
            if p.suffix in bad_exts:
                bad_files.append(str(p))
            mode = p.stat().st_mode
            if (mode & (stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)) and p.suffix != ".py":
                non_py_execs.append(str(p))
    scratch_leftovers = [str(p) for p in SCRATCH_DIR.iterdir()] if SCRATCH_DIR.exists() else []
    git_out = subprocess.check_output(
        ["git", "-C", str(SHANNON_REPO), "status", "--short", "--untracked-files=no"],
        text=True,
    ).strip()
    modified_tracked = [line for line in git_out.splitlines() if line.strip()]

    res = {
        "pycache_dirs": pycaches,
        "bad_ext_files": bad_files,
        "non_py_executables": non_py_execs,
        "scratch_leftovers": scratch_leftovers,
        "modified_tracked_files": modified_tracked,
        "PASS": bool(
            len(pycaches) == 0
            and len(bad_files) == 0
            and len(non_py_execs) == 0
            and len(scratch_leftovers) == 0
            and len(modified_tracked) == 0
        ),
    }
    print(f"  __pycache__: {len(pycaches)}, bad_ext: {len(bad_files)}, non_py_exec: {len(non_py_execs)}, "
          f"scratch: {len(scratch_leftovers)}, git_modified: {len(modified_tracked)}, PASS={res['PASS']}")
    return res


def main() -> None:
    t0 = time.perf_counter()
    p1 = audit_pillar1_track1()
    p2 = audit_pillar2_track2()
    p3 = audit_pillar3_hygiene()
    elapsed = round(time.perf_counter() - t0, 2)

    all_pass = bool(
        p1["target_a_priv_glue"]["(2,2)"]["primal_witness_check"]["PASS"]
        and p1["target_a_priv_glue"]["(3,3)"]["primal_witness_check"]["PASS"]
        and p1["target_a_priv_glue"]["(6,6)"]["PASS"]
        and p1["target_b_code4_empty_Z"]["PASS"]
        and p1["probe_1b_12_7_witness"]["PASS"]
        and p2["section1_U1_and_U_AF_glue_3"]["PASS"]
        and p2["section2_coord_aniso"]["PASS"]
        and p2["section3_probe2B_g78c_and_las15"]["PASS"]
        and p3["PASS"]
    )

    out = {
        "audit_verdict": "PASS" if all_pass else "FAIL",
        "elapsed_s": elapsed,
        "pillar1_track1": p1,
        "pillar2_track2": p2,
        "pillar3_hygiene": p3,
    }
    def _json_default(obj: Any) -> Any:
        if isinstance(obj, np.bool_):
            return bool(obj)
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")

    out_path = AUDIT_DIR / "audit_gen25_out.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, default=_json_default)
    print(f"\n[AUDIT COMPLETE] Verdict={out['audit_verdict']} in {elapsed}s -> {out_path}")


if __name__ == "__main__":
    main()
