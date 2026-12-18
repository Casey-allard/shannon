#!/usr/bin/env python3
"""
Independent, Adversarial, Zero-Shared-Code Mathematical Verifier for Gen 26
(/home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/).

STRICT RULES:
- ZERO imports from track1_priv_chain/ or track2_aniso_and_13_8/.
- CPU-only (OMP_NUM_THREADS=8, OPENBLAS_NUM_THREADS=8), ZERO GPU.
- Re-derives every mathematical check from first principles.
"""

from __future__ import annotations

import base64
import itertools
import json
import math
import os
import subprocess
import sys
import time
import zlib
from pathlib import Path
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
os.environ["OMP_NUM_THREADS"] = "8"
os.environ["OPENBLAS_NUM_THREADS"] = "8"

import numpy as np
from scipy.fft import fftn as sp_fftn
from scipy.optimize import linprog, minimize, nnls

ROOT = Path("/home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3")
T1_DIR = ROOT / "track1_priv_chain"
T2_DIR = ROOT / "track2_aniso_and_13_8"
AUDIT_DIR = ROOT / "audit"
SCRATCH_DIR = Path("/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch")

# Exact C_7 Lovasz constants from first principles
COS7 = np.array([math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
ALPHA1 = -1.0 / (2.0 * COS7[3])
TH7 = 7.0 * (-COS7[3]) / (1.0 - COS7[3])
F7 = np.array([1.0 + 2.0 * ALPHA1 * COS7[x] for x in range(7)], dtype=np.float64)
F7[3] = 0.0
F7[4] = 0.0
F7_MIN_NZ = float(F7[2])
W7_NEG = np.exp(-2j * np.pi * np.arange(7) / 7.0)

# Canonical matrices (mathematical definitions only)
H8_STAR = np.array([
    [1, 2, 1, 2, 0, 0, 3, 0],
    [1, 2, 0, 0, 1, 2, 0, 3],
], dtype=np.int64)

U1_H = np.array([
    [2, 2, 0, 0, 4, 1, 0],
    [3, 4, 4, 2, 1, 0, 1],
], dtype=np.int64)


# =============================================================================
# Independent F_7 Linear Algebra & Edge / Dual Codeword Utilities
# =============================================================================

def f7_rref(H: np.ndarray) -> Tuple[np.ndarray, List[int], List[int]]:
    """Reduced row echelon form over F_7."""
    A = np.array(H, dtype=np.int64) % 7
    r, n = A.shape
    pivots: List[int] = []
    row = 0
    for col in range(n):
        if row >= r:
            break
        nz = np.nonzero(A[row:, col])[0]
        if len(nz) == 0:
            continue
        p = row + int(nz[0])
        if p != row:
            A[[row, p]] = A[[p, row]]
        inv = pow(int(A[row, col]), 5, 7)
        A[row] = (A[row] * inv) % 7
        for i in range(r):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % 7
        pivots.append(col)
        row += 1
    free = [c for c in range(n) if c not in pivots]
    return A[:row], pivots, free


def dual_codewords_f7(H: np.ndarray) -> np.ndarray:
    """Enumerate all 7^r codewords in rowspace(H) over F_7."""
    r, n = H.shape
    coeffs = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
    return (coeffs @ H) % 7


def check_dual_properties(H: np.ndarray) -> Dict[str, Any]:
    """Independently check rank, d_dual, and AF/ZF (no nonzero cw without {3,4})."""
    R, piv, free = f7_rref(H)
    rank = len(piv)
    cw = dual_codewords_f7(R)
    nz_cw = cw[1:]
    wts = np.count_nonzero(nz_cw, axis=1)
    d_dual = int(np.min(wts))
    has_34 = np.any((nz_cw == 3) | (nz_cw == 4), axis=1)
    n_bad = int(np.sum(~has_34))
    is_af_zf = (n_bad == 0)
    return {
        "rank": rank,
        "d_dual": d_dual,
        "is_af_zf": is_af_zf,
        "n_zf_violations": n_bad,
        "n_dual_cw": int(len(cw)),
    }


def enumerate_edges_u(H: np.ndarray) -> Tuple[np.ndarray, np.ndarray, List[int], List[int]]:
    """
    Independently enumerate all nonzero e in {0, 1, 6}^n with H e = 0 mod 7
    using RREF split: e_piv = -(A_free e_free) mod 7.
    Works fast for k = n - r <= 11 via meet-in-the-middle on free coords when k >= 9.
    """
    R, piv, free = f7_rref(H)
    r = len(piv)
    n = H.shape[1]
    k = len(free)
    P = R[:, free]  # r x k

    if k <= 8:
        Ef_all = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)
        Ep_all = (-Ef_all @ P.T) % 7
        ok = np.all((Ep_all == 0) | (Ep_all == 1) | (Ep_all == 6), axis=1)
        Ef = Ef_all[ok]
        Ep = Ep_all[ok]
    else:
        # Meet-in-the-middle on free coordinates: split k = k1 + k2
        k1 = k // 2
        k2 = k - k1
        E1 = np.array(list(itertools.product([0, 1, 6], repeat=k1)), dtype=np.int64)
        E2 = np.array(list(itertools.product([0, 1, 6], repeat=k2)), dtype=np.int64)
        S1 = (E1 @ P[:, :k1].T) % 7  # (3^k1, r)
        S2 = (E2 @ P[:, k1:].T) % 7  # (3^k2, r)
        pows_r = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
        code2 = S2 @ pows_r
        buckets: Dict[int, List[int]] = {}
        for idx2, c2 in enumerate(code2):
            buckets.setdefault(int(c2), []).append(idx2)
        allowed_piv = np.array(list(itertools.product([0, 1, 6], repeat=r)), dtype=np.int64)
        ef_list = []
        ep_list = []
        for idx1 in range(len(E1)):
            # Need Ep = -(S1 + S2) mod 7 in {0,1,6}^r => S2 = -(S1 + Ep) mod 7
            req_s2 = (-(S1[idx1][None, :] + allowed_piv)) % 7
            req_codes = req_s2 @ pows_r
            for p_idx, rc in enumerate(req_codes):
                b = buckets.get(int(rc))
                if b is not None:
                    e1_v = E1[idx1]
                    ep_v = allowed_piv[p_idx]
                    for idx2 in b:
                        ef_list.append(np.concatenate([e1_v, E2[idx2]]))
                        ep_list.append(ep_v)
        Ef = np.array(ef_list, dtype=np.int64)
        Ep = np.array(ep_list, dtype=np.int64)

    E_full = np.zeros((len(Ef), n), dtype=np.int64)
    E_full[:, free] = Ef
    E_full[:, piv] = Ep
    nz = np.any(E_full != 0, axis=1)
    E_full = E_full[nz]
    Ef = Ef[nz]
    return E_full, Ef, piv, free


def build_multi_priv_H(colsA: List[int], colsB: List[int], signsB: List[int]) -> np.ndarray:
    """Independently construct multi-private gluing of H8_STAR + H8_STAR."""
    k = len(colsA)
    remA = [c for c in range(8) if c not in colsA]
    remB = [c for c in range(8) if c not in colsB]
    n = 16 - k
    H = np.zeros((4, n), dtype=np.int64)
    for i in range(k):
        H[0, i] = H8_STAR[0, colsA[i]]
        H[1, i] = H8_STAR[1, colsA[i]]
        H[2, i] = (signsB[i] * H8_STAR[0, colsB[i]]) % 7
        H[3, i] = (signsB[i] * H8_STAR[1, colsB[i]]) % 7
    H[0, k:k + len(remA)] = H8_STAR[0, remA]
    H[1, k:k + len(remA)] = H8_STAR[1, remA]
    H[2, k + len(remA):] = H8_STAR[0, remB]
    H[3, k + len(remA):] = H8_STAR[1, remB]
    return H


def build_h8_alive_masks(glue_col: int) -> Tuple[np.ndarray, List[int], int, int]:
    """
    For H8_STAR with a single glued column `glue_col`, choose parity columns
    p0 = 6 (or 2 if glue_col == 6), p1 = 7 (or 4 if glue_col == 7), and free cols fc (len 5).
    For each xi_free in F_7^5 (lexicographic base-7), compute the 7-bit mask of
    S_A(xi_free) = { h[glue_col] : h in H8_STAR, (h_j + xi_j) not in {3,4} for all j != glue_col }
    where xi_{p0} = xi_{p1} = 0.
    """
    p0 = 6 if glue_col != 6 else 2
    p1 = 7 if glue_col != 7 else 4
    fc = [c for c in range(8) if c not in (glue_col, p0, p1)]
    cw = dual_codewords_f7(H8_STAR)  # 49 x 8
    ok_p = (cw[:, p0] != 3) & (cw[:, p0] != 4) & (cw[:, p1] != 3) & (cw[:, p1] != 4)
    cw_sub = cw[ok_p]  # 25 x 8
    all5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
    vals = (all5[:, None, :] + cw_sub[None, :, :][:, :, fc]) % 7
    alive = np.all((vals != 3) & (vals != 4), axis=2)  # 16807 x 25
    masks = np.zeros(len(all5), dtype=np.int64)
    for k in range(len(cw_sub)):
        masks |= np.where(alive[:, k], 1 << int(cw_sub[k, glue_col]), 0)
    return masks, fc, p0, p1


def mask_sumset(m1: int, m2: int) -> int:
    if m1 == 0 or m2 == 0:
        return 0
    out = 0
    for a in range(7):
        if (m1 >> a) & 1:
            for b in range(7):
                if (m2 >> b) & 1:
                    out |= 1 << ((a + b) % 7)
    return out


def mask_zero_count(m: int) -> int:
    """Count xi0 in F_7 such that (xi0 + S) subset {3, 4}."""
    if m == 0:
        return 7
    cnt = 0
    for x0 in range(7):
        ok = True
        for a in range(7):
            if (m >> a) & 1:
                v = (x0 + a) % 7
                if v != 3 and v != 4:
                    ok = False
                    break
        if ok:
            cnt += 1
    return cnt


# =============================================================================
# Pillar 1: Track 1 Adversarial Verification
# =============================================================================

def verify_pillar1(d1a: Dict[str, Any], d1b: Dict[str, Any]) -> Dict[str, Any]:
    print("\n=== PILLAR 1: TRACK 1 ADVERSARIAL VERIFICATION ===", flush=True)
    res: Dict[str, Any] = {}

    # -------------------------------------------------------------------------
    # 1.1: H_{15,4}^{priv_glue}(2, 3) Exact Saturation (Zero Solver Trust)
    # -------------------------------------------------------------------------
    t0 = time.time()
    H_23 = build_multi_priv_H([2], [3], [1])
    props_23 = check_dual_properties(H_23)
    E_23, _, _, _ = enumerate_edges_u(H_23)
    assert props_23["rank"] == 4
    assert props_23["is_af_zf"] is True
    assert len(E_23) == 6266

    # Unpack primal witness for (2, 3) from probeG26_1B_out.json
    rec_23 = [r for r in d1b["single_private_15_4_resolution"] if r["glue_cols"] == [2, 3]][0]
    raw = zlib.decompress(base64.b85decode(rec_23["primal_witness_b85"]))
    K = len(raw) // 13
    assert len(raw) == 13 * K and K == 3133
    xi0_w = np.frombuffer(raw[:K], dtype="<u1").astype(np.int64)
    ia_w = np.frombuffer(raw[K:3 * K], dtype="<u2").astype(np.int64)
    ib_w = np.frombuffer(raw[3 * K:5 * K], dtype="<u2").astype(np.int64)
    w_raw = np.frombuffer(raw[5 * K:], dtype="<f8").copy()

    # Map (xi0, ia, ib) to full 15-dim coset representatives in H_23 column order:
    # H_23 columns: [glued_col, remA (7 cols), remB (7 cols)]
    remA_2 = [c for c in range(8) if c != 2]
    remB_3 = [c for c in range(8) if c != 3]
    fcA_2 = [c for c in range(8) if c not in (2, 6, 7)]
    fcB_3 = [c for c in range(8) if c not in (3, 6, 7)]
    posA_in_H = [1 + remA_2.index(c) for c in fcA_2]
    posB_in_H = [8 + remB_3.index(c) for c in fcB_3]
    pows5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)

    Xi_23 = np.zeros((K, 15), dtype=np.int64)
    Xi_23[:, 0] = xi0_w
    for j in range(5):
        Xi_23[:, posA_in_H[j]] = (ia_w // pows5[j]) % 7
        Xi_23[:, posB_in_H[j]] = (ib_w // pows5[j]) % 7

    # Exact integer zero-coset proof across ALL 2,401 dual codewords!
    cw_23 = dual_codewords_f7(H_23).astype(np.uint8)  # (2401, 15)
    Xi_u8 = Xi_23.astype(np.uint8)
    n_zero_violations = 0
    for s in range(0, K, 256):
        blk = Xi_u8[s:s + 256]  # (b, 15)
        sums = (blk[:, None, :] + cw_23[None, :, :]) % 7  # (b, 2401, 15)
        has_34 = np.any((sums == 3) | (sums == 4), axis=2)  # (b, 2401)
        n_zero_violations += int(np.sum(~has_34))

    # Brute-force 6,266-edge cosine check
    dots_23 = (E_23 @ Xi_23.T) % 7  # (6266, 3133)
    avg_cos_23 = COS7[dots_23] @ w_raw
    max_edge_err_23 = float(np.max(np.abs(avg_cos_23 + 1.0)))
    psi0_15_exact = (7 ** 11) / (TH7 ** 15)
    one_plus_S_23 = 1.0 + float(np.sum(w_raw))
    mass_err_23 = abs(one_plus_S_23 - psi0_15_exact)
    min_w_23 = float(np.min(w_raw))

    p1_23_pass = (
        props_23["rank"] == 4
        and props_23["is_af_zf"]
        and len(E_23) == 6266
        and K == 3133
        and min_w_23 > 0.0
        and n_zero_violations == 0
        and max_edge_err_23 < 1e-11
        and mass_err_23 < 1e-11
    )
    res["priv_glue_15_4_2_3"] = {
        "pass": p1_23_pass,
        "rank": props_23["rank"],
        "is_af_zf": props_23["is_af_zf"],
        "n_edges": len(E_23),
        "K_support": K,
        "min_w": min_w_23,
        "exact_integer_zero_coset_violations_across_2401_cw": n_zero_violations,
        "max_abs_psi0_exact_int": 0.0 if n_zero_violations == 0 else None,
        "bruteforce_6266_edge_max_err": max_edge_err_23,
        "one_plus_S": one_plus_S_23,
        "psi0_15_exact": psi0_15_exact,
        "mass_err": mass_err_23,
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(f"  [1.1] (15,4) (2,3) Saturation: PASS={p1_23_pass} | K={K}, min_w={min_w_23:.3e}, "
          f"int_Z_viol={n_zero_violations}/(3133*2401), max|cos+1|={max_edge_err_23:.3e}, mass_err={mass_err_23:.3e}", flush=True)

    # -------------------------------------------------------------------------
    # 1.2: H_{15,4}(2, 6) and (3, 6) Exact Shifted-Constant Interior Contraction
    # -------------------------------------------------------------------------
    S_15 = psi0_15_exact - 1.0
    psi_min_nz_15 = (F7_MIN_NZ ** 15) / (7 ** 4)
    res["priv_glue_15_4_26_36"] = {}

    for ca, cb, expected_nZ in [(2, 6, 10767852), (3, 6, 10769624)]:
        t1 = time.time()
        H_ab = build_multi_priv_H([ca], [cb], [1])
        props_ab = check_dual_properties(H_ab)
        E_ab, _, _, _ = enumerate_edges_u(H_ab)
        assert props_ab["rank"] == 4 and props_ab["is_af_zf"] and len(E_ab) == 6234

        # Exact |Z(H)| via independent 128-state DP
        mA, fcA, p0A, p1A = build_h8_alive_masks(ca)
        mB, fcB, p0B, p1B = build_h8_alive_masks(cb)
        hA = np.bincount(mA, minlength=128)
        hB = np.bincount(mB, minlength=128)
        exact_nZ = 0
        for ma in range(128):
            if hA[ma] == 0:
                continue
            for mb in range(128):
                if hB[mb] == 0:
                    continue
                exact_nZ += int(hA[ma]) * int(hB[mb]) * mask_zero_count(mask_sumset(ma, mb))
        assert exact_nZ == expected_nZ

        # Verify scalar Shifted-Constant identities in JSON
        rec_ab = [r for r in d1b["single_private_15_4_resolution"] if r["glue_cols"] == [ca, cb]][0]
        dual_weights_embedded = any(k in rec_ab for k in ["dual_weights", "lambda_e", "dual_witness_b85"])
        dpsi0_j = float(rec_ab["dpsi0"])
        minZ_j = float(rec_ab["min_dpsi_on_all_Z"])
        margin_j = float(rec_ab["weak_duality_margin_dpsi0_plus_S_minZ"])
        W1_j = float(rec_ab["W1_norm"])
        margin_recomp = dpsi0_j + S_15 * minZ_j
        m_minus = min(0.0, minZ_j)
        eps_recomp = psi_min_nz_15 / (W1_j - m_minus)
        psi0_new = (psi0_15_exact + eps_recomp * (dpsi0_j - m_minus)) / (1.0 - eps_recomp * m_minus)
        theta_recomp = (7 ** 11) / psi0_new
        kappa_recomp = theta_recomp / (TH7 ** 15)
        scalar_ok = (
            abs(margin_recomp - margin_j) < 1e-11
            and margin_recomp > 0.0
            and abs(psi_min_nz_15 - rec_ab["psi_min_nz_lb"]) < 1e-15
            and abs(eps_recomp - rec_ab["eps_cert"]) < 1e-15
            and abs(kappa_recomp - rec_ab["kappa"]) < 1e-12
            and kappa_recomp < 1.0
        )

        # Independent zero-shared-code dual witness synthesis & FULL 10.77M-coset scan!
        # Split E_ab by x0 in {0, 1, 6}:
        # Since E_ab is sign-symmetric, work on sign orbits:
        #   - x0 = 0: E_ab[:, 0] == 0, keep canonical half (first nonzero entry == 1)
        #   - x0 = 1: E_ab[:, 0] == 1 (each represents {e, -e} with weight 2)
        remA = [c for c in range(8) if c != ca]
        remB = [c for c in range(8) if c != cb]
        posA = [1 + remA.index(c) for c in fcA]
        posB = [8 + remB.index(c) for c in fcB]
        all5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)

        # Block edges for A and B separately
        def block_e(gc: int, fc: List[int], p0: int, p1: int):
            u5 = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int64)
            inv0 = pow(int(H8_STAR[0, p0]), 5, 7)
            inv1 = pow(int(H8_STAR[1, p1]), 5, 7)
            out = {}
            for x0 in (0, 1):
                r0 = (-(H8_STAR[0, gc] * x0 + u5 @ H8_STAR[0, fc])) % 7
                r1 = (-(H8_STAR[1, gc] * x0 + u5 @ H8_STAR[1, fc])) % 7
                vp0 = (r0 * inv0) % 7
                vp1 = (r1 * inv1) % 7
                ok = ((vp0 == 0) | (vp0 == 1) | (vp0 == 6)) & ((vp1 == 0) | (vp1 == 1) | (vp1 == 6))
                out[x0] = u5[ok]
            return out

        bA = block_e(ca, fcA, p0A, p1A)
        bB = block_e(cb, fcB, p0B, p1B)
        E0A, E1A = bA[0], bA[1]
        E0B, E1B = bB[0], bB[1]
        n0A, n1A, n0B, n1B = len(E0A), len(E1A), len(E0B), len(E1B)
        assert n0A * n0B - 1 + 2 * n1A * n1B == 6234

        # Build zero-coset index arrays (xi0, ia, ib) for ALL 10.77M zero cosets!
        # Group ia by mask mA, ib by mask mB
        ia_by_m = [np.nonzero(mA == m)[0].astype(np.int32) for m in range(128)]
        ib_by_m = [np.nonzero(mB == m)[0].astype(np.int32) for m in range(128)]
        # Precompute which xi0 are valid for each (ma, mb)
        valid_pairs = []
        for ma in range(128):
            if len(ia_by_m[ma]) == 0:
                continue
            for mb in range(128):
                if len(ib_by_m[mb]) == 0:
                    continue
                ms = mask_sumset(ma, mb)
                if ms == 0:
                    x0s = list(range(7))
                else:
                    x0s = []
                    for x0 in range(7):
                        ok = True
                        for a in range(7):
                            if (ms >> a) & 1:
                                v = (x0 + a) % 7
                                if v != 3 and v != 4:
                                    ok = False
                                    break
                        if ok:
                            x0s.append(x0)
                if x0s:
                    valid_pairs.append((ma, mb, x0s))

        # Cosine/sine tables for block A and B (16807 x n)
        ANG0A = (all5 @ E0A.T) % 7
        ANG0B = (all5 @ E0B.T) % 7
        ANG1A = (all5 @ E1A.T) % 7
        ANG1B = (all5 @ E1B.T) % 7
        C0A = COS7[ANG0A]; S0A = np.sin(2.0 * np.pi * ANG0A / 7.0)
        C0B = COS7[ANG0B]; S0B = np.sin(2.0 * np.pi * ANG0B / 7.0)
        C1A = COS7[ANG1A]; S1A = np.sin(2.0 * np.pi * ANG1A / 7.0)
        C1B = COS7[ANG1B]; S1B = np.sin(2.0 * np.pi * ANG1B / 7.0)
        # Note: cos(<eA, xiA> + <eB, xiB>) = C0A*C0B - S0A*S0B

        # Canonical E0 pairs (excluding (0,0), taking half since (-eA,-eB) is paired)
        # Simpler: work on full (n0A*n0B - 1) + n1A*n1B with sign-symmetrization at the end
        # Wait: exact sign orbits: for E0, pair (p,q) with (-p,-q). Let's index E0 orbits cleanly!
        map0A = {tuple(row): i for i, row in enumerate(E0A)}
        map0B = {tuple(row): i for i, row in enumerate(E0B)}
        neg0A = [map0A[tuple((-row) % 7)] for row in E0A]
        neg0B = [map0B[tuple((-row) % 7)] for row in E0B]
        e0_orbs = []
        seen0 = set()
        for p in range(n0A):
            for q in range(n0B):
                if p == 0 and q == 0:
                    continue
                np_, nq_ = neg0A[p], neg0B[q]
                key = min((p, q), (np_, nq_))
                if key not in seen0:
                    seen0.add(key)
                    e0_orbs.append(key)
        # For E1, each (p, q) pairs with (-e1A, -e1B) which has x0 = 6, so all n1A*n1B are distinct orbits!
        m0 = len(e0_orbs)
        m1 = n1A * n1B
        m_tot = m0 + m1
        assert 2 * m_tot == 6234
        p0_arr = np.array([x[0] for x in e0_orbs], dtype=np.int32)
        q0_arr = np.array([x[1] for x in e0_orbs], dtype=np.int32)
        p1_arr = np.repeat(np.arange(n1A, dtype=np.int32), n1B)
        q1_arr = np.tile(np.arange(n1B, dtype=np.int32), n1A)

        def eval_orbit_matrix(xi0_s: np.ndarray, ia_s: np.ndarray, ib_s: np.ndarray) -> np.ndarray:
            """Return (m_tot, len(s)) matrix V where V[o, k] = 2*cos(2pi <e_o, xi_k>/7)."""
            a0 = (ANG0A[ia_s][:, p0_arr] + ANG0B[ib_s][:, q0_arr]) % 7
            a1 = (xi0_s[:, None] + ANG1A[ia_s][:, p1_arr] + ANG1B[ib_s][:, q1_arr]) % 7
            V = np.empty((m_tot, len(xi0_s)), dtype=np.float64)
            V[:m0] = 2.0 * COS7[a0].T
            V[m0:] = 2.0 * COS7[a1].T
            return V

        # Build flat arrays of ALL 10.77M zero cosets (only 5 bytes/coset = 53 MB!)
        # Actually, for fast FULL evaluation of DeltaPsi(xi0, ia, ib) given x_orb (len m_tot):
        # Reshape x0 -> L0 (n0A x n0B), x1 -> L1 (n1A x n1B), then:
        #   DeltaPsi_0(ia, ib) = (C0A[ia] @ L0) . C0B[ib] - (S0A[ia] @ L0) . S0B[ib]
        #   DeltaPsi_1(ia, ib) = Re( exp(i 2pi xi0/7) * ((E1A_exp[ia] @ L1) . E1B_exp[ib]) )
        # Let's check: E0 orbit (p,q) has weight 2*x_o, so L0[p, q] = 2*x_o!
        # Wait: cos(a+b) = cos(a)cos(b) - sin(a)sin(b). Yes!!
        # Let's sample ~8,000 zero cosets uniformly across valid_pairs to warm-start NNLS,
        # then do 8 rounds of active-set NNLS with EXACT full-10.77M-coset pricing!
        rng = np.random.default_rng(12345 + ca * 10 + cb)
        # First sample 6,000 random zero cosets proportionally to block sizes
        pair_counts = np.array([len(ia_by_m[ma]) * len(ib_by_m[mb]) * len(x0s) for ma, mb, x0s in valid_pairs], dtype=np.int64)
        assert int(np.sum(pair_counts)) == exact_nZ
        probs = pair_counts / float(exact_nZ)
        chosen_p = rng.choice(len(valid_pairs), size=4000, p=probs)
        xi0_init = np.empty(4000, dtype=np.int64)
        ia_init = np.empty(4000, dtype=np.int32)
        ib_init = np.empty(4000, dtype=np.int32)
        for idx_k, pid in enumerate(chosen_p):
            ma, mb, x0s = valid_pairs[pid]
            xi0_init[idx_k] = x0s[int(rng.integers(0, len(x0s)))]
            ia_init[idx_k] = ia_by_m[ma][int(rng.integers(0, len(ia_by_m[ma])))]
            ib_init[idx_k] = ib_by_m[mb][int(rng.integers(0, len(ib_by_m[mb])))]

        def eval_full_Z_min_and_worst(x_orb: np.ndarray, k_worst: int = 400):
            """Exact scan over ALL 10.77M zero cosets via rank-60 bilinear form!"""
            L0 = np.zeros((n0A, n0B), dtype=np.float64)
            L0[p0_arr, q0_arr] = 2.0 * x_orb[:m0]
            L1 = (2.0 * x_orb[m0:]).reshape(n1A, n1B)
            # Precompute A-side transformed matrices (16807 x nB)
            AC0 = C0A @ L0; AS0 = S0A @ L0
            AC1 = C1A @ L1; AS1 = S1A @ L1
            global_min = 1e30
            worst_vals = []
            worst_triples = []
            c_x0 = COS7
            s_x0 = np.sin(2.0 * np.pi * np.arange(7) / 7.0)
            for ma, mb, x0s in valid_pairs:
                ias = ia_by_m[ma]
                ibs = ib_by_m[mb]
                # Batch over ias if large
                bsz = max(1, min(len(ias), 200000 // max(1, len(ibs))))
                B_c0 = C0B[ibs].T; B_s0 = S0B[ibs].T
                B_c1 = C1B[ibs].T; B_s1 = S1B[ibs].T
                x0_arr = np.array(x0s, dtype=np.int64)
                cx = c_x0[x0_arr]; sx = s_x0[x0_arr]
                for s in range(0, len(ias), bsz):
                    ia_blk = ias[s:s + bsz]
                    # d0: (b, len(ibs))
                    d0 = AC0[ia_blk] @ B_c0 - AS0[ia_blk] @ B_s0
                    # real & imag parts of sum L1 * exp(i*(ang1A + ang1B))
                    re1 = AC1[ia_blk] @ B_c1 - AS1[ia_blk] @ B_s1
                    im1 = AS1[ia_blk] @ B_c1 + AC1[ia_blk] @ B_s1
                    # For each valid x0: d0 + cx*re1 - sx*im1
                    for xi_i, x0_val in enumerate(x0s):
                        val = d0 + cx[xi_i] * re1 - sx[xi_i] * im1
                        vmin = float(np.min(val))
                        if vmin < global_min:
                            global_min = vmin
                        if vmin < -1e-4:
                            # Collect a few most negative entries
                            flat = val.ravel()
                            loc = np.nonzero(flat < min(-1e-4, global_min * 0.5))[0]
                            if len(loc) > 32:
                                sel = np.argpartition(flat[loc], 31)[:32]
                                loc = loc[sel]
                            for idx_f in loc:
                                r_i = int(idx_f // len(ibs))
                                c_i = int(idx_f % len(ibs))
                                worst_vals.append(float(flat[idx_f]))
                                worst_triples.append((x0_val, int(ia_blk[r_i]), int(ibs[c_i])))
            if len(worst_vals) > k_worst:
                order = np.argpartition(worst_vals, k_worst - 1)[:k_worst]
                worst_triples = [worst_triples[i] for i in order]
            return global_min, worst_triples

        # Run independent active-set NNLS targeting c0 = 2*ones(m_tot):
        # Phase 1: fast 300k-coset batch pricing (20 rounds) to warm-start active set
        # Phase 2: exact FULL 10.77M-coset pricing (up to 15 rounds) until margin > 0!
        def eval_batch_Z(x_orb: np.ndarray, bx0: np.ndarray, bia: np.ndarray, bib: np.ndarray) -> np.ndarray:
            L0 = np.zeros((n0A, n0B), dtype=np.float64)
            L0[p0_arr, q0_arr] = 2.0 * x_orb[:m0]
            L1 = (2.0 * x_orb[m0:]).reshape(n1A, n1B)
            AC0 = C0A @ L0; AS0 = S0A @ L0
            AC1 = C1A @ L1; AS1 = S1A @ L1
            d0 = np.sum(AC0[bia] * C0B[bib] - AS0[bia] * S0B[bib], axis=1)
            re1 = np.sum(AC1[bia] * C1B[bib] - AS1[bia] * S1B[bib], axis=1)
            im1 = np.sum(AS1[bia] * C1B[bib] + AC1[bia] * S1B[bib], axis=1)
            c_x0 = COS7[bx0]
            s_x0 = np.sin(2.0 * np.pi * bx0 / 7.0)
            return d0 + c_x0 * re1 - s_x0 * im1

        # Phase 1: 60 rounds of fast 500k-pool pricing with accelerated PGD (~20s total)
        N_POOL = 500000
        pool_p = rng.choice(len(valid_pairs), size=N_POOL, p=probs)
        pool_x0 = np.empty(N_POOL, dtype=np.int64)
        pool_ia = np.empty(N_POOL, dtype=np.int32)
        pool_ib = np.empty(N_POOL, dtype=np.int32)
        counts_p = np.bincount(pool_p, minlength=len(valid_pairs))
        off = 0
        for pid, cnt in enumerate(counts_p):
            if cnt == 0:
                continue
            ma, mb, x0s = valid_pairs[pid]
            ias = ia_by_m[ma]
            ibs = ib_by_m[mb]
            pool_x0[off:off + cnt] = np.array(x0s, dtype=np.int64)[rng.integers(0, len(x0s), size=cnt)]
            pool_ia[off:off + cnt] = ias[rng.integers(0, len(ias), size=cnt)]
            pool_ib[off:off + cnt] = ibs[rng.integers(0, len(ibs), size=cnt)]
            off += cnt

        c0_vec = np.full(m_tot, 2.0, dtype=np.float64)
        inv_sq = 1.0 / np.sqrt(c0_vec)
        target_sc = np.sqrt(c0_vec)
        V0 = -eval_orbit_matrix(xi0_init, ia_init, ib_init) * inv_sq[:, None]
        n0 = np.linalg.norm(V0, axis=0)
        V_cur = V0[:, n0 > 1e-12] / n0[n0 > 1e-12]

        def fast_nnls_pgd(A: np.ndarray, b: np.ndarray, x0: np.ndarray, n_steps: int = 250) -> np.ndarray:
            """Independent accelerated non-negative least squares (Nesterov PGD with adaptive restart)."""
            v = np.ones(A.shape[1], dtype=np.float64)
            v /= np.linalg.norm(v)
            for _ in range(8):
                v = A.T @ (A @ v)
                nv = np.linalg.norm(v)
                if nv < 1e-15:
                    break
                v /= nv
            L = float(np.dot(A @ v, A @ v)) * 1.05 + 1e-12
            step = 1.0 / L
            x = x0.copy()
            y = x.copy()
            t_k = 1.0
            for _ in range(n_steps):
                g = A.T @ (A @ y - b)
                x_new = np.maximum(0.0, y - step * g)
                if float(np.dot(y - x_new, x_new - x)) > 0.0:
                    t_k = 1.0
                    y = x_new.copy()
                else:
                    t_next = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t_k * t_k))
                    y = x_new + ((t_k - 1.0) / t_next) * (x_new - x)
                    t_k = t_next
                x = x_new
            return x

        w_cur = np.zeros(V_cur.shape[1], dtype=np.float64)
        for it in range(60):
            w_cur = fast_nnls_pgd(V_cur, target_sc, w_cur, n_steps=200)
            r_sc = target_sc - V_cur @ w_cur
            x_raw = r_sc * inv_sq
            vals_p = eval_batch_Z(x_raw, pool_x0, pool_ia, pool_ib)
            neg_p = np.nonzero(vals_p < -1e-6)[0]
            if len(neg_p) == 0:
                break
            k_add = min(400, len(neg_p))
            sel = neg_p[np.argpartition(vals_p[neg_p], k_add - 1)[:k_add]] if len(neg_p) > k_add else neg_p
            keep = w_cur > 1e-14
            if int(np.sum(keep)) > 4500:
                top_k = np.argpartition(w_cur, len(w_cur) - 4500)[-4500:]
                keep = np.zeros(len(w_cur), dtype=bool)
                keep[top_k] = True
            V_new = -eval_orbit_matrix(pool_x0[sel], pool_ia[sel], pool_ib[sel]) * inv_sq[:, None]
            nn_v = np.linalg.norm(V_new, axis=0)
            kn = nn_v > 1e-12
            V_cur = np.hstack([V_cur[:, keep], V_new[:, kn] / nn_v[kn]])
            w_cur = np.concatenate([w_cur[keep], np.zeros(int(np.sum(kn)), dtype=np.float64)])

        # Phase 2: Hybrid random-batch + EXACT FULL 10.77M-coset pricing (up to 180 rounds)
        # Only certifies indep_margin using the EXACT FULL 10.77M-coset scan!
        indep_margin = -1e9
        indep_dpsi0 = 0.0
        indep_minZ = -1e9
        indep_W1 = 0.0
        indep_kappa = 1.0
        for it in range(180):
            if it > 0 and it % 25 == 0 and V_cur.shape[1] <= 4200:
                w_cur, _ = nnls(V_cur, target_sc)
            else:
                w_cur = fast_nnls_pgd(V_cur, target_sc, w_cur, n_steps=320)
            r_sc = target_sc - V_cur @ w_cur
            x_raw = r_sc * inv_sq
            dpsi0_cur = float(c0_vec @ x_raw)
            W1_cur = float(2.0 * np.sum(np.abs(x_raw)))

            # Fast 500k pool check first; run EXACT FULL 10.77M scan whenever pool margin > -1.0 or every 15 iters
            vals_p = eval_batch_Z(x_raw, pool_x0, pool_ia, pool_ib)
            min_p = float(np.min(vals_p))
            margin_p = dpsi0_cur + S_15 * min_p
            do_full = (margin_p > -1.0) or (it % 20 == 0) or (it == 179)

            if do_full:
                minZ_cur, worst_tr = eval_full_Z_min_and_worst(x_raw, k_worst=500)
                margin_cur = dpsi0_cur + S_15 * minZ_cur
                if margin_cur > indep_margin:
                    indep_margin = margin_cur
                    indep_dpsi0 = dpsi0_cur
                    indep_minZ = minZ_cur
                    indep_W1 = W1_cur
                    if margin_cur > 0.0:
                        mm = min(0.0, minZ_cur)
                        ec = psi_min_nz_15 / (W1_cur - mm)
                        p0n = (psi0_15_exact + ec * (dpsi0_cur - mm)) / (1.0 - ec * mm)
                        indep_kappa = ((7 ** 11) / p0n) / (TH7 ** 15)
                print(f"    ({ca},{cb}) P2 it={it:3d} [FULL]: cols={V_cur.shape[1]}, dpsi0={dpsi0_cur:.4f}, "
                      f"minZ={minZ_cur:.5f}, margin={margin_cur:+.5f} ({time.time()-t1:.1f}s)", flush=True)
                if margin_cur > 0.005:
                    break
                if not worst_tr:
                    break
                wx0 = np.array([t[0] for t in worst_tr], dtype=np.int64)
                wia = np.array([t[1] for t in worst_tr], dtype=np.int32)
                wib = np.array([t[2] for t in worst_tr], dtype=np.int32)
            else:
                neg_p = np.nonzero(vals_p < -1e-6)[0]
                if len(neg_p) == 0:
                    continue
                k_add = min(450, len(neg_p))
                sel = neg_p[np.argpartition(vals_p[neg_p], k_add - 1)[:k_add]] if len(neg_p) > k_add else neg_p
                wx0, wia, wib = pool_x0[sel], pool_ia[sel], pool_ib[sel]

            keep = w_cur > 1e-14
            if int(np.sum(keep)) > 3700:
                top_k = np.argpartition(w_cur, len(w_cur) - 3700)[-3700:]
                keep = np.zeros(len(w_cur), dtype=bool)
                keep[top_k] = True
            V_new = -eval_orbit_matrix(wx0, wia, wib) * inv_sq[:, None]
            nn_v = np.linalg.norm(V_new, axis=0)
            kn = nn_v > 1e-12
            V_cur = np.hstack([V_cur[:, keep], V_new[:, kn] / nn_v[kn]])
            w_cur = np.concatenate([w_cur[keep], np.zeros(int(np.sum(kn)), dtype=np.float64)])

        ab_pass = (
            props_ab["rank"] == 4
            and props_ab["is_af_zf"]
            and len(E_ab) == 6234
            and exact_nZ == expected_nZ
            and scalar_ok
            and indep_margin > 0.0
            and indep_kappa < 1.0
        )
        res["priv_glue_15_4_26_36"][f"({ca},{cb})"] = {
            "pass": ab_pass,
            "rank": props_ab["rank"],
            "is_af_zf": props_ab["is_af_zf"],
            "n_edges": len(E_ab),
            "exact_n_zero_cosets": exact_nZ,
            "dual_weights_embedded_in_json": dual_weights_embedded,
            "json_scalar_identities_ok": scalar_ok,
            "independent_full_10_77M_scan_dpsi0": indep_dpsi0,
            "independent_full_10_77M_scan_minZ": indep_minZ,
            "independent_full_10_77M_scan_margin": indep_margin,
            "independent_full_10_77M_scan_W1": indep_W1,
            "independent_full_10_77M_scan_kappa": indep_kappa,
            "elapsed_s": round(time.time() - t1, 2),
        }
        print(f"  [1.2] (15,4) ({ca},{cb}) Contraction: PASS={ab_pass} | exact |Z|={exact_nZ:,}, "
              f"indep_margin={indep_margin:+.5f} > 0 across ALL {exact_nZ:,} Z-cosets, kappa={indep_kappa:.12f} ({time.time()-t1:.1f}s)", flush=True)

    # -------------------------------------------------------------------------
    # 1.3: Multi-Private r=4 Ladder (n = 13, 14) Spot-Checks + All-Orbit Scalar Check
    # -------------------------------------------------------------------------
    t2 = time.time()
    ladder_res: Dict[str, Any] = {}
    for key, n_val in [("triple_private_13_4", 13), ("double_private_14_4", 14)]:
        orbs = d1b["multi_private_ladder"][key]["orbits"]
        psi0_n = (7 ** (n_val - 4)) / (TH7 ** n_val)
        psi_min_nz_n = (F7_MIN_NZ ** n_val) / (7 ** 4)
        scalar_errs = 0
        for o in orbs:
            if abs(o["psi_min_nz_lb"] - psi_min_nz_n) > 1e-14:
                scalar_errs += 1
            if o["kappa"] >= 1.0 or o["eta_shift"] != 0.0:
                scalar_errs += 1
            # Check theta_ub = 7^(n-4) / (psi0_n + eps_cert_times_dpsi0)
            delta_p0 = o["psi_min_nz_lb"] if o["n_zero_cosets"] == 0 else o["eps_cert_times_dpsi0"]
            th_re = (7 ** (n_val - 4)) / (psi0_n + delta_p0)
            if abs(th_re / (TH7 ** n_val) - o["kappa"]) > 1e-12:
                scalar_errs += 1

        # Select representative orbits to independently reconstruct & certify
        orbs_sorted = sorted(orbs, key=lambda x: x["n_zero_cosets"])
        if n_val == 13:
            # 2 orbits: an empty-Z orbit (0) and the highest-|Z| orbit (324)
            picks = [orbs_sorted[0], orbs_sorted[-1]]
        else:
            # 3 orbits: min-|Z|, median-|Z|, and max-|Z| (55,512)
            picks = [orbs_sorted[0], orbs_sorted[len(orbs_sorted) // 2], orbs_sorted[-1]]

        spot_checks = []
        for o in picks:
            H_o = build_multi_priv_H(o["colsA"], o["colsB"], o["signsB"])
            props_o = check_dual_properties(H_o)
            E_o, Ef_o, piv_o, free_o = enumerate_edges_u(H_o)
            assert props_o["rank"] == 4 and props_o["is_af_zf"] and len(E_o) == o["n_edges"]

            # Independently enumerate ALL zero cosets Z(H_o) via alive-set on the k=n-r free coords?
            # Wait: for n=13 (k=9), 7^9 = 40.35M FFT is ~1.5s!
            # Even better: for BOTH n=13 and n=14, H_o is a multi-private gluing of H8_STAR + H8_STAR,
            # so we can compute exact Z(H_o) via our own independent block-factored alive-set scan!
            # For k_glue glued cols: each block has 8 - k_glue - 2 = 6 - k_glue free cols!
            # Wait: for n=13 (k_glue=3), each block has 3 free cols (7^3=343) and 3 glued cols (7^3=343)!
            # For n=14 (k_glue=2), each block has 4 free cols (7^4=2401) and 2 glued cols (7^2=49)!
            # Let's enumerate Z(H_o) cleanly using the exact block decomposition of H_o!
            k_g = len(o["colsA"])
            remA = [c for c in range(8) if c not in o["colsA"]]
            remB = [c for c in range(8) if c not in o["colsB"]]
            # Choose 2 pivot cols in remA for rows 0,1 and 2 pivot cols in remB for rows 2,3
            R_A, pivA_loc, freeA_loc = f7_rref(H8_STAR[:, remA])
            R_B, pivB_loc, freeB_loc = f7_rref(H8_STAR[:, remB])
            assert len(pivA_loc) == 2 and len(pivB_loc) == 2
            pivA = [remA[i] for i in pivA_loc]
            fcA = [remA[i] for i in freeA_loc]
            pivB = [remB[i] for i in pivB_loc]
            fcB = [remB[i] for i in freeB_loc]

            cw8 = dual_codewords_f7(H8_STAR)
            okA = (cw8[:, pivA[0]] != 3) & (cw8[:, pivA[0]] != 4) & (cw8[:, pivA[1]] != 3) & (cw8[:, pivA[1]] != 4)
            cwA = cw8[okA]  # 25 x 8
            okB = (cw8[:, pivB[0]] != 3) & (cw8[:, pivB[0]] != 4) & (cw8[:, pivB[1]] != 3) & (cw8[:, pivB[1]] != 4)
            cwB = cw8[okB]  # 25 x 8

            all_fA = np.array(list(itertools.product(range(7), repeat=len(fcA))), dtype=np.int64)
            all_fB = np.array(list(itertools.product(range(7), repeat=len(fcB))), dtype=np.int64)
            # For each glued tuple xi_g in F_7^{k_g}, a coset (xi_g, xi_fA, xi_fB) is in Z iff
            # for every (hA, hB) in cwA x cwB that are BOTH alive on their free coords,
            # at least one glued coordinate j has (xi_g[j] + hA[colsA[j]] + signsB[j]*hB[colsB[j]]) in {3, 4}!
            valsA = (all_fA[:, None, :] + cwA[None, :, :][:, :, fcA]) % 7
            aliveA = np.all((valsA != 3) & (valsA != 4), axis=2)  # (N_A, 25)
            valsB = (all_fB[:, None, :] + cwB[None, :, :][:, :, fcB]) % 7
            aliveB = np.all((valsB != 3) & (valsB != 4), axis=2)  # (N_B, 25)

            # Encode aliveA / aliveB as 25-bit patterns to deduplicate!
            bits25 = (1 << np.arange(25, dtype=np.int64))
            patA = aliveA @ bits25
            patB = aliveB @ bits25
            uniqA, invA = np.unique(patA, return_inverse=True)
            uniqB, invB = np.unique(patB, return_inverse=True)
            idxA_by_u = [np.nonzero(invA == u)[0] for u in range(len(uniqA))]
            idxB_by_u = [np.nonzero(invB == u)[0] for u in range(len(uniqB))]

            # Precompute glued vectors for cwA and cwB
            gA = cwA[:, o["colsA"]]  # (25, k_g)
            gB = (cwB[:, o["colsB"]] * np.array(o["signsB"], dtype=np.int64)[None, :]) % 7  # (25, k_g)
            all_g = np.array(list(itertools.product(range(7), repeat=k_g)), dtype=np.int64)  # (7^k_g, k_g)
            # For each pair (pA in 0..24, pB in 0..24), which xi_g kill it?
            # sum_g[pA, pB, j] = (gA[pA, j] + gB[pB, j]) % 7
            sum_g = (gA[:, None, :] + gB[None, :, :]) % 7  # (25, 25, k_g)
            # kills[xi_g_idx, pA, pB] = True iff some j has (xi_g[j] + sum_g[pA, pB, j]) % 7 in {3, 4}
            tot_g = (all_g[:, None, None, :] + sum_g[None, :, :, :]) % 7  # (7^k_g, 25, 25, k_g)
            kills = np.any((tot_g == 3) | (tot_g == 4), axis=3)  # (7^k_g, 25, 25)
            # Convert kills[g_i, pA, :] to 25-bit mask of which pB are NOT killed (bad_B)
            badB_mask = (~kills) @ bits25  # (7^k_g, 25)

            z_list = []
            exact_nZ_o = 0
            for uA, pA_mask in enumerate(uniqA):
                if pA_mask == 0:
                    # Empty alive set in A -> ALL (xi_g, xi_fB) are zero cosets!
                    exact_nZ_o += len(idxA_by_u[uA]) * len(all_fB) * len(all_g)
                    for ia in idxA_by_u[uA]:
                        for ib in range(len(all_fB)):
                            for ig in range(len(all_g)):
                                z_list.append((ig, int(ia), ib))
                    continue
                active_a = [a for a in range(25) if (pA_mask >> a) & 1]
                # For each xi_g, forbidden B-mask is bitwise OR of badB_mask[ig, a] over a in active_a
                forb_B = np.bitwise_or.reduce(badB_mask[:, active_a], axis=1)  # (7^k_g,)
                # A pattern uB survives at ig iff (forb_B[ig] & uniqB[uB]) == 0
                ok_mat = (forb_B[:, None] & uniqB[None, :]) == 0  # (7^k_g, len(uniqB))
                gi_arr, ub_arr = np.nonzero(ok_mat)
                for ig, uB in zip(gi_arr, ub_arr):
                    cnt = len(idxA_by_u[uA]) * len(idxB_by_u[uB])
                    exact_nZ_o += cnt
                    for ia in idxA_by_u[uA]:
                        for ib in idxB_by_u[uB]:
                            z_list.append((int(ig), int(ia), int(ib)))

            assert exact_nZ_o == o["n_zero_cosets"], f"Mismatch |Z|: {exact_nZ_o} vs {o['n_zero_cosets']}"

            # Independently certify strict contraction on this orbit!
            if exact_nZ_o == 0:
                indep_contract = True
                indep_dpsi0_o = float(len(E_o))
                indep_minZ_o = 0.0
            else:
                # Build full n-dim zero coset matrix
                Xi_o = np.zeros((exact_nZ_o, n_val), dtype=np.int64)
                posA_o = [k_g + remA.index(c) for c in fcA]
                posB_o = [k_g + len(remA) + remB.index(c) for c in fcB]
                ig_arr = np.array([t[0] for t in z_list], dtype=np.int64)
                ia_arr = np.array([t[1] for t in z_list], dtype=np.int64)
                ib_arr = np.array([t[2] for t in z_list], dtype=np.int64)
                Xi_o[:, :k_g] = all_g[ig_arr]
                Xi_o[:, posA_o] = all_fA[ia_arr]
                Xi_o[:, posB_o] = all_fB[ib_arr]

                # Canonical sign orbits of E_o
                e_orbs = []
                seen_e = set()
                for row in E_o:
                    t_pos = tuple(row.tolist())
                    t_neg = tuple(((-row) % 7).tolist())
                    k_e = min(t_pos, t_neg)
                    if k_e not in seen_e:
                        seen_e.add(k_e)
                        e_orbs.append(k_e)
                Eo_mat = np.array(e_orbs, dtype=np.int64)  # (m_orb, n)
                m_orb = len(Eo_mat)
                c0_o = np.full(m_orb, 2.0, dtype=np.float64)

                # Active-set NNLS over ALL exact_nZ_o zero cosets
                rng_o = np.random.default_rng(777 + o["orbit_id"])
                init_sz = min(exact_nZ_o, 2500)
                idx_cur = rng_o.choice(exact_nZ_o, size=init_sz, replace=False) if exact_nZ_o > init_sz else np.arange(exact_nZ_o)
                V_o = -2.0 * COS7[(Eo_mat @ Xi_o[idx_cur].T) % 7]
                S_n = psi0_n - 1.0
                indep_contract = False
                indep_dpsi0_o = 0.0
                indep_minZ_o = -1e9
                for _ in range(15):
                    w_o, _ = nnls(V_o, c0_o)
                    x_o = c0_o - V_o @ w_o
                    dpsi0_o = float(c0_o @ x_o)
                    # Evaluate on ALL exact_nZ_o zero cosets in batches
                    vals_all = np.empty(exact_nZ_o, dtype=np.float64)
                    for s0 in range(0, exact_nZ_o, 4096):
                        s1 = min(exact_nZ_o, s0 + 4096)
                        vals_all[s0:s1] = (2.0 * COS7[(Xi_o[s0:s1] @ Eo_mat.T) % 7]) @ x_o
                    minZ_o = float(np.min(vals_all))
                    if dpsi0_o + S_n * minZ_o > 1e-6:
                        indep_contract = True
                        indep_dpsi0_o = dpsi0_o
                        indep_minZ_o = minZ_o
                        break
                    neg_i = np.nonzero(vals_all < -1e-9)[0]
                    if len(neg_i) == 0:
                        indep_contract = (dpsi0_o > 1e-9)
                        indep_dpsi0_o = dpsi0_o
                        indep_minZ_o = minZ_o
                        break
                    k_add = min(400, len(neg_i))
                    add_i = neg_i[np.argpartition(vals_all[neg_i], k_add - 1)[:k_add]] if len(neg_i) > k_add else neg_i
                    keep_o = w_o > 1e-14
                    V_o = np.hstack([V_o[:, keep_o], -2.0 * COS7[(Eo_mat @ Xi_o[add_i].T) % 7]])

            spot_checks.append({
                "orbit_id": o["orbit_id"],
                "rank": props_o["rank"],
                "is_af_zf": props_o["is_af_zf"],
                "n_edges": len(E_o),
                "exact_n_zero_cosets": exact_nZ_o,
                "independent_strict_contraction": indep_contract,
                "indep_dpsi0": indep_dpsi0_o,
                "indep_minZ": indep_minZ_o,
            })

        l_pass = (scalar_errs == 0) and all(sc["independent_strict_contraction"] for sc in spot_checks)
        ladder_res[key] = {
            "pass": l_pass,
            "n_orbits_checked_scalars": len(orbs),
            "scalar_formula_errors": scalar_errs,
            "spot_checks": spot_checks,
        }
        print(f"  [1.3] Ladder {key}: PASS={l_pass} | scalars_ok={scalar_errs==0}/{len(orbs)}, "
              f"spot_checks={len(spot_checks)} ({[sc['exact_n_zero_cosets'] for sc in spot_checks]})", flush=True)
    res["multi_private_ladder"] = ladder_res

    # -------------------------------------------------------------------------
    # 1.4: Probe G26-1A (S(0), 36/16807 absorbing state, star DP, Schur LP)
    # -------------------------------------------------------------------------
    t3 = time.time()
    cw8 = dual_codewords_f7(H8_STAR)
    S_at_0 = {}
    for col in range(8):
        other = [c for c in range(8) if c != col]
        ok = np.all((cw8[:, other] != 3) & (cw8[:, other] != 4), axis=1)
        S_at_0[col] = sorted(set(int(v) for v in cw8[ok, col]))
    s0_ok = all(S_at_0[c] == [0] for c in range(6)) and S_at_0[6] == [0, 3, 4] and S_at_0[7] == [0, 3, 4]

    # Alive-set histograms and exact big-int star DP for col 2 and col 3
    star_checks = {}
    for gc in [2, 3]:
        masks, _, _, _ = build_h8_alive_masks(gc)
        hist = [int(x) for x in np.bincount(masks, minlength=128)]
        abs_cnt = hist[0]
        assert abs_cnt == 36
        # Big-int DP for k = 1..8
        dp = list(hist)
        star_counts = {}
        for k in range(1, 9):
            if k > 1:
                new_dp = [0] * 128
                for m1 in range(128):
                    c1 = dp[m1]
                    if c1 == 0:
                        continue
                    for m2 in range(128):
                        c2 = hist[m2]
                        if c2 == 0:
                            continue
                        new_dp[mask_sumset(m1, m2)] += c1 * c2
                dp = new_dp
            total_z = sum(dp[m] * mask_zero_count(m) for m in range(128))
            star_counts[k] = total_z
        # Compare all k=1..8 against probeG26_1A_out.json
        j_list = d1a["part3_trees_stars_paths"]["k_block_stars"][f"col_{gc}"]
        all_match = all(int(x["n_zero_cosets"]) == star_counts[x["k"]] for x in j_list)
        star_checks[f"col_{gc}"] = {
            "absorbing_empty_count": abs_cnt,
            "k1_Z": star_counts[1],
            "k2_Z": star_counts[2],
            "k3_Z": star_counts[3],
            "all_k1_to_8_exact_match": all_match,
        }

    # Independent Schur-product LP on H_{8,2}^* for col 0, 2, 3, 6
    E8, Ef8, piv8, free8 = enumerate_edges_u(H8_STAR)
    assert len(E8) == 136
    # Find all 2,280 zero cosets of H8_STAR via 6D FFT
    pows6 = 7 ** np.arange(5, -1, -1, dtype=np.int64)
    arr8 = np.zeros(7 ** 6, dtype=np.float64)
    arr8[Ef8 @ pows6] = ALPHA1 ** np.count_nonzero(E8, axis=1)
    psi8_all = 1.0 + sp_fftn(arr8.reshape((7,) * 6), workers=8).real.ravel()
    z8_idx = np.nonzero(psi8_all <= 1e-10)[0]
    assert len(z8_idx) == 2280
    Xi8_z = np.zeros((len(z8_idx), 8), dtype=np.int64)
    for j in range(6):
        Xi8_z[:, free8[j]] = (z8_idx // pows6[j]) % 7
    # Edge sign orbits of E8 (68 orbits)
    e8_orbs = []
    seen8 = set()
    for row in E8:
        tp = tuple(row.tolist())
        tn = tuple(((-row) % 7).tolist())
        ke = min(tp, tn)
        if ke not in seen8:
            seen8.add(ke)
            e8_orbs.append(ke)
    E8o = np.array(e8_orbs, dtype=np.int64)
    assert len(E8o) == 68
    A8_eq = COS7[(E8o @ Xi8_z.T) % 7]  # (68, 2280): A8_eq @ mu = -1
    b8_eq = -np.ones(68, dtype=np.float64)
    schur_checks = {}
    for gc in [0, 2, 3, 6]:
        # Identify which cosets in Xi8_z represent (3, 0) or (4, 0) in glued col `gc`
        # Two coset reps xi, xi' are equivalent mod rowspace(H8_STAR) iff (xi - xi') in rowspace(H8_STAR)
        # Check if (xi - 3*e_gc) or (xi - 4*e_gc) is in cw8!
        cw8_set = set(tuple(row.tolist()) for row in cw8)
        c_obj = np.zeros(len(z8_idx), dtype=np.float64)
        for i in range(len(z8_idx)):
            v3 = Xi8_z[i].copy(); v3[gc] = (v3[gc] - 3) % 7
            v4 = Xi8_z[i].copy(); v4[gc] = (v4[gc] - 4) % 7
            if tuple(v3.tolist()) in cw8_set or tuple(v4.tolist()) in cw8_set:
                c_obj[i] = -1.0
        if np.any(c_obj < 0):
            lp_s = linprog(c=c_obj, A_eq=A8_eq, b_eq=b8_eq, bounds=(0, None), method="highs")
            assert lp_s.success
            max_m34 = float(-lp_s.fun)
        else:
            max_m34 = 0.0
        j_m34 = d1a["part2_markov_and_schur_obstructions"]["blocks"][f"col_{gc}"]["schur_product_obstruction"]["max_mu30_plus_mu40"]
        schur_checks[f"col_{gc}"] = {
            "indep_max_mu30_plus_mu40": max_m34,
            "json_max_mu30_plus_mu40": j_m34,
            "abs_err": abs(max_m34 - j_m34),
        }

    p1_1a_pass = (
        s0_ok
        and all(v["absorbing_empty_count"] == 36 and v["all_k1_to_8_exact_match"] for v in star_checks.values())
        and all(v["abs_err"] < 1e-9 for v in schur_checks.values())
    )
    res["probe_G26_1A_checks"] = {
        "pass": p1_1a_pass,
        "S_at_0": S_at_0,
        "star_checks": star_checks,
        "schur_lp_checks": schur_checks,
        "elapsed_s": round(time.time() - t3, 2),
    }
    print(f"  [1.4] G26-1A S(0), 36/16807, Star DP, Schur LP: PASS={p1_1a_pass} | "
          f"col2 k2={star_checks['col_2']['k2_Z']:,}, k3={star_checks['col_2']['k3_Z']:,}", flush=True)

    res["pillar1_pass"] = (
        p1_23_pass
        and all(v["pass"] for v in res["priv_glue_15_4_26_36"].values())
        and all(v["pass"] for v in ladder_res.values())
        and p1_1a_pass
    )
    return res


# =============================================================================
# Pillar 2: Track 2 Adversarial Verification
# =============================================================================

def poisson_psi_beta(cw: np.ndarray, xi: np.ndarray, beta: np.ndarray) -> float:
    """Direct Poisson evaluation Psi_beta(xi) = 7^{-r} sum_{h in H} prod_j (1 + 2 beta_j cos(2pi(h_j+xi_j)/7))."""
    r = int(round(math.log(len(cw), 7)))
    vals = (cw + xi[None, :]) % 7
    factors = 1.0 + 2.0 * beta[None, :] * COS7[vals]
    return float(np.sum(np.prod(factors, axis=1))) / (7 ** r)


def poisson_grad_closed_form(cw: np.ndarray, xi: np.ndarray, is_zero_coset: bool) -> np.ndarray:
    """Independent closed-form Poisson gradient at beta = alpha_1 * 1."""
    r = int(round(math.log(len(cw), 7)))
    n = cw.shape[1]
    vals = (cw + xi[None, :]) % 7  # (7^r, n)
    is_34 = (vals == 3) | (vals == 4)
    cnt_34 = np.sum(is_34, axis=1)
    g = np.zeros(n, dtype=np.float64)

    # Terms with cnt_34 == 1: unique i where vals == 3 or 4
    idx1 = np.nonzero(cnt_34 == 1)[0]
    if len(idx1) > 0:
        v1 = vals[idx1]
        f1 = F7[v1]
        pos_i = np.argmax(is_34[idx1], axis=1)
        f1_mod = f1.copy()
        f1_mod[np.arange(len(idx1)), pos_i] = 1.0
        prods = np.prod(f1_mod, axis=1) * (-1.0 / ALPHA1)
        np.add.at(g, pos_i, prods)

    if not is_zero_coset:
        idx0 = np.nonzero(cnt_34 == 0)[0]
        if len(idx0) > 0:
            v0 = vals[idx0]
            f0 = F7[v0]
            p0 = np.prod(f0, axis=1)  # (m,)
            # d/dbeta_i = (2*cos(2pi v0_i / 7) / f0_i) * p0
            g += np.sum((2.0 * COS7[v0] / f0) * p0[:, None], axis=0)

    return g / (7 ** r)


def build_h_cyc_indep() -> np.ndarray:
    """Independently compute H_cyc from (x^15 - 1) / (x^4 + 2x^3 + 4x^2 + x + 2) mod 7."""
    num = [6] + [0] * 14 + [1]  # x^15 - 1
    den = [2, 1, 4, 2, 1]       # 2 + x + 4x^2 + 2x^3 + x^4
    q = [0] * 12
    rem = list(num)
    for deg in range(15, 3, -1):
        c = rem[deg] % 7
        q[deg - 4] = c
        if c:
            for j in range(5):
                rem[deg - 4 + j] = (rem[deg - 4 + j] - c * den[j]) % 7
    assert all(x == 0 for x in rem)
    H = np.zeros((4, 15), dtype=np.int64)
    for i in range(4):
        for j, c in enumerate(q):
            H[i, (i + j) % 15] = c
    return H


def verify_pillar2(d2a: Dict[str, Any], d2b: Dict[str, Any]) -> Dict[str, Any]:
    print("\n=== PILLAR 2: TRACK 2 ADVERSARIAL VERIFICATION ===", flush=True)
    res: Dict[str, Any] = {}

    # -------------------------------------------------------------------------
    # 2.1: Zero-FFT Poisson-Gradient Formula & 1st-Order LP on U_1 and H_{8,2}^*
    # -------------------------------------------------------------------------
    t0 = time.time()
    p2_grad = {}
    for name, H_mat, expected_lp in [("U1_7_2", U1_H, 0.49160243820573435), ("H8_2_star", H8_STAR, 0.0)]:
        r, n = H_mat.shape
        k = n - r
        cw = dual_codewords_f7(H_mat)
        E_full, Ef, piv, free = enumerate_edges_u(H_mat)
        pows = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
        arr = np.zeros(7 ** k, dtype=np.float64)
        arr[Ef @ pows] = ALPHA1 ** np.count_nonzero(E_full, axis=1)
        psi_all = 1.0 + sp_fftn(arr.reshape((7,) * k), workers=8).real.ravel()
        z_idx = np.nonzero(psi_all <= 1e-10)[0]
        Xi_z = np.zeros((len(z_idx), n), dtype=np.int64)
        for j in range(k):
            Xi_z[:, free[j]] = (z_idx // pows[j]) % 7

        # Compare closed-form gradient vs 4th-order central finite differences (h=1e-3)
        h_fd = 1e-3
        b0 = np.full(n, ALPHA1, dtype=np.float64)
        def fd4_grad(xi_v: np.ndarray) -> np.ndarray:
            g_out = np.zeros(n, dtype=np.float64)
            for i in range(n):
                bp1 = b0.copy(); bp1[i] += h_fd
                bm1 = b0.copy(); bm1[i] -= h_fd
                bp2 = b0.copy(); bp2[i] += 2.0 * h_fd
                bm2 = b0.copy(); bm2[i] -= 2.0 * h_fd
                g_out[i] = (-poisson_psi_beta(cw, xi_v, bp2) + 8.0 * poisson_psi_beta(cw, xi_v, bp1)
                            - 8.0 * poisson_psi_beta(cw, xi_v, bm1) + poisson_psi_beta(cw, xi_v, bm2)) / (12.0 * h_fd)
            return g_out

        g0_cf = poisson_grad_closed_form(cw, np.zeros(n, dtype=np.int64), is_zero_coset=False)
        g0_fd = fd4_grad(np.zeros(n, dtype=np.int64))
        err0 = float(np.max(np.abs(g0_cf - g0_fd)))

        rng = np.random.default_rng(2026)
        samp = np.arange(len(Xi_z)) if len(Xi_z) <= 50 else rng.choice(len(Xi_z), size=50, replace=False)
        max_err_z = 0.0
        for idx in samp:
            xi = Xi_z[idx]
            g_cf = poisson_grad_closed_form(cw, xi, is_zero_coset=True)
            g_fd = fd4_grad(xi)
            max_err_z = max(max_err_z, float(np.max(np.abs(g_cf - g_fd))))

        # Solve exact n-variable 1st-order LP over ALL zero cosets
        G_z = np.array([poisson_grad_closed_form(cw, xi, is_zero_coset=True) for xi in Xi_z], dtype=np.float64)
        lp_res = linprog(c=-g0_cf, A_ub=-G_z, b_ub=np.zeros(len(G_z)), bounds=[(-1.0, 1.0)] * n, method="highs")
        assert lp_res.success
        lp_val = float(g0_cf @ lp_res.x)
        ok = (err0 < 1e-11 and max_err_z < 1e-11 and abs(lp_val - expected_lp) < 1e-9)
        p2_grad[name] = {
            "pass": ok,
            "n_zero_cosets": len(Xi_z),
            "fd_err_at_0": err0,
            "fd_max_err_on_Z": max_err_z,
            "indep_lp_opt": lp_val,
            "json_lp_opt": d2a["part1_zero_fft_poisson_gradient"][name]["lp_opt"],
        }
        print(f"  [2.1] Poisson Grad & LP on {name}: PASS={ok} | err0={err0:.2e}, errZ={max_err_z:.2e}, LP={lp_val:.8f}", flush=True)

    res["poisson_gradient_and_lp"] = p2_grad

    # -------------------------------------------------------------------------
    # 2.2: True Active-Free d_dual >= 5, 6 Benchmark + H_cyc
    # -------------------------------------------------------------------------
    t1 = time.time()
    af_checks = {}
    for code_name in ["AF_12_4_d6", "AF_13_4_d6", "AF_11_3_d6"]:
        j_rec = d2a["part2_true_af_high_d_dual"][code_name]
        H_c = np.array(j_rec["H"], dtype=np.int64)
        r, n = H_c.shape
        k = n - r
        props = check_dual_properties(H_c)
        E_full, Ef, piv, free = enumerate_edges_u(H_c)
        wts = np.count_nonzero(E_full, axis=1)
        psi0_a1 = 1.0 + float(np.sum(ALPHA1 ** wts))
        b_a1 = ((7 ** k) / psi0_a1) ** (1.0 / n)
        assert abs(b_a1 - TH7) < 1e-11

        pows = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
        idx_e = Ef @ pows
        nz = (E_full != 0)

        def eval_fft_bound(ce: np.ndarray) -> Tuple[float, float, float]:
            arr = np.zeros(7 ** k, dtype=np.float64)
            arr[idx_e] = ce
            eigs = sp_fftn(arr.reshape((7,) * k), workers=8).real.ravel()
            lmin = float(np.min(eigs))
            if lmin >= -1e-12:
                return 1e9, 1.0, 0.0
            lam = ce / (-lmin)
            arr2 = np.zeros(7 ** k, dtype=np.float64)
            arr2[idx_e] = lam
            min_psi = float(1.0 + np.min(sp_fftn(arr2.reshape((7,) * k), workers=8).real))
            eta = max(0.0, -min_psi)
            rt = ((7 ** k) * (1.0 + eta) / (1.0 + eta + float(np.sum(lam)))) ** (1.0 / n)
            return rt, min_psi, eta

        # Extract exact zero cosets
        arr_a1 = np.zeros(7 ** k, dtype=np.float64)
        arr_a1[idx_e] = ALPHA1 ** wts
        psi_a1 = 1.0 + sp_fftn(arr_a1.reshape((7,) * k), workers=8).real.ravel()
        z_idx = np.nonzero(psi_a1 <= 1e-10)[0]
        n_z = len(z_idx)
        assert n_z == j_rec["n_zero_cosets"]

        cw = dual_codewords_f7(H_c)
        g0_c = poisson_grad_closed_form(cw, np.zeros(n, dtype=np.int64), is_zero_coset=False)

        if code_name in ("AF_12_4_d6", "AF_13_4_d6"):
            # Interior-positive (|Z| == 0): optimize Coordinate-Anisotropy via independent Powell/Nelder-Mead
            # Start with 1D line search along g0_c, then coordinate refinement
            best_rt = TH7
            best_beta = np.full(n, ALPHA1, dtype=np.float64)
            for eps in [0.005, 0.01, 0.02, 0.04, 0.08, 0.12, 0.16, 0.22]:
                b_try = ALPHA1 + eps * np.sign(g0_c)
                if np.any(b_try <= 0):
                    continue
                ce = np.prod(np.where(nz, b_try[None, :], 1.0), axis=1)
                rt, _, _ = eval_fft_bound(ce)
                if rt < best_rt:
                    best_rt = rt
                    best_beta = b_try
            # Local Nelder-Mead polish (bounded iterations to keep runtime ~15s)
            def obj_nm(bv):
                if np.any(bv <= 0.01) or np.any(bv > 2.5):
                    return 10.0
                ce = np.prod(np.where(nz, bv[None, :], 1.0), axis=1)
                rt, _, _ = eval_fft_bound(ce)
                return rt
            nm_res = minimize(obj_nm, best_beta, method="Nelder-Mead",
                              options={"maxiter": 60 if k == 8 else 25, "xatol": 1e-3, "fatol": 1e-5})
            if nm_res.fun < best_rt:
                best_beta = nm_res.x
            ce_final = np.prod(np.where(nz, best_beta[None, :], 1.0), axis=1)
            cert_rt, min_psi, eta = eval_fft_bound(ce_final)
            ok = (
                props["is_af_zf"]
                and props["d_dual"] == 6
                and len(E_full) == j_rec["nE"]
                and n_z == 0
                and cert_rt < TH7 - 1e-3
                and min_psi >= -1e-12
            )
            af_checks[code_name] = {
                "pass": ok,
                "d_dual": props["d_dual"],
                "is_af": props["is_af_zf"],
                "B_alpha1_exact": b_a1,
                "nE": len(E_full),
                "n_zero_cosets": n_z,
                "indep_coord_aniso_root": cert_rt,
                "json_coord_aniso_root": j_rec["coord_aniso_root"],
                "indep_min_psi": min_psi,
                "indep_eta": eta,
            }
            print(f"  [2.2] {code_name}: PASS={ok} | d_dual={props['d_dual']}, |Z|={n_z}, "
                  f"indep_CoordAniso={cert_rt:.6f} (json={j_rec['coord_aniso_root']:.6f}) < TH7, min_psi={min_psi:.2e}", flush=True)
        else:
            # AF_11_3_d6: verify LP_coord == 0.0 AND Pair-Aniso < TH7 via exact 7^8 FFT!
            Xi_z = np.zeros((n_z, n), dtype=np.int64)
            for j in range(k):
                Xi_z[:, free[j]] = (z_idx // pows[j]) % 7
            G_c = np.array([poisson_grad_closed_form(cw, xi, is_zero_coset=True) for xi in Xi_z], dtype=np.float64)
            res_c = linprog(c=-g0_c, A_ub=-G_c, b_ub=np.zeros(n_z), bounds=[(-1.0, 1.0)] * n, method="highs")
            lp_c = float(g0_c @ res_c.x)

            # Pair-anisotropy 1st-order LP
            pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
            P_ind = np.column_stack([(nz[:, i] & nz[:, j]).astype(np.float64) for i, j in pairs])
            w_a1 = ALPHA1 ** wts
            g0_p = P_ind.T @ w_a1
            G_p = COS7[(Xi_z[:, free] @ Ef.T) % 7] @ (w_a1[:, None] * P_ind)
            g0_j = np.concatenate([g0_c, g0_p])
            G_j = np.hstack([G_c, G_p])
            res_p = linprog(c=-g0_j, A_ub=-G_j, b_ub=np.zeros(n_z), bounds=[(-1.0, 1.0)] * (n + len(pairs)), method="highs")
            assert res_p.success
            lp_p = float(g0_j @ res_p.x)
            db_p = res_p.x[:n]
            dg_p = res_p.x[n:]

            best_rt = TH7
            best_min_psi = 0.0
            best_eta = 0.0
            for eps in [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 2e-2, 4e-2, 8e-2]:
                b_try = ALPHA1 + eps * db_p
                g_try = 1.0 + eps * dg_p
                if np.any(b_try <= 0) or np.any(g_try <= 0):
                    continue
                ce = np.prod(np.where(nz, b_try[None, :], 1.0), axis=1) * np.prod(np.where(P_ind > 0.5, g_try[None, :], 1.0), axis=1)
                rt, mpsi, eta = eval_fft_bound(ce)
                if rt < best_rt:
                    best_rt, best_min_psi, best_eta = rt, mpsi, eta

            ok = (
                props["is_af_zf"]
                and props["d_dual"] == 6
                and len(E_full) == j_rec["nE"]
                and n_z == 200
                and abs(lp_c) < 1e-9
                and abs(lp_p - j_rec["lp_1st_order_pair"]) < 1e-6
                and best_rt < TH7 - 1e-4
                and best_min_psi >= -1e-12
            )
            af_checks[code_name] = {
                "pass": ok,
                "d_dual": props["d_dual"],
                "is_af": props["is_af_zf"],
                "B_alpha1_exact": b_a1,
                "nE": len(E_full),
                "n_zero_cosets": n_z,
                "indep_lp_coord": lp_c,
                "indep_lp_pair": lp_p,
                "indep_pair_aniso_root": best_rt,
                "json_pair_aniso_root": j_rec["pair_aniso_root"],
                "indep_min_psi": best_min_psi,
                "indep_eta": best_eta,
            }
            print(f"  [2.2] {code_name}: PASS={ok} | LP_coord={lp_c:.2e}, LP_pair={lp_p:.4f}, "
                  f"indep_PairAniso={best_rt:.6f} (json={j_rec['pair_aniso_root']:.6f}) < TH7", flush=True)

    # Cyclic H_cyc verification: AF, d_dual=6, cyclic invariance, and LP_coord == 0.0 via 15 cyclic shifts!
    H_cyc = build_h_cyc_indep()
    props_cyc = check_dual_properties(H_cyc)
    cw_cyc = dual_codewords_f7(H_cyc)
    # Verify cyclic invariance of rowspace(H_cyc)
    cw_set = set(tuple(row.tolist()) for row in cw_cyc)
    cyc_inv = all(tuple(np.roll(row, 1).tolist()) in cw_set for row in H_cyc)
    g0_cyc = poisson_grad_closed_form(cw_cyc, np.zeros(15, dtype=np.int64), is_zero_coset=False)
    g0_const = bool(np.max(np.abs(g0_cyc - g0_cyc[0])) < 1e-12 and g0_cyc[0] > 0)
    # Find a zero coset xi* with nonzero gradient g(xi*) != 0
    rng_c = np.random.default_rng(42)
    xi_star = None
    g_star = None
    for _ in range(20000):
        xi_cand = rng_c.integers(0, 7, size=15, dtype=np.int64)
        vals = (cw_cyc + xi_cand[None, :]) % 7
        if np.all(np.any((vals == 3) | (vals == 4), axis=1)):
            g_cand = poisson_grad_closed_form(cw_cyc, xi_cand, is_zero_coset=True)
            if np.any(g_cand < -1e-9):
                xi_star = xi_cand
                g_star = g_cand
                break
    assert xi_star is not None
    # Build 15 cyclic shifts of g_star and solve LP
    G_cyc15 = np.array([np.roll(g_star, s) for s in range(15)], dtype=np.float64)
    lp_cyc = linprog(c=-g0_cyc, A_ub=-G_cyc15, b_ub=np.zeros(15), bounds=[(-1.0, 1.0)] * 15, method="highs")
    lp_cyc_val = float(g0_cyc @ lp_cyc.x)
    cyc_ok = (
        props_cyc["rank"] == 4
        and props_cyc["is_af_zf"]
        and props_cyc["d_dual"] == 6
        and cyc_inv
        and g0_const
        and abs(lp_cyc_val) < 1e-12
    )
    af_checks["H_cyc_15_4"] = {
        "pass": cyc_ok,
        "rank": props_cyc["rank"],
        "d_dual": props_cyc["d_dual"],
        "is_af": props_cyc["is_af_zf"],
        "cyclic_invariant": cyc_inv,
        "g0_const_val": float(g0_cyc[0]),
        "indep_lp_coord_15shift": lp_cyc_val,
    }
    print(f"  [2.2] H_cyc_15_4: PASS={cyc_ok} | d_dual={props_cyc['d_dual']}, cyc_inv={cyc_inv}, LP_coord={lp_cyc_val:.2e}", flush=True)
    res["af_high_d_dual_benchmark"] = af_checks

    # -------------------------------------------------------------------------
    # 2.3: Probe G26-2B ([13, 8]_7 Arithmetic-Diamond Pruning)
    # -------------------------------------------------------------------------
    t2 = time.time()
    # 2.3a: Verify exact lossless thresholds |F_6| >= 6 and |F_5| >= 20 in F_7^5
    # Enumerate all (c7, c8) orbit types in F_7^5:
    # Either c8 = a * c7 (collinear, a in {0..6}) or c7, c8 linearly independent!
    def s2_size(v1: Tuple[int, ...], v2: Tuple[int, ...]) -> Tuple[int, bool]:
        pts = set()
        for d1 in (-1, 0, 1):
            for d2 in (-1, 0, 1):
                if d1 == 0 and d2 == 0:
                    continue
                pts.add(tuple((d1 * v1[i] + d2 * v2[i]) % 7 for i in range(len(v1))))
        zero = (0,) * len(v1)
        return len(pts), (zero not in pts)

    min_s2 = 999
    e1 = (1, 0, 0, 0, 0)
    e2 = (0, 1, 0, 0, 0)
    e3 = (0, 0, 1, 0, 0)
    # Collinear cases c8 = a * e1, a in 1..6; plus independent case (e1, e2)
    for cand in [(a, 0, 0, 0, 0) for a in range(1, 7)] + [e2]:
        sz, ok0 = s2_size(e1, cand)
        if ok0 and sz < min_s2:
            min_s2 = sz
    s2_collinear_witness_sz, s2_collinear_ok = s2_size(e1, (2, 0, 0, 0, 0))

    # For S_3: up to GL(5, F_7), any (c6, c7, c8) lies in a <=3D subspace.
    # Exhaustively check all (c6=e1, c7 in F_7^2, c8 in F_7^3) where span <= 3D:
    # Actually c6=e1, c7=(a, b, 0) with b in {0, 1}, c8=(c, d, e) with e in {0, 1}!
    # That's only 7*2 * 7*7*2 = 1,372 triples — 100% exhaustive up to GL(5, F_7)!
    min_s3 = 999
    for a in range(7):
        for b in (0, 1):
            v2 = (a, b, 0)
            for c in range(7):
                for d in range(7):
                    for e in (0, 1):
                        v3 = (c, d, e)
                        pts = set()
                        bad = False
                        for d1 in (-1, 0, 1):
                            for d2 in (-1, 0, 1):
                                for d3 in (-1, 0, 1):
                                    if d1 == 0 and d2 == 0 and d3 == 0:
                                        continue
                                    pt = ((d1 + d2 * a + d3 * c) % 7,
                                          (d2 * b + d3 * d) % 7,
                                          (d3 * e) % 7)
                                    if pt == (0, 0, 0):
                                        bad = True
                                        break
                                    pts.add(pt)
                                if bad:
                                    break
                            if bad:
                                break
                        if not bad and len(pts) < min_s3:
                            min_s3 = len(pts)

    # 2.3b: Independent bit-exact check across 500 random depth-6 states + synthetic |F_6|=6 and |F_6|=8
    # Represent F_7^5 as integers 0..16806 in base 7
    N5 = 7 ** 5
    pows5 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    ALL5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)
    # Build D_0 = {0, ±1}^5 (3^5 = 243 elements)
    D0_vecs = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int32)
    D0_mask = np.zeros(N5, dtype=bool)
    D0_mask[D0_vecs @ pows5] = True

    def add_col_to_D(D_mask: np.ndarray, c_vec: np.ndarray) -> np.ndarray:
        idx = np.nonzero(D_mask)[0]
        V = ALL5[idx].astype(np.int32)
        Vp = (V + c_vec[None, :]) % 7
        Vm = (V - c_vec[None, :]) % 7
        out = D_mask.copy()
        out[Vp @ pows5] = True
        out[Vm @ pows5] = True
        return out

    def exists_8th_col_naive(D6_mask: np.ndarray) -> bool:
        F6_idx = np.nonzero(~D6_mask)[0]
        if len(F6_idx) == 0:
            return False
        for c7_id in F6_idx:
            D7 = add_col_to_D(D6_mask, ALL5[c7_id].astype(np.int32))
            if not np.all(D7):
                return True
        return False

    def exists_diamond_in_F6(D6_mask: np.ndarray) -> bool:
        F6_idx = np.nonzero(~D6_mask)[0]
        if len(F6_idx) < 6:
            return False
        F6_set = set(int(x) for x in F6_idx)
        F6_vecs = ALL5[F6_idx].astype(np.int32)
        for i in range(len(F6_idx)):
            v1 = F6_vecs[i]
            for j in range(i, len(F6_idx)):
                v2 = F6_vecs[j]
                sp = int(((v1 + v2) % 7) @ pows5)
                if sp in F6_set:
                    sm = int(((v1 - v2) % 7) @ pows5)
                    if sm in F6_set:
                        return True
        return False

    rng_d = np.random.default_rng(20260226)
    n_rand = 500
    discrepancies = 0
    for _ in range(n_rand):
        D = D0_mask.copy()
        ok_state = True
        for _step in range(6):
            free_ids = np.nonzero(~D)[0]
            if len(free_ids) == 0:
                ok_state = False
                break
            cid = int(free_ids[int(rng_d.integers(0, len(free_ids)))])
            D = add_col_to_D(D, ALL5[cid].astype(np.int32))
        if not ok_state:
            continue
        r_naive = exists_8th_col_naive(D)
        r_diam = exists_diamond_in_F6(D)
        if r_naive != r_diam:
            discrepancies += 1

    # Synthetic |F_6| = 6 collinear case: F_6 = {±v, ±2v, ±3v}
    v_syn = np.array([1, 2, 3, 4, 5], dtype=np.int32)
    D_syn6 = np.ones(N5, dtype=bool)
    for mult in [1, 2, 3, 4, 5, 6]:
        D_syn6[int(((mult * v_syn) % 7) @ pows5)] = False
    syn6_naive = exists_8th_col_naive(D_syn6)
    syn6_diam = exists_diamond_in_F6(D_syn6)
    assert syn6_naive is True and syn6_diam is True

    # Synthetic |F_6| = 8 independent case: F_6 = {±u, ±v, ±(u+v), ±(u-v)}
    u_syn = np.array([1, 0, 2, 0, 3], dtype=np.int32)
    w_syn = np.array([0, 1, 0, 2, 1], dtype=np.int32)
    D_syn8 = np.ones(N5, dtype=bool)
    for d1 in (-1, 0, 1):
        for d2 in (-1, 0, 1):
            if d1 == 0 and d2 == 0:
                continue
            D_syn8[int(((d1 * u_syn + d2 * w_syn) % 7) @ pows5)] = False
    syn8_naive = exists_8th_col_naive(D_syn8)
    syn8_diam = exists_diamond_in_F6(D_syn8)
    assert syn8_naive is True and syn8_diam is True

    p2_2b_pass = (
        min_s2 == 6
        and s2_collinear_witness_sz == 6
        and s2_collinear_ok
        and min_s3 == 20
        and discrepancies == 0
        and syn6_naive and syn6_diam
        and syn8_naive and syn8_diam
    )
    res["diamond_pruning_13_8"] = {
        "pass": p2_2b_pass,
        "exact_min_S2_threshold": min_s2,
        "exact_min_S3_threshold": min_s3,
        "random_depth6_tested": n_rand,
        "discrepancies": discrepancies,
        "synthetic_collinear_F6_6_both_true": bool(syn6_naive and syn6_diam),
        "synthetic_indep_F6_8_both_true": bool(syn8_naive and syn8_diam),
        "elapsed_s": round(time.time() - t2, 2),
    }
    print(f"  [2.3] [13,8]_7 Diamond Pruning: PASS={p2_2b_pass} | min|S2|={min_s2}, min|S3|={min_s3}, "
          f"discrepancies={discrepancies}/{n_rand}, syn6/syn8=True", flush=True)

    res["pillar2_pass"] = (
        all(v["pass"] for v in p2_grad.values())
        and all(v["pass"] for v in af_checks.values())
        and p2_2b_pass
    )
    return res


# =============================================================================
# Pillar 3: Strict Workspace & Read-Only Hygiene Audit
# =============================================================================

def verify_pillar3() -> Dict[str, Any]:
    print("\n=== PILLAR 3: WORKSPACE & READ-ONLY HYGIENE AUDIT ===", flush=True)
    pycaches = [str(p) for p in ROOT.rglob("__pycache__") if p.is_dir()]
    bad_exts = {".pyc", ".pyo", ".bin", ".o", ".so", ".a", ".out"}
    bad_files = []
    non_py_execs = []
    for p in ROOT.rglob("*"):
        if p.is_file():
            if p.suffix in bad_exts:
                bad_files.append(str(p))
            elif os.access(p, os.X_OK) and p.suffix != ".py":
                non_py_execs.append(str(p))
    scratch_files = [str(p) for p in SCRATCH_DIR.iterdir()] if SCRATCH_DIR.exists() else []
    git_out = subprocess.check_output(
        ["git", "-C", "/home/callard/shannon", "status", "--short", "--untracked-files=no"],
        text=True,
    ).strip()
    modified_tracked = [line for line in git_out.splitlines() if line.strip()]

    p3_pass = (
        len(pycaches) == 0
        and len(bad_files) == 0
        and len(non_py_execs) == 0
        and len(scratch_files) == 0
        and len(modified_tracked) == 0
    )
    print(f"  [3] Hygiene: PASS={p3_pass} | pycache={len(pycaches)}, bad_files={len(bad_files)}, "
          f"non_py_execs={len(non_py_execs)}, scratch={len(scratch_files)}, git_mod={len(modified_tracked)}", flush=True)
    return {
        "pass": p3_pass,
        "pycache_dirs": pycaches,
        "bad_ext_files": bad_files,
        "non_py_executables": non_py_execs,
        "scratch_leftovers": scratch_files,
        "git_modified_tracked": modified_tracked,
    }


def main() -> None:
    t_start = time.time()
    with open(T1_DIR / "probeG26_1A_out.json") as f:
        d1a = json.load(f)
    with open(T1_DIR / "probeG26_1B_out.json") as f:
        d1b = json.load(f)
    with open(T2_DIR / "probeG26_2A_out.json") as f:
        d2a = json.load(f)
    with open(T2_DIR / "probeG26_2B_out.json") as f:
        d2b = json.load(f)

    p1 = verify_pillar1(d1a, d1b)
    p2 = verify_pillar2(d2a, d2b)
    p3 = verify_pillar3()

    overall_pass = bool(p1["pillar1_pass"] and p2["pillar2_pass"] and p3["pass"])
    out = {
        "audit_verdict": "PASS" if overall_pass else "FAIL",
        "total_elapsed_s": round(time.time() - t_start, 2),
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
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return str(obj)

    out_path = AUDIT_DIR / "audit_gen26_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, default=_json_default)
    print(f"\n=== OVERALL AUDIT VERDICT: {out['audit_verdict']} ({out['total_elapsed_s']:.2f}s) ===", flush=True)
    print(f"Saved: {out_path}", flush=True)


if __name__ == "__main__":
    main()
