#!/home/callard/shannon/.venv/bin/python
"""Plane 1 — Wave 3 Phase B (`P1-H2.v3`): Coupled Shift-Quotient Z_Gal Quartic/Active-Channel SOS:
Ingests Plane 2's `#36` `p2_w3_phaseA_shift_las2.json` (`72` `y_2*` orbits + `Active A_4` dual
channels) and resolves Plane 2's `4.84%` Rank-1 `Q_idem` Capture Wall via exact 3-channel
(`Z*Z`, `Z*A` b0_3pt, `A*A`) active decomposition, exact Clarabel `Las_2^+` subspace-projection
ladder on `C_7^2` + `Q_125` (`G1 = 0`), and `Rule #1` `I_2^{1,2,3}` scaling!

100% FIXED-ITERATION DETERMINISTIC (ZERO wall-clock caps, ZERO ortools import, RAYON_NUM_THREADS=1,
Clarabel max_threads=1, sparse CSC block assembly, < 1 GiB RSS, -W error clean).
Strictly honors QUOTIENT-SCOPE: 7 * Las_2^+(Q_343) <= Las_2^+(C_7^4) (lower bound on full Las_2^+,
NEVER claimed as an upper bound on alpha(C_7^4)=108 or Theta(C_7)).

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  p1_h2_v3_shift_quotient_sos.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["RAYON_NUM_THREADS"] = "1"

import gc
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.fft import fftn, ifftn
from scipy.sparse import csc_matrix

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1")
P1_PHASEA_JSON = OUT_DIR / "p1_w3_phaseA_handoff.json"
P2_PHASEA_JSON = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2/p2_w3_phaseA_shift_las2.json")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1_7 = 1.0 + 2.0 * C0_7
COS7 = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
TILDE_G7 = np.array([1.0 + 2.0 * C0_7 * COS7[k] for k in range(7)], dtype=np.float64) / Z1_7
TILDE_G7[3] = 0.0
TILDE_G7[4] = 0.0
GAMMA1_7 = float(TILDE_G7[1])
GAMMA2_7 = float(TILDE_G7[2])

TH5 = math.sqrt(5.0)
C0_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
Z1_5 = 1.0 + 2.0 * C0_5
COS5 = np.cos(2.0 * math.pi * np.arange(5) / 5.0)
TILDE_G5 = np.array([1.0 + 2.0 * C0_5 * COS5[k] for k in range(5)], dtype=np.float64) / Z1_5
TILDE_G5[2] = 0.0
TILDE_G5[3] = 0.0
GAMMA1_5 = float(TILDE_G5[1])


def process_mem_mib() -> tuple[float, float]:
    hwm_kib = 0.0
    peak_kib = 0.0
    with open("/proc/self/status", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                hwm_kib = float(line.split()[1])
            elif line.startswith("VmPeak:"):
                peak_kib = float(line.split()[1])
    return hwm_kib / 1024.0, peak_kib / 1024.0


# ---------------------------------------------------------------------------
# PART 2A: Exact Ingestion & Spectral Audit of Plane 2's Q_343 Las_2^+ Primal
#          & Exact 3-Channel (Z*Z, Z*A, A*A) Active Decomposition on Q_343/Q_125
# ---------------------------------------------------------------------------

def build_shift_quotient_geometry(p: int, shift: tuple[int, int, int, int]) -> dict[str, Any]:
    s_vec = np.array(shift, dtype=np.int64) % p
    piv = next(i for i in range(4) if int(s_vec[i]) != 0)
    s_norm = (s_vec * pow(int(s_vec[piv]), -1, p)) % p
    free_axes = [i for i in range(4) if i != piv]
    N = p ** 3
    reps = np.zeros((N, 4), dtype=np.int64)
    for idx, t3 in enumerate(itertools.product(range(p), repeat=3)):
        for j, ax in enumerate(free_axes):
            reps[idx, ax] = t3[j]
    is_edge = np.zeros(N, dtype=bool)
    for t in range(p):
        cand = (reps + t * s_norm[None, :]) % p
        lee = np.minimum(cand, p - cand)
        is_edge |= np.all(lee <= 1, axis=1)
    is_edge[0] = False

    # Dual chars in s^perp
    chars_4d = np.zeros((N, 4), dtype=np.int64)
    for idx, t3 in enumerate(itertools.product(range(p), repeat=3)):
        s_dot = 0
        for j, ax in enumerate(free_axes):
            chars_4d[idx, ax] = t3[j]
            s_dot += t3[j] * int(s_norm[ax])
        chars_4d[idx, piv] = (-s_dot) % p

    lee_c = np.minimum(chars_4d, p - chars_4d)
    wt4_c = np.sum(chars_4d != 0, axis=1)
    if p == 7:
        n1_c = np.sum(lee_c == 1, axis=1)
        n2_c = np.sum(lee_c == 2, axis=1)
        n3_c = np.sum(lee_c == 3, axis=1)
        z_mask = n3_c >= 1
        a_mask = (n3_c == 0) & ((n1_c + n2_c) > 0)
        w0_c = np.where(a_mask, (GAMMA1_7 ** n1_c) * (GAMMA2_7 ** n2_c), 0.0)
        w1_c = np.where(a_mask, (GAMMA1_7 ** n1_c), 0.0)
    else:
        n1_c = np.sum(lee_c == 1, axis=1)
        n2_c = np.sum(lee_c == 2, axis=1)
        z_mask = n2_c >= 1
        a_mask = (n2_c == 0) & (n1_c > 0)
        w0_c = np.where(a_mask, (GAMMA1_5 ** n1_c), 0.0)
        w1_c = w0_c.copy()
    z0_mask = z_mask.copy()
    z0_mask[0] = True

    # Stab_{B_4}(<s>)
    s_line = {tuple(((t * s_norm) % p).tolist()) for t in range(1, p)}
    stab_mats = []
    for perm in itertools.permutations((0, 1, 2, 3)):
        for signs in itertools.product((1, p - 1), repeat=4):
            M = np.zeros((4, 4), dtype=np.int64)
            for i in range(4):
                M[i, perm[i]] = signs[i]
            if tuple(((M @ s_norm) % p).tolist()) in s_line:
                stab_mats.append(M)
    pows3 = np.array([p * p, p, 1], dtype=np.int64)
    stab_act = np.zeros((len(stab_mats), N), dtype=np.int64)
    for gi, M in enumerate(stab_mats):
        img = (reps @ M.T) % p
        img = (img - np.outer(img[:, piv], s_norm)) % p
        stab_act[gi] = img[:, free_axes] @ pows3

    return {
        "p": p,
        "N": N,
        "piv": piv,
        "free_axes": free_axes,
        "s_norm": s_norm,
        "reps": reps,
        "is_edge": is_edge,
        "chars_4d": chars_4d,
        "wt4_c": wt4_c,
        "n2_c": n2_c,
        "a_mask": a_mask,
        "z0_mask": z0_mask,
        "w0_c": w0_c,
        "w1_c": w1_c,
        "stab_act": stab_act,
    }


def eval_3channel_active_decomp_witness(geom: dict[str, Any], chosen_cosets: list[int], label: str) -> dict[str, Any]:
    """Exact 3-channel active decomposition of binary indicator f = g_Z + f_A:
      On EVERY active char chi in A: hat(f_A) = hat(g_Z^2) + 2*hat(g_Z*f_A) + hat(f_A^2)
      and u_2(chi) = hat(f * (g_Z - 1))(chi) = -hat(f * f_A)(chi) (the exact b0_3pt Z*A defect!).
    ALL channels vanish identically (G1 = 0) on C5^4_lin25 and C5^4_nonlin25!
    """
    p = geom["p"]
    N = geom["N"]
    reps = geom["reps"]
    free_axes = geom["free_axes"]
    shape3 = (p, p, p)
    sz = len(chosen_cosets)
    f = np.zeros(shape3, dtype=np.float64)
    for ci in chosen_cosets:
        c3 = reps[ci, free_axes]
        f[c3[0], c3[1], c3[2]] = 1.0
    f_hat = fftn(f, workers=1).ravel()
    z0_mask = geom["z0_mask"]
    a_mask = geom["a_mask"]
    wt4_c = geom["wt4_c"]
    n2_c = geom["n2_c"]

    gZ = np.real(ifftn(np.where(z0_mask, f_hat, 0.0j).reshape(shape3), workers=1))
    fA = f - gZ

    # Exact Fourier transforms of the 3 quadratic channels + on-I binary defect f*(g_Z - 1)
    h_ZZ = fftn(gZ * gZ, workers=1).ravel()
    h_ZA = fftn(gZ * fA, workers=1).ravel()
    h_AA = fftn(fA * fA, workers=1).ravel()
    h_f_def = fftn(f * (gZ - 1.0), workers=1).ravel()  # == -fftn(f * fA)

    # Verify exact algebraic identity on ALL active chars chi in A:
    #   f_hat(chi) == h_ZZ(chi) + 2*h_ZA(chi) + h_AA(chi)
    id_err = float(np.max(np.abs(f_hat[a_mask] - (h_ZZ[a_mask] + 2.0 * h_ZA[a_mask] + h_AA[a_mask]))))
    assert id_err < 1e-11, f"3-channel identity error {id_err}"

    denom = float(N * sz)
    Q_idem = float(np.sum((gZ * (1.0 - gZ)) ** 2)) / sz
    Q_ZZ_A = float(np.sum(np.abs(h_ZZ[a_mask]) ** 2)) / denom
    Q_ZA_A = float(np.sum(np.abs(2.0 * h_ZA[a_mask]) ** 2)) / denom
    Q_AA_A = float(np.sum(np.abs(h_AA[a_mask]) ** 2)) / denom
    Q_fA_sq_A = float(np.sum(np.abs(f_hat[a_mask]) ** 2)) / denom
    Q_onI_def_tot = float(np.sum(np.abs(h_f_def) ** 2)) / denom
    Q_onI_def_A = float(np.sum(np.abs(h_f_def[a_mask]) ** 2)) / denom
    Q_onI_def_Z0 = float(np.sum(np.abs(h_f_def[z0_mask]) ** 2)) / denom
    # Exact physical check: Q_onI_def_tot == (1/|I|) sum_{x in I} (1 - g_Z(x))^2!
    phys_def = float(np.sum((f * (1.0 - gZ)) ** 2)) / sz
    assert abs(Q_onI_def_tot - phys_def) < 1e-11

    # Breakdown by wt_4 = 2, 3, 4 on Active A!
    by_wt4 = {}
    for wv in (2, 3, 4):
        m_w = a_mask & (wt4_c == wv)
        by_wt4[f"wt4_{wv}"] = {
            "n_chars": int(np.sum(m_w)),
            "fA_L2": float(np.sum(np.abs(f_hat[m_w]) ** 2)) / denom,
            "Q_ZZ_A": float(np.sum(np.abs(h_ZZ[m_w]) ** 2)) / denom,
            "Q_2ZA_A": float(np.sum(np.abs(2.0 * h_ZA[m_w]) ** 2)) / denom,
            "Q_AA_A": float(np.sum(np.abs(h_AA[m_w]) ** 2)) / denom,
            "Q_onI_def_A": float(np.sum(np.abs(h_f_def[m_w]) ** 2)) / denom,
        }

    # Breakdown by n_2 = 0, 1, 2, 3, 4 on Active A!
    by_n2 = {}
    for nv in range(5):
        m_n = a_mask & (n2_c == nv)
        if int(np.sum(m_n)) == 0:
            continue
        by_n2[f"n2_{nv}"] = {
            "n_chars": int(np.sum(m_n)),
            "fA_L2": float(np.sum(np.abs(f_hat[m_n]) ** 2)) / denom,
            "Q_ZZ_A": float(np.sum(np.abs(h_ZZ[m_n]) ** 2)) / denom,
            "Q_2ZA_A": float(np.sum(np.abs(2.0 * h_ZA[m_n]) ** 2)) / denom,
            "Q_onI_def_A": float(np.sum(np.abs(h_f_def[m_n]) ** 2)) / denom,
        }

    return {
        "label": label,
        "p": p,
        "n_cosets": sz,
        "identity_err": id_err,
        "Q_idem": Q_idem,
        "Q_ZZ_A_spill": Q_ZZ_A,
        "Q_2ZA_A_cross": Q_ZA_A,
        "Q_AA_A_self": Q_AA_A,
        "fA_L2_total": Q_fA_sq_A,
        "Q_onI_def_total": Q_onI_def_tot,
        "Q_onI_def_A": Q_onI_def_A,
        "Q_onI_def_Z0": Q_onI_def_Z0,
        "ratio_2ZA_over_ZZ_on_A": float(Q_ZA_A / Q_ZZ_A) if Q_ZZ_A > 1e-12 else 0.0,
        "by_wt4_on_A": by_wt4,
        "by_n2_on_A": by_n2,
    }


def part2A_ingest_plane2_and_3channel_audit() -> dict[str, Any]:
    print("=== Part 2A: Ingesting Plane 2 Q_343 Las_2^+ Primal & Exact 3-Channel Active Decomposition ===")
    t0 = time.perf_counter()
    p1_d = json.loads(P1_PHASEA_JSON.read_text())
    p2_d = json.loads(P2_PHASEA_JSON.read_text())

    g7 = build_shift_quotient_geometry(7, (1, 2, 3, 1))
    g5_lin = build_shift_quotient_geometry(5, (1, 2, 1, 2))
    g5_nl = build_shift_quotient_geometry(5, (0, 0, 1, 2))

    # 1. Independently reconstruct Plane 2's 343-vertex y_2*(x) from its 72 exported orbits!
    p2_full = p2_d["primary_Q343_C7_4_shift"]["full_wt4_le_4"]
    p2_dp = p2_full["dual_and_primal_decomp"]
    y2_orbs_p2 = p2_dp["primal_y2_orbits"]
    assert len(y2_orbs_p2) == 72

    # Note normalization in Plane 2 JSON: y2_norm_over_y1 = y2_primal / y1 = y_cond(x)!
    # Reconstruct full 343-vector y_cond(x) via Stab_{B_4}(<(1,2,3,1)>) action!
    y_cond = np.zeros(343, dtype=np.float64)
    y_cond[0] = 1.0
    filled = np.zeros(343, dtype=bool)
    filled[0] = True
    stab_act = g7["stab_act"]
    for o in y2_orbs_p2:
        ri = int(o["rep_idx"])
        val = float(o["y2_norm_over_y1"])
        for gi in range(len(stab_act)):
            ti = int(stab_act[gi, ri])
            y_cond[ti] = val
            filled[ti] = True
    # Every non-edge must be filled, every edge must be 0!
    assert np.all(y_cond[g7["is_edge"]] == 0.0)
    assert np.all(filled[~g7["is_edge"]])

    # Exact 3D Radix-7 FFT of y_cond -> spec_norm(chi) = |f_hat(chi)|^2 / |I| (exact PSD check!)
    y_hat = np.real(fftn(y_cond.reshape((7, 7, 7)), workers=1)).ravel()
    imag_y = float(np.max(np.abs(np.imag(fftn(y_cond.reshape((7, 7, 7)), workers=1)))))
    assert imag_y < 1e-12
    min_yhat = float(np.min(y_hat))
    dc_yhat = float(y_hat[0])  # == s_dc in quotient!
    a_mask = g7["a_mask"]
    w0_c = g7["w0_c"]
    w1_c = g7["w1_c"]
    # Exact Lovasz conservation check in quotient: 0.5 * sum_{chi in A} w0_c(chi) * y_hat(chi) == 0.5*(TH7^4/7 - dc_yhat)
    ea_b0_q = 0.5 * float(np.sum(w0_c[a_mask] * y_hat[a_mask]))
    ea_b1_q = 0.5 * float(np.sum(w1_c[a_mask] * y_hat[a_mask]))
    fl_dc_q = 0.5 * ((TH7 ** 4) / 7.0 - dc_yhat)
    cons_err = abs(ea_b0_q - fl_dc_q)
    assert cons_err < 1e-10, f"Plane 2 y_2* Lovasz conservation mismatch: {cons_err}"
    # Verify exact match with Plane 2's reported lifted metrics (7 * quotient)!
    p2_m = p2_dp["primal_y2_fourier_zgal_metrics"]
    assert abs(7.0 * ea_b1_q - float(p2_m["EA_b1"])) < 1e-4

    # Map Plane 2's primal active spectral mass AND dual trace share across (wt4, n2) shells!
    shell_audit = {}
    for wv in (2, 3, 4):
        mw = a_mask & (g7["wt4_c"] == wv)
        shell_audit[f"wt4_{wv}"] = {
            "n_chars": int(np.sum(mw)),
            "p2_primal_spec_sum": float(np.sum(y_hat[mw])),
            "p2_primal_EA_b1_share": float(0.5 * np.sum(w1_c[mw] * y_hat[mw]) / ea_b1_q),
        }
    for nv in range(5):
        mn = a_mask & (g7["n2_c"] == nv)
        shell_audit[f"n2_{nv}"] = {
            "n_chars": int(np.sum(mn)),
            "p2_primal_spec_sum": float(np.sum(y_hat[mn])),
            "p2_primal_EA_b1_share": float(0.5 * np.sum(w1_c[mn] * y_hat[mn]) / ea_b1_q),
        }

    print(
        f"  [Plane 2 Q_343 y_2* Cross-Audit] dc_q={dc_yhat:.5f} (7x={7*dc_yhat:.3f}), min_yhat={min_yhat:+.5f}, "
        f"cons_err={cons_err:.2e}, EA_b1_q={ea_b1_q:.5f} (7x={7*ea_b1_q:.4f}, ratio_dc={ea_b1_q/fl_dc_q:.3f}x)"
    )

    # 2. Exact 3-channel active decomposition on C_5^4 G1 calibrations + C7^4_shift(105)!
    cosets_15 = p1_d["part2_p1h2_v3_shift_quotient_handoff"]["witness_C7_4_shift105_cosets15"]
    pows5 = np.array([25, 5, 1], dtype=np.int64)
    c5_lin_cos = [int(np.array([0, b, (2 * b) % 5]) @ pows5) for b in range(5)]
    c5_nl_cos = [int(np.array([x, (2 * x) % 5, 1 if x == 0 else 0]) @ pows5) for x in range(5)]

    dc_c5_lin = eval_3channel_active_decomp_witness(g5_lin, c5_lin_cos, "C5^4_lin25_Q125")
    dc_c5_nl = eval_3channel_active_decomp_witness(g5_nl, c5_nl_cos, "C5^4_nonlin25_Q125")
    dc_c7_105 = eval_3channel_active_decomp_witness(g7, cosets_15, "C7^4_shift105_Q343")
    for dc5 in (dc_c5_lin, dc_c5_nl):
        assert dc5["Q_idem"] < 1e-12 and dc5["Q_2ZA_A_cross"] < 1e-12 and dc5["Q_onI_def_total"] < 1e-12

    print(
        f"  [3-Channel Active Decomp C7^4_shift(105)] fA_L2={dc_c7_105['fA_L2_total']:.5f} | "
        f"Q_ZZ_A={dc_c7_105['Q_ZZ_A_spill']:.5f}, Q_2ZA_A={dc_c7_105['Q_2ZA_A_cross']:.5f} ({dc_c7_105['ratio_2ZA_over_ZZ_on_A']:.2f}x ZZ!), "
        f"Q_AA_A={dc_c7_105['Q_AA_A_self']:.5f} | Q_onI_def={dc_c7_105['Q_onI_def_total']:.5f} (A={dc_c7_105['Q_onI_def_A']:.5f})"
    )

    # 3. Rule #1 scaling of Q_idem, Q_spill_A^(beta=1), Q_2ZA_A, and Q_onI_def on I_2^{\boxtimes k} (k=1, 2, 3)!
    I2_10 = np.array(json.loads((CERT_DIR / "witness_k2_10.json").read_text())["words"], dtype=np.int64)
    rule1_rows = []
    for k_pow in (1, 2, 3):
        d_k = 2 * k_pow
        shape_k = (7,) * d_k
        N_k = 7 ** d_k
        # Build indicator via Kronecker product!
        f2 = np.zeros((7, 7), dtype=np.float64)
        f2[I2_10[:, 0], I2_10[:, 1]] = 1.0
        fk = f2
        for _ in range(k_pow - 1):
            fk = np.multiply.outer(fk, f2)
        fk = fk.reshape(shape_k)
        sz_k = 10 ** k_pow
        fk_hat = fftn(fk, workers=1).ravel()
        # Exact masks on Z_7^{2k} using Kronecker products of 1D Lee flags!
        lee1 = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int64)
        # Build z0_mask = (n3 == 0) False except DC? No, z0_mask = (n3 >= 1) U {0}!
        # Product of (lee != 3) gives {0} U Active!
        no3 = np.array([True, True, True, False, False, True, True], dtype=bool)
        no3_k = no3
        for _ in range(d_k - 1):
            no3_k = np.logical_and.outer(no3_k, no3)
        no3_k = no3_k.ravel()
        a_m = no3_k.copy()
        a_m[0] = False
        z0_m = ~a_m
        # Beta=1 weight on A: prod_j (1 if lee=0,2 else gamma1)
        w1_1d = np.array([1.0, GAMMA1_7, 1.0, 0.0, 0.0, 1.0, GAMMA1_7], dtype=np.float64)
        w1_k = w1_1d
        for _ in range(d_k - 1):
            w1_k = np.multiply.outer(w1_k, w1_1d)
        w1_k = np.where(a_m, w1_k.ravel(), 0.0)

        gZ_k = np.real(ifftn(np.where(z0_m, fk_hat, 0.0j).reshape(shape_k), workers=1))
        fA_k = fk - gZ_k
        hZZ_k = fftn(gZ_k * gZ_k, workers=1).ravel()
        hZA_k = fftn(gZ_k * fA_k, workers=1).ravel()
        hfdef_k = fftn(fk * (gZ_k - 1.0), workers=1).ravel()
        den_k = float(N_k * sz_k)
        q_idem_k = float(np.sum((gZ_k * (1.0 - gZ_k)) ** 2)) / sz_k
        q_zz_a_k = float(np.sum(np.abs(hZZ_k[a_m]) ** 2)) / den_k
        q_spill_b1_k = float(np.sum(w1_k[a_m] * (np.abs(hZZ_k[a_m]) ** 2))) / den_k
        q_2za_a_k = float(np.sum(np.abs(2.0 * hZA_k[a_m]) ** 2)) / den_k
        q_oni_def_k = float(np.sum(np.abs(hfdef_k) ** 2)) / den_k
        q_oni_def_A_k = float(np.sum(np.abs(hfdef_k[a_m]) ** 2)) / den_k
        ea_b1_k = 0.5 * float(np.sum(w1_k[a_m] * (np.abs(fk_hat[a_m]) ** 2) / sz_k))
        fl_k = 0.5 * ((TH7 ** d_k) - sz_k)
        rule1_rows.append({
            "k": k_pow,
            "dim": d_k,
            "size": sz_k,
            "EA_b1_over_floor": float(ea_b1_k / fl_k),
            "Q_idem": q_idem_k,
            "Q_ZZ_A": q_zz_a_k,
            "Q_spill_A_beta1": q_spill_b1_k,
            "Q_2ZA_A": q_2za_a_k,
            "Q_onI_def_total": q_oni_def_k,
            "Q_onI_def_A": q_oni_def_A_k,
        })
        print(
            f"  [Rule #1 I_2^{k_pow} (C_7^{d_k})] EA_b1/fl={ea_b1_k/fl_k:.3f}x | "
            f"Q_idem={q_idem_k:.5f} | Q_spill_b1={q_spill_b1_k:.5f} | Q_2ZA_A={q_2za_a_k:.5f} | Q_onI_def={q_oni_def_k:.5f}"
        )
        del fk, fk_hat, gZ_k, fA_k, hZZ_k, hZA_k, hfdef_k
        gc.collect()

    return {
        "plane2_Q343_y2_cross_audit": {
            "dc_quotient": dc_yhat,
            "dc_lifted": 7.0 * dc_yhat,
            "min_yhat_psd": min_yhat,
            "lovasz_conservation_err": cons_err,
            "EA_b1_quotient": ea_b1_q,
            "EA_b1_lifted": 7.0 * ea_b1_q,
            "EA_b1_over_floor_dc": float(ea_b1_q / fl_dc_q),
            "p2_reported_Q_idem": float(p2_dp["primal_quartic_sos_on_Las2_y"]["Q_idem_quartic_SOS"]),
            "p2_reported_Q_spill_b1": float(p2_dp["primal_quartic_sos_on_Las2_y"]["Q_spill_A_beta1"]),
            "p2_rank1_dual_trace_capture_frac": float(p2_dp["dual_quartic_sos_alignment"]["rank1_quartic_sos_trace_fraction"]),
            "p2_Active_A4_n2_0_plus_1_AZ4pt_share": float(
                (p2_dp["dual_by_zgal_sector"]["Active_A4_n2_0"]["sum_AZ_4pt"] + p2_dp["dual_by_zgal_sector"]["Active_A4_n2_1"]["sum_AZ_4pt"])
                / (p2_dp["dual_by_zgal_sector"]["Active_A4_all"]["sum_AZ_4pt"] + p2_dp["dual_by_zgal_sector"]["Z_Gal_all"]["sum_AZ_4pt"])
            ),
            "shell_breakdown": shell_audit,
        },
        "three_channel_active_decomp": {
            "C5_4_lin25_G1": dc_c5_lin,
            "C5_4_nonlin25_G1": dc_c5_nl,
            "C7_4_shift105_Q343": dc_c7_105,
        },
        "rule1_scaling_I2_k": rule1_rows,
        "elapsed_s": float(time.perf_counter() - t0),
    }


# ---------------------------------------------------------------------------
# PART 2B: Exact Clarabel Las_2^+ Subspace-Projection & Minimization Ladder
#          on C_7^2 (49 verts, 39 vars) & Q_125 = C_5^4 / <(1,2,1,2)> (28 vars, G1=0)!
# ---------------------------------------------------------------------------

def build_exact_las2_problem_c_p_sq(p: int) -> dict[str, Any]:
    """Build exact B_2-invariant Las_2^+(C_p^2) moment basis (all 2pt, 3pt, 4pt orbits),
    plus exact real center-of-mass Fourier blocks M_core(chi) AND exact linear vectors
    w_ZZ(chi), w_fZ(chi) for Q_idem, Q_spill_A^(beta=1), and Q_onI_def!
    """
    N = p * p
    half_p = (p + 1) // 2
    pts = np.array(list(itertools.product(range(p), repeat=2)), dtype=np.int64)
    pows = np.array([p, 1], dtype=np.int64)
    lee = np.minimum(pts, p - pts)
    is_edge = np.all(lee <= 1, axis=1)
    is_edge[0] = False
    ne_idxs = np.where((~is_edge) & (np.arange(N) != 0))[0]

    # Pair unordered non-edges {u, -u}
    ne_pairs = []
    seen_ne = set()
    for ui in ne_idxs.tolist():
        if ui in seen_ne:
            continue
        neg_u = int(((-pts[ui]) % p) @ pows)
        seen_ne.add(ui)
        seen_ne.add(neg_u)
        ne_pairs.append((ui, neg_u))
    K_half = len(ne_pairs)
    dim_M = 1 + K_half

    # B_2 symmetry group (order 8)
    b2_mats = []
    for perm in ((0, 1), (1, 0)):
        for s0, s1 in itertools.product((1, p - 1), repeat=2):
            M = np.zeros((2, 2), dtype=np.int64)
            M[0, perm[0]] = s0
            M[1, perm[1]] = s1
            b2_mats.append(M)

    # Canonicalize any vertex set S subset Z_p^2 (up to translation + B_2 symmetry!)
    def canon_tuple(vs: tuple[int, ...]) -> tuple[int, ...]:
        uniq = sorted(set(vs))
        # Check if independent set!
        for i in range(len(uniq)):
            for j in range(i + 1, len(uniq)):
                d = (pts[uniq[i]] - pts[uniq[j]]) % p
                if is_edge[int(d @ pows)]:
                    return (-1,)  # edge -> moment == 0!
        best = None
        arr = pts[uniq]
        for anchor in arr:
            sh = (arr - anchor[None, :]) % p
            for M in b2_mats:
                im = (sh @ M.T) % p
                t = tuple(sorted((im @ pows).tolist()))
                if best is None or t < best:
                    best = t
        assert best is not None
        return best

    # Map every moment tuple up to size 4 appearing in M_core(chi) to an orbit variable ID!
    # Variable 0 is y_0 = P(0 in I) = |I| / N.
    orb_to_vid: dict[tuple[int, ...], int] = {(0,): 0}
    vid_order: list[int] = [1]  # cardinality of each orbit (1, 2, 3, or 4)

    def get_vid(vs: tuple[int, ...]) -> int:
        c = canon_tuple(vs)
        if c == (-1,):
            return -1
        if c not in orb_to_vid:
            orb_to_vid[c] = len(vid_order)
            vid_order.append(len(c))
        return orb_to_vid[c]

    # Pre-register all valid 2-pt, 3-pt, and 4-pt orbits appearing in M_core(chi)!
    # For pair a = (u, -u), row a corresponds to tilde_q_u(chi) = sum_x f(x) f(x+u) e^{-2pi i chi . (x + half_u)/p}
    # Entry (a, b) of M_core(chi) = (1/N) * sum_{x, y} y(x, x+u, y, y+v) e^{-2pi i chi . ((x+half_u) - (y+half_v))/p}
    # By translation invariance (shift y -> 0, x -> d):
    #   = sum_{d in Z_p^2} y(0, v, d, d+u) * cos(2pi chi . (d + half_u - half_v) / p)!
    # (Imaginary part vanishes identically by -I symmetry of B_2!)
    # Precompute for each (a, b) with 0 <= a <= b < dim_M the list of (vid, shift_vec_mod_p) terms!
    # Row 0 has u = 0 (half_u = 0); Row 1+i has u = pts[ne_pairs[i][0]] (half_u = (half_p * u) % p).
    row_u = [np.array([0, 0], dtype=np.int64)] + [pts[u0] for u0, _ in ne_pairs]
    row_half_u = [(half_p * u) % p for u in row_u]

    # Store sparse entries: for each (a, b), dictionary vid -> array of counts over all N shift values!
    pair_terms: dict[tuple[int, int], dict[int, np.ndarray]] = {}
    for a in range(dim_M):
        ua = row_u[a]
        ha = row_half_u[a]
        for b in range(a, dim_M):
            ub = row_u[b]
            hb = row_half_u[b]
            vb = int(ub @ pows)
            d_map: dict[int, np.ndarray] = {}
            for d_idx in range(N):
                d_v = pts[d_idx]
                du_idx = int(((d_v + ua) % p) @ pows)
                tup = (0, vb, d_idx, du_idx)
                vid = get_vid(tup)
                if vid < 0:
                    continue
                sh_idx = int(((d_v + ha - hb) % p) @ pows)
                if vid not in d_map:
                    d_map[vid] = np.zeros(N, dtype=np.float64)
                d_map[vid][sh_idx] += 1.0
            pair_terms[(a, b)] = d_map

    n_vars = len(vid_order)

    # Character orbits under B_2
    chi_orbs = []
    seen_c = set()
    for ci in range(N):
        if ci in seen_c:
            continue
        orb = sorted({int(((pts[ci] @ M.T) % p) @ pows) for M in b2_mats})
        seen_c.update(orb)
        chi_orbs.append({"rep": orb[0], "size": len(orb), "members": orb})

    # Active A vs Z_0 masks on Z_p^2 characters
    if p == 7:
        a_mask = (np.sum(lee == 3, axis=1) == 0) & (np.arange(N) != 0)
        z0_mask = ~a_mask
        n1_c = np.sum(lee == 1, axis=1)
        w1_c = np.where(a_mask, GAMMA1_7 ** n1_c, 0.0)
        w0_c = np.where(a_mask, (GAMMA1_7 ** n1_c) * (GAMMA2_7 ** np.sum(lee == 2, axis=1)), 0.0)
    else:
        a_mask = (np.sum(lee == 2, axis=1) == 0) & (np.arange(N) != 0)
        z0_mask = ~a_mask
        n1_c = np.sum(lee == 1, axis=1)
        w1_c = np.where(a_mask, GAMMA1_5 ** n1_c, 0.0)
        w0_c = w1_c.copy()

    # Exact P_Z(u) = (1/N) sum_{xi in Z_0} cos(2pi <xi, u>/p)
    cos_p = np.cos(2.0 * math.pi * np.arange(p) / p)
    z0_pts = pts[z0_mask]
    P_Z = np.mean(cos_p[(pts @ z0_pts.T) % p], axis=1) * (len(z0_pts) / float(N))

    # Build sparse CSC basis B_chi of shape (dim_M * dim_M, n_vars) AND exact vectors w_ZZ(chi), w_fZ(chi) for each char orbit!
    blocks = []
    z0_set = set(np.where(z0_mask)[0].tolist())
    for co in chi_orbs:
        ci = co["rep"]
        chi = pts[ci]
        cos_vec = cos_p[(pts @ chi) % p]  # cos(2pi <chi, sh>/p) for all sh in Z_p^2
        rows_sp, cols_sp, vals_sp = [], [], []
        for (a, b), d_map in pair_terms.items():
            for vid, cnt_arr in d_map.items():
                val = float(np.dot(cnt_arr, cos_vec))
                if abs(val) > 1e-13:
                    rows_sp.append(a * dim_M + b)
                    cols_sp.append(vid)
                    vals_sp.append(val)
                    if a != b:
                        rows_sp.append(b * dim_M + a)
                        cols_sp.append(vid)
                        vals_sp.append(val)
        B_csc = csc_matrix((vals_sp, (rows_sp, cols_sp)), shape=(dim_M * dim_M, n_vars))

        # Exact w_ZZ(chi) and w_fZ(chi) vectors in R^{dim_M}!
        # w_fZ(chi): hat(f*(g_Z - 1))(chi) = (P_Z(0)-1)*hat_f(chi) + sum_{pair i} 2*P_Z(u_i)*cos(2pi <chi, half_u_i>/p)*tilde_q_i(chi)
        w_fZ = np.zeros(dim_M, dtype=np.float64)
        w_fZ[0] = float(P_Z[0]) - 1.0
        for pi_idx, (u0, _) in enumerate(ne_pairs):
            hu = row_half_u[1 + pi_idx]
            w_fZ[1 + pi_idx] = 2.0 * float(P_Z[u0]) * float(cos_p[int(np.dot(chi, hu)) % p])

        # w_ZZ(chi): hat(g_Z^2)(chi) = sum_{xi in Z_0 cap (chi - Z_0)} (1/N) * (1 at 0, 2*cos(2pi <xi - half_chi, u_i>/p) at pair i)
        half_chi = (half_p * chi) % p
        xi_inter = []
        for xi_i in z0_set:
            rem_i = int(((chi - pts[xi_i]) % p) @ pows)
            if rem_i in z0_set:
                xi_inter.append(pts[xi_i])
        w_ZZ = np.zeros(dim_M, dtype=np.float64)
        w_ZZ[0] = len(xi_inter) / float(N)
        if xi_inter:
            xi_arr = np.array(xi_inter, dtype=np.int64)
            diff_xi = (xi_arr - half_chi[None, :]) % p
            for pi_idx, (u0, _) in enumerate(ne_pairs):
                w_ZZ[1 + pi_idx] = (2.0 / float(N)) * float(np.sum(cos_p[(diff_xi @ pts[u0]) % p]))

        blocks.append({
            "rep": ci,
            "chi": chi.tolist(),
            "size": co["size"],
            "in_A": bool(a_mask[ci]),
            "in_Z0": bool(z0_mask[ci]),
            "w1": float(w1_c[ci]),
            "w0": float(w0_c[ci]),
            "B_csc": B_csc,
            "w_ZZ": w_ZZ,
            "w_fZ": w_fZ,
        })

    # Verify exact identities on empirical witness (C_7^2: I2_10; C_5^2: {(a, 2a)})!
    if p == 7:
        W_test = np.array(json.loads((CERT_DIR / "witness_k2_10.json").read_text())["words"], dtype=np.int64)
    else:
        W_test = np.array([[a, (2 * a) % 5] for a in range(5)], dtype=np.int64)
    f_t = np.zeros((p, p), dtype=np.float64)
    f_t[W_test[:, 0], W_test[:, 1]] = 1.0
    sz_t = len(W_test)
    # Build exact B_2-averaged empirical moment vector y_emp in R^{n_vars}
    y_emp = np.zeros(n_vars, dtype=np.float64)
    for c_tup, vid in orb_to_vid.items():
        sh_pts = pts[list(c_tup)]  # (k, 2)
        tot_cnt = 0
        for M in b2_mats:
            rot_pts = (sh_pts @ M.T) % p
            for x0 in range(p):
                for x1 in range(p):
                    ok = True
                    for r in rot_pts:
                        if f_t[(x0 + r[0]) % p, (x1 + r[1]) % p] < 0.5:
                            ok = False
                            break
                    if ok:
                        tot_cnt += 1
        y_emp[vid] = tot_cnt / float(N * len(b2_mats))

    # Check Q_idem, Q_spill_A^(beta=1), and Q_onI_def from M_core(chi; y_emp) vs direct FFT!
    f_t_hat = fftn(f_t, workers=1).ravel()
    gZ_t = np.real(ifftn(np.where(z0_mask, f_t_hat, 0.0j).reshape((p, p)), workers=1))
    hZZ_t = fftn(gZ_t * gZ_t, workers=1).ravel()
    hfdef_t = fftn(f_t * (gZ_t - 1.0), workers=1).ravel()
    direct_Q_idem = float(np.sum((gZ_t * (1.0 - gZ_t)) ** 2)) / sz_t
    direct_Q_spill_b1 = float(np.sum(w1_c[a_mask] * (np.abs(hZZ_t[a_mask]) ** 2))) / (N * sz_t)
    direct_Q_onI_def = float(np.sum((f_t * (1.0 - gZ_t)) ** 2)) / sz_t

    # Linear coefficient vectors c_Q_idem, c_Q_spill_b1, c_Q_onI_def in R^{n_vars} (so c^T y == y_0 * Q!)
    c_Q_idem = np.zeros(n_vars, dtype=np.float64)
    c_Q_spill_b1 = np.zeros(n_vars, dtype=np.float64)
    c_Q_onI_def = np.zeros(n_vars, dtype=np.float64)
    c_EA_b1 = np.zeros(n_vars, dtype=np.float64)
    e0 = np.zeros(dim_M, dtype=np.float64)
    e0[0] = 1.0

    for blk in blocks:
        B_dense_T = blk["B_csc"].T  # (n_vars, dim_M^2)
        mult = float(blk["size"])
        wZZ = blk["w_ZZ"]
        wfZ = blk["w_fZ"]
        if blk["in_Z0"]:
            v_q = e0 - wZZ
            c_Q_idem += (mult / N) * (B_dense_T @ np.outer(v_q, v_q).ravel())
        else:
            c_Q_idem += (mult / N) * (B_dense_T @ np.outer(wZZ, wZZ).ravel())
            c_Q_spill_b1 += (mult * blk["w1"] / N) * (B_dense_T @ np.outer(wZZ, wZZ).ravel())
            c_EA_b1 += (0.5 * mult * blk["w1"]) * (B_dense_T @ np.outer(e0, e0).ravel())
        c_Q_onI_def += (mult / N) * (B_dense_T @ np.outer(wfZ, wfZ).ravel())

    err_idem = abs(float(c_Q_idem @ y_emp) / y_emp[0] - direct_Q_idem)
    err_sp1 = abs(float(c_Q_spill_b1 @ y_emp) / y_emp[0] - direct_Q_spill_b1)
    err_def = abs(float(c_Q_onI_def @ y_emp) / y_emp[0] - direct_Q_onI_def)
    assert err_idem < 1e-12 and err_sp1 < 1e-12 and err_def < 1e-12, f"Embedding errors: {err_idem}, {err_sp1}, {err_def}"

    # Verify M_core(chi; y_emp) PSD!
    for blk in blocks:
        M_emp = (blk["B_csc"] @ y_emp).reshape((dim_M, dim_M))
        assert float(np.min(np.linalg.eigvalsh(M_emp))) > -1e-11

    # Record exact vid of 2-pt moments (0, u_i) for bordered DC Schur vector b_dc = sqrt(N) * [y_0, y_2(u_1), ...]
    row_2pt_vids = [0] + [get_vid((0, u0)) for u0, _ in ne_pairs]
    assert all(v >= 0 for v in row_2pt_vids)

    return {
        "p": p,
        "N": N,
        "dim_M": dim_M,
        "n_vars": n_vars,
        "vid_order": vid_order,
        "row_2pt_vids": row_2pt_vids,
        "blocks": blocks,
        "c_Q_idem": c_Q_idem,
        "c_Q_spill_b1": c_Q_spill_b1,
        "c_Q_onI_def": c_Q_onI_def,
        "c_EA_b1": c_EA_b1,
        "y_emp": y_emp,
        "emp_check": {
            "direct_Q_idem": direct_Q_idem,
            "direct_Q_spill_b1": direct_Q_spill_b1,
            "direct_Q_onI_def": direct_Q_onI_def,
            "max_embed_err": float(max(err_idem, err_sp1, err_def)),
        },
    }


def solve_clarabel_c_p_sq_ladder(prob_data: dict[str, Any]) -> dict[str, Any]:
    """Run exact Clarabel SDP ladder on C_p^2 (p=5 for G1=0 calibration; p=7 for main test):
    1. Max N*y_0 under 6 exact subspace-projection rungs (directly answering Plane 2's #36 4.84% Rank-1 wall!):
       (R1) Las_1 (2-pt Lovasz/Schrijver): [e_0]^T M(chi) [e_0] >= 0
       (R2) Las_1 + Rank-1 Q_idem (Z*Z only): [e_0, w_ZZ]^T M(chi) [e_0, w_ZZ] >= 0
       (R3) Las_1 + Rank-2 Coupled (Z*Z + Z*A b0_3pt!): [e_0, w_ZZ, w_fZ]^T M(chi) [e_0, w_ZZ, w_fZ] >= 0
       (R4) Active-A Full Blocks Only (full M(chi) >= 0 on chi in A, Las_1 on Z_0)
       (R5) Z_0 Full Blocks Only (full M(chi) >= 0 on chi in Z_0, Las_1 on A)
       (R6) Full Las_2^+ (full M(chi) >= 0 on ALL chi)
    2. Fixed-cardinality (s = alpha(C_p^2): s=5 on C_5^2, s=10 on C_7^2) EXACT minimization of
       Q_idem, Q_spill_A^(beta=1), Q_onI_def, and EA_b1 under Full Las_2^+ vs 3-pt/Las_1!
    """
    p = prob_data["p"]
    N = prob_data["N"]
    dim_M = prob_data["dim_M"]
    n_vars = prob_data["n_vars"]
    row_2pt_vids = prob_data["row_2pt_vids"]
    blocks = prob_data["blocks"]
    e0 = np.zeros(dim_M, dtype=np.float64)
    e0[0] = 1.0

    # Exact linear map b_dc_mat of shape (dim_M, n_vars): (b_dc_mat @ y)_j = sqrt(N) * y(0, u_j)!
    b_dc_mat = np.zeros((dim_M, n_vars), dtype=np.float64)
    sqN = math.sqrt(float(N))
    for j, vid in enumerate(row_2pt_vids):
        b_dc_mat[j, vid] = sqN

    def build_proj_basis(vecs: list[np.ndarray]) -> np.ndarray:
        V = np.column_stack(vecs)
        U, s_vals, _ = np.linalg.svd(V, full_matrices=False)
        r = int(np.sum(s_vals > 1e-10))
        return U[:, :r]

    def solve_max_alpha(mode: str) -> dict[str, Any]:
        y = cp.Variable(n_vars, nonneg=True)
        cons = [y[0] <= 1.0]
        for vid in range(1, n_vars):
            cons.append(y[vid] <= y[0])

        used = np.zeros(n_vars, dtype=bool)
        used[0] = True
        for blk in blocks:
            B_csc = blk["B_csc"]
            if mode == "R1_Las1":
                Q = e0[:, None]
            elif mode == "R2_Rank1_Qidem":
                Q = build_proj_basis([e0, blk["w_ZZ"]])
            elif mode == "R3_Rank2_Coupled_ZZ_fZ":
                Q = build_proj_basis([e0, blk["w_ZZ"], blk["w_fZ"]])
            elif mode == "R4_ActiveA_FullBlocks":
                Q = np.eye(dim_M) if blk["in_A"] else e0[:, None]
            elif mode == "R5_Z0_FullBlocks":
                Q = np.eye(dim_M) if blk["in_Z0"] else e0[:, None]
            elif mode == "R6_Full_Las2":
                Q = np.eye(dim_M)
            else:
                raise ValueError(mode)

            r_q = Q.shape[1]
            if blk["rep"] == 0:
                # Bordered DC block: [[1, (Q^T b_dc)^T], [Q^T b_dc, Q^T M(0) Q]] >= 0!
                b_q = Q.T @ b_dc_mat  # (r_q, n_vars)
                used |= np.any(np.abs(b_q) > 1e-12, axis=0)
                if r_q == dim_M:
                    M_dc = cp.reshape(B_csc @ y, (dim_M, dim_M), order="C")
                    used |= np.asarray(B_csc.getnnz(axis=0) > 0).ravel()
                else:
                    P_dc = np.kron(Q.T, Q.T) @ B_csc.toarray()
                    used |= np.any(np.abs(P_dc) > 1e-12, axis=0)
                    M_dc = cp.reshape(P_dc @ y, (r_q, r_q), order="C")
                b_vec = b_q @ y
                B_bord = cp.bmat([[cp.Constant(np.ones((1, 1))), cp.reshape(b_vec, (1, r_q), order="C")],
                                  [cp.reshape(b_vec, (r_q, 1), order="C"), M_dc]])
                cons.append(B_bord >> 0)
            else:
                if r_q == dim_M:
                    M_expr = cp.reshape(B_csc @ y, (dim_M, dim_M), order="C")
                    used |= np.asarray(B_csc.getnnz(axis=0) > 0).ravel()
                    cons.append(M_expr >> 0)
                else:
                    P_mat = np.kron(Q.T, Q.T) @ B_csc.toarray()
                    used |= np.any(np.abs(P_mat) > 1e-12, axis=0)
                    if r_q == 1:
                        cons.append(P_mat[0] @ y >= 0)
                    else:
                        cons.append(cp.reshape(P_mat @ y, (r_q, r_q), order="C") >> 0)

        # Pin any unused higher-order variables to 0 for strict Clarabel boundedness!
        for vid in range(n_vars):
            if not used[vid]:
                cons.append(y[vid] == 0.0)

        prob = cp.Problem(cp.Maximize(float(N) * y[0]), cons)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=500)
        assert prob.status in (cp.OPTIMAL, "optimal"), f"Clarabel status {prob.status} on C_{p}^2 {mode}"
        y_opt = np.asarray(y.value, dtype=np.float64)
        val = float(N * y_opt[0])
        q_idem_at_opt = float(prob_data["c_Q_idem"] @ y_opt) / max(1e-12, float(y_opt[0])) if mode == "R6_Full_Las2" else None
        return {
            "mode": mode,
            "status": str(prob.status),
            "max_N_y0": val,
            "gap_below_theta_sq": float(((TH7 if p == 7 else TH5) ** 2) - val),
            "n_used_vars": int(np.sum(used)),
            "Q_idem_at_opt": q_idem_at_opt,
        }

    ladder_modes = [
        "R1_Las1",
        "R2_Rank1_Qidem",
        "R3_Rank2_Coupled_ZZ_fZ",
        "R4_ActiveA_FullBlocks",
        "R5_Z0_FullBlocks",
        "R6_Full_Las2",
    ]
    ladder = {}
    for md in ladder_modes:
        r_m = solve_max_alpha(md)
        ladder[md] = r_m
        print(f"  [C_{p}^2 Clarabel Ladder {md:24s}] max={r_m['max_N_y0']:.6f} (gap_below_th2={r_m['gap_below_theta_sq']:+.6f}, used={r_m['n_used_vars']}/{n_vars})")

    # Exact minimization on Full Las_2^+(C_p^2) at mean size N*y_0 == s_int (s=5 on C_5^2, s=10 on C_7^2)!
    # On C_7^2 (s=10 < Las_2^+ = 10.008583), bordered DC [[1, b_dc^T], [b_dc, M(0)]] >> 0 is strictly Slater-interior!
    # On C_5^2 (s=5 == Las_2^+ = 5.0 boundary), deduplicated Var(|I|)=0 avoids singular border row!
    s_int = 10 if p == 7 else 5
    y0_fix = float(s_int) / float(N)
    dc_blk = next(b for b in blocks if b["rep"] == 0)
    B_dc_dense = dc_blk["B_csc"].toarray()

    def solve_fixed_s_min(c_vec: np.ndarray, label: str) -> dict[str, Any]:
        y = cp.Variable(n_vars, nonneg=True)
        cons = [float(N) * y[0] == float(s_int)]
        # Deduplicated exact fixed-cardinality Var(|I|) = 0 row-0 marginal identity
        # (M(0)[0, j] == s_int * y(0, u_j), strictly full-rank and Slater-clean without redundant box bounds!)
        seen_eq_vids = set()
        for j in range(dim_M):
            vid_j = row_2pt_vids[j]
            if vid_j in seen_eq_vids:
                continue
            seen_eq_vids.add(vid_j)
            lhs_row = B_dc_dense[j]
            cons.append(lhs_row @ y == (float(s_int) * y0_fix if j == 0 else float(s_int) * y[vid_j]))
        M_exprs = []
        for blk in blocks:
            B_csc = blk["B_csc"]
            M_expr = cp.reshape(B_csc @ y, (dim_M, dim_M), order="C")
            cons.append(M_expr >> 0)
            M_exprs.append(M_expr)
        c_norm = max(1e-6, float(np.max(np.abs(c_vec))))
        scale_obj = 5.0 / c_norm
        prob = cp.Problem(cp.Minimize((scale_obj * c_vec) @ y), cons)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-7)
        assert prob.status == cp.OPTIMAL, f"Clarabel status {prob.status} on C_{p}^2 fixed-s {label}"
        min_eig = min(float(np.min(np.linalg.eigvalsh(me.value))) for me in M_exprs)
        assert min_eig > -1e-5, f"SDP block min_eig violation: {min_eig}"
        val = float(c_vec @ np.asarray(y.value, dtype=np.float64)) / y0_fix
        return {"label": label, "s_int": s_int, "min_val": val, "status": str(prob.status), "min_block_eig": min_eig}

    fixed_s_mins = {}
    for f_nm, c_v in [
        ("Q_idem", prob_data["c_Q_idem"]),
        ("Q_spill_A_beta1", prob_data["c_Q_spill_b1"]),
        ("Q_onI_def", prob_data["c_Q_onI_def"]),
        ("EA_b1", prob_data["c_EA_b1"]),
    ]:
        rm = solve_fixed_s_min(c_v, f_nm)
        fixed_s_mins[f_nm] = rm
        print(f"  [C_{p}^2 Full Las_2^+ Fixed s={s_int:2d}] min {f_nm:16s} = {rm['min_val']:.6f} (witness={prob_data['emp_check'].get('direct_' + f_nm, float(c_v @ prob_data['y_emp']) / prob_data['y_emp'][0]):.6f})")

    return {
        "p": p,
        "N": N,
        "n_vars": n_vars,
        "emp_check": prob_data["emp_check"],
        "subspace_projection_ladder": ladder,
        "fixed_s_full_las2_minima": fixed_s_mins,
    }


def main() -> None:
    t0 = time.perf_counter()
    p2a = part2A_ingest_plane2_and_3channel_audit()

    print("\n=== Part 2B: Exact Clarabel Subspace-Projection & Fixed-s Quartic SOS Ladder (C_5^2 G1=0 & C_7^2) ===")
    t1 = time.perf_counter()
    d5 = build_exact_las2_problem_c_p_sq(5)
    r5 = solve_clarabel_c_p_sq_ladder(d5)
    # Verify exact G1 = 0 on C_5^2!
    assert abs(r5["subspace_projection_ladder"]["R6_Full_Las2"]["max_N_y0"] - 5.0) < 1e-6
    assert abs(r5["fixed_s_full_las2_minima"]["Q_idem"]["min_val"]) < 1e-7
    assert abs(r5["fixed_s_full_las2_minima"]["Q_onI_def"]["min_val"]) < 1e-7

    d7 = build_exact_las2_problem_c_p_sq(7)
    r7 = solve_clarabel_c_p_sq_ladder(d7)
    p2b = {
        "C5_sq_G1_calibration": r5,
        "C7_sq_subspace_and_min_ladder": r7,
        "elapsed_s": float(time.perf_counter() - t1),
    }

    rss_mib, vmp_mib = process_mem_mib()
    assert rss_mib < 1024.0, f"Peak RSS exceeded 1 GiB: {rss_mib:.1f} MiB"

    out = {
        "phase": "Wave3_PhaseB",
        "owner": "theorist-linear-hom",
        "hypothesis": "P1-H2.v3",
        "fixed_iter_deterministic": True,
        "wall_clock_caps_used": False,
        "quotient_scope_note": "7 * Las_2^+(Q_343) <= Las_2^+(C_7^4) is a LOWER bound on full Las_2^+(C_7^4), NEVER an upper bound on alpha(C_7^4)=108 or Theta(C_7)",
        "elapsed_s": float(time.perf_counter() - t0),
        "peak_rss_mib": float(rss_mib),
        "peak_vm_mib": float(vmp_mib),
        "part2A_plane2_Q343_and_3channel_active_audit": p2a,
        "part2B_exact_clarabel_c5sq_c7sq_ladder": p2b,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "p1_h2_v3_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_s']:.2f}s | Peak RSS={rss_mib:.1f} MiB, VmPeak={vmp_mib:.1f} MiB")


if __name__ == "__main__":
    main()

