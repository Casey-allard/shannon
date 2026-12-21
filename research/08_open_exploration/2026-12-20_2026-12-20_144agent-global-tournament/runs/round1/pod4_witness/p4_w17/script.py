#!/usr/bin/env python3
"""p4_w17: Counterexample builder for extreme B_0-leakage & S_3 phase efficiency in C_7^{boxtimes 4,5}.

Builds and exactly verifies independent sets in C_7^{boxtimes 4} and C_7^{boxtimes 5}
from algebraic, product, slice, and multi-start simulated-annealing families targeting:
  - min / max non-principal B_0 Parseval mass fraction (beta_0)
  - min / max S_3 phase efficiency (eff_ndc, eff_b1) and B_{>=1}-only cubic sum S_3^{(B_{>=1})}
  - min / max B_0-leakage convolution magnitude & phase ratio (leak_abs, leak_ph, leak_sgn)
  - min / max real-space 3-body bispectrum counts (3-AP: x+y=2z, Fano-Galois: x+2y+4z=0 mod 7)
  - exhaustive classification of linear independent sets in C_7^4 (k=2, M=49) and C_7^5 (k=3, M=343)
  - exact signed Fourier bispectrum decomposition S_3 = S_3^+ - S_3^- on key d=4 witnesses

All outputs are strictly verified for zero conflicts (exact integer cyclic L_inf >= 2),
Parseval identity, cubic S_3 identity, convolution identity, and the exact Lovasz beta_0 sandwich.
"""
from __future__ import annotations

import json
import math
import sys
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
# Repo root is 7 levels above .../runs/round1/pod4_witness/p4_w17
ROOT = HERE.parents[6]
sys.path.insert(0, str(ROOT / "scripts"))
from calibration_suite import c5_nonlinear_keyed_flat_4d  # noqa: E402

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
E_LOV = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LAM0 = 1.0 + 2.0 * E_LOV
LAM1 = 1.0 + 2.0 * E_LOV * math.cos(2.0 * math.pi / 7.0)
LAM2 = 1.0 + 2.0 * E_LOV * math.cos(4.0 * math.pi / 7.0)

STAGED_WITNESSES = [
    ("staged_d4_108", "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    ("staged_d5_367", "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    ("staged_d6_1109", "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ("staged_d7_3670", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    ("staged_d7_3686", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
]


def load_witness(rel_path: str) -> np.ndarray:
    p = ROOT / rel_path
    if p.suffix == ".json":
        data = json.loads(p.read_text(encoding="utf-8"))
        return np.array(data["vertices"], dtype=np.int64)
    lines = [ln.strip() for ln in p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    return np.array([[int(x) for x in ln.split()] for ln in lines], dtype=np.int64)


def verify_independent_exact(pts: np.ndarray, q: int = 7) -> tuple[bool, int]:
    """Exact integer zero-conflict verification in C_q^{boxtimes d}."""
    pts = np.asarray(pts, dtype=np.int64)
    if pts.ndim != 2 or len(pts) == 0:
        return False, -1
    M, d = pts.shape
    if np.any(pts < 0) or np.any(pts >= q):
        return False, -1
    if len({tuple(r) for r in pts.tolist()}) != M:
        return False, -1
    conflicts = 0
    for i in range(M):
        diff = np.abs(pts[i + 1 :] - pts[i])
        diff = np.minimum(diff, q - diff)
        conflicts += int(np.sum(diff.max(axis=1) <= 1))
    return conflicts == 0, conflicts


def lovasz_beta0_bounds(d: int, M: int) -> tuple[float, float]:
    """Exact Lovasz-theta spectral sandwich for non-principal B_0 mass fraction."""
    N = 7**d
    denom = float(N * M - M * M)
    if denom <= 0:
        return 0.0, 0.0
    rhs = float(N * M) - ((7.0 / VARTHETA_C7) ** d) * float(M * M)
    lb = max(0.0, rhs / ((LAM0 ** (d - 1) * LAM1) * denom))
    ub = min(1.0, rhs / ((LAM2**d) * denom))
    return lb, ub


def full_metrics(name: str, pts: np.ndarray, q: int = 7, include_exact_bispec: bool = False) -> dict:
    """Compute exact zero-conflict check, FFT/B_0-leakage, S_3 phase efficiency, and 3-body counts."""
    pts = np.asarray(pts, dtype=np.int64)
    M, d = pts.shape
    N = q**d
    ok, conflicts = verify_independent_exact(pts, q)
    if not ok:
        raise AssertionError(f"Witness {name} failed independence check (conflicts={conflicts})")

    x = np.zeros((q,) * d, dtype=np.float64)
    x[tuple(pts.T)] = 1.0
    xh = np.fft.fftn(x)
    mag = np.abs(xh)
    p2 = mag * mag

    # Exact Parseval verification
    parseval_lhs = float(p2.sum())
    parseval_rhs = float(N * M)
    parseval_rel_err = abs(parseval_lhs - parseval_rhs) / parseval_rhs
    assert parseval_rel_err < 1e-10, f"{name}: Parseval error {parseval_rel_err}"

    coords = np.indices((q,) * d)
    if q == 7:
        b = np.sum((coords == 3) | (coords == 4), axis=0)
    elif q == 5:
        b = np.sum((coords == 2) | (coords == 3), axis=0)
    else:
        raise ValueError(f"Unsupported q={q}")

    b0 = b == 0
    dc = np.zeros((q,) * d, dtype=bool)
    dc[(0,) * d] = True
    ndc = ~dc
    b0_ndc = b0 & ndc
    bge1 = ~b0

    tot_ndc = float(p2[ndc].sum())
    b0_ndc_mass = float(p2[b0_ndc].sum())
    b0_all_mass = float(p2[b0].sum())
    beta0 = b0_ndc_mass / tot_ndc if tot_ndc > 0 else 0.0
    b0_all_frac = b0_all_mass / parseval_rhs
    b1_share = float(p2[b == 1].sum() / tot_ndc) if tot_ndc > 0 else 0.0
    b123_share = float(p2[(b >= 1) & (b <= 3)].sum() / tot_ndc) if tot_ndc > 0 else 0.0
    max_ndc_over_M = float(mag[ndc].max() / M)

    # S_3 on all non-DC frequencies (exact closed form + FFT cross-check)
    S3_exact = M * (N - M) * (N - 2 * M)
    y_ndc = x - float(M) / float(N)
    S3_fft = float((N**2) * np.sum(y_ndc**3))
    S3_rel_err = abs(S3_fft - float(S3_exact)) / max(1.0, abs(float(S3_exact)))
    assert S3_rel_err < 1e-8, f"{name}: S3 identity error {S3_rel_err}"

    m_ndc = mag.copy()
    m_ndc[dc] = 0.0
    S3_abs_ndc = float((N**2) * np.sum(np.fft.ifftn(m_ndc).real ** 3))
    eff_ndc = float(S3_exact) / S3_abs_ndc if S3_abs_ndc > 1e-12 else None
    surplus_ndc = S3_abs_ndc / float(S3_exact) if S3_exact != 0 and S3_abs_ndc > 1e-12 else None

    # S_3 restricted to B_{>=1}
    xh_b1 = xh.copy()
    xh_b1[b0] = 0.0
    m_b1 = mag.copy()
    m_b1[b0] = 0.0
    S3_b1 = float((N**2) * np.sum(np.fft.ifftn(xh_b1).real ** 3))
    S3_b1_abs = float((N**2) * np.sum(np.fft.ifftn(m_b1).real ** 3))
    eff_b1 = S3_b1 / S3_b1_abs if S3_b1_abs > 1e-12 else None
    S3_b1_frac = S3_b1 / float(S3_exact) if S3_exact != 0 else None

    # B_0-leakage convolution (xhat_{B>=1} * xhat_{B>=1}) and zero-phase version
    b1_abs_sum = float(mag[bge1].sum())
    h_abs = np.fft.ifftn(m_b1).real * N
    conv_abs = np.fft.fftn(h_abs * h_abs).real / N
    h_sgn = np.fft.ifftn(xh_b1).real * N
    conv_sgn = np.fft.fftn(h_sgn * h_sgn).real / N
    conv_zero_err = abs(float(conv_sgn[(0,) * d]) - float(p2[bge1].sum())) / max(1.0, float(p2[bge1].sum()))
    assert conv_zero_err < 1e-9, f"{name}: conv(0) identity error {conv_zero_err}"

    leak_abs_b0_ndc = float(conv_abs[b0_ndc].sum() / (b1_abs_sum**2)) if b1_abs_sum > 0 else 0.0
    leak_sgn_l1 = float(np.abs(conv_sgn[b0_ndc]).sum())
    leak_abs_l1 = float(np.abs(conv_abs[b0_ndc]).sum())
    leak_ph = leak_sgn_l1 / leak_abs_l1 if leak_abs_l1 > 1e-12 else 0.0
    leak_sgn_sum_norm = float(conv_sgn[b0_ndc].sum() / tot_ndc) if tot_ndc > 0 else 0.0

    # Real-space exact integer 3-AP and Fano-Galois counts
    pows = q ** np.arange(d - 1, -1, -1, dtype=np.int64)
    occ = np.zeros(N, dtype=bool)
    occ[pts @ pows] = True
    inv2 = pow(2, -1, q)
    ap_count = 0
    for u in pts:
        zA = ((u[None, :] + pts) * inv2) % q
        ap_count += int(occ[zA @ pows].sum())
    base = (M**3) / float(N)
    ap_ratio = float(ap_count) / base
    fano_count = None
    fano_ratio = None
    if q == 7:
        fano_count = 0
        for u in pts:
            zF = (-(u[None, :] + 2 * pts) * 2) % 7
            fano_count += int(occ[zF @ pows].sum())
        fano_ratio = float(fano_count) / base

    out = {
        "name": name,
        "q": q,
        "d": d,
        "M": M,
        "N": N,
        "zero_conflict_verified": True,
        "conflicts": conflicts,
        "parseval_rel_err": parseval_rel_err,
        "S3_identity_rel_err": S3_rel_err,
        "conv_zero_rel_err": conv_zero_err,
        "beta0": beta0,
        "b0_all_frac": b0_all_frac,
        "b1_share": b1_share,
        "b123_share": b123_share,
        "max_ndc_over_M": max_ndc_over_M,
        "baseline_3_over_7_d": (3.0 / 7.0) ** d if q == 7 else None,
        "baseline_5_over_7_d": (5.0 / 7.0) ** d if q == 7 else None,
        "beta0_over_3_7_d": beta0 / ((3.0 / 7.0) ** d) if q == 7 else None,
        "beta0_below_3_7_d": bool(beta0 < (3.0 / 7.0) ** d) if q == 7 else None,
        "S3_ndc": int(S3_exact),
        "S3_abs_ndc": S3_abs_ndc,
        "eff_ndc": eff_ndc,
        "surplus_ndc": surplus_ndc,
        "eff_ndc_below_3_7_d": bool(eff_ndc is not None and eff_ndc < (3.0 / 7.0) ** d) if q == 7 else None,
        "S3_b1": S3_b1,
        "S3_b1_abs": S3_b1_abs,
        "eff_b1": eff_b1,
        "S3_b1_frac": S3_b1_frac,
        "leak_abs_b0_ndc": leak_abs_b0_ndc,
        "leak_ph": leak_ph,
        "leak_sgn_sum_norm": leak_sgn_sum_norm,
        "AP_count": ap_count,
        "AP_ratio": ap_ratio,
        "AP_trivial_floor": float(N) / float(M * M),
        "Fano_count": fano_count,
        "Fano_ratio": fano_ratio,
    }
    if q == 7:
        lb, ub = lovasz_beta0_bounds(d, M)
        out["lovasz_beta0_lb"] = lb
        out["lovasz_beta0_ub"] = ub
        assert lb - 1e-10 <= beta0 <= ub + 1e-10, f"{name}: beta0={beta0} outside Lovasz [{lb}, {ub}]"

    # Optional exact signed Fourier bispectrum decomposition S3 = S3+ - S3- (feasible for q^d <= 2401)
    if include_exact_bispec and N <= 2500:
        zf = xh.ravel()
        b0_flat = b0.ravel()
        # Index negation map: (-k) mod q
        idx_c = np.indices((q,) * d).reshape(d, -1).T
        neg_idx = ((-idx_c) % q) @ pows
        pos_ndc = 0.0
        neg_ndc = 0.0
        pos_b1 = 0.0
        neg_b1 = 0.0
        # For each k1 != 0, sum over all k2 != 0 with k1+k2 != 0
        # Vectorize via modular index shift table per coordinate
        # Shift matrix: shift[k1, k2] = (-(k1 + k2)) mod q
        # Compute in chunks of k1
        z_conj = np.conj(zf)
        for k1 in range(1, N):
            c1 = idx_c[k1]
            k3 = (-(c1[None, :] + idx_c)) % q
            k3_idx = k3 @ pows
            prod_k = (zf[k1] * zf * zf[k3_idx]).real
            valid = k3_idx != 0
            valid[0] = False
            pv = prod_k[valid]
            pos_ndc += float(pv[pv > 0].sum())
            neg_ndc += float((-pv[pv < 0]).sum())
            if not b0_flat[k1]:
                vb = valid & (~b0_flat) & (~b0_flat[k3_idx])
                pvb = prod_k[vb]
                pos_b1 += float(pvb[pvb > 0].sum())
                neg_b1 += float((-pvb[pvb < 0]).sum())
        assert abs((pos_ndc - neg_ndc) - float(S3_exact)) / max(1.0, abs(float(S3_exact))) < 1e-8
        assert abs((pos_b1 - neg_b1) - S3_b1) / max(1.0, abs(S3_b1)) < 1e-8
        out["signed_bispec_ndc_pos"] = pos_ndc
        out["signed_bispec_ndc_neg"] = neg_ndc
        out["signed_bispec_ndc_pos_frac"] = pos_ndc / (pos_ndc + neg_ndc) if (pos_ndc + neg_ndc) > 0 else None
        out["signed_bispec_ndc_l1_eff"] = (pos_ndc - neg_ndc) / (pos_ndc + neg_ndc) if (pos_ndc + neg_ndc) > 0 else None
        out["signed_bispec_b1_pos"] = pos_b1
        out["signed_bispec_b1_neg"] = neg_b1
        out["signed_bispec_b1_pos_frac"] = pos_b1 / (pos_b1 + neg_b1) if (pos_b1 + neg_b1) > 0 else None
        out["signed_bispec_b1_l1_eff"] = (pos_b1 - neg_b1) / (pos_b1 + neg_b1) if (pos_b1 + neg_b1) > 0 else None

    return out


def make_env(d: int) -> dict:
    N = 7**d
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    coords = np.array(np.unravel_index(np.arange(N), (7,) * d), dtype=np.int8).T
    offs = np.array(np.unravel_index(np.arange(3**d), (3,) * d), dtype=np.int8).T - 1
    nbrs = np.empty((N, len(offs)), dtype=np.int32)
    c16 = coords.astype(np.int16)
    for j, o in enumerate(offs):
        nbrs[:, j] = ((c16 + o) % 7) @ pows
    chi_all = np.indices((7,) * d).reshape(d, -1).T
    b = np.sum((chi_all == 3) | (chi_all == 4), axis=1)
    b0_mask = b == 0
    dc_mask = np.all(chi_all == 0, axis=1)
    return {
        "d": d,
        "N": N,
        "pows": pows,
        "coords": coords,
        "nbrs": nbrs,
        "b0_mask": b0_mask.reshape((7,) * d),
        "dc_mask": dc_mask.reshape((7,) * d),
        "b0_ndc_mask": (b0_mask & (~dc_mask)).reshape((7,) * d),
    }


def eval_obj(env: dict, S: list[int], metric: str) -> float:
    d, N = env["d"], env["N"]
    M = len(S)
    x = np.zeros(N, dtype=np.float64)
    x[S] = 1.0
    x = x.reshape((7,) * d)
    xh = np.fft.fftn(x)
    mag = np.abs(xh)
    if metric == "beta0":
        return float(np.sum(mag[env["b0_ndc_mask"]] ** 2) / (N * M - M * M))
    if metric == "eff_ndc":
        m = mag.copy()
        m[env["dc_mask"]] = 0.0
        S3 = float(M * (N - M) * (N - 2 * M))
        S3_abs = float((N**2) * np.sum(np.fft.ifftn(m).real ** 3))
        return S3 / S3_abs
    if metric == "eff_b1":
        xb = xh.copy()
        xb[env["b0_mask"]] = 0.0
        mb = mag.copy()
        mb[env["b0_mask"]] = 0.0
        S3_b1 = float((N**2) * np.sum(np.fft.ifftn(xb).real ** 3))
        S3_b1_abs = float((N**2) * np.sum(np.fft.ifftn(mb).real ** 3))
        return S3_b1 / S3_b1_abs if S3_b1_abs > 1e-12 else 0.0
    if metric == "S3_b1_norm":
        xb = xh.copy()
        xb[env["b0_mask"]] = 0.0
        S3 = float(M * (N - M) * (N - 2 * M))
        S3_b1 = float((N**2) * np.sum(np.fft.ifftn(xb).real ** 3))
        return S3_b1 / S3
    if metric == "leak_ph":
        xb = xh.copy()
        xb[env["b0_mask"]] = 0.0
        mb = mag.copy()
        mb[env["b0_mask"]] = 0.0
        h_abs = np.fft.ifftn(mb).real * N
        conv_abs = np.fft.fftn(h_abs * h_abs).real / N
        h_sgn = np.fft.ifftn(xb).real * N
        conv_sgn = np.fft.fftn(h_sgn * h_sgn).real / N
        denom = float(np.abs(conv_abs[env["b0_ndc_mask"]]).sum())
        return float(np.abs(conv_sgn[env["b0_ndc_mask"]]).sum() / denom) if denom > 0 else 0.0
    if metric == "leak_abs":
        mb = mag.copy()
        mb[env["b0_mask"]] = 0.0
        b1_sum = float(mb.sum())
        h_abs = np.fft.ifftn(mb).real * N
        conv_abs = np.fft.fftn(h_abs * h_abs).real / N
        return float(conv_abs[env["b0_ndc_mask"]].sum() / (b1_sum**2)) if b1_sum > 0 else 0.0
    if metric == "AP":
        pts = env["coords"][S].astype(np.int64)
        pows = env["pows"]
        occ = np.zeros(N, dtype=bool)
        occ[S] = True
        ca = 0
        for u in pts:
            ca += int(occ[(((u[None, :] + pts) * 4) % 7) @ pows].sum())
        return float(ca) / ((M**3) / float(N))
    if metric == "Fano":
        pts = env["coords"][S].astype(np.int64)
        pows = env["pows"]
        occ = np.zeros(N, dtype=bool)
        occ[S] = True
        cf = 0
        for u in pts:
            cf += int(occ[((-(u[None, :] + 2 * pts) * 2) % 7) @ pows].sum())
        return float(cf) / ((M**3) / float(N))
    raise ValueError(f"Unknown metric {metric}")


def sa_search(
    env: dict,
    init_S: list[int],
    metric: str,
    mode: str,
    steps: int,
    min_M: int,
    max_M: int | None = None,
    seed: int = 0,
    T0: float = 0.02,
    T1: float = 1e-4,
    allow_resize: bool = True,
    shake_prob: float = 0.10,
) -> tuple[list[int], float]:
    """SA with add, remove, 1-swap, and 2-remove+repack shake moves."""
    rng = np.random.default_rng(seed)
    N = env["N"]
    nbrs = env["nbrs"]
    blk = np.zeros(N, dtype=np.int16)
    S = list(init_S)
    for u in S:
        blk[nbrs[u]] += 1
    assert np.all(blk[S] == 1)

    if max_M is None:
        max_M = N
    sign = 1.0 if mode == "min" else -1.0
    cur_v = eval_obj(env, S, metric)
    cur_obj = sign * cur_v
    best_v = cur_v
    best_S = S.copy()

    for step in range(steps):
        T = T0 * ((T1 / T0) ** (step / max(1, steps - 1)))
        r = rng.random()
        M = len(S)
        if allow_resize and r < 0.18 and M < max_M:
            free = np.nonzero(blk == 0)[0]
            if len(free) == 0:
                continue
            v = int(free[rng.integers(len(free))])
            S.append(v)
            blk[nbrs[v]] += 1
            nv = eval_obj(env, S, metric)
            nobj = sign * nv
            if nobj <= cur_obj or rng.random() < math.exp(max(-50.0, (cur_obj - nobj) / T)):
                cur_v = nv
                cur_obj = nobj
                if (mode == "min" and nv < best_v) or (mode == "max" and nv > best_v):
                    best_v = nv
                    best_S = S.copy()
            else:
                blk[nbrs[v]] -= 1
                S.pop()
        elif allow_resize and r < 0.34 and M > min_M:
            pos = int(rng.integers(M))
            u = S.pop(pos)
            blk[nbrs[u]] -= 1
            nv = eval_obj(env, S, metric)
            nobj = sign * nv
            if nobj <= cur_obj or rng.random() < math.exp(max(-50.0, (cur_obj - nobj) / T)):
                cur_v = nv
                cur_obj = nobj
                if (mode == "min" and nv < best_v) or (mode == "max" and nv > best_v):
                    best_v = nv
                    best_S = S.copy()
            else:
                S.insert(pos, u)
                blk[nbrs[u]] += 1
        elif r < (0.34 + shake_prob if allow_resize else shake_prob) and M >= 2:
            # 2-remove + greedy refill back to >= min(M, target)
            p1, p2 = sorted(rng.choice(M, size=2, replace=False).tolist(), reverse=True)
            u1 = S.pop(p1)
            u2 = S.pop(p2)
            blk[nbrs[u1]] -= 1
            blk[nbrs[u2]] -= 1
            free = np.nonzero(blk == 0)[0]
            free = free[(free != u1) & (free != u2)]
            added: list[int] = []
            for fv in rng.permutation(free):
                if len(S) >= min(M, max_M):
                    break
                if blk[fv] == 0:
                    S.append(int(fv))
                    blk[nbrs[fv]] += 1
                    added.append(int(fv))
            if len(S) < min_M or (not allow_resize and len(S) != M):
                for a in added:
                    blk[nbrs[a]] -= 1
                    S.pop()
                blk[nbrs[u2]] += 1
                blk[nbrs[u1]] += 1
                S.insert(p2, u2)
                S.insert(p1, u1)
                continue
            nv = eval_obj(env, S, metric)
            nobj = sign * nv
            if nobj <= cur_obj or rng.random() < math.exp(max(-50.0, (cur_obj - nobj) / T)):
                cur_v = nv
                cur_obj = nobj
                if (mode == "min" and nv < best_v) or (mode == "max" and nv > best_v):
                    best_v = nv
                    best_S = S.copy()
            else:
                for a in added:
                    blk[nbrs[a]] -= 1
                    S.pop()
                blk[nbrs[u2]] += 1
                blk[nbrs[u1]] += 1
                S.insert(p2, u2)
                S.insert(p1, u1)
        else:
            pos = int(rng.integers(M))
            u = S[pos]
            blk[nbrs[u]] -= 1
            free = np.nonzero(blk == 0)[0]
            if len(free) <= 1:
                blk[nbrs[u]] += 1
                continue
            v = int(free[rng.integers(len(free))])
            if v == u:
                blk[nbrs[u]] += 1
                continue
            S[pos] = v
            blk[nbrs[v]] += 1
            nv = eval_obj(env, S, metric)
            nobj = sign * nv
            if nobj <= cur_obj or rng.random() < math.exp(max(-50.0, (cur_obj - nobj) / T)):
                cur_v = nv
                cur_obj = nobj
                if (mode == "min" and nv < best_v) or (mode == "max" and nv > best_v):
                    best_v = nv
                    best_S = S.copy()
            else:
                blk[nbrs[v]] -= 1
                S[pos] = u
                blk[nbrs[u]] += 1
    return best_S, best_v


def random_maximal(env: dict, seed: int = 0) -> list[int]:
    rng = np.random.default_rng(seed)
    blk = np.zeros(env["N"], dtype=np.int16)
    S: list[int] = []
    for v in rng.permutation(env["N"]):
        if blk[v] == 0:
            S.append(int(v))
            blk[env["nbrs"][v]] += 1
    return S


def find_c7_2_10_orbits() -> list[tuple[float, np.ndarray]]:
    env2 = make_env(2)
    rng = np.random.default_rng(2026)
    best: dict[float, np.ndarray] = {}
    for _ in range(4000):
        blk = np.zeros(49, dtype=np.int16)
        S = [0]
        blk[env2["nbrs"][0]] += 1
        while True:
            free = np.nonzero(blk == 0)[0]
            if len(free) == 0:
                break
            v = int(free[rng.integers(len(free))])
            S.append(v)
            blk[env2["nbrs"][v]] += 1
        if len(S) == 10:
            b0 = round(eval_obj(env2, S, "beta0"), 9)
            if b0 not in best:
                best[b0] = env2["coords"][S].astype(np.int64)
    return sorted(best.items(), key=lambda t: t[0])


def find_c7_3_big(target: int = 33) -> np.ndarray:
    env3 = make_env(3)
    rng = np.random.default_rng(1234)
    best: list[int] = []
    for _ in range(500):
        blk = np.zeros(343, dtype=np.int16)
        S: list[int] = []
        for v in rng.permutation(343):
            if blk[v] == 0:
                S.append(int(v))
                blk[env3["nbrs"][v]] += 1
        for _ in range(600):
            pos = int(rng.integers(len(S)))
            u = S[pos]
            blk[env3["nbrs"][u]] -= 1
            free = np.nonzero(blk == 0)[0]
            free = free[free != u]
            if len(free) >= 2:
                S.pop(pos)
                for fv in rng.permutation(free):
                    if blk[fv] == 0:
                        S.append(int(fv))
                        blk[env3["nbrs"][fv]] += 1
            elif len(free) == 1:
                v = int(free[0])
                S[pos] = v
                blk[env3["nbrs"][v]] += 1
            else:
                blk[env3["nbrs"][u]] += 1
        if len(S) > len(best):
            best = S.copy()
        if len(best) >= target:
            break
    return env3["coords"][best].astype(np.int64)


def cart_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    return np.array([list(a) + list(b) for a in A.tolist() for b in B.tolist()], dtype=np.int64)


def classify_linear_d4_k2() -> dict:
    """Exhaustive classification of all 2D linear independent sets in C_7^4 (size 49)."""
    coeffs = np.array(np.unravel_index(np.arange(49), (7, 7)), dtype=np.int64).T
    nonz = coeffs[np.any(coeffs != 0, axis=1)]
    cnt = 0
    hist: dict[int, int] = {}
    min_rec = (2.0, -1, None)
    max_rec = (-1.0, -1, None)
    for piv in combinations(range(4), 2):
        free = [i for i in range(4) if i not in piv]
        ranges = []
        for p in piv:
            r = []
            for j in range(4):
                if j < p or j in piv:
                    r.append([0] if j != p else [1])
                else:
                    r.append(list(range(7)))
            ranges.append(r)
        for r0 in product(*ranges[0]):
            for r1 in product(*ranges[1]):
                G = np.array([r0, r1], dtype=np.int64)
                H = (nonz @ G) % 7
                dist = np.minimum(H, 7 - H)
                if np.all(dist.max(axis=1) >= 2):
                    cnt += 1
                    B = np.zeros((2, 4), dtype=np.int64)
                    for idx, f in enumerate(free):
                        B[idx, f] = 1
                        B[idx, piv[0]] = (-G[0, f]) % 7
                        B[idx, piv[1]] = (-G[1, f]) % 7
                    Hp = (nonz @ B) % 7
                    k = int(np.sum(np.all((Hp != 3) & (Hp != 4), axis=1)))
                    hist[k] = hist.get(k, 0) + 1
                    b0 = k / 48.0
                    if b0 < min_rec[0]:
                        min_rec = (b0, k, G.tolist())
                    if b0 > max_rec[0]:
                        max_rec = (b0, k, G.tolist())
    return {
        "d": 4,
        "k": 2,
        "M": 49,
        "total_subspaces": cnt,
        "b0_count_histogram_over_48": {str(k): v for k, v in sorted(hist.items())},
        "min_beta0": min_rec[0],
        "min_b0_count": min_rec[1],
        "min_generator": min_rec[2],
        "max_beta0": max_rec[0],
        "max_b0_count": max_rec[1],
        "max_generator": max_rec[2],
    }


def classify_linear_d5_k3() -> dict:
    """Exhaustive classification of all 3D linear independent sets in C_7^5 (size 343)."""
    c2 = np.array(np.unravel_index(np.arange(49), (7, 7)), dtype=np.int64).T
    nonz2 = c2[np.any(c2 != 0, axis=1)]
    ab = np.array([(a, b) for a in range(7) for b in range(7)], dtype=np.int64)
    cnt = 0
    hist: dict[int, int] = {}
    sample_G = None
    for piv in combinations(range(5), 3):
        free = [i for i in range(5) if i not in piv]
        row_cands = []
        for p in piv:
            fs = [f for f in free if f > p]
            cands = []
            for vals in product(range(7), repeat=len(fs)):
                v = [0] * 5
                v[p] = 1
                for f, val in zip(fs, vals):
                    v[f] = val
                if max(min(x, 7 - x) for x in v) >= 2:
                    cands.append(v)
            row_cands.append(np.array(cands, dtype=np.int64))
        R0, R1, R2 = row_cands
        if len(R0) == 0 or len(R1) == 0 or len(R2) == 0:
            continue
        for r0 in R0:
            ok1 = np.ones(len(R1), dtype=bool)
            for t in range(1, 7):
                comb = (r0[None, :] + t * R1) % 7
                ok1 &= np.minimum(comb, 7 - comb).max(axis=1) >= 2
            R1_ok = R1[ok1]
            if len(R1_ok) == 0:
                continue
            ok2_0 = np.ones(len(R2), dtype=bool)
            for t in range(1, 7):
                comb = (r0[None, :] + t * R2) % 7
                ok2_0 &= np.minimum(comb, 7 - comb).max(axis=1) >= 2
            R2_0 = R2[ok2_0]
            if len(R2_0) == 0:
                continue
            for r1 in R1_ok:
                base = (ab @ np.vstack([r0, r1])) % 7
                ok2 = np.ones(len(R2_0), dtype=bool)
                for bvec in base:
                    if not np.any(ok2):
                        break
                    idx = np.nonzero(ok2)[0]
                    comb = (bvec[None, :] + R2_0[idx]) % 7
                    ok2[idx] = np.minimum(comb, 7 - comb).max(axis=1) >= 2
                for r2 in R2_0[ok2]:
                    cnt += 1
                    G = np.vstack([r0, r1, r2])
                    B = np.zeros((2, 5), dtype=np.int64)
                    for idx, f in enumerate(free):
                        B[idx, f] = 1
                        for rr in range(3):
                            B[idx, piv[rr]] = (-G[rr, f]) % 7
                    Hp = (nonz2 @ B) % 7
                    k = int(np.sum(np.all((Hp != 3) & (Hp != 4), axis=1)))
                    hist[k] = hist.get(k, 0) + 1
                    if sample_G is None:
                        sample_G = G.tolist()
    return {
        "d": 5,
        "k": 3,
        "M": 343,
        "total_subspaces": cnt,
        "b0_count_histogram_over_48": {str(k): v for k, v in sorted(hist.items())},
        "sample_generator": sample_G,
        "uniform_beta0": (next(iter(hist)) / 48.0) if len(hist) == 1 else None,
    }


def pts_from_generator(G: list[list[int]]) -> np.ndarray:
    Gm = np.array(G, dtype=np.int64)
    k = Gm.shape[0]
    coeffs = np.array(np.unravel_index(np.arange(7**k), (7,) * k), dtype=np.int64).T
    return (coeffs @ Gm) % 7


def main() -> None:
    t_start = time.monotonic()
    print("=== p4_w17: Extreme B_0-leakage & S_3 witness builder ===")

    # 1. Calibration ground truth (C_5, C_7^1, C_7^2, staged records)
    calibrations = []
    calibrations.append(full_metrics("cal_C5_sq_lin5", np.array([(t, (2 * t) % 5) for t in range(5)], dtype=np.int64), q=5))
    calibrations.append(full_metrics("cal_C5_4_nl_flat25", np.array(c5_nonlinear_keyed_flat_4d(), dtype=np.int64), q=5))
    I1 = np.array([[0], [2], [4]], dtype=np.int64)
    calibrations.append(full_metrics("cal_C7_1_max3", I1, q=7))

    i2_orbits = find_c7_2_10_orbits()
    I2_min = i2_orbits[0][1]
    for i, (b0_r, pts2) in enumerate(i2_orbits):
        calibrations.append(full_metrics(f"cal_C7_2_10_orb{i}", pts2, q=7))

    I3 = find_c7_3_big(target=33)
    calibrations.append(full_metrics(f"cal_C7_3_M{len(I3)}", I3, q=7))

    staged = []
    for name, rel in STAGED_WITNESSES:
        pts = load_witness(rel)
        m = full_metrics(name, pts, q=7, include_exact_bispec=(pts.shape[1] == 4))
        staged.append(m)
        print(
            f"[staged] {name:14s} M={m['M']:4d} d={m['d']} | beta0={m['beta0']:.6f} "
            f"eff_ndc={m['eff_ndc']:.5f} eff_b1={m['eff_b1']:.5f} leak_ph={m['leak_ph']:.5f} "
            f"AP={m['AP_ratio']:.4f} Fano={m['Fano_ratio']:.4f}"
        )

    # 2. Exhaustive linear-code classification
    lin4_cls = classify_linear_d4_k2()
    lin5_cls = classify_linear_d5_k3()
    print(f"[linear] d=4 k=2 (M=49): {lin4_cls['total_subspaces']} subspaces, hist={lin4_cls['b0_count_histogram_over_48']}")
    print(f"[linear] d=5 k=3 (M=343): {lin5_cls['total_subspaces']} subspaces, hist={lin5_cls['b0_count_histogram_over_48']}")

    # 3. Build extreme witnesses in C_7^4 and C_7^5
    env4 = make_env(4)
    env5 = make_env(5)
    witness_pts: dict[str, np.ndarray] = {}

    # Exact algebraic / product / slice witnesses
    witness_pts["d4_lin49_min_b0"] = pts_from_generator(lin4_cls["min_generator"])
    witness_pts["d4_lin49_max_b0"] = pts_from_generator(lin4_cls["max_generator"])
    witness_pts["d4_lin7_max_eff"] = np.array([[(t * v) % 7 for v in (1, 2, 3, 0)] for t in range(7)], dtype=np.int64)
    witness_pts["d4_prod_81"] = cart_prod(cart_prod(I1, I1), cart_prod(I1, I1))
    witness_pts["d4_prod_100_min_b0"] = cart_prod(I2_min, I2_min)
    witness_pts["d4_slice_I3"] = np.hstack([np.zeros((len(I3), 1), dtype=np.int64), I3])

    p4_108 = load_witness(STAGED_WITNESSES[0][1])
    p5_367 = load_witness(STAGED_WITNESSES[1][1])
    witness_pts["d5_lin343_max_eff_high_b0"] = pts_from_generator(lin5_cls["sample_generator"])
    witness_pts["d5_prod_243"] = cart_prod(witness_pts["d4_prod_81"], I1)
    witness_pts["d5_prod_300_min_b0"] = cart_prod(witness_pts["d4_prod_100_min_b0"], I1)
    witness_pts["d5_prod_324"] = cart_prod(I1, p4_108)
    witness_pts[f"d5_prod_{10 * len(I3)}_I2xI3"] = cart_prod(I2_min, I3)
    witness_pts["d5_slice_108"] = np.hstack([np.zeros((len(p4_108), 1), dtype=np.int64), p4_108])

    # SA searches in C_7^4 (multi-start across product, staged, and random maximal seeds)
    p4_100_idx = (witness_pts["d4_prod_100_min_b0"] @ env4["pows"]).tolist()
    p4_108_idx = (p4_108 @ env4["pows"]).tolist()
    r4_idx_1 = random_maximal(env4, seed=101)
    r4_idx_2 = random_maximal(env4, seed=202)

    sa_jobs_4 = [
        ("d4_sa_min_beta0_M95", p4_100_idx, "beta0", "min", 95, 110, 4000, 0.015, True, 1),
        ("d4_sa_min_beta0_M100", p4_100_idx, "beta0", "min", 100, 108, 4000, 0.015, False, 2),
        ("d4_sa_min_beta0_M108", p4_108_idx, "beta0", "min", 108, 108, 3500, 0.010, False, 3),
        ("d4_sa_max_beta0_M90", r4_idx_1, "beta0", "max", 90, 108, 4000, 0.025, True, 4),
        ("d4_sa_max_beta0_M100", p4_100_idx, "beta0", "max", 100, 108, 4000, 0.025, True, 5),
        ("d4_sa_max_beta0_free", r4_idx_2, "beta0", "max", 20, 108, 4000, 0.040, True, 6),
        ("d4_sa_min_eff_ndc_free", r4_idx_1, "eff_ndc", "min", 50, 108, 4000, 0.030, True, 7),
        ("d4_sa_min_eff_ndc_M95", p4_100_idx, "eff_ndc", "min", 95, 108, 3500, 0.030, True, 8),
        ("d4_sa_min_eff_b1_free", r4_idx_2, "eff_b1", "min", 50, 108, 4000, 0.040, True, 9),
        ("d4_sa_min_eff_b1_M95", p4_100_idx, "eff_b1", "min", 95, 108, 3500, 0.040, True, 10),
        ("d4_sa_min_S3b1_free", r4_idx_1, "S3_b1_norm", "min", 40, 108, 3000, 0.050, True, 11),
        ("d4_sa_min_leak_ph_free", r4_idx_2, "leak_ph", "min", 60, 108, 3500, 0.015, True, 12),
        ("d4_sa_min_leak_abs_M90", p4_100_idx, "leak_abs", "min", 90, 108, 2500, 0.020, True, 13),
        ("d4_sa_max_leak_abs_M90", r4_idx_1, "leak_abs", "max", 90, 108, 2500, 0.020, True, 14),
        ("d4_sa_min_AP_M90", p4_100_idx, "AP", "min", 90, 108, 3500, 0.150, True, 15),
        ("d4_sa_min_Fano_M90", p4_100_idx, "Fano", "min", 90, 108, 3500, 0.150, True, 16),
        ("d4_sa_min_eff_ndc_M108", p4_108_idx, "eff_ndc", "min", 108, 108, 2500, 0.025, False, 17),
        ("d4_sa_max_beta0_M108", p4_108_idx, "beta0", "max", 108, 108, 2500, 0.015, False, 18),
    ]
    for name, init_S, metric, mode, min_M, max_M, steps, T0, allow_resize, seed in sa_jobs_4:
        bS, bv = sa_search(
            env4, init_S, metric, mode, steps=steps, min_M=min_M, max_M=max_M,
            seed=seed, T0=T0, allow_resize=allow_resize,
        )
        witness_pts[name] = env4["coords"][bS].astype(np.int64)
        print(f"[SA d=4] {name:24s}: M={len(bS):3d} {metric}={bv:.6f}")

    # SA searches in C_7^5 (fast targeted runs)
    p5_300_idx = (witness_pts["d5_prod_300_min_b0"] @ env5["pows"]).tolist()
    p5_367_idx = (p5_367 @ env5["pows"]).tolist()
    r5_idx = random_maximal(env5, seed=303)
    # Also prepare a low-cardinality seed (size 20) for max-beta0 exploration
    r5_small_idx = r5_idx[:20]

    sa_jobs_5 = [
        ("d5_sa_min_beta0_M300", p5_300_idx, "beta0", "min", 300, 367, 1500, 0.010, True, 21),
        ("d5_sa_min_beta0_M250", p5_300_idx, "beta0", "min", 250, 367, 1500, 0.010, True, 22),
        ("d5_sa_max_beta0_M300", p5_300_idx, "beta0", "max", 300, 367, 1500, 0.020, True, 23),
        ("d5_sa_max_beta0_free", r5_small_idx, "beta0", "max", 20, 367, 2000, 0.040, True, 24),
        ("d5_sa_min_eff_ndc_M280", r5_idx, "eff_ndc", "min", 240, 367, 1200, 0.025, True, 25),
        ("d5_sa_min_eff_ndc_M300", p5_300_idx, "eff_ndc", "min", 300, 367, 1200, 0.025, True, 26),
        ("d5_sa_min_eff_b1_M280", r5_idx, "eff_b1", "min", 240, 367, 1200, 0.030, True, 27),
        ("d5_sa_min_eff_b1_M300", p5_300_idx, "eff_b1", "min", 300, 367, 1200, 0.030, True, 33),
        ("d5_sa_min_leak_ph_M280", r5_idx, "leak_ph", "min", 240, 367, 1000, 0.012, True, 28),
        ("d5_sa_min_leak_ph_M300", p5_300_idx, "leak_ph", "min", 300, 367, 1000, 0.012, True, 34),
        ("d5_sa_min_leak_abs_M300", p5_300_idx, "leak_abs", "min", 300, 367, 1000, 0.015, True, 35),
        ("d5_sa_max_leak_abs_M300", p5_300_idx, "leak_abs", "max", 300, 367, 1000, 0.015, True, 36),
        ("d5_sa_min_AP_M280", p5_300_idx, "AP", "min", 280, 367, 1000, 0.150, True, 29),
        ("d5_sa_min_Fano_M280", p5_300_idx, "Fano", "min", 280, 367, 1000, 0.150, True, 30),
        ("d5_sa_min_beta0_M367", p5_367_idx, "beta0", "min", 367, 367, 800, 0.008, False, 31),
        ("d5_sa_min_eff_ndc_M367", p5_367_idx, "eff_ndc", "min", 367, 367, 800, 0.025, False, 32),
    ]
    for name, init_S, metric, mode, min_M, max_M, steps, T0, allow_resize, seed in sa_jobs_5:
        bS, bv = sa_search(
            env5, init_S, metric, mode, steps=steps, min_M=min_M, max_M=max_M,
            seed=seed, T0=T0, allow_resize=allow_resize, shake_prob=0.05,
        )
        witness_pts[name] = env5["coords"][bS].astype(np.int64)
        print(f"[SA d=5] {name:24s}: M={len(bS):3d} {metric}={bv:.6f}")

    # 4. Exact independent verification of every constructed witness
    # Compute exact signed Fourier bispectrum on the key d=4 witnesses.
    exact_bispec_names = {
        "d4_lin49_min_b0",
        "d4_lin49_max_b0",
        "d4_prod_81",
        "d4_prod_100_min_b0",
        "d4_sa_min_beta0_M95",
        "d4_sa_max_beta0_M100",
        "d4_sa_max_beta0_free",
        "d4_sa_min_eff_ndc_free",
        "d4_sa_min_eff_ndc_M95",
        "d4_sa_min_eff_b1_free",
        "d4_sa_min_S3b1_free",
        "d4_sa_min_eff_ndc_M108",
        "d4_sa_max_beta0_M108",
    }
    witness_records = []
    for name, pts in witness_pts.items():
        m = full_metrics(name, pts, q=7, include_exact_bispec=(name in exact_bispec_names))
        m["vertices"] = pts.tolist()
        witness_records.append(m)

    # 5. Summary of extremes by dimension & metric
    def summarize_dim(d: int) -> dict:
        recs = [w for w in witness_records if w["d"] == d]
        recs_hi = [w for w in recs if (w["M"] >= 90 if d == 4 else w["M"] >= 300)]
        def pick(pool, key, fn):
            valid = [w for w in pool if w[key] is not None]
            best = fn(valid, key=lambda w: w[key])
            return {"name": best["name"], "M": best["M"], "value": best[key]}
        return {
            "all_witnesses": {
                "min_beta0": pick(recs, "beta0", min),
                "max_beta0": pick(recs, "beta0", max),
                "min_eff_ndc": pick(recs, "eff_ndc", min),
                "max_eff_ndc": pick(recs, "eff_ndc", max),
                "min_eff_b1": pick(recs, "eff_b1", min),
                "max_eff_b1": pick(recs, "eff_b1", max),
                "min_S3_b1_frac": pick(recs, "S3_b1_frac", min),
                "min_leak_ph": pick(recs, "leak_ph", min),
                "max_leak_ph": pick(recs, "leak_ph", max),
                "min_leak_abs": pick(recs, "leak_abs_b0_ndc", min),
                "max_leak_abs": pick(recs, "leak_abs_b0_ndc", max),
                "min_AP_ratio": pick(recs, "AP_ratio", min),
                "max_AP_ratio": pick(recs, "AP_ratio", max),
                "min_Fano_ratio": pick(recs, "Fano_ratio", min),
                "max_Fano_ratio": pick(recs, "Fano_ratio", max),
            },
            "high_density_witnesses": {
                "min_M_threshold": 90 if d == 4 else 300,
                "min_beta0": pick(recs_hi, "beta0", min),
                "max_beta0": pick(recs_hi, "beta0", max),
                "min_eff_ndc": pick(recs_hi, "eff_ndc", min),
                "max_eff_ndc": pick(recs_hi, "eff_ndc", max),
                "min_eff_b1": pick(recs_hi, "eff_b1", min),
                "max_eff_b1": pick(recs_hi, "eff_b1", max),
                "min_leak_ph": pick(recs_hi, "leak_ph", min),
                "max_leak_ph": pick(recs_hi, "leak_ph", max),
                "min_AP_ratio": pick(recs_hi, "AP_ratio", min),
                "min_Fano_ratio": pick(recs_hi, "Fano_ratio", min),
            },
        }

    # Exact product scaling table for I_2^k
    b0a_i2 = next(c["b0_all_frac"] for c in calibrations if c["name"] == "cal_C7_2_10_orb0")
    i2_scaling = []
    for k in (1, 2, 3, 4):
        d = 2 * k
        N = 49**k
        M = 10**k
        beta0_k = ((b0a_i2 * 49 * 10) ** k - M * M) / (N * M - M * M)
        i2_scaling.append({
            "k": k,
            "d": d,
            "M": M,
            "beta0": beta0_k,
            "baseline_3_7_d": (3.0 / 7.0) ** d,
            "baseline_5_7_d": (5.0 / 7.0) ** d,
            "below_3_7_d": bool(beta0_k < (3.0 / 7.0) ** d),
        })

    output = {
        "agent": "p4_w17",
        "pod": "pod4_witness",
        "runtime_seconds": round(time.monotonic() - t_start, 3),
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "e_Lov": E_LOV,
            "lambda_0": LAM0,
            "lambda_1": LAM1,
            "lambda_2": LAM2,
            "sqrt_b0_all_rate_I2_orb0": math.sqrt(b0a_i2),
        },
        "calibrations": calibrations,
        "staged_records": staged,
        "linear_classifications": {"d4_k2": lin4_cls, "d5_k3": lin5_cls},
        "I2_power_scaling": i2_scaling,
        "extremes": {"d4": summarize_dim(4), "d5": summarize_dim(5)},
        "witnesses": witness_records,
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} ({len(witness_records)} verified witnesses, {output['runtime_seconds']:.2f}s)")


if __name__ == "__main__":
    main()
