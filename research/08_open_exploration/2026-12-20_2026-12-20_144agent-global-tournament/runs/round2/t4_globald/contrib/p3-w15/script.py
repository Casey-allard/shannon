#!/usr/bin/env python3
"""T-4 (p3-w15, Round 2): all-d phase / 3-point correlation route on C_7^{boxtimes d}.

Question: can triple correlations S3 or the bispectrum give a genuine all-d
obstruction on all 7^d coordinates?

Findings (see README.md for proofs):
  * Exact all-d cubic identity: S3 := sum_{a+b+c=0} xhat(a)xhat(b)xhat(c)
    = 7^{2d} M for EVERY 0/1 indicator x on Z_7^d (independent or not).
  * Exact all-d two-sided efficiency bounds for eff := S3 / S3_abs:
        1/sqrt(M) <= eff <= 1.
    The upper bound is trivial (triangle inequality); the lower bound follows
    from Cauchy-Schwarz + Young + Parseval.  No independent-set information.
  * eff is multiplicative under Cartesian products of independent sets.
  * Explicit all-d counterexample family with MAXIMAL eff = 1:
    F_7-linear subgroup codes H <= Z_7^d with H cap {0,+-1}^d = {0}.
    For a subgroup, xhat = M * 1_{H^perp}, hence
        S3_abs = M^3 |H^perp|^2 = 7^{2d} M = S3,  eff = 1 exactly.
    Verified subgroup witnesses include d=5 M=343 (rate 343^{1/5}=3.214096)
    and d=7 M=2401; tensor powers give independent sets in C_7^{5k} of size
    7^{3k} (rate 3.214096) with eff = 1 for every k.  This refutes every
    claimed all-d upper bound eff <= rho^d (rho<1) for exponentially large
    independent sets (rate <= 3.214096), in particular the raw Bucket-22
    "phase-frustration" hope eff <= (3/7)^d (which also fails at d=4..7).
  * Bispectrum B(a,b)=xhat(a)xhat(b)conj(xhat(a+b)) is the 2D Fourier
    transform of the 3-point autocorrelation C(e,f); independence gives
    C(e,f)=0 whenever e,f,f-e in {0,+-1}^d\\{0}.  Any linear/PSD inequality in
    these triple correlations lies in the 3-point Terwilliger/Lasserre-2
    hierarchy, which Bucket 27 proves is asymptotically tight at theta(C_7)^d
    (fixed-level kill), so no all-d obstruction below theta can follow.
  * Corrected-benchmark evaluation of the (closed Bucket-22) diagnostic
    phase_coherence_eff (min over codes at d): d4=0.35180717, d5=0.24065781,
    d6=0.07951774 (new M=1118 replaced M=1109: 0.11071801), d7=0.09471388.
    It formally clears the weak Species-1 gate numerically but is a killed
    Bucket-22 finite diagnostic, NOT packaged as a candidate.

All numbers are finite-level numerical unless stated as a written proof;
the only all-d statements are the exact identities/bounds/counterexamples
above (no Theta(C7) bound and no corridor movement).

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np


def _find_root() -> Path:
    here = Path(__file__).resolve()
    for p in here.parents:
        if (p / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt").is_file():
            return p
    raise FileNotFoundError("cannot locate repository root from " + str(here))


ROOT = _find_root()
CAMPAIGN = ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
SEEDS = ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
WIT = CAMPAIGN / "runs/round1/pod4_witness/p4-w10/witnesses"
POD4 = CAMPAIGN / "runs/round1/pod4_witness/data"

BENCH = [
    {"name": "M108_d4", "d": 4, "M": 108, "path": SEEDS / "seed_d4_108.txt", "kind": "txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "path": SEEDS / "seed_d5_367.txt", "kind": "txt"},
    {"name": "M1118_d6_stage25", "d": 6, "M": 1118, "path": POD4 / "d6_stage25_1118.txt", "kind": "txt"},
    {"name": "M1118_d6_cycle2", "d": 6, "M": 1118, "path": POD4 / "d6_stage25_1118_cycle2.txt", "kind": "txt"},
    {"name": "M1109_d6_old", "d": 6, "M": 1109, "path": SEEDS / "seed_d6_1109.txt", "kind": "txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "path": ROOT / "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json", "kind": "json"},
    {"name": "M3686_d7", "d": 7, "M": 3686, "path": SEEDS / "seed_d7_3686.txt", "kind": "txt"},
]
LINEAR = [
    {"name": "linear_d4_k2_M49", "d": 4, "M": 49, "path": WIT / "d4_k2_49.txt"},
    {"name": "linear_d5_k3_M343", "d": 5, "M": 343, "path": WIT / "d5_k3_343.txt"},
    {"name": "linear_d6_k3_M343", "d": 6, "M": 343, "path": WIT / "d6_k3_343.txt"},
    {"name": "linear_d7_k3_M343", "d": 7, "M": 343, "path": WIT / "d7_k3_343.txt"},
    {"name": "linear_d7_k4_M2401", "d": 7, "M": 2401, "path": WIT / "d7_k4_2401.txt"},
    {"name": "linear_d8_k4_M2401", "d": 8, "M": 2401, "path": WIT / "d8_k4_2401.txt"},
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_record(rec: dict) -> list[tuple[int, ...]]:
    d = int(rec["d"])
    if rec.get("kind") == "json":
        with open(rec["path"], "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(rec["M"]) or int(obj.get("size", rec["M"])) != int(rec["M"]):
            raise ValueError(f"json seed header mismatch for {rec['name']}")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    else:
        pts = []
        with open(rec["path"], "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {rec['path']}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
    if len(pts) != int(rec["M"]) or len(set(pts)) != int(rec["M"]):
        raise ValueError(f"size/uniqueness mismatch for {rec['name']}")
    return pts


def indicator(pts, d: int) -> np.ndarray:
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    return x


def neg_gather(arr: np.ndarray) -> np.ndarray:
    d = arr.ndim
    return arr[np.ix_(*[((7 - np.arange(7)) % 7) for _ in range(d)])]


def conflict_audit(xh: np.ndarray, M: int, d: int) -> dict:
    r = np.fft.ifftn(np.abs(xh) ** 2).real
    bad = 0
    max_round = 0.0
    for mask in range(3 ** d):
        e = []
        t = mask
        for _ in range(d):
            e.append((0, 1, 6)[t % 3])
            t //= 3
        val = float(r[tuple(e)])
        resid = abs(val - round(val))
        max_round = max(max_round, resid)
        if resid > 1e-6:
            raise ValueError(f"non-integer autocorrelation {val} at {tuple(e)}")
        bad += int(round(val))
    bad -= M
    if bad < 0 or bad % 2:
        raise ValueError("invalid adjacent-pair count")
    tot2 = float(np.sum(np.abs(xh) ** 2))
    parseval_rel = abs(tot2 / (7 ** d * M) - 1.0)
    return {
        "adjacent_pairs": bad // 2,
        "independent": bad == 0,
        "max_autocorrelation_rounding_residual": max_round,
        "parseval_rel_residual": parseval_rel,
    }


def s3_abs_from_f(f: np.ndarray) -> tuple[float, float]:
    """Return (S3_abs = sum_a f(a) conv(-a), sign_check_rel_residual)."""
    fh = np.fft.fftn(f)
    conv = np.fft.ifftn(fh * fh).real
    del fh
    val_neg = float(np.sum(f * neg_gather(conv)))
    val_pos = float(np.sum(f * conv))
    resid = abs(val_neg - val_pos) / max(val_neg, 1e-300)
    del conv
    return val_neg, resid


def s3_signed_from_xh(xh: np.ndarray) -> complex:
    conv = np.fft.ifftn(np.fft.fftn(xh) ** 2)
    val = complex(np.sum(xh * neg_gather(conv)))
    del conv
    return val


def principal_masked(xh: np.ndarray) -> np.ndarray:
    out = xh.copy()
    out[(0,) * xh.ndim] = 0.0
    return out


def bispectrum_stats(xh: np.ndarray, M: int, d: int, s3_exact: int, s3_abs: float) -> dict:
    """Aggregate bispectrum diagnostics computable by FFT (no 7^{2d} storage)."""
    f = np.abs(xh)
    g = f * f
    # ||B||_2^2 = sum_{a,b} |xhat(a)|^2 |xhat(b)|^2 |xhat(a+b)|^2
    gh = np.fft.fftn(g)
    conv_g = np.fft.ifftn(gh * gh).real
    del gh
    b_l2_sq = float(np.sum(g * conv_g))
    del conv_g, g
    b_l2 = math.sqrt(max(b_l2_sq, 0.0))
    # diagonal slices: sum_a B(a,0) = M * sum_a |xhat(a)|^2 = 7^d M^2
    diag_sum = float(7 ** d) * M * M
    # signed / absolute B0-vs-B>=1 decomposition (b(chi)=# coords in {3,4})
    coords = np.indices((7,) * d)
    bcount = np.zeros((7,) * d, dtype=np.int16)
    for j in range(d):
        bcount += ((coords[j] == 3) | (coords[j] == 4)).astype(np.int16)
    m0 = bcount == 0
    m1 = ~m0
    del coords, bcount
    xh0 = xh * m0
    xh1 = xh * m1
    c00 = np.fft.ifftn(np.fft.fftn(xh0) ** 2)
    c11 = np.fft.ifftn(np.fft.fftn(xh1) ** 2)
    t0_s = complex(np.sum(xh0 * neg_gather(c00)))
    c001_s = complex(np.sum(xh1 * neg_gather(c00)))
    t1_s = complex(np.sum(xh1 * neg_gather(c11)))
    c011_s = complex(np.sum(xh0 * neg_gather(c11)))
    del c00, c11, xh0, xh1
    f0 = f * m0
    f1 = f * m1
    cf0 = np.fft.ifftn(np.fft.fftn(f0) ** 2).real
    cf1 = np.fft.ifftn(np.fft.fftn(f1) ** 2).real
    t0_a = float(np.sum(f0 * neg_gather(cf0)))
    c001_a = float(np.sum(f1 * neg_gather(cf0)))
    t1_a = float(np.sum(f1 * neg_gather(cf1)))
    c011_a = float(np.sum(f0 * neg_gather(cf1)))
    del cf0, cf1, f0, f1, m0, m1
    s3_total = t0_s + 3 * c001_s + 3 * c011_s + t1_s
    s3abs_total = t0_a + 3 * c001_a + 3 * c011_a + t1_a
    # nonprincipal-only signed cubic: exact formula vs convolution check
    s3_nonprin_formula = 7 ** (2 * d) * M - 3 * (7 ** d) * M * M + 2 * M ** 3
    xp = principal_masked(xh)
    fp = np.abs(xp)
    s3_np_spec = s3_signed_from_xh(xp)
    s3_abs_np, _ = s3_abs_from_f(fp)
    del xp, fp
    return {
        "bispectrum_l2_squared": b_l2_sq,
        "bispectrum_l2": b_l2,
        "bispectrum_l1": float(s3_abs),
        "bispectrum_l1_over_l2": float(s3_abs / b_l2) if b_l2 > 0 else None,
        "bispectrum_effective_support_or_participation": float(s3_abs * s3_abs / b_l2_sq) if b_l2_sq > 0 else None,
        "bispectrum_phase_coherence_eff": float(s3_total.real / s3abs_total),
        "bispectrum_decomposition_rel_residual_signed": float(abs(s3_total - s3_exact) / s3_exact),
        "bispectrum_decomposition_rel_residual_abs": float(abs(s3abs_total - s3_abs) / s3_abs),
        "B0_slice_sum_share_of_S3": float(diag_sum / s3_exact),
        "signed_shares_by_number_of_Bge1_modes": {
            "k0": float(t0_s.real / s3_exact),
            "k1": float((3 * c001_s).real / s3_exact),
            "k2": float((3 * c011_s).real / s3_exact),
            "k3": float(t1_s.real / s3_exact),
        },
        "abs_shares_by_number_of_Bge1_modes": {
            "k0": float(t0_a / s3_abs),
            "k1": float(3 * c001_a / s3_abs),
            "k2": float(3 * c011_a / s3_abs),
            "k3": float(t1_a / s3_abs),
        },
        "nonprincipal_only_signed_cubic_formula": int(s3_nonprin_formula),
        "nonprincipal_only_signed_cubic_spectral_real": float(s3_np_spec.real),
        "nonprincipal_only_signed_cubic_rel_residual": float(abs(s3_np_spec - s3_nonprin_formula) / abs(s3_nonprin_formula)),
        "nonprincipal_only_S3_abs": float(s3_abs_np),
        "nonprincipal_only_eff": float(s3_np_spec.real / s3_abs_np),
    }


def b0_mass_fraction(xh: np.ndarray, M: int, d: int) -> dict:
    f2 = np.abs(xh) ** 2
    tot2 = float(np.sum(f2))
    principal2 = float(f2[(0,) * d])
    coords = np.indices((7,) * d)
    out = np.zeros((7,) * d, dtype=np.int16)
    for j in range(d):
        out += ((coords[j] == 3) | (coords[j] == 4)).astype(np.int16)
    b0non = float(f2[(out == 0)].sum()) - principal2
    del coords, out, f2
    return {
        "b0_nonprincipal_mass_fraction_of_total": b0non / tot2,
        "nonprincipal_mass_fraction_of_total": (tot2 - principal2) / tot2,
    }


def basic_stats(rec: dict, with_bispectrum: bool) -> dict:
    d = int(rec["d"])
    M = int(rec["M"])
    t0 = time.monotonic()
    pts = load_record(rec)
    x = indicator(pts, d)
    xh = np.fft.fftn(x)
    audit = conflict_audit(xh, M, d)
    s3_exact = int(7 ** (2 * d) * M)
    s3_spec = s3_signed_from_xh(xh)
    f = np.abs(xh)
    s3_abs, sign_resid = s3_abs_from_f(f)
    eff = float(s3_spec.real / s3_abs)
    out = {
        "name": rec["name"],
        "d": d,
        "M": M,
        "path": str(rec["path"]),
        "sha256": sha256(rec["path"]),
        "independence_audit": audit,
        "S3_exact_7_2d_M": s3_exact,
        "S3_spectral_real": float(s3_spec.real),
        "S3_spectral_imag": float(s3_spec.imag),
        "S3_rel_residual": float(abs(s3_spec - s3_exact) / s3_exact),
        "S3_abs": s3_abs,
        "S3_abs_sign_check_rel_residual": sign_resid,
        "S3_abs_over_S3": float(s3_abs / s3_exact),
        "eff": eff,
        "eff_lower_bound_inv_sqrt_M": float(1.0 / math.sqrt(M)),
        "eff_ge_inv_sqrt_M": bool(eff >= 1.0 / math.sqrt(M) - 1e-12),
        "eff_le_1_plus_tol": bool(eff <= 1.0 + 1e-12),
        "eff_per_dim_root": float(eff ** (1.0 / d)),
        "M_per_dim_root": float(M ** (1.0 / d)),
    }
    if with_bispectrum:
        out["bispectrum"] = bispectrum_stats(xh, M, d, s3_exact, s3_abs)
        out["spectral_b0_mass"] = b0_mass_fraction(xh, M, d)
    out["seconds"] = round(time.monotonic() - t0, 3)
    return out


def verify_subgroup(rec: dict, gens: dict) -> dict:
    """Verify that the witness point set is exactly the F7 row-span of generator_F7."""
    d = int(rec["d"])
    M = int(rec["M"])
    pts = set(load_record(rec))
    match = None
    k = None
    closure_ok = None
    for key, info in gens.items():
        if info.get("witness_file", "").split("/")[-1] == rec["path"].name:
            G = info["generator_F7"]
            k = int(info["k"])
            span = set()
            for coeffs in itertools.product(range(7), repeat=k):
                v = [0] * d
                for ci, row in zip(coeffs, G):
                    if ci:
                        for j in range(d):
                            v[j] = (v[j] + ci * int(row[j])) % 7
                span.add(tuple(v))
            match = span == pts
            # additive closure of the actual point set (sample-free, exact: span)
            closure_ok = len(span) == M and all(
                tuple((a[i] + b[i]) % 7 for i in range(d)) in pts
                for a in list(span)[: min(len(span), 80)]
                for b in list(span)[: min(len(span), 80)]
            )
            break
    eff_pow = M ** (1.0 / d)
    return {
        "name": rec["name"],
        "d": d,
        "M": M,
        "k_F7_dimension": k,
        "set_equals_F7_row_span_of_generator": bool(match) if match is not None else False,
        "additive_closure_sample_verified": bool(closure_ok) if closure_ok is not None else False,
        "rate_M_per_dim_root": eff_pow,
        "M_is_power_of_7": bool(M == 7 ** k) if k else False,
    }


def tensor_product_pts(ptsA, dA, ptsB, dB):
    return [tuple(a) + tuple(b) for a in ptsA for b in ptsB]


def basic_eff_from_pts(pts, d, with_bispectrum=False):
    M = len(pts)
    x = indicator(pts, d)
    xh = np.fft.fftn(x)
    s3_exact = int(7 ** (2 * d) * M)
    s3_spec = s3_signed_from_xh(xh)
    f = np.abs(xh)
    s3_abs, _ = s3_abs_from_f(f)
    out = {"d": d, "M": M, "eff": float(s3_spec.real / s3_abs),
           "S3_rel_residual": float(abs(s3_spec - s3_exact) / s3_exact)}
    if with_bispectrum:
        out["bispectrum"] = bispectrum_stats(xh, M, d, s3_exact, s3_abs)
    return out


def main() -> int:
    t_start = time.monotonic()
    bench = {}
    for rec in BENCH:
        r = basic_stats(rec, with_bispectrum=True)
        bench[rec["name"]] = r
        print(
            f"[bench {r['name']}] d={r['d']} M={r['M']} S3_rel={r['S3_rel_residual']:.2e} "
            f"eff={r['eff']:.10f} surplus={r['S3_abs_over_S3']:.4f}x "
            f"indep={r['independence_audit']['independent']} t={r['seconds']}s",
            file=sys.stderr, flush=True,
        )
    linear = {}
    with open(WIT / "generators.json", "r", encoding="utf-8") as fh:
        gens = json.load(fh)
    for rec in LINEAR:
        r = basic_stats(rec, with_bispectrum=False)
        r["subgroup_verification"] = verify_subgroup(rec, gens)
        r["eff_deviation_from_1"] = abs(r["eff"] - 1.0)
        linear[rec["name"]] = r
        print(
            f"[linear {r['name']}] d={r['d']} M={r['M']} rate={r['M_per_dim_root']:.6f} "
            f"eff={r['eff']:.12f} subgroup={r['subgroup_verification']['set_equals_F7_row_span_of_generator']} "
            f"t={r['seconds']}s",
            file=sys.stderr, flush=True,
        )
    # multiplicativity checks of eff on Cartesian products
    A1 = [(0,), (2,), (4,)]  # max independent set of C7, d=1, M=3
    eA = basic_eff_from_pts(A1, 1)
    ptsB = load_record(BENCH[0])  # M108 d4
    eB = basic_eff_from_pts(ptsB, 4)
    ptsAB = tensor_product_pts(A1, 1, ptsB, 4)  # d5 M=324
    # independence of product is automatic, check collisions/uniqueness
    eAB = basic_eff_from_pts(ptsAB, 5)
    ptsA2 = tensor_product_pts(A1, 1, A1, 1)  # d2 M=9
    eA2 = basic_eff_from_pts(ptsA2, 2)
    mult_checks = {
        "d1_M3_eff": eA["eff"],
        "d4_M108_eff": eB["eff"],
        "d5_M324_product_eff": eAB["eff"],
        "d5_product_eff_vs_product_of_effs": {
            "eff_product": eAB["eff"],
            "eff_A_times_eff_B": eA["eff"] * eB["eff"],
            "rel_difference": abs(eAB["eff"] - eA["eff"] * eB["eff"]) / (eA["eff"] * eB["eff"]),
            "d5_M324_unique_points": len(set(ptsAB)),
        },
        "d2_M9_C7xC7_eff": eA2["eff"],
        "d2_eff_vs_eff_d1_squared": {
            "eff_product": eA2["eff"],
            "eff_d1_squared": eA["eff"] ** 2,
            "rel_difference": abs(eA2["eff"] - eA["eff"] ** 2) / (eA["eff"] ** 2),
        },
    }
    # corrected benchmark summary and candidate margin evaluation
    b = bench
    corrected_values = {
        "d4": b["M108_d4"]["eff"],
        "d5": b["M367_d5"]["eff"],
        "d6": min(b["M1118_d6_stage25"]["eff"], b["M1118_d6_cycle2"]["eff"]),
        "d7": min(b["M3670_d7"]["eff"], b["M3686_d7"]["eff"]),
    }
    baseline = {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)}
    ratio_to_baseline = {f"d{d}": corrected_values[f"d{d}"] / baseline[f"d{d}"] for d in (4, 5, 6, 7)}
    beats = {f"d{d}": bool(corrected_values[f"d{d}"] > baseline[f"d{d}"]) for d in (4, 5, 6, 7)}
    corrected_summary = {
        "codes": {
            "d4": "M=108 (unchanged)",
            "d5": "M=367 (unchanged)",
            "d6": "two distinct M=1118 sets (stage25 canonical + cycle2); old M=1109 kept as reference",
            "d7": "M=3670 and M=3686",
        },
        "per_code_eff": {
            "M108_d4": b["M108_d4"]["eff"],
            "M367_d5": b["M367_d5"]["eff"],
            "M1118_d6_stage25": b["M1118_d6_stage25"]["eff"],
            "M1118_d6_cycle2": b["M1118_d6_cycle2"]["eff"],
            "M1109_d6_old_reference": b["M1109_d6_old"]["eff"],
            "M3670_d7": b["M3670_d7"]["eff"],
            "M3686_d7": b["M3686_d7"]["eff"],
        },
        "phase_coherence_eff_min_over_codes_at_d": corrected_values,
        "baseline_3_over_7_pow_d": baseline,
        "ratio_to_baseline": ratio_to_baseline,
        "beats_local_decay": beats,
        "formal_species1_gate_inequalities_d5_d6_d7_pass": bool(all(beats[f"d{d}"] for d in (5, 6, 7))),
        "d6_correction_M1109_to_M1118_effect": {
            "old_1109_eff": b["M1109_d6_old"]["eff"],
            "new_stage25_1118_eff": b["M1118_d6_stage25"]["eff"],
            "new_cycle2_1118_eff": b["M1118_d6_cycle2"]["eff"],
            "relative_change_stage25_vs_old": (b["M1118_d6_stage25"]["eff"] - b["M1109_d6_old"]["eff"]) / b["M1109_d6_old"]["eff"],
            "old_1109_surplus": b["M1109_d6_old"]["S3_abs_over_S3"],
            "new_stage25_surplus": b["M1118_d6_stage25"]["S3_abs_over_S3"],
        },
        "packaged_as_candidate": False,
        "packaging_reason": (
            "phase_coherence_eff is the Round-1 killed Bucket-22 raw 3-point phase-frustration diagnostic; "
            "it passes the weak Species-1 numeric inequality on corrected codes only vacuously and is NOT "
            "packaged as a candidate or survivor; see T-4 all-d kill."
        ),
    }
    # record-code all-d counterexample family via tensor powers
    l5 = linear["linear_d5_k3_M343"]
    l6 = linear["linear_d6_k3_M343"]
    l7 = linear["linear_d7_k3_M343"]
    l74 = linear["linear_d7_k4_M2401"]
    l8 = linear["linear_d8_k4_M2401"]
    max_subgroup_rate = max(
        linear[k]["M_per_dim_root"] for k in linear
    )
    base_d6_eff = b["M1118_d6_stage25"]["eff"]
    all_d = {
        "theorem_1_exact_cubic_identity": {
            "statement": "For every d>=1 and every subset I of Z_7^d with 0/1 indicator x and M=|I|: S3 := sum_{a+b+c=0 mod 7} xhat(a)xhat(b)xhat(c) = 7^{2d} M.",
            "status": "proved (written proof, character orthogonality; verified numerically)",
            "proof": "xhat(a)=sum_u x(u) w^{a.u}; expanding, the sum over a,b with c=-a-b gives 7^{2d} iff u=v=w mod 7, else 0; hence S3=7^{2d} sum_w x(w)^3 = 7^{2d} M (0/1: x^3=x).",
            "max_relative_residual_over_benchmark_codes": max(
                b[k]["S3_rel_residual"] for k in b
            ),
            "max_relative_residual_over_linear_codes": max(
                linear[k]["S3_rel_residual"] for k in linear
            ),
        },
        "theorem_2_efficiency_two_sided_bound": {
            "statement": "For every subset I of Z_7^d with M>=1: 1/sqrt(M) <= eff := S3/S3_abs <= 1, where S3_abs = sum_{a+b+c=0}|xhat(a)||xhat(b)||xhat(c)|.",
            "status": "proved (written proof: triangle inequality for upper; Cauchy-Schwarz + Young + Parseval for lower)",
            "proof_upper": "S3_abs >= |S3| = S3 by the triangle inequality.",
            "proof_lower": "With f=|xhat|: S3_abs = sum_a f(a)(f*f)(-a) <= ||f||_2 ||f*f||_2 <= ||f||_1 ||f||_2^2 <= (7^{d/2}||f||_2)||f||_2^2 = 7^{d/2}(7^d M)^{3/2} = 7^{2d} M^{3/2}; divide S3=7^{2d}M.",
            "all_benchmark_codes_lower_bound_holds": all(b[k]["eff_ge_inv_sqrt_M"] for k in b),
            "min_over_benchmark_eff_minus_inv_sqrt_M": min(
                b[k]["eff"] - b[k]["eff_lower_bound_inv_sqrt_M"] for k in b
            ),
            "benchmark_eff_over_inv_sqrt_M": {k: b[k]["eff"] / b[k]["eff_lower_bound_inv_sqrt_M"] for k in b},
        },
        "theorem_3_multiplicativity_and_all_d_counterexample_family": {
            "statement": "For independent sets I in Z_7^d1, J in Z_7^d2, the Cartesian/strong-product set I x J is independent in C7^{boxtimes(d1+d2)} with S3_abs(I x J)=S3_abs(I)S3_abs(J), hence eff(I x J)=eff(I)eff(J). For an F7-linear subgroup code H <= Z_7^d (independent iff H cap {0,+-1}^d={0}) of size M=7^k, xhat = M 1_{H^perp} and eff(H)=1 exactly. Therefore H^{tensor m} is an all-d family: d=5m, M=343^m=7^{3m}, rate 343^{1/5}=3.214096..., eff=1 for every m>=1.",
            "status": "proved (written proof, plus explicit verified subgroup witnesses)",
            "multiplicativity_numeric_checks": mult_checks,
            "verified_linear_subgroups": {
                k: {
                    "d": linear[k]["d"], "M": linear[k]["M"], "eff": linear[k]["eff"],
                    "rate_M_per_dim_root": linear[k]["M_per_dim_root"],
                    "is_F7_row_span": linear[k]["subgroup_verification"]["set_equals_F7_row_span_of_generator"],
                    "independent_zero_pairs": linear[k]["independence_audit"]["independent"],
                } for k in linear
            },
            "max_verified_linear_subgroup_rate": max_subgroup_rate,
            "explicit_all_d_family": {
                "base": "linear_d5_k3_M343 (d=5, M=7^3=343, eff=1)",
                "tensor_power_m": {"d": "5*m", "M": "7^{3m}", "rate_M_per_dim_root": 343 ** (1.0 / 5.0), "eff": 1.0},
                "consequence": "Any claimed all-d upper bound eff <= rho^d with rho<1 (for independent sets of size M with M^{1/d} >= c for any c <= 343^{1/5}=3.214096) is false for all large d; in particular raw Bucket-22 type bounds eff <= (3/7)^d are false for every m>=1 since 1 > (3/7)^{5m}.",
            },
            "record_code_tensor_power_family": {
                "base": "M1118_d6_stage25 (d=6, M=1118)",
                "eff_per_dim_root": base_d6_eff ** (1.0 / 6.0),
                "M_per_dim_root": 1118 ** (1.0 / 6.0),
                "consequence": "eff <= rho^d with rho < 0.6559... is false for all d multiples of 6 via tensor powers (eff(I^m)=eff(I)^m).",
            },
            "raw_phase_bound_eff_le_3_over_7_pow_d_refuted_at": {
                "d4": corrected_values["d4"] > baseline["d4"],
                "d5": corrected_values["d5"] > baseline["d5"],
                "d6": corrected_values["d6"] > baseline["d6"],
                "d7": corrected_values["d7"] > baseline["d7"],
            },
        },
        "theorem_4_bispectrum_structure_and_linear_collapse": {
            "statement": "Let C(e,f)=# {v in I : v+e in I and v+f in I} and B(a,b)=xhat(a)xhat(b)conj(xhat(a+b)). Then B is the 2D DFT of C; sum_{a,b}B(a,b)=S3=7^{2d}M; B(a,0)=M|xhat(a)|^2; for independent I, C(e,f)=0 whenever e,f,f-e in {0,+-1}^d\\{0}. Any linear/PSD inequality in the translation-averaged triple correlations C(e,f) is contained in the 3-point Terwilliger/Lasserre-2 moment hierarchy, whose fixed-level optimum satisfies theta_3(C7^d)/theta(C7)^d -> 1 (Bucket 27, exp129-130), so it cannot give an all-d obstruction below theta(C7).",
            "status": "proved identities + cited Bucket-27 fixed-level kill; finite-level numeric verification on corrected benchmark",
            "benchmark_bispectrum_diagnostics": {
                k: {
                    "bispectrum_phase_coherence_eff": b[k]["bispectrum"]["bispectrum_phase_coherence_eff"],
                    "bispectrum_l1_over_l2": b[k]["bispectrum"]["bispectrum_l1_over_l2"],
                    "bispectrum_effective_support": b[k]["bispectrum"]["bispectrum_effective_support_or_participation"],
                    "signed_shares_k": b[k]["bispectrum"]["signed_shares_by_number_of_Bge1_modes"],
                    "abs_shares_k": b[k]["bispectrum"]["abs_shares_by_number_of_Bge1_modes"],
                    "nonprincipal_only_eff": b[k]["bispectrum"]["nonprincipal_only_eff"],
                } for k in b
            },
            "claim_being_killed": "that a bispectrum decay / phase-frustration inequality (or the B_0-leakage of the 3-point convolution) yields an all-d obstruction below theta(C7)",
        },
        "status": "killed: route collapses to exact all-d identities (no independent-set information) + explicit all-d subgroup counterexample family eff=1 + Bucket-27 fixed-level kill for linear triple-correlation inequalities; corrected-benchmark values remain finite diagnostics only",
    }
    out = {
        "agent": "p3-w15",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "round": 2,
        "assignment": "T-4 all-d phase/3-point correlation route (S3 / bispectrum) on all 7^d coordinates",
        "status": "killed",
        "finite_level_only": False,
        "all_d_proof_status": (
            "No all-d obstruction proved or possible from this route. Exact all-d theorems obtained: "
            "S3=7^{2d}M identity; 1/sqrt(M)<=eff<=1; eff multiplicative and =1 on explicit F7-linear "
            "subgroup code families (d=5m, M=7^{3m}, rate 3.214096, eff=1), refuting any exponential-decay "
            "phase bound; linear/PSD triple-correlation inequalities collapse to Bucket-27 fixed-level kill. "
            "No Theta(C7) bound and no corridor movement."
        ),
        "definitions": {
            "x": "0/1 indicator of I subset Z_7^d (all 7^d coordinates)",
            "xhat": "unnormalised DFT xhat(chi)=sum_v x(v) exp(-2*pi*i chi.v/7) (numpy fftn)",
            "S3": "sum_{a+b+c=0 mod 7} xhat(a)xhat(b)xhat(c); exactly 7^{2d}M for every 0/1 indicator",
            "S3_abs": "sum_{a+b+c=0 mod 7}|xhat(a)||xhat(b)||xhat(c)| = sum_a f(a) conv(-a), f=|xhat|, conv=ifftn(fftn(f)^2)",
            "eff": "S3/S3_abs in [0,1] (phase-coherence efficiency)",
            "bispectrum": "B(a,b)=xhat(a)xhat(b)conj(xhat(a+b)); inverse/forward DFT of C(e,f)=# {v in I: v+e,v+f in I}",
            "B0": "{0,+-1,+-2}^d and B>=1 its complement",
        },
        "theorems_and_all_d_route": all_d,
        "corrected_benchmark_summary": corrected_summary,
        "corrected_benchmark_records": bench,
        "linear_subgroup_witnesses": linear,
        "prior_art_and_bucket_links": {
            "closest_buckets": [22, 27, 12, 18],
            "bucket_22": "Naive 3-point S3 efficiency closed: S3_abs outgrows S3; here additionally exact identity and subgroup eff=1 all-d family.",
            "bucket_27": "Fixed-level Terwilliger/Lasserre-k hierarchy asymptotically tight at theta(C7)^d -> linear triple-correlation inequalities cannot obstruct below theta.",
            "bucket_12": "U^2 additive energy (4-point |xhat|^4) closed; bispectrum L2 is a 3-point/4-point spectral invariant of the same family.",
            "bucket_18": "Bohr/heavy-mode diagnostics are finite record diagnostics, no all-d obstruction.",
        },
        "seconds": round(time.monotonic() - t_start, 3),
    }
    print(json.dumps(out, indent=2, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
