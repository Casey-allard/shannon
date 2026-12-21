#!/usr/bin/env python3
"""p3-w12 (Round 2, T-4): corrected scaling/regression audit d=4..7 with d=6 M=1118.

Replaces the Round-1 d=6 record M=1109 with the SYNC_01 E3 corrected benchmark
M=1118 (primary canonical file: runs/round1/pod4_witness/data/d6_stage25_1118.txt,
extracted from research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json).
Also evaluates, for sensitivity only:
  * the second distinct M=1118 set (d6_stage25_1118_cycle2.txt, from d6_cycle2_champion.json),
  * the Round-1 M=1109 record, to measure exactly which d=6 values change.

Canonical Round-2 codes:
  d=4 M=108   seed_d4_108.txt
  d=5 M=367   seed_d5_367.txt
  d=6 M=1118  d6_stage25_1118.txt (E3 corrected benchmark)
  d=7 M=3670  d7_seed_3670_chiral.json
  d=7 M=3686  seed_d7_3686.txt

Margins (same definitions/formulas as the frozen Round-1 p3-w12 audit, plus the
gate-v6 supplementary heavy-b1 mass fraction):
 1 bohr_linf             = max_{chi!=0} |xhat(chi)|/M
 2 l4np                  = sum_{chi!=0} |xhat|^4/M^4
 3 b1_surplus            = nonprincipal b=1 mass fraction - d*2*5^{d-1}/(7^d-1)
 4 spec_ent              = (log(7^d-1)-H(p))/d, p=|xhat|^2/sum_{chi'!=0}|xhat'|^2
 5 clique_balance        = (3^d M^2 - 7^d M)/(7^d M^2)
 6 sixth_moment          = sum_{chi!=0} |xhat|^6/M^6
 7 heavy_rank_frac       = rank_{F7}{chi: b(chi)=1, |xhat|/M>=0.25} / d
 8 slab3                 = max over coordinate j and cyclic 3-window of nonprincipal mass fraction
 9 size_entropy          = log(7) - log(M)/d
10 fourier_l1l2          = (sum_{chi!=0}|xhat| / sqrt(sum_{chi!=0}|xhat|^2))^{1/d}
11 mean_pair_mutual_info = mean_{i<j} I(X_i;X_j) (nats), X uniform on the code
12 ipr_per_coord         = (sum_{chi!=0} p(chi)^2)^{1/d}
13 collision             = (1/7^d) sum_chi |xhat|^4 / M^3
14 s3_eff                = S3/S3_abs, S3=7^{2d}M, S3_abs=sum_{a+b+c=0}|xhat(a)||xhat(b)||xhat(c)|
15 b0_leakage            = nonprincipal mass fraction on B_0^d \\ {0}
SUPPLEMENTARY (gate v6 P3-HEAVY-MASS):
16 heavy_b1_mass_fraction= sum_{chi: b(chi)=1, |xhat|/M>=0.25}|xhat|^2 / sum_{chi!=0}|xhat|^2

Conventions: B_0={0,+-1,+-2}^d; b(chi)=# coords outside B_0 (coords equal +-3);
natural logs; nonprincipal mass denominator sum_{chi!=0}|xhat|^2; baseline (3/7)^d
for every margin; beats_baseline is strict >; gate-v6 relative beat uses exact
Fraction comparison value > (3/7)^d * (1 + 1e-9) as in checks/verify_candidate.py v6.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
"""
from __future__ import annotations

import datetime
import hashlib
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[7]
CAMPAIGN = REPO / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
ROUND1_LIB = CAMPAIGN / "runs/round1/pod3_globald/lib"
ROUND1_OUTPUT = CAMPAIGN / "runs/round1/pod3_globald/workers_lead/p3-w12/output.json"
if str(ROUND1_LIB) not in sys.path:
    sys.path.insert(0, str(ROUND1_LIB))
import seed_io  # noqa: E402  (frozen read-only loader/audit)

DIMS = (4, 5, 6, 7)
LOCAL_ROOT = 3.0 / 7.0
HEAVY_THRESHOLD = 0.25
STRICT_MARGIN = Fraction(1, 10 ** 9)  # gate v6 relative margin
M1118_REL_CHANGE = (1118 - 1109) / 1109.0

STAGE12 = REPO / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
STAGE25 = REPO / "research/04_specialized_attacks/stage25_theta_c7/primal"
POD4_DATA = CAMPAIGN / "runs/round1/pod4_witness/data"

# Round-1 portfolio (15 margins, exact ordering from the Round-1 assignment)
MARGINS = [
    "bohr_linf",
    "l4np",
    "b1_surplus",
    "spec_ent",
    "clique_balance",
    "sixth_moment",
    "heavy_rank_frac",
    "slab3",
    "size_entropy",
    "fourier_l1l2",
    "mean_pair_mutual_info",
    "ipr_per_coord",
    "collision",
    "s3_eff",
    "b0_leakage",
]
SUPPLEMENTARY_MARGINS = ["heavy_b1_mass_fraction"]
ALL_MARGINS = MARGINS + SUPPLEMENTARY_MARGINS

CANONICAL_CODES = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt", "path": STAGE12 / "seed_d4_108.txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt", "path": STAGE12 / "seed_d5_367.txt"},
    {"name": "M1118_d6", "d": 6, "M": 1118, "kind": "txt_comment", "path": POD4_DATA / "d6_stage25_1118.txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670", "path": STAGE25 / "d7_seed_3670_chiral.json"},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt", "path": STAGE12 / "seed_d7_3686.txt"},
]
SENSITIVITY_CODES = [
    {"name": "M1109_d6_round1", "d": 6, "M": 1109, "kind": "txt",
     "path": STAGE12 / "seed_d6_1109.txt"},
    {"name": "M1118_d6_cycle2", "d": 6, "M": 1118, "kind": "txt_comment",
     "path": POD4_DATA / "d6_stage25_1118_cycle2.txt"},
]

GATE_V6_METRICS = [
    ("P3-B0-LEAK", "b0_leakage"),
    ("P3-BOHR-LINF", "bohr_linf"),
    ("P3-BOHR-RANK", "heavy_rank_frac"),
    ("P3-COLLISION", "collision"),
    ("P3-FOURIER-L1L2", "fourier_l1l2"),
    ("P3-HEAVY-MASS", "heavy_b1_mass_fraction"),
    ("P3-IPR", "ipr_per_coord"),
    ("P3-L4-ENERGY", "l4np"),
    ("P3-PHASE-KILL", "s3_eff"),
    ("P3-SIXTH-MOMENT", "sixth_moment"),
    ("P3-SIZE-ENTROPY", "size_entropy"),
    ("P3-SLAB3", "slab3"),
    ("P3-SPEC-ENTROPY", "spec_ent"),
]
# d=6 (M=1109) values reported for the 13 Pod-3 gate-v6 passers in SYNC_01.md sec. 1
SYNC01_D6_REFERENCE = {
    "P3-B0-LEAK": 0.038688817,
    "P3-BOHR-LINF": 0.6791843,
    "P3-BOHR-RANK": 1.0,
    "P3-COLLISION": 0.040406405,
    "P3-FOURIER-L1L2": 2.4546022,
    "P3-HEAVY-MASS": 0.079200444,
    "P3-IPR": 0.25838978,
    "P3-L4-ENERGY": 3.2865403,
    "P3-PHASE-KILL": 0.11071801,
    "P3-SIXTH-MOMENT": 0.4854341,
    "P3-SIZE-ENTROPY": 0.77737448,
    "P3-SLAB3": 0.47404937,
    "P3-SPEC-ENTROPY": 0.32491677,
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_code(rec: dict) -> list[tuple[int, ...]]:
    path = Path(rec["path"])
    kind = rec["kind"]
    d = int(rec["d"])
    if kind == "txt":
        pts = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {path}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
        return pts
    if kind == "txt_comment":
        pts = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                toks = s.split()
                if len(toks) != d:
                    raise ValueError(f"bad coordinate line in {path}: {line!r}")
                pts.append(tuple(int(t) % 7 for t in toks))
        return pts
    if kind == "json3670":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError(f"JSON seed header mismatch in {path}")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    raise ValueError(f"unknown kind {kind!r}")


def f7_rank(rows: list[tuple[int, ...]], d: int) -> int:
    mat = [[int(v) % 7 for v in row] for row in rows]
    rank = 0
    for col in range(d):
        piv = None
        for i in range(rank, len(mat)):
            if mat[i][col] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(mat[rank][col] % 7, -1, 7)
        mat[rank] = [(v * inv) % 7 for v in mat[rank]]
        for i in range(len(mat)):
            if i != rank and mat[i][col] % 7 != 0:
                f = mat[i][col] % 7
                mat[i] = [(a - f * b) % 7 for a, b in zip(mat[i], mat[rank])]
        rank += 1
        if rank == len(mat):
            break
    return rank


def mean_pair_mutual_info(pts: list[tuple[int, ...]], d: int) -> tuple[float, list[float]]:
    arr = np.asarray(pts, dtype=np.int64)
    M = arr.shape[0]
    per_pair: list[float] = []
    for i in range(d):
        for j in range(i + 1, d):
            codes = arr[:, i] * 7 + arr[:, j]
            joint = np.bincount(codes, minlength=49).reshape(7, 7).astype(np.float64) / M
            pi = joint.sum(axis=1)
            pj = joint.sum(axis=0)
            prod = pi[:, None] * pj[None, :]
            nz = joint > 0
            mi = float(np.sum(joint[nz] * np.log(joint[nz] / prod[nz])))
            if mi < 0.0:
                if mi < -1e-10:
                    raise RuntimeError(f"negative mutual information {mi} at pair ({i},{j})")
                mi = 0.0
            per_pair.append(mi)
    return float(np.mean(per_pair)), per_pair


def compute_record(rec: dict) -> dict:
    name = str(rec["name"])
    d = int(rec["d"])
    M_declared = int(rec["M"])
    path = Path(rec["path"])
    pts = load_code(rec)
    M = len(pts)
    if M != M_declared:
        raise RuntimeError(f"{name}: loaded M={M}, declared M={M_declared}")
    audit = seed_io.independence_audit(pts, d)
    if not audit["independent"] or audit["adjacent_pairs"] != 0:
        raise RuntimeError(f"{name}: not an independent set: {audit}")

    x = seed_io.indicator(pts, d)
    n = 7 ** d
    xh = seed_io.fourier(x)
    a = np.abs(xh)
    a2 = a * a
    zero_idx = (0,) * d
    tot2 = float(a2.sum())
    principal2 = float(a2[zero_idx])
    np2 = tot2 - principal2
    parseval_check = tot2 / (n * M)
    if abs(parseval_check - 1.0) > 1e-8:
        raise RuntimeError(f"{name}: Parseval check failed: {parseval_check}")
    if abs(principal2 - float(M) ** 2) > 1e-6 * float(M) ** 2:
        raise RuntimeError(f"{name}: principal Fourier coefficient mismatch")

    a_np = a.copy()
    a_np[zero_idx] = 0.0
    a2_np = a2.copy()
    a2_np[zero_idx] = 0.0
    r = a / M
    r_np = r.copy()
    r_np[zero_idx] = 0.0

    idx = np.indices((7,) * d, dtype=np.int8)
    b = np.zeros((7,) * d, dtype=np.int8)
    for j in range(d):
        b += ((idx[j] == 3) | (idx[j] == 4)).astype(np.int8)
    b0_mask = b == 0
    b1_mask = b == 1

    # 1 bohr_linf
    max_nonprincipal_abs = float(a_np.max())
    bohr_linf = max_nonprincipal_abs / M

    # 2 l4np ; 6 sixth_moment
    l4np = float(np.sum(r_np ** 4))
    sixth_moment = float(np.sum(r_np ** 6))
    l4_all_over_M4 = float(np.sum(r ** 4))

    # 3 b1_surplus
    mass_b1 = float(a2[b1_mask].sum())
    b1_mass_fraction_nonprincipal = mass_b1 / np2
    b1_uniform_share = (d * 2 * (5 ** (d - 1))) / (7 ** d - 1)
    b1_surplus = b1_mass_fraction_nonprincipal - b1_uniform_share

    # 4 spec_ent (natural logs)
    p = a2_np / np2
    pos = a2_np > 0
    entropy = math.log(np2) - float(np.sum(a2_np[pos] * np.log(a2_np[pos]))) / np2
    spec_ent = (math.log(n - 1) - entropy) / d

    # 5 clique_balance
    clique_balance = float((3 ** d * M * M - n * M) / (n * M * M))

    # 7 heavy_rank_frac ; supplementary heavy_b1_mass_fraction
    heavy_mask = b1_mask & (a >= HEAVY_THRESHOLD * M)
    heavy_rows = [tuple(int(c) for c in row) for row in np.argwhere(heavy_mask)]
    heavy_rank = f7_rank(heavy_rows, d)
    heavy_rank_frac = heavy_rank / d
    heavy_mass_fraction = float(a2[heavy_mask].sum()) / np2

    # 8 slab3
    slab3 = -1.0
    slab3_j = -1
    slab3_start = -1
    per_coord_max = []
    for j in range(d):
        marg = np.bincount(idx[j].ravel(), weights=a2.ravel(), minlength=7)
        best_j = -1.0
        for start in range(7):
            window = [(start + t) % 7 for t in range(3)]
            numer = float(sum(marg[q] for q in window))
            if 0 in window:
                numer -= principal2
            frac = numer / np2
            if frac > best_j:
                best_j = frac
            if frac > slab3:
                slab3 = frac
                slab3_j = j
                slab3_start = start
        per_coord_max.append(float(best_j))

    # 9 size_entropy
    size_entropy = math.log(7.0) - math.log(M) / d

    # 10 fourier_l1l2
    l1_np = float(a_np.sum())
    fourier_l1l2 = (l1_np / math.sqrt(np2)) ** (1.0 / d)

    # 11 mean_pair_mutual_info
    mean_mi, per_pair_mi = mean_pair_mutual_info(pts, d)

    # 12 ipr_per_coord
    ipr = float(np.sum(p * p))
    ipr_per_coord = ipr ** (1.0 / d)

    # 13 collision
    sum_a4_all = float(np.sum(a2 * a2))
    collision = sum_a4_all / (n * (M ** 3))

    # 14 s3_eff
    F = np.fft.fftn(a)
    conv1 = np.fft.ifftn(F * F).real
    conv2 = np.fft.ifftn(np.fft.fftn(conv1) * F).real
    s3_abs_conv = float(conv2[zero_idx])
    s3_abs_fft = float(np.fft.ifftn(F * F * F)[zero_idx].real)
    s3_abs_rel_diff = abs(s3_abs_conv - s3_abs_fft) / abs(s3_abs_conv)
    S3 = float((7 ** (2 * d)) * M)
    s3_eff = S3 / s3_abs_conv
    Fh = np.fft.fftn(xh)
    complex_s3 = np.fft.ifftn(Fh * Fh * Fh)[zero_idx]
    s3_identity_rel_err = float(abs(complex_s3 - S3) / S3)

    # 15 b0_leakage
    mass_b0_nonprincipal = float(a2[b0_mask].sum()) - principal2
    b0_leakage = mass_b0_nonprincipal / np2

    margins = {
        "bohr_linf": float(bohr_linf),
        "l4np": float(l4np),
        "b1_surplus": float(b1_surplus),
        "spec_ent": float(spec_ent),
        "clique_balance": float(clique_balance),
        "sixth_moment": float(sixth_moment),
        "heavy_rank_frac": float(heavy_rank_frac),
        "slab3": float(slab3),
        "size_entropy": float(size_entropy),
        "fourier_l1l2": float(fourier_l1l2),
        "mean_pair_mutual_info": float(mean_mi),
        "ipr_per_coord": float(ipr_per_coord),
        "collision": float(collision),
        "s3_eff": float(s3_eff),
        "b0_leakage": float(b0_leakage),
        "heavy_b1_mass_fraction": float(heavy_mass_fraction),
    }
    diagnostics = {
        "n": int(n),
        "M": int(M),
        "sha256": sha256_file(path),
        "independent": bool(audit["independent"]),
        "adjacent_pairs": int(audit["adjacent_pairs"]),
        "parseval_check_tot2_over_nM": float(parseval_check),
        "principal_mass_fraction": float(principal2 / tot2),
        "nonprincipal_mass_fraction": float(np2 / tot2),
        "sum_nonprincipal_abs_xhat": l1_np,
        "max_nonprincipal_abs_xhat": max_nonprincipal_abs,
        "max_nonprincipal_abs_xhat_over_M": float(bohr_linf),
        "l4_all_over_M4": l4_all_over_M4,
        "l4np_plus_principal_unit": float(l4np + 1.0),
        "b1_count_structural": int(d * 2 * (5 ** (d - 1))),
        "b1_mass_fraction_nonprincipal": float(b1_mass_fraction_nonprincipal),
        "b1_uniform_share_d2_5d1_over_7d1": float(b1_uniform_share),
        "heavy_threshold": float(HEAVY_THRESHOLD),
        "heavy_b1_count": int(len(heavy_rows)),
        "heavy_b1_f7_rank": int(heavy_rank),
        "heavy_b1_mass_fraction": float(heavy_mass_fraction),
        "slab3_argmax_coord_j": int(slab3_j),
        "slab3_argmax_window_start": int(slab3_start),
        "slab3_argmax_window_residues": [(slab3_start + t) % 7 for t in range(3)],
        "slab3_max_per_coord": per_coord_max,
        "entropy_nats": float(entropy),
        "entropy_max_log_n_minus_1": float(math.log(n - 1)),
        "ipr_nonprincipal": ipr,
        "sum_all_a4_over_nM3": float(collision),
        "S3": S3,
        "S3_abs_conv": s3_abs_conv,
        "S3_abs_fft_cube": s3_abs_fft,
        "S3_abs_fft_vs_conv_rel_diff": float(s3_abs_rel_diff),
        "S3_complex_trilinear": [float(complex_s3.real), float(complex_s3.imag)],
        "S3_complex_identity_rel_err": float(s3_identity_rel_err),
        "per_pair_mutual_info": [float(v) for v in per_pair_mi],
    }
    return {"name": name, "d": d, "M": M, "input_path": str(path.relative_to(REPO)),
            "sha256": diagnostics["sha256"], "margins": margins, "diagnostics": diagnostics}


def baseline_exact(d: int) -> Fraction:
    return Fraction(3, 7) ** d


def v6_relative_beat(value: float, d: int) -> bool:
    """Exact gate-v6 species-1 relative-margin test: value > (3/7)^d * (1 + 1e-9)."""
    if not math.isfinite(value):
        return False
    return Fraction(str(float(value))) > baseline_exact(d) * (1 + STRICT_MARGIN)


def fit_log_linear(values: dict[int, float]) -> dict:
    if any(values[d] <= 0.0 for d in DIMS):
        return {
            "defined": False,
            "reason": "nonpositive value at one or more d in 4..7; log-linear fit not defined",
            "log_value_slope_per_dim": None,
            "log_value_intercept": None,
            "fit_rate": None,
            "fit_rate_over_local_root": None,
            "fit_rate_gt_3_7": False,
            "note": "ordinary least-squares fit on four finite-level points d=4..7; diagnostic only",
        }
    xs = [float(d) for d in DIMS]
    ys = [math.log(values[d]) for d in DIMS]
    xbar = sum(xs) / len(xs)
    ybar = sum(ys) / len(ys)
    sxx = sum((x - xbar) ** 2 for x in xs)
    sxy = sum((x - xbar) * (y - ybar) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = ybar - slope * xbar
    fit_rate = math.exp(slope)
    return {
        "defined": True,
        "log_value_slope_per_dim": float(slope),
        "log_value_intercept": float(intercept),
        "fit_rate": float(fit_rate),
        "fit_rate_over_local_root": float(fit_rate / LOCAL_ROOT),
        "fit_rate_gt_3_7": bool(fit_rate > LOCAL_ROOT),
        "note": "ordinary least-squares fit on four finite-level points d=4..7; diagnostic only",
    }


def build_scaling_table(canonical: dict[str, dict], margins_list: list[str]) -> tuple[list[dict], dict]:
    rows = []
    fits = {}
    for margin in margins_list:
        values_by_d: dict[int, float] = {}
        min_code_by_d: dict[int, str] = {}
        for d in DIMS:
            names = [rec["name"] for rec in CANONICAL_CODES if int(rec["d"]) == d]
            vals = {nm: canonical[nm]["margins"][margin] for nm in names}
            min_code = min(names, key=lambda nm: (vals[nm], names.index(nm)))
            value = vals[min_code]
            values_by_d[d] = value
            min_code_by_d[d] = min_code
            baseline = float(baseline_exact(d))
            ratio = value / baseline
            beats = bool(value > baseline)
            v6beat = bool(v6_relative_beat(value, d))
            if value > 0.0:
                root_d = value ** (1.0 / d)
                root_over_local = root_d / LOCAL_ROOT
                consistent_gt = bool(root_d > LOCAL_ROOT)
                rate_class = ">3/7" if consistent_gt else "<=3/7"
            else:
                root_d = None
                root_over_local = None
                consistent_gt = False
                rate_class = "<=3/7"
            rows.append({
                "margin": margin,
                "d": d,
                "value_min": float(value),
                "min_code": min_code,
                "value_positive": bool(value > 0.0),
                "baseline": float(baseline),
                "baseline_exact": str(baseline_exact(d)),
                "ratio_value_over_baseline": float(ratio),
                "beats_baseline": beats,
                "v6_relative_margin_beat": v6beat,
                "root_d": None if root_d is None else float(root_d),
                "root_over_local_root": None if root_over_local is None else float(root_over_local),
                "rate_class": rate_class,
                "consistent_with_rate_gt_3_7": consistent_gt,
                "values_by_code": {nm: float(v) for nm, v in vals.items()},
            })
        fit = fit_log_linear(values_by_d)
        fit["min_code_by_d"] = {f"d{d}": min_code_by_d[d] for d in DIMS}
        fits[margin] = fit
    return rows, fits


def main() -> int:
    t0 = time.monotonic()
    canonical: dict[str, dict] = {}
    sensitivity: dict[str, dict] = {}
    input_records = []
    for rec in CANONICAL_CODES + SENSITIVITY_CODES:
        row = compute_record(rec)
        row["role"] = "canonical" if rec in CANONICAL_CODES else "sensitivity"
        if rec in CANONICAL_CODES:
            canonical[rec["name"]] = row
        else:
            sensitivity[rec["name"]] = row
        input_records.append({
            "name": rec["name"], "role": row["role"], "d": int(rec["d"]),
            "M_declared": int(rec["M"]), "M_loaded": row["M"],
            "input_path": row["input_path"], "sha256": row["sha256"],
            "independent": row["diagnostics"]["independent"],
            "adjacent_pairs": row["diagnostics"]["adjacent_pairs"],
        })
        print(f"[p3-w12 r2] loaded {rec['name']} (d={rec['d']}, M={row['M']}) in {time.monotonic()-t0:.2f}s", file=sys.stderr)

    # E3 identity checks on the two distinct M=1118 sets
    set_primary = set(tuple(v) for v in load_code(CANONICAL_CODES[2]))
    set_cycle2 = set(tuple(v) for v in load_code(SENSITIVITY_CODES[1]))
    e3_pair_check = {
        "primary_path": str(Path(CANONICAL_CODES[2]["path"]).relative_to(REPO)),
        "cycle2_path": str(Path(SENSITIVITY_CODES[1]["path"]).relative_to(REPO)),
        "size_primary": len(set_primary),
        "size_cycle2": len(set_cycle2),
        "distinct_sets": bool(set_primary != set_cycle2),
        "intersection": len(set_primary & set_cycle2),
        "union": len(set_primary | set_cycle2),
        "expected_E3": {"intersection": 718, "union": 1518},
        "matches_E3_intersection_718_union_1518": bool(len(set_primary & set_cycle2) == 718 and len(set_primary | set_cycle2) == 1518),
    }
    # provenance checks against the champion JSONs
    prov = {}
    for key, jname, s in (("primary", "d6_chiral_1118_champion.json", set_primary),
                          ("cycle2", "d6_cycle2_champion.json", set_cycle2)):
        with open(STAGE25 / jname, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        jset = set(tuple(int(q) % 7 for q in v) for v in obj["vertices"])
        prov[key] = {"json": str((STAGE25 / jname).relative_to(REPO)), "json_sha256": sha256_file(STAGE25 / jname),
                     "vertices_equal": bool(jset == s), "json_size": int(obj["size"])}
    e3_pair_check["provenance"] = prov

    scaling_table, rate_fits = build_scaling_table(canonical, MARGINS)
    supp_scaling_table, supp_rate_fits = build_scaling_table(canonical, SUPPLEMENTARY_MARGINS)

    # --- d=6 old (M=1109) vs new canonical (M=1118) comparison ---
    old = sensitivity["M1109_d6_round1"]
    new = canonical["M1118_d6"]
    var = sensitivity["M1118_d6_cycle2"]
    base6 = float(baseline_exact(6))
    d6_comparison: dict[str, dict] = {}
    for margin in ALL_MARGINS:
        v_old = old["margins"][margin]
        v_new = new["margins"][margin]
        v_var = var["margins"][margin]
        abs_delta = v_new - v_old
        rel_delta = abs_delta / v_old if v_old != 0.0 else None
        elasticity = None
        if v_old > 0.0 and v_new > 0.0:
            elasticity = (math.log(v_new) - math.log(v_old)) / math.log(1118.0 / 1109.0)
        row = {
            "value_d6_M1109_round1": float(v_old),
            "value_d6_M1118_canonical": float(v_new),
            "value_d6_M1118_cycle2": float(v_var),
            "abs_delta_M1118_minus_M1109": float(abs_delta),
            "rel_delta_M1118_minus_M1109": None if rel_delta is None else float(rel_delta),
            "loglog_elasticity_to_M_at_d6": None if elasticity is None else float(elasticity),
            "cycle2_minus_primary_abs": float(v_var - v_new),
            "cycle2_minus_primary_rel": None if v_new == 0.0 else float((v_var - v_new) / abs(v_new)),
            "baseline_d6": float(base6),
            "ratio_M1109": float(v_old / base6),
            "ratio_M1118": float(v_new / base6),
            "beats_baseline_M1109": bool(v_old > base6),
            "beats_baseline_M1118": bool(v_new > base6),
            "beat_flip_d6": bool((v_old > base6) != (v_new > base6)),
            "v6_relative_beat_M1109": bool(v6_relative_beat(v_old, 6)),
            "v6_relative_beat_M1118": bool(v6_relative_beat(v_new, 6)),
            "v6_flip_d6": bool(v6_relative_beat(v_old, 6) != v6_relative_beat(v_new, 6)),
            "root_d6_M1109": None if v_old <= 0.0 else float(v_old ** (1.0 / 6.0)),
            "root_d6_M1118": None if v_new <= 0.0 else float(v_new ** (1.0 / 6.0)),
            "min_code_d6_M1118": "M1118_d6",
        }
        d6_comparison[margin] = row

    old_vals = {m: old["margins"][m] for m in MARGINS}
    new_vals = {m: new["margins"][m] for m in MARGINS}
    var_vals = {m: var["margins"][m] for m in MARGINS}
    # all-567 beat sets
    def all567_beats(d6_vals: dict[str, float]) -> list[str]:
        out = []
        for m in MARGINS:
            v = {4: canonical["M108_d4"]["margins"][m], 5: canonical["M367_d5"]["margins"][m],
                 6: d6_vals[m], 7: min(canonical["M3670_d7"]["margins"][m], canonical["M3686_d7"]["margins"][m])}
            if all(v[d] > float(baseline_exact(d)) for d in (5, 6, 7)):
                out.append(m)
        return out
    beats_all_old = all567_beats(old_vals)
    beats_all_new = all567_beats(new_vals)
    beats_all_var = all567_beats(var_vals)
    d6_beat_flips = [m for m in ALL_MARGINS if d6_comparison[m]["beat_flip_d6"]]
    d6_v6_flips = [m for m in ALL_MARGINS if d6_comparison[m]["v6_flip_d6"]]
    changed_gt_1e_6_rel = [m for m in ALL_MARGINS if (d6_comparison[m]["rel_delta_M1118_minus_M1109"] is not None
                                                      and abs(d6_comparison[m]["rel_delta_M1118_minus_M1109"]) > 1e-6)]
    changed_order = sorted(
        [(m, d6_comparison[m]["rel_delta_M1118_minus_M1109"]) for m in ALL_MARGINS
         if d6_comparison[m]["rel_delta_M1118_minus_M1109"] is not None],
        key=lambda t: abs(t[1]), reverse=True)

    # Round-1 reproduction check on d=4,5,7 and old d=6 (M=1109)
    round1_check = {"round1_output_path": str(ROUND1_OUTPUT.relative_to(REPO)), "available": False}
    if ROUND1_OUTPUT.is_file():
        with open(ROUND1_OUTPUT, "r", encoding="utf-8") as fh:
            r1 = json.load(fh)
        per = r1.get("per_code", {})
        old_map = {"M108_d4": "M108_d4", "M367_d5": "M367_d5", "M1109_d6": "M1109_d6_round1",
                   "M3670_d7": "M3670_d7", "M3686_d7": "M3686_d7"}
        max_rel = 0.0
        worst = None
        missing = []
        for r1name, r2name in old_map.items():
            if r1name not in per:
                missing.append(r1name)
                continue
            r2 = canonical.get(r2name) or sensitivity.get(r2name)
            for m in MARGINS:
                v1 = per[r1name]["margins"][m]
                v2 = r2["margins"][m]
                denom = max(1e-300, abs(v1))
                rel = abs(v2 - v1) / denom if v1 != 0 else abs(v2 - v1)
                if rel > max_rel:
                    max_rel = rel
                    worst = {"code": r1name, "margin": m, "round1": v1, "round2": v2, "rel": rel}
        # heavy mass cannot be compared to round1 (not computed there)
        round1_check = {
            "round1_output_path": str(ROUND1_OUTPUT.relative_to(REPO)),
            "available": True,
            "codes_compared": ["M108_d4", "M367_d5", "M1109_d6", "M3670_d7", "M3686_d7"],
            "margins_compared": MARGINS,
            "missing": missing,
            "max_relative_difference": float(max_rel),
            "worst": worst,
            "reproduced_within_1e-12": bool(max_rel < 1e-12),
        }

    # --- scaling-artifact audit ---
    artifact: dict[str, dict] = {}
    for m in ALL_MARGINS:
        vals = {d: next(r["value_min"] for r in scaling_table + supp_scaling_table if r["margin"] == m and r["d"] == d) for d in DIMS}
        roots = {d: (None if vals[d] <= 0 else vals[d] ** (1.0 / d)) for d in DIMS}
        ratios = {d: vals[d] / float(baseline_exact(d)) for d in DIMS}
        fit = (rate_fits.get(m) or supp_rate_fits.get(m))
        positive_roots = [roots[d] for d in DIMS if roots[d] is not None]
        gt_count = sum(1 for r in positive_roots if r > LOCAL_ROOT)
        if m == "heavy_rank_frac":
            kind = "saturated_constant_1"
        elif m == "clique_balance":
            kind = "exact_(3/7)^d_minus_1_over_M_never_beats"
        elif m == "b1_surplus":
            kind = "positive_d4_d5_d6_negative_d7_undefined_fit"
        elif m == "mean_pair_mutual_info":
            kind = "small_nonmonotone_pair_mutual_information"
        elif all(vals[d] > 0 for d in DIMS) and max(vals.values()) / min(vals.values()) < 1.15:
            kind = "O(1)_bounded_floor_free"
        elif fit["defined"] and fit["fit_rate"] >= 1.0:
            kind = "ols_fit_rate_ge_1_nondecaying_or_growing"
        elif fit["defined"] and fit["fit_rate"] > LOCAL_ROOT:
            kind = "ols_fit_rate_in_(3/7,1)_slower_than_baseline"
        elif fit["defined"]:
            kind = "ols_fit_rate_le_3/7"
        else:
            kind = "nonpositive_or_undefined_fit"
        artifact[m] = {
            "values": {f"d{d}": float(vals[d]) for d in DIMS},
            "roots": {f"d{d}": (None if roots[d] is None else float(roots[d])) for d in DIMS},
            "ratio_to_baseline": {f"d{d}": float(ratios[d]) for d in DIMS},
            "ratio_growth_d4_to_d7": float(ratios[7] / ratios[4]) if ratios[4] != 0 else None,
            "roots_gt_3_7_count": int(gt_count),
            "roots_gt_3_7_all_d4_d7": bool(gt_count == 4),
            "ols_fit_rate": fit["fit_rate"],
            "ols_fit_gt_3_7": bool(fit["fit_rate_gt_3_7"]),
            "scaling_kind_heuristic": kind,
            "d6_elasticity_to_M": d6_comparison[m]["loglog_elasticity_to_M_at_d6"],
            "d6_rel_change_M1109_to_M1118": d6_comparison[m]["rel_delta_M1118_minus_M1109"],
        }

    # --- gate-v6 metric check (13 Pod-3 gate-only candidates in SYNC_01) ---
    gate_v6_check = []
    for cand, key in GATE_V6_METRICS:
        vals = {
            "d4": canonical["M108_d4"]["margins"][key],
            "d5": canonical["M367_d5"]["margins"][key],
            "d6_M1109_round1": old["margins"][key],
            "d6_M1118": new["margins"][key],
            "d6_M1118_cycle2": var["margins"][key],
            "d7_min": min(canonical["M3670_d7"]["margins"][key], canonical["M3686_d7"]["margins"][key]),
        }
        key_dim = {"d4": 4, "d5": 5, "d6_M1109_round1": 6, "d6_M1118": 6, "d7_min": 7}
        beats = {k: bool(vals[k] > float(baseline_exact(key_dim[k]))) for k in key_dim}
        v6 = {k: bool(v6_relative_beat(vals[k], key_dim[k])) for k in key_dim}
        gate_v6_check.append({
            "candidate_id_round1": cand, "margin_key": key,
            "values": {k: float(v) for k, v in vals.items()},
            "sync01_reported_d6_M1109": SYNC01_D6_REFERENCE[cand],
            "abs_diff_vs_sync01_d6_M1109": float(abs(vals["d6_M1109_round1"] - SYNC01_D6_REFERENCE[cand])),
            "beats_baseline": beats,
            "v6_relative_beat": v6,
            "all_d5_d6_d7_v6_beat_old": bool(v6["d5"] and v6["d6_M1109_round1"] and v6["d7_min"]),
            "all_d5_d6_d7_v6_beat_new": bool(v6["d5"] and v6["d6_M1118"] and v6["d7_min"]),
            "d6_beat_flip": bool(beats["d6_M1109_round1"] != beats["d6_M1118"]),
        })

    beats_all = [m for m in MARGINS if all(
        next(r for r in scaling_table if r["margin"] == m and r["d"] == d)["beats_baseline"] for d in (5, 6, 7))]
    does_not = [m for m in MARGINS if m not in beats_all]
    summary = {
        "margins_total": len(MARGINS),
        "supplementary_margins": SUPPLEMENTARY_MARGINS,
        "strictly_beat_baseline_at_d5_d6_d7": beats_all,
        "do_not_strictly_beat_at_all_of_d5_d6_d7": does_not,
        "per_dim_beats": {f"d{d}": [m for m in MARGINS if next(
            r for r in scaling_table if r["margin"] == m and r["d"] == d)["beats_baseline"]] for d in DIMS},
        "per_dim_nonbeats": {f"d{d}": [m for m in MARGINS if not next(
            r for r in scaling_table if r["margin"] == m and r["d"] == d)["beats_baseline"]] for d in DIMS},
        "fit_rate_gt_3_7": [m for m in MARGINS if rate_fits[m]["fit_rate_gt_3_7"]],
        "fit_rate_undefined_or_le_3_7": [m for m in MARGINS if not rate_fits[m]["fit_rate_gt_3_7"]],
        "d6_beat_flips_1109_to_1118": d6_beat_flips,
        "d6_v6_relative_margin_flips_1109_to_1118": d6_v6_flips,
        "strict_beat_all567_set_changed": bool(beats_all_old != beats_all_new),
        "strict_beat_all567_old_M1109": beats_all_old,
        "strict_beat_all567_new_M1118": beats_all_new,
        "strict_beat_all567_new_M1118_cycle2": beats_all_var,
    }

    out = {
        "agent": "p3-w12",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "subteam": "scaling_analysis",
        "status": "numerical",
        "finite_level_only": True,
        "theta_bound_claimed": False,
        "is_candidate": False,
        "gate_passed": False,
        "generated_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "runtime_seconds": None,
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "CUDA_VISIBLE_DEVICES": "",
            "log_base": "natural",
            "baseline": "(3/7)^d",
            "gate_v6_relative_margin": str(STRICT_MARGIN),
            "heavy_b1_threshold": HEAVY_THRESHOLD,
            "B_0": "{0, +-1, +-2}^d (outside coordinate iff +-3)",
            "dims": list(DIMS),
            "canonical_codes": [rec["name"] for rec in CANONICAL_CODES],
            "sensitivity_codes": [rec["name"] for rec in SENSITIVITY_CODES],
        },
        "inputs": input_records,
        "e3_pair_check": e3_pair_check,
        "definitions": {
            "bohr_linf": "max_{chi!=0} |xhat(chi)|/M",
            "l4np": "sum_{chi!=0} |xhat|^4 / M^4",
            "b1_surplus": "nonprincipal b=1 mass fraction - d*2*5^{d-1}/(7^d-1)",
            "spec_ent": "(log(7^d-1)-H(p))/d, p=|xhat|^2/sum_{chi'!=0}|xhat'|^2, natural logs",
            "clique_balance": "(3^d M^2-7^d M)/(7^d M^2)",
            "sixth_moment": "sum_{chi!=0} |xhat|^6/M^6",
            "heavy_rank_frac": "F7 rank of {chi: b(chi)=1, |xhat|/M>=0.25} divided by d (alias heavy_rank)",
            "slab3": "max over coord j and cyclic 3-window of nonprincipal mass fraction in chi_j",
            "size_entropy": "log(7)-log(M)/d (natural logs)",
            "fourier_l1l2": "(sum_{chi!=0}|xhat|/sqrt(sum_{chi!=0}|xhat|^2))^{1/d}",
            "mean_pair_mutual_info": "mean_{i<j} I(X_i;X_j) in nats, X uniform on code",
            "ipr_per_coord": "(sum_{chi!=0} p(chi)^2)^{1/d}",
            "collision": "(1/7^d)*sum_chi |xhat|^4/M^3",
            "s3_eff": "S3/S3_abs, S3=7^{2d}M, S3_abs=sum_{a+b+c=0}|xhat(a)||xhat(b)||xhat(c)| via cyclic convolution",
            "b0_leakage": "nonprincipal mass fraction on B_0^d \\ {0}",
            "heavy_b1_mass_fraction": "SUPPLEMENTARY gate-v6 P3-HEAVY-MASS: sum_{b(chi)=1, |xhat|/M>=0.25}|xhat|^2 / sum_{chi!=0}|xhat|^2",
        },
        "per_code_canonical": canonical,
        "per_code_sensitivity": sensitivity,
        "scaling_table": scaling_table,
        "supplementary_scaling_table": supp_scaling_table,
        "rate_fits": rate_fits,
        "supplementary_rate_fits": supp_rate_fits,
        "d6_comparison": {
            "old_code": "M1109_d6_round1",
            "new_canonical_code": "M1118_d6",
            "variant_code": "M1118_d6_cycle2",
            "M_relative_change_1118_vs_1109": float(M1118_REL_CHANGE),
            "M_root_d6_1109": float(1109 ** (1.0 / 6.0)),
            "M_root_d6_1118": float(1118 ** (1.0 / 6.0)),
            "M_root_relative_change": float((1118 ** (1.0 / 6.0) - 1109 ** (1.0 / 6.0)) / (1109 ** (1.0 / 6.0))),
            "per_margin": d6_comparison,
            "margins_with_rel_change_gt_1e-6": changed_gt_1e_6_rel,
            "margins_ranked_by_abs_rel_change": [{"margin": m, "rel_delta": rd} for m, rd in changed_order],
            "d6_beat_flips": d6_beat_flips,
            "d6_v6_relative_margin_flips": d6_v6_flips,
            "strict_beat_all567_old_M1109": beats_all_old,
            "strict_beat_all567_new_M1118": beats_all_new,
            "strict_beat_all567_new_M1118_cycle2": beats_all_var,
            "strict_beat_all567_set_changed": bool(beats_all_old != beats_all_new),
            "strict_beat_all567_cycle2_set_changed": bool(beats_all_old != beats_all_var),
        },
        "d6_variant_sensitivity": {
            "primary_sha256": canonical["M1118_d6"]["sha256"],
            "cycle2_sha256": var["sha256"],
            "e3_pair_check": e3_pair_check,
            "per_margin_relative_difference_cycle2_vs_primary": {
                m: d6_comparison[m]["cycle2_minus_primary_rel"] for m in ALL_MARGINS},
            "beat_flips_cycle2_vs_primary": [m for m in ALL_MARGINS
                                             if (var["margins"][m] > base6) != (new["margins"][m] > base6)],
        },
        "round1_reproduction_check": round1_check,
        "gate_v6_margin_check": gate_v6_check,
        "scaling_artifact_audit": {
            "per_margin": artifact,
            "summary": {
                "margins_whose_root_exceeds_3_7_at_all_d4_d7": [m for m in ALL_MARGINS if artifact[m]["roots_gt_3_7_all_d4_d7"]],
                "margins_with_ols_fit_rate_gt_3_7": [m for m in ALL_MARGINS if artifact[m]["ols_fit_gt_3_7"]],
                "scaling_kind_counts": {
                    k: [m for m in ALL_MARGINS if artifact[m]["scaling_kind_heuristic"] == k]
                    for k in sorted(set(artifact[m]["scaling_kind_heuristic"] for m in ALL_MARGINS))
                },
                "resizing_note": "The M=1109 -> M=1118 change is +0.8115% in size (M^(1/6): 3.217278 -> 3.221615, +0.1348%). Round-1 beat statuses at d=4,5,7 are unchanged (same codes); only d=6 values are recomputed. Any strict beat of the exponentially decaying baseline (3/7)^d by an O(1), growing, saturated, or subexponentially decaying quantity is a scaling artifact, not an all-d obstruction; no margin here yields a Theta(C7) bound.",
            },
        },
        "summary": summary,
    }
    out["runtime_seconds"] = round(time.monotonic() - t0, 6)
    print(json.dumps(out, indent=2, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
