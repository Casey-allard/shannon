#!/usr/bin/env python3
"""p3-w21 Round-2 T-4: corrected-benchmark scaling/rate audit (d=4..7).

Canonical corrected codes (SYNC_01 E3: d=6 is M=1118, not M=1109):
  d4 M=108, d5 M=367, d6 two distinct M=1118 sets (chiral primary + cycle2),
  d7 M=3670 (JSON) and M=3686.
For every code all 12 required T-4 margins are recomputed from scratch over all
7^d coordinates:
  bohr_linf, l4_nonprincipal, spec_entropy_deficit, sixth_moment, heavy_rank,
  slab3, size_entropy, fourier_l1l2, ipr, collision, s3_eff, b0_leakage.
`ipr` is the Round-1 P3-IPR per-coordinate margin (raw non-principal IPR)^(1/d);
raw IPR is retained as `ipr_raw` auxiliary.  We also retain two supplementary
Round-1 diagnostics (heavy_b1_mass_fraction, b1_surplus).

For each margin we report per-dimension values (min over corrected canonical
codes at d), baseline (3/7)^d, ratio, per-coordinate root value^(1/d), and OLS
log-linear rate fit exp(slope of log(value) vs d).  We also derive elementary
universal lower bounds for each margin to separate baseline beats that are
automatic (normalization/Parseval/pigeonhole) from non-automatic excess.

Finite-level numerical diagnostics only; no Theta(C7) bound is claimed.
Prints one JSON object on stdout and writes scaling_table.json next to itself.
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def find_repo_root() -> Path:
    for anc in (HERE, *HERE.parents):
        probe = anc / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
        if probe.is_file():
            return anc
    raise RuntimeError("cannot locate repo root")


ROOT = find_repo_root()
CAMPAIGN = ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
T4 = CAMPAIGN / "runs/round2/t4_globald"
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

CODES = [
    ("M108_d4", 4, 108, ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt", "d4_canonical"),
    ("M367_d5", 5, 367, ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt", "d5_canonical"),
    ("M1118_d6_chiral", 6, 1118, CAMPAIGN / "runs/round1/pod4_witness/data/d6_stage25_1118.txt", "d6_canonical_primary"),
    ("M1118_d6_cycle2", 6, 1118, CAMPAIGN / "runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt", "d6_canonical_second_distinct_1118"),
    ("M3670_d7", 7, 3670, ROOT / "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json", "d7_canonical"),
    ("M3686_d7", 7, 3686, ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt", "d7_canonical"),
]

REQUIRED_METRICS = [
    "bohr_linf",
    "l4_nonprincipal",
    "spec_entropy_deficit",
    "sixth_moment",
    "heavy_rank",
    "slab3",
    "size_entropy",
    "fourier_l1l2",
    "ipr",
    "collision",
    "s3_eff",
    "b0_leakage",
]
NEW_T4_METRICS = [
    "entropy_clique_slack_per_coordinate",
    "shearer_bregman_tc_per_coord",
]
EXTRA_METRICS = ["heavy_b1_mass_fraction", "b1_surplus", "ipr_raw"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_code(name: str, d: int, M: int, path: Path):
    pts = []
    if path.suffix == ".json":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or int(obj["size"]) != M or len(obj["vertices"]) != M:
            raise ValueError(f"{name}: JSON header mismatch")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
        comments = 0
    else:
        comments = 0
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if not s:
                    continue
                if s.startswith("#"):
                    comments += 1
                    continue
                toks = s.split()
                if len(toks) != d:
                    raise ValueError(f"{name}: bad coordinate width")
                pts.append(tuple(int(t) % 7 for t in toks))
    if len(pts) != M or len(set(pts)) != M:
        raise ValueError(f"{name}: expected {M} distinct points, got {len(set(pts))}")
    return pts, comments


def f7_rank(rows, d: int) -> int:
    mat = [list(r) for r in rows]
    rank = 0
    col = 0
    while mat and col < d:
        piv = None
        for i in range(rank, len(mat)):
            if mat[i][col] % 7 != 0:
                piv = i
                break
        if piv is None:
            col += 1
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(int(mat[rank][col]) % 7, -1, 7)
        mat[rank] = [(v * inv) % 7 for v in mat[rank]]
        for i in range(len(mat)):
            if i != rank and mat[i][col] % 7 != 0:
                f = int(mat[i][col]) % 7
                mat[i] = [(mat[i][j] - f * mat[rank][j]) % 7 for j in range(d)]
        rank += 1
        col += 1
    return rank


def analyze_code(name: str, d: int, M: int, path: Path, role: str) -> dict:
    t0 = time.monotonic()
    pts, comments = load_code(name, d, M, path)
    n = 7 ** d
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a = np.abs(xh)
    a2 = a * a
    total = float(a2.sum())
    parseval_rel = abs(total - n * M) / (n * M)
    if parseval_rel > 1e-9:
        raise ValueError(f"{name}: Parseval failure {parseval_rel}")

    zero = np.zeros((7,) * d, dtype=bool)
    zero[(0,) * d] = True
    a2np = a2.copy()
    a2np[zero] = 0.0
    S2 = float(a2np.sum())
    prob = a2np / S2

    # coordinate shells: out = coordinate in {3,4} = +-3; b(chi)=#out
    outcnt = np.zeros((7,) * d, dtype=np.int16)
    grids = np.indices((7,) * d)
    for j in range(d):
        grid_j = grids[j]
        outcnt += ((grid_j == 3) | (grid_j == 4)).astype(np.int16)
    b1 = outcnt == 1
    b0 = outcnt == 0

    # 1 bohr_linf
    bohr_linf = float(a[~zero].max()) / M
    # 2 nonprincipal L4
    l4_float = float(np.sum(a2np * a2np)) / (M ** 4)
    # 3 spectral entropy deficit per coordinate (natural logs)
    ppos = prob[prob > 0]
    H = float(-np.sum(ppos * np.log(ppos)))
    spec_entropy_deficit = (math.log(n - 1) - H) / d
    # 4 sixth moment (nonprincipal)
    sixth_moment = float(np.sum(a2np ** 3)) / (M ** 6)
    # 5 heavy b=1 F7 rank fraction
    heavy_mask = b1 & (a / M >= 0.25)
    heavy_rows = np.argwhere(heavy_mask)
    heavy_count = int(len(heavy_rows))
    heavy_rank_count = f7_rank([tuple(int(v) for v in r) for r in heavy_rows], d)
    heavy_rank = heavy_rank_count / d
    # 6 single-coordinate cyclic 3-window slab max
    slab3 = 0.0
    slab3_arg = None
    for j in range(d):
        ax = tuple(k for k in range(d) if k != j)
        marg = a2np.sum(axis=ax)
        for c in range(7):
            val = float(marg[c] + marg[(c + 1) % 7] + marg[(c + 2) % 7]) / S2
            if val > slab3:
                slab3 = val
                slab3_arg = [j, c]
    # 7 size entropy
    size_entropy = math.log(7.0) - math.log(M) / d
    # 8 fourier L1/L2 per-coordinate root (nonprincipal)
    l1np = float(a[~zero].sum())
    l2np = math.sqrt(S2)
    fourier_l1l2 = (l1np / l2np) ** (1.0 / d)
    # 9 IPR raw and per-coordinate root (P3-IPR margin)
    ipr_raw = float(np.sum(prob * prob))
    ipr = ipr_raw ** (1.0 / d)
    # 10 collision
    collision = float(np.sum(a2 * a2)) / (n * M ** 3)
    # 11 three-point phase efficiency S3 / S3_abs
    P = a
    F = np.fft.fftn(P)
    conv = np.fft.ifftn(F * F).real
    S3_abs = float(np.sum(conv * P))
    S3 = float(n * n * M)
    s3_eff = S3 / S3_abs
    # 12 B0 leakage (nonprincipal mass in B0^d)
    b0_leakage = float(a2np[b0].sum()) / S2
    # supplementary
    heavy_b1_mass_fraction = float(a2np[heavy_mask].sum()) / S2
    b1_mass_fraction = float(a2np[b1].sum()) / S2
    b1_uniform = d * 2.0 * (5.0 ** (d - 1)) / float(n - 1)
    b1_surplus = b1_mass_fraction - b1_uniform
    collision_raw_l4total = collision
    # new T-4 margin (p3-w06 T4-SHEARER-TC-1118): Shearer total correlation per coord
    arr_pts = np.array(pts, dtype=np.int64)
    h_ui = []
    for j in range(d):
        cnt = np.bincount(arr_pts[:, j], minlength=7).astype(np.float64)
        q_u = (cnt + np.roll(cnt, -1)) / (2.0 * M)
        nz = q_u > 0.0
        h_ui.append(float(-np.sum(q_u[nz] * np.log(q_u[nz]))))
    tc = float(sum(h_ui)) - math.log(M) - d * math.log(2.0)
    shearer_tau = tc / d

    # exact integer autocorrelation audit + exact rationals
    r_float = np.fft.ifftn(a2).real
    ri = np.rint(r_float)
    rounding_resid = float(np.max(np.abs(r_float - ri)))
    if rounding_resid >= 1e-4:
        raise ValueError(f"{name}: autocorrelation rounding residual {rounding_resid}")
    rii = ri.astype(np.int64)
    if int(rii[(0,) * d]) != M or int(rii.sum()) != M * M:
        raise ValueError(f"{name}: autocorrelation invariants failed")
    adj = 0
    for mask in range(3 ** d):
        e = []
        tt = mask
        for _ in range(d):
            e.append((0, 1, 6)[tt % 3])
            tt //= 3
        adj += int(rii[tuple(e)])
    adj -= M
    if adj != 0:
        raise ValueError(f"{name}: not independent (adjacent pairs {adj // 2})")
    E_add = sum(int(v) * int(v) for v in rii.reshape(-1))
    l4_num = n * E_add - M ** 4
    l4_den = M ** 4
    l4_exact = l4_num / l4_den
    ipr_num = n * E_add - M ** 4
    ipr_den = (n * M - M * M) ** 2
    ipr_exact = ipr_num / ipr_den
    coll_exact_num = E_add
    coll_exact_den = M ** 3
    if abs(l4_float - l4_exact) > 1e-12 * max(1.0, abs(l4_exact)):
        raise ValueError("exact/float L4 mismatch")
    if abs(ipr_raw - ipr_exact) > 1e-12 * max(1.0, abs(ipr_exact)):
        raise ValueError("exact/float IPR mismatch")
    if abs(collision - coll_exact_num / coll_exact_den) > 1e-12 * max(1.0, collision):
        raise ValueError("exact/float collision mismatch")

    return {
        "name": name,
        "role": role,
        "d": d,
        "M": M,
        "n": n,
        "path_repo_relative": str(path.relative_to(ROOT)),
        "sha256": sha256_file(path),
        "size_bytes": path.stat().st_size,
        "comment_lines_skipped": comments,
        "unique_points": M,
        "adjacent_pairs": adj // 2,
        "independent": True,
        "autocorr_rounding_max_residual": rounding_resid,
        "parseval_rel_error": parseval_rel,
        "metrics": {
            "bohr_linf": bohr_linf,
            "l4_nonprincipal": l4_float,
            "spec_entropy_deficit": spec_entropy_deficit,
            "sixth_moment": sixth_moment,
            "heavy_rank": heavy_rank,
            "slab3": slab3,
            "size_entropy": size_entropy,
            "fourier_l1l2": float(fourier_l1l2),
            "ipr": ipr,
            "collision": collision,
            "s3_eff": s3_eff,
            "b0_leakage": b0_leakage,
            "heavy_b1_mass_fraction": heavy_b1_mass_fraction,
            "b1_surplus": b1_surplus,
            "ipr_raw": ipr_raw,
            "entropy_clique_slack_per_coordinate": math.log(7.0 / 2.0) - math.log(M) / d,
            "shearer_bregman_tc_per_coord": shearer_tau,
        },
        "diagnostics": {
            "spectral_entropy_nats": H,
            "log_7d_minus_1": math.log(n - 1),
            "heavy_b1_count": heavy_count,
            "heavy_b1_f7_rank_int": heavy_rank_count,
            "slab3_argmax_coord_window": slab3_arg,
            "b1_mass_fraction_nonprincipal": b1_mass_fraction,
            "b1_uniform_window": b1_uniform,
            "s3_abs": S3_abs,
            "S3_float": S3,
            "l1_nonprincipal": l1np,
            "l2_nonprincipal": l2np,
            "parseval_total": total,
            "expected_n_times_M": n * M,
            "additive_energy_E_add_exact_int": str(E_add),
            "shearer_H_U_i_nats": h_ui,
            "shearer_sum_H_U_i_nats": float(sum(h_ui)),
            "shearer_H_U_nats": math.log(M) + d * math.log(2.0),
            "shearer_total_correlation_TC": tc,
            "shearer_tau_TC_per_coord": shearer_tau,
        },
        "exact_rationals": {
            "l4_nonprincipal": {"num": str(l4_num), "den": str(l4_den), "float": l4_exact},
            "ipr_raw": {"num": str(ipr_num), "den": str(ipr_den), "float": ipr_exact},
            "collision": {"num": str(coll_exact_num), "den": str(coll_exact_den), "float": coll_exact_num / coll_exact_den},
        },
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }


def ols_log_linear(ds, vs):
    x = np.asarray(ds, dtype=float)
    arr = np.asarray(vs, dtype=float)
    if np.any(arr <= 0) or np.any(~np.isfinite(arr)):
        return None
    y = np.log(arr)
    if np.any(~np.isfinite(y)):
        return None
    xm = x.mean()
    ym = y.mean()
    sxx = float(np.sum((x - xm) ** 2))
    sxy = float(np.sum((x - xm) * (y - ym)))
    slope = sxy / sxx
    intercept = ym - slope * xm
    yhat = intercept + slope * x
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - ym) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    rate = math.exp(slope)
    return {
        "n_points": 4,
        "x_values": [int(v) for v in ds],
        "slope_log_per_dimension": slope,
        "intercept": intercept,
        "rate_exp_slope": rate,
        "rate_over_local_root_3_over_7": rate / (3.0 / 7.0),
        "r_squared": r2,
        "residual_sum_squares": ss_res,
    }


# ---- elementary universal lower bounds (for classification of automatic beats) ----
def universal_bounds(metric: str, codes_subset, primary_values, d: int, value: float):
    """Return per-d elementary universal lower bound on a margin at record size M.

    Returns dict or None when no nontrivial closed-form lower bound is used.
    """
    n = 7 ** d
    Ms = [c["M"] for c in codes_subset]
    if metric == "bohr_linf":
        # max_{chi!=0}|xhat| >= sqrt(S2/(n-1)); S2 = n M - M^2
        b = min(math.sqrt((n - M) / (M * (n - 1))) for M in Ms)
        return {
            "lower_bound_by_d": b,
            "formula": "sqrt((7^d - M)/(M*(7^d - 1))) from max>=sqrt(S2/(n-1)), S2=nM-M^2",
            "asymptotic_root_at_M=theta^d": THETA_C7 ** (-0.5),
            "universal_for_all_codes": True,
        }
    if metric == "l4_nonprincipal":
        b = min(((n - M) ** 2) / ((n - 1) * M ** 2) for M in Ms)
        return {
            "lower_bound_by_d": b,
            "formula": "(7^d - M)^2 / ((7^d - 1) M^2) from Cauchy-Schwarz on nonprincipal |xhat|^2",
            "asymptotic_root_at_M=theta^d": 7.0 / (THETA_C7 ** 2),
            "universal_for_all_codes": True,
        }
    if metric == "slab3":
        return {
            "lower_bound_by_d": 3.0 / 7.0,
            "formula": "3/7 by averaging the 7 cyclic length-3 windows of any coordinate",
            "asymptotic_root_at_M=theta^d": 1.0,
            "universal_for_all_codes": True,
        }
    if metric == "size_entropy":
        b = math.log(7.0 / THETA_C7)
        return {
            "lower_bound_by_d": b,
            "formula": "log(7/theta(C7)) for any independent set (M <= theta(C7)^d by Lovasz theta multiplicativity)",
            "asymptotic_root_at_M=theta^d": 1.0,
            "universal_for_all_codes": True,
        }
    if metric == "fourier_l1l2":
        return {
            "lower_bound_by_d": 1.0,
            "formula": "L1 >= L2 for the nonprincipal Fourier vector => (L1/L2)^(1/d) >= 1",
            "asymptotic_root_at_M=theta^d": 1.0,
            "universal_for_all_codes": True,
        }
    if metric == "ipr":
        # raw nonprincipal IPR >= 1/(n-1); margin = raw^(1/d)
        b = (n - 1) ** (-1.0 / d)
        return {
            "lower_bound_by_d": b,
            "formula": "raw IPR >= 1/(7^d-1) => (raw IPR)^(1/d) >= (7^d-1)^(-1/d)",
            "asymptotic_root_at_M=theta^d": 1.0,
            "universal_for_all_codes": True,
        }
    if metric == "collision":
        # L4total >= principal M^4 => collision >= M/n
        b = min(M / n for M in Ms)
        return {
            "lower_bound_by_d": b,
            "formula": "collision = L4_total*M/n >= M/n from the principal mode alone",
            "asymptotic_root_at_M=theta^d": THETA_C7 / 7.0,
            "universal_for_all_codes": False,
            "note": "requires M > 3^d to beat (3/7)^d; all record-like near-capacity codes satisfy this",
        }
    if metric == "sixth_moment":
        b = min(((n - M) ** 3) / (((n - 1) ** 2) * (M ** 3)) for M in Ms)
        return {
            "lower_bound_by_d": b,
            "formula": "(7^d-M)^3/((7^d-1)^2 M^3) from power mean on nonprincipal |xhat|^2",
            "asymptotic_root_at_M=theta^d": 7.0 / (THETA_C7 ** 3),
            "universal_for_all_codes": True,
        }
    if metric in ("spec_entropy_deficit", "s3_eff", "b0_leakage"):
        return {
            "lower_bound_by_d": 0.0,
            "formula": "trivial lower bound 0 (no normalization lower bound above baseline)",
            "asymptotic_root_at_M=theta^d": None,
            "universal_for_all_codes": False,
        }
    if metric == "entropy_clique_slack_per_coordinate":
        b = math.log(7.0 / (2.0 * THETA_C7))
        return {
            "lower_bound_by_d": b,
            "formula": "log(7/(2 theta(C7))) = log(7/2) - log(theta(C7)) from M <= theta(C7)^d (Lovasz theta bound); this is the candidate's stated target constant",
            "asymptotic_root_at_M=theta^d": 1.0,
            "universal_for_all_codes": True,
        }
    if metric == "shearer_bregman_tc_per_coord":
        return {
            "lower_bound_by_d": 0.0,
            "formula": "Shearer gives only TC >= 0; universal positive TC lower bound is refuted by product codes I={0,2,4}^d (M=3^d, TC=0, tau=0)",
            "asymptotic_root_at_M=theta^d": None,
            "universal_for_all_codes": False,
        }
    return None


METRIC_META = {
    "bohr_linf": {
        "definition": "max_{chi != 0} |xhat(chi)| / M  (unnormalised DFT)",
        "classification_group": "automatic_normalization_beat",
        "automatic": True,
        "why": "Parseval/Cauchy-Schwarz forces max|hat|/M >= sqrt((n-M)/(M(n-1))) whose per-coordinate root tends to theta^{-1/2}=0.549 > 3/7 at record-like M; any code beats (3/7)^d. Universal heavy-peak structure is also refuted by R2 flat sets.",
        "closest_closed_buckets": [18, 17],
    },
    "l4_nonprincipal": {
        "definition": "sum_{chi != 0} |xhat(chi)|^4 / M^4  (= L4_total - 1)",
        "classification_group": "automatic_normalization_beat",
        "automatic": True,
        "why": "Cauchy-Schwarz on the 7^d-1 nonprincipal modes gives >= (n-M)^2/((n-1)M^2), root -> 7/theta^2 = 0.636 > 3/7 at record-like M; Bucket 12 already closes pure L4/additive-energy Cauchy-Schwarz.",
        "closest_closed_buckets": [12, 18],
    },
    "spec_entropy_deficit": {
        "definition": "(log(7^d-1) - H(p))/d with p(chi)=|xhat(chi)|^2/sum_{chi'!=0}|xhat(chi')|^2 and H=-sum p log p (nats)",
        "classification_group": "nonautomatic_excess_finite_numerical",
        "automatic": False,
        "why": "Only D>=0 is universal, so the baseline beat is not a normalization artifact; D is a non-flatness diagnostic. Any all-d D>c>0 theorem would be a flat-spectrum/inverse-theorem statement (Bucket 18) blocked by the missing global inverse theorem and by R1/R2/36-T3.1 flat constructions.",
        "closest_closed_buckets": [18, 21],
    },
    "sixth_moment": {
        "definition": "sum_{chi != 0} |xhat(chi)|^6 / M^6",
        "classification_group": "nonautomatic_excess_finite_numerical",
        "automatic": False,
        "why": "Power-mean universal lower bound has root 7/theta^3 = 0.192 < 3/7, so the recorded excess is not forced by normalization. It is a finite record statistic (non-monotone d5->d6->d7) with no coupled global inequality; Bucket 12 additive-energy/L4 route is closed.",
        "closest_closed_buckets": [12, 22],
    },
    "heavy_rank": {
        "definition": "rank_{F7}{chi : b(chi)=1 and |xhat(chi)|/M >= 0.25} / d",
        "classification_group": "saturated_discrete_artifact",
        "automatic": False,
        "why": "Records are saturated at rank/d = 1 (full F7 rank d/d), which trivially exceeds (3/7)^d. R1 refutes universal full rank (F7-subspace codes have rank 2/5, 3/7, etc.); it is a discrete finite-record property, not an obstruction margin.",
        "closest_closed_buckets": [18],
    },
    "slab3": {
        "definition": "max over coordinate j and cyclic window W={c,c+1,c+2} mod 7 of sum_{chi!=0, chi_j in W}|xhat(chi)|^2 / sum_{chi'!=0}|xhat(chi')|^2",
        "classification_group": "automatic_normalization_beat",
        "automatic": True,
        "why": "Pigeonhole over the 7 cyclic length-3 windows of any coordinate gives slab3 >= 3/7 for every probability distribution; the value is O(1) bounded while (3/7)^d -> 0, so the gate beat is automatic.",
        "closest_closed_buckets": [18, 22],
    },
    "size_entropy": {
        "definition": "log 7 - log(M)/d",
        "classification_group": "automatic_normalization_beat",
        "automatic": True,
        "why": "Since M <= theta(C7)^d for every independent set, size_entropy >= log(7/theta) = 0.7467 is O(1), while (3/7)^d -> 0; it is a code-size diagnostic, not an obstruction. Proving a lower bound on it would only lower-bound M (wrong direction for an upper bound).",
        "closest_closed_buckets": [27, 18],
    },
    "fourier_l1l2": {
        "definition": "(sum_{chi!=0}|xhat(chi)| / sqrt(sum_{chi'!=0}|xhat(chi')|^2))^{1/d}",
        "classification_group": "automatic_normalization_beat",
        "automatic": True,
        "why": "L1 >= L2 on the nonprincipal Fourier vector gives value >= 1 for every distribution, while (3/7)^d -> 0; the recorded values are O(1) (2.33-2.50).",
        "closest_closed_buckets": [17, 18],
    },
    "ipr": {
        "definition": "Round-1 P3-IPR margin: (sum_{chi!=0} p(chi)^2)^{1/d} with p(chi)=|xhat(chi)|^2/sum_{chi'!=0}|xhat(chi')|^2 (raw IPR is auxiliary `ipr_raw`)",
        "classification_group": "automatic_normalization_beat",
        "automatic": True,
        "why": "Raw IPR >= 1/(7^d-1) for every distribution, so the P3-IPR margin >= (7^d-1)^(-1/d) ~ 1/7, which already exceeds (3/7)^d for d>=3; the gate beat is a normalization artifact. Raw IPR itself is BELOW (3/7)^d at d=4..7, showing the root rescaling drives the pass.",
        "closest_closed_buckets": [18, 21],
    },
    "collision": {
        "definition": "sum_chi |xhat(chi)|^4 / (7^d M^3)  (= E_add/M^3)",
        "classification_group": "automatic_normalization_beat",
        "automatic": True,
        "why": "The principal mode alone gives collision >= M/7^d; for record-like code sizes M^{1/d}>3 this already exceeds (3/7)^d (root -> theta/7 = 0.474 > 3/7). Bucket 12 closes the additive-energy/collision route.",
        "closest_closed_buckets": [12],
    },
    "s3_eff": {
        "definition": "S3 / S3_abs with S3=7^{2d} M and S3_abs=sum_{a+b+c=0}|xhat(a)||xhat(b)||xhat(c)| (cyclic convolution)",
        "classification_group": "nonautomatic_excess_finite_numerical",
        "automatic": False,
        "why": "No normalization lower bound above baseline; S3_eff decays (OLS rate ~0.60) yet stays above (3/7)^d on d=4..7. Bucket 22: raw phase-frustration/3-point bounds fail because S3_abs outgrows S3_tot; values are finite record artifacts.",
        "closest_closed_buckets": [22, 18],
    },
    "b0_leakage": {
        "definition": "sum_{chi!=0, chi in B0^d}|xhat(chi)|^2 / sum_{chi'!=0}|xhat(chi')|^2 with B0={0,+-1,+-2}^d",
        "classification_group": "nonautomatic_excess_finite_numerical",
        "automatic": False,
        "why": "Trivial lower bound is 0; recorded leakage fractions are positive O((0.51)^d) values above baseline. It is a B0-shell mass diagnostic (Buckets 22/18); no global inequality or inverse theorem turns it into an all-d upper bound.",
        "closest_closed_buckets": [22, 18],
    },
    "entropy_clique_slack_per_coordinate": {
        "definition": "new T-4 margin (p3-w18 T4-ENTROPY-FOURIER): log(7/2) - log(M)/d = size_entropy - log 2 (nats per coordinate)",
        "classification_group": "automatic_normalization_beat",
        "automatic": True,
        "why": "Algebraic shift of size_entropy by the constant log 2, so it is a monotone function of M alone. M <= theta(C7)^d (Lovasz theta) already gives the universal lower bound log(7/(2 theta)) = 0.0535010809, and the proved clique bound gives >=0; values are O(1) ~0.08 while (3/7)^d -> 0. It cannot supply a new obstruction beyond the open theta-gap.",
        "closest_closed_buckets": [19, 27],
    },
    "shearer_bregman_tc_per_coord": {
        "definition": "new T-4 margin (p3-w06 T4-SHEARER-TC-1118): tau_d(I)=TC(U)/d, U=X-V mod 7 with X uniform on I and V uniform on {0,1}^d independent; TC(U)=sum_i H(U_i)-log(M)-d log2, q_{U_i}(u)=(n_i(u)+n_i(u+1))/(2M) (nats)",
        "classification_group": "nonautomatic_excess_finite_numerical",
        "automatic": False,
        "why": "Shearer gives only tau>=0, so the baseline beat is not forced; however universal positive TC is refuted by product codes I={0,2,4}^d (M=3^d, TC=0 exactly, tau=0), so only a capacity-regime lower bound could help. Recorded tau values track the entropy_clique slack (marginals nearly uniform) and are finite record diagnostics; no all-d proof.",
        "closest_closed_buckets": [7, 18],
    },
}


def main() -> None:
    t_start = time.monotonic()
    codes = []
    for name, d, M, path, role in CODES:
        codes.append(analyze_code(name, d, M, path, role))
    by_name = {c["name"]: c for c in codes}

    # d6 pair relation (sanity check of E3)
    def point_set(c):
        # re-load cheaply from already verified coordinates via analytic indicators is overkill;
        # we only need the set sizes; load directly.
        path = ROOT / c["path_repo_relative"]
        pts, _ = load_code(c["name"], c["d"], c["M"], path)
        return set(pts)

    A = point_set(by_name["M1118_d6_chiral"])
    B = point_set(by_name["M1118_d6_cycle2"])
    d6_pair = {
        "codes": ["M1118_d6_chiral", "M1118_d6_cycle2"],
        "intersection": len(A & B),
        "union": len(A | B),
        "both_size_1118": len(A) == 1118 and len(B) == 1118,
        "matches_E3_intersection_718_union_1518": len(A & B) == 718 and len(A | B) == 1518,
    }

    dims = [4, 5, 6, 7]
    codes_by_dim = {d: [c for c in codes if c["d"] == d] for d in dims}
    # primary policy: all corrected verified codes at d (d6 includes both distinct M=1118 sets)
    chiral_only_by_dim = {
        4: ["M108_d4"],
        5: ["M367_d5"],
        6: ["M1118_d6_chiral"],
        7: ["M3670_d7", "M3686_d7"],
    }
    baseline = {d: (3.0 / 7.0) ** d for d in dims}

    all_metrics = REQUIRED_METRICS + NEW_T4_METRICS + EXTRA_METRICS
    scaling_table = {}
    for metric in all_metrics:
        values_primary = {}
        argmin_primary = {}
        values_chiral = {}
        argmin_chiral = {}
        for d in dims:
            entries = [(c["metrics"][metric], c["name"]) for c in codes_by_dim[d]]
            v, nm = min(entries, key=lambda t: t[0])
            values_primary[d] = v
            argmin_primary[d] = nm
            e2 = [(by_name[n]["metrics"][metric], n) for n in chiral_only_by_dim[d]]
            v2, nm2 = min(e2, key=lambda t: t[0])
            values_chiral[d] = v2
            argmin_chiral[d] = nm2
        vs = [values_primary[d] for d in dims]
        roots = {d: (values_primary[d] ** (1.0 / d) if values_primary[d] > 0 else None) for d in dims}
        ratios = {d: values_primary[d] / baseline[d] for d in dims}
        beats = {d: bool(values_primary[d] > baseline[d]) for d in dims}
        roots_gt = {d: (bool(roots[d] > 3.0 / 7.0) if roots[d] is not None else False) for d in dims}
        fit = ols_log_linear(dims, vs)
        root_series = [roots[d] for d in dims]
        root_fit = ols_log_linear(dims, root_series) if all(r is not None for r in root_series) else None
        ub_by_d = {}
        for d in dims:
            ub = universal_bounds(metric, codes_by_dim[d], values_primary, d, values_primary[d])
            if ub is not None:
                b = ub["lower_bound_by_d"]
                ub2 = dict(ub)
                ub2["beats_baseline_at_d"] = bool(b > baseline[d])
                ub2["root_of_lower_bound_gt_3over7"] = bool(b > baseline[d])
                ub_by_d[d] = ub2
        ub_all_beat = None
        if ub_by_d:
            ub_all_beat = all(ub_by_d[d]["beats_baseline_at_d"] for d in dims)
        scaling_table[metric] = {
            "required_by_assignment": metric in REQUIRED_METRICS,
            "definition": METRIC_META.get(metric, {}).get("definition", ""),
            "values_primary_all_corrected_codes": {f"d{d}": values_primary[d] for d in dims},
            "argmin_code_primary": {f"d{d}": argmin_primary[d] for d in dims},
            "values_chiral_only_d6_alternative": {f"d{d}": values_chiral[d] for d in dims},
            "argmin_code_chiral_only": {f"d{d}": argmin_chiral[d] for d in dims},
            "baseline_local_decay": {f"d{d}": baseline[d] for d in dims},
            "ratio_value_over_baseline": {f"d{d}": ratios[d] for d in dims},
            "per_coordinate_roots": {f"d{d}": roots[d] for d in dims},
            "root_over_local_root_3over7": {f"d{d}": (roots[d] / (3.0 / 7.0) if roots[d] is not None else None) for d in dims},
            "beats_baseline_strict_by_d": {f"d{d}": beats[d] for d in dims},
            "per_d_root_gt_3over7_by_d": {f"d{d}": roots_gt[d] for d in dims},
            "per_d_root_gt_3over7_all_d": all(roots_gt.values()),
            "ols_log_linear_fit_values": fit,
            "ols_log_linear_fit_roots": root_fit,
            "universal_lower_bounds": {f"d{d}": ub_by_d.get(d) for d in dims} if ub_by_d else None,
            "universal_lower_bound_beats_baseline_all_d": ub_all_beat,
            "classification_group": METRIC_META.get(metric, {}).get("classification_group", "auxiliary"),
            "automatic_baseline_beat": METRIC_META.get(metric, {}).get("automatic"),
            "classification_reason": METRIC_META.get(metric, {}).get("why", ""),
            "closest_closed_buckets": METRIC_META.get(metric, {}).get("closest_closed_buckets", []),
        }

    # summary lists
    required_roots_all_gt = [m for m in REQUIRED_METRICS if scaling_table[m]["per_d_root_gt_3over7_all_d"]]
    required_not_all_gt = [m for m in REQUIRED_METRICS if not scaling_table[m]["per_d_root_gt_3over7_all_d"]]
    auto = [m for m in REQUIRED_METRICS if scaling_table[m]["classification_group"] == "automatic_normalization_beat"]
    nonauto = [m for m in REQUIRED_METRICS if scaling_table[m]["classification_group"] == "nonautomatic_excess_finite_numerical"]
    saturated = [m for m in REQUIRED_METRICS if scaling_table[m]["classification_group"] == "saturated_discrete_artifact"]
    rates = {m: scaling_table[m]["ols_log_linear_fit_values"]["rate_exp_slope"] for m in REQUIRED_METRICS}
    rates_gt = [m for m in REQUIRED_METRICS if rates[m] > 3.0 / 7.0]
    rates_le = [m for m in REQUIRED_METRICS if rates[m] <= 3.0 / 7.0]
    policy_diff_metrics = [
        m for m in all_metrics
        if scaling_table[m]["values_primary_all_corrected_codes"] != scaling_table[m]["values_chiral_only_d6_alternative"]
    ]

    # scan T-4 contrib for candidate manifests (new margins)
    manifests = []
    if T4.is_dir():
        for p in sorted(T4.glob("contrib/**/manifest.json")):
            if HERE in p.parents:
                continue
            try:
                with open(p, "r", encoding="utf-8") as fh:
                    man = json.load(fh)
                out_path = p.parent / "output.json"
                vals = None
                if out_path.is_file():
                    with open(out_path, "r", encoding="utf-8") as fh:
                        oo = json.load(fh)
                    vals = oo.get("values") if isinstance(oo, dict) else None
                cid = man.get("candidate_id")
                mn = man.get("metric_name")
                entry = {
                    "manifest_path_repo_relative": str(p.relative_to(ROOT)),
                    "candidate_id": cid,
                    "metric_name": mn,
                    "source": man.get("source"),
                    "values_in_output_json": vals,
                    "alias_of_required_metric": None,
                    "matched_scaling_table_metric": None,
                    "our_computed_values": None,
                    "values_match_our_primary": None,
                    "values_match_our_chiral_only_alternative": None,
                    "values_match_our_any_policy": None,
                }
                if isinstance(mn, str) or isinstance(cid, str):
                    text = f"{mn} {cid}".lower()
                    matched = None
                    if isinstance(mn, str) and mn in scaling_table:
                        matched = mn
                    if "bohr" in text and "linf" in text:
                        matched = "bohr_linf"
                    if matched is not None:
                        entry["matched_scaling_table_metric"] = matched
                        entry["our_computed_values"] = scaling_table[matched]["values_primary_all_corrected_codes"]
                        if matched in REQUIRED_METRICS:
                            entry["alias_of_required_metric"] = matched
                        if isinstance(vals, dict) and all(f"d{d}" in vals for d in dims):
                            entry["values_match_our_primary"] = all(
                                abs(float(vals[f"d{d}"]) - scaling_table[matched]["values_primary_all_corrected_codes"][f"d{d}"]) <= 1e-12
                                for d in dims
                            )
                            entry["values_match_our_chiral_only_alternative"] = all(
                                abs(float(vals[f"d{d}"]) - scaling_table[matched]["values_chiral_only_d6_alternative"][f"d{d}"]) <= 1e-12
                                for d in dims
                            )
                            entry["values_match_our_any_policy"] = bool(
                                entry["values_match_our_primary"] or entry["values_match_our_chiral_only_alternative"]
                            )
                manifests.append(entry)
            except Exception as exc:  # noqa: BLE001 - scan is best effort
                manifests.append({"manifest_path_repo_relative": str(p.relative_to(ROOT)), "error": f"{type(exc).__name__}: {exc}"})
    distinct_new = []
    for e in manifests:
        if e.get("matched_scaling_table_metric") is None and e.get("candidate_id"):
            distinct_new.append({"candidate_id": e.get("candidate_id"), "metric_name": e.get("metric_name")})

    output = {
        "schema": "p3-w21-t4-scaling-rate-audit-v1",
        "agent": "p3-w21",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "round": 2,
        "task": "corrected M=1118 benchmark scaling/rate audit of T-4 margins and all-d proposals",
        "status": "numerical",
        "finite_level_only": True,
        "theta_bound_claimed": False,
        "is_candidate": False,
        "gate_passed": False,
        "generated_by": "runs/round2/t4_globald/contrib/p3-w21/script.py",
        "runtime_seconds": round(time.monotonic() - t_start, 4),
        "environment": {"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1", "numpy": np.__version__},
        "corrected_benchmark": {
            "correction": "SYNC_01 E3: d=6 record M=1118 replaces M=1109; other four records unchanged",
            "d6_two_distinct_sets": d6_pair,
            "codes": [
                {
                    "name": c["name"], "role": c["role"], "d": c["d"], "M": c["M"], "n": c["n"],
                    "path_repo_relative": c["path_repo_relative"], "sha256": c["sha256"],
                    "size_bytes": c["size_bytes"], "comment_lines_skipped": c["comment_lines_skipped"],
                    "independent": c["independent"], "adjacent_pairs": c["adjacent_pairs"],
                }
                for c in codes
            ],
        },
        "policy": {
            "primary_margin_at_d": "minimum over all corrected verified canonical codes at d; d=6 includes BOTH distinct M=1118 sets (chiral primary + cycle2); d=7 includes M=3670 and M=3686",
            "alternative_chiral_only_d6": "same min but d=6 uses only the primary chiral M=1118 code (matches p3-w12/SYNC primary convention); included for cross-check",
            "metrics_where_policies_differ": policy_diff_metrics,
            "note_difference": "The policies differ only where the second distinct M=1118 set (cycle2) has a smaller metric value at d=6; for the required 12 this is only fourier_l1l2 (cycle2 2.5041869 < chiral 2.5046619, relative 1.9e-4). For T4-SHEARER-TC-1118 the cycle2 tau is also slightly smaller (0.081927 vs 0.082189); T4-ENTROPY-FOURIER depends only on M so is identical.",
            "baseline": "local-conditioning decay (3/7)^d; per-d root of baseline is 3/7=0.42857142857142855",
            "ols_fit": "ordinary least squares of log(value) = intercept + slope*d on d=4,5,6,7; reported rate=exp(slope), plus root-series fit",
        },
        "definitions": {m: METRIC_META[m]["definition"] for m in REQUIRED_METRICS + NEW_T4_METRICS},
        "per_code": by_name,
        "scaling_table": scaling_table,
        "summary": {
            "required_metrics_count": len(REQUIRED_METRICS),
            "metrics_with_per_d_root_gt_3over7_all_d": required_roots_all_gt,
            "metrics_with_per_d_root_le_3over7_some_d": required_not_all_gt,
            "all_12_per_d_roots_gt_3over7_at_d4_to_d7": len(required_roots_all_gt) == len(REQUIRED_METRICS),
            "classification": {
                "automatic_normalization_beat": auto,
                "nonautomatic_excess_finite_numerical_only": nonauto,
                "saturated_discrete_artifact": saturated,
            },
            "ols_rate_gt_3over7": rates_gt,
            "ols_rate_le_3over7": rates_le,
            "ols_rates_by_metric": rates,
            "could_in_principle_support_nontrivial_all_d_obstruction": nonauto,
            "finite_artifact_or_tautological_for_all_d_obstruction": auto + saturated,
            "new_t4_metrics_audited": {
                m: {
                    "values_primary_all_corrected_codes": scaling_table[m]["values_primary_all_corrected_codes"],
                    "per_coordinate_roots": scaling_table[m]["per_coordinate_roots"],
                    "per_d_root_gt_3over7_all_d": scaling_table[m]["per_d_root_gt_3over7_all_d"],
                    "ols_log_linear_fit_values": scaling_table[m]["ols_log_linear_fit_values"],
                    "universal_lower_bound": scaling_table[m]["universal_lower_bounds"],
                    "classification_group": scaling_table[m]["classification_group"],
                    "classification_reason": scaling_table[m]["classification_reason"],
                }
                for m in NEW_T4_METRICS
            },
            "verdict": (
                "All 12 required margins exceed (3/7)^d at d=4..7 after the M=1118 correction, so all 12 have per-d root > 3/7. "
                "However 7 of them (bohr_linf, l4_nonprincipal, slab3, size_entropy, fourier_l1l2, ipr, collision) are forced above the baseline by elementary normalization/Parseval/pigeonhole or principal-mode bounds at record-like M, and heavy_rank is saturated at 1; these 8 cannot support a non-tautological all-d upper-bound theorem. "
                "Only spec_entropy_deficit, sixth_moment, s3_eff, b0_leakage have non-automatic excess above baseline; all four are finite-record numerical diagnostics, not all-d theorems, and their relevant standalone routes are closed/blocked in the Bucket 1-28 map. "
                "The new T-4 margin entropy_clique_slack_per_coordinate (T4-ENTROPY-FOURIER) equals size_entropy - log 2, is an algebraic shift of code size, has universal lower bound log(7/(2 theta(C7)))=0.0535010809, and is likewise automatic/non-tautological for the baseline beat. "
                "The new T-4 margin shearer_bregman_tc_per_coord (T4-SHEARER-TC-1118) also has per-d roots > 3/7 at d=4..7 (values ~0.072-0.082, rate ~1.005); it is non-automatic (Shearer gives only TC>=0 and product codes attain TC=0), but the observed values are finite record diagnostics close to the entropy-clique slack and prove no all-d bound. "
                "No Theta(C7) bound, no all-d theorem, and no proof-verified candidate is produced."
            ),
            "new_t4_margins_scan": {
                "manifests_found": manifests,
                "distinct_new_metrics_beyond_required_12": distinct_new,
                "note": "T4-BOHR-LINF-1118 is a corrected-benchmark alias of the listed bohr_linf margin (matches our all-corrected-codes primary min); T4-ENTROPY-FOURIER is the new T-4 margin entropy_clique_slack_per_coordinate (matches both policies); T4-SHEARER-TC-1118 is the new T-4 margin shearer_bregman_tc_per_coord (matches our chiral-only d6 alternative; our primary includes the second M=1118 set with a slightly smaller tau at d=6).",
            },
        },
        "finite_warning": (
            "Finite-level float64 diagnostics on stored lower-bound benchmark record codes; exact integer/rational checks apply only to independence, autocorrelation, L4, IPR and collision. "
            "These are not maximum codes, not upper bounds, and not a proof of any all-d obstruction or Theta(C7) bound."
        ),
    }

    # scaling_table.json (deliverable) = compact table + metadata
    scaling_doc = {
        "schema": "p3-w21-t4-scaling-table-v1",
        "agent": "p3-w21",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "status": "numerical",
        "finite_level_only": True,
        "theta_bound_claimed": False,
        "corrected_benchmark": output["corrected_benchmark"],
        "policy": output["policy"],
        "definitions": output["definitions"],
        "scaling_table": scaling_table,
        "classification_summary": output["summary"]["classification"],
        "verdict": output["summary"]["verdict"],
        "per_code_metric_values": {
            c["name"]: {"d": c["d"], "M": c["M"], "metrics": c["metrics"]} for c in codes
        },
    }
    with open(HERE / "scaling_table.json", "w", encoding="utf-8") as fh:
        json.dump(scaling_doc, fh, indent=2, sort_keys=True)
        fh.write("\n")

    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
