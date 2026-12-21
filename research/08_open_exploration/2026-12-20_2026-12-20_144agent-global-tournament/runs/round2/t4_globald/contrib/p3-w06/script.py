#!/usr/bin/env python3
"""T-4 p3-w06: all-d entropy-Shearer theorem attempt for independent sets in C7^d.

Object.  Fix the canonical coordinate system on Z_7^d (C7^d = C7^{boxtimes d}).
For an independent set I subset Z_7^d, put X uniform on I, M=|I|, and let
V uniform on {0,1}^d be independent of X.  Set U = X - V (mod 7).

Proved all-d identity (valid for every independent set I in C7^d):
  * The map (x,v) -> x-v is injective on I x {0,1}^d.  Reason: if
    x-v = x'-v' with x != x' in I, then x-x' = v-v' in {0,+-1}^d \\ {0}, an
    adjacency of C7^d, contradiction.  Hence U is uniform on I-{0,1}^d of size
    2^d M and H(U) = log M + d log 2.
  * For coordinate marginals U_i, Shearer's subadditivity gives
        H(U) <= sum_i H(U_i).
  * Define the total correlation / Bregman gap
        TC(U) = sum_i H(U_i) - H(U) = D_KL(q_U || tensor_i q_{U_i}) >= 0,
        tau_d(I) = TC(U)/d.
    Then the exact identity is
        log M = sum_i H(U_i) - d log 2 - TC(U)
              = d*(log(7/2) - tau_d(I)) + sum_i (H(U_i)-log 7)
              <= d*(log(7/2) - tau_d(I)).
  * Fourier form of the same cube injection.  With u = 1_{I-{0,1}^d},
        uhat(chi) = xhat(chi) * prod_j (1 + exp(2*pi*i*chi_j/7)),
    hence |uhat(chi)|^2 = |xhat(chi)|^2 * prod_j 4*cos^2(pi*chi_j/7) and
        sum_chi |xhat(chi)|^2 * prod_j 4*cos^2(pi*chi_j/7) = 7^d * 2^d * M.

All-d upper-bound attempt and exact gap:
  If one could prove tau_d(I) >= c for all independent sets with
  M^{1/d} >= vartheta(C7)-eps and c > log(7/(2*vartheta(C7))), then
  log M <= d*(log(7/2)-c) gives M^{1/d} <= (7/2)e^{-c} < vartheta(C7), the
  desired all-d obstruction.  Shearer only proves tau_d(I)>=0.  Any universal
  positive lower bound over ALL nonempty independent sets is FALSE: the product
  code I={0,2,4}^d (an exact independent set of size 3^d) has product law for
  U, hence TC(U)=0 and tau_d=0 for every d; the singleton I={0} also has
  tau_d=0.  A capacity-regime lower bound on tau_d is not proved.

This is a finite-level numerical evaluation plus an exact counterexample to the
strengthened universal lower bound.  No Theta(C7) bound is claimed.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C_STAR = math.log(7.0 / (2.0 * THETA))
BASELINE_FRACS = {d: Fraction(3, 7) ** d for d in (4, 5, 6, 7)}
BASELINE_FLOATS = {d: float(BASELINE_FRACS[d]) for d in (4, 5, 6, 7)}
STRICT_MARGIN = Fraction(1, 1000000000)

HERE = Path(__file__).resolve()


def _find_ancestor_with(rel: str) -> Path:
    for parent in HERE.parents:
        if (parent / rel).is_file():
            return parent
    raise RuntimeError(f"cannot locate ancestor containing {rel}")


REPO_ROOT = _find_ancestor_with(
    "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
)
CAMPAIGN_ROOT = _find_ancestor_with("checks/verify_candidate.py")

RECORD_SPECS = [
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "kind": "txt",
        "path": REPO_ROOT
        / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "kind": "txt",
        "path": REPO_ROOT
        / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "name": "M1118_d6",
        "d": 6,
        "M": 1118,
        "kind": "txt",
        "path": CAMPAIGN_ROOT / "runs/round1/pod4_witness/data/d6_stage25_1118.txt",
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "kind": "json3670",
        "path": REPO_ROOT
        / "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "kind": "txt",
        "path": REPO_ROOT
        / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    },
]


def load_points(spec: dict) -> list[tuple[int, ...]]:
    d = int(spec["d"])
    if spec["kind"] == "txt":
        pts: list[tuple[int, ...]] = []
        with open(spec["path"], "r", encoding="utf-8") as fh:
            for line in fh:
                if line.lstrip().startswith("#"):
                    continue
                toks = line.split()
                if not toks:
                    continue
                if len(toks) != d:
                    raise ValueError(f"bad coordinate width in {spec['path']}: {line!r}")
                vals = [int(t) for t in toks]
                if any(v < 0 or v > 6 for v in vals):
                    raise ValueError(f"coordinate outside 0..6 in {spec['path']}: {line!r}")
                pts.append(tuple(vals))
    elif spec["kind"] == "json3670":
        with open(spec["path"], "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or int(obj["size"]) != int(spec["M"]):
            raise ValueError(f"record header mismatch in {spec['path']}")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    else:
        raise ValueError(f"unknown kind {spec['kind']!r}")
    if len(pts) != int(spec["M"]):
        raise ValueError(f"size mismatch for {spec['name']}: {len(pts)} != {spec['M']}")
    if len(set(pts)) != len(pts):
        raise ValueError(f"duplicate points in {spec['name']}")
    return pts


def _entropy(q: np.ndarray) -> float:
    q = np.asarray(q, dtype=np.float64)
    nz = q > 0.0
    return float(-np.sum(q[nz] * np.log(q[nz])))


def _is_independent(pts: list[tuple[int, ...]], d: int) -> bool:
    """Exact check against all shifts in {0,+-1}^d \\ {0}."""
    s = set(pts)
    for mask in range(3 ** d):
        t = mask
        e = []
        for _ in range(d):
            e.append((0, 1, 6)[t % 3])
            t //= 3
        if all(v == 0 for v in e):
            continue
        for p in pts:
            if tuple((p[i] + e[i]) % 7 for i in range(d)) in s:
                return False
    return True


def record_stats(pts: list[tuple[int, ...]], d: int, M: int) -> dict:
    arr = np.array(pts, dtype=np.int64)
    coord_counts = []
    h_u_i = []
    for i in range(d):
        n = np.bincount(arr[:, i], minlength=7).astype(np.float64)
        coord_counts.append([int(v) for v in n])
        q_u = (n + np.roll(n, -1)) / (2.0 * M)  # U_i = X_i - V_i, V_i in {0,1}
        h_u_i.append(_entropy(q_u))
    h_sum = float(sum(h_u_i))
    h_u = math.log(M) + d * math.log(2.0)
    tc = h_sum - h_u
    tau = tc / d
    avg_h = h_sum / d
    clique_deficit = math.log(7.0 / 2.0) - math.log(M) / d
    return {
        "M": M,
        "d": d,
        "coordinate_counts": coord_counts,
        "H_U_i": h_u_i,
        "sum_H_U_i": h_sum,
        "average_H_U_i": avg_h,
        "H_U_exact_log_M_plus_d_log2": h_u,
        "total_correlation_TC": tc,
        "tau_TC_per_coordinate": tau,
        "clique_deficit_per_coordinate": clique_deficit,
        "tau_minus_clique_deficit": tau - clique_deficit,
        "tau_equals_avgH_minus_log7_plus_clique_deficit": avg_h - math.log(7.0) + clique_deficit,
        "H_U_i_min": float(min(h_u_i)),
        "H_U_i_max": float(max(h_u_i)),
        "clears_c_star": bool(tau > C_STAR),
        "c_star": C_STAR,
        "ratio_tau_over_c_star": tau / C_STAR,
    }


def fourier_identity_residual(pts: list[tuple[int, ...]], d: int, M: int) -> dict:
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    power = xh.real * xh.real + xh.imag * xh.imag
    w1 = 4.0 * np.cos(math.pi * np.arange(7) / 7.0) ** 2
    weight = np.ones((7,) * d, dtype=np.float64)
    for axis in range(d):
        shape = [1] * d
        shape[axis] = 7
        weight = weight * w1.reshape(shape)
    lhs = float(np.sum(power * weight))
    rhs = float((7 ** d) * (2 ** d) * M)
    return {
        "weighted_parseval_lhs": lhs,
        "weighted_parseval_rhs_7d_2d_M": rhs,
        "relative_residual": (lhs - rhs) / rhs,
        "abs_residual": lhs - rhs,
        "parseval_unweighted_ratio": float(np.sum(power)) / ((7 ** d) * M),
    }


def product_code_counterexample(d: int) -> dict:
    """I = {0,2,4}^d in C7^d: independent, M=3^d, U has product law => TC=0."""
    A = (0, 2, 4)
    pts = []
    for idx in range(3 ** d):
        t = idx
        p = []
        for _ in range(d):
            p.append(A[t % 3])
            t //= 3
        pts.append(tuple(p))
    M = len(pts)
    independent = _is_independent(pts, d)
    arr = np.array(pts, dtype=np.int64)
    h_u_i = []
    for i in range(d):
        n = np.bincount(arr[:, i], minlength=7).astype(np.float64)
        q_u = (n + np.roll(n, -1)) / (2.0 * M)
        h_u_i.append(_entropy(q_u))
    h_sum = float(sum(h_u_i))
    h_u = math.log(M) + d * math.log(2.0)
    tc = h_sum - h_u
    exact_h_u_i = math.log(6.0)
    return {
        "d": d,
        "M": M,
        "base_independent_set_C7": list(A),
        "independent_in_C7_power_d": bool(independent),
        "H_U_i_numeric": h_u_i,
        "H_U_i_exact_log6": exact_h_u_i,
        "sum_H_U_i": h_sum,
        "H_U_identity": h_u,
        "TC_numeric": tc,
        "tau_numeric": tc / d,
        "exact_analytic_TC": 0.0,
        "exact_analytic_tau": 0.0,
        "max_abs_H_i_error_vs_log6": float(max(abs(v - exact_h_u_i) for v in h_u_i)),
    }


def singleton_counterexample(d: int) -> dict:
    """I={0}: U=-V is uniform on {0,6}^d, a product law, so TC=0 exactly."""
    pts = [tuple([0] * d)]
    M = 1
    arr = np.array(pts, dtype=np.int64)
    h_u_i = []
    for i in range(d):
        n = np.bincount(arr[:, i], minlength=7).astype(np.float64)
        q_u = (n + np.roll(n, -1)) / (2.0 * M)
        h_u_i.append(_entropy(q_u))
    tc = float(sum(h_u_i)) - (math.log(M) + d * math.log(2.0))
    return {
        "d": d,
        "M": 1,
        "H_U_i_numeric": h_u_i,
        "TC_numeric": tc,
        "tau_numeric": tc / d,
        "exact_analytic_TC": 0.0,
        "exact_analytic_tau": 0.0,
    }


def main() -> None:
    per_code = []
    tau_by_dim: dict[int, list[float]] = {}
    for spec in RECORD_SPECS:
        d = int(spec["d"])
        M = int(spec["M"])
        pts = load_points(spec)
        independent = _is_independent(pts, d)
        stats = record_stats(pts, d, M)
        fft_check = fourier_identity_residual(pts, d, M)
        entry = {
            "name": spec["name"],
            "d": d,
            "M": M,
            "source_path": str(spec["path"]),
            "independent_exact": bool(independent),
            **stats,
            "fourier_identity": fft_check,
        }
        per_code.append(entry)
        tau_by_dim.setdefault(d, []).append(stats["tau_TC_per_coordinate"])

    dims = (4, 5, 6, 7)
    values = {f"d{d}": min(tau_by_dim[d]) for d in dims}
    gate_margin_pass = {}
    for d in dims:
        value = values[f"d{d}"]
        pass_flag = Fraction(str(value)) > BASELINE_FRACS[d] * (1 + STRICT_MARGIN)
        gate_margin_pass[f"d{d}"] = {
            "margin": value,
            "baseline_(3/7)^d": BASELINE_FLOATS[d],
            "baseline_exact": str(BASELINE_FRACS[d]),
            "excess": value - BASELINE_FLOATS[d],
            "ratio_margin_over_baseline": value / BASELINE_FLOATS[d],
            "passes_exact_v7_relative_margin": bool(pass_flag),
        }

    counterexamples = {
        "product_code": [product_code_counterexample(d) for d in dims],
        "singleton": [singleton_counterexample(d) for d in dims],
        "statement_refuted": (
            "Any lower bound tau_d(I)=TC(U)/d >= c > 0 valid for every nonempty "
            "independent set I in C7^d is false: I={0,2,4}^d is independent of "
            "size 3^d and has TC(U)=0 exactly (U has a product law), for every d; "
            "the singleton I={0} also has TC(U)=0."
        ),
        "gap": (
            "The exact identity and clique-injection bound are proved for all I "
            "and all d, but Shearer gives only TC>=0. To force an upper bound "
            "M^{1/d}<vartheta(C7) one would need a capacity-regime lower bound "
            "tau_d(I)>log(7/(2*vartheta(C7))) for all independent sets with "
            "M^{1/d}>=vartheta(C7)-eps. Such a lower bound is not proved and "
            "is false without the capacity-regime/size restriction (product-code "
            "and singleton counterexamples). The Shearer TC functional depends "
            "only on the d one-coordinate marginals of I, so the global Fourier "
            "identity alone (which involves all 7^d frequencies) does not bound "
            "it from below."
        ),
    }

    result = {
        "agent": "p3-w06",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "task": "all-d entropy-Shearer theorem attempt",
        "status": "numerical",
        "candidate_id": "T4-SHEARER-TC-1118",
        "metric_name": "shearer_bregman_tc_per_coord",
        "direction": "higher_is_better",
        "finite_level_only": True,
        "theta_bound_claimed": False,
        "all_d_proof_status": {
            "exact_identity_proved_for_all_d": True,
            "clique_injection_proved_for_all_d": True,
            "desired_all_d_obstruction_proved": False,
            "missing_lower_bound_on_TC_proved": False,
            "capacity_regime_lower_bound_open": True,
            "universal_positive_lower_bound_refuted": True,
            "summary": (
                "Proved for every independent I in C7^d and every d: "
                "log M = sum_i H(U_i) - d log 2 - TC(U) <= d(log(7/2)-tau_d(I)). "
                "The missing all-d step is a capacity-regime lower bound "
                "tau_d(I) >= c > log(7/(2*vartheta(C7))); universal c>0 is "
                "refuted by I={0,2,4}^d (tau_d=0 all d) and I={0}."
            ),
        },
        "definitions": {
            "I": "independent set of C7^{boxtimes d} = Z_7^d with forbidden nonzero differences {0,+-1}^d",
            "X": "uniform random vertex of I, M=|I|",
            "V": "uniform on {0,1}^d, independent of X",
            "U": "X - V mod 7; injective map (X,V)->U on I x {0,1}^d, uniform on I-{0,1}^d of size 2^d M",
            "H": "natural logarithm entropy",
            "U_i": "i-th coordinate of U; q_{U_i}(u)=(n_i(u)+n_i(u+1))/(2M), n_i(t)=#{x in I: x_i=t}",
            "TC_U": "total correlation sum_i H(U_i)-H(U) = KL(q_U || tensor_i q_{U_i}) >= 0",
            "tau_d": "TC_U/d, the Shearer-Bregman gap per coordinate (this metric)",
            "clique_deficit": "log(7/2)-log(M)/d, equal to tau_d plus log7 - average_i H(U_i) >= tau_d",
            "c_star": "log(7/(2*vartheta(C7))); tau_d > c_star at capacity density would force M^{1/d}<vartheta(C7)",
            "gate_baseline": "(3/7)^d at d=5,6,7",
        },
        "c_star": C_STAR,
        "vartheta_C7_float64": THETA,
        "values": values,
        "gate_margin_check": gate_margin_pass,
        "per_code": per_code,
        "counterexamples_and_gap": counterexamples,
        "falsifier": (
            "Refute the exact identity by finding an independent I in C7^d with "
            "H(U) != log(M2^d) or TC(U)<0; refute the kill of the universal "
            "lower bound by finding a nonempty independent I with TC(U)>0; "
            "the all-d obstruction itself is NOT proved and would be refuted by "
            "any independent set of size > (vartheta(C7)-eps)^d for a fixed eps "
            "with tau_d <= log(7/(2*vartheta(C7)))."
        ),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
