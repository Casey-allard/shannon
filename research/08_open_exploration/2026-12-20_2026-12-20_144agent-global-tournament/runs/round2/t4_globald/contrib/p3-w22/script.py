#!/usr/bin/env python3
"""T-4 (p3-w22): additive energy + clique coupling all-d attempt -> precise kill.

What is computed (finite-level evaluation on the CORRECTED canonical codes
d4=108, d5=367, d6=1118, d7=3670/3686):

1. Exact independence/autocorrelation audit and exact additive energy
   E_add = sum_e r(e)^2 = (1/7^d) sum_chi m(chi)^2 (integer via FFT rounding),
   plus the exact 6th-moment sum T = sum_s R_3(s)^2
   = (1/7^d) sum_chi m(chi)^3.
2. All-d analytic inequalities combining
     r(0)=M, r(e)=0 for 0 != e in W={0,+-1}^d, sum_e r(e)=M^2,
     E_add in [E_lb_window, M^3],
     T in [M^6/7^d, M^5],  E^2 <= M T,
     and the 2^d-clique bound M <= (7/2)^d.
   Exact algebra shows the additive-energy-only bound is M <= 7^d-3^d+1,
   far weaker than the clique bound; all moment inequalities are strictly
   slack at M=(7/2)^d.
3. Strengthened symmetry-reduced Fourier-cone LP over ALL exact linear
   constraints of the independent-set Fourier profile:
     mu_chi = m(chi)/M^2 in [0,1], mu_0=1,
     sum mu = 7^d/M,
     Parseval/window/clique identities,
     r(e)=0 for e in W\\{0}, r(e)>=0 for all e.
   Its finite-d optima M_LP(d) give rates 3.3177, 3.2988, 3.4214, 3.3838,
   3.4959, 3.4968, 3.4981 for d=2..8: above vartheta(C7) for every d>=4,
   climbing to 3.5 = 7/2.  The additive-energy 4th/6th moments are automatic
   functions of this Fourier profile and add no further restriction.
4. Evaluation of the normalized additive-collision diagnostic
   E_add/M^3 on the corrected codes (finite-level only).

Status: killed as an all-d route; finite computations are numerical.
No Theta(C7) bound is proved or claimed. Run with CUDA_VISIBLE_DEVICES=""
and PYTHONDONTWRITEBYTECODE=1; prints one JSON object on stdout.
"""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LOG7 = math.log(7.0)
LOG2 = math.log(2.0)
TARGET_DEFICIT = LOG7 - math.log(THETA)
TARGET_CLIQUE_SLACK = TARGET_DEFICIT - LOG2

RECORDS = [
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "kind": "txt",
        "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "kind": "txt",
        "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "name": "M1118_d6",
        "d": 6,
        "M": 1118,
        "kind": "txt",
        "rel": "runs/round1/pod4_witness/data/d6_stage25_1118.txt",
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "kind": "json",
        "rel": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "kind": "txt",
        "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    },
]

PRIOR_ART_QUERIES = [
    '"additive energy" AND "clique"',
    '"additive energy" AND "independent set"',
    '"additive energy" AND "Fourier"',
    '"sixth moment" AND "C7"',
    '"3/7" AND "clique"',
    '"collision" AND "independent set" AND "C7"',
    '"additive energy" AND "vartheta"',
    '"additive energy" AND "Cauchy-Schwarz" AND "clique"',
]

LAM = [
    3.0,
    1.0 + 2.0 * math.cos(2.0 * math.pi / 7.0),
    1.0 + 2.0 * math.cos(4.0 * math.pi / 7.0),
    1.0 + 2.0 * math.cos(6.0 * math.pi / 7.0),
]
WV = [
    4.0,
    2.0 + 2.0 * math.cos(2.0 * math.pi / 7.0),
    2.0 + 2.0 * math.cos(4.0 * math.pi / 7.0),
    2.0 + 2.0 * math.cos(6.0 * math.pi / 7.0),
]


def find_repo_root() -> Path:
    for parent in Path(__file__).resolve().parents:
        if (parent / "lakefile.toml").is_file() and (parent / "research").is_dir():
            return parent
    raise RuntimeError("cannot locate repository root")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_points(rec: dict, repo: Path, campaign: Path) -> tuple[list[tuple[int, ...]], str]:
    d = int(rec["d"])
    base = campaign if rec["rel"].startswith("runs/") else repo
    path = base / rec["rel"]
    if rec["kind"] == "txt":
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                toks = s.split()
                if len(toks) != d:
                    raise ValueError(f"bad arity line in {path}: {line!r}")
                pts.append(tuple(int(t) % 7 for t in toks))
    elif rec["kind"] == "json":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("json header mismatch")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    else:
        raise ValueError(rec["kind"])
    return pts, sha256(path)


def analyse_record(rec: dict, repo: Path, campaign: Path) -> dict:
    d = int(rec["d"])
    M = int(rec["M"])
    n = 7 ** d
    pts, digest = load_points(rec, repo, campaign)
    if len(pts) != M or len(set(pts)) != M:
        raise ValueError(f"{rec['name']}: size/uniqueness failure")
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    m = xh.real * xh.real + xh.imag * xh.imag
    sum_m = float(m.sum())
    sum_m2 = float((m * m).sum())
    sum_m3 = float((m * m * m).sum())
    parseval_ratio = sum_m / (n * M)
    if abs(parseval_ratio - 1.0) > 1e-9:
        raise ValueError(f"{rec['name']}: parseval {parseval_ratio}")

    r = np.fft.ifftn(m).real
    r_int = np.rint(r).astype(np.int64)
    r_resid = float(np.max(np.abs(r - r_int)))
    if r_resid > 1e-5 or int(r_int.min()) < 0:
        raise ValueError(f"{rec['name']}: r non-integer/negative residual {r_resid}")
    if int(r_int.sum()) != M * M:
        raise ValueError(f"{rec['name']}: sum r != M^2")
    # independence: sum_{e in {0,+-1}^d} r(e) == M
    cube_sum = 0
    for mask in range(3 ** d):
        e = []
        t = mask
        for _ in range(d):
            e.append((0, 1, 6)[t % 3])
            t //= 3
        cube_sum += int(r_int[tuple(e)])
    adjacent_pairs = cube_sum - M
    if adjacent_pairs != 0:
        raise ValueError(f"{rec['name']}: adjacent_pairs={adjacent_pairs}")

    E_int = int(np.sum(r_int * r_int))
    E_fourier = sum_m2 / n
    if abs(E_fourier - E_int) > 1e-6 * max(1, E_int):
        raise ValueError(f"{rec['name']}: E fourier/autocorr mismatch")

    # third convolution moment: R_3 = 1_I * 1_I * 1_I, FT = xh^3
    r3 = np.fft.ifftn(xh * xh * xh).real
    r3_int = np.rint(r3).astype(np.int64)
    r3_resid = float(np.max(np.abs(r3 - r3_int)))
    T_fourier = sum_m3 / n
    T_autocorr = int(np.sum(r3_int * r3_int)) if r3_resid < 1e-2 else None
    T_r3_check = (
        abs(T_fourier - T_autocorr) <= 1e-6 * max(1, T_autocorr)
        if T_autocorr is not None
        else None
    )

    # exact analytic bounds
    E_lb_window_frac = Fraction(M * M, 1) + Fraction((M * M - M) ** 2, n - 3 ** d)
    E_lb_window = float(E_lb_window_frac)
    E_cauchy_lb = M ** 4 / n
    E_ub = M ** 3
    T_lb = M ** 6 / n
    T_ub = M ** 5
    if not (E_int >= E_lb_window - 1e-6 and E_int <= E_ub + 1e-6):
        raise ValueError(f"{rec['name']}: E bounds violated")
    if not (T_fourier >= T_lb * (1 - 1e-9) and T_fourier <= T_ub * (1 + 1e-9)):
        raise ValueError(f"{rec['name']}: T bounds violated")
    if E_int * E_int > M * T_fourier * (1 + 1e-9):
        raise ValueError(f"{rec['name']}: E^2 <= M T violated")

    base = (3.0 / 7.0) ** d
    col = E_int / (M ** 3)
    return {
        "name": rec["name"],
        "d": d,
        "M": M,
        "n": n,
        "path_repo_relative": rec["rel"],
        "sha256": digest,
        "independent": True,
        "adjacent_pairs": adjacent_pairs,
        "parseval_ratio": parseval_ratio,
        "autocorr_max_rounding_residual": r_resid,
        "M_root": float(M ** (1.0 / d)),
        "M_over_theta_pow_d": float(M / (THETA ** d)),
        "M_over_clique_bound_(7/2)^d": float(M / ((3.5) ** d)),
        "E_add_exact_int": E_int,
        "E_add_fourier": E_fourier,
        "E_add_over_M3": col,
        "E_add_over_M3_exact_fraction": str(Fraction(E_int, M ** 3)),
        "baseline_(3/7)^d": base,
        "ratio_over_(3/7)^d": col / base,
        "excess_over_(3/7)^d": col - base,
        "E_add_lower_window_exact_fraction": str(E_lb_window_frac),
        "E_add_lower_window_float": E_lb_window,
        "E_add_lower_window_over_M3": E_lb_window / M ** 3,
        "E_add_actual_over_lower_window": E_int / E_lb_window,
        "E_add_lower_cauchy_M4_over_7d": E_cauchy_lb,
        "E_add_lower_cauchy_over_M3": E_cauchy_lb / M ** 3,
        "E_add_upper_M3": E_ub,
        "E_add_over_M3_upper": 1.0,
        "E_add_actual_over_upper": E_int / E_ub,
        "T_fourier": T_fourier,
        "T_autocorr_exact_int": T_autocorr,
        "T_r3_rounding_max_residual": r3_resid,
        "T_fourier_vs_autocorr_check": T_r3_check,
        "T_lower_M6_over_7d": T_lb,
        "T_upper_M5": T_ub,
        "T_over_lower": T_fourier / T_lb,
        "T_over_upper": T_fourier / T_ub,
        "E_squared_over_MT": (E_int * E_int) / (M * T_fourier),
        "bounds_all_hold": True,
    }


# --------------------------------------------------------------------------- #
# symmetry-reduced Fourier-cone LP
# --------------------------------------------------------------------------- #
def patterns(d: int) -> list[dict]:
    ps = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                n3 = d - n0 - n1 - n2
                mult = (
                    math.factorial(d)
                    // (
                        math.factorial(n0)
                        * math.factorial(n1)
                        * math.factorial(n2)
                        * math.factorial(n3)
                    )
                    * 2 ** (n1 + n2 + n3)
                )
                K = (LAM[0] ** n0) * (LAM[1] ** n1) * (LAM[2] ** n2) * (LAM[3] ** n3)
                W = (WV[0] ** n0) * (WV[1] ** n1) * (WV[2] ** n2) * (WV[3] ** n3)
                ps.append(
                    {
                        "counts": (n0, n1, n2, n3),
                        "mult": mult,
                        "K": K,
                        "W": W,
                        "inW": (n2 == 0 and n3 == 0),
                    }
                )
    return ps


def kernel_matrix(ps: list[dict], d: int) -> np.ndarray:
    """Cbar[p,q] = (1/|orbit p|) sum_{chi in p} cos(2*pi*chi.e_q/7).

    q's representative e_q has n0 zeros, n1 ones, n2 twos, n3 threes.
    """
    g = [[math.cos(2.0 * math.pi * r * s / 7.0) for r in range(4)] for s in range(4)]
    P = len(ps)
    C = np.zeros((P, P))
    for qi, q in enumerate(ps):
        m = q["counts"]
        s_list: list[int] = []
        for t in range(4):
            s_list += [t] * m[t]
        dp = {(0, 0, 0): 1.0}
        for j, s in enumerate(s_list):
            nd: dict[tuple[int, int, int], float] = {}
            for (c0, c1, c2), val in dp.items():
                c3 = j - c0 - c1 - c2
                if c0 < m[0]:
                    k = (c0 + 1, c1, c2)
                    nd[k] = nd.get(k, 0.0) + val * g[s][0]
                if c1 < m[1]:
                    k = (c0, c1 + 1, c2)
                    nd[k] = nd.get(k, 0.0) + val * g[s][1]
                if c2 < m[2]:
                    k = (c0, c1, c2 + 1)
                    nd[k] = nd.get(k, 0.0) + val * g[s][2]
                if c3 < m[3]:
                    k = (c0, c1, c2)
                    nd[k] = nd.get(k, 0.0) + val * g[s][3]
            dp = nd
        for pi, p in enumerate(ps):
            n = p["counts"]
            val = dp.get((n[0], n[1], n[2]), 0.0)
            # divide by orbit size (sign choices included in mult)
            C[pi, qi] = val / p["mult"]
    return C


def fourier_cone_lp(d: int) -> dict:
    ps = patterns(d)
    P = len(ps)
    Cbar = kernel_matrix(ps, d)
    n = 7 ** d
    p0 = next(i for i, p in enumerate(ps) if p["counts"] == (d, 0, 0, 0))
    A_eq: list[np.ndarray] = []
    b_eq: list[float] = []

    def add_eq(coeff: np.ndarray, rhs_const: float, rhs_s: float) -> None:
        row = np.zeros(P + 1)
        row[:P] = coeff
        row[-1] = rhs_s
        A_eq.append(row)
        b_eq.append(rhs_const)

    e0 = np.zeros(P + 1)
    e0[p0] = 1.0
    A_eq.append(e0)
    b_eq.append(1.0)
    # sum U = n s
    add_eq(np.ones(P), 0.0, -float(n))
    # window identity sum U K = n s
    add_eq(np.array([p["K"] for p in ps]), 0.0, -float(n))
    # clique identity sum U W = n 2^d s
    add_eq(np.array([p["W"] for p in ps]), 0.0, -float(n) * float(2 ** d))
    # r(e_q)=0 for q in W\{0}
    for qi, q in enumerate(ps):
        if q["inW"] and q["counts"] != (d, 0, 0, 0):
            add_eq(Cbar[:, qi].copy(), 0.0, 0.0)
    # r(e_q)>=0 for q not in W  ->  -Cbar[:,q] U <= 0
    A_ub = []
    b_ub = []
    for qi, q in enumerate(ps):
        if not q["inW"]:
            row = np.zeros(P + 1)
            row[:P] = -Cbar[:, qi]
            A_ub.append(row)
            b_ub.append(0.0)
    c = np.zeros(P + 1)
    c[-1] = 1.0
    bounds = [(0.0, float(p["mult"])) for p in ps] + [(0.0, None)]
    res = linprog(
        c,
        A_ub=np.array(A_ub) if A_ub else None,
        b_ub=np.array(b_ub) if b_ub else None,
        A_eq=np.array(A_eq),
        b_eq=np.array(b_eq),
        bounds=bounds,
        method="highs",
    )
    if not res.success:
        return {"d": d, "lp_success": False, "message": res.message}
    s = float(res.x[-1])
    M = 1.0 / s
    U = np.maximum(res.x[:P], 0.0)
    mults = np.array([p["mult"] for p in ps], dtype=float)
    E_lp = (M ** 4 / n) * float(np.sum(U * U / mults))
    T_lp = (M ** 6 / n) * float(np.sum(U ** 3 / (mults * mults)))
    r_over_M = (M / n) * (Cbar.T @ U)
    zero_resid = float(np.max(np.abs(r_over_M)))
    r_vals_notW = [r_over_M[qi] for qi, q in enumerate(ps) if not q["inW"]]
    E_lb_window = M * M + (M * M - M) ** 2 / (n - 3 ** d)
    return {
        "d": d,
        "lp_success": True,
        "n_patterns": P,
        "M_LP": M,
        "rate_LP": float(M ** (1.0 / d)),
        "ratio_to_theta_pow_d": float(M / (THETA ** d)),
        "ratio_to_7over2_pow_d": float(M / ((3.5) ** d)),
        "above_vartheta": bool(M > THETA ** d),
        "E_LP_over_M3": E_lp / M ** 3,
        "E_LP_over_lower_window": E_lp / E_lb_window,
        "E_LP_allowed_interval_over_M3": [1.0 / M, 1.0],
        "T_LP_over_M5": T_lp / M ** 5,
        "T_LP_over_lower_M6_over_7d": T_lp / (M ** 6 / n),
        "max_abs_r_over_M_over_all_orbits": zero_resid,
        "min_r_over_M_outside_W": float(min(r_vals_notW)) if r_vals_notW else None,
        "max_r_over_M_outside_W": float(max(r_vals_notW)) if r_vals_notW else None,
    }


def main() -> None:
    repo = find_repo_root()
    campaign = Path(__file__).resolve().parents[5]
    per_code = [analyse_record(rec, repo, campaign) for rec in RECORDS]
    by_d: dict[int, list[dict]] = {}
    for row in per_code:
        by_d.setdefault(row["d"], []).append(row)

    margin_values = {}
    for d in (4, 5, 6, 7):
        margin_values[f"d{d}"] = min(r["E_add_over_M3"] for r in by_d[d])
    baseline = {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)}
    beats = {k: bool(margin_values[k] > baseline[k] * (1 + 1e-9)) for k in margin_values}

    # slack at the clique bound M=(7/2)^d
    slack_at_clique = []
    for d in range(1, 9):
        Mc = (3.5) ** d
        n = 7 ** d
        Elb = Mc ** 2 + (Mc ** 2 - Mc) ** 2 / (n - 3 ** d)
        slack_at_clique.append(
            {
                "d": d,
                "clique_bound_(7/2)^d": Mc,
                "theta_pow_d": THETA ** d,
                "E_lb_window_over_M3_at_clique_bound": Elb / Mc ** 3,
                "E_ub_over_M3": 1.0,
                "T_lb_over_T_ub_at_clique_bound": (Mc ** 6 / n) / (Mc ** 5),
                "additive_energy_only_bound": n - 3 ** d + 1,
                "additive_bound_over_clique_bound": (n - 3 ** d + 1) / Mc,
            }
        )

    lp_rows = [fourier_cone_lp(d) for d in range(2, 9)]
    lp_ok = [r for r in lp_rows if r.get("lp_success")]

    result = {
        "agent": "p3-w22",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "assignment": "T-4 additive energy + clique coupling all-d attempt",
        "status": "killed",
        "all_d_proof_status": (
            "No all-d bound below vartheta(C7) proved. The additive-energy + "
            "6th-moment + 2^d-clique route is killed analytically and by a "
            "strengthened Fourier-cone LP: additive energy alone yields only "
            "M <= 7^d - 3^d + 1; all moment inequalities are strictly slack at "
            "the 2^d-clique scale; the LP relaxation over all exact linear "
            "Fourier constraints gives M_LP(d) > vartheta^d for d=4..8 and "
            "rate -> 3.5 = 7/2."
        ),
        "constants": {
            "vartheta_C7": THETA,
            "clique_rate_7_over_2": 3.5,
            "baseline_rate_3_over_7": 3.0 / 7.0,
            "log7": LOG7,
            "log2": LOG2,
            "target_entropy_deficit_log_7_over_theta": TARGET_DEFICIT,
            "target_clique_slack_log_7_over_2theta": TARGET_CLIQUE_SLACK,
        },
        "exact_all_d_relations": {
            "W": "{0,+-1}^d, |W|=3^d",
            "r": "r(e)=|I cap (I+e)|, r(0)=M, r(e)=0 for e in W\\{0}, r(e)>=0, sum_e r(e)=M^2",
            "E_add": "(1/7^d) sum_chi m(chi)^2 = sum_e r(e)^2",
            "T": "(1/7^d) sum_chi m(chi)^3 = sum_s R_3(s)^2, R_3=1_I*1_I*1_I",
            "window_identity": "(1/7^d) sum_chi m(chi) K(chi) = M, K(chi)=prod_j(1+2cos(2pi chi_j/7))",
            "clique_identity": "(1/7^d) sum_chi m(chi) W(chi) = 2^d M, W(chi)=prod_j(2+2cos(2pi chi_j/7))",
            "E_lower_window": "E_add >= M^2 + (M^2-M)^2/(7^d-3^d)",
            "E_lower_cauchy": "E_add >= M^4/7^d",
            "E_upper": "E_add <= M * sum r = M^3 (since r(e)<=M)",
            "T_lower": "T >= M^6/7^d (Cauchy over 7^d sums; also automatic from m(0)=M^2)",
            "T_upper": "T <= M^5 (R_3(s)<=M^2 and sum_s R_3=M^3)",
            "moment_interpolation": "E_add^2 <= M * T",
            "clique_bound": "M <= (7/2)^d from pairwise disjoint cubes a+{0,1}^d",
            "additive_only_bound": (
                "E_lb_window <= E_add <= M^3 implies M <= 7^d - 3^d + 1 for M>1; "
                "proof: M^2(M-1)[(7^d-3^d)-(M-1)] >= 0."
            ),
            "moment_slack_statement": (
                "For mu_chi=m(chi)/M^2 in [0,1] with mu_0=1 and sum mu=7^d/M, "
                "E_add=(M^4/7^d) sum mu^2 automatically lies in [M^2,M^3], and "
                "T=(M^6/7^d) sum mu^3 automatically lies in [M^6/7^d,M^5] with "
                "E^2<=M T. Hence 4th/6th moment constraints add nothing beyond "
                "0<=mu<=1 and Parseval."
            ),
        },
        "slack_at_clique_bound_table": slack_at_clique,
        "corrected_canonical_codes": per_code,
        "margin_evaluation": {
            "metric": "normalized_additive_collision_energy E_add/M^3",
            "values_min_over_staged_records_at_d": margin_values,
            "baseline_(3/7)^d": baseline,
            "beats_gate_v7_species1_baseline": beats,
            "note": (
                "Finite-level numerical values on the corrected canonical codes only. "
                "They could pass the Species-1 numeric gate but do NOT constitute an "
                "all-d theorem or a valid Theta(C7) bound; this closed route is NOT "
                "packaged as a candidate (is_candidate=false, gate_passed=false)."
            ),
        },
        "fourier_cone_lp": {
            "description": (
                "max M=1/s over symmetric Fourier profile mu_chi=m(chi)/M^2 in [0,1], "
                "mu_0=1, sum U_p=n s, mu_0=1, window/clique identities, r(e)=0 on "
                "W\\{0}, r(e)>=0 for all e. Symmetry reduction under signed coordinate "
                "permutations (orbits = multisets of |chi_j| in {0,1,2,3}). HiGHS LP, "
                "float64 (numerical)."
            ),
            "rows": lp_rows,
            "max_rate_observed": max(r["rate_LP"] for r in lp_ok),
            "theta_rate": THETA,
            "conclusion": (
                "LP optima exceed vartheta^d for d=4,5,6,7,8, with rates "
                "3.421364, 3.383816, 3.495929, 3.496770, 3.498145 climbing to 3.5; "
                "hence no inequality in this exact Fourier/additive-energy/clique "
                "family can prove M<vartheta^d. (Finite LP runs are numerical, not "
                "an all-d proof; the analytic additive-only bound and moment slacks "
                "are exact all-d statements.)"
            ),
        },
        "prior_art_queries": PRIOR_ART_QUERIES,
        "prior_art_note": (
            "Read-only FTS5 queries against memory/ARCHIVE_INDEX.sqlite on 2026-12-20. "
            "Bucket 12 is the low-order U^2/Cauchy-Schwarz additive-energy closure; "
            "p3-w03 triage records the additive energy + clique route R04 as closed as "
            "stated; p3-w18 (same T-4 round) gives the three-identity LP rates to 3.5."
        ),
        "falsifier": (
            "Exhibit an independent set in C7^{boxtimes d} with M>vartheta^d, or a "
            "valid all-d inequality in this family that lowers the LP rate below "
            "vartheta; the kill is refuted if any record integer E_add/T differs from "
            "the script's exact-integer autocorrelation values or if the analytic "
            "constant claims fail."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
