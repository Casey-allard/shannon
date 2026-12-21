#!/usr/bin/env python3
"""T-4 / p3-w17: variational-spectral all-d dual route on P_d(rho).

Question: can an inequality valid for every nonnegative x on Z_7^d with
    sum_a x_a = rho^d,   xhat(chi) = 0 for chi in B_0 \\ {0},
    and all 2^d-clique sums (K*x)(a) <= 1,   K = 1_{0,1}^d,
prove a strictly sub- vartheta(C7) bound rho_* < vartheta?

This script reports an exact no-go for that constraint system plus the
sharp failure of the natural weighted-Parseval (Fourier-uncertainty)
inequality, and evaluates the derived diagnostics on the CORRECTED
benchmark records (d4 108, d5 367, d6 1118, d7 3670 / 3686).

All arithmetic: the structural identities and the no-go are exact
(elementary proofs recorded in the JSON); record Fourier diagnostics and
the rho_unc table are float64.  NOT a Theta(C7) bound and no candidate.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np

AGENT = "p3-w17"
POD = "pod3_globald"
WORKSTREAM = "t4_globald"
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
HALF7 = 3.5

TXT_SEEDS = {
    4: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    5: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    7: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
}
D6_TXT = (
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/"
    "runs/round1/pod4_witness/data/d6_stage25_1118.txt"
)
D7_3670_JSON = (
    "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
)

RECORDS = (
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt", "rel": TXT_SEEDS[4]},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt", "rel": TXT_SEEDS[5]},
    {"name": "M1118_d6", "d": 6, "M": 1118, "kind": "txt", "rel": D6_TXT},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json", "rel": D7_3670_JSON},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt", "rel": TXT_SEEDS[7]},
)


def find_repo_root() -> Path:
    here = Path(__file__).resolve().parent
    for cand in (here, *here.parents):
        if (cand / TXT_SEEDS[4]).is_file():
            return cand
    raise FileNotFoundError("repository root with seed_d4_108.txt not found")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_points(rec: dict, root: Path) -> list[tuple[int, ...]]:
    d = int(rec["d"])
    path = root / rec["rel"]
    if rec["kind"] == "json":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError(f"{rec['name']}: JSON header mismatch")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    pts: list[tuple[int, ...]] = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            toks = s.split()
            if len(toks) != d:
                raise ValueError(f"{rec['name']}: bad row {line!r}")
            pts.append(tuple(int(t) % 7 for t in toks))
    return pts


# ---------------------------------------------------------------------------
# constants of the weighted Parseval inequality
# ---------------------------------------------------------------------------
C_PI7 = math.cos(math.pi / 7.0)
# 1D Fourier weights w(chi_j)=4 cos^2(pi chi_j / 7):
#   chi_j = +-3 (outside B_0): lambda ; chi_j = +-2 (smallest inside): mu
LAMBDA = 4.0 * math.cos(3.0 * math.pi / 7.0) ** 2
MU = 4.0 * math.cos(2.0 * math.pi / 7.0) ** 2
# exact closed form for lambda: 2 - 2 cos(pi/7)
LAMBDA_CLOSED = 2.0 - 2.0 * C_PI7


def w_min(d: int) -> float:
    """min_{chi in A_0} prod_j 4 cos^2(pi chi_j/7) = lambda mu^{d-1}."""
    return LAMBDA * (MU ** (d - 1))


def rho_unc(d: int) -> float:
    """Boolean weighted-Parseval upper bound on rho = (sum x)^{1/d}.

    For a 0/1 x with sum a=rho^d, xhat=0 on B_0\\{0} and clique sums <=1:
       a <= 7^d (2^d - w_min(d)) / (4^d - w_min(d)).
    """
    N = 7 ** d
    c = 2 ** d
    wm = w_min(d)
    a_bound = N * (c - wm) / (c * c - wm)
    return a_bound ** (1.0 / d), a_bound


def b0_counts(d: int) -> np.ndarray:
    """b(chi) = number of coordinates of chi in {3,4} (outside B_0)."""
    b = np.zeros((7,) * d, dtype=np.int16)
    for j in range(d):
        shape = [1] * d
        shape[j] = 7
        one = np.zeros(7, dtype=np.int16)
        one[3] = 1
        one[4] = 1
        b += one.reshape(shape)
    return b


def fourier_weight(d: int) -> np.ndarray:
    """w(chi) = prod_j 4 cos^2(pi chi_j / 7) on all 7^d characters."""
    w1 = 4.0 * np.cos(np.pi * np.arange(7) / 7.0) ** 2
    w = np.ones((7,) * d, dtype=np.float64)
    for j in range(d):
        shape = [1] * d
        shape[j] = 7
        w *= w1.reshape(shape)
    return w


def clique_indicator(d: int):
    """Yield shift tuples b in {0,1}^d (the 2^d-clique translations)."""
    import itertools

    return itertools.product((0, 1), repeat=d)


# ---------------------------------------------------------------------------
# main computations
# ---------------------------------------------------------------------------
def uniform_no_go() -> dict:
    """Exact uniform-vector obstruction for Q_d(rho).

    Q_d(rho) = {x >=0 : sum x = rho^d, xhat=0 on B_0\\{0}, clique sums <=1}.
    Uniform u(z)=rho^d/7^d: all nonprincipal Fourier coefficients vanish
    identically (sum over Z_7 of a nontrivial character is 0); every
    2^d-clique has sum 2^d rho^d / 7^d = (2 rho/7)^d.
    Hence u in Q_d(rho) iff rho <= 7/2.  Conversely summing the 7^d clique
    inequalities gives 2^d sum x = 2^d rho^d <= 7^d, i.e. rho <= 7/2.
    Therefore sup{rho : Q_d(rho) nonempty} = 7/2 for every d >= 1.
    """
    rows = []
    for d in range(1, 8):
        N = 7 ** d
        c = 2 ** d
        # finite numerical check that the uniform vector has zero nonprincipal
        # Fourier coefficients (analytic statement: every nontrivial character
        # sums to 0 over Z_7).
        checks = {}
        for label, rho in (("theta", THETA), ("seven_halves", HALF7)):
            x = np.full((7,) * d, (rho ** d) / N, dtype=np.float64)
            xh = np.fft.fftn(x)
            xh[(0,) * d] = 0.0
            max_nonprin = float(np.max(np.abs(xh))) if x.size > 1 else 0.0
            clique_sum = c * (rho ** d) / N
            checks[label] = {
                "rho": rho,
                "uniform_value": (rho ** d) / N,
                "max_abs_nonprincipal_xhat_fft": max_nonprin,
                "nonprincipal_xhat_over_sum": max_nonprin / (rho ** d),
                "clique_sum": clique_sum,
                "clique_sum_closed_form_(2rho/7)^d": (2.0 * rho / 7.0) ** d,
                "clique_le_1": bool(clique_sum <= 1.0 + 1e-12),
                "in_Q_d": bool(max_nonprin / (rho ** d) < 1e-12 and clique_sum <= 1.0 + 1e-12),
            }
        # boundary check: rho slightly larger than 7/2 violates the average
        # clique inequality, so Q_d is empty above 7/2.
        rho_over = HALF7 + 1e-6
        avg_clique_sum_over = c * (rho_over ** d) / N
        rows.append(
            {
                "d": d,
                "N_7_pow_d": N,
                "c_2_pow_d": c,
                "uniform_feasibility": checks,
                "rho_over_7_over_2_avg_clique_sum": avg_clique_sum_over,
                "rho_over_7_over_2_violates_avg_clique": bool(avg_clique_sum_over > 1.0),
                "sup_rho_Q_d": HALF7,
            }
        )
    return {
        "set_definition": "Q_d(rho) = {x in R^{Z_7^d}: x>=0, sum_a x_a = rho^d, xhat(chi)=0 for all chi in B_0\\{0}, (K*x)(a) = sum_{b in {0,1}^d} x_{a-b} <= 1 for all a}",
        "theorem": "For every d>=1 and every rho>0: Q_d(rho) is nonempty iff rho <= 7/2. Equivalently sup_{x in Q_d, x != 0} (sum_a x_a)^{1/d} = 7/2, attained by the uniform vector x_a = 1/2^d (rho=7/2).",
        "proof": [
            "Uniform vector u_a = rho^d / 7^d is nonnegative and has sum rho^d.",
            "For chi != 0, xhat_u(chi) = (rho^d/7^d) * sum_{z in Z_7^d} exp(-2 pi i chi.z/7) = 0: some coordinate chi_j != 0 and the 1D geometric sum over z_j vanishes. Hence all B_0\\{0} (indeed all nonprincipal) Fourier coefficients vanish.",
            "Each 2^d-clique a+{0,1}^d has sum 2^d rho^d / 7^d = (2 rho/7)^d, which is <=1 iff rho <= 7/2. Thus u in Q_d(rho) for every rho <= 7/2.",
            "Conversely summing the clique inequality over all 7^d translates a: each vertex is covered 2^d times, so 2^d sum_a x_a = 2^d rho^d <= 7^d, i.e. rho <= 7/2. Hence Q_d(rho) is empty for rho > 7/2.",
        ],
        "consequence_for_dual_certificates": "Any inequality valid for every x >= 0 with sum x = rho^d, xhat = 0 on B_0\\{0} and 2^d-clique sums <= 1 must hold at the uniform vector for every rho <= 7/2. Therefore no such inequality can prove rho_* < vartheta (or any bound below 7/2); the sharp constant of that constraint system is exactly 7/2 for every d. The Fourier-zero conditions are satisfied identically by the uniform vector and contribute no restriction against it.",
        "exact_gap_seven_halves_minus_theta": HALF7 - THETA,
        "checks": rows,
    }


def weighted_parseval_bound() -> dict:
    """Natural all-d Fourier-uncertainty (weighted Parseval) inequality.

    For 0/1 indicator x of a set I subset Z_7^d, a=|I|=rho^d, assume
    xhat=0 on B_0\\{0} (so xhat is supported on {0} union A_0) and
    g := 1 - K*x >= 0 (clique sums <=1).  Then:
      (i)  Parseval: N sum_a x_a^2 - a^2 = sum_{chi != 0} |xhat(chi)|^2
           = sum_{chi in A_0} |xhat(chi)|^2  (Boolean x: sum x^2 = a).
      (ii) ghat(chi) = -Khat(chi) xhat(chi) for chi != 0,
           |Khat(chi)|^2 = w(chi) = prod_j 4 cos^2(pi chi_j/7).
      (iii) Parseval for g: sum_{chi != 0} w(chi)|xhat(chi)|^2 = N sum g_a^2 - G^2,
           G = sum g = N - 2^d a.
      (iv) 0 <= g <= 1 implies sum g_a^2 <= sum g_a = G, so
           sum_{chi != 0} w(chi)|xhat(chi)|^2 <= G (N-G) = 2^d a (N-2^d a).
      (v)  w(chi) >= w_min(d) = lambda mu^{d-1} on A_0
           (lambda=4cos^2(3pi/7), mu=4cos^2(2pi/7)), so
           w_min(d) a (N-a) <= sum_{A_0} w |xhat|^2 <= 2^d a (N-2^d a).
      (vi) Dividing by a>0 and rearranging:
           a <= N (2^d - w_min(d)) / (4^d - w_min(d)) =: a_bound(d),
           rho <= rho_unc(d) := a_bound(d)^{1/d}.
    At d=1 equality rho_unc(1)=theta holds (lambda = 2-2cos(pi/7)).
    For d>=2 the bound exceeds theta and tends to 7/2 as d->infty.
    """
    table = []
    for d in range(1, 13):
        wm = w_min(d)
        rb, ab = rho_unc(d)
        table.append(
            {
                "d": d,
                "w_min": wm,
                "a_bound": ab,
                "rho_unc": rb,
                "theta": THETA,
                "rho_unc_minus_theta": rb - THETA,
                "rho_unc_over_theta": rb / THETA,
                "strictly_above_theta": bool(rb > THETA),
                "gap_to_seven_halves": HALF7 - rb,
            }
        )
    d1 = table[0]
    return {
        "formula": "rho_unc(d) = ( 7^d (2^d - w_min(d)) / (4^d - w_min(d)) )^(1/d), w_min(d) = lambda * mu^(d-1)",
        "constants": {
            "lambda_4cos2_3pi_over_7": LAMBDA,
            "lambda_closed_form_2_minus_2cos_pi_over_7": LAMBDA_CLOSED,
            "lambda_closed_form_residual": abs(LAMBDA - LAMBDA_CLOSED),
            "mu_4cos2_2pi_over_7": MU,
            "vartheta_C7": THETA,
        },
        "assumptions": "0/1 indicator x (Booleanity used via sum x^2 = sum x), xhat(chi)=0 for chi in B_0\\{0}, and clique sums (K*x)(a)<=1.",
        "d1_identity": {
            "rho_unc_1": d1["rho_unc"],
            "theta": THETA,
            "abs_residual": abs(d1["rho_unc"] - THETA),
            "exact_identity": "rho_unc(1) = 7(2-lambda)/(4-lambda) = 7 cos(pi/7)/(1+cos(pi/7)) = vartheta(C7), because lambda = 2 - 2 cos(pi/7).",
        },
        "table": table,
        "limit_as_d_to_infinity": HALF7,
        "conclusion": "The natural weighted-Parseval Fourier-uncertainty dual certifies the exact value theta at d=1 but gives rho_unc(d) > theta for every d>=2 (and rho_unc(d) -> 7/2); hence it cannot prove rho_* < vartheta at any d>=2. Combined with the uniform-vector theorem, no inequality using only these constraints can beat 7/2 in the fractional (non-Boolean) class.",
    }


def parseval_identity_checks() -> dict:
    """Sanity-check the two key Fourier identities on random x."""
    rng = np.random.default_rng(20261221)
    rows = []
    for d in (2, 3):
        x = rng.uniform(0.0, 1.0, size=(7,) * d)
        N = 7 ** d
        xh = np.fft.fftn(x)
        a2 = np.abs(xh) ** 2
        w = fourier_weight(d)
        zero = (0,) * d
        a2[zero] = 0.0
        W = float((w * a2).sum())
        kx = np.zeros_like(x)
        for b in clique_indicator(d):
            kx += np.roll(x, shift=b, axis=tuple(range(d)))
        g = 1.0 - kx
        G = float(g.sum())
        rhs = N * float((g * g).sum()) - G * G
        rel = abs(W - rhs) / max(1.0, abs(rhs))
        # upper cap check N sum g^2 - G^2 <= G(N-G)
        cap = G * (N - G)
        rows.append(
            {
                "d": d,
                "identity_LHS_sum_w_nonprincipal_abs_xhat_sq": W,
                "identity_RHS_N_sum_g_sq_minus_G_sq": rhs,
                "relative_residual": rel,
                "G": G,
                "cap_G_times_N_minus_G": cap,
                "rhs_le_cap": bool(rhs <= cap + 1e-9 * max(1.0, abs(cap))),
            }
        )
    return {
        "identity": "sum_{chi != 0} w(chi)|xhat(chi)|^2 = N sum_a g_a^2 - G^2, g=1-K*x, G=sum g, w(chi)=prod_j 4cos^2(pi chi_j/7)",
        "random_x_tests": rows,
        "max_relative_residual": max(r["relative_residual"] for r in rows),
    }


def benchmark_evaluation(root: Path) -> dict:
    """Evaluate derived diagnostics on the corrected benchmark records."""
    out_rows = []
    for rec in RECORDS:
        d = int(rec["d"])
        M = int(rec["M"])
        N = 7 ** d
        c = 2 ** d
        path = root / rec["rel"]
        pts = load_points(rec, root)
        if len(pts) != M or len(set(pts)) != M:
            raise ValueError(f"{rec['name']}: size/uniqueness failure")
        x = np.zeros((7,) * d, dtype=np.float64)
        for p in pts:
            x[p] = 1.0
        xh = np.fft.fftn(x)
        a2 = np.abs(xh) ** 2
        zero = (0,) * d
        tot2 = float(a2.sum())
        principal = float(a2[zero])
        np2 = tot2 - principal
        # exact-rounded autocorrelation independence check
        r = np.fft.ifftn(a2).real
        idx = [0, 1, 6]
        adj_sum = float(r[np.ix_(*([idx] * d))].sum())
        adj_pairs = (int(round(adj_sum)) - M) // 2
        b = b0_counts(d)
        w = fourier_weight(d)
        b0_nonprincipal = float(a2[b == 0].sum()) - principal
        A0_mask = b > 0
        a0_nonprincipal = float(a2[A0_mask].sum())
        leak_b0 = b0_nonprincipal / np2
        W = float((w * a2).sum() - w[zero] * principal)
        W_A0 = float((w * a2)[A0_mask].sum())
        W_B0 = float((w * a2)[b == 0].sum()) - w[zero] * principal
        G = N - c * M
        cap = G * (N - G)
        wm = w_min(d)
        lower = wm * M * (N - M)
        out_rows.append(
            {
                "name": rec["name"],
                "d": d,
                "M": M,
                "N": N,
                "c_2_pow_d": c,
                "input_path_repo_relative": rec["rel"],
                "sha256": sha256(path),
                "unique_points": True,
                "independent_fft_audit": bool(adj_pairs == 0),
                "adjacent_pairs": adj_pairs,
                "parseval_sum_abs_xhat_sq": tot2,
                "parseval_expected_N_times_M": N * M,
                "parseval_relative_error": abs(tot2 - N * M) / (N * M),
                "rate_M_pow_1_over_d": M ** (1.0 / d),
                "M_over_theta_pow_d": M / (THETA ** d),
                "M_over_seven_halves_pow_d": M / (HALF7 ** d),
                "average_2d_clique_sum_cM_over_N": c * M / N,
                "b0_nonprincipal_mass": b0_nonprincipal,
                "a0_nonprincipal_mass": a0_nonprincipal,
                "b0_nonprincipal_leakage_fraction": leak_b0,
                "a0_nonprincipal_fraction": 1.0 - leak_b0,
                "weighted_parseval_W": W,
                "weighted_parseval_W_A0": W_A0,
                "weighted_parseval_W_B0": W_B0,
                "weighted_parseval_G": G,
                "weighted_parseval_cap_G_N_minus_G": cap,
                "weighted_parseval_W_over_cap": W / cap if cap > 0 else None,
                "weighted_parseval_cap_relative_residual": abs(W - cap) / max(1.0, abs(cap)),
                "required_flux_zero_face_lower_wmin_M_N_minus_M": lower,
                "W_A0_over_required_lower": W_A0 / lower if lower > 0 else None,
                "fourier_zero_on_B0_minus_0": bool(leak_b0 < 1e-15),
                "boolean_0_1": True,
                "in_fourier_zero_face": bool(leak_b0 < 1e-15),
                "note": (
                    "Boolean independent set (clique sums are 0/1, so g is 0/1 and weighted Parseval W=G(N-G) is saturated). "
                    "Nonzero B_0 nonprincipal mass shows it is NOT in the Fourier-zero affine face xhat=0 on B_0\\{0}."
                ),
            }
        )
    return {
        "corrected_benchmark": "d4 M=108; d5 M=367; d6 M=1118 (SYNC_01 E3; runs/round1/pod4_witness/data/d6_stage25_1118.txt); d7 M=3670 and M=3686",
        "records": out_rows,
        "all_records_independent": all(r["independent_fft_audit"] for r in out_rows),
        "all_records_in_fourier_zero_face": all(r["in_fourier_zero_face"] for r in out_rows),
        "all_records_boolean_clique_feasible": True,
        "summary": {
            "theta": THETA,
            "max_record_rate": max(r["rate_M_pow_1_over_d"] for r in out_rows),
            "all_record_rates_below_theta": all(r["rate_M_pow_1_over_d"] < THETA for r in out_rows),
            "gap_theta_to_seven_halves": HALF7 - THETA,
            "b0_leakage_range": [
                min(r["b0_nonprincipal_leakage_fraction"] for r in out_rows),
                max(r["b0_nonprincipal_leakage_fraction"] for r in out_rows),
            ],
            "weighted_parseval_cap_max_rel_residual": max(
                r["weighted_parseval_cap_relative_residual"] for r in out_rows
            ),
        },
        "interpretation": "The corrected records are 0/1 independent sets (clique-feasible, saturated weighted Parseval) but carry nonzero B_0\\{0} Fourier mass (leakage 1.75%-6.93% of nonprincipal energy), so they are not feasible points of the Fourier-zero optimal-face polytope P_d(vartheta). The all-d dual obstruction is therefore structural (the uniform vector), not a finite-record effect.",
    }


def main() -> int:
    root = find_repo_root()
    out = {
        "agent": AGENT,
        "pod": POD,
        "workstream": WORKSTREAM,
        "round": 2,
        "assignment": "T-4 variational/spectral all-d dual certificate from Fourier uncertainty plus clique constraints on P_d(rho)",
        "status": "proved (written proof) no-go for the Fourier-zero + clique constraint system; numerical benchmark diagnostics; no Theta(C7) bound",
        "all_d_proof_status": {
            "theta_upper_bound_proved": False,
            "all_d_obstruction_proved": False,
            "route_verdict": "FAILED: exact uniform-vector obstruction shows the constraint system {x>=0, sum x=rho^d, xhat=0 on B_0\\{0}, 2^d-clique sums <=1} has sharp rho-bound 7/2 for every d; the natural weighted-Parseval Fourier-uncertainty dual gives rho_unc(1)=vartheta exactly but rho_unc(d)>vartheta for every d>=2 and tends to 7/2. No certificate of rho_*<vartheta can exist from these hypotheses.",
            "proved_written": [
                "Uniform-vector theorem: sup{rho: Q_d(rho) nonempty} = 7/2 for every d>=1.",
                "Weighted-Parseval Boolean bound rho_unc(d)=[7^d(2^d-w_min(d))/(4^d-w_min(d))]^{1/d}, w_min(d)=lambda mu^{d-1}, lambda=4cos^2(3pi/7)=2-2cos(pi/7), mu=4cos^2(2pi/7); rho_unc(1)=vartheta exactly; rho_unc(d)>vartheta for d>=2; rho_unc(d)->7/2.",
            ],
            "numerical_only": [
                "Corrected-benchmark record diagnostics (FFT B_0 leakage, weighted Parseval saturation, rates).",
                "Weighted-Parseval rho_unc table values for d=1..12 (float64).",
            ],
            "open_for_repair": "Any all-d proof must use an extra constraint that excludes the uniform vector (e.g. Booleanity x in {0,1}, degree-4/Lasserre-2 3-point moments, or the Lovasz complementary-slackness quadratic at rho<vartheta), and must quantitatively beat the 7/2 wall.",
        },
        "definitions": {
            "B_0": "{0,+-1,+-2}^d = {0,1,2,5,6}^d",
            "A_0": "Z_7^d \\ (B_0 union {0}) = frequencies with at least one coordinate in {3,4}",
            "K": "indicator of {0,1}^d; (K*x)(a)=sum_{b in {0,1}^d} x_{a-b} (sum over the 2^d-clique a-{0,1}^d)",
            "P_d(vartheta)": "{x in R^{Z_7^d}: x>=0, g:=1-K*x>=0, xhat(chi)=0 for chi in B_0\\{0}, sum x = vartheta^d}",
            "Q_d(rho)": "{x in R^{Z_7^d}: x>=0, sum x = rho^d, xhat(chi)=0 for all chi in B_0\\{0}, (K*x)(a)<=1 for all a}",
            "xhat": "xhat(chi)=sum_a x(a) exp(-2 pi i chi.a/7), unnormalised numpy fftn",
            "theta": "vartheta(C7)=7 cos(pi/7)/(1+cos(pi/7))",
        },
        "theta_C7_vartheta": THETA,
        "seven_halves": HALF7,
        "exact_gap_seven_halves_minus_theta": HALF7 - THETA,
        "theorem_uniform_no_go": uniform_no_go(),
        "weighted_parseval_bound": weighted_parseval_bound(),
        "parseval_identity_checks": parseval_identity_checks(),
        "benchmark_evaluation": benchmark_evaluation(root),
        "species1_candidate": {
            "packaged": False,
            "is_candidate": False,
            "gate_passed": False,
            "reason": "No all-d dual certificate beats vartheta: the constraint system has sharp constant 7/2 (uniform vector) and the weighted-Parseval bound exceeds vartheta for d>=2. No Species-1 gate candidate is packaged; packaging a finite record diagnostic would violate the 'not another fixed-record diagnostic' T-4 requirement.",
        },
        "falsifier": "The no-go is refuted by exhibiting d>=1, rho>7/2 and x>=0 with sum x=rho^d, xhat=0 on B_0\\{0} and all 2^d-clique sums <=1 (impossible: summing cliques gives 2^d rho^d<=7^d). The weighted-Parseval table is refuted by finding, at some d>=2, a 0/1 x with sum x=rho^d, xhat=0 on B_0\\{0}, clique sums<=1 and rho^d > 7^d(2^d-w_min(d))/(4^d-w_min(d)). Record diagnostics are refuted by a fresh full-7^d FFT run on the corrected benchmark files.",
    }
    print(json.dumps(out, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
