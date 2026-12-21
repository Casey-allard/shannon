#!/usr/bin/env python3
"""Round-2 T-4 (p3-w18): all-d entropy + global Fourier/clique theorem attempt.

What this file computes (finite-level numerical evaluation of genuine all-d
quantities on the CORRECTED benchmark d4=108, d5=367, d6=1118, d7=3670/3686):

  1. exact independence audit (0 adjacent pairs) for all five records;
  2. Shannon entropy diagnostics of the uniform codeword X on I:
       H(X)=log M, marginal entropies H(X_i), pair entropies H(X_i,X_j),
       mean pairwise mutual information, total correlation,
       pair-Shearer upper bound  U_pair=(1/(d-1)) sum_{i<j} H(X_i,X_j),
       Shearer slack per coordinate  S_d=(U_pair-log M)/d  (proved >=0);
  3. all-d volume-entropy / clique margins:
       delta_d(I) = log 7 - (1/d) log M = (1/d)(d log7 - H(X))  (proved >= log2);
       m_d(I)     = log(7/2) - (1/d) log M = delta_d - log 2  (proved >= 0,
                    equivalent to the 2^d-clique bound M <= (7/2)^d via the
                    clique Parseval identity);
       target     delta_d > log(7/vartheta)  <=>  M < vartheta^d;
       target gap g_d = log(vartheta / M^{1/d}) = delta_d - log(7/vartheta);
  4. exact global Fourier identities for every record:
       (P)  (1/7^d) sum_chi m(chi)          = M
       (W)  (1/7^d) sum_chi m(chi) K(chi)   = M         [window r-sum = M]
       (C)  (1/7^d) sum_chi m(chi) W(chi)   = 2^d M     [2^d-clique Parseval]
     with m(chi)=|xhat(chi)|^2, K(chi)=prod_j (1+2cos(2pi chi_j/7)),
     W(chi)=prod_j (2+2cos(2pi chi_j/7)); plus the signed odd/even
     decomposition N_odd - N_even+ = 3^d M^2 - 7^d M and b-shell masses;
  5. the symmetry-reduced LP over the three exact Fourier identities with
     0 <= m(chi) <= M^2 (m(0)=M^2) for d=2..9: its optimum M_LP(d) is an upper
     bound on every independent set's size allowed by the identities; the
     numerical optima climb to rate ~3.5 = 7/2, i.e. the identities alone cannot
     yield rho < vartheta.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Writes output.json next to this script. Finite-level numerical only; NOT a proof
of any Theta(C7) bound. Theorem attempt and exact gaps: theorem_attempt.md.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from math import factorial
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LOG7 = math.log(7.0)
LOG2 = math.log(2.0)
TARGET_DEFICIT = LOG7 - math.log(THETA)          # log(7/vartheta)
TARGET_CLIQUE_SLACK = TARGET_DEFICIT - LOG2      # log(7/(2 vartheta))

TXT_D4 = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
TXT_D5 = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"
TXT_D7_3686 = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt"
JSON_D7_3670 = "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
REL_D6_1118 = "runs/round1/pod4_witness/data/d6_stage25_1118.txt"


def _find_root() -> Path:
    probe = Path(TXT_D4)
    for base in [HERE, *HERE.parents]:
        if (base / probe).is_file():
            return base
    raise SystemExit("cannot locate repository root")


def _find_campaign(root: Path) -> Path:
    rel = Path(REL_D6_1118)
    for base in [HERE, *HERE.parents]:
        if (base / rel).is_file():
            return base
    raise SystemExit("cannot locate campaign root")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _records(root: Path, campaign: Path) -> list[dict]:
    return [
        {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt", "path": root / TXT_D4},
        {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt", "path": root / TXT_D5},
        {"name": "M1118_d6", "d": 6, "M": 1118, "kind": "txt_comment", "path": campaign / REL_D6_1118},
        {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670", "path": root / JSON_D7_3670},
        {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt", "path": root / TXT_D7_3686},
    ]


def _load_points(rec: dict) -> list[tuple[int, ...]]:
    d = int(rec["d"])
    path = rec["path"]
    if rec["kind"] in {"txt", "txt_comment"}:
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                toks = s.split()
                if len(toks) != d:
                    raise SystemExit(f"bad coordinate line in {path}: {line!r}")
                pts.append(tuple(int(t) % 7 for t in toks))
        return pts
    if rec["kind"] == "json3670":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise SystemExit("3670 JSON seed header mismatch")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    raise SystemExit(f"unknown kind {rec['kind']!r}")


def _independence_audit(pts: list[tuple[int, ...]], d: int) -> dict:
    """Exact adjacent-pair count via FFT autocorrelation (lib/seed_io.py method)."""
    if len(set(pts)) != len(pts):
        raise SystemExit("duplicate points in code")
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    r = np.fft.ifftn(np.abs(xh) ** 2).real
    bad = 0
    for off in itertools.product((0, 1, 6), repeat=d):
        val = float(r[off])
        if abs(val - round(val)) > 1e-6:
            raise SystemExit(f"non-integer autocorrelation {val} at {off}")
        bad += int(round(val))
    bad -= len(pts)
    if bad < 0 or bad % 2:
        raise SystemExit("adjacent pair count invalid")
    return {"independent": bool(bad == 0), "adjacent_pairs": int(bad // 2)}


def _entropy(counts: list[int], total: int) -> float:
    acc = 0.0
    for c in counts:
        if c:
            p = c / total
            acc -= p * math.log(p)
    return acc


def _entropy_stats(pts: list[tuple[int, ...]], d: int) -> dict:
    m = len(pts)
    marg = [[0] * 7 for _ in range(d)]
    for p in pts:
        for i in range(d):
            marg[i][p[i]] += 1
    h_single = [_entropy(marg[i], m) for i in range(d)]
    h_pairs: list[list[float | None]] = [[None] * d for _ in range(d)]
    mi_pairs: list[list[float | None]] = [[None] * d for _ in range(d)]
    pair_vals: list[float] = []
    mi_vals: list[float] = []
    for i in range(d):
        for j in range(i + 1, d):
            joint = [[0] * 7 for _ in range(7)]
            for p in pts:
                joint[p[i]][p[j]] += 1
            h_ij = 0.0
            for a in range(7):
                for b in range(7):
                    c = joint[a][b]
                    if c:
                        q = c / m
                        h_ij -= q * math.log(q)
            mi = h_single[i] + h_single[j] - h_ij
            if abs(mi) < 1e-15:
                mi = 0.0
            h_pairs[i][j] = h_pairs[j][i] = h_ij
            mi_pairs[i][j] = mi_pairs[j][i] = mi
            pair_vals.append(h_ij)
            mi_vals.append(mi)
    h_x = math.log(m)
    c_pairs = d * (d - 1) // 2
    sum_h_pairs = math.fsum(pair_vals)
    sum_mi = math.fsum(mi_vals)
    sum_h_single = math.fsum(h_single)
    shearer_bound = sum_h_pairs / (d - 1)
    return {
        "H_X_nats": h_x,
        "H_single_nats": h_single,
        "sum_H_single_nats": sum_h_single,
        "total_correlation_nats": sum_h_single - h_x,
        "mean_pairwise_mutual_information_nats": sum_mi / c_pairs,
        "max_pairwise_mutual_information_nats": max(mi_vals),
        "pair_entropy_matrix_nats": h_pairs,
        "pair_mi_matrix_nats": mi_pairs,
        "sum_pair_entropies_nats": sum_h_pairs,
        "pair_shearer_upper_bound_nats": shearer_bound,
        "pair_shearer_slack_nats": shearer_bound - h_x,
        "pair_shearer_slack_per_coordinate_nats": (shearer_bound - h_x) / d,
        "pair_shearer_identity_residual_nats": (
            (shearer_bound - h_x) / d
            - (sum_h_single - h_x - sum_mi / (d - 1)) / d
        ),
    }


LAM = (3.0, 1.0 + 2.0 * math.cos(2.0 * math.pi / 7.0), 1.0 + 2.0 * math.cos(4.0 * math.pi / 7.0),
       1.0 + 2.0 * math.cos(6.0 * math.pi / 7.0))
WV = (4.0, 2.0 + 2.0 * math.cos(2.0 * math.pi / 7.0), 2.0 + 2.0 * math.cos(4.0 * math.pi / 7.0),
      2.0 + 2.0 * math.cos(6.0 * math.pi / 7.0))


def _fourier_stats(pts: list[tuple[int, ...]], d: int, m_size: int) -> dict:
    """Exact global Fourier identities evaluated on the record indicator."""
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    m = np.abs(xh) ** 2
    K = np.ones((7,) * d, dtype=np.float64)
    W = np.ones((7,) * d, dtype=np.float64)
    b = np.zeros((7,) * d, dtype=np.int16)
    lam7 = np.asarray([LAM[0], LAM[1], LAM[2], LAM[3], LAM[3], LAM[2], LAM[1]], dtype=np.float64)
    w7 = np.asarray([WV[0], WV[1], WV[2], WV[3], WV[3], WV[2], WV[1]], dtype=np.float64)
    for axis in range(d):
        shape = [1] * d
        shape[axis] = 7
        K = K * lam7.reshape(shape)
        W = W * w7.reshape(shape)
        is3 = np.zeros(7, dtype=np.int16)
        is3[3] = 1
        is3[4] = 1
        b = b + is3.reshape(shape)
    n = 7 ** d
    M = float(m_size)
    man = float(m.sum())
    tot2 = man
    principal = float(m[(0,) * d])
    window_lhs = float((m * K).sum())
    clique_lhs = float((m * W).sum())
    odd_mask = K < 0.0
    zero_mask = np.zeros((7,) * d, dtype=bool)
    zero_mask[(0,) * d] = True
    even_nonzero = (~odd_mask) & (~zero_mask)
    n_odd = float((m[odd_mask] * (-K[odd_mask])).sum())
    n_even_plus = float((m[even_nonzero] * K[even_nonzero]).sum())
    identity_rhs_odd = (3.0 ** d) * M * M - (7.0 ** d) * M
    b_mass_total = []
    for j in range(d + 1):
        b_mass_total.append(float(m[b == j].sum()) / tot2)
    b_mass_nonprincipal = []
    for j in range(d + 1):
        sel = (b == j) & (~zero_mask)
        b_mass_nonprincipal.append(float(m[sel].sum()) / float((tot2 - principal)))
    max_nonprincipal_amp_over_M = float(np.abs(xh[~zero_mask]).max()) / M
    return {
        "parseval_lhs_over_7dM": tot2 / ((7.0 ** d) * M),
        "principal_mass_fraction": principal / tot2,
        "window_identity_sum_mK_over_7dM": window_lhs / ((7.0 ** d) * M),
        "clique_parseval_sum_mW_over_7d_2d_M": clique_lhs / ((7.0 ** d) * (2.0 ** d) * M),
        "N_odd": n_odd,
        "N_even_plus": n_even_plus,
        "signed_window_odd_minus_even": n_odd - n_even_plus,
        "identity_rhs_3dM2_minus_7dM": identity_rhs_odd,
        "signed_window_relative_residual": (
            (n_odd - n_even_plus) - identity_rhs_odd
        ) / ((7.0 ** d) * M),
        "window_imbalance_ratio_(3/7)^d_M": (3.0 / 7.0) ** d * M,
        "b_shell_mass_fraction_total": b_mass_total,
        "b_shell_mass_fraction_nonprincipal": b_mass_nonprincipal,
        "max_nonprincipal_abs_xhat_over_M": max_nonprincipal_amp_over_M,
        "theoretical_principal_mass_fraction_over_7dM": M / (7.0 ** d),
    }


def _patterns(d: int) -> list[tuple[int, float, float, tuple[int, int, int, int]]]:
    out = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                n3 = d - n0 - n1 - n2
                mult = (
                    factorial(d)
                    // (factorial(n0) * factorial(n1) * factorial(n2) * factorial(n3))
                    * (2 ** (n1 + n2 + n3))
                )
                K = (LAM[0] ** n0) * (LAM[1] ** n1) * (LAM[2] ** n2) * (LAM[3] ** n3)
                W = (WV[0] ** n0) * (WV[1] ** n1) * (WV[2] ** n2) * (WV[3] ** n3)
                out.append((mult, K, W, (n0, n1, n2, n3)))
    return out


def _fourier_identity_lp(d: int) -> dict:
    """Max M subject to the three exact Fourier identities for a symmetric
    nonnegative spectral measure m with m(0)=M^2 and 0<=m(chi)<=M^2.

    Variables: U_p = sum_{chi of pattern p} u(chi) with u(chi)=m(chi)/M >= 0,
    and M.  Constraints:
      sum_p U_p = 7^d - M
      sum_p U_p K_p = 7^d - 3^d M
      sum_p U_p W_p = 7^d 2^d - 4^d M
      U_p <= mult_p * M
    Objective: maximize M.
    """
    pats = _patterns(d)
    n = len(pats)
    c = np.zeros(n + 1)
    c[-1] = -1.0
    Aeq = np.zeros((3, n + 1))
    beq = np.zeros(3)
    for i, (mult, K, W, _pat) in enumerate(pats):
        Aeq[0, i] = 1.0
        Aeq[1, i] = K
        Aeq[2, i] = W
    Aeq[0, -1] = 1.0
    beq[0] = 7.0 ** d
    Aeq[1, -1] = 3.0 ** d
    beq[1] = 7.0 ** d
    Aeq[2, -1] = 4.0 ** d
    beq[2] = 7.0 ** d * (2.0 ** d)
    A = np.zeros((n, n + 1))
    b_ub = np.zeros(n)
    for i, (mult, _K, _W, _pat) in enumerate(pats):
        A[i, i] = 1.0
        A[i, -1] = -float(mult)
    bounds = [(0.0, None)] * n + [(0.0, None)]
    res = linprog(c, A_ub=A, b_ub=b_ub, A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
    if not res.success:
        return {"d": d, "lp_success": False, "status": int(res.status), "message": res.message}
    mmax = float(res.x[-1])
    return {
        "d": d,
        "lp_success": True,
        "lp_max_M": mmax,
        "lp_max_rate": mmax ** (1.0 / d),
        "ratio_to_7over2_power": mmax / ((3.5) ** d),
        "ratio_to_vartheta_power": mmax / (THETA ** d),
        "n_patterns": n,
        "status": int(res.status),
    }


def main() -> int:
    root = _find_root()
    campaign = _find_campaign(root)
    per_code = []
    by_d: dict[int, list[dict]] = {}
    for rec in _records(root, campaign):
        d, m_exp = int(rec["d"]), int(rec["M"])
        pts = _load_points(rec)
        if len(pts) != m_exp or len(set(pts)) != m_exp:
            raise SystemExit(f"size/duplicate mismatch for {rec['name']}: {len(pts)}")
        M = len(pts)
        audit = _independence_audit(pts, d)
        ent = _entropy_stats(pts, d)
        fou = _fourier_stats(pts, d, M)
        delta = LOG7 - math.log(M) / d
        clique_slack = delta - LOG2
        target_gap = delta - TARGET_DEFICIT
        entry = {
            "name": rec["name"],
            "d": d,
            "M": M,
            "rate_M_root": M ** (1.0 / d),
            "source_path": str(rec["path"]),
            "source_sha256": _sha256(rec["path"]),
            "independence_audit": audit,
            "entropy": ent,
            "fourier": fou,
            "all_d_quantities": {
                "entropy_deficit_per_coordinate_delta_nats": delta,
                "entropy_clique_slack_per_coordinate_m_nats": clique_slack,
                "target_gap_beyond_vartheta_nats": target_gap,
                "target_deficit_log7_over_vartheta_nats": TARGET_DEFICIT,
                "target_clique_slack_log7_over_2vartheta_nats": TARGET_CLIQUE_SLACK,
                "beats_vartheta_rate": bool(M < THETA ** d),
            },
        }
        per_code.append(entry)
        by_d.setdefault(d, []).append(entry)

    margins = {}
    for d in sorted(by_d):
        entries = by_d[d]
        # min-rule: larger M gives smaller entropy deficit; take the min margin.
        delta_d = min(e["all_d_quantities"]["entropy_deficit_per_coordinate_delta_nats"] for e in entries)
        clique_d = min(e["all_d_quantities"]["entropy_clique_slack_per_coordinate_m_nats"] for e in entries)
        base = (3.0 / 7.0) ** d
        margins[f"d{d}"] = {
            "codes": [{"name": e["name"], "M": e["M"]} for e in entries],
            "entropy_deficit_per_coordinate_delta_nats": delta_d,
            "entropy_clique_slack_per_coordinate_m_nats": clique_d,
            "target_deficit_log7_over_vartheta_nats": TARGET_DEFICIT,
            "target_clique_slack_log7_over_2vartheta_nats": TARGET_CLIQUE_SLACK,
            "baseline_(3/7)^d": base,
            "delta_beats_gate_baseline": bool(delta_d > base),
            "clique_slack_beats_gate_baseline": bool(clique_d > base),
            "delta_above_target": bool(delta_d > TARGET_DEFICIT),
            "clique_slack_above_target": bool(clique_d > TARGET_CLIQUE_SLACK),
        }

    lp_table = [_fourier_identity_lp(d) for d in range(2, 10)]

    # entropy-side shortcuts that are FALSE, with exact record falsifiers
    d5 = next(e for e in per_code if e["name"] == "M367_d5")
    falsifiers = {
        "false_claim_1_single_coordinate_shearer": {
            "claim": "H(X) <= (1/2) sum_i H(X_i)  (would give M <= 7^{d/2} = 2.64575^d < vartheta^d)",
            "falsifier": "M367_d5",
            "H_X_nats": d5["entropy"]["H_X_nats"],
            "half_sum_H_single_nats": 0.5 * d5["entropy"]["sum_H_single_nats"],
            "deficit_nats": d5["entropy"]["H_X_nats"] - 0.5 * d5["entropy"]["sum_H_single_nats"],
            "equivalent_M_bound_7_pow_d_over_2": 7.0 ** 2.5,
            "M": 367,
        },
        "false_claim_2_pair_mi_beats_local_decay": {
            "claim": "mean_{i<j} I(X_i;X_j) > (3/7)^d for d=5,6,7 (round-1 P3-PAIRMI-KILL)",
            "falsifier": "M367_d5",
            "mean_pair_mi_nats": d5["entropy"]["mean_pairwise_mutual_information_nats"],
            "baseline_(3/7)^5": (3.0 / 7.0) ** 5,
            "deficit_nats": (3.0 / 7.0) ** 5 - d5["entropy"]["mean_pairwise_mutual_information_nats"],
            "reference": "round1 pod3 candidates_lead/P3-PAIRMI-KILL/gate_result.json",
        },
        "shearer_pair_slack_is_huge": {
            "claim": "pair-Shearer bound U_pair=(1/(d-1)) sum H(X_i,X_j) could certify M<rho^d",
            "observation": "U_pair is far above log M on every record; slack per coordinate S_d ~0.76 nats, same scale as delta and unrelated to the target 0.0535 nats/coord improvement",
            "per_code": {
                e["name"]: {
                    "U_pair_nats": e["entropy"]["pair_shearer_upper_bound_nats"],
                    "H_X_nats": e["entropy"]["H_X_nats"],
                    "slack_per_coordinate_nats": e["entropy"]["pair_shearer_slack_per_coordinate_nats"],
                }
                for e in per_code
            },
        },
    }

    out = {
        "agent": "p3-w18",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "candidate_id": "T4-ENTROPY-FOURIER",
        "assignment": "Round-2 T-4: genuine all-d theorem attempt via entropy + global Fourier/clique constraints",
        "status": "numerical only / proof attempt failed at identified gap (no all-d theorem proved; finite-level numerical evaluation of genuine all-d quantities)",
        "constants": {
            "vartheta_C7": THETA,
            "log7": LOG7,
            "log2": LOG2,
            "target_deficit_log7_over_vartheta": TARGET_DEFICIT,
            "target_clique_slack_log7_over_2vartheta": TARGET_CLIQUE_SLACK,
        },
        "corrected_benchmark": {
            "d4": "M=108 seed_d4_108.txt",
            "d5": "M=367 seed_d5_367.txt",
            "d6": "M=1118 d6_stage25_1118.txt (corrected from round-1 1109)",
            "d7": "M=3670 d7_seed_3670_chiral.json and M=3686 seed_d7_3686.txt",
        },
        "per_code": per_code,
        "margins_by_dimension": margins,
        "fourier_identity_lp_table": lp_table,
        "falsifiers_and_gaps": falsifiers,
    }
    (HERE / "output.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("T-4 p3-w18 output written to output.json")
    for d, row in margins.items():
        print(d, "delta=%.9f" % row["entropy_deficit_per_coordinate_delta_nats"],
              "clique_slack=%.9f" % row["entropy_clique_slack_per_coordinate_m_nats"],
              "baseline=%.9f" % row["baseline_(3/7)^d"])
    print("LP max rates:", [(r["d"], round(r["lp_max_rate"], 6)) for r in lp_table])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
