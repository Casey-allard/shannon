#!/usr/bin/env python3
"""Independent verification of k-body Shearer bounds on U = X - V (mod 7)
for staged C_7^{\\boxtimes d} record codes (d=4..7, plus d=8 bonus check).

For any independent set I subset Z_7^d, the cube-injection map
(X, V) |-> U = X - V (mod 7) on I x {0,1}^d is injective, so
H(U) = log2(|I|) + d.

Uniform k-body Shearer (Han's inequality) states:
    H(U) <= (d / k) * E_{|A|=k}[H(U_A)]
which implies the per-coordinate rate ceiling:
    |I|^(1/d) <= 2^(Hbar_k(U) / k - 1).

We cross-check two independent entropy evaluators:
  1. Separable 1D roll-averaging over the (7,)*k marginal tensor P_{X_A}.
  2. Direct enumeration of all 2^k shifts (X_A - v) mod 7.
We also verify exact 0-conflict independence for every staged record, evaluate
the stronger symmetric strong-subadditivity (Markov) ceiling, the support-size
ceiling, the non-uniform fractional Shearer LP (showing planted-product
asymmetry on d7_3670/d7_3686), and tight C_5 @ sqrt(5) calibration controls.
"""

from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[7]
OUT_DIR = Path(__file__).resolve().parent

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7_BAR = 7.0 / THETA_C7
TARGET_DEFICIT_BITS = math.log2(3.5 / THETA_C7)  # = log2(vartheta(Cbar_7)/2)
THRESHOLD_3419 = 3.419

RECORDS = [
    ("d4_108", 4, 108, "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    ("d5_367", 5, 367, "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    ("d6_1109", 6, 1109, "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ("d6_1118", 6, 1118, "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt"),
    ("d7_3670", 7, 3670, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    ("d7_3686", 7, 3686, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
    ("d8_12143", 8, 12143, "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d8_stage21_12143.txt"),
]


def load_vertices(rel_path: str) -> np.ndarray:
    p = REPO_ROOT / rel_path
    if p.suffix == ".json":
        obj = json.loads(p.read_text(encoding="utf-8"))
        arr = np.array(obj["vertices"], dtype=np.int64)
    else:
        rows = []
        for line in p.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            rows.append([int(x) for x in s.replace(",", " ").split()])
        arr = np.array(rows, dtype=np.int64)
    return arr


def verify_cube_injection_0_conflict(X: np.ndarray, n: int = 7) -> dict:
    M, d = X.shape
    if X.min() < 0 or X.max() >= n:
        raise ValueError(f"Coordinate out of range [0, {n - 1}]")
    powers = n ** np.arange(d, dtype=np.int64)
    xc = X @ powers
    if len(np.unique(xc)) != M:
        raise ValueError("Duplicate vertices in witness")
    seen = np.zeros(n**d, dtype=np.bool_)
    for v in itertools.product((0, 1), repeat=d):
        uc = ((X - np.array(v, dtype=np.int64)) % n) @ powers
        if seen[uc].any():
            raise ValueError(f"Conflict detected on shift {v}")
        seen[uc] = True
    covered = int(seen.sum())
    assert covered == M * (2**d)
    return {
        "zero_conflict": True,
        "distinct_vertices": int(M),
        "image_size_I_minus_cube": covered,
        "expected_M_times_2_pow_d": int(M * (2**d)),
    }


def marginal_entropy_conv(X: np.ndarray, cols: tuple[int, ...], n: int = 7) -> tuple[float, float, float]:
    """Method 1: separable 1D shift-average on the (n,)*k marginal tensor."""
    k = len(cols)
    M = X.shape[0]
    p_n = n ** np.arange(k, dtype=np.int64)
    counts = np.bincount(X[:, cols] @ p_n, minlength=n**k).astype(np.float64)
    P = (counts / M).reshape((n,) * k)
    for ax in range(k):
        P = 0.5 * (P + np.roll(P, -1, axis=ax))
    nz = P[P > 0.0]
    H_u = float(-(nz * np.log2(nz)).sum())
    H_supp = math.log2(int(nz.size))
    H_2 = -math.log2(float((nz * nz).sum()))
    return H_u, H_supp, H_2


def marginal_entropy_direct(X: np.ndarray, cols: tuple[int, ...], n: int = 7) -> float:
    """Method 2: direct enumeration of all 2^k shifts (X_A - v) mod n."""
    k = len(cols)
    M = X.shape[0]
    Xk = X[:, cols]
    p_n = n ** np.arange(k, dtype=np.int64)
    cu = np.zeros(n**k, dtype=np.int64)
    for v in itertools.product((0, 1), repeat=k):
        uk = (Xk - np.array(v, dtype=np.int64)) % n
        cu += np.bincount(uk @ p_n, minlength=n**k)
    assert int(cu.sum()) == M * (2**k)
    p = cu[cu > 0].astype(np.float64) / float(M * (2**k))
    return float(-(p * np.log2(p)).sum())


def solve_fractional_shearer_lp(d: int, H_map: dict[tuple[int, ...], float], max_k: int) -> dict:
    subsets = [cols for k in range(1, max_k + 1) for cols in itertools.combinations(range(d), k)]
    c = np.array([H_map[s] for s in subsets], dtype=np.float64)
    A_ub = np.zeros((d, len(subsets)), dtype=np.float64)
    for j, s in enumerate(subsets):
        for i in s:
            A_ub[i, j] = -1.0
    b_ub = -np.ones(d, dtype=np.float64)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"LP failed: {res.message}")
    active = [{"subset": list(s), "weight": float(w)} for s, w in zip(subsets, res.x) if w > 1e-9]
    return {
        "lp_H_upper_bits": float(res.fun),
        "ceil": float(2.0 ** (res.fun / d - 1.0)),
        "active_cover": active,
    }


def analyze_code(name: str, X: np.ndarray, n: int = 7, do_frac_lp: bool = True) -> dict:
    M, d = X.shape
    inj = verify_cube_injection_0_conflict(X, n=n)
    H_full = math.log2(M) + d
    H_map: dict[tuple[int, ...], float] = {}
    Hbars: dict[int, float] = {0: 0.0}
    max_dual_diff = 0.0
    levels = []

    for k in range(1, d + 1):
        H_vals, supp_vals, h2_vals = [], [], []
        for cols in itertools.combinations(range(d), k):
            if k == d:
                H_u = H_full
                H_supp = H_full
                H_2 = H_full
            else:
                H_u, H_supp, H_2 = marginal_entropy_conv(X, cols, n=n)
                # Cross-check Method 2 on all subsets for d<=6, and first subset + k<=4 for d>=7
                if (d <= 6 and k <= 5) or (k <= 4 and cols == tuple(range(k))):
                    H_dir = marginal_entropy_direct(X, cols, n=n)
                    diff = abs(H_u - H_dir)
                    if diff > max_dual_diff:
                        max_dual_diff = diff
            H_map[cols] = H_u
            H_vals.append(H_u)
            supp_vals.append(H_supp)
            h2_vals.append(H_2)

        Hbar = float(np.mean(H_vals))
        Hbars[k] = Hbar
        dH = Hbar - Hbars[k - 1]
        kl_per_coord = math.log2(n) - Hbar / k
        shearer_ceil = 2.0 ** (Hbar / k - 1.0)
        markov_H = Hbar + (d - k) * dH
        markov_ceil = 2.0 ** (markov_H / d - 1.0)
        supp_ceil = 2.0 ** (float(np.mean(supp_vals)) / k - 1.0)
        h2_ceil = 2.0 ** (float(np.mean(h2_vals)) / k - 1.0)

        entry = {
            "k": k,
            "n_subsets": len(H_vals),
            "Hbar_bits": Hbar,
            "Hmin_bits": float(np.min(H_vals)),
            "Hmax_bits": float(np.max(H_vals)),
            "dH_bits": dH,
            "kl_deficit_bits_per_coord": kl_per_coord,
            "deficit_fraction_of_vartheta_gap": kl_per_coord / math.log2(n / (2.0 * THETA_C7)) if n == 7 else None,
            "shearer_ceil": shearer_ceil,
            "shearer_ceil_min_subset": float(2.0 ** (float(np.min(H_vals)) / k - 1.0)),
            "shearer_ceil_max_subset": float(2.0 ** (float(np.max(H_vals)) / k - 1.0)),
            "markov_ssa_ceil": markov_ceil,
            "support_ceil": supp_ceil,
            "renyi2_ceil": h2_ceil,
            "TC_k_bits": (d / k) * Hbar - H_full,
        }
        if k < d:
            entry["ge_3_419"] = bool(shearer_ceil >= THRESHOLD_3419)
            entry["gt_vartheta_c7"] = bool(shearer_ceil > THETA_C7) if n == 7 else None
            entry["margin_vs_vartheta_c7"] = (shearer_ceil - THETA_C7) if n == 7 else None
            if do_frac_lp and d <= 7:
                lp = solve_fractional_shearer_lp(d, H_map, k)
                entry["frac_shearer_lp_ceil"] = lp["ceil"]
                entry["frac_shearer_lp_n_active"] = len(lp["active_cover"])
                entry["frac_shearer_lp_active"] = lp["active_cover"]
        levels.append(entry)

    proper = [e for e in levels if e["k"] < d]
    min_k_lt_d = min(proper, key=lambda e: e["shearer_ceil"])
    return {
        "name": name,
        "n": n,
        "d": d,
        "M": int(M),
        "rate": float(M ** (1.0 / d)),
        "H_U_bits": H_full,
        "injection_check": inj,
        "max_dual_method_diff_bits": float(max_dual_diff),
        "min_shearer_ceil_k_lt_d": min_k_lt_d["shearer_ceil"],
        "min_shearer_k": min_k_lt_d["k"],
        "all_k_lt_d_ge_3_419": all(e["ge_3_419"] for e in proper),
        "all_k_lt_d_gt_vartheta_c7": all(e["gt_vartheta_c7"] for e in proper) if n == 7 else None,
        "levels": levels,
    }


def main() -> None:
    record_results = []
    for name, d, exp_M, rel_path in RECORDS:
        X = load_vertices(rel_path)
        if X.shape != (exp_M, d):
            raise ValueError(f"{name}: expected ({exp_M}, {d}), got {X.shape}")
        res = analyze_code(name, X, n=7, do_frac_lp=(d <= 7))
        res["source"] = rel_path
        record_results.append(res)

    # Tight C_5 @ sqrt(5) controls
    c5_2 = np.array([[i, (2 * i) % 5] for i in range(5)], dtype=np.int64)
    c5_4 = np.array([[a[0], a[1], b[0], b[1]] for a in c5_2 for b in c5_2], dtype=np.int64)
    c5_controls = [
        analyze_code("C5_sq_M5", c5_2, n=5, do_frac_lp=True),
        analyze_code("C5_4_M25", c5_4, n=5, do_frac_lp=True),
    ]

    d4_7 = [r for r in record_results if r["d"] <= 7]
    below_3419 = []
    below_vartheta = []
    for r in record_results:
        for e in r["levels"]:
            if e["k"] < r["d"]:
                if e["shearer_ceil"] < THRESHOLD_3419:
                    below_3419.append({
                        "record": r["name"],
                        "d": r["d"],
                        "M": r["M"],
                        "k": e["k"],
                        "shearer_ceil": e["shearer_ceil"],
                        "delta_vs_3_419": e["shearer_ceil"] - THRESHOLD_3419,
                        "delta_vs_vartheta_c7": e["shearer_ceil"] - THETA_C7,
                    })
                if e["shearer_ceil"] <= THETA_C7:
                    below_vartheta.append({"record": r["name"], "k": e["k"], "shearer_ceil": e["shearer_ceil"]})

    output = {
        "constants": {
            "vartheta_C7": THETA_C7,
            "vartheta_Cbar7": THETA_C7_BAR,
            "log2_7_over_2": math.log2(3.5),
            "required_kl_deficit_bits_per_coord": TARGET_DEFICIT_BITS,
            "threshold_checked": THRESHOLD_3419,
        },
        "summary": {
            "n_records_d4_to_d7": len(d4_7),
            "n_records_total_with_d8": len(record_results),
            "all_zero_conflict_verified": all(r["injection_check"]["zero_conflict"] for r in record_results),
            "max_dual_method_diff_bits": max(r["max_dual_method_diff_bits"] for r in record_results),
            "all_d4_to_d7_k_lt_d_gt_vartheta_c7": all(r["all_k_lt_d_gt_vartheta_c7"] for r in d4_7),
            "all_d4_to_d8_k_lt_d_gt_vartheta_c7": all(r["all_k_lt_d_gt_vartheta_c7"] for r in record_results),
            "all_d4_to_d7_k_lt_d_ge_3_419": all(r["all_k_lt_d_ge_3_419"] for r in d4_7),
            "min_shearer_ceil_d4_to_d7_k_lt_d": min(r["min_shearer_ceil_k_lt_d"] for r in d4_7),
            "min_shearer_ceil_d4_to_d8_k_lt_d": min(r["min_shearer_ceil_k_lt_d"] for r in record_results),
            "records_ge_3_419_all_k_lt_d": [r["name"] for r in record_results if r["all_k_lt_d_ge_3_419"]],
            "cases_below_3_419": below_3419,
            "cases_le_vartheta_c7": below_vartheta,
        },
        "records": record_results,
        "c5_controls": c5_controls,
    }

    out_path = OUT_DIR / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")

    print("=== Uniform k-body Shearer Verification on U = X - V (mod 7) ===")
    print(f"vartheta(C_7) = {THETA_C7:.15f}, required KL deficit = {TARGET_DEFICIT_BITS:.10f} bits/coord")
    print(f"Max dual-method diff (conv vs direct 2^k shifts): {output['summary']['max_dual_method_diff_bits']:.3e} bits")
    print()
    for r in record_results:
        print(f"{r['name']} (d={r['d']}, M={r['M']}, rate={r['rate']:.6f}, 0-conflict OK):")
        for e in r["levels"]:
            if e["k"] < r["d"]:
                flag = ">=3.419" if e["ge_3_419"] else "< 3.419"
                lp_s = f" | fracLP={e['frac_shearer_lp_ceil']:.6f}" if "frac_shearer_lp_ceil" in e else ""
                print(
                    f"  k={e['k']}: Hbar={e['Hbar_bits']:.6f} | Shearer={e['shearer_ceil']:.6f} [{flag}]"
                    f" | margin_vs_theta={e['margin_vs_vartheta_c7']:+.6f}"
                    f" | MarkovSSA={e['markov_ssa_ceil']:.6f}{lp_s}"
                )
        print()
    print("C_5 tight controls:")
    for c in c5_controls:
        vals = ", ".join(f"k={e['k']}:{e['shearer_ceil']:.6f}" for e in c["levels"] if e["k"] < c["d"])
        print(f"  {c['name']} (rate={c['rate']:.6f}): {vals}")
    print()
    print(f"all_d4_to_d7_k_lt_d_gt_vartheta_c7 = {output['summary']['all_d4_to_d7_k_lt_d_gt_vartheta_c7']}")
    print(f"all_d4_to_d7_k_lt_d_ge_3_419       = {output['summary']['all_d4_to_d7_k_lt_d_ge_3_419']}")
    print(f"min_shearer_ceil_d4_to_d7_k_lt_d   = {output['summary']['min_shearer_ceil_d4_to_d7_k_lt_d']:.6f}")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
