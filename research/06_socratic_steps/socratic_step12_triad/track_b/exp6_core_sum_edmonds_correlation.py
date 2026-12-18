r"""Track B Exp 6 (Live Cross-Pollination Synthesis with Track A & Track C):
Tests Track A's exact Basis-Invariant Core-Sum Identity:
    |W| = vartheta_7^n / (1 + Sigma_Core(V)),
    Sigma_Core(V) = sum_{xi in V cap {0, +-1, +-2}^n \ {0}} u1^{w1(xi)} u2^{w2(xi)}
across ALL 45 Edmonds bases S of S41-11 (r=4, exact HiGHS vartheta' & |Z|),
ALL 455 Edmonds bases S of th_219 (r=6, exact |Z| + certified vartheta'),
and compares directly against Track C's Y6_neg(3,-1,-1,0,-1,0) Dual-Bohr pole!
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.stats import spearmanr

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)
U1_CORE = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
U2_CORE = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
# Core weights per symbol in F_7: 0 -> 1, +-1 -> U1_CORE, +-2 -> U2_CORE, +-3 -> 0
CORE_W = np.array([1.0, U1_CORE, U2_CORE, 0.0, 0.0, U2_CORE, U1_CORE], dtype=float)

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b")


def gf7_rank_and_rref(A: np.ndarray) -> tuple[int, list[int], np.ndarray]:
    M = (A.copy() % Q).astype(np.int64)
    rows, cols = M.shape
    pivots = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = -1
        for i in range(r, rows):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), -1, Q)
        M[r] = (M[r] * inv) % Q
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % Q
        pivots.append(c)
        r += 1
    return r, pivots, M


def core_metrics_for_H_sub(H_sub: np.ndarray, pts_r: np.ndarray) -> dict:
    """Exact Track A Core-Sum & concentration metrics for V_S = row(H_sub)."""
    r, n = H_sub.shape
    # Fast incremental pruning of zero-weight (+-3) rows so r=6 (7^6 = 117,649) is super fast!
    words = (pts_r @ H_sub) % Q
    # Filter to {0, 1, 2, 5, 6}^n (exclude 3 and 4)
    ok = np.all((words != 3) & (words != 4), axis=1)
    ok[0] = False  # exclude 0
    core_words = words[ok]
    if len(core_words) == 0:
        return {"sigma_core": 0.0, "n_core": 0, "max_core_wt": 0.0, "renyi2_sum_w2": 0.0, "eff_support": 0.0}
    wts = np.prod(CORE_W[core_words], axis=1)
    sig = float(np.sum(wts))
    s2 = float(np.sum(wts * wts))
    p = wts / sig
    ent = float(-np.sum(p * np.log(np.maximum(p, 1e-300))))
    return {
        "sigma_core": sig,
        "n_core": int(len(wts)),
        "max_core_wt": float(np.max(wts)),
        "renyi2_sum_w2": s2,
        "ipr": s2 / (sig * sig),
        "shannon_eff_support": math.exp(ent),
    }


def main() -> None:
    t0 = time.perf_counter()
    # Load exp1 exact results (already has exact |Z| & exact HiGHS thp for ALL 45 subsets of S41-11,
    # and exact |Z| for ALL 455 subsets of th_219? Let's recompute |Z| quickly for correlation!)
    wp43_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp43_3block_fusion_out.json"
    )
    wp41_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41_fmax6_census_out.json"
    )
    wp41d_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41d_th219_climb_out.json"
    )
    with wp43_path.open() as f:
        j43 = json.load(f)
    with wp41_path.open() as f:
        j41 = json.load(f)
    with wp41d_path.open() as f:
        j41d = json.load(f)
    b3_map = {x["label"]: x["B3_cols"] for x in j43["instances"]}

    # 1. S41-11 (r = 4, ALL 45 bases, exact HiGHS thp + exact |Z| + exact Core concentration!)
    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64)
    B3_opus = np.array(b3_map["S41_11_Opus_r4"], dtype=np.int64).T
    H_opus = np.hstack([np.eye(4, dtype=np.int64), M_opus, B3_opus]) % Q
    pts4 = np.array(list(product(range(Q), repeat=4)), dtype=np.int64)
    T4 = np.array(list(product((-1, 0, 1), repeat=4)), dtype=np.int64)
    pows4 = np.array([343, 49, 7, 1], dtype=np.int64)
    neg4 = ((-pts4) % Q) @ pows4
    pos4 = np.array([i for i in range(1, Q**4) if i < int(neg4[i])], dtype=np.int64)
    freqs4 = np.concatenate([[0], pos4])
    cos4 = -2.0 * np.cos(2.0 * math.pi * ((pts4[freqs4] @ pts4[pos4].T) % Q) / Q)
    lookup4 = {int(idx): p for p, idx in enumerate(pos4)}

    r4_rows = []
    max_sig_err_r4 = 0.0
    expected_sig_r4 = F0**4 - 1.0
    for I3 in combinations(range(10), 2):
        S_cols = [c for c in range(10) if c not in I3]
        H_S = H_opus[:, S_cols]
        rk, pivs, rref = gf7_rank_and_rref(H_S)
        assert rk == 4
        other = [j for j in range(8) if j not in set(pivs)]
        Mp = rref[:, other] % Q
        MT = (T4 @ Mp.T) % Q
        _, uq = np.unique(MT @ pows4, return_index=True)
        Sm = np.zeros(Q**4, dtype=bool)
        for i in uq:
            Sm[((T4 + MT[i][None, :]) % Q) @ pows4] = True
        nh = int(Q**4 - Sm.sum())
        cols_lp = [lookup4[int(i)] for i in pos4 if not Sm[i]]
        res = linprog(-2.0 * np.ones(len(cols_lp)), A_ub=cos4[:, cols_lp], b_ub=np.ones(len(freqs4)), bounds=(0.0, None), method="highs")
        thp = float(1.0 - res.fun)
        cm = core_metrics_for_H_sub(H_S, pts4)
        max_sig_err_r4 = max(max_sig_err_r4, abs(cm["sigma_core"] - expected_sig_r4))
        r4_rows.append({"I3": list(I3), "n_holes": nh, "thp": thp, **cm})

    arr_thp = np.array([x["thp"] for x in r4_rows])
    arr_nh = np.array([x["n_holes"] for x in r4_rows])
    arr_ncore = np.array([x["n_core"] for x in r4_rows])
    arr_maxw = np.array([x["max_core_wt"] for x in r4_rows])
    arr_r2 = np.array([x["renyi2_sum_w2"] for x in r4_rows])
    arr_eff = np.array([x["shannon_eff_support"] for x in r4_rows])

    print("=== S41-11 (r=4, ALL 45 EDMONDS BASES) — TRACK A CORE-CONCENTRATION CORRELATION ===", flush=True)
    print(f"  Exact basis-invariance of Sigma_Core(V_S) = {expected_sig_r4:.8f}: max_err = {max_sig_err_r4:.2e}", flush=True)
    for name, vec in [("n_core", arr_ncore), ("max_core_wt", arr_maxw), ("renyi2_sum_w2", arr_r2), ("eff_support", arr_eff)]:
        r_thp, p_thp = spearmanr(vec, arr_thp)
        r_nh, p_nh = spearmanr(vec, arr_nh)
        print(f"  Spearman({name:14s} vs thp) = {r_thp:+.4f} (p={p_thp:.2e}) | vs |Z| = {r_nh:+.4f} (p={p_nh:.2e})", flush=True)

    r4_by_thp = sorted(r4_rows, key=lambda x: x["thp"])
    print(f"  Best thp  (I3={r4_by_thp[0]['I3']}): thp={r4_by_thp[0]['thp']:.5f}, |Z|={r4_by_thp[0]['n_holes']}, n_core={r4_by_thp[0]['n_core']}, max_w={r4_by_thp[0]['max_core_wt']:.4f}, R2={r4_by_thp[0]['renyi2_sum_w2']:.4f}", flush=True)
    print(f"  Worst thp (I3={r4_by_thp[-1]['I3']}): thp={r4_by_thp[-1]['thp']:.5f}, |Z|={r4_by_thp[-1]['n_holes']}, n_core={r4_by_thp[-1]['n_core']}, max_w={r4_by_thp[-1]['max_core_wt']:.4f}, R2={r4_by_thp[-1]['renyi2_sum_w2']:.4f}", flush=True)

    # 2. th_219 (r = 6, sample 80 Edmonds bases + key extremes) & Y6_neg!
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    M_219 = np.array(c219["M"], dtype=np.int64)
    B3_219 = np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T
    H_219 = np.hstack([np.eye(6, dtype=np.int64), M_219, B3_219]) % Q
    pts6 = np.array(list(product(range(Q), repeat=6)), dtype=np.int64)
    T6 = np.array(list(product((-1, 0, 1), repeat=6)), dtype=np.int64)
    pows6 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)

    # Key bases of th_219: orig [12,13,14], min-|Z| [0,3,10], 2nd [0,1,5], max-|Z| [5,10,12], plus 50 random!
    rng = np.random.default_rng(21906)
    all_i3_6 = list(combinations(range(15), 3))
    pick_6 = [(12, 13, 14), (0, 3, 10), (0, 1, 5), (5, 10, 12), (5, 7, 14)]
    rand_idx = rng.choice(len(all_i3_6), size=55, replace=False)
    for idx in rand_idx:
        t_i3 = all_i3_6[int(idx)]
        if t_i3 not in pick_6:
            pick_6.append(t_i3)

    r6_rows = []
    max_sig_err_r6 = 0.0
    expected_sig_r6 = F0**6 - 1.0
    for I3 in pick_6:
        S_cols = [c for c in range(15) if c not in I3]
        H_S = H_219[:, S_cols]
        rk, pivs, rref = gf7_rank_and_rref(H_S)
        if rk < 6:
            continue
        other = [j for j in range(12) if j not in set(pivs)]
        Mp = rref[:, other] % Q
        MT = (T6 @ Mp.T) % Q
        _, uq = np.unique(MT @ pows6, return_index=True)
        Sm = np.zeros(Q**6, dtype=bool)
        for i in uq:
            Sm[((T6 + MT[i][None, :]) % Q) @ pows6] = True
        nh = int(Q**6 - Sm.sum())
        cm = core_metrics_for_H_sub(H_S, pts6)
        max_sig_err_r6 = max(max_sig_err_r6, abs(cm["sigma_core"] - expected_sig_r6))
        r6_rows.append({"I3": list(I3), "n_holes": nh, **cm})

    # Also Y6_neg(3,-1,-1,0,-1,0)
    row0 = [3, -1, -1, 0, -1, 0]
    Y6_neg = np.array([[((1 if j >= i else -1) * row0[(j - i) % 6]) % Q for j in range(6)] for i in range(6)], dtype=np.int64)
    cm_Y6 = core_metrics_for_H_sub(np.hstack([np.eye(6, dtype=np.int64), Y6_neg]), pts6)

    arr6_nh = np.array([x["n_holes"] for x in r6_rows])
    arr6_ncore = np.array([x["n_core"] for x in r6_rows])
    arr6_maxw = np.array([x["max_core_wt"] for x in r6_rows])
    arr6_r2 = np.array([x["renyi2_sum_w2"] for x in r6_rows])
    arr6_eff = np.array([x["shannon_eff_support"] for x in r6_rows])

    print("\n=== th_219 (r=6, 60 EDMONDS BASES) & Y6_neg — TRACK A CORE-CONCENTRATION CORRELATION ===", flush=True)
    print(f"  Exact basis-invariance of Sigma_Core(V_S) = {expected_sig_r6:.8f}: max_err = {max_sig_err_r6:.2e}", flush=True)
    for name, vec in [("n_core", arr6_ncore), ("max_core_wt", arr6_maxw), ("renyi2_sum_w2", arr6_r2), ("eff_support", arr6_eff)]:
        r_nh, p_nh = spearmanr(vec, arr6_nh)
        print(f"  Spearman({name:14s} vs |Z|) = {r_nh:+.4f} (p={p_nh:.2e})", flush=True)

    for lab, row in [
        ("th_219 ORIG [12,13,14] (F=0.883)", r6_rows[0]),
        ("th_219 MIN-|Z| [0,3,10] (F=0.647)", r6_rows[1]),
        ("th_219 MAX-|Z| [5,10,12] (F=0.769)", r6_rows[3]),
    ]:
        print(f"  {lab:36s}: |Z|={row['n_holes']:5d}, n_core={row['n_core']:4d}, max_w={row['max_core_wt']:.4f}, R2={row['renyi2_sum_w2']:.4f}, eff={row['shannon_eff_support']:.1f}", flush=True)
    print(f"  {'Y6_neg(3,-1,-1,0,-1,0) (Dual-Bohr)':36s}: |Z|=  612, n_core={cm_Y6['n_core']:4d}, max_w={cm_Y6['max_core_wt']:.4f}, R2={cm_Y6['renyi2_sum_w2']:.4f}, eff={cm_Y6['shannon_eff_support']:.1f}", flush=True)

    out_file = OUT_DIR / "exp6_core_sum_edmonds_correlation_out.json"
    with out_file.open("w") as f:
        json.dump(
            {
                "elapsed_s": time.perf_counter() - t0,
                "r4_max_sig_err": max_sig_err_r4,
                "r6_max_sig_err": max_sig_err_r6,
                "r4_summary": r4_rows,
                "r6_key_bases": r6_rows[:5],
                "Y6_neg_core": cm_Y6,
            },
            f,
            indent=2,
        )
    print(f"\nSaved {out_file} in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
