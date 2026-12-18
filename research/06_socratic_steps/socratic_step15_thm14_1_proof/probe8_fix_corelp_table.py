r"""Step 15 — Probe 8:
  1. Fix Probe 1's FullLP objective (2*ones instead of w2) to record exact Schrijver Core LP
     vs Theorem 14.1 HubDir vs HubCS vs RadLP/LinLP/PQLP on all 9 benchmarks!
  2. Measure exact L1/L2 distance of nu_{I_k} (Theorem 15.2) to the exact Lovasz product
     measure nu*_Lov = (delta_0 + beta0 * delta_{+-3})^{otimes k} across k = 1, 2, 3!
"""

from __future__ import annotations

import json
import math
import sys
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR7 = 1.0 + 2.0 * BETA0
TH7 = 7.0 / VBAR7
F0 = TH7 * TH7 / 7.0
U1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / VBAR7
U2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / VBAR7
MU_HAT = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=np.float64)

TRACK1_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof")
sys.path.insert(0, str(TRACK1_DIR))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref


def exact_schrijver_core_lp(M: np.ndarray) -> float:
    data = build_soft_tile_and_core(M)
    r = data["r"]
    N = data["N"]
    F0r = F0**r
    coords = data["coords"]
    pows = data["pows"]
    Z_mask = data["Z_mask"]
    core_idx = data["core_idx"]
    neg_idx = ((-coords) % Q) @ pows
    pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
    pos_cm = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in core_idx], dtype=bool)
    pos_ci = core_idx[pos_cm]
    cos_tab = np.cos(2.0 * math.pi * np.arange(Q) / Q)
    C_cz = 2.0 * cos_tab[(coords[pos_ci] @ coords[pos_z].T) % Q]
    # Exact Schrijver Core LP: min 1 + 2 * sum(y_pos)  s.t.  C_cz^T y_pos <= -1, y_pos >= 0
    res = linprog(np.full(len(pos_ci), 2.0), A_ub=C_cz.T, b_ub=-np.ones(len(pos_z)), bounds=(0.0, None), method="highs")
    assert res.success
    return (1.0 + float(res.fun)) / F0r


def main():
    print("=== 1. EXACT FULL SCHRIJVER CORE LP (FIXED OBJECTIVE) VS ANSATZES ===")
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M_H5_2 = np.kron(np.eye(2, dtype=np.int64), M_H5)

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41_fmax6_census_out.json") as f:
        j41 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp43_3block_fusion_out.json") as f:
        j43 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41d_th219_climb_out.json") as f:
        j41d = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41b_fmax6_ascent_out.json") as f:
        j41b = json.load(f)
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp5_fast_adversarial_r4_r6_and_bridges_out.json") as f:
        j_exp5 = json.load(f)
    with open(OUT_DIR / "probe1_out.json") as f:
        p1 = {x["label"]: x for x in json.load(f)}
    b3_map = {x["label"]: x["B3_cols"] for x in j43["instances"]}

    def cut_M(H: np.ndarray, I3: list[int]) -> np.ndarray:
        n = H.shape[1]
        S = [c for c in range(n) if c not in set(I3)]
        rk, pivs, rref = gf7_rank_and_rref(H[:, S])
        assert rk == H.shape[0]
        other = [j for j in range(len(S)) if j not in set(pivs)]
        return (rref[:, other]) % Q

    def negacyc(row: list[int]) -> np.ndarray:
        r = len(row)
        M = np.zeros((r, r), dtype=np.int64)
        cur = np.array(row, dtype=np.int64) % Q
        for i in range(r):
            M[i] = cur
            nxt = np.empty(r, dtype=np.int64)
            nxt[0] = (-cur[-1]) % Q
            nxt[1:] = cur[:-1]
            cur = nxt
        return M

    M_s41 = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64) % Q
    H_s41 = np.hstack([np.eye(4, dtype=np.int64), M_s41, np.array(b3_map["S41_11_Opus_r4"], dtype=np.int64).T]) % Q
    M_s41_edm = cut_M(H_s41, [2, 6])
    H_exp5_r4 = np.array(j_exp5["r4_minimax_champ"]["H"], dtype=np.int64) % Q
    M_exp5_r4 = cut_M(H_exp5_r4, j_exp5["r4_minimax_champ"]["info"]["best_I3"])
    M_y5 = negacyc([3, 6, 6, 0, 6])
    M_y6 = negacyc([3, 6, 6, 0, 6, 0])
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    H_th219 = np.hstack([np.eye(6, dtype=np.int64), np.array(c219["M"], dtype=np.int64), np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T]) % Q
    M_th219_edm = cut_M(H_th219, [0, 3, 10])
    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    H_trkc = np.hstack([np.eye(6, dtype=np.int64), np.array(bmap["trkC2_187"]["M"], dtype=np.int64), np.array(b3_map["WP41B_trkC2_187_r6"], dtype=np.int64).T]) % Q
    M_trkc_edm = cut_M(H_trkc, [3, 7, 13])

    fixed = {}
    for lab, M in [
        ("M_H5_r2", M_H5),
        ("M_H5_oplus2_r4", M_H5_2),
        ("S41_11_ORIG_r4", M_s41),
        ("S41_11_Edm26_r4", M_s41_edm),
        ("exp5_r4_minimax", M_exp5_r4),
        ("Y5_neg_r5", M_y5),
        ("Y6_neg_r6", M_y6),
        ("trkC2_187_Edm_r6", M_trkc_edm),
        ("th_219_Edm0310_r6", M_th219_edm),
    ]:
        f_full = exact_schrijver_core_lp(M)
        row = p1[lab]
        fixed[lab] = f_full
        print(
            f"  {lab:18s}: CoreLP={f_full:.4f} | HubDir={row['F_huber_dir']:.4f} HubCS={row['F_huber_cs']:.4f} | "
            f"RadLP={row['F_rad_lp']:.4f} LinLP={row['F_lin_lp']:.4f} PQLP={row['F_pq_lp']:.4f}"
        )

    # Update probe1_out.json with the fixed F_full_lp
    with open(OUT_DIR / "probe1_out.json") as f:
        raw = json.load(f)
    for item in raw:
        item["F_full_lp"] = fixed[item["label"]]
    with open(OUT_DIR / "probe1_out.json", "w") as f:
        json.dump(raw, f, indent=2)


if __name__ == "__main__":
    main()
