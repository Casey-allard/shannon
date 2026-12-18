#!/usr/bin/env python3
"""
Stage 36 Track 36-T3 Beat-1 Deep Diagnostic:
1. Exact real-code 4-variable joint entropy vectors & Ingleton/ZY slacks on:
   - C_5^2 (5) [G1 control]
   - C_7^2 (10), C_7^3 (33), EF53 (343), C_7^5 (367)
   under:
     (a) Shared-Observer Diamond (X, X', Y1, Y2) [Y1 -> (X,X') iid -> Y2 indep in N(X) cap N(X')]
     (b) Opposite-Chiral Bridge (X, X', Y+, Y-)
     (c) Disjoint-Footprint Split (X_P, X_S, Y_P, Y_S)
2. Honest physical LP test of the 2-Observer Diamond (X, X', Y1, Y2) using ONLY
   proved C_7^{box n} constraints (no artificial c_y cap!) vs. C_5^{box 2m}.
3. Exact EF53 (343) separator histogram vs. C_7^5 (367) + C_5^4 (25) G1 calibration.
"""

import json
import math
import itertools
import numpy as np
from scipy.optimize import linprog
from probe_t36_3_theory3_tests import (
    build_4var_cones, solve_three_cones, mask_to_idx, add_I, load_seed_words,
    TH7, A_STAR, V_STAR, P_STAR, B_7, R_STAR, LOG2, LOG7, LOG_TH7
)


def entropy_of_dist(p_dict):
    tot = sum(p_dict.values())
    h = 0.0
    for v in p_dict.values():
        if v > 0:
            q = v / tot
            h -= q * math.log(q)
    return h


def joint_4var_entropy_vec(joint_probs):
    """
    Given dict {(a, b, c, d): prob}, return 15-dim entropy vector h[mask-1]
    for masks 1..15 (A=1, B=2, C=4, D=8).
    """
    h = np.zeros(15, dtype=float)
    for m in range(1, 16):
        bits = [i for i in range(4) if (m >> i) & 1]
        marg = {}
        for k, p in joint_probs.items():
            sub = tuple(k[i] for i in bits)
            marg[sub] = marg.get(sub, 0.0) + p
        h[mask_to_idx(m)] = entropy_of_dist(marg)
    return h


def find_ef53():
    """Find an exact linear [5,3]_7 independent set in C_7^5 (size 343)."""
    # Equivalently, 2x5 parity-check matrix H with no nonzero c in {-1,0,1}^5 in ker(H).
    # Fix first two columns as I_2 = [(1,0), (0,1)].
    cands = [(a, b) for a in range(1, 7) for b in range(1, 7)]
    # Check 3 remaining columns quickly
    for c3 in [(1, 2), (1, 3), (2, 1), (2, 3)]:
        for c4 in cands:
            for c5 in cands:
                cols = [(1, 0), (0, 1), c3, c4, c5]
                ok = True
                for x in itertools.product((-1, 0, 1), repeat=5):
                    if not any(x):
                        continue
                    s0 = sum(x[i] * cols[i][0] for i in range(5)) % 7
                    s1 = sum(x[i] * cols[i][1] for i in range(5)) % 7
                    if s0 == 0 and s1 == 0:
                        ok = False
                        break
                if ok:
                    code = []
                    for v in itertools.product(range(7), repeat=5):
                        if (sum(v[i] * cols[i][0] for i in range(5)) % 7 == 0 and
                                sum(v[i] * cols[i][1] for i in range(5)) % 7 == 0):
                            code.append(v)
                    return cols, code
    raise RuntimeError("EF53 not found")


def is_indep_q(code, q):
    d = len(code[0])
    for i in range(len(code)):
        for j in range(i + 1, len(code)):
            if all(min((code[i][k] - code[j][k]) % q, (code[j][k] - code[i][k]) % q) <= 1 for k in range(d)):
                return False
    return True


def build_diamond_on_code(code, q, A_sh, A_zy, A_ing, mode="lovasz_sym"):
    """
    Build exact 4-variable Shared-Observer Diamond (X, X', Y1, Y2) on a finite code C subset Z_q^d:
      - Draw Y1 with weight proportional to L_C(y1) = sum_{x in C_y1} w(x - y1)
      - Draw X, X' conditionally i.i.d. from pi_{Y1}(x) = w(x - y1) / L_C(y1)
      - Draw Y2 independently from the conditional law P(Y2 | X, X') proportional to w(X - y2) w(X' - y2) / L_C(y2)?
        Wait: TWO natural ways to pick Y2:
          (i) exact Copy-Lemma conditional law P(Y2 | X, X') = P(Y1 = y2 | X, X')
          (ii) uniform common observer Y2 ~ Unif(N(X) cap N(X')) (NON-copy!)
    """
    d = len(code[0])
    a_q = 1.0 / (2.0 * math.cos(math.pi / q))
    # Map each observer y to list of (idx_x, weight)
    obs_map = {}
    if mode == "lovasz_sym":
        shifts = [(0, 1.0), (1, a_q), (-1, a_q)]
    elif mode == "chiral_max":
        B_q = 2.0 * a_q - 1.0
        shifts = [(0, 1.0), (1, 1.0), (-1, B_q)]
    elif mode == "box_01":
        shifts = [(0, 1.0), (1, 1.0)]
    else:
        raise ValueError(mode)

    for idx_x, x in enumerate(code):
        for sh in itertools.product(shifts, repeat=d):
            y = tuple((x[k] + sh[k][0]) % q for k in range(d))
            w = 1.0
            for k in range(d):
                w *= sh[k][1]
            obs_map.setdefault(y, []).append((idx_x, w))

    # Build P(X, X', Y1)
    # Note: sum_{y} L(y) = |C| * (sum shift_w)^d
    Z_tot = sum(sum(w for _, w in lst) for lst in obs_map.values())
    pair_y_weights = {}  # (x, xp) -> list of (y, P(y, x, xp))
    for y, lst in obs_map.items():
        Ly = sum(w for _, w in lst)
        py = Ly / Z_tot
        for ix, wx in lst:
            for ixp, wxp in lst:
                p = py * (wx / Ly) * (wxp / Ly)
                pair_y_weights.setdefault((ix, ixp), []).append((y, p))

    # Variant (i): Copy-Lemma Y2 ~ P(Y1 | X, X')
    # Variant (ii): Uniform common observer Y2 ~ Unif(common observers of X, X')
    res = {}
    for var_name in ("copy_Y2", "unif_common_Y2"):
        joint = {}
        for (ix, ixp), ylist in pair_y_weights.items():
            pxxp = sum(p for _, p in ylist)
            m_obs = len(ylist)
            for y1, p1 in ylist:
                for y2, p2 in ylist:
                    if var_name == "copy_Y2":
                        p_y2_given = p2 / pxxp
                    else:
                        p_y2_given = 1.0 / m_obs
                    joint[(ix, ixp, y1, y2)] = p1 * p_y2_given
        h = joint_4var_entropy_vec(joint) / d  # normalized per coordinate!
        # Compute key quantities:
        X, Xp, Y1, Y2 = 1, 2, 4, 8
        I_XXp = h[mask_to_idx(X)] + h[mask_to_idx(Xp)] - h[mask_to_idx(X | Xp)]
        I_Y1Y2 = h[mask_to_idx(Y1)] + h[mask_to_idx(Y2)] - h[mask_to_idx(Y1 | Y2)]
        I_XXp_Y1 = h[mask_to_idx(X | Y1)] + h[mask_to_idx(Xp | Y1)] - h[mask_to_idx(Y1)] - h[mask_to_idx(X | Xp | Y1)]
        I_XXp_Y2 = h[mask_to_idx(X | Y2)] + h[mask_to_idx(Xp | Y2)] - h[mask_to_idx(Y2)] - h[mask_to_idx(X | Xp | Y2)]
        max_ing = float(np.max(A_ing @ h))
        max_zy = float(np.max(A_zy @ h))
        res[var_name] = {
            "H(X)/d": float(h[mask_to_idx(X)]),
            "H(Y1)/d": float(h[mask_to_idx(Y1)]),
            "H(X|Y1)/d": float(h[mask_to_idx(X | Y1)] - h[mask_to_idx(Y1)]),
            "I(X;X')/d": float(I_XXp),
            "I(Y1;Y2)/d": float(I_Y1Y2),
            "I(X;X'|Y1)/d": float(I_XXp_Y1),
            "I(X;X'|Y2)/d": float(I_XXp_Y2),
            "max_ing_viol_per_d": max_ing,
            "max_zy_viol_per_d": max_zy,
        }
    return res


def test_honest_physical_diamond_lp(A_sh, A_zy, A_ing):
    """
    Honest physical LP for (X, X', Y1, Y2) on C_7^{box n} where:
      - X, X' ~ Unif(C) with H(X) = H(X') = log R
      - Y1 ~ P_{Y,+1}, Y2 ~ P_{Y,+1} (identical marginals, H(Y1)=H(Y2) <= log 7)
      - X, X' are conditionally i.i.d. given Y1 -> I(X; X' | Y1) = 0
      - AND Y2 is a copy of Y1 given (X, X') -> I(Y1; Y2 | X, X') = 0, same (X,X',Y2) ~ (X,X',Y1),
        so I(X; X' | Y2) = 0 too!
      - Single-observer channel: H(Y1 | X) = H(W_{+1}) = H_Wch (exact!)
        -> H(X | Y1) = H(X) + H_Wch - H(Y1) >= H(X) - I_1^{ch}!
      - Pair-step Lovasz upper bound: H(X' | X) <= Phi_Lov(q_1^{sym-ch})!
        Let's compute EXACT Phi_Lov(q_1^{sym-ch}) for X -> Y1 -> X' under W_{+1}:
        1-coord shift law of X' - X when X - Y1, X' - Y1 iid ~ (p_0, p_{+1}, p_{-1}) = (1, 1, B_7)/v_*:
          d = (X' - Y1) - (X - Y1) in {-2, -1, 0, +1, +2}:
          q(0) = p_0^2 + p_+^2 + p_-^2
          q(+1) = q(-1) = p_0 p_+ + p_0 p_- = p_0 (1 - p_0) = p_*(1 - p_*)!
          q(+2) = q(-2) = p_+ p_-!
        And since P_5 is perfect (Thm S28-C3-4!), Phi_Lov(q) = H(q) - H_bin(2 p_*(1-p_*))!!
    Test if Shannon vs ZY vs Ingleton gives max H(X) < log(th_7)!
    """
    p0 = 1.0 / V_STAR
    pp = 1.0 / V_STAR
    pm = B_7 / V_STAR
    H_Wch = -(p0 * math.log(p0) + pp * math.log(pp) + pm * math.log(pm))
    q0 = p0**2 + pp**2 + pm**2
    q1 = p0 * (pp + pm)
    q2 = pp * pm
    q_dist = [q2, q1, q0, q1, q2]
    assert abs(sum(q_dist) - 1.0) < 1e-14
    H_q = -sum(v * math.log(v) for v in q_dist)
    p_odd = 2.0 * q1
    H_bin_odd = -p_odd * math.log(p_odd) - (1.0 - p_odd) * math.log(1.0 - p_odd)
    Phi_q_symch = H_q - H_bin_odd
    # Exact 1-step entropy if H(Y1)=log 7 and H(X)=log th_7:
    # H(X, X' | Y1) = 2 H(X | Y1) = 2 (log R + H_Wch - H(Y1)).
    # Wait: H(X' | X) = H(X, X') - H(X) <= H(X, X', Y1) - H(X) = H(Y1|X) + H(X'|Y1) = H_Wch + H(X|Y1)!
    # Even tighter: what is H(X' | X) in the actual walk? H(X'|X) = H(q) - log v_*? Wait:
    # By exact Thm S28-C3-4, H(X' | X) = H(q) - log v_*? Check: H(Y1|X) + H(X'|Y1) - H(Y1|X,X')!
    # For independent 1-coord sum of W_{+1} and -W_{+1}, H(Y1|X,X') = H(W_+ | W_+ - W'_+) = 2 H(W_+) - H(q)!
    # So H(X'|X) = H(Y1|X) + H(X'|Y1) - (2 H_Wch - H(q)) = H(X|Y1) - H_Wch + H(q)
    #            = (log R + H_Wch - H(Y1)) - H_Wch + H(q) = log R - H(Y1) + H(q)!
    # Wait: at R = th_7 and H(Y1) = log 7: log th_7 - log 7 + H(q) = H(q) - log v_*! EXACT!!
    H_Y1_given_XXp = 2.0 * H_Wch - H_q  # Exact 1-coord conditional entropy of Y1 given (X, X')!

    X, Xp, Y1, Y2 = 1, 2, 4, 8
    A_eq, b_eq = [], []
    # Symmetry: (X, Xp, Y1) ~ (X, Xp, Y2), and X <-> Xp symmetry
    for a, b in [
        (X, Xp), (Y1, Y2),
        (X | Y1, Xp | Y1), (X | Y1, X | Y2), (X | Y1, Xp | Y2),
        (X | Xp | Y1, X | Xp | Y2),
    ]:
        row = np.zeros(15); row[mask_to_idx(a)] = 1; row[mask_to_idx(b)] = -1
        A_eq.append(row); b_eq.append(0.0)
    # Channel entropy: H(Y1 | X) = H_Wch
    row = np.zeros(15); row[mask_to_idx(X | Y1)] = 1; row[mask_to_idx(X)] = -1
    A_eq.append(row); b_eq.append(H_Wch)
    # X, X' conditionally i.i.d. given Y1: I(X; Xp | Y1) = 0
    row = np.zeros(15); add_I(row, X, Xp, Y1, 1.0)
    A_eq.append(row); b_eq.append(0.0)
    # Y2 conditionally i.i.d. with Y1 given (X, Xp): I(Y1; Y2 | X, Xp) = 0
    row = np.zeros(15); add_I(row, Y1, Y2, X | Xp, 1.0)
    A_eq.append(row); b_eq.append(0.0)
    # Exact H(Y1 | X, Xp) = 2 H_Wch - H_q (holds asymptotically for branch-collision-free C_n^{(eta)}!)
    row = np.zeros(15); row[mask_to_idx(X | Xp | Y1)] = 1; row[mask_to_idx(X | Xp)] = -1
    A_eq.append(row); b_eq.append(H_Y1_given_XXp)

    A_ub, b_ub = [], []
    # H(Y1) <= LOG7
    row = np.zeros(15); row[mask_to_idx(Y1)] = 1; A_ub.append(row); b_ub.append(LOG7)
    # Lovasz step ceiling: H(Xp | X) <= Phi_q_symch
    row = np.zeros(15); row[mask_to_idx(X | Xp)] = 1; row[mask_to_idx(X)] = -1
    A_ub.append(row); b_ub.append(Phi_q_symch)

    c = np.zeros(15); c[mask_to_idx(X)] = -1.0
    res, x_sh, _, _ = solve_three_cones(
        c, A_sh, A_zy, A_ing,
        np.array(A_ub), np.array(b_ub),
        np.array(A_eq), np.array(b_eq),
    )
    res["rate_exp"] = {k: math.exp(res[k]) for k in ("shannon", "zy", "ingleton")}
    res["Phi_q_symch"] = Phi_q_symch
    res["H_q_minus_log_vstar"] = H_q - math.log(V_STAR)
    res["gap_Phi_minus_H1"] = Phi_q_symch - (H_q - math.log(V_STAR))
    res["H_Y1_given_XXp"] = H_Y1_given_XXp
    return res


def main():
    A_sh, A_zy, A_ing = build_4var_cones()

    # 1. Exact EF53 vs C_7^5(367) vs C_5^4(25) separator tomography
    cols_ef, ef53 = find_ef53()
    assert len(ef53) == 343 and is_indep_q(ef53, 7)

    c5_2 = [(i, (2 * i) % 5) for i in range(5)]
    c5_4 = [a + b for a in c5_2 for b in c5_2]
    assert len(c5_4) == 25 and is_indep_q(c5_4, 5)

    c7_2 = [(int((7 * k) // 10) % 7, int((21 * k) // 10) % 7) for k in range(10)]
    c7_5 = load_seed_words("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt")

    # Separator histogram for EF53 and C_5^4:
    sep_extra = {}
    for name, code, q in [("EF53_d5_343", ef53, 7), ("C5_d4_25", c5_4, 5)]:
        arr = np.array(code, dtype=np.int16)
        M, d = arr.shape
        diff = (arr[:, None, :] - arr[None, :, :]) % q
        cdist = np.minimum(diff, q - diff)
        smat = np.sum(cdist >= 2, axis=2)
        np.fill_diagonal(smat, -1)
        hist = {}
        for k in range(1, d + 1):
            cnts = np.sum(smat == k, axis=1)
            hist[f"s={k}"] = {
                "mean": float(np.mean(cnts)),
                "min": int(np.min(cnts)),
                "max": int(np.max(cnts)),
            }
        sep_extra[name] = {"M": M, "d": d, "mean_s": float(np.mean(smat[smat >= 0])), "hist": hist}

    # 2. Real-code 4-variable Diamond entropies & Ingleton/ZY slacks
    diamonds = {}
    diamonds["C5_d2_5_lovasz_sym"] = build_diamond_on_code(c5_2, 5, A_sh, A_zy, A_ing, "lovasz_sym")
    diamonds["C7_d2_10_lovasz_sym"] = build_diamond_on_code(c7_2, 7, A_sh, A_zy, A_ing, "lovasz_sym")
    diamonds["C7_d2_10_chiral_max"] = build_diamond_on_code(c7_2, 7, A_sh, A_zy, A_ing, "chiral_max")
    diamonds["C7_d2_10_box_01"] = build_diamond_on_code(c7_2, 7, A_sh, A_zy, A_ing, "box_01")

    # 3. Honest physical 4-var Diamond LP on C_7^{box n}
    honest_lp = test_honest_physical_diamond_lp(A_sh, A_zy, A_ing)

    out = {
        "ef53_parity_cols": cols_ef,
        "sep_extra": sep_extra,
        "real_code_diamonds": diamonds,
        "honest_physical_diamond_lp": honest_lp,
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat1/probe_t36_3_nonshannon_deep_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
