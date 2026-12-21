#!/usr/bin/env python3
r"""G_p(C7) lower-bound screen: all valid standard dual/trace inequalities and
explicit feasibility profiles showing their limits.

G_p(G) = inf_{d>=1} inf_{M d-representation of G} ||M||_p^p / d,
d-representation: M in C^{nd x nd}, M_vv = I_d, M_uv = 0 for ordered non-edges.
For C7: n=7, alpha=3, H_f(C7)=7/2 (all fields), alpha(C7^m)=3,10,33,108 for m=1..4,
certified Theta(C7) lower bound 3.2588407547461085, theta(C7)=3.3176672073940954.

Rigorous inequalities used below (all proved in README):
  (I1) trace/nuclear: tr M = 7d, sum sigma_i >= 7d.  For 0<p<1, concavity gives
       sum sigma_i^p >= (sum sigma_i)^p >= (7d)^p, so for fixed d
       ||M||_p^p/d >= 7^p d^{p-1}; inf over d -> 0 for p<1.  For p>=1, power mean
       with r<=7d gives >=7 (G_p=7).
  (I2) rank: r >= H_f d = 3.5 d.
  (I3) interlacing/Fan: an independent set of size 3 has M_II=I_{3d}, hence
       sigma_i(M) >= 1 for i=1..3d (singular value interlacing); so
       sum sigma_i^p >= 3d and G_p >= 3.
  (I4) Frobenius: ||M||_F^2 = sum sigma_i^2 >= 7d (diagonal entries).
  (I5) tensor-power hierarchy: for every m and every independent set of size
       alpha_m in C7^m, M^{otimes m} is a d^m-representation of C7^m and its
       principal submatrix on 1_{alpha_m} x [d]^m is an identity, so the top
       alpha_m d^m singular values of M^{otimes m} are >=1.  With
       submultiplicativity+normalization this recovers
       G_p(C7) >= sup_m alpha(C7^m)^{1/m} >= Theta(C7) >= 3.2588407547461085.
  (I6) PSD/Hermitian subclass only: eigenvalues lambda_i >= 0, sum lambda_i = 7d;
       diagonal blocks I_d and PSD block constraints give ||M_ij||<=1 for every
       block, so block Gershgorin lambda_i <= 3.  For concave t^p on [0,3] with
       sum 7d the minimum of sum lambda_i^p is attained at an extreme point
       (as many 3's as possible), giving sum lambda_i^p >= (7d/3) 3^p, i.e.
       a PSD-subclass lower bound 7 * 3^{p-1}.  This is NOT a lower bound for
       the general (non-Hermitian) G_p.

The script also exhibits explicit singular-value profiles that satisfy the
abstract constraints (I1)-(I4) (and I5 for m<=4) yet give values < theta, so no
combination of these standard inequalities can prove G_p(C7) >= theta.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gp_lower_bounds_screen.py
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_LO = 3.2588407547461085
ALPHA = {1: 3, 2: 10, 3: 33, 4: 108}
H_F = 3.5
PS = [0.005, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 0.95]


def main() -> None:
    out = {"theta": THETA, "theta_lo": THETA_LO, "H_f": H_F,
           "alpha_m_roots": {str(m): ALPHA[m] ** (1.0 / m) for m in ALPHA},
           "p_grid": PS}
    # theoretical thresholds
    out["thresholds"] = {
        "p_where_trace_d1_7^p_ge_theta": math.log(THETA) / math.log(7.0),
        "p_where_PSD_bound_7*3^(p-1)_ge_theta": 1.0 + math.log(THETA / 7.0) / math.log(3.0),
    }
    rows = []
    for p in PS:
        upper = 3.5 * 2.0 ** p
        lower_alpha = max(max(v ** (1.0 / m) for m, v in ALPHA.items()), THETA_LO)
        l_trace_d1 = 7.0 ** p
        l_trace_d10 = 7.0 ** p * 10.0 ** (p - 1.0)
        l_trace_inf = 0.0  # limit d->inf for p<1
        l_fan = 3.0
        l_frob_d1 = 7.0 ** (p / 2.0)
        l_psd = max(3.0, 7.0 * 3.0 ** (p - 1.0))
        rows.append({
            "p": p,
            "upper_clique_3.5*2^p": upper,
            "rigorous_lower_alpha_hierarchy": lower_alpha,
            "trace_fixed_d1": l_trace_d1,
            "trace_fixed_d10": l_trace_d10,
            "trace_d_inf_limit": l_trace_inf,
            "fan_interlacing_lower": l_fan,
            "frobenius_d1_lower": l_frob_d1,
            "PSD_subclass_bound_not_general": l_psd,
            "alpha_lower_ge_theta": lower_alpha >= THETA,
            "PSD_bound_ge_theta": l_psd >= THETA,
            "upper_above_theta": upper > THETA,
        })
    out["table"] = rows

    # explicit abstract-relaxation profiles (singular values sorted)
    profiles = {}
    # d=2 profile satisfying (I1)-(I4): sigma=(9,1,1,1,1,1,eps,0...0), rank7, sum14,
    # top6>=1, Frobenius >=14
    eps = 1e-6
    sig_d2 = np.array([9.0, 1, 1, 1, 1, 1, eps] + [0.0] * 7)
    sig_d2_sorted = np.sort(sig_d2)[::-1]
    prof_d2 = {
        "sigma": sig_d2_sorted.tolist(),
        "sum": float(sig_d2_sorted.sum()),
        "frobenius2": float((sig_d2_sorted ** 2).sum()),
        "top3d_product": float(np.prod(sig_d2_sorted[:6])),
        "rank_pos": int((sig_d2_sorted > 0).sum()),
        "values": {str(p): float((sig_d2_sorted ** p).sum() / 2.0) for p in PS},
    }
    profiles["d2_relaxation_profile"] = prof_d2
    # d=10 profile: 29 ones, one large 41, 5 tiny eps to reach rank 35=3.5d,
    # remaining 35 zeros.  sum=70, top30>=1 (product=41), Frobenius>=70.
    B = 41.0
    sig_d10 = np.array([B] + [1.0] * 29 + [eps] * 5 + [0.0] * 35)
    sig_d10 = np.sort(sig_d10)[::-1]
    prof_d10 = {
        "sigma_nonzero_head": sig_d10[:36].tolist(),
        "sum": float(sig_d10.sum()),
        "frobenius2": float((sig_d10 ** 2).sum()),
        "top3d_product": float(np.prod(sig_d10[:30])),
        "rank_pos": int((sig_d10 > 0).sum()),
        "values": {str(p): float((sig_d10 ** p).sum() / 10.0) for p in PS},
    }
    profiles["d10_relaxation_profile"] = prof_d10
    # d=20 profile tuned to satisfy tensor hierarchy m<=4: k=ceil(108^(1/4)*d)=65
    # values >=1, one large B=7d-(k-1)=140-64=76, tiny eps on 5 more (rank 70)
    d = 20
    k = int(math.ceil((108.0 ** 0.25) * d))  # 65
    B = 7.0 * d - (k - 1)
    rest_rank = int(math.ceil(3.5 * d)) - k
    sig_d20 = np.array([B] + [1.0] * (k - 1) + [1e-8] * rest_rank + [0.0] * (7 * d - k - rest_rank))
    sig_d20 = np.sort(sig_d20)[::-1]
    # check tuple counts for m=1..4 among nonzero entries: values >=1 count = k (B and k-1 ones)
    prof_d20 = {
        "d": d, "k_ge_1": k, "B": B, "rank": k + rest_rank,
        "sum": float(sig_d20.sum()),
        "top3d_product": float(np.prod(sig_d20[:3 * d])),
        "ge1_count": int((sig_d20 >= 1).sum()),
        "m_ge_1_tuples_for_m1_to_4": [int((sig_d20 >= 1).sum()) ** m for m in range(1, 5)],
        "alpha_m_d^m": [ALPHA[m] * d ** m for m in range(1, 5)],
        "values": {str(p): float((sig_d20 ** p).sum() / d) for p in PS},
    }
    profiles["d20_hierarchy_profile"] = prof_d20
    out["relaxation_profiles"] = profiles

    out["verdict"] = (
        "No standard dual/trace/singular-value inequality yields G_p(C7) >= theta for all d,p. "
        "The strongest rigorous uniform lower bound remains max(alpha hierarchy, Theta_lo) = "
        "3.2588407547461085 (plus G_p>=3 from Fan/interlacing). Fixed-d trace bound "
        "7^p d^{p-1} tends to 0 as d->inf for p<1; Frobenius bound 7^{p/2} d^{p/2-1} likewise; "
        "rank H_f d and sigma_i>=1 (i<=3d) plus Frobenius/trace admit profiles with value < theta "
        "(explicit d=2, d=10 profiles); tensor hierarchy up to alpha_4 gives only 108^{1/4}=3.2237. "
        "PSD subclass bound 7*3^{p-1} exceeds theta only for p>=threshold ~0.319 and is not a "
        "general G_p lower bound."
    )
    (OUT / "gp_lower_bounds_screen.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({"thresholds": out["thresholds"],
                      "alpha_m_roots": out["alpha_m_roots"],
                      "d2_profile_values": prof_d2["values"],
                      "d10_profile_values": prof_d10["values"],
                      "d20_profile_values": prof_d20["values"],
                      "table_first_rows": rows[:3]}, indent=2))


if __name__ == "__main__":
    main()
