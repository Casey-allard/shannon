#!/usr/bin/env python3
r"""Phase 10 independent nonlinear attack on the entropy gap / weak-TRMI.

Computes and certifies (floating point, exact rational structure) the new
conditional-entropy inequality at the tightest known candidate (u1 hyperplane
n=3, uniform on a 49-element affine hyperplane of Z7^3).

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase10_entropy_attack.py
"""
import itertools, json, math
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 / (1.0 + 2.0 * U1)  # = 7cos(pi/7)/(1+cos(pi/7))

def binary_h(t):
    t = float(t)
    if t <= 0.0 or t >= 1.0:
        return 0.0
    return -t * math.log(t) - (1.0 - t) * math.log(1.0 - t)

def main():
    s = U1; n = 3
    coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=int)
    N = 7 ** n
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    compat = np.all(dist <= 1, axis=2)
    a = np.sum(dist == 1, axis=2).astype(float)
    M = np.where(compat, s ** a, 0.0)
    mask = (coords[:, 0] + 2 * coords[:, 1] + 3 * coords[:, 2]) % 7 == 0
    p = np.where(mask, 1.0 / mask.sum(), 0.0)
    m = float(p @ M @ p)
    L = -math.log(m)
    H = -float(np.sum(p[p > 0] * np.log(p[p > 0])))
    q = p[:, None] * p[None, :] * M / m
    rowsum = q.sum(axis=1)
    a_exp = float(np.sum(q * a))
    Lam = a_exp / n
    Iq = L - n * Lam * math.log(1.0 / s)
    # conditional entropy H(Y|X)
    nz = q > 1e-300
    P = np.repeat(p[:, None], N, axis=1)
    HYX = -float(np.sum(q[nz] * np.log(q[nz] / P[nz])))
    # diagonal/binary-entropy lower bound sum_x p_x h(p_x/m)
    t = p / m
    hb_sum = float(np.sum([p[x] * binary_h(t[x]) for x in range(N) if p[x] > 0]))
    bound_gap = hb_sum - n * Lam * math.log(1.0 / s)
    # distribution of a under q
    ada = {str(k): float(np.sum(q[a == k])) for k in range(n + 1)}
    out = {
        "u1": U1, "theta": THETA, "n": n, "s": s,
        "hyperplane": {"line": [1, 2, 3], "support": int(mask.sum()), "p_atom": float(1.0 / mask.sum())},
        "m": m, "theta_minus_n": float(THETA ** (-n)),
        "L": L, "H": H, "H_minus_L": H - L, "c=(H-L)/n": (H - L) / n,
        "rowsum_max_dev_from_p": float(np.max(np.abs(rowsum - p))),
        "Lambda": Lam, "I_q": Iq, "n_Lambda_ln_1_over_s": n * Lam * math.log(1.0 / s),
        "H_Y_given_X": HYX,
        "identity_H_minus_L_equals_HYX_minus_nLamln1s": float((H - L) - (HYX - n * Lam * math.log(1.0 / s))),
        "sum_p_h(p_over_m)": hb_sum,
        "new_inequality_lower_bound_on_gap": bound_gap,
        "new_inequality_positive": bool(bound_gap > 0),
        "actual_gap": H - L,
        "a_distribution_under_q": ada,
        "q_diagonal_max": float(np.max(np.diag(q))),
        "max_p_over_m": float(p.max() / m),
    }
    # Rényi bounds at alpha=2 on the same point: show B_alpha <= L (trivial)
    # m_n(s^2) is not recomputed here; record analytic statement instead.
    out["renyi_obstruction"] = {
        "alpha_gt_1": "H(p) >= [alpha ln m_n(s) - ln m_n(s^alpha)]/(1-alpha), and since m_n(s^alpha)<=m_n(s) this bound is <= L_n = -ln m_n(s) (trivial).",
        "alpha_in_0_1": "H(p) >= H_alpha(p) >= [alpha ln m_n(s) - ln m_n(s^alpha)]/(1-alpha) <= L_n as well; no positive gap.",
        "alpha_infinity": "taking alpha->inf gives max_x p_x <= m_n(s) (a rigorous max-atom bound).",
        "alpha_2": "sum p_x^2 <= m_n(s)^2 / m_n(s^2) (trivial for collision since m_n(s)/m_n(s^2)>=1)."
    }
    out["new_inequality_statement"] = (
        "Let q_{xy}=p_xp_yM_xy/m_n be the Gibbs coupling of a global minimizer. KKT gives (Mp)_x=m_n on supp(p), "
        "hence q has both marginals equal to p. Since M_xx=1, the conditional law Y|X=x has atom t_x=p_x/m_n, so "
        "H(Y|X)>=sum_x p_x h(p_x/m_n). Using H(p)-L_n=H(Y|X)-n Lambda_n ln(1/s), we obtain  "
        "H(p)-L_n >= sum_x p_x h(p_x/m_n) - n Lambda_n ln(1/s).  This RHS is +0.11745586 at the tightest known "
        "candidate (u1 hyperplane n=3); it is a new nonlinear information-theoretic lower bound. "
        "Uniform positivity (proving sum p_x h(p_x/m_n) >= n Lambda_n ln(1/s)+c n for all global minimizers) is OPEN; "
        "the max-atom bound p_x<=m_n alone is insufficient (concentrating at p_x=m_n makes sum p_x h(p_x/m_n) small)."
    )
    out["verdict"] = ("No proof of H>=L_n+c n or H>=(17/16)L_n; no counterexample. New identities: q marginals=p; "
                      "H-L=H(Y|X)-n Lambda ln(1/s); new nonlinear lower bound H-L >= sum p_x h(p_x/m)-n Lambda ln(1/s), "
                      "positive at tightest candidate (+0.11746) but uniform positive gap unproved. "
                      "Renyi monotonicity family yields only bounds <=L_n (no gap).")
    (OUT / "phase10_entropy_attack.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
