#!/usr/bin/env python3
"""Phase 9 / w4: SOS/polynomial attempts for collision bound at u1.

Records:
 (1) exact n=1 analytic proof of ||p||^2 <= (1+2u1^2)/7 < 7^{-2/3};
 (2) exact obstruction: any PSD multiplier certificate C0-||p||^2 =
     p^T(-I+A^T H A)p + const is impossible because ker(A) != 0 and the
     quadratic form is strictly negative on ker(A);
 (3) reformulation as copositive quadratic program on the face.
"""
from __future__ import annotations
import json, math, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "01_sos_attempts.json"
P = 7
U1 = 1 / (2 * math.cos(math.pi / 7))
THETA = 7 / (1 + 2 * U1)


def main():
    n1_collision = (1 + 2 * U1 ** 2) / 7
    out = {
        "u1": U1, "theta": THETA,
        "n1_analytic_proof": {
            "parametrization": "p_x=(1/7)(1+2 rho cos(2*pi*3*x/7 - phi)), rho=|hat p(3)|<=1",
            "positivity_bound": "among 7 equally spaced angles, one lies within pi/7 of pi; there cos<=-cos(pi/7), so 0<=1-2 rho cos(pi/7) => rho<=1/(2cos(pi/7))=u1",
            "max_collision": n1_collision,
            "max_collision_exact_form": "(1+2u1^2)/7",
            "target_7_minus_2_over_3": 7 ** (-2 / 3),
            "strict_lt_target": bool(n1_collision < 7 ** (-2 / 3)),
            "margin": 7 ** (-2 / 3) - n1_collision,
            "attained_by": "p1 vertex rho=u1, phi=0; H=1.5276377848>target1.2972734327",
        },
        "psd_multiplier_obstruction": {
            "ansatz": "C0 - ||p||^2 = p^T(-I + A^T H A)p + (C0 - b^T H b) with M=-I+A^T H A >=0",
            "fails_exactly": "ker(A) is nontrivial (dim N-rank(A)=7^n-5^n =2,24,218 for n=1,2,3); for 0!=v in ker(A), v^T M v=-||v||^2<0, so M cannot be PSD.",
            "numerical_check": "SCS reported infeasible for n=1,2; CLARABEL inaccurate. This is structural, not solver tolerance.",
            "consequence": "A degree-2 SOS/PSD-multiplier certificate using only equality constraints is impossible; any proof needs positivity p>=0 (copositive multipliers) or higher-degree SOS/nonlinear entropy."
        },
        "copositive_formulation": {
            "problem": "max ||p||^2 s.t. p>=0, A p=b; equivalently p=u+z, z in V=zero-mode subspace, z_x >= -7^{-n}, max ||z||^2.",
            "equivalent": "collision bound ||p||^2<=7^{-2n/3} <=> max over P_n of convex quadratic <=C0",
            "dual_need": "copositive quadratic form p^T(C0 I - I)p or multipliers lambda_x>=0 p_x; linear positive-definite relaxation fails (Phase8 autocorr LP theta^{-n}>target).",
            "gap": "no explicit copositive/SOS certificate found for n>=2; n=1 proved analytically above."
        },
        "other_attempts": {
            "pointwise_max_atom": "p_x<=theta^{-n} gives H>=n logtheta=1.199n, below target1.297n; max atom LP sharp at theta^{-n}>7^{-2n/3}.",
            "equation_WPp": "W^{⊗n}p=theta^{-n}1 gives p^T W p=theta^{-n}; ||p||^2=theta^{-n}-offdiag_energy, needs lower bound on offdiag energy; no simple Cauchy/spectral bound found because W kills zero modes.",
            "Renyi_uncertainty": "H_2(p)+H_2(pi)>=nlog7 equality at p_H but H_2(pi) can exceed (1/3)nlog7 (n=1 p1: support3), insufficient.",
            "linear_code_polynomial": "Alon-Furedi proves linear K^perp subclass dimK<=n/3; nonlinear vertices (n2 p2 support21) not covered."
        },
        "known_bounds": {"n1_max_norm2": n1_collision, "n2_sample_max_norm2": 0.0631731563098496,
                         "n3_pH_norm2": 1 / 49, "target_7_minus_2n_over3": {str(n): 7 ** (-2 * n / 3) for n in (1, 2, 3)},
                         "note": "n1 analytic bound attained; n2/n3 sampled values satisfy target."}
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2)[:2600])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
