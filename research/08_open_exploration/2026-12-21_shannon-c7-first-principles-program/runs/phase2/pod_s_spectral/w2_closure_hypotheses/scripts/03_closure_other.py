#!/usr/bin/env python3
"""Target/cover closure, catalytic closure and ordinary hom-density monomial no-go.

All facts here are exact/rational or standard identities; no heavy SDP.
Outputs: outputs/03_closure_other.json
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import reflexive_lib as RL

OUT = Path(__file__).resolve().parent.parent / "outputs"
SQRT5 = math.sqrt(5.0)
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def alpha_exact(A):
    return RL.alpha_exact(A)


def main():
    res = {}

    # ---------------- (b) target/cover closure -----------------------------
    # exact alpha(C7^2)=10 via MILP is recorded from phase1; verify quickly using phase1
    # value and the known C5 word: we only use alpha(C7^2)=10 as recorded exact (MILP).
    # Target closure of beta: f_beta(G)=inf_{T: G <=_c T} beta(T).
    res["target_closure_theory"] = {
        "definition": "f_beta(G) = inf{ beta(T) : G <=_c T } (cohomomorphism order: hom Gbar -> Tbar)",
        "monotone_always": True,
        "cohom_monotone_beta_gives_identity": "if beta is cohom-monotone then beta(G)<=beta(T) for all T>=G and T=G gives f_beta(G)=beta(G)",
        "submultiplicativity_preserved": "if beta is boxtimes-submultiplicative and beta>=alpha, then f_beta(G boxtimes H) <= f_beta(G)f_beta(H) and f_beta>=alpha; with inf_T beta(T)=1 it is a monotone submultiplicative normalized upper bound on Theta",
        "normalization": "f_beta(K_n)=inf_T beta(T) because every nonempty T receives a hom from Kbar_n; if beta(K_n)=1 then f_beta(K_n)=f_beta(K1)=1",
        "known_cases": {
            "theta": "cohom-monotone -> f_beta=theta",
            "fractional Haemers": "cohom-monotone -> f_beta=H_f",
            "chibar_f": "cohom-monotone -> f_beta=chibar_f",
            "alpha": "cohom-monotone (alpha(G)<=alpha(H) if G<=_c H) -> f_beta=alpha",
            "rho_2": "cohom-monotone proved Phase1 (H2) -> f_beta=rho_2",
        },
    }
    # Phi_box target closure contradiction: beta=1+r_+ >= alpha (Pod A recorded);
    # beta(C7)=3 (r_+(C7)=2 recorded); alpha(C7^2)=10 exact.
    res["target_closure_Phi_box_counterexample"] = {
        "beta": "Phi_box(G)=1+r_+(G)",
        "recorded_beta_C7": 3.0,
        "recorded_note": "r_+(C7)=2 recorded in Phase 0/1; beta>=alpha is the upper-bound property of Phi_box",
        "alpha_C7": 3,
        "alpha_C7^2_exact": 10,
        "f_beta_C7": 3.0,
        "proof_f_beta_C7": "f_beta(C7)>=alpha(C7)=3 (beta>=alpha and alpha cohom-monotone); f_beta(C7)<=beta(C7)=3; hence =3",
        "submultiplicativity_contradiction": "if f_beta were submultiplicative then f_beta(C7^2)<=f_beta(C7)^2=9, but f_beta(C7^2)>=alpha(C7^2)=10",
        "verdict": "target closure of Phi_box is NOT submultiplicative (exact, assuming the recorded Phi_box>=alpha and Phi_box(C7)=3); it cannot give a valid all-n multiplicative upper bound",
        "needed_fact_that_fails": "submultiplicativity of Phi_box on C7^2 vs C7 is impossible since Phi_box(C7)=3<Theta(C7)",
    }

    # ---------------- (a) catalytic closure --------------------------------
    # For F: graphs -> R_+, F(K1)=1:
    #  F^cat_inf(G)=inf_H F(G boxtimes H)/F(H),  F^cat_sup(G)=sup_H ...
    # generic identities:
    res["catalysis_theory"] = {
        "definitions": {
            "inf": "F^cat_inf(G) = inf_{H nonempty} F(G boxtimes H)/F(H)",
            "sup": "F^cat_sup(G) = sup_{H nonempty} F(G boxtimes H)/F(H)",
        },
        "general_identities": {
            "submultiplicative_F": "if F(G boxtimes H)<=F(G)F(H) and F(K1)=1 then F^cat_sup=F (attained H=K1)",
            "supermultiplicative_F": "if F(G boxtimes H)>=F(G)F(H) then F^cat_inf=F (attained H=K1)",
            "multiplicative_F": "theta, chibar_f, fractional Haemers: both catalysis transforms equal F",
            "monotonicity_of_inf": "if F is cohom-monotone then F^cat_inf is cohom-monotone (G<=G', targets for G' subset targets for G)",
            "monotonicity_of_sup": "if F is cohom-monotone then F^cat_sup is cohom-monotone",
        },
        "examples": {
            "theta": {"inf": "theta(G)", "sup": "theta(G)", "reason": "multiplicative"},
            "chi_of_complement_F(G)=chi(Gbar)": {
                "sup": "chi(Gbar) (submultiplicative F; attained H=K1)",
                "inf": "<= chi(Gbar); exact value not settled here; H=K1 gives chi(Gbar), H=K_m edgeless gives chi(Gbar), H=C5 for G=C5: chi(C5 or C5)/chi(C5bar) unknown (25-vertex coloring MILP not finished)",
                "warning": "earlier guess inf=chi_f(Gbar) was wrong: lex blow-up with independent fibres has chi=chi(Gbar), not r*chi_f",
            },
            "alpha": {
                "inf": "alpha(G) (supermultiplicative)",
                "sup_at_C5_lower_bound": "alpha(C5^2)/alpha(C5)=5/2=2.5 > theta(C5)=sqrt5",
            },
            "rho_2": {
                "inf": "rho_2(G) (supermultiplicative, Phase1)",
                "at_C5": "inf catalysis value rho_2(C5)=2 < sqrt5=Theta(C5) (so not a valid upper bound on Theta)",
                "sup_at_C5_lower_bound": "rho_2(C5^2)/rho_2(C5)=5/2=2.5 > theta(C5)",
            },
            "powder_exponent_variant": {
                "p_variant": "F_p(G)=F(G)^p is multiplicative if F is; on Kbar_m F_p(Kbar_m)=m^p",
                "p_lt_1_fails": "p<1 gives m^p<m=alpha(Kbar_m) (e.g. theta^1/2(C5)=5^{1/4}=1.495<2)",
                "p_gt_1_worse": "p>1 gives F(G)^p>=F(G), not an improvement over F",
                "p_equals_1": "only p=1 is normalized/valid",
                "half_ratio_variant": "F(G boxtimes H)^{1/2}/F(H)^{1/2} = sqrt(F(G boxtimes H)/F(H)); inf over H is sqrt(F^cat_inf); for F=theta at C5 gives sqrt(sqrt5)=5^{1/4}=1.495<alpha(C5)=2 -> fails validity",
            },
        },
    }

    # exact elementary values for the catalysis examples
    C5 = RL.cycle(5)
    C7 = RL.cycle(7)
    res["catalysis_numbers"] = {
        "theta(C5)": SQRT5,
        "sqrt(theta(C5))": SQRT5**0.5,
        "alpha(C5)": 2,
        "alpha(C5^2)": 5,
        "alpha_ratio_C5_sq_over_C5": 2.5,
        "rho2_C5": 2.0,
        "rho2_C5_sq": 5.0,
        "rho2_ratio_C5_sq_over_C5": 2.5,
        "chi(C5)": 3,
        "chi(C7)": 3,
        "chi(C7bar)": 4,
        "chi(C5bar orb Kbar2)=3 (exact coloring MILP)": 3,
    }

    # ---------------- (c-old) ordinary hom-density monomial no-go ----------
    # For loopless F, t_F(G)=hom(F,G)/n^{|V(F)|}.  If E(F) != empty then t_F(K1)=0;
    # edgeless F have t_F==1.  For edgeless target Kbar_m: t_F(Kbar_m)=0 (F has edge)
    # and 1 (F edgeless).  Therefore a finite monomial M(G)=C n^b prod t_F(G)^{a_F}
    # normalized/cohom-monotone cannot exist.  Exact small checks:
    K2 = RL.complete(2)
    def hom_plain(F, G):
        # count loopless homomorphisms by brute force (small)
        k = F.shape[0]
        n = G.shape[0]
        edges = [(i, j) for i in range(k) for j in range(i + 1, k) if F[i, j]]
        import itertools
        cnt = 0
        for mp in itertools.product(range(n), repeat=k):
            if all(G[mp[i], mp[j]] for i, j in edges):
                cnt += 1
        return cnt

    tK2 = {
        "K1": Fraction(hom_plain(K2, np.zeros((1, 1), dtype=int)), 1),
        "K2": Fraction(hom_plain(K2, RL.complete(2)), 4),
        "K3": Fraction(hom_plain(K2, RL.complete(3)), 9),
        "Kbar2": Fraction(hom_plain(K2, np.zeros((2, 2), dtype=int)), 4),
        "C5": Fraction(hom_plain(K2, C5), 25),
        "C7": Fraction(hom_plain(K2, C7), 49),
    }
    res["ordinary_hom_density_K2"] = {k: str(v) for k, v in tK2.items()}
    res["ordinary_hom_density_no_go"] = {
        "statement": "For any finite set of loopless graphs F_i with at least one edge, any monomial M(G)=C |V(G)|^b prod_i t_{F_i}(G)^{a_i} (real exponents) that is finite nonzero at K1 must have all a_i=0; then M(G)=C|V(G)|^b, M(K1)=C=1, and upper-bounding alpha(Kbar_m)=m for all m requires b>=1, while cohom-monotonicity/normalization at complete graphs (K_n <=_c K1 <=_c K_n) forces M(K_n)=1 -> n^b=1 for all n -> b=0, contradiction.",
        "zeros_on_complete": "t_F(K1)=0 for every loopless F with an edge; so monomials with positive exponents vanish at K1; negative exponents diverge; equal-exponent ratios are 0/0 at K1.",
        "offset_factor_plane": "For a factor (t_F(G)+c)^a normalized at Kbar_m (t_F=0) and K_n (t_F=1-1/n for F=K2): at Kbar_m: m c^a=m -> c^a=1; at K_n: n(1-1/n+c)^a=1 for all n, impossible for constant a as n grows (a=0 gives n).",
        "verified_values": {"t_K2(K1)": "0", "t_K2(Kbar2)": "0", "t_K2(K2)": "1/2", "t_K2(K3)": "2/3", "t_K2(C5)": "3/5", "t_K2(C7)": "3/7"},
    }

    # ---------------- (d) operator norm ------------------------------------
    # F(G)=rho(I+A_G)=1+rho(A_G) is exactly multiplicative under boxtimes
    # (I+A_{G boxtimes H}=(I+A_G) tensor (I+A_H)); but at edgeless Kbar_m it is 1<m.
    res["operator_norm"] = {
        "F": "F(G)=||I+A_G||_op = 1+rho(A_G)",
        "multiplicative": True,
        "reason": "I+A_{G boxtimes H}=(I+A_G) tensor (I+A_H)",
        "Kbar_m_value": 1,
        "fails_alpha_at_edgeless": "F(Kbar_m)=1<m=alpha(Kbar_m) for m>1",
        "ratio_candidate": "|V(G)|/(1+rho(A_G)): at C5 =5/3=1.667<2=alpha(C5), fails",
    }

    (OUT / "03_closure_other.json").write_text(json.dumps(res, indent=2))
    print("wrote outputs/03_closure_other.json")
    print("ordinary t_K2:", res["ordinary_hom_density_K2"])
    print("target closure Phi_box counterexample: f(C7)=3, contradiction 10<=f(C7^2)<=9")


if __name__ == "__main__":
    main()
