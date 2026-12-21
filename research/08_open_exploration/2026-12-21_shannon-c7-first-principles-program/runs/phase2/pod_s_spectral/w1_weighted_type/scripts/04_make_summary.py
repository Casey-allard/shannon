"""04_make_summary.py -- aggregate Phase-2 / w1 outputs into summary.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def load(name, optional=False):
    path = os.path.join(OUT, name)
    if not os.path.exists(path) and optional:
        return None
    with open(path) as f:
        return json.load(f)


def main():
    v = load("01_vrana_obstruction.json")
    s = load("02_small_types_n4.json")
    nm = load("03_named_types.json")
    n7 = load("03b_named_n7.json", optional=True)
    n7a = load("03c_n7_alpha.json", optional=True)
    summary = {
        "worker": "c7-s-w1", "phase": "phase2", "task": "weighted-type / type-adaptive spectral points beyond theta",
        "vrana_obstruction_facts": v,
        "small_types_n_le_4": s["summary"],
        "named_types_n5_n6": nm["rows"],
        "named_types_n7": None if n7 is None else n7["rows"],
        "n7_alpha_attempt": None if n7a is None else n7a["rows"],
        "candidate_new_object": {
            "name": "F_theta' : Schrijver theta-prime type refinement",
            "definition": "F_{theta'}(C5,P)=limsup_{n,P_n->P} (1/n) log theta'(C5^{boxtimes n}[T_{P_n}^n]); theta'(H)=max{<J,X>: X psd, tr X=1, X_ij=0 on edges, X>=0} (Schrijver nonnegativity).",
            "proved": [
                "alpha(H)<=theta'(H)<=theta(H) for every finite graph.",
                "F_{theta'}(C5,P) lies in [C(C5,P), lambda(C5,P)]; uniform C5 calibration F_{theta'}(C5,U)=log sqrt5 exactly by squeeze.",
                "theta' is cohomomorphism-monotone: for a cohomomorphism phi:Gbar->Hbar, pushforward Y=P X P^T (fiber-indicator matrix P) maps a feasible theta' matrix on G to a feasible theta' matrix on H with equal trace (fibers are cliques) and equal objective, so theta'(G)<=theta'(H).",
                "new finite-level separation: theta'(H_5(U))=29.0018117069 < theta(H_5(U))=30.0000000 while alpha=25 exact (HiGHS MILP); no separation on all exact types n<=4 (theta'=theta=alpha) or on C5,C7,G27 where theta'=theta.",
            ],
            "not_proved_or_failed": [
                "P1-P4 laws for F_{theta'}: graph-level monotonicity holds; concavity, disjoint-union additivity and tensor subadditivity across strong products are not proved; theta' is not known to be a spectral point.",
                "G27 positive control fails: theta'(G27)=9=theta(G27) > 7 = H_f-target (computed in phase0/phase1); if a spectral point existed with this value it would be dominated there by fractional Haemers.",
                "Evaluation gap at any non-uniform P is open: at n=5,U theta' root=1.9610 < e^{lambda}=2.236 is a finite-level deficit only; Vrana Prop 3.4 gives lim_k theta(H_{kn}(P))^{1/(kn)}=e^{lambda(P)} for theta, and no asymptotic theorem is proved for theta'.",
            ],
            "missing_lemma": "For some P (candidate p*) and eps>0: for all n large and rational P_n->P, theta'(C5^{boxtimes n}[T_{P_n}^n]) <= exp(n(lambda(C5,P)-eps)); plus (P1)-(P4) / subadditivity if one wants F_{theta'} to come from a spectral point.",
        },
        "F_pin_phase0_status": "min(F_theta,F_Hf): valid upper bound, exact uniform pin, concave, monotone, but min does not inherit Vrana (P2); and pointwise theta-dominated so W32.3 forbids it having f(C7)<theta(C7) if spectral.",
        "key_conclusions": [
            "A strict weighted-C5 type gap gives (by G-join + Zuiddam) a spectral point f with f(C5[q])<theta(C5[q]) for the weighted blow-up category; it does NOT produce f(C7)<theta(C7).",
            "C(G,P)=min_f F_f(G,P) is a pointwise infimum, not a (P1)-(P4) refinement; Vrana Thm 1.2 converse cannot be applied to C directly. The minimizing spectral point differs by graph (theta smaller on C5, H_f smaller on G27).",
            "Any spectral point f<=theta pointwise has f(C7)=theta(C7) by W32.3 (complement sacrifice), so theta-strengthenings cannot be strict C7 engines.",
            "Small exact types: theta(H_n(P))=alpha=theta' on all 120 exact types n<=4 (max gap 2e-10); finite theta deficits up to 0.3466 nats below e^{n lambda} are convergence to the Marton limit, not asymptotic gaps.",
            "Named types: H_5(U): alpha=25, theta=30, theta'=29.0018, lambda=log sqrt5; H_6((2,1,1,1,1)): alpha=45, theta=45.0003, theta'≈45, lambda=0.780355; n=7 values in outputs/03b_named_n7.json if present.",
        ],
    }
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("wrote", os.path.join(OUT, "summary.json"))


if __name__ == "__main__":
    main()
