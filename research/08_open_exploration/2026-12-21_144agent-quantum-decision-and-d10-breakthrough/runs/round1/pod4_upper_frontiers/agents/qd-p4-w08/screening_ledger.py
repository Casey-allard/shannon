#!/usr/bin/env python3
"""qd-p4-w08: catalogue / kill-live ledger of asymptotic-spectrum points on C7.

Static survey data (prior art + literature knowledge) rendered to
outputs/screening_ledger.json and SCREENING.md.  No computation beyond
formatting; run with pinned python -B -W error.
"""
from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

E = []


def add(name, direction, value, spectral, bucket, assumption, verdict, note=""):
    E.append({
        "name": name, "direction": direction, "value_at_C7": value,
        "spectral_point": spectral, "bucket_or_source": bucket,
        "closed_assumption": assumption, "verdict": verdict, "note": note,
    })


# ---------------- UPPER-BOUND spectral points / submultiplicative bounds --------
add("Lovasz theta vartheta", "upper (valid, submultiplicative)",
    "3.3176672073940954 (exact)", "yes (multiplicative/additive/co-hom monotone)",
    "Bucket 3, 10, 37", "none: exact reference point",
    "calibration point (not a strict improvement)",
    "SDP max sum X, X>=0, tr=1, X_ij=0 on edges; theta*theta(Cbar7)=7.")
add("Schrijver theta' / Szegedy theta+", "upper", "= vartheta on C5,C7,Cbar7,C7^2",
    "no (strengthening of theta)", "Bucket 10",
    "optimal theta primal already entrywise nonnegative -> theta'=theta+=theta",
    "closed (tightens nothing on C7)")
add("Fractional Haarers H_f^F", "upper (spectral point)", "7/2 = 3.5 all fields",
    "yes (submodular rank dimension)", "Bucket 2, 16, 28",
    "exact k=2 block + submodular polymatroid LP gives H_f=7/2 in every characteristic",
    "closed (above theta)")
add("Haemers minrank H^F", "upper (submultiplicative, not spectral point)",
    ">= 4 on C7 (minrank = 4)", "no", "Bucket 2, 8",
    "diagonal slice embeds a Haemers fitting matrix in every flattening; minrank=4",
    "closed (above theta)")
add("Fractional projective rank / ProjRep d/r", "upper",
    ">= 7/2 on C7", "no (upper-bound parameter; Bessel/Schur-product)",
    "Bucket 28, 29, 32; AsymptoticSpectrumProbe.lean",
    "projRank >= H_f^R = 7/2 and >= theta; orthogonal projectors give d/r>=7/2",
    "closed (above theta)")
add("Fractional clique cover chi_bar_f", "upper (spectral point)",
    "7/2 = 3.5", "yes (additive, multiplicative, co-hom monotone; numerically checked)",
    "Bucket 1, 16, 37", "duality with fractional stable set; fixed to 7/2 on C7",
    "closed (above theta)",
    "LP verified: C5=2.5, C7=3.5, Cbar7=7/3, G27=9, C5^2=6.25, C7^2=12.25.")
add("Fractional biclique cover phi_rect", "upper (submultiplicative)",
    "7", "no (fails co-hom monotonicity P4<=Kbar2: 3>2)", "commit 9805c248",
    "valid submultiplicative bound but not a spectral point; value 7 >> theta",
    "closed (above theta, fails monotonicity)")
add("Strassen quantum functionals F_theta (clique 3-tensor)", "upper (spectral point on tensors)",
    ">= 3.5 on C7; D7-symmetric F_(1/3,1/3,1/3)=7.0", "yes (tensor spectrum pullback)",
    "Bucket 14, 24, 30; gen1 Thm 9",
    "every T-fitting s-tensor functional >= H_f = 3.5 on C7 (all s,b,r)",
    "closed (above theta)",
    "P3-support (h2,h2,h3) variant gives 6.349 on C7; also >=3.5.")
add("Strassen support functional zeta / slice-rank functionals", "upper", ">= 3.5 on C7",
    "tensor spectral point pullback", "Bucket 30; gen1 Thm 9",
    "clique-tensor flattening/slice rank >= H_f = 3.5", "closed (above theta)")
add("Asymptotic subrank / asymptotic slice rank / Q-tilde", "upper on Theta(C7)",
    ">= 3.5 (inf over clique 3-tensors equals H_f^C=3.5)", "not a point; inf over tensor spectrum",
    "Stage 11 Sec.3.1; Bucket 30", "all known computable tensor upper invariants collapse >=3.5",
    "closed (above theta; only non-quantum tensor spectral point remains open, see live item)")
add("CVZ quantum functionals / algorithm-functionals", "upper", ">= 3.5 on C7",
    "tensor spectral points", "Bucket 14, 24, 30; gen1 Thm 9",
    "CVZ lower envelope >= H_f = 3.5 on C7", "closed (above theta)")
add("Entropic Shannon / Zhang-Yeung / Ingleton LP", "upper",
    "C7^2 <= 10.5 -> rate 3.5", "no (entropic upper bound)",
    "Bucket 7", "classical channel capacity >= log chi_bar_f; polymatroid LP collapses to 3.5",
    "closed (above theta)")
add("Mghirbi-Douglas Renyi continuum vartheta_alpha", "upper on alpha* (>= Theta)",
    "in [vartheta, alpha*(C7)=3.5]; vartheta_0=theta, nondecreasing", "entanglement-assisted spectrum point",
    "Bucket 3; STEP21 Sec.2.1 (arXiv 2610.20775)",
    "alpha -> vartheta_alpha nondecreasing with vartheta_0=vartheta and vartheta_alpha <= alpha*",
    "closed (all >= theta)")
add("O_p (Yinan Li, Dec 2026)", "upper on alpha*", "locks at 7/2 = 3.5 on C7",
    "entanglement-assisted point", "Bucket 2; STEP21; Stage 37",
    "Gamma_p <= 2 for odd cycles -> O_p(C_{2m+1}) = m+1/2 (numerical/conditional)",
    "closed (above theta)")
add("Vrana quantum-Renyi graph functionals E_alpha^QR", "upper",
    "3.7077 (a=.10) .. 4.6073 (a=1.0) on C7", "candidate spectral point",
    "Cycle23 Thm B23.2", ">= vartheta for all alpha in (0,1]; fails G3 (C7^2 18.76 > 4^2)",
    "closed (above theta, fails multiplicativity)")
add("Vrana log-convex / probabilistic refinement interpolation", "upper",
    "geometric mean of endpoints (vertex-transitive collapse)", "refinement of spectral points",
    "Cycle23 Prop B23.2b; STEP21", "uniform P maximises at every vertex-transitive graph -> >= theta",
    "closed (>= theta)")
add("Tracial Schatten-L_p valuations Phi_p^tr", "upper", ">= theta (equality at p=inf)",
    "tracial relaxation", "STEP21 Thm S29-A2.1; Bucket 13",
    "operator Jensen / tracial valuation -> >= theta on VT graphs", "closed (>= theta)")
add("Tracial fractional Haemers H_f^{vN}", "upper", ">= 3.5 on C7",
    "tracial rank point", "Bucket 16; Thm CS38-Submod-Wall",
    "non-product submodular wall; Kaplansky parallelogram -> >=3.5", "closed (above theta)")
add("Tracial-NC fixed degree-3 SDP", "upper", "roots 3.0, 3.20958, 3.27864 at n=1,2,3",
    "fixed-level relaxation", "STEP21 S2; Stage 29 Thm S29-A1.3",
    "fixed level is strong-product supermultiplicative -> no finite level decides",
    "LIVE limit candidate S2 (limit in [Theta_lo, theta]); n=4 datum missing")
add("Korner graph entropy / complementary graph entropy", "upper",
    "locks at log(7/3) -> 3.5", "entropic", "Bucket 7; STEP21; Cycle 15",
    "alpha*(C7)=3.5 and MKS/splitting clique-cover duals lock at 3.5",
    "closed (above theta)")
add("Spectral-consistency LP (pinned values + axioms)", "meta", "only >= chi_bar_f",
    "axiom LP", "Stage 38 S2", "pinning Kbar_m and co-hom relations gives only chi_bar_f",
    "closed as point generator; see window LP for the live corridor")
add("Catalysis F(C7 x H)/F(H)", "meta", "= F(C7) for every spectral point",
    "no new point", "Stage 38 S3", "catalytic cancellation is an identity for spectral points",
    "closed")
add("Directed/chiral spectrum O_p", "upper", "retracts to undirected O_p=3.5",
    "directed spectral candidate", "Thm CS37-7; STEP21",
    "directed O_p retracts on symmetric graphs; no new point", "closed")
add("p-Laplacian Hoffman / spectral-radius bounds", "upper (unsound candidate)",
    "p=6 gives 3.248285 < 3.258840", "no", "Bucket 33",
    "falls below certified Theta_lo -> violates alpha-soundness", "refuted")
add("Delsarte LP / Hoffman / Cohn-Elkies LP", "upper", "= theta' = theta on C7",
    "LP relaxation", "Bucket 10", "optimal theta primal entrywise nonnegative", "closed")
add("Higher-order Lasserre/Schrijver/Terwilliger vartheta_k (fixed k)", "upper",
    "n=1:3.0, n=2:10.2593, n=3:35.1279 (rate 3.2750)", "finite-level SDP, not spectral point",
    "Bucket 27, 25-26; exp129-130",
    "conditioning on k-1=O(1) vertices deletes only O(3^d) -> vartheta_k/theta^d -> 1; limit theta",
    "closed asymptotically (all fixed levels -> theta); finite-C7^3 numbers remain diagnostics")
add("Degree-2 RLT-2 + Shor + edge-zero LP; OOR degree-4 frame; 2-point triangle cuts",
    "upper", "Phi_d = 1.000000 at d>=4", "finite-level", "Bucket 25, 26",
    "all 2-point LP cuts slack; requires true 3-point PSD moments", "closed at d>=4")
add("Schatten-p pinching / l_p-Bessel / operator-system CB / Haagerup / gamma_2",
    "upper", "collapse to theta or fail Gate 1/2", "non-self-dual cone relaxations",
    "Bucket 13, 15, 29, 32", "collapses to theta via operator Jensen / Schur product / unital compression",
    "closed")
add("Curvature-asymmetry candidates C_a, theta-repair, odd-hole LP phi_OH, complement-reflection F_t, C_loc",
    "upper (failed candidates)", "3.28125 (C_a at a=2/5), others", "no",
    "commit 9805c248", "fails tensor closure/monotonicity/Gate 2; exact witnesses in commit",
    "refuted")
add("Zerosumfree/Boolean/tropical fitting ranks, Gurvits-Sinkhorn, l_p->l_q, Hashimoto, p-Motzkin-Straus, hypergraph 3-clique Renyi",
    "upper (failed candidates)", ">= 3, usually 3.5-7", "no",
    "Thm P4-2a..2d; Thm P4-W3.1..4", "polarity inversion (supermultiplicative), soundness or closure failures",
    "refuted")
add("Independence-polynomial / Lee-Yang root potentials, hard-core cluster expansions, Pirogov-Sinai",
    "upper (failed)", "collapses to alpha or fails monotonicity", "no",
    "Thm P4-2c; E5_T3; Bucket 34", "all tested graphs real-negative-rooted; positive log-partition violates Cbar7<=C5",
    "refuted")
add("Fractional Haemers over skew fields / II_1 factors / operator-system variants",
    "upper", "7/2 = 3.5", "yes (generalized dimension)", "Bucket 16, 29, 32",
    "any submodular dimension gives 7/2", "closed (above theta)")
add("Mergen clique-fitting CVZ / P3-fitting 3-tensor CVZ / nullcone",
    "upper", "7/2 (or 7 in tensor normalization)", "tensor rank candidate",
    "Bucket 2", "clique-fitting rank/slice/partition/CVZ rates collapse to n/2=3.5",
    "closed (above theta)")
add("Tracer: asyptotic spectrum point from density-matrix/tracial NPA limit (tracial theta_tr)",
    "upper", "unknown; finite-level roots below theta", "limit of relaxations",
    "STEP21 S2", "no finite-level proof of submultiplicativity; growth rate unknown",
    "LIVE open candidate (S2)")

# ---------------- LIVE candidates (unclosed) ----------------
add("S1: weighted-pentagon fixed-type gap / type-adaptive spectral point",
    "upper (if it exists)", "unknown; requires non-uniform type bound < lambda(C5,P*)",
    "would yield a new point in Delta(G) by Zuiddam/Vrana",
    "not closed by Buckets 1-37; STEP21 S1; Step19 Thm D2",
    "only open core with literal missing weighted spectral point; HTS/theta*/minrk* all >= vartheta_w",
    "LIVE (open); not attacked numerically here")
add("S3: mixed Lovasz-Motzkin proportional-rank family Theta_mix(theta)",
    "upper", "Psi_{2,1} <= 10.4342 < theta^2=11.0069; limit unknown",
    "family of upper bounds (non-conic mixed kernel)",
    "not closed by Buckets 1-37; STEP21 S3; Cycle21",
    "fixed-k seals stop at proportional rank; affineness of theta -> log Theta_mix unknown",
    "LIVE (open); not attacked numerically here")
add("S4: Vrana convex-corner functor framework (arbitrary new corner C(G))",
    "upper (framework)", "no concrete candidate value", "definition of spectral point",
    "STEP21 S4; Vrana Thm 5.10",
    "need C1-C4 corner functor strictly between TH and STAB / new; none exists",
    "LIVE framework only (no object)")
add("Non-quantum tensor spectral point zeta in Delta(T_3) \\ {F_theta}",
    "upper (if it exists)", "unknown; would have to give <3.5 on some clique tensor of C7",
    "tensor spectral point", "Stage 11 Sec.3.1; Bucket 30",
    "only F_theta (and support/CVZ functionals) known; all collapse >=3.5 on C7",
    "LIVE existential frontier (no constructed point)")

# ---------------- LOWER-bound directions --------------------------------------
add("Independence number alpha (alpha(C7)=3)", "lower (non-multiplicative)",
    "3; powers alpha(C7^d)^{1/d} -> Theta(C7)", "no", "ground truth / Bucket 18, etc.",
    "not multiplicative; asymptotic subrank is Theta itself", "lower ladder, not upper")
add("Audited record independent sets d=5..10 and d=700 C23 floor", "lower",
    "3.2588407547461085 (d=700); d=10 M=134705 (rate 3.2587...)", "no",
    "PRIOR_STATE / TARGETS", "exact zero-conflict codes", "lower bound only")
add("Entanglement-assisted alpha*, alpha_q, alpha_tr, alpha*(C7)=3.5", "lower on classical Theta",
    "3.5 (alpha*(C7)); alpha*(C7^2) in {10,11}", "quantum/relaxation lower bounds",
    "Bucket 2; COMMON_BRIEF", "alpha* >= Theta; quantum graph parameters are lower relaxations, not upper points",
    "lower direction only (not a sub-theta upper bound)")
add("Projective rank as lower-bound parameter? (repo: upper d/r >= H_f, theta)",
    "upper", ">= 3.5", "no", "Bucket 28, 29", "see ProjRep entry", "closed")
add("Asymptotic rank / subrank of fixed tensors (general)", "lower on tensor rank / subrank",
    "n/a for C7 upper", "no", "Strassen tensor spectrum",
    "not graph upper spectral points; only through clique-tensor pullbacks (>=3.5)",
    "different direction; no upper bound below theta")


def main() -> int:
    out = {
        "agent": "qd-p4-w08",
        "n_entries": len(E),
        "entries": E,
        "live_candidates": [e["name"] for e in E if e["verdict"].startswith("LIVE")],
    }
    (OUT / "screening_ledger.json").write_text(json.dumps(out, indent=2))
    lines = [
        "# SCREENING — asymptotic-spectrum / Strassen–Zuiddam–Vrana points on C7",
        "",
        "Agent `qd-p4-w08`.  Direction = role w.r.t. classical Shannon capacity Θ(C7):",
        "upper-bound spectral point (could beat θ if value < θ) vs lower bound.",
        "Closed Buckets refer to `MASTER_OBSTRUCTION_MAP_2026-12-20.md` Buckets 1–37;",
        "additional sources from the repo prior art are cited inline.",
        "",
        "| # | point / family | direction | value at C7 | spectral point? | closed bucket / source | exact closed assumption | verdict |",
        "|---:|---|---|---:|---|---|---|---|",
    ]
    for i, e in enumerate(E, 1):
        lines.append(
            f"| {i} | {e['name']} | {e['direction']} | {e['value_at_C7']} | "
            f"{e['spectral_point']} | {e['bucket_or_source']} | {e['closed_assumption']} | "
            f"{e['verdict']} |")
    lines += [
        "",
        "## Live (genuinely unclosed) candidates",
        "",
    ]
    for e in E:
        if e["verdict"].startswith("LIVE"):
            lines.append(f"- **{e['name']}** — {e['note'] or e['closed_assumption']}")
    lines += [
        "",
        "## Verdict",
        "",
        "All *known* upper-bound spectral points / submultiplicative upper bounds give",
        "value ≥ θ(C7) = 3.3176672073940954 on C7 (most give 3.5).  The only live",
        "sub-theta route through Δ(𝒢) is a genuinely new point (S1/S2/S3/S4 or a",
        "non-quantum tensor spectral point); no concrete construction was found here.",
        "The numeric axiom checks confirm θ and χ̄_f pass normalization, strong-product",
        "multiplicativity and verified co-homomorphism monotonicity, while natural",
        "mixtures of them fail additivity (geometric) or multiplicativity (arithmetic/",
        "power means) and stay > θ.",
        "",
    ]
    (HERE / "SCREENING.md").write_text("\n".join(lines))
    print("entries:", len(E), "live:", len(out["live_candidates"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
