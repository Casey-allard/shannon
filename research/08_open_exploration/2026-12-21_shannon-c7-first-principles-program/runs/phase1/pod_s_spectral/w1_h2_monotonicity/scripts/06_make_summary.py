"""06_make_summary.py -- aggregate Phase-1 / w1 outputs into summary.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def load(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


def main():
    a = load("01_verify_rho2.json")
    b = load("02_exhaustive_n6.json")
    c = load("03_structured_h2.json")
    d = load("04_pushforward_product.json")
    e = load("05_gap_search.json")
    summary = {
        "worker": "c7-s-w1",
        "phase": "phase1",
        "task": "H2 cohomomorphism monotonicity of rho_2 (level-2 Lasserre / degree-4 SOS bound)",
        "definition": b["definition"],
        "cohom_order": b["cohom_order"],
        "direction_note": (
            "The Phase-1 prose parenthetical 'hom Hbar -> Gbar' for G<=_c H is reversed "
            "relative to both Vrana (S3) and alpha-monotonicity. We use G<=_c H iff "
            "hom(Gbar -> Hbar); H2 is rho2(G)<=rho2(H). Under the literal reversed "
            "direction G=C7,H=C5 is an immediate counterexample (hom C5bar->C7bar exists, "
            "rho2(C7)=3>2=rho2(C5))."
        ),
        "calibration": {
            "cases": {k: {"known": v["known"], "CLARABEL": v["value_CLARABEL"], "SCS": v["value_SCS"]}
                      for k, v in a["cases"].items()},
            "max_abs_error_known": a["max_abs_error_known"],
            "passes_known_calibration": a["passes_known_calibration"],
        },
        "exhaustive_n_le_6": {
            "graph_counts": b["graph_counts"], "total_graphs": b["total_graphs"],
            "max_abs_rho2_minus_alpha": b["max_abs_rho2_minus_alpha"],
            "max_rho2_minus_alpha": b["max_rho2_minus_alpha"],
            "count_rho2_above_alpha_by_1e4": b["count_rho2_above_alpha_by_1e4"],
            "max_abs_CLARABEL_minus_SCS": b["max_abs_CLARABEL_minus_SCS"],
            "H2_pairs_tested": b["H2_pairs_tested"],
            "H2_pairs_by_n": b["H2_pairs_by_n"],
            "H2_tolerance": b["H2_tolerance"],
            "H2_min_margin_rhoH_minus_rhoG": b["H2_min_margin_rhoH_minus_rhoG"],
            "H2_violations": b["H2_violations"],
            "H2_holds": b["H2_holds"],
        },
        "structured": {
            "rho2_table": {k: {"n": v["n"], "alpha": v["alpha"], "rho2": v["rho2"],
                               "rho2_minus_alpha": v["rho2_minus_alpha"]}
                           for k, v in c["rho2"].items()},
            "H2_pairs_up_to_10": {k: c["H2_pairs_up_to_10"][k]
                                  for k in ["n_graphs", "pairs_tested", "holds", "min_margin"]},
            "H2_violations": c["H2_pairs_up_to_10"]["violations"],
            "surjective_hom_pairs_tested": c["surjective_hom_pairs"]["pairs_tested"],
            "surjective_hom_violations": c["surjective_hom_pairs"]["violations"],
            "extended_rho2": c["extended_rho2"],
        },
        "pushforward_proof_checks": d["pushforward_pairs"],
        "supermultiplicativity_checks": d["product_supermultiplicativity"],
        "gap_search": {
            "n_records": len(e["records"]),
            "candidates_with_gap_gt_1e-4": e["candidates_with_gap_gt_1e-4"],
            "all_exact_within_1e-4": e["all_exact_within_1e-4"],
        },
        "proof_status": {
            "H2": "PROVED for all finite graphs (pushforward of degree-4 pseudo-distribution "
                  "along a cohomomorphism; fibers are cliques, moments transform linearly in "
                  "the quotient x_i^2=x_i, x_ix_j=0 on edges). Numerically verified on "
                  "exhaustive n<=6, structured graphs, and explicit injective/non-injective "
                  "pushforward checks.",
            "supermultiplicativity": "PROVED: rho2(G boxtimes H) >= rho2(G) rho2(H) via the "
                                     "product pseudo-distribution rho(U)=mu(pi_G U)nu(pi_H U); "
                                     "its moment matrix is a principal submatrix of the "
                                     "tensor product of extended moment matrices. Numerically "
                                     "checked on C5 x C5 (basis 226, min eig ~ -5e-10, "
                                     "objective 4) and C5 x E2.",
            "H3": "OPEN. H3 is the UPPER-bound submultiplicativity up to C: "
                  "rho2(G boxtimes H) <= C rho2(G) rho2(H). Supermultiplicativity is a "
                  "lower bound and does not imply H3. C>=5/4 from rho2(C5^2)=5>2^2=4. "
                  "H3 with optimal C, or directly rho2(C7^n)^{1/n}<theta, is still missing "
                  "for any all-n upper bound on F_2(C7).",
            "H2_implications": "H2 makes rho_2 cohomomorphism-monotone; combined with "
                               "normalization rho2(K1)=1 and alpha<=rho2<=theta, rho2 is a "
                               "valid monotone relaxation. Because rho2 is supermultiplicative, "
                               "F_2(G)=lim_n rho2(G^n)^{1/n}=sup_n ... exists (Fekete), "
                               "F_2>=Theta and F_2(G)>=rho2(G); but supermultiplicativity is "
                               "not submultiplicativity, so F_2 is not shown to be a spectral "
                               "point and H3 remains the missing upper-control law.",
            "induced_subgraph_monotonicity": "PROVED by extending an optimal pseudo-distribution "
                                            "on G to H with moments involving V(H)\\V(G) set to 0.",
            "plain_hom_monotonicity": "Not true for non-surjective homomorphisms, same as "
                                      "alpha: K1 -> Kbar2 is a hom with rho2(K1)=1<2=rho2(Kbar2). "
                                      "Surjective-homomorphism checks on 7 structured pairs "
                                      "showed no violation (not a theorem here).",
        },
        "rho2_above_alpha_search": "No graph with rho2>alpha was found in exhaustive n<=6, "
                                   "structured named graphs up to n=15, or deterministic "
                                   "random n=7..10 search; all tested values equal alpha to "
                                   "solver accuracy. Consequently all finite H2 tests are "
                                   "automatically monotone; the general proof does not rely "
                                   "on rho2=alpha.",
    }
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("wrote", os.path.join(OUT, "summary.json"))


if __name__ == "__main__":
    main()
