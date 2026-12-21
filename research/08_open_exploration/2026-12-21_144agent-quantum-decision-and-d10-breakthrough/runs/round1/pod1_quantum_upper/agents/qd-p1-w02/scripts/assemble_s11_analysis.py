#!/usr/bin/env python3
"""Assemble outputs/s11_analysis.json from the two exact computation outputs.

Run:
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/assemble_s11_analysis.py
(no numpy needed; deterministic JSON merge + verdict/recommendation text)
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
GRAPH = OUT / "graph_group_analysis.json"
DECOMP = OUT / "s11_moment_decomposition.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def main():
    graph = json.loads(GRAPH.read_text())
    dec = json.loads(DECOMP.read_text())

    V = dec["moment_space_Vk"]
    inv_by_k = dec["invariant_dimension_product_group"]["by_degree"]
    iso_total = dec["full_degree_le_4"]

    # compact table of the S11 isotypic decomposition
    iso_table = {}
    for k in ("1", "2", "3", "4"):
        iso_table[k] = {
            "dim": V[k]["complex_dim_equals_real_dim"],
            "S11_multiplicities": V[k]["S11_multiplicities"],
            "S11_isotypic_dimensions": V[k]["S11_isotypic_dimensions"],
            "S11_invariant_dim": V[k]["S11_invariant_dim_trivial_mult"],
            "S11xAut_orbit_count": inv_by_k[k],
            "S11xAut_orbit_shapes": dec["S11xAut_orbits_on_Vk"][k]["by_block_sizes"],
        }

    analysis = {
        "agent": "qd-p1-w02",
        "pod": "pod1_quantum_upper",
        "shared_task": "task-35",
        "tree": "tree-a7e8c2de89848c9d",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "status": "proved (exact finite-group computation) + written verdict",
        "scope": "Symmetry analysis of the claimed S_11 measurement-permutation symmetry "
                 "of the m=11 degree-4 clique-localizer/NPA model for alpha*(C7 strong-square). "
                 "No SDP solve and no alpha* bound claim.",

        "one_line_verdict": (
            "S_11 on the 11 MESSAGE labels is an exact automorphism of the m=11 NPA/"
            "clique-localizer feasibility set and its degree-4 moment cone; the full symmetry "
            "group is S_11 x Aut(C7^2) (order 11!*392 = 15,647,385,600). "
            "Arbitrary S_11 permutations of 11 VERTEX sites of a fixed configuration are NOT "
            "a symmetry: only the adjacency-pattern-preserving subgroup Aut(pattern) is. "
            "For 11 distinct vertices this is always a proper subgroup of S_11 (explicit "
            "examples have orders 12, 4 and 1); full S_11 occurs only for degenerate multisets "
            "supported inside one 2x2 clique (all pairs confusable)."
        ),

        "verdict": {
            "message_permutation_reading": {
                "object_permuted": "11 measurement/message labels i in {0,...,10}; "
                                   "sites are a=(i,u) with u in Z7^2 (539 sites).",
                "is_full_S11_an_automorphism": True,
                "why": "Every constraint family is invariant under simultaneous permutation of "
                       "message labels: (i) A_i^u >= 0 maps to A_{sigma(i)}^u >= 0; "
                       "(ii) sum_u A_i^u = H maps to sum_u A_{sigma(i)}^u = H; "
                       "(iii) the zero-product set {(i,u,j,v): i!=j, u~v} maps bijectively "
                       "to itself because sigma preserves i!=j and leaves u~v untouched; "
                       "(iv) the toric/localizer families (site localizers, message-clique "
                       "localizers) are permuted bijectively; (v) trace cyclicity and "
                       "Hermiticity are unaffected.  sigma acts trivially on the 49 vertex "
                       "labels, so the C7^2 adjacency pattern is not moved at all.",
                "true_subgroup_of_S11": "the whole S_11 (order 11! = 39,916,800).",
                "full_symmetry_group": "S_11 x Aut(C7^2), order 11!*392 = 15,647,385,600.",
                "residual_stabilizer_of_one_representative_localizer_K_0_Q0":
                    "H_0 = S_10 x D4(Q0), order 10!*8 = 29,030,400.",
            },
            "fixed_11_vertex_site_reading": {
                "object_permuted": "11 chosen vertex sites v_1,...,v_11 in V(C7^2)=Z7^2 "
                                   "(e.g. a fixed-site POVM/projective code configuration).",
                "is_full_S11_an_automorphism": False,
                "criterion": "sigma in S_11 preserves the constraint set iff "
                             "CONF(v_a,v_b) = CONF(v_{sigma(a)}, v_{sigma(b)}) for all a,b, "
                             "where CONF(u,v) = [max(d7(u0-v0),d7(u1-v1)) <= 1] is the "
                             "closed-neighbourhood (equal-or-adjacent) confusability relation.",
                "true_subgroup_of_S11": "Aut of the labelled confusability pattern; for 11 "
                                        "distinct sites, Aut of the induced subgraph of C7^2. "
                                        "Generic configurations have trivial subgroup.",
                "full_S11_only_for_degenerate_multisets": True,
                "degenerate_examples": "all 11 sites identical, or all supported in one 2x2 "
                                       "clique (all pairs confusable): pattern matrix constant, "
                                       "so every permutation of the 11 labels preserves it.",
                "no_full_S11_for_11_distinct_sites": True,
                "no_full_S11_reason": "11 distinct sites always contain both a confusable pair "
                                      "and a non-confusable pair: max clique size is 4 and "
                                      "alpha(C7^2)=10, so neither all-confusable nor "
                                      "all-nonconfusable is possible for 11 distinct vertices.",
            },
            "averaging_and_bound": {
                "symmetrization_preserves_bound_when_constraints_invariant": True,
                "statement": "If C is a convex feasible set invariant under a finite group G "
                             "acting linearly and c is a G-invariant linear objective, then "
                             "x -> (1/|G|) sum_g g.x maps C to C^G and c(x_bar)=c(x); hence "
                             "min_{C} c = min_{C^G} c.  For a feasibility/Farkas-infeasibility "
                             "decision, C = empty iff C^G = empty (average any feasible point; "
                             "the converse is immediate).  Restricting to invariant variables "
                             "is therefore an exact reformulation, neither weaker nor stronger, "
                             "and full S_11-message averaging preserves the m=11 bound.",
                "non_invariant_objective_caveat": "The natural max-p objective p=tau(A_a) at "
                             "one representative site is NOT S_11-invariant.  Feasibility/"
                             "infeasibility of the m=11 model is unaffected, but optimizing p "
                             "after averaging may return a different (lower) value than the "
                             "unreduced maximum.  Use an invariant objective (e.g. sum_i "
                             "tau(A_i^u)) or document the mapping to alpha*<=10; do not "
                             "mistake feasibility for an alpha* value.",
                "fixed_vertex_model_averaging_is_unsound": "When C is not invariant (generic "
                             "11-vertex configuration), averaging over S_11 produces points "
                             "outside C.  Replacing constraints by their S_11-average gives a "
                             "weaker (larger-feasible-set) relaxation; an infeasibility proof "
                             "there is still sound (the original C is a subset), but a feasible "
                             "point of the averaged model proves nothing about C, and the "
                             "averaged model can lose a valid exclusion.  Full S_11 is never a "
                             "symmetry of a non-degenerate fixed-site constraint set.",
                "representative_localizer_caveat": "Keeping only one representative localizer "
                             "K_0(Q0) is exact on the S_11 x Aut-invariant moment subspace "
                             "(then all other localizers are conjugate/equal and PSD follows). "
                             "On unrestricted variables it is a relaxation omitting the other "
                             "localizers; an infeasibility certificate of the relaxed model is "
                             "still a sound exclusion, but feasibility of the relaxed model does "
                             "not imply feasibility of the full model.",
            },
        },

        "counterexample_checks_where_S11_fails_on_sites": {
            "configuration_C1": {
                "sites": graph["eleven_site_configurations"]["C1_clique4_plus7"]["sites"],
                "pattern_aut_order": graph["eleven_site_configurations"]["C1_clique4_plus7"]["pattern_aut_group_order"],
                "failure_witness": graph["explicit_S11_site_counterexample"]["witness"],
                "explanation": "CONF(v_1,v_10)=True but CONF(v_0,v_10)=False.  The transposition "
                               "(0 1) maps the zero-product/orthogonality relation (1,10) to "
                               "(0,10), which is not a relation; the constraint set is not "
                               "preserved.",
            },
            "configuration_C2_reflection_symmetric": {
                "sites": graph["eleven_site_configurations"]["C2_reflection_symmetric"]["sites"],
                "pattern_aut_order": graph["eleven_site_configurations"]["C2_reflection_symmetric"]["pattern_aut_group_order"],
            },
            "configuration_C3_generic_trivial_Aut": {
                "sites": graph["eleven_site_configurations"]["C3_generic"]["sites"],
                "pattern_aut_order": graph["eleven_site_configurations"]["C3_generic"]["pattern_aut_group_order"],
            },
            "configuration_C4_all_same_site": {
                "pattern_aut_order": graph["eleven_site_configurations"]["C4_all_same_site"]["pattern_aut_group_order"],
                "note": "11! = 39,916,800; all pairs confusable (degenerate multiset).",
            },
            "configuration_C5_all_in_one_2x2_clique": {
                "pattern_aut_order": graph["eleven_site_configurations"]["C5_all_in_one_2x2_clique"]["pattern_aut_group_order"],
                "note": "11! = 39,916,800; only 4 distinct vertices but all confusable pairs.",
            },
        },

        "graph_group_computation": {
            "graph": graph["graph"],
            "cliques": graph["cliques"],
            "Aut": graph["aut_known"],
            "Aut_orbits_vertices": graph["aut_orbits_vertices"],
            "Aut_orbits_ordered_vertex_pairs": {
                "count": graph["aut_orbits_ordered_vertex_pairs"]["count"],
                "confusable_orbit_count": graph["aut_orbits_ordered_vertex_pairs"]["confusable_orbit_count"],
                "nonconfusable_orbit_count": graph["aut_orbits_ordered_vertex_pairs"]["nonconfusable_orbit_count"],
                "orbits": graph["aut_orbits_ordered_vertex_pairs"]["orbits"],
            },
            "alpha_C7_sq": graph["independence_number"],
            "max_clique_size": graph["cliques"]["max_clique_size"],
            "clique_Q0_stabilizer_order": graph["clique_Q0_stabilizer"]["order"],
        },

        "S11_action_on_sites_and_variables": {
            "message_sites": {
                "set": "{(i,u): i in 0..10, u in Z7^2}, 539 sites",
                "action": "sigma: (i,u) -> (sigma(i), u)",
                "cycle_structure_examples": {
                    "transposition_(0_1)": "49 disjoint 2-cycles (one for each vertex u) and "
                                           "441 fixed sites (9 other messages x 49 vertices)",
                    "11_cycle": "49 disjoint 11-cycles",
                },
                "representation": "C[539 sites] = triv_{S11}^{49} + std_{S11}^{49} "
                                  "(dim 49 + 49*10 = 539); equivalently 49 copies of the "
                                  "regular representation? No: C^{11}=triv+std, tensored "
                                  "with C^{49} fixed by S11.",
            },
            "localizer_word_space_W": dec["W_S11_decomposition"],
            "tracial_moment_variables_Vk": {
                "definition": "V_k = complex vector space on nonzero cyclic words of length k "
                              "in the site operators A_i^u modulo trace cyclicity and the "
                              "zero-product ideal; real Hermitian dimension equals the "
                              "complex dimension (non-fixed conjugation pairs contribute 2).",
                "S11_character_table_verified": dec["S11_character_table"],
                "S11_action_on_words": "sigma acts by relabelling message indices in every "
                                       "cyclic word; character values and isotypic "
                                       "multiplicities are in moment_isotypic_decomposition.",
            },
            "representative_localizer_stabilizer": {
                "H0": "S_10 x D4(Q0)",
                "order": 29030400,
                "basis": "fixes message 0 and the 2x2 clique Q0 setwise; D4(Q0) is the "
                         "order-8 stabilizer of Q0 in Aut(C7^2).",
            },
        },

        "moment_isotypic_decomposition": iso_table,
        "full_degree_le_4_summary": iso_total,
        "invariant_dimension_summary": {
            "raw_tracial_moment_variables_degree_1_to_4": {
                "total_complex_equals_real_dim": iso_total["total_dim_complex_or_real"],
                "by_degree": {k: V[k]["complex_dim_equals_real_dim"] for k in ("1", "2", "3", "4")},
            },
            "S11_invariants_alone": {
                "definition": "dim V_k^{S11} = number of S11-orbits of nonzero cyclic words "
                              "with vertices held fixed (trivial S11 isotypic multiplicity).",
                "by_degree": {k: V[k]["S11_invariant_dim_trivial_mult"] for k in ("1", "2", "3", "4")},
                "total": iso_total["S11_invariant_dimension"],
            },
            "S11xAut_invariants": {
                "definition": "dim V_k^{S11 x Aut} = number of S11 x Aut x C_k orbits of "
                              "nonzero cyclic words = trivial-isotypic multiplicity under "
                              "the product group; this is the exact invariant subspace "
                              "dimension of the reduced moment SDP.",
                "by_degree": {k: inv_by_k[k] for k in ("1", "2", "3", "4")},
                "total_raw": dec["invariant_dimension_product_group"]["total_raw"],
                "after_sum_rule_elimination": dec["sum_rule_reduced_dimension_note"]["free_symmetric_parameters"],
                "prior_exact_sum_rule_ranks": dec["sum_rule_reduced_dimension_note"]["prior_exact_sum_rule_ranks"],
            },
            "K_lift_reduced_parameter_dimension": dec["K_lift_variable_accounting"],
            "H0_localizer_block_orders": dec["H0_S10xD4_localizer"],
            "S11xAut_localizer_W": dec["S11xAut_localizer_W"],
            "S11xAut_K_master_doubled_block_orders": dec["S11xAut_K_master_doubled_block_orders"],
            "interaction_with_Aut_C7_sq": (
                "S11 (message relabelling) and Aut(C7^2)=D7 wr S2 (order 392, acting on the "
                "49 vertices) commute and generate the direct product of order "
                "15,647,385,600.  Both are exact symmetries of the m=11 NPA/localizer "
                "feasibility set.  Consequently the S11-isotypic components are Aut-"
                "submodules and the joint reduction has block labels (S11 irrep lambda, "
                "Aut irrep rho); dim of joint invariants = #orbits of the product group = "
                "dim (S11-invariants)^{Aut} = dim (Aut-invariants)^{S11}.  The exact "
                "degrees are 1,17,371,33784 raw and 31809 after sum-rule elimination.  "
                "Fixing the representative localizer (message 0, clique Q0) breaks the "
                "symmetry to H0=S10 x D4(Q0), whose plain localizer blocks are "
                "[21,10,6,3,12,6,12,6,24,12] and doubled K blocks are "
                "[42,20,12,6,24,12,24,12,48,24], reproducing the prior w06/w03 counts."
            ),
            "prior_crosscheck": dec["prior_w03_crosscheck"],
        },

        "recommendation_for_reduced_SDP": [
            "1. Use the exact symmetry group S11 x Aut(C7^2) (order 15,647,385,600) for the "
            "m=11 NPA/clique-localizer model; S11 acts on the 11 message labels, Aut acts "
            "on the 49 vertices.  Equivalently, after fixing the representative localizer "
            "(message 0, clique Q0), use the residual stabilizer H0=S10 x D4(Q0) (order "
            "29,030,400) and sample/orbit-sum only the representative block.",
            "2. Do NOT quotient or average over S11 as if it permuted 11 vertex sites of a "
            "fixed configuration.  The true site symmetry there is Aut(induced labeled "
            "confusability pattern): orders 12, 4, 1 for the explicit C1, C2, C3 examples, "
            "with full S11 only in degenerate clique-supported multisets.  Generic fixed-site "
            "models must keep all 11 vertex labels and only use their actual pattern "
            "stabilizer.",
            "3. Build the reduced SDP in the orbit/isotypic basis: variables are the "
            "S11 x Aut-orbit sums of cyclic monomials (1,17,371,33784 orbits at k=1..4; "
            "31,809 symmetric free parameters after the prior exact sum-rule ranks "
            "(0,1,23,2340), or the 4,957-variable K-lift subspace 392+20+1463+3082 after "
            "zero-orbit elimination; 4,954 with the 3 zero X orbits imposed).  The PSD "
            "blocks in the H0 representative-localizer formulation are the ten doubled K "
            "blocks [42,20,12,6,24,12,24,12,48,24] (or under full S11 x Aut on W, "
            "20 plain blocks: triv x A1_p multiplicity 2, triv x rho multiplicity 1 for "
            "the other 9 Aut irreps in C[V], std x rho multiplicity 1 for all 10, doubled "
            "for the K master block).",
            "4. Symmetrization is exact only for an invariant feasible set and a group-"
            "invariant objective.  For the m=11 decision (feasibility vs Farkas "
            "infeasibility) S11 x Aut averaging preserves the answer and the bound.  For "
            "numerical optimization use a group-invariant objective or an explicitly "
            "symmetrized one (e.g. sum_i tau(A_i^u)); the single-site p=tau(A_a) is not "
            "S11-invariant.  In the fixed-site reading, S11-averaging constraints is a "
            "weakening and cannot be used to claim an alpha* exclusion unless the original "
            "(unstymmetrized) constraint set is retained.",
            "5. For a dual/Farkas certificate, reconstruct the full moment vector from the "
            "orbit variables by (i) assigning one value per S11 x Aut orbit, (ii) expanding "
            "the representative localizer entries through the H0 action with zero orbits "
            "set to zero, and (iii) verifying all original (unreduced) linear equalities "
            "and PSD blocks.  This gives the explicit reconstruction map required by the "
            "rational Farkas certificate format; every rational dual should be checked on "
            "the full 4,957-variable lift (with 552 zero rows and sum-rule equalities "
            "accounted for) and on the H0 blocks.",
        ],

        "evidence_files": {
            "scripts/s11_group_analysis.py": {
                "sha256": sha256_file(ROOT / "scripts" / "s11_group_analysis.py"),
                "output": "outputs/graph_group_analysis.json",
                "output_sha256": sha256_file(GRAPH),
            },
            "scripts/s11_moment_decomposition.py": {
                "sha256": sha256_file(ROOT / "scripts" / "s11_moment_decomposition.py"),
                "output": "outputs/s11_moment_decomposition.json",
                "output_sha256": sha256_file(DECOMP),
            },
            "scripts/assemble_s11_analysis.py": {
                "sha256": sha256_file(ROOT / "scripts" / "assemble_s11_analysis.py"),
            },
            "captured_logs": ["logs/s11_group_analysis.log", "logs/s11_moment_decomposition.log"],
            "report": "S11_REPORT.md",
        },

        "reproduce": [
            "cd runs/round1/pod1_quantum_upper/agents/qd-p1-w02",
            "CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 "
            "OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "
            "scripts/s11_group_analysis.py",
            "CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 "
            "OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "
            "scripts/s11_moment_decomposition.py",
            "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error "
            "scripts/assemble_s11_analysis.py",
        ],

        "falsifier": (
            "Rerun both scripts.  A counterexample to the message-S11 verdict would be an "
            "explicit constraint family of the m=11 NPA/localizer model not mapped "
            "bijectively to itself by the transposition (0 1) or 11-cycle (the scripts "
            "check all five families), or a mismatch in the exact S11 character "
            "orthogonality/hook-dimension checks.  A counterexample to the fixed-site "
            "verdict would be an 11-distinct-vertex configuration whose confusability row "
            "pattern is constant (requires a clique or independent set of size 11, "
            "impossible with max clique 4 and alpha(C7^2)=10), or a transposition of two "
            "sites with equal confusability rows in C1/C2/C3 that is not in the enumerated "
            "pattern stabilizer.  Any wrong orbit count (expected (1,17,371,33784) and "
            "shapes (10,7),(109,208,54),(3850,9856,6858,11485,1735)) or wrong K-lift "
            "accounting (4957, E zero 162, T zero 84) falsifies the corresponding exact "
            "computation."
        ),

        "raw_outputs": {
            "graph_group_analysis": graph,
            "s11_moment_decomposition": dec,
        },
    }

    target = OUT / "s11_analysis.json"
    target.write_text(json.dumps(analysis, indent=2, sort_keys=True))
    print("wrote", target, "bytes", target.stat().st_size)


if __name__ == "__main__":
    main()
