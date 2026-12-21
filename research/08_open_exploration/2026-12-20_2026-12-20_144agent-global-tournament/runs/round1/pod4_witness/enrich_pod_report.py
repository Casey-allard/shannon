#!/usr/bin/env python3
"""Add verified scientific findings to POD_REPORT.json and render POD_REPORT.md."""
from __future__ import annotations
import json
from pathlib import Path

POD = Path(__file__).resolve().parent
base = json.loads((POD / "POD_REPORT.json").read_text())
lead = json.loads((POD / "p4-lead" / "output.json").read_text())

verified_records = [
    {"d": 4, "M": 108, "rate": 3.223709795471, "witness": "data/seed_d4_108.txt", "status": "verified 0 conflicts"},
    {"d": 5, "M": 367, "rate": 3.257865966784, "witness": "data/seed_d5_367.txt", "status": "verified 0 conflicts"},
    {"d": 6, "M": 1109, "rate": 3.217278013254, "witness": "data/seed_d6_1109.txt", "status": "verified 0 conflicts"},
    {"d": 6, "M": 1118, "rate": 3.221614964573, "witness": "data/d6_stage25_1118.txt", "status": "verified 0 conflicts (corrected d=6 record; = d6_chiral_1118_champion.json vertices = d6_sprint25_champion.json vertices)"},
    {"d": 6, "M": 1118, "rate": 3.221614964573, "witness": "data/d6_stage25_1118_cycle2.txt", "status": "verified 0 conflicts (second distinct d=6 M=1118 set = d6_cycle2_champion.json vertices; intersection 718, union 1518)"},
    {"d": 7, "M": 3686, "rate": 3.232272032089, "witness": "data/seed_d7_3686.txt", "status": "verified 0 conflicts (highest d=7 record)"},
    {"d": 7, "M": 3670, "rate": 3.230263938885, "witness": "data/d7_WIT_STRIKE3_3670_coords.txt", "status": "verified 0 conflicts (= pure product 367x10)"},
    {"d": 8, "M": 12143, "rate": 3.239968212767, "witness": "data/d8_stage21_12143.txt", "status": "verified 0 conflicts (highest verified d=8 record; Stage21C1 lift)"},
    {"d": 8, "M": 12119, "rate": 3.239167066444, "witness": "data/d8_venn_12119.txt", "status": "verified 0 conflicts (Pow8Lower block union; stage25 venn also 12119, intersection 8)"},
    {"d": 8, "M": 12111, "rate": 3.238899709160, "witness": "data/d8_WIT_STRIKE3_12111_coords.txt", "status": "verified 0 conflicts (= pure product 367x33)"},
    {"d": 8, "M": 12117, "rate": 3.239100241604, "witness": "repo stage25 d8_h6_3x5_nonbase_12117.json / d8_column_lns_champion.json", "status": "verified 0 conflicts (same set; extra d8 record)"},
    {"d": 8, "M": 11668, "rate": 3.223847965319, "witness": "repo stage25 d8_venn_champion.json", "status": "verified 0 conflicts"},
    {"d": 8, "M": 11319, "rate": 3.211633708330, "witness": "repo stage12 decoded_coset_d8_k3_M11319.txt", "status": "verified 0 conflicts"},
    {"d": 8, "M": 10633, "rate": 3.186632467738, "witness": "data/d8_quotient_10633.txt", "status": "verified 0 conflicts; translation period H=49 (217 cosets); Fourier support rank 6<8"},
    {"d": 8, "M": 10290, "rate": 3.173598058981, "witness": "data/d8_chiral_10290.txt", "status": "verified 0 conflicts"},
    {"d": 8, "M": 9996, "rate": 3.162119518609, "witness": "data/d8_top5404_9996.txt", "status": "verified 0 conflicts"},
    {"d": 8, "M": 9009, "rate": 3.121293251366, "witness": "data/d8_func_9009.txt", "status": "verified 0 conflicts"},
    {"d": 8, "M": 8849, "rate": 3.114309527509, "witness": "repo stage12 decoded_r2_d8_PSL2_7_8pt_s0_M8849.txt", "status": "verified 0 conflicts"},
    {"d": 8, "M": 8060, "rate": 3.078164889863, "witness": "data/d8_func_probe_8060.txt", "status": "verified 0 conflicts"},
]

findings = {
    "verified_records": verified_records,
    "d6_record_correction": {
        "brief_prose": "d=6 near M=1109",
        "verified_repo_records": [1118, 1117, 1116, 1114, 1113, 1110],
        "max_verified_M": 1118,
        "rate": 3.2216149645731527,
        "two_distinct_M1118_sets": True,
        "intersection_two_M1118_sets": 718,
        "union_two_M1118_sets": 1518,
        "sources": [
            "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json",
            "research/04_specialized_attacks/stage25_theta_c7/primal/d6_cycle2_champion.json",
            "research/04_specialized_attacks/stage25_theta_c7/primal/d6_sprint25_champion.json"
        ],
        "worker_evidence": "p4-w02 (171 rows scanned: 146 pass, 25 fail clouds; bitmask + orthogonality cross-checks); p4-w13 independent verification; p4-lead exact verifier",
        "note": "All 25 failures were non-independent cloud candidates (1-611 conflicting pairs), not independent witnesses."
    },
    "product_table": {
        "all_45_products_zero_conflicts": True,
        "best_pure_product_by_d": {
            "6": {"M": 1101, "factorization": "367x3", "rate": 3.213398252425},
            "7": {"M": 3670, "factorization": "367x10", "rate": 3.230263938885},
            "8": {"M": 12111, "factorization": "367x33", "rate": 3.238899709160}
        },
        "record_gain_over_best_product": {"6": 8, "7": 16, "8": 32},
        "not_products": {"d6_1109": "prime M, no factorizing coordinate split; d6 record 1118 also non-product search result",
                          "d7_3686": "no factorizing split (3686=2*19*97)",
                          "d8_12143": "prime M, no factorizing split"},
        "provenance_notes": "d7 3670 and d8 12111 equal products of CRYSTAL367 (decoded WIT_STRIKE2_D5_FINAL) with explicit 10-pt / 33-pt factors, not the staged Stage12 seeds; d6 1109 not product."
    },
    "structural_counterexamples": {
        "linear_subgroup_codes": [
            {"d": 4, "k": 2, "M": 49, "rate": 2.645751311065, "fourier_support_rank": 2, "ratio_to_record": 0.453704},
            {"d": 5, "k": 3, "M": 343, "rate": 3.214095849716, "fourier_support_rank": 2, "ratio_to_record": 0.934605},
            {"d": 6, "k": 3, "M": 343, "rate": 2.645751311065, "fourier_support_rank": 3, "ratio_to_record": 0.309288},
            {"d": 7, "k": 3, "M": 343, "rate": 2.302421723940, "fourier_support_rank": 4, "ratio_to_record": 0.093055},
            {"d": 7, "k": 4, "M": 2401, "rate": 3.040277081829, "fourier_support_rank": 3, "ratio_to_record": 0.651384},
            {"d": 8, "k": 4, "M": 2401, "rate": 2.645751311065, "fourier_support_rank": 4, "ratio_to_record": 0.197727}
        ],
        "linear_notes": "All exact 0 conflicts. H ∩ {-1,0,1}^d = {0}; Fourier transform flat on H^perp (support 7^{d-k}, all coefficients = 7^k unnormalized), F7-rank d-k < d. Leading witnesses: d5 M=343 = 93.46% of M=367 record; d7 M=2401 = 65.14% of M=3686 record. Independent workers p4-w10 and p4-w23 and lead structural_probe agree. Impossible larger k by 7^k > theta^d: (4,3),(5,4),(6,4),(7,5),(8,5); (4,3),(5,4) also exhaustive hyperplane proof. Prior d4 H4=(1,2,3,1)^perp is NOT independent (10 forbidden nonzero vectors).",
        "periodic_coset_union_codes": {
            "d8_10633": {"period_H": 49, "H_rank": 2, "occupied_cosets": 217, "fourier_support": "all H^perp (117649 modes)", "fourier_rank_bound": 6, "conflicts": 0},
            "new_periodic_witnesses": [
                {"d": 4, "k": 1, "M": 70}, {"d": 4, "k": 2, "M": 98},
                {"d": 5, "k": 1, "M": 224}, {"d": 5, "k": 2, "M": 343},
                {"d": 6, "k": 1, "M": 756}, {"d": 6, "k": 2, "M": 1029},
                {"d": 7, "k": 1, "M": 2569}, {"d": 7, "k": 2, "M": 3430},
                {"d": 8, "k": 1, "M": 7763}, {"d": 8, "k": 2, "M": 10976}
            ],
            "best_new": {"d": 8, "M": 10976, "rate": 3.199304024304, "period_H": 49, "occupied_cosets": 224, "fourier_rank_bound": 6, "conflicts": 0, "note": "improves periodic d8 10633 by +343; below overall 12143"},
            "record_periods": "d8 12143/12119/12111 have trivial translation period; heavy-mode Fourier rank 8/8 (p4-w11, p4-w08)"
        },
        "flat_spectrum_witnesses": [
            {"d": 4, "M": 103, "rate": 3.18573, "max_F_over_M": 0.34790, "L4_over_DC4": 1.56007, "record_ratio": 0.68461, "pct_record": 95.4},
            {"d": 5, "M": 314, "rate": 3.15781, "max_F_over_M": 0.27199, "L4_over_DC4": 1.38568, "record_ratio": 0.67406, "pct_record": 85.6},
            {"d": 6, "M": 942, "rate": 3.13094, "max_F_over_M": 0.15184, "L4_over_DC4": 1.28614, "record_ratio": 0.67918, "pct_record": 84.9},
            {"d": 7, "M": 2746, "rate": 3.09915, "max_F_over_M": 0.14908, "L4_over_DC4": 1.23464, "record_ratio": 0.69248, "pct_record": 74.5}
        ],
        "flat_notes": "All exact 0 conflicts (p4-w12). Zero modes above 0.5M at all d (records have 16,22,4,16,48). d7 3670 record max ratio 0.77409. Refutes universal Bohr-concentration/heavy-peak structure; sizes 74.5-95.4% of records.",
        "slice_counterexamples": {
            "record_1D_slice_facts": {"d4": "max/min 1.2142857", "d5": "1.1666667", "d6_1109": "44.875 (coord5 [19,40,327,8,359,8,348])", "d7_3686": "1.9573333", "d7_3670": "2.0 (product)", "d8_12143": "1.4877384", "d8_12119": "1.9927602", "d8_12111": "1.5", "d8_10633": "1.48"},
            "venn_12119_min_slice": "1105 at column 1 value 1; matches metadata",
            "counterexamples": [
                {"id": "ce1", "d": 8, "M": 3686, "desc": "embed d7 3686 as {(0,v)}: six empty 1D slices, 322/1372 empty 2D, 7316/19208 empty 3D"},
                {"id": "ce2", "d": 7, "M": 1109, "desc": "shifted embed d6 1109 at coord0=5: six empty 1D slices"},
                {"id": "ce3", "d": 7, "M": 3670, "desc": "product d5 367 x d2 10: last-two-coordinate counts 367/734, 39 empty 2D slices"},
                {"id": "ce4_ce5", "d": 8, "M": "7356 and 8465", "desc": "unequal two-/three-slice stacks: 5 and 4 empty 1D slices"},
                {"id": "ce6", "d": 8, "M": 3686, "desc": "lift d7 3686 with appended labels [2000,1000,300,150,100,80,56]: all slices nonempty, min/max ratio 35.7143"}
            ],
            "scope": "All exact 0 conflicts; smaller than smallest d8 record 10633; refute universal slice-balance claims U1-U8, not high-density claims."
        },
        "local_obstruction": {
            "d6_1109": {"outside": 116540, "conflict_degree_min": 1, "max": 21, "free_vertices": 0, "private_candidates": 620, "one_for_one_swaps": 620, "free_after_each_swap_max": 0, "one_for_two_candidate_pairs": 2, "compatible_pairs": 0, "conclusion": "M=1110 not reachable from 1109 by <=1 removal + 2 additions"},
            "d7_3686": {"outside": 819857, "conflict_degree_min": 1, "max": 43, "free_vertices": 0, "private_candidates": 1261, "one_for_one_swaps": 1261, "free_after_each_swap_max": 0, "one_for_two_candidate_pairs": 4, "compatible_pairs": 0, "conclusion": "M=3687 not reachable from 3686 by <=1 removal + 2 additions"}
        },
        "search_negatives_not_upper_bounds": {
            "d6": "4,000,000 SA proposals (8 runs) + 60,000 LNS iterations from 1109: best feasible stayed 1109; overall best verified d6 = 1118 (pre-existing Stage25, verified by p4-w13)",
            "d7": "190,000 neutral steps + 5,933 forced-insertion cavity trials from 3686: 0 improvements, best 3686 (p4-w14, status numerical)",
            "d8": "exact exhaustive LNS k=1 all centers, k=2 32793/34595 support pairs, k=3 70961/82307 support triples: 0 winners; stochastic 20k swaps/3k pair swaps/cluster LNS/wedge triples: 0 improvements; best 12143 (p4-w15, status numerical)"
        }
    },
    "fourier_diagnostics": {
        "note": "All Fourier numbers are float64 numerical (Parseval residuals ~1e-16); independence inputs exact 0-conflict.",
        "p4-w18_d4_d5_d6": {"max_nonDC_ahat_over_M": [0.684613, 0.674063, 0.679184],
                              "B0_total_share_pct": [11.1151, 8.0457, 4.7750],
                              "B0_nonDC_share_pct": [6.9286, 5.9929, 3.8689],
                              "signed_coset_3consec_share_pct": [92.6368, 91.7738, 88.9236],
                              "literal_3consec_residue_share_pct": [83.3076, 80.9192, 66.4126],
                              "heavy_rank_at_0.5peak": ["38 modes rank 4/4", "76 modes rank 5/5", "46 modes rank 6/6"],
                              "effective_support": [338.1668, 1503.2532, 16116.8431],
                              "norm_L4": [21.431756, 49.553171, 44.810704]},
        "p4-w19_d7_d8": {"max_nonDC_ahat_over_M": {"3686": 0.692482, "3670": 0.774094, "12143": 0.607904, "12119": 0.701608, "12111": 0.672183},
                          "three_consec_coset_mass": {"3686": 0.892838, "3670": 1.0, "12143": 0.839825, "12119": 0.925736, "12111": 0.880109},
                          "B0_nonDC": {"3686": 0.020461, "3670": 0.019250, "12143": 0.012001, "12119": 0.012320, "12111": 0.010187},
                          "heavy_rank": "all assigned records full rank d/d at moderate thresholds (d7 3686 17 modes; d7 3670 49 modes; d8 12143 19, 12119 25 modes at >=0.5M; 12111 91 modes at >=0.4M); remain full through t=0.05"},
        "definition_caveats": [
            "Map 'B1 Parseval share 63.4% -> 24.2%' NOT reproduced under Hamming-weight-1 or tested coset definitions (b=1 Hamming shares 0.000420,0.000163,0.009970,0.000965 for d4..d7 3686; max over F7-linear dual bases 0.180759,0.101835,0.030461,0.022241). Nearby energy share at |xhat|>=0.2M: 0.653779,0.498148,0.243806,0.239234 — unconfirmed definition difference.",
            "Map 'B0 mass 1.75-2.05% across d=4..7' only holds for d=7 records under p4-w21 definition (d4 6.93%, d5 5.99%, d6 3.87%, d7 2.046%/1.925%).",
            "S3 eff for d7 3686 reproduced as 0.094714 (surplus 10.558x); map quoted 0.1003 (5.6% relative off; original exp122/exp123 files not found).",
            "88-93% 3-consecutive-coset mass reproduces only under signed-coset reading, not literal affine residues.",
            "All records (d4..d8 seeds) show full F7 heavy-mode rank at moderate thresholds; this is record-specific and fails for linear/periodic/flat counterexamples."
        ]
    },
    "additive_energy_and_U3": {
        "exact_E_add": {"d4_108": 249980, "d5_367": 6674267, "d6_1109": 55111833, "d7_3686": 1871432138, "d7_3670": 3338803234, "d8_12143": 38051304563},
        "E_add_over_M3": {"d4_108": 0.1984421836, "d5_367": 0.1350222633, "d6_1109": 0.0404064054, "d7_3686": 0.0373687087, "d7_3670": 0.0675449108, "d8_12143": 0.0212515967},
        "exact_random_ratio": {"d4_108": 3.21086, "d5_367": 4.99275, "d6_1109": 3.60928, "d7_3686": 7.45368, "d7_3670": 13.51873, "d8_12143": 9.36025},
        "exact_P_and_U3": {"d4_108": {"P": 1944768, "U3": 0.1247131920}, "d5_367": {"P": 87734725, "U3": 0.0758841965}, "d6_1109": {"P": 609745453, "U3": 0.0365468080}, "d7_3686": {"P": 53205914928, "U3": 0.0241491500}},
        "identity": "sum_k |hat x(k)|^4 = 7^d E_add verified rel err <=1e-15; P exact via sum_c E_add(S_c).",
        "contrast_not_universal": "linear d5 M=343: E_add=343^3=40,353,607, P=343^4=13,841,287,201, U3=1/7, E_add/E_add(random)=38.47; uniform random d5 M=367: E_add=1,335,475, ratio 0.99901, U3=0.0509250",
        "map_caveat": "Map E_add/M^3=0.704 matches d=1 set {0,2,4} (19/27); map U3 values 0.407->0.161->0.0273 not reproduced by standard U3; map 13.69x random not exact for staged d7 (7.45x 3686, 13.52x 3670 under vetted baseline; w23 reports 7.071x/12.820x under a different baseline)."
    },
    "S3_B0_diagnostics": {
        "B0_exclDC_pct": {"d4": 6.9286, "d5": 5.9929, "d6": 3.8689, "d7_3686": 2.0461, "d7_3670": 1.9250},
        "B0_inclDC_pct": {"d4": 11.1151, "d5": 8.0457, "d6": 4.7750, "d7_3686": 2.4845, "d7_3670": 2.3621},
        "suppression_vs_5over7_pow_d": {"d4": 3.757, "d5": 3.103, "d6": 3.433, "d7_3686": 4.636, "d7_3670": 4.928},
        "S3_eff": {"d4": 0.351807, "d5": 0.240658, "d6": 0.110718, "d7_3686": 0.094714, "d7_3670": 0.186239},
        "S3_surplus": {"d7_3686": 10.558, "d7_3670": 5.369},
        "exact_identity": "Re S3_tot = N^2 M for every 0-1 indicator (verified <=4.1e-16 rel).",
        "universality_killed": "Linear subgroup codes have exact phase efficiency 1.0 (F=M 1_{K^perp}>0, S3_abs=S3_tot), B0 exclDC shares 12.5% (d5) / 7.0175% (d7), far above same-d records. So low S3 efficiency / B0 suppression is record-specific, not universal."
    },
    "structural_claims_ledger": [
        {"id": "P1", "claim": "Large independent sets have full F7-rank d/d of heavy b=1 modes", "verdict": "REFUTED as universal (survives for records only)", "counterexample": "linear d5 M=343 rank 2/5 (93.46% of record); linear d7 M=2401 rank 3/7 (65.14%); periodic d8 M=10976 rank <=6/8; d8 10633 rank 6/8"},
        {"id": "P2", "claim": "b=1 Parseval share lies in observed band / decreases monotonically with d", "verdict": "REFUTED as universal; map number not reproduced under tested definitions (definition ambiguity)", "counterexample": "linear d5 M=343 b=1 share=0.5; records standard-basis b1 ~0.1-1%"},
        {"id": "P3", "claim": "88-93% heavy mass in 3 consecutive cosets", "verdict": "under-specified; reproduces for d4-d7 seeds under signed-coset reading (92.64/91.77/88.92%) but not literal affine residues (83.31/80.92/66.41%); not universal", "counterexample": "linear/periodic codes concentrate on a subspace"},
        {"id": "P4", "claim": "max|xhat| in [0.65,0.71] for record-like codes", "verdict": "REFUTED as universal; record-specific (d7 3670 0.774, d8 12143 0.608)", "counterexample": "flat codes max/M 0.348 (d4 M=103), 0.272 (d5 314), 0.152 (d6 942), 0.149 (d7 2746); linear codes max/M=1.0"},
        {"id": "P5", "claim": "B0 mass in 1.75-2.05% across d=4..7", "verdict": "REFUTED across d=4..6 under explicit definition (6.93/5.99/3.87%); record-specific d=7; linear d5 12.5%", "counterexample": "p4-w21 measurements"},
        {"id": "P6", "claim": "Additive energy ratios monotone / universal growth", "verdict": "REFUTED as universal", "counterexample": "linear d5 M=343: E_add=M^3, ratio 38.47; random d5 M=367 ratio 0.999; w20 data non-monotone across records"},
        {"id": "P7", "claim": "S3 phase coherence ~100% / eff ~0.1003", "verdict": "under-specified normalization; proxy eff 0.094714 for 3686 (10.558x surplus); NOT universal", "counterexample": "linear codes eff=1.0 exactly; d4 0.3518, d6 0.1107"},
        {"id": "P8", "claim": "All large independent sets are Bohr-structured (inverse theorem)", "verdict": "OPEN conjecture; flat-spectrum witnesses show large non-Bohr sets at 74.5-95.4% of record sizes (max/M 0.15-0.35)", "counterexample": "p4-w12 flat codes"},
        {"id": "P9", "claim": "Balanced / positive 1D slices", "verdict": "REFUTED as universal", "counterexample": "embedded d7 3686 in d8: 6 empty 1D slices; d6 1109 actual record has slice ratio 44.875; d8 unequal stacks 7356/8465"},
        {"id": "P10", "claim": "Records have trivial translation stabilizer / are product-like", "verdict": "partly refuted: d8 10633 has period H of order 49 (217 cosets); new periodic witnesses up to M=10976; 3670/12111 are pure products; 3686/12143 not products", "counterexample": "p4-w11 periodic codes; p4-w07 provenance"},
        {"id": "P11", "claim": "Large sets cannot be flat-spectrum", "verdict": "OPEN conjecture; flat witnesses up to 74.5% of record size (p4-w12) and linear codes flat on support", "counterexample": "flat d7 M=2746"},
        {"id": "P12", "claim": "Full affine rank", "verdict": "REFUTED as universal (embedded d7 in d8 has affine rank 7/8)", "counterexample": "p4-w23 witnesses"}
    ],
    "caveats_and_open": [
        "No asymptotic upper bound is claimed anywhere; all results are finite exact witnesses/diagnostics or numerical negatives.",
        "No candidate was entered into the gate: all submission.json have is_candidate=false, gate_passed=false.",
        "d=6 brief prose is stale: exact M=1118 witnesses exist and verify; 1118^(1/6)=3.2216149645731527.",
        "d=8 M=12127 is prose/metadata only in this checkout (no explicit coordinates; external /mnt/nvme2tb unavailable); unverified and superseded by 12143.",
        "Map B1-share 63.4%->24.2%, S3 eff 0.1003, and B0 band 1.75-2.05% across d=4..7 were not reproduced under natural explicit definitions; flagged as definition ambiguities (p4-w18/w19/w21).",
        "results/best_d8_h49_cosets.txt stores stale 215-coset baseline M=10535; final 217-coset M=10633 lives in checks/d8_M10633.txt (p4-w05).",
        "Local-search negatives (p4-w13/w14/w15) and local obstruction counts (p4-w17) are not global optimality or upper bounds.",
        "Random-baseline ratios for additive energy differ slightly between w20 (vetted exact Fraction formula) and w23 (alternative baseline); exact E_add values agree."
    ],
    "blockers": [],
    "deliverable_summary": {
        "pod_dir": str(POD),
        "headcount": 24,
        "lead_dir": "p4-lead/",
        "worker_dirs": [f"p4-w{i:02d}/" for i in range(1, 24)],
        "roster": "ROSTER.json",
        "worker_guide": "POD_WORKER_GUIDE.md",
        "staged_data": "data/",
        "report": "POD_REPORT.md / POD_REPORT.json",
        "artifact_completeness": "24/24 dirs contain submission.json, script.py, README.md and captured output; validated by build_pod_report.py"
    }
}

base["scientific_findings"] = findings
(POD / "POD_REPORT.json").write_text(json.dumps(base, indent=2) + "\n", encoding="utf-8")

# ---------------- Markdown ----------------
L = []
A = L.append
A("# Pod 4 — High-d Extremal Witness & Counterexample Lab (`pod4_witness`)")
A("")
A("**Tree:** `c5f2cc0dd3e255de` · **Task:** `task-4` · **Pod lead:** `pod4-witness` · **Headcount:** 24 (lead + 23 direct workers `p4-w01`…`p4-w23`).")
A("")
A("**Round 1 status:** all 24 members delivered `submission.json`, runnable `script.py`, exact captured output, and `README.md` in their own directory under")
A("`research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/`.")
A("No subagents were spawned by workers; no cross-pod reads; no protected path modified; no asymptotic upper bound claimed anywhere.")
A("Status vocabulary counts: 19 × `computer-assisted (exact arithmetic)`, 5 × `numerical`; all `is_candidate=false`, `gate_passed=false`.")
A("")
A("## 1. Verified high-d records (standalone exact zero-conflict verifiers)")
A("")
A("Every number below was reproduced by an exact integer bitmask/bitset verifier (or independent second algorithm) on explicit coordinates; no prose M value was accepted without verification.")
A("")
A("| d | M | rate M^(1/d) | witness (staged, under `data/`) | status |")
A("|---:|---:|---:|---|---|")
for r in verified_records:
    A(f"| {r['d']} | {r['M']} | {r['rate']:.12f} | `{r['witness']}` | {r['status']} |")
A("")
A("### 1.1 d=6 record correction (important prose/staged mismatch)")
A("")
A("The brief/map quote the d=6 record as ~M=1109, but the repository already contains **exact M=1118 d=6 independent sets** (two distinct sets, intersection 718, union 1518), verified independently by `p4-w02`, `p4-w13` and the lead:")
A("")
A("- `research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json` `.vertices` (equals `d6_sprint25_champion.json` `.vertices`; staged `data/d6_stage25_1118.txt`) → **1118 unique, 0 conflicts, rate 1118^(1/6)=3.2216149645731527**;")
A("- `research/04_specialized_attacks/stage25_theta_c7/primal/d6_cycle2_champion.json` `.vertices` (staged `data/d6_stage25_1118_cycle2.txt`) → **1118 unique, 0 conflicts**.")
A("")
A("`p4-w02` scanned 171 d=6 candidate rows: **146 pass**, 25 fail (all non-independent cloud candidates, 1–611 conflicts); other verified d=6 sizes: 1117, 1116, 1114, 1113, 1110. Label-vs-size mismatches documented (`witness_wa_c2_d6_twoplane_1107.txt` verifies M=1102; `d6_Y6_1118_primitive` verifies M=1080).")
A("")
A("### 1.2 d=8 record ladder and provenance")
A("")
A("Highest verified d=8: **M=12143**, rate **3.2399682127669966**, sha256 `79e5decb…2aa59` of `data/d8_stage21_12143.txt` (0 conflicts over 73,720,153 pairs; independently checked by lead, p4-w04, p4-w06 with a second algorithm, p4-w09, p4-w11, p4-w19).")
A("")
A("- 12143 = Stage21C1 heterogeneous lift: 70-vertex catalyst in C5⊠C7^3 (h-counts `[28,5,10,22,5]`, 0 conflicts / 2,415 pairs) lifted via τ(h)=2h mod 5 against baseR5 fibers `[359,8,341,26,8]` parsed from `ShannonC7/TandonDataLower.lean`; arithmetic `28·359+5·341+10·8+22·8+5·26 = 10052+1705+80+176+130 = 12143`; regenerated row-for-row; theorem lives in `ShannonC7/Stage21Records.lean` (not `Stage21C1.lean`).")
A("- 12119 = `Pow8Lower.lean` 7-block union: `31·359+29·8+1·8+2·8+2·26+2·322+2·19 = 11129+232+8+16+52+644+38 = 12119`; regenerated block union 0 conflicts and stage25 venn witness 0 conflicts (they intersect in 8 points).")
A("- 12111 = pure product 367×33 (WIT_STRIKE3 D8 decoded big-endian base-7; 0 conflicts / 73,332,105 pairs).")
A("- Additional verified d=8: 12117 (two identical sources), 11668, 11319, 10633, 10290, 9996, 9009, 8849, 8060.")
A("- **12127 is unverified prose/metadata only**: no explicit coordinates found in this checkout; the referenced `/mnt/nvme2tb/.../core_d8_12127.txt` is absent; superseded by 12143.")
A("- Prior `d8_quotient_10633` claim confirmed (10633 unique, 0 conflicts, 217 H-orbits of size 49); note `results/best_d8_h49_cosets.txt` is a stale 215-coset baseline (M=10535).")
A("")
A("### 1.3 d=7 and lower")
A("")
A("`p4-w03` verified all **38/38** discovered d=7 witness files (36 coordinate + 2 integer base-7), 32 distinct vertex sets, 0 failures. Highest: **3686** (rate 3.2322720320894334, sha256 `a03c2231…f80c9a`, 0 conflicts / 6,791,455 pairs), then 3670 (rate 3.2302639388852024, 0 conflicts), 3684, 3674, 3673, 3564… `p4-w16` verified all bases and all 45 unordered product factorizations: 0 conflicts throughout.")
A("")
A("## 2. Product lifts vs records")
A("")
A("| d | best pure product | M | rate | best record M | gap |")
A("|---:|---|---:|---:|---:|---:|")
A("| 6 | 367×3 | 1101 | 3.213398252425 | 1109 (and repo 1118) | +8 (+9) |")
A("| 7 | 367×10 | 3670 | 3.230263938885 | 3686 | +16 |")
A("| 8 | 367×33 | 12111 | 3.238899709160 | 12143 | +32 |")
A("")
A("Provenance (`p4-w07`): d7 3670 and d8 12111 are pure products of `CRYSTAL367` (= decoded `WIT_STRIKE2_D5_FINAL`, not the staged Stage12 seed) with explicit 10-pt / 33-pt factors; 3686, 12143 and 1109 are **not** products. No containment among records under exhaustive signed-dihedral + translation alignment (`p4-w08`); d7 3686 vs 3670 raw overlap 37, best aligned overlap 550; all unions have many cross-conflicts (d7 33,295; d8 144,932–168,470). Translation stabilizers: order 1 for six records, order 49 for 10633.")
A("")
A("## 3. Structural counterexamples (exact verified witnesses)")
A("")
A("### 3.1 Rank-deficient linear subgroup codes (refute universal full-rank / full-support Bohr claims)")
A("")
A("| d | k=dim H | M=7^k | rate | ratio to record | Fourier support rank | zero conflicts |")
A("|---:|---:|---:|---:|---:|---:|:---:|")
for r in findings["structural_counterexamples"]["linear_subgroup_codes"]:
    A(f"| {r['d']} | {r['k']} | {r['M']} | {r['rate']:.12f} | {r['ratio_to_record']:.6f} | {r['fourier_support_rank']}/{r['d']} | yes |")
A("")
A("Fourier transform of 1_H is flat on the annihilator H^⊥ (support 7^{d−k}, all coefficients = 7^k unnormalized, rank d−k<d; exact DFT cross-check max rel dev ≤3.4e−16, off-support ≤4.6e−13). Sources: `p4-w10/witnesses/`, `p4-lead/witnesses/`, `p4-w23/witnesses/`. Higher k killed by 7^k > θ^d; exhaustive hyperplane check closes (4,3),(5,4). Prior d4 `H4=(1,2,3,1)^⊥` is not independent (10 nonzero forbidden vectors).")
A("")
A("### 3.2 Periodic / coset-union codes")
A("")
A("- `d8 10633`: exact translation period |H|=49, rank 2, 217 occupied cosets, Fourier support = H^⊥ (117,649 modes), rank bound 6<8 (`p4-w11`, `p4-w08`).")
A("- New periodic witnesses (`p4-w11`, all exact 0 conflicts, H-invariant): d4 M=70, 98; d5 M=224, 343; d6 M=756, 1029; d7 M=2569, 3430; d8 M=7763, **10976** (rate 3.199304024304, |H|=49, 224 cosets, Fourier rank ≤6). 10976 improves 10633 by +343, still below 12143.")
A("")
A("### 3.3 Flat-spectrum witnesses (refute universal Bohr-concentration / heavy-peak structure)")
A("")
A("| d | M | rate | max non-DC |hat|/M | record baseline | % of record |")
A("|---:|---:|---:|---:|---:|---:|")
for r in findings["structural_counterexamples"]["flat_spectrum_witnesses"]:
    A(f"| {r['d']} | {r['M']} | {r['rate']:.5f} | {r['max_F_over_M']:.5f} | {r['record_ratio']:.5f} | {r['pct_record']:.1f}% |")
A("")
A("All exact 0 conflicts (`p4-w12`); zero Fourier modes above 0.5M (records have 16/22/4/16/48 heavy modes). d4 M=103 is 95.4% of the d4 record with half the peak ratio.")
A("")
A("### 3.4 Slice / fiber counterexamples (`p4-w22`)")
A("")
A("All nine records have every 1D slice nonempty; max/min ratios: d4 1.2143, d5 1.1667, d6 44.875 (coord5 `[19,40,327,8,359,8,348]`), d7 3686 1.9573, d7 3670 2.0, d8 12143 1.4877, d8 12119 1.9928, d8 12111 1.5, d8 10633 1.48. `d8_venn_12119.txt` metadata `min_1d_slice=1105` independently confirmed at column 1 value 1. Exact counterexamples to universal slice-balance: embedded d7 3686→d8 `{(0,v)}` M=3686 (6 empty 1D slices, 322/1372 empty 2D, 7316/19208 empty 3D); embedded d6 1109→d7 M=1109 (6 empty 1D slices); unequal slice stacks d8 M=7356 and 8465 (5/4 empty 1D slices); appended-label lift M=3686 all nonempty but min/max ratio 35.7143. (All smaller than smallest d8 record 10633.)")
A("")
A("### 3.5 Local obstruction and bounded searches (not upper bounds)")
A("")
A("- Around d6 M=1109 (`p4-w17`): 116,540 outside vertices, conflict degrees 1–21, **0 free vertices**, 620 private candidates, 620 1-for-1 swaps (no free vertex appears after any), 2 candidate pairs for 1-for-2, **0 compatible** ⇒ M=1110 not reachable by ≤1 removal + 2 additions.")
A("- Around d7 M=3686: 819,857 outside, degrees 1–43, free=0, 1261 private candidates, 1261 1-for-1 swaps, 4 candidate pairs, **0 compatible** ⇒ 3687 not reachable by ≤1 removal + 2 additions.")
A("- Searches from seeds (status `numerical`, no upper bound): d6 from 1109 — 4,000,000 SA proposals (8 runs) + 60,000 LNS iterations, best feasible stayed 1109, while the verified repo record is **1118**; d7 from 3686 — 190,000 neutral steps + 5,933 cavity trials, 0 improvements; d8 from 12143 — exact exhaustive LNS k=1 all centers, k=2 32,793/34,595 support pairs, k=3 70,961/82,307 support triples, plus stochastic walks, 0 improvements.")
A("")
A("## 4. Diagnostics on record codes (all inputs exact-verified; Fourier floats)")
A("")
A("### 4.1 Fourier / Bohr (`p4-w18` d4–d6, `p4-w19` d7–d8)")
A("")
A("| record | max non-DC \\|xhat\\|/M | 3-consec signed-coset mass | B0 non-DC share | heavy-mode rank |")
A("|---|---:|---:|---:|---|")
A("| d4 108 | 0.684613 | 92.64% | 6.93% | 38 modes, 4/4 |")
A("| d5 367 | 0.674063 | 91.77% | 5.99% | 76 modes, 5/5 |")
A("| d6 1109 | 0.679184 | 88.92% | 3.87% | 46 modes, 6/6 |")
A("| d7 3686 | 0.692482 | 89.28% | 2.046% | 17 modes, 7/7 |")
A("| d7 3670 | 0.774094 | 100.00% | 1.925% | 49 modes, 7/7 |")
A("| d8 12143 | 0.607904 | 83.98% | 1.200% | 19 modes, 8/8 |")
A("| d8 12119 | 0.701608 | 92.57% | 1.232% | 25 modes, 8/8 |")
A("| d8 12111 | 0.672183 | 88.01% | 1.019% | 91 modes at 0.4M, 8/8 |")
A("")
A("Map §5 audit: max band 0.65–0.71 reproduces for d4–d7 seeds only (3670 0.774, 12143 0.608); '88–93% in 3 consecutive cosets' reproduces under signed-coset reading (not literal affine residues: 83.31/80.92/66.41% for d4–d6); full rank d/d reproduces at moderate thresholds. **'b=1 share 63.4%→24.2%' is NOT reproduced** under Hamming-weight-1 or tested coset definitions (definition prompt missing; nearby energy share at |hat|≥0.2M is 65.38/49.81/24.38/23.92%).")
A("")
A("### 4.2 Exact additive energy and Gowers U3 (`p4-w20`)")
A("")
A("| record | M | E_add (exact) | E_add/M³ | E_add/E_add(random) | P (exact) | U3 |")
A("|---|---:|---:|---:|---:|---:|---:|")
eadd = findings["additive_energy_and_U3"]["exact_E_add"]; em3 = findings["additive_energy_and_U3"]["E_add_over_M3"]; er = findings["additive_energy_and_U3"]["exact_random_ratio"]; pu = findings["additive_energy_and_U3"]["exact_P_and_U3"]
A(f"| d4 108 | 108 | {eadd['d4_108']:,} | {em3['d4_108']:.6f} | {er['d4_108']:.5f} | {pu['d4_108']['P']:,} | {pu['d4_108']['U3']:.10f} |")
A(f"| d5 367 | 367 | {eadd['d5_367']:,} | {em3['d5_367']:.6f} | {er['d5_367']:.5f} | {pu['d5_367']['P']:,} | {pu['d5_367']['U3']:.10f} |")
A(f"| d6 1109 | 1109 | {eadd['d6_1109']:,} | {em3['d6_1109']:.6f} | {er['d6_1109']:.5f} | {pu['d6_1109']['P']:,} | {pu['d6_1109']['U3']:.10f} |")
A(f"| d7 3686 | 3686 | {eadd['d7_3686']:,} | {em3['d7_3686']:.6f} | {er['d7_3686']:.5f} | {pu['d7_3686']['P']:,} | {pu['d7_3686']['U3']:.10f} |")
A(f"| d7 3670 | 3670 | {eadd['d7_3670']:,} | {em3['d7_3670']:.6f} | {er['d7_3670']:.5f} | — | — |")
A(f"| d8 12143 | 12143 | {eadd['d8_12143']:,} | {em3['d8_12143']:.6f} | {er['d8_12143']:.5f} | — | — |")
A("")
A("Identity Σ|hat x|⁴ = 7^d·E_add verified ≤1e−15 relative. Contrast: linear d5 M=343 has E_add=343³=40,353,607, ratio 38.47, P=343⁴, U3=1/7 (phase-coherent); random d5 M=367 ratio 0.99901, U3=0.0509250. Map U3 values 0.407→0.161→0.0273 are not the standard U3 (map E_add/M³=0.704 matches d=1 {0,2,4}); map 13.69× random not exact for staged d7 (7.45× 3686, 13.52× 3670 under vetted baseline).")
A("")
A("### 4.3 B0 leakage and S3 phase coherence (`p4-w21`)")
A("")
A("B0 non-DC share: d4 6.9286%, d5 5.9929%, d6 3.8689%, d7 3686 2.0461%, d7 3670 1.9250% (incl. DC: 11.1151/8.0457/4.7750/2.4845/2.3621%). Suppression vs (5/7)^d: 3.757×, 3.103×, 3.433×, 4.636×, 4.928×. S3 efficiency S3_tot/S3_abs: 0.351807, 0.240658, 0.110718, 0.094714 (10.558× surplus), 0.186239 (5.369×). Exact identity Re S3_tot = N²M for every 0-1 indicator. Map's 1.75–2.05% band holds only for d=7; claimed eff 0.1003 was not reproduced (0.094714 under explicit definition; original exp122/exp123 files absent). Universality killed: linear d5 M=343 has exact phase efficiency 1.0 and B0 exclDC 12.5% (d7 linear 7.0175%).")
A("")
A("## 5. Structural-claim verdict ledger (`p4-w23` + pod synthesis)")
A("")
A("| id | candidate universal claim | verdict | clean counterexample / evidence |")
A("|---|---|---|---|")
for c in findings["structural_claims_ledger"]:
    A(f"| {c['id']} | {c['claim']} | {c['verdict']} | {c['counterexample']} |")
A("")
A("## 6. Roster — all 24 pod members and exact artifact paths")
A("")
A("Root: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/` (below paths relative to it).")
A("")
A("| member | directory | status | key deliverable |")
A("|---|---|---|---|")
A("| `pod4-witness` (lead) | `p4-lead/` | computer-assisted (exact arithmetic) | verified record suite (15 files incl. d6 1118), 12143 reproducibility, 6 linear rank-deficient witnesses |")
for r in base["roster"]:
    if r["name"] == "pod4-witness": continue
    A(f"| `{r['name']}` | `{r['dir']}/` | {r['status']} | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |")
A("")
A("Per-member directories: " + ", ".join(f"`{r['dir']}/`" for r in base["roster"]) + ".")
A("Aggregate machine-readable report: `POD_REPORT.json`; roster plan: `ROSTER.json`; worker rules: `POD_WORKER_GUIDE.md`; staged inputs/provenance: `data/` and `common/README_DATA.md`.")
A("")
A("## 7. Caveats, definition ambiguities, blockers")
A("")
for c in findings["caveats_and_open"]:
    A(f"- {c}")
A("")
A("**Blockers:** none. All 24 members delivered runnable artifacts; all claimed witnesses have standalone exact verifiers and captured outputs.")
A("")
(POD / "POD_REPORT.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("wrote POD_REPORT.json and POD_REPORT.md")
