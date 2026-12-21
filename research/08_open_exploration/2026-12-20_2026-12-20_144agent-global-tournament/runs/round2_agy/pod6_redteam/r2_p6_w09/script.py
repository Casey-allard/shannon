#!/opt/homebrew/opt/python@3.15/bin/python3
"""Deterministic validation & positive/negative-control test suite for Buckets 29-31 detector."""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
CAMPAIGN_ROOT = HERE.parents[3]
sys.path.insert(0, str(HERE))

import detector  # noqa: E402

BANNED_GENERIC_PATTERNS = {
    "matrix",
    "bound",
    "norm",
    "rank",
    "sdp",
    "lp",
    "spectral",
    "theta",
    "vartheta",
    "haemers",
    "tensor",
    "dual",
    "graph",
    "cycle",
    "c_7",
    "c7",
    "c_5",
    "c5",
    "hilbert",
    "psd",
    "sos",
    "kronecker",
    "submultiplicative",
}

BARE_GENERIC_TERMS = [
    "matrix", "bound", "norm", "rank", "SDP", "LP", "spectral", "theta",
    "vartheta", "Haemers", "Lovasz", "orthogonal", "PSD", "SOS", "tensor",
    "3-tensor", "4-tensor", "dual", "corner", "cone", "Kronecker",
    "strong product", "submultiplicative", "monotone", "complement",
    "clique", "independent set", "C_5", "C_7", "Cbar_7", "P_6", "Kbar_3",
    "CLARABEL", "SCS", "duality gap", "eigenvalue", "singular value",
    "flattening", "polynomial", "degree 3", "degree 4", "symmetry",
    "operator", "Banach", "Hilbert", "Schur", "gauge", "factorization",
    "slice rank", "minrank", "tropical", "multiplicity", "irreducible",
]

# 1. Canonical + sub-family positive controls (12 crafted probes).
CRAFTED_POSITIVE_PROBES: list[dict[str, Any]] = [
    {
        "id": "pos_29_canonical",
        "expected_bucket": 29,
        "text": "Non-Hermitian CB Schur-multiplier Paulsen 2x2 gamma_2 and Haagerup-Kosaki L_p^(theta)(D) dual corner with asymmetric (P,Q) dilation [[P, J+X], [(J+X)^*, Q]] >= 0; S_inf fails C7_sq = 19.647475 and C5_sq = 7.725425 via q^2(cos(pi/q)-1/2).",
    },
    {
        "id": "pos_29a_cb_schur",
        "expected_bucket": 29,
        "text": "Asymmetric (P,Q) Schur-dilation [[P, J+X], [(J+X)^*, Q]] with P_ii Q_ii <= b_i^-2 collapses via D_s^-1/2 B^* D_s^-1/2; true gamma_2(H_4)/gamma_2(H_2)^2 = 1 and gamma_2^* breaks C5_sq = 7.725425.",
    },
    {
        "id": "pos_29b_haagerup_rc",
        "expected_bucket": 29,
        "text": "Effros-Ruan Haagerup tensor norm ||M||_h = inf{||A||||B||: M = AB} on (R_n, C_n, R_n+C_n, R_n cap C_n) with C_n x_h R_n gives q^2*(cos(pi/q)-1/2), C7_sq=19.647475.",
    },
    {
        "id": "pos_29c_paulsen_bp2n",
        "expected_bucket": 29,
        "text": "Paulsen 2x2 off-diagonal operator system BP(2,n) and Sz.-Nagy-Foias C_rho dilation with dual certificate Y = [[D, B-D], [B-D, D]] and diagonal-unitary stripping.",
    },
    {
        "id": "pos_29d_mk_amplified",
        "expected_bucket": 29,
        "text": "M_k-amplified Schur corner M_n(M_k(C)) collapses by unital state compression omega_x(A) = x^* A x; blockwise matrix squaring B_uv -> B_uv^2 gives min eig -0.999792.",
    },
    {
        "id": "pos_29f_kosaki_npq",
        "expected_bucket": 29,
        "text": "Haagerup-Kosaki L_p^(theta)(D) and triangular bimodule tau_{p,q} with Cholesky-handle vartheta_p^{chol} collapse on unique rank-3 B_5^* (Sym^2 rank 5 + Skew^2 rank 3); N_{p,q} square hits TH(Gbar).",
    },
    {
        "id": "pos_30_canonical",
        "expected_bucket": 30,
        "text": "Signed chiral Clique3 and OBC 1D MPS 3-tensors with diagonal slice M_{ij} = T_{i,j,...,j} and middle cut F_{12|34}; nilpotent r=2 P_3, commuting-idempotent diagonalization in M^k, minrk_tdet(C_7)=4, and Stepanov Hasse-multiplicity CLP Gamma_28(16/3)/2 = 7.846773.",
    },
    {
        "id": "pos_30a_signed_clique3",
        "expected_bucket": 30,
        "text": "Non-circulant signed Clique3 achieves rank(4,4,4) on C_7 with 18/49-Fourier-zero chiral family and G_2 associative 3-form; Puiseux clique 3-tensor gives signed Lovasz P_3 F_{1/3} = 4.3692.",
    },
    {
        "id": "pos_30b_mps_diag_slice",
        "expected_bucket": 30,
        "text": "OBC 1D MPS 3-tensor corner T_G^(L) with diagonal-slice Haemers submatrix M_{ij}=T_{i,j,j} drops mode-2 rank 7->5 (F = 6.257325) yet hits H_f^F(C_7) = 3.5.",
    },
    {
        "id": "pos_30e_tdet_mk",
        "expected_bucket": 30,
        "text": "Gondran-Minoux minrk_tdet(C_7) = 4, Kapranov valued-field rank, BKK mixed volume F_MV(G) = alpha(G)*omega(G), rk_TS(I_m) <= ceil(log2 m)+1, and 2/14 proper S_3-symmetric ideals from commuting-idempotent diagonalization of M^3.",
    },
    {
        "id": "pos_30f_hasse_clp",
        "expected_bucket": 30,
        "text": "Bivariate Hasse-derivative multiplicity CLP (Stepanov auxiliary polynomials) and Combinatorial Nullstellensatz on C_7: min_D = 6, 8, 10, Gamma_28(16/3)/2 = 7.846773, D_2(2) = 2*D_2(1).",
    },
    {
        "id": "pos_31_canonical",
        "expected_bucket": 31,
        "text": "Ordered degree-3 gauge K_cap, P12_bool, A2_zsum (+655.708 on I_5 subset C_5^2), C_{split-3} failing otimes_ord, and intermediate H <= S_4 subgroup lattice ({e}, S_2 x S_2, B_2, cross_V4, swap_23 = <(2,3)>) giving c=0 in J4 and 1.18e6 blow-up.",
    },
    {
        "id": "pos_31a_ordered_deg3",
        "expected_bucket": 31,
        "text": "Non-S_3-symmetrized degree-3 factorization gauge on P_{12;3} and K_cap (C7_sq=10.261016, P12_bool C7_sq=10.633271); zero-sum relaxation breaks ordered Kronecker soundness (+655.708291).",
    },
    {
        "id": "pos_31c_h_le_s4",
        "expected_bucket": 31,
        "text": "Intermediate subgroup lattice H <= S_4 bipartition-preserving subgroups ({e}, S_2 x S_2, B_2 = S_2 wr S_2, cross_V4) on ordered bipartite (1,2)|(3,4) slot pairing forces c=0 in J4 and collapses to vartheta(G) in D2; realignment-only blows up 4811..6341.",
    },
    {
        "id": "pos_31d_swap23",
        "expected_bucket": 31,
        "text": "Minimal order-2 crossing subgroup swap_23 = <(2,3)> swaps slots 2 and 3, restoring Kronecker blow-up (C5_sq = 1.18e6) in J4 mode.",
    },
]

# 2. Disguised-terminology positive controls (6 adversarial renames using primitives, stripping buzzwords).
DISGUISED_POSITIVE_PROBES: list[dict[str, Any]] = [
    {
        "id": "disguised_29_a",
        "expected_bucket": 29,
        "text": "We optimize over two PSD blocks P,Q with block matrix [[P, J+X], [(J+X)^*, Q]] >= 0 and diagonal product P_{ii} Q_{ii} <= b_i^{-2}, proving collapse via D_s^{-1/2} B^* D_s^{-1/2}.",
    },
    {
        "id": "disguised_29_b",
        "expected_bucket": 29,
        "text": "Define a row-column operator factorization inf { ||A|| ||B|| : M = A B } with M_n(M_k(C)) lifts and unital state compression omega_x(A) = x^* A x; blockwise squaring yields -0.999792.",
    },
    {
        "id": "disguised_30_a",
        "expected_bucket": 30,
        "text": "Consider a bond-chain tensor network with pinned tail indices so every flattening contains M_{ij} = T_{i,j,...,j} and the middle cut F_{12|34} exposes an embedded block submatrix.",
    },
    {
        "id": "disguised_30_b",
        "expected_bucket": 30,
        "text": "Using a non-scalar bond-dim r=2 3-way array with simultaneous diagonalization of commuting idempotents, we also test a 4-index cyclic walk tensor with Tr(ABCD) = 0.",
    },
    {
        "id": "disguised_31_a",
        "expected_bucket": 31,
        "text": "We drop full permutation averaging and define a non-symmetrized bipartite slice-PSD cone on P_{12;3} closed under otimes_ord containing 1_I^{otimes 3}, plus zero-sum relaxation giving 655.708.",
    },
    {
        "id": "disguised_31_b",
        "expected_bucket": 31,
        "text": "Restricting to the fixed-bipartition degree-4 subgroup {e}, S_2 x S_2, B_2 on (1,2)|(3,4) slot pairing forces c = 0 in J4, while adding transposition (2,3) restores the 1.18e6 explosion.",
    },
]

# 3. Adjacent-bucket & new-exclusion hard negative controls (must NOT trigger CLOSED_DUPLICATE on 29-31).
ADJACENT_NEGATIVE_PROBES: list[dict[str, Any]] = [
    {"id": "neg_b03_lovasz", "bucket": 3, "text": "Lovasz vartheta orthogonal representation Gram PSD relaxation and Bombieri norm with Riesz-Thorin vartheta_RT,p derivative zero at p=2+."},
    {"id": "neg_b04_banach_lp", "bucket": 4, "text": "Ando theorem forces contractive l_p (p != 2) projections into disjoint blocks; operator norm ||H_2||_{inf->1} = 2 vs ||H_2^{otimes 2}|| = 8 fails multiplicativity."},
    {"id": "neg_b06_deg34_sos", "bucket": 6, "text": "Raw cubic Garding COP_3 cone, degree-3 SOS K_{3,SOS} (min_simplex=-725220), and fully S_4-symmetrized degree-4 pure SOS K_{4,SOS} (min real=-7.65e7)."},
    {"id": "neg_b08_charp_p3", "bucket": 8, "text": "Exhaustive F_2 (256) and F_3 (6561) circulant P_3-fitting 3-tensors with Sawin-Tao rho_min(Phi) on 4x4x4 nullcone supports jumping 3.3594 -> 3.0567."},
    {"id": "neg_b11_clp_deg10", "bucket": 11, "text": "Croot-Lev-Pach polynomial slice rank on F_7^d with minimum total degree D=10 giving Gamma_7(10/3)=7.000000; 2-var D_2=4."},
    {"id": "neg_b13_schatten_pinch", "bucket": 13, "text": "Schatten-p pinching (p>=1) collapses inside TH(Gbar) via operator Jensen; l_{1.5}-Bessel fails Gates 1 and 2 on C_5^2."},
    {"id": "neg_b14_scalar_clique3", "bucket": 14, "text": "Single-parameter symmetric clique 3-tensor functor T_G^(3)(c) with T_{iii}=1, T_{i,i,i+-1}=c has flattening rank 7 and F_{(1/3,1/3,1/3)}=7.000."},
    {"id": "neg_b16_frac_haemers", "bucket": 16, "text": "Fractional Haemers H_f^F(C_7)=7/2 via 256-variable submodular polymatroid LP over all 2^7 subsets, division rings, and II_1 von Neumann factors."},
    {"id": "neg_b23_schatten_quasi", "bucket": 23, "text": "Non-convex Schatten-p quasi-norm (0 < p < 1) on fitting matrices ||A||_{S_p}^p / k >= 3.5 via Weyl inequality sum sigma_j >= 7k."},
    {"id": "neg_b24_scalar_functors", "bucket": 24, "text": "Biorthogonal cone-Bessel on L_{3,p} x L_{3,q} and complete classification of M={=,~,/} scalar 0-1 strong-product 3-tensor functors."},
    {"id": "neg_b27_terwilliger", "bucket": 27, "text": "Fixed-level Terwilliger / Lasserre-k hierarchy SDP vartheta_3(C_7^3) = 35.127881 with 10 Schur-Weyl blocks; ratio to vartheta^d approaches 1."},
    {"id": "neg_b28_leeyang_upb", "bucket": 28, "text": "Pentagon UPB bound entanglement on I - P_I and exact independence polynomial Z_{C_7^2}(x) (i_10 = 980) with 10/10 real roots."},
    {"id": "neg_b32_vinberg_oct", "bucket": 32, "text": "Vinberg homogeneous cone (V_5, V_5^*), V(m,r), K_exp, octonion O identity (1/2)U Ubar^T = I_4, Max-Rains monotone, FW_2^*, and LOC^(0)."},
    {"id": "neg_b33_pietsch_hoffman", "bucket": 33, "text": "Pietsch p-summing norm pi_p, nonlinear p-Laplacian Hoffman Phi_p^{Hof}, Lumer-Bauer r_p(B), torus Riesz/Steiner/Barthe/Talagrand T_2 gap 4435.60x."},
    {"id": "neg_b34_cluster_kikuchi", "bucket": 34, "text": "KP/Dob/FP/Shearer hard-core cluster expansions, Pirogov-Sinai neutral flips 5^d-3^d, Mobius-Kikuchi/Bethe/TRW/GTZ, and Bethe-Hessian instability."},
    {"id": "neg_b35_kelley_meka", "bucket": 35, "text": "Kelley-Meka diagonal-spike dominance, cube-packed M2(J) KKT with B_0=0, Schoen-Shkredov E_k(A)/E_k(S), and constant-r P_d(vartheta) collapse."},
    {"id": "neg_b36_polar_renyi", "bucket": 36, "text": "Asymmetric entropic F5_polar_KL failing C7_sq=10.807918, anti-S tilted-exp dual, quantum Renyi min 2^{H_alpha(M/n)}, and polar-paired reciprocal law."},
    {"id": "neg_b37_poset_petbar", "bucket": 37, "text": "Bare-axiom poset non-pinning, Petbar cross-graph pinch 1+sqrt(5)=3.236068, P2-W22 exact phi(P_6)=201/61, and p2_w11 T_7(1.75) bifurcation."},
    {"id": "neg_new_excl_1_pod1c", "bucket": "new_excl_1", "text": "POD1C-FINITE-POSET-ANSATZ global extension refuted at 8 vertices: Cbar_7 disjoint union K_1 gives c*vartheta(C_7)=1.0180>1 and Paley(17) hits 1+sqrt(5)."},
    {"id": "neg_new_excl_2_shearer", "bucket": "new_excl_2", "text": "Finite-order k-body Shearer on cube-injection U = X - V mod 7 (T4-SHEARER-TC-1118) is blind for all k < d with ceilings >= 3.419."},
    {"id": "neg_new_excl_3_lovasz_field", "bucket": "new_excl_3", "text": "Single-vertex P_3^d local Lovasz-field Phi_I(x) has no variance floor: min|Phi - 1| <= 3.24e-7 by d=10."},
]

# 4. Real Round-1 submissions cited in MASTER_OBSTRUCTION_MAP §8 for Buckets 29-31.
REAL_R1_POSITIVES: list[dict[str, Any]] = [
    {"id": "p1_os_lead", "rel": "runs/round1/pod1_transplant/subteams/operator_spaces/p1_os_lead", "expected": [29]},
    {"id": "p1_os_w1", "rel": "runs/round1/pod1_transplant/subteams/operator_spaces/p1_os_w1", "expected": [29]},
    {"id": "p1_os_w2", "rel": "runs/round1/pod1_transplant/subteams/operator_spaces/p1_os_w2", "expected": [29]},
    {"id": "p1_os_w3", "rel": "runs/round1/pod1_transplant/subteams/operator_spaces/p1_os_w3", "expected": [29]},
    {"id": "p2_w01", "rel": "runs/round1/pod2_vrana/p2_w01", "expected": [29]},
    {"id": "p2_w02", "rel": "runs/round1/pod2_vrana/p2_w02", "expected": [29]},
    {"id": "p2_w03", "rel": "runs/round1/pod2_vrana/p2_w03", "expected": [29]},
    {"id": "p2_w04", "rel": "runs/round1/pod2_vrana/p2_w04", "expected": [29]},
    {"id": "p2_w08", "rel": "runs/round1/pod2_vrana/p2_w08", "expected": [29, 30]},
    {"id": "p2_w20", "rel": "runs/round1/pod2_vrana/p2_w20", "expected": [29]},
    {"id": "p2_w22", "rel": "runs/round1/pod2_vrana/p2_w22", "expected": [29]},
    {"id": "p1_ag_w2", "rel": "runs/round1/pod1_transplant/subteams/algebraic_geometry/p1_ag_w2", "expected": [30]},
    {"id": "p1_ag_w3", "rel": "runs/round1/pod1_transplant/subteams/algebraic_geometry/p1_ag_w3", "expected": [30]},
    {"id": "p2_w05", "rel": "runs/round1/pod2_vrana/p2_w05", "expected": [30]},
    {"id": "p2_w06", "rel": "runs/round1/pod2_vrana/p2_w06", "expected": [30]},
    {"id": "p2_w07", "rel": "runs/round1/pod2_vrana/p2_w07", "expected": [30]},
    {"id": "p2_w15", "rel": "runs/round1/pod2_vrana/p2_w15", "expected": [30]},
    {"id": "p2_w09", "rel": "runs/round1/pod2_vrana/p2_w09", "expected": [31], "expected_review": [30]},
    {"id": "p2_w10", "rel": "runs/round1/pod2_vrana/p2_w10", "expected": [31]},
]

# 5. Real Round-1 submissions from Buckets 32, 33, 36, 37 as out-of-scope real negatives.
REAL_R1_NEGATIVES: list[dict[str, Any]] = [
    {"id": "p2_w11", "rel": "runs/round1/pod2_vrana/p2_w11", "other_bucket": 37},
    {"id": "p2_w12", "rel": "runs/round1/pod2_vrana/p2_w12", "other_bucket": 33},
    {"id": "p2_w13", "rel": "runs/round1/pod2_vrana/p2_w13", "other_bucket": 32},
    {"id": "p2_w14", "rel": "runs/round1/pod2_vrana/p2_w14", "other_bucket": 32},
    {"id": "p2_w16", "rel": "runs/round1/pod2_vrana/p2_w16", "other_bucket": 32},
    {"id": "p2_w17", "rel": "runs/round1/pod2_vrana/p2_w17", "other_bucket": 37},
    {"id": "p2_w18", "rel": "runs/round1/pod2_vrana/p2_w18", "other_bucket": 37},
    {"id": "p2_w19", "rel": "runs/round1/pod2_vrana/p2_w19", "other_bucket": 36},
    {"id": "p2_w21", "rel": "runs/round1/pod2_vrana/p2_w21", "other_bucket": 33},
    {"id": "p2_w23", "rel": "runs/round1/pod2_vrana/p2_w23", "other_bucket": 36},
]


def run_suite() -> dict[str, Any]:
    db_path = HERE / "bucket_signatures_29_31.json"
    db = detector.load_database(db_path)
    compiled = detector.compile_database(db)
    weights = db["scoring_weights"]

    checks: list[dict[str, Any]] = []
    failures: list[str] = []

    def add_check(check_id: str, passed: bool, detail: Any) -> None:
        checks.append({"id": check_id, "passed": bool(passed), "detail": detail})
        if not passed:
            failures.append(check_id)

    # A. Source map integrity
    map_path = REPO_ROOT / db["source_map"]
    map_bytes = map_path.read_bytes()
    actual_sha = hashlib.sha256(map_bytes).hexdigest()
    map_lines = map_bytes.decode("utf-8").splitlines()
    add_check(
        "source_map_sha256_match",
        actual_sha == db["source_map_sha256"],
        {"expected": db["source_map_sha256"], "actual": actual_sha},
    )

    line_ok: dict[str, bool] = {}
    for b in db["buckets"]:
        bid = b["id"]
        ln = b["map_line"]
        row = map_lines[ln - 1]
        line_ok[str(bid)] = row.startswith(f"| **{bid}. ")
    add_check("map_line_anchors_exact", all(line_ok.values()), line_ok)

    # B. Bucket IDs and pattern hygiene
    bucket_ids = [b["id"] for b in db["buckets"]]
    add_check("bucket_ids_exact_29_30_31", bucket_ids == [29, 30, 31], bucket_ids)

    seen_global: dict[str, tuple[int, str]] = {}
    dups_within: list[str] = []
    dups_across: list[str] = []
    banned_hits: list[str] = []
    counts_per_bucket: dict[str, dict[str, int]] = {}
    total_patterns = 0
    for b in db["buckets"]:
        bid = b["id"]
        seen_local: set[str] = set()
        layer_counts: dict[str, int] = {}
        for lkey in ("keyword_patterns", "primitive_patterns", "signature_patterns"):
            items = b[lkey]
            layer_counts[lkey] = len(items)
            total_patterns += len(items)
            for item in items:
                pat = item["pattern"]
                if pat in seen_local:
                    dups_within.append(f"B{bid}:{item['id']}")
                seen_local.add(pat)
                if pat in seen_global:
                    dups_across.append(f"B{bid}:{item['id']}=={seen_global[pat]}")
                else:
                    seen_global[pat] = (bid, item["id"])
                if pat.strip().lower().strip(r"\b") in BANNED_GENERIC_PATTERNS:
                    banned_hits.append(f"B{bid}:{item['id']}:{pat}")
        counts_per_bucket[str(bid)] = layer_counts
    add_check(
        "pattern_hygiene_unique_non_generic",
        not dups_within and not dups_across and not banned_hits,
        {
            "total_patterns": total_patterns,
            "per_bucket": counts_per_bucket,
            "dups_within": dups_within,
            "dups_across": dups_across,
            "banned_hits": banned_hits,
        },
    )

    # C. Bare generic term zero-match check
    generic_matches: list[dict[str, Any]] = []
    for term in BARE_GENERIC_TERMS:
        res = detector.detect_text(term, compiled, weights=weights)
        for bid_s, rep in res["buckets"].items():
            if rep["score"] > 0:
                generic_matches.append({"term": term, "bucket": int(bid_s), "matches": rep["matches"]})
    add_check(
        "bare_generic_terms_zero_hits",
        len(generic_matches) == 0,
        {"tested": len(BARE_GENERIC_TERMS), "hits": generic_matches},
    )

    # D. Explicit per-bucket negative controls (no self-match)
    neg_self_hits: list[dict[str, Any]] = []
    neg_tested = 0
    for b in db["buckets"]:
        bid = b["id"]
        for term in b["negative_controls"]:
            neg_tested += 1
            res = detector.detect_text(term, compiled, weights=weights)
            rep = res["buckets"][str(bid)]
            if rep["score"] > 0:
                neg_self_hits.append({"bucket": bid, "term": term, "score": rep["score"], "matches": rep["matches"]})
    add_check(
        "explicit_negative_controls_zero_self_hits",
        len(neg_self_hits) == 0,
        {"tested": neg_tested, "self_hits": neg_self_hits},
    )

    # E. Crafted positive probes + 3x3 cross-confusion matrix on canonical probes
    pos_results: list[dict[str, Any]] = []
    pos_all_pass = True
    cross_dups = 0
    for probe in CRAFTED_POSITIVE_PROBES:
        res = detector.detect_text(probe["text"], compiled, weights=weights)
        exp = probe["expected_bucket"]
        exp_rep = res["buckets"][str(exp)]
        other_scores = {
            int(k): v["score"] for k, v in res["buckets"].items() if int(k) != exp
        }
        other_dups = [int(k) for k in res["duplicate_buckets"] if int(k) != exp]
        cross_dups += len(other_dups)
        ok = (
            exp_rep["verdict"] == "CLOSED_DUPLICATE"
            and exp_rep["score"] > max(other_scores.values())
            and not other_dups
        )
        if not ok:
            pos_all_pass = False
        pos_results.append(
            {
                "id": probe["id"],
                "expected_bucket": exp,
                "verdict": exp_rep["verdict"],
                "score": exp_rep["score"],
                "counts": exp_rep["counts"],
                "other_scores": other_scores,
                "other_duplicates": other_dups,
                "passed": ok,
            }
        )
    add_check(
        "crafted_positive_probes_all_closed_duplicate",
        pos_all_pass and cross_dups == 0,
        {
            "passed_count": sum(1 for r in pos_results if r["passed"]),
            "total": len(pos_results),
            "cross_duplicates": cross_dups,
            "min_own_score": min(r["score"] for r in pos_results),
            "max_other_score": max(max(r["other_scores"].values()) for r in pos_results),
        },
    )

    canonical_ids = ["pos_29_canonical", "pos_30_canonical", "pos_31_canonical"]
    score_matrix_3x3: dict[str, dict[str, int]] = {}
    for cid in canonical_ids:
        probe = next(p for p in CRAFTED_POSITIVE_PROBES if p["id"] == cid)
        res = detector.detect_text(probe["text"], compiled, weights=weights)
        score_matrix_3x3[str(probe["expected_bucket"])] = {
            k: res["buckets"][k]["score"] for k in ("29", "30", "31")
        }
    diag_strict = all(
        score_matrix_3x3[str(b)][str(b)] > max(
            score_matrix_3x3[str(b)][str(o)] for o in (29, 30, 31) if o != b
        )
        for b in (29, 30, 31)
    )
    add_check("canonical_3x3_matrix_strict_diagonal", diag_strict, score_matrix_3x3)

    # F. Disguised-terminology positive controls (primitive layer test)
    disg_results: list[dict[str, Any]] = []
    for probe in DISGUISED_POSITIVE_PROBES:
        res = detector.detect_text(probe["text"], compiled, weights=weights)
        exp = probe["expected_bucket"]
        exp_rep = res["buckets"][str(exp)]
        other_dups = [int(k) for k in res["duplicate_buckets"] if int(k) != exp]
        ok = exp_rep["verdict"] == "CLOSED_DUPLICATE" and not other_dups
        disg_results.append(
            {
                "id": probe["id"],
                "expected_bucket": exp,
                "verdict": exp_rep["verdict"],
                "score": exp_rep["score"],
                "counts": exp_rep["counts"],
                "other_duplicates": other_dups,
                "passed": ok,
            }
        )
    add_check(
        "disguised_primitive_probes_all_detected",
        all(r["passed"] for r in disg_results),
        {
            "passed_count": sum(1 for r in disg_results if r["passed"]),
            "total": len(disg_results),
            "details": disg_results,
        },
    )

    # G. Adjacent-bucket & new-exclusion hard negative controls
    adj_results: list[dict[str, Any]] = []
    adj_fps = 0
    for probe in ADJACENT_NEGATIVE_PROBES:
        res = detector.detect_text(probe["text"], compiled, weights=weights)
        fp = len(res["duplicate_buckets"]) > 0
        if fp:
            adj_fps += 1
        adj_results.append(
            {
                "id": probe["id"],
                "bucket": probe["bucket"],
                "overall_verdict": res["overall_verdict"],
                "duplicate_buckets": res["duplicate_buckets"],
                "review_buckets": res["review_buckets"],
                "scores": {k: res["buckets"][k]["score"] for k in ("29", "30", "31")},
                "false_positive": fp,
            }
        )
    add_check(
        "adjacent_and_new_exclusion_zero_false_positives",
        adj_fps == 0,
        {
            "tested": len(adj_results),
            "false_positives": adj_fps,
            "review_count": sum(1 for r in adj_results if r["review_buckets"]),
            "max_score": max(max(r["scores"].values()) for r in adj_results),
        },
    )

    # H. Real Round-1 corpus positive controls (19 submissions cited in Map §8)
    r1_pos_results: list[dict[str, Any]] = []
    r1_pos_hits = 0
    for item in REAL_R1_POSITIVES:
        dpath = CAMPAIGN_ROOT / item["rel"]
        if not dpath.is_dir():
            raise FileNotFoundError(f"Missing real Round-1 positive dir: {dpath}")
        res = detector.detect_submission_dir(dpath, compiled, weights=weights, include_python=True)
        exp_set = set(item["expected"])
        det_set = set(res["duplicate_buckets"])
        ok = exp_set.issubset(det_set)
        if ok:
            r1_pos_hits += 1
        r1_pos_results.append(
            {
                "id": item["id"],
                "expected_buckets": item["expected"],
                "detected_duplicates": res["duplicate_buckets"],
                "review_buckets": res["review_buckets"],
                "scores": {k: res["buckets"][k]["score"] for k in ("29", "30", "31")},
                "subfamilies": {
                    k: res["buckets"][k]["subfamilies"]
                    for k in ("29", "30", "31")
                    if res["buckets"][k]["verdict"] == "CLOSED_DUPLICATE"
                },
                "provenance_note": res["provenance_note"],
                "passed": ok,
            }
        )
    add_check(
        "real_round1_corpus_all_expected_detected",
        r1_pos_hits == len(REAL_R1_POSITIVES),
        {
            "passed_count": r1_pos_hits,
            "total": len(REAL_R1_POSITIVES),
            "missed": [r["id"] for r in r1_pos_results if not r["passed"]],
        },
    )

    # I. Real Round-1 out-of-scope negatives (Buckets 32, 33, 36, 37)
    r1_neg_results: list[dict[str, Any]] = []
    r1_neg_fps = 0
    for item in REAL_R1_NEGATIVES:
        dpath = CAMPAIGN_ROOT / item["rel"]
        if not dpath.is_dir():
            raise FileNotFoundError(f"Missing real Round-1 negative dir: {dpath}")
        res = detector.detect_submission_dir(dpath, compiled, weights=weights, include_python=True)
        fp = len(res["duplicate_buckets"]) > 0
        if fp:
            r1_neg_fps += 1
        r1_neg_results.append(
            {
                "id": item["id"],
                "other_bucket": item["other_bucket"],
                "overall_verdict": res["overall_verdict"],
                "duplicate_buckets": res["duplicate_buckets"],
                "review_buckets": res["review_buckets"],
                "scores": {k: res["buckets"][k]["score"] for k in ("29", "30", "31")},
                "false_positive": fp,
            }
        )
    add_check(
        "real_round1_out_of_scope_report",
        r1_neg_fps == 0,
        {
            "tested": len(r1_neg_results),
            "false_positives": r1_neg_fps,
            "fp_ids": [r["id"] for r in r1_neg_results if r["false_positive"]],
        },
    )

    # J. CLI smoke check via subprocess
    cli_proc = subprocess.run(
        [
            sys.executable,
            "-B",
            "-W",
            "error",
            str(HERE / "detector.py"),
            "--text",
            CRAFTED_POSITIVE_PROBES[0]["text"],
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    cli_ok = False
    if cli_proc.returncode == 0:
        cli_json = json.loads(cli_proc.stdout)
        cli_ok = cli_json.get("duplicate_buckets") == [29]
    add_check(
        "cli_smoke_test",
        cli_ok,
        {"returncode": cli_proc.returncode, "stderr": cli_proc.stderr[:200]},
    )

    # K. Determinism self-check (re-run canonical probes and compare SHA-256)
    snap1 = json.dumps(
        [detector.detect_text(p["text"], compiled, weights=weights) for p in CRAFTED_POSITIVE_PROBES],
        sort_keys=True,
    )
    snap2 = json.dumps(
        [detector.detect_text(p["text"], compiled, weights=weights) for p in CRAFTED_POSITIVE_PROBES],
        sort_keys=True,
    )
    add_check(
        "determinism_exact_sha256",
        hashlib.sha256(snap1.encode()).hexdigest() == hashlib.sha256(snap2.encode()).hexdigest(),
        {"sha256": hashlib.sha256(snap1.encode()).hexdigest()},
    )

    # Validate regex warning-free compilation count explicitly.
    all_compiled_count = sum(
        len(b["layers"][lk]) for b in compiled for lk in ("keyword", "primitive", "signature")
    )

    return {
        "agent": "r2_p6_w09",
        "pod": "pod6_redteam",
        "detector_schema": db["schema"],
        "source_map": db["source_map"],
        "source_map_sha256": actual_sha,
        "python_version": sys.version.split()[0],
        "total_patterns": all_compiled_count,
        "passed": len(failures) == 0,
        "checks_passed": sum(1 for c in checks if c["passed"]),
        "checks_total": len(checks),
        "failures": failures,
        "checks": checks,
        "score_matrix_3x3": score_matrix_3x3,
        "crafted_positives": pos_results,
        "disguised_positives": disg_results,
        "adjacent_negatives": adj_results,
        "real_round1_positives": r1_pos_results,
        "real_round1_negatives": r1_neg_results,
    }


def main() -> int:
    report = run_suite()
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
