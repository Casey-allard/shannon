#!/usr/bin/env python3
"""Deterministic duplicate detector for closed Buckets 32, 33, and 34.

Targets (authoritative source: MASTER_OBSTRUCTION_MAP_2026-12-20.md §8):
  - Bucket 32: Non-Self-Dual Homogeneous/Power/Exp Cones, Octonionic/Associative
               Algebras, & QI Monotones
  - Bucket 33: Banach Ideal Sign-Flip Pinching / Pietsch pi_p, Nonlinear
               p-Hoffman / Lumer-Bauer, Continuous-Torus Rearrangement, &
               Hyperbolic Pencil Lock
  - Bucket 34: Non-Perturbative Hard-Core Cluster Expansions, Pirogov-Sinai
               Neutral Flips, Kikuchi/Bethe/TRW/GTZ, & Bethe-Hessian Instability

Features:
  * Pure Python standard library (zero external dependencies, zero randomness).
  * Multi-layer inspection: normalized prose/LaTeX/Unicode text, contrast-clause
    filtering (prevents false positives on rebuttal-only mentions), Python AST
    extraction (imports, identifiers, function/class names, calls, docstrings,
    string constants), and contextual numeric-fingerprint matching.
  * Sub-family attribution inside each bucket (32a-e, 33a-d, 34a-d).
  * CLI and importable API compatible with Pod 6 red-team audit pipelines.

Verdicts are deterministic text/AST/fingerprint heuristics, NOT formal proofs.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any

DETECTOR_VERSION = "2026-12-21-r2_p6_w10-b32-34-v1"
MAP_REFERENCE = "research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md"
TARGET_BUCKETS = (32, 33, 34)
VERDICTS = (
    "CLOSED_DUPLICATE",
    "NEEDS_MANUAL_REVIEW",
    "ADJACENT_NOT_DUPLICATE",
    "NO_MATCH",
)
TEXT_SUFFIXES = {".md", ".txt", ".rst", ".tex", ".json", ".toml", ".cfg"}
CODE_SUFFIXES = {".py"}

# Unicode / LaTeX / mathematical notation expansions applied before matching.
_SYMBOL_REPLACEMENTS: tuple[tuple[str, str], ...] = (
    ("⊠", " strong_product "),
    ("⊗", " tensor "),
    ("⊕", " direct_sum "),
    ("⊙", " hadamard "),
    ("∘", " hadamard "),
    ("⪰", " psd_ge "),
    ("⪯", " psd_le "),
    ("ℓ", "l"),
    ("ϑ", "vartheta"),
    ("θ", "theta"),
    ("φ", "phi"),
    ("Φ", "phi"),
    ("α", "alpha"),
    ("λ", "lambda"),
    ("Δ", "delta"),
    ("δ", "delta"),
    ("π", "pi"),
    ("ρ", "rho"),
    ("σ", "sigma"),
    ("τ", "tau"),
    ("ε", "eps"),
    ("κ", "kappa"),
    ("χ", "chi"),
    ("ω", "omega"),
    ("μ", "mu"),
    ("∑", "sum"),
    ("∏", "prod"),
    ("≤", "<="),
    ("≥", ">="),
    ("≠", "!="),
    ("ℝ", " R "),
    ("ℂ", " C "),
    ("ℤ", " Z "),
    ("𝔽", " F "),
    ("𝕆", " octonion "),
    ("—", " - "),
    ("–", " - "),
    ("−", "-"),
    ("\\mathbb{O}", " octonion "),
    ("\\mathbb{o}", " octonion "),
    ("\\mathcal{FW}_2^*", " fw2_star "),
    ("\\mathcal{FW}_2", " fw2 "),
    ("\\mathcal{LOC}^{(0)}", " loc_0 "),
    ("\\mathcal{DD}_\\alpha", " dd_alpha "),
    ("\\mathcal{DD}^*", " dd_star "),
    ("\\mathcal{DD}", " dd_cone "),
    ("\\mathcal{DNN}^*", " dnn_star "),
    ("\\mathcal{DNN}", " dnn "),
    ("\\mathcal{COP}", " cop "),
    ("\\mathcal{CP}", " cp_cone "),
    ("\\mathcal{L}_{d,p}", " l_dp "),
    ("\\mathcal{PSD}", " psd "),
    ("K_{\\exp}", " k_exp "),
    ("K_\\alpha", " k_alpha "),
    ("V_5^*", " v5_star "),
    ("V_5", " v5 "),
    ("\\Phi_p^{\\mathrm{Hof}}", " p_hoffman "),
    ("\\Phi_p^\\mathrm{Hof}", " p_hoffman "),
    ("\\pi_p", " pi_p "),
    ("\\pi_1", " pi_1 "),
    ("\\pi_2", " pi_2 "),
    ("\\pi_3", " pi_3 "),
    ("\\ell_p", " lp "),
    ("\\ell_r", " lr "),
    ("\\ell_1", " l1 "),
    ("\\ell_2", " l2 "),
    ("\\ell_\\infty", " linf "),
    ("R_{\\max}", " r_max "),
    ("T_2", " t2 "),
    ("LN_2", " ln_2 "),
    ("F_\\lambda", " f_lambda "),
    ("\\lambda_u", " lambda_u "),
    ("\\lambda_{\\min}", " lambda_min "),
    ("\\lambda_{\\max}", " lambda_max "),
    ("U_{2m-1}", " u_2m_minus_1 "),
    ("c_5", " c5_mayer "),
    ("N_0(d)", " n0_neutral "),
    ("k(x)", " k_x "),
    ("\\delta_c", " delta_c "),
    ("\\overline{C_7}", " cbar7 "),
    ("\\bar{C}_7", " cbar7 "),
    ("\\overline{\\mathrm{Pet}}", " petbar "),
    ("\\operatorname{minrk}_{\\mathbb{O}}", " minrk_o "),
    ("\\mathrm{minrk}_{\\mathbb{O}}", " minrk_o "),
    ("minrk_O", " minrk_o "),
    ("O_s", " split_octonion "),
    ("H_3(O)", " h3_o "),
    ("H_3(\\mathbb{O})", " h3_o "),
    ("H_2(R)", " h2_r "),
    ("H_2(\\mathbb{R})", " h2_r "),
    ("DD^*", " dd_star "),
    ("DD*", " dd_star "),
    ("FW_2^*", " fw2_star "),
    ("FW_2*", " fw2_star "),
    ("LOC^(0)", " loc_0 "),
    ("LOC^{(0)}", " loc_0 "),
    ("LOC0", " loc_0 "),
    ("P_{d1,d2}", " parabolic_p "),
    ("M_r(R[eps]/(eps^2))", " dual_number_matrix "),
    ("R[eps]/(eps^2)", " dual_number "),
    ("M_r(R_+)", " flor_cone "),
    ("STAB \\ DFT", " stab_minus_dft "),
    ("STAB\\DFT", " stab_minus_dft "),
    ("STAB \\\\ DFT", " stab_minus_dft "),
)

# Clauses that negate/contrast a mechanism rather than instantiate it.
# Deliberately stops at clause boundaries or words introducing the author's own
# method ("via", "using", "instead", "but", "however", "whereas").
_CONTRAST_CLAUSE_RE = re.compile(
    r"\b(?:unlike|distinct from|different from|does not use|do not use|"
    r"not based on|not relying on|without using|avoiding|avoids|rather than|"
    r"independent of|replaces|replacing|instead of|in contrast to|not a|neither|"
    r"excludes?|ruled out|prior work|previously closed|closed buckets?)\b"
    r"(?:(?!\b(?:via|using|instead|but|however|whereas|actually|specifically|"
    r"our method|we construct|we test|we define|we prove)\b)[^.;\n]){0,220}",
    re.IGNORECASE,
)

# CamelCase splitter for Python identifiers.
_CAMEL_RE = re.compile(r"([a-z0-9])([A-Z])")

# Structured database for Buckets 32, 33, 34.
BUCKET_DB: dict[int, dict[str, Any]] = {
    32: {
        "id": 32,
        "name": "Non-Self-Dual Homogeneous/Power/Exp Cones, Octonionic/Associative Algebras, & QI Monotones",
        "closure": (
            "Vinberg biorthogonal trace pairs lock ||X-Y||_F <= sqrt(2*eps); "
            "associative idempotent-positive traces collapse to Haemers (3.5) or bar_chi_f (3.5); "
            "octonion (1/2)U conj(U)^T = I_4 breaks Gate 1 (minrk_O(Kbar_4)=2) and Bessel (2>1); "
            "Max-Rains dual witness W=|Phi_+><Phi_+| locks exp(R_max(rho_Xth))=vartheta(G); "
            "primal tensor-closed cones strictly inside PSD (LOC^(0), FW_2*, Diag_PSD) are "
            "supermultiplicative; WH_dual, DD*, L_{d,p}, sqrt(LN_2) fail Kbar_m >= m; "
            "SAGE-3 gives C7=3.80 and fails Gate 1."
        ),
        "required_burden": (
            "Name the closed assumption broken: explain how the construction avoids "
            "(a) Vinberg biorthogonal symmetrization, (b) associative idempotent-positive trace "
            "collapse to Haemers/bar_chi_f, (c) non-associative octonionic Bessel failure, "
            "(d) Max-Rains/PPT locking to vartheta, and (e) supermultiplicativity/Kbar_m failure "
            "of non-self-dual power/exp/FW_2*/DD*/LOC^(0) cones."
        ),
        "subfamilies": {
            "32a_vinberg_homogeneous": {
                "label": "Vinberg homogeneous non-self-dual cones V_5 / V_5* / V(m,r)",
                "core": [
                    "vinberg cone",
                    "vinberg v5",
                    "vinberg v_5",
                    "vinberg's 5d cone",
                    "vinberg 5d",
                    "v(m,r)",
                    "v5_star",
                    "non-self-dual homogeneous cone",
                    "homogeneous star family",
                    "koecher vinberg self duality",
                    "breaking koecher vinberg",
                    "transitive solvable aut",
                    "biorthogonal trace pair",
                ],
                "strong": [
                    "vinberg",
                    "v5",
                    "non-self-dual homogeneous",
                    "homogeneous cone",
                    "biorthogonal cone",
                ],
                "ast": [
                    "vinberg",
                    "v5_cone",
                    "v5_star",
                    "vmr_cone",
                    "homogeneous_cone",
                    "koecher_vinberg",
                ],
                "numeric": [],
            },
            "32b_power_exp_cones": {
                "label": "3D power/exponential cones K_alpha, K_exp, DD_alpha, P_alpha, SAGE-2/3",
                "core": [
                    "k_alpha",
                    "k_exp",
                    "dd_alpha",
                    "p_alpha",
                    "sage 2",
                    "sage 3",
                    "sage2",
                    "sage3",
                    "exponential cone handle",
                    "power cone handle",
                    "3d power cone",
                    "asymmetric power cone",
                    "power cone matrix cone",
                    "sage motzkin straus",
                    "directed lp kernel",
                    "k_{1/p}",
                    "powcone3d",
                    "expcone",
                    "three dimensional power cone",
                ],
                "strong": [
                    "power cone",
                    "exponential cone",
                    "exp cone",
                    "sage",
                    "dd_alpha",
                    "k_exp",
                    "k_alpha",
                ],
                "ast": [
                    "expcone",
                    "powcone3d",
                    "power_cone",
                    "exp_cone",
                    "dd_alpha",
                    "k_alpha",
                    "k_exp",
                    "sage2",
                    "sage3",
                    "sage_handle",
                ],
                "numeric": ["3.80", "2.54e-6"],
            },
            "32c_associative_nonjordan": {
                "label": "Jordan-free associative matrix algebras & asymmetric trace functionals",
                "core": [
                    "jordan free associative",
                    "jordan-free associative",
                    "dual number matrix",
                    "dual-number algebra",
                    "parabolic radical",
                    "parabolic p_",
                    "parabolic_p",
                    "flor cone",
                    "flor nonnegative cone",
                    "oblique idempotent norm cap",
                    "idempotent positive functional",
                    "accretive y fitting",
                    "re eig(y j)",
                    "rank 1 tau_l r",
                    "tau_{l,r}",
                    "non-jordan associative",
                    "upper triangular radical idempotent",
                ],
                "strong": [
                    "jordan free",
                    "dual number",
                    "parabolic radical",
                    "flor cone",
                    "idempotent positive",
                    "accretive y",
                ],
                "ast": [
                    "dual_number",
                    "parabolic_alg",
                    "flor_cone",
                    "jordan_free",
                    "oblique_idempotent_cap",
                    "accretive_y",
                ],
                "numeric": [],
            },
            "32d_octonion_nonassoc": {
                "label": "Octonions O / split octonions O_s / exceptional Jordan H_3(O) / Cayley-Dickson",
                "core": [
                    "octonion",
                    "split octonion",
                    "split_octonion",
                    "exceptional jordan",
                    "albert algebra",
                    "h3_o",
                    "minrk_o",
                    "octonion bessel",
                    "octonionic",
                    "cayley dickson",
                    "h2_r tensor h2_r",
                    "associator bracket",
                    "lie triple",
                    "jordan triple",
                    "g_2 associative 3 form",
                    "g2 masked 3 tensor",
                    "eight dimensional non associative division algebra",
                    "non-associative division algebra",
                ],
                "strong": [
                    "non-associative",
                    "nonassociative",
                    "cayley-dickson",
                    "exceptional jordan",
                    "albert algebra",
                    "octonion",
                ],
                "ast": [
                    "octonion",
                    "oct_mul",
                    "cayley_dickson",
                    "split_octonion",
                    "albert_alg",
                    "h3_o",
                    "minrk_o",
                    "associator",
                ],
                "numeric": ["0.7184"],
            },
            "32e_qi_monotones_primal_cones": {
                "label": "Max-Rains, FW_2*, DD*, LOC^(0), Diag_PSD, Werner-Holevo, RoM/Wigner, LN_2, asymmetric Renyi cones",
                "core": [
                    "max rains",
                    "max-rains",
                    "maxrains",
                    "rains bound",
                    "r_max",
                    "fw2_star",
                    "fw2 star",
                    "2x2 psd",
                    "2x2-psd",
                    "2x2 principal minor",
                    "factor width 2 dual",
                    "dd_star",
                    "dd star dual",
                    "dd dual lp",
                    "dd primal lp",
                    "loc_0",
                    "loc 0",
                    "local psd 0",
                    "diag_psd",
                    "werner holevo",
                    "werner-holevo",
                    "robustness of magic",
                    "stab_minus_dft",
                    "gross discrete wigner",
                    "gross wigner",
                    "wigner mana",
                    "log negativity",
                    "log-negativity",
                    "ln_2",
                    "partial bijection independent",
                    "swap partial transpose",
                    "belavkin staszewski",
                    "petz renyi",
                    "sandwiched renyi",
                    "relative entropy of entanglement",
                    "watrous fidelity sdp",
                ],
                "strong": [
                    "rains",
                    "fw2",
                    "dd_star",
                    "loc_0",
                    "werner holevo",
                    "belavkin",
                    "petz",
                    "mana",
                    "log negativity",
                    "partial transpose",
                    "stabilizer polytope",
                    "diag_psd",
                    "factor width",
                    "2x2 minor",
                    "parrilo k1",
                    "horn matrix",
                ],
                "ast": [
                    "max_rains",
                    "maxrains",
                    "rains_sdp",
                    "fw2_star",
                    "two_by_two_psd",
                    "dd_star",
                    "loc_0",
                    "loc0",
                    "diag_psd",
                    "werner_holevo",
                    "wh_dual",
                    "rom_stab",
                    "gross_wigner",
                    "ln_2",
                    "log_negativity",
                    "partial_transpose",
                    "swap_pt",
                    "belavkin_staszewski",
                    "sandwiched_renyi",
                    "petz_renyi",
                ],
                "numeric": ["8.88e-16", "29/9", "3.222222", "6.818182", "17, 41, 35"],
            },
        },
    },
    33: {
        "id": 33,
        "name": "Banach Ideal Sign-Flip Pinching / Pietsch pi_p, Nonlinear p-Hoffman / Lumer-Bauer, Continuous-Torus Rearrangement, & Hyperbolic Pencil Lock",
        "closure": (
            "Sign-flip pinching alpha(I_n) <= alpha(A) locks every D_sigma-invariant norm at >= n; "
            "Pietsch pi_p-Haemers >= n and pi_p-Lovasz >= vartheta(G) (though pi_1(H_2)=4, "
            "pi_1(H_2^{x2})=16); real symmetric Lumer-Bauer r_p(B) >= lambda_max(B); "
            "p-Hoffman p=6 drops to 3.248285 < 3.258840 and fails Gate 1; "
            "Riesz K_0 decays 0.588726^d (wrong direction), Steiner caps at 3*3.5^{d-1}, "
            "Barthe limits to 3.5, Cube-Zador vs Talagrand T_2 gap is 4435.60x at vartheta(C_7) "
            "(500.25x at C_5); girth-5 odd power sums lock lambda_max(M) <= sqrt(5) on C_5 "
            "(numerical 1+sec(pi/(2k+1)) to <= 2e-14 on C_7, C_9, C_11)."
        ),
        "required_burden": (
            "Name the closed assumption broken: explain how the construction escapes "
            "(a) sign-flip pinching / D_sigma invariance and Pietsch pi_p collapse, "
            "(b) real-eigenvalue floor of Lumer-Bauer r_p / Gate-1 failure of p-Hoffman, "
            "(c) continuous-torus Riesz/Steiner/Barthe/Talagrand-Zador gaps, or "
            "(d) girth odd-power-sum lock on real-spectrum hyperbolic fitting pencils."
        ),
        "subfamilies": {
            "33a_sign_flip_and_pietsch": {
                "label": "Pietsch p-summing pi_p & D_sigma-invariant sign-flip pinching",
                "core": [
                    "sign flip pinching",
                    "sign-flip pinching",
                    "diagonal sign matrix",
                    "d_sigma invariant",
                    "d sigma invariant",
                    "pietsch",
                    "pi_p",
                    "pi_1 h_2",
                    "pi_1(h_2",
                    "p summing norm",
                    "p-summing norm",
                    "p summing banach",
                    "p-summing operator",
                    "banach ideal",
                    "pi_{p,p'}",
                    "pi_p haemers",
                    "pi_p lovasz",
                    "pi_p composition",
                    "alpha(i_n) <= alpha(a)",
                    "grothendieck tensor norm",
                    "banach tensor norm",
                ],
                "strong": [
                    "sign flip",
                    "d_sigma",
                    "p-summing",
                    "summing norm",
                    "pietsch",
                    "pi_1",
                    "pi_2",
                    "pi_3",
                    "pi_p",
                ],
                "ast": [
                    "pietsch",
                    "pi_p",
                    "p_summing",
                    "sign_flip_pinch",
                    "d_sigma",
                    "banach_tensor_norm",
                    "pi_p_haemers",
                    "pi_p_lovasz",
                ],
                "numeric": ["8.8183", "7.7254", "2.2261"],
            },
            "33b_p_hoffman_lumer_bauer": {
                "label": "Nonlinear graph p-Laplacian Hoffman & Lumer-Bauer numerical radius r_p(B)",
                "core": [
                    "p laplacian hoffman",
                    "p-laplacian hoffman",
                    "p hoffman",
                    "p-hoffman",
                    "p_hoffman",
                    "p laplace rayleigh",
                    "nonlinear p laplacian",
                    "nonlinear rayleigh quotient",
                    "lumer bauer",
                    "lumer-bauer",
                    "r_p(b)",
                    "r_p^+(b)",
                    "semi inner product numerical radius",
                    "semi-inner-product numerical radius",
                    "lp numerical radius",
                    "lovasz szegedy graphon",
                    "chatterjee varadhan",
                    "kahn zhao graphon",
                ],
                "strong": [
                    "p-laplacian",
                    "p laplacian",
                    "p-laplace",
                    "lumer bauer",
                    "p_hoffman",
                    "numerical radius r_p",
                    "graphon entropy",
                ],
                "ast": [
                    "p_laplacian",
                    "p_hoffman",
                    "phi_p_hof",
                    "lumer_bauer",
                    "r_p_num_radius",
                    "semi_inner_product",
                    "chatterjee_varadhan",
                ],
                "numeric": ["3.248285"],
            },
            "33c_torus_rearrangement_transport": {
                "label": "Continuous-torus Riesz/Steiner rearrangement, Barthe reverse-Young, & Talagrand T_2 / Cube-Zador",
                "core": [
                    "riesz rearrangement",
                    "symmetric decreasing rearrangement",
                    "steiner symmetrization",
                    "barthe reverse young",
                    "barthe reverse-young",
                    "reverse young inequality",
                    "reverse brascamp lieb",
                    "reverse brascamp-lieb",
                    "continuous prekopa leindler",
                    "prekopa leindler",
                    "continuous brunn minkowski",
                    "talagrand t2",
                    "talagrand t_2",
                    "cube zador",
                    "cube-zador",
                    "rho_cz",
                    "zador quantization",
                    "lattice quantization transport",
                    "herbst concentration",
                    "r/3.5z",
                    "continuous torus",
                    "transportation cost entropy",
                ],
                "strong": [
                    "riesz",
                    "steiner",
                    "barthe",
                    "talagrand",
                    "zador",
                    "herbst",
                    "reverse young",
                    "prekopa",
                    "rearrangement",
                ],
                "ast": [
                    "riesz_rearrange",
                    "steiner_sym",
                    "barthe",
                    "reverse_young",
                    "prekopa_leindler",
                    "talagrand_t2",
                    "cube_zador",
                    "zador",
                    "herbst",
                ],
                "numeric": ["4435.60", "4436", "500.25", "0.588726", "0.5915", "7.485428e-6", "0.033202"],
            },
            "33d_hyperbolic_pencil": {
                "label": "Non-Hermitian / real-spectrum hyperbolic fitting matrix pencil det(tI-M)",
                "core": [
                    "hyperbolic matrix pencil",
                    "hyperbolic fitting matrix",
                    "hyperbolic characteristic polynomial",
                    "real spectrum hyperbolic",
                    "real-spectrum hyperbolic",
                    "real spectrum matrix m fitting",
                    "psi_rs",
                    "det(ti - m)",
                    "det(ti-m)",
                    "girth odd power sum",
                    "odd power sum equation",
                    "sum u_i^3 = sum u_i^5",
                    "non hermitian matrix pencil",
                    "non-hermitian matrix pencil",
                    "non hermitian pencil",
                    "gurvits operator capacity",
                    "oblique idempotent pencil",
                    "accretive m^-1 determinant",
                    "accretive determinant lemma",
                ],
                "strong": [
                    "hyperbolic pencil",
                    "matrix pencil",
                    "psi_rs",
                    "odd power sum",
                    "gurvits",
                    "characteristic polynomial fitting",
                ],
                "ast": [
                    "hyperbolic_pencil",
                    "psi_rs",
                    "gurvits_capacity",
                    "odd_power_sum",
                    "matrix_pencil",
                    "det_tI_minus_M",
                ],
                "numeric": ["1.109916264174742"],
            },
        },
    },
    34: {
        "id": 34,
        "name": "Non-Perturbative Hard-Core Cluster Expansions, Pirogov-Sinai Neutral Flips, Kikuchi/Bethe/TRW/GTZ, & Bethe-Hessian Instability",
        "closure": (
            "High-fugacity d>=3 sits past uniqueness threshold lambda_u (1.031x at d=3 to 4.339x at d=7); "
            "Mayer coefficients c_1..c_4 are identical on C_5^d and C_7^d (first split c_5=-(53^d-51^d)/10); "
            "F_lambda breaks Gate 1 on C_5^2 for lambda > 57.911386; "
            "zero-energy neutral flips N_0(d)=5^d-3^d (34.72x |I_0| at d=7) and Sanov threshold "
            "delta_c=0.019251 kill Bohr Peierls contours (100% giant-contour percolation); "
            "Bethe/TRW/GTZ fail Gate 1 (C7 x Cbar7: 24.5 > 12.25); Kikuchi underestimates Z on "
            "Cbar_7, C_7^2, C_7 x Cbar_7, C_7^7 (0.019407 < 0.020612); Bethe-Hessian loses stability "
            "for all d>=4; Bregman-Minc collapses to 7.0."
        ),
        "required_burden": (
            "Name the closed assumption broken: explain how the construction overcomes "
            "(a) the uniqueness threshold lambda_u and k<=4 Mayer locality blindness, "
            "(b) F_lambda submultiplicativity failure above 57.911386, "
            "(c) the 5^d-3^d zero-energy neutral flips and delta_c=0.019251 contour percolation, or "
            "(d) the (2Z)^d universal-cover ceiling (3.5) and Bethe-Hessian instability for d>=4."
        ),
        "subfamilies": {
            "34a_cluster_polymer_mayer": {
                "label": "KP / Dobrushin / FP / Shearer polymer cluster expansions, Mayer series, Vieta N/R_u, F_lambda",
                "core": [
                    "kotecky preiss",
                    "kotecky-preiss",
                    "dobrushin cluster",
                    "dobrushin pinning",
                    "fernandez procacci",
                    "fernandez-procacci",
                    "polymer cluster expansion",
                    "hard core cluster expansion",
                    "hard-core cluster expansion",
                    "hard core polymer",
                    "mayer series",
                    "mayer polymer",
                    "mayer coefficient",
                    "uniqueness threshold lambda_u",
                    "lambda_u",
                    "shearer cluster",
                    "shearer pinning",
                    "high fugacity vieta",
                    "vieta bound",
                    "n/r_u",
                    "f_lambda",
                    "multivariate polymer",
                    "hard gas cluster",
                    "kp dob fp",
                    "c5_mayer",
                    "53^d - 51^d",
                    "53^d-51^d",
                ],
                "strong": [
                    "kotecky",
                    "dobrushin",
                    "procacci",
                    "mayer",
                    "polymer expansion",
                    "polymer weight",
                    "high fugacity",
                    "low fugacity",
                    "uniqueness threshold",
                    "lam_fp",
                    "vieta",
                    "f_lambda",
                ],
                "ast": [
                    "kotecky_preiss",
                    "kp_condition",
                    "dobrushin",
                    "fernandez_procacci",
                    "mayer_coeff",
                    "mayer_series",
                    "polymer_expansion",
                    "cluster_expansion",
                    "vieta_bound",
                    "f_lambda",
                    "lambda_u",
                ],
                "numeric": ["57.911386", "0.753020", "0.012766", "53/243"],
            },
            "34b_odd_cumulants": {
                "label": "Real-rooted odd-order cumulant truncations U_{2m-1} & Sturm-certified F_{R_lam}",
                "core": [
                    "odd order cumulant",
                    "odd-order cumulant",
                    "odd cumulant truncation",
                    "u_2m_minus_1",
                    "sturm certified cumulant",
                    "sturm-certified negative-real",
                    "cumulant truncation",
                    "f_r_lam",
                    "f_{r_lam}",
                ],
                "strong": [
                    "odd cumulant",
                    "cumulant truncation",
                    "sturm",
                    "u_{2m-1}",
                ],
                "ast": [
                    "odd_cumulant",
                    "cumulant_truncation",
                    "sturm_cert",
                    "f_r_lam",
                ],
                "numeric": [],
            },
            "34c_pirogov_sinai_contours": {
                "label": "Pirogov-Sinai Bohr-box contours, Peierls defects, neutral flips N_0(d)=5^d-3^d, Sanov delta_c",
                "core": [
                    "pirogov sinai",
                    "pirogov-sinai",
                    "peierls contour",
                    "peierls defect",
                    "bohr box defect",
                    "bohr-box defect",
                    "zero energy neutral flip",
                    "zero-energy single-vertex neutral flip",
                    "zero-energy neutral flip",
                    "neutral flips",
                    "n0_neutral",
                    "5^d-3^d",
                    "5^d - 3^d",
                    "sanov hamming ball",
                    "sanov hamming-ball",
                    "giant contour percolation",
                    "giant-contour percolation",
                    "contour percolation",
                    "bohr peierls",
                    "three coset ground state",
                    "3-coset bohr ground state",
                    "3-coset ground state",
                ],
                "strong": [
                    "pirogov",
                    "peierls",
                    "neutral flip",
                    "contour energy",
                    "contour percolation",
                    "sanov",
                    "delta_c",
                ],
                "ast": [
                    "pirogov_sinai",
                    "peierls",
                    "neutral_flip",
                    "contour_percolation",
                    "bohr_box_defect",
                    "sanov_delta_c",
                ],
                "numeric": ["0.019251", "34.72"],
            },
            "34d_bethe_kikuchi_trw_gtz_loop": {
                "label": "Bethe, Mobius-Kikuchi, TRW, GTZ, Shearer-clique, Bregman-Minc, Chertkov-Chernyak loop series, Bethe-Hessian",
                "core": [
                    "bethe free energy",
                    "bethe hessian",
                    "bethe-hessian",
                    "kikuchi",
                    "mobius inverted maximal clique",
                    "mobius-inverted maximal-clique",
                    "mobius kikuchi",
                    "region graph free energy",
                    "region-graph free energy",
                    "tree reweighted",
                    "tree-reweighted",
                    "trw",
                    "galvin tetali zhao",
                    "galvin-tetali-zhao",
                    "gtz",
                    "shearer clique",
                    "shearer-clique",
                    "bregman minc",
                    "bregman-minc",
                    "chertkov chernyak",
                    "chertkov-chernyak",
                    "loop series",
                    "ihara bass",
                    "ihara-bass",
                    "universal cover (2z)^d",
                    "universal-cover (2z)^d",
                    "belief propagation bethe",
                    "permanent upper bound degree factorial",
                ],
                "strong": [
                    "bethe",
                    "kikuchi",
                    "chertkov",
                    "chernyak",
                    "bregman minc",
                    "ihara",
                    "tree reweighted",
                    "galvin tetali",
                    "region graph",
                    "loop series",
                ],
                "ast": [
                    "bethe_hessian",
                    "bethe_free_energy",
                    "kikuchi",
                    "mobius_kikuchi",
                    "trw_bound",
                    "gtz_bound",
                    "shearer_clique",
                    "bregman_minc",
                    "chertkov_chernyak",
                    "loop_series",
                    "ihara_bass",
                ],
                "numeric": ["0.019407", "0.020612", "3083", "3,083", "24.5 > 12.25"],
            },
        },
    },
}


def normalize_text(raw: str) -> str:
    """Lowercase, expand math/LaTeX/Unicode symbols, strip markup punctuation."""
    s = raw
    for src, dst in _SYMBOL_REPLACEMENTS:
        if src in s:
            s = s.replace(src, dst)
    s = s.lower()
    # Keep alphanumerics, underscore, slash, caret, parentheses, +, -, *, ., >=/<=
    s = s.replace("-", " ")
    s = re.sub(r"[`'\"“”‘’]", " ", s)
    s = re.sub(r"[,;:!?\[\]{}|\\~]", " ", s)
    s = re.sub(r"\s+", " ", s)
    return s.strip()


def _split_ident(name: str) -> str:
    s = _CAMEL_RE.sub(r"\1_\2", name)
    return s.lower()


def extract_ast_features(source: str) -> dict[str, Any]:
    """Extract normalized identifiers, imports, calls, docstrings, strings from Python."""
    try:
        tree = ast.parse(source)
    except SyntaxError as exc:
        return {"ok": False, "error": str(exc), "tokens": set(), "raw_text": ""}

    tokens: set[str] = set()
    docstrings: list[str] = []

    def _add_ident(ident: str) -> None:
        if not ident:
            return
        low = ident.lower()
        tokens.add(low)
        split = _split_ident(ident)
        tokens.add(split)
        for part in split.split("_"):
            if len(part) >= 3:
                tokens.add(part)

    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                _add_ident(alias.name)
                if alias.asname:
                    _add_ident(alias.asname)
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                _add_ident(node.module)
            for alias in node.names:
                _add_ident(alias.name)
                if alias.asname:
                    _add_ident(alias.asname)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            _add_ident(node.name)
            ds = ast.get_docstring(node)
            if ds:
                docstrings.append(ds)
        elif isinstance(node, ast.Name):
            _add_ident(node.id)
        elif isinstance(node, ast.Attribute):
            _add_ident(node.attr)
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            # Capture short string constants as hints (e.g. cone/solver names).
            if len(node.value) <= 120:
                docstrings.append(node.value)

    if isinstance(tree, ast.Module):
        mod_ds = ast.get_docstring(tree)
        if mod_ds:
            docstrings.append(mod_ds)

    return {
        "ok": True,
        "error": None,
        "tokens": tokens,
        "raw_text": "\n".join(docstrings),
    }


def _phrase_in_text(phrase: str, norm_text: str) -> bool:
    p = normalize_text(phrase)
    if not p:
        return False
    # Use word-boundary matching for pure alphanumeric/underscore phrases.
    if re.fullmatch(r"[a-z0-9_ ]+", p):
        return re.search(r"(?<![a-z0-9_])" + re.escape(p) + r"(?![a-z0-9_])", norm_text) is not None
    return p in norm_text


def _split_primary_and_contrast(raw_text: str) -> tuple[str, str]:
    """Separate text into (primary_text, contrast_text) via clause extraction."""
    contrast_chunks: list[str] = []

    def _repl(match: re.Match[str]) -> str:
        contrast_chunks.append(match.group(0))
        return " "

    primary = _CONTRAST_CLAUSE_RE.sub(_repl, raw_text)
    return primary, " ".join(contrast_chunks)


def _extract_numeric_hits(raw_text: str, fingerprints: list[str]) -> list[str]:
    hits: list[str] = []
    compact = raw_text.replace(" ", "")
    for fp in fingerprints:
        fp_compact = fp.replace(" ", "")
        if fp_compact in compact:
            hits.append(fp)
    return hits


def _ast_pattern_hit(pattern: str, ast_tokens: set[str]) -> bool:
    p = pattern.lower()
    if p in ast_tokens:
        return True
    # Substring match only for unambiguous multi-char tokens (>= 6 chars).
    if len(p) >= 6:
        return any(p in tok for tok in ast_tokens)
    return False


def _detect_rebuttal_metadata(bucket_id: int, rebuttal_text: str) -> dict[str, Any]:
    norm = normalize_text(rebuttal_text)
    mentions_bucket = (
        re.search(rf"\b(?:bucket|b)\s*{bucket_id}\b", norm) is not None
        or re.search(rf"\bbuckets\b[^.]{{0,60}}\b{bucket_id}\b", norm) is not None
    )
    substantive = len(norm) >= 40
    return {
        "rebuttal_present": bool(mentions_bucket and substantive),
        "mentions_bucket_id": mentions_bucket,
        "rebuttal_len": len(rebuttal_text.strip()),
    }


def _dict_to_text_parts(obj: dict[str, Any]) -> tuple[str, str]:
    """Split a manifest/submission dict into (primary_claim_text, rebuttal_text)."""
    primary_fields = []
    for key in (
        "agent",
        "subteam",
        "title",
        "name",
        "id",
        "candidate_id",
        "claim",
        "mechanism",
        "definition",
        "definitions",
        "description",
        "summary",
        "falsifier",
    ):
        val = obj.get(key)
        if isinstance(val, str) and val.strip():
            primary_fields.append(val)
        elif isinstance(val, (list, dict)):
            primary_fields.append(json.dumps(val, ensure_ascii=False, sort_keys=True))

    rebuttal_fields = []
    for key in ("why_not_any_closed_bucket", "why_not_closed"):
        val = obj.get(key)
        if isinstance(val, str) and val.strip():
            rebuttal_fields.append(val)
    cbc = obj.get("closed_bucket_check")
    if isinstance(cbc, dict):
        wn = cbc.get("why_not_closed") or cbc.get("why_not_any_closed_bucket")
        if isinstance(wn, str) and wn.strip():
            rebuttal_fields.append(wn)
    nov = obj.get("novelty")
    if isinstance(nov, dict):
        wn = nov.get("why_not_any_closed_bucket")
        if isinstance(wn, str) and wn.strip():
            rebuttal_fields.append(wn)

    return "\n".join(primary_fields), "\n".join(rebuttal_fields)


def detect_payload(
    *,
    primary_text: str = "",
    rebuttal_text: str = "",
    extra_text: str = "",
    code_texts: list[tuple[str, str]] | None = None,
    declared_buckets: list[int] | None = None,
) -> dict[str, Any]:
    """Run deterministic Bucket 32/33/34 detection on pre-loaded content."""
    code_texts = code_texts or []
    declared_buckets = sorted({int(x) for x in (declared_buckets or []) if isinstance(x, int)})

    combined_raw = "\n".join(p for p in (primary_text, extra_text) if p)
    main_raw, contrast_raw = _split_primary_and_contrast(combined_raw)
    # Rebuttal text is scanned separately: mechanism phrases in a rebuttal can still
    # reveal self-admitted instantiation if they are NOT inside a contrast clause.
    reb_main, reb_contrast = _split_primary_and_contrast(rebuttal_text)

    norm_main = normalize_text(main_raw)
    norm_contrast = normalize_text(contrast_raw + "\n" + reb_contrast)
    norm_reb_main = normalize_text(reb_main)

    # AST extraction from Python files.
    ast_tokens: set[str] = set()
    ast_doc_chunks: list[str] = []
    ast_errors: list[dict[str, str]] = []
    for fname, src in code_texts:
        feats = extract_ast_features(src)
        if not feats["ok"]:
            ast_errors.append({"file": fname, "error": feats["error"]})
            continue
        ast_tokens |= feats["tokens"]
        if feats["raw_text"]:
            ast_doc_chunks.append(feats["raw_text"])

    norm_ast_docs = normalize_text("\n".join(ast_doc_chunks))
    # Combine main text + AST docstrings as active mechanism prose.
    norm_active = (norm_main + " " + norm_ast_docs).strip()
    all_raw_for_nums = "\n".join((combined_raw, rebuttal_text, "\n".join(ast_doc_chunks)))

    bucket_reports: list[dict[str, Any]] = []
    duplicate_buckets: list[int] = []
    review_buckets: list[int] = []

    for bid in TARGET_BUCKETS:
        spec = BUCKET_DB[bid]
        sub_reports: list[dict[str, Any]] = []
        primary_core_all: list[str] = []
        primary_strong_all: list[str] = []
        rebuttal_core_all: list[str] = []
        ast_hits_all: list[str] = []
        numeric_hits_all: list[str] = []
        contrast_hits_all: list[str] = []

        for sf_id, sf in spec["subfamilies"].items():
            p_core = sorted({normalize_text(p) for p in sf["core"] if _phrase_in_text(p, norm_active)})
            r_core = sorted(
                {normalize_text(p) for p in sf["core"] if normalize_text(p) not in p_core and _phrase_in_text(p, norm_reb_main)}
            )
            p_strong = sorted(
                {
                    normalize_text(p)
                    for p in sf["strong"]
                    if _phrase_in_text(p, norm_active)
                    and not any(normalize_text(p) in c for c in p_core)
                }
            )
            c_only = sorted(
                {
                    normalize_text(p)
                    for p in (sf["core"] + sf["strong"])
                    if normalize_text(p) not in p_core
                    and normalize_text(p) not in r_core
                    and normalize_text(p) not in p_strong
                    and _phrase_in_text(p, norm_contrast)
                }
            )
            a_hits = sorted({p.lower() for p in sf["ast"] if _ast_pattern_hit(p, ast_tokens)})
            n_hits = sorted({fp.replace(",", "").replace(" ", "") for fp in _extract_numeric_hits(all_raw_for_nums, sf["numeric"])})

            # Count mechanism signal inside this sub-family.
            sf_score = (
                3.0 * len(p_core)
                + 2.0 * len(r_core)
                + 1.5 * len(p_strong)
                + 3.0 * len(a_hits)
                + 0.5 * len(c_only)
            )
            # Numeric fingerprints only reinforce if at least one text/AST signal exists
            # OR if >= 2 distinct fingerprints co-occur.
            if n_hits and (p_core or r_core or p_strong or a_hits or c_only or len(n_hits) >= 2):
                sf_score += 1.5 * len(n_hits)

            if sf_score > 0:
                sub_reports.append(
                    {
                        "subfamily": sf_id,
                        "label": sf["label"],
                        "score": round(sf_score, 3),
                        "primary_core": p_core,
                        "rebuttal_core": r_core,
                        "primary_strong": p_strong,
                        "ast_hits": a_hits,
                        "numeric_hits": n_hits,
                        "contrast_only": c_only,
                    }
                )
            primary_core_all.extend(p_core)
            rebuttal_core_all.extend(r_core)
            primary_strong_all.extend(p_strong)
            ast_hits_all.extend(a_hits)
            numeric_hits_all.extend(n_hits)
            contrast_hits_all.extend(c_only)

        primary_core_u = sorted(set(primary_core_all))
        rebuttal_core_u = sorted(set(rebuttal_core_all))
        primary_strong_u = sorted(set(primary_strong_all))
        ast_hits_u = sorted(set(ast_hits_all))
        numeric_hits_u = sorted(set(numeric_hits_all))
        contrast_hits_u = sorted(set(contrast_hits_all))

        total_score = (
            3.0 * len(primary_core_u)
            + 2.0 * len(rebuttal_core_u)
            + 1.5 * len(primary_strong_u)
            + 3.0 * len(ast_hits_u)
            + 0.5 * len(contrast_hits_u)
        )
        has_non_numeric_signal = bool(
            primary_core_u or rebuttal_core_u or primary_strong_u or ast_hits_u or contrast_hits_u
        )
        if numeric_hits_u and (has_non_numeric_signal or len(numeric_hits_u) >= 2):
            total_score += 1.5 * len(numeric_hits_u)

        sub_reports.sort(key=lambda x: (-x["score"], x["subfamily"]))
        reb_meta = _detect_rebuttal_metadata(bid, rebuttal_text)

        # Verdict rule (strict, transparent, reproducible).
        is_duplicate = (
            bool(primary_core_u)
            or bool(ast_hits_u)
            or len(primary_strong_u) >= 2
            or (len(rebuttal_core_u) >= 2 and not contrast_hits_u)
            or (bool(primary_strong_u) and bool(numeric_hits_u))
            or (bool(rebuttal_core_u) and bool(primary_strong_u))
        )
        if is_duplicate and total_score >= 3.0:
            verdict = "CLOSED_DUPLICATE"
            reason = (
                f"Matched Bucket {bid} core/AST/multi-strong mechanism "
                f"(score={total_score:.1f}, subfamilies={[s['subfamily'] for s in sub_reports[:3]]})."
            )
            duplicate_buckets.append(bid)
        elif total_score >= 1.5 and (primary_strong_u or rebuttal_core_u or len(numeric_hits_u) >= 2):
            verdict = "NEEDS_MANUAL_REVIEW"
            reason = (
                f"Partial Bucket {bid} signal without decisive core/AST hit "
                f"(score={total_score:.1f}); manual check required."
            )
            review_buckets.append(bid)
        elif contrast_hits_u or (numeric_hits_u and has_non_numeric_signal):
            verdict = "ADJACENT_NOT_DUPLICATE"
            reason = (
                f"Bucket {bid} terms appeared only in contrast/rebuttal clause "
                f"or as weak numeric adjacency (score={total_score:.1f})."
            )
        else:
            verdict = "NO_MATCH"
            reason = f"No Bucket {bid} mechanism signatures detected."

        bucket_reports.append(
            {
                "bucket_id": bid,
                "name": spec["name"],
                "verdict": verdict,
                "score": round(total_score, 3),
                "reason": reason,
                "declared_in_closest_buckets": bid in declared_buckets,
                "closure": spec["closure"],
                "required_burden": spec["required_burden"],
                "rebuttal_metadata": reb_meta,
                "matched_subfamilies": sub_reports,
                "summary_hits": {
                    "primary_core": primary_core_u,
                    "rebuttal_core": rebuttal_core_u,
                    "primary_strong": primary_strong_u,
                    "ast_hits": ast_hits_u,
                    "numeric_hits": numeric_hits_u,
                    "contrast_only": contrast_hits_u,
                },
            }
        )

    bucket_reports.sort(key=lambda r: (-r["score"], r["bucket_id"]))
    if duplicate_buckets:
        overall = "DUPLICATE_KILL_B32_34"
    elif review_buckets:
        overall = "NEEDS_MANUAL_REVIEW_B32_34"
    elif any(r["verdict"] == "ADJACENT_NOT_DUPLICATE" for r in bucket_reports):
        overall = "ADJACENT_ONLY_B32_34"
    else:
        overall = "CLEAN_B32_34"

    return {
        "detector_version": DETECTOR_VERSION,
        "map_reference": MAP_REFERENCE,
        "target_buckets": list(TARGET_BUCKETS),
        "declared_buckets": declared_buckets,
        "overall_verdict": overall,
        "duplicate_buckets": sorted(duplicate_buckets),
        "review_buckets": sorted(review_buckets),
        "ast_errors": ast_errors,
        "buckets": bucket_reports,
    }


def detect_dict(
    meta: dict[str, Any],
    extra_text: str = "",
    code_texts: list[tuple[str, str]] | None = None,
) -> dict[str, Any]:
    """Run detector directly on a parsed manifest.json or submission.json dict."""
    primary, rebuttal = _dict_to_text_parts(meta)
    declared: list[int] = []
    cbc = meta.get("closed_bucket_check")
    if isinstance(cbc, dict) and isinstance(cbc.get("closest_buckets"), list):
        declared.extend(x for x in cbc["closest_buckets"] if isinstance(x, int))
    nov = meta.get("novelty")
    if isinstance(nov, dict) and isinstance(nov.get("closest_buckets"), list):
        declared.extend(x for x in nov["closest_buckets"] if isinstance(x, int))
    return detect_payload(
        primary_text=primary,
        rebuttal_text=rebuttal,
        extra_text=extra_text,
        code_texts=code_texts,
        declared_buckets=declared,
    )


def detect_paths(
    meta_path: Path | None = None,
    extra_paths: list[Path] | None = None,
    max_file_bytes: int = 512_000,
) -> dict[str, Any]:
    """Load manifest/submission JSON plus optional README/script files and run detector."""
    meta: dict[str, Any] = {}
    if meta_path is not None and meta_path.is_file():
        meta = json.loads(meta_path.read_text(encoding="utf-8"))

    extra_chunks: list[str] = []
    code_texts: list[tuple[str, str]] = []
    for p in extra_paths or []:
        if not p.is_file():
            continue
        raw = p.read_bytes()[:max_file_bytes].decode("utf-8", errors="replace")
        if p.suffix.lower() in CODE_SUFFIXES:
            code_texts.append((str(p), raw))
        elif p.suffix.lower() in TEXT_SUFFIXES:
            extra_chunks.append(raw)

    result = detect_dict(meta, extra_text="\n".join(extra_chunks), code_texts=code_texts)
    result["meta_path"] = str(meta_path) if meta_path else None
    result["extra_paths"] = [str(p) for p in (extra_paths or [])]
    return result


def canonical_sha256(obj: Any) -> str:
    """Deterministic SHA-256 of canonical JSON representation."""
    blob = json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def _parse_args(argv: list[str]) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Deterministic duplicate detector for Buckets 32-34.")
    ap.add_argument("--manifest", type=Path, help="Path to manifest.json or submission.json")
    ap.add_argument("--files", type=Path, nargs="*", default=[], help="Extra .py/.md/.txt files to scan")
    ap.add_argument("--json-out", type=Path, help="Optional output JSON path")
    return ap.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(sys.argv[1:] if argv is None else argv)
    if args.manifest is None and not args.files:
        print("Error: supply --manifest and/or --files", file=sys.stderr)
        return 2
    report = detect_paths(args.manifest, args.files)
    text = json.dumps(report, indent=2, sort_keys=True, ensure_ascii=False)
    if args.json_out is not None:
        args.json_out.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
