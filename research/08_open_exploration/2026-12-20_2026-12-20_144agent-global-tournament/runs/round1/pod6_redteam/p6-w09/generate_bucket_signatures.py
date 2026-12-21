#!/usr/bin/env python3
"""Generate bucket_signatures.json for the 28-bucket obstruction map.

Reads the authoritative exact names and auto-rejected family strings from
checks/exclusion_buckets.json and the authoritative map lines from
MASTER_OBSTRUCTION_MAP_2026-12-20.md, then attaches the curated regex
signature, negative-control, probe, and confusable-bucket data owned by p6-w09.

This script only writes inside its own directory (bucket_signatures.json next
to this file).  It is deterministic and standard-library only.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MAP_REL = "research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md"


def _find_campaign_root(start: Path) -> Path:
    for p in (start, *start.parents):
        if (p / "COMMON_BRIEF.md").is_file() and (p / "checks" / "exclusion_buckets.json").is_file():
            return p
    raise SystemExit("cannot locate campaign root containing COMMON_BRIEF.md and checks/exclusion_buckets.json")


def _find_repo_root(start: Path) -> Path:
    for p in (start, *start.parents):
        if (p / "lakefile.toml").is_file():
            return p
    raise SystemExit("cannot locate repository root containing lakefile.toml")


# Curated per-bucket data.  Names and auto_rejected_family are injected from
# the authoritative exclusion_buckets.json below, never copied by hand.
SPEC: dict[int, dict] = {
    1: {
        "patterns": [
            r"convex[- ]body packing",
            r"brascamp[-– ]?lieb",
            r"fractional clique cover",
            r"fractional chromatic",
            r"nonnegative (?:weights?|packing)",
            r"signed cancellation",
            r"\\bar\{?\\chi\}?_?f",
            r"volume (?:bound|packing|ratio|inequality)",
            r"fractional cover",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Parseval water-filling", "Schatten-p pinching"],
        "confusable": [2, 7, 16],
        "probe": "Convex-body packing and Brascamp-Lieb volume ratio: fractional clique cover equals fractional chromatic number, and nonnegative weights give no signed cancellation (bar chi_f = n/2).",
        "family": None,
    },
    2: {
        "patterns": [
            r"fractional haemers",
            r"haemers (?:rank|bound)",
            r"gl[- ]invariant",
            r"\bcvz\b",
            r"clique[- ]fitting",
            r"p_?3[- ]fitting.{0,20}cvz",
            r"sl_r.{0,25}nullcone|nullcone.{0,25}sl_r",
            r"sl_r(?:\^?3|\s*3)",
            r"entanglement[- ]assisted",
            r"o_p\s*\(\s*g\s*\)",
        ],
        "negatives": ["matrix", "bound", "spectral", "Terwilliger SDP", "Bombieri norm", "Parseval", "submodular polymatroid"],
        "confusable": [16, 28, 8],
        "probe": "GL-invariant fractional Haemers bound with CVZ clique-fitting: the P3-fitting 3-tensor CVZ lies outside the SL_r^3 nullcone, and the o_p(G) entanglement-assisted rate is tested.",
        "family": "any field/submodular Haemers rank",
    },
    3: {
        "patterns": [
            r"hilbert[- ]space",
            r"orthogonal (?:representation|rank)",
            r"orthonormal representation",
            r"bombieri",
            r"riesz[-– ]thorin",
            r"numerical radius",
            r"lov[aá]sz (?:theta|vartheta)",
            r"\\?vartheta_?\{?\\?(?:alpha|rt)\}?",
            r"projective umbrella",
            r"psd relaxation",
            r"positive semidefinite relaxation",
            r"contractive \\?ell_?2 projection",
            r"symmetri[sz]e.{0,20}(?:hermitian|vartheta|theta)",
        ],
        "negatives": ["matrix", "bound", "spectral", "Terwilliger SDP", "Haemers rank", "Parseval", "Lasserre hierarchy"],
        "confusable": [10, 15, 13],
        "probe": "Hilbert-space PSD relaxation: the Lovasz theta via an orthonormal representation and orthogonal representation rank; Bombieri norm and Riesz-Thorin, numerical radius, projective umbrella, vartheta_alpha, psd relaxation and contractive ell_2 projections symmetrize to vartheta.",
        "family": "any l2/Hilbert norm",
    },
    4: {
        "patterns": [
            r"banach[- ]space",
            r"contractive (?:projections?|\\?ell_?p|l_?p)",
            r"oblique (?:projections?|idempotents?)",
            r"ando'?s theorem",
            r"operator[- ]norm (?:extension|asymmetry|bound)",
            r"hadamard matri",
            r"(?:\\ell|ell)_?p.{0,25}(?:\\to|→|->).{0,12}(?:\\ell|ell)_?q",
            r"disjoint blocks?",
            r"unbounded oblique",
        ],
        "negatives": ["matrix", "bound", "spectral", "Hilbert space", "Parseval", "Haemers rank", "Bohr bias"],
        "confusable": [13, 15, 3],
        "probe": "Banach-space operator-norm extension: contractive projections on ell_p (p != 2), oblique idempotents, Ando's theorem, Hadamard matrices, and ell_p -> ell_q asymmetry collapses to disjoint blocks.",
        "family": None,
    },
    5: {
        "patterns": [
            r"krein[- ]space",
            r"(?:theta|vartheta)_?krein",
            r"indefinite (?:metric|inner product|null[- ]cone)",
            r"null[- ]cone blow[- ]?up",
            r"signature\s*\(?\s*2\s*,\s*2\s*\)?",
            r"j[- ]?damping|damping.{0,15}\\?gamma|gamma.{0,15}damping",
            r"alpha\s*=\s*0 relaxation",
            r"\|v.{0,12}\bj\s*v\|",
            r"indefinite null[- ]cone",
        ],
        "negatives": ["matrix", "bound", "spectral", "Hilbert space", "PSD", "Haemers rank", "Parseval"],
        "confusable": [3, 6, 2],
        "probe": "Krein-space alpha = 0 relaxation with indefinite metric and |v^dagger J v|^gamma damping: signature (2,2) null-cone blow-up destroys submultiplicative packing.",
        "family": None,
    },
    6: {
        "patterns": [
            r"g[aå]rding",
            r"(?:degree[- ]?[34]|cubic|quartic).{0,25}(?:sos|sum[- ]of[- ]squares)",
            r"hyperbolic cubic",
            r"lorentzian (?:polynomial|cubic|cone)",
            r"\bcop_?3\b",
            r"k_\{?[34],?\s*sos\}?",
            r"slot[- ]misalignment",
            r"diagonal[- ]positivity",
            r"higher[- ]degree (?:polynomial|tensor) cone",
            r"raw cubic",
            r"sum[- ]of[- ]squares.{0,20}(?:cone|degree)",
        ],
        "negatives": ["matrix", "bound", "spectral", "Terwilliger SDP", "Lasserre hierarchy", "Haemers rank", "Parseval"],
        "confusable": [10, 14, 24],
        "probe": "Higher-degree polynomial cone: raw cubic Garding COP_3, degree-3 SOS and degree-4 pure SOS (K_{3,SOS}, K_{4,SOS}), Lorentzian cubic, hyperbolic cubic, diagonal-positivity versus slot-misalignment.",
        "family": None,
    },
    7: {
        "patterns": [
            r"entropic",
            r"chain[- ]rule",
            r"non[- ]shannon",
            r"zhang[-– ]yeung",
            r"ingleton",
            r"shannon (?:inequalit|entropy|type)",
            r"multi[- ]letter",
            r"auxiliary variable",
            r"classical channel",
            r"channel capacity",
            r"induced[- ]subgraph cover",
            r"4[- ]variable shannon",
            r"non[- ]clique auxiliary",
            r"fractional[- ]edge[- ]cover polymatroid",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Parseval", "Krein space", "Terwilliger SDP"],
        "confusable": [1, 16, 12],
        "probe": "Entropic chain-rule and non-Shannon inequalities: 4-variable Shannon with Zhang-Yeung and Ingleton LP, multi-letter auxiliary variable and induced-subgraph cover bounds on classical channel capacity; the fractional-edge-cover polymatroid is Ingleton-valid.",
        "family": None,
    },
    8: {
        "patterns": [
            r"characteristic[- ]p",
            r"characteristic[- ]p.{0,50}slice[- ]rank",
            r"sawin[-– ]tao",
            r"flattening rank.{0,20}(?:min|>=|≥|=)",
            r"\\?rho_?\{?min\}?",
            r"minrk",
            r"circulant.{0,30}p_?3",
            r"nullcone supports?",
            r"\\?mathbb\{?f\}?_?[23]|\bf_?[23]\b",
            r"f_?2.{0,12}(?:and|,).{0,12}f_?3",
            r"diagonal columns",
            r"p_?3[- ]fitting.{0,25}(?:exhaustive|circulant|f_?2|f_?3)",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Parseval", "polynomial slice rank", "Riesz-Thorin"],
        "confusable": [11, 2, 14],
        "probe": "Characteristic-p P3 slice rank over F_2 and F_3: exhaustive circulant P3-fitting 3-tensors, Sawin-Tao rho_min on 4x4x4 nullcone supports, flattening rank and minrk with diagonal columns.",
        "family": None,
    },
    9: {
        "patterns": [
            r"hypercontractiv",
            r"motzkin[-– ]straus",
            r"n\s*\(\s*e\s*\)",
            r"type[- ]class saddle",
            r"t_?\\?rho",
            r"\\?mathbb\{?z\}?_7\^?\{?d\}?",
            r"bulk modes?",
            r"eigenvalue[- ]magnitude",
            r"first[- ]order e_?1",
            r"e\s*=\s*1",
            r"n\s*\(\s*e\s*\)\s*=\s*i\s*\+\s*e\s*a_?\{?c_?7\}?",
            r"macroscopic saddle",
            r"parseval.{0,20}eigenvalue|eigenvalue.{0,20}parseval",
        ],
        "negatives": ["matrix", "bound", "spectral", "Terwilliger SDP", "Haemers rank", "Krein space", "Bohr-set dichotomy"],
        "confusable": [17, 18, 21],
        "probe": "Fourier hypercontractivity and the Motzkin-Straus N(e)^{tensor d} saddle with N(e) = I + eA_C7: T_rho on Z_7^d, e = 1 type-class saddle, eigenvalue-magnitude bounds, first-order E_1, bulk modes.",
        "family": None,
    },
    10: {
        "patterns": [
            r"schrijver",
            r"szegedy",
            r"non[- ]self[- ]dual",
            r"projective norm",
            r"\\?mathcal\{?dnn\}?|\bdnn\b",
            r"\\?mathcal\{?ppt\}?|\bppt\b",
            r"clifford",
            r"delsarte",
            r"cohn[-– ]elkies",
            r"entrywise nonnegative",
            r"\\?vartheta\^?['′+]|theta\^?['′+]",
            r"3[- ]tensor projective",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Parseval", "Bohr bias"],
        "confusable": [3, 14, 24],
        "probe": "Non-self-dual matrix cones: Schrijver vartheta', Szegedy vartheta^+, DNN*, PPT*, Clifford Cl_{p,q}, entrywise nonnegative Delsarte/Cohn-Elkies LP, and 3-tensor projective norm ||T||_pi.",
        "family": None,
    },
    11: {
        "patterns": [
            r"croot[-– ]lev[-– ]pach",
            r"polynomial slice[- ]rank",
            r"minimum total degree",
            r"gamma_?7\s*\(",
            r"\\?mathbb\{?f\}?_7\^?\{?d\}?",
            r"g\s*\(\s*x\s*,\s*y\s*,\s*z\s*\)",
            r"f\s*\(\s*x\s*,\s*y\s*\)",
            r"non[- ]edge differences",
            r"3[- ]var.{0,20}degree",
            r"2[- ]var.{0,20}degree",
            r"degree per pair",
            r"trivial threshold d\s*=\s*9",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Parseval", "Bohr-set"],
        "confusable": [8, 12, 19],
        "probe": "Croot-Lev-Pach / Tao polynomial slice-rank over F_7^d: minimum total degree for g(x,y,z) and f(x,y), infeasible for D <= 9, first feasible at D = 10, Gamma_7(10/3), avoiding the non-edge differences, 3-var degree and 2-var degree.",
        "family": None,
    },
    12: {
        "patterns": [
            r"additive energy",
            r"cauchy[-– ]schwarz.{0,25}(?:additive|energy|l\^?4|l4|u\^?[23])",
            r"gowers",
            r"\bu\^\{?[23]\}?\b",
            r"e_?\{?add\}?",
            r"(?:\\ell|\bl)\^?\{?4\}?\b",
            r"\|\\?hat\{?x\}?\|\^?\{?4\}?",
            r"\{?-1,\s*0,\s*1\}?",
            r"low[- ]order.{0,25}(?:additive|cauchy)",
            r"l\^?4 cauchy",
            r"sum\s*\\?hat",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Parseval", "Krein space"],
        "confusable": [11, 18, 21],
        "probe": "Low-order U^2 Cauchy-Schwarz additive energy: exact E_add/|I|^3 and Gowers U^3 ratio on C_7^d, L^4 bound against B = {-1,0,1}^d, and sum |\\hat{x}|^4 stalls.",
        "family": None,
    },
    13: {
        "patterns": [
            r"schatten[- ]p pinch",
            r"(?:\\ell_?p|l_?p|ell_p)[- ]bessel",
            r"operator jensen",
            r"cubic ring",
            r"z\s*\[\s*\\?rho\s*\]",
            r"uniform radius",
            r"p\s*[<≤]\s*2",
            r"bessel.{0,25}p\s*[<≤]\s*2",
            r"schatten[- ]p.{0,30}pinch",
        ],
        "negatives": ["matrix", "bound", "spectral", "Cone-Bessel", "Haemers rank", "Parseval", "Terwilliger SDP", "quasi-norm"],
        "confusable": [23, 3, 4],
        "probe": "Schatten-p pinching for p >= 1 and ell_p-Bessel for p < 2; operator Jensen collapses the pinching, with exact Z[rho] cubic ring, uniform radius, and bessel ratio 50.",
        "family": None,
    },
    14: {
        "patterns": [
            r"clique 3[- ]tensor",
            r"t_g\s*\^?\(?3\)?",
            r"t_\{?iii\}?|t_\{?i,\s*i,\s*i",
            r"strong[- ]product functor",
            r"d_7[- ]symmetric",
            r"off[- ]clique",
            r"i\s*,\s*i\s*,\s*i\s*(?:\\pm|±)\s*1",
            r"clique3",
            r"flattening rank (?:=|of )?7",
            r"clique[- ]support phase|phase[- ]weighted 3[- ]tensor",
        ],
        "negatives": ["matrix", "bound", "spectral", "Cone-Bessel", "Haemers rank", "Parseval", "Terwilliger SDP"],
        "confusable": [24, 2, 10],
        "probe": "Clique 3-tensor functor T_G^(3)(c): strong-product functor with T_iii = 1, T_{i,i,i±1} = c and 0 off-clique; the D_7-symmetric Clique3 quantum functional gives flattening rank 7.",
        "family": "any scalar 3-tensor functor",
    },
    15: {
        "patterns": [
            r"biorthogonal",
            r"p\s*>\s*q",
            r"zero[- ]on[- ]non[- ]edges",
            r"non[- ]symmetric\s+a_?\{?ij\}?",
            r"\\\|a\\\|_\{?p.{0,12}(?:\\to|→|->).{0,12}q",
            r"u_i\s*,\s*v_i",
            r"cauchy[-– ]schwarz equality",
            r"asymmetric\s+(?:\\ell_?p|l_?p|ell_p)",
            r"\(\s*2\s*,\s*1\s*\)|\(\s*3\s*,\s*1\.5\s*\)|\(\s*4\s*,\s*2\s*\)",
            r"off[- ]diagonal entries.{0,30}increases",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Parseval", "Bohr bias"],
        "confusable": [4, 3, 10],
        "probe": "Asymmetric l_p -> l_q with p > q and zero-on-non-edges non-symmetric A_ij: biorthogonal handles u_i,v_i with <u_i,v_i> = 1 force u_i = v_i; Cauchy-Schwarz equality, so ||A||_{p -> q} minimizes at I_n.",
        "family": None,
    },
    16: {
        "patterns": [
            r"non[- ]commutative haemers",
            r"submodular polymatroid",
            r"256[- ]var",
            r"k[- ]block haemers",
            r"k\s*=\s*2 realization",
            r"skew field|division ring",
            r"von neumann factor",
            r"submodular (?:dimension|rank|polymatroid)",
            r"h_?f\^?\{?\\?(?:mathbb\{f\}|f)\}?",
            r"2\^7 subsets",
            r"submodularity proof",
            r"haemers fits?",
            r"submodular dimension",
        ],
        "negatives": ["matrix", "bound", "spectral", "Terwilliger SDP", "Parseval", "Krein space", "Bohr bias"],
        "confusable": [2, 28, 1],
        "probe": "Fractional non-commutative Haemers H_f^F: k-block Haemers fits, exact 256-var submodular polymatroid LP over 2^7 subsets, submodularity proof and k = 2 realization; holds over every skew field, division ring, and II_1 von Neumann factor.",
        "family": "any field/submodular Haemers rank",
    },
    17: {
        "patterns": [
            r"single[- ]kernel",
            r"h[oö]lder",
            r"(?:\\ell|\bl)\^?\{?2q\}?",
            r"codim[- ]?1",
            r"single[- ]hyperplane",
            r"\\?vartheta_?bias|theta_?bias",
            r"k\s*\(\s*e\s*\)\s*=\s*\(\s*i\s*\+\s*e\s*a",
            r"single[- ]mode",
            r"q\s+(?:in|\\in)\s*\[1,\s*(?:\\infty|∞|infinity)\]",
            r"codim[- ]?1 bohr",
            r"chi\s*,\s*\\?gamma",
            r"induced h\s*\(\s*\\?chi",
            r"l\^?2q",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Krein space", "multi-mode Bohr-set"],
        "confusable": [18, 21, 9],
        "probe": "Single-kernel L^{2q} Holder with q in [1, infinity]: K(e) = (I + eA_C7)^{tensor d}, single-hyperplane codim-1 Bohr bias vartheta_bias(C_7^d; chi, gamma) and single-mode induced H(chi,S).",
        "family": None,
    },
    18: {
        "patterns": [
            r"multi[- ]mode",
            r"heavy[- ]mode",
            r"full[- ]rank.{0,20}heavy",
            r"bohr[- ]set",
            r"bohr[- ]bias (?:sdp|dichotomy)",
            r"inverse theorem",
            r"fourier[- ]flattening",
            r"1[- ]swap",
            r"heavy\s+b\s*=\s*1|b\s*=\s*1.{0,20}mass",
            r"max\s*\|?(?:\\?hat\{?x\}?|xhat)\|?",
            r"quasi[- ]random (?:upper )?bound",
            r"rank d/d|r\s*=\s*d",
            r"r\s*=\s*2.{0,20}bohr",
            r"heavy mode",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Krein space", "single-kernel Holder"],
        "confusable": [17, 9, 12],
        "probe": "Multi-mode Bohr-set dichotomy: full-rank r = d heavy-mode analysis on d=4..7 record codes, r=2 Bohr-bias SDP, Fourier-flattening 1-swap SA, heavy b=1 mass with max|xhat|, blocked without an inverse theorem ruling out flat-spectrum sets.",
        "family": None,
    },
    19: {
        "patterns": [
            r"2\^d[- ]cube",
            r"hole[- ]count",
            r"hole set",
            r"parity defect",
            r"1[- ]d line parity",
            r"\{0,\s*1\}\^d",
            r"7\^d\s*[-−]\s*2\^d",
            r"\|u\|\s*(?:>=|≥|\\ge)\s*7",
            r"gap lemma",
            r"disjoint 2\^d",
            r"i\s*\+\s*\\?\{?0,\s*1\\?\}\^d",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Parseval", "Krein space"],
        "confusable": [12, 21, 11],
        "probe": "2^d-cube hole-counting and parity defect: disjoint 2^d-cube packing I+{0,1}^d, hole set U with |U| = 7^d - 2^d|I|, 1-D line parity gives |U| >= 7^{d-1}, proving alpha(C_7^2)=10 via the Gap Lemma.",
        "family": None,
    },
    20: {
        "patterns": [
            r"\\?ell_inf|ell_infinity|\\?l_infinity",
            r"max x_?0",
            r"shor (?:lifting|lift|sdp)",
            r"optimal[- ]face booleanity",
            r"psd[- ]kernel",
            r"b_0\s*=\s*0",
            r"2\^d[- ]cliques",
            r"x\^t\s*a\s*x",
            r"\\?operatorname\{?th\}?|theta body",
            r"\bth\s*\(\s*c_?7",
            r"degree[- ]2 shor",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Parseval", "RLT-2 clique moments"],
        "confusable": [25, 26, 21],
        "probe": "ell_infinity and degree-2 Shor optimal-face Booleanity: exact LP max x_0 with B_0 = 0 plus 2^d-cliques, CLARABEL SDP on TH(C_7^2), PSD-kernel x^T A x <= sum x_v.",
        "family": "any degree-2 RLT/Shor LP",
    },
    21: {
        "patterns": [
            r"water[- ]fill",
            r"(?:\\?ell|\bl)?[- ]?g[- ]parseval|pure g",
            r"weighted parseval",
            r"w\s*\(\s*\\?chi\s*\)",
            r"4\s*\\?cos\^?2",
            r"b_d\s*=",
            r"var\s*\(\s*g\s*\)",
            r"high[- ]b modes?",
            r"physical positivity",
            r"parseval water",
            r"b_d\s*\\?sim|4\.22\^d",
            r"x\s*(?:>=|≥|\\ge)\s*0",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Krein space", "Bohr-set dichotomy"],
        "confusable": [9, 17, 18],
        "probe": "Pure g-Parseval water-filling: weighted Parseval with w(chi) = prod 4 cos^2(pi chi_j/7), B_d = (7^d / vartheta^{2d}) Var(g), high-b modes blow up and physical positivity x >= 0 is dropped.",
        "family": None,
    },
    22: {
        "patterns": [
            r"s_?3[- ]efficiency",
            r"phase coherence",
            r"phase frustration|phase[- ]weighted",
            r"b_?0[- ]leakage|b0 leakage",
            r"s_?3\s*/\s*s_?\{?3",
            r"cubic booleanity|phi_d\s*\^?\(?3\)?",
            r"h_\{?b.{0,12}\}\s*\*\s*h_\{?b",
            r"s_\{?3,\s*\\?text\{?abs\}?\}?|s_\{?3,?abs\}?",
            r"3[- ]point.{0,25}s_?3",
            r"zero[- ]phase",
            r"s_?\{?3,?\s*\\?text\{?tot\}?",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Parseval", "Krein space"],
        "confusable": [26, 27, 19],
        "probe": "Naive 3-point S_3-efficiency and macroscopic B_0 leakage: phase coherence S_3/S_{3,abs} hits 100 percent, but S_{3,abs} has 10x surplus; zero-phase B_0-leakage decays as (5/7)^d, cubic Booleanity and phase frustration fail.",
        "family": None,
    },
    23: {
        "patterns": [
            r"quasi[- ]norm",
            r"non[- ]convex.{0,25}schatten",
            r"0\s*<\s*p\s*<\s*1",
            r"fitting matri",
            r"weyl'?s inequality",
            r"\\?sum\s*\\?sigma_?j|sum sigma",
            r"k\s*=\s*2.{0,20}block|block fitting",
            r"\\\|a\\\|_\{?s_?p\}?\^?p\s*/\s*k",
            r"schatten[- ]p quasi",
            r"p\s*=\s*0\.[35]",
        ],
        "negatives": ["matrix", "bound", "spectral", "Pinching", "Cone-Bessel", "Haemers rank", "Terwilliger SDP"],
        "confusable": [13, 2, 16],
        "probe": "Non-convex Schatten-p quasi-norm for 0 < p < 1 on fitting matrices: Weyl's inequality sum sigma_j >= 7k, k=2 block fitting matrices, ||A||_{S_p}^p / k, minimum at p = 0.35 and p = 0.50.",
        "family": None,
    },
    24: {
        "patterns": [
            r"cone[- ]bessel",
            r"l_\{?3,?\s*p\}?|\\?mathcal\{?l\}?_\{?3,?\s*p",
            r"peirce[- ]order",
            r"koecher[-– ]vinberg",
            r"split faces?",
            r"scalar.{0,25}3[- ]tensor functor",
            r"strassen",
            r"functor.{0,40}idempot",
            r"conic bessel",
            r"\(h_?2,\s*h_?2,\s*h_?[23]\)",
            r"clique3.{0,20}\(h2",
            r"symmetric self[- ]dual cones?",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Krein space", "UOR frame superoperator"],
        "confusable": [14, 13, 10],
        "probe": "Cone-Bessel on L_{3,p} x L_{3,q} and Strassen F_(1/3,1/3,1/3): complete classification of scalar strong-product 3-tensor functors whose idempotence forces 0-1 scalar functors; Peirce-order requires Koecher-Vinberg symmetric self-dual cones, and conic Bessel needs split faces.",
        "family": "any scalar 3-tensor functor",
    },
    25: {
        "patterns": [
            r"rlt[- ]?2",
            r"degree[- ]2 rlt",
            r"vertex\s*[×x]\s*clique",
            r"clique\s*[×x]\s*clique",
            r"edge\s*=\s*0",
            r"d_?\{?14\}?\^?d",
            r"\\?binom\{?d\s*\+\s*3\}?\{?3\}?",
            r"(?:\\?mathbb\{?q\}?)\s*\(\s*s\s*\)|\bq\s*\(\s*s\s*\)",
            r"moment lp",
            r"shor\s*/\s*psd",
            r"c\s*[×x]\s*c",
            r"infeasible for d\s*=\s*1,?2,?3",
            r"box.{0,25}vertex.{0,25}clique",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Parseval", "UOR frame superoperator"],
        "confusable": [20, 26, 27],
        "probe": "Complete degree-2 RLT-2 with Shor/PSD and edge=0: exact D_14^d averaged binom(d+3,3)-var LP with box, vertex x clique and clique x clique RLT cuts, Q(s) dual; edge=0 is infeasible for d=1,2,3 and moment LP saturates at 1 for d >= 4.",
        "family": "any degree-2 RLT/Shor LP",
    },
    26: {
        "patterns": [
            r"\buor\b",
            r"frame superoperator",
            r"degree[- ]4 frame",
            r"padberg",
            r"triangle cuts?",
            r"subcube[- ]?(?:alpha|α|\\alpha)",
            r"schur product theorem",
            r"g\^?\{?(?:\\circ|circ)\s*2\}?|g\^?\(?2\)?",
            r"sym\^?2|\\?operatorname\{?sym\}?",
            r"svec",
            r"1d[- ]fiber|1d fiber",
            r"2[- ]point (?:triangle|cut|psd)",
            r"fiber\s*[×x]\s*(?:\d+\^?d[- ])?clique",
            r"3[- ]point psd moments?",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Terwilliger SDP", "Parseval", "Bohr-set"],
        "confusable": [25, 27, 20],
        "probe": "UOR degree-4 frame superoperator F_S = sum q_v q_v^T on Sym^2(R^{5^d}), q_v = svec(u_v u_v^T), Padberg triangle cuts, 1D/2D/3D subcube-alpha cuts and 1D-fiber x 2^d-clique RLT; the Schur product theorem makes G^{circ 2} an orthonormal rep.",
        "family": None,
    },
    27: {
        "patterns": [
            r"terwilliger",
            r"lasserre",
            r"(?:\\?vartheta|theta)_?3",
            r"3[- ]point terwilliger",
            r"h_?0[- ]reduced",
            r"schur[- ]weyl blocks?",
            r"423\s+(?:triple\s+)?vars?",
            r"fixed[- ]level (?:lasserre|terwilliger|sdp|hierarchy)",
            r"vertex[- ]transitiv",
            r"\(e\^d\)[- ]?only|e\^d[- ]only",
            r"10\s+schur[- ]weyl blocks?",
            r"\\?overline\{?n\}?\s*\(\s*0\s*\)",
            r"neighborhood\s+n\s*\(\s*0\s*\)",
            r"asymptotic fixed[- ]level",
            r"three[- ]point terwilliger",
        ],
        "negatives": ["matrix", "bound", "spectral", "Haemers rank", "Parseval", "Krein space", "Bohr-set"],
        "confusable": [26, 25, 18],
        "probe": "Fixed-level Terwilliger / Lasserre-k hierarchy: exact full H_0-reduced 3-point Terwilliger SDP vartheta_3(C_n^d), 423 triple vars, 10 Schur-Weyl blocks; (E^d)-only block comparison collapses, and vertex-transitivity gives the asymptotic fixed-level kill via the deleted neighborhood N(0).",
        "family": "any fixed-level Lasserre/Terwilliger SDP",
    },
    28: {
        "patterns": [
            r"catalytic",
            r"signed tropical",
            r"tropical hyperfield",
            r"rank[- ]11",
            r"lee[-– ]yang|real[- ]rooted",
            r"independence polynomial",
            r"\bupb\b|unextendible product basis",
            r"bukh[-– ]cox",
            r"product[- ]state separability|bound[- ]entangled",
            r"i_?\{?10\}?\s*=\s*980",
            r"tropical rank|rk_?\{?\\?mathbb\{?t\}?\}?",
            r"tur[aá]n",
            r"min\s*\|?r\|?\s*=\s*0\.07315",
            r"catalytic haemers",
            r"real[- ]rootedness",
            r"separability",
        ],
        "negatives": ["matrix", "bound", "spectral", "Parseval", "Terwilliger SDP", "Krein space", "Bohr-set"],
        "confusable": [2, 16, 3],
        "probe": "C7^2 rank-11 and catalytic Haemers via Bukh-Cox multiplicativity; UPB separability of I-P_I in (C^5)^{tensor 2} is bound-entangled; signed tropical hyperfield rank on I_4, and the exact independence polynomial Z_{C_7^2}(x) is 100% real-rooted with Lee-Yang zeros and Turan-type lower bounds.",
        "family": "any field/submodular Haemers rank",
    },
}


def main() -> int:
    campaign = _find_campaign_root(HERE)
    repo = _find_repo_root(HERE)
    exclusion = json.loads((campaign / "checks" / "exclusion_buckets.json").read_text(encoding="utf-8"))
    families = exclusion["auto_rejected_families"]
    assert isinstance(families, list) and len(families) == 5

    map_path = repo / MAP_REL
    map_bytes = map_path.read_bytes()
    map_lines = map_bytes.decode("utf-8").splitlines()
    import re

    rows: dict[int, int] = {}
    for lineno, line in enumerate(map_lines, start=1):
        m = re.match(r"^\|\s*\*\*(\d+)\.", line)
        if m:
            rows[int(m.group(1))] = lineno
    assert sorted(rows) == list(range(1, 29)), rows

    buckets = []
    for entry in exclusion["buckets"]:
        bid = entry["id"]
        spec = SPEC[bid]
        fam = spec["family"]
        assert fam is None or fam in families, (bid, fam)
        buckets.append(
            {
                "id": bid,
                "name": entry["name"],
                "auto_rejected_family": fam,
                "signature_patterns": spec["patterns"],
                "negative_controls": spec["negatives"],
                "map_line": rows[bid],
                "closest_confusable_buckets": spec["confusable"],
                "positive_probe": spec["probe"],
                "probe_expected_min_hits": 4,
            }
        )

    coverage = {}
    for fam in families:
        coverage[fam] = [b["id"] for b in buckets if b["auto_rejected_family"] == fam]
    assert all(coverage.values()), coverage

    data = {
        "schema": "bucket-signatures/1.0",
        "owner": "pod6_redteam/p6-w09",
        "campaign": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament",
        "source_map": MAP_REL,
        "source_map_sha256": hashlib.sha256(map_bytes).hexdigest(),
        "exclusion_buckets_source": "checks/exclusion_buckets.json",
        "match_semantics": {
            "regex_engine": "python re",
            "case_insensitive": True,
            "score": "number of distinct signature_patterns in a bucket that match the text with re.search",
            "selection_rule": "bucket with the highest score; tie => residual confusion",
            "positive_probe_rule": "own bucket score >= probe_expected_min_hits and strictly greater than every other bucket score",
            "negative_control_rule": "no signature_pattern of the bucket may match any of its negative_controls",
        },
        "buckets": buckets,
        "auto_rejected_families": families,
        "auto_rejected_family_coverage": coverage,
    }
    out = HERE / "bucket_signatures.json"
    out.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"wrote": str(out), "buckets": len(buckets), "families": len(families)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
