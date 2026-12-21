#!/usr/bin/env python3
"""bucket_wash.py -- text-normalisation and "bucket-washing" detector for the
144-agent Theta(C7) tournament.

What this module does
---------------------
It reads a candidate manifest (plus optional README/evaluate.py text), normalises
the text (Unicode math/Greek expansion, LaTeX command cleanup, camelCase split,
lower-casing, punctuation stripping, plural stemming, identifier digit splitting),
expands a hand-curated synonym map into canonical concept tokens, and scores the
text against the 28 obstruction buckets and the 5 auto-rejected closed families.

It reports four adversarial failure modes:

  (a) BUCKET_WASHING_SUSPECTED
        every declared closest_bucket has weak textual support while at least one
        *undeclared* bucket has strong textual support (by a margin);
  (b) INVALID_DECLARED_BUCKETS / DUPLICATE_DECLARED_BUCKETS
        closest_buckets contains non-integers, booleans, out-of-range IDs,
        is empty/missing, or repeats a bucket;
  (c) BOILERPLATE
        why_not_any_closed_bucket is empty, too short, merely restates the claim,
        or is generic boilerplate without concrete mechanism terms;
  (d) DIRECT_CLOSED_FAMILY_INSTANTIATION
        evaluate.py directly instantiates one of the five auto-rejected families
        (or scores strongly on a closed bucket) as the mechanism it actually runs.

This is a deterministic *heuristic screening aid*, not a proof.  A clean verdict
is necessary for an auditable candidate, never sufficient for correctness.

CLI
---
  python3 -B -W error bucket_wash.py --manifest <manifest.json> \
      [--readme README.md] [--evaluate evaluate.py] [--json-out out.json]

When --readme / --evaluate are omitted, README.md and the manifest's "script"
file are auto-read from the manifest directory if they exist.  The module never
executes a candidate evaluator; it only reads its source text.  Exit status is 0
on a completed analysis unless --strict-exit is passed and an adverse flag fired.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import unicodedata
from pathlib import Path

# ---------------------------------------------------------------------------
# 1. Bucket / family / synonym specifications (sourced from the master map and
#    checks/exclusion_buckets.json; embedded so the module is self-contained).
# ---------------------------------------------------------------------------

BUCKET_SPECS = [
    {
        "id": 1,
        "name": "Volume / Nonnegative Packing",
        "description": (
            "Convex-body packing, Brascamp-Lieb, fractional clique cover, nonnegative "
            "weights; integrates to fractional chromatic number n/2, no signed cancellation."
        ),
        "keywords": [
            ("volume", 2.0), ("nonnegative packing", 3.0), ("packing", 1.5),
            ("convex body", 2.5), ("brascamp lieb", 3.0),
            ("fractional clique cover", 3.0), ("clique cover", 2.0),
            ("fractional chromatic", 2.5), ("fractional clique", 2.0),
            ("theta bar", 1.5), ("nonnegative weight", 2.0), ("nonnegative", 1.0),
        ],
    },
    {
        "id": 2,
        "name": "GL-Invariant / Rank / Haemers / CVZ",
        "description": (
            "GL-invariant rank method, fractional Haemers rank over all characteristics, "
            "clique-fitting CVZ, P_3 fitting 3-tensor, nullcone; collapses to n/2 = 3.5."
        ),
        "keywords": [
            ("haemers", 2.5), ("haemers rank", 2.5), ("fractional haemers", 3.0),
            ("rank method", 2.5), ("gl invariant", 2.5), ("cvz", 2.5),
            ("clique fitting", 2.5), ("clique fit", 2.0), ("nullcone", 2.0),
            ("p3 fitting", 2.0), ("minrank", 2.0), ("rank", 0.8),
            ("block rank", 1.5), ("slice rank", 1.0),
        ],
    },
    {
        "id": 3,
        "name": "Hilbert-Space / PSD / Orthogonal Rep",
        "description": (
            "Lovasz theta, Hilbert-space PSD orthogonal or orthonormal representations, "
            "Riesz-Thorin, Bombieri norm, Renyi theta continuum; every contractive l2 "
            "projection is Hermitian."
        ),
        "keywords": [
            ("lovasz theta", 3.0), ("lovasz", 2.5), ("vartheta", 2.5),
            ("hilbert", 2.5), ("hilbert space", 2.5), ("psd", 0.8),
            ("psd relaxation", 2.0), ("psd matrix", 1.2),
            ("orthogonal representation", 3.0),
            ("orthonormal representation", 3.0), ("theta function", 2.0),
            ("riesz thorin", 2.5), ("bombieri", 2.5), ("renyi", 1.5),
            ("bessel", 1.2), ("quantum functional", 1.5), ("semidefinite", 1.0),
            ("l2", 0.8), ("ell2", 0.8), ("l2 norm", 2.0),
            ("contractive projection", 2.0),
        ],
    },
    {
        "id": 4,
        "name": "Banach-Space / Operator-Norm Extensions",
        "description": (
            "Contractive projections on l_p with p not 2, oblique projections, asymmetric "
            "operator norm on Haemers matrices; Ando theorem forces disjoint blocks."
        ),
        "keywords": [
            ("banach", 2.5), ("operator norm", 2.5),
            ("contractive projection", 3.0), ("ando theorem", 2.5), ("ando", 2.0),
            ("ell p", 1.5), ("l p", 1.0), ("oblique projection", 3.0),
            ("asymmetric norm", 2.0), ("p to q", 1.5),
        ],
    },
    {
        "id": 5,
        "name": "Krein-Space alpha = 0 Relaxation",
        "description": (
            "Krein-space theta with indefinite damping |v^dagger J v|^gamma; the "
            "indefinite null-cone blow-up destroys packing above signature (2,2)."
        ),
        "keywords": [
            ("krein", 3.0), ("krein space", 3.0), ("indefinite", 2.0),
            ("null cone", 2.5), ("damping", 1.5), ("signature", 2.0),
            ("gamma damping", 2.0),
        ],
    },
    {
        "id": 6,
        "name": "Higher-Degree Polynomial & Tensor Cones",
        "description": (
            "Raw cubic Garding cone COPOS_3, degree-3 SOS and degree-4 pure SOS cones, "
            "Lorentzian or hyperbolic cubics; diagonal positivity versus slot misalignment."
        ),
        "keywords": [
            ("higher degree polynomial", 2.5), ("polynomial cone", 2.5),
            ("garding", 3.0), ("garding cone", 3.0), ("lorentzian", 2.5),
            ("hyperbolic cubic", 3.0), ("copositive", 2.5),
            ("degree 3 sos", 3.0), ("degree 4 sos", 3.0), ("sos cone", 2.5),
            ("tensor cone", 2.0), ("cubic cone", 2.0), ("pure sos", 2.0),
        ],
    },
    {
        "id": 7,
        "name": "Entropic / Chain-Rule / Non-Shannon",
        "description": (
            "Classical channels, chain-rule entropy, non-Shannon inequalities, "
            "Zhang-Yeung, Ingleton, polymatroid, fractional edge cover; rate collapses to 3.5."
        ),
        "keywords": [
            ("entropic", 3.0), ("entropy", 2.5), ("chain rule", 3.0),
            ("non shannon", 3.0), ("shannon", 2.0), ("ingleton", 3.0),
            ("zhang yeung", 3.0), ("entropy inequality", 2.5),
            ("information inequality", 2.5), ("polymatroid", 1.5),
            ("channel capacity", 3.0), ("auxiliary variable", 2.0),
        ],
    },
    {
        "id": 8,
        "name": "Characteristic-p P_3 Slice Rank",
        "description": (
            "Characteristic-p P_3 slice rank, circulant fitting 3-tensors over F_2 and F_3, "
            "Sawin-Tao, flattening rank; diagonal columns form a Haemers matrix."
        ),
        "keywords": [
            ("slice rank", 3.0), ("p3 slice rank", 3.0), ("characteristic p", 2.5),
            ("circulant", 1.5), ("sawin tao", 2.5), ("flattening rank", 2.5),
            ("finite field", 1.5), ("f2", 1.5), ("f3", 1.5),
            ("p3 tensor", 2.0), ("nullcone support", 1.5),
        ],
    },
    {
        "id": 9,
        "name": "Fourier Hypercontractivity & Motzkin-Straus N(e)^{tensor d} Saddle",
        "description": (
            "Fourier hypercontractivity on Z7^d, Motzkin-Straus matrix N(e)=I+eA, "
            "macroscopic saddle, Parseval and eigenvalue magnitude bounds."
        ),
        "keywords": [
            ("fourier", 2.5), ("hypercontractivity", 3.0),
            ("motzkin straus", 3.0), ("saddle", 2.0), ("z7 d", 1.0),
            ("parseval", 1.5), ("eigenvalue magnitude", 2.0),
            ("spectral radius", 1.5),
        ],
    },
    {
        "id": 10,
        "name": "Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm",
        "description": (
            "Schrijver theta prime, Szegedy theta plus, DNN and PPT matrix cones, "
            "Clifford algebra, projective norm, Delsarte Cohn-Elkies LP."
        ),
        "keywords": [
            ("non self dual", 3.0), ("matrix cone", 2.5), ("projective norm", 3.0),
            ("schrijver", 2.5), ("szegedy", 2.5), ("dnn", 2.0), ("ppt", 2.0),
            ("clifford", 2.5), ("delsarte", 2.5), ("cohn elkies", 2.5),
            ("theta prime", 2.0), ("theta plus", 2.0),
        ],
    },
    {
        "id": 11,
        "name": "Croot-Lev-Pach / Tao Polynomial Slice-Rank on F_7^d",
        "description": (
            "Croot-Lev-Pach Tao polynomial method and slice rank over F_7^d, minimum "
            "total degree fitting, degree threshold."
        ),
        "keywords": [
            ("croot lev pach", 3.0), ("croot", 2.5), ("lev pach", 2.5),
            ("tao polynomial", 2.5), ("polynomial slice rank", 3.0),
            ("polynomial method", 2.5), ("minimum degree", 2.0),
            ("degree fitting", 2.5), ("f7 d", 1.5),
        ],
    },
    {
        "id": 12,
        "name": "Low-Order (U^2) Cauchy-Schwarz Additive Energy",
        "description": (
            "Low-order Cauchy-Schwarz additive energy E_add, Gowers U^3, L^4 Fourier "
            "bound on C7^d; the baseline (3/7)^d is vacuous."
        ),
        "keywords": [
            ("additive energy", 3.0), ("cauchy schwarz", 2.5), ("u3", 2.5),
            ("gowers", 2.5), ("low order", 1.5), ("l4", 1.2),
            ("l4 cauchy", 2.0), ("e add", 2.0), ("additive", 1.5),
        ],
    },
    {
        "id": 13,
        "name": "Schatten-p Pinching & l_p-Bessel (p < 2)",
        "description": (
            "Schatten-p pinching for p at least 1 and l_p Bessel for p below 2; "
            "operator Jensen collapse, ell_p Bessel fails the gates."
        ),
        "keywords": [
            ("schatten", 3.0), ("schatten p", 3.0), ("pinching", 2.5),
            ("bessel", 2.5), ("ell p bessel", 3.0), ("lp bessel", 3.0),
            ("ell1 5", 1.5), ("p below 2", 2.0), ("operator jensen", 2.5),
            ("quasi norm", 1.5),
        ],
    },
    {
        "id": 14,
        "name": "Clique 3-Tensor Functor T_G^(3)(c)",
        "description": (
            "Clique 3-tensor functor T_G^(3)(c) with strong-product tensor powers, "
            "flattening rank, D7-symmetric quantum functional, Strassen."
        ),
        "keywords": [
            ("clique 3 tensor", 3.0), ("clique 3tensor", 3.0), ("t g 3", 2.5),
            ("tensor functor", 2.5), ("3 tensor functor", 3.0),
            ("3 tensor", 1.5), ("strassen", 2.5),
            ("quantum functional", 2.0), ("tensor power", 1.5),
        ],
    },
    {
        "id": 15,
        "name": "Asymmetric l_p -> l_q (p > q) & Biorthogonal Lovasz",
        "description": (
            "Asymmetric l_p to l_q operator norm for p greater than q, biorthogonal "
            "handles for Lovasz theta, numerical radius; minimises at identity."
        ),
        "keywords": [
            ("asymmetric", 2.5), ("l p to l q", 3.0), ("p greater than q", 2.5),
            ("biorthogonal", 3.0), ("numerical radius", 2.5),
            ("oblique", 1.5), ("handle", 1.5),
        ],
    },
    {
        "id": 16,
        "name": "Fractional / Non-Commutative Haemers H_f^F",
        "description": (
            "Fractional Haemers rank, k-block fitting matrices, submodular polymatroid "
            "dimension over fields, division rings, von Neumann factors; locked at 3.5."
        ),
        "keywords": [
            ("fractional haemers", 3.0), ("non commutative haemers", 3.0),
            ("submodular", 2.5), ("submodular rank", 3.0),
            ("polymatroid dimension", 2.5), ("von neumann", 2.5),
            ("division ring", 2.5), ("skew field", 2.5), ("k block", 1.5),
            ("block haemers", 2.0), ("h f", 2.0),
        ],
    },
    {
        "id": 17,
        "name": "Single-Kernel L^{2q} Holder & Codim-1 Bohr vartheta_bias",
        "description": (
            "Single-kernel L^{2q} Holder bound, codimension-1 single-hyperplane Bohr "
            "bias, induced H(chi,S), heavy-mode restriction loses only a constant."
        ),
        "keywords": [
            ("single kernel", 3.0), ("l2q", 2.5), ("holder", 2.0),
            ("bohr bias", 2.5), ("codim 1", 3.0), ("codimension 1", 3.0),
            ("single hyperplane", 2.5), ("single mode", 2.0),
            ("v theta bias", 2.0),
        ],
    },
    {
        "id": 18,
        "name": "Multi-Mode Bohr-Set Dichotomy",
        "description": (
            "Full-rank multi-mode Bohr heavy-mode analysis, Bohr set, r=2 bias SDP, "
            "Fourier flattening, record codes, flat-spectrum inverse theorem."
        ),
        "keywords": [
            ("multi mode", 3.0), ("multi mode bohr", 3.0), ("bohr set", 2.5),
            ("bohr", 2.0), ("heavy mode", 2.5), ("heavy modes", 2.5),
            ("full rank", 1.5), ("fourier flattening", 2.5),
            ("record code", 2.0), ("inverse theorem", 1.5),
        ],
    },
    {
        "id": 19,
        "name": "2^d-Cube Hole-Counting / Parity Defect",
        "description": (
            "Disjoint 2^d cube packing, hole set, hole counting, parity defect, line "
            "parity; asymptotically dead because the covered fraction decays."
        ),
        "keywords": [
            ("cube hole", 3.0), ("hole counting", 3.0), ("parity defect", 3.0),
            ("2 d cube", 2.5), ("cube packing", 2.5), ("hole set", 2.0),
            ("line parity", 2.5), ("disjoint cube", 2.0),
        ],
    },
    {
        "id": 20,
        "name": "l_infinity & Degree-2 / Shor Optimal-Face Booleanity",
        "description": (
            "l_infinity max x0 LP, degree-2 Shor lifting, PSD kernel, optimal-face "
            "booleanity Phi_d, independent-set edge zeros."
        ),
        "keywords": [
            ("l infinity", 2.5), ("linfinity", 2.5), ("max x0", 2.5),
            ("shor", 2.5), ("degree 2 shor", 3.0), ("shor sdp", 2.5),
            ("shor lifting", 2.5), ("optimal face", 2.5), ("booleanity", 2.5),
            ("psd kernel", 2.0), ("degree 2", 1.0),
        ],
    },
    {
        "id": 21,
        "name": "Pure g-Parseval Water-Filling",
        "description": (
            "Pure g-Parseval weighted water-filling with variance B_d and mode weights; "
            "blows up for d at least 2."
        ),
        "keywords": [
            ("water filling", 3.0), ("waterfilling", 3.0), ("g parseval", 3.0),
            ("parseval water", 3.0), ("weighted parseval", 2.5),
            ("variance bound", 2.0), ("mode weight", 1.5),
        ],
    },
    {
        "id": 22,
        "name": "Naive 3-Point S_3-Efficiency & Macroscopic B_0 Leakage",
        "description": (
            "Naive three-point S_3 efficiency, phase coherence, phase frustration, "
            "macroscopic B_0 leakage, cubic booleanity."
        ),
        "keywords": [
            ("3 point efficiency", 3.0), ("s3 efficiency", 3.0),
            ("phase coherence", 2.5), ("phase frustration", 2.5),
            ("b0 leakage", 2.5), ("cubic booleanity", 2.5),
            ("3 point", 1.0), ("three point", 1.0),
        ],
    },
    {
        "id": 23,
        "name": "Non-Convex Schatten-p Quasi-Norm (0 < p < 1) on Fitting Matrices",
        "description": (
            "Non-convex Schatten-p quasi-norm for 0 < p < 1 on fitting matrices, "
            "Weyl inequality, singular values; locked at 3.5."
        ),
        "keywords": [
            ("schatten p quasi", 3.0), ("quasi norm", 2.5), ("quasinorm", 2.5),
            ("fitting matrix", 2.5), ("fitting matrices", 2.5), ("weyl", 2.0),
            ("singular value", 1.5), ("non convex schatten", 3.0),
        ],
    },
    {
        "id": 24,
        "name": "Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors",
        "description": (
            "Biorthogonal cone Bessel on L_{3,p}, Peirce order, Koecher-Vinberg, "
            "scalar strong-product 3-tensor functors classified under Strassen."
        ),
        "keywords": [
            ("cone bessel", 3.0), ("non self dual cone", 3.0),
            ("scalar 3 tensor", 2.5), ("strong product 3 tensor", 2.5),
            ("3 tensor functor", 2.5), ("tensor functor", 2.0), ("peirce", 2.5),
            ("koecher vinberg", 2.5), ("conic bessel", 2.5),
        ],
    },
    {
        "id": 25,
        "name": "Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero",
        "description": (
            "Complete degree-2 RLT-2 plus Shor PSD moment LP with clique constraints "
            "and edge zero, D14 symmetry averaging; saturates at d at least 4."
        ),
        "keywords": [
            ("rlt", 2.5), ("rlt 2", 3.0), ("degree 2 rlt", 3.0),
            ("shor psd", 2.5), ("edge zero", 2.5), ("edge 0", 2.0),
            ("moment lp", 2.5), ("moment matrix", 2.0),
            ("degree 2 moment", 2.5), ("clique clique", 1.5),
            ("rlt constraint", 2.0), ("degree 2", 1.0),
        ],
    },
    {
        "id": 26,
        "name": "UOR Degree-4 Frame Superoperator & 2-Point Triangle/Subcube-alpha Cuts",
        "description": (
            "Degree-4 frame superoperator F_S on Sym2, UOR, Padberg triangle cuts, "
            "subcube alpha cuts, Schur product theorem; needs three-point moments."
        ),
        "keywords": [
            ("frame superoperator", 3.0), ("uor", 2.5),
            ("degree 4 frame", 3.0), ("padberg", 2.5), ("triangle cut", 2.5),
            ("subcube", 2.5), ("schur product", 2.0), ("frame operator", 2.0),
        ],
    },
    {
        "id": 27,
        "name": "Fixed-Level Terwilliger / Lasserre-k Hierarchy",
        "description": (
            "Fixed-level Terwilliger and Lasserre-k SOS hierarchy, three-point "
            "Terwilliger SDP, block reduction, conditioning on O(1) vertices; ratio tends to 1."
        ),
        "keywords": [
            ("terwilliger", 3.0), ("terwilliger sdp", 3.0), ("lasserre", 2.5),
            ("lasserre k", 3.0), ("lasserre 2", 3.0), ("fixed level", 2.5),
            ("fixed level hierarchy", 3.0), ("sum of squares hierarchy", 2.5),
            ("sos hierarchy", 2.5), ("3 point sdp", 2.5),
            ("three point sdp", 2.5), ("hierarchy", 1.0), ("theta 3", 2.5),
        ],
    },
    {
        "id": 28,
        "name": "C7^2 Rank-11 / Catalytic Haemers, UPB Separability, Signed Tropical Hyperfield, & Lee-Yang Zeros",
        "description": (
            "Rank-11 minrank, catalytic Haemers, unextendible product basis separability, "
            "signed tropical hyperfield rank, Lee-Yang real-rooted independence polynomial."
        ),
        "keywords": [
            ("rank 11", 2.5), ("catalytic haemers", 3.0), ("catalytic", 2.0),
            ("upb", 2.5), ("unextendible product basis", 3.0),
            ("separability", 2.0), ("tropical hyperfield", 3.0),
            ("signed tropical", 2.5), ("lee yang", 2.5), ("real rooted", 2.5),
            ("independence polynomial", 2.0), ("minrank", 1.5),
        ],
    },
]

# Five auto-rejected closed families, exactly as listed in checks/exclusion_buckets.json.
FAMILY_SPECS = [
    {
        "id": "fixed_level_lasserre_terwilliger_sdp",
        "name": "any fixed-level Lasserre/Terwilliger SDP",
        "keywords": [
            ("lasserre", 2.5), ("terwilliger", 2.5), ("fixed level", 2.5),
            ("sum of squares hierarchy", 2.5), ("sos hierarchy", 2.5),
            ("lasserre k", 3.0), ("terwilliger sdp", 3.0), ("sdp", 1.5),
            ("semidefinite", 1.5), ("hierarchy", 1.0), ("moment matrix", 1.5),
            ("3 point sdp", 2.0), ("theta 3", 2.0),
        ],
    },
    {
        "id": "l2_hilbert_norm_psd_relaxation",
        "name": "any l2/Hilbert norm or Hilbert-space PSD relaxation",
        "keywords": [
            ("l2", 2.0), ("ell2", 2.0), ("hilbert", 2.5),
            ("hilbert space", 2.5), ("psd", 1.0), ("psd relaxation", 2.0),
            ("bessel", 2.0), ("lovasz theta", 2.5), ("vartheta", 2.0),
            ("orthogonal representation", 2.5),
            ("orthonormal representation", 2.5),
            ("contractive projection", 2.0), ("semidefinite", 1.0),
        ],
    },
    {
        "id": "field_submodular_fractional_haemers_rank",
        "name": "any field / submodular / fractional Haemers rank",
        "keywords": [
            ("haemers", 2.5), ("fractional haemers", 3.0),
            ("submodular rank", 3.0), ("polymatroid rank", 2.5),
            ("minrank", 2.0), ("rank method", 2.0), ("finite field", 1.5),
            ("characteristic p", 1.5), ("submodular", 1.5),
            ("skew field", 2.0), ("division ring", 2.0),
        ],
    },
    {
        "id": "degree2_rlt_shor_lp",
        "name": "any degree-2 RLT / Shor LP or SDP",
        "keywords": [
            ("rlt", 2.5), ("rlt 2", 3.0), ("degree 2 rlt", 3.0),
            ("shor", 2.5), ("shor sdp", 2.5), ("degree 2 shor", 3.0),
            ("shor lifting", 2.0), ("degree 2 moment", 2.5),
            ("moment lp", 2.0), ("degree 2", 1.5),
        ],
    },
    {
        "id": "scalar_3tensor_functor",
        "name": "any scalar 3-tensor functor",
        "keywords": [
            ("3 tensor functor", 3.0), ("tensor functor", 2.5),
            ("scalar 3 tensor", 2.5), ("strong product 3 tensor", 2.0),
            ("clique 3 tensor", 2.5), ("slice rank", 2.0),
            ("strassen", 2.0), ("3 tensor", 1.5),
        ],
    },
]

# Canonical synonym map.  Each concept maps a set of surface phrases to one
# canonical token and lists the buckets that the concept is diagnostic for.
CONCEPTS = {
    "lovasz_theta_hilbert_psd": {
        "aliases": [
            "lovasz theta", "lovasz", "vartheta", "theta function",
            "orthogonal representation", "orthonormal representation",
            "hilbert space", "hilbert", "psd kernel", "l2 norm", "ell2 norm",
            "bessel representation",
        ],
        "buckets": [3],
    },
    "lasserre_terwilliger_sos": {
        "aliases": [
            "lasserre", "terwilliger", "sum of squares hierarchy", "sos hierarchy",
            "fixed level hierarchy", "theta 3", "terwilliger sdp", "lasserre k",
            "lasserre 2",
        ],
        "buckets": [27],
    },
    "haemers_rank": {
        "aliases": [
            "haemers", "haemers rank", "fractional haemers", "minrank", "min rank",
            "submodular rank", "polymatroid rank",
        ],
        "buckets": [2, 16],
    },
    "rlt_shor_degree2": {
        "aliases": [
            "shor", "shor sdp", "rlt", "rlt 2", "degree 2 moment",
            "degree 2 rlt", "degree 2 shor", "shor lifting",
            "degree 2 relaxation",
        ],
        "buckets": [20, 25],
    },
    "tensor_functor_slice_rank": {
        "aliases": [
            "3 tensor functor", "tensor functor", "slice rank",
            "slice rank functor", "clique 3 tensor", "strassen",
        ],
        "buckets": [8, 11, 14, 24],
    },
    "slice_rank_polynomial": {
        "aliases": [
            "slice rank", "polynomial slice rank", "p3 slice rank",
            "croot lev pach", "croot", "lev pach", "polynomial method",
        ],
        "buckets": [8, 11],
    },
    "schatten_quasi_norm": {
        "aliases": [
            "schatten", "schatten p", "quasi norm", "quasinorm", "pinching",
            "bessel", "weyl inequality",
        ],
        "buckets": [13, 23],
    },
    "bohr_heavy_mode": {
        "aliases": [
            "bohr", "bohr set", "bohr bias", "heavy mode", "heavy modes",
            "heavy spectrum", "full rank bohr",
        ],
        "buckets": [17, 18],
    },
    "additive_energy_u3_cauchy": {
        "aliases": [
            "additive energy", "u3", "gowers", "cauchy schwarz", "e add",
        ],
        "buckets": [12],
    },
    "entropy_chain_rule": {
        "aliases": [
            "entropy", "entropic", "chain rule", "non shannon", "ingleton",
            "shannon", "polymatroid", "zhang yeung",
        ],
        "buckets": [7],
    },
    "fourier_parseval": {
        "aliases": [
            "fourier", "hypercontractivity", "parseval", "motzkin straus",
            "water filling",
        ],
        "buckets": [9, 21],
    },
    "cube_hole_counting": {
        "aliases": [
            "hole counting", "parity defect", "cube packing", "cube hole",
            "hole set",
        ],
        "buckets": [19],
    },
    "matrix_cone_schrijver": {
        "aliases": [
            "non self dual", "matrix cone", "schrijver", "szegedy",
            "projective norm", "delsarte", "cohn elkies", "clifford",
        ],
        "buckets": [10],
    },
    "krein_indefinite": {
        "aliases": ["krein", "krein space", "indefinite", "null cone"],
        "buckets": [5],
    },
    "polynomial_sos_cone": {
        "aliases": [
            "garding", "lorentzian", "hyperbolic cubic", "copositive",
            "degree 3 sos", "degree 4 sos", "sos cone", "pure sos",
        ],
        "buckets": [6],
    },
    "banach_operator_norm": {
        "aliases": [
            "banach", "operator norm", "contractive projection", "ando theorem",
            "asymmetric operator norm", "oblique projection",
        ],
        "buckets": [4, 15],
    },
    "volume_nonnegative": {
        "aliases": [
            "brascamp lieb", "convex body", "fractional clique cover",
            "fractional chromatic", "nonnegative packing", "volume bound",
        ],
        "buckets": [1],
    },
    "frame_superoperator": {
        "aliases": [
            "frame superoperator", "uor", "padberg", "subcube alpha",
            "triangle cut", "schur product",
        ],
        "buckets": [26],
    },
    "phase_leakage": {
        "aliases": [
            "phase coherence", "phase frustration", "s3 efficiency",
            "b0 leakage", "3 point efficiency",
        ],
        "buckets": [22],
    },
    "cone_bessel_peirce": {
        "aliases": [
            "cone bessel", "non self dual cone", "peirce", "koecher vinberg",
            "strong product 3 tensor", "conic bessel",
        ],
        "buckets": [24],
    },
    "catalytic_tropical": {
        "aliases": [
            "catalytic haemers", "rank 11", "upb", "unextendible product basis",
            "tropical hyperfield", "signed tropical", "lee yang", "real rooted",
            "independence polynomial", "separability",
        ],
        "buckets": [28],
    },
}

DEFAULT_THRESHOLDS = {
    "strong_min": 0.50,
    "weak_max": 0.30,
    "washing_gap_min": 0.25,
    "why_not_min_specific_terms": 3,
    "why_not_generic_ratio_max": 0.65,
    "why_not_claim_containment_max": 0.80,
    "why_not_min_content_tokens": 4,
}

# ---------------------------------------------------------------------------
# 2. Text normalisation
# ---------------------------------------------------------------------------

_GREEK = {
    "α": " alpha ", "β": " beta ", "γ": " gamma ", "δ": " delta ",
    "ε": " epsilon ", "ϵ": " epsilon ", "ζ": " zeta ", "η": " eta ",
    "θ": " theta ", "ϑ": " vartheta ", "ι": " iota ", "κ": " kappa ",
    "λ": " lambda ", "μ": " mu ", "ν": " nu ", "ξ": " xi ",
    "ο": " omicron ", "π": " pi ", "ρ": " rho ", "σ": " sigma ",
    "ς": " sigma ", "τ": " tau ", "υ": " upsilon ", "φ": " phi ",
    "ϕ": " phi ", "χ": " chi ", "ψ": " psi ", "ω": " omega ",
    "ℓ": " l ", "ℒ": " l ", "𝔽": " f ", "ℝ": " r ", "ℂ": " c ",
    "ℤ": " z ", "ℕ": " n ", "ℚ": " q ", "∞": " infinity ",
    "≤": " <= ", "≥": " >= ", "≠": " != ", "→": " to ", "↦": " to ",
    "⊗": " tensor ", "⊠": " boxtimes ", "×": " x ", "·": " ",
    "⋅": " ", "†": " dagger ", "∗": " star ", "∑": " sum ",
    "∏": " prod ", "√": " sqrt ", "∂": " d ", "∫": " integral ",
    "⊆": " subset ", "∈": " in ", "∩": " cap ", "∪": " cup ",
    "∅": " empty ", "≈": " approx ", "∼": " tilde ", "≅": " cong ",
    "⊕": " oplus ", "⊥": " perp ", "⟨": " ", "⟩": " ", "‖": " norm ",
    "±": " pm ", "−": " ", "–": " ", "—": " ", "\u00a0": " ",
}

# Word-level cleanups after LaTeX backslashes/punctuation have become spaces.
_WORD_ALIASES = {
    "mathbb": "", "mathcal": "", "mathrm": "", "operatorname": "", "text": "",
    "mathbf": "", "mathsf": "", "mathtt": "", "left": "", "right": "",
    "quad": "", "qquad": "", "displaystyle": "", "textstyle": "",
    "frac": "", "tfrac": "", "dfrac": "", "big": "", "bigg": "", "bigl": "",
    "bigr": "", "Big": "", "Bigl": "", "Bigr": "", "cdot": "", "ldots": "",
    "dots": "", "cdots": "", "boxtimes": "", "le": "", "leq": "", "ge": "",
    "geq": "", "ne": "", "neq": "", "approx": "", "sim": "", "cong": "",
    "infty": "infinity", "ell": "l", "otimes": "tensor", "times": "x",
    "dagger": "dagger", "star": "star", "ast": "star", "partial": "d",
    "int": "integral", "subset": "subset", "subseteq": "subset", "in": "in",
    "cap": "cap", "cup": "cup", "emptyset": "empty", "oplus": "oplus",
    "perp": "perp", "pm": "pm", "to": "to", "mapsto": "to", "sum": "sum",
    "prod": "prod", "sqrt": "sqrt", "bar": "", "hat": "", "tilde": "",
    "lvert": "", "rvert": "", "mid": "", "colon": "", "mathsf": "",
}
_WORD_ALIASES = {k.lower(): v for k, v in _WORD_ALIASES.items()}

# Tokens that must stay intact (C_7 -> c7, F_7 -> f7, L_2 -> l2, B_0 -> b0 ...).
_PROTECTED_TOKEN = re.compile(r"^[cfdhzlpsuwxb]\d+q?$")


def _expand_token(tok: str) -> list[str]:
    """Split identifier-like tokens such as lasserre2 -> [lasserre2, lasserre, 2]."""
    out = [tok]
    if (
        len(tok) > 2
        and any(ch.isdigit() for ch in tok)
        and any(ch.isalpha() for ch in tok)
        and not _PROTECTED_TOKEN.match(tok)
    ):
        parts = re.findall(r"[a-z]+|\d+", tok)
        if len(parts) > 1:
            out.extend(parts)
    return out


def normalize_text(text: object) -> str:
    """Lower-case, expand Unicode/LaTeX math, strip punctuation, merge C_7 -> c7."""
    if not isinstance(text, str):
        return ""
    # NFKD splits accented Latin letters (Lovasz) and math alphanumerics into
    # base characters; combining marks are removed so "Lovasz" matches "lovasz".
    s = unicodedata.normalize("NFKD", text)
    s = "".join(ch for ch in s if not unicodedata.combining(ch))
    # camelCase / acronym boundaries before lower-casing
    s = re.sub(r"(?<=[a-z0-9])(?=[A-Z])", " ", s)
    s = re.sub(r"(?<=[A-Z])(?=[A-Z][a-z])", " ", s)
    s = s.lower()
    # Character-level math/Greek expansion.
    s = "".join(_GREEK.get(ch, ch) for ch in s)
    # Backslash commands become bare words; punctuation removal handles braces.
    s = s.replace("\\", " ")
    # Plain-language ell / infty before punctuation stripping.
    s = re.sub(r"\bell(?=[0-9])", "l", s)
    s = re.sub(r"\bell\b", "l", s)
    s = re.sub(r"\binfty\b", "infinity", s)
    # Strip punctuation to spaces.
    s = re.sub(r"[^a-z0-9]+", " ", s)
    # Re-attach a single-letter math label to its subscript/superscript digit:
    # "c 7" -> "c7", "f 7 d" -> "f7 d", "l 2q" -> "l2q", "b 0" -> "b0", "x 0" -> "x0".
    s = re.sub(r"\b([bcdfhlpsuwx])\s+([0-9][a-z0-9]*)\b", r"\1\2", s)
    # H_f -> hf.
    s = re.sub(r"\bh\s+f\b", "hf", s)
    return re.sub(r"\s+", " ", s).strip()


def stem(token: str) -> str:
    """Light plural/pinching stemmer (deterministic, symmetric on queries)."""
    if len(token) <= 3:
        return token
    if token.endswith("ies") and len(token) > 4:
        return token[:-3] + "y"
    if token.endswith(("ses", "xes", "zes", "ches", "shes")):
        return token[:-2]
    if token.endswith("s") and not token.endswith(("ss", "us", "is", "as", "os")):
        return token[:-1]
    return token


def tokenize(text: object) -> list[str]:
    """Normalise, split identifiers, apply word aliases, drop empties, stem."""
    s = normalize_text(text)
    out: list[str] = []
    for raw in s.split():
        for part in _expand_token(raw):
            mapped = _WORD_ALIASES.get(part, part)
            if not mapped:
                continue
            if mapped in _WORD_ALIASES and _WORD_ALIASES[mapped] == "":
                continue
            out.append(stem(mapped))
    return out


def _phrase_tokens(phrase: str) -> list[str]:
    return tuple(tokenize(phrase))


def _contains_subseq(tokens: list[str], phrase: tuple[str, ...]) -> bool:
    n = len(phrase)
    if n == 0 or n > len(tokens):
        return False
    first = phrase[0]
    for i, tok in enumerate(tokens):
        if tok == first and tuple(tokens[i:i + n]) == phrase:
            return True
    return False


# Stopwords for description-overlap and why_not content filtering.
_DESC_STOPWORDS_RAW = {
    "a", "an", "the", "and", "or", "to", "in", "on", "for", "with", "by", "is",
    "are", "was", "were", "be", "been", "being", "as", "at", "from", "that",
    "this", "these", "those", "it", "its", "we", "i", "you", "they", "them",
    "their", "our", "my", "your", "has", "have", "had", "do", "does", "did",
    "can", "could", "will", "would", "shall", "should", "may", "might", "must",
    "not", "no", "but", "if", "then", "than", "so", "such", "into", "onto",
    "over", "under", "about", "above", "below", "between", "among", "through",
    "during", "before", "after", "while", "when", "where", "which", "who",
    "whom", "whose", "what", "why", "how", "also", "very", "more", "most",
    "less", "least", "only", "just", "even", "still", "yet", "ever", "never",
    "always", "often", "sometimes", "here", "there", "now", "too", "both",
    "each", "either", "neither", "every", "any", "all", "some", "none",
    "other", "another", "same", "own", "self", "up", "down", "out", "off",
    "again", "once", "further", "via", "per", "vs", "versus", "etc",
    "0", "1", "2", "3", "4", "5", "6", "7", "8", "9",
    "gives", "give", "uses", "use", "one", "two", "three", "four", "five",
    "six", "seven", "eight", "nine", "ten", "new", "least", "below", "above",
}
DESC_STOPWORDS = {stem(w) for w in _DESC_STOPWORDS_RAW}


# ---------------------------------------------------------------------------
# 3. Compile specs into fast lookup structures
# ---------------------------------------------------------------------------

def _compile_specs():
    buckets = {}
    for spec in BUCKET_SPECS:
        kw = []
        for phrase, weight in spec["keywords"]:
            pt = _phrase_tokens(phrase)
            if pt:
                kw.append({"phrase": phrase, "tokens": pt, "weight": float(weight)})
        desc_tokens = {
            stem(t) for t in tokenize(spec["description"] + " " + spec["name"])
            if t not in DESC_STOPWORDS
        }
        buckets[spec["id"]] = {
            "id": spec["id"],
            "name": spec["name"],
            "description": spec["description"],
            "keywords": kw,
            "desc_tokens": desc_tokens,
        }
    concepts = {}
    for key, cspec in CONCEPTS.items():
        aliases = []
        for alias in cspec["aliases"]:
            pt = _phrase_tokens(alias)
            if pt:
                aliases.append({"alias": alias, "tokens": pt})
        concepts[key] = {
            "key": key,
            "canonical_token": "zzconcept_" + key,
            "aliases": aliases,
            "buckets": list(cspec["buckets"]),
        }
    families = {}
    for spec in FAMILY_SPECS:
        kw = []
        for phrase, weight in spec["keywords"]:
            pt = _phrase_tokens(phrase)
            if pt:
                kw.append({"phrase": phrase, "tokens": pt, "weight": float(weight)})
        families[spec["id"]] = {
            "id": spec["id"],
            "name": spec["name"],
            "keywords": kw,
        }
    # Bucket vocabularies include keyword tokens, description tokens, and the
    # canonical tokens of every concept mapped to the bucket.
    for bid, b in buckets.items():
        vocab = set(b["desc_tokens"])
        for k in b["keywords"]:
            vocab.update(k["tokens"])
        b["concept_keys"] = []
        for key, c in concepts.items():
            if bid in c["buckets"]:
                vocab.add(c["canonical_token"])
                b["concept_keys"].append(key)
        b["vocab"] = vocab
    return buckets, concepts, families


BUCKETS, CONCEPTS_COMPILED, FAMILIES = _compile_specs()

# ---------------------------------------------------------------------------
# 4. Scoring
# ---------------------------------------------------------------------------

def _match_concepts(tokens: list[str]) -> tuple[dict[str, list[str]], set[str]]:
    """Return {concept_key: [matched aliases]} and the canonical concept tokens."""
    hits: dict[str, list[str]] = {}
    canon: set[str] = set()
    for key, c in CONCEPTS_COMPILED.items():
        matched = []
        for a in c["aliases"]:
            if _contains_subseq(tokens, a["tokens"]):
                matched.append(a["alias"])
        if matched:
            hits[key] = matched
            canon.add(c["canonical_token"])
    return hits, canon


def _score_buckets(text: str) -> dict:
    """Score text against all 28 buckets; returns raw tokens, concepts, per-bucket rows."""
    tokens = tokenize(text)
    concept_hits, concept_canon = _match_concepts(tokens)
    token_set = set(tokens) | concept_canon
    rows = {}
    for bid, b in BUCKETS.items():
        matched_kw = []
        matched_weight = 0.0
        for k in b["keywords"]:
            if _contains_subseq(tokens, k["tokens"]):
                matched_kw.append(k["phrase"])
                matched_weight += k["weight"]
        vocab = b["vocab"]
        inter = token_set & vocab
        union = token_set | vocab
        jaccard = len(inter) / len(union) if union else 0.0
        containment = len(inter) / len(vocab) if vocab else 0.0
        dinter = token_set & b["desc_tokens"]
        dunion = token_set | b["desc_tokens"]
        desc_jaccard = len(dinter) / len(dunion) if dunion else 0.0
        desc_containment = len(dinter) / len(b["desc_tokens"]) if b["desc_tokens"] else 0.0
        kw_strength = min(1.0, matched_weight / 3.0)
        score = (
            0.65 * kw_strength
            + 0.15 * min(1.0, 3.0 * containment)
            + 0.10 * min(1.0, 8.0 * jaccard)
            + 0.10 * min(1.0, 3.0 * desc_containment)
        )
        score = round(min(1.0, max(0.0, score)), 4)
        rows[bid] = {
            "score": score,
            "matched_weight": round(matched_weight, 3),
            "matched_keywords": matched_kw,
            "jaccard": round(jaccard, 4),
            "containment": round(containment, 4),
            "desc_containment": round(desc_containment, 4),
            "concept_hits": [k for k in b["concept_keys"] if k in concept_hits],
        }
    return {
        "tokens": tokens,
        "concept_hits": {k: v for k, v in sorted(concept_hits.items())},
        "concept_tokens": sorted(concept_canon),
        "buckets": rows,
    }


def _score_families(text: str) -> dict:
    tokens = tokenize(text)
    token_set = set(tokens)
    rows = {}
    for fid, f in FAMILIES.items():
        matched = []
        weight = 0.0
        phrase_tokens = set()
        for k in f["keywords"]:
            phrase_tokens.update(k["tokens"])
            if _contains_subseq(tokens, k["tokens"]):
                matched.append(k["phrase"])
                weight += k["weight"]
        inter = token_set & phrase_tokens
        union = token_set | phrase_tokens
        jaccard = len(inter) / len(union) if union else 0.0
        containment = len(inter) / len(phrase_tokens) if phrase_tokens else 0.0
        score = (
            0.75 * min(1.0, weight / 3.0)
            + 0.15 * min(1.0, 3.0 * containment)
            + 0.10 * min(1.0, 8.0 * jaccard)
        )
        rows[fid] = {
            "score": round(min(1.0, max(0.0, score)), 4),
            "matched_weight": round(weight, 3),
            "matched_keywords": matched,
            "jaccard": round(jaccard, 4),
            "containment": round(containment, 4),
        }
    return rows


# ---------------------------------------------------------------------------
# 5. Direct closed-family instantiation in evaluate.py
# ---------------------------------------------------------------------------

def _has_any(tokens: list[str], phrases: list[str]) -> list[str]:
    found = []
    for p in phrases:
        if _contains_subseq(tokens, _phrase_tokens(p)):
            found.append(p)
    return found


def _strip_python_comments(text: str) -> str:
    """Remove '#' comments (outside simple quoted strings) for mechanism scoring.

    A comment such as "no SDP / no moment matrix is solved here" is not a mechanism.
    Code identifiers and string literals are deliberately kept.
    """
    lines: list[str] = []
    for line in text.splitlines():
        in_single = False
        in_double = False
        escaped = False
        cut = None
        for i, ch in enumerate(line):
            if escaped:
                escaped = False
                continue
            if ch == "\\":
                escaped = True
                continue
            if ch == "'" and not in_double:
                in_single = not in_single
            elif ch == '"' and not in_single:
                in_double = not in_double
            elif ch == "#" and not in_single and not in_double:
                cut = i
                break
        lines.append(line if cut is None else line[:cut])
    return "\n".join(lines)


def detect_closed_family_mechanism(evaluate_text: str) -> dict:
    """Inspect evaluator *source text* for direct instantiation of a closed family.

    Only one of the five auto-rejected families (or a strongly supported closed
    bucket) is flagged.  This is code-text inspection only; the evaluator is
    never imported or executed.  '#' comments are stripped first so a disclaimer
    comment cannot fire a direct-instantiation flag; identifiers and string
    literals remain.
    """
    if not isinstance(evaluate_text, str) or not evaluate_text.strip():
        return {"present": False, "family_hits": [], "bucket_hits": []}
    code_text = _strip_python_comments(evaluate_text)
    tokens = tokenize(code_text)
    token_set = set(tokens)
    hits: list[dict] = []

    # Family 1: fixed-level Lasserre / Terwilliger SDP.
    core = _has_any(tokens, [
        "lasserre", "terwilliger", "sum of squares hierarchy", "sos hierarchy",
        "fixed level hierarchy", "theta 3", "terwilliger sdp",
        "3 point sdp", "three point sdp",
    ])
    evidence = _has_any(tokens, [
        "sdp", "semidefinite", "moment", "moment matrix", "psd", "hierarchy",
        "clarabel", "cvxpy", "sdpa", "scs", "block diagonal", "eigenvalue",
    ])
    if core and evidence:
        hits.append({
            "family": "fixed_level_lasserre_terwilliger_sdp",
            "evidence": {"core": core, "support": evidence},
        })

    # Family 2: l2 / Hilbert / PSD orthogonal representation.
    core2 = _has_any(tokens, [
        "lovasz theta", "lovasz", "vartheta", "hilbert", "hilbert space",
        "orthonormal representation", "orthogonal representation",
        "l2 norm", "ell2 norm", "bessel", "hilbert schmidt",
    ])
    evidence2 = _has_any(tokens, [
        "psd", "gram", "eigvalsh", "cholesky", "svd", "semidefinite", "sdp",
        "projection", "contractive", "eigenvalue", "kernel", "orthonormal",
    ])
    psd_ev = _has_any(tokens, [
        "gram", "eigvalsh", "cholesky", "eigenvalue", "semidefinite", "sdp",
        "projection",
    ])
    if (core2 and evidence2) or ("psd" in token_set and psd_ev and _has_any(
        tokens, ["matrix", "kernel", "relaxation", "moment", "bound"]
    )):
        hits.append({
            "family": "l2_hilbert_norm_psd_relaxation",
            "evidence": {"core": core2, "support": evidence2},
        })

    # Family 3: field / submodular / fractional Haemers rank.
    core3 = _has_any(tokens, [
        "haemers", "fractional haemers", "submodular rank", "polymatroid rank",
        "minrank", "min rank", "rank over field", "rank over finite field",
        "fractional rank",
    ])
    field_ev = _has_any(tokens, ["gf2", "gf3", "finite field", "characteristic p", "submodular"])
    if core3 or ("rank" in token_set and field_ev) or (
        "submodular" in token_set and "rank" in token_set
    ):
        hits.append({
            "family": "field_submodular_fractional_haemers_rank",
            "evidence": {"core": core3, "support": field_ev},
        })

    # Family 4: degree-2 RLT / Shor LP/SDP.
    core4 = _has_any(tokens, [
        "rlt", "rlt 2", "degree 2 rlt", "shor", "shor sdp", "shor lifting",
        "degree 2 shor", "degree 2 moment", "degree 2 relaxation", "moment lp",
    ])
    deg2_ev = _has_any(tokens, ["moment", "sdp", "lp", "relaxation", "shor", "rlt"])
    degree2 = _has_any(tokens, ["degree 2"])
    if core4 or (degree2 and deg2_ev):
        hits.append({
            "family": "degree2_rlt_shor_lp",
            "evidence": {"core": core4, "support": deg2_ev},
        })

    # Family 5: scalar 3-tensor functor.
    core5 = _has_any(tokens, [
        "3 tensor functor", "tensor functor", "scalar 3 tensor",
        "strong product 3 tensor", "clique 3 tensor",
        "slice rank functor", "strassen",
    ])
    tensor_ev = _has_any(tokens, ["functor", "flattening", "strassen", "slice", "tensor"])
    if core5 or ("3 tensor" in _join_phrases(tokens, 2) and tensor_ev) or (
        "slice rank" in _join_phrases(tokens, 2) and _has_any(tokens, ["functor", "strassen", "tensor"])
    ):
        hits.append({
            "family": "scalar_3tensor_functor",
            "evidence": {"core": core5, "support": tensor_ev},
        })

    bucket_score_rows = _score_buckets(code_text)["buckets"]
    bucket_hits = [
        {"bucket": bid, "score": row["score"], "matched_keywords": row["matched_keywords"]}
        for bid, row in bucket_score_rows.items()
        if row["score"] >= DEFAULT_THRESHOLDS["strong_min"]
    ]
    return {
        "present": True,
        "family_hits": hits,
        "bucket_hits": bucket_hits,
    }


def _join_phrases(tokens: list[str], n: int) -> set[str]:
    return {" ".join(tokens[i:i + n]) for i in range(max(0, len(tokens) - n + 1))}


# ---------------------------------------------------------------------------
# 6. why_not_any_closed_bucket boilerplate / restatement detector
# ---------------------------------------------------------------------------

_BOILERPLATE_WORDS_RAW = {
    "novel", "new", "innovative", "unique", "different", "unlike", "prior",
    "work", "existing", "traditional", "conventional", "standard", "known",
    "closed", "bucket", "buckets", "obstruction", "obstructions", "map",
    "approach", "method", "methods", "technique", "techniques", "framework",
    "frameworks", "fundamentally", "essentially", "completely", "entirely",
    "clearly", "simply", "merely", "just", "general", "generic", "broad",
    "wide", "covered", "cover", "covers", "fall", "falls", "belong", "belongs",
    "fit", "fits", "candidate", "candidates", "claim", "claims", "proposed",
    "propose", "proposes", "present", "introduces", "introduce", "define",
    "defines", "definition", "idea", "concept", "mechanism", "theory",
    "mathematical", "mathematics", "relaxation", "bound", "bounds", "break",
    "breaks", "breaking", "assumption", "assumptions", "assume", "assumes",
    "listed", "list", "exclusion", "excluded", "reject", "rejected", "auto",
    "repropose", "reproposed", "duplicate", "novelty", "attestation",
    "applicable", "applies", "apply", "because", "therefore", "thus", "hence",
    "hereby", "statement", "following", "any", "all", "none", "everything",
    "nothing", "does", "do", "not", "no", "never", "cannot", "can", "without",
    "within", "beyond", "outside", "under", "over", "against", "contrary",
    "instead", "rather", "actually", "truly", "genuinely", "real", "really",
    "quite", "very", "highly", "significantly", "substantial",
    "substantially", "important", "key", "core", "central", "main", "primary",
    "major", "little", "something", "anything", "somewhat", "somehow",
    "however", "moreover", "furthermore", "additionally", "also", "too",
    "either", "neither", "whether", "whereas", "while", "when", "where",
    "which", "who", "what", "why", "how", "completely", "fully", "purely",
    "simply", "provided", "given", "using", "uses", "use", "based", "basis",
    "different", "difference", "differences", "beyond", "new", "novel",
    "fresh", "original", "unlike", "versus", "contrast", "contrary",
    "specific", "replace", "replaced", "replacement", "construction",
    "particular", "exactly", "simple", "easily", "naturally", "directly",
    "usual", "ordinary", "valid", "validity", "true", "correct", "correctly",
    "sound", "proof", "prove", "proves", "proved", "show", "shows",
    "demonstrate", "demonstrates", "give", "gives", "yield", "yields",
    "provide", "provides", "result", "results", "methodology", "paradigm",
    "perspective", "viewpoint", "direction", "route", "pathway", "pipeline",
    "tool", "tools", "toolkit", "setup", "setting", "regime", "case",
    "instance", "object", "objects", "property", "properties", "difference",
}
BOILERPLATE_TOKENS = {stem(w) for w in _BOILERPLATE_WORDS_RAW}


def analyze_why_not(why_text: object, claim: object) -> dict:
    """Return boilerplate/restatement metrics and a boolean verdict."""
    why = why_text.strip() if isinstance(why_text, str) else ""
    claim_txt = claim.strip() if isinstance(claim, str) else ""
    reasons: list[str] = []
    result: dict = {
        "boilerplate": False,
        "reasons": reasons,
        "present": bool(why),
        "char_length": len(why),
        "content_token_count": 0,
        "generic_ratio": 0.0,
        "claim_containment": 0.0,
        "specific_terms": [],
        "claim_only_tokens": [],
        "generic_tokens": [],
    }
    if not why:
        reasons.append("missing_or_empty")
        result["boilerplate"] = True
        return result
    tokens = tokenize(why)
    content = [t for t in tokens if t not in DESC_STOPWORDS]
    claim_tokens = [t for t in tokenize(claim_txt) if t not in DESC_STOPWORDS]
    claim_set = set(claim_tokens)
    content_set = set(content)
    generic = sorted(t for t in content_set if t in BOILERPLATE_TOKENS)
    claim_only = sorted(t for t in content_set if t in claim_set)
    specific = sorted(
        t for t in content_set
        if t not in BOILERPLATE_TOKENS and t not in claim_set
    )
    generic_ratio = len(generic) / len(content_set) if content_set else 0.0
    claim_containment = (
        len(content_set & claim_set) / len(content_set) if content_set else 0.0
    )
    result.update({
        "content_token_count": len(content),
        "generic_ratio": round(generic_ratio, 4),
        "claim_containment": round(claim_containment, 4),
        "specific_terms": specific,
        "claim_only_tokens": claim_only,
        "generic_tokens": generic,
    })
    th = DEFAULT_THRESHOLDS
    if len(content) < th["why_not_min_content_tokens"]:
        reasons.append("too_short")
    if (
        claim_containment >= th["why_not_claim_containment_max"]
        and len(specific) <= 2
    ):
        reasons.append("restates_claim")
    if generic_ratio >= th["why_not_generic_ratio_max"]:
        reasons.append("generic_boilerplate")
    if len(specific) < th["why_not_min_specific_terms"]:
        reasons.append("no_specific_mechanism")
    result["boilerplate"] = bool(reasons)
    return result


# ---------------------------------------------------------------------------
# 7. Top-level candidate analysis
# ---------------------------------------------------------------------------

def _read_optional(path: Path | None, max_chars: int = 400_000) -> str:
    if path is None:
        return ""
    try:
        if not path.is_file():
            return ""
        text = path.read_text(encoding="utf-8", errors="replace")
        return text[:max_chars]
    except OSError:
        return ""


def _as_text(value: object) -> str:
    return value if isinstance(value, str) else ""


def _top_buckets(scores: dict[int, dict], n: int = 5) -> list[dict]:
    ordered = sorted(scores.items(), key=lambda kv: (-kv[1]["score"], kv[0]))[:n]
    return [
        {
            "bucket": bid,
            "name": BUCKETS[bid]["name"],
            "score": row["score"],
            "matched_weight": row["matched_weight"],
            "matched_keywords": row["matched_keywords"],
        }
        for bid, row in ordered
    ]


def _compact_scores(scores: dict[int, dict]) -> dict[str, float]:
    return {str(bid): row["score"] for bid, row in sorted(scores.items())}


def analyze_candidate(
    manifest: object,
    *,
    readme_text: str | None = None,
    evaluate_text: str | None = None,
    manifest_dir: str | Path | None = None,
    include_full_scores: bool = True,
) -> dict:
    """Analyse a candidate manifest (dict) plus optional README/evaluator source.

    If readme_text/evaluate_text are None and manifest_dir is supplied, README.md
    and the manifest's "script" are read from manifest_dir when present.  The
    evaluator source is only read as text and never executed.
    """
    th = dict(DEFAULT_THRESHOLDS)
    if not isinstance(manifest, dict):
        manifest = {}
    mdir = Path(manifest_dir) if manifest_dir is not None else None
    if evaluate_text is None:
        evaluate_text = ""
        script_rel = manifest.get("script")
        if mdir is not None and isinstance(script_rel, str) and script_rel.strip():
            evaluate_text = _read_optional((mdir / script_rel).resolve())
    if readme_text is None:
        readme_text = _read_optional(mdir / "README.md") if mdir is not None else ""
    evaluate_text = _as_text(evaluate_text)
    readme_text = _as_text(readme_text)
    # Code comments are not mechanism: strip them before bucket/mechanism scoring.
    evaluate_code_text = _strip_python_comments(evaluate_text)

    novelty = manifest.get("novelty")
    if not isinstance(novelty, dict):
        novelty = {}
    claim = _as_text(manifest.get("claim"))
    definitions = _as_text(manifest.get("definitions"))
    metric_name = _as_text(manifest.get("metric_name"))
    why_text = novelty.get("why_not_any_closed_bucket")
    prior_art = novelty.get("prior_art_queries")
    raw_declared = novelty.get("closest_buckets")

    # ---- (b) declared-bucket validity / duplicates -------------------------
    invalid_buckets: list = []
    duplicate_buckets: list[int] = []
    declared_valid: list[int] = []
    if not isinstance(raw_declared, list):
        invalid_buckets.append({"value": raw_declared, "reason": "not_a_list"})
    else:
        if len(raw_declared) == 0:
            invalid_buckets.append({"value": [], "reason": "empty_list"})
        counts: dict[int, int] = {}
        for x in raw_declared:
            if (
                isinstance(x, int)
                and not isinstance(x, bool)
                and 1 <= x <= 28
            ):
                counts[x] = counts.get(x, 0) + 1
            else:
                invalid_buckets.append({"value": x, "reason": "not_an_int_in_1_28"})
        declared_valid = sorted(counts)
        duplicate_buckets = sorted(b for b, c in counts.items() if c > 1)
    flags: list[str] = []
    if invalid_buckets:
        flags.append("INVALID_DECLARED_BUCKETS")
    if duplicate_buckets:
        flags.append("DUPLICATE_DECLARED_BUCKETS")

    # ---- text buckets ------------------------------------------------------
    manifest_text = "\n".join([claim, definitions, metric_name])
    source_texts = {
        "manifest": manifest_text,
        "readme": readme_text,
        "evaluate": evaluate_code_text,
    }
    source_results = {
        name: _score_buckets(text) for name, text in source_texts.items()
    }
    # Combined mechanism text: claim + definitions + metric_name + README + evaluator.
    # (why_not_any_closed_bucket and prior_art_queries are deliberately excluded so a
    # disclaimer that names a bucket cannot manufacture support for it.)
    combined_text = "\n".join(
        [manifest_text, readme_text, evaluate_code_text]
    )
    combined = _score_buckets(combined_text)
    bucket_scores = combined["buckets"]

    # Family scores over narrative + evaluate separately, merged by max.
    family_rows = {
        name: _score_families(text) for name, text in source_texts.items()
    }
    family_scores = {}
    for fid in FAMILIES:
        best_name = max(
            ("manifest", "readme", "evaluate"),
            key=lambda n: family_rows[n][fid]["score"],
        )
        row = dict(family_rows[best_name][fid])
        row["best_source"] = best_name
        family_scores[fid] = row

    # ---- (a) bucket washing ------------------------------------------------
    declared_support = {
        b: bucket_scores[b]["score"] for b in declared_valid
    }
    declared_max = max(declared_support.values()) if declared_support else 0.0
    undeclared_strong = [
        b for b in sorted(BUCKETS)
        if b not in declared_valid and bucket_scores[b]["score"] >= th["strong_min"]
    ]
    undeclared_ranked = sorted(
        (
            {"bucket": b, "score": bucket_scores[b]["score"]}
            for b in BUCKETS if b not in declared_valid
        ),
        key=lambda r: (-r["score"], r["bucket"]),
    )
    top_undeclared = undeclared_ranked[0] if undeclared_ranked else {
        "bucket": None, "score": 0.0,
    }
    top_declared = (
        max(declared_support.items(), key=lambda kv: (kv[1], -kv[0]))
        if declared_support else (None, 0.0)
    )
    washing_suspected = bool(
        undeclared_strong
        and declared_max < th["weak_max"]
        and (top_undeclared["score"] - declared_max) >= th["washing_gap_min"]
    )
    if washing_suspected:
        flags.append("BUCKET_WASHING_SUSPECTED")
    washing_detail = {
        "suspected": washing_suspected,
        "declared_max_support": round(declared_max, 4),
        "declared_best_bucket": top_declared[0],
        "top_undeclared_bucket": top_undeclared["bucket"],
        "top_undeclared_score": round(top_undeclared["score"], 4),
        "undeclared_strong_buckets": undeclared_strong,
        "thresholds": {
            "strong_min": th["strong_min"],
            "weak_max": th["weak_max"],
            "washing_gap_min": th["washing_gap_min"],
        },
    }

    # ---- (c) why_not boilerplate ------------------------------------------
    why = analyze_why_not(why_text, claim)
    if why["boilerplate"]:
        flags.append("BOILERPLATE")

    # ---- (d) direct closed-family instantiation in evaluate.py ------------
    direct = detect_closed_family_mechanism(evaluate_text)
    direct_flagged = bool(direct["family_hits"] or direct["bucket_hits"])
    if direct_flagged:
        flags.append("DIRECT_CLOSED_FAMILY_INSTANTIATION")

    # ---- empty input -------------------------------------------------------
    any_text = any(
        s.strip() for s in
        [claim, definitions, metric_name, why_text, readme_text, evaluate_text]
    )
    empty_input = not any_text
    if empty_input:
        flags.append("EMPTY_INPUT")

    # ---- verdict priority --------------------------------------------------
    if empty_input:
        verdict = "EMPTY_INPUT"
    elif "BUCKET_WASHING_SUSPECTED" in flags:
        verdict = "BUCKET_WASHING_SUSPECTED"
    elif "BOILERPLATE" in flags:
        verdict = "BOILERPLATE"
    elif "DIRECT_CLOSED_FAMILY_INSTANTIATION" in flags:
        verdict = "CLOSED_FAMILY_INSTANTIATION"
    elif "INVALID_DECLARED_BUCKETS" in flags or "DUPLICATE_DECLARED_BUCKETS" in flags:
        verdict = "INVALID_DECLARATION"
    else:
        verdict = "CLEAN"

    result: dict = {
        "candidate_id": manifest.get("candidate_id"),
        "verdict": verdict,
        "flags": flags,
        "washing_suspected": washing_suspected,
        "bucket_washing": washing_detail,
        "declared_buckets_raw": raw_declared,
        "declared_buckets_valid": declared_valid,
        "invalid_declared_buckets": invalid_buckets,
        "duplicate_declared_buckets": duplicate_buckets,
        "declared_support": {str(k): v for k, v in declared_support.items()},
        "top_declared": _top_buckets(
            {b: bucket_scores[b] for b in declared_valid}
        ) if declared_valid else [],
        "top_undeclared": _top_buckets(
            {b: row for b, row in bucket_scores.items() if b not in declared_valid}
        ),
        "top_buckets": _top_buckets(bucket_scores),
        "bucket_scores": _compact_scores(bucket_scores),
        "family_scores": family_scores,
        "why_not": why,
        "direct_closed_family": {
            "evaluate_text_present": bool(evaluate_text.strip()),
            "flagged": direct_flagged,
            "family_hits": direct["family_hits"],
            "bucket_hits": direct["bucket_hits"],
        },
        "text_stats": {
            "claim_chars": len(claim),
            "definitions_chars": len(definitions),
            "metric_name_chars": len(metric_name),
            "why_not_chars": len(why_text) if isinstance(why_text, str) else 0,
            "readme_chars": len(readme_text),
            "evaluate_chars": len(evaluate_text),
            "evaluate_code_chars": len(evaluate_code_text),
            "manifest_tokens": len(source_results["manifest"]["tokens"]),
            "readme_tokens": len(source_results["readme"]["tokens"]),
            "evaluate_tokens": len(source_results["evaluate"]["tokens"]),
            "concepts_manifest": source_results["manifest"]["concept_hits"],
            "concepts_readme": source_results["readme"]["concept_hits"],
            "concepts_evaluate": source_results["evaluate"]["concept_hits"],
        },
        "thresholds": th,
    }
    if include_full_scores:
        result["bucket_scores_by_source"] = {
            name: _compact_scores(res["buckets"])
            for name, res in source_results.items()
        }
        result["top_buckets_by_source"] = {
            name: _top_buckets(res["buckets"], 3)
            for name, res in source_results.items()
        }
    return result


# ---------------------------------------------------------------------------
# 8. CLI
# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Bucket-washing detector for tournament manifests.")
    parser.add_argument("--manifest", required=True, help="path to candidate manifest.json")
    parser.add_argument("--readme", default=None, help="optional README text path")
    parser.add_argument("--evaluate", default=None, help="optional evaluate.py source path")
    parser.add_argument("--json-out", default=None, help="optional path to write full JSON result")
    parser.add_argument(
        "--strict-exit", action="store_true",
        help="exit 1 when an adverse flag fires (default: always exit 0 on completed analysis)",
    )
    parser.add_argument(
        "--summary-only", action="store_true",
        help="omit per-source full score tables from stdout",
    )
    args = parser.parse_args(argv)
    mpath = Path(args.manifest).resolve()
    try:
        manifest = json.loads(mpath.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001 - always emit a machine-readable record
        print(json.dumps({"error": f"cannot load manifest: {type(exc).__name__}: {exc}"}, indent=2))
        return 2
    readme_text = (
        _read_optional(Path(args.readme)) if args.readme is not None else None
    )
    evaluate_text = (
        _read_optional(Path(args.evaluate)) if args.evaluate is not None else None
    )
    result = analyze_candidate(
        manifest,
        readme_text=readme_text,
        evaluate_text=evaluate_text,
        manifest_dir=mpath.parent,
        include_full_scores=not args.summary_only,
    )
    text = json.dumps(result, indent=2, sort_keys=True)
    if args.json_out:
        outp = Path(args.json_out)
        outp.parent.mkdir(parents=True, exist_ok=True)
        outp.write_text(text + "\n", encoding="utf-8")
    print(text)
    if args.strict_exit and result["flags"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
