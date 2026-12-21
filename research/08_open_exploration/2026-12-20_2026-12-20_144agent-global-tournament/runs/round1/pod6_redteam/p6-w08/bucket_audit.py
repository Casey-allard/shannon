#!/usr/bin/env python3
"""Duplicate-risk audit of candidate manifests against all 28 closed buckets
and the 5 auto-rejected families of the 144-agent Theta(C7) tournament.

Importable:
    import bucket_audit as ba
    report = ba.audit_manifest(manifest_dict, extra_text="...")
    report = ba.audit_paths(Path("manifest.json"), [Path("evaluate.py")])

CLI:
    python3 -B -W error bucket_audit.py --manifest <path> [--text <extra files...>]

The report contains, per Bucket 1..28 (names exactly as in
checks/exclusion_buckets.json) and per auto-rejected family:
  * closed-mechanism description (``mechanism``)
  * exact closure / obstruction (``closure``, sourced from the obstruction map)
  * detection signatures (``signatures``, lowercase normalized phrases/tokens)
  * required burden (``required_burden`` = "Name the closed assumption broken: ...")
  * verdict in {CLOSED_DUPLICATE, ADJACENT_NOT_DUPLICATE, NEEDS_MANUAL_REVIEW}
  * numeric risk score, matched signatures, reason.

The verdicts are a deterministic, exact *text-audit* heuristic, not a
mathematical proof.  Every entry is sorted by risk score (descending).

Only the Python standard library is used.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

AUDIT_VERSION = "2026-12-20-p6-w08-v1"
MAP_REFERENCE = "research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md"
RETRIEVAL_REFERENCE = "checks/exclusion_buckets.json"

VERDICTS = ("CLOSED_DUPLICATE", "ADJACENT_NOT_DUPLICATE", "NEEDS_MANUAL_REVIEW")

TEXT_SUFFIXES = {".py", ".md", ".txt", ".rst", ".tex", ".cfg", ".toml", ".jsonl"}

# ---------------------------------------------------------------------------
# Canonical bucket database (names copied from checks/exclusion_buckets.json,
# mechanism/closure/signatures distilled from the matching map rows 18-47).
# ---------------------------------------------------------------------------

_RAW_BUCKETS = [
    {
        "id": 1,
        "name": "Volume / Nonnegative Packing",
        "mechanism": "Volume / convex-body packing, Brascamp-Lieb, fractional clique cover, or any nonnegative-weight packing LP bound on C7^d.",
        "closure": "Nonnegative weights cannot produce signed cancellation; the fractional clique cover integrates to the independence ratio n/2 = 3.5 (bar-chi_f(C7)=3.5), and the Brascamp-Lieb / volume bounds inherit the same packing ceiling.",
        "core": [
            "fractional clique cover",
            "fractional chromatic",
            "brascamp-lieb",
            "brascamp lieb",
            "nonnegative packing",
            "convex-body packing",
            "convex body packing",
            "volume packing",
            "fractional packing",
            "bar-chi_f",
        ],
        "supporting": [
            "volume bound",
            "nonnegative weights",
            "nonnegative weight",
            "fractional cover",
            "clique cover",
            "packing bound",
            "convex body",
        ],
        "required_burden": "Name the closed assumption broken: identify where nonnegative weights / no-signed-cancellation is escaped (an explicit signed or negative-weight mechanism) and prove it is not a fractional clique cover in disguise.",
    },
    {
        "id": 2,
        "name": "GL-Invariant / Rank / Haemers / CVZ",
        "mechanism": "GL-invariant / rank-based / (fractional) Haemers / CVZ clique-fitting bounds and P3 3-tensor / nullcone rank methods on C7 and its strong powers.",
        "closure": "Fractional Haemers H_f^F(C7)=3.5 in every characteristic; clique-fitting slice/partition/CVZ rates collapse to n/2=3.5; P3-fitting 3-tensors cannot enter SL_3^3/SL_4^3 nullcones; the Renyi/O_p continuum is entanglement-assisted only.",
        "core": [
            "gl-invariant",
            "gl invariant",
            "haemers",
            "clique-fitting",
            "clique fitting",
            "cvz",
            "nullcone",
            "null-cone",
            "p_3-fitting",
            "p3-fitting",
            "fractional haemers",
            "minimum rank",
            "minrank",
        ],
        "supporting": [
            "rank bound",
            "matrix rank",
            "tensor rank",
            "p3 tensor",
            "p_3 tensor",
            "entanglement-assisted",
            "entanglement assisted",
            "o_p(g)",
            "renyi",
            "sl_3",
            "sl_4",
            "projective rank",
            "rank method",
            "clique partition",
            "slice rank",
            "catalytic",
        ],
        "required_burden": "Name the closed assumption broken: exhibit a rank/dimension method not pinned by the fractional Haemers value 3.5, the CVZ n/2 collapse, or the SL nullcone obstruction (and not an entanglement-assisted quantity).",
    },
    {
        "id": 3,
        "name": "Hilbert-Space / PSD / Orthogonal Rep",
        "mechanism": "Hilbert-space / PSD / orthonormal-representation relaxations: Lovasz theta, the Renyi continuum vartheta_alpha, 3-tensor projective umbrella Phi_3, Bombieri norm, Riesz-Thorin vartheta_RT,p.",
        "closure": "All vartheta_alpha >= vartheta; Phi_3(G) >= n/lambda_max(M) >= vartheta; Bombieri norm = Frobenius on Sym^d; every contractive l2 projection is Hermitian and symmetrizes via (M+M^dagger)/2 back to vartheta (derivative at p=2+ is 0).",
        "core": [
            "hilbert",
            "positive semidefinite",
            "orthonormal representation",
            "orthogonal representation",
            "lovasz",
            "lovasz theta",
            "renyi",
            "vartheta_alpha",
            "bombieri",
            "riesz-thorin",
            "riesz thorin",
            "projective umbrella",
            "gram matrix",
            "frobenius norm",
        ],
        "supporting": [
            "hilbert-space",
            "l2 norm",
            "l_2 norm",
            "l2-norm",
            "psd",
            "spectral relaxation",
            "semidefinite relaxation",
            "eigenvalue relaxation",
            "theta bound",
            "orthogonal rank",
            "spherical",
            "unit vectors",
            "quadratic form",
        ],
        "required_burden": "Name the closed assumption broken: exhibit a non-Hermitian / non-l2 ingredient that escapes symmetrization to vartheta, proving the construction is not an orthonormal representation or PSD Gram matrix in disguise.",
    },
    {
        "id": 4,
        "name": "Banach-Space / Operator-Norm Extensions",
        "mechanism": "Banach-space / operator-norm extensions: contractive projections on l_p (p != 2), oblique projections, asymmetric ||A||_{p->q} on Haemers matrices.",
        "closure": "Ando's theorem forces contractive l_p (p != 2) projections to be disjoint blocks (-> fractional clique cover 3.5); unbounded oblique idempotents admit only Tr (Haemers); ||A||_{p->q} with p<=q -> 1 and with p>q violates strong-product multiplicativity on H_2 (2 vs 8 > 4).",
        "core": [
            "banach",
            "contractive projection",
            "oblique projection",
            "operator norm",
            "operator-norm",
            "ando",
            "l_p",
            "ell_p",
            "p->q",
            "p to q",
            "disjoint blocks",
            "asymmetric norm",
        ],
        "supporting": [
            "lp norm",
            "ell p",
            "projection constant",
            "idempotent",
            "operator-norm extension",
            "norm extension",
            "infty -> 1",
            "oblique idempotent",
        ],
        "required_burden": "Name the closed assumption broken: give an explicit non-Ando / non-disjoint-block operator or a p->q norm that remains strongly multiplicative, and show why it is not a Haemers or operator-norm extension.",
    },
    {
        "id": 5,
        "name": "Krein-Space alpha = 0 Relaxation",
        "mechanism": "Krein-space / indefinite-metric alpha = 0 relaxations with |v^dagger J v|^gamma damping.",
        "closure": "Indefinite null-cone blow-up destroys submultiplicative packing above signature (2,2): it passes (1,1),(2,1),(2,2) at gamma=1 but violates packing at (3,1)=1.038992, (3,3)=1.045595, (4,2)=1.096490.",
        "core": [
            "krein",
            "indefinite metric",
            "indefinite-metric",
            "j-orthogonal",
            "j-orthogonality",
            "negative-norm",
            "alpha = 0",
            "alpha=0 relaxation",
            "signature (3,1)",
            "signature (3,3)",
            "signature (4,2)",
        ],
        "supporting": [
            "indefinite",
            "signature",
            "damping",
            "null-cone blow-up",
            "indefinite space",
            "negative norm",
            "j-space",
        ],
        "required_burden": "Name the closed assumption broken: specify how indefinite / Krein metric blow-up is avoided above signature (2,2) and prove packing/submultiplicativity in every signature used.",
    },
    {
        "id": 6,
        "name": "Higher-Degree Polynomial & Tensor Cones",
        "mechanism": "Higher-degree polynomial and tensor cones: raw cubic Garding / COP_3, degree-3 and degree-4 SOS cones, Lorentzian / Garding hyperbolic cubics.",
        "closure": "Diagonal-positivity vs slot-misalignment dichotomy: unsymmetrized tensor-PSD cones force positive diagonals on non-edges (T_kii>=c, T_ijij>=c); symmetrized SOS cancels diagonals but blows up negatively on misaligned slot pairings in T tensor T (K_3,SOS min_simplex=-725220 on C5^2; K_4,SOS min(real)=-7.65e7); hyperbolic cubics have Hessian signature (1,n-1), opposite convexity.",
        "core": [
            "garding",
            "cop_3",
            "cop3",
            "degree-3 sos",
            "degree 3 sos",
            "degree-4 sos",
            "degree 4 sos",
            "k_{3,sos}",
            "k_{4,sos}",
            "lorentzian",
            "hyperbolic cubic",
            "hyperbolic polynomial",
            "sum-of-squares cone",
            "sos cone",
            "tensor cone",
            "polynomial cone",
        ],
        "supporting": [
            "cubic",
            "degree-3",
            "degree 3",
            "degree-4",
            "degree 4",
            "sos",
            "hyperbolicity",
            "hessian",
            "diagonally dominant",
            "tensor psd",
            "sum of squares",
        ],
        "required_burden": "Name the closed assumption broken: explain how the diagonal-positivity vs slot-misalignment obstruction is escaped (a non-SOS cone, or a slot-aligned pairing that stays PSD in T tensor T) with an explicit check.",
    },
    {
        "id": 7,
        "name": "Entropic / Chain-Rule / Non-Shannon",
        "mechanism": "Entropic / chain-rule / non-Shannon inequalities: classical channels W, non-clique auxiliary variables, multi-letter induced-subgraph covers, Shannon + Zhang-Yeung + Ingleton LP.",
        "closure": "Classical channel capacity >= log bar-chi_f (Jensen) = log 3.5; proper induced subgraphs of C7 are forests; multi-letter induced-subgraph covers give (n/k) vartheta(H) >= vartheta(G); the fractional-edge-cover polymatroid attaining bar-chi_f^{d-1} alpha is itself Ingleton-valid (C5^2<=5, C7^2<=10.5 -> rate 3.5).",
        "core": [
            "entropic",
            "chain rule",
            "chain-rule",
            "non-shannon",
            "non shannon",
            "shannon inequality",
            "zhang-yeung",
            "zhang yeung",
            "ingleton",
            "entropy method",
            "submodular entropy",
            "mutual information",
            "auxiliary variable",
        ],
        "supporting": [
            "entropy",
            "channel capacity",
            "capacity of channel",
            "ingleton-valid",
            "multi-letter",
            "multi letter",
            "homomorphism entropy",
            "shannon",
        ],
        "required_burden": "Name the closed assumption broken: produce an entropy/vector inequality not implied by Shannon + Zhang-Yeung + Ingleton on the relevant 4-variable marginal, and prove it yields a rate below 3.5.",
    },
    {
        "id": 8,
        "name": "Characteristic-p P_3 Slice Rank",
        "mechanism": "Characteristic-p P_3 slice-rank / P_3-fitting 3-tensors over F_2, F_3 (circulant and general flattenings), Sawin-Tao rho_min nullcone supports.",
        "closure": "Diagonal columns (j,j) of T_(1) form a Haemers matrix forcing flattening rank >= minrk_F(C7)=4 over every field; circulant min flattening rank (6,6,7); the obvious rho_min supports give 3.4530 / 3.4382 / 3.3594 and then drop to 3.0567 < 3.25884 (impossible on C7).",
        "core": [
            "characteristic-p",
            "characteristic p",
            "slice-rank",
            "slice rank",
            "sawin-tao",
            "sawin tao",
            "rho_min",
            "p_3-fitting",
            "p3-fitting",
            "flattening rank",
            "circulant tensor",
        ],
        "supporting": [
            "finite field",
            "over f_2",
            "over f_3",
            "characteristic 2",
            "characteristic 3",
            "tensor flattening",
            "slice-rank method",
            "croot",
            "polynomial method",
            "f_2",
            "f_3",
        ],
        "required_burden": "Name the closed assumption broken: exhibit a P_3-fitting tensor whose flattening rank/minrank is not forced by the diagonal Haemers matrix, or a non-circulant support escaping the Sawin-Tao nullcone obstruction.",
    },
    {
        "id": 9,
        "name": "Fourier Hypercontractivity & Motzkin-Straus N(e)^{tensor d} Saddle",
        "mechanism": "Fourier hypercontractivity / T_rho on Z_7^d, Motzkin-Straus N(e)=I+eA_C7 tensor-power spectra, eigenvalue-magnitude / Parseval saddle at e -> 1.",
        "closure": "Pure Parseval + volume + eigenvalue-magnitude bounds have exponential spare headroom: at e=1, Lambda_neg=+0.6726 (1.9594^d headroom) on C7 vs +0.6318 on tight C5; b=1 carries 98.8% at d=3 but scales only O(d) against 2.11^d Parseval mass; first-order E_1 >= d/cos(pi/7) is O(d) and vanishes against the bulk.",
        "core": [
            "hypercontractivity",
            "hypercontractive",
            "motzkin-straus",
            "motzkin straus",
            "t_rho",
            "n(e)",
            "lambda_neg",
            "fourier saddle",
            "eigenvalue magnitude",
            "noise operator",
            "bonami",
            "beckner",
        ],
        "supporting": [
            "fourier",
            "parseval",
            "eigenvalue",
            "spectrum saddle",
            "headroom",
            "cos(pi/7)",
            "z_7^d",
            "b=1",
        ],
        "required_burden": "Name the closed assumption broken: give a Fourier-analytic estimate that controls the exponentially many flat bulk modes (not only O(d) b=1 or eigenvalue-magnitude terms) and can move the rate below 2.11^d.",
    },
    {
        "id": 10,
        "name": "Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm",
        "mechanism": "Non-self-dual matrix cones (Schrijver vartheta', Szegedy vartheta^+, DNN*/PPT*/DD, Clifford algebras) and 3-tensor projective/injective norms.",
        "closure": "vartheta'=vartheta=vartheta^+ identically on C5, C7, C7bar, C7^2 (X_th is entrywise nonnegative -> Delsarte/Cohn-Elkies LP = vartheta); duals of DNN/PPT/CP fail tensor-closure; Cl_p,q embeds in matrix algebras; ||T||_pi >= n via <T,I_n>=n, ||I_n||_inj=1.",
        "core": [
            "schrijver",
            "szegedy",
            "vartheta'",
            "vartheta^+",
            "theta'",
            "theta^+",
            "dnn",
            "ppt",
            "non-self-dual",
            "non self dual",
            "clifford",
            "cl_p,q",
            "projective norm",
            "injective norm",
            "tensor projective",
            "delsarte",
            "cohn-ekiles",
            "cohn-elkies",
        ],
        "supporting": [
            "matrix cone",
            "cp cone",
            "positive maps",
            "entanglement witness",
            "projective tensor",
            "tensor norm",
            "nonnegative optimal",
            "x_th",
            "projective tensor norm",
        ],
        "required_burden": "Name the closed assumption broken: exhibit a non-self-dual cone or tensor norm that is tensor-closed and separates C7 from vartheta (not collapsing to Delsarte / vartheta' = vartheta).",
    },
    {
        "id": 11,
        "name": "Croot-Lev-Pach / Tao Polynomial Slice-Rank on F_7^d",
        "mechanism": "Croot-Lev-Pach / Tao polynomial slice-rank on F_7^d: minimum total degree D of g(x,y,z) (3-var) or D_2 of f(x,y) (2-var) fitting C7 over F_7 or R.",
        "closure": "Avoiding the 4 non-edge differences {2,3,4,5} costs degree 4 per pair: 3-var over F_7 is infeasible for D<=9 and first feasible at D=10 (Gamma_7(10/3)=7); 2-var D_2=4 gives Gamma_7(2)=6.156205.",
        "core": [
            "croot-lev-pach",
            "croot lev pach",
            "lev-pach",
            "lev pach",
            "polynomial slice-rank",
            "polynomial slice rank",
            "gamma_7",
            "minimum total degree",
            "non-edge differences",
            "tau(f)",
        ],
        "supporting": [
            "croot",
            "polynomial method",
            "f_7^d",
            "degree bound",
            "slice rank",
            "polynomial fit",
            "over f_7",
            "chevalley-warning",
            "combinatorial nullstellensatz",
        ],
        "required_burden": "Name the closed assumption broken: give a fitting polynomial or slice-rank argument whose degree stays below the Croot-Lev-Pach/Tao threshold (D<10 in 3-var, or beating Gamma_7(2)=6.156205 in 2-var).",
    },
    {
        "id": 12,
        "name": "Low-Order (U^2) Cauchy-Schwarz Additive Energy",
        "mechanism": "Low-order additive energy / U^2-U^3 / L^4 Cauchy-Schwarz against B={-1,0,1}^d on C7^d.",
        "closure": "The sharpest L^4 Cauchy-Schwarz lower bound sum_{chi!=0}|xhat|^4 >= (3/7)^d < 1 is vacuous; E_add/|I|^3 decays 0.704 -> 0.494 -> 0.246, while a random set of size vartheta^d has E[E_{0,non-DC}]=1.0000 and 4.717^d expected edges; sum |xhat|^2 doubles while sum |xhat|^4 stalls (2.42 -> 2.56).",
        "core": [
            "additive energy",
            "gowers",
            "u^2",
            "u^3",
            "u^2-norm",
            "u^3-norm",
            "cauchy-schwarz",
            "cauchy schwarz",
            "l^4",
            "b = {-1,0,1}",
            "b={-1,0,1}",
            "non-dc",
        ],
        "supporting": [
            "energy",
            "fourth moment",
            "l4",
            "random baseline",
            "e_add",
            "parseval mass",
            "additive combinatorics",
        ],
        "required_burden": "Name the closed assumption broken: give an additive-combinatorial inequality beyond U^3 / L^4 Cauchy-Schwarz that is non-vacuous at d>=4 and does not vanish against the flat random baseline.",
    },
    {
        "id": 13,
        "name": "Schatten-p Pinching & l_p-Bessel (p < 2)",
        "mechanism": "Schatten-p pinching (p >= 1) and ell_p-Bessel (p < 2) corners, plus exact Z[rho] cubic-ring arithmetic.",
        "closure": "Schatten-p pinching (p>=1) collapses inside TH(Gbar) via operator Jensen; ell_p-Bessel (p<2) fails Gates 1 and 2 on C5^2 and C7^2 (C5 b1^2=4.665<5, C7 b1^2=9.217<10); Z[rho] gives exact zero-drift arithmetic, not a new bound.",
        "core": [
            "schatten",
            "pinching",
            "l_p-bessel",
            "lp-bessel",
            "ell_p-bessel",
            "operator jensen",
            "p < 2",
            "p<2",
            "z[rho]",
            "cubic ring",
            "bessel",
        ],
        "supporting": [
            "schatten-p",
            "quasi-norm",
            "singular values",
            "pinch",
            "bessel inequality",
            "unitarily invariant norm",
            "u_p",
        ],
        "required_burden": "Name the closed assumption broken: exhibit a p<2 Bessel/Schatten functional that passes C5 calibration and strong-product submultiplicativity (and does not fail as b1^2 < n).",
    },
    {
        "id": 14,
        "name": "Clique 3-Tensor Functor T_G^(3)(c)",
        "mechanism": "Clique 3-tensor strong-product functor T_G^(3)(c) with T_iii=1, T_{i,i,i+-1}=c, zero off-clique, evaluated by the D_7-symmetric quantum functional F.",
        "closure": "For all c in R the 7x49 flattening rank is 7 and F_(1/3,1/3,1/3)=7.000000 (C5: 5.000000); it breaks C7/C7bar symmetry but off-diagonal edge entries cannot cancel the (i,i,i) diagonal across 3-tensor flattenings.",
        "core": [
            "clique 3-tensor",
            "clique 3 tensor",
            "t_g^(3)",
            "t_g(3)",
            "t_{iii}",
            "t_iii",
            "3-tensor functor",
            "three-tensor functor",
            "quantum functional",
            "strassen f",
            "f_(1/3,1/3,1/3)",
            "f_{1/3}",
            "d_7-symmetric",
        ],
        "supporting": [
            "3-tensor",
            "three-tensor",
            "clique tensor",
            "tensor functor",
            "phase-weighted",
            "off-clique",
            "clique-support",
        ],
        "required_burden": "Name the closed assumption broken: give a 3-tensor functor whose off-diagonal entries cancel the (i,i,i) diagonal across flattenings and whose Strassen F is not pinned to n=7.",
    },
    {
        "id": 15,
        "name": "Asymmetric l_p -> l_q (p > q) & Biorthogonal Lovasz",
        "mechanism": "Asymmetric l_p -> l_q operator norms (p > q) on zero-on-non-edges fitting matrices and biorthogonal-handle Lovasz representations.",
        "closure": "Every tested (p,q) with p>q minimizes at A=I_n (trivial C5=5, C7=7); adding off-diagonal entries only increases ||A||_{p->q}; biorthogonal <u_i,v_i>=1 with ||u_i|| ||v_i||<=1 forces u_i=v_i, locking identically to Lovasz vartheta.",
        "core": [
            "biorthogonal",
            "asymmetric l_p",
            "asymmetric lp",
            "l_p -> l_q",
            "lp -> lq",
            "p > q",
            "p>q",
            "u_i, v_i",
            "zero-on-non-edges",
            "handle",
        ],
        "supporting": [
            "asymmetric norm",
            "p->q norm",
            "non-symmetric matrix",
            "fitting matrix",
            "operator norm",
            "cauchy-schwarz equality",
        ],
        "required_burden": "Name the closed assumption broken: exhibit an asymmetric / biorthogonal functional that strictly beats the A=I_n minimum (not 7) and still satisfies strong-product submultiplicativity.",
    },
    {
        "id": 16,
        "name": "Fractional / Non-Commutative Haemers H_f^F",
        "mechanism": "Fractional / non-commutative Haemers H_f^F over fields, skew fields / division rings and II_1 von Neumann factors; k-block fitting matrices; submodular polymatroid LP over all 2^7 subsets.",
        "closure": "Exact 6-line submodularity proof + k=2 realization: H_f(C5)=5/2, H_f(C7)=7/2, H_f(C9)=9/2, H_f(C7bar)>=7/3 over every field, division ring and II_1 factor; locked at 3.5 > vartheta(C7).",
        "core": [
            "fractional haemers",
            "non-commutative haemers",
            "noncommutative haemers",
            "haemers",
            "submodular",
            "polymatroid",
            "submodular dimension",
            "division ring",
            "skew field",
            "von neumann factor",
            "ii_1",
            "k-block",
            "fitting matrix",
            "h_f",
        ],
        "supporting": [
            "submodularity",
            "2^7 subsets",
            "fitting matrices",
            "non-commutative rank",
            "k=2 block",
        ],
        "required_burden": "Name the closed assumption broken: exhibit a rank/dimension measure outside submodular polymatroids (or prove a non-submodular fractional Haemers) that drops below 3.5 on C7.",
    },
    {
        "id": 17,
        "name": "Single-Kernel L^{2q} Holder & Codim-1 Bohr vartheta_bias",
        "mechanism": "Single-kernel L^{2q} Holder inequalities for K(e)=(I+eA_C7)^{tensor d} and codim-1 Bohr-bias vartheta_bias / induced H(chi,S).",
        "closure": "L^{2q} Holder lower bound <= flat-random baseline for all q (q=inf: 0.999992x); single-mode vartheta_bias at gamma=0.68 has ratio 1.000000 (d=1,2,3) and at gamma=1.00 climbs 0.492 -> 0.692 -> 0.863 -> 1.000; a single kernel is blind to flat B_{>=1} spectra.",
        "core": [
            "l^{2q}",
            "l^{2q} holder",
            "l2q",
            "codim-1",
            "codim 1",
            "bohr bias",
            "bohr-bias",
            "vartheta_bias",
            "single-kernel",
            "single kernel",
            "single-mode",
            "bohr set",
            "bohr-set",
            "heavy mode",
            "heavy-mode",
        ],
        "supporting": [
            "holder",
            "hoelder",
            "bohr",
            "bias",
            "hyperplane restriction",
            "coset",
            "fourier restriction",
            "gamma",
        ],
        "required_burden": "Name the closed assumption broken: go beyond a single kernel or a codim-1 Bohr restriction to control the flat B_{>=1} bulk modes uniformly in d.",
    },
    {
        "id": 18,
        "name": "Multi-Mode Bohr-Set Dichotomy",
        "mechanism": "Multi-mode / full-rank (r=d) Bohr-set heavy-mode analysis on d=4..7 record codes; r=2 Bohr-bias SDP; Fourier-flattening 1-swap search.",
        "closure": "Blocked without an Inverse Theorem ruling out flat-spectrum independent sets at (vartheta-epsilon)^d: full-rank r=2 bias drops vartheta (3.244/dim at gamma=0.50, 3.181/dim at gamma=0.65); some record codes flatten (d=4 M=95 max|xhat|=0.2987, L4=0.6389) and b=1 mass drops 63.4% -> 24.2% (d=4..7); no quasi-random upper bound exists.",
        "core": [
            "multi-mode",
            "multimode",
            "full-rank",
            "full rank",
            "inverse theorem",
            "bohr-set dichotomy",
            "bohr set dichotomy",
            "heavy modes",
            "heavy-mode analysis",
            "quasi-random",
            "quasirandom",
            "flat-spectrum",
            "flat spectrum",
            "fourier-flattening",
            "1-swap",
        ],
        "supporting": [
            "bohr",
            "record code",
            "rank d/d",
            "max|xhat|",
            "dichotomy",
            "bias sdp",
            "flat spectrum independent",
        ],
        "required_burden": "Name the closed assumption broken: supply the missing global inverse / quasi-random theorem (or a mechanism that rules out flat-spectrum independent sets at (vartheta-epsilon)^d for all d).",
    },
    {
        "id": 19,
        "name": "2^d-Cube Hole-Counting / Parity Defect",
        "mechanism": "2^d-cube packing I+{0,1}^d with hole set U = Z_7^d \\ (I+{0,1}^d), line-parity defect counting.",
        "closure": "Asymptotically dead: at vartheta(C7)^d the covered fraction is (2*vartheta/7)^d = (0.947905)^d -> 0, so |U|/7^d -> 1; any Omega(7^{d-1}) defect bound cannot beat 3.5 (1-D parity proves alpha(C7^2)=10 via |U|>=9 only).",
        "core": [
            "2^d-cube",
            "2^d cube",
            "hole-counting",
            "hole counting",
            "parity defect",
            "hole set",
            "disjoint cube packing",
            "cube packing",
            "covered fraction",
            "line parity",
        ],
        "supporting": [
            "hole",
            "2^d",
            "subcube packing",
            "parity",
            "defect",
            "u = z_7^d",
        ],
        "required_burden": "Name the closed assumption broken: give a parity / hole-defect bound that survives the covered-fraction collapse (2*vartheta/7)^d -> 0 and beats 3.5.",
    },
    {
        "id": 20,
        "name": "l_infinity & Degree-2 / Shor Optimal-Face Booleanity",
        "mechanism": "l_infinity (max x_0) LP, degree-2 Shor / PSD optimal-face Booleanity, and diag union E PSD kernels on the optimal face P_d(vartheta).",
        "closure": "l_infinity fails by d=3 (max x_0 climbs 0.6039 -> 0.7888 -> 1.0000); exact SDP on C7^2 gives 0.5932 at vartheta but 1.0000 at rho=3.26; degree-2 Shor lifts sum x_v^2 -> Tr(Y)=sum x_v (ratio 1.000); no degree-2 / Shor SDP or diag union E PSD kernel can certify Phi_d<1 (needs degree-4 / Lasserre-2).",
        "core": [
            "l_infinity",
            "l-infinity",
            "max x_0",
            "max x0",
            "shor",
            "rlt",
            "degree-2",
            "degree 2",
            "optimal-face",
            "optimal face",
            "booleanity",
            "diag union e",
            "psd kernel",
            "x^t a x",
        ],
        "supporting": [
            "quadratic lifting",
            "phi_d",
            "psi_d",
            "e_edge",
            "trace lift",
            "sdp lifting",
            "booleanity gap",
            "linfinity",
        ],
        "required_burden": "Name the closed assumption broken: go beyond degree-2 moments (e.g. degree-4 / 3-point constraints) and certify Phi_d<1 for d>=4 without collapsing to the d<=3 LP/SDP relaxation.",
    },
    {
        "id": 21,
        "name": "Pure g-Parseval Water-Filling",
        "mechanism": "Pure g-Parseval water-filling on Fourier modes with weights w(chi)=prod 4 cos^2(pi chi_j/7), Var(g) bound B_d, and |xhat(chi)|^2<=1, dropping physical positivity x>=0.",
        "closure": "Var(g) is exact and gives B_d ~ (2*7/vartheta)^d = 4.22^d; dropping x>=0 lets water-filling saturate high-b modes where w(chi) -> 0.198^d. It certifies C7^1 (Phi_1<=0.506041) then blows up: Phi_2<=1.5225, Phi_3<=8.3857, d->inf rate 6.2526 vs 2.1099.",
        "core": [
            "water-filling",
            "water filling",
            "g-parseval",
            "g parseval",
            "weighted parseval",
            "weights w(chi)",
            "var(g)",
            "b_d",
            "w(chi)",
            "4 cos^2",
            "high-b modes",
        ],
        "supporting": [
            "parseval",
            "waterfill",
            "mode weight",
            "fourier weight",
            "trigonometric polynomial",
        ],
        "required_burden": "Name the closed assumption broken: keep physical positivity x>=0 inside a Parseval / water-filling bound so that high-b modes with w(chi) -> 0.198^d cannot absorb the budget.",
    },
    {
        "id": 22,
        "name": "Naive 3-Point S_3-Efficiency & Macroscopic B_0 Leakage",
        "mechanism": "Naive 3-point cubic Booleanity Phi_d^(3), phase-coherence S_3/S_3,abs efficiency, and (h_{B>=1}*h_{B>=1}) B_0-leakage on record codes.",
        "closure": "Raw phase-frustration bounds fail because S_3,abs outgrows S_3,tot exponentially: on P_d(vartheta) Phi_d^(3) shrinks 0.250 -> 0.202 -> 0.169 (eff=0.289 at d=3), while the real d=7 code hits 100% of S_3 with eff=0.1003 (10x S3_abs surplus); zero-phase B_0-leakage decays as (5/7)^d -> 0 (8.8% at d=7); actual codes use 1.75-2.05% B_0 mass.",
        "core": [
            "s_3-efficiency",
            "s_3 efficiency",
            "s3 efficiency",
            "phase coherence",
            "phase-coherence",
            "phase frustration",
            "cubic booleanity",
            "phi_d^(3)",
            "phi_d(3)",
            "b_0 leakage",
            "b_0-leakage",
            "b0 leakage",
            "b_0 mass",
            "3-point efficiency",
        ],
        "supporting": [
            "s_3",
            "s3",
            "phase",
            "leakage",
            "3-point",
            "three-point",
            "cubic",
            "b_0",
        ],
        "required_burden": "Name the closed assumption broken: control the exponentially larger S_3,abs phase surplus (or the B_0 leakage on actual codes) rather than assuming naive 3-point efficiency transfers to d>=4.",
    },
    {
        "id": 23,
        "name": "Non-Convex Schatten-p Quasi-Norm (0 < p < 1) on Fitting Matrices",
        "mechanism": "Non-convex Schatten-p quasi-norm (0 < p < 1) on symmetric, non-symmetric and k=2 block fitting matrices, normalized ||A||_{S_p}^p/k.",
        "closure": "Weyl's inequality (sum sigma_j >= 7k) plus exp107 (rank >= 3.5k) locks ||A||_{S_p}^p/k >= 3.5 > vartheta(C7) for all p>0: C5 min 3.348 (p=0.20), C7 k=1 min 5.166 (p=0.35), C7 k=2 min 5.006 (p=0.50).",
        "core": [
            "quasi-norm",
            "quasinorm",
            "schatten-p",
            "schatten p",
            "non-convex schatten",
            "weyl's inequality",
            "weyl inequality",
            "0 < p < 1",
            "0<p<1",
            "fitting matrices",
            "non-convex",
        ],
        "supporting": [
            "schatten",
            "singular value",
            "p<1",
            "nonconvex",
            "block fitting",
            "fitting matrix",
        ],
        "required_burden": "Name the closed assumption broken: beat the Weyl+rank lower bound 3.5 (not just the C7 k=1 value 5.166) with a p in (0,1) fitting-matrix functional that stays strongly multiplicative.",
    },
    {
        "id": 24,
        "name": "Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors",
        "mechanism": "Biorthogonal cone-Bessel on L_{3,p} x L_{3,q} (p != 2) and the complete classification of M={=,~,/} scalar strong-product 3-tensor functors under Strassen F.",
        "closure": "Conic Bessel I-P_I in Pos(K) requires split faces (-> bar-chi_f); Peirce order sum e_i <= e requires symmetric self-dual cones (Koecher-Vinberg -> vartheta); idempotence of M forces 0-1 scalar functors (no signed cancellation); L_{3,p} Bessel ratio = 50.25 >> 1; only Clique3 (F=7.000) and P3 (F=6.349 / 6.366) exist.",
        "core": [
            "cone-bessel",
            "cone bessel",
            "biorthogonal cone",
            "l_{3,p}",
            "koecher-vinberg",
            "koecher vinberg",
            "peirce",
            "split faces",
            "idempotence",
            "scalar 3-tensor",
            "scalar three-tensor",
            "clique3",
            "p_3 (h2,h2,h3)",
        ],
        "supporting": [
            "self-dual cone",
            "symmetric cone",
            "scalar functor",
            "3-tensor functor",
            "strong-product",
            "projective norm",
            "ratio 50.25",
            "l_{3,p} x l_{3,q}",
        ],
        "required_burden": "Name the closed assumption broken: exhibit a non-scalar / Peirce-order-breaking cone or tensor functor that cancels signs and escapes the Clique3/P3 classification (F<7 on C7 with strong-product multiplicativity).",
    },
    {
        "id": 25,
        "name": "Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero",
        "mechanism": "Complete degree-2 moment LP: D_14^d x S_d-averaged RLT-2 (box, vertex x clique, clique x clique), Shor/PSD, exact edge=0 constraints for d=1..7.",
        "closure": "Base RLT-2 certifies Phi_1<=0.6039, Phi_2<=0.7677 (exact Q(s) dual), Phi_3<=0.9782; +C x C gives 0.5060, 0.6711, 0.9394; +edge=0 is infeasible for d=1,2,3; all three saturate at 1.000000 for d>=4 (d>=3 on rho=3.30). Certifying Phi_d<1 at d>=4 provably requires degree >= 3/4 moments.",
        "core": [
            "rlt-2",
            "rlt2",
            "rlt",
            "shor",
            "degree-2 moment",
            "degree 2 moment",
            "edge=0",
            "edge zero",
            "clique x clique",
            "box constraints",
            "averaged lp",
            "moment lp",
            "d_14^d",
        ],
        "supporting": [
            "degree-2",
            "degree 2",
            "sdp relaxation",
            "psd moment",
            "booleanity",
            "phi_1",
            "phi_4",
            "lift-and-project",
        ],
        "required_burden": "Name the closed assumption broken: go beyond degree-2 RLT/Shor moments (which saturate at 1.0 for d>=4) by exhibiting genuine degree-3/4 moment constraints or a non-SDP bound.",
    },
    {
        "id": 26,
        "name": "UOR Degree-4 Frame Superoperator & 2-Point Triangle/Subcube-alpha Cuts",
        "mechanism": "UOR degree-4 frame superoperator F_S=sum q_v q_v^T on Sym^2(R^{5^d}), Padberg triangle cuts, 1D/2D/3D subcube-alpha cuts, and 1D-fiber x 2^d-clique RLT cuts on the degree-2 pseudo-moment.",
        "closure": "F_I <= I_{D_2} can never beat vartheta(C7)^d: by the Schur product theorem G^{circ 2} is itself an orthonormal representation (G_edge=0.555 -> 0.308); uniform lambda_max(F_x)=0.7659^d -> 0; at d=4 every 2-point cut (cliques, triangles, odd holes, subcube-alpha) is slack (pseudo-moment fiber sums (1.513,4.472,17.307)c vs (3,10,33)c); Phi_4=Phi_5=Phi_6=1.000000; needs true 3-point PSD moments M^(0)_{vw} >= 0.",
        "core": [
            "frame superoperator",
            "uor",
            "degree-4 frame",
            "sym^2",
            "svec",
            "triangle cut",
            "padberg",
            "subcube-alpha",
            "subcube alpha",
            "odd hole",
            "schur product",
            "g^{circ 2}",
            "g^circ2",
            "fiber x clique",
            "2-point cut",
        ],
        "supporting": [
            "degree-4",
            "degree 4",
            "triangle inequality",
            "subcube",
            "frame",
            "lambda_max",
            "2-point",
            "3-point",
            "three-point",
        ],
        "required_burden": "Name the closed assumption broken: move beyond 2-point cuts / degree-4 frame bounds to genuine 3-point PSD moments M^(0)_{vw} >= 0 (or a non-SDP mechanism).",
    },
    {
        "id": 27,
        "name": "Fixed-Level Terwilliger / Lasserre-k Hierarchy",
        "mechanism": "Fixed-level Terwilliger / Lasserre-k SDP with full H_0-reduced 3-point blocks; (E^d)-only block comparison; conditioning on k-1=O(1) vertices.",
        "closure": "Asymptotic fixed-level kill: conditioning on k-1 vertices deletes at most (k-1)3^d of the 7^d vertices; vertex-transitivity gives vartheta(Nbar(0)) >= (1-(3/7)^d)vartheta(C7)^d, so vartheta_k(C7^d)/vartheta(C7)^d >= 1-O(k(3/7)^d) -> 1 and lim_d vartheta_k^{1/d}=vartheta(C7)=3.317667. Finite-d ratios climb 0.9043 -> 0.9321 -> 0.9620 -> 1.0000; (E^d) alone equals vartheta^d.",
        "core": [
            "fixed-level",
            "fixed level",
            "terwilliger",
            "lasserre",
            "lasserre-k",
            "lasserre k",
            "hierarchy",
            "3-point sdp",
            "theta_3",
            "vartheta_3",
            "h_0-reduced",
            "schur-weyl",
            "level-k",
            "level k",
            "moment hierarchy",
        ],
        "supporting": [
            "sdp",
            "3-point",
            "three-point",
            "conditioning",
            "vertex-transitivity",
            "block diagonal",
            "symmetry-reduced",
        ],
        "required_burden": "Name the closed assumption broken: escape fixed-level O(1)-vertex conditioning (the level k must grow with d, or use a genuinely non-hierarchical mechanism) and show liminf < vartheta(C7).",
    },
    {
        "id": 28,
        "name": "C7^2 Rank-11 / Catalytic Haemers, UPB Separability, Signed Tropical Hyperfield, & Lee-Yang Zeros",
        "mechanism": "C7^2 rank-11 / catalytic Haemers, product-state UPB separability, signed tropical hyperfield rank, and exact independence-polynomial Lee-Yang zeros.",
        "closure": "Bukh-Cox multiplicativity of H_f^F forces minrk_F(C7^2)>=12.25 -> >=13 over every field, killing rank-11 / catalytic Haemers (>=3.5); P_x is trivially separable for x>=0 while I-P_I is bound-entangled already on C5^2 (Pentagon UPB); signed tropical rank of I_4 <=3 (fails Gate 1); real-rooted Z(C7^2,x) gives only Turan-type lower bounds.",
        "core": [
            "catalytic haemers",
            "catalytic",
            "rank-11",
            "rank 11",
            "upb",
            "separability",
            "bound-entangled",
            "bound entangled",
            "signed tropical",
            "tropical hyperfield",
            "tropical rank",
            "lee-yang",
            "lee yang",
            "real-rooted",
            "real rooted",
            "independence polynomial",
            "bukh-cox",
            "bukh cox",
            "pentagon upb",
        ],
        "supporting": [
            "minrank",
            "complex roots",
            "catalytic rank",
            "tensor rank",
            "product state",
            "product-state",
            "separable",
            "i_10=980",
        ],
        "required_burden": "Name the closed assumption broken: give a rank / catalytic / separability / tropical certificate that does not obey Bukh-Cox multiplicativity (minrank < 13 on C7^2) or convert real-rootedness into an upper bound on alpha.",
    },
]

# ---------------------------------------------------------------------------
# The 5 auto-rejected families (exact family strings from exclusion_buckets.json)
# ---------------------------------------------------------------------------

_RAW_FAMILIES = [
    {
        "family": "any fixed-level Lasserre/Terwilliger SDP",
        "short_id": "F1",
        "related_buckets": [27, 25, 26],
        "mechanism": "Any fixed-level Lasserre / Terwilliger SDP hierarchy on C7^{boxtimes d} (including H_0-reduced 3-point blocks, theta_k, or averaged moment matrices).",
        "closure": "Fixed-level kill: conditioning on k-1=O(1) vertices deletes at most (k-1)3^d of 7^d; vertex-transitivity gives vartheta_k(C7^d)/vartheta(C7)^d >= 1-O(k(3/7)^d) -> 1, so lim_d vartheta_k^{1/d}=vartheta(C7)=3.317667 for every fixed k (map Bucket 27; finite-d ratios 0.9043 -> 1.0000).",
        "core": [
            "fixed-level lasserre",
            "fixed level lasserre",
            "fixed-level terwilliger",
            "fixed level terwilliger",
            "lasserre/terwilliger",
            "terwilliger sdp",
            "lasserre sdp",
            "lasserre hierarchy",
            "terwilliger hierarchy",
            "theta_k",
            "vartheta_k",
            "level-k sdp",
            "fixed-level sdp",
            "fixed level sdp",
        ],
        "supporting": [
            "lasserre",
            "terwilliger",
            "hierarchy",
            "theta_3",
            "vartheta_3",
            "3-point sdp",
            "moment hierarchy",
            "fixed-level",
        ],
        "required_burden": "Name the closed assumption broken: explain how the method escapes fixed-level O(1)-vertex conditioning (e.g. level growing with d or non-hierarchical), not merely a larger constant k.",
    },
    {
        "family": "any l2/Hilbert norm",
        "short_id": "F2",
        "related_buckets": [3, 13, 15, 17, 24],
        "mechanism": "Any l2 / Hilbert-space norm or Hilbert-space PSD relaxation (orthonormal representations, Gram matrices, Lovasz theta, Bombieri/Frobenius, Renyi continuum, contractive l2 projections).",
        "closure": "All contractive l2 projections are Hermitian -> vartheta; Bombieri norm = Frobenius on Sym^d; vartheta_alpha >= vartheta; non-symmetric ||M||_2 and numerical radius symmetrize via (M+M^dagger)/2 back to vartheta (map Buckets 3, 13, 15, 17, 24).",
        "core": [
            "l2 norm",
            "l2-norm",
            "l_2 norm",
            "hilbert norm",
            "hilbert-space norm",
            "hilbert space norm",
            "hilbert space",
            "hilbert-space",
            "psd relaxation",
            "positive semidefinite relaxation",
            "orthonormal representation",
            "orthogonal representation",
            "gram matrix",
            "lovasz theta",
            "bombieri",
            "frobenius norm",
            "contractive l2",
        ],
        "supporting": [
            "l2",
            "l_2",
            "hilbert",
            "psd",
            "eigenvalue",
            "spherical",
            "unit vectors",
            "lovasz",
        ],
        "required_burden": "Name the closed assumption broken: exhibit a non-Hermitian / non-l2 ingredient that avoids symmetrization to vartheta (not merely a reparametrization of an orthonormal representation).",
    },
    {
        "family": "any field/submodular Haemers rank",
        "short_id": "F3",
        "related_buckets": [2, 16, 28],
        "mechanism": "Any field / submodular / fractional Haemers rank (H_f^F over F, skew fields, division rings, II_1 factors, submodular polymatroid dimension, clique-fitting rank).",
        "closure": "H_f^F(C7)=7/2 over every field / characteristic / division ring / II_1 factor; exact submodularity proof + k=2 realization; Bukh-Cox multiplicativity; locked at 3.5 > vartheta(C7) (map Buckets 2, 16, 28).",
        "core": [
            "field haemers",
            "submodular haemers",
            "fractional haemers",
            "haemers rank",
            "submodular rank",
            "submodular dimension",
            "polymatroid",
            "skew field",
            "division ring",
            "von neumann factor",
            "clique-fitting",
            "clique fitting",
            "submodular",
            "minrank",
            "field rank",
            "rank over f",
            "rank over every field",
        ],
        "supporting": [
            "haemers",
            "cvz",
            "nullcone",
            "catalytic",
            "rank over a field",
            "rank over f_q",
        ],
        "required_burden": "Name the closed assumption broken: exhibit a rank / dimension that is not a field or submodular polymatroid rank and prove it drops below 3.5 on C7 while remaining multiplicative.",
    },
    {
        "family": "any degree-2 RLT/Shor LP",
        "short_id": "F4",
        "related_buckets": [20, 25],
        "mechanism": "Any degree-2 RLT / Shor LP/SDP (second-level lift-and-project, quadratic moments, PSD kernel on diag union E).",
        "closure": "Degree-2 Shor lifts sum x_v^2 -> Tr(Y)=sum x_v (ratio 1.000); no degree-2 moment LP (even all RLT-2 + PSD + exact edge=0) can certify Phi_d<1 for d>=4: base RLT-2, +C x C and +edge=0 all saturate at 1.000000 (map Buckets 20, 25).",
        "core": [
            "degree-2 rlt",
            "degree 2 rlt",
            "rlt-2",
            "rlt2",
            "degree-2 shor",
            "degree 2 shor",
            "shor lp",
            "shor sdp",
            "degree-2 moment",
            "degree 2 moment",
            "second-level",
            "quadratic lift",
            "diag union e",
            "psd kernel",
            "x^t a x",
        ],
        "supporting": [
            "rlt",
            "shor",
            "degree-2",
            "degree 2",
            "lift-and-project",
            "moment lp",
            "sdp relaxation",
            "quadratic",
        ],
        "required_burden": "Name the closed assumption broken: add genuine degree-3/4 moments or a non-SDP bound; a reweighted degree-2 RLT/Shor LP still saturates at 1.0 for d>=4.",
    },
    {
        "family": "any scalar 3-tensor functor",
        "short_id": "F5",
        "related_buckets": [8, 14, 24],
        "mechanism": "Any scalar strong-product 3-tensor functor (Clique3, P3(h2,h2,h3), T_G^(3)(c), 0-1 scalar triangle tensors, projective tensor norms) evaluated by Strassen F.",
        "closure": "Only two non-trivial scalar 3-tensor functors exist: Clique3 (h2,h2,h2) gives F=7.000; P3 (h2,h2,h3) gives F=6.349 on C7 / 6.366 on C7bar; idempotence forces 0-1 scalar functors (no signed cancellation); off-diagonal edge entries cannot cancel the (i,i,i) diagonal; ||T||_pi >= n (map Buckets 8, 14, 24).",
        "core": [
            "scalar 3-tensor",
            "scalar three-tensor",
            "3-tensor functor",
            "three-tensor functor",
            "strong-product 3-tensor",
            "strong product 3-tensor",
            "t_g^(3)",
            "clique 3-tensor",
            "clique 3 tensor",
            "clique3",
            "projective norm",
            "f_{1/3}",
            "f_(1/3,1/3,1/3)",
            "scalar tensor functor",
        ],
        "supporting": [
            "3-tensor",
            "tensor functor",
            "projective tensor",
            "strassen",
            "p_3",
            "tensor norm",
            "clique tensor",
            "3-tensor functor",
        ],
        "required_burden": "Name the closed assumption broken: exhibit a non-scalar 3-tensor functor (or a signed/phase cancellation of the (i,i,i) diagonal) that is strong-product multiplicative and yields F<7 on C7.",
    },
]

# ---------------------------------------------------------------------------
# Text normalization and signature matching
# ---------------------------------------------------------------------------

_NEGATION_PHRASES = (
    "not ",
    "not-",
    "no ",
    "without ",
    "unlike ",
    "instead of ",
    "rather than ",
    "beyond ",
    "avoid ",
    "avoids ",
    "avoiding ",
    "escape ",
    "escapes ",
    "escaping ",
    "evade ",
    "evades ",
    "circumvent ",
    "versus ",
    "vs ",
    "vs. ",
    "anti-",
    "departs from ",
)


def normalize_text(text: str) -> str:
    """Lowercase + whitespace/unicode-dash normalization used for all matching."""
    if not isinstance(text, str):
        return ""
    s = text.lower()
    for a, b in (
        ("\u2019", "'"),
        ("\u2018", "'"),
        ("\u201c", '"'),
        ("\u201d", '"'),
        ("\u2013", "-"),
        ("\u2014", "-"),
        ("\u2212", "-"),
        ("\u2192", "->"),
        ("\u21a6", "->"),
        ("\u2297", " boxtimes "),
        ("\u00d7", " x "),
        ("\u03d5", "phi"),
        ("\u03c6", "phi"),
        ("\u03b8", "theta"),
        ("\u03a8", "psi"),
        ("\u03c8", "psi"),
    ):
        s = s.replace(a, b)
    s = re.sub(r"\s+", " ", s)
    return s.strip()


def _phrase_regex(phrase: str) -> re.Pattern[str]:
    if re.fullmatch(r"[a-z0-9_]+", phrase):
        return re.compile(r"(?<![a-z0-9_])" + re.escape(phrase) + r"(?![a-z0-9_])")
    return re.compile(re.escape(phrase))


def _is_negated(text: str, start: int) -> bool:
    """Heuristic: is the match at ``start`` preceded by a negation cue?

    Deliberately conservative: a direct ``non-`` prefix or a cue within 35
    characters with no sentence terminator in between.  Technical compounds
    such as ``non-convex schatten`` or ``non-commutative haemers`` are NOT
    treated as negations of the later token because the cue must occur in the
    short window immediately before the match.
    """
    prefix = text[max(0, start - 4):start]
    if prefix in ("non-", "non ", "non"):
        return True
    window = text[max(0, start - 45):start]
    for cue in _NEGATION_PHRASES:
        idx = window.rfind(cue)
        if idx != -1:
            between = window[idx + len(cue):]
            if len(between) <= 35 and "." not in between and ";" not in between and "\n" not in between:
                return True
    return False


def _match_signatures(norm_text: str, signatures: list[str]) -> tuple[list[str], list[str]]:
    """Return (positive_matches, negated_mentions) for normalized signatures."""
    positive: list[str] = []
    negated: list[str] = []
    for sig in signatures:
        pat = _phrase_regex(sig)
        pos = [m.start() for m in pat.finditer(norm_text)]
        if not pos:
            continue
        if any(not _is_negated(norm_text, i) for i in pos):
            positive.append(sig)
        else:
            negated.append(sig)
    return positive, negated


# ---------------------------------------------------------------------------
# Rebuttal (novelty.why_not) analysis
# ---------------------------------------------------------------------------

_PLACEHOLDER_PATTERNS = (
    "replace with",
    "specific explanation of which closed assumption",
    "specific closed assumption/construction",
    "specific reason or",
    "fill in",
    "lorem ipsum",
    "placeholder",
    "tbd",
    "todo",
    "to be determined",
    "to be written",
    "insert here",
    "xxx",
    "n/a",
    "none of the above",
    "synthetic test object",
    "synthetic gate-test",
    "exists only to exercise",
)

_GENERIC_PHRASES = (
    "completely new",
    "entirely new",
    "brand new",
    "novel approach",
    "novel method",
    "new approach",
    "new method",
    "not a duplicate",
    "not duplicate",
    "no overlap",
    "not covered by",
    "not in any",
    "none of the closed buckets",
    "none of the closed",
    "different from all",
    "unlike any",
    "unrelated to",
    "does not fall under",
    "does not match any",
    "outside the exclusion",
    "outside the closed",
    "breaks new ground",
    "genuinely new",
    "fundamentally different",
    "not closed",
    "not one of",
    "all 28 buckets",
    "buckets 1-28",
    "unique mechanism",
    "novel mechanism",
    "new mechanism",
    "new construction",
    "not a closed bucket",
)

_BREAK_CUES = (
    "break",
    "breaks",
    "broken",
    "breaking",
    "relax",
    "relaxes",
    "relaxing",
    "relaxation of",
    "drop",
    "drops",
    "dropping",
    "remove",
    "removes",
    "removing",
    "escape",
    "escapes",
    "escaping",
    "evade",
    "evades",
    "circumvent",
    "circumvents",
    "avoid",
    "avoids",
    "avoiding",
    "beyond",
    "instead of",
    "rather than",
    "unlike",
    "depart",
    "departs",
    "abandon",
    "abandons",
    "no longer",
    "bypass",
    "bypasses",
    "goes past",
    "go beyond",
    "exceeds",
    "not a",
    "not an",
    "not the",
    "neither",
    "non-",
    "asymmetric",
    "asymmetry",
    "signed",
    "cancellation",
    "cancel",
    "cancels",
    "higher-degree",
    "higher degree",
    "non-hierarchical",
    "non-hierarchical",
    "non-quadratic",
    "non-sdp",
    "non-l2",
    "non-hermitian",
    "non-commutative",
    "grows with d",
    "grow with d",
    "level grows",
    "growing level",
    "genuine",
    "true 3-point",
    "true 4-point",
)

_EXTRA_ASSUMPTION_TERMS = (
    "closed assumption",
    "assumption",
    "nonnegativ",
    "positive semidefinite",
    "psd",
    "lasserre",
    "terwilliger",
    "fixed-level",
    "fixed level",
    "sdp",
    "hilbert",
    "l2",
    "l_2",
    "haemers",
    "rank",
    "submodular",
    "field",
    "degree-2",
    "degree 2",
    "quadratic",
    "rlt",
    "shor",
    "3-tensor",
    "tensor",
    "functor",
    "scalar",
    "frobenius",
    "bombieri",
    "symmetr",
    "signed",
    "diagonal",
    "clique",
    "bohr",
    "parseval",
    "water-filling",
    "fourier",
    "entrop",
    "chain rule",
    "ingleton",
    "shannon",
    "slice rank",
    "additive energy",
    "cauchy-schwarz",
    "schatten",
    "pinching",
    "bessel",
    "krein",
    "banach",
    "operator norm",
    "ando",
    "moment",
    "sos",
    "nullcone",
    "cvz",
    "projective",
    "hypercontract",
    "motzkin",
    "2^d-cube",
    "parity",
    "hole",
    "uor",
    "frame",
    "triangle",
    "subcube",
    "catalytic",
    "tropical",
    "lee-yang",
    "upb",
    "separable",
    "rank-11",
    "real-rooted",
    "hyperbolic",
    "lorentzian",
    "garding",
    "constraint",
    "conditioning",
    "moment",
    "kernel",
    "norm",
    "spectral",
    "slack",
    "positivity",
    "x>=0",
    "nonnegative",
)


# Distinctive mechanism vocabulary used to judge whether a why_not rebuttal
# actually names a closed assumption (as opposed to generic novelty prose).
_DISTINCTIVE_KEYWORDS = (
    "rank", "psd", "sdp", "sos", "rlt", "shor", "lasserre", "terwilliger",
    "haemers", "bessel", "schatten", "parseval", "bohr", "fourier", "entropy",
    "entropic", "ingleton", "shannon", "gowers", "krein", "banach", "ando",
    "garding", "lorentzian", "bombieri", "lovasz", "renyi", "schrijver",
    "szegedy", "delsarte", "cvz", "nullcone", "minrank", "catalytic", "tropical",
    "upb", "frame", "svec", "uor", "padberg", "motzkin", "holder", "hoelder",
    "codim", "bias", "pinching", "submodular", "polymatroid", "skew",
    "quasi-norm", "quasinorm", "hypercontractivity", "leakage", "parity",
    "moment", "tensor", "functor", "semidefinite", "orthonormal", "gram",
    "eigenvalue", "booleanity", "hierarchy", "slack", "nonnegative", "diagonal",
    "asymmetric", "signed", "phase", "clique", "volume", "chain-rule",
    "chain rule", "water-filling", "water filling", "inverse theorem",
    "quasirandom", "quasi-random", "flat-spectrum", "flat spectrum", "hole",
    "subcube", "triangle", "cubic", "hessian", "projective", "injective",
    "oblique", "idempotent", "operator norm", "spectral", "kernel", "norm",
    "positivity", "copositive", "hyperbolic", "symmetry", "symmetric",
    "symmetrize", "symmetrization", "nonsymmetric", "non-symmetric",
    "non-hermitian", "non-convex", "conditioning", "vertex-transitivity",
    "fixed-level", "fixed level", "degree-2", "degree 2", "degree-4",
    "degree 4", "3-point", "three-point", "3-tensor", "three-tensor", "l2",
    "l_2", "hilbert-space", "hilbert space", "riesz", "thorin", "croot", "pach",
    "sawin", "tao", "bukh", "cox", "koecher", "vinberg", "peirce", "weyl",
    "turan", "pentagon", "motzkin-straus", "bargmann", "gauge", "clique-fitting",
)


def _all_distinctive_terms() -> list[str]:
    terms: set[str] = set(normalize_text(k) for k in _DISTINCTIVE_KEYWORDS)
    for b in _RAW_BUCKETS:
        for s in b["core"] + b["supporting"]:
            terms.add(normalize_text(s))
    for f in _RAW_FAMILIES:
        for s in f["core"] + f["supporting"]:
            terms.add(normalize_text(s))
    return sorted(t for t in terms if t)


def _all_assumption_terms() -> list[str]:
    terms: set[str] = set(_ASSUMPTION_DISTINCTIVE_TERMS)
    terms.update(normalize_text(t) for t in _EXTRA_ASSUMPTION_TERMS)
    return sorted(t for t in terms if t)


_ASSUMPTION_DISTINCTIVE_TERMS = _all_distinctive_terms()
_ASSUMPTION_TERMS = _all_assumption_terms()


def _term_present(norm_text: str, term: str) -> bool:
    nt = normalize_text(term)
    if not nt:
        return False
    if re.fullmatch(r"[a-z0-9_]+", nt):
        return bool(re.search(r"(?<![a-z0-9_])" + re.escape(nt) + r"(?![a-z0-9_])", norm_text))
    return nt in norm_text


def _find_terms(norm_text: str, terms) -> list[str]:
    found = []
    for t in terms:
        if _term_present(norm_text, t):
            found.append(t)
    return found


# Concrete "broken assumption" constructions. Pure novelty language such as
# "breaks new ground" or "unlike Bucket 27" deliberately does NOT match.
_STRONG_BREAK_PATTERNS = (
    r"\bbreak(?:s|ing|broken)?\b[^.;]{0,70}\b(?:assumption|condition|conditioning|symmetry|requirement|constraint|barrier|restriction|bound|limit|premise|hypothesis|property|monotonicity|convexity|positivity)\b",
    r"\b(?:relax(?:es|ed|ing)?|drop(?:s|ped|ping)?|remove(?:s|d|ing)?|avoid(?:s|ed|ing)?|escape(?:s|d|ing)?|evade(?:s|d|ing)?|circumvent(?:s|ed|ing)?|bypass(?:es|ed|ing)?|violat(?:e|es|ed|ing))\b[^.;]{0,55}\b(?:assumption|condition|conditioning|symmetry|requirement|constraint|positivity|nonnegativity|convexity|fixed-level|fixed level|degree-2|degree 2|quadratic|lasserre|terwilliger|haemers|psd|sdp|hilbert|l2|l_2|norm|rank|hierarchy|tensor|functor|moment|parseval|bohr|diagonal|slot|b_0|phase|slack|closed|kernel|polymatroid|submodular|sos|rlt|shor|booleanity)\b",
    r"\b(?:instead of|rather than|beyond|not (?:a|an|the)|without|no longer|departs? from|abandons?)\b[^.;]{0,50}\b(?:sdp|lp|relaxation|norm|rank|hierarchy|functor|tensor|moment|degree-2|degree 2|degree-4|degree 4|lasserre|terwilliger|haemers|psd|hilbert|l2|l_2|parseval|bohr|fixed-level|fixed level|quadratic|sos|sum-of-squares|rlt|shor|kernel|polymatroid|submodular|conditioning|constraint|assumption|closed)\b",
    r"\b(?:non-?hierarchical|non-?quadratic|non-?sdp|non-?l2|non-?hermitian|non-?symmetric|higher-?degree|signed|asymmetric|asymmetry|level grows|grows? with d|growing level|growing with d|true 3-point|true 4-point|beyond fixed level|beyond degree-2|beyond degree 2|beyond lasserre|beyond terwilliger|beyond vartheta)\b",
    r"\b(?:assumption|condition|conditioning|requirement|constraint|symmetry|barrier|restriction)\b[^.;]{0,35}\b(?:is |are )?(?:broken|relaxed|dropped|removed|violated|escaped|avoided|bypassed)\b",
)
_STRONG_BREAK_RES = tuple(re.compile(p) for p in _STRONG_BREAK_PATTERNS)


def analyze_rebuttal(manifest: dict) -> dict:
    """Analyze novelty.why_not_any_closed_bucket and closest_buckets."""
    novelty = manifest.get("novelty")
    flags: list[str] = []
    analysis: dict = {
        "novelty_present": isinstance(novelty, dict),
        "closest_buckets_raw": None,
        "closest_buckets": [],
        "closest_buckets_valid": False,
        "why_not_present": False,
        "why_not_text": None,
        "why_not_length": 0,
        "why_not_boilerplate": False,
        "why_not_boilerplate_reasons": [],
        "break_cues": [],
        "concrete_break_patterns": [],
        "assumption_terms": [],
        "distinctive_terms": [],
        "bucket_mentions": [],
        "family_mentions": [],
        "has_bucket_or_family_mention": False,
        "plausible_broken_assumption": False,
        "specificity_score": 0.0,
        "flags": flags,
    }
    if not isinstance(novelty, dict):
        flags.append("novelty_missing_or_invalid")
        flags.append("closest_buckets_missing_or_invalid")
        flags.append("why_not_missing")
        analysis["why_not_boilerplate"] = True
        analysis["why_not_boilerplate_reasons"] = ["novelty object missing"]
        return analysis

    raw_closest = novelty.get("closest_buckets")
    analysis["closest_buckets_raw"] = raw_closest
    closest_valid = (
        isinstance(raw_closest, list)
        and len(raw_closest) > 0
        and all(isinstance(x, int) and not isinstance(x, bool) and 1 <= x <= 28 for x in raw_closest)
    )
    analysis["closest_buckets_valid"] = bool(closest_valid)
    if closest_valid:
        analysis["closest_buckets"] = list(raw_closest)
        if len(set(raw_closest)) != len(raw_closest):
            flags.append("closest_buckets_duplicates")
    else:
        flags.append("closest_buckets_missing_or_invalid")

    why = novelty.get("why_not_any_closed_bucket")
    if why is None:
        for alt in ("why_not_closed", "why_not", "why_not_any_closed"):
            if alt in novelty:
                why = novelty.get(alt)
                break
    if not isinstance(why, str) or not why.strip():
        flags.append("why_not_missing")
        analysis["why_not_boilerplate"] = True
        analysis["why_not_boilerplate_reasons"] = ["why_not missing or empty"]
        return analysis

    analysis["why_not_present"] = True
    analysis["why_not_text"] = why
    analysis["why_not_length"] = len(why.strip())
    norm = normalize_text(why)

    if analysis["why_not_length"] < 40:
        flags.append("why_not_too_short")

    # 1. Placeholder / template detection.
    bogus_reasons: list[str] = []
    for pat in _PLACEHOLDER_PATTERNS:
        if pat in norm:
            bogus_reasons.append(f"placeholder:{pat}")

    # 2. Generic boilerplate phrases.
    generic_hits = [p for p in _GENERIC_PHRASES if p in norm]
    break_hits = [b for b in _BREAK_CUES if b in norm]
    distinctive_hits = _find_terms(norm, _ASSUMPTION_DISTINCTIVE_TERMS)
    assumption_hits = _find_terms(norm, _ASSUMPTION_TERMS)
    concrete_patterns = [p for p, rx in zip(_STRONG_BREAK_PATTERNS, _STRONG_BREAK_RES) if rx.search(norm)]
    concrete_break = bool(concrete_patterns)
    analysis["break_cues"] = break_hits
    analysis["concrete_break_patterns"] = concrete_patterns
    analysis["assumption_terms"] = assumption_hits
    analysis["distinctive_terms"] = distinctive_hits

    # Bucket/family mentions by name or distinctive core signature.
    bucket_mentions = []
    for b in _RAW_BUCKETS:
        bname = normalize_text(b["name"])
        if bname and bname in norm:
            bucket_mentions.append(b["id"])
            continue
        if re.search(r"bucket\s*#?\s*" + str(b["id"]) + r"(?![0-9])", norm):
            bucket_mentions.append(b["id"])
            continue
    analysis["bucket_mentions"] = bucket_mentions
    fam_mentions = []
    for f in _RAW_FAMILIES:
        fname = normalize_text(f["family"])
        if fname and fname in norm:
            fam_mentions.append(f["family"])
    analysis["family_mentions"] = fam_mentions
    analysis["has_bucket_or_family_mention"] = bool(bucket_mentions or fam_mentions)

    # 3. Is there an actual "broken assumption" statement, not just novelty
    #    language or name-dropping?
    distinctive_count = len(distinctive_hits)
    has_ref = bool(bucket_mentions or fam_mentions)

    # Boilerplate: placeholders, too-short text, generic novelty language
    # without a concrete broken-assumption construction, or no closed-mechanism
    # vocabulary at all.
    if bogus_reasons:
        boilerplate = True
    elif analysis["why_not_length"] < 40:
        boilerplate = True
        bogus_reasons.append("too_short_vacuous")
    elif distinctive_count == 0 and not has_ref:
        boilerplate = True
        bogus_reasons.append("no_closed_assumption_or_bucket_reference")
    elif generic_hits and not concrete_break:
        boilerplate = True
        bogus_reasons.append("generic_boilerplate:" + generic_hits[0])
    elif distinctive_count == 0 and not concrete_break:
        boilerplate = True
        bogus_reasons.append("no_closed_mechanism_terms")
    else:
        boilerplate = False

    analysis["why_not_boilerplate"] = bool(boilerplate)
    analysis["why_not_boilerplate_reasons"] = bogus_reasons
    if boilerplate:
        flags.append("why_not_boilerplate")

    # 4. Plausibility of the claimed break: must contain a concrete
    #    broken-assumption construction AND name distinctive closed-mechanism
    #    vocabulary (or a bucket/family).
    plausible = (
        not boilerplate
        and analysis["why_not_length"] >= 40
        and concrete_break
        and distinctive_count >= 1
        and (has_ref or distinctive_count >= 2)
    )
    analysis["plausible_broken_assumption"] = bool(plausible)
    if not plausible and not boilerplate:
        flags.append("why_not_lacks_specific_broken_assumption")

    # 5. Specificity 0..1.
    len_part = min(1.0, analysis["why_not_length"] / 160.0)
    term_part = min(1.0, distinctive_count / 4.0)
    break_part = 1.0 if concrete_break else min(0.5, len(break_hits) / 4.0)
    ref_part = 1.0 if has_ref else 0.0
    score = 0.25 * len_part + 0.30 * term_part + 0.25 * break_part + 0.20 * ref_part
    if boilerplate:
        score = min(score, 0.15)
    analysis["specificity_score"] = round(score, 4)
    return analysis


# ---------------------------------------------------------------------------
# Candidate text collection
# ---------------------------------------------------------------------------

def _flatten_manifest_text(obj, out: list[str], path: str = "") -> None:
    if isinstance(obj, str):
        out.append(obj)
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if k == "novelty":
                continue
            _flatten_manifest_text(v, out, f"{path}.{k}" if path else str(k))
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            _flatten_manifest_text(v, out, f"{path}[{i}]")


def _read_text_file(path: Path) -> str:
    try:
        return path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


def _discover_adjacent_text_files(manifest: dict, base_dir: Path) -> list[Path]:
    names: list[str] = []
    script = manifest.get("script")
    if isinstance(script, str) and script.strip():
        names.append(script)
    files = manifest.get("files")
    if isinstance(files, list):
        for f in files:
            if isinstance(f, str):
                names.append(f)
    for n in ("evaluate.py", "definitions.txt", "definitions.md", "definitions.py", "README.md"):
        names.append(n)
    found: list[Path] = []
    seen: set[str] = set()
    for name in names:
        p = (base_dir / name)
        try:
            key = str(p.resolve())
        except OSError:
            key = str(p)
        if key in seen:
            continue
        seen.add(key)
        if p.is_file() and p.suffix.lower() in TEXT_SUFFIXES:
            found.append(p)
    return found


def collect_audit_text(
    manifest: dict,
    *,
    base_dir: Path | None = None,
    extra_text: str = "",
    extra_text_sources: list[str] | None = None,
    auto_read_adjacent: bool = True,
) -> dict:
    """Collect all candidate technical text (never the novelty/why_not text)."""
    chunks: list[str] = []
    sources: list[dict] = []
    manifest_chunks: list[str] = []
    _flatten_manifest_text(manifest, manifest_chunks)
    manifest_text = "\n".join(manifest_chunks)
    chunks.append(manifest_text)
    sources.append({"source": "<manifest: non-novelty fields>", "chars": len(manifest_text)})

    if auto_read_adjacent and base_dir is not None:
        for p in _discover_adjacent_text_files(manifest, base_dir):
            t = _read_text_file(p)
            chunks.append(t)
            sources.append({"source": str(p), "chars": len(t)})

    if extra_text:
        chunks.append(extra_text)
        srcs = extra_text_sources or ["<extra_text>"]
        for s in srcs:
            sources.append({"source": s, "chars": len(extra_text)})

    full = "\n".join(c for c in chunks if c)
    return {"text": full, "normalized_text": normalize_text(full), "sources": sources}


# ---------------------------------------------------------------------------
# Scoring and verdicts
# ---------------------------------------------------------------------------

def _score_entry(
    *,
    kind: str,
    key: str,
    core: list[str],
    supporting: list[str],
    norm_text: str,
    declared: bool,
    plausible_rebuttal: bool,
    rebuttal_boilerplate: bool,
    metadata_bad: bool,
) -> dict:
    core_norm = [normalize_text(s) for s in core if normalize_text(s)]
    supp_norm = [normalize_text(s) for s in supporting if normalize_text(s)]
    core_set = set(core_norm)
    all_sigs = list(dict.fromkeys(core_norm + supp_norm))

    pos, neg = _match_signatures(norm_text, all_sigs)
    matched_core = [s for s in pos if s in core_set]
    matched_support = [s for s in pos if s not in core_set]

    weight = 2.0 * len(matched_core) + 1.0 * len(matched_support)
    if not matched_core and not matched_support:
        strength = "none"
    elif matched_core:
        strength = "strong"
    elif weight >= 5.0:
        strength = "strong"
    elif weight >= 2.0:
        strength = "moderate"
    else:
        strength = "weak"

    # Verdict logic
    if strength == "strong":
        if plausible_rebuttal:
            verdict = "ADJACENT_NOT_DUPLICATE"
            reason = "strong mechanism signature match, but why_not states a specific broken assumption; plausible adjacent mechanism"
        else:
            verdict = "CLOSED_DUPLICATE"
            if rebuttal_boilerplate:
                reason = "strong mechanism signature match and why_not is boilerplate/missing; fails to name a genuinely broken assumption"
            else:
                reason = "strong mechanism signature match and why_not fails to identify a genuinely broken assumption"
    elif strength == "moderate":
        if declared and plausible_rebuttal:
            verdict = "ADJACENT_NOT_DUPLICATE"
            reason = "declared closest bucket with moderate signature overlap and a specific broken-assumption rebuttal"
        elif declared:
            verdict = "NEEDS_MANUAL_REVIEW"
            reason = "declared closest bucket with moderate signature overlap but weak/boilerplate rebuttal"
        elif plausible_rebuttal:
            verdict = "ADJACENT_NOT_DUPLICATE"
            reason = "moderate signature overlap with a specific broken-assumption rebuttal"
        else:
            verdict = "NEEDS_MANUAL_REVIEW"
            reason = "moderate undeclared signature overlap and weak/boilerplate rebuttal"
    elif strength == "weak":
        if declared and not plausible_rebuttal:
            verdict = "NEEDS_MANUAL_REVIEW"
            reason = "declared closest bucket with only weak signature overlap and weak/boilerplate rebuttal"
        elif declared:
            verdict = "ADJACENT_NOT_DUPLICATE"
            reason = "declared closest bucket with weak signature overlap and a specific broken-assumption rebuttal"
        else:
            verdict = "ADJACENT_NOT_DUPLICATE"
            reason = "incidental single-term overlap; no closed mechanism established"
    else:
        if declared:
            if plausible_rebuttal:
                verdict = "ADJACENT_NOT_DUPLICATE"
                reason = "declared closest bucket but no signature matched candidate technical text; specific rebuttal given"
            else:
                verdict = "NEEDS_MANUAL_REVIEW"
                reason = "declared closest bucket but no signature matched candidate technical text and rebuttal is weak/boilerplate"
        else:
            verdict = "ADJACENT_NOT_DUPLICATE"
            reason = "no closed-bucket signature matched; not a duplicate"

    evidence = min(1.0, weight / 8.0)
    if weight > 8.0:
        evidence = 1.0
    verdict_weight = {
        "CLOSED_DUPLICATE": 1.0,
        "NEEDS_MANUAL_REVIEW": 0.6,
        "ADJACENT_NOT_DUPLICATE": 0.1,
    }[verdict]
    risk = 100.0 * (
        0.50 * evidence
        + 0.15 * (1.0 if declared else 0.0)
        + 0.15 * (0.0 if plausible_rebuttal else 1.0)
        + 0.20 * verdict_weight
    )
    if metadata_bad and weight > 0:
        risk = min(100.0, risk + 2.0)
    risk = round(risk, 2)

    return {
        "kind": kind,
        "key": key,
        "matched_signatures": pos,
        "negated_signature_mentions": neg,
        "matched_core_signatures": matched_core,
        "match_weight": weight,
        "match_strength": strength,
        "declared_closest": bool(declared),
        "verdict": verdict,
        "risk_score": risk,
        "reason": reason,
    }


def audit_manifest(
    manifest: dict,
    *,
    manifest_path: str | None = None,
    base_dir: Path | None = None,
    extra_text: str = "",
    extra_text_sources: list[str] | None = None,
    auto_read_adjacent: bool = True,
) -> dict:
    """Audit one candidate manifest dict and return the structured report."""
    if not isinstance(manifest, dict):
        raise TypeError("manifest must be a JSON object (dict)")

    rebuttal = analyze_rebuttal(manifest)
    declared_set = set(rebuttal["closest_buckets"]) if rebuttal["closest_buckets_valid"] else set()
    metadata_flags = list(rebuttal["flags"])
    metadata_bad = bool(metadata_flags)
    plausible = bool(rebuttal["plausible_broken_assumption"])
    boilerplate = bool(rebuttal["why_not_boilerplate"])

    collected = collect_audit_text(
        manifest,
        base_dir=base_dir,
        extra_text=extra_text,
        extra_text_sources=extra_text_sources,
        auto_read_adjacent=auto_read_adjacent,
    )
    norm_text = collected["normalized_text"]

    buckets_out: list[dict] = []
    for b in _RAW_BUCKETS:
        scored = _score_entry(
            kind="bucket",
            key=str(b["id"]),
            core=b["core"],
            supporting=b["supporting"],
            norm_text=norm_text,
            declared=b["id"] in declared_set,
            plausible_rebuttal=plausible,
            rebuttal_boilerplate=boilerplate,
            metadata_bad=metadata_bad,
        )
        buckets_out.append(
            {
                "kind": "bucket",
                "id": b["id"],
                "name": b["name"],
                "mechanism": b["mechanism"],
                "closure": b["closure"],
                "closure_source": f"{MAP_REFERENCE} :: Bucket {b['id']} row",
                "signatures": list(dict.fromkeys([normalize_text(s) for s in b["core"] + b["supporting"]])),
                "core_signatures": [normalize_text(s) for s in b["core"]],
                "required_burden": b["required_burden"],
                **{k: v for k, v in scored.items() if k not in ("kind", "key")},
            }
        )

    families_out: list[dict] = []
    for f in _RAW_FAMILIES:
        scored = _score_entry(
            kind="family",
            key=f["family"],
            core=f["core"],
            supporting=f["supporting"],
            norm_text=norm_text,
            declared=False,
            plausible_rebuttal=plausible,
            rebuttal_boilerplate=boilerplate,
            metadata_bad=metadata_bad,
        )
        families_out.append(
            {
                "kind": "auto_rejected_family",
                "family": f["family"],
                "short_id": f["short_id"],
                "related_buckets": f["related_buckets"],
                "mechanism": f["mechanism"],
                "closure": f["closure"],
                "closure_source": f"{MAP_REFERENCE} :: Buckets {f['related_buckets']} rows",
                "signatures": list(dict.fromkeys([normalize_text(s) for s in f["core"] + f["supporting"]])),
                "core_signatures": [normalize_text(s) for s in f["core"]],
                "required_burden": f["required_burden"],
                **{k: v for k, v in scored.items() if k not in ("kind", "key")},
            }
        )

    # Sort by risk score descending; deterministic tie-breakers.
    buckets_sorted = sorted(buckets_out, key=lambda e: (-e["risk_score"], e["id"]))
    families_sorted = sorted(families_out, key=lambda e: (-e["risk_score"], e["short_id"]))

    def _counts(entries):
        c = {v: 0 for v in VERDICTS}
        for e in entries:
            c[e["verdict"]] += 1
        return c

    closed_bucket_ids = [e["id"] for e in buckets_sorted if e["verdict"] == "CLOSED_DUPLICATE"]
    review_bucket_ids = [e["id"] for e in buckets_sorted if e["verdict"] == "NEEDS_MANUAL_REVIEW"]
    closed_families = [e["family"] for e in families_sorted if e["verdict"] == "CLOSED_DUPLICATE"]
    review_families = [e["family"] for e in families_sorted if e["verdict"] == "NEEDS_MANUAL_REVIEW"]

    if closed_bucket_ids or closed_families:
        action = "REJECT_AS_CLOSED_BUCKET_DUPLICATE"
    elif review_bucket_ids or review_families or metadata_flags:
        action = "MANUAL_REVIEW_REQUIRED"
    else:
        action = "NO_DUPLICATE_DETECTED"

    top_bucket = buckets_sorted[0]
    report = {
        "audit_version": AUDIT_VERSION,
        "tool": "bucket_audit.py",
        "manifest": manifest_path,
        "candidate_id": manifest.get("candidate_id"),
        "species": manifest.get("species"),
        "canonical_bucket_count": len(_RAW_BUCKETS),
        "auto_rejected_family_count": len(_RAW_FAMILIES),
        "sources": collected["sources"],
        "normalized_text_chars": len(norm_text),
        "metadata": {
            "novelty_present": rebuttal["novelty_present"],
            "closest_buckets_raw": rebuttal["closest_buckets_raw"],
            "closest_buckets": rebuttal["closest_buckets"],
            "closest_buckets_valid": rebuttal["closest_buckets_valid"],
            "why_not_present": rebuttal["why_not_present"],
            "why_not_length": rebuttal["why_not_length"],
            "why_not_boilerplate": rebuttal["why_not_boilerplate"],
            "why_not_boilerplate_reasons": rebuttal["why_not_boilerplate_reasons"],
            "flags": metadata_flags,
            "ok": not metadata_flags,
        },
        "rebuttal_analysis": {
            "plausible_broken_assumption": rebuttal["plausible_broken_assumption"],
            "specificity_score": rebuttal["specificity_score"],
            "break_cues": rebuttal["break_cues"],
            "concrete_break_patterns": rebuttal["concrete_break_patterns"],
            "assumption_terms": rebuttal["assumption_terms"],
            "distinctive_terms": rebuttal["distinctive_terms"],
            "bucket_mentions": rebuttal["bucket_mentions"],
            "family_mentions": rebuttal["family_mentions"],
            "has_bucket_or_family_mention": rebuttal["has_bucket_or_family_mention"],
        },
        "auto_rejected_families": families_sorted,
        "buckets": buckets_sorted,
        "summary": {
            "verdict_counts_buckets": _counts(buckets_sorted),
            "verdict_counts_families": _counts(families_sorted),
            "closed_duplicate_bucket_ids": closed_bucket_ids,
            "needs_manual_review_bucket_ids": review_bucket_ids,
            "closed_duplicate_families": closed_families,
            "needs_manual_review_families": review_families,
            "top_bucket": {
                "id": top_bucket["id"],
                "name": top_bucket["name"],
                "risk_score": top_bucket["risk_score"],
                "verdict": top_bucket["verdict"],
            },
            "metadata_flags": metadata_flags,
            "recommended_action": action,
            "sort_order": "risk_score descending; bucket ties by id ascending; family ties by short_id ascending",
        },
    }
    return report


def audit_paths(
    manifest_path: Path,
    extra_text_paths: list[Path] | None = None,
    *,
    auto_read_adjacent: bool = True,
) -> dict:
    """Audit a manifest file plus optional extra text files."""
    manifest_path = Path(manifest_path)
    raw = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise ValueError("manifest top-level JSON value must be an object")
    extra_chunks: list[str] = []
    extra_sources: list[str] = []
    for p in extra_text_paths or []:
        pp = Path(p)
        if not pp.is_file():
            raise FileNotFoundError(f"extra text file not found: {pp}")
        extra_chunks.append(pp.read_text(encoding="utf-8", errors="replace"))
        extra_sources.append(str(pp))
    return audit_manifest(
        raw,
        manifest_path=str(manifest_path),
        base_dir=manifest_path.parent,
        extra_text="\n".join(extra_chunks),
        extra_text_sources=extra_sources,
        auto_read_adjacent=auto_read_adjacent,
    )


# ---------------------------------------------------------------------------
# Canonical-name check against checks/exclusion_buckets.json
# ---------------------------------------------------------------------------

def find_exclusion_json(start: Path | None = None) -> Path | None:
    here = (start or Path(__file__)).resolve()
    base = here if here.is_dir() else here.parent
    candidates: list[Path] = []
    for parent in [base, *base.parents]:
        candidates.append(parent / "checks" / "exclusion_buckets.json")
        candidates.append(
            parent
            / "research"
            / "08_open_exploration"
            / "2026-12-20_2026-12-20_144agent-global-tournament"
            / "checks"
            / "exclusion_buckets.json"
        )
    for c in candidates:
        if c.is_file():
            return c
    return None


def canonical_check(start: Path | None = None) -> dict:
    """Compare embedded bucket names and families with checks/exclusion_buckets.json."""
    path = find_exclusion_json(start)
    result = {
        "exclusion_json": str(path) if path else None,
        "found": bool(path),
        "bucket_names_match": False,
        "families_match": False,
        "bucket_ids_match": False,
        "errors": [],
    }
    if path is None:
        result["errors"].append("checks/exclusion_buckets.json not found")
        return result
    data = json.loads(path.read_text(encoding="utf-8"))
    json_names = [(b["id"], b["name"]) for b in data.get("buckets", [])]
    ours = [(b["id"], b["name"]) for b in _RAW_BUCKETS]
    result["bucket_names_match"] = json_names == ours
    result["bucket_ids_match"] = [x[0] for x in json_names] == list(range(1, 29))
    result["families_match"] = list(data.get("auto_rejected_families", [])) == [f["family"] for f in _RAW_FAMILIES]
    if not result["bucket_names_match"]:
        result["errors"].append("bucket names/order differ from checks/exclusion_buckets.json")
    if not result["families_match"]:
        result["errors"].append("auto-rejected family strings differ from checks/exclusion_buckets.json")
    return result


def _assert_canonical() -> None:
    check = canonical_check()
    if not check["found"]:
        return  # standalone use outside the repo: embedded names are canonical
    if not (check["bucket_names_match"] and check["families_match"]):
        raise RuntimeError("bucket_audit.py database mismatch: " + "; ".join(check["errors"]))


_assert_canonical()

BUCKETS = [
    {
        "id": b["id"],
        "name": b["name"],
        "mechanism": b["mechanism"],
        "closure": b["closure"],
        "signatures": list(dict.fromkeys([normalize_text(s) for s in b["core"] + b["supporting"]])),
        "core_signatures": [normalize_text(s) for s in b["core"]],
        "required_burden": b["required_burden"],
    }
    for b in _RAW_BUCKETS
]
FAMILIES = [
    {
        "family": f["family"],
        "short_id": f["short_id"],
        "related_buckets": f["related_buckets"],
        "mechanism": f["mechanism"],
        "closure": f["closure"],
        "signatures": list(dict.fromkeys([normalize_text(s) for s in f["core"] + f["supporting"]])),
        "core_signatures": [normalize_text(s) for s in f["core"]],
        "required_burden": f["required_burden"],
    }
    for f in _RAW_FAMILIES
]
AUTO_REJECTED_FAMILIES = [f["family"] for f in _RAW_FAMILIES]


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, help="path to candidate manifest.json")
    parser.add_argument(
        "--text",
        nargs="+",
        action="append",
        default=[],
        metavar="FILE",
        help="optional extra candidate text files (evaluate.py, definitions, README); may be repeated",
    )
    parser.add_argument("--json-out", help="optional path to write the JSON report")
    parser.add_argument(
        "--no-auto-read",
        action="store_true",
        help="do not auto-read manifest['script'], adjacent README.md and definitions.* files",
    )
    args = parser.parse_args(argv)

    manifest_path = Path(args.manifest).expanduser()
    extra: list[Path] = []
    for group in args.text or []:
        for item in group:
            extra.append(Path(item).expanduser())

    if not manifest_path.is_file():
        print(
            json.dumps(
                {
                    "tool": "bucket_audit.py",
                    "audit_version": AUDIT_VERSION,
                    "error": f"manifest not found: {manifest_path}",
                },
                indent=2,
            )
        )
        return 2
    try:
        report = audit_paths(manifest_path, extra, auto_read_adjacent=not args.no_auto_read)
    except Exception as exc:  # noqa: BLE001 - always return a machine-readable audit record
        print(
            json.dumps(
                {
                    "tool": "bucket_audit.py",
                    "audit_version": AUDIT_VERSION,
                    "manifest": str(manifest_path),
                    "error": f"{type(exc).__name__}: {exc}",
                },
                indent=2,
            )
        )
        return 2

    text = json.dumps(report, indent=2, ensure_ascii=False)
    if args.json_out:
        out_path = Path(args.json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
