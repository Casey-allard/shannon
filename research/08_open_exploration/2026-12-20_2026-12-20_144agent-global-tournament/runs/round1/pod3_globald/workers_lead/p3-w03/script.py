#!/usr/bin/env python3
"""Prior-art / duplicate-risk audit for the Pod-3 global-in-d optimal-face margins.

Finite/numerical audit only. No theorem about Theta(C7) is claimed.

What this script does
---------------------
1. Runs the repository full-text archive search on wick for 28 queries: the 12
   queries assigned in p3-w03's brief plus 16 targeted queries covering the
   additional margin objects.
2. Parses only the compact hit headers (rank, stage, kind, path, lines, heading,
   tier). Snippets and full logs are deliberately NOT stored.
3. Reads the pod's canonical_stats.json (read-only) and computes the flat-spectrum
   expectations needed to check the b=1 / B0 diagnostics.
4. Writes output.json containing the query summaries, derived finite-numerical
   checks, and the Bucket-1..28 duplicate-risk ledger for objects (a)-(p).
"""
from __future__ import annotations

import json
import math
import os
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
POD_ROOT = HERE.parents[1]
OUT_PATH = HERE / "output.json"
CANONICAL_PATH = POD_ROOT / "canonical_stats.json"

SSH = "ssh"
SSH_OPTS = ["-o", "BatchMode=yes"]
REMOTE_CD = "cd /home/callard/shannon && python3 scripts/archive_search.py"
PER_QUERY_TIMEOUT = 120

# Required 12 queries first (Q01-Q12), then targeted follow-ups (Q13-Q28).
QUERIES = [
    ("Q01", "Bohr bias independent set",
     ["a", "c", "g", "h", "j", "p"]),
    ("Q02", "flat spectrum inverse theorem independent set",
     ["a", "d", "h", "j"]),
    ("Q03", "additive energy clique coupling",
     ["b", "e", "f", "l", "m"]),
    ("Q04", "L4 Cauchy-Schwarz independent set bound",
     ["b", "f", "l", "m"]),
    ("Q05", "reverse hypercontractivity noise stability",
     ["d", "f", "i", "j"]),
    ("Q06", "entropy method independent set",
     ["d", "i", "k"]),
    ("Q07", "Gowers U3 independent set",
     ["b", "f", "m"]),
    ("Q08", "Fourier entropy independent set",
     ["d", "i", "j"]),
    ("Q09", "heavy Fourier mode rank Bohr set",
     ["a", "c", "g", "h", "p"]),
    ("Q10", "phase coherence S3 third moment",
     ["f", "n"]),
    ("Q11", "B0 Fourier leakage",
     ["c", "d", "i", "o"]),
    ("Q12", "spectral inverse participation ratio",
     ["b", "j", "l", "m"]),
    ("Q13", "sixth Fourier moment",
     ["b", "f", "m"]),
    ("Q14", "Fourier L1 L2 concentration",
     ["d", "j"]),
    ("Q15", "coordinate mutual information independent set",
     ["i", "k"]),
    ("Q16", "Bohr slab three consecutive cosets",
     ["a", "c", "h", "p"]),
    ("Q17", "log-volume entropy deficit",
     ["d", "i"]),
    ("Q18", "clique balance defect neighborhood",
     ["e"]),
    ("Q19", "heavy b=1 modes mass fraction",
     ["c", "g", "h", "p"]),
    ("Q20", "flat spectrum record code max Fourier",
     ["a"]),
    ("Q21", "pseudorandom independent set additive energy",
     ["b", "l", "m"]),
    ("Q22", "Gowers uniformity norm record codes",
     ["b", "f", "m"]),
    ("Q23", "spectral entropy deficit",
     ["d", "i"]),
    ("Q24", "reverse hypercontractivity",
     ["d", "i", "j"]),
    ("Q25", "noise stability",
     ["d", "j"]),
    ("Q26", "three-point phase coherence S3_abs",
     ["n"]),
    ("Q27", "B_0 leakage Fourier",
     ["o"]),
    ("Q28", "additive collision normalized energy",
     ["b", "l", "m"]),
]

BUCKET_NAMES = {
    1: "Volume / Nonnegative Packing",
    2: "GL-Invariant / Rank / Haemers / CVZ",
    3: "Hilbert-Space / PSD / Orthogonal Rep",
    4: "Banach-Space / Operator-Norm Extensions",
    5: "Krein-Space alpha=0 Relaxation",
    6: "Higher-Degree Polynomial & Tensor Cones",
    7: "Entropic / Chain-Rule / Non-Shannon",
    8: "Characteristic-p P3 Slice Rank",
    9: "Fourier Hypercontractivity & Motzkin-Straus N(e)^{otimes d} Saddle",
    10: "Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm",
    11: "Croot-Lev-Pach / Tao Polynomial Slice-Rank on F7^d",
    12: "Low-Order (U^2) Cauchy-Schwarz Additive Energy",
    13: "Schatten-p Pinching & l_p-Bessel (p<2)",
    14: "Clique 3-Tensor Functor T_G^(3)(c)",
    15: "Asymmetric l_p -> l_q (p>q) & Biorthogonal Lovasz",
    16: "Fractional / Non-Commutative Haemers H_f^F",
    17: "Single-Kernel L^{2q} Holder & Codim-1 Bohr theta_bias",
    18: "Multi-Mode Bohr-Set Dichotomy",
    19: "2^d-Cube Hole-Counting / Parity Defect",
    20: "l_infinity (max x_0) & Degree-2 / Shor Optimal-Face Booleanity",
    21: "Pure g-Parseval Water-Filling",
    22: "Naive 3-Point S3-Efficiency & Macroscopic B0-Leakage",
    23: "Non-Convex Schatten-p Quasi-Norm (0<p<1) on Fitting Matrices",
    24: "Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors",
    25: "Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero",
    26: "UOR Degree-4 Frame Superoperator & 2-Point Triangle / Subcube-alpha Cuts",
    27: "Fixed-Level Terwilliger / Lasserre-k Hierarchy",
    28: "C7^2 Rank-11 / Catalytic Haemers, UPB Separability, Signed Tropical Hyperfield & Lee-Yang Zeros",
}

# Duplicate-risk ledger. "closest_buckets" are Buckets 1..28 of
# MASTER_OBSTRUCTION_MAP_2026-12-20.md. Verdict vocabulary:
#   duplicate_diagnostic  - same object/data as existing bucket diagnostics; not a new engine
#   duplicate_kill        - closed as an upper-bound engine (or concretely killed) in the map
#   open_adjacent         - not auto-rejected by a bucket, but no closed assumption broken yet
# The audit is finite/numerical, not a proof.
LEDGER = [
    {
        "id": "a",
        "object": "bohr_linf_bias = max_{chi != 0} |xhat(chi)|/M",
        "definition": "L-infinity norm of the nonprincipal unnormalised Fourier spectrum of the indicator 1_I, in units of M.",
        "closest_buckets": [18, 17, 9],
        "verdict": "duplicate_diagnostic",
        "closed_assumption_broken": "None. This is exactly the multi-mode Bohr-bias diagnostic of Bucket 18 (exp111-113). Escaping the bucket requires the missing global inverse theorem ruling out flat B>=1 spectra; the raw bias value is not itself a new inequality.",
        "specific_risk": "exp111 already reports max|hat| approx 0.65-0.71 for d=4..7 records. The same map records d=4, M=95 (M^(1/4)=3.122) flattening to max|hat|=0.2987. Thus any universal claim that near-optimal density forces bias above 0.2987 is false at d=4. Bucket 18 is blocked precisely because no inverse theorem upgrades bias into an upper bound.",
        "prior_art_evidence": ["Map Bucket 18 (exp111 full-rank heavy modes, exp112 r=2 Bohr-bias SDP, exp113 Fourier-flattening SA)",
                               "Map section 5 Target (a): d=4 M=95 flattens to max|hat|=0.2987",
                               "stage41 M2_SPECTRAL_PRIMAL_AND_CUBE_GEOMETRY.md L38-L68: linearity index rho_lin=max|hat|/|C| tabulated for 108/367/1109/3686"],
    },
    {
        "id": "b",
        "object": "nonprincipal L4 additive-energy ratio",
        "definition": "Ratio of the nonprincipal fourth Fourier moment sum_{chi != 0} |xhat(chi)|^4 (equivalently nonprincipal additive energy) to a flat/random baseline; canonical_stats stores l4_energy_over_M4 = sum |xhat|^4 / M^4 and also sets additive_energy_random_ratio to the identical number.",
        "closest_buckets": [12, 9, 17],
        "verdict": "duplicate_kill",
        "closed_assumption_broken": "The Bucket-12 closure: U^2 / fourth-moment / Cauchy-Schwarz-only data. The map proves the sharpest L4 Cauchy-Schwarz lower bound from I-I disjoint B={-1,0,1}^d is only (3/7)^d, below the local baseline. Any upper-bound claim using only this ratio repeats the closed assumption that low-order additive energy controls independence.",
        "specific_risk": "Map Bucket 12: sum_{chi != 0}|xhat|^4 stalls (2.42 -> 2.56) while sum|xhat|^2 doubles. Canonical l4_energy_over_M4 values are nonmonotone: 4.4117 (d4), 6.1834 (d5), 4.2865 (d6), 14.2889 (M=3670,d7), 8.3491 (M=3686,d7). The field named additive_energy_random_ratio is literally identical to l4_energy_over_M4 in canonical_stats.json; it is not an independent random-normalised ratio. Re-derive any quoted x-random multiplier before using it.",
        "prior_art_evidence": ["Map Bucket 12 (exp100-101): E_add/|I|^3, U^3, sum|hat|^4, L4 CS bound (3/7)^d vacuous",
                               "canonical_stats.json: l4_energy_over_M4 == additive_energy_random_ratio exactly"],
    },
    {
        "id": "c",
        "object": "nonprincipal b=1 mass minus flat expectation",
        "definition": "Nonprincipal b=1 Parseval mass fraction minus its uniform-on-nonprincipal-modes expectation 2*d*5^(d-1)/(7^d-1). Here b counts coordinates outside the five-element B0={-2,...,2} block, so b=1 modes have one coordinate in {3,4} and d-1 in B0.",
        "closest_buckets": [18, 9, 17],
        "verdict": "duplicate_diagnostic",
        "closed_assumption_broken": "None. It is a re-centering of the Bucket-18 b=1 mass diagnostic (exp111) and the Bucket-9 e=1 type-class observation that b=1 carries 98.8% of neg at d=3 but only O(d) vs 2.11^d Parseval mass. A positive excess is neither proved nor sufficient for an upper bound; the inverse theorem remains missing.",
        "specific_risk": "FINITE NUMERICAL KILL of the claim that b=1 excess over the flat expectation stays positive along the canonical record sequence: flat expectation is 0.416667, 0.371891, 0.318748, 0.265622 at d=4..7, while nonprincipal b=1 fraction is 0.634240, 0.535650, 0.353363, 0.200494 (M3670), 0.241865 (M3686). Excess = +0.217573, +0.163759, +0.034615, -0.065128, -0.023757. Already tiny at d=6 and negative for both d=7 records.",
        "prior_art_evidence": ["Map Bucket 18: record b=1 mass drops 63.4% -> 24.2% (d=4..7)",
                               "Map Bucket 9: b=1 carries 98.8% of neg at d=3 but scales O(d) vs 2.11^d"],
    },
    {
        "id": "d",
        "object": "nonprincipal spectral entropy deficit per coordinate",
        "definition": "Per-coordinate deficit of the Shannon entropy of the normalised nonprincipal Fourier-mass distribution p(chi)=|xhat(chi)|^2 / sum_{psi != 0}|xhat(psi)|^2, measured against the uniform (flat) distribution over nonprincipal modes.",
        "closest_buckets": [18, 9, 7, 21],
        "verdict": "open_adjacent",
        "closed_assumption_broken": "No specific closed assumption is broken. It is not the classical Shannon/Ingleton entropy method of Bucket 7 (which is about physical-space channels/auxiliary variables), and it is not the pure weighted-Parseval water-filling of Bucket 21. However, it is a Fourier-magnitude functional only: it uses |xhat|^2, hence lies on the 2-point/spectral side of the Bucket 25/26/27 walls and is blind to phase/higher moments.",
        "specific_risk": "An entropy deficit is not a chain rule for Fourier coefficients of an indicator: Parseval makes |xhat|^2/(7^d M) a probability law, but its marginals do not satisfy Shannon-type product/Shearer identities. No prior worked inequality turning this deficit into a Theta(C7) upper bound was found. Treat as a diagnostic, not a candidate engine, until a genuine non-Shannon inequality is supplied.",
        "prior_art_evidence": ["Map Bucket 7 (classical entropy/Ingleton LP closes at rate 3.5)",
                               "Map Bucket 21 (pure g-Parseval water-filling blows up for d>=2)",
                               "Map Buckets 25-27 (2-point LP/SDP and fixed-level moments wall at d>=4)"],
    },
    {
        "id": "e",
        "object": "normalized clique-balance defect (3^d M^2 - 7^d M)/(7^d M^2) from sum_{e in {0,+-1}^d} r(e)=M",
        "definition": "Defect built from the 3^d closed-neighbourhood / clique-fibre incidence identity sum_{e in {0,+-1}^d} r(e)=M, normalised by 7^d M^2; algebraically equals (3^d M)/7^d - 1/M.",
        "closest_buckets": [19, 26, 27, 25],
        "verdict": "duplicate_kill",
        "closed_assumption_broken": "The local/fibre-counting assumption already accounted for in Buckets 19, 25-27: its only d-dependence comes from the 3^d closed-neighbourhood fibre (the same 3^d that produces Bucket 27's local-conditioning decay (3/7)^d and the 2^d-cube defect of Bucket 19). It introduces no global higher-order correlation.",
        "specific_risk": "Bucket 19's cube-hole counting is asymptotically dead because covered fraction (2*theta/7)^d = 0.9479^d -> 0. Bucket 27 proves every fixed-level local conditioning only deletes O(k(3/7)^d) of vertices and converges to theta(C7). The defect's leading factor (3M/7)^d at M~theta^d equals (3*theta/7)^d = 1.4219^d, which grows, so a positive value is just the local fibre count, not an obstruction. Bucket 25 proves degree-2 clique/edge constraints saturate at 1.000 for d>=4, and Bucket 26 proves all 2-point clique/triangle/subcube cuts are slack at d>=4.",
        "prior_art_evidence": ["Map Bucket 19 (2^d-cube hole counting, asymptotic death)",
                               "Map Buckets 25-27 ((3/7)^d local decay, degree-2 saturation, fixed-level limit theta)",
                               "stage30 S30_3_LINEAR_CONJD_IA.md L181-L184, Pillar 30-3C: complete obstruction on closed-neighborhood I+A_G and k-clique tensors T_G^(k) (exact monomial border-subrank seal for all k>=3)"],
    },
    {
        "id": "f",
        "object": "sixth Fourier moment",
        "definition": "sum_chi |xhat(chi)|^6 (or its normalised version), equivalently a 3-fold additive energy / count of x1+x2+x3=y1+y2+y3 in I.",
        "closest_buckets": [12, 9, 17],
        "verdict": "open_adjacent",
        "closed_assumption_broken": "Not explicitly auto-rejected by a named bucket, but it is a pure Fourier-magnitude moment of additive type. If used through Holder/L^{2q} inequalities it falls under the Bucket 9/17 Fourier-hypercontractivity/Holder class that has exponential headroom and is blind to flat spectra; if used through Cauchy-Schwarz it is the Bucket 12 low-order additive-energy family. No closed assumption is broken by recording the moment itself.",
        "specific_risk": "EXACT PRIOR-ART HIT: the repository already formulates a non-junta sixth-moment bound as F17-C2 in 2026-12-18_pan-math-synthesis/wave1/LEDGER.md L407-L416, using R_6(x)=m_6(x)/(15 m_2(x)^3) and the non-junta marginal-rigidity hypothesis (Pathway I of Open Lemma 33-A-G8). It is classified there as a conjecture, not a proved inequality, and it is not one of the 28 closed buckets. It is the closest prior art for this object; do not re-pitch a generic sixth-moment bound without naming F17-C2 and the additional assumption that would prove it.",
        "prior_art_evidence": ["Map Bucket 12 (additive energy / sum|hat|^4; U^2 family)",
                               "Map Buckets 9,17 (Fourier hypercontractivity and L^{2q} Holder)",
                               "2026-12-18_pan-math-synthesis/wave1/LEDGER.md L407-L416: F17-C2 Non-junta sixth-moment bound R_6=m_6/(15 m_2^3), conjecture / quantitative Pathway I"],
    },
    {
        "id": "g",
        "object": "F7-rank of heavy b=1 modes",
        "definition": "F7-linear rank of the frequency vectors chi with b(chi)=1 and |xhat(chi)|/M >= 0.25 (canonical threshold 0.25).",
        "closest_buckets": [18, 17],
        "verdict": "duplicate_diagnostic",
        "closed_assumption_broken": "None. This is exactly the full-rank heavy-mode analysis of Bucket 18/exp111 (with r=2 Bohr-bias SDP exp112 and Fourier-flattening SA exp113). Full rank is a description of the existing record codes, not an inequality.",
        "specific_risk": "The canonical ranks are 4,5,6,7,7 at d=4,5,6,7,7 - saturated at the maximum d for every record. There is zero rank headroom above the observed values, and the value depends on the arbitrary 0.25 threshold (heavy counts 34,52,70,72,70). A bound of the form rank>=c*d is already met; it does not yield a lower bound on bias or contradict the flat-spectrum scenario.",
        "prior_art_evidence": ["Map Bucket 18: full-rank r=d heavy-mode analysis exp111, r=2 SDP exp112, flattening SA exp113",
                               "canonical_stats.json: heavy_b1_f7_rank = 4,5,6,7,7"],
    },
    {
        "id": "h",
        "object": "3-consecutive-coset slab concentration",
        "definition": "Fraction of nonprincipal Parseval mass lying in a slab of three consecutive residues in F7 (a rank-1 Bohr-slab geometry).",
        "closest_buckets": [18, 17],
        "verdict": "duplicate_diagnostic",
        "closed_assumption_broken": "None. Map section 5 Target (a) already states that actual record codes have 88-93% of mass in 3 consecutive cosets, from exp111. This is the observed Bohr structure that motivates the blocked inverse-theorem branch, not a new mechanism.",
        "specific_risk": "As a higher-is-better margin it is near saturation on records and is a rank-1 slab statistic; it cannot rule out flat-spectrum independent sets because exp111's d=4 M=95 flat record is the counterexample to bias/slab-upward claims. No new closed assumption is broken.",
        "prior_art_evidence": ["Map section 5 Target (a): 88-93% mass in 3 consecutive cosets",
                               "Map Bucket 18 (exp111-113)",
                               "c7_new_math/cycle6/sift/cycle6_sift.md L10-L20: Theorem S6.1 Quantitative Heavy-Mode 1D Slab Capture Lower Bound (exact 28-angle LP; 1D width-4/5 Bohr slab capture floors)"],
    },
    {
        "id": "i",
        "object": "per-coordinate log-volume entropy deficit",
        "definition": "Per-coordinate deficit between log 7 and the log-volume of the Bohr/spectral support (or entropy) of the optimal-face spectrum, normalised by d.",
        "closest_buckets": [18, 7, 1, 21],
        "verdict": "open_adjacent",
        "closed_assumption_broken": "No specific closed assumption broken. If interpreted as the log-volume of a Bohr set capturing the Fourier mass, it is a restatement of the Bucket-18 Bohr-volume capture diagnostic and still needs the missing inverse theorem. If interpreted as an entropy chain-rule quantity on physical coordinates, it is inside Bucket 7's classical Shannon/ZY/Ingleton closure (rate 3.5). It is not the nonnegative packing of Bucket 1 or the weighted Parseval of Bucket 21.",
        "specific_risk": "A log-volume deficit of the Fourier spectrum is not multiplicative across tensor powers and has no repository derivation of a global-in-d upper bound. Without a new inequality coupling volume to physical positivity it is diagnostic only. Closest prior art is Bucket 18/exp111-112 and Bucket 7.",
        "prior_art_evidence": ["Map Bucket 18 (multi-mode Bohr sets, missing inverse theorem)",
                               "Map Bucket 7 (entropic/chain-rule closure)",
                               "Map Buckets 1,21 (volume packing and weighted Parseval)"],
    },
    {
        "id": "j",
        "object": "Fourier L1/L2 concentration per dim",
        "definition": "Per-coordinate (1/d) times the L1/L2 concentration of the nonprincipal Fourier spectrum, e.g. log(||xhat||_1 / ||xhat||_2)/d or its square; equivalently an effective-support statistic of the Fourier coefficients.",
        "closest_buckets": [9, 17, 21, 12],
        "verdict": "duplicate_diagnostic",
        "closed_assumption_broken": "No closed assumption broken. L1/L2 concentration is a pure Fourier-norm statistic. Norm/Holder and weighted-Parseval-only arguments are closed with exponential headroom in Buckets 9,17,21; the fourth-moment/L2-squared version is Bucket 12. It carries no phase or physical-positivity information.",
        "specific_risk": "By Cauchy-Schwarz, ||hat||_1/||hat||_2 is bounded by sqrt(#modes); flat spectra have ratio sqrt(N), concentrated spectra smaller. It measures the same heavy-mode phenomenon as (a)/(b)/(l) and cannot exclude a flat B>=1 spectrum. Any implied upper bound would need a new nonlinear inequality beyond Bucket 9/17/21.",
        "prior_art_evidence": ["Map Bucket 9 (Fourier hypercontractivity, Parseval/eigenvalue headroom)",
                               "Map Buckets 17,21 (single-kernel L^{2q} Holder and weighted-Parseval water-filling)",
                               "Map Bucket 12 (L4/L2 moments)"],
    },
    {
        "id": "k",
        "object": "mean pairwise coordinate mutual information",
        "definition": "Average over coordinate pairs (i,j) of I(X_i;X_j) for X uniform on the independent-set indicator I (physical-space coordinate marginals).",
        "closest_buckets": [7, 18, 19],
        "verdict": "duplicate_kill",
        "closed_assumption_broken": "The Bucket-7 closure: any upper-bound proof built only from pairwise classical Shannon information (chain rule/Shearer/Ingleton-style inequalities on physical coordinates and auxiliary variables) is inside the closed classical entropy LP that yields rate 3.5. Pairwise mutual information is 2-variable Shannon information, a strict subset of that LP.",
        "specific_risk": "Bucket 7 explicitly verified C5^2 <=5.000, C7^2 <=10.500 under Shannon, all 24 Zhang-Yeung permutations, and Ingleton; multi-letter covers still give n/k theta(H) >= theta(G) and the fractional-edge-cover polymatroid is Ingleton-valid. A new non-Shannon/non-classical inequality would be required to escape; the MI diagnostic itself supplies none.",
        "prior_art_evidence": ["Map Bucket 7 (Shannon/Zhang-Yeung/Ingleton LP and multi-letter induced-subgraph covers)"],
    },
    {
        "id": "l",
        "object": "IPR per coord",
        "definition": "Inverse participation ratio (sum of squared Fourier probabilities, or its inverse) per coordinate; for p(chi)=|xhat(chi)|^2/(7^d M), IPR = sum_chi p(chi)^2 is a monotone rescaling of sum|xhat|^4 / (7^d M)^2, i.e. the fourth moment/additive-energy invariant.",
        "closest_buckets": [12, 9, 21],
        "verdict": "duplicate_kill",
        "closed_assumption_broken": "The Bucket-12 closure: IPR is the same fourth-moment / additive-collision statistic as (b) and (m), only rescaled. It is a U^2/L4 quantity and inherits the vacuous (3/7)^d L4 Cauchy-Schwarz lower bound.",
        "specific_risk": "Per-coordinate IPR of the Fourier marginal (if computed on coordinate marginals) is a 2-coordinate L4/marginal statistic and is still low-order additive information; it cannot add independent data beyond (b)/(m). Not a new engine; no closed assumption beyond Bucket 12 is broken.",
        "prior_art_evidence": ["Map Bucket 12 (additive energy / L4 Cauchy-Schwarz)",
                               "canonical_stats.json: l4_energy_over_M4 values 4.4117, 6.1834, 4.2865, 14.2889, 8.3491",
                               "stage41 M2_SPECTRAL_PRIMAL_AND_CUBE_GEOMETRY.md L38-L68: M_eff=(sum_{Z3,w>=3}|hat|^2)^2/sum|hat|^4 is an explicit 4-point inverse participation ratio; table for 108/367/1109/3686"],
    },
    {
        "id": "m",
        "object": "normalized additive collision E_add/M^3",
        "definition": "Additive energy E_add = #{(x1,x2,x3,x4) in I^4 : x1+x2=x3+x4} = sum_chi |xhat(chi)|^4, normalised by M^3 (the notation of Bucket 12).",
        "closest_buckets": [12],
        "verdict": "duplicate_kill",
        "closed_assumption_broken": "Exact duplicate of the Bucket-12 object E_add/|I|^3. The closure is the U^2/low-order Cauchy-Schwarz assumption: additive energy only measures second-moment/random-like additive structure, and the sharpest L4 Cauchy-Schwarz bound is (3/7)^d < 1 (vacuous).",
        "specific_risk": "Map Bucket 12 reports E_add/|I|^3 = 0.704 -> 0.494 -> 0.246 for d=1..3 and states that a random set of size theta^d has E[E_0,non-DC]=1.0000 and 4.717^d expected edges. No global-in-d obstruction follows from normalising the same collision count. Watch normalisation: canonical_stats stores sum|hat|^4/M^4 (labelled l4_energy_over_M4), which differs from the map's E_add/|I|^3 by a factor M; never quote the two numbers interchangeably.",
        "prior_art_evidence": ["Map Bucket 12 (exp100-101): E_add/|I|^3 0.704->0.494->0.246, U^3 0.407->0.161->0.0273",
                               "Map Bucket 12: random E expectation 1.0000, 4.717^d expected edges"],
    },
    {
        "id": "n",
        "object": "S3/S3_abs phase coherence",
        "definition": "Ratio of the raw third-moment/3-point phase-coherence functional S3 to its absolute-value counterpart S3_abs (the naive cubic Booleanity/phase-frustration diagnostic on the optimal face).",
        "closest_buckets": [22, 27],
        "verdict": "duplicate_kill",
        "closed_assumption_broken": "The Bucket-22 closure (exp122-123, Naive 3-Point S3-Efficiency & Macroscopic B0-Leakage): raw phase-frustration bounds assume S3_abs is comparable to or not much larger than S3_tot. The real d=7 M=3686 record hits 100% of S3 with efficiency 0.1003 while S3_abs has a 10x surplus, so S3_abs outgrows S3_tot exponentially and the ratio cannot be used as an upper-bound obstruction.",
        "specific_risk": "This is a concrete prior kill, not an open risk: phase coherence ratio is saturated on the actual record while absolute phase surplus grows. Breaking Bucket 22 would require a genuine new 3-point inequality beyond the raw ratio; Bucket 27 also shows fixed-level 3-point Terwilliger/Lasserre moments converge to theta(C7)^d.",
        "prior_art_evidence": ["Map Bucket 22 (exp122-123): real d=7 M=3686 hits 100% S3, eff=0.1003, S3_abs 10x surplus",
                               "Map Bucket 27 (fixed-level 3-point moment hierarchy converges to theta)",
                               "2026-12-19_a41-1-bispectrum-c7pow5/README.md L1-L30: A41-1 3-body bispectrum diagnostic and C7^5 3-point SDP frontier (campaign closed)"],
    },
    {
        "id": "o",
        "object": "nonprincipal B0 leakage",
        "definition": "Nonprincipal Parseval mass fraction supported on the B0 block (all coordinates in the five-element set {-2,-1,0,1,2}), i.e. the leakage of the nonprincipal spectrum into the complement of b>=1.",
        "closest_buckets": [22, 17, 18, 9],
        "verdict": "duplicate_kill",
        "closed_assumption_broken": "Bucket 22 (exp122-123) already computes macroscopic B0 leakage and shows the zero-phase leakage decays as (5/7)^d -> 0; the actual d=4..7 records use only 1.75-2.05% B0 mass at d=7, 3.0-4.9x below the (5/7)^d zero-phase benchmark. The closed assumption is that nonprincipal B0 leakage is a non-vanishing obstruction on the optimal face.",
        "specific_risk": "FINITE NUMERICAL: canonical b0_nonprincipal_mass_fraction = 0.066170 (d4), 0.058620 (d5), 0.038324 (d6), 0.017431 (M3670,d7), 0.020369 (M3686,d7), against (5/7)^d = 0.260308, 0.185934, 0.132810, 0.094864; the records are 3.2-5.4x below that already-decaying benchmark. A margin that needs leakage bounded below fails; as an upper-bound diagnostic this is exactly exp122-123.",
        "prior_art_evidence": ["Map Bucket 22: zero-phase B0 leakage decays (5/7)^d -> 0, 8.8% at d=7; records 1.75-2.05% B0 mass, 3.0-4.9x below",
                               "canonical_stats.json: b0_nonprincipal_mass_fraction values above"],
    },
    {
        "id": "p",
        "object": "heavy b=1 mass fraction",
        "definition": "Fraction of total (or nonprincipal) Parseval mass carried by b=1 modes, optionally restricted to the heavy modes |xhat|/M >= 0.25.",
        "closest_buckets": [18, 9, 17],
        "verdict": "duplicate_diagnostic",
        "closed_assumption_broken": "None. Exact duplicate of the Bucket-18 statistic (exp111): canonical b1_mass_fraction_total = 0.6057, 0.5240, 0.3500, 0.1996, 0.2408 and nonprincipal 0.6342, 0.5356, 0.3534, 0.2005, 0.2419 for d=4..7. Bucket 9 already notes b=1 dominates the negative eigenspace at d=3 but carries only O(d) mass versus 2.11^d.",
        "specific_risk": "It decays by roughly a factor 0.83 per dimension from d=4 to d=7 and is already below the uniform nonprincipal expectation at d=7 (see item c). It cannot be a positive d-uniform lower-bound margin on the record sequence. The only open content is the inverse theorem excluding flat B>=1 spectra, not the mass fraction itself.",
        "prior_art_evidence": ["Map Bucket 18: b=1 mass drops 63.4% -> 24.2% (d=4..7)",
                               "Map Bucket 9: b=1 carries 98.8% of neg at d=3, O(d) vs 2.11^d",
                               "canonical_stats.json: b1_mass_fraction_nonprincipal values above"],
    },
]


def parse_results(text: str) -> dict:
    """Parse compact archive_search text output into headers only."""
    hits = []
    count = None
    for line in text.splitlines():
        m = re.match(r"^\[archive_search\]\s+(\d+)\s+prior-art hits", line)
        if m:
            count = int(m.group(1))
            continue
        if line.startswith("[archive_search] 0 hits"):
            count = 0
            continue
        m = re.match(
            r"^\s*(\d+)\.\s+\[([^\]|]+)\|([^\]]+)\]\s+(\S+?)#(L\d+-L\d+)\s+\|\s+(.*?)\s+\(([^()]*)\)\s*$",
            line,
        )
        if m:
            hits.append({
                "rank": int(m.group(1)),
                "stage": m.group(2),
                "kind": m.group(3),
                "path": m.group(4),
                "lines": m.group(5),
                "heading": m.group(6),
                "tier": m.group(7),
            })
    return {"hit_count": count, "hits": hits}


def run_queries() -> list[dict]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    results = []
    for qid, query, targets in QUERIES:
        remote = f'{REMOTE_CD} "{query}"'
        cmd = [SSH, *SSH_OPTS, "wick", remote]
        entry = {
            "id": qid,
            "query": query,
            "command": "ssh -o BatchMode=yes wick " + repr(remote),
            "target_margins": targets,
            "exit_code": None,
            "hit_count": None,
            "top_hits": [],
        }
        try:
            proc = subprocess.run(
                cmd, env=env, capture_output=True, text=True,
                timeout=PER_QUERY_TIMEOUT, check=False,
            )
            entry["exit_code"] = proc.returncode
            parsed = parse_results(proc.stdout)
            entry["hit_count"] = parsed["hit_count"]
            entry["top_hits"] = parsed["hits"]
            if proc.returncode != 0:
                entry["stderr_head"] = proc.stderr[:500]
            if parsed["hit_count"] is not None and parsed["hit_count"] != len(parsed["hits"]):
                entry["parse_warning"] = (
                    f"reported {parsed['hit_count']} hits but parsed {len(parsed['hits'])} headers"
                )
        except Exception as exc:  # noqa: BLE001 - record every query failure
            entry["error"] = f"{type(exc).__name__}: {exc}"
        results.append(entry)
    return results


def numeric_checks() -> dict:
    """Finite/numerical checks from the pod's canonical_stats.json (read-only)."""
    if not CANONICAL_PATH.is_file():
        return {"error": f"canonical stats not found: {CANONICAL_PATH}"}
    raw = json.loads(CANONICAL_PATH.read_text(encoding="utf-8"))
    rows = []
    for r in raw:
        d = int(r["d"])
        b1 = float(r["b1_mass_fraction_nonprincipal"])
        flat = 2.0 * d * (5 ** (d - 1)) / float(7 ** d - 1)
        b0 = float(r["b0_nonprincipal_mass_fraction"])
        zero_phase = (5.0 / 7.0) ** d
        rows.append({
            "name": r["name"], "d": d, "M": int(r["M"]),
            "M_root": float(r["M_root"]),
            "M_over_theta_d": float(r["M_over_theta_d"]),
            "max_nonprincipal_abs_xhat_over_M": float(r["max_nonprincipal_abs_xhat_over_M"]),
            "b1_mass_fraction_nonprincipal": b1,
            "flat_b1_nonprincipal_expectation": flat,
            "b1_excess_over_flat": b1 - flat,
            "b0_nonprincipal_mass_fraction": b0,
            "zero_phase_B0_benchmark_(5/7)^d": zero_phase,
            "b0_suppression_factor_vs_(5/7)^d": (zero_phase / b0) if b0 else None,
            "l4_energy_over_M4": float(r["l4_energy_over_M4"]),
            "additive_energy_random_ratio": float(r["additive_energy_random_ratio"]),
            "l4_equals_random_ratio_field": (
                float(r["l4_energy_over_M4"]) == float(r["additive_energy_random_ratio"])
            ),
            "heavy_b1_count": int(r["heavy_b1_count"]),
            "heavy_b1_f7_rank": int(r["heavy_b1_f7_rank"]),
            "rank_headroom_to_d": d - int(r["heavy_b1_f7_rank"]),
        })
    return {
        "source": "pod3_globald/canonical_stats.json (read-only)",
        "note": "Finite numerical values on the five canonical record codes; not optimality claims.",
        "records": rows,
        "headline_observations": [
            "d=7 records have nonprincipal b=1 mass BELOW the flat expectation: excess -0.065128 (M=3670) and -0.023757 (M=3686).",
            "heavy_b1_f7_rank is saturated at d for every record (4,5,6,7,7); zero rank headroom.",
            "B0 nonprincipal leakage is 3.2-5.4x below the already-decaying (5/7)^d benchmark.",
            "l4_energy_over_M4 equals additive_energy_random_ratio bit-for-bit in canonical_stats.json; the latter is not separately random-normalised.",
        ],
    }


def main() -> int:
    query_results = run_queries()
    hits_by_margin = {}
    for q in query_results:
        for mid in q["target_margins"]:
            hits_by_margin.setdefault(mid, []).append({
                "query_id": q["id"], "query": q["query"],
                "hit_count": q["hit_count"],
                "top_hits": q["top_hits"][:5],
            })
    output = {
        "agent": "p3-w03",
        "pod": "pod3_globald",
        "subteam": "prior_art",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "label": "finite/numerical prior-art and duplicate-risk audit (not a proof, not a candidate)",
        "search_method": {
            "tool": "scripts/archive_search.py on wick (read-only)",
            "command_pattern": "ssh -o BatchMode=yes wick 'cd /home/callard/shannon && python3 scripts/archive_search.py \"<query>\"'",
            "queries_run": len(query_results),
            "required_queries": [q[1] for q in QUERIES[:12]],
            "extra_queries": [q[1] for q in QUERIES[12:]],
            "stored_fields": "rank, stage, kind, path, lines, heading, tier (snippets omitted)",
        },
        "queries": query_results,
        "hits_by_margin": hits_by_margin,
        "numeric_checks": numeric_checks(),
        "bucket_names": {str(k): v for k, v in BUCKET_NAMES.items()},
        "duplicate_risk_ledger": LEDGER,
        "overall_verdict": {
            "candidate_kills": ["n (S3/S3_abs is a Bucket-22 prior kill)", "o (B0 leakage decays; Bucket-22 duplicate)", "m/b/l (low-order additive energy / L4 / IPR: Bucket-12 exact duplicate)", "e (3^d local clique-fibre: Bucket 19/25-27 local family)", "k (pairwise MI: Bucket-7 Shannon-type closure)"],
            "duplicate_diagnostics": ["a", "c", "g", "h", "j", "p"],
            "open_adjacent_not_candidates": ["d", "f", "i"],
            "genuinely_new_closed_assumption_break_found": False,
            "summary": "No Pod-3 margin object in (a)-(p) was found to break a new closed assumption relative to Buckets 1-28. The Fourier-magnitude objects are diagnostics already present in Buckets 9/12/17/18/21/22; the only objects not explicitly closed (d,f,i) are open-adjacent diagnostics without a proved global-in-d inequality. Concrete finite kills: b=1 excess over flat is negative at d=7 on both records; S3 coherence is already killed by Bucket 22; rank is saturated at d; B0 leakage decays. Nothing here kills the entire Pod-3 program, but none of (a)-(p) alone is a new upper-bound engine.",
        },
    }
    OUT_PATH.write_text(json.dumps(output, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(f"wrote {OUT_PATH}")
    print(f"queries: {len(query_results)}; nonzero-hit queries: {sum(1 for q in query_results if q['hit_count'])}")
    print("ledger: " + ", ".join(f"{e['id']}:{e['verdict']}" for e in LEDGER))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
