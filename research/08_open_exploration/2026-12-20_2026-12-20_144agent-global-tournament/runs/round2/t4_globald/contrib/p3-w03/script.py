#!/usr/bin/env python3
"""Round-2 T-4 prior-art / Bucket 1-28 duplicate audit and route triage (p3-w03).

Finite/numerical audit only: no new Theta(C7) theorem and no candidate is claimed.

The script:
1. Runs archive_search.py on wick (read-only) for 24 all-d route queries and
   records compact hit headers only (no snippets/full logs).
2. Writes output.json with the query record, the route ledger, Bucket 1-28
   crosswalk, SYNC_01 append facts (E1-E3, R1-R4), and one recommended
   remaining all-d route with an explicit theorem statement and falsifier.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "output.json"
PER_QUERY_TIMEOUT = 120
SSH = "ssh"
SSH_OPTS = ["-o", "BatchMode=yes"]
REMOTE_CD = "cd /home/callard/shannon && python3 scripts/archive_search.py"

QUERIES = [
    ("R2Q01", "quantitative inverse theorem Fourier flat spectrum", ["R01", "R08"]),
    ("R2Q02", "Bohr set union bound independent set", ["R01", "R08"]),
    ("R2Q03", "reverse hypercontractivity global hypercontractivity independent set", ["R02"]),
    ("R2Q04", "entropy method Shearer Bregman clique constraints", ["R03"]),
    ("R2Q05", "additive energy clique coupling independent set", ["R04", "R06"]),
    ("R2Q06", "Croot Lev Pach slice rank C7 independent set", ["R05"]),
    ("R2Q07", "degree-4 moment Lasserre-2 optimal face", ["R06", "R09"]),
    ("R2Q08", "Renyi-2 stability independent set", ["R07"]),
    ("R2Q09", "Renyi entropy collision independent set", ["R07"]),
    ("R2Q10", "global 3-point Terwilliger Lasserre-2 optimal face", ["R06", "R09"]),
    ("R2Q11", "quantitative inverse theorem flat Fourier spectra exponential density", ["R01"]),
    ("R2Q12", "Bohr-set structure union bounds C7", ["R01", "R08"]),
    ("R2Q13", "sparse inverse theorem independent set F7^d", ["R01"]),
    ("R2Q14", "reverse hypercontractivity noise stability F7", ["R02"]),
    ("R2Q15", "Bregman Shearer entropy independent set", ["R03"]),
    ("R2Q16", "slice rank Croot Lev Pach F7^d", ["R05"]),
    ("R2Q17", "Lasserre-2 degree-4 moment optimal-face Booleanity", ["R06", "R09"]),
    ("R2Q18", "Renyi-2 stability additive energy", ["R07"]),
    ("R2Q19", "global Lp hypercontractivity C7^d", ["R02"]),
    ("R2Q20", "union bound Bohr sets independent set", ["R08"]),
    ("R2Q21", "clique constraints entropy method C7", ["R03"]),
    ("R2Q22", "flat-spectrum independent set counterexample", ["R01", "R08"]),
    ("R2Q23", "optimal-face Booleanity Phi_d Psi_d", ["R09", "R06"]),
    ("R2Q24", "quasi-random upper bound flat Fourier spectrum", ["R01", "R08"]),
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

APPEND_FACTS = {
    "E1": "Bucket 27 parenthetical is off by +1: (1-(3/7)^d)*theta^d gives 8.985237, 33.642745, 117.065010 at d=2,3,4; asymptotic conclusion unchanged.",
    "E2": "The '88-93% mass in 3 consecutive cosets' phrase is not a single-coordinate length-3 slab: slab max shares of nonprincipal mass are 46.17%, 44.01%, 47.40%, 47.38%, 45.92% (d4 108, d5 367, d6 1109, d7 3670, d7 3686); b=1..3 Hamming-shell reading gives 92.78%, 91.61%, 90.25%, 89.73%, 89.37%.",
    "E3": "Corrected benchmark: d=6 record is M=1118, not M=1109; d=8 verified records M=12143,12119,12111; d8 periodic M=10633 rank<=6/8; exact floors floor(vartheta^d) d=1..7 = [3,11,36,121,401,1333,4424]. Use M=1118 in every T-4 comparison.",
    "R1": "Refuted universal 'every large independent set has heavy b=1 modes of full F7-rank d/d': exact subspace codes d5 M343 rank2/5, d7 M2401 rank3/7, d8 M2401 rank4/8; periodic d8 M10633/M10976 rank<=6/8.",
    "R2": "Refuted universal heavy-peak/Bohr structure at record-like densities: flat exact zero-conflict sets d4 M103 (95.4% of record 108), d5 M314 (85.6%), d6 M942 (84.9%), d7 M2746 (74.5%), max_{chi!=0}|xhat|/M = 0.34790,0.27199,0.15184,0.14908 and zero nonprincipal modes above 0.5M (float64 DFT). Does not refute an inverse theorem at the much sparser near-theta exponential scale.",
    "R3": "Universal 1D-slice positivity/balance is false: embedding d7 M3686 into d8 or d6 M1109 into d7 yields six empty 1D slices; larger records remain slice-positive.",
    "R4": "Candidate-specific reviewed kills (16 Pod2 gate-passing tables, 2 Pod1 tables): not general theorems. Relevant here as evidence that numeric gate passes without a global proof do not survive.",
    "BUCKET27": "Fixed-level Terwilliger/Lasserre-k: full 3-point SDP beats theta^d at finite d (C7^1 3.000000, C7^2 10.259283, C7^3 35.127881) but ratio climbs 0.9043->0.9321->0.9620->1.0000; by vertex-transitivity theta_k(C7^d)/theta^d >= 1-O(k(3/7)^d) -> 1.",
    "BUCKET12": "Low-order U^2 additive energy closes: E_add/|I|^3 = 0.704->0.494->0.246 (d=1..3), U^3=0.407->0.161->0.0273; sharpest L4 CS lower bound is (3/7)^d < 1 (vacuous); random-set expected non-DC energy 1.0000 and 4.717^d expected edges.",
    "BUCKET9": "Fourier hypercontractivity/Motzkin-Straus saddle: at e=1, C7 Lambda_neg=+0.6726 (1.9594^d headroom, p*~(.744,.256,0,eps)); b=1 carries 98.8% neg at d=3 but only O(d) vs 2.11^d Parseval mass.",
    "BUCKET17": "Single-kernel L^{2q} Holder LB <= flat-random baseline for all q (q=inf 0.999992x); single-mode Bohr at gamma=0.68 ratio 1.000000 for d=1,2,3; codim-1 Bohr loses at most constant factor 1/7, never exponential in d.",
    "BUCKET21": "Pure g-Parseval water-filling certifies C7^1 Phi_1<=0.506041, then blows up: Phi_2<=1.5225, Phi_3<=8.3857, d->inf rate 6.2526 vs 2.1099.",
    "BUCKET25": "Complete degree-2 RLT-2+Shor/PSD+edge-zero LP: base issues 0.6039,0.7677,0.9782 and +CxC 0.5060,0.6711,0.9394 for d=1..3; all three saturate at 1.000000 for d>=4. Certifying Phi_d<1 at d>=4 requires >=degree-3/4 moments.",
    "BUCKET26": "UOR degree-4 frame superoperator/2-point triangle+subcube-alpha+fiber cuts leave Phi_4=Phi_5=Phi_6=1.000000; at d>=4 low density makes every 2-point LP cut slack; requires true 3-point PSD moments M0_vw=E[x0 xv xw]>=0 (Terwilliger/Lasserre-2).",
    "STAGE36_T3_1": "stage36 S36_3_GIANT_MODE_INVERSE_AND_THEORY3.md L15-L32, Theorem 36-T3.1 [PROVED, ALL-n, ZERO RATE LOSS]: universal inverse statements are PROVABLY FALSE. Capacity-achieving keyed-shift independent sets (rate -> Theta(C7), and sqrt5 on C5) crush every nonzero Fourier mode to <= O(sqrt(n)*0.753947^{s3(n)}) -> 0, cap every skewed box Y^{-1}(a+[-2,2]^n) over all 7^{n^2+n} pairs at <= O(n^2)*0.769600^n, cap every sub-rank B2(7)^n L1-Bohr ball at <= O(n^2)*0.783172^n, and even an exponential union of <=1.299^n skewed boxes cannot capture them. Only an existential extremizer-selection inverse survives.",
    "CONJ_LAS_THETA": "r8_coupling.md L97-L130: Las2(C7^n) values n=2 10.0167 (ratio 0.9539), n=3 <=34.375 (<=0.980), n=4 in [114.63,116.38] (0.986-0.990), rising toward 1; Conjecture Las-theta: L_inf(Las2)(C7)=theta(C7), OPEN. Galois-blindness of Las2 proved; if conjecture true constant-degree moment methods cannot decide Theta and only integrality/rationality/Galois survives. upper_attack_v6/gen8/redteam/diagnosis_spectrum.md L31-L39 (Obstruction B): the (3/7)^n fixed-k localization barrier does NOT apply to full global coupled Lasserre-2; on C7^2 one-step localization 10.7477 vs global Las2 10.008581; product law/asymptotic fate open.",
    "CYCLE25_P25_2B": "c7_new_math/cycle25/packing/cycle25_packing.md L70-L103, Thm P25.2b: Kahn-Lovasz/Korner clique entropy <= log alpha*(G)=(m/2)^n (alpha*(C7)=3.5>theta), Bregman-Minc permanent bounds count independent sets not alpha, exact Shannon channel identity H(X|Z) has zero slack and no uniform bound; C7 best codes have 0/19608 zero-entropy directions. Non-coordinate Shearer/Bregman/clique-entropy collapses to fractional clique-cover ceiling 3.5.",
}

ROUTES = [
    {
        "id": "R01",
        "name": "Quantitative inverse theorem for flat Fourier spectra (sparse Bohr structure)",
        "examples": ["Show every independent set with |I|>=(theta-eps)^d has a nonprincipal Fourier coefficient above eta, or has small doubling/structured Bohr support"],
        "closest_buckets": [9, 17, 18, 21, 27],
        "closing_buckets_and_status": "NOT closed as a theorem, but every universal record-density structural form is blocked/refuted: Bucket 17 (codim-1 Bohr bias loses at most constant 1/7 and single-kernel L^{2q} is blind to flat spectra), Bucket 18 (multi-mode Bohr dichotomy blocked only by the missing inverse theorem), Bucket 9/21 (pure Parseval/eigenvalue has exponential headroom and does not convert bias to a bound). R1 refutes universal full-rank b=1 heavy modes; R2 refutes universal heavy peaks at record-like densities; R3 refutes universal 1D-slice positivity; E2 corrects the slab reading.",
        "append_entries": ["E2", "R1", "R2", "R3", "STAGE36_T3_1"],
        "status": "refuted_as_universal_conditional_gap_only",
        "closure_precisely": "Theorem 36-T3.1 [PROVED, ALL-n, ZERO RATE LOSS] refutes every universal inverse-theorem statement at capacity-achieving scale: flat keyed-shift independent sets with |C|^{1/n}->Theta(C7) have all nonzero Fourier modes <= O(sqrt(n)*0.753947^{s3(n)})->0, cap every skewed box over all 7^{n^2+n} pairs at O(n^2)*0.769600^n, and evade any exponential union of <=1.299^n skewed boxes. R1/R2/R3/E2 refute the remaining rank/heavy-peak/slice/slab structural strengthenings. Thus no unconditional inverse theorem or Bohr-union route can close T-4; only a conditional gap-regime statement for sets with rate strictly above Theta(C7) could survive, and proving that already assumes the sought separation. Moreover even a proved inverse theorem gives structure only; a Bohr-set payoff/density increment must still yield the rate drop.",
        "genuinely_new_assumption_to_break": "Break the absence of a density-sensitive inverse theorem at exponential sparsity: prove a quantitative flat-spectrum alternative valid for |I| >= (theta-eps)^d whose loss is compatible with exponential sparsity, and couple it to a global Bohr-set payoff (or prove directly that flat-spectrum independent sets cannot reach rate theta-eps). Must be global in all 7^d coordinates, not O(k(3/7)^d) local conditioning.",
        "falsifier": "Theorem 36-T3.1's proved capacity-achieving flat sets already kill any theorem asserting a universal heavy mode/Bohr capture for all sets with |I|^{1/n}->Theta(C7)-o(1) (they satisfy its premises at zero rate loss). R2's finite flat sets (d7 M2746, max bias 0.14908) kill record-density versions. A gap-regime claim for |I|>=(theta-eps)^d with theta-eps>Theta is not refuted by these sets; its falsifier is any explicit flat sequence at that exact density, and its validity under Theta=theta is impossible.",
        "prior_art_evidence": ["Map Buckets 17-18 and section 5 Target(a) Branch 1: blocked without an inverse theorem ruling out flat spectra at (theta-eps)^d; no quasirandom upper bound exists.",
                               "exp111-113: full-rank heavy modes and d4 M95 flat at max|xhat|=0.2987; exp112 r=2 Bohr-bias SDP; exp113 flattening SA.",
                               "c7_new_math cycle6_sift Theorem S6.1: exact 28-angle LP heavy-mode 1D slab capture floors (prior art for slab/union steps).",
                               "Stage36 BEAT2 dual Bohr condensation null-model probes (signal real, upper-bound route needs repair).",
                               "stage36 S36_3_GIANT_MODE_INVERSE_AND_THEORY3.md L15-L32 Theorem 36-T3.1: universal inverse/Bohr-union statements PROVED FALSE at capacity-achieving rate; only existential extremizer-selection inverse survives.",
                               "stage26 RESEARCH_DECISION.md L55-L78: unrestricted Fourier route needs an extraction/scale-robust estimate; D_act->0 fails, low-support calculations eliminated; missing signed extensive-term estimate."],
    },
    {
        "id": "R02",
        "name": "Reverse hypercontractivity / global Lp on all 7^d coordinates",
        "examples": ["A non-product reverse hypercontractivity, global Lp, or tensorization-breaking hypercontractivity inequality bounding an independent-set indicator on Z_7^d"],
        "closest_buckets": [9, 17, 21],
        "closing_buckets_and_status": "CLOSED AS STATED by Buckets 9, 17, 21. Bucket 9: Fourier hypercontractivity and the exact Motzkin-Straus N(e)^{otimes d} saddle have exponential headroom (C7 Lambda_neg=+0.6726, 1.9594^d vs 2.11^d bulk; first-order E1=O(d) vanishes). Bucket 17: single-kernel L^{2q} Holder LB <= flat-random baseline for all q (q=inf 0.999992x). Bucket 21: pure g-Parseval water-filling already blows up for d>=2 (Phi_2=1.5225, d->inf rate 6.2526 vs 2.1099).",
        "append_entries": ["BUCKET9", "BUCKET17", "BUCKET21", "R4"],
        "status": "closed_as_stated",
        "closure_precisely": "Every single-kernel, product-kernel, Holder/Bonami-Beckner or pure-Parseval Lp inequality in the repository is defeated by flat B>=1 spectra or has exponential spare headroom. Round-1 queries also surface multi-letter zero-error/global hypercontractivity and Cycle-24 reverse-hypercontractivity/Renyi-Shearer audits whose stated forms collapse to 3.5 or lack a signed-cancellation mechanism. A numeric finite-d margin here is a diagnostic only.",
        "genuinely_new_assumption_to_break": "Break tensorization/product-kernel linearity and the Parseval-only information bottleneck: a genuinely non-product global Lp inequality at exponential sparsity that uses physical-space positivity x>=0 and the clique constraints y=1_{0,1}^d*x<=1 (signed/nonlinear cancellation absent from single-kernel Fourier bounds). It must not reduce to a scalar eigenvalue or a product-kernel Fourier multiplier.",
        "falsifier": "If the proposed inequality holds for product kernels or depends only on the Fourier magnitudes |xhat|^2 (as Buckets 9/17/21 do), it is killed by the exact headroom statements and by R2's flat sets satisfying its flat-spectrum premises. A concrete counterexample would be a feasible non-independent or flat-spectrum vector on P_d(theta-eps) for which the proposed reverse-hypercontractive bound is tighter than the known values; alternatively a proof that the inequality is a sum of single-kernel Fourier multipliers.",
        "prior_art_evidence": ["Map Bucket 9 (exp94-98): N(e)^{otimes d} saddle and Lambda_neg headroom.",
                               "Map Bucket 17 (exp109-110): L^{2q} Holder LB <= flat-random for all q; codim-1 Bohr bias.",
                               "Map Bucket 21 (exp120): pure g-Parseval water-filling blow-up.",
                               "Archive hits: stage29 00_GRAND_HISTORY_POSTMORTEM White Space 5 (tensorization-breaking global hypercontractivity); c7_new_math cycle24 packing Theorem P24.2/M24-P2 reverse hypercontractivity and Renyi/Shearer entropy audit; upper_attack_v6 gen22 wild report Thm W30.3(b) reverse-hypercontractivity seal."],
    },
    {
        "id": "R03",
        "name": "Entropy method / Shearer + Bregman with clique constraints",
        "examples": ["Shearer/Bregman/chain-rule entropy bound on the 7^d coordinates using the 2^d-clique constraints and independent-set marginal inequalities"],
        "closest_buckets": [1, 7],
        "closing_buckets_and_status": "CLOSED AS STATED by Bucket 7 (Entropic / Chain-Rule / Non-Shannon). Classical channels/auxiliary variables with Shannon + all 24 Zhang-Yeung permutations + Ingleton on (X1,X2,E1,E2) give C5^2<=5.000, C7^2<=10.500 -> rate 3.5; multi-letter induced-subgraph covers still yield n/k theta(H)>=theta(G); the fractional-edge-cover polymatroid is itself Ingleton-valid. Bregman/Shearer/chain-rule are Shannon-type subadditivity consequences and lie inside that LP. Bucket 1 (nonnegative volume packing) also collapses to fractional clique cover 7/2.",
        "append_entries": [],
        "status": "closed_as_stated",
        "closure_precisely": "No Shannon-type entropy method with clique constraints can beat fractional clique cover/rate 3.5: the closure is not a lack of cleverness but a dual certificate (the fractional-edge-cover polymatroid satisfies Ingleton). A pure entropy/Shearer+Bregman argument that is expressible as a nonnegative combination of Shannon inequalities on coordinate marginals is already inside this LP.",
        "genuinely_new_assumption_to_break": "Break the Shannon/non-Shannon boundary: produce a valid non-Shannon information inequality (not implied by Shannon/ZY/Ingleton) or couple entropy to a nonlinear global spectral/additive constraint that is not a polymatroid inequality. This is a genuinely new information-theoretic theorem, not a Bregman/Shearer manipulation.",
        "falsifier": "A proposed entropy proof can be refuted mechanically by exhibiting its LP dual as a nonnegative combination of Shannon inequalities plus the known clique-cover constraints, or by checking its bound is >=3.5. For a new non-Shannon inequality, an explicit distribution on 7^d satisfying the constraints but violating the inequality is the smallest falsifier; finite LP checks at d=1..7 do not prove an all-d version.",
        "prior_art_evidence": ["Map Bucket 7 (exp88): Shannon+ZY+Ingleton LP, rate 3.5; multi-letter covers and Ingleton-valid fractional-edge-cover polymatroid.",
                               "Map Bucket 1: nonnegative packing/fractional clique cover = n/2 = 3.5.",
                               "c7_new_math/cycle25/packing/cycle25_packing.md L70-L103 Thm P25.2b: Kahn-Lovasz/Korner clique entropy <= log alpha*(G)=(m/2)^n (alpha*(C7)=3.5>theta); Bregman-Minc permanent bounds count i(G) not alpha(G); exact Shannon channel identity has no uniform bound and C7 best codes have 0/19608 zero-entropy directions.",
                               "Archive hits: operation_c7_crash Phase-5 no-go digest still lists entropy/IT-GAP/LC/P1 as live (conditional Theta<=3.3068, no counterexample) — a non-Shannon/IT-GAP lane, not the Shannon-type Shearer/Bregman/clique route closed above; c7_discovery_lab / pan-math synthesis entropy-method logs; stage26 ENTROPY_AND_PRIVATE_PAIRS."],
    },
    {
        "id": "R04",
        "name": "Additive energy + clique coupling",
        "examples": ["E_add/|I|^3 or U^3 combined with the 2^d-clique / 3^d-clique-fibre constraints to produce a strict below-theta rate bound"],
        "closest_buckets": [12, 9, 19, 25, 26, 27],
        "closing_buckets_and_status": "CLOSED AS STATED by Bucket 12 for the additive-energy part and Buckets 25-27 for the clique-coupling part. Bucket 12: U^2/L4 Cauchy-Schwarz only; E_add/|I|^3=0.704->0.494->0.246, U^3=0.407->0.161->0.0273, sum|xhat|^4 stalls, sharpest L4 CS bound (3/7)^d<1 vacuous, random-set expected E=1.0000 and 4.717^d edges. Adding clique constraints at degree-2 is Bucket 25 (saturates 1.000 for d>=4) and Bucket 26 (all 2-point triangle/subcube cuts slack for d>=4). Local 3^d clique-fibre counting is Bucket 19/27 and asymptotically gives only (3/7)^d local decay.",
        "append_entries": ["BUCKET12", "BUCKET25", "BUCKET26", "BUCKET27", "BUCKET9"],
        "status": "closed_as_stated",
        "closure_precisely": "A coupling of low-order additive energy with 2-point clique constraints is a subset of the degree-2 moment LP already proved to hit 1.000000 at d>=4 (Bucket 25), and all 2-point clique/triangle/subcube cuts are slack there (Bucket 26). The Fourier version has vacuous (3/7)^d lower bound (Bucket 12). No purely second/fourth-moment or 2-point clique inequality can certify the gap.",
        "genuinely_new_assumption_to_break": "Break both closures at once: use genuinely higher-order (true 3-point/degree-4 or phase-sensitive) correlations beyond U^2 and beyond the degree-2 moment LP, while coupling to physical positivity x>=0 and clique constraints. This is essentially the recommended global 3-point route; a mere rescaling/combination of additive energy with clique cuts is already killed.",
        "falsifier": "If a proposed bound is a function of E_add and 2-point clique incidence only, it is refuted by the Bucket 25/26 pseudo-moment witnesses/tables at d>=4 (Phi=1.000000) and by the vacuous Bucket-12 (3/7)^d bound. A finite candidate claiming a sharper constant must reproduce the known degree-2 saturation; an all-d claim must fail if it is a nonnegative combination of degree-2 moment inequalities.",
        "prior_art_evidence": ["Map Bucket 12 (exp100-101): E_add/|I|^3, U^3, L4 CS (3/7)^d vacuous.",
                               "Map Buckets 25-27: degree-2 saturation at d>=4, 2-point cuts slack, fixed-level 3-point limit theta.",
                               "Round-1 Pod3 diagnostics P3-L4-ENERGY/P3-COLLISION/P3-IPR/P3-SIXTH-MOMENT are finite record diagnostics only; canonical additive_energy_random_ratio equals l4_energy_over_M4 field-for-field (round-1 p3-w03 audit)."],
    },
    {
        "id": "R05",
        "name": "Croot-Lev-Pach / Tao slice rank on F7^d",
        "examples": ["Croot-Lev-Pach/Tao slice-rank or polynomial method bound for independent sets in C7^d / cap-set style forbidden differences"],
        "closest_buckets": [8, 11, 14, 24],
        "closing_buckets_and_status": "CLOSED AS STATED by Buckets 8 and 11 (and tensor-functor relatives 14/24). Bucket 11: minimum total degree D for 3-variable slice-rank fitting over F7 is infeasible for D<=9, first feasible D=10 -> Gamma_7(10/3)=7.000000; 2-var D2=4 -> Gamma_7(2)=6.156205. Bucket 8: characteristic-p P3 slice rank exhaustively tested over F2/F3; flattening ranks >=4; Sawin-Tao bounds jump across theta but do not certify below theta. Bucket 14/24 classify scalar strong-product 3-tensor functors (Clique3 ->7; P3 ->6.349/6.366) — all above theta.",
        "append_entries": [],
        "status": "closed_as_stated",
        "closure_precisely": "Polynomial slice rank sees the forbidden-difference set {2,3,4,5} only through low degree; avoiding four differences costs degree 4 per pair, pushing 3-variable degree past the trivial threshold D=9, so Gamma_7(10/3)=7. The entire char-p slice/flattening/tensor-functor family in Buckets 8,11,14,24 gives bounds >=6.15 or 7 and cannot reach theta=3.3177, let alone theta<theta. Fixed-degree slice rank is not a route to a strict gap.",
        "genuinely_new_assumption_to_break": "Break low-degree/polynomial structure: a genuinely non-polynomial (or degree growing with d) auxiliary object that distinguishes the actual C7^n adjacency relation/sign pattern rather than just the forbidden difference set, with a proved sub-exponential rank bound. Any construction remaining a fixed-degree polynomial/3-tensor functor or a fixed-field slice-rank fitting is already inside Buckets 8/11/14/24.",
        "falsifier": "A proposed slice-rank/polynomial bound that yields rate >=6.15/7 is automatically weaker than the known theta corridor; one yielding <theta would contradict the existing exact floor (degree D=10 feasible, D<=9 infeasible for 3-var; D2=4 for 2-var). A claimed general improvement must either lower the degree/increase the slice-rank efficiency beyond the exhaustive F2/F3/F7 checks or use a non-polynomial object; an explicit small-d counterexample/config to its rank estimate is the finite falsifier.",
        "prior_art_evidence": ["Map Bucket 11 (exp100): 3-var F7 infeasible D<=9, feasible D=10 -> Gamma_7(10/3)=7.000000; 2-var D2=4 -> Gamma_7(2)=6.156205.",
                               "Map Bucket 8 (exp89): exhaustive F2/F3 circulant P3 tensors, flattening ranks, Sawin-Tao nullcone supports.",
                               "Map Buckets 14,24: Clique3/P3 scalar strong-product tensor functors give 7.000 and 6.349/6.366."],
    },
    {
        "id": "R06",
        "name": "Degree-4 moment / Lasserre-2 SDP at fixed level (3-point Terwilliger)",
        "examples": ["Fixed-level 3-point PSD moment hierarchy M0_vw=E[x0 x_v x_w]>=0, degree-4 Lasserre-2 SDP, symmetry-reduced Terwilliger blocks"],
        "closest_buckets": [6, 20, 25, 26, 27],
        "closing_buckets_and_status": "CLOSED AS AN ALL-d ENGINE by Bucket 27 (plus closures of lower degrees in 25/26 and raw tensor cones in 6). Bucket 27: full H0-reduced 3-point Terwilliger SDP beats theta^d at finite d (C7^1=3.000000, C7^2=10.259283, C7^3=35.127881) but ratios to theta^d climb 0.9043->0.9321->0.9620->1.0000; conditioning on k-1=O(1) vertices deletes at most (k-1)3^d of 7^d, so theta_k(C7^d)/theta^d >= 1-O(k(3/7)^d)->1, hence lim theta_k^{1/d}=theta for every fixed level k. Bucket 25: degree-2 RLT-2+Shor+edge-zero saturates 1.000 at d>=4. Bucket 26: degree-4 frame superoperator/all 2-point cuts leave Phi=1.000 at d=4..6. Bucket 6: raw cubic/quartic SOS/Garding tensor cones fail by diagonal-positivity vs slot-misalignment (C5^2 K3-SOS min -725220; K4-SOS min -0.0053 / -7.65e7). E1 corrects Bucket 27's d=2,3,4 parenthetical numbers but not the limit.",
        "append_entries": ["E1", "BUCKET25", "BUCKET26", "BUCKET27"],
        "status": "closed_as_fixed_level_engine",
        "closure_precisely": "Any fixed-level hierarchy (including fixed-level Lasserre-2 with 3-point moments) only uses O(1)-vertex local information in the limit; vertex-transitivity leaves 1-O(k(3/7)^d) of the space unconditioned, so its root converges to theta(C7). At finite d the SDP can still numerically beat the local-decay baseline in a Species-1 gate and thus pass v6 as a finite diagnostic, but it cannot be a genuine all-d obstruction without a new d-dependent/global moment ingredient. The raw symmetrized degree-4 tensor/SOS cone is separately killed by slot misalignment in Bucket 6.",
        "genuinely_new_assumption_to_break": "Break fixed-level O(1)-vertex conditioning: a d-dependent, genuinely global 3-point/degree-4 inequality over all 7^d coordinates whose bound does not factor through k-body marginals, or a certified pseudo-moment family that does not converge to theta^d. This is the recommended nonlocal global 3-point route R09; a fixed-level SDP alone cannot break Bucket 27.",
        "falsifier": "For any fixed-level k candidate, the vertex-transitivity lower bound theta_k(C7^d) >= (1-O(k(3/7)^d)) theta^d is the falsifier of an all-d gap claim (its root tends to theta). For raw degree-3/4 SOS tensor cones, Bucket 6's explicit C5^2 sign witnesses are falsifiers. For a finite-d-only candidate, an explicit independent set of size >= its claimed threshold at d=4..7 (using corrected d6 M=1118) is the benchmark falsifier; passing v6 is not proof.",
        "prior_art_evidence": ["Map Bucket 27 (exp129-130): 3-point Terwilliger SDP values and fixed-level asymptotic kill.",
                               "upper_attack_v6/gen8/redteam/diagnosis_spectrum.md L31-L39 (Obstruction B): the (3/7)^n barrier applies only to fixed-k-step localization, NOT to the full global coupled Lasserre-2; C7^2 one-step 10.7477 vs global Las2 10.008581 (99.15% of the theta-alpha gap). This is why fixed-level R06 is closed while global R09 remains open.",
                               "Map Bucket 26 (exp128): degree-4 frame superoperator/2-point cuts Phi_4=Phi_5=Phi_6=1.000000; requires true 3-point PSD moments.",
                               "Map Bucket 25 (exp126-127): degree-2 RLT-2+Shor+edge-zero saturates 1.000000 at d>=4.",
                               "Map Bucket 6 (exp86-87): raw cubic/quartic SOS/tensor cone slot-misalignment witnesses."],
    },
    {
        "id": "R07",
        "name": "Renyi-2 stability / collision entropy",
        "examples": ["Renyi-2/collision entropy deficit or stability inequality for the independent-set law, combined with coordinate marginals or clique constraints"],
        "closest_buckets": [3, 7, 9, 12],
        "closing_buckets_and_status": "CLOSED AS STATED by the combination of Buckets 3, 7, 9, 12. Bucket 3: Mghirbi-Douglas Renyi continuum theta_alpha (alpha in [0,2]) is >=theta and all contractive l2 projections reduce to theta. Bucket 7: Shannon/Renyi/Shearer entropy methods close at rate 3.5. Bucket 12: Renyi-2 collision is sum p^2 = additive energy/L4 fourth moment, with vacuous (3/7)^d CS lower bound; bucket 9 shows pure spectral/Parseval energy has exponential headroom. Round-1 P3-COLLISION/L4/IPR are the same invariant.",
        "append_entries": ["BUCKET12", "BUCKET9", "BUCKET25", "BUCKET26"],
        "status": "closed_as_stated",
        "closure_precisely": "Renyi-2 collision is exactly the additive fourth-moment invariant of Bucket 12 (normalised variously), while Renyi entropy chain rules are Bucket 7 and Renyi spectral variants are >=theta in Bucket 3. Stability interpretations that assert low collision implies structure are contradicted by R2's flat-spectrum sets at record-like density (float64 DFT) and by the random-set expected non-DC energy 1.0000 in Bucket 12. No prior theorem turns a collision deficit into a below-theta rate bound.",
        "genuinely_new_assumption_to_break": "Break the Shannon/Renyi/Parseval class: prove a genuinely non-Shannon Renyi stability inequality with signed/3-point or clique constraints that is not a function of the collision probability alone (if it is a function of collision/L4 only it is Bucket 12 and already vacuous). It would also have to remain valid at exponential sparsity, beyond R2's record-density counterexamples.",
        "falsifier": "Any Renyi-2 stability bound that depends only on collision entropy is tested against the exact identity Renyi-2 = additive energy/L4 and killed by the Bucket-12 random expectation/vacuous (3/7)^d bound. An explicit flat-spectrum independent set like R2's d7 M2746 (max bias 0.14908) whose collision energy does not force bias is a falsifier of the stability implication at record density; a smaller density counterexample at (theta-eps)^d would falsify the sparse version.",
        "prior_art_evidence": ["Map Bucket 3: Mghirbi-Douglas Renyi continuum theta_alpha >=theta.",
                               "Map Bucket 7: entropy/chain-rule closure rate 3.5.",
                               "Map Bucket 12: Renyi-2 collision = additive energy; vacuous L4 CS bound.",
                               "Archive hits: c7_new_math cycle24 packing Renyi/Shearer entropy audit; stage26 ENTROPY_AND_PRIVATE_PAIRS."],
    },
    {
        "id": "R08",
        "name": "Bohr-set structure / union bounds",
        "examples": ["Cover all large independent sets by a union of Bohr sets/slabs of bounded rank/width, then union-bound their size below (theta-eps)^d"],
        "closest_buckets": [17, 18, 27, 9, 21],
        "closing_buckets_and_status": "NOT closed as an abstract union bound, but CLOSED/BLOCKED in every universal structure form currently proposed: Bucket 17 codim-1 Bohr restriction loses at most a constant factor 1/7, never exponential in d; Bucket 18 multi-mode Bohr branch is blocked pending an inverse theorem; Bucket 27 local/slab conditioning gives only (3/7)^d decay; Bucket 9/21 pure Parseval/volume has exponential spare headroom. R1 refutes universal full b=1 rank; R2 refutes universal heavy peaks with flat exact zero-conflict sets down to max bias 0.14908 at d7 M2746; R3 refutes universal slice positivity; E2 clarifies the record slab description (single-coordinate slab max ~46%, not 88-93%).",
        "append_entries": ["E2", "R1", "R2", "R3", "STAGE36_T3_1", "BUCKET17"],
        "status": "refuted_as_universal_conditional_gap_only",
        "closure_precisely": "Theorem 36-T3.1 [PROVED, ALL-n, ZERO RATE LOSS] kills the union-bound/Bohr-capture route at capacity-achieving scale: its explicit flat keyed-shift independent sets (rate -> Theta(C7)) cap every skewed box Y^{-1}(a+[-2,2]^n) across all 7^{n^2+n} pairs at O(n^2)*0.769600^n and even evade an exponential union of <=1.299^n skewed boxes, while capping every sub-rank L1-Bohr ball at O(n^2)*0.783172^n. R1/R2/R3/E2 further refute full-rank, heavy-peak, slice and single-slab readings. Only a conditional gap-regime union theorem for rate strictly above Theta could survive; it cannot be an unconditional standalone route.",
        "genuinely_new_assumption_to_break": "Break the constant-loss/universal-structure barrier: a density-sensitive Bohr-set covering/union theorem whose number of sets and widths are controlled at |I|~ (theta-eps)^d, and a genuinely global payoff that rules out flat sets. Must not rely on universal heavy peaks, full rank, or 1D slice positivity (R1-R3).",
        "falsifier": "A universal Bohr/heavy-mode/skewed-box union theorem is killed outright by Theorem 36-T3.1's proved capacity-achieving flat keyed-shift sets (all nonzero modes ->0, every skewed box O(n^2)*0.769600^n, exponential union <=1.299^n evaded), and at record density by R2's exact flat sets (d4 M103, d5 M314, d6 M942, d7 M2746; max bias 0.34790,0.27199,0.15184,0.14908). A gap-regime claim for |I_d|>=(theta-eps)^d is falsified by any flat sequence at that exact density.",
        "prior_art_evidence": ["Map Buckets 17-18: codim-1 Bohr bias constant loss; multi-mode Bohr branch blocked.",
                               "Append E2/R1/R2/R3: corrected slab/b1..b3 readings and exact flat/subspace/slice witnesses.",
                               "stage36 S36_3_GIANT_MODE_INVERSE_AND_THEORY3.md L15-L32 Theorem 36-T3.1: all universal inverse/Bohr-condensation/union statements proved false at zero rate loss; C_flat caps every skewed box and exponential union of <=1.299^n boxes.",
                               "c7_new_math cycle6_sift Theorem S6.1 heavy-mode 1D slab capture LP; stage36 BEAT2 dual Bohr body/null-model probes."],
    },
    {
        "id": "R09",
        "name": "Global nonlocal 3-point / degree-4 optimal-face Booleanity inequality (RECOMMENDED)",
        "examples": ["Prove an explicit d-dependent, non-fixed-level 3-point/degree-4 inequality on P_d(theta-eps) coupling x>=0 and y=1_{0,1}^d*x<=1, certifying Phi_d<1 or Psi_d<1 or min E_edge>0 for all d"],
        "closest_buckets": [6, 9, 17, 20, 21, 25, 26, 27],
        "closing_buckets_and_status": "NOT closed, but every simpler proxy is closed: Bucket 20 (l_infinity/degree-2 Shor) fails by d=3; Bucket 21 (pure g-Parseval water-filling) blows up at d>=2; Buckets 25-26 (degree-2 RLT-2+Shor, 2-point triangle/subcube/frame cuts) saturate at 1.000000 for d>=4; Bucket 27 closes fixed-level Lasserre-2/Terwilliger asymptotically; Bucket 6 closes raw symmetrized degree-4 SOS/tensor cones; Buckets 9/17 close single-kernel L^{2q}/Parseval-only bounds. None of these proves a d-dependent global 3-point inequality that couples physical positivity with the clique-|y| constraint across all 7^d coordinates.",
        "append_entries": ["BUCKET25", "BUCKET26", "BUCKET27", "E1", "BUCKET21", "BUCKET9", "BUCKET17", "STAGE36_T3_1", "CONJ_LAS_THETA"],
        "status": "open_recommended",
        "closure_precisely": "Not closed by Bucket 27 because Bucket 27's theorem applies to fixed-level k-point SDPs whose O(1)-vertex conditioning only deletes O(k(3/7)^d); diagnosis_spectrum.md L31-L39 explicitly records that the (3/7)^n barrier does NOT apply to the full global coupled Lasserre-2, which at C7^2 is 10.008581 versus 10.7477 for one-step localization. A genuinely d-dependent global 3-point inequality is not a fixed-level hierarchy and could have a uniform positive defect. Buckets 25/26 show exactly where 2-point methods stop (Phi=1.000000 at d>=4). The map's section 5 Target(a) names precisely this missing theorem: a non-degree-2 analytic or degree-4 (Lasserre-2/3-point) bound coupling x>=0 with y<=1, beyond the d=5 w(chi)>2^d sign-flip threshold. OPEN RISK: r8_coupling.md L97-L130 states Conjecture Las-theta (L_inf(Las2)(C7)=theta, OPEN); if true constant-degree moment methods cannot decide Theta and only a non-SDP/integrality/Galois mechanism could. No proof or refutation exists.",
        "genuinely_new_assumption_to_break": "Break (i) the fixed-level local-conditioning barrier (Bucket 27): use global all-7^d-coordinate coupled moments/information, not O(1)-vertex marginals; the global coupled Lasserre-2 object is the concrete open frontier (diagnosis_spectrum Obstruction B). (ii) the slot-misalignment/diagonal-positivity failure of raw symmetrized SOS tensor cones (Bucket 6): certify a nonnegative global combination tailored to the independent-set/clique geometry rather than a raw degree-4 tensor cone. (iii) the Parseval-only/2-point isolation of Buckets 9,17,20,21,25,26: use genuine 3-point correlations and physical positivity x>=0, y<=1. If Conjecture Las-theta is proved, a genuinely non-SDP/integrality or d-growing moment ingredient is required beyond constant-degree Lasserre-2.",
        "falsifier": "Any explicit d0 and x in P_d0(theta-eps) with Phi_d0(x)>=1-o(1) or E_edge(x)=0 (in particular a verified independent set of size >=(theta-eps)^d0, using corrected d6 M=1118) refutes a claimed d0 threshold; a sequence x_d in P_d(theta-eps) with min E_edge(x_d)->0 and Phi_d(x_d)->1 refutes the all-d gap. A proof that the proposed inequality factors through fixed-level k-point moments/vertex conditioning reduces it to Bucket 27 and is a falsifier of its claim to escape closure. Any finite d=4..7 numeric pass is only provisional per ROUND2_BRIEF (gate v6 necessary, not proof).",
        "prior_art_evidence": ["Map section 5 Target(a) Missing Theorem: certify Phi_d(theta-eps)<1 (or Psi_d<1 or min E_edge>0) for all d, beyond the d=5 w(chi)>2^d sign-flip threshold, via a non-degree-2 analytic or degree-4 (Lasserre-2/3-point) bound coupling x>=0 with y=1_{0,1}^d*x<=1.",
                               "Map Bucket 21: Phi_1<=0.506041 then Phi_2<=1.5225, Phi_3<=8.3857; pure g-Parseval blow-up.",
                               "Map Buckets 25-27: degree-2 saturation and fixed-level Terwilliger/Lasserre-k convergence to theta.",
                               "Round-1 Pod3 p3-w03 prior-art audit: (a)-(p) margins are diagnostics; only (d,f,i) were open-adjacent and (n,o,m,b,l,e,k) were duplicate/kill; no margin in (a)-(p) is this global 3-point optimal-face inequality.",
                               "upper_attack_v6/gen8/redteam/diagnosis_spectrum.md L31-L39 Obstruction B: Global Coupled Lasserre-2 Gap — (3/7)^n fixed-k localization barrier does not apply; C7^2 global Las2 10.008581 vs one-step 10.7477; asymptotic product law/global limit OPEN.",
                               "socratic_step19_blackboard/blackboard/r8_coupling.md L97-L130: Las2(C7^n) ratios rising 0.9539, <=0.980, ~0.986-0.990 at n=2,3,4; Conjecture Las-theta OPEN; proved Galois-blindness; two-vertex conditioning route suggested."],
    },
]

BUCKET_TRIAGE = [
    {"bucket": 1, "name": BUCKET_NAMES[1], "t4_relevance": "closed nonnegative packing; fractional clique cover=3.5; only a closure reference, not a route"},
    {"bucket": 2, "name": BUCKET_NAMES[2], "t4_relevance": "closed rank/fractional Haemers/CVZ; collapses to n/2 or entanglement-assisted"},
    {"bucket": 3, "name": BUCKET_NAMES[3], "t4_relevance": "closed Hilbert/PSD/Lovasz and Renyi continuum; every theta_alpha>=theta"},
    {"bucket": 4, "name": BUCKET_NAMES[4], "t4_relevance": "closed Banach/operator-norm extensions (Ando, p>q nonmultiplicative)"},
    {"bucket": 5, "name": BUCKET_NAMES[5], "t4_relevance": "closed Krein alpha=0; indefinite blow-up above (2,2)"},
    {"bucket": 6, "name": BUCKET_NAMES[6], "t4_relevance": "closes raw cubic/quartic SOS/tensor cones by diagonal-positivity vs slot-misalignment; key falsifier for naive R06/R09 tensor/SOS versions"},
    {"bucket": 7, "name": BUCKET_NAMES[7], "t4_relevance": "closes R03 entropy/Shearer/Bregman and R07 Renyi entropy; Shannon/ZY/Ingleton rate 3.5"},
    {"bucket": 8, "name": BUCKET_NAMES[8], "t4_relevance": "closes R05 characteristic-p P3 slice/flattening rank"},
    {"bucket": 9, "name": BUCKET_NAMES[9], "t4_relevance": "closes R02/R04/R07 pure Fourier hypercontractivity/Parseval/eigenvalue routes; exponential headroom"},
    {"bucket": 10, "name": BUCKET_NAMES[10], "t4_relevance": "closed non-self-dual matrix/3-tensor projective norm; no all-d route"},
    {"bucket": 11, "name": BUCKET_NAMES[11], "t4_relevance": "closes R05 Croot-Lev-Pach/Tao polynomial slice rank on F7^d (degree 10 -> 7.0)"},
    {"bucket": 12, "name": BUCKET_NAMES[12], "t4_relevance": "closes R04 additive energy and R07 collision/Renyi-2; vacuous (3/7)^d CS bound"},
    {"bucket": 13, "name": BUCKET_NAMES[13], "t4_relevance": "closed Schatten-p pinching / l_p-Bessel"},
    {"bucket": 14, "name": BUCKET_NAMES[14], "t4_relevance": "closed strong-product clique 3-tensor functor (F=7)"},
    {"bucket": 15, "name": BUCKET_NAMES[15], "t4_relevance": "closed asymmetric l_p->l_q / biorthogonal Lovasz"},
    {"bucket": 16, "name": BUCKET_NAMES[16], "t4_relevance": "closed fractional/noncommutative Haemers (=7/2)"},
    {"bucket": 17, "name": BUCKET_NAMES[17], "t4_relevance": "closes R02 single-kernel L^{2q}/codim-1 Bohr; constant 1/7 loss not exponential"},
    {"bucket": 18, "name": BUCKET_NAMES[18], "t4_relevance": "blocked Bohr-set dichotomy; R1/R2/R3/E2 refute universal structural extras; only sparse inverse theorem remains (R01/R08)"},
    {"bucket": 19, "name": BUCKET_NAMES[19], "t4_relevance": "closes local 2^d cube-hole/parity defect asymptotically ((2theta/7)^d->0)"},
    {"bucket": 20, "name": BUCKET_NAMES[20], "t4_relevance": "closes l_infinity/degree-2 Shor optimal-face Booleanity; fails by d=3"},
    {"bucket": 21, "name": BUCKET_NAMES[21], "t4_relevance": "closes R02/R09 pure g-Parseval water-filling; Phi blows up at d>=2"},
    {"bucket": 22, "name": BUCKET_NAMES[22], "t4_relevance": "closes naive S3 phase coherence and B0 leakage; phase surplus 10x at d7 M3686"},
    {"bucket": 23, "name": BUCKET_NAMES[23], "t4_relevance": "closed non-convex Schatten-p quasi-norm"},
    {"bucket": 24, "name": BUCKET_NAMES[24], "t4_relevance": "closed cone-Bessel/scalar strong-product 3-tensor functors"},
    {"bucket": 25, "name": BUCKET_NAMES[25], "t4_relevance": "closes all degree-2 RLT-2+Shor+edge-zero and R04 2-point clique coupling; saturates 1.000 at d>=4"},
    {"bucket": 26, "name": BUCKET_NAMES[26], "t4_relevance": "closes R04/R06 2-point triangle/subcube/frame cuts; requires true 3-point moments at d>=4"},
    {"bucket": 27, "name": BUCKET_NAMES[27], "t4_relevance": "closes R06 fixed-level Lasserre-2/Terwilliger asymptotically; E1 corrects numbers; escape requires non-fixed-level global moment (R09)"},
    {"bucket": 28, "name": BUCKET_NAMES[28], "t4_relevance": "closed rank-11/catalytic/UPB/tropical/Lee-Yang; Turan lower bounds only"},
]

RECOMMENDED_ROUTE = {
    "route_id": "R09",
    "short_name": "Global nonlocal 3-point / degree-4 optimal-face Booleanity inequality",
    "theorem_statement": "Let theta=theta(C7)=7*cos(pi/7)/(1+cos(pi/7))=3.3176672073940954. There exist eps>0, c>0 and d0 such that for every d>=d0 and every real vector x on the optimal face P_d(theta-eps)={x>=0, sum_v x_v=(theta-eps)^d, xhat(0)=0, y:=1_{0,1}^d*x<=1}, the global Booleanity defect satisfies E_edge(x) >= c (equivalently Psi_d(x)=sum_v y_v^2/(2(theta-eps))^d <= 1-c, and Phi_d(x)<=1-c), where E_edge=sum_v y_v(y_v-1)/(2(theta-eps))^d. The proof must be a d-uniform, genuinely global 3-point/degree-4 inequality (or a non-SDP analytic inequality) on all 7^d coordinates that is not implied by the fixed-level k-point SDP hierarchy and does not reduce to O(1)-vertex conditioning. A finite-d version at d=4..7 may be tested after passing gate v6, but only the all-d theorem counts as a survivor.",
    "equivalent_contrapositive": "If for some eps>0 there are independent sets I_d in C7^d with |I_d|>=(theta-eps)^d for arbitrarily large d (the negation of Theta(C7)<theta-eps), their indicators lie on P_d(theta-eps) with E_edge=0 and Phi_d=Psi_d=1, so the theorem would be false. Proving the theorem proves Theta(C7)<=theta-eps<theta(C7).",
    "why_not_already_closed": ["Bucket 27's asymptotic kill applies only to fixed-level k-point Terwilliger/Lasserre-k SDPs, where vertex-transitivity leaves theta_k(C7^d)/theta^d >= 1-O(k(3/7)^d). It does not rule out a d-dependent global 3-point/degree-4 inequality that uses all 7^d coordinates simultaneously (a nonlocal combination of moments beyond any fixed k-body marginal).",
                            "Buckets 25-26 prove only the 2-point/degree-2 wall (Phi=1.000000 at d>=4) and explicitly point to true 3-point PSD moments as the next hurdle; they do not close the 3-point/degree-4 global object.",
                            "Bucket 6 closes raw symmetrized cubic/quartic SOS tensor cones by the diagonal-positivity vs slot-misalignment counterexamples; that does not close a purpose-built global inequality coupling x>=0 and y<=1.",
                            "Buckets 9/17/21 close pure Fourier-magnitude/Parseval/reverse-hypercontractive proxies; R01/R08 inverse-theorem routes are structurally independent and weakened by R2's flat sets. The map's section 5 Target(a) explicitly names this as the missing theorem."],
    "assumptions_it_must_break": ["Fixed-level local conditioning: must be d-dependent and global across all 7^d coordinates, not a fixed-level k-point SDP (Bucket 27).",
                                 "Purely 2-point/degree-2 information: must use genuine 3-point correlations M0_vw=E[x0 x_v x_w] (Buckets 25-26).",
                                 "Raw symmetrized degree-4 SOS/tensor positivity: must avoid the slot-misalignment/diagonal-positivity blow-up (Bucket 6).",
                                 "Parseval/eigenvalue-only Fourier bounds: must couple physical positivity x>=0 and y=1_{0,1}^d*x<=1 (Buckets 9,17,21)."],
    "explicit_falsifier": ["Finite d0: an explicit x in P_d0(theta-eps) with E_edge(x)=0 or Phi_d0(x)=1-o(1); in particular any verified independent set of size >=(theta-eps)^d0 (use corrected d6 benchmark M=1118, not M=1109).",
                           "All-d: a sequence x_d in P_d(theta-eps) with min E_edge(x_d)->0 and Phi_d(x_d)->1, or a proof that the inequality is implied by fixed-level k-point moments (reduces to Bucket 27).",
                           "Gate contract: run the Species-1 gate v6 on d=4,5,6,7; numeric pass is necessary only, not proof. The d=5,6,7 margins must beat (3/7)^d, and d=6 must use the corrected M=1118 benchmark."],
    "smallest_runnable_checks": ["Evaluate Phi_d, Psi_d, E_edge on P_d(theta-eps) for d=4..7 and compare to gate v6 local-decay baseline (3/7)^d.",
                                 "Search for an independent set with |I|>=(theta-eps)^d at d=4..7 using corrected record lists (d6 M=1118; d8 M=12143/12119/12111 only as lower-bound benchmarks, not upper bounds).",
                                 "Check whether any proposed proof can be written as a nonnegative combination of fixed-level k-point moment inequalities / O(1)-vertex conditioning (would falsify escape from Bucket 27)."],
    "why_this_over_R01_R08": "R01/R08 (sparse quantitative inverse theorem/Bohr union) remain logically open for the near-theta exponential density, but R2 proves flat-spectrum independent sets at record-like densities (max bias 0.14908 at d7 M2746) and R1/R3 refute the universal rank/slice structural readings; any inverse theorem must be density-sensitive at (theta-eps)^d/theta^d -> 0 and still needs a Bohr-set payoff. R09 directly targets the map's named missing theorem, does not rely on any universal Fourier structure refuted by R1-R3, and has a concrete certificate/obstruction object (Phi_d/Psi_d/E_edge) with a defined finite gate v6 contract and explicit falsifier.",
}

OVERALL = {
    "workstream": "T-4",
    "agent": "p3-w03",
    "label": "finite/numerical prior-art and duplicate-risk audit; not a proof, not a candidate",
    "recommended_route": "R09 (Global nonlocal 3-point / degree-4 optimal-face Booleanity inequality)",
    "second_strongest_open_route": "None unconditionally. R01/R08 universal inverse theorem/Bohr union is REFUTED at capacity-achieving zero-rate-loss scale by Theorem 36-T3.1 (stage36 S36_3); only a conditional gap-regime statement for rate strictly above Theta survives and cannot be a standalone route. Non-Shannon IT-GAP/entropy escape in R03 is the only other live conceptual lane noted in old archives, but no all-d proof or precise new inequality exists.",
    "closed_as_stated_routes": ["R02", "R03", "R04", "R05", "R06", "R07"],
    "refuted_as_universal_routes": ["R01", "R08"],
    "recommended_open_routes": ["R09"],
    "no_new_theorem_claimed": True,
    "sync_corrections_used": ["E1", "E2", "E3", "R1", "R2", "R3", "R4"],
}


def parse_results(text: str) -> dict:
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
            "target_routes": targets,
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
        except Exception as exc:  # noqa: BLE001
            entry["error"] = f"{type(exc).__name__}: {exc}"
        results.append(entry)
    return results


def main() -> int:
    query_results = run_queries()
    hits_by_route = {}
    for q in query_results:
        for rid in q["target_routes"]:
            hits_by_route.setdefault(rid, []).append({
                "query_id": q["id"], "query": q["query"],
                "hit_count": q["hit_count"],
                "top_hits": q["top_hits"][:5],
            })
    output = {
        "agent": "p3-w03",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "subteam": "prior_art_route_triage",
        "round": 2,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "label": "finite/numerical all-d route prior-art and Bucket 1-28 duplicate audit (not a proof, not a candidate)",
        "inputs_read": [
            "ROUND2_BRIEF.md (T-4)",
            "SYNC_01.md sections 1 and 3",
            "MASTER_OBSTRUCTION_MAP_APPEND_01.md",
            "MASTER_OBSTRUCTION_MAP_2026-12-20.md Buckets 1-28 (Round-1 mandatory read)",
        ],
        "search_method": {
            "tool": "scripts/archive_search.py on wick (read-only)",
            "command_pattern": "ssh -o BatchMode=yes wick 'cd /home/callard/shannon && python3 scripts/archive_search.py \"<query>\"'",
            "queries_run": len(query_results),
            "queries": [q[1] for q in QUERIES],
            "stored_fields": "rank, stage, kind, path, lines, heading, tier (snippets omitted)",
        },
        "queries": query_results,
        "hits_by_route": hits_by_route,
        "bucket_names": {str(k): v for k, v in BUCKET_NAMES.items()},
        "sync_append_facts": APPEND_FACTS,
        "route_ledger": ROUTES,
        "bucket_triage": BUCKET_TRIAGE,
        "recommended_route": RECOMMENDED_ROUTE,
        "overall": OVERALL,
    }
    OUT_PATH.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {OUT_PATH}")
    print(f"queries: {len(query_results)}; nonzero-hit: {sum(1 for q in query_results if q['hit_count'])}")
    print("routes: " + ", ".join(f"{r['id']}:{r['status']}" for r in ROUTES))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
