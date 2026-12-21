#!/usr/bin/env python3
"""Build the Pod-4 prior-art / screening ledger (qd-p4-w22).

Reads nothing outside the allowed write dir and the read-only prior repository.
Validates that every cited file exists relative to the repository root, then writes
SCREENING_LEDGER.json, SCREENING_LEDGER.md, submission.json and README.md.
The prior-art judgements are read-only synthesis of Buckets 1-37 and named prior
theorems; they are not new numerical claims.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_ledger.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
AGENT_DIR = HERE.parents[1]
CAMPAIGN = AGENT_DIR.parents[4]


def find_repo_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / "memory" / "ARCHIVE_INDEX.sqlite").exists():
            return p
    raise SystemExit("repo root not found")


REPO = find_repo_root(HERE)
AGENT_REL = AGENT_DIR.relative_to(REPO).as_posix()
CAMPAIGN_REL = CAMPAIGN.relative_to(REPO).as_posix()

# ---------------------------------------------------------------------------
# Bucket labels (Buckets 1-37, MASTER_OBSTRUCTION_MAP_2026-12-20.md)
# ---------------------------------------------------------------------------
BUCKETS = {
    1: "Volume / nonnegative packing",
    2: "GL-invariant / rank / Haemers / CVZ (incl. fractional Haemers all fields)",
    3: "Hilbert-space / PSD / orthogonal rep (Lovasz theta, theta_alpha, projective umbrella)",
    4: "Banach-space / operator-norm extensions",
    5: "Krein-space alpha=0 relaxation",
    6: "Higher-degree polynomial & tensor cones",
    7: "Entropic / chain-rule / non-Shannon",
    8: "Characteristic-p P3 slice rank",
    9: "Fourier hypercontractivity & Motzkin-Straus saddle",
    10: "Non-self-dual matrix cones & 3-tensor projective norm (Schrijver theta', Szegedy theta+, DNN/PPT)",
    11: "Croot-Lev-Pach / Tao polynomial slice rank on F7^d",
    12: "Low-order (U2) Cauchy-Schwarz additive energy",
    13: "Schatten-p pinching & ell_p-Bessel",
    14: "Clique 3-tensor functor T_G^(3)(c)",
    15: "Asymmetric ell_p -> ell_q & biorthogonal Lovasz",
    16: "Fractional / non-commutative Haemers H_f^F (k-block fits, all fields)",
    17: "Single-kernel L^{2q} Holder & codim-1 Bohr theta_bias",
    18: "Multi-mode Bohr-set dichotomy",
    19: "2^d-cube hole-counting / parity defect",
    20: "ell_infinity & degree-2/Shor optimal-face Booleanity",
    21: "Pure g-Parseval water-filling",
    22: "Naive 3-point S3-efficiency & macroscopic B0-leakage",
    23: "Non-convex Schatten-p quasi-norm (0<p<1) on fitting matrices",
    24: "Non-self-dual cone-Bessel & scalar strong-product 3-tensor functors",
    25: "Complete degree-2 RLT-2 + Shor/PSD + edge-zero",
    26: "UOR degree-4 frame superoperator & 2-point triangle/subcube cuts",
    27: "Fixed-level Terwilliger / Lasserre-k hierarchy (exp129-exp130)",
    28: "C7^2 rank-11 / catalytic Haemers, UPB separability, signed tropical, Lee-Yang (exp131-exp133)",
    29: "Non-Hermitian CB / Paulsen gamma2 / Haagerup tensor norm / M_k-amplified Schur collapse",
    30: "Signed/chiral/MPS clique & P3 k-tensor diagonal-slice Haemers floor, M^k collapse, minrk_tdet, Hasse-multiplicity CLP/CNS",
    31: "Ordered degree-3 & intermediate H<=S4 degree-4 factorization gauge dichotomy",
    32: "Non-self-dual homogeneous/power/exp cones, octonionic/associative algebras, QI monotones",
    33: "Banach ideal sign-flip pinching / Pietsch pi_p, nonlinear p-Hoffman / Lumer-Bauer, torus rearrangement, hyperbolic pencil lock",
    34: "Non-perturbative hard-core cluster expansions, Pirogov-Sinai neutral flips, Kikuchi/Bethe/TRW/GTZ, Bethe-Hessian instability",
    35: "Kelley-Meka diagonal-spike dominance, cube-packed M2(J) KKT floor, Lovasz shell-1 bump, constant-r P_d(theta) collapse",
    36: "Asymmetric entropic / Renyi / tilted-dual / polar-paired reciprocal law & differential P_lambda splitting",
    37: "Bare-axiom poset non-pinning, cross-graph pinch ceiling (Petbar), gate-v7 kills of candidate traps",
}

MAP_REL = "research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md"
BRIEF_REL = f"{CAMPAIGN_REL}/COMMON_BRIEF.md"
TARGETS_REL = f"{CAMPAIGN_REL}/TARGETS.md"
CAP = f"{AGENT_REL}/captured"

# ---------------------------------------------------------------------------
# helper
# ---------------------------------------------------------------------------


def cite(path: str, lines: str, note: str) -> dict:
    return {"path": path, "lines": lines, "note": note}


# ---------------------------------------------------------------------------
# Mechanisms table
# ---------------------------------------------------------------------------
ROWS = []


def row(**kw):
    kw.setdefault("proposal_source", "COMMON_BRIEF.md L116-L127 / TARGETS.md L54-L57")
    kw.setdefault("key_numbers", {})
    kw.setdefault("citations", [])
    ROWS.append(kw)


row(
    id="P4-01",
    family="A. asymptotic spectrum / Strassen-Zuiddam-Vrana duals",
    mechanism="Fractional Haemers over F_p (p in {2,3,5,7,11}) at blowup k>=3, on C7 and its strong powers.",
    status="killed",
    closed_buckets=["2", "16", "28"],
    closed_exps=["exp107 (k-block Haemers fits, k>=1)", "exp131-exp133 (C7^2 minrank/catalytic Haemers)"],
    why_open_or_killed=(
        "Closed by an exact universal theorem, not by a numerical check. Theorem A21.1 proves "
        "minrk_F(C_{2m+1}[Kbar_k]) = ceil((2m+1)k/2) for every field F, every odd hole C_{2m+1} (m>=2) "
        "and every blowup k>=1; hence H_f^F(C7) = lim_k minrk_F(C7[Kbar_k])/k = 7/2 over every field, "
        "including F_2,F_3,F_5,F_7,F_11 (the proof is the characteristic-free subspace modular identity, "
        "not a rank search). Theorem A22.1 strengthens the 2-copy statement to "
        "H_f^F(C7^{boxtimes 2}) >= 797/72 = 11.069444 > theta(C7)^2 = 11.006916 across all fields and all "
        "k>=1, and lifts to H_f^F(C7^{boxtimes 3}) >= 797/24 = 33.208333. One-shot fitting ranks are also "
        "sealed: minrk_F(C7^{boxtimes 2}) >= 12, >= 13 over F_2, and minrk_{F_2,F_3,F_5,F_7}(C7^{boxtimes 3}) >= 37. "
        "There is no finite-field or finite-k exception for k>=3; k>=1 is already covered."
    ),
    assumption_the_proposal_would_need_to_break=(
        "The closed assumption is that the characteristic or a finite blowup k can drop the fractional-Haemers "
        "rate below the characteristic-free limit ceil(nk/2) and below theta(C7)=3.317667. The A21.1 proof uses "
        "only nondegeneracy of the standard dot product over an arbitrary field and submodularity of subspace "
        "dimension, so finite characteristic and k>=3 cannot break it. Escaping would require a different "
        "(non-submodular / non-fitting / non-field) rank notion, which is outside this mechanism."
    ),
    does_proposal_break_closed_assumption="no",
    citations=[
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle21/algebra/cycle21_algebra.md", "L9-L27",
             "Thm A21.1: minrk_F(C_{2m+1}[Kbar_k])=ceil((2m+1)k/2), all F, all k>=1; H_f^F(C7)=7/2."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle22/algebra/cycle22_algebra.md", "L10-L32",
             "Thm A22.1: H_f^F(C7^{boxtimes 2}) >= 797/72 > theta^2, all F, all k>=1; lifts to C7^3 >= 797/24."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle22/algebra/cycle22_algebra.md", "L41-L42, L75-L76",
             "Table values 797/72 and 797/24; M22-A1 retires 2-copy fractional Haemers."),
        cite(MAP_REL, "L21, L35, L47",
             "Buckets 2, 16, 28: H_f^F(C7)=7/2 all fields/blowups; k-block fits; C7^2 rank-11 killed."),
        cite("research/08_open_exploration/2026-12-20_classical-spectral-point-vs-entanglement/README.md", "L20-L28",
             "All-field H_f(C7)=7/2 record."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle10/critic/critic_algebra.md", "L8-L21",
             "minrk_{F_2,F_3,F_5,F_7}(C7^{boxtimes 3}) >= 37 (one-shot Haemers cannot beat theta^3)."),
    ],
    key_numbers={"H_f^F(C7)": "3.5 (all fields, k>=1)", "H_f^F(C7^2) lower bound": "797/72 = 11.069444 > theta^2 = 11.006916",
                 "H_f^F(C7^3) cycle22 lower bound": "797/24 = 33.208333", "minrk_F(C7^2)": ">=12 (>=13 over F2)",
                 "minrk_{F2,F3,F5,F7}(C7^3)": ">=37 > 36.517283"},
    expected_outcome="No improvement possible; expected outcome exactly H_f=3.5>theta on every power. Do not run.",
    recommended_action="Do not run. Cite A21.1/A22.1 and Buckets 2/16/28.",
)

row(
    id="P4-02",
    family="A. asymptotic spectrum / Strassen-Zuiddam-Vrana duals",
    mechanism="Non-Lovasz quantum functionals (CVZ F_theta, Strassen support zeta^theta/rho^theta, asymptotic slice rank) on C7 from clique-supported / T-fitting 3-tensors.",
    status="killed (all T-fitting and G3-closed tensor classes)",
    closed_buckets=["2", "3", "8", "14", "24", "30", "31"],
    closed_exps=["exp79-exp89", "exp106", "exp125"],
    why_open_or_killed=(
        "The CVZ quantum functional F_theta is only a valid strong-product upper bound on a "
        "clique-supported / T-fitting tensor. Theorem 9 (gen1) proves a universal peeling-Haemers collapse: "
        "for every T-fitting s-tensor T (any order s, blowup b, tight or slack rank r, any field), "
        "H_f^F(G) <= sr~(T)/b <= rho^theta(supp K)/b and H_f^C(G) <= Phi_{T,theta}^f(G) for all theta in Delta_s. "
        "On C7, H_f = 7/2 = 3.5, so no F_theta / zeta^theta / slice-rank bound from a T-fitting tensor can go below 3.5. "
        "Theorem W2-12(c) (gen23) closes the G3-closed complex 3-tensor supports E_ab^+(C7) for every theta in Delta_3: "
        "zeta^theta(T) >= F_theta(T) >= rk_G(T) >= sr~(T) >= gr~(T) >= 3.5. Explicit cycle-7 numerics agree: the "
        "disjoint clique-cover tensor gives F_theta=4.0, symmetric C7 tensors >=7.0, DFT-zeroed circulant tensors "
        ">=5.03. Family-379 Euclidean tensor prices reduce on 3-site triangles to F_theta and were closed on all "
        "T-fitting tensors in gen2 (Thm 11/R-F379/W5.1)."
    ),
    assumption_the_proposal_would_need_to_break=(
        "The closed assumption is that a tensor-based (non-Lovasz) functional optimized over G3-closed/T-fitting "
        "tensors can drop below the matrix/Haemers floor H_f(C7)=3.5. Closed by the flattening-rank/peeling "
        "inequality + LP-dual Jensen (zeta^theta>=rk_G>=sr~/2) + Kempf-Ness moment-polytope duality (F_theta>=rk_G). "
        "To be genuinely new the tensor must be non-fitting (outside T-fitting), or the construction must use a "
        "non-G3-closed support, shifted-crossing sum, border degeneration, or a catalyst (Escape B) or an intrinsic "
        "Delta(G) point outside tensor pullbacks (Escape C); none of these is a 'quantum functional on C7/C7^2' in the usual sense."
    ),
    does_proposal_break_closed_assumption="no",
    citations=[
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md", "L15-L19, L38-L49, L154-L155",
             "Thm 9: sr, sr~, rho^theta, F_theta all >= H_f = 3.5 on all T-fitting s-tensors."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/wild2/gen23_wild2_report.md", "L13-L21, L51-L58, L105",
             "Thm W2-12(c): every zeta^theta, F_theta, rk_G, sr~, gr~ >= H_f = 3.5 on E_ab^+(C7), all theta."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/cycle7_banach.md", "L11-L18, L34-L43",
             "CVZ F_theta on clique-supported 3-tensors: C7 clique-cover 4.0, DFT-zeroed asymmetric >= 5.03, symmetric >= 7.0."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle23/packing/cycle23_packing.md", "L20",
             "theta^+ = theta = theta' on all 7 benchmark graphs incl. C7, C7^2."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen2/spectrum/gen2_proposal.md", "L29-L30",
             "Theorem 10: complete closure of Escape A (partition rank and border partition rank)."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen2/redteam/gen2_final_verdict.md", "L27-L33",
             "Complete Family-379 T-fitting barrier verified."),
    ],
    key_numbers={"CVZ F_theta(C7 clique-cover tensor)": "4.0", "CVZ F_theta(C7 symmetric)": ">=7.0",
                 "CVZ F_theta(C7 DFT-zeroed circulant)": ">=5.03376", "H_f(C7) floor": "3.5",
                 "theta(C7)": "3.3176672074"},
    expected_outcome="Killed for every T-fitting/G3-closed tensor class. Any survival must be a non-fitting Escape-B/C construction (see P4-05, P4-11).",
    recommended_action="Do not re-run T-fitting CVZ/support-functionals; route any escape to P4-05/P4-11.",
)

row(
    id="P4-03",
    family="A. asymptotic spectrum / Strassen-Zuiddam-Vrana duals",
    mechanism="Non-Lovasz quantum functionals / Strassen support functionals on C7^{boxtimes 2} (2-copy fitting tensors, E_alpha^QR).",
    status="killed for T-fitting tensor pullbacks; residual only via non-fitting objects",
    closed_buckets=["2", "3", "10", "24", "28", "30", "36"],
    closed_exps=["exp131-exp133"],
    why_open_or_killed=(
        "The same Theorem 9 collapse applies at every power d: on C7^{boxtimes 2} every T-fitting tensor has "
        "F_theta / rho^theta / sr~ >= H_f(C7)^2 = 3.5^2 = 12.25 > theta(C7)^2 = 11.006916. Independently "
        "H_f^F(C7^{boxtimes 2}) >= 797/72 = 11.069444 > theta^2 (A22.1). Vrana E_alpha^QR(C7^2) = 13.75, 16.19, "
        "18.76, 20.28, 21.23 for alpha=0.10,...,1.00, all >= theta^2; TH<->Haemers interpolation at alpha=0.5 gives "
        "11.61 > theta^2. TH<->VP(0.5) gives 10.491 < theta^2 but is non-submultiplicative (fails G1 on C5 and G3 on "
        "product pairs), hence not a spectral point. No quantum-functional computation below theta^2 exists."
    ),
    assumption_the_proposal_would_need_to_break=(
        "Same closed assumption as P4-02, plus the 2-copy submultiplicativity gate G3: a value below theta^2 must "
        "come from a valid ⊠-multiplicative functional, not from a finite-copy non-submultiplicative relaxation. "
        "The only non-excluded escape is a non-fitting tensor / intrinsic Delta(G) point (Escape B/C)."
    ),
    does_proposal_break_closed_assumption="no",
    citations=[
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md", "L38-L49, L154-L155",
             "Thm 9 holds for all b and all d; F_theta(T) >= H_f(G)=3.5 per copy."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/cycle23_banach.md", "L37-L56",
             "Vrana E_alpha^QR values on C7_sq; E_alpha^QR >= theta; TH<->Haemers >= 11.61; TH<->VP non-submultiplicative."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle22/algebra/cycle22_algebra.md", "L10-L32, L41-L42",
             "H_f(C7^2) >= 797/72 > theta^2 across all F and k>=1."),
        cite(MAP_REL, "L21, L47, L278",
             "Buckets 2, 28, 36: all-field Haemers; rank-11/catalytic; entropic/Renyi floor >= theta."),
    ],
    key_numbers={"H_f(C7^2)": ">= 797/72 = 11.069444 > theta^2 = 11.006916",
                 "E_alpha^QR(C7_sq) alpha=0.5": "18.764476", "TH<->Haemers(0.5) on C7_sq": "11.611835",
                 "TH<->VP(0.5) on C7_sq": "10.491385 (fails G3, non-submultiplicative)"},
    expected_outcome="Killed for all T-fitting 2-copy tensors. No sub-theta^2 quantum functional exists in the record.",
    recommended_action="Do not run 2-copy fitting CVZ; only P4-05/P4-11 escapes remain.",
)

row(
    id="P4-04",
    family="A. asymptotic spectrum / Strassen-Zuiddam-Vrana duals",
    mechanism="Vrana graph quantum Renyi functionals E_alpha^QR / Vrana convex-corner interpolation between known graph parameters (TH, Haemers, QSTAB, VP).",
    status="killed for the tested corner pairs (and generically for Pel/vertex-transitive graphs)",
    closed_buckets=["3", "16", "24", "36"],
    closed_exps=[],
    why_open_or_killed=(
        "Cycle 23 Theorem B23.2: (a) E_alpha^QR(G) >= theta(G) for all alpha in (0,1] (monotone in alpha), and the "
        "C7 value at alpha=0.5 is 4.331798 > chi_bar(C7)=4, failing the gate; (b) on any vertex-transitive graph every "
        "spectral point attains its maximum probabilistic refinement at uniform P*, so Vrana's log-convex interpolation "
        "collapses to the geometric mean of the endpoints. TH<->Haemers and TH<->QSTAB endpoints both exceed theta on "
        "C7 and C7^2 (Haemers = 3.5^n), locking all alpha above theta (3.407614 at alpha=0.5). TH<->VP drops below theta "
        "(3.154838) but VP is non-submultiplicative and fails G1/G3. Map Bucket 36 records the general Renyi floor "
        "min_M 2^{H_alpha(M/n)} >= theta(G) for all alpha>=0."
    ),
    assumption_theoretical="",
    assumption_the_proposal_would_need_to_break=(
        "The closed assumption is that Vrana probabilistic refinement / Petz-Renyi interpolation between standard "
        "corners can yield a sub-theta strong-product-submultiplicative point on C7. Closed by upper-monotonicity "
        "(E_alpha^QR >= theta), vertex-transitive collapse to the geometric mean, and non-submultiplicativity of VP. "
        "A new mechanism would need a genuinely non-convex / non-vertex-transitive / non-Renyi corner pair with an "
        "independent submultiplicativity proof."
    ),
    does_proposal_break_closed_assumption="no",
    citations=[
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/cycle23_banach.md", "L37-L56",
             "Thm B23.2: E_alpha^QR >= theta for all alpha; vertex-transitive corner collapse; TH<->VP fails G1/G3."),
        cite(MAP_REL, "L43, L278",
             "Bucket 24 (scalar 3-tensor functors exhausted; only Clique3 F=7 and P3 F=6.349) and Bucket 36 (Renyi floor >= theta)."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/cycle7_banach.md", "L11-L18",
             "CVZ F_theta definition and multiplicative calibration."),
    ],
    key_numbers={"C7 E_0.5^QR": "4.331798", "C5 E_0.5^QR": "2.834576", "C7 TH<->Haemers(0.5)": "3.407614",
                 "C7 TH<->VP(0.5)": "3.154838 (fails G1/G3)", "theta(C7)": "3.317667"},
    expected_outcome="Killed for all standard corner interpolations; VP endpoint invalid as upper bound.",
    recommended_action="Do not re-run; only a genuinely new corner family with submultiplicativity could reopen this.",
)

row(
    id="P4-05",
    family="A. asymptotic spectrum / Strassen-Zuiddam-Vrana duals",
    mechanism="General new asymptotic-spectrum point Phi in Delta(G) (non-Lovasz, non-fitting, non-conic) in the W32.3 window; Strassen-Zuiddam duality search.",
    status="genuinely open (residual)",
    closed_buckets=["none directly; bounded by 1-37 exhaustiveness of standard mechanisms"],
    closed_exps=[],
    why_open_or_killed=(
        "By Zuiddam duality Theta(C7)=min_{Phi in Delta(G)} Phi(C7); a strict bound Theta<theta is equivalent to a "
        "multiplicative, monotone, normalized graph parameter Phi with Phi(C7)<theta(C7). Stage 41's permanent-seal "
        "audit lists as one of only three mechanism shapes not excluded by any Stage 34-41 theorem: (a) a "
        "non-complement-symmetric asymptotic-spectrum point Phi in Delta(G) inside the W32.3 window "
        "Phi(C7bar) in (2.109916, sqrt(5)] with Phi(C5)=sqrt(5). No such point has ever been constructed in the "
        "repository (Stage 29 'White Space 3'; Stage 37 Vrana-Zuiddam connectedness note gives no new C7 value). "
        "All known points are theta, H_f (3.5), chi_bar_f, or non-submultiplicative relaxations."
    ),
    assumption_the_proposal_would_need_to_break=(
        "It must break the 'standard spectrum' closure: all known constructions factor through conic/SDP relaxations "
        "(collapse to theta), field-linear fitting ranks (collapse to H_f=3.5), or submodular/entropy/cover/abelian "
        "structures. A valid point must simultaneously pass normalization (Kbar_m -> m), C5 gate (>=sqrt5), and "
        "complement duality (Phi(C7)Phi(C7bar)>=7, forcing a strict complement surplus Phi(C7bar)>2.109916). "
        "No construction in the record passes all three with Phi(C7)<theta."
    ),
    does_proposal_break_closed_assumption="yes-would-have-to",
    citations=[
        cite("research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md", "L107-L124",
             "Permanent Stage 41 seals; the only three surviving mechanism shapes (non-complement-symmetric spectrum point, sub-partition-rank, growing-degree SOS)."),
        cite("research/05_exact_theta_stages/stage29_grand_discovery/00_GRAND_HISTORY_POSTMORTEM.md", "L128-L138",
             "White Space 3: non-fitting, non-conic Strassen spectrum Delta(G) in the W32.3 window; no point constructed."),
        cite(MAP_REL, "L102-L114",
             "Five-axiom asymmetric dual corner C(G); missing lemma, complement squeeze."),
        cite("research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/notes/literature.md", "L91-L98",
             "Vrana-Zuiddam asymptotic-spectrum connectedness gives no new C7 value."),
        cite("research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/report.md", "L67-L73, L98-L103",
             "Non-fitting, non-O(N)-invariant Delta(G) candidates filtered by W32.3; all naive deformations pinned."),
    ],
    key_numbers={"theta(C7)": "3.3176672073940954", "W32.3 window for Phi(C7bar)": "(2.109916..., sqrt(5)=2.2360679]",
                 "known valid points below theta": "none"},
    expected_outcome="Only truly open asymptotic route, but no concrete functional/candidate exists; requires a new multiplicative graph parameter. High risk, potentially unbounded search.",
    recommended_action="Open; do not claim closure. Any proposal must name the exact multiplicative monotone functional and pass the 3 gates on C5/C7/C7bar.",
)

row(
    id="P4-06",
    family="B. Schrijver theta' / Lasserre-Schrijver hierarchy on C7^{boxtimes 3}",
    mechanism="Symmetry-reduced Schrijver theta'(C7^{boxtimes 3}) (single SDP, D7 wr S3 quotient, 343 vertices, group order 2058).",
    status="killed (exact value = theta(C7)^3)",
    closed_buckets=["10", "24", "27"],
    closed_exps=[],
    why_open_or_killed=(
        "theta' equals theta identically on C5, C7, C7bar and C7^{boxtimes 2} (Bucket 10; the optimal Lovasz X_th "
        "is entrywise nonnegative, so the nonnegative strengthening does not bite). Schrijver's theta' is "
        "supermultiplicative: theta'(G boxtimes H) >= theta'(G) theta'(H) (gen7 Thm S22; bucket-10/24 records). "
        "Therefore theta'(C7^{boxtimes 3}) >= theta'(C7^2) theta'(C7) = theta(C7)^2*theta(C7) = theta(C7)^3, while "
        "theta' <= theta and theta is multiplicative gives <= theta(C7)^3. Hence theta'(C7^{boxtimes 3}) = theta(C7)^3 "
        "exactly; a symmetry-reduced SDP can only reproduce 36.5172832692, not beat it. Independent finite-d records "
        "are consistent: 2-vertex-conditioned theta' on C7^3 = 36.077424 (a conditioned subgraph bound, not full theta'), "
        "and Schrijver union-SDPs over 33-code orbits 33.92-35.78 do not bound theta(C7^3) and cannot lift to n->inf "
        "(covering family of size 7^{Theta(n^2)}). Thm S33 also proves complete Schrijver collapse lim_m theta'(G^{boxtimes m})^{1/m}=theta(G) "
        "on strict-gap Hamming graphs (even N)."
    ),
    assumption_the_proposal_would_need_to_break=(
        "The closed assumption is that adding nonnegativity to the Lovasz SDP (Schrijver theta') can produce a strict "
        "drop below theta on a strong power of C7. The record proves theta'=theta at n=1,2 and theta' supermultiplicative "
        "+ theta'<=theta, hence theta'=theta^3 at n=3 exactly. No additional nonnegativity constraint can lower theta' "
        "below theta^3; a newly defined stronger-than-theta' relaxation would be a different mechanism (Lasserre/higher order, P4-07/P4-09)."
    ),
    does_proposal_break_closed_assumption="no",
    citations=[
        cite(MAP_REL, "L29, L43, L47",
             "Bucket 10: theta'=theta=theta+ on C5,C7,C7bar,C7^2; optimal X_th entrywise nonnegative, Delsarte LP=theta'=theta."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/spectrum/gen7_proposal.md", "L1-L13",
             "thm S22: Schrijver theta' is supermultiplicative; thm S24 ambient pole; nonnegative-dual submultiplicativity note."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle8/banach/cycle8_banach.md", "L14",
             "Verified |theta(C7)-theta'(C7)|<1e-6 because Lovasz optimal primal already in DNN."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle23/packing/cycle23_packing.md", "L20",
             "theta^+=theta=theta' on all benchmark graphs."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/spectrum/gen9_proposal.md", "L21-L31, L76-L117",
             "Thm S33: closed-form Schrijver collapse; odd-N graph obstruction left open."),
        cite("research/02_discovery_stages/stage22/cycle2/wedge_d/wd_c2_w196_and_2vtx_cond.json", "L85-L88",
             "Finite-d 2-vertex conditioned theta' on C7^3 = 36.07742385 (not full theta'(C7^3))."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle6/sift/cycle6_sift.md", "L21-L33",
             "Schrijver union-SDP theta'(U) only for subsets U of C7^3; no all-n lift (7^{Theta(n^2)} covering)."),
    ],
    key_numbers={"theta'(C7)": "theta(C7)=3.3176672074", "theta'(C7^2)": "theta(C7)^2=11.006915699",
                 "theta'(C7^3)": "theta(C7)^3=36.5172832692 (by supermultiplicativity + theta'<=theta)",
                 "2-vtx conditioned theta'(C7^3)": "36.077423848 (max over 16 B3 orbits; finite-d only)",
                 "2-vtx conditioned theta(C7^3)": "36.282338013"},
    expected_outcome="Exact equality theta'(C7^3)=theta^3; no strict drop. A D7 wr S3 symmetry-reduced solve would just confirm 36.5172832692.",
    recommended_action="Do not run as an upper-bound engine. Only a strictly stronger hierarchy (P4-07/09) could differ.",
)

row(
    id="P4-07",
    family="B. Schrijver theta' / Lasserre-Schrijver hierarchy on C7^{boxtimes 3}",
    mechanism="Symmetry-reduced higher-order Lasserre / Schrijver-level SDPs on C7^{boxtimes 3} (343 vertices, D7 wr S3 order 2058), e.g. Las_k^+, S3-coupled 3-point Lasserre-2, Terwilliger vartheta_3; check finite-d ceilings vs theta^3 = 36.517283.",
    status="finite-d diagnostic only; killed as all-n / Theta-moving mechanism",
    closed_buckets=["20", "25", "26", "27", "31"],
    closed_exps=["exp129-exp130 (Terwilliger/Lasserre-k; bucket 27)", "exp127-exp128 (2-point LP wall)"],
    why_open_or_killed=(
        "Fixed-level Lasserre/Terwilliger hierarchies cannot move Theta: Bucket 27 proves for every fixed level k, "
        "vartheta_k(C7^{boxtimes d}) / theta^d >= 1 - O(k(3/7)^d) -> 1, so lim_d vartheta_k^{1/d}=theta(C7). "
        "Stage 41 A41-4 further retires fixed level-2 quantitatively: Las_2^+(C7^{boxtimes 4}) >= 114.63044 gives "
        "L_inf^+ >= 3.2721 > C23, so no fixed-level-2 Lasserre bound can ever certify Theta(C7)<3.2721. "
        "Finite-d values on C7^3 already recorded: Las_2^+(C7^3) in [33.90314580 (gen19 certified LB), 35.08033846 "
        "(gen20 UB)] (earlier [33.9687,34.0290]); sparse Las_3^+(C7^3) <= 34.194152 (K=167; full level-3 K=15,444 unsolved); "
        "S3-coupled 3-point Lasserre-2 35.128204; Terwilliger vartheta_3(C7^3)=35.127881 (root 3.2750); vartheta_3(C7^2)=10.259286. "
        "All are below theta^3=36.517283 by a few percent but remain finite-d (and > alpha(C7^3)=33). The variable-split "
        "closure VSC(C7^3)=36.512219 < theta^3 (0.0139% gap; SCS only) is an even weaker finite-level drop and is explicitly "
        "not submultiplicative (VSC(C5)=2<sqrt5 but VSC(C5^2)=5>4)."
    ),
    assumption_the_proposal_would_need_to_break=(
        "The proposal must break the fixed-level / O(1)-vertex-conditioning ceiling (level k constant while d grows gives "
        "rate theta) and the supermultiplicativity barrier for Las_t: finite-d relaxations give only lower bounds on "
        "L_inf and a finite-n value < theta^n proves nothing about Theta without an n-uniform rate. It would have to be "
        "a genuinely growing-level construction (level proportional to d, or non-univariate non-SOS), i.e. exactly Stage 41's "
        "surviving shape (c), not a fixed degree-3/4 D7 wr S3 SDP. The 2058-element D7 wr S3 quotient is already the "
        "standard symmetry reduction (B_3 = {+-1}^3 wr S3 is index 2; prior 3-point/Terwilliger and conditioned-SDP records "
        "use B_3/D7 wr S3 orbits); symmetry alone does not change the collapse."
    ),
    does_proposal_break_closed_assumption="no (fixed level); yes only if level grows with d",
    citations=[
        cite(MAP_REL, "L39, L44-L46, L117-L118",
             "Buckets 20,25,26,27: degree-2/Shor walls; fixed-level Lasserre/Terwilliger asymptotic kill; d>=4 needs 3-point/4-point PSD."),
        cite("research/06_socratic_steps/socratic_step21_breakthrough/face2_level3/README.md", "L14-L23, L49-L55, L108-L156",
             "Las_3^+ finite-n values; Las_2^+(C7^3) in [33.9687,34.0290]; L_inf^+ >= 3.2721; finite n cannot decide; monotone chain."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/spectrum/gen19_phase_d.md", "L21-L23",
             "Certified LB Las_2^+(C7^3)>=33.90314580 (all 20 blocks PSD); all-n floor 3.23653270."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/spectrum/gen20_phase_d.md", "L20-L21",
             "Dual sandwich 33.99858735 <= Las_2^+(C7^3) <= 35.08033846 < theta^3."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/spectrum/gen15_spectrum_report.md", "L47-L61, L116-L122",
             "Slice-infeasible orbit classification; pure-LP proof Las_2^+(C7^4)<theta^4; G15-S1 full C7^3 test."),
        cite("research/08_open_exploration/2026-12-18_split-closure/README.md", "L13-L21, L76-L90, L116-L118",
             "VSC(C7^2)=10.936722, VSC(C7^3)=36.512219 (SCS only); not submultiplicative, no all-n implication."),
        cite("research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md", "L29, L64, L112, L124",
             "A41-4: fixed-level-2 Lasserre retired (L_inf^+>=3.2721); must break via growing-degree deg=c n."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/cycle23_banach.md", "L10-L25",
             "3-point Terwilliger vartheta_3 values (C7^3=35.127881) and proof it is supermultiplicative / fails gates."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/spectrum/gen9_proposal.md", "L12-L18, L64-L70",
             "Thm S32: S3-coupled 3-point Lasserre-2 bounds on C7^3 (35.128204) and C7^4 (119.6667)."),
        cite("research/02_discovery_stages/stage22/cycle2/wedge_d/wd_c2_w196_and_2vtx_cond.json", "L85-L88",
             "2-vertex conditioned theta'=36.0774, theta=36.2823 on C7^3 (finite-d diagnostics)."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle6/sift/cycle6_sift.md", "L21-L33",
             "Schrijver union-SDP subset values 33.92-35.78 and 7^{Theta(n^2)} covering-entropy block."),
    ],
    key_numbers={"theta(C7)^3": "36.5172832692", "Las_2^+(C7^3) certified sandwich": "[33.90314580, 35.08033846]",
                 "Las_2^+(C7^3) earlier record": "[33.9687, 34.0290]", "sparse Las_3^+(C7^3) upper bound": "34.194152 (K=167; full K=15,444 unsolved)",
                 "3-pt Terwilliger vartheta_3(C7^3)": "35.127881", "S3-coupled 3-pt Lasserre-2 C7^3": "35.128204",
                 "VSC(C7^3)": "36.5122192204 (SCS only)", "VSC(C7^2)": "10.936722073", "L_inf^+(C7) floor": "3.2721 (A41-4)",
                 "alpha(C7^3)": "33"},
    expected_outcome="Finite-d ceiling only (a few percent below theta^3 at d=3), shrinking relatively with d; cannot move Theta. Fixed-level computation is diagnostic, not a proof of Theta<theta.",
    recommended_action="Do not present a finite-d D7 wr S3 SDP ceiling as a Theta bound. Only a growing-level/proportional-degree variant (P4-09) is genuinely open.",
)

row(
    id="P4-08",
    family="B. Schrijver theta' / Lasserre-Schrijver hierarchy on C7^{boxtimes 3}",
    mechanism="Lovasz-Schrijver N_+ lift-and-project (Schrijver LP/hierarchy, 'Schrijver hierarchy') on C7^n.",
    status="killed",
    closed_buckets=["10", "25", "26", "27"],
    closed_exps=[],
    why_open_or_killed=(
        "Thm S37(e) proves permanent all-n closure of the full Lovasz-Schrijver N_+(C7^{boxtimes n}) at theta(C7)^n; "
        "Thm S48 proves the sublinear-round N_+^{k(n)} / k-box closure is also theta-tight; docs/BREAKTHROUGHS 3.4 "
        "records sublinear N_+^{o(n)} and the 1-vertex Schrijver (3/7)^d collapse. N_+ is thus not a source of a "
        "strict all-n drop."
    ),
    assumption_the_proposal_would_need_to_break=(
        "Would need to break the all-n closure theorem for N_+ (all rounds) and the sublinear-round closure; no "
        "finite-round or sublinear-round variant can beat theta. A superlinear-round non-conic lift would be a new "
        "mechanism outside the closed Schrijver/Lovasz-Schrijver hierarchy."
    ),
    does_proposal_break_closed_assumption="no",
    citations=[
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/spectrum/gen11_phase_d.md", "L10-L11",
             "Thm S37(e): permanent all-n closure of FULL Lovasz-Schrijver N_+(C7^{boxtimes n})."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/spectrum/gen16_spectrum_report.md", "L23-L24",
             "Thm S48: sublinear-round Lovasz-Schrijver N_+^{k(n)} & k-box closure."),
        cite("docs/BREAKTHROUGHS.md", "L80-L83",
             "Sublinear N_+^{o(n)} and 1-vertex Schrijver (3/7)^d collapse."),
        cite("research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/REDTEAM_PLAN_AUDIT.md", "L242-L245",
             "Wall H1 theta-rank/fixed-level Lasserre limit not a frontier entry."),
    ],
    key_numbers={"N_+(C7^{boxtimes n})": "theta(C7)^n for all n (closure)"},
    expected_outcome="Killed; N_+ gives no improvement.",
    recommended_action="Do not run Lovasz-Schrijver N_+ rounds as an upper-bound engine.",
)

row(
    id="P4-09",
    family="B. Schrijver theta' / Lasserre-Schrijver hierarchy on C7^{boxtimes 3}",
    mechanism="Growing-degree / proportional-degree Lasserre-Positivstellensatz (deg = c n) or non-univariate SOS / non-SOS Boolean inequality on C7^n.",
    status="genuinely open (residual)",
    closed_buckets=["none; explicitly listed as surviving in Stage 41"],
    closed_exps=[],
    why_open_or_killed=(
        "Stage 41's permanent seals state the exact hidden assumption that must break: 'genuinely growing-degree "
        "(deg = c n) non-univariate SOS or non-SOS asymptotic spectrum points'. Audit A's surviving shapes include "
        "(c) non-univariate, growing-degree (deg=c n) multivariate SOS / classical Boolean non-submodular inequalities. "
        "Prior conjectures (F05-C1 B_n-orbit level-3 Lasserre limit; F08-C1 proportional-degree profile; theta-rank C3) "
        "were left open, with upper limits from fixed-level results. No construction with a proved all-n rate below theta exists."
    ),
    assumption_the_proposal_would_need_to_break=(
        "It breaks the fixed-level assumption (degree independent of d; the O(1)-vertex-conditioning ceiling gives "
        "rate theta) and the univariate fixed-matrix trace-polynomial SOS restriction (A41-18 / CS41-Chebyshev barrier). "
        "It must also pass the standard gates: soundness on alpha(C7^n), C5 calibration, and a genuinely all-n rate < theta "
        "(a finite-d ceiling is not enough)."
    ),
    does_proposal_break_closed_assumption="yes (this is the surviving shape)",
    citations=[
        cite("research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md", "L112, L124",
             "Must break: growing-degree (deg=c n) non-univariate SOS or non-SOS spectral point; three surviving shapes."),
        cite("research/08_open_exploration/2026-12-18_pan-math-synthesis/wave1/LEDGER.md", "L157-L166, L217-L226",
             "F05-C1 B_n-orbit level-3 Lasserre limit (conjecture); F08-C1 proportional-degree Lasserre profile."),
        cite("research/07_mechanism_campaigns/operation_c7_crash/phase2/proof-architect3/README.md", "L111-L119",
             "C3 theta-rank: uniform-degree Positivstellensatz; tau(n)->infinity required."),
        cite("research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D6_COUPLED_IDEMPOTENCE_AND_THETA_N_PSATZ.md", "L92-L95",
             "Proportional-degree Theta(n) ordered-field Positivstellensatz framework (conditional escape)."),
        cite(MAP_REL, "L39, L44-L46",
             "Buckets 20,25,26: certifying Phi_d<1 at d>=4 provably requires degree-3/4 moments (finite-d motivation only)."),
    ],
    key_numbers={"fixed-level-2 ceiling": "L_inf^+ >= 3.2721 > C23 (A41-4)", "theta(C7)": "3.3176672074",
                 "known all-n growing-degree bound below theta": "none"},
    expected_outcome="Genuinely open but high risk: no explicit ansatz or rate in the record; requires a new all-n theorem.",
    recommended_action="Open; any attempt must be growing-degree/non-univariate and prove an all-n rate, not just a d=3 ceiling.",
)

row(
    id="P4-10",
    family="C. polynomial / tensor-rank methods on C7^{boxtimes 3}",
    mechanism="Tensor rank / flattening rank / slice rank / partition rank / geometric rank / analytic rank / border rank of T-fitting tensors on C7^{boxtimes 3} (s>=2, all orders).",
    status="killed (all T-fitting tensor-rank and G3-closed support classes)",
    closed_buckets=["2", "6", "8", "14", "24", "30", "31", "33"],
    closed_exps=["exp79-exp89", "exp100", "exp106", "exp116", "exp125"],
    why_open_or_killed=(
        "Every clique/fitting tensor contains the diagonal-slice Haemers matrix: M_{ij}=T_{i,j,...,j} satisfies "
        "M_{ii}=1 and M_{ij}=0 on non-edges, so every flattening rank is >= minrk_F(G) (>=4 for C7; >=3.5 per copy "
        "asymptotically). Bucket 30 records the diagonal-slice/middle-cut floor at H_f^F(C7)=7/2. Theorem 9 closes all "
        "T-fitting tensors under sr, sr~, rho^theta, F_theta; Theorem 10 closes partition rank and border partition rank; "
        "gen23 Thm W2-12 closes rk_G, sr~, gr~ and all zeta^theta/F_theta on G3-closed supports; Stage 34 Thm 34-T2.2 "
        "seals slice rank for all s>=2; Stage 41 extends all-s>=2 closure of ⊠-sound partition rank and all OpenAI R1 "
        "crossing sums. Finite analytic rank (ar) fails G3 outright (gen23 W2-13). One-shot C7^3 ranks are also pinned: "
        "minrk_{F_2,F_3,F_5,F_7}(C7^{boxtimes 3}) >= 37 > theta^3 = 36.517. For reference the full chain is "
        "Theta(G) <= Q~(T) <= F_theta(T) <= rho^theta((AxBxC)T) <= R_border(T) <= R(T) (cycle24)."
    ),
    assumption_the_proposal_would_need_to_break=(
        "The closed assumption is that higher-order tensor rank (weaker than matrix rank, e.g. slice/partition/geometric/"
        "analytic rank) can drop below the 2-flattening Haemers floor because rank methods are more permissive for cap "
        "sets. Closed by the diagonal-slice embedding + peeling/Jensen + the partition-rank closure. To escape one needs "
        "a genuinely sub-partition-rank invariant (Q~ < pr~), a non-fitting (non-clique-supported) tensor, or a "
        "non-diagonal-slice construction — not another T-fitting tensor rank."
    ),
    does_proposal_break_closed_assumption="no",
    citations=[
        cite(MAP_REL, "L21, L27, L33, L43, L272",
             "Buckets 2,8,14,24,30: rank/Haemers/CVZ collapse, char-p slice rank, clique 3-tensor functor, diagonal-slice Haemers floor."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md", "L15-L19, L38-L49, L154-L155",
             "Thm 9: universal peeling-Haemers collapse for all T-fitting s-tensors."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen2/spectrum/gen2_proposal.md", "L29-L30",
             "Theorem 10: complete closure of partition rank & border partition rank."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/wild2/gen23_wild2_report.md", "L13-L21, L51-L58, L62-L70",
             "W2-12: all zeta^theta/F_theta/rk_G/sr~/gr~ >=3.5 on G3-closed supports; W2-13: analytic rank fails G3."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/cycle7_banach.md", "L20-L43",
             "Thm B7.1: flattening rank >= minrank_F(C7)=4; CVZ values."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle10/critic/critic_algebra.md", "L8-L21",
             "minrk_{F2,F3,F5,F7}(C7^{boxtimes 3}) >= 37."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle9/sift/cycle9_sift.md", "L11-L26",
             "minrk(C7^2)>=12 (>=13 over F2); C7^3 prime-field closure."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle24/algebra/verify_cycle24_algebra.py", "L1-L58",
             "Chain Theta <= Q~ <= F_theta <= rho^theta <= R_border <= R; tighter clique-cover tensor hits chi_bar."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle28/algebra/cycle28_algebra.md", "L21-L35",
             "3-tensor fitting collapses; fractional Haemers tensor rank -> (2k+1)/2."),
    ],
    key_numbers={"minrk_F(C7)": "4 (all fields)", "H_f(C7)": "3.5", "minrk_{F2,F3,F5,F7}(C7^3)": ">=37",
                 "slice/partition/geometric/support floors": ">=3.5 per copy on all T-fitting tensors",
                 "analytic rank": "fails G3 (not a spectral bound)"},
    expected_outcome="Killed for all T-fitting tensors; no higher-order rank method on C7^3 can beat theta^3.",
    recommended_action="Do not re-run T-fitting slice/partition/geometric rank; only P4-11 (sub-partition-rank/non-fitting) remains open.",
)

row(
    id="P4-11",
    family="C. polynomial / tensor-rank methods on C7^{boxtimes 3}",
    mechanism="Genuinely sub-partition-rank tensor invariants: asymptotic/border subrank Q~ of non-tight / non-fitting clique m-tensors (Q~ < pr~), W1-TENSOR-03 border-subrank defect functional.",
    status="genuinely open (residual, no concrete candidate)",
    closed_buckets=["none directly (explicit residual of Buckets 30/31)"],
    closed_exps=[],
    why_open_or_killed=(
        "Stage 41 lists 'genuinely sub-partition-rank tensor invariants (Q~ < pr~)' as one of only three mechanism "
        "shapes not excluded. W1-TENSOR-03 (F9, 2026-12-17) defines a border-subrank defect functional Phi_Q "
        "(asymptotic subrank Q~ of non-tight clique m-tensors, P3 star); its status is CONJECTURE, with one large "
        "missing lemma and no computed value below theta. Theorem 8 (gen1) only seals tight-rank even blowups "
        "C_{2m+1}[Kbar_{2t}] (all spectral points Phi, incl. Q~, >= H_f there); slack-rank tensors and non-tight "
        "coefficients remain open. Stage 30 §5.1 names the central bottleneck: a non-fitting spectral point escaping "
        "both Thm W26.1 (fitting rank) and Thm S30-3C.1 (monomial border-subrank of T_G^{(k)})."
    ),
    assumption_the_proposal_would_need_to_break=(
        "It must break the T-fitting / diagonal-slice Haemers floor: find a non-tight (or non-fitting) fitting tensor T "
        "whose asymptotic subrank Q~(T) < pr~(T) and < H_f(C7)=3.5 (so that Theta(C7) <= Q~(T) < theta), with a "
        "proof of strong-product (sub)multiplicativity and a valid finite-copy certificate. Every tight-rank or "
        "T-fitting tensor is closed by H_f; only slack-rank / non-fitting tensors or genuinely non-polystable "
        "diagonal-subrank-preserving degenerations could break it."
    ),
    does_proposal_break_closed_assumption="yes-would-have-to",
    citations=[
        cite("research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_TENSOR.md", "L255-L268, L281-L284, L322-L343, L441-L456, L457-L478",
             "W1-TENSOR-03 border-subrank defect functional Phi_Q; status CONJECTURE; assumption ledger; BS open."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md", "L88-L98, L149-L175",
             "Thm 8 (tight-rank odd-cycle rigidity) and the exact surviving escape frontier (slack rank, non-wire, intrinsic Delta(G))."),
        cite("research/05_exact_theta_stages/stage30_exact_breakthrough/STAGE30_EXACT_BREAKTHROUGH_REPORT.md", "L148-L161",
             "Exact central bottleneck: non-fitting spectral point escaping fitting rank and T_G^(k) border subrank."),
        cite("research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md", "L185-L215",
             "Thm S30-3C.1 monomial border-subrank seal for all k>=3; S30-3C.2 obstruction at order k=2."),
        cite("research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T2_SUPERMODULAR_NONPSD_SPECTRUM.md", "L226-L265",
             "CS39-T2-7 all-order subrank theorem and C5 minimal-flattening rigidity."),
        cite("research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md", "L124",
             "Surviving mechanism shape (b): genuinely sub-partition-rank tensor invariants (Q~<pr~)."),
        cite("research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md", "L83-L135, L546-L554",
             "OpenAI-379/tensor prices: no capacity bound below corridor; residual is border subrank Q~<pr~."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/cycle23_banach.md", "L21-L25",
             "Supermultiplicativity of 3-point Terwilliger implies lower-bound direction; no upper bound."),
    ],
    key_numbers={"H_f(C7)": "3.5", "Pr~ / sr~ floor on fitting tensors": ">=3.5", "computed Q~ below theta": "none",
                 "W1-TENSOR-03 status": "CONJECTURE, open"},
    expected_outcome="Genuinely open but no concrete candidate or computation; requires a new invariant + proof. Not a screening-pass; high risk.",
    recommended_action="Open; only pursue with a concrete non-fitting/slack-rank tensor and a proposed submultiplicative proof.",
)

row(
    id="P4-12",
    family="C. polynomial / tensor-rank methods on C7^{boxtimes 3}",
    mechanism="'Asymmetric subrank' / asymmetric slice-rank lifts beyond single-copy CLP on C7^{boxtimes 3} (multi-copy, non-symmetric, non-polystable degenerations).",
    status="partly killed; genuinely open only as a new non-fitting / multi-copy asymmetric object",
    closed_buckets=["8", "11", "30", "31"],
    closed_exps=["exp100 (CLP/slice rank over F7; D<=9 infeasible, D=10 first feasible -> Gamma_7(10/3)=7.0)"],
    why_open_or_killed=(
        "The exact phrase 'asymmetric subrank' has 0 hits in the archive index snapshot (query D03_asymmetric_subrank: "
        "n_chunks=0); only generic 'asymmetric'+'subrank' notes exist. The nearest standard objects are asymptotic "
        "subrank Q~ (open only in the non-fitting/slack regime, see P4-11), border subrank, and 'asymmetric multi-copy "
        "Strassen degenerations' recommended in cycle29/cycle30 as an open direction. Single-copy CLP/slice-rank lifts "
        "are explicitly on the kill list (PRIOR_STATE.md L93; COMMON_BRIEF.md L64-L65) and every T-fitting slice rank, "
        "CLP polynomial degree method and G3-closed 3-tensor support collapses to >=3.5 (Thm 9, Thm 10, W2-12; gen13 "
        "Thm G37 closes all non-convolutional bivariate multiplicity-CLP for every field and s(n)>=1; stage36 Thm S43 "
        "closes adaptive F7 CLP/slice rank; cycle25 Thm A25.1b: D>=4n exact CLP/Tao slice-rank obstruction over F7^n)."
    ),
    assumption_the_proposal_would_need_to_break=(
        "It must break the single-copy/fitting-tensor assumption: use multi-copy non-symmetric (non-polystable) "
        "diagonal-subrank-preserving degenerations or a genuinely non-fitting tensor class, and prove a valid "
        "submultiplicative invariant. A single-copy CLP or slice-rank lift is already closed; only an asymmetric "
        "multi-copy object outside the fitting/T-fitting class could be open, and no definition or numerical candidate "
        "exists in this checkout."
    ),
    does_proposal_break_closed_assumption="only in the non-fitting/multi-copy form (not defined in record)",
    citations=[
        cite(f"{CAMPAIGN_REL}/COMMON_BRIEF.md", "L58-L68, L116-L127",
             "Kill list: single-copy CLP slice rank and Bukh-Cox k=2 are explicitly forbidden to re-run."),
        cite(f"{CAMPAIGN_REL}/PRIOR_STATE.md", "L84-L98",
             "Guardrails inherited: do not re-run single-copy CLP slice rank; Bukh-Cox k=2."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/fourier/gen13_proposal.md", "L8-L11",
             "Thm G37: complete closure of arbitrary non-convolutional bivariate multiplicity-CLP over every field, every s(n)>=1."),
        cite("research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/00_HISTORY_CHECK_STAGE36.md", "L100-L109",
             "Thm S43: all adaptive I-dependent F7 CLP/slice rank and canonical degree-6d ambient slice rank dead."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/cycle25_algebra.md", "L92-L113",
             "Thm A25.1b: Alon-Furedi D>=4n and exact CLP/Tao slice-rank obstruction over F7^n."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle29/critic/cycle29_scoreboard.md", "L25-L33",
             "Open recommendation: non-polystable / asymmetric multi-copy Strassen degenerations preserving diagonal subrank."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle30/CYCLE30_PLAN.md", "L37-L40",
             "M30-A1 non-polystable border-degenerations / support zeta^theta test (target A)."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle28/sift/cycle28_sift.md", "L39-L44",
             "Strong-product-admissible 3-tensor slice-rank / CLP degree dichotomy."),
        cite(f"{CAP}/screening_search.json", "query D03_asymmetric_subrank",
             "Zero archive-index hits for the exact phrase 'asymmetric subrank'."),
    ],
    key_numbers={"archive hits for 'asymmetric subrank'": "0", "Gamma_7(10/3)": "7.000000 (3-var CLP infeasible for D<=9)",
                 "Gamma_7(2)": "6.156205 (D2=4)", "single-copy CLP": "on explicit kill list"},
    expected_outcome="Single-copy CLP/slice-rank killed. A genuinely new multi-copy/asymmetric non-fitting subrank would be open, but no definition, theorem or candidate exists; speculative.",
    recommended_action="Do not run single-copy CLP. Only pursue if a precise asymmetric subrank definition and non-fitting tensor candidate are supplied.",
)

row(
    id="P4-13",
    family="C. polynomial / tensor-rank methods on C7^{boxtimes 3}",
    mechanism="Non-polystable border-rank / border-degeneration spectral attacks on T-fitting tensors (e.g. eps->0 degenerations, W-state-type tensors).",
    status="killed / theta-tight as recorded; only a specific non-polystable diagonal-subrank-preserving variant is open",
    closed_buckets=["2", "24", "30", "31"],
    closed_exps=["exp79-exp89 (P3 3-tensor/nullcone)"],
    why_open_or_killed=(
        "The 2026-12-20 global-band-repacking-and-rank4-degeneration README records that the rank-4 tensor track "
        "was stopped by prior theorem (A29.1/F09): the W-state tensor has F=1.8899 but subrank 1, and F09 marks "
        "border-rank/Strassen/CVZ/non-polystable degeneration as killed or theta-tight; no new degeneration tensor "
        "was constructed. Cycle 30 M30-A1 tested non-polystable eps->0 border-degenerations preserving diagonal "
        "subrank and support zeta^theta; both targets stayed theta-tight (C5=5, C7=7) and no challenge to the "
        "corridor was found. Only the cycle29 critic's specific open recommendation (asymmetric multi-copy Strassen "
        "degenerations preserving diagonal subrank) remains as a speculative direction."
    ),
    assumption_the_proposal_would_need_to_break=(
        "It must break the 'all border/degeneration constructions either stay >= H_f = 3.5 on T-fitting tensors or "
        "lose valid diagonal subrank / multiplicativity' barrier. A surviving proposal needs an explicit non-polystable "
        "orbit degeneration preserving the strong-product diagonal-subrank bound and beating 3.5; tested ones did not."
    ),
    does_proposal_break_closed_assumption="no (as tested); unclear for a new non-polystable construction",
    citations=[
        cite("research/08_open_exploration/2026-12-20_global-band-repacking-and-rank4-degeneration/README.md", "L84-L98",
             "Rank-4 tensor track stopped by prior theorem A29.1/F09; border-rank/Strassen/CVZ/non-polystable degeneration killed or theta-tight."),
        cite("research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md", "L185-L205",
             "Thm S30-3C.1 exact monomial border-subrank degenerations from unit diagonal tensors for all k>=3."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle29/critic/cycle29_scoreboard.md", "L25-L33",
             "Open direction: non-polystable/asymmetric multi-copy Strassen degenerations preserving diagonal subrank."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle30/CYCLE30_PLAN.md", "L37-L40",
             "M30-A1 test of border-degenerations and support zeta^theta."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle30/critic/cycle30_scoreboard.md", "L9-L25",
             "Standalone verification ledger: border-degeneration eps->0 gives 5.0 on C5, 7.0 on C7."),
    ],
    key_numbers={"W-state F": "1.8899", "W-state subrank": "1", "degeneration calibration": "C5=5.0, C7=7.0"},
    expected_outcome="Killed / theta-tight for tested degenerations; only a new diagonal-subrank-preserving non-polystable construction is open.",
    recommended_action="Do not re-run tested border-degenerations; only a concrete new non-polystable construction could be considered.",
)

row(
    id="P4-14",
    family="D. provenance audit",
    mechanism="Provenance audit of 'exp168-exp173' (cited in COMMON_BRIEF.md and TARGETS.md as closed prior work).",
    status="provenance finding: NOT PRESENT IN THIS CHECKOUT (dangling citation; no screenable content)",
    closed_buckets=[],
    closed_exps=[],
    why_open_or_killed=(
        "exp168, exp169, exp170, exp171, exp172 and exp173 do not exist in this checkout. (1) A read-only walk of "
        "the archive index snapshot (memory/ARCHIVE_INDEX.sqlite; 7,318 files / 140,719 chunks; built 2026-12-20 17:52, "
        "predating the campaign) gives 0 LIKE hits for each of %exp168%..%exp173% and 0 for %exp134%..%exp142%; the "
        "experiment numbers present are 79..133 with max 133 (gaps 95, 105, 115, 118, 132). (2) A target scan of the "
        "current working tree excluding .git and the sqlite index finds exp168..exp173 only in this campaign's "
        "COMMON_BRIEF.md L117/L127 and TARGETS.md L55 (plus the roster description of this assignment); no experiment "
        "file, script, redirect, or report exists. (3) The prior experiment ledger explicitly covers exp79-exp133 "
        "(MASTER_OBSTRUCTION_MAP L5; bucket 28 is exp131-exp133), so it stops at exp133. (4) The previous campaign's "
        "own provenance audit (lq-p1-w23 README, read-only) already recorded that exp143/exp144 are dangling and that "
        "'prior exp ledger/index stops at exp133'. (5) scripts/archive_search.py hardcodes /home/callard/shannon and "
        "attempts writes, so it is unusable here; the same FTS5 database was queried read-only via this agent's "
        "scripts/archive_query.py and scripts/screening_search*.py (immutable=1 URI)."
    ),
    assumption_the_proposal_would_need_to_break=(
        "Not a mathematical mechanism. The only 'closed assumption' is that exp168-173 are legitimate prior work "
        "available for screening; that assumption fails in this checkout. They must not be cited as evidence that "
        "a Pod-4 mechanism is closed (or open) without supplying the actual records. The Pod-4 screen in this ledger "
        "therefore rests solely on Buckets 1-37 and the named prior theorems above."
    ),
    does_proposal_break_closed_assumption="n/a (provenance finding)",
    citations=[
        cite(f"{CAMPAIGN_REL}/COMMON_BRIEF.md", "L117, L127", "Only prompt citations of exp168-173."),
        cite(f"{CAMPAIGN_REL}/TARGETS.md", "L55", "Only other prompt citation of exp168-173."),
        cite(MAP_REL, "L5, L47", "Scope exp79-exp133; bucket 28 is exp131-exp133; prior experiment ledger stops at exp133."),
        cite("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod1_lower_records/agents/lq-p1-w23/README.md", "L23-L35",
             "Prior provenance audit: exp143/144 dangling; prior exp ledger/index stops at exp133."),
        cite(f"{CAP}/screening_search.json", "exp_scan; queries L01-L08",
             "Archive index: max exp number 133, numbers found 79..133; zero hits for exp168..173, exp134..142."),
        cite(f"{CAP}/screening_search.txt", "L1610-L1661",
             "Human-readable exp scan listing (numbers_found, max_exp=133)."),
        cite(f"{CAP}/screening_search2.txt", "L954-L960",
             "LIKE scan M01-M03 results for exp16x/exp129/exp133."),
        cite(f"{AGENT_REL}/scripts/archive_query.py", "L1-L25",
             "Read-only immutable SQLite query helper (usable replacement for archive_search.py on this macOS checkout)."),
    ],
    key_numbers={"exp numbers present in archive index": "79..133 (max 133; gaps 95,105,115,118,132)",
                 "LIKE hits exp168..exp173": "0 each", "LIKE hits exp134..exp142": "0",
                 "files/chunks indexed": "7,318 / 140,719", "prior ledger max exp": 133},
    expected_outcome="Provenance record only; exp168-173 cannot screen Pod-4 mechanisms. Any external existence is unknown/unverified here.",
    recommended_action="Record dangling citation. Cite only Buckets 1-37 and named prior theorems; no Pod-4 mechanism is marked closed on exp168-173.",
)

row(
    id="P4-15",
    family="C. polynomial / tensor-rank methods on C7^{boxtimes 3}",
    mechanism="Croot-Lev-Pach / Tao polynomial method (multiplicity-CLP, slice rank, degree filtration) on F_7^n / C7^{boxtimes 3}.",
    status="killed",
    closed_buckets=["8", "11", "30"],
    closed_exps=["exp89", "exp100"],
    why_open_or_killed=(
        "The polynomial/CLP route is closed in the record at every level examined: exp100 shows the 3-variable "
        "F7-fitted polynomial is infeasible for total degree D<=9 and first feasible at D=10, giving "
        "Gamma_7(10/3)=7.0 (and Gamma_7(2)=6.156 with D2=4); gen13 Thm G37 proves complete closure of arbitrary "
        "non-convolutional bivariate multiplicity-CLP over every field and every s(n)>=1; stage36 Thm S43 closes "
        "all adaptive I-dependent F7 CLP/slice rank and the canonical degree-6d ambient slice rank; cycle25 "
        "Thm A25.1b proves Alon-Furedi D>=4n and an exact CLP/Tao slice-rank obstruction over F7^n; the Hasse-"
        "multiplicity k=4 lift and F7 degree-filtration computations (bucket 30) also stay >= 3.5. Single-copy CLP "
        "is explicitly on the kill list."
    ),
    assumption_the_proposal_would_need_to_break=(
        "The closed assumption is that a polynomial-degree / multiplicity-CLP filtration over F7^n (or an adaptive "
        "I-dependent polynomial) can yield an asymptotic exponent below theta. Closed by the exact degree/rank "
        "obstructions (D>=4n, D=10 threshold, Gamma_7 values >=7 etc.) and the no-CLP theorem G37/S43. A new "
        "mechanism would have to be non-polynomial or outside slice-rank/CLP."
    ),
    does_proposal_break_closed_assumption="no",
    citations=[
        cite(MAP_REL, "L27, L30",
             "Bucket 8 exp89 char-p P3 slice rank; Bucket 11 exp100 CLP/Tao slice rank over F7: D<=9 infeasible, D=10 feasible, Gamma_7(10/3)=7.0, Gamma_7(2)=6.156."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/fourier/gen13_proposal.md", "L8-L11",
             "Thm G37: complete closure of arbitrary non-convolutional bivariate multiplicity-CLP over every field and every s(n)>=1."),
        cite("research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/00_HISTORY_CHECK_STAGE36.md", "L100-L109",
             "Thm S43: all adaptive I-dependent F7 CLP/slice rank and canonical degree-6d ambient slice rank dead."),
        cite("research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/cycle25_algebra.md", "L92-L113",
             "Thm A25.1b: Alon-Furedi D>=4n and exact CLP/Tao slice-rank obstruction over F7^n."),
        cite("research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/fourier/gen12_proposal.md", "L41-L45",
             "Prop G35(c): non-convolutional bivariate multiplicity-CLP scope boundary."),
        cite(f"{CAMPAIGN_REL}/PRIOR_STATE.md", "L84-L98", "Kill list: single-copy CLP slice rank prohibited to re-run."),
    ],
    key_numbers={"Gamma_7(10/3)": "7.000000", "Gamma_7(2)": "6.156205", "first feasible 3-var degree": "D=10",
                 "Alon-Furedi threshold": "D>=4n"},
    expected_outcome="Killed; no polynomial-method bound below theta on C7^n.",
    recommended_action="Do not re-run CLP/slice-rank polynomial degrees; closed by G37/S43/A25.1b.",
)

# clean: drop accidental empty helper key if present
for r in ROWS:
    r.pop("assumption_theoretical", None)

# ---------------------------------------------------------------------------
# Provenance / index metadata (filled from captured search JSONs)
# ---------------------------------------------------------------------------
search1 = json.loads((AGENT_DIR / "captured" / "screening_search.json").read_text())
search2 = json.loads((AGENT_DIR / "captured" / "screening_search2.json").read_text())

exp_scan = search1.get("exp_scan", {})
like1 = {x["label"]: x for x in search1.get("like_scans", [])}
like2 = {x["label"]: x for x in search2.get("like_scans", [])}

provenance = {
    "claim": "exp168-173 are cited in COMMON_BRIEF.md/TARGETS.md as closed prior work but are absent from this checkout.",
    "verdict": "dangling citation; not screenable; prior experiment ledger stops at exp133",
    "archive_index_snapshot": {
        "path": "memory/ARCHIVE_INDEX.sqlite",
        "chunks": search1.get("index_chunks"),
        "files": 7318,
        "built": "2026-12-20 17:52 (predates campaign)",
        "max_exp_number_in_index": exp_scan.get("max_exp"),
        "exp_numbers_found": exp_scan.get("numbers_found"),
    },
    "fts_like_hits": {
        "exp168": like1.get("L01_exp168", {}).get("n_chunks"),
        "exp169": like1.get("L02_exp169", {}).get("n_chunks"),
        "exp170": like1.get("L03_exp170", {}).get("n_chunks"),
        "exp171": like1.get("L04_exp171", {}).get("n_chunks"),
        "exp172": like1.get("L05_exp172", {}).get("n_chunks"),
        "exp173": like1.get("L06_exp173", {}).get("n_chunks"),
        "exp143": like1.get("L07_exp143_145", {}).get("n_chunks"),
        "exp134": like1.get("L08_exp134_142", {}).get("n_chunks"),
    },
    "workspace_occurrences": [
        {"path": f"{CAMPAIGN_REL}/COMMON_BRIEF.md", "lines": "L117, L127", "role": "prompt citation only"},
        {"path": f"{CAMPAIGN_REL}/TARGETS.md", "lines": "L55", "role": "prompt citation only"},
    ],
    "prior_ledger_scope": {"path": MAP_REL, "lines": "L5, L47", "covers": "exp79-exp133; bucket 28 = exp131-exp133"},
    "prior_provenance_audit": {"path": "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod1_lower_records/agents/lq-p1-w23/README.md", "lines": "L23-L35"},
    "tooling_note": "scripts/archive_search.py hardcodes /home/callard/shannon and writes a lock; unusable on this macOS checkout. Same FTS5 DB queried read-only (immutable=1 URI) via scripts/archive_query.py and scripts/screening_search*.py.",
}

# ---------------------------------------------------------------------------
# Calibration quartet / invariants (sanity anchors used for screening)
# ---------------------------------------------------------------------------
CALIBRATION = {
    "policy": "No new numerical upper-bound claim is made by this ledger. Calibration records the mandatory 3-gate filter and the exact anchors against which every Pod-4 mechanism was screened.",
    "gate_1_normalization": "phi(Kbar_m)=m and phi(G boxtimes H) <= phi(G)phi(H) (or multiplicative). All screened mechanisms checked for this; mechanisms with a non-submultiplicative relaxation (TH<->VP, Vrana E_alpha, Terwilliger vartheta_3) are rejected as bounds.",
    "gate_2_C5": "phi(C5) >= sqrt(5) = 2.2360679775. theta(C5)=sqrt5 exactly; H_f^F(C5)=5/2=2.5 > sqrt5; CVZ C5 clique-cover=3.0; E_0.5^QR(C5)=2.834576; TH<->VP(0.5) on C5=2.114743 < sqrt5 (fails G1).",
    "gate_3_complement_duality": "phi(C7)phi(C7bar) >= 7 (ComplementDuality.lean). theta(C7)*theta(C7bar)=7 exactly (3.3176672073940954*2.109916264=7). Any phi with phi(C7)<theta(C7) must have phi(C7bar) in (2.109916264..., sqrt(5)=2.236067977]; W32.3 window. No screened mechanism produces such a point.",
    "positive_control_Haemers_G27": "Haemers G27: alpha=6, Theta<=H_f^R=7, theta=theta'=9. The rank/fractional-Haemers methods screened are calibrated to give >=7 on G27 (not below), and theta-based methods cannot beat 9 there.",
    "corridor_anchors": {"Theta(C7) lower certified": 3.2588407547461085, "Theta(C7) upper theta": 3.3176672073940954,
                          "theta(C7)^2": 11.006915699, "theta(C7)^3": 36.5172832692, "theta(C7bar)": 2.109916264,
                          "theta(C7)": 3.3176672073940954, "sqrt5": 2.23606797749979,
                          "floor(theta^d) d=1..7": [3, 11, 36, 121, 401, 1333, 4424],
                          "alpha(C7)": 3, "alpha(C7^2)": 10, "alpha(C7^3)": 33},
    "screened_mechanisms_passing_all_three_gates": 0,
    "screened_mechanisms_claiming_new_theta_move": 0,
}

# ---------------------------------------------------------------------------
# Validation: every cited path (non-captured-query) must exist
# ---------------------------------------------------------------------------
missing = []
for r in ROWS:
    for c in r["citations"]:
        p = c["path"]
        if p == f"{CAP}/screening_search.json":
            continue  # query reference, validated by JSON load above
        if not (REPO / p).exists():
            missing.append((r["id"], p))
if missing:
    print("MISSING CITED PATHS:")
    for x in missing:
        print(" ", x)
    raise SystemExit(1)

# ---------------------------------------------------------------------------
# Write SCREENING_LEDGER.json
# ---------------------------------------------------------------------------
ledger = {
    "schema": "pod4-screening-ledger-v1",
    "agent": "qd-p4-w22",
    "pod": "pod4_upper_frontiers",
    "campaign": CAMPAIGN_REL,
    "assignment": "Prior-art & screening ledger for Pod 4: Buckets 1-37 screen, provenance audit of exp168-173.",
    "date_utc": "2026-12-21",
    "authority": "read-only synthesis of prior repository sources; no new numerical claims",
    "buckets_read": {"source": MAP_REL, "range": "Buckets 1-37", "total": 37, "labels": {str(k): v for k, v in BUCKETS.items()}},
    "experiment_ledger": {"max_exp_in_index": exp_scan.get("max_exp"), "prior_scope": "exp79-exp133"},
    "exp168_173_provenance": provenance,
    "calibration": CALIBRATION,
    "mechanisms": ROWS,
    "verdict_summary": {
        "killed": [r["id"] for r in ROWS if r["status"].startswith("killed") or r["status"].startswith("finite-d diagnostic only")],
        "genuinely_open_residual": ["P4-05", "P4-09", "P4-11"],
        "partly_killed_open_only_in_new_form": ["P4-12", "P4-13"],
        "provenance_finding": ["P4-14"],
        "note": "Killed = closed as stated by a prior exact theorem under the recorded hypotheses. Open = no prior theorem excludes it, but no concrete candidate/computation exists in the record.",
    },
    "limitations": [
        "FTS archive index snapshot memory/ARCHIVE_INDEX.sqlite (7,318 files / 140,719 chunks, built 2026-12-20 17:52) predates this campaign; absence of hits is not proof of absence of prior art. Queries are recall aids only.",
        "No new SDP/numerical verification was performed. Numerical prior values (e.g. Las_2^+, 2-vtx theta', VSC) are cited as recorded by prior campaigns; several are marked numerical/SCS-only or conditional in their source records.",
        "Round-1 isolation respected: no other Pod-1..5 Round-1 outputs were read; synthesis relies on prior repository sources and this campaign's brief/targets. One filesystem grep surfaced a path in pod6_audit but it was not opened or used.",
        "'Asymmetric subrank' is not an established term in this repository (0 archive hits); mapping it to asymptotic/border subrank and multi-copy Strassen degenerations is an interpretation to be confirmed by the lead.",
        "exp168-173 absence here does not prove they do not exist externally; they are simply unverifiable from this checkout. No mechanism is marked closed on their basis.",
        "scripts/archive_search.py hardcodes /home/callard/shannon and writes a lock; it was not run. The same index was queried read-only via this agent's archive_query.py / screening_search*.py.",
        "Some closed statements are conditional in their source (e.g. Stage 41 A41-4 conditional A41-1; Stage 41 all-s partition rank closure); the ledger records the status as written and does not re-audit hypotheses.",
    ],
    "evidence_files": [
        f"{AGENT_REL}/SCREENING_LEDGER.json",
        f"{AGENT_REL}/SCREENING_LEDGER.md",
        f"{AGENT_REL}/submission.json",
        f"{AGENT_REL}/README.md",
        f"{AGENT_REL}/scripts/archive_query.py",
        f"{AGENT_REL}/scripts/screening_search.py",
        f"{AGENT_REL}/scripts/screening_search2.py",
        f"{AGENT_REL}/scripts/build_ledger.py",
        f"{AGENT_REL}/captured/screening_search.json",
        f"{AGENT_REL}/captured/screening_search.txt",
        f"{AGENT_REL}/captured/screening_search2.json",
        f"{AGENT_REL}/captured/screening_search2.txt",
    ],
}

(AGENT_DIR / "SCREENING_LEDGER.json").write_text(json.dumps(ledger, indent=1) + "\n")

# ---------------------------------------------------------------------------
# SCREENING_LEDGER.md
# ---------------------------------------------------------------------------
md = []
md.append("# SCREENING_LEDGER — Pod 4 upper-bound frontiers (agent qd-p4-w22)")
md.append("")
md.append("**Scope.** Prior-art and screening ledger for every Pod-4 mechanism in `COMMON_BRIEF.md` L116-L127 / `TARGETS.md` L54-L57,")
md.append("screened against the full **Buckets 1–37** obstruction map (`MASTER_OBSTRUCTION_MAP_2026-12-20.md`) and the named prior")
md.append("theorems. Read-only synthesis; **no new numerical claims**. Round-1 isolation respected (no other pods' Round-1 outputs read).")
md.append("")
md.append("## 0. Bottom line")
md.append("")
md.append("- **Killed** (closed by exact prior theorems): fractional Haemers over every F_p and every blowup k≥3 (P4-01);")
md.append("  CVZ/Strassen quantum functionals & support functionals on C7 and C7^⊠2 for all T-fitting / G3-closed tensors (P4-02, P4-03);")
md.append("  Vrana E_α^QR / convex-corner interpolations (P4-04); Schrijver θ′(C7^⊠3) = θ(C7)^3 exactly (P4-06);")
md.append("  Lovász–Schrijver N_+ hierarchy (P4-08); all T-fitting tensor/slice/partition/geometric ranks (P4-10);")
md.append("  CLP polynomial method (P4-15); tested non-polystable border degenerations (P4-13).")
md.append("- **Finite-d diagnostic only** (cannot move Θ): fixed-level higher-order Lasserre/Schrijver SDPs on C7^⊠3 (P4-07).")
md.append("- **Genuinely open residual** (no prior theorem excludes them, but **no concrete candidate or computation exists**):")
md.append("  new non-complement-symmetric asymptotic-spectrum point in the W32.3 window (P4-05); growing-degree / proportional-degree")
md.append("  `deg = c n` non-univariate SOS (P4-09); genuinely sub-partition-rank tensor invariants `Q~ < pr~` on non-tight/non-fitting tensors (P4-11).")
md.append("- **Partly killed / open only in a new form**: 'asymmetric subrank' lifts beyond single-copy CLP (P4-12; exact phrase has 0 archive hits);")
md.append("  new non-polystable diagonal-subrank-preserving degenerations (P4-13).")
md.append("- **Provenance finding (P4-14):** `exp168`–`exp173` are **absent from this checkout**. Only the campaign brief/targets cite them.")
md.append("  The prior experiment ledger stops at **exp133**; the archive index (7,318 files / 140,719 chunks) contains exp numbers 79–133")
md.append("  and **0 hits** for exp134–142, exp168–173. They cannot screen any Pod-4 mechanism here.")
md.append("")
md.append("## 1. Provenance audit: exp168–exp173")
md.append("")
md.append("| Check | Result |")
md.append("|---|---|")
md.append("| Archive index snapshot | `memory/ARCHIVE_INDEX.sqlite`, 7,318 files / 140,719 chunks, built 2026-12-20 17:52 (predates campaign) |")
md.append("| LIKE scans `%exp168%`…`%exp173%` | **0 chunks each** |")
md.append("| LIKE scans `%exp134%`…`%exp142%` | **0 chunks** |")
md.append("| Experiment numbers found in index | 79–133, **max = 133** (gaps 95,105,115,118,132) |")
md.append("| Workspace occurrences of exp168–173 | only `COMMON_BRIEF.md` L117/L127 and `TARGETS.md` L55 (prompt citations), plus the roster entry naming this assignment |")
md.append("| Prior experiment ledger | `MASTER_OBSTRUCTION_MAP` L5 covers `exp79`–`exp133`; bucket 28 is `exp131`–`exp133` |")
md.append("| Prior campaign precedent | `lq-p1-w23` (2026-12-21 prior campaign) already recorded exp143/144 dangling and 'prior exp ledger/index stops at exp133' |")
md.append("")
md.append("**Conclusion.** exp168–173 cannot be screened as closed work. Any claim that relies on exp168–173 must supply the actual")
md.append("experiment records. No Pod-4 mechanism is marked closed on their basis; the screen below rests solely on Buckets 1–37 and")
md.append("the named prior theorems. Absence is not evidence of openness either.")
md.append("")
md.append("## 2. Mechanism screening table")
md.append("")
md.append("Status legend: **killed** = closed by a prior exact theorem under its recorded hypotheses; **finite-d only** = finite-copy")
md.append("computation that does not move the asymptotic bound; **open residual** = not excluded by any prior theorem, but no concrete")
md.append("candidate exists in the record.")
md.append("")
md.append("| ID | Mechanism | Closed Buckets / exps | Status | Verdict |")
md.append("|---|---|---|---|---|")
for r in ROWS:
    cb = ", ".join(r["closed_buckets"]) if r["closed_buckets"] else "—"
    ce = "; ".join(r["closed_exps"]) if r["closed_exps"] else "—"
    md.append(f"| {r['id']} | {r['mechanism'].replace('|','/')} | B{cb} / {ce.replace('|','/')} | {r['status'].replace('|','/')} | see §3 {r['id']} |")
md.append("")
md.append("## 3. Per-mechanism detail")
md.append("")
for r in ROWS:
    md.append(f"### {r['id']} — {r['mechanism']}")
    md.append("")
    md.append(f"- **Family:** {r['family']}")
    md.append(f"- **Status:** {r['status']}")
    md.append(f"- **Closed Buckets:** {', '.join(r['closed_buckets']) if r['closed_buckets'] else '—'}")
    md.append(f"- **Closed exps:** {'; '.join(r['closed_exps']) if r['closed_exps'] else '—'}")
    md.append(f"- **Does the proposal break the closed assumption?** {r['does_proposal_break_closed_assumption']}")
    md.append("")
    md.append(f"**Why open or killed.** {r['why_open_or_killed']}")
    md.append("")
    md.append(f"**Exact closed assumption the proposal would have to break.** {r['assumption_the_proposal_would_need_to_break']}")
    md.append("")
    if r["key_numbers"]:
        md.append("**Key numbers.** " + "; ".join(f"`{k}` = {v}" for k, v in r["key_numbers"].items()))
        md.append("")
    md.append("**Citations.**")
    for c in r["citations"]:
        md.append(f"- `{c['path']}` {c['lines']} — {c['note']}")
    md.append("")
    md.append(f"**Expected outcome.** {r['expected_outcome']}")
    md.append("")
    md.append(f"**Recommended action.** {r['recommended_action']}")
    md.append("")
md.append("## 4. Calibration anchors used for screening")
md.append("")
for k, v in CALIBRATION.items():
    md.append(f"- **{k}:** {v}")
md.append("")
md.append("## 5. What would have to be true for a genuinely new Pod-4 mechanism")
md.append("")
md.append("From the record, the only non-excluded mechanism shapes (Stage 41 §3 / Audit A) are:")
md.append("")
md.append("1. A **non-complement-symmetric asymptotic-spectrum point** Φ ∈ Δ(G) inside the W32.3 window")
md.append("   `Φ(C7) < θ(C7)`, `Φ(C7bar) ∈ (2.109916, √5]`, passing normalization and `Φ(C5)=√5` (P4-05).")
md.append("2. A **genuinely sub-partition-rank tensor invariant** `Q~(T) < pr~(T)` on a non-tight/non-fitting fitting tensor (P4-11).")
md.append("3. A **genuinely growing-degree (deg = c n) non-univariate multivariate SOS** or classical-Boolean non-submodular")
md.append("   inequality giving an all-n rate below θ (P4-09).")
md.append("")
md.append("A finite-d ceiling on C7^3 (e.g. Las_2^+ ≈ 34–35.08, sparse Las_3^+ ≤ 34.194, VSC = 36.5122, 2-vtx θ′ = 36.0774,")
md.append("3-point Terwilliger = 35.1279, all below θ³ = 36.517283) is **not** a new asymptotic mechanism; supermultiplicativity/")
md.append("fixed-level collapse shows such values cannot move Θ(C7).")
md.append("")
md.append("## 6. Limitations")
md.append("")
for x in ledger["limitations"]:
    md.append(f"- {x}")
md.append("")
(AGENT_DIR / "SCREENING_LEDGER.md").write_text("\n".join(md) + "\n")

# ---------------------------------------------------------------------------
# submission.json
# ---------------------------------------------------------------------------
closed_buckets_screened = [f"B{k:02d} {BUCKETS[k]}" for k in range(1, 38)]
submission = {
    "agent": "qd-p4-w22",
    "assignment": "Prior-art & screening ledger for Pod 4: read full Buckets 1-37 obstruction map, screen all Pod-4 mechanisms, audit exp168-173 provenance; deliver SCREENING_LEDGER.json/md, submission.json, README, runnable scripts and captured outputs.",
    "mechanism": "Screening/prior-art ledger (no new mathematical mechanism claimed). Screens: fractional Haemers over F_p & k>=3; quantum functionals/Vrana-Zuiddam; Schrijver theta' and Lasserre/Schrijver hierarchy on C7^3; tensor-rank/asymmetric subrank/slice-rank on C7^3; exp168-173 provenance.",
    "closed_buckets_screened": closed_buckets_screened,
    "assumption_broken": {
        "headline": "No new mechanism is proposed and no closed assumption is broken by this assignment; it is a screening ledger. For each proposed Pod-4 mechanism the closed assumption it would have to break is recorded in SCREENING_LEDGER.json mechanisms[].assumption_the_proposal_would_need_to_break.",
        "killed_mechanisms": {
            "P4-01 fractional Haemers F_p / k>=3": "Field/blowup independence of H_f: A21.1/A22.1 prove exact ceil(nk/2) and 7/2 over every field and k>=1.",
            "P4-02/P4-03 CVZ/Strassen quantum & support functionals (C7, C7^2)": "Universal peeling-Haemers collapse: all T-fitting/G3-closed tensor functionals >= H_f = 3.5 per copy.",
            "P4-04 Vrana E_alpha / convex corners": "E_alpha^QR >= theta; vertex-transitive interpolation collapses to geometric mean; VP endpoint non-submultiplicative.",
            "P4-06 Schrijver theta'(C7^3)": "theta'=theta at n=1,2 and theta' supermultiplicative => theta'(C7^3)=theta^3 exactly.",
            "P4-07 fixed-level Lasserre/Terwilliger on C7^3": "Fixed-level asymptotic kill (Bucket 27) and supermultiplicativity; finite-d ceiling only; A41-4 retires fixed level 2.",
            "P4-08 Lovasz-Schrijver N_+ hierarchy": "Permanent all-n closure N_+(C7^n)=theta^n; sublinear-round closure.",
            "P4-10 tensor rank/slice/partition/geometric ranks on fitting tensors": "Diagonal-slice Haemers floor >= minrk/H_f; peeling/Jensen; partition-rank closure; analytic rank fails G3.",
            "P4-15 CLP polynomial method": "Exact degree/rank obstructions (D=10 threshold, Gamma_7>=7, Alon-Furedi D>=4n) and G37/S43 closure.",
            "P4-13 tested border degenerations": "Killed/theta-tight (A29.1/F09).",
        },
        "genuinely_open_residual": {
            "P4-05 new asymptotic spectrum point": "Would need to break conic/rank/entropy closures and live in W32.3 window; no candidate.",
            "P4-09 growing-degree (deg=c n) non-univariate SOS": "Would break fixed-level O(1)-conditioning ceiling; no construction/rate.",
            "P4-11 sub-partition-rank Q~<pr~ on non-tight/non-fitting tensors": "Would break T-fitting diagonal-slice Haemers floor; no candidate (W1-TENSOR-03 is CONJECTURE).",
        },
        "provenance": "exp168-173 are absent in this checkout; only cited in brief/targets. Prior experiment ledger stops at exp133. They cannot close anything here.",
    },
    "honest_verdict": "SCREENING COMPLETE. Of the Pod-4 mechanisms, fractional Haemers at k>=3 and all standard quantum-functionals / support-functionals / fitting-tensor ranks / CLP / Schrijver theta' / fixed-level Lasserre computations are KILLED by explicit prior theorems (Buckets 2,10,11,16,20,24,25,26,27,28,30,31,36). Only three residual shapes are genuinely open (new asymptotic-spectrum point in the W32.3 window; growing-degree non-univariate SOS; sub-partition-rank non-tight tensor invariants), and none has a concrete candidate or computation in the recorded prior work. exp168-173 are a dangling citation (absent from the checkout; prior ledger ends at exp133). No new theta bound, no new number, no corridor move.",
    "key_numbers": {
        "theta(C7)": 3.3176672073940954,
        "theta(C7)^2": 11.006915699,
        "theta(C7)^3": 36.5172832692,
        "theta(C7bar)": 2.109916264,
        "Theta(C7) certified lower": 3.2588407547461085,
        "H_f^F(C7)": 3.5,
        "H_f^F(C7^2) lower": "797/72 = 11.069444 > theta^2",
        "H_f^F(C7^3) cycle22 lower": "797/24 = 33.208333",
        "theta'(C7^3)": "= theta(C7)^3 = 36.5172832692 (exact by supermultiplicativity)",
        "Las_2^+(C7^3) sandwich": "[33.90314580, 35.08033846]",
        "Las_2^+(C7^3) earlier": "[33.9687, 34.0290]",
        "sparse Las_3^+(C7^3) upper": "34.194152 (K=167, full K=15,444 unsolved)",
        "3pt Terwilliger vartheta_3(C7^3)": 35.127881,
        "S3-coupled 3pt Lasserre-2 C7^3": 35.128204,
        "VSC(C7^2)": 10.936722073,
        "VSC(C7^3)": 36.5122192204,
        "2-vtx conditioned theta'(C7^3)": 36.077423848,
        "2-vtx conditioned theta(C7^3)": 36.282338013,
        "CVZ F_theta(C7 clique-cover)": 4.0,
        "CVZ F_theta(C7 symmetric)": ">=7.0",
        "CVZ F_theta(C7 DFT-zeroed)": ">=5.03376",
        "E_0.5^QR(C7)": 4.331798,
        "TH<->Haemers(0.5) C7": 3.407614,
        "TH<->VP(0.5) C7": "3.154838 (non-submultiplicative)",
        "minrk_F(C7)": 4,
        "minrk_{F2,F3,F5,F7}(C7^3)": 37,
        "Gamma_7(10/3)": 7.0,
        "Gamma_7(2)": 6.156205,
        "L_inf^+(C7) A41-4 floor": 3.2721,
        "archive index chunks": 140719,
        "archive index files": 7318,
        "max experiment number in index": 133,
        "exp168-173 hits": 0,
        "screened mechanisms passing all three gates": 0,
    },
    "calibration": CALIBRATION,
    "evidence_files": ledger["evidence_files"],
    "limitations": ledger["limitations"],
    "ledger_json": f"{AGENT_REL}/SCREENING_LEDGER.json",
    "ledger_md": f"{AGENT_REL}/SCREENING_LEDGER.md",
    "status": "complete",
    "new_numerical_claims": False,
    "new_theta_bound": False,
}
(AGENT_DIR / "submission.json").write_text(json.dumps(submission, indent=1) + "\n")

# ---------------------------------------------------------------------------
# README.md
# ---------------------------------------------------------------------------
readme = f"""# qd-p4-w22 — Pod-4 prior-art & screening ledger

**Worker:** `qd-p4-w22` (Pod 4 upper frontiers, round 1, isolated)
**Assignment:** prior-art & screening ledger for Pod 4. Read the full Buckets 1–37 obstruction map,
screen every Pod-4 mechanism against it, and provenance-audit `exp168`–`exp173`.
**Status:** complete. Read-only synthesis; **no new numerical claims, no new theta bound, no corridor move**.

## Deliverables in this directory

| File | Contents |
|---|---|
| `SCREENING_LEDGER.json` | machine-readable ledger: 15 mechanism rows (`mechanisms[]`), closed Buckets, closed exps, citations, key numbers, expected outcome, calibration, provenance, limitations |
| `SCREENING_LEDGER.md` | prose + table version of the same ledger |
| `submission.json` | required worker submission: agent, assignment, mechanism, `closed_buckets_screened[]`, `assumption_broken`, honest verdict, `key_numbers`, `calibration`, `evidence_files`, `limitations` |
| `README.md` | this file |
| `scripts/archive_query.py` | read-only (`immutable=1` URI) FTS/LIKE query helper over `memory/ARCHIVE_INDEX.sqlite`; usable replacement for `scripts/archive_search.py`, which hardcodes `/home/callard/shannon` and writes a lock |
| `scripts/screening_search.py` | 87 labeled FTS queries + 15 LIKE scans + experiment-number scan (writes `captured/screening_search.json/.txt`) |
| `scripts/screening_search2.py` | 60 further targeted FTS queries + 10 LIKE scans for C7^3 Lasserre/Schrijver, subrank/slice-rank, exp129/130/133 and theta′ (writes `captured/screening_search2.json/.txt`) |
| `scripts/build_ledger.py` | rebuilds `SCREENING_LEDGER.json/md`, `submission.json`, `README.md`; validates every cited path exists |
| `captured/screening_search.json/.txt` | first search batch raw results (incl. `exp_scan`: numbers found 79–133, max 133) |
| `captured/screening_search2.json/.txt` | second search batch raw results |

## Reproduce

```bash
cd <repo root>/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w22
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/archive_query.py '"fractional Haemers"' --limit 5 --json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/screening_search.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/screening_search2.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_ledger.py
```

`archive_search.py` was **not** used: it hardcodes `/home/callard/shannon` and attempts a lock write.
The existing archive index was queried directly in read-only `immutable=1` mode instead. No git, no installs,
no protected-path writes; the only writes are in this agent directory.

## Verdict (one screen)

**Killed by explicit prior theorems (Buckets 1–37):**

- **P4-01 Fractional Haemers over F_p, p∈{{2,3,5,7,11}}, blowup k≥3** — Buckets 2/16/28. Thm A21.1:
  `minrk_F(C_{{2m+1}}[Kbar_k]) = ceil((2m+1)k/2)` for all fields and all k≥1, so `H_f^F(C7)=7/2` over every field.
  Thm A22.1: `H_f^F(C7^2) ≥ 797/72 = 11.069444 > θ² = 11.006916`; lifts to `≥ 797/24 = 33.208333` on C7³.
  One-shot ranks: `minrk_F(C7²) ≥ 12` (`≥13` over F2); `minrk_{{F2,F3,F5,F7}}(C7³) ≥ 37`.
- **P4-02/P4-03 CVZ / Strassen quantum functionals & support functionals on C7 and C7^⊠2** — Buckets 2/3/8/14/24/30/31.
  Thm 9 (gen1): for every T-fitting s-tensor (all s,b,r,F): `H_f ≤ sr~/b ≤ ρ^θ/b` and `F_θ ≥ H_f = 3.5`.
  Thm W2-12(c) (gen23): on all G3-closed supports, `ζ^θ ≥ F_θ ≥ rk_G ≥ sr~ ≥ gr~ ≥ 3.5` for every θ.
  Cycle 7 numerics: clique-cover CVZ(C7)=4.0, symmetric ≥7.0, DFT-zeroed ≥5.03376. Family 379 fitting
  tensors closed (Thm 11/R-F379/W5.1).
- **P4-04 Vrana E_α^QR / convex-corner interpolations** — Thm B23.2: `E_α^QR(G) ≥ θ(G)` for all α;
  vertex-transitive corners collapse to the geometric mean; TH↔Haemers(0.5)=3.4076 > θ;
  TH↔VP(0.5)=3.1548 < θ but fails G1/G3 (non-submultiplicative). Buckets 24/36.
- **P4-06 Schrijver θ′ on C7^⊠3** — Buckets 10/24/27. `θ′ = θ` on C7 and C7²; θ′ is supermultiplicative
  (`θ′(G⊠H) ≥ θ′(G)θ′(H)`, gen7 Thm S22); with θ′ ≤ θ (Lovász multiplicative) this gives
  `θ′(C7^⊠3) = θ(C7)^3 = 36.5172832692` **exactly**. A D7 wr S3 SDP can only reproduce it.
  Finite-d 2-vertex-conditioned θ′ = 36.077424 (not full θ′); Schrijver union-SDP subset values 33.92–35.78
  cannot lift (7^{{Θ(n²)}} covering entropy).
- **P4-07 Fixed-level higher-order Lasserre/Terwilliger on C7^⊠3 (D7 wr S3, 343 v)** — Bucket 27 + Stage 41.
  Asymptotic fixed-level kill `lim_d ϑ_k^{{1/d}} = θ` (ratios 0.9043→1.0000). Finite-d values: Las₂⁺(C7³) ∈
  [33.90314580, 35.08033846] (earlier [33.9687,34.0290]); sparse Las₃⁺ ≤ 34.194152 (K=167; full K=15,444 unsolved);
  S₃-coupled 3-pt Lasserre-2 = 35.128204; Terwilliger ϑ₃(C7³) = 35.127881; VSC(C7³) = 36.512219 (SCS only).
  All below θ³ = 36.517283 but finite-d only. `Las_2^+` supermultiplicative; A41-4: `L_∞^+ ≥ 3.2721 > C23`.
  Fixed-level-2 Lasserre quantitatively retired; only growing-degree `deg = c n` survives.
- **P4-08 Lovász–Schrijver N_+ hierarchy** — Thm S37(e) permanent all-n closure `N_+(C7^⊠n)=θ^n`;
  Thm S48 sublinear-round closure.
- **P4-10 T-fitting tensor ranks (slice/partition/geometric/analytic/flattening)** — Buckets 2/8/14/30/31.
  Diagonal slice embeds a Haemers matrix in every flattening → rank ≥ minrk_F(C7)=4 per copy and ≥ H_f
  asymptotically; Thm 9/10, W2-12, Stage 34 T2.2, Stage 41 all-s closure; analytic rank fails G3.
- **P4-15 CLP / polynomial method** — exp100 (`D≤9` infeasible, `D=10` feasible, Γ₇(10/3)=7.0; Γ₇(2)=6.156),
  gen13 Thm G37, stage36 Thm S43, cycle25 Thm A25.1b (`D≥4n`).
- **P4-13 tested non-polystable border degenerations** — A29.1/F09: killed/theta-tight; C5=5, C7=7 calibrations.
- **P4-12 'asymmetric subrank' / single-copy CLP lifts** — single-copy CLP slice rank is on the explicit kill list;
  the exact phrase 'asymmetric subrank' has **0 archive hits**. Open only as a not-yet-defined multi-copy
  non-fitting object.

**Genuinely open residual (no prior theorem excludes them; NO concrete candidate/computation in record):**

1. **P4-05** a new non-complement-symmetric asymptotic-spectrum point Φ ∈ Δ(G) in the W32.3 window
   (`Φ(C7)<θ`, `Φ(C7bar)∈(2.109916,√5]`, `Φ(C5)=√5`); Stage 41 lists this as one of only three surviving shapes.
2. **P4-09** a genuinely growing-degree (`deg = c n`) non-univariate multivariate SOS / Boolean non-submodular
   inequality with a proved all-n rate below θ (Stage 41 §3: must break fixed-level assumption).
3. **P4-11** genuinely sub-partition-rank tensor invariants `Q~ < pr~` on non-tight/non-fitting fitting tensors
   (W1-TENSOR-03 border-subrank defect functional is CONJECTURE; Stage 41 surviving shape (b); Stage 30 §5.1).

**P4-14 exp168–exp173 provenance: ABSENT from this checkout.** They occur only in `COMMON_BRIEF.md` L117/L127 and
`TARGETS.md` L55. The archive index snapshot (7,318 files / 140,719 chunks; 2026-12-20 17:52) has **0** chunks
matching `%exp168%`…`%exp173%` and `%exp134%`…`%exp142%`; experiment numbers present are **79–133 (max 133)**.
`MASTER_OBSTRUCTION_MAP` L5/L47 covers `exp79–exp133`; bucket 28 is `exp131–exp133`. The prior campaign's
`lq-p1-w23` already found exp143/144 dangling with the same exp133 cutoff. No Pod-4 mechanism is closed on the
basis of exp168–173; they cannot be screened from this checkout.

## Notes / limitations

- Archive index snapshot predates this campaign; absence of hits is not proof of absence of prior art.
- All numerical values are cited from prior records; none was re-solved here. Several are marked numerical/SCS-only
  or conditional in their source (e.g. A41-4 conditional on A41-1; VSC(C7³) SCS only; Stage 41 all-s partition rank).
- Round-1 isolation respected: no other Pod-1..5 Round-1 outputs read.
- `build_ledger.py` validates that every cited file exists relative to the repo root and fails if not.
"""
(AGENT_DIR / "README.md").write_text(readme)

print("WROTE:")
for name in ["SCREENING_LEDGER.json", "SCREENING_LEDGER.md", "submission.json", "README.md"]:
    p = AGENT_DIR / name
    print(f"  {p.relative_to(REPO)} ({p.stat().st_size} bytes)")
print("mechanisms:", len(ROWS), "all cited paths exist")
