#!/usr/bin/env python3
"""Generate roster_round1.json for all 144 agents (6 pods x 24 agents)."""
from __future__ import annotations

import json
from pathlib import Path

CAMPAIGN = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
OUT = Path("/Users/casey.allard/.gemini/antigravity/brain/d53551d7-dc75-4edb-81dc-e591205128cf/scratch/roster_round1.json")

agents: list[dict] = []


def add(
    agent_id: str,
    pod: str,
    role_type: str,
    wave: int,
    title: str,
    assignment: str,
    subteam: str = "",
    dir_rel: str | None = None,
    model: str | None = None,
    species: str = "",
) -> None:
    if dir_rel is None:
        if subteam:
            dir_rel = f"{CAMPAIGN}/runs/round1/{pod}/subteams/{subteam}/{agent_id}"
        else:
            dir_rel = f"{CAMPAIGN}/runs/round1/{pod}/{agent_id}"
    if model is None:
        model = "pro" if role_type == "lead" else "inherit"
    agents.append(
        {
            "agent_id": agent_id,
            "pod": pod,
            "subteam": subteam,
            "role_type": role_type,
            "model": model,
            "wave": wave,
            "dir": dir_rel,
            "title": title,
            "species": species,
            "assignment": assignment,
        }
    )


# ---------------------------------------------------------------------------
# POD 1: Cross-Domain Transplant Engine (6 subteams x [3 workers + 1 lead] = 24)
# ---------------------------------------------------------------------------
p1_specs = [
    (
        "additive_combinatorics",
        "p1_ac",
        [
            (
                "Kelley-Meka spectral-positivity sifting on Z_7^d",
                "Extract the Kelley-Meka (2023) / Bloom-Sisask spectral-positivity and sifting density-increment proof operation and adapt it to independent sets in C_7^{\\boxtimes d} = Cay(Z_7^d, {-1,0,1}^d \\ {0}). Explicitly break Bucket 12 (U^2 Cauchy-Schwarz) and Bucket 17 (single-kernel Holder / codim-1 Bohr). Write a runnable script.py computing the exact density-increment / spectral-positivity bound on d=4,5,6,7 using the staged record codes (108, 367, 1109, 3670, 3686) and checking calibration on C_5^{\\boxtimes d}. Package as a Species 1 candidate if it beats (3/7)^d at d=5,6,7.",
            ),
            (
                "Behrend spherical-shell and higher Gowers U^3/U^4 bounds",
                "Extract Behrend-type spherical-shell / quadratic-Bohr global obstructions across all d coordinates (NOT O(1)-vertex conditioning) and test higher-order Gowers U^3/U^4 and quadratic-phase energy on C_7^{\\boxtimes d} for d=4,5,6,7 (staged records 108, 367, 1109, 3670, 3686) vs C_5^{\\boxtimes d} (incl. nonlinear keyed-flat C_5^4). Break Bucket 12 (low-order U^2) and Bucket 18 (linear Bohr only). Write script.py + output.json; test whether the obstruction decays slower than (3/7)^d.",
            ),
            (
                "Multi-scale L^p Schoen-Shkredov energy-clique coupling",
                "Transplant Schoen-Shkredov higher-order additive energy E_k(A) (k>=3) and multi-scale L^p convolution-smoothing inequalities onto Z_7^d coupled with the 2^d-clique packing condition y = 1_{0,1}^d * x <= 1. Break Bucket 9 (single-kernel Parseval) and Bucket 12 (U^2). Test explicitly on d=4,5,6,7 staged records and random-MIS / C_5 controls in script.py, checking scaling against (3/7)^d.",
            ),
        ],
        "Synthesize additive_combinatorics subteam outputs (p1_ac_w1..w3), check Buckets 1-28 duplication, run checks/verify_candidate.py on any viable Species 1/2 candidate, and record killed assumptions with exact numbers.",
    ),
    (
        "algebraic_geometry",
        "p1_ag",
        [
            (
                "VP != VNP flat-vs-contracting spectral-point dichotomy",
                "PRIORITY TARGET: Check via web search (search_web) and repo files whether a primary verifiable text exists for the claimed Nov 2026 VP != VNP flat-vs-contracting spectral-point dichotomy. STRICT HONESTY: if no primary source can be verified, state so explicitly and do NOT fabricate citations or theorem statements; work instead from verifiable Strassen (1988) / Vrana (2019) / Wigderson-Zuiddam asymptotic-spectrum theory. Formulate and computationally test (in script.py) a flat-vs-contracting spectral-point dichotomy on Delta(G, <=) comparing C_7 vs Cbar_7, C_5, K_2, P_6, C_9, Pet, explicitly checking Buckets 2, 16, 24.",
            ),
            (
                "Stepanov-Alon Combinatorial Nullstellensatz / Hilbert function",
                "Transplant Stepanov's auxiliary-polynomial method and Alon's Combinatorial Nullstellensatz / Hilbert-function dimension bounds (global in d, exploiting multiplicities rather than naive total-degree slice rank) to C_7^{\\boxtimes d}. Explicitly break Bucket 11 (Croot-Lev-Pach degree-10 slice rank on F_7^d) and Bucket 8 (char-p P_3 slice rank). Write a runnable script.py computing exact polynomial/Hilbert-function dimensions and testing C_5, C_7, Cbar_7 and powers d=1..5 (and asymptotic rate).",
            ),
            (
                "Valuation / Newton-polytope / monomial-degeneration functors",
                "Test algebraic-geometry valuation, Newton-polytope, and non-tropical monomial-degeneration / initial-ideal functors on {K_2, P_6, C_5, C_7, Cbar_7} and strong products C_5^2, C_7^2, C_7 x Cbar_7. Explicitly break Bucket 28 (signed tropical hyperfield rk_TS(I_4) <= 3) and Bucket 24 (scalar 0-1 3-tensor functors). Implement script.py verifying Kbar_2, Kbar_3, Kbar_4 validity and checking all 3 Species 2 gates.",
            ),
        ],
        "Synthesize algebraic_geometry subteam outputs (p1_ag_w1..w3), rigorously audit any VP!=VNP source-verification claim, run checks/verify_candidate.py on any viable candidate, and record exact kills vs survivals.",
    ),
    (
        "operator_spaces",
        "p1_os",
        [
            (
                "Haagerup tensor norm & row/column operator spaces",
                "Transplant Effros-Ruan / Pisier Haagerup tensor norm ||.||_h and asymmetric row/column operator spaces (R, C, R+C, R cap C) to orthogonal/fitting representations of {K_2, P_6, C_5, C_7, Cbar_7} and strong products C_5^2, C_7^2, C_7 x Cbar_7. Explicitly break Bucket 3 (Hilbert PSD / l_2) and Bucket 4 (Banach l_p / Ando). Implement runnable script.py testing Gate 1 (Kbar_m, submultiplicativity), Gate 2 (C_5 >= sqrt(5)), Gate 3 (C_7 < 3.317667, Cbar_7 > 2.109916). Package as candidate if promising.",
            ),
            (
                "Completely-bounded (cb) Schur-multiplier norms",
                "Test completely-bounded Schur-multiplier norms (which satisfy exact multiplicativity ||A \\otimes B||_{cb} = ||A||_{cb} ||B||_{cb}, breaking Bucket 4's Hadamard failure and Bucket 15's l_p->l_q failure) over non-Hermitian fitting matrices A_{ii}=1, A_{ij}=0 on non-edges, including weighted/asymmetric variants. Write runnable script.py (using cvxpy + CLARABEL) evaluating Kbar_2..4, C_5, C_7, Cbar_7, C_5^2, C_7^2, C_7 x Cbar_7, and checking all 3 gates + G_27 control.",
            ),
            (
                "Non-commutative L_p / Pisier OH_p interpolation",
                "Test Pisier's operator Hilbert space OH_p / non-commutative L_p (Haagerup / Kosaki) interpolation and asymmetric Schatten-p/q bimodule factorizations designed to break E-vs-Ebar symmetry while keeping strong-product closure. Explicitly break Bucket 3 (self-dual l_2), Bucket 13 (Schatten-p pinching), and Bucket 23 (quasi-norm Schatten-p on fitting matrices). Write script.py evaluating the full Species 2 graph tuple and checking Gate 1-3.",
            ),
        ],
        "Synthesize operator_spaces subteam outputs (p1_os_w1..w3), cross-check any SDP numerics with CLARABEL vs SCS, run checks/verify_candidate.py on any viable Species 2 candidate, and document exact obstructions.",
    ),
    (
        "statistical_mechanics",
        "p1_sm",
        [
            (
                "Hard-core polymer cluster expansion (Kotecky-Preiss / FP)",
                "Apply the hard-core lattice gas / Dobrushin-Kotecky-Preiss / Fernandez-Procacci cluster expansion to the independence polynomial Z(C_7^{\\boxtimes d}, \\lambda) and its high-fugacity / zero-free regions. Explicitly break Bucket 28 (univariate Lee-Yang real-rootedness giving only lower bounds) by deriving global upper bounds on max independent set size from convergent cluster expansions or multivariate polymer weights. Write script.py computing exact convergence criteria and bounds for d=1..7 vs C_5^{\\boxtimes d}.",
            ),
            (
                "Pirogov-Sinai contour / Peierls global defect-energy",
                "Extract Pirogov-Sinai contour / Peierls argument globally across all d coordinates on Z_7^d (comparing dense near-optimal packings to ground-state 3-coset Bohr structures vs disordered flat configurations). Explicitly break Bucket 19 (2^d-cube hole counting decaying as (2*theta/7)^d) and Bucket 27 (O(1) conditioning). Write script.py measuring contour/defect energy on staged records d=4..7 (108, 367, 1109, 3670, 3686) vs C_5^4 controls and checking against (3/7)^d.",
            ),
            (
                "Global Bethe / loop-series / Kikuchi polymer entropy",
                "Transplant Chertkov-Chernyak loop series, Bethe-Kikuchi free-energy upper bounds, and Minc/Bregman/Shearer-type permanent/partition-function upper bounds across all d coordinates of C_7^{\\boxtimes d} (avoiding Bucket 7's 4-var Shannon/ZY LP and Bucket 1's nonnegative packing). Write script.py computing Bethe/Kikuchi/loop bounds on C_5, C_7, Cbar_7, C_5^2, C_7^2 and scaling to d=4..7.",
            ),
        ],
        "Synthesize statistical_mechanics subteam outputs (p1_sm_w1..w3), audit against Buckets 1, 7, 19, 27, 28, run checks/verify_candidate.py on any viable candidate, and state exact kills/survivals.",
    ),
    (
        "quantum_information",
        "p1_qi",
        [
            (
                "Non-signaling vs classical zero-error separation norms",
                "Analyze the exact gap between classical zero-error capacity, entanglement-assisted alpha*(G), and non-signaling capacity alpha_NS(G) = frac-packing / Witsenhausen / Cubitt-Leung-Matthews-Winter. Identify a concrete classical-only (Bell/no-entanglement/separable-or-PPT-breaking) constraint that stays submultiplicative under strong product and strictly separates C_7 from vartheta(C_7) without collapsing to Bucket 2 (entanglement-assisted O_p) or Bucket 28 (Pentagon UPB). Implement runnable script.py testing all 3 Species 2 gates.",
            ),
            (
                "Sandwiched/Petz/geometric Renyi over asymmetric non-PSD cones",
                "Transplant quantum sandwiched Renyi divergence D_alpha, Petz divergence, and Belavkin-Staszewski / geometric Renyi divergence from positive semidefinite matrices to asymmetric / non-self-dual cones (e.g. doubly-nonnegative, copositive-dual, or non-commutative Banach-cone states) on {K_2, P_6, C_5, C_7, Cbar_7}. Explicitly break Bucket 3 (Renyi-alpha >= vartheta) and Bucket 10 (self-dual cone collapse). Write script.py evaluating C_5, C_7, Cbar_7, C_5^2, C_7^2, C_7 x Cbar_7 and testing Gate 1-3.",
            ),
            (
                "Multi-copy Werner-Holevo / catalytic resource monotones",
                "Test catalytic and multi-copy resource monotones (log-negativity variants, Rains bound analogues, theta-body-free coherence/magic robustness monotones like stabilizer-free robustness or generalized robustness over asymmetric bases) for strong-product submultiplicativity and E-vs-Ebar symmetry breaking. Explicitly break Bucket 28 (catalytic Haemers >= 3.5) and Bucket 3 (Hilbert norm). Write script.py checking Gate 1-3 on all 9 Species 2 graph keys.",
            ),
        ],
        "Synthesize quantum_information subteam outputs (p1_qi_w1..w3), check Buckets 2, 3, 10, 28 duplication, run checks/verify_candidate.py on any viable candidate, and document exact obstructions.",
    ),
    (
        "spectral_limits",
        "p1_sl",
        [
            (
                "Flat vs contracting dichotomy on Vrana Delta(G, <=)",
                "Directly model Vrana's asymptotic spectrum Delta(G, <=) on the finite poset {K_2, P_6, C_5, C_7, Cbar_7, C_9, Pet}: compute the exact tangent cone, boundary faces, and directional derivatives of known spectral points (vartheta, frac-clique-cover, Haemers, Renyi/Lovasz) moving from P_6 to uniform u = 1/7 on C_7 vs Cbar_7. Formalize what 'flat vs contracting' means for a hypothetical point phi(C_7) < vartheta(C_7) (linking cleanly to map Section 4's +0.145207/+0.077186 curvature split) and test concrete non-Hilbert interpolation curves in script.py.",
            ),
            (
                "Continuous torus (R/3.5Z)^d rearrangement & nonlinear BL",
                "Use the exact identity Theta(C_7) = lim M_max((R/3.5Z)^d)^{1/d}. Transplant Riesz rearrangement, nonlinear Brascamp-Lieb / Barthe-Cordero-Erausquin, or Brunn-Minkowski / Prekopa-Leindler global-in-d inequalities to independent-set packings in (R/3.5Z)^d (breaking Bucket 1 linear Brascamp-Lieb and Bucket 9 pure Fourier Parseval). Test scaling numerically in script.py on d=1..7 including staged discrete records lifted to (R/3.5Z)^d and C_5 continuous (R/2.5Z)^d calibration.",
            ),
            (
                "Nonlinear p-Laplacian / graphon-entropy Lovasz-Szegedy limits",
                "Transplant Lovasz-Szegedy graphon-limit functionals, graphon entropy / large deviations, and nonlinear graph p-Laplacian (p != 2) spectral radii to C_7^{\\boxtimes d} and complement-dual pairs. Explicitly break Bucket 3 (linear 2-Laplacian / PSD) and Bucket 4 (linear l_p projections). Write runnable script.py computing p-Laplacian Rayleigh quotients / graphon functionals on Kbar_2..4, C_5, C_7, Cbar_7, C_5^2, C_7^2, C_7 x Cbar_7 and testing Gate 1-3.",
            ),
        ],
        "Synthesize spectral_limits subteam outputs (p1_sl_w1..w3), cross-check exact curvature numbers against MASTER_OBSTRUCTION_MAP §4, run checks/verify_candidate.py on any viable candidate, and summarize survivals/kills.",
    ),
]

for subteam, prefix, workers, lead_task in p1_specs:
    for idx, (title, task) in enumerate(workers, start=1):
        add(
            f"{prefix}_w{idx}",
            "pod1_transplant",
            "worker",
            1,
            title,
            task,
            subteam=subteam,
            species="species1_or_2",
        )
    add(
        f"{prefix}_lead",
        "pod1_transplant",
        "lead",
        2,
        f"Pod 1 {subteam} subteam lead synthesis",
        lead_task,
        subteam=subteam,
    )

# ---------------------------------------------------------------------------
# POD 2: Bare-Axiom Vrana Dual Corner Search (23 workers + 1 lead = 24)
# ---------------------------------------------------------------------------
p2_workers = [
    ("p2_w01", 1, "CB Schur-product dual corner (non-symmetric)", "Search completely-bounded Schur-multiplier dual corners C_cb(G) over non-Hermitian fitting matrices A with supp(A) subset diag U E(G), minimizing ||A||_{cb} subject to C(G) tensor C(H) subset C(G boxtimes H) and C(G) subset STAB(G)^o. Break Bucket 3 & 4. Test all 9 Species 2 keys via script.py + verify_candidate.py."),
    ("p2_w02", 1, "Haagerup tensor-norm dual corner", "Formulate a bare-axiom convex anti-blocking corner C(G) from the Haagerup tensor norm ||M||_h = inf{||A|| ||B|| : M = A B} with asymmetric row/column weights and check Kronecker closure on {K2, P6, C5, C7, Cbar7, C9, Pet}. Explicitly test Gate 1-3 in script.py and run verify_candidate.py."),
    ("p2_w03", 1, "Paulsen operator-system completely-positive corner", "Construct a Paulsen off-diagonal 2x2 matrix-system dual corner (S_G with asymmetric completely-positive maps instead of orthogonal reps) and test whether breaking Hermitian symmetry lets C_7 bulge past 0.301417 while keeping C(G) tensor C(H) subset C(G boxtimes H). Break Bucket 3. Run script.py + verify_candidate.py."),
    ("p2_w04", 1, "M_k-amplified Schur-product gauge corner (k=2,3)", "Test k-amplified matrix-valued (k=2,3) completely-bounded Schur-multiplier dual corners where edge weights are k x k non-commuting matrices (not scalars) satisfying block-diagonal identity on non-edges. Break Bucket 14/24 (scalar functors) and Bucket 16 (submodular rank). Run script.py + verify_candidate.py."),
    ("p2_w05", 1, "Signed MPS tensor-network contraction corner", "Construct an asymmetric 1D Matrix Product State (MPS) tensor-network corner over {K2, P6, C5, C7, Cbar7, C9, Pet} with signed edge entries designed to cancel the diagonal across 2-step and 3-step contractions (explicitly breaking Bucket 14 and Bucket 24). Test validity on Kbar_2..4, submultiplicativity on C_5^2, C_7^2, C_7 x Cbar_7, and Gates 2-3 via script.py + verify_candidate.py."),
    ("p2_w06", 1, "Tree-tensor-network dual corner with signed weights", "Search over tree-tensor-network (TTN) factorizations of the independence/clique indicator with signed complex/real edge weights, checking Kronecker closure C(G) tensor C(H) subset C(G boxtimes H) and E-vs-Ebar asymmetry. Break Bucket 14 & 24. Run script.py + verify_candidate.py."),
    ("p2_w07", 1, "Cyclic 4-tensor trace-contraction corner", "Test 4-index cyclic tensor-contraction corners (trace of 4-step closed walks weighted by asymmetric edge matrices, non-scalar) ensuring cancellation of diagonal (i,i,i,i) terms that killed T_G^{(3)}(c) in Bucket 14. Test all 9 Species 2 keys + Gate 1-3 in script.py + verify_candidate.py."),
    ("p2_w08", 1, "Multi-stage asymmetric matrix-tensor contraction", "Programmatically search over 2-stage composition rules (first lift G to matrix algebra M_r(R), apply non-linear positive-preserving map Phi, then evaluate asymmetric dual norm) preserving strong-product submultiplicativity. Break Bucket 3, 14, 24. Run script.py + verify_candidate.py."),
    ("p2_w09", 2, "Ordered degree-3 max-over-factorizations gauge corner", "Break Bucket 6's slot-misalignment dichotomy by replacing symmetrized degree-3 SOS with an ORDERED (non-S_3-symmetrized) max-over-factorizations gauge functional on triples of vertices, preserving tensor closure via ordered Kronecker product. Run script.py + verify_candidate.py on all 9 Species 2 keys."),
    ("p2_w10", 2, "Non-symmetric degree-4 factorized gauge corner", "Test a non-symmetric degree-4 tensor-factorization corner (bipartite/ordered (1,2) vs (3,4) slot pairing, avoiding S_4 diagonal cancellation that killed K_{4,SOS} in Bucket 6). Check Kbar_2..4, C_5^2, C_7^2, C_7 x Cbar_7, and Gates 2-3 via script.py + verify_candidate.py."),
    ("p2_w11", 2, "Weighted homogeneous polynomial stability corner", "Explore asymmetric homogeneous degree-k (k=3,4) polynomials p_G(x) = sum_{cliques} c_K x^K with signed non-edge/edge coefficients and min-over-positive-simplex or Mahler/capacity-style functionals (Gurvits capacity analogue). Carefully check C_5, C_7, Cbar_7, C_5^2, C_7^2, C_7 x Cbar_7 against Gates 1-3 via script.py + verify_candidate.py."),
    ("p2_w12", 2, "Hyperbolic / non-symmetric matrix-pencil corner", "Construct a non-Hermitian matrix-pencil / determinant-capacity corner using asymmetric edge pencils P_G(x) = I + sum_i x_i E_i where E_i are non-commuting matrices (generalizing Lovasz to non-commuting pencils while avoiding PSD symmetrization). Break Bucket 3 & 6. Run script.py + verify_candidate.py."),
    ("p2_w13", 2, "Non-self-dual homogeneous cone dual corner", "Explicitly break Bucket 24's Koecher-Vinberg symmetric-cone barrier by implementing a concrete non-self-dual homogeneous cone (e.g., Vinberg's 5-dimensional non-self-dual cone V_5 or dual-sliced power cone) for handle representations of {K2, P6, C5, C7, Cbar7}. Check whether C(G) tensor C(H) subset C(G boxtimes H) holds and run Gates 1-3 via script.py + verify_candidate.py."),
    ("p2_w14", 2, "Jordan-free associative algebra handle corner", "Test orthogonal/fitting handles living in a non-commutative, non-Jordan associative matrix algebra with an asymmetric trace-like linear functional (breaking Bucket 3 & 10 self-duality and Bucket 16 submodular rank). Evaluate all 9 Species 2 keys via script.py + verify_candidate.py."),
    ("p2_w15", 2, "Triple-system / non-associative octonionic-style corner", "Test small non-associative / triple-system / Lie-triple fitting rules (e.g. Jordan-triple or 3-bracket vanishing on non-edges) for Kronecker/tensor closure and E-vs-Ebar symmetry breaking on {K2, P6, C5, C7, Cbar7}. Explicitly break Bucket 14 & 24. Run script.py + verify_candidate.py."),
    ("p2_w16", 2, "Power-cone / exponential-cone dual handle corner", "Build a convex-conic handle bound using the asymmetric 3D exponential cone or power cone K_alpha (alpha != 1/2) to break l_2 self-duality (Bucket 3 & 10) and test exact validity on Kbar_2..4, C_5^2, C_7^2, C_7 x Cbar_7. Run script.py + verify_candidate.py."),
    ("p2_w17", 3, "Finite-poset bare-axiom LP/SDP solver (K2,P6,C5,C7,Cbar7,C9,Pet)", "Encode ALL exact co-homomorphisms among {K2, P6, C5, C7, Cbar7, C9, Pet} and the 5 Vrana axioms (validity, Kronecker closure on pairs, contravariance, C_7 bulge, Cbar_7 shrink) as a direct feasibility/extremal problem. Solve with CLARABEL/scipy to map the exact extreme feasible corners and verify whether any non-theta point exists on the finite poset. Output exact coordinates + witness/obstruction in script.py + output.json."),
    ("p2_w18", 3, "Pyramid-cap cross-graph pinch explorer (exp104-105b)", "Start from map §5 Target (b)'s exact pyramid cap reduction on C_7 (r_0 1_7 with r_0 in (0.301417, 0.306858]) and systematically enumerate cross-graph pinches with C_9, Cbar_9, Pet, Cbar_Pet, and C_7 x Cbar_7 diagonal orbits to identify the tightest minimal dual-corner constraints on C(Cbar_7) and C(C_7 x Cbar_7). Write script.py + exact rational/float receipts."),
    ("p2_w19", 3, "Bare-axiom F_C(G, P) P_lambda curvature search", "Work from map §4 and §5's exact P_lambda curve anchor (moving from P_6 to uniform u=1/7: theta adds +0.145207 on C_7 and +0.077186 on Cbar_7). Programmatically search over parametric concave entropy-like anti-blocking corner families obeying all 5 axioms on the minimal poset to see which structural axiom first kills every asymmetric candidate. Run verify_candidate.py on best candidate."),
    ("p2_w20", 3, "Grothendieck / gamma_2-variant factorization corner", "Test gamma_2 factorization norm (||M||_{gamma_2} = inf{r(A) c(B) : M = A B}, closely tied to Grothendieck inequality and exact multiplicativity) and asymmetric (p,q)-gamma_2 variants on fitting matrices of {K2, P6, C5, C7, Cbar7} and strong products. Break Bucket 3 & 4. Check all 9 Species 2 keys via script.py + verify_candidate.py."),
    ("p2_w21", 3, "p-summing (pi_p) Banach-operator dual corner", "Test absolutely p-summing norm pi_p(T) (p != 2; satisfies tensor submultiplicativity constraints differently from l_p->l_q) on fitting operators of {K2, P6, C5, C7, Cbar7}. Explicitly break Bucket 4 & 15. Run script.py checking Kbar_2..4, C_5^2, C_7^2, C_7 x Cbar_7, and Gates 2-3 via verify_candidate.py."),
    ("p2_w22", 3, "L_p-factorization / projective-injective tensor corner", "Test Banach tensor norms (d_2, g_2, epsilon, pi interpolated variants with non-symmetric weights) on zero-on-non-edge fitting operators, testing explicitly whether the diagonal-vs-edge asymmetry separates C_7 from Cbar_7 while passing Gate 1 submultiplicativity. Run script.py + verify_candidate.py."),
    ("p2_w23", 3, "Asymmetric Renyi min-entropy Banach-corner search", "Construct a convex anti-blocking corner C(G) parameterized by an asymmetric Renyi min-entropy / tilted exponential-norm ball (distinct from Bucket 3 Renyi-alpha >= vartheta and Bucket 7 classical channel entropy) and test all 5 Vrana axioms + Gates 1-3 across all 9 Species 2 keys via script.py + verify_candidate.py."),
]

for aid, wave, title, task in p2_workers:
    add(aid, "pod2_vrana", "worker", wave, title, task, species="species2")

add(
    "p2_lead",
    "pod2_vrana",
    "lead",
    4,
    "Pod 2 Vrana dual-corner lead synthesis",
    "Audit all 23 Pod 2 worker directories (p2_w01..p2_w23), confirm every viable Species 2 candidate ran checks/verify_candidate.py (recording exact pass/fail JSON results), identify the strongest partial results and any genuinely new impossibility obstructions for Buckets 29+, and write runs/round1/pod2_vrana/POD2_SUMMARY.md and submission.json.",
)

# ---------------------------------------------------------------------------
# POD 3: Global-in-d Optimal-Face Dichotomy (23 workers + 1 lead = 24)
# ---------------------------------------------------------------------------
p3_workers = [
    ("p3_w01", 1, "Chang / Bogolyubov-Ruzsa full-rank B_>=1 energy", "Combine exp111's verified Bohr-bias drop (full-rank r=d heavy b=1 modes) with a global Chang / Bogolyubov-Ruzsa energy bound across all d coordinates of Z_7^d. Break Bucket 17 & 18. Evaluate explicitly on d=4,5,6,7 staged records (108, 367, 1109, 3670, 3686) vs C_5 controls; check if certified margin beats (3/7)^d at d=5,6,7."),
    ("p3_w02", 1, "Global reverse-hypercontractivity on Z_7^d with y<=1", "Apply global-in-d reverse-hypercontractivity / Borell-type L^p (p<1) lower bounds on indicator correlations across all 7^d coordinates coupled with y = 1_{0,1}^d * x <= 1. Explicitly break Bucket 9 (forward Parseval) and Bucket 17 (single-kernel L^{2q} Holder). Test scaling at d=4,5,6,7 and C_5 controls vs (3/7)^d."),
    ("p3_w03", 1, "Global additive-energy + sum(y_v^2) clique coupling", "Derive and test a global coupling between additive energy E_add(x) (or higher-order E_k(x)) and the clique-packing quadratic Psi_d(x) = sum y_v^2 / (2 rho)^d on P_d(rho). Break Bucket 12 (pure U^2 without clique coupling) and Bucket 21 (pure g-Parseval dropping x>=0). Evaluate on d=4,5,6,7 staged records and P_d(vartheta-eps) vs (3/7)^d."),
    ("p3_w04", 1, "Multi-scale b=1,2,3 Parseval-migration obstruction", "Address exp111's key observation that b=1 Parseval share drops 63.4% -> 24.2% (d=4..7) as mass migrates into b=2,3. Construct a global multi-shell (b=1,2,3,...,d) spectral-migration invariant coupled with cross-shell convolution constraints on all 7^d coordinates. Test explicitly on d=4,5,6,7 staged records and C_5 controls vs (3/7)^d."),
    ("p3_w05", 1, "Global d-coordinate Shearer / Loomis-Whitney / Bregman", "Build a global-in-d conditional-entropy chain (Shearer / Loomis-Whitney / Bregman across ALL d coordinates simultaneously, NOT O(1) conditioning) coupled with Bohr-bias structure on P_d(vartheta-eps). Break Bucket 7 (4-var LP) and Bucket 27 (O(1) conditioning). Evaluate on d=4,5,6,7 staged records and C_5 controls vs (3/7)^d."),
    ("p3_w06", 1, "Coupled x>=0 + y<=1 Fourier inequality past d=5", "Directly attack the d=5 w(chi) > 2^d sign-flip from exp121 (map §5 Target a): derive a Fourier-physical hybrid inequality that keeps x >= 0 and y = 1_{0,1}^d * x <= 1 coupled simultaneously across all 7^d coordinates. Break Bucket 21 (which dropped x>=0) and Bucket 25 (degree-2 RLT-2). Test explicitly on d=4,5,6,7 vs (3/7)^d."),
    ("p3_w07", 1, "Entropy defect Delta_d on u_1 face F_d = Delta cap ker(A_d)", "Analyze the exact u_1 optimal face F_d = Delta cap ker(A_d) (dim 7^d - 5^d + 1) and entropy defect Delta_d = (H(p) - d log vartheta)/d at d=4,5,6,7 (extending WORKING_STATE's n=1..4 results). Test analytic/dual lower bounds on Delta_d that don't dilute as (3/7)^d and calibrate against C_5 (Delta = 0)."),
    ("p3_w08", 1, "Nonlinear Renyi-alpha (alpha != 2) separation on P_d", "Test Renyi-alpha entropy / ||x||_alpha^alpha / ||y||_alpha^alpha (alpha in {0.5, 1.5, 3, 4, inf}) jointly with Bohr bias on P_d(vartheta-eps) for d=4,5,6,7. Explicitly break Bucket 20 (l_inf max x_0 saturating at d=3) and Bucket 21 (pure L^2 Parseval). Check C_5 calibration (nonlinear keyed-flat C_5^4) and compare scaling against (3/7)^d."),
    ("p3_w09", 2, "Global 2^d-clique-packing vs Fourier uncertainty", "Transplant Donoho-Stark / Tao / Meshulam uncertainty principles on Z_7^d directly to pairs (x, y = 1_{0,1}^d * x) satisfying supp(x) independent and 0 <= y <= 1 across all 7^d coordinates. Break Bucket 19 (hole counting) and Bucket 17 (single-mode Bohr). Test scaling at d=4,5,6,7 vs (3/7)^d."),
    ("p3_w10", 2, "Global Wasserstein / Talagrand distance to Booleanity", "Define and lower-bound a global optimal-transport (W_1 / W_2 / Hamming) or Talagrand convex-distance defect between P_d(vartheta-eps) and {0,1}^{7^d} independent sets, using simultaneous constraints across all d coordinates. Break Bucket 20 (degree-2 RLT-2). Test explicitly at d=4,5,6,7 vs (3/7)^d and C_5^4."),
    ("p3_w11", 2, "Coupled bispectrum S_3 + (x>=0, y<=1) phase obstruction", "Explicitly break Bucket 22 (naive S_3 efficiency collapsing because S_{3,abs} has 10x surplus on d=7 M=3686) by coupling signed bispectrum phase cancellation with physical positivity x >= 0 and clique bound y <= 1 globally on d=4,5,6,7. Test on staged records and random/C_5 controls vs (3/7)^d."),
    ("p3_w12", 2, "Global Gowers U^3/U^4 of x and y on d=4..7", "Compute and bound the coupled Gowers U^3 and U^4 norms of both x and the clique-cover density y = 1_{0,1}^d * x on staged records d=4,5,6,7 (108, 367, 1109, 3670, 3686) and synthetic flat-spectrum / P_d points. Break Bucket 12 (U^2/U^3 on x alone). Check scaling against (3/7)^d."),
    ("p3_w13", 2, "Degree-O(d) global polynomial-method duals on P_d(rho)", "Test global-in-d polynomial duals of degree proportional to d (NOT fixed degree 2 or 3!) — e.g. symmetric Krawtchouk/Hahn/Krein-product polynomials on the Hamming/Lee association scheme of Z_7^d — against P_d(vartheta-eps). Break Bucket 25 (deg-2) and Bucket 27 (fixed-level k). Compute exact dual bounds at d=4,5,6,7."),
    ("p3_w14", 2, "Global Poincare / Cheeger / log-Sobolev spectral defect", "Derive global-in-d Poincare, Cheeger isoperimetric, and modified log-Sobolev inequalities on the product graph C_7^{\\boxtimes d} restricted to an independent set I and its neighborhood 1_{0,1}^d * 1_I. Break Bucket 27 (O(1) local conditioning). Test scaling at d=4,5,6,7 on staged records and C_5 controls vs (3/7)^d."),
    ("p3_w15", 2, "Global B_0-leakage + signed convolution-square dual", "Explicitly break Bucket 22 (zero-phase B_0 leakage decaying as (5/7)^d) by analyzing the FULL signed convolution square (x * x vs y * y) and exploiting the observed 3.0-4.9x phase suppression on d=4..7 records to test a global-in-d dual bound separating (vartheta-eps)^d from flat spectra."),
    ("p3_w16", 2, "4D-7D exact FFT shell profiles & Bohr rank (records)", "Load ALL five staged record codes (d=4: 108, d=5: 367, d=6: 1109, d=7: 3670, d=7: 3686) via numpy 4D..7D FFT (CPU-only, exact zero-conflict verify first!). Compute exact b=0..d Parseval shares, max|xhat|, heavy-mode F_7-rank, and coset concentration. Save structured JSON profile for Pod 3 synthesis (no cross-pod reads)."),
    ("p3_w17", 3, "Exact y = 1_{0,1}^d * x & hole autocorrelation (d=4..7)", "Compute exact clique-cover vector y = 1_{0,1}^d * x and hole set U = {y=0} across all five staged record codes (d=4: 108, d=5: 367, d=6: 1109, d=7: 3670, 3686) using fast numpy FFT/convolution. Measure exact Phi_d, Psi_d, E_edge, y-histogram, hole density |U|/7^d, and spatial/Fourier autocorrelation of U."),
    ("p3_w18", 3, "Exact E_add, U^3, B_0-suppression scaling (d=4..7)", "Compute exact additive energy E_add/|I|^3, Gowers U^3 ratio, B_0-leakage ratio vs (5/7)^d, and chiral/phase asymmetry across all five staged record codes (108, 367, 1109, 3670, 3686) with exact zero-conflict verification. Compare against size-matched random-MIS null if cheap."),
    ("p3_w19", 3, "Exact C_5^{\\boxtimes d} (d=2,4,6) calibration controls", "Compute the EXACT calibration suite for Pod 3's global-in-d invariants on C_5^{\\boxtimes 2} (5), C_5^{\\boxtimes 4} (25 standard AND nonlinear keyed-flat c5_nonlinear_keyed_flat_4d from calibration_suite.py), and C_5^{\\boxtimes 6} (125). Verify that no proposed Species 1 obstruction falsely kills C_5."),
    ("p3_w20", 3, "Global projected-gradient / FW on P_d(vartheta-eps) d=4..7", "Run CPU-only projected-gradient / Frank-Wolfe / coordinate-ascent optimization on P_d(vartheta) and P_d(3.30) at d=4,5 (and structured symmetric subspace at d=6,7) to bound Phi_d, Psi_d, E_edge, and Bohr-coupled objectives from below (extending commit 380d7f28). Report exact feasibility residuals (no single-solver traps)."),
    ("p3_w21", 3, "Species 1 candidate packager #1 (Bohr + flat-spectrum)", "Package the strongest Bohr-bias + flat-spectrum global-in-d metric from mathematical first principles (using ONLY real exact computations, NO fabricated margins) into a Species 1 candidate directory with manifest.json, evaluate.py, output.json, and run checks/verify_candidate.py. Clearly label whether it passes or fails the (3/7)^d gate at d=5,6,7."),
    ("p3_w22", 3, "Species 1 candidate packager #2 (Booleanity / Psi_d)", "Package the strongest global-in-d optimal-face Booleanity metric (Phi_d / Psi_d / E_edge or coupled Fourier-physical hybrid past d=5) into a Species 1 candidate directory with manifest.json, evaluate.py, output.json, and run checks/verify_candidate.py. Verify C_5 soundness and explicitly test whether margins are certified upper bounds vs empirical record values."),
    ("p3_w23", 3, "Species 1 candidate packager #3 (Entropy / multi-scale)", "Package the strongest global-in-d entropy / multi-scale spectral-migration metric into a Species 1 candidate directory with manifest.json, evaluate.py, output.json, and run checks/verify_candidate.py. Distinguish rigorously between empirical record separation and certified all-7^d-coordinate obstruction."),
]

for aid, wave, title, task in p3_workers:
    add(aid, "pod3_globald", "worker", wave, title, task, species="species1")

add(
    "p3_lead",
    "pod3_globald",
    "lead",
    4,
    "Pod 3 global-in-d dichotomy lead synthesis",
    "Audit all 23 Pod 3 worker outputs (p3_w01..p3_w23). Strictly verify whether ANY Species 1 margin beating (3/7)^d at d=5,6,7 is a CERTIFIED all-7^d-coordinate bound (vs empirical measurement on record codes or O(1) conditioning). Confirm every candidate ran checks/verify_candidate.py, check C_5 calibration, and write runs/round1/pod3_globald/POD3_SUMMARY.md and submission.json.",
)

# ---------------------------------------------------------------------------
# POD 4: High-d Extremal Witness & Counterexample Lab (23 workers + 1 lead = 24)
# ---------------------------------------------------------------------------
p4_workers = [
    ("p4_w01", 1, "Flat-spectrum independent set synthesis d=4", "Construct large independent sets in C_7^{\\boxtimes 4} (target M >= 90..100+) specifically optimized to MINIMIZE max_{chi!=0}|xhat(chi)|, L^4 norm, and Bohr bias while maximizing |I|. Exact zero-conflict verification required. Compare directly against staged d=4 M=108."),
    ("p4_w02", 1, "Flat-spectrum independent set synthesis d=5", "Construct large independent sets in C_7^{\\boxtimes 5} (target M >= 260..340+) minimizing max_{chi!=0}|xhat(chi)| and b=1 Parseval share (testing whether flat-spectrum codes exist near (vartheta-eps)^5). Exact zero-conflict verification + 5D FFT profile required."),
    ("p4_w03", 1, "Anti-Bohr / low-E_add code synthesis d=4,5", "Construct independent sets in C_7^{\\boxtimes 4} and C_7^{\\boxtimes 5} minimizing additive energy E_add/|I|^3 and Gowers U^3 ratio (directly trying to break additive-energy obstructions). Save exact vertices, verify zero conflicts, and report E_add, U^3, max|xhat| vs staged records."),
    ("p4_w04", 1, "Flat-spectrum / low-rank-Bohr probe d=6", "Construct non-Bohr or reduced-rank (F_7-rank < 6 if possible!) large independent sets in C_7^{\\boxtimes 6} (benchmark vs M=1109, 108*10=1080, 33*33=1089). Use fast numpy/C-style CPU search (delete any compiled binaries before finishing) with exact zero-conflict verification."),
    ("p4_w05", 1, "Flat-spectrum / low-rank-Bohr probe d=7", "Construct low-Bohr-bias / twisted non-function-graph independent sets in C_7^{\\boxtimes 7} (benchmark vs M=3670, 3686, 33*108=3564). Use CPU-only search, save verified vertex list and exact 7D FFT profile."),
    ("p4_w06", 1, "d=6 record push >1109 via LNS/tabu from M=1109", "Starting from staged witness_wa_d6_func_1109.txt (verify M=1109, 0 conflicts first), run CPU-only large-neighborhood search (2-out/3-in, 3-out/4-in, slice release, swap-chains) trying to beat M=1109. Record best verified witness, move statistics, and structural blockers."),
    ("p4_w07", 1, "d=6 non-function-graph / chiral coset perturbation", "Test non-function-graph and chiral-coset perturbations of d=6 M=1109 (breaking the pure function-graph constraint) using CPU-only SA/tabu. Save best verified independent set + exact chirality and FFT metrics."),
    ("p4_w08", 1, "d=7 record push >3686 via local release/LNS", "Starting from staged witness_wa_c2_d7_from3686.txt (verify M=3686, 0 conflicts first), run CPU-only neighborhood release (fiber release, 1-out/2-in, 2-out/3-in, simulated annealing) targeting M >= 3687. Report best verified witness and exact local rigidity metrics."),
    ("p4_w09", 2, "d=7 perturbation from M=3670 pure function graph", "Starting from staged witness_wa_c2_d7_func_from3670.txt (verify M=3670, 0 conflicts first), explore non-function-graph lifts, layer swaps, and affine twists targeting >3686. Report exact zero-conflict verification and structural comparison vs 3686."),
    ("p4_w10", 2, "d=6,7 algebraic/cyclic/multi-coset generator sweep", "Sweep non-standard multi-coset / quadratic-shift / piecewise-linear generators on Z_7^6 and Z_7^7 (avoiding exhausted 1-coset Toeplitz checks) to find structurally distinct high-|I| independent sets breaking homogeneity assumptions."),
    ("p4_w11", 2, "d=8 keyed/twisted product lift (108 x 108 & 33 x 367)", "Construct and verify d=8 independent sets in C_7^{\\boxtimes 8} by applying nonlinear keying/twisting to 108 x 108 (11664) and 33 x 367 (12111), plus cross-slicing, benchmarking against Pow8Lower=12119. Exact zero-conflict verification required (fast bit/hash check)."),
    ("p4_w12", 2, "d=8 lift from 10 x 1109 and 3 x 3686 with fiber backfill", "Start from C_7^2(10) x C_7^6(1109) = 11090 and C_7(3) x C_7^7(3686) = 11058, run greedy/LNS backfill on uncovered Z_7^8 vertices (fast numpy/bitmask CPU search) to measure exact slack and try beating 12119. Verify zero conflicts."),
    ("p4_w13", 2, "d=8 |H|=49 / |H|=7 coset-quotient exploration", "Construct valid full-support d=8 quotient lattices (|H|=49 and |H|=7) using greedy + multi-start SA on quotient graphs, checking exact lift size M = |H| * |cosets| and verifying zero conflicts in Z_7^8. Compare against archived M=10633."),
    ("p4_w14", 2, "d=8 non-product nonlinear Bohr-shell construction", "Directly construct a non-product d=8 independent set from a Bohr-slice / hyperplane-layered greedy+tabu builder on Z_7^8, benchmarking against 12119 and measuring exact Fourier/chirality profile."),
    ("p4_w15", 2, "d=8 cross-product augmentation & exact conflict auditor", "Explore gluing heterogeneous factor products (d=1+7, 2+6, 3+5, 4+4) with nonlinear coordinate permutations and verify all d=8 witnesses generated in Pod 4? No — stay isolated to own constructions and run exact zero-conflict verification on own d=8 candidates."),
    ("p4_w16", 2, "Counterexample builder: extreme b=1 vs b>=2 Parseval", "Build independent sets in C_7^{\\boxtimes 4} and C_7^{\\boxtimes 5} maximizing b>=2 Parseval share (pushing b=1 share as close to 0 as possible!) AND conversely maximizing b=1 share, to test the extreme boundary of Parseval-migration conjectures. Verify zero conflicts + exact FFT."),
    ("p4_w17", 3, "Counterexample builder: extreme B_0-leakage & S_3", "Build independent sets in C_7^{\\boxtimes 4} and C_7^{\\boxtimes 5} maximizing/minimizing B_0-leakage mass and S_3 phase efficiency (trying to break Bucket 22 repairs and signed bispectrum conjectures). Exact zero-conflict verification + exact FFT/bispectrum."),
    ("p4_w18", 3, "Counterexample builder: asymmetric / chiral / aperiodic", "Build maximally non-periodic, zero-linear-symmetry, maximally chiral (or achiral!) large independent sets in C_7^{\\boxtimes 4..6} (breaking symmetry/periodicity assumptions). Exact zero-conflict verification + automorphism/chirality probe."),
    ("p4_w19", 3, "Continuous (R/3.5Z)^d & C_5^d nonlinear controls", "Construct continuous torus (R/3.5Z)^d (d=4,5) packing counterexamples (perturbing discrete witnesses off the integer grid to measure continuous slack) AND verify C_5^4 (25) nonlinear keyed-flat + C_5^6 (125) nonlinear controls as calibration fixtures."),
    ("p4_w20", 3, "Exact zero-conflict & invariant profiler for staged records", "Run an independent, zero-shared-code exact verifier on all five staged records (108, 367, 1109, 3670, 3686) computing: size, conflicts, |I|^{1/d}, hole fraction |U|/7^d, max/mean/std of y=1_{0,1}^d*1_I, linear subspace stabilizer size, and coordinate degree distribution."),
    ("p4_w21", 3, "Random-MIS null baseline generator (d=3,4,5)", "Generate size-matched / maximal independent set random-MIS + local-search null baselines on C_7^{\\boxtimes 3}, C_7^{\\boxtimes 4}, C_7^{\\boxtimes 5} (at least 50 trials each for d=3,4; 10 for d=5) measuring mean/std/max of |I|, max|xhat|, E_add, U^3, b=1 share, and B_0 leakage (G0 null control from calibration compass)."),
    ("p4_w22", 3, "High-d packing density & rigidity diagnostics (d=4..7)", "Measure local rigidity (1-out/k-in augmenting moves, frozen core fraction, minimal covering set of blocking edges) across staged records d=4..7 (108, 367, 1109, 3670, 3686) to quantify whether high-d extremal codes are isolated/rigid or lie on wide plateaus."),
    ("p4_w23", 3, "Counterexample test harness (property-P checker)", "Build a standalone, fast Python harness that takes ANY witness JSON/TXT and evaluates a comprehensive battery of structural properties (max|xhat|, b-shell Parseval, Bohr rank, E_add, U^3, B_0-leakage, Phi_d/Psi_d/E_edge, chirality, hole density, linearity) so Pod 4/Pod 6 can test any future property-P claim in seconds."),
]

for aid, wave, title, task in p4_workers:
    add(aid, "pod4_witness", "worker", wave, title, task, species="counterexample")

add(
    "p4_lead",
    "pod4_witness",
    "lead",
    4,
    "Pod 4 extremal witness lab lead synthesis",
    "Independently verify every claimed witness from p4_w01..p4_w23 for EXACT zero conflicts and exact size (re-running verification directly, never trusting prose!). Compile runs/round1/pod4_witness/witness_catalog.json (including best d=4..8 sizes, best flat-spectrum/anti-Bohr witnesses, and extreme property-breakers) plus POD4_SUMMARY.md and submission.json.",
)

# ---------------------------------------------------------------------------
# POD 5: Pure Lean 4.32.2 Formalizer & Lemma Library (23 workers + 1 lead = 24)
# Note: NO .lake/Mathlib locally! Pure Lean 4.32.2 core/Init only.
# ---------------------------------------------------------------------------
p5_w1 = [
    (
        "p5_w01",
        "Standalone Lean 4.32.2 Base.lean staging module",
        "Create runs/round1/pod5_lean/staging/Base.lean in PURE Lean 4.32.2 (zero Mathlib imports, compiles cleanly via `lean Base.lean` in seconds, zero sorry). Mirror the core structures of ShannonC7/Defs.lean (read-only reference): `SimpleGraph`, `strongProd`, `cycleGraph`, `complement`, `IsIndepSet`, `IsClique`, `strongPower`, `Kbar`, basic symmetry/irreflexivity lemmas, and decidable finite-graph helpers (`Bool`/bitmask or `Fin n` checkers). Save compile log + `#print axioms` output. Verify `lean` exit code 0.",
    ),
    (
        "p5_w02",
        "Inventory of reusable ShannonC7/ definitions & theorems",
        "Read-only audit of ShannonC7/ (`Defs.lean`, `ComplementDuality.lean`, `Lovasz.lean`, `LovaszC7.lean`, `Haemers.lean`, `AsymptoticSpectrumProbe.lean`, `ConicSubmultCollapse.lean`, `ConvexCornerAndQuad113Reduction.lean`, `Main.lean`). Produce a machine-readable JSON inventory (`shannonc7_inventory.json`) and `README.md` mapping every reusable definition, exact theorem signature, and dependency so future Mathlib-backed formalizations plug in cleanly. Also write a small runnable verification `script.py` checking zero modified files in `ShannonC7/`.",
    ),
]
for aid, title, task in p5_w1:
    add(aid, "pod5_lean", "worker", 1, title, task, species="lean4")

p5_w2 = [
    ("p5_w03", "Vrana axiom 1: Validity implies alpha(G) <= phi(G)", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/VranaValidity.lean` (no Mathlib, zero sorry, compile with `lean` and log `#print axioms`): formalize discrete/rational anti-blocking corner validity (sum_{v in I} b_v <= 1 for all independent sets I), uniform radius c > 0 => c * |I| <= 1 => |I| <= 1/c, and instantiate exact rational proof checks on Kbar_m."),
    ("p5_w04", "Vrana axiom 2: Kronecker closure implies submultiplicativity", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/VranaKronecker.lean` (zero sorry, compile with `lean` + `#print axioms`): prove that for rational/Nat-scaled anti-blocking corners satisfying b_G in C(G), b_H in C(H) => (b_G otimes b_H) in C(G boxtimes H), the resulting uniform-radius functional is submultiplicative: phi(G boxtimes H) <= phi(G) * phi(H), and deduce the power bound alpha(G^{boxtimes n}) <= phi(G)^n."),
    ("p5_w05", "Vrana axiom 3: Co-homomorphism contravariance monotonicity", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/VranaCohom.lean` (zero sorry, compile with `lean` + `#print axioms`): define graph co-homomorphism f : V(G) -> V(H) preserving non-adjacency (or mapping independent sets to independent sets / adjacency preservation), prove contravariance b o f in C(G) preserves validity, and prove explicit co-homomorphisms C_5 -> C_7 and Cbar_7 -> C_5 or P_6 -> C_7 with `decide`."),
    ("p5_w06", "Complement duality & W32.3 window (rational/Nat exact)", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/ComplementDualityW32.lean` (zero sorry, compile with `lean` + `#print axioms`): formalize exact integer/rational complement duality for any vertex-transitive-like/self-complementary pair (using exact product >= n theorem over Nat/Int: if phi(G) * phi(Gbar) >= n and phi(G) < UB then phi(Gbar) > n/UB), verify exact C_7 W32.3 rational bracket (3317667207394096 * 2109916264174741 < 7 * 10^30 etc.) and C_5 control."),
    ("p5_w07", "Pyramid cap reduction on C_7 (map §5 Target b)", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/PyramidCapC7.lean` (zero sorry, compile with `lean` + `#print axioms`): formalize the exact algebraic pyramid-cap lemma on C_7: every non-negative weight vector decomposed as w = a * 1_7 + sum b_i (e_i + e_{i+1}) satisfies weighted independence bound alpha(C_7, w) <= 3*a + sum b_i (and linear subadditivity for any valid functional with phi(C_7) >= alpha)."),
    ("p5_w08", "Exact Z[rho] cubic-ring arithmetic (rho = 2 cos(pi/7))", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/ZrhoRing.lean` (zero sorry, compile with `lean` + `#print axioms`): implement the exact commutative ring Z[rho] / (rho^3 - rho^2 - 2*rho + 1) as a triple of `Int` with proven ring axioms (add/mul comm, assoc, distrib, unit) and verify the exact identities from Bucket 13: e_Lov = 2 + rho - rho^2, vartheta(Cbar_7) = 5 + 2*rho - 2*rho^2, and verify vartheta(C_7) * vartheta(Cbar_7) = 7 in Q[rho] via exact polynomial clearing."),
    ("p5_w09", "Species 1 P_d(rho) and Psi_d = Phi_d + E_edge identity", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/OptimalFacePsi.lean` (zero sorry, compile with `lean` + `#print axioms`): formalize finite-support rational/Int scaled vectors x >= 0 on Z_7^d, clique-sum y = 1_{0,1}^d * x, prove the exact decomposition sum y_v^2 = sum_{v} x_v^2 * ... (or exact Psi_d = Phi_d + E_edge identity), and prove E_edge >= 0 with E_edge = 0 <-> supp(x) is an independent set."),
]
for aid, title, task in p5_w2:
    add(aid, "pod5_lean", "worker", 2, title, task, species="lean4")

p5_w3 = [
    ("p5_w10", "Uniform Phi_d(vartheta-eps) < 1 implies Theta <= vartheta-eps", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/UniformPhiImpliesTheta.lean` (zero sorry, compile with `lean` + `#print axioms`): prove in exact Nat/Int arithmetic (scaled ratios, clearing denominators) that if an independent set I in G^{boxtimes d} of size M satisfies the optimal-face constraints with normalized Booleanity Phi_d = 1, then any certified upper bound Phi_d(rho) < 1 forces M < rho^d (for every d), giving the exact reduction from Species 1 to Theta(C_7) <= rho."),
    ("p5_w11", "Bucket 27 exact (3/7)^d local-conditioning decay theorem", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/LocalConditioningDecay.lean` (zero sorry, compile with `lean` + `#print axioms`): prove in exact Nat/Int arithmetic that in C_7^{\\boxtimes d}, the closed neighborhood |N[0]| = 3^d out of 7^d vertices, so deleting k-1 closed neighborhoods leaves >= 7^d - (k-1)*3^d vertices, and formalize the exact inequality (1 - (k-1)*(3/7)^d) fraction remaining (cleared denominators) showing why any fixed-level k bound converges to 1 as d -> infty."),
    ("p5_w12", "Z_7^d discrete Parseval & B_0-avoidance identity", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/DiscreteParsevalZ7.lean` (zero sorry, compile with `lean` + `#print axioms`): formalize the exact integer-orthogonal/character orthogonality lemma on Z_7 (sum_{x in Z_7} w^{kx} = 0 for k != 0 mod 7, modeled over Z[zeta_7] or finite cyclotomic ring Z[z]/(z^6+...+1)), and prove B_0 = 0 on the dual torus translates to exact marginal/coset balance conditions."),
    ("p5_w13", "exp119 x3 mod 7 dual-subspace isomorphism", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/DualSubspaceMul3.lean` (zero sorry, compile with `lean` + `#print axioms`): prove via exact decidable `Fin 7` arithmetic that multiplication by 3 mod 7 bijectively maps the B_0-avoiding forbidden set {0, 1, 6} <-> {0, 3, 4} (edges of Cbar_7!), lifting coordinatewise to an isomorphism between B_0-avoiding dual subspaces in Z_7^d and independent sets of Cbar_7^{\\boxtimes d}."),
    ("p5_w14", "Exact C_5^1, C_5^2, C_5^4 (nonlinear) & C_7^1, C_7^2 finite checks", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/CalibrationCodes.lean` (zero sorry, compile with `lean` + `#print axioms`): encode and kernel-verify (`decide`) exact zero-conflict independence of C_5^1 (2), C_5^2 (5), C_5^4 nonlinear keyed-flat (25, matching `c5_nonlinear_keyed_flat_4d`), C_7^1 (3), and C_7^2 (10)."),
    ("p5_w15", "Bucket 16: fractional Haemers submodularity lock (7/2)", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/Bucket16HaemersSubmod.lean` (zero sorry, compile with `lean` + `#print axioms`): formalize the exact submodular rank-function axioms (0 <= f(S) <= |S|, monotonicity, submodularity, f(I) = |I| for independent sets) and prove that on every odd cycle C_{2k+1}, averaging over rotations forces f(V) >= (2k+1)/2 (explicitly C_5 >= 5/2, C_7 >= 7/2, C_9 >= 9/2, clearing denom by 2)."),
    ("p5_w16", "Bucket 15: biorthogonal Lovasz collapse lemma", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/Bucket15Biorthogonal.lean` (zero sorry, compile with `lean` + `#print axioms`): prove over an abstract inner-product-like Nat/Int/Rat vector model (using exact Lagrange identity ||u||^2 ||v||^2 - <u,v>^2 = sum_{i<j}(u_i v_j - u_j v_i)^2 >= 0) that <u,v>=1 and ||u||^2 ||v||^2 <= 1 forces proportional vectors u_i v_j = u_j v_i (collapse to symmetric Lovasz handles)."),
]
for aid, title, task in p5_w3:
    add(aid, "pod5_lean", "worker", 3, title, task, species="lean4")

p5_w4 = [
    ("p5_w17", "Bucket 23: Weyl + Haemers Schatten-p lock >= n/2", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/Bucket23SchattenLock.lean` (zero sorry, compile with `lean` + `#print axioms`): formalize the exact finite-sequence inequality: if r positive weights sum to >= n and at least ceil(n/2) are nonzero, prove the exact elementary p-power / trace bound (for integer/rational p=1 and p=1/2 equivalent forms) locking the normalized bound >= n/2 (C_7 >= 7/2)."),
    ("p5_w18", "Bucket 19: 2^d-cube hole counting (2*theta/7)^d decay", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/Bucket19HoleCounting.lean` (zero sorry, compile with `lean` + `#print axioms`): prove exact finite-packing lemmas: disjoint 2^d-cube packing I + {0,1}^d inside Z_7^d has hole count |U| = 7^d - 2^d |I|, prove 1D line parity implies |U| >= 7^{d-1} (hence alpha(C_7^2) <= 10 at d=2 since 4*11+9 > 49), and prove 2^d * M <= 7^d - 7^{d-1} = 6 * 7^{d-1} gives M <= 3 * 3.5^{d-1} (cannot beat 3.5 asymptotically)."),
    ("p5_w19", "Bucket 26: Schur-product preserves orthonormal reps", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/Bucket26SchurRep.lean` (zero sorry, compile with `lean` + `#print axioms`): prove algebraically (over Rat/Int coordinates of Gram matrices) that the entrywise/Schur square (G_{ij})^2 of an orthonormal representation Gram matrix preserves diagonal 1, zero on non-edges, and PSD-ness (via Kronecker/tensor embedding q_v = u_v otimes u_v), so degree-4 frame superoperators yield valid orthonormal reps bounded below by vartheta."),
    ("p5_w20", "Species 2 finite-poset rational certificate verifier", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/Species2CertVerifier.lean` (zero sorry, compile with `lean` + `#print axioms`): build a reusable Lean 4 rational-arithmetic certificate checker `checkSpecies2Cert` verifying all 3 gates + complement duality (Kbar_2..4 >= m, submultiplicativity on C_5^2, C_7^2, C_7 x Cbar_7, C_5^2 >= 5, C_7 < vartheta_UB, Cbar_7 > vartheta_comp_LB, C_7 * Cbar_7 >= 7) with an instantiated synthetic test passing `decide`."),
    ("p5_w21", "Species 1 global-in-d dual certificate verifier", "Write standalone pure Lean 4.32.2 module `runs/round1/pod5_lean/staging/Species1CertVerifier.lean` (zero sorry, compile with `lean` + `#print axioms`): build a reusable Lean 4 rational-arithmetic certificate checker `checkSpecies1BeatDecay` verifying that certified margins at d=4,5,6,7 strictly exceed (3/7)^d at d=5,6,7 (exact Int cross-multiplication against 3^d / 7^d), with instantiated positive and negative `decide` tests."),
    ("p5_w22", "Automated zero-sorry & #print axioms audit script", "Write a runnable Python audit script `runs/round1/pod5_lean/p5_w22/audit_lean_staging.py` (plus submission.json + README.md) that scans every `.lean` file under `runs/round1/pod5_lean/staging/`, compiles each with `lean`, rejects any file containing `sorry`, `admit`, `axiom `, or non-standard axioms (allowing only `propext`, `Classical.choice`, `Quot.sound`), and outputs `audit_report.json`."),
    ("p5_w23", "Master Lean 4 staging library index & README", "Verify every `.lean` file present in `runs/round1/pod5_lean/staging/` (Wait: run clean checks via script against files created in Waves 1-3), document exact theorem names, cross-dependencies, and how each maps to `ShannonC7/` once Mathlib is cached. Produce `STAGING_INDEX.md` + `staging_index.json` + `submission.json`."),
]
for aid, title, task in p5_w4:
    add(aid, "pod5_lean", "worker", 4, title, task, species="lean4")

add(
    "p5_lead",
    "pod5_lean",
    "lead",
    5,
    "Pod 5 Lean 4 formalizer lead synthesis",
    "Run a complete standalone `lean` compile + zero-`sorry` + `#print axioms` verification pass across ALL `.lean` files in `runs/round1/pod5_lean/staging/` (using p5_w22's audit script or directly). Record exact pass/fail counts, exact theorem names, and confirm ZERO modifications to `ShannonC7/`. Write `runs/round1/pod5_lean/POD5_SUMMARY.md` and `submission.json`.",
)

# ---------------------------------------------------------------------------
# POD 6: Adversarial Red-Team, 3-Gate Filter & 4-Hour Synthesizer (23 prep + 1 sync lead = 24)
# ---------------------------------------------------------------------------
p6_prep = [
    ("p6_w01", 1, "Gate stress test: precision & boundary tolerances", "Adversarially test `checks/verify_candidate.py` on boundary/precision attacks: `C7 = VARTHETA_C7 - 1e-16`, `Cbar7 = VARTHETA_C7_COMP + 1e-16`, `C7 * Cbar7 = 7 - 1e-8`, NaN/Inf/bool/string values, negative values, and `d=5,6,7` epsilons above `(3/7)^d`. Save runnable pytest-free Python suite + JSON report documenting any loopholes found."),
    ("p6_w02", 1, "Gate stress test: spoofed/hardcoded JSON detection", "Build an adversarial red-team checker script detecting spoofed Species 1/2 evaluators (hardcoded literal outputs ignoring graph adjacency, missing imports, stdout injection, wrong `candidate_id`, bypassing `CUDA_VISIBLE_DEVICES`). Report concrete recommendations & runnable detector."),
    ("p6_w03", 1, "Gate stress test: dual-solver CLARABEL vs SCS audit", "Write a reusable dual-solver cross-check helper comparing `CLARABEL` vs `SCS` on `C_5, C_7, Cbar_7, C_5^2, C_7^2, G_27` Lovasz SDPs (testing specifically the Stage 40 / `bf58fc3d` residual-overshoot failure mode where SCS reports feasible with `-1.9e-9` min eig). Save runnable script + JSON report."),
    ("p6_w04", 1, "Gate stress test: timeout, env & protected-path audit", "Verify `verify_candidate.py` enforces `CUDA_VISIBLE_DEVICES=\"\"`, `PYTHONDONTWRITEBYTECODE=1`, 60-second timeout, and non-zero exit on failures. Add a lightweight read-only check verifying `ShannonC7/`, `papers/`, `RESULTS.md`, and `research/02_discovery_stages/` match HEAD hashes."),
    ("p6_w05", 1, "Gate stress test: Species 1 O(1)-conditioning red flag", "Write an adversarial auditor script that flags Species 1 submissions claiming margins beating `(3/7)^d` via constant-vertex conditioning, empirical-only record-code values (not valid dual bounds on P_d), or uncalibrated metrics failing C_5. Save runnable script + synthetic trap tests."),
    ("p6_w06", 1, "Unified graph harness: minimal poset {K2,P6,C5,C7,Cbar7,C9,Pet}", "Build a reusable, self-verifying graph + co-homomorphism harness (`poset_harness.py`) constructing exact adjacency matrices for `{K2, Kbar_2, Kbar_3, Kbar_4, P6, C5, C7, Cbar7, C9, Pet, G27}` and verifying all known co-homomorphisms, independence numbers, and exact Lovasz vartheta values via CLARABEL."),
    ("p6_w07", 1, "Unified graph harness: strong products & C_5^4 control", "Build a fast exact strong-product verification harness (`products_harness.py`) constructing `C5^2 (25), C7^2 (49), C7 x Cbar7 (49), C7^3 (343)` and verifying `c5_nonlinear_keyed_flat_4d` (25), `C5^2` (5), `C7^2` (10), `C7^3` (33). Save runnable script + JSON verification."),
    ("p6_w08", 1, "Unified record-code verifier: d=4..7 staged witnesses", "Build an independent zero-shared-code verifier (`verify_records.py`) loading all five staged record codes (108, 367, 1109, 3670, 3686) and asserting exact vertex counts, uniqueness, coordinates in 0..6, and exact zero-conflict independence in C_7^{\\boxtimes d}. Save runnable script + JSON receipt."),
    ("p6_w09", 2, "Unified FFT & clique-cover verification harness (d=1..7)", "Build a fast memory-safe (16 GB RAM aware) numpy FFT and y = 1_{0,1}^d * x convolution harness for d=1..7, verified against brute-force convolution at d=1,2,3 and run on staged records d=4..7 (exact Parseval check)."),
    ("p6_w10", 2, "Unified Calibration Compass harness (W32.3, C5, G27, G0)", "Build a single runnable Calibration Compass audit script wrapping `scripts/calibration_suite.py` plus exact W32.3 window bounds, Haemers G_27 positive control (7 < 9), C_5^4 nonlinear control (25), and G0 random-MIS null checks."),
    ("p6_w11", 2, "Duplicate/kill detector: Buckets 1-5", "Build a deterministic keyword + mathematical-primitive + behavioral fingerprint detector for Buckets 1-5 (Volume/nonnegative packing, GL/rank/Haemers/CVZ, Hilbert/PSD/orthogonal rep, Banach l_p/Ando, Krein space). Include positive-control test cases triggering each bucket."),
    ("p6_w12", 2, "Duplicate/kill detector: Buckets 6-10", "Build a deterministic duplicate/kill detector for Buckets 6-10 (Higher-deg poly/tensor/SOS/Garding, Entropic/Shannon/ZY/Ingleton, char-p P_3 slice rank, Fourier hypercontractivity/N(e) saddle, Non-self-dual cones/3-tensor projective norm). Include positive-control tests."),
    ("p6_w13", 2, "Duplicate/kill detector: Buckets 11-15", "Build a deterministic duplicate/kill detector for Buckets 11-15 (CLP/Tao slice rank F_7^d, U^2 additive energy, Schatten-p pinching/l_p-Bessel, Clique 3-tensor T_G^{(3)}, Asymmetric l_p->l_q & biorthogonal Lovasz). Include positive-control tests."),
    ("p6_w14", 2, "Duplicate/kill detector: Buckets 16-20", "Build a deterministic duplicate/kill detector for Buckets 16-20 (Fractional/NC Haemers H_f^F, Single-kernel L^{2q}/codim-1 Bohr, Multi-mode Bohr dichotomy, 2^d-cube hole counting, l_inf & deg-2/Shor Booleanity). Include positive-control tests."),
    ("p6_w15", 2, "Duplicate/kill detector: Buckets 21-24", "Build a deterministic duplicate/kill detector for Buckets 21-24 (Pure g-Parseval water-filling, Naive S_3/B_0 leakage, Schatten-p quasi-norm 0<p<1, Non-self-dual cone-Bessel & scalar 3-tensor functors). Include positive-control tests."),
    ("p6_w16", 2, "Duplicate/kill detector: Buckets 25-28", "Build a deterministic duplicate/kill detector for Buckets 25-28 (Deg-2 RLT-2+Shor+edge-zero, UOR deg-4 frame superoperator/2-pt cuts, Fixed-level Terwilliger/Lasserre-k, C_7^2 rank-11/catalytic Haemers/UPB/signed tropical/Lee-Yang). Include positive-control tests."),
    ("p6_w17", 3, "Species 2 audit protocol: co-homomorphism & monotonicity", "Build a runnable adversarial test checking any Species 2 functional on co-homomorphism monotonicity across `{K2, P6, C5, C7, Cbar7, C9, Pet}` (catching Bucket-like failures such as `9805c248`'s `phi_rect` failing `P_4 <= Kbar_2` or `F_t` failing `P_6`)."),
    ("p6_w18", 3, "Species 2 audit protocol: G_27 positive control", "Build a runnable adversarial benchmark testing whether a Species 2 candidate can detect Haemers' strict gap `Theta(G_27) <= 7 < 9 = vartheta(G_27)` (and testing known closed baselines: Lovasz=9, Haemers rank=7)."),
    ("p6_w19", 3, "Species 2 audit protocol: complement duality & W32.3", "Build a runnable adversarial audit checking exact complement duality `phi(G) phi(Gbar) >= |V(G)|` on `C_5, C_7, C_9, Pet` and the exact W32.3 sacrifice window + Section 4 P_6 -> uniform entropy jump bounds (+0.145207 / +0.077186)."),
    ("p6_w20", 3, "Species 2 audit protocol: higher-power C_7^3 & C_7 x C_5", "Build a runnable adversarial check for submultiplicativity beyond the 60s gate's pairs: testing `C_7 x C_5`, `C_5 x Cbar_7`, and exact known independence lower bounds `alpha(C_7^3) = 33`, `alpha(C_5^2) = 5`, `alpha(C_7^2) = 10` (catching Bucket-like `9805c248` failures where `1109 > 33^2`)."),
    ("p6_w21", 3, "Species 1 audit protocol: global-vs-local & C_5 over-kill", "Build a runnable checklist & automated script validating Species 1 claims against: (a) global all-7^d validity (not O(1)-vertex deletion), (b) no false kill of C_5^2, C_5^4 (nonlinear keyed-flat), C_5^6, (c) explicit separation from `(3/7)^d` at d=5,6,7."),
    ("p6_w22", 3, "Species 1 audit protocol: d=4..7 record-code compatibility", "Build a runnable adversarial sanity checker verifying that any claimed upper bound at d=4,5,6,7 does NOT contradict the verified record lower bounds `M(4)>=108, M(5)>=367, M(6)>=1109, M(7)>=3686` (and continuous/C_5 controls)."),
    ("p6_w23", 3, "Unified sync-audit aggregator script for p6_lead", "Build a single runnable script `runs/round1/pod6_redteam/p6_w23/aggregate_round1.py` that deterministically scans `runs/round1/`, parses every `submission.json`, checks required artifacts exist (script.py + output or .lean + log + README.md), re-reads `gate_result_sync.json` files, applies Bucket 1-28 duplicate checks, and outputs a structured JSON summary for p6_lead at the Hard Sync Barrier. Test it on the current repo state (dry run)."),
]

for aid, wave, title, task in p6_prep:
    add(aid, "pod6_redteam", "worker", wave, title, task, species="audit")

add(
    "p6_lead",
    "pod6_redteam",
    "lead",
    99,
    "Pod 6 Hard Sync Barrier synthesizer (SYNC_01)",
    "RUN AT HARD SYNC BARRIER ONLY (via run_sync_workflow.py). Audit every Round-1 submission and every re-verified candidate gate_result_sync.json, classify duplicates against Buckets 1-28, and produce SYNC_01.md, SYNC_01.json, and MASTER_OBSTRUCTION_MAP_APPEND_01.md strictly following COMMON_BRIEF.md.",
)

# Verify exact 144 count (6 x 24)
by_pod: dict[str, int] = {}
for a in agents:
    by_pod[a["pod"]] = by_pod.get(a["pod"], 0) + 1
assert len(agents) == 144, f"Expected 144 agents, got {len(agents)}"
assert all(v == 24 for v in by_pod.values()), f"Pod counts mismatch: {by_pod}"
assert len({a["agent_id"] for a in agents}) == 144, "Duplicate agent_id"

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps({"total": len(agents), "by_pod": by_pod, "agents": agents}, indent=2) + "\n", encoding="utf-8")
print(f"Wrote {OUT} with {len(agents)} agents: {by_pod}")
