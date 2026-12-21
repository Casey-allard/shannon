#!/opt/homebrew/opt/python@3.15/bin/python3
"""Generate roster_round2_agy.json for all 144 reallocated Round-2 AGY agents."""
from __future__ import annotations

import json
from pathlib import Path

CAMP = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
OUT = Path(CAMP) / "runs/round2_agy/orchestrator_agy/roster_round2_agy.json"

agents: list[dict] = []


def add(
    agent_id: str,
    pod: str,
    role_type: str,
    wave: int,
    title: str,
    assignment: str,
    subteam: str = "",
    model: str | None = None,
    species: str = "",
) -> None:
    if subteam:
        dir_rel = f"{CAMP}/runs/round2_agy/{pod}/subteams/{subteam}/{agent_id}"
    else:
        dir_rel = f"{CAMP}/runs/round2_agy/{pod}/{agent_id}"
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
# POD 1: 4 fresh transplant subteams x (5 workers + 1 lead) = 24
# ---------------------------------------------------------------------------
p1_groups = [
    (
        "g1_global_positivity",
        "r2_p1g1",
        [
            ("3-point hypergraph entropy on P_d(rho) past d=5", "Develop a genuine 3-point hypergraph entropy / Han-style global-in-d inequality coupling x>=0 and y=1_{0,1}^d*x<=1 on P_d(vartheta-eps) past the d=5 w(chi)>2^d sign flip (Buckets 21,25,35). Explicitly avoid T4-SHEARER-TC-1118 (cube-injection k-body Shearer) and single-vertex P_3^d local fields. Test on d=4..7 and C_5@sqrt(5) null in script.py."),
            ("Fourier-space sum-of-squares coupled to x>=0", "Formulate a non-degree-2 Fourier-space SOS constraint (degree >= 4 / triple convolution) directly paired with physical-space nonnegativity x>=0 on Z_7^d (breaking Bucket 21 dropping x>=0 and Bucket 35 constant-r collapse). Evaluate d=4..7 with CLARABEL dual-eig receipt and check C_5@sqrt(5) null separation."),
            ("Non-perturbative L^1 / sifting with physical x>=0", "Modify Kelley-Meka / Bloom-Sisask sifting to couple physical positivity x>=0 with y<=1 explicitly (breaking Bucket 35's diagonal-spike dominance and odd-j negative LB for d>=3). Compute exact bounds for d=4..7 and C_5@sqrt(5) control in script.py."),
            ("Global signed 3-point bispectrum + B_0 positivity", "Couple signed 3-point bispectrum S_3 with exact x>=0, y<=1, and B_0=0 constraints across all 7^d coordinates (breaking Bucket 22's naive S_3 efficiency and Bucket 35's pure autocorrelation). Test on integer M=ceil(vartheta^d) and C_5@sqrt(5) control for d=4..7."),
            ("Coupled x>=0 + clique-complement duality on P_d", "Test a global-in-d primal-dual inequality coupling x>=0, y<=1, and the dual packing z>=0 on the complement edge structure of C_7^d past d=5 (avoiding Bucket 1 nonnegative packing and T4-SHEARER-TC-1118). Check d=4..7 scaling and C_5@sqrt(5) null."),
        ],
        "Synthesize g1_global_positivity (r2_p1g1_w1..w5). Check every claim against Buckets 1-37, T4-SHEARER-TC-1118, and single-vertex P_3^d local fields; run Gate v8 on any viable Species 1 candidate; write README.md + submission.json.",
    ),
    (
        "g2_asymmetric_cones",
        "r2_p1g2",
        [
            ("Diagonal-Delta asymmetric cone below TH(C_7)", "Design a non-symmetric, non-Hilbert, non-submodular otimes-closed dual cone targeting strictly below TH(C_7) along the diagonal Delta of C_7 x Cbar_7 while staying >=sqrt(5) on C_5's unique rank-3 B_5^*. Avoid Buckets 29-36, Cbar_7 sqcup K_1, and Paley(17). Run Gate v8 in script.py."),
            ("Breaking Bucket 36 polar-reciprocal C_7^2 trap", "Analyze and test non-polar-paired anti-blocking corners that break Bucket 36's exact identity (f(C_7^2)/f(C_7)^2)(f(Cbar_7^2)/f(Cbar_7)^2)=1 while preserving Kronecker closure on C_5^2, C_7^2, C_9^2, and C_7 x Cbar_7. Verify against Cbar_7 sqcup K_1 and Paley(17)."),
            ("Non-Hilbert matrix-ordering cone separating E vs Ebar", "Explore non-self-dual conic / operator-order relaxations specifically exploiting omega(C_7)=2 < 3=omega(Cbar_7) (avoiding Bucket 29 CB/Paulsen/Kosaki and Bucket 32 Vinberg/V(m,r)/K_exp/octonions). Test all 19 Gate v8 graph keys + Cbar_7 sqcup K_1 and Paley(17)."),
            ("Tensor-product-invariant gauge breaking B_5^* rigidity", "Construct asymmetric matrix/tensor gauge invariants parameterized by the unique rank-3 C_5^* matrix B_5^* (Bucket 29), testing whether an invariant separates C_7 from Cbar_7 without breaking Gate 1 on C_5^2, C_7^2, C_9^2 or violating Cbar_9 <= Cbar_7."),
            ("Cbar_7 sqcup K_1 & Paley(17) stress-test of asymmetric rays", "Construct the exact minimal family of constraints induced by Cbar_7 sqcup K_1 (refuting POD1C-FINITE-POSET-ANSATZ: c*theta(C_7)=1.0180>1) and Paley(17) (1+sqrt(5)=3.236068) on any hypothetical Vrana dual corner C(G). Output exact LP/SDP feasibility receipts with CLARABEL."),
        ],
        "Synthesize g2_asymmetric_cones (r2_p1g2_w1..w5). Verify Buckets 29-37 + POD1C exclusion; run Gate v8 on any viable Species 2 candidate; write README.md + submission.json.",
    ),
    (
        "g3_growing_level_algebra",
        "r2_p1g3",
        [
            ("k(d)=Omega(log d) Terwilliger/Lasserre scaling model", "Analyze and compute the exact symmetry-reduced block sizes, conditioning loss, and spectral lower/upper behavior of growing-level k(d)=ceil(c log d) Terwilliger/Lasserre relaxations on C_7^d (breaking Bucket 27's fixed-k wall where k*3^d/7^d -> 0). Compute exact thresholds for d=2..12."),
            ("k(d)=Omega(d) sparse/equivariant moment truncation", "Construct a D_{14}^d rtimes S_d-equivariant moment relaxation retaining degree-O(d) diagonal/orbit moments (e.g., Hamming-shell or Bohr-shell moments) without forming the full 7^{Omega(d)} matrix. Test d=2..5 with CLARABEL + exact dual-eig receipt vs C_5^d."),
            ("Non-Haemers algebraic invariant via Burnside/character ring", "Investigate non-rank, non-submodular algebraic invariants from the character ring / Hecke algebra / Schur ring of D_{14}^d rtimes S_d on C_7^d (explicitly zero minrk, slice-rank, CNS, BKK — Buckets 2,11,16,30). Test whether it gives a nontrivial sub-vartheta bound on d=1..5."),
            ("Growing-degree polynomial-method duals on P_d(rho)", "Test symmetric multivariate polynomial duals of degree growing linearly with d (exact Z[rho]-aware Krawtchouk/Hahn/Chebyshev combinations on Lee scheme of Z_7^d) coupled with physical-space nonnegativity x>=0 (breaking Buckets 11, 25, 30). Evaluate d=4..7."),
            ("Asymptotic conditioning-decay barrier for k(d)=o(d)", "Prove rigorously (and verify numerically in script.py) the exact growth rate k(d) required to beat the vertex-transitive deletion floor vartheta(C_7)^d * (1 - (k-1)(3/7)^d) and determine whether k=Omega((7/3)^d) is forced for pure vertex conditioning (sharpening Bucket 27)."),
        ],
        "Synthesize g3_growing_level_algebra (r2_p1g3_w1..w5). Rigorously distinguish growing-level feasibility from Bucket 27's fixed-k kill; run Gate v8 on any viable candidate; write README.md + submission.json.",
    ),
    (
        "g4_hyperbolic_and_torus",
        "r2_p1g4",
        [
            ("Odd-cycle hyperbolic power-sum conjecture (proof attempt)", "Attack p2_w12's open conjecture: for u in [-1,inf)^{2k+1} with sum_{i=1}^{2k+1} u_i^{2m-1}=0 for 1<=m<=k, prove or refute u_max <= sec(pi/(2k+1)) for all k>=3 (Bucket 33). Check Newton/Schur identities, extremal sign patterns, and exact cases k=2,3,4,5,6,7."),
            ("Odd-cycle hyperbolic power-sum adversarial counterexample search", "Aggressively search via multi-start SLSQP/Nelder-Mead/differential evolution + exact KKT verification for ANY u in [-1,inf)^{2k+1} satisfying sum u_i^{2m-1}=0 (1<=m<=k) with u_max > sec(pi/(2k+1)) for k=3,4,5,6,7,8,9 (targeting refutation of p2_w12's conjecture)."),
            ("Hyperbolic power-sum relation to Theta(C_7) / Gate 1", "Even if u_max <= sec(pi/(2k+1)) holds for all k>=3, test rigorously whether it yields a valid strong-product submultiplicative functional on C_7^2, C_9^2, C_7 x Cbar_7, and Cbar_7 sqcup K_1 (or collapses to 1+sec(pi/(2k+1)) = vartheta(Cbar_{2k+1})). Run Gate v8 if viable."),
            ("Non-Gaussian signed continuous-torus (R/3.5Z)^d packing", "Build a signed (non-positive-kernel!) harmonic-analysis / Cohn-Elkies-variant optimization on the continuous torus (R/3.5Z)^d forbidding (-1,1)^d, testing whether adding degree-3/non-Gaussian positivity constraints beats vartheta(C_7) (breaking Bucket 33 Riesz/Barthe/Talagrand). Test d=1..5 + C_5 (R/2.5Z)^d calibration."),
            ("Continuous-torus exact rational slack & rigidity test", "Test whether continuous off-grid packing freedom in (R/3.5Z)^d (extending Pod 4 Round 1's d=4 M=108 and d=5 M=367 off-grid packings) allows signed density/energy functionals to distinguish continuous vs discrete limits at d=4,5,6."),
        ],
        "Synthesize g4_hyperbolic_and_torus (r2_p1g4_w1..w5). Clearly separate proof vs counterexample on p2_w12's odd-cycle power-sum conjecture and continuous-torus rigidity; run Gate v8 on any viable candidate; write README.md + submission.json.",
    ),
]

for subteam, prefix, workers, lead_task in p1_groups:
    for idx, (title, task) in enumerate(workers, start=1):
        add(f"{prefix}_w{idx}", "pod1_transplant", "worker", 1, title, task, subteam=subteam, species="species1_or_2")
    add(f"{prefix}_lead", "pod1_transplant", "lead", 2, f"Pod 1 {subteam} lead", lead_task, subteam=subteam)

# ---------------------------------------------------------------------------
# POD 2: 15 workers + 1 lead = 16 (8 dead p2_w11 seats moved to Pod 3 & Pod 4)
# ---------------------------------------------------------------------------
p2_tasks = [
    ("r2_p2_w01", 1, "Minimal frustum P_{Cbar7}(r_0) extremal dual-corner search", "From Bucket 37's minimal frustum P_{Cbar7}(r_0) = QSTAB(C_7) cap {sum b_i <= 1/r_0}, search programmatically for extreme valid corners on C_7 x Cbar_7 enforcing Gate v8 + Cbar_7 sqcup K_1 + Paley(17). CLARABEL receipt required."),
    ("r2_p2_w02", 1, "C_7 x Petbar exact pinch (1+sqrt(5)) dual-corner constraint", "Exploit Bucket 37's exact Petbar pinch 1+sqrt(5)=3.236068 to map the tightest feasible anti-blocking corner on C_7 x Petbar and C_7 x Cbar_7 simultaneously. Check all 19 Gate v8 keys with CLARABEL."),
    ("r2_p2_w03", 1, "C_5^2 unique rank-3 B_5^* symmetry-breaking corner test", "Using Bucket 29's finding that B_5^* is unique over C^{5x5}, test whether imposing B_5^* tightness on C_5^2 leaves any asymmetric freedom on C_7 x Cbar_7 and C_9 x Cbar_9 obeying Gate v8."),
    ("r2_p2_w04", 1, "Cbar_7 sqcup K_1 & Paley(17) exact LP/SDP feasibility map", "Compute exact CLARABEL feasibility boundaries for anti-blocking corners C(G) on {K_2, Kbar_2..4, P_3, C_4, P_6, C_5, C_7, Cbar_7, C_9, Cbar_9, C_13, Pet, Petbar, Cbar_7 sqcup K_1, Paley(17)} enforcing disjoint-union additivity and all Gate v8 monotonicities."),
    ("r2_p2_w05", 1, "Non-diagonal-dominant asymmetric bilinear corner search", "Search over asymmetric bilinear forms b_i = u_i^T M v_i with M non-Hermitian and non-PSD (breaking Buckets 3, 29) specifically testing C_7 x Cbar_7 diagonal pinch while checking all 19 Gate v8 keys + Cbar_7 sqcup K_1."),
    ("r2_p2_w06", 1, "Non-scalar block-diagonal-pinched Kronecker corner (d=2,3)", "Test k x k non-commuting matrix corners subject to exact Gate v8 co-homomorphism monotonicities (explicitly testing P_6 <= Kbar_3, Cbar_9 <= Cbar_7, C_13 >= sqrt(39), Paley(17)) — avoiding Bucket 29 unital-compression collapse to vartheta."),
    ("r2_p2_w07", 2, "Product-preserving convex-corner closure operator search", "Given a base asymmetric seed corner on C_7 (r_0 > 0.301417) and Cbar_7, iteratively apply exact Kronecker closure + anti-blocking projection + co-homomorphism pullback across the 19 Gate v8 graphs + Cbar_7 sqcup K_1 to locate either a fixed point or the exact minimal contradiction."),
    ("r2_p2_w08", 2, "Asymmetric C_7-vs-Cbar_7 curvature-split entropy functional", "Search non-polar-paired entropy-like functionals matching map §4's exact P_6->uniform jump bounds (j(C_7) < 0.145207, jbar(Cbar_7) > 0.077186, forced >= 0.102996) AND obeying Cbar_9 <= Cbar_7, P_6 = 3, C_9^2 >= 18, C_13^2 >= 39."),
    ("r2_p2_w09", 2, "Fractional-diagonal-pinch C_7 x Cbar_7 independent-set audit", "Enumerate structural orbits of independent sets in C_7 x Cbar_7 intersecting the diagonal Delta and derive exact valid anti-blocking inequalities bounding b_{C_7} otimes b_{Cbar_7} (clarifying where TH(C_7) pins 3.317667 vs where slack remains)."),
    ("r2_p2_w10", 2, "Paley(17) & C_13 exact Vrana poset-pinch extension", "Extend p2_w17/p2_w18's Core-7/Ext-11 poset LP to include Paley(17), C_13, Cbar_13, and Cbar_7 sqcup K_1 with exact co-homomorphisms. Measure the tightened interval on phi(C_7) and phi(Cbar_7) via CLARABEL."),
    ("r2_p2_w11", 2, "Asymmetric cross-product pinch on C_9 x Cbar_9 & Pet x Petbar", "Compute exact maximal realizable orbit pinches across C_9 x Cbar_9 and Pet x Petbar (complement-dual pairs required by Gate v8) and check if any new non-trivial constraint beats Petbar's 1+sqrt(5)=3.236068."),
    ("r2_p2_w12", 2, "Disjoint-union P3 additivity check on candidate corners", "Test exact disjoint-union additivity phi(G sqcup H) = phi(G) + phi(H) (catching P2-W01-BUDGETRAY and POD1C Cbar_7 sqcup K_1 failures!) across parameterized convex-corner families, outputting exact violation witnesses."),
    ("r2_p2_w13", 3, "Non-symmetric dual-corner homotopy off TH(C_7) avoiding Bucket 36", "Test multi-parameter perturbations of TH(C_7) that break self-polarity directly (C(Gbar) != C(G)^o) to see if any feasible direction survives Gate v8 (especially C_7^2, C_9^2, C_7 x Cbar_7, Cbar_9 <= Cbar_7, C_13 >= sqrt(39))."),
    ("r2_p2_w14", 3, "G_27 positive-control calibration of surviving corner families", "Audit whether every non-trivial asymmetric corner family developed in Pod 2 detects Haemers' strict gap Theta(G_27) <= 7 < 9 = vartheta(G_27) without collapsing to Bucket 2/16 Haemers rank."),
    ("r2_p2_w15", 3, "Gate v8 candidate validator & impossibility consolidator", "Independently run Gate v8 (Python 3.15) on any non-killed Pod 2 corner formulation — NO hardcoded tables, mandatory CLARABEL receipts — and consolidate exact minimal counterexamples killing rejected families."),
]
for aid, wave, title, task in p2_tasks:
    add(aid, "pod2_vrana", "worker", wave, title, task, species="species2")
add("r2_p2_lead", "pod2_vrana", "lead", 4, "Pod 2 Round-2 lead synthesis", "Audit all 15 Pod 2 workers (r2_p2_w01..w15), verify Gate v8 compliance and CLARABEL dual-eig receipts, write runs/round2_agy/pod2_vrana/POD2_R2_SUMMARY.md and submission.json.")

# ---------------------------------------------------------------------------
# POD 3: 27 workers + 1 lead = 28 (20 on d=4 Terwilliger/Lasserre-2 SDP, 8 on integer-M Gibbs)
# ---------------------------------------------------------------------------
p3_tasks = [
    # 19 workers on d=4 3-point Terwilliger / Lasserre-2 SDP on P_4(vartheta) & P_4(3.30)
    ("r2_p3_w01", 1, "Exact d=4 Z_7^4 orbit & H_0 stabilizer census", "Compute exact D_{14}^4 rtimes S_4 and H_0-stabilized vertex/pair/triple orbit tables on C_7^{boxtimes 4} (2401 vertices), including exact triple-adjacency types in Nbar(0) (2401 - 81 = 2320 vertices). Output verified compact orbit JSON + script.py."),
    ("r2_p3_w02", 1, "Exact d=4 H_0-reduced Schur-Weyl block decomposition (part 1)", "Build the exact symmetry-reduced Terwilliger / 3-point block-diagonalization algebra for H_0 = D_2^4 rtimes S_4 acting on C_7^{boxtimes 4} (explicitly verifying orthogonality and zero-leakage block-diagonalization on a random equivariant matrix to <1e-12)."),
    ("r2_p3_w03", 1, "Exact d=4 H_0-reduced Schur-Weyl block decomposition (part 2)", "Cross-check and verify the exact block dimensions, multiplicities, and sum-of-squares/dimension completeness (sum d_i^2 = #pair-orbits) of the d=4 Terwilliger algebra, plus build the exact C_5^4 (625 vertices) calibration decomposition."),
    ("r2_p3_w04", 1, "Exact d=4 B_0=0 & y=1_{0,1}^4*x<=1 linear constraints in orbit vars", "Encode the exact optimal-face P_4(rho) linear constraints (x>=0, sum x=rho^4, B_0=0, y<=1, 2^4-clique sums <= 1, edge-zeros) inside the d=4 orbit basis for both rho=vartheta(C_7) and rho=3.30, verifying against brute-force 2401-coord evaluations."),
    ("r2_p3_w05", 1, "d=3 exact 3-point Terwilliger SDP benchmark on P_3(vartheta) & P_3(3.30)", "Solve the exact full H_0-reduced 3-point Terwilliger SDP for Phi_3(vartheta) and Phi_3(3.30) using CLARABEL (cross-checked against exp130's theta_3(C_7^3)=35.127881 and exact dual-eig/residual receipt <= 1e-8) to validate the entire d=4 pipeline before scaling up."),
    ("r2_p3_w06", 1, "d=4 exact C_5^4 calibration of 3-point Terwilliger SDP", "Solve the symmetry-reduced 3-point Terwilliger SDP on C_5^4 at rho=sqrt(5) (exact 25-code calibration, incl. nonlinear keyed-flat c5_nonlinear_keyed_flat_4d): verify Phi_4(C_5, sqrt(5)) = 1.000000 with CLARABEL + exact dual-eig receipt."),
    ("r2_p3_w07", 2, "d=4 reduced Terwilliger SDP on P_4(vartheta) (CLARABEL)", "Solve the exact H_0-reduced 3-point Terwilliger SDP for max Phi_4(vartheta) = sum x_0^2 / c (and min E_edge) on C_7^4 using CLARABEL (CPU-only, exact residual/dual-eig receipt). Verify whether Phi_4(vartheta) drops strictly below 1.000000!"),
    ("r2_p3_w08", 2, "d=4 reduced Terwilliger SDP on P_4(3.30) (CLARABEL)", "Solve the exact H_0-reduced 3-point Terwilliger SDP for max Phi_4(3.30) on C_7^4 using CLARABEL with full dual-eig and equality-residual certification. Compare directly against d=4 rho=3.30 Bucket 25/26 LP wall (1.000000)."),
    ("r2_p3_w09", 2, "d=4 reduced Terwilliger SDP on P_4(3.26) & P_4(3.28) sweep", "Sweep rho in {3.25884, 3.26, 3.28, 3.30, 3.31, vartheta(C_7)} for max Phi_4(rho) under the d=4 3-point Terwilliger SDP (CLARABEL + exact dual-eig receipt) to map the exact phase-transition curve."),
    ("r2_p3_w10", 2, "d=4 full vs (E^4)-only block ablation (Bucket 27 check)", "Verify the exact difference on d=4 between the (E^4)-only block (expected collapse to 1.000000 / vartheta^4) and the full H_0-reduced 3-point Terwilliger blocks, quantifying which specific irrep block drives any drop below 1.000000."),
    ("r2_p3_w11", 2, "d=4 Lasserre-2 + RLT-2 + C x C + triangle cuts combined SDP", "Combine the d=4 3-point Terwilliger PSD blocks with Bucket 25's complete RLT-2 + C x C + Shor/PSD + edge-zero constraints (and Bucket 26 subcube-alpha cuts) under CLARABEL to measure the sharpest possible d=4 upper bound on Phi_4(vartheta) and Phi_4(3.30)."),
    ("r2_p3_w12", 2, "d=4 dual certificate extractor & independent eig verifier", "Extract the explicit dual matrix blocks Z_i >= 0 and equality multipliers from Pod 3's d=4 Terwilliger SDP (or build an independent synthetic-tested dual checker) verifying exact dual feasibility (min_eig(Z_i) >= -1e-10, primal-dual gap <= 1e-8) with zero shared solver code."),
    ("r2_p3_w13", 2, "d=4 vs d=1,2,3 Phi_d / Psi_d / E_edge scaling analysis", "Compute the exact 3-point Terwilliger sequence (Phi_d, Psi_d, E_edge) across d=1,2,3,4 at rho=vartheta(C_7) and rho=3.30, explicitly comparing the climb rate against Bucket 27's (1 - (3/7)^d) local-conditioning decay."),
    ("r2_p3_w14", 3, "d=4 Terwilliger + Bohr-bias r-mode SDP (r=1,2,4)", "Couple the d=4 3-point Terwilliger SDP with full-rank Bohr-bias constraints (gamma in {0.3, 0.5, 0.65}) to measure whether combining Bohr bias + 3-point PSD breaks the flat-spectrum region around M=95..108."),
    ("r2_p3_w15", 3, "d=4 3-point moment feasibility of flat M=95 & M=103 codes", "Evaluate the exact empirical 3-point Terwilliger moment matrices M^{(0)} of the real flat-spectrum d=4 codes (M=95, 100, 103, 108 from repo/Pod 4 staging if available, else staged d=4 M=108 + constructed flat M=95) to check which SDP constraints are tight vs slack."),
    ("r2_p3_w16", 3, "d=4 exact non-edge/edge-zero sensitivity & numerical stability", "Audit CLARABEL scaling/conditioning on the d=4 Terwilliger SDP (remembering p6_w03's warning that 1e-3..1e-6 scale disparity fools both CLARABEL and SCS!). Run equilibration/rescaling checks and verify exact eigenvalue margins."),
    ("r2_p3_w17", 3, "d=4 exact independent theta_3(C_7^4) primal-dual check", "Compute the exact 3-point Terwilliger upper bound theta_3(C_7^4) itself (without Booleanity normalization) using CLARABEL and compare directly against vartheta(C_7)^4 = 121.152193 and Bucket 27's (1-(3/7)^4)*vartheta^4 = 117.065010."),
    ("r2_p3_w18", 3, "d=4 exact C_7^4 optimal-face Psi_4 & E_edge lower bound", "Solve the exact d=4 3-point Terwilliger SDP for min E_edge(x) = Psi_4(x) - Phi_4(x) on P_4(vartheta) and P_4(3.30) via CLARABEL (with dual-eig receipt), comparing to d=1,2,3 (0.4579 -> 0.4761 -> 0.5008)."),
    ("r2_p3_w19", 3, "d=4 Terwilliger SDP candidate Gate v8 packager", "Package the strongest genuinely computed, CLARABEL-certified d=4 Terwilliger/Booleanity result (or exact scaling test) into a Gate v8 Species 1 check, honestly reporting C_5@sqrt(5) null-separation and whether it is a finite-d bound vs all-d theorem."),
    # 8 workers on integer-M 3-point / S_3-coupled Gibbs & optimal-face duals
    ("r2_p3_w20", 1, "Integer-M=ceil(vartheta^d) edge-shell Gibbs KL (d=4..7)", "Repair p3_w23's irrational-|I| flaw by formulating the exact Donsker-Varadhan edge-shell Gibbs KL lower bound for LITERAL integer M = ceil(vartheta(C_7)^d) (122, 402, 1334, 4425) AND M = floor(vartheta^d) (121, 401, 1333, 4424), verifying strict C_5@sqrt(5) null behavior."),
    ("r2_p3_w21", 1, "3-point S_3-coupled Gibbs KL dual (d=4..7, integer M)", "Extend the Donsker-Varadhan Gibbs KL bound with explicit 3-point / S_3 bispectrum moment constraints (NOT just degree-2 e_r!) for integer M = ceil(vartheta^d) at d=4..7, explicitly checking whether C_5@sqrt(5) stays <= 0 (null separation required by Gate v8!)."),
    ("r2_p3_w22", 2, "Exact interval-arithmetic / Decimal-100 log-sum-exp certifier", "Build a 100-digit Decimal (stdlib decimal, exact error bounds) verifier certifying Donsker-Varadhan -log(mean exp(lambda*(e - ebar))) bounds at d=4..7, eliminating p3_w23's float64-only gap."),
    ("r2_p3_w23", 2, "C_5@sqrt(5) null-subtraction diagnostic for Gibbs KL", "Compare the exact integer-M C_7 Gibbs KL against tight C_5 (M=floor(sqrt(5)^d) and ceil(sqrt(5)^d)) across d=4..10 to test whether ANY degree-2/degree-3 Gibbs constraint produces a genuine C_7-minus-C_5 gap (or fails Gate v8 null separation)."),
    ("r2_p3_w24", 2, "Integer-M optimal-face B_0-free + e_r + physical x>=0 Gibbs", "Test adding a physical-space nonnegative density constraint (or entropy-cap coupling) to the integer-M Gibbs dual at d=4..7 (explicitly excluding T4-SHEARER-TC-1118 and single-vertex P_3^d local fields)."),
    ("r2_p3_w25", 2, "d=4..7 staged record-code vs integer-M Gibbs residual check", "Evaluate the exact integer-M 3-point Gibbs residuals on staged records (108, 367, 1109, 3670, 3686) to quantify the gap between the dual floor and real extremal codes."),
    ("r2_p3_w26", 3, "Global integer-M entropy-defect Delta_d lower dual (d=4..7)", "Test whether replacing |I|=vartheta^d with integer M=ceil(vartheta^d) gives a non-trivial C_5-null-separated lower bound on entropy defect Delta_d = (H(p) - d log vartheta)/d at d=4..7."),
    ("r2_p3_w27", 3, "Integer-M Gibbs Gate v8 candidate packager", "Package the strongest integer-M 3-point Gibbs formulation into a Gate v8 Species 1 evaluator (strictly enforcing C_5@sqrt(5) null-separation and assumes_irrational_integer_size: false), honestly recording pass or exact kill."),
]
for aid, wave, title, task in p3_tasks:
    add(aid, "pod3_globald", "worker", wave, title, task, species="species1")
add("r2_p3_lead", "pod3_globald", "lead", 4, "Pod 3 Round-2 lead synthesis", "Audit all 27 Pod 3 workers (r2_p3_w01..w27), independently re-verify every CLARABEL dual-eig receipt and Gate v8 check, report exact d=4 3-point Terwilliger Phi_4(vartheta) and Phi_4(3.30) values, and write runs/round2_agy/pod3_globald/POD3_R2_SUMMARY.md and submission.json.")

# ---------------------------------------------------------------------------
# POD 4: 27 workers + 1 lead = 28 (16 on d=6,7,8 LB+flatness, 11+lead on Gate v8 CE lib + unpersisted audits)
# ---------------------------------------------------------------------------
p4_tasks = [
    # 16 seats: high-d LB & flatness assault (d=7 > 3686, d=8 > 12143, d=6 >= 1118 flatness)
    ("r2_p4_w01", 1, "d=7 record push >3686 (fast bitmask SA/LNS)", "Starting from staged witness_wa_c2_d7_from3686.txt (exact verify first), run fast CPU-only 2-out/3-in + slice-release + swap-chain LNS targeting M >= 3,687 in C_7^7. Delete any compiled binaries before finishing; save exact verified witness."),
    ("r2_p4_w02", 1, "d=7 record push >3686 (from M=3670 + non-func lifts)", "Starting from staged witness_wa_c2_d7_func_from3670.txt, run non-function-graph perturbations, twisted layer replacements, and multi-fiber releases targeting M >= 3,687."),
    ("r2_p4_w03", 1, "d=7 record push >3686 (compiled C++ bit-sliced search)", "Compile a clean CPU-only C++ (clang++ -O3 -std=c++20) bit-sliced independent-set LNS/tabu solver (keep runtime crisp <=2 min, DELETE binary before finishing!) seeded from d=7 M=3686 targeting M >= 3,687. Save exact verified witness."),
    ("r2_p4_w04", 1, "d=7 record push >3686 (Bohr-biased constructive + backfill)", "Run a multi-start Bohr-biased constructive greedy + tabu solver on Z_7^7 (avoiding pure 1-coset Toeplitz) targeting M >= 3,687 or structurally new M >= 3,650 witnesses."),
    ("r2_p4_w05", 1, "d=8 record push >12143 (from data d8_12143 LNS)", "Starting from runs/round1/pod4_witness/data/d8_stage21_12143.txt (verify M=12,143, 0 conflicts first; read-only input from Round 1 is NOT allowed? Wait: use staged d=4..7 or pure self-built 12111/11664 + 12127 construction directly!), search via fiber release + LNS targeting M >= 12,144 in C_7^8. Exact double-method verify required!"),
    ("r2_p4_w06", 1, "d=8 record push >12143 (P_4-tail I' lift sweep)", "Systematically optimize the P_4-tail I' lift construction (which produced M=12,127 from d=7 M=3686!) over all coordinate permutations, shift tables, and auxiliary subgraphs G_8 targeting M >= 12,144 in C_7^8. Save exact verified witness."),
    ("r2_p4_w07", 1, "d=8 record push >12143 (compiled C++ fiber backfill)", "Write and run a fast CPU-only C++ (clang++ -O3) local-release/tabu optimizer on Z_7^8 (5,764,801 vertices, 16 GB RAM safe; DELETE binary before finishing!) seeded from 33*367=12,111 and 3*3686+backfill targeting M >= 12,144."),
    ("r2_p4_w08", 1, "d=8 record push >12143 (heterogeneous 2+6, 3+5, 4+4 twists)", "Explore nonlinear keyed/twisted lifts of C_7^2(10) x C_7^6(1118=11180), C_7^3(33) x C_7^5(367=12111), and C_7^4(108) x C_7^4(108=11664) with targeted backfill targeting M >= 12,144."),
    ("r2_p4_w09", 2, "d=6 M>=1118 flatness & anti-Bohr push", "Starting from staged/verified d=6 M=1109 (and constructing M>=1110..1118 if reachable locally via LNS), minimize max|xhat|/M, L4, and b=1 share while keeping M as close to 1118 as possible. Exact zero-conflict verify + 6D FFT profile."),
    ("r2_p4_w10", 2, "d=6 M=1118 record push >1118 via LNS/tabu", "Starting from staged d=6 M=1109 (and checking local basin depth), run fast CPU-only 2-out/3-in and multi-slice release searching for M >= 1119 in C_7^6 (or proving local rigidity of searched basins)."),
    ("r2_p4_w11", 2, "d=7 M>=3686 flatness & low-b=1 push", "Starting from staged d=7 M=3686, run Fourier-flattening 1-swap / 2-swap SA preserving M=3686 (0 conflicts) while minimizing max|xhat|/M, L4, and heavy b=1 rank (testing how flat an actual M=3686 witness can be)."),
    ("r2_p4_w12", 2, "d=7 M>=3500 maximally flat anti-Bohr probe", "Construct independent sets in C_7^7 with M >= 3,500 optimized directly for minimum max|xhat|/M and minimum L4 (pushing R2 flat frontier closer to M=3,686). Exact zero-conflict verify + 7D FFT."),
    ("r2_p4_w13", 2, "d=8 high-density non-product flatness probe (M>=12000)", "Construct high-density M >= 12,000 independent sets in C_7^8 with minimized max|xhat|/M and b=1 share, testing whether b=1 migration continues smoothly at d=8 (<15%)."),
    ("r2_p4_w14", 2, "d=7 |H|=7 / multi-coset twisted lift >3686 probe", "Explore non-standard |H|=7 quotient twists and dual-coset unions on Z_7^7 targeting M >= 3,687 or low-rank high-M counterexamples."),
    ("r2_p4_w15", 2, "d=8 |H|=49 / |H|=7 non-decomposable quotient search", "Push irreducible full-support |H|=49 and |H|=7 quotient lattices in Z_7^8 past Round 1's M=11,025 (decomposable) and M=10,388 (irreducible), testing exact zero conflicts."),
    ("r2_p4_w16", 2, "d=7 & d=8 structural rigidity & augmenting-move census", "Measure exact 1-out/2-in and 2-out/3-in augmenting move counts, frozen-core fractions, and slice-balance histograms on top d=6,7,8 witnesses produced/staged."),
    # 11 workers on Gate v8 counterexample library + auditing unpersisted p4_w09(3674) / p4_w11(3565)
    ("r2_p4_w17", 3, "Gate v8 CE: exact C_9^2 (M=18) & C_11^2 witnesses", "Construct and double-verify exact zero-conflict independent sets achieving alpha(C_9^2) >= 18 (killing P2-W15-*) and largest known C_11^2 witness (benchmark >= 27). Save clean JSON + exact checker."),
    ("r2_p4_w18", 3, "Gate v8 CE: exact C_13^2 (M=39) & C_15^2 witnesses", "Construct and double-verify exact zero-conflict independent set achieving alpha(C_13^2) >= 39 (killing P2-W15-THETA-REFLECT-T097) and exact C_15^2 witness. Save clean JSON + exact checker."),
    ("r2_p4_w19", 3, "Gate v8 CE: exact P_6, Cbar_9, K_2, Petbar graphs & co-homs", "Build and verify exact adjacency matrices, independence numbers, and explicit co-homomorphism maps for K_2, P_3, C_4, P_6 (⇔ Kbar_3), Cbar_9, Cbar_9 <= Cbar_7, Pet, Petbar, and exact Lovasz vartheta via CLARABEL."),
    ("r2_p4_w20", 3, "Gate v8 CE: exact Cbar_7 sqcup K_1 refutation of POD1C", "Construct Cbar_7 sqcup K_1 (8 vertices), compute exact Lovasz vartheta + independence number + verify c * vartheta(C_7) = 1.0180 > 1 (explicit rational/float receipt refuting POD1C-FINITE-POSET-ANSATZ global extension)."),
    ("r2_p4_w21", 3, "Gate v8 CE: exact Paley(17) construction & pinch check", "Construct Paley(17) (SRG(17,8,3,4)), self-verify SRG parameters, verify exact Lovasz vartheta = sqrt(17), exact alpha=3, exact co-homomorphisms, and verify the 1+sqrt(5)=3.236068 pinch value."),
    ("r2_p4_w22", 3, "Gate v8 CE: exact Haemers G_27 positive control bundle", "Build and verify the exact Haemers G_27 (SRG(27,10,1,5)) bundle: exact rank-7 Haemers witness (Theta<=7), CLARABEL Lovasz vartheta=9, and explicit independent set of size 7? (Verify exact max/verified indep set + Haemers matrix.)"),
    ("r2_p4_w23", 3, "Audit unpersisted p4_w09 d=7 M=3674 claim", "Inspect Round-1 repo records (strictly read-only on `runs/round1/pod4_witness/p4_w09/` — wait: allowed as same-pod Round-1 input!) to verify whether p4_w09's claimed d=7 M=3,674 witness can be reproduced/persisted with exact zero-conflict coordinates, OR formally mark it unpersisted/dead."),
    ("r2_p4_w24", 3, "Audit unpersisted p4_w11 d=7 M=3565 claim", "Inspect `runs/round1/pod4_witness/p4_w11/` (same-pod Round-1 input) to verify whether p4_w11's claimed d=7 M=3,565 witness can be reproduced/persisted with exact zero-conflict coordinates, OR formally mark it unpersisted/dead."),
    ("r2_p4_w25", 3, "Verify exact T4-SHEARER-TC-1118 blindness (k<d, d=4..7)", "Independently reproduce and save a concise verification script confirming that k-body Shearer on cube-injection U = X - V (mod 7) gives implied ceilings >= 3.419 across d=4..7 staged records for all k < d."),
    ("r2_p4_w26", 3, "Verify P_3^d local Lovasz-field Phi_I(x) variance collapse", "Independently verify that single-vertex P_3^d local Lovasz-field Phi_I(x) exhibits min|Phi-1| <= 3.24e-7 by d=10 (confirming the Round-2 exclusion with exact runnable code)."),
    ("r2_p4_w27", 3, "Gate v8 counterexample library validator & manifest index", "Independently double-verify (bitmask + all-pairs Lee distance) every witness in r2_p4_w17..w26 and output `gate_v8_ce_index.json`."),
]
for aid, wave, title, task in p4_tasks:
    add(aid, "pod4_witness", "worker", wave, title, task, species="counterexample")
add("r2_p4_lead", "pod4_witness", "lead", 4, "Pod 4 Round-2 lead synthesis", "Independently double-verify (exact bitmask + vectorized Lee distance) every witness from r2_p4_w01..w27, confirm status of d=7 M>3686, d=8 M>12143, p4_w09(3674), p4_w11(3565), and Gate v8 CE library. Write runs/round2_agy/pod4_witness/POD4_R2_SUMMARY.md, witness_catalog_r2.json, and submission.json.")

# ---------------------------------------------------------------------------
# POD 5: 23 workers + 1 lead = 24 (pure standalone Lean 4.32.2 under runs/round2_agy/pod5_lean/staging/)
# ---------------------------------------------------------------------------
p5_tasks = [
    ("r2_p5_w01", 1, "Standalone R2 BaseV8.lean staging module", "Create `runs/round2_agy/pod5_lean/staging/BaseV8.lean` in pure Lean 4.32.2 (Init only, zero Mathlib, zero sorry, zero native_decide, compile with `lean` and check `#print axioms`). Provide reusable SimpleGraph, IndepSet, strongProd, cycleGraph, complement, co-homomorphism, and exact rational helpers."),
    ("r2_p5_w02", 1, "P_6 <=> Kbar_3 exact co-homomorphism equivalence", "Write `runs/round2_agy/pod5_lean/staging/P6EquivKbar3.lean` proving exact bidirectional co-homomorphisms between P_6 and Kbar_3 (forcing phi(P_6) = 3 for every spectral point) and certifying the exact Gate v7/v8 kills of P2-W22 (201/61 > 3) and p2_w11 (3.266140 > 3)."),
    ("r2_p5_w03", 1, "alpha(C_9^2) >= 18 kernel-verified witness", "Write `runs/round2_agy/pod5_lean/staging/AlphaC9Sq18.lean` kernel-verifying (`decide`, zero sorry) an explicit 18-vertex zero-conflict independent set in C_9^{boxtimes 2} and deducing phi(C_9) >= sqrt(18) (cleared-denominator square form: phi(C_9)^2 >= 18), killing P2-W15-CHIBARF-RATIO-T016 and P2-W15-THETA-RATIO-T004."),
    ("r2_p5_w04", 1, "alpha(C_13^2) >= 39 kernel-verified witness", "Write `runs/round2_agy/pod5_lean/staging/AlphaC13Sq39.lean` kernel-verifying (`decide`, zero sorry) an explicit 39-vertex zero-conflict independent set in C_13^{boxtimes 2} and deducing phi(C_13)^2 >= 39, killing P2-W15-THETA-REFLECT-T097."),
    ("r2_p5_w05", 1, "Degree-3 irrationality of vartheta(C_7)^d in Z[rho]", "Write `runs/round2_agy/pod5_lean/staging/VarthetaIrrational.lean` proving in pure Lean 4.32.2 over Z[rho]/(rho^3-rho^2-2*rho+1) that vartheta(C_7)^d is NOT a rational integer for d >= 1 (disqualifying P3-W23's literal Boolean |I|=vartheta^d premise; check explicitly for d=1..7 + general algebraic proof via irreducibility of x^3-x^2-2x+1 mod 2 or Galois norm!)."),
    ("r2_p5_w06", 1, "Petbar exact pinch 1+sqrt(5) certificate", "Write `runs/round2_agy/pod5_lean/staging/PetbarPinch.lean` formally verifying the exact closed-form dual matrix/orbit certificate for the C_7 x Petbar pinch giving 1 + sqrt(5) = 3.2360679775 < 3.258840 (using exact Q(sqrt(5)) arithmetic in pure Lean 4.32.2)."),
    ("r2_p5_w07", 1, "10-row rational certificate H_f^F(Cbar_7) = 7/3", "Write `runs/round2_agy/pod5_lean/staging/HaemersCbar7Exact.lean` formalizing the exact 10-row rational certificate (from p1_sl_w1: 3 A21.2(u,v) rows + 3 submodularity + 4 monotonicity => -6 r(V) + 8 <= -6 => r(V) >= 7/3) proving H_f^F(Cbar_7) >= 7/3 over every submodular dimension."),
    ("r2_p5_w08", 2, "Cbar_7 sqcup K_1 refutation of POD1C-FINITE-POSET-ANSATZ", "Write `runs/round2_agy/pod5_lean/staging/RefutePod1c.lean` proving that for c = 0.30685 (or 30685/100000) and any rational LB on vartheta(C_7) > 3.317667, c * vartheta(C_7) > 1 (1.0180 > 1), formally refuting the global disjoint-union extension via Cbar_7 sqcup K_1."),
    ("r2_p5_w09", 2, "Paley(17) SRG(17,8,3,4) kernel check", "Write `runs/round2_agy/pod5_lean/staging/Paley17SRG.lean` kernel-verifying (`decide`, zero sorry) Paley(17)'s exact adjacency symmetry, degree 8, common neighbors 3 (adj) / 4 (non-adj), and clique/indep-set bounds."),
    ("r2_p5_w10", 2, "Exact Cbar_9 <= Cbar_7 & K_2 <= Cbar_9 co-homs", "Write `runs/round2_agy/pod5_lean/staging/Cbar9CoHom.lean` kernel-verifying explicit co-homomorphisms K_2 <= Cbar_9, Cbar_9 <= Cbar_7, C_7 <= C_9, C_7 <= Pet, and complement dualities C_9*Cbar_9>=9, Pet*Petbar>=10 (backing Gate v8)."),
    ("r2_p5_w11", 2, "P_3 <= Kbar_2 & C_4 <= Kbar_2 & P_6 <= C_7 co-homs", "Write `runs/round2_agy/pod5_lean/staging/SmallPosetCoHom.lean` kernel-verifying exact co-homomorphisms P_3<=Kbar_2, C_4<=Kbar_2, P_6<=C_7, plus explicit independent sets achieving alpha(P_3)=2, alpha(C_4)=2, alpha(P_6)=3, alpha(Pet)=4, alpha(Petbar)=2."),
    ("r2_p5_w12", 2, "P2-W22 exact Fraction KKT q(P_6) = 61/201", "Write `runs/round2_agy/pod5_lean/staging/RefuteP2W22.lean` verifying in exact Int/Rat arithmetic that x=(61,0,49,21,21,49)/201 on P_6 (c=4/7) attains q(P_6)=61/201 and satisfies exact KKT optimality (support grad 61/201, off-support grad >= 61/201), hence phi(P_6)=201/61 > 3."),
    ("r2_p5_w13", 2, "Bucket 29: Schur Product / gamma_2-gap collapse lemma", "Write `runs/round2_agy/pod5_lean/staging/Bucket29Gamma2.lean` proving algebraically in pure Lean 4.32.2 that unital state compression and Schur-product positivity preserve orthonormal reps, grounding Bucket 29's collapse of M_k-amplified Schur & gamma_2-gap to vartheta(G)."),
    ("r2_p5_w14", 2, "Bucket 30: Diagonal-slice Haemers embedding lemma", "Write `runs/round2_agy/pod5_lean/staging/Bucket30DiagSlice.lean` proving that for any k-tensor T with T_{i..i}=1 and T_{i,j..j}=0 on non-edges, the diagonal slice M_{ij}=T_{i,j..j} is a valid Haemers matrix, grounding Bucket 30's rank >= H_f^F floor."),
    ("r2_p5_w15", 2, "Bucket 31: Ordered H<=S_4 bipartition rigidity lemma", "Write `runs/round2_agy/pod5_lean/staging/Bucket31S4Gauge.lean` proving the finite algebraic classification of bipartition-preserving subgroups H <= S_4 forcing c=0 in J4 (grounding Bucket 31)."),
    ("r2_p5_w16", 3, "Bucket 33: Sign-flip pinching alpha(I_n) <= alpha(A)", "Write `runs/round2_agy/pod5_lean/staging/Bucket33Pinching.lean` proving over Int/Rat matrices that averaging D_sigma A D_sigma over all diagonal sign matrices sigma in {+-1}^n projects any diagonal-1 matrix A onto I_n, locking every D_sigma-invariant norm >= n."),
    ("r2_p5_w17", 3, "Bucket 34: Hard-core neutral-flip count N_0(d) = 5^d - 3^d", "Write `runs/round2_agy/pod5_lean/staging/Bucket34NeutralFlips.lean` proving exact combinatorial counting identity N_0(d) = 5^d - 3^d (and c_1..c_4 independence from 7-cycles / wrapping girth) in pure Lean 4.32.2."),
    ("r2_p5_w18", 3, "Bucket 35: Constant-r P_d(vartheta) feasibility identity", "Write `runs/round2_agy/pod5_lean/staging/Bucket35ConstR.lean` proving in exact cleared-denominator arithmetic that constant autocorrelation r = M^2/N satisfies 4*vartheta/7 < 2 (hence mu_B * r < 2^d * M), grounding Bucket 35."),
    ("r2_p5_w19", 3, "Bucket 36: Polar-paired reciprocal identity", "Write `runs/round2_agy/pod5_lean/staging/Bucket36PolarRecip.lean` proving the exact algebraic polar-paired reciprocal law (f(C_7^2)/f(C_7)^2) * (f(Cbar_7^2)/f(Cbar_7)^2) = 1 whenever f(G)*f(Gbar)=n."),
    ("r2_p5_w20", 3, "Gate v8 Species 2 rational certificate verifier", "Write `runs/round2_agy/pod5_lean/staging/Species2V8Verifier.lean` formalizing ALL 19 Gate v8 Species 2 keys, lower bounds (incl. K_2, Cbar9, C9>=sqrt(18), C9_sq>=18, C13>=sqrt(39), Petbar), monotonicities (incl. Cbar9<=Cbar7), and dualities (C7*Cbar7>=7, C9*Cbar9>=9, Pet*Petbar>=10) with passing & failing `decide` tests."),
    ("r2_p5_w21", 3, "Gate v8 Species 1 C5-null & integer-M verifier", "Write `runs/round2_agy/pod5_lean/staging/Species1V8Verifier.lean` formalizing Gate v8 Species 1 check (beats (3/7)^d at d=5,6,7 + C_5@sqrt(5) control <= tol + integer-M validity) with passing & failing `decide` tests."),
    ("r2_p5_w22", 3, "Automated zero-sorry & kernel-axiom auditor for R2 staging", "Write `runs/round2_agy/pod5_lean/r2_p5_w22/audit_lean_r2.py` compiling EVERY `.lean` file in `runs/round2_agy/pod5_lean/staging/`, verifying 0 errors, 0 warnings, 0 sorry/admit/native_decide/custom axioms, and checking `#print axioms` + `.olean` kernel axioms."),
    ("r2_p5_w23", 3, "Round-2 Lean staging index & ShannonC7/ zero-diff audit", "Generate `STAGING_R2_INDEX.md` + `staging_r2_index.json` indexing all R2 staging `.lean` files and confirming zero modifications to root `ShannonC7/`."),
]
for aid, wave, title, task in p5_tasks:
    add(aid, "pod5_lean", "worker", wave, title, task, species="lean4")
add("r2_p5_lead", "pod5_lean", "lead", 4, "Pod 5 Round-2 Lean lead synthesis", "Run `audit_lean_r2.py` across ALL `.lean` files under `runs/round2_agy/pod5_lean/staging/`, confirm exact pass/fail counts and zero modifications to `ShannonC7/`, and write `runs/round2_agy/pod5_lean/POD5_R2_SUMMARY.md` and submission.json.")

# ---------------------------------------------------------------------------
# POD 6: 23 prep workers + 1 sync lead (p6_r2_lead) = 24
# ---------------------------------------------------------------------------
p6_tasks = [
    ("r2_p6_w01", 1, "Gate v8 stress test: Python 3.15 pin & AST evasion", "Adversarially test Gate v8 `checks/verify_candidate.py` for: (a) Python 3.15 pinning, (b) AST anti-hardcoding evasion attempts (base64, list-of-tuples, lambda-wrapped constants, exec), and document recommendations + runnable tests."),
    ("r2_p6_w02", 1, "Gate v8 stress test: new graph keys (K_2..Petbar)", "Test all new v8 checks (`K_2`, `Cbar9`, `C9`, `C9_sq`, `C13`, `Petbar`, `Cbar9<=Cbar7`, `C7<=C9`, `C7<=Pet`, `C9*Cbar9>=9`, `Pet*Petbar>=10`) on exact boundary epsilons (`1e-16`, `1e-12`, `1e-9`)."),
    ("r2_p6_w03", 1, "Gate v8 stress test: CLARABEL dual-eig receipt loopholes", "Adversarially test `solver.clarabel_certified_receipt` (wrong solver SCS, suboptimal status, negative min_dual_eig, missing receipt on `import cvxpy as cp`, NaN/Inf residuals, scale disparity)."),
    ("r2_p6_w04", 1, "Gate v8 stress test: Species 1 C5-null & irrational-|I|", "Adversarially test Species 1 v8 checks: positive `c5_control`, missing `c5_control`, `is_certified_all_coords: false`, `assumes_irrational_integer_size: true`, empirical-only record metrics."),
    ("r2_p6_w05", 1, "Protected-path & DeepSeek-94724efc isolation checker", "Build a runnable checker verifying zero modifications to `ShannonC7/`, `papers/`, `RESULTS.md`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`, `runs/round2/`, and DeepSeek's `SYNC_01.*`, `SYNC_02.*`, `MASTER_OBSTRUCTION_MAP_APPEND_02.md`."),
    ("r2_p6_w06", 1, "Independent CLARABEL dual-eig/residual SDP verifier", "Build a standalone reusable verifier taking any SDP dual matrix blocks + equality multipliers + RHS and checking exact `eigvalsh` min eigenvalue, affine equality residual, and primal-dual gap under Python 3.15 (zero reliance on solver status string!)."),
    ("r2_p6_w07", 1, "Gate v8 graph harness: K_2..Paley(17) & G_27", "Build a self-verifying graph harness constructing exact `K_2, Kbar_2..4, P_3, C_4, P_6, C_5, C_7, Cbar_7, C_9, Cbar_9, C_13, Pet, Petbar, Cbar_7 sqcup K_1, Paley(17), G_27` with CLARABEL Lovasz vartheta and exact co-homomorphism assertions."),
    ("r2_p6_w08", 1, "Independent d=4 Terwilliger SDP block-size sanity checker", "Independently derive/verify the exact `D_{14}^4 rtimes S_4` and `H_0`-stabilized orbit counts on `C_7^4` and `C_5^4` so Pod 3's d=4 Terwilliger SDP can be audited at sync time."),
    ("r2_p6_w09", 2, "Duplicate detector: Buckets 29-31", "Build deterministic keyword + primitive + signature detector for Buckets 29 (CB/Paulsen/Haagerup/Kosaki), 30 (diagonal-slice Haemers/MPS/M^k/tdet/multiplicity-CLP), 31 (ordered deg-3 & H<=S_4), with positive-control tests."),
    ("r2_p6_w10", 2, "Duplicate detector: Buckets 32-34", "Build deterministic detector for Buckets 32 (Vinberg/V(m,r)/K_exp/octonions/Max-Rains/FW_2*/LOC^(0)), 33 (sign-flip pinching/pi_p/p-Hoffman/torus/hyperbolic), 34 (cluster expansion/Pirogov-Sinai/Kikuchi/Bethe-Hessian), with positive-control tests."),
    ("r2_p6_w11", 2, "Duplicate detector: Buckets 35-37", "Build deterministic detector for Buckets 35 (KM diagonal-spike/M2(J)/const-r), 36 (polar-reciprocal/F5_polar_KL/diff P_lambda), 37 (poset non-pinning/Petbar/p2_w11/P2-W04/P2-W22/4-walk MS), with positive-control tests."),
    ("r2_p6_w12", 2, "Duplicate detector: 3 new Round-2 exclusions", "Build deterministic detector catching: (1) `POD1C-FINITE-POSET-ANSATZ` / `Cbar_7 sqcup K_1` / `Paley(17)` failures, (2) `T4-SHEARER-TC-1118` finite k-body cube-injection Shearer, (3) single-vertex `P_3^d` local Lovasz-field `Phi_I(x)`."),
    ("r2_p6_w13", 2, "Audit protocol: p2_w12 odd-cycle hyperbolic power-sum checker", "Build an exact high-precision verifier (100-digit Decimal + numpy) checking any proposed proof or counterexample to `u in [-1,inf)^{2k+1}, sum u_i^{2m-1}=0 => u_max <= sec(pi/(2k+1))` for k=2..12."),
    ("r2_p6_w14", 2, "Audit protocol: Species 1 integer-M & C5-null checker", "Build an independent checker verifying: (a) integer M (not algebraic irrational vartheta^d), (b) C_5@sqrt(5) null separation <= 1e-9, (c) beat of (3/7)^d at d=5,6,7, (d) consistency with M(4)>=108, M(5)>=367, M(6)>=1118, M(7)>=3686, M(8)>=12143."),
    ("r2_p6_w15", 2, "Audit protocol: Species 2 disjoint-union & Paley(17) checker", "Build an independent checker testing Species 2 corner families on disjoint-union additivity (`C_5 sqcup K_1`, `Cbar_7 sqcup K_1`), `Paley(17)`, and `C_9^2 >= 18`, `C_13^2 >= 39`."),
    ("r2_p6_w16", 2, "Audit protocol: Pod 4 double-method witness auditor", "Build a fast standalone exact verifier (big-int bitmask + chunked Lee distance + maximality + FFT stats) ready to re-verify all Pod 4 Round-2 d=6,7,8 witnesses and CE library at sync."),
    ("r2_p6_w17", 3, "Audit protocol: Pod 5 Round-2 Lean 4 cross-auditor", "Build an independent quick-check script confirming all `runs/round2_agy/pod5_lean/staging/*.lean` files pass `lean`, contain zero `sorry`/`admit`/`native_decide`, and match `#print axioms` output."),
    ("r2_p6_w18", 3, "Independent verification of irrationality of vartheta(C_7)^d", "Write a standalone exact Z[rho] algebraic script verifying Galois conjugates and non-integrality of vartheta(C_7)^d for d=1..20 (plus norm formula)."),
    ("r2_p6_w19", 3, "Independent verification of M(6)>=1118 & M(8)>=12143 benchmarks", "Run independent zero-conflict verification on the repo's exact benchmark records (`d=4:108, d=5:367, d=6:1109/1118, d=7:3670/3686, d=8:12143`) so Round-2 sync has ironclad reference constants."),
    ("r2_p6_w20", 3, "Independent verification of Buckets 1-28 + 29-37 coverage", "Parse `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §2 and §8 and `checks/exclusion_buckets.json`, flagging whether `exclusion_buckets.json` should be updated to 37 buckets."),
    ("r2_p6_w21", 3, "Adversarial scale-disparity SDP test (CLARABEL vs SCS)", "Extend Round 1's `p6_w03` scale-disparity probe to test diagonal equilibration / Ruiz rescaling for `d=4` Terwilliger-sized SDPs, outputting recommended verification tolerances."),
    ("r2_p6_w22", 3, "Automated Gate v8 sweep runner for runs/round2_agy/", "Build a standalone script scanning `runs/round2_agy/` ONLY (never `runs/round1/` or `runs/round2/`), re-running Gate v8 under Python 3.15 on every `manifest.json`, and saving structured JSON."),
    ("r2_p6_w23", 3, "Unified Round-2 AGY sync aggregator script", "Build `runs/round2_agy/pod6_redteam/r2_p6_w23/aggregate_round2_agy.py` scanning `runs/round2_agy/` ONLY, collecting all `submission.json`, `gate_result_sync_r2.json`, Lean audit logs, Pod 4 witness catalog, and Bucket 1-37 + 3-exclusion duplicate flags for `p6_r2_lead`. Dry-run test it."),
]
for aid, wave, title, task in p6_tasks:
    add(aid, "pod6_redteam", "worker", wave, title, task, species="audit")
add("p6_r2_lead", "pod6_redteam", "lead", 99, "Pod 6 Round-2 Hard Sync Barrier (SYNC_02_AGY)", "RUN AT ROUND-2 HARD SYNC BARRIER ONLY via run_sync_r2_workflow.py. Audit all 144 Round-2 AGY submissions and write SYNC_02_AGY.md, SYNC_02_AGY.json, and MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md.")

by_pod: dict[str, int] = {}
for a in agents:
    by_pod[a["pod"]] = by_pod.get(a["pod"], 0) + 1

expected = {
    "pod1_transplant": 24,
    "pod2_vrana": 16,
    "pod3_globald": 28,
    "pod4_witness": 28,
    "pod5_lean": 24,
    "pod6_redteam": 24,
}
assert len(agents) == 144, f"Expected 144, got {len(agents)}"
assert by_pod == expected, f"Expected {expected}, got {by_pod}"
assert len({a["agent_id"] for a in agents}) == 144, "Duplicate agent_id"

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps({"total": len(agents), "by_pod": by_pod, "agents": agents}, indent=2) + "\n", encoding="utf-8")
print(f"Wrote {OUT} with {len(agents)} agents: {by_pod}")
