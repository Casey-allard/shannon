# HISTORICAL BASELINE V2 — Θ(C₇) GRAND BLACKBOARD (Phase 0-A)

**Date:** 2026-12-17 · **Prepared by:** p0-archivist (task-1) · **Status:** reading map; creates no new mathematical claim.

**Purpose.** A fair, mechanism-indexed reading map of the Θ(C₇) archive for every Grand Blackboard v2 expert. It re-categorises the record into the 12 approved categories A–L (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:21-38), gives the recorded status and exact path:line citations for load-bearing claims, and says what is closed and what is live. It is a map, not a ban list: prior hits are diagnostic (AGENTS.md).

**Scope.** Repository archive through 2026-12-17: Stages 1–41, Socratic Steps 1–23, Operation C₇ CRASH Phases 0–5, C7 Discovery Lab, and the 2026-12-17 follow-ups. External OpenAI/math material is p0-oai's deliverable and is not cited here.

**Plan/state anchors.** research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:19-38,76-83 (the "plan"); memory/WORKING_STATE.md (snapshot read 2026-12-17, ~570 lines; line numbers below are for that snapshot — appended updates shift later lines, so search by phrase if the file has grown).

> **Headline.** Certified corridor: 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954. Both Θ(C₇)<ϑ(C₇) and Θ(C₇)=ϑ(C₇) remain open; no corridor movement through 2026-12-17 (docs/REASSESSMENT_2026-12-17.md:4,8,68; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:4,8,82).

## 0. How to use this baseline

### 0.1 Status vocabulary and citation rule

Use exactly these five status words, never silently upgrade one (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:36; research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md:15):

| Status | Meaning in this baseline | What it may support |
|---|---|---|
| **PROVED** | Exact theorem/proof or Lean/exact certificate; quantifier and scope are stated in the claim. | May be used as a premise only inside that scope. |
| **NUMERICAL** | Finite-range computation, numerical SDP bracket, or empirical pass; not an all-n theorem. | Diagnostic evidence; must not be cited as an all-n bound. |
| **CONJECTURE** | A stated target/conjecture, no proof. | A target and kill test, not a premise. |
| **CONDITIONAL** | Proved only under a named hypothesis (e.g. G2). | Inherits the hypothesis; say so whenever cited. |
| **REFUTED** | Claim defeated by counterexample or exact computation. | Record as a closed route under its stated scope. |

"Open" appears only in prose for unattempted/unproved questions; it is not a claim status. A claim may be cited only at its recorded status (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:36). Ranges are inclusive. If a summary file and a primary file differ, cite both and trust the primary audit; if a retraction exists, the retraction wins. The record is explicitly provisional (docs/REASSESSMENT_2026-12-17.md:56). A "closed" family means no theorem in the recorded scope, not that no mechanism can exist.

### 0.2 Recommended reading order (about 25 minutes)

1. This file §1–§2, then your category in §3 and two adjacent categories (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:87 requires a reading packet with adjacency).
2. docs/REASSESSMENT_2026-12-17.md:1-68 — certified state, no-go map, alive list.
3. research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:1-86 and research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:1-24 — the last complete lab.
4. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:1-90 — six load-bearing holes H1–H6; read §4 below for their status.
5. docs/HANDOFF_CLAUDE_STEP19.md:9-118 — corridor, calibration quartet, Step 1–18 ledger, unsealed frontier.
6. memory/WORKING_STATE.md:1-54 for the live state; then search the latest entries by date.
7. A category's "Read first" line and primary anchors (below).
8. For any proposal: run archive_search on both its phrasing and its mathematical primitives (AGENTS.md), then the calibration quartet (scripts/calibration_suite.py:1-11,25-28,135-150,173-200).

### 0.3 One-screen category index (map only; citations are in §3)

| Cat | Topical name (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:23-34) | Closed at baseline (recorded scope) | Live at baseline |
|---|---|---|---|
| **A** | Lower bounds, codes and constructions | finite codes have not cleared C23; pure lattices ~3.21; single-frame jamming; Z4 exact 26 | multi-frame/higher-power G_710/G_bridge900; d=6 non-lattice from 1,092; aperiodic; weighted pentagon; Family 379 Escape B/C (F1) |
| **B** | Asymptotic spectra and spectral graph theory | all named known spectral points ≥ θ; W32.3 locks any candidate; θ-ceiling only d≤4 numerical | new point in Δ(G) inside W32.3; graph-limit spectral points (F1); Li O(C7) full SDP; weighted pentagon (S1) |
| **C** | Tensor, slice-rank and polynomial methods | all-s partition rank / R1 crossing sums; border-minrank; Krein rank-1 handles; fixed-degree void SOS; CLP/Hilbert | strict sub-partition-rank invariant; char≠2 affine Nullstellensatz from 2 ∈ I₆; nonlinear polynomial method |
| **D** | Entropy, information and coupling | P1 finite reduction; CSB; CNA; annealed PL; MH-1; FSθ | LC / C1 (best bet); FP-2; G2; SP; FI-4; nonlinear SDPI never executed (F4) |
| **E** | Convex/SOS/SDP hierarchies | Las₂⁺/signed retired; K2 n=2 gate fails at 1.35e-4; θ-ceiling d≤4 (num.); DNN mixed-LM θ-tight | Conj L∞ / L₂<θ; θ-rank; level-3 type-limit; Gamma3 sparse subcone (F3); growing-degree non-univariate SOS |
| **F** | Algebraic and number-theoretic structure | finite N[C₇] certificates; fixed-field heights/norms; valuation/Galois spectral points | char≠2 affine H_f^C / ξ_f bounds; Hasse-norm NT-1; D_pc / integrality; 7-integrality; Galois-silent classification |
| **G** | Representation theory and finite geometry | naive S⁷/E8/H4/spinor/triality projections; C₇-abelian triality | isotypic block diagonalisation (AG-1: 15,444² block); non-abelian triality; Gamma3 representation reduction (F3) |
| **H** | Geometry and spherical harmonics | Clifford torus embedding; Cohn–Elkies; pairwise-coupled ansatz; H4 feature separation | 3-point Bachoc–Vallentin SDP (finite n≤3); SO(8) recoupling/tensorisation; H4-seeded 33-code tests |
| **I** | Graph products, automorphism, state-space / trellis | 34-state trellis add-ons; state-free J(6,2); ten-square equitable quotient; finite automata attaining θ | new non-translation-invariant state splitting; J(6,2) catalytic lift; weighted/defect quotient; aperiodic state (F1) |
| **J** | Statistical mechanics, free probability, random models | Bethe/TRW/DJPR/Guerra 1-body; Q_Lov; wavefield SA; 1RSB gap/RG tests | genuine 2-replica 1RSB; free-probability / random-matrix imports; cavity beyond tree (F4) |
| **K** | Complexity, algorithms, SAT/CP-SAT, proof theory, formal verification | Lean core corridor; 500M-pair C23 audit; Z4 52/52; SLP 2∈I₆; negative CP-SAT | α(U_lowe_K6); K3 SDP; [13,8]₇ decision; proof complexity is [Idea] only |
| **L** | Calibrations, replication, dead routes | quartet values; large retraction/correction ledger; dead-route registry | mandatory gate for every candidate; re-open only with a new assumption |

## 1. Ground truth (CORE) — cite these numbers everywhere

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| CORE01 | **PROVED** (Lean 4) | Certified corridor: 3258840066218353/10^15 = 3.258840066218353 ≤ Θ(C₇) ≤ ϑ(C₇) = 7cos(π/7)/(1+cos(π/7)) ≈ 3.3176672073940954. The finite lower bound is the d=340 Wave26 record; the upper is Lovász θ. | ShannonC7/Main.lean:181-187; docs/LEAN_VERIFICATION.md:15-16,66; docs/REASSESSMENT_2026-12-17.md:15 |
| CORE02 | **NUMERICAL** (audited) | d=700 C23 checkpoint 3.2588407547461085: 500,650,591 pairs = 258,639,591 side + 242,011,000 terminal, 0 conflicts. | research/05_exact_theta_stages/stage26_theta_c7/synth/cycle23_recovery/CYCLE23_AUDIT_SYNTHESIS.md:13-17; docs/HANDOFF_CLAUDE_STEP19.md:17-18 |
| CORE03 | **PROVED** | θ is cubic: θ³+7θ²−49θ+49=0, second positive conjugate 1.274126679…; α(C₇^⊠n)<θ^n for every finite n, so Θ=θ is never attained at finite n. | docs/REASSESSMENT_2026-12-17.md:17; research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md:108; ShannonC7/CubicBounds.lean:11-13 |
| CORE04 | **PROVED** | Exact small values: α(C₇)=3, α(C₇^⊠2)=10, α(C₇^⊠3)=33 (the last pure-kernel). | docs/LEAN_VERIFICATION.md:74-75; docs/REASSESSMENT_2026-12-17.md:16 |
| CORE05 | **NUMERICAL** | Finite brackets: α(C₇^⊠4) ∈ [108,112] (Tier-II; Lean gives [108,114]); α(C₇^⊠5) ∈ [367,392] (Tier-II; Lean gives [367,399]). | docs/OPEN_PROBLEMS.md:62-64; docs/REASSESSMENT_2026-12-17.md:16 |
| CORE06 | **PROVED** | Equivalent formulations and complement values: Θ(C₇)=lim α(C₇^⊠n)^{1/n}=lim Mmax((R/3.5Z)^n)^{1/n}; Θ(C₇⊠C̄₇)=7; Θ(C̄₇)≥2.056599295491104; Θ_lin(C̄₇)=7^{1/3}. | docs/HANDOFF_CLAUDE_STEP19.md:11-12,19; docs/LEAN_VERIFICATION.md:83,93-94; ShannonC7/Main.lean:594-600 |
| CORE07 | **PROVED** | Calibration quartet (short form): W32.3 complement window; G1 C₅^{⊠2m} + nonlinear keyed-flat C₅^4; G0 ghost + A38-3 random-MIS null; positive control G27 (Θ≤7<9=ϑ). | memory/WORKING_STATE.md:14-18; docs/HANDOFF_CLAUDE_STEP19.md:41-45; scripts/calibration_suite.py:7-10,25-28 |

**State of play.** Both branches remain open: Θ(C₇)<ϑ(C₇) and Θ(C₇)=ϑ(C₇) are both consistent with everything proved (docs/REASSESSMENT_2026-12-17.md:8,68; docs/OPEN_PROBLEMS.md:11-13; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:8,82). Nothing here is a claim that either branch holds.

## 2. Fair comparison: merge aliases, split homonyms

**Rule.** The archive is recategorised by MECHANISM, not chronology (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:21,33-38). Every cross-field review uses the same taxonomy and maps its proposal to at least two categories (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:38). Before a card enters the ledger, its mechanism name must be checked for equivalence to old mechanism names; two labels for the same mathematical mechanism must merge into one canonical row and must not be counted twice. Conversely, one label used for two different objects must be split. The archive's own precedent is the duplication audit in research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:339-378: it found, e.g., that the "new" Galois obstruction, F_c, one-±3 concentration, routing energy and E8/octonion/Hopf ideas were re-labellings of earlier families.

### 2.1 MUST MERGE — same object under different names (worked precedents)

| Alias cluster → merge to canonical anchor | Anchor evidence |
|---|---|
| "Galois obstruction" / R7 / R8 / R8′ / "Galois curve" / Galois-silent C₅ (and C₃, C₉) ← earlier "cubic Galois obstruction", Seminar 2 UB-2, Gen21 W29.1, Stage 36 T1.4, etc. | research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md:91-99,155-176; docs/BREAKTHROUGHS.md:137-154; research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:342 |
| "F_c" / Galois-twisted Lovász / Galois gap γ / J, J′ ← W28.4, Gen13 G38 family | docs/BREAKTHROUGHS.md:171-175; research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:346; memory/WORKING_STATE.md:80 |
| "one-±3 concentration" / Bragg extinction / thin-Bragg / Law M3-D1 / Stage 38 D1-1 ← W20.2, W21.1′, Stage 40 M3-D1 | research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:359; memory/WORKING_STATE.md:36; docs/HANDOFF_CLAUDE_STEP19.md:68 |
| "routing energy" / Γ*=D/a / routing-kernel loss ← Stage 26 ROUTING_ENERGY / anomaly §4.2; only the negative product+joint-kernel answer is new | research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:353; memory/WORKING_STATE.md:67 |
| "E8 / octonion / Hopf / spinor / twistor / geodesic / Penrose" lens ← Cycle 37, Stage 21/26/41 twistor work, frontier_v2 Stage 4–5 | research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:363-369; research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:1-38 |
| tracial / noncommutative / operator-valued / α_tr / Q(ξ)-projection family → canonical "tracial projection family" (Thm 11.1 Fourier-dual equivalence; Thm 16-B1 nonlinear version) | memory/WORKING_STATE.md:206-217; research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:18-21; research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:348-349 |
| R0 identity = "Lovász Fourier defect identity" = θ^n − M = θ^n Q(C) = "out-of-Z_n mass" (bias is a separate statistic) | memory/WORKING_STATE.md:480; docs/BREAKTHROUGHS.md:107-109; docs/REASSESSMENT_2026-12-17.md:35 |
| 3-point Bachoc–Vallentin SDP = 3-point Lasserre SDP = spherical-harmonic 3-point SDP (not "3-point Terwilliger" and not pair-type LP) | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:38-49,102-113; research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:25 |
| FI-4 = fractional-cover block-Marton inequality (not partition block-Marton, not the false weighted-θ Shearer FSθ) | research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:10-21; research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:66-68 |
| Q-Ψ = Delsarte type-LP + OA strength = "strength-blindness" LP (not plain Delsarte LP and not Q(ξ)) | research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md:28-38; memory/WORKING_STATE.md:389 |
| W32.3 = Complement-Sacrifice Window = complement-sacrifice lock | docs/BREAKTHROUGHS.md:68-71; docs/OPEN_PROBLEMS.md:20-25 |

### 2.2 MUST SPLIT — same label, different objects (do not transfer theorems)

| Label | Object 1 | Object 2 (do not merge) | Evidence |
|---|---|---|---|
| θ | Lovász θ(C₇)=3.317667… | **θ-ceiling** (scalar-profile/moving-subspace tightness, d≤4 numerical) | research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:9; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:33-38 |
| θ / τ | Lovász θ | **θ-rank** τ(G)=min exact Lasserre level; also τ(2)=3, τ=(2,3,≥3,≥3) | research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:12; docs/REASSESSMENT_2026-12-17.md:22 |
| rank | partition rank / slice rank on s-tensors | **border-minrank** of C̄₇^{*n}; **fitting rank** (Haemers); **θ-rank**; **matrix rank r** | research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:111; research/06_socratic_steps/socratic_step12_triad/STEP12_TRIAD_SYNTHESIS.md:37-39 |
| C23 | the d=700 C23 code (lower bound 3.2588407547…) | the 23-cycle graph C₂₃ (not the object here) | research/05_exact_theta_stages/stage26_theta_c7/synth/cycle23_recovery/CYCLE23_AUDIT_SYNTHESIS.md:13-17 |
| C1 vs LC vs FP-2 vs CSB | **C1** = 2Var_p(h)+E−Var_q(r) (sufficient Dirichlet truncation) | **LC** = log-concavity of m_n(s) / Φ_n≥0; **FP-2′** = stronger Φ_n≥E_q[a] (conjecture); **CSB** = pointwise strengthening (REFUTED) | research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:5-16; research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:53-66; research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:17-23 |
| S7 | S⁷ = sphere R⁸→S⁷ / SO(8)/Spin(8) harmonic story (Cycle 37, spherical plan) | symmetric group S₇ (no S₇-specific result found); s₇ = 2cos(π/7) is a scalar | research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:4,22-25; research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:29-34 |
| W_s | W_s = I + s·A(C₇) (LC weight matrix; s∈[u₁,.60]) | "W_s product" in research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:31 — **no archived definition found**; flag at G0; do not assume it is the LC W_s | research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:5; research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:31 |
| Q-prefixes | Q-Ψ = Delsarte type-LP/OA strength | Q-Lov = Hubbard–Stratonovich bound; Q(ξ) = Fourier projection; Q(α) = quadratic field | research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md:28-38; memory/WORKING_STATE.md:175,208; memory/WORKING_STATE.md:208 |
| 3-point | 3-point Bachoc–Vallentin/Lasserre moment SDP | 3-point Terwilliger SDP; 3-point Delsarte type-LP; 3-point clique inequalities | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:36-49; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:412-419 |
| DNN / Las / K | DNN = de Klerk–Pasechnik type cone; Las_k = Lasserre level k | K1, K2 = Parrilo SOS levels (not Lasserre levels); Γ₃ = 3-point/third-order object | docs/OPEN_PROBLEMS.md:28; docs/OPEN_PROBLEMS.md:28; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:107-114; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:27-30 |

**Fair-comparison checklist for every new card** (derived from research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:36-38,86-90): (i) name the mathematical object, not the analogy; (ii) state the quantifier (finite n vs all n; C₇-only vs all graphs) and data type; (iii) map to ≥2 of A–L and to one canonical mechanism row, listing all aliases; (iv) run the calibration quartet and archive_search; (v) cite every historical link with file:line and a relation edge (extends / contradicts / equivalent-to / calibrates / requires / refutes); (vi) never compare a finite-n NUMERICAL number to an all-n PROVED bound. The 19th–20th-century names, renamings and imports do not change these requirements.


## 3. Mechanism taxonomy A–L

Each block has the same shape: scope; a claim/object table (status + anchor); closed/live; read-first; archive-search keywords. Claim IDs are local to this baseline (A01…L12). "Closed" = no live theorem inside the recorded scope; it is not a claim that no mechanism exists (see §4).

### A — Lower bounds, codes and constructions

**Scope.** Explicit independent sets/codes, finite-power records and thresholds, lattice/torus packings, weighted constructions, exact finite code closures. Plan category A (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:23).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| A01 | **PROVED** (Lean) | Lean lower endpoint: d=340 Wave26 gives 3258840066218353/10^15 = 3.258840066218353; also α(C₇^⊠20) ≥ 18,184,849,857. | ShannonC7/Main.lean:181-187; docs/LEAN_VERIFICATION.md:66 |
| A02 | **NUMERICAL** (audited) | d=700 C23 checkpoint 3.2588407547461085: 500,650,591 pairs (258,639,591 side + 242,011,000 terminal), 0 conflicts. | research/05_exact_theta_stages/stage26_theta_c7/synth/cycle23_recovery/CYCLE23_AUDIT_SYNTHESIS.md:13-17; docs/HANDOFF_CLAUDE_STEP19.md:17-18 |
| A03 | **PROVED** | Exact α(C₇)=3, α(C₇^⊠2)=10, α(C₇^⊠3)=33; Lean records α(C₇^⊠4)≥108, α(C₇^⊠5)≥367. | docs/LEAN_VERIFICATION.md:74-75; docs/REASSESSMENT_2026-12-17.md:16 |
| A04 | **NUMERICAL** | Brackets: α(C₇^⊠4) ∈ [108,112] (Tier-II; Lean [108,114]); α(C₇^⊠5) ∈ [367,392] (Tier-II; Lean [367,399]). | docs/OPEN_PROBLEMS.md:62-64; docs/REASSESSMENT_2026-12-17.md:16 |
| A05 | **PROVED** | Thresholds to beat C23 at finite d: d5≥368, d6≥1,198, d7≥3,904, d8≥12,721, d10≥135,093. | docs/HANDOFF_CLAUDE_STEP19.md:22-29; docs/OPEN_PROBLEMS.md:49 |
| A06 | **PROVED** (Lean) | Certified ladder: α(C₇^⊠6)≥1,118; α(C₇^⊠7)≥3,674; α(C₇^⊠8)≥12,143; α(C₇^⊠9)≥39,684. (Tier-II record α(C₇^⊠7)≥3,686 is newer than the Lean 3,674.) | research/04_specialized_attacks/stage25_theta_c7/lean_proto/Stage25Records.lean:272-279,718-724; docs/LEAN_VERIFICATION.md:84-85,143; docs/HANDOFF_CLAUDE_STEP19.md:26 |
| A07 | **NUMERICAL** | Continuous-torus lattice records: d=4 105; d=6 1,092 (3.209005, >33²); d=7 3,255; d=8 11,025; d=9 34,125; observed ceiling ≈3.21. | research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:25 |
| A08 | **PROVED** | Thms 1A-1–1A-3: exact L1-box conflict bijection; universal 50% Cayley-lattice drop; exact shifted-floor deletion bound (α(C₇^⊠5)≥349.0600; verified floored MIS 356 on Y₅). | research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:18-21 |
| A09 | **PROVED** | Thm 1B-1: I_tandon(367), X_tandon(367) form 7m-wrapping rigid force chains on 5/5 axes, zero Keller slack; 2-layer slabs and L∞ balls stay near-perfect (ϑ≤k+0.009). | research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:26-28 |
| A10 | **NUMERICAL** | Step 19: ϑ(G₇₁₀)∈[368.510472,368.511006] (5th root 3.260543>C23); ϑ(G₇₁₂)∈[368.88994,368.89043]; α=367 CP-SAT optimal on G₇₁₀/G₇₁₂/G_bridge900. The Step-18 bracket [368.417935,368.703547] is superseded; its 'primal' 368.5398/368.9432 were SCS overshoots. Bridge census scarce ((1,1):6, (2,1):2). | research/06_socratic_steps/socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md:24-26; memory/WORKING_STATE.md:300-303; research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:30-33 |
| A11 | **PROVED** | Weighted-pentagon reduction (Thm D2): Θ_w(P*) ≤ Θ_w(H₆) ≤ 322+Θ_w(Q); P*=C₅[359,19,8,8,348]; ϑ_w(P*)=367.58856; α_w(P*^m)=367, 134,753, 49,475,407 for m=1,2,3. | memory/WORKING_STATE.md:312-318; research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md:77 |
| A12 | **PROVED** | Exact α(Z4_H150_152_4D)=26: all 52/52 normalizer orbits closed at ≥27 (5,929 leaves; SCIP=HiGHS=CP-SAT); closes B₅ classes 150,152 at ≤363<367. | research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:11-13; memory/WORKING_STATE.md:274-276 |
| A13 | **PROVED** | Linear-code cap Θ_lin(C₇)≤7^{3/5}; Θ_lin(C̄₇)=7^{1/3}<Θ(C̄₇) (Lean); Θ_lin(C₇)=7^{1−1/δ}, δ=lim D_±(Z₇^r)/r. | docs/REASSESSMENT_2026-12-17.md:18; docs/BREAKTHROUGHS.md:102-105; memory/WORKING_STATE.md:342-346; ShannonC7/Main.lean:594-600 |
| A14 | **PROVED** | Exactly 980 maximum independent sets of C₇^⊠2, split into 3 symmetry orbits of sizes 392, 392, 196. | research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:47-49 |
| A15 | **REFUTED** | Claim: the baseR5/H₆ quotient ceiling ϑ_w(H₆)^{1/5}=3.259317 is an upper bound for the product route. Refuted by uncompressed G₇₁₀ (Step 19): ϑ(G₇₁₀)^{1/5}=3.260543>C23; α=367 CP-SAT optimal on G₇₁₀/G₇₁₂/G_bridge900. | research/06_socratic_steps/socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md:24-26; memory/WORKING_STATE.md:300-303; docs/HANDOFF_CLAUDE_STEP19.md:108-109 |
| A16 | **CONJECTURE** | Conjecture L: D±(Z₇^r)=⌊5r/2⌋+1 for all r ⇔ α_lin(C₇^n)=7^{⌊3n/5⌋} ⇔ Θ_lin(C₇)=7^{3/5}=3.2141. Exact D± for r=1,2,3,4,6,8; r=5 ([13,8]₇) and r=7 open. | research/06_socratic_steps/socratic_step21_breakthrough/00_REVIEW/STATE_SYNTHESIS.md:113-115; memory/WORKING_STATE.md:346 |

**Closed (recorded scope).** Finite code optimization has not cleared C23; pure continuous-torus lattices jam near ~3.21; single-frame cavities are near-perfect; the baseR5 3.259317 ceiling is refuted; the Z4 route is exact at 26 (research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:22-33; research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:11-13; docs/REASSESSMENT_2026-12-17.md:15-18).

**Live (open, not claims).** (i) multi-frame K≥4 / higher-power m≥3 unions over G_710/G_bridge900; (ii) direct d=6 non-lattice search seeded from Y₆=1,092 toward ≥1,198; (iii) aperiodic/growing-state families; (iv) weighted pentagon P*; (v) plan F1 Family 379 Escape B/C (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:78). **History warning:** F1's old shared-label, shifted-crossing, border-closure and exact-catalyst versions were closed in gen1–gen2 at ≥3.5 (research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md:66-73; research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md:166-172); a reopened F1 must state a new hypothesis. See docs/OPEN_PROBLEMS.md:44-54 and memory/WORKING_STATE.md:292-294.

**Read first.** research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:16-33; docs/OPEN_PROBLEMS.md:41-54; docs/HANDOFF_CLAUDE_STEP19.md:22-29; docs/REASSESSMENT_2026-12-17.md:13-18; for F1 history, research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md:160-201 and research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md:60-73.

**Archive-search keywords.** C23, Wave26Lower, G_710, baseR5, I_tandon, Y6, continuous torus, Dual-Bohr, weighted pentagon, Z4_H150_152_4D, d=700, C7 power.

### B — Asymptotic spectra and spectral graph theory

**Scope.** Lovász/Schrijver θ, Haemers/fractional Haemers, vertex-transitive spectra, asymptotic spectrum Δ(G), complement-sacrifice filters, positive control G27. Plan category B (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:24).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| B01 | **PROVED** (Lean) | ϑ(C₇)=7cos(π/7)/(1+cos(π/7))≈3.3176672073940954 is an upper bound on Θ(C₇); θ(C̄₇)=1+sec(π/7); odd-cycle θ. | docs/LEAN_VERIFICATION.md:34-35; ShannonC7/Main.lean:183-187; docs/REASSESSMENT_2026-12-17.md:15 |
| B02 | **PROVED** (Lean) | Schrijver θ′(C₇^⊠d)=ϑ(C₇)^d for all d; θ′ gives no improvement. | docs/LEAN_VERIFICATION.md:106; docs/REASSESSMENT_2026-12-17.md:20-21 |
| B03 | **PROVED** | Universal-field fractional Haemers: H_f^F(C_{2m+1})=(2m+1)/2, so 3.5 on C₇ for every field F; H_f^F(C̄_{2m+1})=(2m+1)/m. | docs/BREAKTHROUGHS.md:84-86; docs/LEAN_VERIFICATION.md:36; docs/HANDOFF_CLAUDE_STEP19.md:66 |
| B04 | **PROVED** | Positive control G27: α(G27^⊠n)≤(7^n+5^n)/2 (CS41-G27-Inertia); Θ(G27)≤7<9=ϑ(G27); gives α(G27^⊠4)≤1,513. | research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:414-419; docs/HANDOFF_CLAUDE_STEP19.md:45; memory/WORKING_STATE.md:18 |
| B05 | **PROVED** | W32.3: any multiplicative Φ∈Δ(G) with Φ(C₅)=√5 and Φ(C₇)<ϑ(C₇) must satisfy Φ(C̄₇)∈(2.109916264, √5]. | docs/BREAKTHROUGHS.md:68-71; docs/OPEN_PROBLEMS.md:20-25; docs/HANDOFF_CLAUDE_STEP19.md:42 |
| B06 | **PROVED** (Lean) | Complement-sacrifice: any ⊠-submultiplicative Φ with Φ(C₇)<ϑ(C₇) has Φ(C̄₇)>ϑ(C̄₇)≈2.109916264. | docs/BREAKTHROUGHS.md:68-71; docs/LEAN_VERIFICATION.md:92 |
| B07 | **PROVED** | Why Haemers wins on G27: one eigenspace is both the S27 θ-certificate and the rank-7 Picard form −(A−I)/6; C₇ has two non-adjacency classes so its min circulant fitting rank is 5. | docs/BREAKTHROUGHS.md:178-179; memory/WORKING_STATE.md:100-101 |
| B08 | **NUMERICAL** (inventory) | Every named known spectral point is ≥θ on C₇: θ, θ′, fractional Haemers all char., projective rank, fractional clique cover, Vrana-type, Rényi θ_α, Li O, O_p. The list is not proved exhaustive (A5 untested). | docs/REASSESSMENT_2026-12-17.md:20; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:16; docs/HANDOFF_CLAUDE_STEP19.md:65-68 |
| B09 | **PROVED** | Two-face reduction (Zuiddam): Θ(C₇)<θ iff a new f∈Δ(G) has f(C₇)<θ (Face I), or an n-uniform level-≥2 certificate/analysis beats the LP rate (Face II). | docs/REASSESSMENT_2026-12-17.md:19; docs/HANDOFF_CLAUDE_STEP19.md:99-104 |
| B10 | **NUMERICAL** | θ-ceiling for scalar-profile/moving-subspace families is tight at d=2,3,4 only; d≥5 and all-d open; even all-d would not bound Θ. | research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:9; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:33-38; docs/REASSESSMENT_2026-12-17.md:21,30 |
| B11 | **PROVED** | θ is cubic (θ³+7θ²−49θ+49=0) with second positive conjugate 1.2741…; α(C₇^⊠n)<θ^n for every finite n. | docs/REASSESSMENT_2026-12-17.md:17; ShannonC7/CubicBounds.lean:11-13; docs/BREAKTHROUGHS.md:146-147 |
| B12 | **PROVED** | Li's O(C₇)≤4: an explicit 4-dimensional orthonormal representation gives O(C₇)≤4; no 3-dimensional rep found. | research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:12; docs/REASSESSMENT_2026-12-17.md:20 |
| B13 | **NUMERICAL** | Li O(C₇) cheap fits: O_p≈3.5 (Stage-37 F-O); cheap Hermitian fits 5.48–5.80; the full indefinite-S SDP is untested. | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:83; docs/REASSESSMENT_2026-12-17.md:20 |
| B14 | **PROVED** | Sublinear Lovász–Schrijver collapse (Thm S48′): N_+^{k(n),sym}(C₇^⊠n)^{1/n}→ϑ(C₇) for every k(n)=o(n). | docs/BREAKTHROUGHS.md:80-82 |

**Closed (recorded scope).** All listed known spectral points are θ-tight or worse; W32.3 and complement-sacrifice exclude any W32.3-compatible candidate that stays tight on the complement; the familiar scalar/spectral families have no all-n gain (docs/REASSESSMENT_2026-12-17.md:20-21,28-36; docs/BREAKTHROUGHS.md:68-71). Exhaustiveness of the known list is NOT proved (research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:16).

**Live (open, not claims).** Face I: a genuinely new point f∈Δ(G) with f(C₇)<θ, f(C₅)=√5 and f(C̄₇)∈(2.1099,√5] (W32.3); graph-limit spectral points (plan F1; research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md:171-172); weighted-pentagon fixed-type gap (S1; research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md:77); full Li indefinite-S SDP (research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:83). See docs/OPEN_PROBLEMS.md:30-32 and docs/HANDOFF_CLAUDE_STEP19.md:99-114.

**Read first.** docs/REASSESSMENT_2026-12-17.md:13-36; docs/HANDOFF_CLAUDE_STEP19.md:59-114; docs/BREAKTHROUGHS.md:64-97; docs/OPEN_PROBLEMS.md:17-32; research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:339-378 (duplication precedents).

**Archive-search keywords.** Lovasz theta, Schrijver theta, Haemers, fractional Haemers, theta alpha, asymptotic spectrum, complement sacrifice, G27, W32.3, Rényi theta.

### C — Tensor, slice-rank and polynomial methods

**Scope.** Croot–Lev–Pach, slice and partition rank, Strassen/CVZ support functionals, tensor fitting/rank barriers, polynomial method, quantum functionals. Plan category C (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:25).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| C01 | **CONDITIONAL** | On Stage 34 T2.1/T2.2(1): Thm CS41-All-s-PR: for every s≥2, every field, every ⊠-sound s-tensor T of G, minrk_F(G)≤2^{C(s−2,2)}pr_F(T), hence H_f^F(G)≤(1/b)pr, all orders; on C₇ ≥3.5. | research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:25-26,111; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:467 |
| C02 | **CONDITIONAL** | On Stage 34 T2.1/T2.2(1): Thm CS41-Cross-All-s: all OpenAI R1 crossing sums at every s≥2, Steiner topology, field and blowup are ≥H_f^F(G); on C₇ ≥3.5. | research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:230-238,468 |
| C03 | **PROVED** | Class-A closure of all k≥3 Krein J-boosted nuclear norms, pure Hilbert-space O_{π,4}, twistor/Klein-quadric Plücker, k-plane umbrellas, SU(2)/quaternionic θ and H_f^H≡H_f^C. | research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:469-474; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:114 |
| C04 | **PROVED** | Thm A2 border-minrank collapse: underline-minrank_R(C̄_{2k+1}^{*n}) = underline-H_f^C(C̄_{2k+1}^{*n}) = 2^n = α(C̄_{2k+1}^{*n}); projective/border closure sealed. | research/06_socratic_steps/socratic_step12_triad/STEP12_TRIAD_SYNTHESIS.md:37-39; docs/HANDOFF_CLAUDE_STEP19.md:77 |
| C05 | **PROVED** | Thm 10.6: Stanley–Reisner/clique catalecticant functor is a semiring functor and its degree-2d invariant collapses to θ (purity); no gain. | memory/WORKING_STATE.md:198-199; docs/HANDOFF_CLAUDE_STEP19.md:76 |
| C06 | **PROVED** | Prop 10.3: every continuous ⊕-additive, ⊗-multiplicative singular-value functional respecting weak log-majorization is uniquely the ℓ_p norm; closes the single-matrix handle quadrant. | memory/WORKING_STATE.md:196; docs/HANDOFF_CLAUDE_STEP19.md:76 |
| C07 | **PROVED** | Thm 10.2: every rank-1 handle in an indefinite Krein space collapses to ≥ϑ(G) (Weyl interlacing/duality); rank-r handles fail via diagonal blowup. | memory/WORKING_STATE.md:194-196; docs/HANDOFF_CLAUDE_STEP19.md:67 |
| C08 | **PROVED** | Thm 14-3A.2 Krein–Schur product decomposition: α(C₅⊠G27)≤14 via a 5×5 SDP (tight on Gate G1: C₅⊠C₅≤√20). | memory/WORKING_STATE.md:254; research/06_socratic_steps/socratic_step14_triad/STEP14_TRIAD_SYNTHESIS.md:35 |
| C09 | **PROVED** | Thm 2C-1: ΣB_q=2I, det(B_q)=2 gives exact degree-preserving affine isomorphism P_x↔F_y↔W_y↔S_x; fixed-degree Void-W SOS ≡ vertex Las_k; Void-Schrijver snaps to θ⁴ at n=4. | research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:44 |
| C10 | **PROVED** | Thms 2A-1/2A-2: PSD principal-minor/Gurvits/Schatten-θ collapse to ≥ϑ; diagonal-sign-invariant seminorms collapse to the vertex count; OR-product clique trap fails G1; permanent/S₃-immanant non-submultiplicative. | research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:41-42 |
| C11 | **PROVED** | Thms 2B-1/2B-2: beating ϑ needs degree D<0.7584n; CLP gives ρ₇(1/3)=6.1562≫3.5; Alon–Füredi forces deg_{F7}(P)≥2n; C₇^{1..4} Hilbert functions near-generic. | research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:43 |
| C12 | **PROVED** | Thm 14-3A.3: every symmetric fitting matrix of C₇ has p≥4 or (p=3,q≥2), forcing p₂≥13>ϑ₇² at n=2. | memory/WORKING_STATE.md:255 |
| C13 | **PROVED** | Thm 16-3A.2: 15-vertex G_min has minrk_F2=6<7≤minrk_F for all char≠2; a 16,802-node division-free Z[a,b] SLP certifies literal 2∈I₆(M_{G_min}(a,b)). | research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:14-15; memory/WORKING_STATE.md:278 |
| C14 | **PROVED** | Thm 16-3A.1: exact Z[ζ₅] minor-norm GCD of Mergen's char-2 A11 is 2⁴·5¹⁸; p=2 unique unramified drop; minrk_F(C₅^{*3})≥10 all fields. | research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:16; memory/WORKING_STATE.md:279 |
| C15 | **NUMERICAL** | Slice-rank probe 2026-12-17: no linear 3-tensor relation is diagonal on all 980 maximum 10-codes of C₇²; first polynomial nullspace at d=7 gives bounds 36 (n=2) and 120 (n=3) — far above α. | research/07_mechanism_campaigns/c7_discovery_lab/SLICE_RANK_PROBE_2026-12-17.md:7-23 |
| C16 | **PROVED** | Thms 10.4–10.5: exact rational-SOS/Krein-projection identity; Cov(d,t)<0 explains why Las₂(G27³) fails beyond Haemers (exact 3-term SOS for Las₂^{signed}(G27)≤6). | memory/WORKING_STATE.md:200-203 |
| C17 | **PROVED** | On C₅², T(α,β)=αE₀+βE₁+E₂+E₃+E₄ has every 2×2 clique submatrix determinant (α+β+3αβ)/5; at α=(1+√(7/3))/2, β=(1−√(7/3))/2 this is 0. In char 2, 3≡1 unlocks G₁,G₂ (21 on C₅⁴, 87 on C₅⁶ and C̄₇⁶); over C, 0 of 2,300 triples collapse. | memory/WORKING_STATE.md:140 |

**Closed (recorded scope).** All ⊠-sound s-tensor partition ranks and R1 crossing sums (all orders, all fields, all blowups); border-minrank/projective closure; rank-1 Krein handles; weak-log-majorization single-matrix functionals; Stanley–Reisner catalecticant; PSD principal-minor/Gurvits/Schatten-θ; fixed-degree Void-W SOS; CLP/Alon–Tarsi/Hilbert lanes; naive 3-tensor polynomial method (docs/OPEN_PROBLEMS.md:28,31-32; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:25-26,111-114; research/06_socratic_steps/socratic_step12_triad/STEP12_TRIAD_SYNTHESIS.md:37-39; research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:41-44; research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:51-53).

**Live (open, not claims).** Strictly sub-partition-rank border tensor invariant (border subrank Q̃<pr̃) or non-crossing-sum F_S(T); char≠2 affine pole-excluding Nullstellensatz built from the 2∈I₆ prototype; genuinely nonlinear polynomial method (not linear-relation CLP); exponential-degree global void exclusion (docs/OPEN_PROBLEMS.md:31-32; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:111; research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:14-16).

**Read first.** research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:23-30,107-114; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:230-238,463-479; research/06_socratic_steps/socratic_step12_triad/STEP12_TRIAD_SYNTHESIS.md:33-44; research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:37-58; research/07_mechanism_campaigns/c7_discovery_lab/SLICE_RANK_PROBE_2026-12-17.md:1-31.

**Archive-search keywords.** partition rank, slice rank, Croot-Lev-Pach, Alon-Tarsi, CVZ, Strassen, support functional, border rank, minrank, catalecticant, Krein, Nullstellensatz, SLP.


### D — Entropy, information and coupling bounds

**Scope.** LC/log-concavity of m_n(s), Φ_n, Θ_n, C₁, FP-2, entropy gap, coupling, SP, fractional-cover Marton, entropy inequalities. Plan category D (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:26).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| D01 | **CONJECTURE** | LC: m_n(s) is log-concave on [u₁,.60] (equivalently Φ_n≥0; (log m_n)″=−Φ_n/s²). No counterexample at n≤5 (and product n=7). | research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:11,28; docs/REASSESSMENT_2026-12-17.md:43-47 |
| D02 | **REFUTED** | P1 block saturation: fails on (.595688,1]; at s=.60, n=3 a 33-code branch gives .02860464 < m₁m₂=.02862346; Δ₃(.60)=.132092, s_c=.5956882059. | research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:8-10; docs/REASSESSMENT_2026-12-17.md:46 |
| D03 | **PROVED** | Exact averaged identity Θ_n = E + Var_p(h) − E_q[Var_q(a given X)] = 2Var_p(h) − (Var−E). | research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:23; research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:11-12 |
| D04 | **CONJECTURE** | C₁ := 2Var_p(h)+E−Var_q(r) ≥ 0 for every KKT minimiser (sufficient for LC); C₁/Θ ∈ [1.24,2.48] over the ten Phase-5 rows. | research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:7-16; research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:64-66 |
| D05 | **CONDITIONAL** | On the recorded rational n=2 branch, C1(s)=P/Q>0 on [u₁,.60]: degrees 54/54 (S21) and 38/38 (S20), exact Sturm 0 roots; conditional on G2. | research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:11-15,38-40; research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:24; memory/WORKING_STATE.md:558-564 |
| D06 | **REFUTED** | MH-1 claim (if no consistent family q_k exists then Θ<θ) is refuted/vacuous: q_k=uniform^{⊗k} is exchangeable, deletion-consistent and in P_k for every k (vertex-transitive uniform-in-S); no finite-k inconsistency can prove Θ<θ. | research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:7-15; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:11 |
| D07 | **REFUTED** | CSB pointwise conditional self-bounding Var(a given X)≤h+(h−E)² fails: min slack −1.37, −1.86, −.457, −.454 (136/1438, 293/1168, 19/66, 17/56 violations). | research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:17-23; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:12 |
| D08 | **REFUTED** | Conditional negative dependence (CNA) and conditional real-rootedness fail (n=5 sparse500; non-real conditional roots 12/20). | research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:25-27 |
| D09 | **REFUTED** | Annealed/Prékopa–Leindler lift of LC fails at n=1; Arikan's 1993 list bound does not apply (C7 edge channel is 1-uniform, k=1 gives 3.5). | research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:33-39 |
| D10 | **NUMERICAL** | Corrected FP-2 (β-curvature) Φ_n≥E_q[a] passes all 10 Phase-5 rows and n=3 33-code .60/.62 (Φ=3.179799649 vs E=.433376298; 1.709597949 vs .364637491). | research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:53-62; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:15 |
| D11 | **NUMERICAL** | FI-4 fractional-cover block-Marton passes after RT2 correction: 33-code margin +.03489785; 3 orbits pass; n=4 108-code α=1/3 margin +.108763; θ-strength only. | research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:10-21; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:13 |
| D12 | **REFUTED** | Weighted-θ Shearer strengthening FSθ (natural proof route for FI-4) fails at n=2 (5/12) and n=3 (2/2) under SCS. | research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:66-68 |
| D13 | **PROVED** | R0 identity: θ^n−M=θ^n Q(C); exact Fourier defect and out-of-Z_n mass; bias is a separate statistic (d=2 only; d=3 kills the uniform bias dichotomy). | memory/WORKING_STATE.md:480; docs/REASSESSMENT_2026-12-17.md:35 |

**Closed (recorded scope).** P1 finite reduction; CSB pointwise strengthening; CNA/real-rootedness; annealed PL; MH-1 exchangeable consistency; weighted-θ Shearer; Arikan list bound (research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:7-39,66-68; research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:8-16). Bias-only separators are d=2-only (docs/REASSESSMENT_2026-12-17.md:35).

**Live (open, not claims).** LC (direct all-n proof with non-product minimisers); C1; corrected FP-2; **G2** n=2 global optimality (K2 dual .09312228 vs candidate .09325707, gap 1.35e−4; research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:14-18; research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:24,29); **SP** uniform entropy floor Δ_n(s₀)≥c (research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:10; docs/REASSESSMENT_2026-12-17.md:47); FI-4; nonlinear SDPI/entropy-power never executed (research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:46-50); plan F4 free-probability/spin-glass/cavity (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:81). The route P1⇒LC is lost; the surviving implication chain is δ≤2Var_p(h) ⇒ CS⇒LC (research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:11-12).

**Read first.** research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:1-24; research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:1-49; research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:1-33; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:10-18; research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:7-39,66-68; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:46-50; docs/REASSESSMENT_2026-12-17.md:43-47.

**Archive-search keywords.** log-concavity, LC, Phi_n, Theta_n, C1, Dirichlet, FP-2, CSB, MH-1, exchangeable consistency, SP, entropy gap, coupling constant, block-Marton, FI-4, Shearer.

### E — Convex/SOS/SDP hierarchies

**Scope.** DNN, K1/K2 Parrilo levels, Lasserre levels, Γ₃, θ-ceiling, θ-rank, symmetry reduction and exact certificates. Plan category E (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:27).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| E01 | **PROVED** | A41-1 closed: L₂∈[3.27208497, θ] unconditionally; τ=(2,3,≥3,≥3) for n=1..4 (τ(2)=3 numerically); τ(3) blocked by a 15,444² block. | research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:21-25; docs/REASSESSMENT_2026-12-17.md:22,48 |
| E02 | **PROVED** | A41-4: L∞⁺(C₇)≥3.2721>C23 and L∞^signed(G27)≥7.30987>7; fixed-level Las₂⁺ and signed are supermultiplicative and retired (conditional earlier on A41-1, now closed). | research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:27-30,112; docs/REASSESSMENT_2026-12-17.md:22 |
| E03 | **NUMERICAL** | K2 fails to close the n=2 gate at s=.60: dual bound .09312228 vs candidate .093257070, gap 1.35e−4; chain DNN .090851972→K1 .092765171→K2 .09312228→candidate. | research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:6-19; memory/WORKING_STATE.md:522 |
| E04 | **PROVED** | AG-1 θ-rank lemma: τ(G)=min exact Lasserre level; if τ(C₇^n)≤T infinitely often then Θ=L_T; any Θ<θ proof forces τ(n)→∞; τ(n)=2 infinitely often ⇒ Θ=L₂≥3.272085. | research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:12; docs/REASSESSMENT_2026-12-17.md:22,48 |
| E05 | **CONJECTURE** | Conj L∞: L_t=lim Las_t(C₇^n)^{1/n}=θ for every fixed t. Fixed-level Lasserre is NOT closed; only finite data are available. | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:24-31; docs/REASSESSMENT_2026-12-17.md:31 |
| E06 | **NUMERICAL** | θ-ceiling: scalar-profile/moving-subspace families are θ-tight at d=2,3,4 (d=4: 35-type LP=θ⁴; 2-vertex DNN cert); d≥5 and all-d open. | research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:9; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:33-38; docs/REASSESSMENT_2026-12-17.md:21,30 |
| E07 | **PROVED** | DNN cone is θ-tight for the mixed-LM family (CT-A): λ_DNN(M_{d,k})≤θ^{−d} for all d,k; equality d≤2; “one cone, three ceilings”. | memory/WORKING_STATE.md:434; docs/REASSESSMENT_2026-12-17.md:30,37 |
| E08 | **PROVED** | Lemma S41-1: finite Las_t data cannot settle Conj L∞ (same finite values admit supermultiplicative extensions with different limits). | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:28; research/05_exact_theta_stages/stage39_residual_frontier/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT_S39.md:47 |
| E09 | **PROVED** | Las₂⁺ and Las₂^signed are ⊠-supermultiplicative. | research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:28-29 |
| E10 | **CONJECTURE** | AG-1 level-3 type-limit SDP target L₃<θ: n=3 has 20 χ-orbits, 65 isotypic blocks, largest 15,444²; D7≀S3 type-LP calibration =θ³; exact value still open. | research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:70-79; research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:13 |
| E11 | **PROVED** | Thm 14.1 one-sided Huber-L² duality and its noncommuting lift; Thm 15.1 scale-free version; exact tensor-multiplicative on M_H5^t. | memory/WORKING_STATE.md:245-247,257,260-261 |
| E12 | **PROVED** | Thm 16-B1: Core-Sum identity, Gibbs law and C_q^⊠k Schrijver primal generalise to arbitrary nonlinear independent sets AND all noncommuting tracial projection families (Gate G1 keyed-flat C₅⁴ passes). | research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:18-19 |
| E13 | **PROVED** | Thm 2C-1 fixed-degree Void-W SOS is exactly vertex Las_k; Void-Schrijver snaps to θ⁴ at n=4 (cross-ref C09). | research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:44 |

**Closed (recorded scope).** Fixed-level Las₂⁺/signed (A41-4); univariate fixed-matrix Chebyshev SOS at degree c·n; θ-ceiling d≤4 numerically; DNN mixed-LM; full K2 does not close the n=2 gate (research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:6-19); finite-data attempts to decide Conj L∞ (E08). The large “fixed-level Lasserre is closed” reading is explicitly NOT established: Conj L∞ is open (research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:24-31).

**Live (open, not claims).** Conj L∞; any L_t<θ; θ-rank τ(3) (15,444² block) and a uniform τ bound; AG-1 level-3 type-limit SDP (423-dim χ=0 block); Γ₃ restricted symmetry (plan F3; orbit counts are plan-stated, see §5); growing-degree non-univariate SOS; K2 gap; K3; L₂<θ (docs/REASSESSMENT_2026-12-17.md:22,48; docs/OPEN_PROBLEMS.md:30-32; research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:79-80).

**Read first.** research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:21-35,107-114; research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:1-25; research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:7-20; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:24-44; docs/REASSESSMENT_2026-12-17.md:17-23,27-38; research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:70-79.

**Archive-search keywords.** DNN, K1, K2, Parrilo, Lasserre, Las2, Las3, theta-ceiling, theta-rank, Γ3, Gamma3, Schrijver, Chebyshev, Huber-L2, false SOS.


### F — Algebraic and number-theoretic structure

**Scope.** Cyclotomic fields Q(ζ₇), Galois conjugates, characteristic/minimal polynomials, invariants, integrality, Hasse norms, valuations and the linear-code arithmetic. Plan category F (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:28).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| F01 | **PROVED** | θ is cubic (θ³+7θ²−49θ+49=0) with conjugates 3.317667, 1.2741267, −11.5917939 and trace −7, norm −49; θ(C₇)θ(C̄₇)=7. | ShannonC7/CubicBounds.lean:11-13; docs/REASSESSMENT_2026-12-17.md:17; docs/BREAKTHROUGHS.md:146-147 |
| F02 | **PROVED** | Theorem R7: every ϑ-tight true relation A⊠L≤A⊠R (L,R in ℕ[C₇], A vertex-transitive) is trivial; no finite ℕ[C₇] certificate of Θ=ϑ. Theorem R8: no finite vertex-transitive Galois-curve relation family certifies Θ=ϑ. | research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md:91-99,155-176; docs/BREAKTHROUGHS.md:146-154 |
| F03 | **PROVED** | Among odd cycles, exactly C₃, C₅ and C₉ are Galois-silent; C₇, C₁₁, C₁₃, … are obstructed. | docs/BREAKTHROUGHS.md:152-154 |
| F04 | **PROVED** | Theorem BD: Θ(C₇)<ϑ(C₇) implies a monotone ϑ-derivation with D(C₇)<0 on all graphs (Vrana-path derivative). | docs/BREAKTHROUGHS.md:166-170 |
| F05 | **PROVED** | R9 (Galois entropy J, monotone ϑ-derivation) and R10 (Galois affinity Φ_s exact curve, closes second-order cuts under R9 support); R11/R12 conditional multiplicity. | docs/BREAKTHROUGHS.md:161-164; research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md:415,518-582 |
| F06 | **PROVED** | Galois-twisted Lovász F_c is consistent with every recorded relation for c≤0.018694 (C23 binding); no shortcut via PSD/Galois transfer. | docs/BREAKTHROUGHS.md:171-175; memory/WORKING_STATE.md:80 |
| F07 | **PROVED** | Char-2 separation: H_f^{F16}(C̄₇^{*8})≤365<392.76=ϑ(C̄₇^{*8}) and H_f^{F16}(C₅^{*8})≤365; H_f^{F16}(C̄₇^{*6})≤87. | memory/WORKING_STATE.md:225; docs/HANDOFF_CLAUDE_STEP19.md:68 |
| F08 | **PROVED** | Exact Z[ζ₇] norm on C̄₇^{*2}: N(det)=2⁶·7⁸; char-2 has 258 exact 6-term circulants, char-0 has none (min complex circulant rank 7). | memory/WORKING_STATE.md:213-214 |
| F09 | **PROVED** | D_pc(7,2)=10 (CP-SAT over 854 Galois triples); D_int(7,2)=10=α; D_int(7,3)∈{35,36}; D_pc(7,3)∈{33..36}; D_pc supermultiplicative, L_pc∈[Θ,θ]. | memory/WORKING_STATE.md:465,491,502; docs/REASSESSMENT_2026-12-17.md:33 |
| F10 | **REFUTED** | Height/norm gap on the R0 defect has the wrong exponent: 3.65 vs 1.20 needed. | research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:29-31 |
| F11 | **NUMERICAL** | NT-1 Hasse-norm: optimal n=2 face has dimension 8 (not 28); Galois-covariant HN LP feasible at M=11; rational α infeasible; local norm filter unvalidated; no admissible point. | research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:63; research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:25-35 |
| F12 | **CONJECTURE** | Open dual door: a char≠2 affine pole-excluding bound on H_f^C(C̄₇^{*n})/ξ_f(C̄₇^{*n}) exploiting det(B₇)=2, starting from 2∈I₆ (Thm 16-3A.2). | docs/OPEN_PROBLEMS.md:31; docs/HANDOFF_CLAUDE_STEP19.md:100-103 |
| F13 | **NUMERICAL** | char-7 7-integrality remains unresolved; char-7 D1 at n=3 negative; fixed-field arithmetic/heights/valuations are closed. | memory/WORKING_STATE.md:390,423; docs/REASSESSMENT_2026-12-17.md:33 |
| F14 | **NUMERICAL** | Field position of C1: u₁ and θ lie in Q(2cos π/7); C1(u₁)=.300422250293… has conjugates .300422, .735960, −7,749,652.46 — positivity is not Galois-invariant; no norm/trace sign descent. | research/07_mechanism_campaigns/c7_discovery_lab/GALOIS_C1_CROSS_POLLINATION_2026-12-17.md:7-19 |
| F15 | **PROVED** | C₉ escapes both obstructions killing C₇ (minimal polynomial y³+27y²−81y−243; tight-fill LP feasible), but needs 2-dim compressions; C₃/C₅/C₉ Galois-silent dichotomy is speculative. | docs/BREAKTHROUGHS.md:187-191 |

**Closed (recorded scope).** Finite vertex-transitive/ℕ[C₇] certificates (R7/R8); fixed-field arithmetic, heights, valuations, 7-adic/char-7 families; valuation-weighted Smith–Haemers; Galois-symmetric rank-type functionals (research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:342-346; docs/REASSESSMENT_2026-12-17.md:33; docs/BREAKTHROUGHS.md:137-175).

**Live (open, not claims).** Char≠2 affine pole-excluding H_f^C/ξ_f (det B₇=2, 2∈I₆ prototype); NT-1 Hasse norm; D_pc limit and integrality gap (D_pc(7,3) and D_int(7,3) undecided); 7-integrality; H_f^{F16} char-2 lane; plan F5 non-SDP proof systems (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:82; docs/OPEN_PROBLEMS.md:31; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:78).

**Read first.** docs/BREAKTHROUGHS.md:131-191; research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md:91-176,415-582; memory/WORKING_STATE.md:60-95,206-225; docs/REASSESSMENT_2026-12-17.md:33; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:14,63; research/07_mechanism_campaigns/c7_discovery_lab/GALOIS_C1_CROSS_POLLINATION_2026-12-17.md.

**Archive-search keywords.** Galois, R7, R8, conjugate, cyclotomic, ζ7, Hasse norm, integrality, D_pc, D_int, 7-integrality, char-7, valuation.

### G — Representation theory and finite geometry

**Scope.** Wreath-product/isotypic representation theory (D₇≀Sₙ, Bₙ, S₃), S⁷/R⁸, E₈/H₄ root systems, spinor/triality, finite geometry (Fano/G₂/octonion), association schemes. Plan category G (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:29).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| G01 | **PROVED** | Level-3 n=3 symmetry data: K=15,444 translation states, 20 χ-orbits, 65 isotypic blocks, largest 15,444²; D₇≀S₃ independent-set orbit counts 1,16,406,22,248 for sizes 1–4. | research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:72 |
| G02 | **NUMERICAL** | B₃-isotypic block diagonalisation of the 317-dim n=3 3-point SDP: 10 blocks [1,66,36,4,51,36,16,81,9,17]; n=2 10.259447586; n=3 35.1275096197 (SCS 35.12752024). | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:102-113 |
| G03 | **NUMERICAL** | Tracial NC n=4 symmetry reduction: 3,192 vars, 38 blocks (19+19), svec 20,072; n=2 10.30137002, n=3 35.24365523; n=4 valid point 121.14885761. | memory/WORKING_STATE.md:421,466; research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:11 |
| G04 | **NUMERICAL** | DualNPA₂^{tr} via B₃-Wedderburn beats primal tracial NC: 10.2106<10.3014 on C₇², 4.1032<4.1280 on (C̄₇)²; 10-irrep B₃ Anchored1.5 35.2437 on C₇³, 8.9815 on (C̄₇)³. | research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:21 |
| G05 | **PROVED** | Spinor/triality: natural 7-cycle SO(8) has 8s=8c character multisets; all-four-plane order-7 types can be chiral; C₇ abelian ⇒ triality only permutes multiplicity spaces, no new C₇-only invariant; no spinor moment SDP built. | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:53-64,72-77 |
| G06 | **NUMERICAL** | H₄ projection tests: three views degree-2 give 45 columns rank 40 and inject 343/343; adjacency is not separated (distance ranges overlap); 4 views raise NN adjacency to 100% but no threshold/certificate. | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:80-92 |
| G07 | **NUMERICAL** | E₈→H₄ projection in Z₇⁴ gives 49 (2.645751); octonion similarity N=11 exact parity obstruction (3/11<2/7<4/11); 0/1200 shears pass λ∞≥2/7. | research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:32-34 |
| G08 | **NUMERICAL** | G₂/Fano/Cl(0,7) 3-tensors and circulants saturate 7.000000 on C₇; C̄₇ Tucker (3,3,3) F(1/3)=3.000000; no beat of θ or Haemers. | research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:27-30 |
| G09 | **NUMERICAL** | Clifford torus T⁴↪S⁷ fails inner-product monotonicity: adjacent 0.623490 < nonadjacent 0.694370; standard spherical bound does not apply. | research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:23 |
| G10 | **PROVED** | Thm 16-B3: over F₇ exhaustive B&B gives max 2D core-free weight .397359 < .554958=β₀, forcing dim span(∂₁⁺(j))≥3 at every coordinate of an ε=0 linear code. | research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:20 |
| G11 | **PROVED** | D₇≀Sₙ is the translation symmetry group used for all type/orbit reductions; no S₇-symmetric (symmetric group on 7 letters) theorem was found in the archive — the plan's "S7" is the sphere/Spin(8) lane (see §2). | research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:72; research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:29-34 |
| G12 | **PROVED** | Exact Krein-signature odd-cycle theorem: for strictly J-positive-definite J-orthogonal subspaces in R^{p,q}, O_Krein(C_{2k+1};p,q) ≤ kp+(k−1)q; exact at k=2 with a 5-vector R^{2,1} witness; yields α(C₅⊠G27)≤13, α(C₇⊠G27)≤20<21, α(C₅²⊠G27)≤32<33. | memory/WORKING_STATE.md:115 |

**Closed (recorded scope).** Naive representation-theoretic projections tested so far (E₈/H₄/spinor/triality, Fano/G₂/octonion, Clifford torus) give no bound; C₇-abelian triality supplies no new invariant; H₄ features are injective but not adjacency-separating; S₇-specific route absent (research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:23-34; research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:53-92,109-114).

**Live (open, not claims).** Level-3 type-limit SDP (AG-1) and its 15,444² isotypic block / 423-dim χ=0 block; Γ₃ restricted symmetry reductions (plan F3); non-abelian Spin(8)-triality coupling compatible with adjacency is not constructed (research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:62-77); spinor-valued moment SDP untested (research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:58); B₃-block n≥3 3-point SDP; H₄-seeded 33-code tests (research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:80-92); isotypic block diagonalisation of tracial n=4.

**Read first.** research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:70-79; research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:27-113; research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:1-38; research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:14-21; memory/WORKING_STATE.md:418-425.

**Archive-search keywords.** representation, isotypic, D7 wr S3, B3, spinor, triality, E8, H4, icosian, Fano, G2, octonion, association scheme, 15444.


### H — Geometry and spherical harmonics

**Scope.** Cycle 37 geometry, three-point Bachoc–Vallentin / spherical-harmonic SDP, spherical designs, H₄ projections, R⁸→S⁷ / Clifford torus, twistor/geodesic ideas. Plan category H (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:30).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| H01 | **NUMERICAL** | Cycle 37 three-point Bachoc–Vallentin/Lasserre SDP on C₇² gives 10.259448 (rate 3.203037), exact on C₅=2 and C₇=3; finite-n only. | research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:25; research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:9 |
| H02 | **NUMERICAL** | B₃-isotypic n=3 3-point SDP: 35.12750962 (CLARABEL), 35.12752024 (SCS), cube root 3.275034; not multiplicative: v₃/v₂^{3/2}=1.06896; relative gain shrinks (0.93209 θ² → 0.96194 θ³). | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:106-114 |
| H03 | **NUMERICAL** | Shift equalities are load-bearing: no-symmetry n=2 gives 10.63327085; keeping the 594 shift equalities and dropping B₂ recovers 10.25944758; B₂ equalities are redundant. | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:38-49 |
| H04 | **NUMERICAL** | n=3 full 317×317 SDP builds hit 26 GB (no-sym) and 55.8 GB (shift-only) before kill; orbit quotient 563 vars; B₃ blocks [1,66,36,4,51,36,16,81,9,17] gave first value; orbit-only 317-block still OOM. | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:39-41,50,97-99 |
| H05 | **NUMERICAL** | Cohn–Elkies B_k stays at θ: 3.317667 (k=1), 3.317863 (k=2), 3.320027 (k=3); pairwise-coupled ansatz fails Gate G3 (eps_safe=0; dual coeffs O(1/k²)). | research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:24; research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:7-9 |
| H06 | **NUMERICAL** | H₄ projection test: three views degree-2 inject 343/343 (45 columns, rank 40), but adjacency distances overlap; four views give 100% nearest-neighbour adjacency and still no threshold/certificate. | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:80-92 (also G06) |
| H07 | **PROVED** | Harmonic dimensions on S⁷: H1=8, H2=35, H3=112, H4=294; natural C₇ order-7 subgroup restricts H2 to 5 regular C₇ reps (dim 35), H3 to 16 regular reps (dim 112); all order-7 types supply all irreps. | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:29-34 |
| H08 | **NUMERICAL** | “35/112 dimension” link is numerology so far: the C₇³ 33-code has trivial translation stabilizer and non-uniform histograms; no map to H2(S⁷) is constructed. | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:15-21 |
| H09 | **PROVED** | Twistor/Plücker, k-plane umbrellas, SU(2)/quaternionic phases are Class-A closed; the twistor/geodesic history adds no live bound. | research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:114; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:473-474; research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:368 |
| H10 | **PROVED** | Twisted C₁₄ double-cover analogue is closed: τ-invariant θ on C₁₄=7, quotient-consistent SDP returns 2θ(C₇), twisted Fourier modes are orthogonal to τ-invariant vectors. | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:75 |
| H11 | **NUMERICAL** | The 3-point SDP improves on θ relatively less at n=3 than n=2 (0.93209 θ² vs 0.96194 θ³), so no all-n mechanism is evidenced; recommendation: do not chase n=4 without a multiplicative construction. | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:112-114 |

**Closed (recorded scope).** Clifford torus embedding (inner-product monotonicity fails); Cohn–Elkies B_k; pairwise-coupled ansatz; H₄ feature-separation; spinor/triality; twisted C₁₄; twistor/Plücker (research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:23-34; research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:53-92; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:114).

**Live (open, not claims).** 3-point Bachoc–Vallentin SDP finite values; SO(8) recoupling/tensorisation of its moment matrix (direction 2); H₄-seeded 33-code tests; B₃ isotypic block diagonalisation; spinor-valued moment SDP (research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:13-15,58,77,109-114).

**Read first.** research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:1-114; research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:1-38; research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:368-369.

**Archive-search keywords.** spherical harmonics, Bachoc-Vallentin, 3-point SDP, S7, R8, Clifford torus, H4 projection, harmonic, Cohn-Elkies, spherical design, twistor, geodesic.

### I — Graph products, automorphism, state-space/trellis and structural graph theory

**Scope.** Strong products, automorphism groups, equitable partitions/quotients, state-space/trellis automata, bubbling, ten-square, shifts, finite-state barriers. Plan category I (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:31).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| I01 | **PROVED** (Lean) | NonPerron: because the θ cubic has a conjugate λ₃≈−11.59 of larger modulus, θ^d is never a Perron number (d>0); no finite nonnegative integer transfer matrix / 2-state SFT attains θ^d. | docs/BREAKTHROUGHS.md:95-96; docs/LEAN_VERIFICATION.md:101; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:59-63 |
| I02 | **PROVED** | NonPerron scope: it excludes only a single finite automaton whose growth rate exactly equals θ; it says nothing about sup_n α(C₇^n)^{1/n}, which Fekete approaches by some sequence. | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:59-63 |
| I03 | **PROVED** | Bubble trellis: the state-free 2-of-6 chord channel is J(6,2), degree 8, spectrum 8,2⁵,−2⁹, α=θ=3; degenerate stateful lift has ρ=2; Stage-17 trellises reach 3.21446795 (34-state) at best. | research/07_mechanism_campaigns/c7_discovery_lab/BUBBLE_TRELLIS_PROBE_2026-12-17.md:5-13 |
| I04 | **PROVED** | Chord-debt surgery: no one-edge (8,092 candidates), one-new-state detour (1,666) or short new root path is sound and raises ρ. J(6,2) catalytic set size 45 has ρ=3; Perron-reweighted CP-SAT returns size 45 ρ=3. | research/07_mechanism_campaigns/c7_discovery_lab/BUBBLE_CHORD_DEBT_SURGERY_2026-12-17.md:7-32 |
| I05 | **REFUTED** | Claim: the literal ten-square layout admits an equitable 10-class quotient (and so do all maximum 10-code orbits). Refuted: no equitable completion on all 3 orbits (CP-SAT INFEASIBLE); weighted quotient top 25.999 (not 24); defect minima 99/99/93; no exact lumping. | research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:25-30,47-58 |
| I06 | **PROVED** | Coarsest equitable refinement from 10 block colours + 1 hole colour is discrete after one WL round (49 colours); support graph irregular (top 4.447, not 6). | research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:27-33 |
| I07 | **PROVED** | C₇^5/Z₇ shift quotients and compressed 5D monoids cap ≤3.2593; periodic finite-state primals are closed. | memory/WORKING_STATE.md:38-40; docs/REASSESSMENT_2026-12-17.md:18 |
| I08 | **PROVED** | The exact C₇² maximum configurations are 980 sets, 3 orbits (392,392,196); the displayed ten-square code is orbit 0. | research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:47-49; (also A14) |
| I09 | **PROVED** | Automorphism/type reductions: the translation symmetry is D₇≀Sₙ; all type/orbit counts in §G use it. No archive definition of a “W_s product” was found — the only archived W_s is the LC matrix I+sA(C₇), so the research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:31 label must be defined at G0. | research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:72; research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:5 |

**Closed (recorded scope).** 34-state trellis add-ons; state-free J(6,2); literal ten-square/equitable-quotient route for all 980 maximum codes; finite automata attaining θ exactly; C₇^5/Z₇ shift quotients (research/07_mechanism_campaigns/c7_discovery_lab/BUBBLE_TRELLIS_PROBE_2026-12-17.md:13-15; research/07_mechanism_campaigns/c7_discovery_lab/BUBBLE_CHORD_DEBT_SURGERY_2026-12-17.md:13-32; research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:39-50; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:59-63).

**Live (open, not claims).** New non-translation-invariant state splitting / deferred-conflict memory; J(6,2) catalytic lift or state deletion; weighted/defect-budget quotient SDP; aperiodic/growing-state families (F1); define the plan's W_s product (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:78-82; research/07_mechanism_campaigns/c7_discovery_lab/BUBBLE_TRELLIS_PROBE_2026-12-17.md:13-15; research/07_mechanism_campaigns/c7_discovery_lab/BUBBLE_CHORD_DEBT_SURGERY_2026-12-17.md:26-32; research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:39-41,58).

**Read first.** research/07_mechanism_campaigns/c7_discovery_lab/BUBBLE_TRELLIS_PROBE_2026-12-17.md:1-15; research/07_mechanism_campaigns/c7_discovery_lab/BUBBLE_CHORD_DEBT_SURGERY_2026-12-17.md:1-33; research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:1-61; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:59-63; memory/WORKING_STATE.md:38-40.

**Archive-search keywords.** trellis, automaton, bubble, chord, J(6,2), ten-square, equitable partition, quotient graph, strong product, automorphism, D7 wr Sn, shift quotient, NonPerron.

### J — Statistical mechanics, free probability and random models

**Scope.** Hard-core/coating, spin glass, 1RSB, cavity/Bethe/TRW, Guerra, random models, random matrices, free probability, RG. Plan category J (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:32).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| J01 | **PROVED** | D7-1: RS Bethe free energy underestimates the true free energy by an exponential factor (0.716^n on C₇; Bethe crosses below the true lower bound at n≈8); 1RSB on the tree only worsens it. | research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D7_HIGH_FUGACITY_CAVITY_L3.md:46-63 |
| J02 | **PROVED** | D7-2: block-Shearer/strip TRW → 3.5 (C₇) for every fixed block; 1-ball DJPR occupancy ceiling → 4.6667^n; deterministic 1-body Guerra/Hubbard–Stratonovich interpolation collapses exactly to Lovász θ. | research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D7_HIGH_FUGACITY_CAVITY_L3.md:65-73 |
| J03 | **PROVED** | Q_Lov (Lovász–Hubbard–Stratonovich Casimir bound) → θ asymptotically for every vertex-transitive graph via uniform random subsets of size ½θ^n: its exponential rate equals θ. | memory/WORKING_STATE.md:175 |
| J04 | **NUMERICAL** | Hard-core independence polynomial I(C₇^⊠n,z) is negative real-rooted on C₅, C₇, C̄₇, C₇×C̄₇, C₇², G27; Ursell moments p₁,p₂ multiplicative, p₃/p₄ match C₅² and C₇²; λ_min decays exponentially, blocking an upper bound. | memory/WORKING_STATE.md:176 |
| J05 | **NUMERICAL** | Single-set wavefield v_I(y): Φ_cav carries 93.5–93.8% of the gap (v_I flattens near (size of I)/θ^n); Φ_KL collapses; local P₃ shell capacity 2^{k*}=1.44^n exceeds required 1.363^n. | memory/WORKING_STATE.md:178-182 |
| J06 | **NUMERICAL** | 1RSB annealed–quenched gap is exponential; real-space RG is trivial; Lee–Yang and small-order ansatz evidence is finite only. | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:77; docs/REASSESSMENT_2026-12-17.md:32 |
| J07 | **PROVED** | Free-probability / C*-algebra projection collapse (Stage 15 Theorem B3) gives ≤θ; no free-probability gain. | research/02_discovery_stages/stage15/seminar/pos1_ub_class6.md:64-66 |
| J08 | **NUMERICAL** | Global Fourier wavefield-flattening / pass-band / Lovász-primal SA underperforms plain SA on C₅⁴ and C₇⁴ (21.00→20.40/18.20/17.80; 89.60→88.20/81.80). | memory/WORKING_STATE.md:192 |
| J09 | **CONJECTURE** | Physics-native H1: a genuine two-replica 1RSB with type-overlap kernel; one-body Guerra is sealed. The 980 optimal C₇² 10-codes are liquid (pair intersections 0..9; mean q=0.203), so only full-RSB/liquid survives. | research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md:103-109 |
| J10 | **REFUTED** | Two-replica 1RSB / annealed–quenched bridge: the gap Δ_n=(α_n−(7/3)^n)/(2n) would be o(1). Refuted: Δ_n=.3333, 1.1389, 3.3827 at n=1..3 (exponential, not o(n)); the 980 optima are liquid. | research/06_socratic_steps/socratic_step22_grand_blackboard/KILL_LEDGER.md:7; research/06_socratic_steps/socratic_step22_grand_blackboard/HYPOTHESIS_LEDGER.md:14 |

**Closed (recorded scope).** Tree Bethe, 1-body Guerra/Hubbard–Stratonovich, block-shear TRW, DJPR, 1RSB on the tree, real-space RG, wavefield SA/Lovász-primal annealing, Q_Lov (memory/WORKING_STATE.md:175,192; research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D7_HIGH_FUGACITY_CAVITY_L3.md:44-73; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:77).

**Live (open, not claims).** Genuine two-replica 1RSB with type-overlap kernel; free-probability / random-matrix / non-tree cavity imports (plan F4); SP/entropy methods; nonlinear SDPI. The archive has no positive free-probability or random-matrix bound beyond the ≤θ collapse (research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md:103-109; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:46-50,77; research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:81).

**Read first.** research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D7_HIGH_FUGACITY_CAVITY_L3.md:44-73; research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md:103-145; memory/WORKING_STATE.md:169-192; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:77; docs/REASSESSMENT_2026-12-17.md:32.

**Archive-search keywords.** spin glass, cavity, Bethe, TRW, DJPR, Guerra, 1RSB, hard-core, independence polynomial, wavefield, free probability, random matrix, Lee-Yang, RG.

### K — Computational complexity, algorithms, SAT/CP-SAT, proof theory, formal verification

**Scope.** Lean kernel and audits, exact computation, SAT/CP-SAT/MILP, algorithms, proof-theoretic/complexity programmes. Plan category K (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:33).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| K01 | **PROVED** (Lean 4) | Pure-kernel ShannonC7 base: 74 files, 20,010 theorems/lemmas, 0 sorry, 0 native_decide; allowed axioms only propext, Classical.choice, Quot.sound; 3-stage axiom audit. | docs/LEAN_VERIFICATION.md:9-20; docs/HANDOFF_CLAUDE_STEP19.md:15 |
| K02 | **NUMERICAL** (audited) | d=700 C23 physical replay: 500,650,591 pairs, 0 conflicts; exact 360-digit bracket; pinned upstream replay. | research/05_exact_theta_stages/stage26_theta_c7/synth/cycle23_recovery/CYCLE23_AUDIT_SYNTHESIS.md:13-17,39 |
| K03 | **PROVED** | α(Z4_H150_152_4D)=26: 52/52 normalizer orbits closed at ≥27; 5,929 leaves; 0 open; 3-solver SCIP=HiGHS=CP-SAT; independent rebuild. | research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:11-13 |
| K04 | **PROVED** | 15-vertex G_min: 16,802-node division-free Z[a,b] SLP certifies 2∈I₆(M_{G_min}(a,b)); 40/40 symbolic minor lifts; 0-trust replay. | research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:14-15 |
| K05 | **PROVED** | D_pc(7,2)=10 via CP-SAT over 854 Galois triples (M=11 infeasible in 354 s); D_int(7,2)=10 via HiGHS MILP + CP-SAT. | memory/WORKING_STATE.md:491; research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:10 |
| K06 | **NUMERICAL** | α(U_lowe_K6) unresolved: CP-SAT 7200 s FEASIBLE 367..377; LP 377.55; no 368. | memory/WORKING_STATE.md:391,424; research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md:53 |
| K07 | **CONDITIONAL** | T-09 exact n=2 Sturm certificate: modular interpolation, CRT, 0 roots, endpoints positive — conditional on G2. | research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:11-15,28-34; memory/WORKING_STATE.md:558-564 |
| K08 | **PROVED** | Zero-shared-code independent verification is standard: every campaign has an independent audit; e.g. C1 verifier PASS; Step 18 8/8 PASS; STAGE41 Audit A/B. | docs/BREAKTHROUGHS.md:127; docs/HANDOFF_CLAUDE_STEP19.md:49; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:86; memory/WORKING_STATE.md:564 |
| K09 | **PROVED** | CP-SAT + WL negatives: ten-square equitable completion INFEASIBLE on 3 orbits; bubble chord-debt exhaustive; 980-code enumeration by row DP. | research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:25-30,47-50; research/07_mechanism_campaigns/c7_discovery_lab/BUBBLE_CHORD_DEBT_SURGERY_2026-12-17.md:7-32 |
| K10 | **PROVED** | A41-1 direct Fourier Cholesky: 35 full 1161×1161 blocks, min certified eig 6.61e−12, leakage δ~1.9e−15; certifies L₂≥3.27208497. | research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:21-24 |
| K11 | **NUMERICAL** | α(C₇^⊠4) Lean [108,114] vs Tier-II [108,112]; exact α(C₇^⊠3)=33 via AlphaC7Cube; these are the strongest finite computational certificates in the core. | docs/LEAN_VERIFICATION.md:75-77; docs/OPEN_PROBLEMS.md:62-64 |
| K12 | **NUMERICAL** | [13,8]₇ existence: 0/912,029+ [12,7]₇ codes extend; d_max(5)∈{12,13}; not decided. | docs/OPEN_PROBLEMS.md:65; docs/BREAKTHROUGHS.md:117 |
| K13 | **CONJECTURE** | Proof-complexity lane (symmetric SOS stories, FTC-1) is an [Idea] programme only; no proof-complexity theorem exists in the archive. | research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:89 |

**Closed (recorded scope).** Exact computational closures listed above; CP-SAT negative results; full Lean core; no proof-theory result. **Live (open).** α(U_lowe_K6); K3; [13,8]₇; τ(3) block; proof-complexity programme (docs/OPEN_PROBLEMS.md:60-66; research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:89).

**Read first.** docs/LEAN_VERIFICATION.md:1-118; docs/HANDOFF_CLAUDE_STEP19.md:15-29; research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:10-21; research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:21-25; research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:28-34; docs/OPEN_PROBLEMS.md:58-66.

**Archive-search keywords.** Lean, axiom audit, CP-SAT, MILP, HiGHS, SCIP, SLP, Sturm, CRT, zero-shared-code, exhaustive, proof complexity.

### L — Calibrations, baseline/replication and dead routes

**Scope.** The calibration quartet, baselines, replication/audit protocol, retractions, and the dead-route map. Plan category L (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:34).

| ID | Status | Claim / object | Evidence |
|---|---|---|---|
| L01 | **PROVED** | W32.3: any multiplicative Φ∈Δ(G) with Φ(C₅)=√5 and Φ(C₇)<ϑ(C₇) must have Φ(C̄₇)∈(2.109916264,√5]. | docs/BREAKTHROUGHS.md:68-71; docs/OPEN_PROBLEMS.md:20-25; scripts/calibration_suite.py:7,25-26,136-150 |
| L02 | **PROVED** | Gate G1: no over-kill of C₅^{⊠2m}, including the nonlinear keyed-flat C₅⁴ witness; C₅=√5 is exact. | memory/WORKING_STATE.md:16; docs/HANDOFF_CLAUDE_STEP19.md:43; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:69 |
| L03 | **PROVED** | Ghost G0 + Null A38-3: upper bounds must separate exact zero-conflict {0,1} codes from positive-conflict flat random ghosts; empirical patterns must beat size-matched random-MIS nulls. | memory/WORKING_STATE.md:17; docs/HANDOFF_CLAUDE_STEP19.md:44 |
| L04 | **PROVED** | Positive control G27: Θ(G27)≤7<9=ϑ(G27); α(G27^n)≤(7^n+5^n)/2 (CS41-G27-Inertia), α(G27^⊠4)≤1513; G27 calibration value 9, Haemers rank 7. | research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:414-419; docs/HANDOFF_CLAUDE_STEP19.md:45; scripts/calibration_suite.py:27-28,173-200 |
| L05 | **PROVED** | Canonical calibration suite exists: constants and selftest — W32.3 window, C₅ keyed-flat, G27/Haemers rank, exact 0-conflict verifier; selftest passed. | scripts/calibration_suite.py:1-11,25-28,115-205; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:69 |
| L06 | **PROVED** | Retractions/corrections are first-class: the θ⁴ “ceiling” is not a theorem (n≤3 observed only; TN4≥121.14885761; TN4 vs θ⁴ open); P1 is false; CSB/CNA/ANOVA/bias-dichotomy/θ-ceiling-d4 wall are corrected; P1's P3 conditional bound 3.31075. | memory/WORKING_STATE.md:450-455,532-538; research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:8-12; research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:9,11 |
| L07 | **PROVED** | Self-correction examples: T-03's first FI-4 test used KKT p marginals (+.04477) not uniform code; RT2 corrected to +.03489785. T-01's “uniform∈S(H) every H” was corrected to vertex-transitive only. | research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:49; research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:96; research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:11-13 |
| L08 | **PROVED** | Replication/audit standard: zero-shared-code independent verification; e.g. C1 N2 verifier PASS; Step 18 8/8 PASS; Stage 41 Audit A/B; d=700 pair replay. | docs/BREAKTHROUGHS.md:127; docs/HANDOFF_CLAUDE_STEP19.md:49; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:86; memory/WORKING_STATE.md:564 |
| L09 | **PROVED** | Ghost/nulls: G0 random-set ghost proves positive-conflict flat lemmas cannot prove Θ<θ; A38-3 is a numeric random-MIS null for empirical patterns. | research/05_exact_theta_stages/stage34_k2_hoc_spectral/00_ADVERSARIAL_DIRECTION_AUDIT.md:47-82; docs/HANDOFF_CLAUDE_STEP19.md:44; memory/WORKING_STATE.md:17 |
| L10 | **NUMERICAL** | All approved tests must pass the quartet before acceptance; no 2026-12-17 survivor claims a multiplicative Φ; no G1/G27 over-kill triggered. | research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:69; docs/HANDOFF_CLAUDE_STEP19.md:41-45 |
| L11 | **PROVED** | Dead-route summary: all standard conic/SDP, partition/slice-rank, fixed-level, local/marginal, arithmetic, bias/Fourier, tracial and lattice families are closed at recorded scope; see REASSESSMENT §2 and KILL_LOG for the authoritative list. | docs/REASSESSMENT_2026-12-17.md:25-39; research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:1-69; memory/WORKING_STATE.md:26-40 |
| L12 | **PROVED** | The record is provisional and corrections are documented rather than hidden; a claim can be used only at its recorded status. | docs/REASSESSMENT_2026-12-17.md:56; research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md:15; research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:36 |

**Closed (recorded scope).** Dead routes and retractions above; no claim may bypass the calibration quartet. **Live.** The calibration quartet is the mandatory gate for every new card; current live list is §5 plus the "live" bullets of A–K; all listed candidates remain open, not results.

**Read first.** scripts/calibration_suite.py:1-11,25-28,115-205; docs/HANDOFF_CLAUDE_STEP19.md:41-45; memory/WORKING_STATE.md:14-18; docs/REASSESSMENT_2026-12-17.md:25-39; research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:1-69; research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md:69.

**Archive-search keywords.** calibration, W32.3, gate G1, G0, A38-3, G27, keyed-flat, retraction, audit, zero-shared-code, dead end.


## 4. Load-bearing holes: what “closed” does and does not mean

The no-go map mixes all-n theorems, finite numerical checks, inventories and absence-of-evidence (research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:8-21). These six assumptions are NOT established and must be quoted whenever the corresponding closure is cited (research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:22-63):

| Hole | What is not established | Evidence |
|---|---|---|
| WH1 | Fixed-level Lasserre rate: Conj L∞ (L_t=θ for every fixed t) is open. Only L₁=θ, L₂∈[3.27208497,θ], τ=(2,3,≥3,≥3), τ(2)=3 numerical. Finite data cannot decide it (Lemma S41-1). | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:24-31; docs/REASSESSMENT_2026-12-17.md:22,31 |
| WH2 | θ-ceiling is verified only d≤4, numerically; d≥5 and all-d open. Even an all-d θ-ceiling would bound only the scalar-profile/moving-subspace family, not Θ. | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:33-38; research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:9 |
| WH3 | Q-ψ strength-blindness is only d≤12 numerical; no analytic reason, no exact primal/dual certs for T>0, d≥13 untested. | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:40-44; research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md:31-36 |
| WH4 | Nonlinear SDPI / entropy-power was never executed (H22-011); only linear entropy inequalities and 1-D SDPI constants are known. | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:46-50; docs/HANDOFF_CLAUDE_STEP19.md:67 |
| WH5 | Symmetry-lossless is false for the mixed-LM QP and untested for the other nonconvex θ-ceiling/P1 problems; averaging is valid only for convex SDPs. | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:52-57 |
| WH6 | NonPerronBarrier excludes only one finite automaton attaining θ exactly; it says nothing about sequences/aperiodic constructions approaching θ (Fekete). | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:59-63 |

Two further cautions: (i) the catalogue of known spectral points is an inventory, not an exhaustion proof — A5 was never tested (research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:16); (ii) the ledger has been corrected many times and is provisional (docs/REASSESSMENT_2026-12-17.md:56). So: quote a closure at its recorded scope; do not turn “no theorem in this family” into “no mechanism can exist”.

## 5. Approved frontier slate F1–F5 from the plan (§7)

These are the initial first-build-wave targets, not results (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:76-83). Status of all five: open/unproved. Use them as reading assignments only; every card needs its own claim id, calibration and kill test.

| F | Plan target (short) | Main categories | Baseline anchors | Archivist flags |
|---|---|---|---|---|
| F1 | Family 379 Escape B/C: non-wire primitives (shifted crossings, border closure, catalytic wire borrowing) and graph-limit spectral points | C, B, E | research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:78; old closure: research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md:66-73; gen1 detail: research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md:160-201 | **Old frontier.** Gen1 Theorem 6 (pure-wire) and Gen2 Theorem 11/R-F379 closed single shared-label, Steiner, border-closure, exact-catalyst and shifted-crossing versions at ≥3.5. A reopening must break a new hypothesis; graph-limit spectral points (Escape C) are the less-sealed part (research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md:171-172). |
| F2 | G2 global optimality: 49-variable copositive Q_s−m(s)J; branch validity exact; K2 exhausted; low-rank-negative spectral/Schur/hyperbolicity routes | D, E, F | research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:79; research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:6-19; research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:24,29; research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:38-40 | G2 is open (K2 dual .09312228 vs candidate .09325707, gap 1.35e−4). The phrases “49-variable Q_s−m(s)J” and “low-rank-negative spectral/Schur/hyperbolicity” were not found by archive_search — plan-stated; derive/define before use. |
| F3 | Γ₃ restricted symmetry: monomial orbit counts 181/2397/5061, pair-orbit counts 9.2M/2.08B/9.28B; find a proper sparse subcone or representation-level reduction | E, G | research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:80; related verified AG-1 data: research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:70-79 (K=15,444; 20 χ-orbits; 65 isotypic blocks; 15,444²) | The three orbit-count pairs were **not found** by archive_search (queried 181/2397/5061 and variants) — plan-stated; treat as unverified until derived. AG-1 n=3 translation-type counts are the verified neighbouring data. |
| F4 | Free probability / spin glass / cavity methods for the independence polynomial of C₇^⊠n and phase-transition bounds | J, D, E | research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:81; research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D7_HIGH_FUGACITY_CAVITY_L3.md:44-73; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:77; research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md:103-109 | Bethe, block-TRW, DJPR, 1-body Guerra and tree 1RSB are sealed. Archive's own surviving physics door is genuine two-replica type-overlap 1RSB; a free-probability/random-matrix import is untested (Stage 15 gave only ≤θ collapse). |
| F5 | Number-theoretic / algebraic exact structure and non-SDP proof systems | F, C, K | research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:82; docs/OPEN_PROBLEMS.md:31-32; docs/HANDOFF_CLAUDE_STEP19.md:100-103; research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:14-16 | 2∈I₆ SLP prototype and the char≠2 affine Nullstellensatz door are real; proof complexity is [Idea] only (research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:89). |

## 6. Cross-category links and suggested reading map

Required by the research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md: every review maps its proposal to at least two categories and supplies two-way citations (research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:38,88-90). Use this adjacency table to pick the second category.

| If your card is in … | Read also | Why | First cross-anchor |
|---|---|---|---|
| A Lower bounds | I, B, L | state/quasiperiodic structure; θ/Lovász constraints; calibration | research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:16-33 |
| B Asymptotic spectra | C, F, L | tensor invariants, Galois conjugates, W32.3 | docs/HANDOFF_CLAUDE_STEP19.md:95-114 |
| C Tensor / polynomial | B, F, K | asymptotic spectrum points; Z[ζ] invariants; SLP/Lean certificates | research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:107-114 |
| D Entropy / coupling | E, J, L | moment/convexity; stat-mech pressure; calibration | research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:5-16; research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D7_HIGH_FUGACITY_CAVITY_L3.md:44-73 |
| E Convex / SOS | B, C, G | spectral points; tensor cuts; isotypic reduction | research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:24-44; research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:70-79 |
| F Algebra / number theory | B, C, L | spectral point values; algebra; Galois obstruction inputs | research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md:91-176 |
| G Representation / finite geometry | E, H, I | isotypic SDP blocks; spherical geometry; automorphism groups | research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:27-113 |
| H Geometry / spherical harmonics | G, A, B | B₃ blocks; 33-code/dimension; spectra | research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:22-34 |
| I Graph products / state-space | A, K, L | constructions; CP-SAT/trellis; calibration | research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:25-58 |
| J Stat mech / free probability | D, E, L | entropy inequalities; convex relaxations; calibration | research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D7_HIGH_FUGACITY_CAVITY_L3.md:44-73 |
| K Computation / verification | A, E, F | certificates; SDP blocks; algebraic targets | docs/LEAN_VERIFICATION.md:9-20 |
| L Calibration / dead routes | all | gates and retraction ledger | scripts/calibration_suite.py:1-11 |

**Built-in cross-category bridges worth citing (not new claims).** Thm 16-B1 links tracial/projection representation theory (B/G) to the Core-Sum/entropy side (D/E) (research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:18-19). Thm 2C-1 links Void-W SOS (C/E) to vertex Las_k (research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md:44). Thm 14-3A.2 links Krein–Schur (C/E) to finite test graphs (memory/WORKING_STATE.md:254). Thm 16-3A.2 links algebra (F) to tensor rank (C) (research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md:14-15). The B₃ isotypic 3-point SDP links G and H (research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:102-113). C1/G2 links D, E and F via Q(cos π/7) (research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:11-15; research/07_mechanism_campaigns/c7_discovery_lab/GALOIS_C1_CROSS_POLLINATION_2026-12-17.md:7-19). W32.3 and G27-Inertia link B and L (docs/BREAKTHROUGHS.md:68-71; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:414-419).

## 7. Coverage, validation and source index

- **Coverage:** all 12 plan categories A–L are present; claim IDs are local to this baseline. Every claim row carries one of the five statuses and at least one path:line citation. All cited files exist in the 2026-12-17 working tree; citations were machine-checked for file existence and valid line ranges.
- **Precedence used.** (1) Primary proof/certificate file; (2) latest 2026-12-17 C7 Discovery Lab follow-up (research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md, research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md); (3) docs/HANDOFF_CLAUDE_STEP19.md; (4) docs/REASSESSMENT_2026-12-17.md; (5) memory/WORKING_STATE.md summary. Where older summaries disagree, the later audited result wins (e.g. C1's exact n=2 certificate is after REASSESSMENT and conditional on G2).
- **Cross-deliverable status sync (flags; no edits to other files).** research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl C7-HIST-030 still records the level-2 endpoint as CONDITIONAL on A41-1/delta_b; research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:21-25 and docs/REASSESSMENT_2026-12-17.md:22 record A41-1 closed, so this baseline's E02 uses the current unconditional reading and that seed row needs an update. C7-HIST-011's Step-19 G₇₁₀ bracket supersedes Step 18 (A10); C7-HIST-004's 3,686 for α(C₇^⊠7) is a Tier-II record newer than the Lean 3,674 (A06); C7-HIST-015 is CONDITIONAL (C01/C02); C7-HIST-021 is REFUTED (D06); C7-HIST-024 is NUMERICAL (H01); C7-HIST-032 is NUMERICAL (J04); C7-HIST-034 is REFUTED (I05). Baseline IDs (A01…L12) are local and map to these seed rows by statement, not by ID.
- **Not verified here:** new mathematics; external OpenAI/math claims (p0-oai); plan-only F2/F3 numbers and the undefined “W_s product” label; exact line numbers inside very large logs (we cite range starts only when checked). Do not cite a row as a proof without reading its anchor.
- **Primary source index (repo-relative):** docs/REASSESSMENT_2026-12-17.md (68 lines); docs/HANDOFF_CLAUDE_STEP19.md (118); docs/LEAN_VERIFICATION.md (145); docs/OPEN_PROBLEMS.md (188); docs/BREAKTHROUGHS.md (225); memory/WORKING_STATE.md (570); research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md (86), research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md (24), research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md (181), research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md (69), research/07_mechanism_campaigns/c7_discovery_lab/TEST_LOG.md (95), research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md (101), research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md (114), research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md (49), research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md (61); research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md; research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md; research/06_socratic_steps/socratic_step12_triad/STEP12_TRIAD_SYNTHESIS.md; research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md; research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md; research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md; research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md; research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md, research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md; research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md; research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D7_HIGH_FUGACITY_CAVITY_L3.md; research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md; scripts/calibration_suite.py.
- **Reading-map contract:** this file contains no new theorem, no corridor movement, and no commit. It is the Phase 0-A historical baseline; the claim ledger and cross-reference graph are separate deliverables.

*End of HISTORICAL_BASELINE_V2.md.*
