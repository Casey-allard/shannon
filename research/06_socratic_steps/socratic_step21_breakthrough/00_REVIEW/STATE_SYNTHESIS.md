# STATE SYNTHESIS — Θ(C₇) after Step 20 (origin/main `bb2c058`, 2026-12-16)

**Prepared by:** state-synth (task-1). **Read from:** `origin/main` = `bb2c0583495cc95abd3dc270462d2bb3309b81dc` (2026-12-16 14:20 ET), fetched before reading; **local HEAD is stale** at `6b8fddc` = end of Socratic Step 15 (2026-12-14 20:14 ET), 69 commits behind. **Method:** every line citation is from `git show origin/main:<path>` numbered with `nl -ba`; no git state changed, no source file touched. **Deliverable:** this file only.

**Evidence legend** (do not upgrade the source tags): **[L]** Lean 4 certified (pure kernel, 0 `sorry`); **[A]** independently audited / zero-shared-code or exact rational certificate; **[P]** proved but lead-reviewed only (BREAKTHROUGHS §6 convention); **[N]** numerical (single pipeline or solver); **[S]** synthesis/reduction only (no new capacity fact). Where a document only asserts its own novelty, that is marked "author-claimed".

**Path shorthand used below:** `HANDOFF` = `docs/HANDOFF_CLAUDE_STEP19.md`; `OPEN_PROBLEMS` = `docs/OPEN_PROBLEMS.md`; `BREAKTHROUGHS` = `docs/BREAKTHROUGHS.md`; `WORKING_STATE` = `memory/WORKING_STATE.md`; `LEAD_READ_NOTES` = `research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md`; `REVIEW_MASTER` = `research/06_socratic_steps/socratic_step19_blackboard/review/REVIEW_MASTER.md`; `STEP16` / `STEP17` / `STEP18` = `research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md` / `research/06_socratic_steps/socratic_step17_theta_tr_c7/STEP17_REPORT.md` / `research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md`; `STEP19` = `research/06_socratic_steps/socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md`; `00_BRIEF.md` = `research/06_socratic_steps/socratic_step20_theorists/00_BRIEF.md`; `01` / `02` / `04` = `research/06_socratic_steps/socratic_step20_theorists/01_SYNTHESIS_R1.md` / `02_SYNTHESIS_R2.md` / `04_SYNTHESIS_BRANCH_A.md`; `seat_*` = `research/06_socratic_steps/socratic_step20_theorists/seat_*.md`; `L1_linear_state.md` = `research/06_socratic_steps/socratic_step19_blackboard/blackboard/L1_linear_state.md`; `track_m/TRACK_M_REPORT.md` = `research/06_socratic_steps/socratic_step19_blackboard/track_m/TRACK_M_REPORT.md`. Everything else is repo-relative from the root.

---

## 1. The certified corridor — exact endpoints and certification status

$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672073940954 \qquad [\mathrm{L}]$$
$$3.258840754746108517194270523056 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) \qquad [\mathrm{A}]$$

- Definition: $\Theta(C_7)=\lim_n \alpha(C_7^{\boxtimes n})^{1/n}=\lim_n M_{\max}((\mathbb{R}/3.5\mathbb{Z})^n)^{1/n}$ (`CLAUDE.md:23`; `HANDOFF:12`).
- Corridor width `0.058827141176` (`1.77%` of ϑ) — `docs/OPEN_PROBLEMS.md:13`. Both $\Theta<\vartheta$ and $\Theta=\vartheta$ are open (`CLAUDE.md:29`; `docs/OPEN_PROBLEMS.md:12`).
- Thresholds to strictly beat the audited C23 floor (`HANDOFF:22-29`): d=5 ≥ **368**; d=6 ≥ **1,198**; d=7 ≥ **3,904**; d=8 ≥ **12,721**; d=10 ≥ **135,093**; or any all-d family with limit > 3.2588407547461085.

| Endpoint | Exact value | Certification (as stated) | Source |
| :--- | :--- | :--- | :--- |
| Θ lower — official in-repo Lean | **3.258840066218353** | **[L]** pure-kernel `ShannonC7/Main.lean`, 74 files, 20,010 thm/lem, `0 sorry`, `0 native_decide`, `0 partial`, axioms {propext, Classical.choice, Quot.sound}; certified at d=340 in `Wave26Lower.lean`; exported by `c7_shannonCapacity_sandwich` | `CLAUDE.md:25-26`; `docs/LEAN_VERIFICATION.md:9-16`; `docs/BREAKTHROUGHS.md:18-22` |
| Θ lower — best audited | **3.258840754746108517194270523056** | **[A]** Cycle 23 `Thm P23-1`, d=700 C23 physical checkpoint; `500,650,591` pairs (`258,639,591` side + `242,011,000` terminal) verified 0 conflicts, zero shared code; **not** Lean-formalized | `docs/OPEN_PROBLEMS.md:94-95`; `README.md:101` |
| Θ upper | **ϑ(C₇) = 7cos(π/7)/(1+cos(π/7)) ≈ 3.3176672073940954** | **[L]** Lovász bound (`Lovasz.lean`, `LovaszC7.lean`), classical theorem reused; no bound below ϑ is known | `CLAUDE.md:26-28`; `docs/LEAN_VERIFICATION.md:28-34` |

Other Lean-certified facts carried in the corridor (`HANDOFF:19`): $\Theta(\overline{C_7})\ge 2.056599295491104$; $\Theta(C_7\boxtimes\overline{C_7})=7$; $\Theta_{\mathrm{lin}}(\overline{C_7})=7^{1/3}$; `ContinuousTorusAndCatalytic.lean` (exact unit-cube $L_\infty$ torus equivalence); `NonPerronBarrier.lean` (no finite nonnegative integer transfer matrix attains ϑ).

**Qualification that reviewers must carry** (`research/06_socratic_steps/socratic_step19_blackboard/review/REVIEW_MASTER.md:37-40`; `README.md:101`): the official Lean floor 3.258840066218353 is the **self-contained pure-kernel baseline**; README also records a stronger Lean-kernel-checked `ShannonC7.mixed700_appended_lower` at **3.258840750512030026069398059684** (5 kernel replays), living outside the 74-file `ShannonC7/` core. Do not quote 3.258840066 as "the best Lean bound" without that qualifier.

---

## 2. What changed since local HEAD (6b8fddc → bb2c058): top genuine advances, with novelty status

Local HEAD is the end of Step 15. Everything below is new **to the local tree**; novelty against the pre-Step-16 archive is graded from the project’s own duplication audit (`research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:339-378`). **That audit covers Step 19 rounds 7–8 and r8–r14 only** — not Steps 16–18 nor Step 20. "Author-claimed new" therefore means: reported as new by the step synthesis and not contradicted by `LEAD_READ_NOTES`.

| # | Advance (location) | Evidence | Novelty verdict |
| :--- | :--- | :--- | :--- |
| 1 | **α(Z4_H150_152_4D)=26 exactly**, 52/52 orbits closed; closes B₅ classes 150,152 at ≤363<367 | **[A]** 3-solver `SCIP==HiGHS==CP-SAT`, 5,929 leaves | New post-HEAD exact finite closure (`STEP16:10-13`) |
| 2 | **Division-free SLP `2 ∈ I₆(M_Gmin)`**, 15-vertex `G_min`, 16,802-node `Z[a,b]` certificate; `minrk_F2(G_min)=6 < 7 ≤ minrk_F` (all char≠2) | **[A]** zero-trust SLP replay | New; first explicit undirected parity Nullstellensatz (`STEP16:14-16`) |
| 3 | **Nonlinear/tracial Core-Sum `Thm 16-B1`**, 5-line `α_tr(C̄₇)<θ̄₇` (`16-B2`), `16-B3` (3D span split), `DualNPA₂^tr` beating `Primal Tracial_NC` (`16-3B.1`), `DenseV` block duals | **[P]/[A]** | Author-claimed new; no LEAD_READ entry |
| 4 | **Step 17 all-n theorems**: `17.1` operator Core-Sum + ε=0 duality + CPTP dilution; `17.2` Chebotarev support floor `supp(ĥ)≥5ⁿ`; `17.3` projection-sum trace inequality; `17.4` Grassmannian overdetermination `DOF/EQS=2·0.7033ⁿe^{εn}→0`; `Kill 17-1` (2-pt clique dodging for n≥2) | **[P]** (4-line proofs, dual solvers) | New all-n theorems (`STEP17:22-44`, `:15`) |
| 5 | **Step 18**: `Thms 1A-1..3` exact continuous-torus lattice theory; `1B-1` 5/5-axis 7-wrap jamming; new lattice records d=4 105 / d=6 **1,092**; `2A-1/2` (PSD principal-minor; diagonal-sign-invariant norms); `2B-1/2` (Alon–Füredi, Hilbert functions, Lovász isometry); `2C-1` void-W ≡ vertex Las_k (kills Stage 29 MacroSOS misconception); refuted baseR5 ceiling (numbers later corrected, §7) | **[P]/[A]** 8/8 zero-shared-code | New; see `STEP18:18-44` |
| 6 | **Step 19 early**: corrected/verified `ϑ(G₇₁₀)∈[368.510472,368.511006]` (not 368.4179–368.7035); `Thm H1` + `Thm D1` ⇒ `minrk_F(G₆₇₈)=339` exactly (D1: fractional Haemers = fractional clique cover on this route); `Thm D2` pentagon sandwich; H₆ weighted route record 367.4156; corner port mechanism; 2-zone/P* rates | **[A]/[N]** | New computations/theorems, but **not in LEAD_READ audit**; many `[N]/[VERIFIED]` (`STEP19:24-26,33,118-170,238-270`) |
| 7 | **Step 19 late (the only items LEAD_READ calls new)**: C₃/C₉ added to Galois-silent odd cycles; **Lemma P** (α(C₅^{2m})/α(C₅^{2m−1})>√5 ∀m) and the AR reduction; negative answer to the routing-energy anomaly for product/joint kernels; r13 rational-direction and r14 §7 creation-rate nulls; Lemma C1 numbers (dims 0,0,48,768) | **[P]/[N]** | New per audit, **none moves Θ** (`LEAD_READ_NOTES.md:371-378`; `BREAKTHROUGHS.md:200-213`) |
| 8 | **Linear thread**: `Θ_lin(C₇)=7^{1−1/δ}`, δ = lim D_±(Z₇^r)/r (plus-minus weighted Davenport); D_±(Z₅^r)=2r+1 ∀r; D_±(Z₇^r)=⌊5r/2⌋+1 exact for r=1,2,3,4,6,8; Conjecture L = 7^{3/5}; literature check negative; per-step Kneser/sumset-growth route dead; [13,8]₇ cost ≥10 days | **[A]/[N]** | New framing/link to the D_± literature (author-claimed); no capacity move (`L1_linear_state.md:14-27,41-50,58-64,88-113`; `WORKING_STATE.md:341-351`) |
| 9 | **Step 20 reductions**: D1→D3 except exceptional primes; D2 = Lasserre at every degree; composition dichotomy Σ-7; all known spectral points have f(C₇)≥ϑ; Q-Ψ + marginal realizability (MR); corrected window constraints | **[P]/[S]** | New reduction/synthesis only; **no new theorem decides Θ** (`01:6-34`; `02:6-35`; `04:13-40`) |

**Explicit restatements / duplicates — do not re-count as advances.** Per `LEAD_READ_NOTES.md:339-378`: the Galois obstruction, Γ-1, p-adic arithmetic, [almost all of] the Step 19 r8–r14 items (92% face energy, one-±3 concentration, orientation law, parity balance, routing energy, Galois-twisted F_c, J/J′, "Las₂ is Galois-blind", box-gluing identity, AR itself is new but its setting is Stage 26) are restatements of `upper_attack_v6`, `c7_frontier_v2`, or Stages 26–30. The owner’s physics/geometry proposals (E₈, Hopf, spin, phase, golden ratio, twistors, tangent motion) were all tested and closed earlier (`LEAD_READ_NOTES.md:363-369`). `WORKING_STATE.md:363-366` states the process lesson: "repeated re-derivation of known results; check LEAD_READ_NOTES.md and git log before calling anything new".

**Net after Step 20:** no new theorem decides $\Theta(C_7)$. The corridor is unchanged; the open shapes have been compressed to two faces of one object (§4.1), with Q-Ψ as the one cheap discriminating question (`04:36-40`).

---

## 3. What is permanently sealed, by mechanism family (with seal pointer)

| Family | Sealed mechanisms (representative) | Failed hidden assumption | Seal pointer |
| :--- | :--- | :--- | :--- |
| **1. Constant-degree conic / SDP / SOS / quantum-sound** | all ⊗-closed copositive/PSD cones; ϑ′, ϑ⁺; 3-pt `THETA+SA₃+CLQ+MET`→ϑ all n; `Las_{1.5}`; fixed-level `Las₂⁺`,`Las₂^signed`; Parrilo `K₁`,`K₂`; Whole-Cube; PSD 3-body Wilson-loop; NPA_k; abelian/SU(2) phase erasure; Chebyshev SOS; fixed-degree Void-W (Thm 2C-1) | constant degree / quantum-sound convexity, univariate fixed-matrix SOS, degree-1 affine reparametrisation | `HANDOFF:65`; additions `STEP18:44`; `STEP16:18-21`; `BREAKTHROUGHS.md:72-96` |
| **2. Linear rank / submodular / partition-rank / tensor cuts** | Haemers & fractional Haemers (=3.5 all fields); projective rank; submodular valuations (fields, Artinian rings, tracial vN algebras, 2-quasitraces); rank-1 contractive ℓ_p; oblique idempotents; all-⊠ s-tensor partition rank + all Order-s R1 crossing sums (s≥2); border-minrank = 2ⁿ (Thm A2); PSD principal-minor/Gurvits/Schatten-θ; diagonal-sign-invariant seminorms; permanent/immanant | submodularity, Grassmann rank, border/projective closure, PSD fitting matrices, diagonal-sign-invariant norms | `HANDOFF:66`; `BREAKTHROUGHS.md:84-90`; `STEP18:41-44` |
| **3. Local / fixed-k / low-support / entropic / adaptive low-degree** | N₊^{o(n)}; fixed-r torus/OA; C₆ radius-2 immersion; single-marginal DNN; smeared-slice; polymatroids; cube-smear EPnI; Bethe/TRW/DJPR/Guerra/Viennot; Box-complex cohomology; Step 6 domino holonomy; Step 8 Q_Lov→ϑ; Thm 17.2 (<5ⁿ support floor); Kill 17-1; Step 18 2B-1/2 | local/fixed-order projection diluting at p_F=0.9479ⁿ→0; <5ⁿ-support / low-degree polynomial methods | `HANDOFF:67`; `STEP17:30-34,15`; `STEP18:43` |
| **4. Phase-blind Fourier / inverse theorems / char-2 oblique** | universal giant-mode/Bohr/skewed-box/box-union inverse theorems; char-2 collapse (C̄₇^{*6}≤87; *8≤365); π-adic quadrature (L₇^m); Stage 33 A2.2; `leverage explains M3-D1` | phase-blindness / fixed-magnitude f̂ ghosts / char-2 cancellation (det(B₇)=2≡0 mod 2) | `HANDOFF:68`; `BREAKTHROUGHS.md:107-112` |
| **5. Periodic / pure-lattice / single-frame / local-search primals** | NonPerronBarrier; baseR5/H₆ compressed monoid ≤3.259317; sheared Bragg towers (R_cov 1.36–1.42≪2); Step 16 Z4 closure; Step 18 continuous-torus lattice ceiling ~3.21; Laurent Mahler wall 0/2,744; 5/5-axis 7-wrap jamming (Thm 1B-1); cavity near-perfection ϑ≤k+0.009 | pure lattice periodicity, single-frame local swaps, 2-frame port scarcity | `HANDOFF:69`; `STEP18:18-33`; `STEP16:10-13` |
| **6. Finite certificates / Galois obstruction (Step 19)** | R7 (no finite N[C₇] certificate of Θ=ϑ); R8/R8′ (no finite VT relation; only C₃,C₅,C₉ Galois-silent); BD bridge; Galois-twisted F_c; J,J′ | positive conjugate 1.2741 of ϑ, χ̄_f budget; finiteness of the certificate format | `BREAKTHROUGHS.md:137-175`; `LEAD_READ_NOTES.md:342-346` |
| **7. Gluing / routing / parity / arithmetic (Step 19 late)** | box-gluing loss D_n=7A_n−2A_{n+1}; Hypothesis AR (⟺ Θ<ϑ); routing energy tensor-stable 0.3574<0.3647; fixed-field arithmetic (S42); three-channel idempotence; parity amount and orientation; one-±3 | losses restate AR or Θ<ϑ; parity/arithmetic only e^{−O(n)} deficits; no separation from ghosts | `BREAKTHROUGHS.md:215-225`; `LEAD_READ_NOTES.md:342-376` |
| **8. Step 20 door collapses** | D1→D3 except exceptional primes; D2 = vertex Lasserre at every degree; no product rule at any degree; D4→regularity; all known spectral points ≥ϑ; Σ-7 composition dichotomy | the "separate doors" were one object; product-compatible certificates either restate AR or are a spectral point | `01:6-16`; `02:13-24`; `seat_omega.md:17-52` |

**Not sealed (and this list is the frontier):** a genuinely new spectral point below ϑ; an n-uniform level-≥2 SDP that beats the LP rate; a characteristic where the minrank rate *rises*; a non-uniform weighted-pentagon bound; a genuinely growing-level non-product Lasserre family; anything about Θ_tr, Θ*, regularity, and the linear/Davenport question. See §4.

---

## 4. What remains genuinely open — exact statements (post-Step-20 state)

### 4.1 The decision frame: two faces of one object

- By Zuiddam, $\Theta(C_7)<\vartheta(C_7)$ **iff** there is a spectral point $f\in\Delta(\mathcal{G})$ with $f(C_7)<\vartheta$ (`01:26`). For $x=f(C_7), y=f(\overline{C_7})$ the constraints are $xy\ge 7$, $y\le\bar\chi_f(\overline{C_7})=7/3$, and $y\le f(C_5)$ (`02:6-8`). So $x<\vartheta$ forces $y\in(7/\vartheta,7/3]$ and $x\ge3$.
- **Every known spectral point has $f(C_7)\ge\vartheta$** (ϑ at (3.3177,2.1099); fractional Haemers in every characteristic and projective rank at 3.5; $\bar\chi_f$ at (3.5,7/3); Vrana’s family between them). The spectrum is not convex, so this forbids nothing; a point with $x<\vartheta$ must be a **genuinely new extreme point** (`02:14-18`).
- **Face I (compositional):** a new point of Zuiddam’s asymptotic spectrum of graphs with $f(C_7)<\vartheta$ — the D1 form has the 0.038-wide window (2.109916, 2.148011] (`seat_omega.md:19-26`); an instance of a recognised general open problem.
- **Face II (certificate):** an **n-uniform** asymptotic analysis of a level-≥2 (Schrijver/Lasserre) SDP bound that strictly beats the LP/ϑ rate; candidate: 6-point type/S_n≀D₇-commutant, MRRW-type; the binary-code analogue has been open for decades (`02:28-35`).
- **Σ-7 composition dichotomy** `[P]`: any certificate family assembled from smaller ones either has exact anchors (→ amortised losses = gluing gains ↔ r12 AR / Θ<ϑ), or is loss-free on all graphs (→ a spectral point). Only certificate families given by an **n-uniform formula** escape both (`02:19-22`).
- **Branch A (Θ=ϑ)** must be limit-only: strictness at every finite n; NonPerronBarrier rules out finite-state/periodic transfer-matrix families; ρ_d=e^{−o(d)} required; linear codes cap at 7^{3/5} (`04:5-19`). No known necessary conditions contradict each other; only the non-convex marginal-realizability (MR) condition can separate (`04:12-24,39`).
- **Net:** "no breakthrough came from this session"; deciding Θ<ϑ by a proof requires solving one of these two problems (`02:30-35`).

### 4.2 Q-Ψ — the one cheap, well-posed question (not run)

> **Q-Ψ** (verbatim, `seat_psiN.md:125-126`): does the $B_d$-symmetrised Delsarte type-LP (O(d³) variables) keep value $\vartheta^d\,e^{-o(d)}$ when $\nu$ is forced to vanish on all types of Hamming weight $\le \tau d$, for some $\tau>0$?

- **Yes** ⇒ the ansatz (a growing-strength nonlinear orthogonal array on the Galois-safe spectrum) is LP-consistent at every order; no fixed-size necessary-condition clash exists (`seat_psiN.md:127`; `04:29-31`).
- **No** (exponential drop for every τ>0) ⇒ Branch-A sets must have non-uniform low-order marginals, and **MR becomes a live candidate for a Branch-B contradiction** (`seat_psiN.md:128`).
- **Status:** open and **not run**; it is a seconds-scale type-LP at d≤12 (`seat_psiN.md:167`; `WORKING_STATE.md:361`). **Prior art to check first:** the Rao bound / Delsarte orthogonal-array duality (dual distance), and gen21 W2-1 (MRRW1 / single-container sealed at level 1) (`04:34`). Hand estimates (Rao τ≲0.64, m_j≳0.25, τ³ count) are unverified (`seat_psiN.md:153`).
- **MR (marginal realizability)** `[P]` is the only non-convex necessary condition named: coordinate-block projections must be genuine probability profiles with bounded clique fibres; it kills the pure-±3 product spectrum (needs |P̂(3)|²=t₁ but any probability gives ≤t₁²), kills products of bounded blocks, and allows near-uniform low-order marginals with 1.055ᵏ slack (`04:20-24`; `seat_psiN.md:73-90`). Its weakest point: no set has been shown to realize these marginals and pair laws jointly (`seat_psiN.md:151`).
- **Caveat:** the claim that R29-1 is implied by a 3-point relaxation with limit ϑ (S37/Las₁.₅) needs a check against the Stage 32 definitions (`04:19`; `seat_psiN.md:150`).

### 4.3 The D1–D6 door ledger after Step 20

| Door | Exact question (from `00_BRIEF.md:60-65`) | Status after Step 20 | Source |
| :--- | :--- | :--- | :--- |
| **D1** | char≠2 affine pole-excluding lower bounds on H_f^ℂ(C̄₇^{*n}) or ξ_f(C̄₇^{*n}) using det(B₇)=2, placing the n-th-root limit in the W32.3 window | **Collapses to D3 except exceptional primes** `[P]`: H_f^F depends only on char F (Ω-2); for all but finitely many p, μ^(p)≤μ^(0)+ε (Ω-3, per-ε); char 0 D1 **strictly harder** than D3 (Ω-4, corrected in R2). OR-power fractional-Haemers window is (2.109916, 2.148011] (Ω-1), not the spectral-point window. Only open escape: a characteristic where minrank rises (p=7 suspect; unknown; char 2 goes the wrong way) | `seat_omega.md:19-52`; `01:6-10`; `02:9`; `01:32` |
| **D2** | exponential-degree (k~1.055ⁿ) / global (≥5ⁿ-support) classical void exclusion, or deg=cn multivariate SOS | **Not a separate door**: every degree-k void-exclusion inequality is implied by vertex Lasserre level k (`Σ-1`); exponential-degree = Lasserre at level ~1.055ⁿ; no product rule at any degree (`Σ-2`); "≥5ⁿ-support" fails G1 (`Σ-4`); D2 shares exponent (θ̄/2)ⁿ with D6 (`Σ`) | `01:11-16`; `seat_sigma.md:17-52` |
| **D3** | Θ_tr(C₇) vs ϑ — is Θ_tr=Θ? | **Open**; zero tracial advantage found at r≤16,20, n≤3; Grassmannian overdetermination 0.7033ⁿ→0; α_tr = α on tested cases; char-0 D1 is D3 + non-Hermitian demand | `00_BRIEF.md:62`; `STEP17:12-16`; `WORKING_STATE.md:287` |
| **D4** | multi-codeword / global gluing axioms (Stage 29 "missing axioms" 1–4) | **Adds nothing beyond r12’s reduction** to regularity of α(C₇ⁿ)/Θⁿ; box-gluing was tried in r12 | `01:16`; `seat_sigma.md:53` |
| **D5** | (H×)/β-H; Θ*(C₇) entanglement-assisted vs ϑ; regularity vs permanent oscillation (Lemma P) | **Open**; Θ* (Stage 20) never pursued; regularity is an open lemma (C₅ provably oscillates) | `00_BRIEF.md:64`; `OPEN_PROBLEMS.md:154-156` |
| **D6** | Conjecture L / exponential doubling of dissociated Hilbert cubes; what part lifts to nonlinear | **Open**; = Stage 29 `S29-B2-Main`; per-step Kneser/sumset-growth route dead; PFR handles polynomial, not exponential, doubling | `00_BRIEF.md:65`; `L1_linear_state.md:63-64`; `WORKING_STATE.md:347` |

### 4.4 The full Lasserre-2⁺ limit (Stage 38 Q1)

- Exact statement: $L_\infty^+ := \lim_n \mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} \in [3.2721,\,\vartheta(C_7)]$ — **open** (`docs/OPEN_PROBLEMS.md:152`).
- The 3-point version and N₊ limits are already proved = ϑ (Gen 11 S37; Gen 16 S48′ sublinear rounds); fixed-level Las₂ is retired as a route (Stage 41; Gen 22 W30.1 supermultiplicativity) (`docs/OPEN_PROBLEMS.md:152`; `00_BRIEF.md:22-23`).
- The lower endpoint 3.2721 = (114.63044)^{1/4} is Opus Cor `A41-4`, **conditional on Stage 41’s A41-1 residual bound, which was never computed**; the n=4 values come from a single pipeline; Las₂ is Galois-blind (`docs/OPEN_PROBLEMS.md:152`).
- A limit below ϑ would decide $\Theta<\vartheta$. This is the **only** remaining fixed-level-growing-chain door; its analogue (Face II) requires an n-uniform analysis, not fixed n.

### 4.5 The linear subproblem (Θ_lin < ϑ)

- $\Theta_{\mathrm{lin}}(C_7)=7^{1-1/\delta}$, $\delta=\lim_r D_\pm(\mathbb{Z}_7^r)/r$ with $D_\pm$ the plus-minus weighted Davenport constant (`L1_linear_state.md:14-17`).
- Exact: $D_\pm(\mathbb{Z}_5^r)=2r+1$ ∀r; $D_\pm(\mathbb{Z}_7^r)=\lfloor 5r/2\rfloor+1$ for r=1,2,3,4,6,8; first open cases r=5 (D_±∈{13,14}) and r=7 ({18,19}) (`L1_linear_state.md:22-25`).
- **Conjecture L:** $D_\pm(\mathbb{Z}_7^r)=\lfloor5r/2\rfloor+1$ ∀r ⇔ $\alpha_{\mathrm{lin}}(C_7^n)=7^{\lfloor3n/5\rfloor}$ ⇔ $\Theta_{\mathrm{lin}}(C_7)=7^{3/5}=3.2141$ (`L1_linear_state.md:27`). Unproved.
- **r=5 ⇔ edge-free [13,8]₇ exists.** 0/912,029+ [12,7] extensions; gen26 exhaustive DFS audited sound; random-branch timing ⇒ **≥~10 days on 30 threads**, not 4 h; not run. G34 is an automorphism result, not an existence reduction. Calibrated Core-Sum SA finds [10,6],[12,7] exactly, [13,8] best 0.2116 vs τ=0.023393 (objective is Gen 9 G29) (`L1_linear_state.md:88-113`; `WORKING_STATE.md:348-351`).
- **Remaining route: `T4-DenseV`** — for every Edmonds normal form H=[I_r|M|B₃] (M edge-free), prove $\min$ over systematic bases $M′$ of $\vartheta′(G(M′)) \le c^r F_0^r$ with c<1; equivalently $\min_S \vartheta(G_S)<\bar\vartheta^{\lfloor r/2\rfloor+1}$ ⇒ m₃≤⌊r/2⌋ = Conjecture L. 11.76% Δ₂ island (s<0.0993 r) remains; single-basis extremisers reach 0.9787 F₀ at r=6 and every extremiser collapses under Edmonds re-pairing (`L1_linear_state.md:66-74`; `LEAD_READ_NOTES.md:399-404`; `docs/OPEN_PROBLEMS.md:35-36`).

### 4.6 The weighted-pentagon / H₆ route (Step 19) — a second recognised open core

- **Thm D2 (pentagon sandwich)** `[P+A]`: $\Theta_w(P^*)\le\Theta_w(H_6)\le322+\Theta_w(Q)$, $P^*=C_5[359,19,8,8,348]$; $\vartheta_w(P^*)=367.58856$ (5th root 3.2589102 > C23); $\alpha_w(P^{*m})=367,\ 134,753,\ 49,475,407$ for m=1,2,3 (99.870% of ϑ at m=3; C23 needs 99.9893%) (`STEP19:132-146`).
- Consequence: the letter route and the G₇₁₀/G₇₁₂ route are exactly as open as **"is $\Theta_w(C_5;p)=\vartheta_w(C_5;p)$ for a non-uniform weighting p of C₅?"** (equivalently, does the fixed-type capacity $C(C_5;p)$ equal Marton’s $\lambda(C_5,p)$?) (`STEP19:144-146`; `WORKING_STATE.md:316-318`). Literature: unknown for every non-uniform full-support P (Tuncel et al. 2009; Charpenay–Le Treust–Roumy 2023/25); no published sub-ϑ bound on any weighted odd cycle; HTS LP ≥ϑ on every weighted pentagon (`STEP19:176-179,255`).
- Best verified H₆ rate 367.4156 (Θ ≥3.2586036) < C23; best weighted pentagon record P*^16: 367.324453 (`STEP19:245-246`); finite m≤4 null; short-cycle families cap ≤367.5164; CORNER conjecture `κ<κ_ϑ=ln(4−2√2)` open; c∈[1.1128,1.1716] (`STEP19:166,236,251`).

### 4.7 Other named opens (do not lose them)

- **Galois-twisted `F_c` parity-balance inequality** via idempotence of code indicators; orientation law known, but small-n data show no separating signature; Stage 29 R29-1 is its existing form, saturated on linear codes (`OPEN_PROBLEMS.md:153`).
- **Hypothesis (H×) / Conjecture β-H**: under (H×) no first-order certificate of Θ=ϑ exists; residual door is a product whose Lövasz dual is not a product; G₉ J-defect is PSLQ/numerical (`OPEN_PROBLEMS.md:154`).
- **Regularity of α(C₇ⁿ)/Θⁿ**; any per-step mechanism needs it not to oscillate (C₅ provably oscillates, Lemma P) (`OPEN_PROBLEMS.md:155`).
- **Entanglement-assisted capacity Θ*(C₇) vs ϑ** (Stage 20; never pursued) (`OPEN_PROBLEMS.md:156`).
- **First-order certificates in gadget pairs; C₉’s two-dimensional compressions** (`OPEN_PROBLEMS.md:145-146`).
- **Q1** (Round 1): is there a characteristic in which minrank/fractional-Haemers *rises* above char 0 (p=7 suspect)? **Q2**: construct an n-uniform non-product level-3 Lasserre dual in the S_n≀D₇ commutant reaching ≤7 on G₂₇ without collapsing to ϑ. **Q3**: structure of a spectral point in the strip (`01:32-34`).
- The pre-Step-19 "two avenues" (HANDOFF:97-118) are **superseded** by §4.1; treat them as historical scope statements.

---

## 5. Canonical files to read first (20; line counts at origin/main)

| Order | File | Lines | What to take from it |
| :---: | :--- | ---: | :--- |
| 1 | `CLAUDE.md` | 54 | rules + exact corridor; note its reading list is stale (§7) |
| 2 | `memory/WORKING_STATE.md` | 380 | live anchor; read **335-380 first**, then 1-53, then 240-333 |
| 3 | `research/06_socratic_steps/socratic_step20_theorists/00_BRIEF.md` | 73 | one-page ledger + D1–D6 + seats |
| 4 | `research/06_socratic_steps/socratic_step20_theorists/01_SYNTHESIS_R1.md` | 36 | first reductions; superseded in part by R2 |
| 5 | `research/06_socratic_steps/socratic_step20_theorists/02_SYNTHESIS_R2.md` | 35 | **the correct decision frame** (two faces, window) |
| 6 | `research/06_socratic_steps/socratic_step20_theorists/04_SYNTHESIS_BRANCH_A.md` | 40 | MR, Q-Ψ, gluing-loss accounting |
| 7 | `docs/OPEN_PROBLEMS.md` | 164 | read §8 (149-163) and §3-4; §2 is pre-Step-19 |
| 8 | `docs/BREAKTHROUGHS.md` | 225 | read §7 (196-225), §6 (131-190), §3.1 |
| 9 | `research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md` | 413 | **duplication table 339-378**; then 100-111, 371-378 |
| 10 | `research/06_socratic_steps/socratic_step19_blackboard/review/REVIEW_MASTER.md` | 156 | coverage caveats (1-32), state + flags (34-77) |
| 11 | `research/06_socratic_steps/socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md` | 457 | Step 19 state: §2, §4, §5, §6b, §10-11 |
| 12 | `research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md` | 58 | Step 18 theorems (read the §7 corrections too) |
| 13 | `research/06_socratic_steps/socratic_step17_theta_tr_c7/STEP17_REPORT.md` | 73 | Thms 17.1–17.4, Kill 17-1 |
| 14 | `research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md` | 48 | Step 16 results |
| 15 | `research/06_socratic_steps/socratic_step19_blackboard/blackboard/L1_linear_state.md` | 113 | linear/Davenport state, [13,8] |
| 16 | `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md` | 923 | **only** §0-5, §15-16, §18-19 (R7/R8/R8′/BD) |
| 17 | `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r8_coupling.md` | 406 | §0-7 (Lasserre limit, J/J′) |
| 18 | `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r12_gluing_loss.md` | 192 | gluing identity, AR, routing |
| 19 | `docs/HANDOFF_CLAUDE_STEP19.md` | 118 | §1 corridor, §3A seal table **only** (pre-Step-19) |
| 20 | `docs/LEAN_VERIFICATION.md` | 145 | trust base: 74 files / 20,010 thm / 0 sorry (9-16) |

Read next when needed: `seat_psiN.md` (167, Q-Ψ), `seat_omega.md` (226, D1), `seat_sigma.md` (173, D2), `track_m/TRACK_M_REPORT.md` (38-51, corrected G₇₁₀), `blackboard/r13_face_rotation.md` (24), `r14_parity_route.md` (83), `literature_round1.md`. **Do not read wholesale** (explicitly forbidden by `CLAUDE.md:13`): `README.md`, `docs/RESEARCH_CHRONICLE.md`, `docs/archive/*`, `research/05_exact_theta_stages/stage26_theta_c7/PLAN.md`, old stage reports.

---

## 6. Targeted prior-art lookup — 12 archive queries (+ git grep fallbacks)

The FTS5 index is gitignored and absent in this clone; `scripts/archive_search.py` hardcodes `/home/callard/shannon` and `memory/ARCHIVE_INDEX.sqlite` (`scripts/archive_search.py:17-18`). Rebuild/patch first (see `INGESTION_AUDIT.md`), then (flags: `--all`, `--code`, `--lean`, `--raw`, `--limit N`):

```text
1  archive_search.py "Delsarte type LP orthogonal array Rao bound strength"        # Q-Ψ prior art
2  archive_search.py "asymptotic spectrum point complement sacrifice W32.3"        # Face I
3  archive_search.py "Lasserre level 2 limit supermultiplicative Las2"             # Face II / Las2+
4  archive_search.py "weighted pentagon fixed-type capacity Marton C5 weights"     # Thm D2 / H6
5  archive_search.py "plus-minus weighted Davenport dissociated Hilbert cube"      # Conjecture L
6  archive_search.py "13 8 seven code edge-free linear search arithmetic diamond"  # [13,8]_7
7  archive_search.py "Edmonds three-block basis DenseV Core-Sum hole graph"        # T4-DenseV
8  archive_search.py "Chebotarev support floor 5^n Fourier restriction"            # Thm 17.2
9  archive_search.py "void exclusion MacroSOS inverse box Lasserre degree"         # D2 / Thm 2C-1
10 archive_search.py "affine Nullstellensatz char not 2 G_min 2 in I6"             # D1
11 archive_search.py "Galois obstruction finite certificate conjugate 1.274"        # R7-R8 / S42
12 archive_search.py "n-uniform SDP dual wreath commutant MRRW level 3"            # Face II construction
```

Without the index, use `git grep -n -i "<term>" origin/main -- docs memory research/06_socratic_steps/socratic_step19_blackboard research/06_socratic_steps/socratic_step20_theorists`. High-yield fallback terms: `orthogonal array`, `Rao bound`, `asymptotic spectrum`, `W32.3`, `weighted pentagon`, `Davenport`, `13,8`, `DenseV`, `Chebotarev`, `MacroSOS`, `Nullstellensatz`, `Galois obstruction`, `n-uniform`, `α_tr`, `jamming`.

---

## 7. Contradictions / stale statements between docs (trust what is listed last)

| # | Issue | Where it appears | What is correct / advice |
| :---: | :--- | :--- | :--- |
| 1 | **Step 18 G₇₁₀/G_bridge900 numbers never propagated.** Top-level docs still quote `368.4179≤ϑ(G₇₁₀)≤368.7035`, `G_bridge900=368.943`, `rate≥3.260379`. | `docs/OPEN_PROBLEMS.md:34,44`; `memory/WORKING_STATE.md:294,333`; `README.md:19`; `HANDOFF:79,91,108` | **Corrected values** (`STEP19:24-26`; `track_m/TRACK_M_REPORT.md:38-40,48-49`): ϑ(G₇₁₀)∈[368.510472,368.511006] (3.260543); ϑ(G₇₁₂)∈[368.889936,368.890434]; ϑ(G_bridge900)∈[368.889936,368.910743] (≤368.901440 SCS-dual). Step-18 "primal" 368.5398/368.9432 were **SCS overshoots, not lower bounds**. The qualitative refutation of 3.259317 survives. |
| 2 | **Reading order conflict.** `CLAUDE.md` says read ONLY HANDOFF + WORKING_STATE first; WORKING_STATE says read LEAD_READ_NOTES first, then Step20 00_BRIEF. | `CLAUDE.md:8-11`; `WORKING_STATE.md:338` | `CLAUDE.md` predates Step 19; use `WORKING_STATE.md:338` + §5 here. HANDOFF’s “Future” is pre-Step-19. |
| 3 | **HANDOFF is stamped "prepared Dec 15 immediately following Step 18"** (commit `a34f5e2`) yet titled "Step 19 / Stage 42". | `HANDOFF:1-5` | It is a **pre-Step-19** briefing; its `§5 Future` (lines 95-118) is superseded by Step 19 and Step 20. |
| 4 | **`OPEN_PROBLEMS.md` numbering repeats §7** (line 88 Stage-26 audit, line 136 Step-19 update, then §8 at 149); §2 "razor-thin frontier" is a Steps 1–18 snapshot. | `OPEN_PROBLEMS.md:88,136,149,28` | Use §8 (149-163) and Step 20 syntheses as the current frontier; §2 is historical scope. |
| 5 | **"Las₂ sealed" vs "Las₂⁺ limit open".** "Fixed-level Las₂ retired/sealed" (via A41-4 ≥3.2721>C23) can be misread as the full limit being settled. | `HANDOFF:65`; `WORKING_STATE.md:27`; vs `OPEN_PROBLEMS.md:152` | True distinction: fixed-level n-values are supermultiplicative and their limit is only bounded in [3.2721,ϑ]; the limit <ϑ is **open**. Also the 3.2721 end is **conditional on the uncomputed A41-1 residual bound**; older Stage 38 text gives [3.239567,3.317667] (`README.md:47`). |
| 6 | **`01_SYNTHESIS_R1` claims superseded by R2.** (a) "D1 is contained in D3 except exceptional primes" vs "in char 0, D1 is strictly harder than D3, not contained in it"; (b) window (2.109916,2.148011] applied to f(C̄₇) vs only to the OR-power fractional-Haemers rate. | `01:6,19` vs `02:6-9` | **Use R2** for the window; R2 records both as accepted corrections. |
| 7 | **α(C₇⁴) upper bound quoted as 112 (Tier II).** | `OPEN_PROBLEMS.md:62` | `REVIEW_MASTER.md:41` flags: 112 is Tier-II, never replayed, "summaries quoting ≤112 overstate it"; "α(C₇⁵)=367 exactly" in cycle-22 docs is also wrong (367 is a lower bound). Trust Lean 108..114 (Lean) as the certified statement. |
| 8 | **d=6 "current best 1,118" not propagated.** | `HANDOFF:25` vs `BREAKTHROUGHS.md:33` (Lean 1,109 only), `OPEN_PROBLEMS.md` table has no d=6 row | 1,118 is a Stage 25 Tier-II record (`research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json`; `research/04_specialized_attacks/stage25_theta_c7/CORE_THEORY_MAP.md:24`); 1,109 is the Lean-certified floor. The reviewer explicitly flagged this ambiguity (`research/06_socratic_steps/socratic_step19_blackboard/review/17_top_level_docs_lean_papers.md:793-796`). |
| 9 | **"Lean lower bound" understated in the corridor.** | `CLAUDE.md:25-26`; `HANDOFF:15-16` vs `README.md:101`; `REVIEW_MASTER.md:37-40` | 3.258840066 is the *self-contained pure-kernel baseline*; a stronger Lean-kernel-checked bound 3.258840750512... exists via `ShannonC7.mixed700_appended_lower` (outside the 74-file core). State the qualifier. |
| 10 | **Index size metadata stale.** CLAUDE says "4,300+ file index", WORKING_STATE says "4,145-file". | `CLAUDE.md:13`; `WORKING_STATE.md:3` | At origin/main I count 9,031 tracked files, and **~4,753** eligible by `archive_index.py`’s EXT_TO_KIND over its SCAN_ROOTS (my `git ls-tree` count). Rebuild the index before trusting any count. |
| 11 | **Stale corridor anchor.** "Certified Corridor (UNCHANGED through Stage 41, commit `3fae8c6`)". | `WORKING_STATE.md:10` | `3fae8c6` is 69 commits behind; the corridor itself is unchanged. Quote values, not the old anchor. |
| 12 | **Step 20 window / necessary-condition caveats.** `04_SYNTHESIS` says R29-1 is implied by a limit-ϑ 3-point relaxation, while `seat_psiN` flags the inclusion as unverified; "all known spectral points ≥ϑ" is proved only from the known list. | `04:19`; `seat_psiN.md:150`; `02:14` | Treat R29-1-inclusion and “known list” as **conditional**; they do not affect the two-face reduction. |

---

## 8. Bottom line (one screen)

- **Corridor:** Lean 3.258840066218353 ≤ Θ(C₇) ≤ ϑ≈3.3176672073940954; audited 3.258840754746108517194270523056 < Θ(C₇). Open both ways; width 0.0588.
- **Nothing since local HEAD moved Θ.** Step 16 exact Z4 closure and parity SLP, Step 17’s 4 all-n theorems, Step 18’s lattice/jamming/duals plus Thm 2C-1, and Step 19’s Galois-obstruction audits are the lasting advances; the Step 19 late “new” list is small and explicitly does not move Θ (`LEAD_READ_NOTES.md:371-378`).
- **Frontier after Step 20:** (I) new asymptotic-spectrum point below ϑ on C₇; (II) n-uniform level-≥2 SDP strictly beating the LP rate; plus the just-posed **Q-Ψ** (Delsarte type-LP with strength τd) and the non-convex **MR** condition; the **Las₂⁺ limit** in [3.2721,ϑ]; **Conjecture L / [13,8]₇ / T4-DenseV**; and the **weighted-pentagon** capacity question.
- **Read order and caveats:** §5 and §7. The top-level docs lag the last two steps in several numerical and ordering details; always prefer the Step 19 synthesis + Step 20 syntheses for corrected numbers.

_No source files were modified; only this deliverable was written under `docs/notes/review_2026-12-16/`._
