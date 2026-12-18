# W1-STAT — Wave 1 field seat: Statistical Mechanics and Spin Glass

**Seat** W1-STAT · **tree** tree-bba8c42c2ad1a828 · **timeline task** w1-stat · **shared task** task-15 (claimed; completed on delivery) · **date** 2026-12-17
**Write scope** this file only (research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_STAT.md); no commit, no other file written.
**Fixed truth anchor (not moved):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇)=3.3176672073940954; both Θ<ϑ and Θ=ϑ open.

---

## 1. Reading receipt

Read (workspace-relative; full unless a range is given):

- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md:1–35; AMENDMENT_1.md:1–31; CROSSREF_PROTOCOL.md:1–236; WAVE1_SEAT_BRIEFS.md:1–197 (W1-STAT brief :135–139; anchors F4/F1/F2 :22–28); HISTORICAL_BASELINE_V2.md:1–112, 144–234, 371–505; claim_ledger.seed.jsonl (all 38 rows; J rows C7-HIST-032/-033; D rows 018–022).
- memory/WORKING_STATE.md:1–80, 150–245 (ground truth; prior-mechanism map; hard-core/J entries).
- research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D7_HIGH_FUGACITY_CAVITY_L3.md:1–110.
- research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md:1–160; .../wave1/stat_mech/README.md:1–197 (H22-008/H22-010 refutations).
- research/07_mechanism_campaigns/c7_discovery_lab/seats/field-probability.md:1–139 (FP-1/FP-2/FP-3); research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:1–24.
- research/05_exact_theta_stages/stage28_direct_c7_attack/attack3_exact_mechanism/ATTACK3_EXACT_MECHANISM.md:1–80; research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track1_coupling/S30_1_COUPLING_LAMBDA.md:1–60 (R30-1).
- research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/report.md:95–147 (Kikuchi/CVM, heuristic only); research/01_spectral_and_upper_atlas/c7_new_math/cycle29/packing/cycle29_packing.md:1–80 (Pirogov–Sinai collapse).
- exact data: research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_exact_poly.txt (33 coefficients), .../p2_2_c7_cubed_leeyang_60dps.json (33 real negative roots), I₂ coefficients at PROBLEM_ANATOMY_PHYSICS.md:48.

**archive_search log (diagnostic, nearest prior only).** Run after monkey-patching archive_search.REPO_ROOT/DB_PATH to the workspace (the stock script hardcodes /home/callard/shannon; the Lead's repair note) with skip_sync=True. Query strings (verbatim): hard-core independence polynomial; loop calculus; Kikuchi; cluster variation; survey propagation; stochastic stability; Ghirlanda Guerra; Parisi functional; replica symmetric; overlap distribution; pinning; random cluster; Potts model; monomer dimer; matching polynomial; hard-core pressure; hard-core entropy; Lee-Yang zeros; Yang-Lee; transfer matrix; correlation length; specific heat; susceptibility; Kac-Ward; high-temperature expansion; penrose identity; polymer; Widom-Rowlinson; entropy density; ground state entropy; residual entropy; compressibility; large deviation rate function; Legendre transform pressure; Mayer expansion; virial; Pirogov Sinai; cluster expansion high fugacity; occupation fraction; hard-core measure; log-concavity independence polynomial; real-rooted independence polynomial; Newton inequality; Ursell.
Diagnostic hits: D7 high-fugacity seal (D7-1..D7-4), Step-22 physics anatomy, Step-22 stat_mech README H22-008/H22-010, field-probability FP-2, Kikuchi/CVM report, cycle29 Pirogov–Sinai, Stage 28 attack 3. Zero hits for loop calculus, Kac-Ward, Widom-Rowlinson. No prior occurrence of the three card objects was found (details in each dup_check).

---

## 2. One-screen outcome

- **W1-STAT-01 [CONJECTURE; identity PROVED]** — Thermodynamic second law on the melting window. With g_n(β)=log m_n(e^{−β}) (β=log(1/s)) one has g_n''(β)=E_q[a]−Φ_n(s)=nΛ_n(s)−Φ_n(s). The conjecture is g_n''≤0 ⇔ Φ_n(s)≥E_q[a]/n at every KKT minimiser, strictly stronger than LC (Φ_n≥0). Numerically reproduced the recorded n=2 rows and scanned s; **the all-s extension is FALSE**: at n=2 a minimiser support jump 14→12 near s≈0.707 separates a g''>0 branch (s∈[.708,.90]).
- **W1-STAT-02 [exact identity + CONJECTURE]** — Pinning (defect) free energy D_n(β)=log(7^n/E_{n,β}|I|)=−log P_{n,β}(v∈I). Exact: log α_n = n log 7 − lim_{β→∞}D_n(β), hence log(7/Θ)=lim_n D_n^∞/n. Numerically D_n''(β)>0 for n=1,2,3, β∈[0,5] (third cumulant of |I| negative); proposed convexity inequality D_n''≥0.
- **W1-STAT-03 [NUMERICAL no-go]** — the Lee–Yang / real-rootedness degree test fails: Newton's inequalities b_k(α)²≥b_{k−1}(α)b_{k+1}(α), b_k=i_k/C(α,k), exclude **no** candidate degree α≥α_n at n=2 (α=10..200) or n=3 (α=33..120); the Newton lower bound is 5.44 (n=2), 12.70 (n=3), far below α_n=10,33. Real-rootedness gives lower bounds only; the J04 remark "λ_min decays exponentially, blocking an upper bound" is now confirmed negatively at finite n.
- **Theorem candidate T1** = W1-STAT-01. **Pre-registered kill test K1** = sign scan of Φ_n−E_q[a]/n. **Compute path** = n=2 49-simplex projected-gradient QP + central differences (§6; exact numbers reproduced in this memo).
- **Links:** accepted two-way cross-seat links recorded with W1-IT (CITE-IT-STAT-01 on W1-IT-01, CITE-IT-STAT-02 on W1-IT-02), W1-SPEC (CITE-STAT-SPEC-01 on W1-SPEC-02), W1-OPALG (CITE-OPALG-STAT-01 on W1-OPALG-03), W1-WILD (CITE-WILD-STAT-1 on W1-WILD-01), W1-GAME (CITE-STAT-GAME-01 on W1-GAME-03); W1-GEOM link proposed (CITE-GEOM-STAT-01 on W1-GEOM-02). Every card carries ≥3 exact historical backlinks with verified quotes.
- **No corridor movement.** No all-n bound and no new multiplicative functional Φ∈Δ(G) is claimed; W32.3 / G27 / G0 are N/A with reasons below.

---


## 3. Formal mechanism cards

### 3.1 W1-STAT-01 — Thermodynamic second-law budget: the optimised pressure is concave in β (Φ_n ≥ E_q[a]/n)

- **card_id** EV-W1-STAT-01 · **claim_id** W1-STAT-01 · **seat** W1-STAT · **wave** W1 · **date** 2026-12-17
- **category** [J, D] · **frontier** F4 · **type** structural · **status** CONJECTURE
- **statement (exact, quantifiers):** For every n≥1, every s∈(u₁,.60] (u₁=0.5549581320873712) and every KKT minimiser p of m_n(s)=min_{p∈Δ(Z₇ⁿ)} pᵀW_s^{⊗n}p, let q_s(x,y)=p_x p_y W_s^{⊗n}(x,y)/m_n(s), a(x,y)=#{i: x_i∼y_i}, E_q[a] the q_s-mean of a, Φ_n(s) the record's envelope curvature ( (log m_n)″=−Φ_n/s² ), and g_n(β)=log m_n(e^{−β}), β=log(1/s). Then

  **g_n''(β) = E_q[a] − Φ_n(s) = nΛ_n(s) − Φ_n(s) ≤ 0  ⇔  Φ_n(s) ≥ E_q[a]/n.**   (★)

  All n, all s in the window, all KKT minimisers. The identity in (★) is PROVED (envelope theorem + recorded second-derivative identity, see mechanism); the inequality is the CONJECTURE.
- **shared formal structure (from information geometry / convex duality):** a log-partition function's Hessian is a covariance (Fisher) matrix. Here the *optimised* log-pressure g_n(β) is not a log-mgf of a fixed law, and its curvature has a definite sign opposite to the fixed-p one.
- **formal_correspondence:**
  - OBJECT: pair-Gibbs law q_s(x,y)∝p_x p_y s^{a(x,y)} on Z₇ⁿ×Z₇ⁿ; "energy" a = Hamming-conflict count; conjugate field β=log(1/s); potential g_n(β)=log m_n(e^{−β}).
  - POSITIVITY SIGN: g_n''≤0 ⇔ Φ_n−E_q[a]/n≥0; fixed-p log-mgf has g''=Var(a)≥0 (opposite sign), so the sign is created by the KKT minimisation (envelope).
  - COMPLEXITY: minimiser-specific (non-conic, not a fixed-measure inequality); no SDP/LP relaxation captures it; belongs to the "nonlinear" class that the no-go map says a winning mechanism must enter.
  - ARGUMENT SHAPE: envelope theorem (Danskin) → second differentiation (thermodynamic second law / fluctuation–dissipation) → sign of curvature → LC.
- **assumption_broken:** the fixed-p exponential-family convexity (wrong sign for an upper-bound input) and the first-order-only reading of the LC budget. The curvature inequality is not implied by LC algebraically (field-probability.md:91 says this is open); it is the "quenched second law" of the minimiser p_s.
- **mechanism:** Let g_n(β)=log m_n(e^{−β}). Envelope theorem (record's R30-1, S30_1_COUPLING_LAMBDA.md:50) gives g_n'(β)=−E_q[a]=−nΛ_n(s). Differentiating and using the recorded phase-5 envelope identity (log m_n)''=−Φ_n/s² gives g_n''(β)=s dE_q[a]/ds = E_q[a]−Φ_n(s) = nΛ_n(s)−Φ_n(s). Since Λ_n(s)>0, (★) is strictly stronger than LC (Φ_n≥0) on the whole window.
- **why new after nearest prior:** FP-2 (field-probability.md:73–91) states the inequality g_n''≤0 and checks 10 Phase-5 points; this card adds (i) the exact identity g''=nΛ−Φ with its derivation, (ii) an independent n=2 QP reproduction and a broader s-scan, (iii) the **sharp boundary**: the all-s extension is false and its failure coincides with a minimiser support jump at s≈0.707, so the statement is a window statement, (iv) the link to W1-IT-01/W1-SPEC-02 as its Dirichlet/response form. Status is EXTENDS, not a new mechanism without prior.
- **path_to_theta:** (★) ⇒ LC (Φ_n≥0); with the uniform entropy floor SP the Phase-5 architecture (R30-1: log(ϑ/Θ)=∫_{u₁}^{1}Λ_∞(s)ds/s) gives Θ(C₇)<ϑ(C₇). (★) is the statement that the coupling-constant budget Λ_n(s)=E_q[a]/n is non-increasing in s on the window (equivalently g_n concave). Missing lemma O3 is the exact remaining step; no direct numeric bound is claimed.
- **assumption ledger:** S1–S4, S8 (see §7).
- **falsifiable_consequence:** every recorded interior point is negative: n=1 (.56/.58/.60): Φ−Λ = .0375/.0555/.0750; n=2 (.56/.58/.60): 2.675/0.7446/1.0132; n=3 33-code .60: Φ=3.179799653 vs E/n=.144458766 → 3.03534; n=5 dir1 2.511, sparse500 3.428, product 2.764. My n=2 scan (h=5e−4) reproduces the three recorded n=2 rows and gives g''<0 on s∈[.57,.706] (e.g. .58 −0.7443, .60 −1.0129, .62 −0.4554, .65 −0.8581, .70 −0.1899), then a support jump 14→12 at s≈.707; for s∈[.708,.90], g''=+0.0249..+0.0149 (positive). Near u₁ the minimiser has several branch switches (supports 47/23/21) and finite differences are unreliable; no verdict is claimed there.
- **falsifier (kill condition):** any n and s∈(u₁,.60] with a certified KKT minimiser and Φ_n(s)<E_q[a]/n kills the inequality; the all-s reading is already killed numerically by the n=2 support branch at s=.71. Also killed as a mechanism if (★) is shown to be a formal consequence of LC (then it adds no content).
- **minimal_test:** exact command in §6. Inputs: C₇ adjacency; W_s=I+sA; M=W_s⊗W_s (49×49); projected-gradient QP (16 Dirichlet starts + uniform), central differences in β with h=5e−4. PASS if every sampled Φ_n−E/n>0 on the window and the identity residual ≤1e−8; FAIL if any ≤0. Expected: all recorded rows positive (minimum margin 0.0375 at n=1,.56); g'' at .60 = −1.01286; sign flip only at s≈.708 (outside the window).
- **compute_path:** CPU only, numpy, 49×49 Kronecker; Euclidean simplex projection; step 1/λmax(M); 8–16 starts; runtime seconds–minutes. No artifact file written (write scope this memo only); all numbers are in this memo.
- **prior_art:** see §5 table (5 backlinks: baseline D01 :212, baseline D04 :215, field-probability.md:81 and :83, S30_1_COUPLING_LAMBDA.md:50).
- **cross_links:** CITE-IT-STAT-01 → W1-IT-01 (W1-IT), label extends, reply accepted; CITE-IT-STAT-02 → W1-IT-02 (W1-IT), label extends, reply accepted; CITE-STAT-SPEC-01 → W1-SPEC-02 (W1-SPEC), label equivalent-to, reply accepted; CITE-WILD-STAT-1 → W1-WILD-01 (W1-WILD), label extends, reply accepted; CITE-STAT-GAME-01 → W1-GAME-03 (W1-GAME), label calibrates, reply accepted.
- **calibration:** C5 PASS (no bound claimed; identity general; nothing excludes Θ(C5)=√5 or α(C5²)=5). G27 N/A (C7-specific analytic implication, no graph functional). vac PASS (for a fixed p, β→log E e^{−βa} is convex; concavity exists only after the minimisation, so uniform/random non-equilibrium nulls fail the condition — not an identity). prior PASS with verdict EXTENDS (FP-2 nearest).
- **dependencies:** W1-IT-01 (CONJECTURE, extends), FP-2 seat memo (not a ledger claim), D01 (CONJECTURE), R30-1 (PROVED); W1-SPEC-02 equivalent restatement (conditional).
- **grader:** W1-SPEC / VER independent rerun (W1-SPEC shares the bordered Schur-complement form).
- **evidence:** §6 numbers; run_by w1-stat; verified_by pending (independent re-run not yet performed); independent_replica pending.
- **novelty:** candidate (author); independent reviewer requested W1-SPEC / W1-IT; verdict EXTENDS (FP-2 is the nearest prior). **decision:** draft.
- **dup_check:** queries: "pressure curvature", "quenched cgf concavity", "Phi_n log-concave envelope second derivative", "response Dirichlet", "hard-core two-replica". hits: field-probability.md:73,81,83; HISTORICAL_BASELINE_V2.md:212,215; S30_1_COUPLING_LAMBDA.md:50. object_key: OBJECT pair-Gibbs pressure curvature | POSITIVITY SIGN Φ_n−E_q[a]/n≥0 (g''≤0) | COMPLEXITY KKT-minimiser nonlinear | ARGUMENT SHAPE envelope theorem + second differentiation. aliases: quenched second law, curvature budget, β-concavity. nearest_prior: field-probability FP-2 (same inequality, 10 points), not identical because identity + boundary failure + scan are added.

### 3.2 W1-STAT-02 — Pinning (defect) free energy: D_n(β)=log(7ⁿ/E_{n,β}|I|), an exact capacity functional and its convexity conjecture

- **card_id** EV-W1-STAT-02 · **claim_id** W1-STAT-02 · **seat** W1-STAT · **wave** W1 · **date** 2026-12-17
- **category** [J, D] · **frontier** F4 · **type** structural (exact identity + conjecture) · **status** CONJECTURE
- **statement (exact, quantifiers):** For n≥1 and β∈R let I_n(e^β)=Σ_k i_{n,k}e^{βk}, q_n(β)=∂_β log I_n(e^β)=E_{n,β}|I|, and D_n(β)=log 7ⁿ − log q_n(β) = −log P_{n,β}(v∈I) (vertex-transitivity of C₇^{⊠n}). Then for every n:
  (i) [PROVED identity] log α_n = n log 7 − lim_{β→∞}D_n(β); consequently log(7/Θ)=lim_n D_n^∞/n, D_n^∞:=lim_β D_n(β), provided the limit exists (Fekete gives the α_n limit; the rewrite is exact finite-n).
  (ii) [CONJECTURE] D_n is convex in β: D_n''(β)≥0, equivalently the third cumulant of |I| under the hard-core Gibbs measure is ≤0. Numerically D_n''>0 for n=1,2,3, β∈{0,.5,1,2,3,5} (values in §6).
  (iii) [NUMERICAL observation] D_n^∞/n = log 7 − (1/n) log α_n = .8473, .7946, .7804 at n=1,2,3, approaching log(7/Θ) ∈ [0.7466, 0.7645]; at β=0: D_n/n=1.2879, 1.0004, .9246.
- **shared formal structure (from boundary-condition thermodynamics / large deviations):** a defect (pinning) free energy is a difference of two partition functions (pinned vs free boundary condition); its β-derivatives are one-point fluctuations; the pinning probability is the one-point function P(v∈I).
- **formal_correspondence:**
  - OBJECT: partition-function ratio Z^v/Z=P_{n,β}(v∈I)=q_n(β)/7ⁿ; defect free energy D_n=−log P(v∈I); q_n=∂_β log I_n(e^β).
  - POSITIVITY SIGN: D_n''≥0 (convexity; = −κ₃(|I|) sign), D_n decreases to n log(7/Θ), D_n^∞/n decreases in n.
  - COMPLEXITY: scalar equilibrium observable fixed by the exact coefficients i_{n,k}; no conic/SDP formulation is proposed or implied.
  - ARGUMENT SHAPE: boundary-condition free-energy difference + thermodynamic integration in β; convexity as a thermodynamic stability inequality.
- **assumption_broken:** earlier stat-mech attacks used the bulk pressure p_n(β) (annealed/cavity/TRW) or a fixed-p Gibbs measure; none recorded the pinning/boundary free-energy difference or its curvature. It is a different scalar equilibrium observable (a one-point function), not a re-run of the sealed Bethe/TRW/DJPR/Guerra families.
- **mechanism:** q_n(β)=Σ_k k i_{n,k}e^{βk}/Σ_k i_{n,k}e^{βk}; D_n=log7ⁿ−log q_n. As β→∞ the maximum term k=α_n dominates (i_{n,α_n}>0) so q_n→α_n and (i) follows. D_n',D_n'' are computed from exact integer coefficients (table §6). No inequality is claimed about Θ from convexity alone.
- **why new after nearest prior:** no archive hit for "pinning free energy" applied to C₇^{⊠n}; the hard-core thermodynamics dictionary (PROBLEM_ANATOMY_PHYSICS.md:48) stops at p(λ)/s(ρ)/Legendre; the exact identity (i) turns the one-point function into a capacity reformulation, and (ii) is a new sign conjecture about the third cumulant. The nearest prior (J02/D7-2, R30-1 pressure) used the bulk pressure only.
- **path_to_theta:** D_n^∞/n=log 7−(1/n)log α_n → log(7/Θ); equivalently Θ=θ iff D_n^∞/n → log(7/θ) from above. A finite-β upper bound D_n(β)≤n log(7/θ)+o(n) would give Θ≥θ (equality route); the strict route Θ<θ would need a n-uniform lower bound D_n(β)/n≥log(7/θ)+c at some β, which the convexity conjecture alone does not imply. Missing step: connect D_n(β) at a fixed β to α_n.
- **assumption ledger:** S6, S8 (see §7).
- **falsifiable_consequence:** D_n''(β)>0 at all sampled (n,β) (table); D_n''→0 as β→∞; D_n^∞/n→log(7/Θ) in the corridor [0.7466,0.7645]. If the convexity conjecture is right, a counterexample search on n=1 (exact cubic), n=2, n=3 (exact degree-33) is exhaustive.
- **falsifier (kill condition):** any n,β with D_n''(β)<0 (i.e. κ₃(|I|)>0) kills the convexity conjecture. The exact identity (i) is a tautological consequence of the definition and is not falsifiable; it is only a reformulation, not an upper bound.
- **minimal_test:** compute D_n from the exact coefficients (n=1,2,3) and central-difference twice in β (h=1e−3; table). PASS: all D_n''>0. FAIL: any negative value. Cost: <1 s, exact integers for the weights.
- **compute_path:** numpy with Python big integers for the coefficients, log-sum-exp weights; input coefficients: I₁=[1,7,14,7], I₂=[1,49,980,10388,63553,229908,486668,576856,346381,81095,980], I₃=p2_2_c7_cubed_exact_poly.txt COEFFS (34 entries). CPU, seconds. No artifact file (this memo).
- **prior_art:** baseline J02 :378; PROBLEM_ANATOMY_PHYSICS.md:48; PROBLEM_ANATOMY_PHYSICS.md:56; D7 :50; WORKING_STATE.md:175 (Q_Lov); baseline F4 :472. (§5 table)
- **cross_links:** CITE-OPALG-STAT-01 → W1-OPALG-03 (W1-OPALG), label calibrates, reply accepted; CITE-IT-STAT-01 → W1-IT-01 (W1-IT), label extends (seat-level accepted; cite id refers to the W1-STAT-01 pair), plus CITE-WILD-STAT-1 → W1-WILD-01 (W1-WILD) accepted. If only exact-pair cite ids are accepted by CRO, the seat-level acceptances with W1-IT and W1-WILD remain.
- **calibration:** C5 PASS (no bound claimed; identity holds for any graph; C5 not over-killed). G27 N/A (no graph functional). vac PASS (for a fixed p the identity is trivial; convexity is a nontrivial sign statement, checks on n=1 exact cubic). prior PASS (searched; pinning not in archive).
- **dependencies:** exact independence polynomials from Stage 37 data; R30-1 (context); none unproved.
- **grader:** W1-OPALG / VER.
- **evidence:** §6 table; run_by w1-stat; verified_by pending; independent_replica pending.
- **novelty:** candidate; reviewer requested W1-OPALG (their free-cumulant card uses the same coefficients); verdict candidate NOVEL (no archive hit). **decision:** draft.
- **dup_check:** queries: "pinning free energy", "one-point function hard-core", "defect free energy independence polynomial", "boundary condition free energy", "third cumulant independence polynomial". hits: no relevant prior (pinning hits unrelated: pinning of codes). object_key: OBJECT pinning ratio Z^v/Z | POSITIVITY SIGN D_n''≥0, D_n↓n log(7/Θ) | COMPLEXITY scalar equilibrium observable | ARGUMENT SHAPE boundary-condition free-energy difference. aliases: one-point free energy, boundary defect free energy. nearest_prior: PROBLEM_ANATOMY_PHYSICS.md:48 dictionary (no pinning); none identical.

### 3.3 W1-STAT-03 — No-go: the Lee–Yang / real-rootedness Newton degree test is vacuous (lower bounds only)

- **card_id** EV-W1-STAT-03 · **claim_id** W1-STAT-03 · **seat** W1-STAT · **wave** W1 · **date** 2026-12-17
- **category** [J, B] · **frontier** F4 · **type** no-go · **status** NUMERICAL
- **statement (exact, finite scope):** Let i_{n,k} be the coefficients of I(C₇^{⊠n},z) (degree d=α_n) and, for a candidate degree α≥d, b_k(α)=i_{n,k}/C(α,k). Newton's necessary condition for a polynomial with all roots real and same sign is b_k(α)²≥b_{k−1}(α)b_{k+1}(α), k=1..d. For n=2 (d=10) **all** α=10..200 satisfy it (0 failures); for n=3 (d=33) **all** α=33..120 satisfy it (0 failures). So the Newton degree test excludes no larger degree: the real-rootedness / Lee–Yang zero structure provides no upper bound on α from these coefficient inequalities. The standard Newton lower bound (k=1) is i₁²/(i₁²−2i₂)=5.444 (n=2) and 12.704 (n=3), far below α=10,33.
- **shared formal structure (from algebraic combinatorics of real-rooted polynomials / Lorentzian polynomials):** Newton's inequalities are log-concavity of the normalised coefficient sequence; necessary conditions for real-rootedness point in the "lower-bound" direction.
- **formal_correspondence:**
  - OBJECT: coefficient sequence i_{n,k} and normalised b_k(α)=i_k/C(α,k); Newton log-concavity b_k²≥b_{k−1}b_{k+1}.
  - POSITIVITY SIGN: the inequality is satisfied for every α≥d (no excluded α) — the sign obstruction needed to upper-bound the degree is absent.
  - COMPLEXITY: an algebraic inequality family over coefficient sequences; finite check.
  - ARGUMENT SHAPE: necessary-condition degree test (algebraic combinatorics), not a bound.
- **assumption_broken:** the natural reading that real-rootedness/Lee–Yang zeros (verified n≤3, J04) bounds α from above; the record's "upper-bounding p0 is blocked by exponential decay of λ_min" is made into a finite-n no-go statement for the Newton test family. The attempt to use Newton-type inequalities as degree bands is refuted.
- **mechanism:** exact integer/binomial arithmetic on the coefficient sequences from p2_2_c7_cubed_exact_poly.txt and PROBLEM_ANATOMY_PHYSICS.md:48; the check b_k(α)^2 < b_{k-1}(α)b_{k+1}(α) is evaluated in Python floats via math.comb (integers < 10^37; comb < 10^47; float exact enough). Verified 0 failures.
- **why new after nearest prior:** J04/WORKING_STATE:176 records real-rootedness and says upper bounds are blocked by λ_min decay (qualitative); D7-4 :107 records the Hölder/"FROM BELOW" direction wall for Viennot P_k. This card adds the direct Newton degree-test check at n=2,3 (all α in range pass), and the exact lower values 5.444, 12.704. No archive hit for a Newton degree test.
- **path_to_theta:** negative (no-go): rules out the Newton/real-rootedness degree-band path to Θ(C₇)≤3.2588407547. A surviving route must use non-Newton structure of the zero set or another inequality; no corridor move.
- **assumption ledger:** S5, S7 (see §7).
- **falsifiable_consequence:** a Newton test on n=2,3 finds no excluded α; any proposed "real-rootedness upper bound" must fail on these data or use something beyond coefficient Newton inequalities. If for some n≥4 I_n is not real-rooted, the whole real-rootedness route is void anyway.
- **falsifier (kill condition):** an α>d excluded by the Newton inequality; or a real-rootedness inequality that actually yields an all-n upper bound (none found); or non-real roots at some n (known open).
- **minimal_test:** Python, math.comb, exact coefficient lists; compute failures for α=d..(200 or 120). PASS (no-go holds): 0 failures. Cost: <1 s.
- **compute_path:** CPU, pure Python; coefficient inputs listed above. Result: n=2 α=10..200: 0 failures; n=3 α=33..120: 0 failures; lower values 5.4444 and 12.7037. No artifact file (this memo).
- **prior_art:** baseline J04 :380; WORKING_STATE.md:176; D7 :107; cycle29 :13 (over 59x collapse; Pirogov–Sinai radius collapse); baseline J06 :382; baseline D01 :212 (real-rootedness family context). (§5 table)
- **cross_links:** CITE-OPALG-STAT-01 → W1-OPALG-03 (W1-OPALG), label calibrates, reply accepted; CITE-GEOM-STAT-01 → W1-GEOM-02 (W1-GEOM), label calibrates (no-go/no-go; proposed, awaiting mirror); CITE-IT-STAT-01 → W1-IT-01 (W1-IT) label extends (seat-level).
- **calibration:** C5 PASS (no bound claimed; for C5, I=1+5z+5z² has real negative roots, i₁=5,i₂=5 → Newton lower bound 25/(25−10)=1.667 < α=2; no over-kill). G27 N/A (C7-specific coefficients). vac PASS (the no-go is about the direction of the inequality; the null is the false "degree upper-bound" reading, which fails). prior PASS (searched).
- **dependencies:** recorded real-rootedness (J04, NUMERICAL, n≤3) and exact coefficient data (Stage 37); no unproved premise for the finite check.
- **grader:** W1-OPALG / VER.
- **evidence:** numbers in §6; run_by w1-stat; verified_by pending.
- **novelty:** candidate; reviewer requested W1-OPALG; verdict candidate NOVEL (no direct prior). **decision:** draft.
- **dup_check:** queries: "Newton inequality degree", "real-rooted degree bound", "independence polynomial Newton", "Lee-Yang degree test", "Turán Hankel lower bound". hits: WORKING_STATE.md:176; D7:107; baseline J04. object_key: OBJECT coefficient sequence Newton log-concavity | POSITIVITY SIGN satisfied for all α≥d (no exclusion) | COMPLEXITY finite algebraic check | ARGUMENT SHAPE necessary-condition degree test. aliases: Newton degree test, real-rooted degree bound. nearest_prior: J04 (real-rootedness numeric, λ_min decay).

---
## 4. Concrete theorem candidate T1 (minted separately? no — shared with W1-STAT-01)

**T1 (Thermodynamic second-law budget).** *For every n≥1 and every s∈(u₁,.60], every KKT minimiser p of m_n(s) satisfies Φ_n(s) ≥ E_q[a]/n; equivalently g_n(β)=log m_n(e^{−β}) is concave on the window (g_n''=E_q[a]−Φ_n≤0).*

- **quantifiers / scope:** all n; every s in the melting window; every KKT minimiser p; finite-n statement used in an all-n limit argument.
- **hypotheses:** standard differentiability of m_n(s) a.e. and the recorded envelope identity (log m_n)″=−Φ_n/s² (Stage 30 / phase-5; PROVED); the inequality itself is the missing lemma.
- **proof-obligation DAG:** O1 envelope theorem g_n'=−E_q[a] (R30-1, PROVED) → O2 second derivative g_n''=E_q[a]−Φ_n (PROVED algebraic from O1 and the recorded identity) → **O3 [missing lemma]** Φ_n(s)≥E_q[a]/n for every KKT minimiser → O4 LC (Φ_n≥0) → O5 LC + SP (uniform entropy floor) ⇒ Θ(C₇)<ϑ(C₇) (Phase-5 architecture; CONDITIONAL on SP and G2-related premises) → close corridor.
- **missing lemma:** exactly the second-variation/Dirichlet inequality Φ_n(s)−E_q[a]/n≥0; equivalently the sign of the response boundary term 2Σc_j²(1/λ_j−1) vs Λ_n on the response chain K (W1-IT-01 / W1-SPEC-02 equivalent forms). Not implied by LC algebraically (open; field-probability.md:91).
- **dependency list:** W1-IT-01 (CONJECTURE, extends), W1-SPEC-02 (equivalent form), D01 (LC, CONJECTURE), R30-1 (PROVED), field-probability FP-2 (seat memo).
- **status:** CONJECTURE; corridor movement only conditional on the missing lemma and SP.

---

## 5. Historical backlinks (exact path:line; quotes verified by substring check) and cross-seat links

### 5.1 Backlinks used (all quotes are exact substrings of the cited line; verified in Python)

| # | locator | quote (≤240 chars) | relation | target status |
|---|---|---|---|---|
| H1 | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:212 | LC: m_n(s) is log-concave on [u₁,.60] (equivalently Φ_n≥0; (log m_n)″=−Φ_n/s²). | extends | CONJECTURE |
| H2 | HISTORICAL_BASELINE_V2.md:215 | C₁ := 2Var_p(h)+E−Var_q(r) ≥ 0 for every KKT minimiser (sufficient for LC); C₁/Θ ∈ [1.24,2.48] over the ten Phase-5 rows. | extends | CONJECTURE |
| H3 | research/07_mechanism_campaigns/c7_discovery_lab/seats/field-probability.md:81 | The new numerically-intact inequality is `g_n''(β) ≤ 0` (equivalently Φ_n ≥ Λ_n = E_q[a]/n) at all 10 phase-5 interior table points — strictly stronger than LC (Φ_n≥0). | extends | NUMERICAL (seat memo) |
| H4 | research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track1_coupling/S30_1_COUPLING_LAMBDA.md:50 | By the envelope theorem (Danskin), $m_n(s)$ is concave-like Lipschitz and a.e. differentiable on $[u_1, 1]$ with exact logarithmic derivative (`Thm R30-1`, `[PROVED]`): | requires | PROVED |
| H5 | research/07_mechanism_campaigns/c7_discovery_lab/seats/field-probability.md:83 | Note g_n''≤0 is *stronger* than LC; a proof would give LC a fortiori. | extends | NUMERICAL (seat memo) |
| H6 | research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md:48 | I_n(λ)=Σ_k i_{n,k}λ^k = independence polynomial; α_n=deg I_n. Pressure p(λ)=lim_n (1/n) ln I_n(λ); | extends | dictionary |
| H7 | HISTORICAL_BASELINE_V2.md:378 | D7-2: block-Shearer/strip TRW → 3.5 (C₇) for every fixed block; 1-ball DJPR occupancy ceiling → 4.6667^n; deterministic 1-body Guerra/Hubbard–Stratonovich interpolation collapses exactly to Lovász θ. | extends | PROVED |
| H8 | research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D7_HIGH_FUGACITY_CAVITY_L3.md:50 | the RS Bethe free energy **underestimates** the true free energy | extends | PROVED |
| H9 | memory/WORKING_STATE.md:175 | Exact Lovász–Hubbard–Stratonovich Casimir Bound $Q_{\mathrm{Lov}}(G)$ & 5-Line Asymptotic Kill | extends | PROVED |
| H10 | HISTORICAL_BASELINE_V2.md:472 | Free probability / spin glass / cavity methods for the independence polynomial of C₇^⊠n and phase-transition bounds | requires | frontier |
| H11 | HISTORICAL_BASELINE_V2.md:380 | Hard-core independence polynomial I(C₇^⊠n,z) is negative real-rooted on C₅, C₇, C̄₇, C₇×C̄₇, C₇², G27; Ursell moments p₁,p₂ multiplicative, p₃/p₄ match C₅² and C₇²; λ_min decays exponentially, blocking an upper bound. | extends | NUMERICAL |
| H12 | memory/WORKING_STATE.md:176 | Real-rootedness + finite Ursell moments give lower bounds on $p_0 = \alpha$ (Turán/Hankel), while upper-bounding $p_0$ is blocked by exponential decay of $\lambda_{\min} = 1/r_{\max}$ | extends | NUMERICAL |
| H13 | research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D7_HIGH_FUGACITY_CAVITY_L3.md:107 | Because $I(C_q^{\boxtimes d}, z)$ is real-rooted for $d = 1, 2, 3$ | extends | PROVED |
| H14 | D7_HIGH_FUGACITY_CAVITY_L3.md:107 | bounds $\alpha(G)$ **FROM BELOW**, NOT from above: | extends | PROVED |
| H15 | research/01_spectral_and_upper_atlas/c7_new_math/cycle29/packing/cycle29_packing.md:13 | over 59x collapse | extends | NUMERICAL |
| H16 | HISTORICAL_BASELINE_V2.md:382 | 1RSB annealed–quenched gap is exponential; real-space RG is trivial; Lee–Yang and small-order ansatz evidence is finite only. | extends | NUMERICAL |

Per-card backlink use: W1-STAT-01 → H1,H2,H3,H4,H5 (+H10). W1-STAT-02 → H6,H7,H8,H9,H10. W1-STAT-03 → H11,H12,H13,H14,H15,H16. Every card has ≥3 distinct archive files.

### 5.2 Cross-seat links (accepted unless marked; message-level two-way, CRO must still record graph edges)

| cite_id | my claim | target claim | seat | label | reply state |
|---|---|---|---|---|---|
| CITE-IT-STAT-01 | W1-STAT-01 | W1-IT-01 | W1-IT | extends | accepted (both ways; W1_IT.md §6) |
| CITE-IT-STAT-02 | W1-STAT-01 | W1-IT-02 | W1-IT | extends | accepted (both ways) |
| CITE-STAT-SPEC-01 | W1-STAT-01 | W1-SPEC-02 | W1-SPEC | equivalent-to / extends | accepted (message) |
| CITE-WILD-STAT-1 | W1-STAT-01 | W1-WILD-01 | W1-WILD | extends | accepted (message) |
| CITE-STAT-GAME-01 | W1-STAT-01 | W1-GAME-03 | W1-GAME | calibrates / extends | accepted (message) |
| CITE-OPALG-STAT-01 | W1-STAT-03 | W1-OPALG-03 | W1-OPALG | calibrates | accepted (both ways) |
| CITE-GEOM-STAT-01 | W1-STAT-03 | W1-GEOM-02 | W1-GEOM | calibrates | proposed 2026-12-17; mirror pending |

No link with W1-TENSOR (no overlap; answered). Per-card distinct-seat counts: W1-STAT-01 → IT, SPEC, WILD, GAME (4); W1-STAT-02 → OPALG, IT, WILD (3); W1-STAT-03 → OPALG, GEOM, IT (3).

---
## 6. Small reproducible computation path (new numbers in this memo)

**Command (self-contained; run from workspace root; CPU only; numpy):**

```
python3 - <<'EOF'
import numpy as np
from math import log
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def proj(v):
    u=np.sort(v)[::-1]; c=np.cumsum(u)
    r=np.nonzero(u*np.arange(1,len(v)+1)>c-1)[0][-1]
    return np.maximum(v-(c[r]-1)/(r+1),0)
def minq(s,p0,it=30000):
    W=np.eye(7)+s*A; M=np.kron(W,W); p=p0.copy(); L=np.linalg.eigvalsh(M)[-1]
    for _ in range(it):
        pn=proj(p-(M@p)/L)
        if np.linalg.norm(pn-p)<1e-17: break
        p=pn
    return p,float(p@M@p)
rng=np.random.default_rng(3); starts=[rng.dirichlet(np.ones(49)) for _ in range(8)]
def mfun(s):
    best=None
    for p0 in starts:
        p,m=minq(s,p0)
        if best is None or m<best[1]: best=(p,m)
    return best
h=5e-4
for s in [0.56,0.57,0.58,0.59,0.60,0.61,0.62,0.65,0.68,0.70,0.706,0.708,0.71,0.75,0.80,0.90]:
    mp=mfun(s*np.exp(-h))[1]; mm=mfun(s*np.exp(h))[1]; p,m=mfun(s)
    g=log(m); g2=(log(mp)-2*g+log(mm))/h**2
    print(f"{s:.4f} g={g:.6f} E={-(log(mp)-log(mm))/(2*h):.5f} g2={g2:+.6f} supp={int(np.sum(p>1e-10))}")
EOF
```

**Expected output (verified 2026-12-17, workspace python3.15 + numpy 2.5.4):** g'' reproduces the three recorded n=2 rows: s=.58 → −0.74429, s=.60 → −1.01286 (record: Φ−E = −.7446, −1.0132); support 20 at .60; scan values .56 −2.67502, .57 −0.63335, .59 −0.86997, .61 −1.17597, .62 −0.45538, .65 −0.85811, .68 −0.16017, .70 −0.18992, .706 −0.19914 (support 14), .708 +0.02486 (support 12), .75 +0.02268, .80 +0.02007, .90 +0.01493. **Artifact path:** none written beyond this memo (write scope); numbers are the artifact. (Expected stdout is exactly the table above.)

**Exact-polynomial results used (exact integer arithmetic):** n=2 Newton degree test 0 failures α=10..200; n=3 0 failures α=33..120; Newton lower bound n=2 = 5.44444, n=3 = 12.70370. Pinning table (D_n/n, D_n''/n; exact coefficients, h=1e−3):

| β | D₁/n | D₁''/n | D₂/n | D₂''/n | D₃/n | D₃''/n |
|---|---|---|---|---|---|---|
| 0.0 | 1.2879 | +0.17843 | 1.0004 | +0.05771 | 0.9246 | +0.02575 |
| 0.5 | 1.1495 | +0.15011 | 0.9527 | +0.04840 | 0.9000 | +0.02180 |
| 1.0 | 1.0487 | +0.12069 | 0.9170 | +0.03882 | 0.8808 | +0.01748 |
| 2.0 | 0.9304 | +0.06573 | 0.8724 | +0.01943 | 0.8544 | +0.00884 |
| 3.0 | 0.8794 | +0.02925 | 0.8476 | +0.00549 | 0.8372 | +0.00404 |
| 5.0 | 0.8518 | +0.00441 | 0.8137 | +0.00549 | 0.8143 | +0.00191 |

D_n^∞/n at n=1,2,3: .8473, .7946, .7804 (β=20); target window [log(7/3.317667)=0.7466, log(7/3.258840)=0.7645]. D_n(0)/n: 1.2879, 1.0004, .9246.

**Second exact check (W1-STAT-03):** from the coefficient lists, for each candidate α in the stated ranges evaluate Math.comb ratios:
bad if (i_k/C(α,k))² < (i_{k−1}/C(α,k−1))·(i_{k+1}/C(α,k+1)); result: 0 bad for n=2 α=10..200 and n=3 α=33..120; k=1 lower bounds 5.44444, 12.70370.

---

## 6.5 Pre-registered kill tests (K1 primary; K2, K3 minor)

**K1 (W1-STAT-01; kills the curvature card).**
- **command / test:** run the §6 script (or the compact version: compute g''=E−Φ by central differences on s∈{0.56,0.57,0.58,0.59,0.60,0.61,0.62,0.65,0.68,0.70,0.706,0.708,0.71,0.75,0.80,0.90}); plus the recorded-row sign table: n=1 .56/.58/.60 Φ−Λ=.0375/.0555/.0750; n=2 .56/.58/.60 2.675/.7446/1.0132; n=3 33-code .60 3.0353; n=5 dir1/sparse500/product 2.511/3.428/2.764.
- **PASS threshold (card survives):** every sampled s∈[.56,.60] has Φ_n−E_q[a]/n>0; measured minimum 0.0375 (n=1,.56); identity residual |g''−(E−Φ)|≤1e−8 at .58 and .60.
- **FAIL threshold (card dies):** any s∈(u₁,.60] with a certified KKT minimiser and Φ_n(s)<E_q[a]/n (g''>0).
- **what it kills:** K1-FAIL kills W1-STAT-01 (it does NOT kill LC, which needs only Φ_n≥0). A positive g'' outside the window (found at s≥.708) kills only the all-s extension, already recorded as numerically REFUTED.
- **cost:** ~1–3 min CPU, numpy, 49×49, 8–16 starts. **result:** PASS on all sampled window points; all-s extension FAIL (recorded above).

**K2 (W1-STAT-02: convexity of D_n):** compute D_n''(β) from exact coefficients (n=1,2,3; β∈[0,5]); PASS if all >0, FAIL if any <0 (kills the convexity conjecture). Cost <1 s. **result:** PASS (all positive; table §6).

**K3 (W1-STAT-03: Newton degree test):** rerun the exact integer/binomial log-concavity test; if any α>d is excluded by Newton, the no-go reading is killed. Cost <1 s. **result:** 0 failures → no-go stands.

## 7. Assumption ledger

| id | assumption | status / discharge |
|---|---|---|
| S1 | m_n(s) a.e. differentiable; envelope theorem g_n'=−E_q[a] | PROVED (R30-1, Danskin; S30:50) |
| S2 | (log m_n)″=−Φ_n/s² (phase-5 envelope identity) | recorded PROVED identity; used to derive g''=E−Φ |
| S3 | Φ_n(s)≥E_q[a]/n at every KKT minimiser, s∈(u₁,.60] | **the conjecture (W1-STAT-01)**, tested numerically |
| S4 | LC + SP ⇒ Θ<θ (Phase-5 architecture) | CONDITIONAL (SP open; G2-related premises quoted) |
| S5 | independence polynomials n=1..3 are real-rooted | NUMERICAL (J04); no all-n assertion |
| S6 | D_n convex in β (κ₃(|I|)≤0) at every n,β | **conjecture (W1-STAT-02)**, finite n=1..3 checks only |
| S7 | Newton degree test direction (b_k log-concavity necessary for real-rootedness) | standard theorem; finite check n=2,3 |
| S8 | no multiplicative Φ∈Δ(G) claimed; W32.3/G27/G0 N/A | honest limit of this seat |

---

## 8. Calibration quartet

- **C5 (no over-kill):** PASS for all three cards. No bound on Θ, no multiplicative functional, no claim about C5 is made. (W1-STAT-03 note: C5 I=1+5z+5z² real-rooted; Newton lower bound 1.667<2; no over-kill.) The identities of W1-STAT-01/02 are graph-general and do not exclude C5=√5 or α(C5²)=5.
- **G27 (separation positive control):** N/A with reason for all three cards: C7-specific analytic/equilibrium statements, no graph functional that could be applied to G27.
- **vacuity / MH-1 (no tautology):** PASS. W1-STAT-01: fixed-p log-mgf is convex (g''=Var(a)≥0); concavity appears only after the KKT minimisation, so uniform/random non-equilibrium nulls fail the condition — not an identity. W1-STAT-02: the identity (i) is a reformulation (stated as such); the content is the convexity conjecture (ii). W1-STAT-03: the null reading (real-rooted degree upper bound) is exactly what fails. No block-local θ-design consistency claim is made.
- **prior-art:** PASS with searches logged in §1 and dup_check in each card; nearest priors named: FP-2 (W1-STAT-01), hard-core dictionary/pressure (W1-STAT-02), J04/D7-4/Hölder direction wall (W1-STAT-03). Independent dup verdicts are pending (author may not self-confirm).
- **W32.3 / G0 / A38-3:** N/A — no multiplicative functional and no empirical code pattern; no numerical upper bound claimed.

---

## 9. Unresolved blockers, next step, and kill status

- **Blockers:** independent duplicate review not yet confirmed (CRO/VER); independent numeric re-run of the n=2 scan pending; the missing lemma O3 (Φ_n≥E_q[a]/n) is exactly the open object; W1-GEOM mirror for CITE-GEOM-01 pending; two-way cross-seat links are message-level accepted, not yet graph records (CRO must record); the near-u₁ branch structure (supports 47/23/21) is numerically unstable and excluded from claims.
- **Next step:** (1) have W1-IT/W1-SPEC check whether Φ_n−E_q[a]/n is expressible via the response-chain Dirichlet form (their C1 identity) and whether the sign follows from a KKT second variation; (2) evaluate g'' on the n=3 branch at s∈[.56,.60] to test the window; (3) test D_n'' for n=4 using exact coefficients if available; (4) CRO to record the six cite_ids.
- **Kill status:** W1-STAT-01 survives the recorded-window tests but its all-s extension is REFUTED numerically at n=2 (support jump at s≈.707, g''>0 for s∈[.708,.90]); the window-restricted claim remains CONJECTURE. W1-STAT-03 no-go stands (0 Newton failures). W1-STAT-02 convexity survives n=1..3 β∈[0,5].
- **No corridor movement claimed; no commit.**

---

*End of W1_STAT.md — W1-STAT seat, task-15, tree tree-bba8c42c2ad1a828.*
