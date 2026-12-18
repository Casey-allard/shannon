# Shannon $\Theta(C_7)$ — Living Working State

*This is the single compact working-memory anchor for `/home/callard/shannon`. Full 50-campaign / 4,145-file history (`.md`, `.lean`, `.tex`, `.py`, `.cpp`, `.cu`) lives at zero context cost in `memory/ARCHIVE_INDEX.sqlite` and is queried on demand via `scripts/archive_search.py`.*

---

## 1. Ground Truth & Calibration Compass

- **Target:** Exact asymptotic Shannon capacity $\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}((\mathbb{R}/3.5\mathbb{Z})^n)^{1/n}$.
- **Certified Corridor (UNCHANGED through Stage 41, commit `3fae8c6`):**
  - Pure-kernel Lean 4 (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`, read-only): `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954`
  - Independently audited `d = 700` `C23` lower checkpoint (`500,650,591` pairs verified `0` conflicts): `3.2588407547461085 < Theta(C_7) <= vartheta(C_7) = 7*cos(pi/7)/(1 + cos(pi/7))`
- **Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain completely open.**
- **Calibration Quartet (Diagnostic Compass — test new ideas here FIRST):**
  1. **`W32.3` Complement-Sacrifice Window:** Any multiplicative $\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_5) = \sqrt{5}$ and $\Phi(C_7) < \vartheta(C_7)$ MUST place $\Phi(\overline{C_7}) \in (2.109916264,\; \sqrt{5} \approx 2.236067978]$.
  2. **Gate `G1` ($C_5^{\boxtimes 2m}$ linear AND nonlinear keyed-flat):** Must NOT over-kill $C_5$ (`Theta(C_5) = sqrt(5)` is exact even on nonlinear keyed-flat $C_5^4$ codes).
  3. **Ghost `G0` & Null `A38-3`:** Upper bounds must separate exact zero-conflict `{0,1}` codes from positive-conflict flat random ghosts (`G0`); empirical code patterns must beat size-matched random-MIS nulls (`A38-3`).
  4. **Positive Control (`Haemers G_27`):** `Theta(G_27) <= 7 < 9 = vartheta(G_27)` (known gap; `alpha(G_27^n) <= (7^n + 5^n)/2`, Stage 41 `Thm CS41-G27-Inertia`).

---

## 2. Diagnostic Map of Prior Mechanisms (Which Hidden Assumption Must Break!)

*Diagnostic map ONLY — never a stop sign. Always query `scripts/archive_search.py "<terms>"` to inspect the exact prior stage before building on or mutating any family below.*

1. **Constant-Degree Positivity / SDP / Quantum-Sound Relaxations (`-> vartheta` or `>= 3.2721`):**
   - Covers $\otimes$-closed copositive cones, $\vartheta', \vartheta^+$, 3-pt SDP (`Stage 35 Thm 35-T1.1`), `Las_{1.5}`, `Las_2^+` & `Las_2^{signed}` (Stage 41 supermultiplicativity + Opus Cor `A41-4`: $L_\infty^+(C_7) \ge 3.2721 > \text{C23}$, $L_\infty^{\mathrm{signed}}(G_{27}) \ge 7.31 > 7$), `NPA_k`, Parrilo $\mathcal{K}_1/\mathcal{K}_2$, Whole-Cube/Wilson-loop, abelian & non-abelian $SU(2)$ phase erasure (`H4`, `CS41-SU2-Quaternionic`), and univariate fixed-matrix Chebyshev SOS (`CS41-Chebyshev-Barrier`: $\Omega(7^{n/2})$ degree).
   - *Hidden assumption to break:* Constant degree / quantum-sound convexity (a single qutrit achieves $\vartheta(C_7)$) or univariate single-matrix SOS.
2. **Linear Rank / Submodular Valuations / Partition-Rank / Tensor Cuts (`>= 3.5`):**
   - Covers Haemers, fractional Haemers, slice rank, all-$s$ $\boxtimes$-sound partition rank & OpenAI Nov 24 `R1` crossing sums at EVERY order $s \ge 2$ and EVERY characteristic (Stage 41 flagship `CS41-All-s-PR` / `CS41-Cross-All-s`), modular/submodular valuations (fields, Artinian rings, semifinite vN algebras, 2-quasitraces), all rank-1 contractive $\ell_p$ (`p=2` unique), all unitarily invariant oblique idempotents, Plücker/Klein-quadric, and $\mathcal{H}_f^{\mathbb{H}} \equiv \mathcal{H}_f^{\mathbb{C}}$.
   - *Hidden assumption to break:* Submodularity / Grassmann rank / tensor-network cut monotonicity.
3. **Fixed-$k$ / $o(n)$-Marginal / Local-Slice / Entropic / Single-Marginal Entanglement (`p_F = 0.9479^n -> 0`):**
   - Covers $N_+^{o(n)}$, fixed-$r$ torus / `OA`, `C_6` radius-2 immersion (`B11`), single-marginal $\mathcal{DNN}$ entanglement entropy (`B13`: `3.6394^n`), smeared-slice `H_k` LPs (snap to $\vartheta^n$ at $n \ge k+2$), polymatroids (`Shannon == ZY98 == Ingleton`), cube-smear `EPnI`, Vertex-Bethe/TRW/Guerra/`Viennot`, and `Box`-complex cohomology (`<= 2`).
   - *Hidden assumption to break:* Fixed-order / local projection that dilutes when brick volume fraction $p_F = (2\vartheta/7)^n = 0.9479^n \to 0$.
4. **Unsigned Fourier Magnitude / Inverse Theorems / Phase-Retrieval & Checkerboard Probes:**
   - Covers universal giant-mode/Bohr/skewed-box inverse theorems (`Stage 36 Thm 36-T3.1`, killed by keyed-flat $C_5^4$), Stage 16 Cycle 3 phase-retrieval / negative lobes (`lobeDef`) + $\{\pm 3\}+\{\pm 3\}=\{0,\pm 1\}$ cubic skewness (`Sub-Theorem C1'`) + brick-offset entropy (`H_box_def`), Stage 24 `K_3 - 1`, Stage 26 Cycles 7–9 pure `{0,±3}` checkerboard & $S \subseteq [n]$ signed splits, Stage 27 `R2-4` 3-gauge odd-wrap drowning, and Stage 41 `S41-3/4` leverage tautology.
   - *Hidden assumption to break:* Phase-blindness, fixed-$|\widehat{f}|$ ghost assumptions, or pure `{0,±3}` support restrictions.
5. **Periodic / Finite-State / 5D-Monoid / Local-Search Primals (`<= 3.2593` or Packing Glass):**
   - Covers `NonPerronBarrier.lean` (no finite nonnegative integer transfer matrix $= \vartheta_7$), `ContinuousTorusAndCatalytic.lean` / Floor-Snap `M3-3`, `baseR5`/`H_6` monoids (`<= 3.259317`), rigid `C_7^5/Z_7` shift quotients, standalone `(3,3,3)` / cold fiber local search.
   - *Hidden assumption to break:* Finite-state periodicity or blind local swaps inside amorphous packing glass.
6. **Linear-Code Subproblem ($\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$):**
   - `88.24%` of $\Delta_2$ proved (`S26-C13-1` + `Thm T4-BUT` + `Cor M4-AlignedDenseV`); remaining `11.76%` island (`s < 0.0993 r`) has sole live pivot: **all-$r$ Edmonds 3-block basis-minimization** + canonical `min-B_W` `S41-10` frontier (Stage 41 Audit B `th_219 -> 4,494 holes, F_6 <= 0.6946`).

---

## 3. Genuinely Unsealed Mathematical Territory (Post-Stage 41)

Only these structural mechanism shapes have NOT been sealed by any Stage 1–41 theorem:
1. **Non-complement-symmetric asymptotic-spectrum functional $\Phi \in \Delta(\mathcal{G})$ inside `W32.3`** ($\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$, $\Phi(C_5)=\sqrt{5}$, $\Phi(G_{27}) < 9$).
2. **Strictly sub-partition-rank border tensor invariant** ($\widetilde{Q} < \widetilde{\operatorname{pr}}$) outside Haemers's `3.5` floor.
3. **Genuinely non-univariate, growing-degree ($\deg = c n$) multivariate SOS or classical non-quantum Bell-type global obstruction** coupling all $n$ coordinates without diluting at $p_F = 0.9479^n \to 0$.
4. **Aperiodic / growing-dimension constructive packing family** escaping `NonPerronBarrier.lean` (testing $\Theta(C_7) = \vartheta(C_7)$ directly).

---

## 4. Current Frontier (as of 2026-12-17, after Grand Blackboard Wave 6)

- **Corridor unchanged:** 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954 (Lean-certified floor 3.258840066218353). Neither Θ < ϑ nor Θ = ϑ is proved.
- **Active campaign:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/`, the 14-field Grand Blackboard. Read `CHARTER.md`, `AMENDMENT_1.md` and `PHASE0_INTEGRATION.md`, then `WAVE1/` … `WAVE6/`.
- **Waves so far** (from the commit log and §5):
  - Wave 1: 14 field seats produced 42 cards and 12 chimera cards; the top chain is C1.
  - Wave 2: TDD refuted by a global n=2 counterexample; spectral ansatz killed; β3 refuted; CH02 unresolved after a retraction.
  - Wave 3: C1/SP diagnostics and a b4 3-point SDP; top claims passed independent verification.
  - Wave 4: exact SOS3 leaves, k5 coverage, new n=3 branches, a b4 upper bound; γ3 unresolved; verification passed.
  - Wave 5: exact coverage 5.556%, k15 closed, b4 interval; verification passed.
  - Wave 6 (latest): the G2 .555 proof is INVALID after verification (Lemma 1 false); T20 all-s exact PASS; B3 support 87 exact; b4 interval tightened; C1 < 0 at an exact strict local KKT minimiser (support 62) that is not a global minimiser; coverage 14634; γ3 unresolved.
- **Line it inherits (C7 Discovery Lab, `research/07_mechanism_campaigns/c7_discovery_lab/`):** best bet CJ-1, the all-n inequality `C₁ = 2Var_p(h) + E − Var_q(r) ≥ 0`, which together with SP gives Θ < ϑ. The exact n=2 C1 certificate (T-09) holds on the recorded branch but is conditional on G2 (global optimality of that branch), which is still open. SP for all n is open. 2026-12-18: at the lowest-m known point p* (support 87) C1 = +0.396 exactly, computed by DeepSeek and confirmed by an independent implementation (`research/08_open_exploration/2026-12-18_founding_lab/ADDENDUM_C1_AT_PSTAR.md`), so only the all-KKT version of C1 is refuted; C1 at global minimisers stays open and fits every known point.
- **Open exploration (2026-12-18):** `research/08_open_exploration/2026-12-18_founding_lab/` is the founding-laboratory whiteboard. No corridor movement; new operator-valued two-point Delsarte state-reduction no-go; one promoted conditional candidate, the theta split-closure hierarchy (first test `t_1(C_7^2)` vs `theta^2=11.0069156990`). Post-onboarding diagnostic: exact C1(p*)=0.3959177196>0 at W6_B3 p*; C1<0 local point is not in Argmin at n=3,s=.6. 2026-12-18 later work (state §5): s-interpolation, C1 at n=4,5, golden point, SPC blackboard, complex/time/geometry lens, and stopped lens×blackboard. The root-identity campaign checked the lens×blackboard top item: identity proved; wedge criterion gives no separator on either pool; no corridor movement.
- **Raw detail:** §5 below (its last entry is one long line covering every probe from the Discovery Lab through Wave 6) and `docs/REASSESSMENT_2026-12-17.md`.
- **Older state** (2026-12-15 to 2026-12-17 00:20: Step 19 findings, Steps 20–23, Operation C₇ Crash phases 0–5) is in `memory/WORKING_STATE_HISTORY.md`, moved verbatim. Search it with `scripts/archive_search.py` rather than reading it whole.

---

## 5. Recent Log (2026-12-17; append new entries at the bottom)

## 2026-12-17 — step-back reassessment
See docs/REASSESSMENT_2026-12-17.md (full review). Corridor unchanged; P1 false; LC unproved; no current secure route — new idea required.


## 2026-12-17 — C7 DISCOVERY LAB (five sprints; full report in research/07_mechanism_campaigns/c7_discovery_lab/)

**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C7) ≤ θ=3.3176672073940954. No proof of either branch. Full: `research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md`, `BEST_BET.md`, `TOURNAMENT.md`, `TEST_LOG.md`, `KILL_LOG.md`, `MECHANISM_CARDS.md`, `WALL_AUTOPSY.md`, `IDEAS.md`, `seats/`, `checks/`.

- Sprint 0: 56 raw fresh-eyes ideas (lead 20 + two seats 18 each); classification 44 old, 5 restatement, 7 new-weak; all new-weak screened. Wall autopsy: 6 unproved load-bearing holes H1–H6 and W1–W19 (convexity, fixed level, abelian, symmetry lossless, product, two-point, marginal realizability, spectral gap, finite state). Nine field scouts produced ~30 cards. Tournament (proof architect) pre-audit top5: FI-4 25, NT-1 24, FS-1 22, FP-2 22, AG-1 22; RT1/RT2 corrections: FI-4 Q→4 (24 tie), NT-1→22, AG-1→20, AG-2→20, FI-3→16.
- **T-01 [Proved] MH-1 EXCH-θ is VACUOUS:** q_k = uniform^{⊗k} ∈ P_k is exchangeable, consistent for every k (vertex-transitive averaging; r6_branchA:151–155/256). No finite-k consistency infeasibility can ever prove Θ<θ. Independent proofs: lead, field-probability, field-algebraic-geometry, field-information, red teams. This kills the only fresh finite test; G27 ghost theorem predicted it. (Wrong claim 'uniform∈S(H) every H' corrected to vertex-transitive only; P3 counterexample.)
- **T-02 [Num refuted] CSB** pointwise conditional self-bounding `Var(a|X)≤h+(h−E)²` fails at n=5 dir1 (-1.37, 136/1438), sparse500 (-1.86, 293/1168), n=3 33-code .60 (-.457,19/66), .62 (-.454,17/56). The exact averaged identity Θ_n=E+Var_p(h)−E_q Var_q(a|X) survives. Also CNA/conditional real-rooting false.
- **T-03 [Num pass, corrected] FI-4** fractional-cover block-Marton: first lead test wrongly used KKT-p marginals (margin +.04477). RT2 correct uniform 33-code margin +.03489785; 3 orbits pass; n=4 108-code with correct α=1/3 passes +.108763. FI-4 remains unproved and θ-strength only.
- **T-04 [Num pass] corrected FP-2:** g_n(β)=log m_n(e^{−β}) has g_n″=E_q[a]−Φ_n, so Φ_n≥E_q[a] (not E/n). Passes 10 Phase-5 rows; n=3 33-code .60 Φ=3.179799649,E=.433376298; .62 Φ=1.709597949,E=.364637491. **Best bet:** CJ-1 all-n response–Dirichlet `C₁=2Var_p(h)+E−Var_q(r)≥0` plus SP ⇒ (P3) Θ<θ. Next: exact n=2 Sturm/SOS certificate for C₁ (exact rational target fixed; SymPy attempt stopped with no sign result; T-08).
- **T-05 [partial] NT-1 Hasse-norm**: n=2 Delsarte LP face rank is 8, not the claimed 28; Galois-covariant HN linear relaxation feasible at M=11 (24 vars, eq rank 5); rational α infeasible; local norm filter unvalidated (split-prime bug), no admissible point. T-06 FS-1: recovered CS-4 Part C degree-2 cohomomorphisms roots 3.0/2.56 include corridor; 5712 sweep; k=3 3.09198; degree-3 candidate = Θ=θ; degree≤6 isolator must be divisible by mθ. T-07 FSθ weighted-theta Shearer numerical false (SCS; no CLARABEL); FI-4 natural proof route dead. AG-1 n=3 pair-type calibration θ³ exact.
- Top survivors after audit/deep dive: FP-2′/C1 (best bet), NT-1, FS-1, AG-1, FI-4. Next: C1 exact n=2; handle new missing lemma Λ-Shearer defect; 423-dim type-Lasserre block; NT-1 local test; no final decision. Corridor unchanged. **Loop continues.**


## 2026-12-17 ~01:30 — C7 DISCOVERY LAB follow-up: exact n=2 C1 certificate CLOSED (conditional on G2)

- **T-09 [Proved, computer-assisted, conditional]** On the recorded n=2 rational two-phase candidate branch, `C1(s)=P(s)/Q(s)` exactly: S21 deg54/54 on [5549/10000,5636/10000], S20 deg38/38 on [5635/10000,3/5]. Exact Sturm: 0 roots for P,Q on both intervals and positive endpoints after sign normalization; so C1>0 over [u1,.60]. Reconstructed via modular interpolation (minimal T=54 for S21, 38 for S20), CRT over 60/20 primes; exact sympy values checked at .56/.60 and 1469 mod-p points. File: research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md; checks/c1_n2_certificate.json; TEST_LOG T-09.
- Caveats: conditional on G2 (n=2 branch global optimality still open) and not all-n; SP all-n remains open. No corridor movement. Next: close G2 and extend C1 all-n; SP; n=3 33-code C1 check exists numeric.
- Commit to push follows.

- **Independent verifier (2026-12-17):** `seats/c1-verifier.md` PASS; fixed c1_modular.solve_frac Fraction-int truncation (helper only; c1_frac now matches). G2/branch remain conditional. No corridor move.

## 2026-12-17 — Ten-square → Bell-digit quotient probe (negative finite result)

- Reconstructed the graphic: ten 2×2 K4 blocks, 40 cells, 9 holes; anchors in `research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md`. CP-SAT: no assignment of the nine holes to classes makes the ten-block partition equitable (INFEASIBLE); WL from block+holes is discrete. Support quotient irregular (deg 4/5, top 4.447), weighted quotient top 25.999 (not 24=4Δ(LK5)). Literal ten-square→L(K5) quotient does not exist. Remaining doors: weighted/defect quotient, other max 10-code. No corridor movement. Checks in `research/07_mechanism_campaigns/c7_discovery_lab/checks/ten_square_{quotient_explore,quotient_spectrum,equitable_search}.py`.
- **Follow-up 2026-12-17: all max 10-code orbits fail the equitable completion.** DP enumerates exactly 980 maximum independent sets of C7² in 3 symmetry orbits (392,392,196); our displayed code is orbit0. CP-SAT equitable-hole completion is INFEASIBLE on all three reps. That closes the literal ten-code equitable-quotient route. Weighted/defect version remains. Weighted/defect follow-up: coarse P=D⁻¹W eigen not subset of full A/8 spectrum; W thresholds all irregular (not L(K5)); min total range defect =99/99/93 for the 3 orbits (CP-SAT). No exact lumping; defect budget SDP is next. See TEN_SQUARE_QUOTIENT_ATTEMPT section. Bubble-trellis probe: state-free interpretation is exactly J(6,2) (theta=3); degenerate chord-state lift rho2.0; Stage17 trellis top remains3.214468. Need new state-splitting. Follow-up chord-debt surgery: no single edge/length2 detour/new short root path can soundly add to the 34-state trellis. New candidate: H=J(6,2) catalytic set: CP-SAT feasible independent set45 (theta ceiling49.765), M_E rho3.0; maximal and 1-swap cannot improve. Perron-weighted CP-SAT for size49 is next. See BUBBLE_CHORD_DEBT_SURGERY_2026-12-17.md. Follow-up: Perron-reweighted solve OPTIMAL for weighted objective (37626,191s), returned 45-edge set with rho3.0 again; J(6,2) full graph stays at vertex-transitive baseline 3|V|=45. Next: delete/flag one J state or lift J. Galois–C1 cross-pollination note: θ and u1 share Q(2cosπ/7); θ=−1+6a−2a²; endpoint C1(u1)=.300422 generic cubic, conjugates .3004/.7360/−7.75e6 → positivity not Galois-invariant. No direct new bound; C1 remains main. See GALOIS_C1_CROSS_POLLINATION_2026-12-17.md. Slice-rank/poly probe: no linear 3-tensor relation diagonal on all max C7² codes (n=1 had QR 1,2,4 relation only); degree bound first null d=7 gives 36 (n2) and120 (n3) vs α=10,33; naive polynomial method weak. See SLICE_RANK_PROBE_2026-12-17.md. Spherical-harmonics start: Cycle37 R8→S7; 3point Bachoc-Vallentin SDP C7²=10.259448 is the only finite strict bound; direction1 H2/H3 harmonic embedding, direction2 SO8 tensorization, direction3 35/112 dim coincidence (α3=33, α4≤112). 33-code witness has trivial translation stabilizer, so no obvious symmetry yet. See SPHERICAL_HARMONICS_PLAN_2026-12-17.md. Direction1 first: natural C7 order7 action has H2(S7)=5×regular (35), H3=16×regular (112); all order7 SO8 types checked, no harmonic shortage. Next: SO8 recoupling of 3point BV SDP. Direction2 attempt: n3 explicit B3+shift constraints blew 26GB before solve; no-sym n2 gives10.63327 vs 10.25945, so symmetry constraints do work. n3 no-sym died after timeout. Need symmetry-reduced orbit SDP. Note: Cycle37 3point is B2 equivariant, not a literal SO8 action. Shift audit: shift equalities hold for conditional translation-invariant distribution; B2 equalities redundant but shift-only n2 reproduces10.25944758 (594 eq). n3 shift-only 40759 eq hit55.8GB/10.6min, killed. B3 orbit reduction sizing:16 vertex orbits,1245 pair orbits→1261 vars vs~50k; next orbit SDP.
 Spinor/chirality check: natural 7-cycle+fixed SO8 subgroup has 8s=8c C7 characters (achiral); all-four-rotating order7 types can have 8s≠8c characters (chiral subtype exists). No spinor moment SDP yet. See SPHERICAL_HARMONICS_PLAN_2026-12-17.md. Spinor caveat: C7 abelian → 8v/8s/8c natural chars identical; all-four-plane chiral types differ but C7-only moment sees character multiplicities; no new spinor SDP value. Need non-abelian triality invariant compatible with adjacency. Spinor/triality coupling: C7 abelian → spinor-valued C7-equivariant moments direct sum of scalar character blocks; twisted C14 already closed (θ=7 or collapse). No canonical non-abelian coupling found; switch to direction3 33-code Gram test. H4 triple projection test: Cycle37 E8→H4 P plus 3 coordinate-permuted views; degree2 harmonic features (45 cols rank40) unique for all343 (one view already injective); adjacency distances overlap, no bound. See SPHERICAL plan. Added4th H4 view: nearest-neighbour adjacency hit100% (3views98.8%) but distance ranges still overlap→no separability/certificate. Orbit SDP: B3+shift gives563 vars, n2 val10.25944822 validated; n3 317x317 PSD still OOM-killed in CVXPY before solve. Need B3 irrep block diagonalization. B3 block-diagonal 3point SDP: n2 exact10.259447586; n3=35.12750962 (rate3.2750338, optimal_inaccurate). First n3 value of this hierarchy; > Θlower³. Need SCS crosscheck. SCS crosscheck n3=35.12752024 (optimal, matches CLARABEL35.12750962). Multiplicativity fails: v3/v2^1.5=1.06896 (would be1). finite bound only; 3point hierarchy no all-n mechanism. Return to C1/G2. G2 branch-validity: modular interp degrees S21 det36/u34/slack36, S20 det32/u32/slack34; all rational coeffs reconstruct from one prime. Sturm: 0 roots all positivity on [0.555,.5635] S21 and [.5636,.6] S20. Root at u1 (convex endpoint) excluded by .555. s* switch in [.5635,.5636] not yet bracketed exactly. Global G2 open. s* bracket closed: u48 unique root in [0.5635,.5636] isolated to [0.5635461759667167,0.5635461759667169]; exact Sturm positivity [0.555,l] S21 and [h,.6] S20; 0 bad. Branch validity essentially done. Global optimality G2 still open. G2 global probes: candidate p not product (7x7 eig -0.14..0.17); natural Schur complement has eigmin -2.116, no shortcut. Full copositive still needed. OpenAI/math scout (752 ms,380fam): direct relevance =379 tensor geometry (already audited; EscapeB/C only),102 UGC,117/126 SDP gaps,380 LP/QP. Wrote OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD plan: 14-field Grand Blackboard, chimera cross-pollination, red teams, top5 frontiers. GRAND BLACKBOARD v2 plan for approval (no execution): full staff/governance, historical taxonomy v2, cross-reference mechanics, 7-stage pipeline, wave1 frontier slate. File GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md. GRAND BLACKBOARD v2 Phase0 complete: 5 seat tasks (historical baseline 505L, ledger38, OAI cards, crossref, audited). Redteam says amend frontier slate (addC1 etc) before Wave1; no wave1 launched. See c7_grand_blackboard_2026_12_17/PHASE0_INTEGRATION.md. GRAND BLACKBOARD Wave1 COMPLETE: 14 field seats ->42 cards; redteam, integration(42-card register), 12 Chimera Cards. F3 orbit counts 181/2397/5061 confirmed by brute Burnside; attribution to three_point_block_sdp wrong. Top C1 chain; next wave2 focused. WAVE2: ch01 conditional G2 face census; ch03 TDD refuted by global n2 counterexample; ch04 spectral ansatz killed; ch05 beta3 refuted; ch02 exact G WAVE5 complete+verifie WAVE6: G2 .555 proof INVALID after verification (Lemma1 false); T20 all-s exact PASS; B3 support87 exact; b4 interval tightened; C1<0 local KKT point; coverage14634; gamma3 unresolved.

## 2026-12-18 — founding laboratory migrated into the new schema (no corridor movement)

- **Campaign:** `research/08_open_exploration/2026-12-18_founding_lab/` (registered through `research_index.py --new`; README has status/claims/log; WHITEBOARD.md is the session record; QUESTIONS.md has 30 questions; seats/ and checks/ hold five probes plus independent audit).
- **Corridor unchanged by the session's new mathematics:** no better lower bound, no upper-bound improvement, no valid all-n strict-gap proof. External Dec-16 Zenodo record was replayed: if accepted, lower endpoint becomes 3.258840854198368095938177042064 (+9.9452259761e-8); upper unchanged.
- **New proved no-go:** operator-/matrix-valued two-point Delsarte kernels with state-testable positivity collapse to scalar Delsarte (theta(C_7)^n); block-PSD theta variant equals d*theta(G)=theta(G[Kbar_d]).
- **Other exact kills/facts:** Korner entropy gives chi_f(C_7)=7/3<3; theta-corner must use TH(C_7-bar); Rényi/Sibson uniform gives log(q/2); SDPI direction is vacuous; explicit C_7^2 10-code has H(X-Y)=3.265692 > 2 log theta=2.398524; alpha(C_7 x G_27)=19 and alpha(C_7 x C_5)=7 cannot be used for Theta; W32.3 window is feasible.
- **Theta stability/arithmetic:** n=2 dual unique, primal face dim 132, numerical real rank-8 theta-optimal C_7^2 matrix; R0 identity exact (correct n=2 lower margin 0.04070634); Fekete does not give relative gap ->0; cubic norm is only ~127.59^{-n}; Boolean weighted-Fourier gap is equivalent to target.
- **Only promoted all-n candidate:** theta split-closure hierarchy `t_k(C_7^n)`; if some fixed k has `lambda_k<theta` then Theta<theta. First test `t_1(C_7^2)`; single-vertex split at n=2 numerically blind. Next frontier option: decide whether Wave 6's local KKT point with C1<0 lies on the branch that matters for C1_alln>=0.
- **Verdict:** audit plus one no-go theorem, not a discovery; no new nonstandard object survived. Migration/onboarding did not change mathematics.

## 2026-12-18 — post-onboarding: C1 at the lowest-m p* point

- Exact rational evaluation at W6_B3's p* (n=3,s=3/5, support 87, m*=2218112/77998197): `E=0.38886110693151615`, `Vh=0.16715342477206113`, `Var_q(a)=0.4467794713062849`, `Var_q(r)=0.32725023691107874`, `Theta=0.27638848516935355`, `C1=0.3959177195645597=898666619600243979412743700309941/2269831773603414973980768808730624>0`.
- The W6 C1<0 local KKT point has m=0.02873621562958997 > m*=0.028437990688425785, so it is not in Argmin m_3(3/5); the current lowest-m point does not refute C1_alln. Whether p* is the actual global minimizer remains OPEN.
- Files: `research/08_open_exploration/2026-12-18_founding_lab/checks/c1_at_pstar.py`, `ADDENDUM_C1_AT_PSTAR.md`; README log/claims updated. No corridor movement.
- Independent confirmation (Claude, 2026-12-18): a separate exact implementation with no shared code, `research/08_open_exploration/2026-12-18_founding_lab/checks/c1_exact_check_independent.py`, reproduces both Wave 6 witnesses (support 62: C1 = −0.0020490398; support 65: C1 = +0.0199338770, Θ = −0.0768085151) to 1e-12 and gives the identical exact C1(p*) rational. It also finds p* to be a strict local minimiser (λ_min(K_T) = 0.00123), so there is no equal-value face around it.

## 2026-12-18 — Is p* the global minimiser of m₃(3/5)? (`research/08_open_exploration/2026-12-18_m3-low-branch-search/`)

- 16,384 runs found no KKT point below p*. Kicks of p* all refine to p* (2,369) or B (631). Bifurcation-seeded continuation from u₁ (12,288 runs along random negative-curvature mode mixtures) bottoms out near m ≈ 0.02860 and misses both B and p*, as generic multistart did. This is evidence, not a certificate (the DNN level-0 bound is 0.027384).
- C1 along p*'s branch is positive, exactly so at s = 3/5, 29/50, 57/100, 14/25 (0.396, 0.428, 0.491, 0.545); the support grows from 87 to 109 as s falls to 0.56.
- Next for W7-03: a certified lower bound that reaches 0.0284380. Random seeding from u₁ is not the way to find low basins. No corridor movement.

## 2026-12-18 — C1 at n = 4, s = 3/5 (`research/08_open_exploration/2026-12-18_c1-at-n4/`)

- Exact m₁(3/5) = 31/101. Best products: n=3 p₁⊗p₂ 0.0286235 (p* beats it by 0.65%); n=4 p₂⊗p₂ 0.0086968811 (C1 0.5213), p*⊗p₁ 0.0087285 (C1 0.6067).
- 1,280 n=4 runs (kicks of both products plus Dirichlet) found no point below p₂⊗p₂ (115 distinct KKT points). A cluster of non-product KKT points sits 1–2e-8 above it (supports 372–384, very flat: λ_min(K_T) = 6.2e-6 at p₂⊗p₂), all with C1 ≈ 0.520–0.522.
- No C1<0 point at any global-minimum candidate for n ≤ 4. Numerical; no corridor movement.

## 2026-12-18 — C1 at n = 5, s = 3/5 (`research/08_open_exploration/2026-12-18_c1-at-n5/`)

- 256 runs at n=5 (16,807 states, W applied as a tensor power) found no point below the product p*⊗p₂ (m = 0.0026520437, C1 = 0.6565 = C1(p*) + C1(p₂)). A soft non-product cluster sits 1–6.5e-9 above it, with C1 ≈ 0.655–0.656.
- Lowest points for n = 1..5 at s = 3/5: p₁, p₂, p*, p₂⊗p₂, p*⊗p₂, with C1 = 0.211, 0.261, 0.396, 0.521, 0.657. Above n = 3 they are products of the n = 2 and n = 3 records, so C1 > 0 there follows from additivity.
- A plain KKT-MILP for the global m₂(3/5) (49 binaries, HiGHS) did not finish in 67 minutes and was stopped; a MILP route to W7-03 needs much stronger cuts. No corridor movement.

## 2026-12-18 — Below-product C1 conjecture (`research/08_open_exploration/2026-12-18_subproduct-c1-conjecture/`)

- Conjecture (n=3, s=3/5): strict local KKT minimisers with m ≤ m₁·m₂ = 0.0286234572 (the best product) have C1 > 0. Global minimisers satisfy m ≤ every product, and the Wave 6 witness (m = 0.0287362) lies above the line, so this is a global condition of the kind W6 asked for. It fails with the weaker threshold m₁³.
- Evidence: full-neighbourhood support-swap descent reproduces the W6 witness from S65 (control), but constrained to m ≤ T it bottoms out at C1 = 0.180 (16 chains with restarts, 123 below-line starts, 3,281-point pool). Numerical only; a rare basin below the line could still exist.
- Follow-up: the C1<0 basins reached from the support-62 witness (supports 62 → 57, s ∈ [0.590, 1/φ); C1 from +0.060 to −0.048) stay 1.0–1.25e-4 above m₁(s)·m₂(s) throughout; the support-65 branch behaves the same way. (Corrected: fine tracking shows that the original 62-branch ends near s ≈ 0.6059 and the coarse steps moved into a 57-state basin.) The conjecture survives along the only known negative-C1 basin. Side result: on a grid over [0.5575, 0.6575] the recorded n=2 branch equals the best multistart point (numerical G2 support on the window from 0.5575 up).

## 2026-12-18 — s-profiles F_n(s) for n = 1, 2, 3 (`research/08_open_exploration/2026-12-18_s-profiles/`)

- F_n(s) = m_n(s)^(−1/n) on [u₁, 1] (37 points). Every curve equals ϑ at u₁ and α(C₇ⁿ)^(1/n) at s = 1; the limit curve sup_n F_n starts at ϑ and ends at Θ (Fekete). n = 3 leads n = 2 from s ≈ 0.575; from s ≈ 0.81 the best n = 3 point found is a maximum 33-word code. Interactive page: https://claude.ai/artifact/B1WAMQwMqTWJT2FStrR5e4 (private). A map only; no corridor movement.
- Follow-up at s = 0.615 (deepest C1<0 basin, free control C1 = −0.041): constrained below the line (T = 0.0289900), the search bottoms out at C1 = 0.117, so the conjecture holds there too. The below-line minimum falls from 0.180 (s=0.60) to 0.117 (s=0.615), so a crossing at larger s is possible; the F6 window is [u₁, 0.6].
- Golden-ratio boundary (exact): the 57-state C1<0 basin ends exactly at s = 1/φ (outside state (5,4,4) has zero slack in ℚ(√5), everything else strict), and the n=1 optimum switches from 5 to 4 states at 1/φ because det W_SS = (s² − s − 1)(s² + s − 1). s = 1/φ is a structural point of the s-interpolation, just above the F6 window. Spotted by Casey.

## 2026-12-18 — The golden point s = 1/φ (`research/08_open_exploration/2026-12-18_golden-convergents/`)

- n=1 exact: m₁ = (s² − s − 1)/(s² + s − 5) on 5 states below 1/φ and (s + 1)/(2(s + 2)) on 4 states above, with a kink at 1/φ (slopes 0.1137 vs 0.0730). At the Fibonacci convergents of 1/φ, Cassini's identity gives m₁ = (1 + 2F_kF_(k+1))/(1 + 4F_(k+1)²) below and F_(k+2)/(2F_(k+3)) above, so 31/101 = (1 + 2·3·5)/(1 + 4·5²). The working point 3/5 is the convergent F₄/F₅.
- n=3 exact: the record p* (87 states) degenerates at 1/φ. W_SS has rank 81 in ℚ(√5), and the null space is spanned by the golden path vector (1, −φ, φ, −1) on six 4-path fibers; λ_min(K_T) = 0.0635·(1/φ − s). It restructures past 1/φ (87 → 63 states). C1 is exact and positive at 3/5, 8/13, 21/34, 55/89 and 34/55, running to about 0.345.
- So 1/φ (the 4-path convexity threshold) is a structural boundary of the s-interpolation, just above the F6 window. Prompted by Casey. No corridor movement.

## 2026-12-18 — SPC proof blackboard (`research/08_open_exploration/2026-12-18_spc-proof-blackboard/`)

- Five seats (marginals, spectral, basecases, hunter, theory), then one verifier sharing no code with them (54 claims: 43 confirmed, 7 refuted, 4 unverified), then an integrator memo. No corridor movement.
- **SPC at s = 3/5 survives, but with a much smaller margin.** The new exact below-line record is S57: 57 states, m − T = −6.316e-5, C1 = +0.0696808, Θ < 0. It was also rechecked with the older exact checker in m3-low-branch-search. S57's branch stays below T on about [0.585, 0.625], and C1 falls to 0.0116 at s = 249/400. The earlier records (0.180 at 3/5, 0.117 at 0.615) were limits of the search: descents that cross the line from above find what a search confined below the line misses.
- **SPC is not uniform in s.** On (1/√2, 0.8017), exact strict minimisers with C1 < 0 lie below the best-known product line: a 33-code plus one outside state at distance 3, with m = (1+w)/(34+32w), w = s³. Making this a counterexample against the true line needs a certified m₂ bound on [0.71, 0.80].
- **F6 must exclude u₁.** The plane L = {z = 2x + 3y mod 7} (49 states, uniform weights) is a global minimiser at u₁ (m = ϑ⁻³) with C1 = −0.944. It stays a strict local minimiser on (u₁, u₁^{1/3}), with C1 < 0, just above T. State F6 on (u₁, 0.6].
- **Proved:**
  - K_T ≻ 0 ⟺ W_SS ≻ 0 at KKT points. So strict minimisers have no 6-runs above u₁, no 5-runs from 1/√3, no 4-runs from 1/φ and no 3-runs from 1/√2 (runs taken along one coordinate).
  - If z ↦ pᵀ(I + zA)^{⊗n}p has only real zeros, then C1 > 0. p* has complex zeros, so this does not cover it.
  - C1 < 0 comes from q-mass on pairs adjacent in all three coordinates (q(111)).
- **Ruled out as SPC proof routes:** lines from p's own marginals, marginal statistics, X, the Θ-only route, the dispersion/response split, energy-only and Delsarte/DNN caps, CSB, real zeros, induction on n, and a uniform gap.
- **Corrections to earlier entries:**
  - The s-profiles "33-code plateau from s ≈ 0.81" is false for every s < 1: no 33-code is a KKT point below s = 1, and F₃(3/4) ≥ 3.2207.
  - The subproduct-c1-conjecture records above were search limits.
  - Correction notes were added to both campaign READMEs.
- **Next:** certify Argmin m₃(3/5) (a lower bound reaching 0.0284380); test CSB1 at global minimisers; certify m₂ on the window. A cross-pollination round with the complex/Riemannian lens campaign is queued.

## 2026-12-18 — Complex plane, time direction, and Euclidean versus Riemannian geometry (`research/08_open_exploration/2026-12-18_complex-riemannian-lens/`)

- Four seats (temporal, geometry, complex, prior art), three verifiers sharing no code with the seats (72 claims: 53 confirmed, 10 partially confirmed, 2 speculations, 7 not sent), and an integrator. Prompted by Casey's questions about the complex plane, Riemannian geometry and a "temporal dimension". The headline identities and the 34/55 saddle were rechecked with separate code. No corridor movement and no bound.
- **Time direction.** Along a run of k symbols, W restricts to T_k = I + sA(P_k). For s > 1/2 the transfer step is a rotation by θ (cos θ = 1/(2s)), equivalently an elliptic rotation of the hyperbolic upper half-plane about s·e^{iθ}. T_k ≻ 0 iff (k+1)θ < π, which gives the ladder σ_k = 1/(2cos(π/(k+1))) (in Hecke's language, the discrete Hecke groups). det T_k is the hard-core gas on a path at fugacity −s² (Lee–Yang zeros decreasing to Shearer's 1/4).
- **The 1/φ pin needs time.** det(I + sA(C₇)) = (2s+1)(s³ − 2s² − s + 1)² vanishes in (0, 1] only at u₁, so W_s^{⊗n} is nonsingular at 1/φ for every n. 1/φ appears only in open windows, which every strict minimiser must use above u₁, since full fibres are excluded there. Only even windows can pin, because only their null vector has zero sum. So the axis pins are u₁, 1/φ and 1, the Lovász points of C₇, C₅ and C₃. The golden 4-window carries exactly ϑ(C₅) = √5 at 1/φ, hence F₁(1/φ) = 1 + √5. C₇ is the first odd cycle with an interior pin.
- **2D windows add pins.** Mixed rook and diagonal chains, with couplings s and s², give α = 0.660992531890 (the root of s⁴ − s³ + s² + s − 1; the chain (s, s², s, s², s) has determinant g(s)g(−s)) and 1/√2 (the chain (s, s², s) has determinant 1 − 2s²). p*'s n = 3 branch restructures 87 → 57 → 51 → 45 at 1/φ, α and 1/√2, each a six-fold pin (exact). The F6 window (u₁, 0.6] is pin-free on the recorded branches.
- **Geometry.**
  - Euclidean for s ≤ u₁: an orthonormal representation; m is a squared distance to a convex hull; at u₁ the vectors live in ℝ⁵ with handle value ϑ.
  - Pseudo-Euclidean, signature (5, 2), above u₁: the time-like plane is the Fourier mode χ₃, and minimiser supports stay Euclidean.
  - Fisher–Rao: the Hessian is 2m·K_T ⊕ diag(slacks), and C1 is the first Neumann term of its inverse. No reparametrisation makes the problem convex.
  - The {5,3}/{6,3}/{7,3} curvature trichotomy is a relabelling.
- **Complex s-plane.**
  - For n ≤ 3, the events of the branch functions are real-axis events: complex zeros and poles stay at least 0.7198 from [u₁, 1], with no Lee–Yang pinching.
  - F_∞ has a proved corner at u₁: it is not real-analytic there.
  - Galois orbits organise the singular points.
  - The CRT idea was used as a tool: degree-186 branch polynomials were reconstructed modulo primes.
- **Corrections.**
  - golden-convergents' 63-state point at 34/55 is an index-6 saddle. The minimiser there is a 57-state point with C1 = 0.284, which is positive but with less margin. A note was added to that README.
  - Stage 30's n = 2 phase boundary 0.677 is 0.6714615414.
  - p*'s n = 3 branch is undercut above 0.738 by SPC's 34-state family, whose C1 is negative up to 0.8017.
- **Next:**
  - Does F_∞ keep a corner at 1/φ? Follow the n = 4, 5 candidates across 1/φ.
  - Certify Argmin m₃ near 1/φ (W7-03/G3).
  - Find a local formula for the drop of C1 at a pin.
  - Build the window dictionary.
  - Track zeros of det W_SS in the s-plane at larger n.

## 2026-12-18 — Cross-pollination round, lens × SPC blackboard (stopped)

- The round was launched and then stopped minutes later at the usage-quota limit. It left only partial files, and nothing in it is verified. `research/08_open_exploration/2026-12-18_lens-x-blackboard/README.md` lists the five open tests, and `checks/workflow_script.js` reruns the round.
- **Top item:** an exact root identity for the conflict count's generating function G_p(t) = pᵀ(I + t·sA)^{⊗n}p/m, with roots t_j: D_o = −Σ_j (1 − t_j)^{−2}, so C1 = R + Σ_j (1 − t_j)^{−2}. It generalises the blackboard's theory-2. Only a complex root pair inside the wedge |arg(1 − t)| ∈ (π/4, 3π/4) can push C1 negative. Next: verify the identity at the named points and test it as a separator.

## 2026-12-18 — Conflict-count root identity tested (`research/08_open_exploration/2026-12-18_root-identity/`)

- **Root identity [PROVED, independently reviewed]:** for `G_p(t)=p^T(I+t sA)^{⊗3}p/m=E_q[t^a]`, roots `t_j`, `u_j=1/(1-t_j)`, `D_o=G''(1)-G'(1)^2=-Σ_j u_j^2`, hence `C1=R+Σ_j u_j^2`. Exact rational check at p*, S62, S65, S57, BLK, L; q/D_o match to 1.7e-16.
- **Wedge lemma [PROVED, conditional on prior R>=0]:** if every nonreal root pair lies outside 45°<|arg(1−t)|<135°, then D_o<=0 and C1>=R>=0. Strictly extends the real-root criterion (0 pool points all-real); covers 346/6549 outside-wedge points, all C1>0, **no below-T point**.
- **Separator test (numerical pools):** N=3301 (.600), 3248 (.615); C1<=0: 1 and 3; all 4 in wedge; wedge contains 94.46%/94.98% and all below-T points. No monotone φ threshold (S65 positive has φ 78.7068° > S62 78.7042°; at .615 a below-T positive has 81.369° > all negatives). Among φ,ρ,pair,q3,tmod none is disjoint in both pools; ρ/pair/q3 disjoint only at .615; D_o is disjoint (tautological). No corridor movement; root-angle route does not separate the below-line region.
- **Verdict files:** `README.md` (proof, tables), `verify.md` (independent audit), `checks/root_identity_named.*`, `checks/pool_root_separator.py|json`; registry status closed; commit/push follows. Next: window-aware SPC hunt in (u1,.6] or certified Argmin m3(3/5); not more root-angle classification.

## 2026-12-18 — Variable-split closure of TH(C7^2) (`research/08_open_exploration/2026-12-18_split-closure/`)

- **First test of whiteboard candidate W-1 passes at level 2:** the variable-split closure `VSC(C7^2)=10.936722...` (CLARABEL; SCS 10.93647; tamely independent recomputation), with `alpha=10 ≤ t1(C7^2) ≤ VSC < theta^2=11.006915699`. Gap 0.07019. Single split alone does not drop the max; the intersection all 49 variable splits does.
- **No all-n bound:** VSC is not submultiplicative; VSC(C5)=2<sqrt5 while VSC(C5^2)=5>4. Hence sqrt(10.936722)=3.30707 is NOT a Theta(C7) bound. The W-1 rate `lambda1<theta` remains open; next compute n=3 VSC or a structural/product theorem.
- Files: README, verify.md, checks/split_closure_sdp.py, checks/split_closure_results.json; registry updated; no corridor movement.

## 2026-12-18 — Variable-split closure at n=3 (`research/08_open_exploration/2026-12-18_split-closure/`)

- **Result (SCS numerical, wick 32c/59GB):** `VSC(C7^3)=36.5122192204 < theta^3=36.5172832692` (gap 0.00506405, 0.01387% relative; cube root 3.31751384 vs theta 3.31766721). SCS 3250 iters, 169.8s, duality gap 2.39e−6. Two SCS runs differ 1.9e−5; both below theta^3.
- **Trend:** relative gap theta^n−VSC(C7^n) falls 9.58% (n=1: VSC=3) → 0.6377% (n=2) → 0.01387% (n=3); factor 46 from n=2 to n=3. This warns that first-level split closure may be asymptotically theta-tight. No all-n bound; VSC is not submultiplicative (C5: 2 vs 5).
- **Compute:** heavy SDP moved to wick after user correction. Direct orbit-reduced CLARABEL hit 52GB RSS on wick and did not finish; block-diagonal symmetry reduction (20 blocks, validated n=2=10.9367220733) also did not finish. n=3 is SCS-numerical only. Files: README updated, checks/vsc_orbital_sdp.py, checks/vsc_block_sdp.py, checks/vsc_n3_scs_stats.json.
- **Next:** stop treating finite-level VSC drop as promising without a product theorem; return to below-line C1<=0 kill search or a structural/asymptotic argument. No corridor movement.

## 2026-12-18 — M3 global-certificate campaign: target lock + symmetry scope (`research/08_open_exploration/2026-12-18_m3-global-certificate/`)

- **Stage 1 exact:** `lock_target.py` rechecks p* support87, D=623985576, `W_SS p*=m*1` exactly, `m*=2218112/77998197=0.028437990688425785`, off-support min slack 1833619/1949954925=0.00094034; exact C1=+0.3959177 inherited. Current level-0 DNN lower bound .0273842934, gap 1.0543e-3.
- **Stage 2 scope:** Burnside on Aut(C7³) (16464) gives degree 0..4 monomial orbits 1,1,20,564,38276 → 38,862 invariant moment variables at Lasserre order2. Degree≤2 moment basis 59,340. Under translations: characters have multiplicities 174 (trivial), 173 (other); 20 character orbits → 20 PSD blocks: one174 + nineteen173. 586 equality-constraint monomial orbits.
- Next: explicit Fourier block basis, then build/solve first higher-level moment/SOS SDP. No lower bound yet; **no corridor movement**.

- **Stage3 level-2 moment SDP (SCS, wick):** built the Fourier-adapted basis, 586 moment identities + one localizer after symmetry. `Lasserre2 m3(3/5)=0.027516860536` (dual 0.027516785655; gap 7.49e−8, 400 iters, 33.8 s). DNN baseline 0.02738429342; target m*=0.028437990688. Improvement 1.326e−4 = closes only 12.58% of gap; 9.211e−4 remains. n=1 calibration exact m1=.30693069 vs level2 .30269105 (SCS+Clarabel agree; hierarchy not exact at n=1). Extra x_i²≤x_i and x_i x_j≥0 cuts gave .02751623 (no meaningful change). CLARABEL n=3 hit54GB and did not finish; SCS numerical only. Files: lasserre2_sdp.py, lasserre2_scs.py, lasserre2_clarabel.py, result JSONs.
