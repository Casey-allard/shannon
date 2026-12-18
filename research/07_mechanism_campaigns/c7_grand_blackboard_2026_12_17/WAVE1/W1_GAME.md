# W1-GAME — GAME THEORY AND CONVEX DUALITY — WAVE 1 SEAT MEMO

**Seat:** W1-GAME · **timeline** tree-bba8c42c2ad1a828, task w1-game · **shared task** task-17 · **date** 2026-12-17
**Write scope:** research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_GAME.md only. No other file edited; no commit.
**Corridor (fixed):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 7cos(π/7)/(1+cos(π/7)) = 3.3176672073940954. Both Θ<ϑ and Θ=ϑ remain open. No corridor movement claimed.

## 0. Reading receipt

| read | lines | used for |
|---|---|---|
| CHARTER.md, AMENDMENT_1.md | 1–31, 1–36 | contract; F1–F9; win definition; corrected stale ledger row 030 |
| CROSSREF_PROTOCOL.md | 1–236 | Evidence Card fields, link contract, calibration quartet, no-orphan rule |
| WAVE1_SEAT_BRIEFS.md | 1–197 | seat contract :7–56; W1-GAME row :147–151; roles :165–177 |
| HISTORICAL_BASELINE_V2.md | 1–112, 144–261, 448–505 | corridor; categories B/C/D/E; holes WH1–WH6; frontier slate F1–F5 |
| claim_ledger.seed.jsonl | all 38 rows parsed | C7-HIST-001..038 statuses used below |
| memory/WORKING_STATE.md | 1–569 | corridor :7–18; Phase-4 K2 :519–526; C1 n=2 :558–564; discovery-lab :545–555 |
| research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md; BEST_BET.md; FINAL_REPORT.md; C1_N2_CERTIFICATE.md; checks/c1_exact_attempt_status.json | full / full / 1–40 / 1–49 / parsed | holes; C1; candidate supports S21/S20; exact n=2 certificate |
| research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md; phase3/m1-global-cert/README.md | 1–25; 60–76 | K2/DNN numbers; candidate table |
| docs/REASSESSMENT_2026-12-17.md; docs/BREAKTHROUGHS.md; docs/OPEN_PROBLEMS.md | 1–68; 60–80; 16–32 | no-go map; W32.3; frontier |
| research/02_discovery_stages/stage21/cycle1/wedge_d_c1.md; wedge_d/d1_product_predicate.py | 1–45; 1–24 | KCBS/exclusivity game; α/θ game values; co-normal multiplicativity |
| research/06_socratic_steps/socratic_step20_theorists/seat_omega.md; research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_mechanism_framing.md | 150–210; 46–64 | interpolation cannot enter strip; Vrana log-convexity of K |
| research/02_discovery_stages/stage11/seminar/pos1_e4.md; research/01_spectral_and_upper_atlas/c7_new_math/cycle8/banach/cycle8_banach.md | 88–102; 1–75 | Lozanovskii interpolation closed; convex-corner minimax rigidity |
| research/06_socratic_steps/socratic_step13_theta_lin/probe2_xray_core_and_qp.py; research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md | 1–24; 68–83 | nearest minimax-game prior; replica-overlap language |
| scripts/calibration_suite.py | 25–104 | G27 builder used for the θ(G27),θ(Ḡ27) check |

**Archive search (read-only).** Lead warning received that scripts/archive_search.py hardcodes /home/callard/shannon. I did NOT invoke it. I queried memory/ARCHIVE_INDEX.sqlite read-only (5,760 files / 92,406 chunks) by FTS5 SQL. Queries run (exact strings; top hits are summarised in each dup_check): "zero-sum game"; "minimax"; "duality AND game"; "correlation polytope"; "nonlocal game"; "quantum game"; "game value capacity"; "convex duality SDP"; "Lagrangian dual theta"; "exclusivity game"; "KCBS"; "independence game quantum"; "theta AND game"; "strategy polytope"; "Bell inequality"; "Tsirelson"; "synchronous game"; "graph game chromatic"; "saddle point"; "minimax theorem"; "graph entropy"; "Vrana convex corner"; "Nash equilibrium"; "correlated equilibrium"; "payoff matrix"; "fractional chromatic number"; "fractional clique cover"; "asymptotic spectrum AND game"; "nonlocal AND value"; "exclusivity AND quantum AND value"; "guessing number"; "XOR game AND capacity"; "tropical AND capacity"; "mean-payoff OR mean payoff"; "Collatz Wielandt"; "Shapley"; "cooperative game"; "Kantorovich OR Wasserstein OR optimal transport"; "matroid AND independence"; "Lovasz extension"; "submodular AND game"; "hat guessing"; "probabilistic rank"; "approximate rank"; "nonnegative rank"; "rank-constrained theta"; "dimension-constrained"; "orthogonal rank AND theta"; "geometric mean AND theta"; "log-convex"; "de Almeida OR Thouless OR replicon"; "AT stability OR AT line"; "replica symmetric AND overlap"; "evolutionarily stable OR ESS"; "potential game"; "quantal response"; "theta_bar AND square"; "complement AND interpolation AND spectral point"; "log-convex interpolation"; "co-normal product theta"; "OR product theta"; "disjunctive product theta"; "theta multiplicative AND complement AND strong". Duplication judgements remain with the CRO / an independent seat (author cannot confirm).

**Computation receipt (CPU only).** /tmp/w1game_venv (Python 3.15; numpy 2.5.5; scipy 1.18.1; cvxpy with CLARABEL/SCS/HIGHS); no GPU. The self-contained script is §5; all numbers below come from it or from the small checks recorded beside it. No artifact written outside this memo.

**Calibration anchors in force** (CROSSREF_PROTOCOL §6): C5: Θ(C5)=√5 and keyed-flat C5⁴=25; G27: Θ(G27)≤7<9=θ(G27); W32.3 window (2.109916264, √5]; vacuity / MH-1; G0/A38-3 (not triggered: no code or conflict-statistics claim here).

## 1. The shared formal structure (duality dictionary used by all three cards)

| graph / C7 object | game-theory or convex-duality object | recorded anchor |
|---|---|---|
| α(C7^n) | classical (NCHV) value of the AND-exclusivity / KCBS-type scenario on C7^n | stage21 D1 (wedge_d_c1.md:22–25); C7^n is a strong (AND) product |
| θ(C7^n) | quantum value of the same scenario; value of the standard orthonormal-representation zero-sum game | wedge_d_c1.md:21–22; this route is θ-tight and closed |
| Θ(C7) | asymptotic classical rate = inf over Φ∈Δ(G) of Φ(C7) | Strassen–Zuiddam; r6_mechanism_framing.md:50–55 |
| W32.3 window | E-principle / exclusivity product inequality F(G)F(Ḡ)≥|V|; complement-sacrifice | wedge_d_c1.md:31; docs/BREAKTHROUGHS.md:69 |
| m_n(s)=min_{p∈Δ} p^T W_s^{⊗n}p | shared-mix ("same-marginal") symmetric game global minimum; KKT ⇔ symmetric Nash equilibrium of the exact-potential game | KKT equivalence PROVED here; global optimality = G2 OPEN |
| C1(n,s)≥0, Φ_n≥0 (LC) | second-variation / ESS (AT-type) stability of the replica-symmetric equilibrium q | CONJECTURE (best bet) |
| q(x,y)=p_x p_y W_s^{⊗n}(x,y)/m_n(s) | replica-symmetric overlap coupling; both marginals = p | PROVED elementary; verified 1.4e−17 at n=2, s=3/5 |

The field result is in the *typing*: three distinct game-theoretic structures live here — (i) zero-sum minimax (linear duality: θ, W32.3), (ii) equilibrium/potential-game global optimality (nonconvex: G2), (iii) second-variation stability of a Gibbs overlap (all-n LC). Conflating them is the main trap; the three cards separate them.

## 2. Mechanism cards

### W1-GAME-01 — Symmetric potential-game duality for G2: the correlated-equilibrium LP dual is vacuous

- **card_id:** EV-W1-GAME-01 · **claim_id:** W1-GAME-01 · **seat:** W1-GAME · **wave:** W1 · **date:** 2026-12-17
- **category:** E (primary), B, D · **frontier:** F2
- **type:** no-go (for a relaxation class) + structural · **status:** PROVED (lemma (b), exact) + NUMERICAL (computed LP values) + CONDITIONAL on G2 for the interpretation
- **statement.** Let s∈[u1,3/5] with u1=1/(2cos(π/7))≈0.554958, W_s=I_7+sA(C7), Q_s=W_s^{⊗2}∈R^{49×49}, and m_2(s)=min_{p∈Δ_49} p^T Q_s p. (a) The KKT points of m_2(s) are exactly the symmetric Nash equilibria of the symmetric cost game Γ_s with cost matrix Q_s and exact potential F(p)=p^T Q_s p on Δ_49. (b) [PROVED, all s] Let Q≥0 be symmetric with a zero entry, m>0, M=Q−mJ (J=11^T). Every probability μ supported on Z_Q={(i,j):Q_ij=0} lies in CE(M)∩CCE(M) (correlated and coarse-correlated equilibria of the symmetric minimisation game with cost M), and min_{μ∈CE(M)}⟨M,μ⟩ = min_{μ∈CCE(M)}⟨M,μ⟩ = −m = min_{ij} M_ij. (c) [NUMERICAL, s=3/5] With m=0.09325707016762994 (the recorded S20 branch, reconstructed exactly) the two LP optima both equal −0.09325707016762994. Hence the equilibrium-polytope LP dual cannot certify the copositivity of Q_s−mJ, i.e. cannot close G2. At s=.56 the value is −0.0911629981; at s=.58 −0.0922653877 (both with the recorded phase supports).
- **sign.** Negative for the LP-lower-bound direction: the largest certified lower bound this relaxation gives is −m<0, far below the needed 0 (and far below the K1/K2 SDP values .092765/.093122). It is an obstruction, not a bound.
- **assumption_broken / why new after nearest prior.** The archive tried convex SDP/moment relaxations of G2 (DNN .090851972 → K1 .092765171 → K2 .093122280 → candidate .093257070; PHASE4_SYNTHESIS.md:14,17; WORKING_STATE:522) and local KKT branch checks (phase3/m1-global-cert), but wrote no game-equilibrium polytope and never recorded the trivial collapse. FTS hits for "correlated equilibrium" are 4 unrelated uses of "equilibrium"; "coarse correlated" and "potential game" have 0 hits. Nearest prior minimax duality is the Step-13 Core-Minimax game M^{−1}=min_μ max_Core(−μ̂) (probe2_xray_core_and_qp.py:3) — a *linear* Schrijver-θ′ dual over probability measures and Core frequencies, a different object. The new content is the exact collapse lemma plus the statement that no convex correlated-strategy dual can close G2.
- **mechanism (reproducible).** Set Q=Q_s. (b): M_ij=−m for Q_ij=0; M_ij≥−m for all i,j. Fix i' and any μ on Z_Q. Then ∑_{ij} μ_ij(M_ij−M_i'j)=∑_{ij}μ_ij(−m−Q_i'j+m)=−∑_j μ_col(j)Q_i'j≤0, so μ∈CCE(M); the CE inequality is the row version ∑_j μ_ij(M_ij−M_i'j)=−∑_j μ_ij Q_i'j≤0. Since M≥−m, no distribution attains <−m; the value is exactly −m. (c) verified with scipy.optimize.linprog/HIGHS (status 0) and the explicit zero-supported μ (CE max deviation 0.0; CCE max deviation −0.0988; value −m).
- **formal_correspondence.** OBJECT: symmetric quadratic program p^TQ_sp on the simplex ↔ exact-potential symmetric game / symmetric Nash equilibrium; correlated and coarse-correlated equilibrium polytopes are its LP relaxations. POSITIVITY SIGN: copositivity of Q_s−mJ (want ≥0) vs the LP relaxation returning −m (negative). COMPLEXITY: the relaxation is a linear program over 49²=2401 variables and ≤49² deviation inequalities (HIGHS, milliseconds); the genuine object is nonconvex (product distributions p⊗p only). ARGUMENT SHAPE: minimax/equilibrium relaxation + exact witness proving the relaxation is vacuous.
- **falsifiable_consequence.** Run the CE LP at s=3/5 with m the recorded branch: the optimum is exactly −m. Any future claim that a correlated-equilibrium/dual LP certifies G2 is false.
- **falsifier / kill condition.** If the CE or CCE LP optimum were ≥0 (or >−m), the collapse lemma would be wrong. This is already pre-registered and the computation returns −m. The card is killed (as a G2 engine) only if someone exhibits a nonlinear product-constrained dual.
- **minimal_test.** §5 script: predict LP=−0.09325707016762994 (tolerance 1e−10), CE max deviation ≤1e−14. Cost <1 s CPU.
- **compute_path.** §5; HIGHS via scipy.optimize.linprog; inputs the exact support S20 from checks/c1_exact_attempt_status.json; independent rerun by Verification Lead or W1-TCS/W1-CONIC.
- **prior_art (≥3 historical backlinks, exact path:line + quote).**
  1. research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:14 — "| .60 | .093257070 | .090851972 | .092765171 | .093122280 | 1.35e−4 |" — NUMERICAL, target claim HIST-E03. Relation: calibrates (K2 dual bound .093122280 < candidate).
  2. memory/WORKING_STATE.md:522 — "K2 dual bound .093122280 at .60 vs candidate .093257070 (gap ≥1.35e−4)" — NUMERICAL. Relation: calibrates.
  3. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:91 — "every sound all-n bound is the value of a cone program of the listed convex type; if a convex relaxation is θ-tight, no bound can be <θ." — OPEN assumption C. Relation: extends (the collapse adds an LP class to the convex-relaxation map).
  4. research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:15 — "This completes the next test in `BEST_BET.md`, conditional on G2; it is not an all-n proof." — CONDITIONAL (C7-HIST-018). Relation: requires (the G2 gate whose certificate family this card narrows).
  5. research/06_socratic_steps/socratic_step13_theta_lin/probe2_xray_core_and_qp.py:3 — "Minimax Game M^{-1} = min_mu max_{Core} (-mu_hat), & Exact PSD Quadratic Bound 1 + 1/(min mu^T F0 mu)!" — nearest prior minimax duality, different object.
  6. research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:14 — "An **exact n=2 Sturm/SOS certificate that C₁≥0 on the recorded rational branches**." — CONJECTURE context (C7-HIST-019).
- **cross_links (two-way; state accepted).**
  - CITE-IT-GAME-01 ↔ W1-IT-01 (F6 LC/KKT budget), label calibrates, reply accepted (W1-IT message 2026-12-17).
  - CITE-TCS-GAME-01 ↔ W1-TCS-02 (G2 rational KKT interval branch-and-bound), label extends, reply accepted.
  - CITE-TCS-GAME-02 ↔ W1-TCS-01 (boundary/Farkas no-go at s=3/5), label extends, reply accepted.
  - CITE-GAME-SPEC-02 ↔ W1-SPEC-02 (bordered Schur/inertia LC budget), label extends, reply accepted (initiated by W1-SPEC; GAME accepted).
  - CITE-CONIC-GAME-01 ↔ W1-CONIC-01 (F2 49-variable G2 copositive face–Schur stratification), label extends, reply accepted.
- **calibration.** C5: PASS (lemma is graph-general and claims no bound on C5; α(C5²)=5 and the keyed-flat C5⁴ witness untouched). G27: N/A (C7 n=2 G2-specific statement; no all-graph bound claimed). vac: PASS (non-tautological: the LP value −m is strictly below the product-distribution value m>0; the strict gap is the content). prior: PASS (queries logged; nearest prior named). W32.3: N/A (not a multiplicative functional). G0/A38-3: N/A.
- **dependencies.** G2 open (not a premise of the proved lemma); C1/LC conjecture (C7-HIST-019), SP; C7-HIST-018 conditional on G2. The card itself is unconditional.
- **grader (independent).** Verification Lead; propose W1-TCS and W1-CONIC as independent runners (they hold adjacent cards). Author does not self-grade.
- **evidence.** §5 output: m=0.09325707016762994; support-gradient spread 1.4e−17; off-support slack 6.694e−3; q marginals 1.4e−17; LP −0.09325707016762994. Dual-solver note: the LP is solved by HIGHS only (LP, rational data); the nonzero gap to the SDP bounds is structural, not solver noise.
- **novelty.** candidate (independent dup_check reviewer pending: CRO / W1-IT offered). **dup_check:** queries ["correlated equilibrium graph capacity", "coarse correlated equilibrium theta", "potential game quadratic program simplex", "symmetric Nash equilibrium copositive", "minimax game core dual theta prime"]; hits [Step-13 probe2_xray_core_and_qp.py:3 (different minimax object); exhaustive "correlated equilibrium" FTS: 4 unrelated hits]; object_key = "OBJECT: exact-potential symmetric game + CE/CCE polytope of Q_s=W_s^{⊗2} | POSITIVITY SIGN: LP lower bound = −m<0 | COMPLEXITY: LP, 2401 vars | ARGUMENT SHAPE: equilibrium relaxation collapse with zero-entry witness"; aliases ["correlated equilibrium LP", "coarse correlated equilibrium", "symmetric quadratic program", "copositive dual", "shared-mix game"]; nearest_prior ["Step-13 Core-Minimax minimax game (linear θ′ dual)", "K2 Parrilo SDP (different convex class)"]; reviewer "CRO/pending"; verdict "candidate". **decision:** draft.

### W1-GAME-02 — Complement-sacrifice duality and the θ/θ̄ interpolation: multiplicative, W32.3-compatible, and unsound

- **card_id:** EV-W1-GAME-02 · **claim_id:** W1-GAME-02 · **seat:** W1-GAME · **wave:** W1 · **date:** 2026-12-17
- **category:** B (primary), E, L · **frontier:** F1 (with F9-adjacent spectral-point content)
- **type:** no-go / calibration · **status:** candidate REFUTED (the interpolation is not a valid bound); the W32.3 window and the Vrana log-convexity facts are prior PROVED.
- **statement.** (a) [prior] K:=closure{(logΦ(C7), logΦ(C̄7)): Φ∈Δ(G)} is compact and convex (Vrana log-convexity); θ(C7)θ(C̄7)=7 and any Φ∈Δ(G) with Φ(C5)=√5 and Φ(C7)<θ(C7) has Φ(C̄7)∈(2.109916264, √5] (W32.3). (b) [new, KILLED] The geometric complement interpolation Φ_λ(G):=θ(G)^{1−λ}θ(Ḡ)^λ (0<λ<1) is exactly ⊠-multiplicative (θ is; θ∘complement is, because θ is multiplicative under the co-normal/OR product = complement of the strong product), satisfies Φ_λ(C5)=√5, Φ_λ(C7)<θ(C7), Φ_λ(C̄7)∈(θ̄,√5] for 0<λ≤λ*=log(√5/θ̄)/log(θ/θ̄)=0.12830081, and Φ_λ(G27)=9^{1−λ}3^λ<9 (θ(G27)=9, θ(Ḡ27)=3 computed). It therefore passes W32.3 and the G27 separation test, yet it is NOT sound: on the edgeless graph E4, α(E4)=4 while Φ_λ(E4)=4^{1−λ}<4. So W32.3 + C5 + G27 + multiplicativity do not imply soundness. (c) Consequence: any new spectral point must be a genuinely new object; a pure complement-interpolation/mean of θ and θ∘complement is impossible. The "sacrifice game" reading: the E-principle inequality is a two-sided zero-sum comparison; soundness is an independent third axiom (Φ≥α on all graphs).
- **sign.** The candidate would have given Φ(C7)<θ; it is killed by the sign failure on E4 (Φ<α). The card's net sign is negative / no corridor move.
- **assumption_broken / why new after nearest prior.** The archive proved "interpolation cannot enter the strip" for *spectral points* f,g (seat_omega.md:167–170): a geometric mean h=f^θ g^{1−θ} is multiplicative, monotone, normalised but only superadditive; and if f,g are sound it satisfies h(C7)≥min(f,g)≥θ. That proof does NOT cover g=θ∘complement because θ∘complement is not a spectral point (not ≥α, not additive: θ(Ḡ⊔H̄) vs sums; at E4 it equals 1). The candidate Φ_λ is the first interpolation to pass W32.3 and G27 while being non-sound; its kill is on a one-vertex class of graphs. Nearest prior also: Lozanovskii geometric-mean corners CLOSED (pos1_e4.md:90); cycle8 convex-corner minimax rigidity (cycle8_banach.md:24–29).
- **mechanism (formal).** co-normal product: \overline{G⊠H} = Ḡ * H̄; θ is multiplicative for both ⊠ and * (wedge_d_c1.md:21, d1_product_predicate.py:7); hence θ∘complement is ⊠-multiplicative. Then Φ_λ(G⊠H)=Φ_λ(G)Φ_λ(H). Φ_λ(C5)=√5 (C5 self-complementary); the W32.3 window is proved by solving the two linear-log inequalities; λ*=0.12830081 where Φ_λ(C̄7)=√5. G27: θ(G27)=9, θ(Ḡ27)=3 (SRG(27,10,1,5); θ=9 from calibration_suite.py:27, θ̄=3 computed by SDP), so Φ_λ(G27)<9 for λ>0. Soundness fails at E4: θ(E4)=4, θ(K4)=1, α(E4)=4.
- **formal_correspondence.** OBJECT: two-sided completeness/correlation dual pair (G, complement) vs multiplicative interpolation. POSITIVITY SIGN: passing all fixed-graph windows but negative on the universal soundness inequality Φ≥α. COMPLEXITY: elementary closed form (multiplicative, no optimization). ARGUMENT SHAPE: counterexample kill (edgeless graph) after a window/soundness separation.
- **falsifiable_consequence.** Any proposal of the form "Φ=θ^{1−λ}θ̄^λ passes W32.3/C5/G27, hence is a candidate spectral point" is false. The minimal witness is E4.
- **falsifier / kill condition.** This card is a kill record; re-opening requires a different functional (not a monotone mean of θ and θ̄) — e.g. W1-SPEC-03 / W1-TENSOR-02 candidates.
- **minimal_test.** §5 script part B: Φ_{0.05}(E4)=3.73213197<4=α(E4); Φ_{λ*}(C7)=3.13049517<θ; Φ_{λ*}(C̄7)=2.23606798=√5; G27 values 9^{1−λ}3^λ<9.
- **compute_path.** θ(G27), θ(Ḡ27) by CLARABEL SDP 27×27 (or use calibration_suite); no external artifacts; number check by hand.
- **prior_art.**
  1. docs/BREAKTHROUGHS.md:69 — "MUST strictly sacrifice tightness on the complement: $\Phi(\overline{C_7}) > \vartheta(\overline{C_7}) \approx 2.109916264$" — PROVED; relation calibrates.
  2. docs/OPEN_PROBLEMS.md:24 — "\Phi(\overline{C_7}) \in (2.109916264,\; \sqrt{5} \approx 2.236067977]." — PROVED; relation calibrates.
  3. HISTORICAL_BASELINE_V2.md:154 — "W32.3: any multiplicative Φ∈Δ(G) with Φ(C₅)=√5 and Φ(C₇)<ϑ(C₇) must satisfy Φ(C̄₇)∈(2.109916264, √5]." — PROVED (B05); relation calibrates.
  4. research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_mechanism_framing.md:53 — "The log-image 𝒦(C₇, C̄₇) is compact and convex." — PROVED; relation requires.
  5. research/02_discovery_stages/stage21/cycle1/wedge_d_c1.md:31 — "The E-principle closure (Yan; Amaral–Cabello) is `F(G)F(Ḡ) ≥ |V|`, i.e. P4 / W32.3." — PROVED; relation calibrates.
  6. research/02_discovery_stages/stage11/seminar/pos1_e4.md:90 — "### 2.4 Candidate Family 4: Lozanovskii Geometric-Mean Corners & Explicit Dual Spectra — **CLOSED (`C_5^2` / `W32.3`)**" — PROVED closure; relation extends (different, non-corner interpolation).
  7. research/06_socratic_steps/socratic_step20_theorists/seat_omega.md:167 — "Take spectral points f and g and θ ∈ (0,1). Then h = f^θ g^{1−θ} is ⊠-multiplicative, monotone, and normalised (n^θ n^{1−θ} = n)." — PROVED; relation extends (their proof needs f,g sound spectral points; θ̄ is not one).
  8. research/02_discovery_stages/stage21/cycle1/wedge_d/d1_product_predicate.py:7 — "quantum     = theta(G*H) = theta(G) theta(H)" — PROVED; relation requires (co-normal multiplicativity).
  9. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:109 — ""Every spectral point f∈Δ(𝒢) has f(C₇)≥θ." This is an inventory (A1/A5), not a classification theorem." — OPEN; relation contextual.
- **cross_links (two-way; state accepted).**
  - CITE-GAME-SPEC-01 ↔ W1-SPEC-03 (multiplicative matrix-functional candidate in SDP/minimax dual form), label extends, reply accepted (initiated by W1-SPEC; GAME accepted).
  - CITE-TENSOR-GAME-01 ↔ W1-TENSOR-02 (Escape-C/Face-I graph-limit spectral point, W32.3/triple-crossing constraints), label extends, reply accepted.
- **calibration.** C5: PASS (Φ_λ(C5)=√5 for every λ; no over-kill; the soundness kill is on E4, not C5). G27: PASS (Φ_λ(G27)=9^{1−λ}3^λ<9 for λ>0; separates). vac: PASS (the W32.3 window is a genuine constraint; the candidate is not uniform/trivial). prior: PASS (queries logged). W32.3: PASS by construction for 0<λ≤0.12830081. G0/A38-3: N/A.
- **dependencies.** W32.3 (PROVED), Vrana log-convexity (PROVED, r6_mechanism_framing.md:50–55), co-normal θ-multiplicativity (PROVED, wedge_d_c1.md:21–22). The negative conclusion is unconditional.
- **grader (independent).** Verification Lead / CRO; W1-SPEC and W1-TENSOR hold the linked spectral-point cards.
- **evidence.** §5 part B numbers: λ*=0.128300809769; Φ_{λ*}(C7)=3.130495168, Φ_{λ*}(C̄7)=2.236067977, Φ_{0.05}(E4)=3.732131966; θ(G27)=9.000000001, θ(Ḡ27)=3.000000000 (CLARABEL, 27×27); θ(Ḡ27)=3 is exact by SRG spectrum if needed.
- **novelty.** candidate (kill record; independent dup_check pending). **dup_check:** queries ["geometric mean theta", "log-convex interpolation", "complement AND interpolation AND spectral point", "Lozanovskii", "theta complement interpolation"]; hits [seat_omega.md:167; pos1_e4.md:90; cycle8_banach.md:24–29]; object_key = "OBJECT: Φ_λ=θ^{1−λ}θ̄^λ on (G,Ḡ) | POSITIVITY SIGN: multiplicative/window-passing but Φ(E4)<α | COMPLEXITY: closed form | ARGUMENT SHAPE: interpolation + edgeless-graph counterexample"; aliases ["complement geometric interpolation", "θ/θ̄ geometric mean", "Lozanovskii corner"]; nearest_prior ["seat_omega R2.2 (spectral-point interpolation)", "Lozanovskii geometric-mean corners", "Vrana log-convexity"]; reviewer "CRO/pending"; verdict "candidate". **decision:** draft (REFUTED candidate retained).

### W1-GAME-03 — Replica-symmetric overlap coupling of the KKT equilibrium; LC/C1 as a second-variation (ESS/AT) condition

- **card_id:** EV-W1-GAME-03 · **claim_id:** W1-GAME-03 · **seat:** W1-GAME · **wave:** W1 · **date:** 2026-12-17
- **category:** J (primary), D, E · **frontier:** F4
- **type:** structural + CONJECTURE · **status:** identity PROVED (elementary) and verified to 1.4e−17; C1≥0 / LC remain CONJECTURE
- **statement.** Let n≥1, s∈[u1,3/5], p a KKT minimiser of m_n(s)=min_{p∈Δ} p^T W_s^{⊗n}p, Q=W_s^{⊗n} (Q(x,y)=∏_i (I+sA)_{x_i y_i}), and q(x,y)=p_x p_y Q(x,y)/m_n(s). (a) [PROVED] q is symmetric and has both marginals equal to p: ∑_y q(x,y)=p_x(Qp)_x/m=p_x for every x in supp p (KKT makes (Qp)_x=m on supp p); so q is a replica-symmetric overlap coupling with equal marginals p, the Gibbs/overlap object native here. (b) [PROVED, recorded identity] with h(x)=E_q[a|X=x], E=E_q[a], r=a−h(X)−h(Y)+E, a=number of adjacent coordinates: C1=2Var_p(h)+E−Var_q(r)=Θ_n+E_q[(h(X)−h(Y))²], where Θ_n=E+Var_p(h)−E_q Var_q(a|X). (c) [CONJECTURE] C1(n,s)≥0 for every n and every KKT minimiser; equivalently Θ_n≥0. If (c) holds for all n, then by the recorded implication LC holds; with the entropy floor SP and (P3) this gives Θ(C7)≤3.31075<θ.
- **sign.** Positive/structural: the theorem candidate would give a strict upper bound Θ(C7)≤3.31075<θ if C1 and SP hold. This card does not prove it.
- **assumption_broken / why new after nearest prior.** No archive hits for "replicon / AT stability / de Almeida–Thouless / evolutionarily stable / potential game / quantal response". The overlap language exists in PROBLEM_ANATOMY_PHYSICS.md:78 ("the quenched order parameter is the overlap of two replicas") and the 1RSB line WALL_AUTOPSY.md:77 is only n≤3; the archive's C1 proof route is analytic (lc-proof spectral identity), not a pairwise Gibbs-overlap/second-variation reading. The new formal content is (i) the KKT minimiser makes the pair law q an exact self-coupling (a *replica-symmetric* equilibrium object, not a mean-field ansatz), and (ii) the dictionary C1≥0 ↔ second-variation stability (ESS/AT-type) of that equilibrium. This re-derives the same inequality but names the object whose global optimality is the missing lemma.
- **mechanism.** The KKT conditions of the quadratic program on the simplex give (Qp)_x=m for x∈supp(p), (Qp)_x≥m otherwise. Summation over y gives the marginal identity. The second variation of F(p)=p^TQp on the tangent space of the simplex is 2∑_xv_x(Qv)_x; the recorded Φ_n is its restriction to the "coordinate-conditional" directions, and C1 is the m=1 truncation (BEST_BET.md:12; lc-proof). Reading q as the overlap distribution makes "Θ_n≥0" a replicon/AT-positivity statement.
- **formal_correspondence.** OBJECT: KKT equilibrium q of the shared-mix potential game ↔ replica-symmetric overlap coupling (both marginals p). POSITIVITY SIGN: second-variation / AT-stability form, C1≥0 (want positive). COMPLEXITY: n-block state space (49 at n=2); no algorithm — the conjecture is all-n. ARGUMENT SHAPE: variational/Gibbs stability inequality.
- **falsifiable_consequence.** At any n and s∈[u1,3/5] a KKT minimiser with C1<0 (or Φ_n<0) refutes the conjecture; already tested positive at n≤3 and Phase-5 rows (10/10). All 10 Phase-5 rows have C1>0 with C1/Θ∈[1.24,2.48].
- **falsifier / kill condition.** Any KKT point with C1<0; or proving C1≥0 equivalent to a tautology (no weaker).
- **minimal_test.** §5 part C: reconstruct the n=2, s=3/5 branch from S20, verify q marginals = p (max dev 1.4e−17), symmetry (0), support 68; then compute C1 on that p (recorded .260627 at s=.60).
- **compute_path.** §5; pure numpy; no solver beyond the 20×20 linear solve for u=Q_SS^{-1}1 (deterministic rational branch). Independent selection of one of the two phase supports (S21/S20) from c1_exact_attempt_status.json.
- **prior_art.**
  1. research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:5 — "at a KKT minimiser let $q(x,y)=p_xp_yW_{xy}/m$, $h(x)=E_q[a|X=x]$, $E=E_q[a]$ and $r=a-h(X)-h(Y)+E$." — CONDITIONAL (C7-HIST-018); relation requires.
  2. research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:7 — "**C₁(n,s) := 2Var_p(h) + E_q[a] − Var_q(r) ≥ 0**" — CONJECTURE (C7-HIST-019); relation requires.
  3. research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:12 — "The exact identity Φ_n=Θ_n+2Σ_j c_j²(1/λ_j−1)≥Θ_n makes C₁ its m=1 truncation" — PROVED identity; relation extends.
  4. research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md:78 — "the quenched order parameter is the overlap of two replicas." — physics analogy; relation extends (formalizes it as q).
  5. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:77 — "1RSB gap computed n≤3 (finite)" — NUMERICAL; relation contextual (F4 not closed).
  6. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:95 — "P1 is FALSE on (.595688,1]" — PROVED/NUMERICAL refutation (C7-HIST-020); relation requires (symmetry breaking exists: product/RS ansatz is not globally valid).
  7. HISTORICAL_BASELINE_V2.md:215 — "C₁ := 2Var_p(h)+E−Var_q(r) ≥ 0 for every KKT minimiser (sufficient for LC); C₁/Θ ∈ [1.24,2.48] over the ten Phase-5 rows." — CONJECTURE (D04); relation requires.
  8. research/02_discovery_stages/stage21/cycle1/wedge_d_c1.md:22 — "3. Hence the d-fold KCBS₇ game has NCHV rate **exactly 3** and quantum rate `ϑ(C_7)`. No parallel repetition of KCBS₇ ever sees `Θ(C_7)`." — PROVED D1; relation calibrates (the quantum-game value is θ-tight; not new content).
- **cross_links (two-way; state accepted).**
  - CITE-IT-GAME-02 ↔ W1-IT-02 (nonlinear SDPI / entropy-power on W_s), label extends, accepted (W1-IT).
  - CITE-STAT-GAME-01 ↔ W1-STAT-01 (pressure-curvature / second-law: g_n″(β)=E_q[a]−Φ_n), label calibrates, accepted.
  - CITE-OPALG-GAME-01 ↔ W1-OPALG-01 (theta-body domination / all-n tracial NC theta-ceiling), label calibrates, accepted.
- **calibration.** C5: PASS (identity is graph-general; no C5 bound claimed; no over-kill). G27: N/A (C7-specific conjecture; G27 control not run for the n-block m_n object). vac: PASS (non-tautological: C1>0 is a specific numeric inequality; refuted pointwise strengthening CSB shows it is not an identity). prior: PASS. W32.3: N/A (no multiplicative functional claimed). G0/A38-3: N/A.
- **dependencies.** C7-HIST-019 (C1 conjecture), C7-HIST-018 (C1 n=2 conditional on G2), SP (open), P3 (recorded conditional implication), G2 (only for the finite certificate). No unproved claim is used as a premise of the proved identity.
- **grader (independent).** Verification Lead; W1-IT (LC/KKT) and W1-STAT (F4 pressure-curvature) as adjacent holders.
- **evidence.** §5 part C output: support gradient spread 1.39e−17; off-support min−m = 6.694e−3; objective p^TQp = m = 0.09325707016762994; q marginal max error 1.39e−17; symmetry error 0; q support 68 entries.
- **novelty.** candidate (independent dup_check pending). **dup_check:** queries ["replica symmetric AND overlap", "AT stability OR AT line", "de Almeida OR Thouless OR replicon", "evolutionarily stable OR ESS", "potential game", "quantal response"]; hits [PROBLEM_ANATOMY_PHYSICS.md:78 overlap sentence; WALL_AUTOPSY.md:77 1RSB n≤3; 0 hits for replicon/AT/ESS/potential game/quantal response]; object_key = "OBJECT: KKT pair law q=p_xp_yQ_xy/m as replica-symmetric overlap | POSITIVITY SIGN: second-variation C1≥0 | COMPLEXITY: n-block Gibbs coupling | ARGUMENT SHAPE: Gibbs/variational stability"; aliases ["replica-symmetric overlap", "Gibbs coupling", "ESS stability", "replicon positivity"]; nearest_prior ["C1_N2_CERTIFICATE", "BEST_BET C1", "lc-proof spectral identity"]; reviewer "CRO/pending"; verdict "candidate". **decision:** draft.

## 3. Concrete theorem candidate (one)

**T-GAME-1 (all-n replica-symmetric stability of the KKT equilibrium) — CONJECTURE.**
Let s∈[u1,3/5], n≥1, p a KKT minimiser of m_n(s), q(x,y)=p_xp_yW_s^{⊗n}(x,y)/m_n(s). Define Θ_n:=E_q[a]+Var_p(h)−E_q Var_q(a|X), with a=number of adjacent coordinates, h(x)=E_q[a|X=x], E=E_q[a]. Then Θ_n≥0 (equivalently C1(n,s)=Θ_n+E_q[(h(X)−h(Y))²]≥0); by the recorded implication this gives LC and, with the entropy floor SP, Θ(C7)≤3.31075<θ.

- Quantifiers: ∀n≥1, ∀s∈[u1,3/5], ∀ KKT minimisers p of m_n. Hypotheses: H1 p exists (compactness of Δ); H2 the KKT system; H3 the recorded variance identity C1=Θ_n+E_q[(h(X)−h(Y))²] [PROVED]; H4 SP [CONJECTURE, separate].
- Proof-obligation DAG: (O1) derive q marginals = p from KKT [PROVED here, elementary]; (O2) prove Θ_n≥0 for all KKT minimisers [MISSING LEMMA]; (O3) identify C1 as second variation (replicon positivity) [definition/algebra, recorded identity]; (O4) plug into LC (Φ_n≥0) and (P3); (O5) add SP ⇒ Θ≤3.31075<θ [recorded, conditional].
- Missing lemma (exact): **Θ_n≥0** for every n and every KKT minimiser (equivalently C1≥0). Exact finite evidence: C1>0 on the recorded n=2 branch (conditional on G2; C1_N2_CERTIFICATE:12–15), and all 10 Phase-5 rows (C1/Θ∈[1.24,2.48]).
- Dependencies: C7-HIST-019, C7-HIST-018, G2, SP, P3. Status: CONJECTURE (not PROVED; no corridor movement).

## 4. Pre-registered kill test

**K-GAME-1 (run and passed):** in §5 script, at s=3/5 reconstruct the S20 branch, form M=Q_s−mJ with m=p^TQ_sp, and solve the CE LP min ∑μM s.t. μ≥0, ∑μ=1, ∑_j μ_ij(M_ij−M_i'j)≤0 ∀i,i'. PASS iff |optimum + m|≤1e−10 and the zero-supported μ gives value −m with CE max deviation ≤1e−14; FAIL (kill W1-GAME-01's collapse lemma) otherwise. Result: optimum = −0.09325707016762994, PASS. Same at s=.56 (−0.0911629981345) and s=.58 (−0.0922653877109). Cost: <5 s CPU, pure scipy HIGHS.
**K-GAME-2 (run and failed the candidate):** Φ_{0.05}(E4)=3.732131966<4=α(E4) kills Φ_λ as a sound spectral point. PASS if ≥α; result FAIL ⇒ W1-GAME-02's interpolation candidate is dead. Cost: arithmetic.
**K-GAME-3 (pre-registered for the conjecture):** at any n, s, evaluate C1(n,s) at a KKT minimiser; FAIL if C1<0. Already positive at n≤3 and the ten Phase-5 rows; no all-n test yet.

## 5. Small reproducible computation path (self-contained; CPU; 1 s)

Run: /tmp/w1game_venv/bin/python - (any Python with numpy+scipy; no cvxpy needed for parts A/C; part B needs cvxpy+CLARABEL only for the optional SDP check, θ(G27),θ(Ḡ27) are given exactly). The exact supports S20/S21 are stated inline so the script has no file dependency.

```python
import numpy as np
from scipy.optimize import linprog
n=7; A=np.zeros((n,n))
for i in range(n): A[i,(i+1)%n]=A[(i+1)%n,i]=1.0
S21=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S20=S21[:-1]
for s,S in [(0.56,S21),(0.58,S20),(0.60,S20)]:
    W=np.eye(n)+s*A; Q=np.kron(W,W)
    u=np.linalg.solve(Q[np.ix_(S,S)],np.ones(len(S))); m=1/u.sum()
    pf=np.zeros(49); pf[S]=u/u.sum(); g=Q@pf; off=np.setdiff1d(np.arange(49),S)
    q=np.outer(pf,pf)*Q/m
    M=Q-m*np.ones((49,49)); Z=(Q==0).astype(float); mu=Z/Z.sum()
    Aub=np.array([(M-M[i2,:][None,:]).ravel() for i2 in range(49)])
    res=linprog(M.ravel(),A_ub=Aub,b_ub=np.zeros(49),A_eq=np.ones((1,49*49)),b_eq=[1.0],bounds=(0,None),method='highs')
    print('s',s,'m',repr(float(m)),'KSspread',g[S].max()-g[S].min(),'offslack',g[off].min()-m)
    print('  q-marginal-err',np.abs(q.sum(1)-pf).max(),'sym',np.abs(q-q.T).max(),'qsupp',(q>1e-14).sum())
    print('  CEopt',res.fun,'CEdev',max(np.sum(mu[i,:]*(M[i,:]-M[i2,:])) for i in range(49) for i2 in range(49)))
```
Expected output: s=0.56 m=0.0911629981345412; s=0.58 m=0.092265387710896; s=0.60 m=0.09325707016762994; KSspread ~1e-17; offslack >0; q-marginal-err ~1.4e-17; qsupp=68 at .60; CEopt=-m exactly; CEdev ≤1e-14.
Optional SDP check: θ(G27)=9.000000001, θ(Ḡ27)=3.000000000 with CLARABEL on the G27 builder in scripts/calibration_suite.py:47–85; θ(C7)=3.3176672074, θ(C̄7)=2.1099162642 by formula.
Interpolation check (W1-GAME-02): λ*=0.12830080976914432; Φ_{λ*}(C7)=3.130495168; Φ_{λ*}(C̄7)=2.236067977; Φ_{0.05}(E4)=4^{0.95}=3.732131966<4.

## 6. Cross-seat link register (accepted; two-way)

| our claim | cite_id | target | seat | label | state |
|---|---|---|---|---|---|
| W1-GAME-01 | CITE-IT-GAME-01 | W1-IT-01 | W1-IT | calibrates | accepted |
| W1-GAME-01 | CITE-TCS-GAME-01 | W1-TCS-02 | W1-TCS | extends | accepted |
| W1-GAME-01 | CITE-TCS-GAME-02 | W1-TCS-01 | W1-TCS | extends | accepted |
| W1-GAME-01 | CITE-GAME-SPEC-02 | W1-SPEC-02 | W1-SPEC | extends | accepted |
| W1-GAME-01 | CITE-CONIC-GAME-01 | W1-CONIC-01 | W1-CONIC | extends | accepted |
| W1-GAME-02 | CITE-GAME-SPEC-01 | W1-SPEC-03 | W1-SPEC | extends | accepted |
| W1-GAME-02 | CITE-TENSOR-GAME-01 | W1-TENSOR-02 | W1-TENSOR | extends | accepted |
| W1-GAME-03 | CITE-IT-GAME-02 | W1-IT-02 | W1-IT | extends | accepted |
| W1-GAME-03 | CITE-STAT-GAME-01 | W1-STAT-01 | W1-STAT | calibrates | accepted |
| W1-GAME-03 | CITE-OPALG-GAME-01 | W1-OPALG-01 | W1-OPALG | calibrates | accepted |

Every card has ≥2 accepted two-way links from distinct seats (GAME-01: IT, TCS, SPEC, CONIC; GAME-02: SPEC, TENSOR; GAME-03: IT, STAT, OPALG). All replies were received by message on 2026-12-17 except the two initiated by W1-SPEC (SPEC-01/SPEC-02) and the one initiated by W1-TENSOR, which GAME accepted and answered.

## 7. Assumption ledger (all cards)

| id | assumption | status | consequence if false |
|---|---|---|---|
| AL-G1 | G2: the recorded rational two-phase n=2 branch (S21→S20 at s*≈0.563546) is the global minimiser of m_2(s) | OPEN; K2 dual .093122280 vs candidate .093257070, gap 1.35e−4 | the C1 n=2 Sturm certificate stays conditional; the candidate m is not certified global |
| AL-G2 | C1(n,s)≥0 for every n, s∈[u1,.60], every KKT minimiser (all-n C1 conjecture, C7-HIST-019) | CONJECTURE | if a counterexample exists the LC route dies; if true → LC |
| AL-G3 | SP uniform entropy floor Δ_n(s0)≥c>0 all n | CONJECTURE | needed only for the Θ≤3.31075 conclusion |
| AL-G4 | (P3) implication LC+SP ⇒ Θ<θ (recorded, conditional) | recorded CONDITIONAL | no all-n bound without it |
| AL-G5 | u1=1/(2cos(π/7))≈0.554958, s*≈0.563546, supports S21/S20 | recorded phase-2 branch data | used only for the 3-point LP computation, independently reconstructs m to 1e-17 and matches the archive to 6 decimals |
| AL-G6 | θ is multiplicative for ⊠ and for the co-normal product (θ(G*H)=θ(G)θ(H)); θ(C7)θ(C̄7)=7 | PROVED prior (wedge_d_c1.md:21–22; d1_product_predicate.py:7; baseline B01) | Φ_λ multiplicativity would fail (it is corroborated on the pair set) |
| AL-G7 | Φ_λ is not sound because E4 has θ=4, θ(K4)=1, α=4 | PROVED by inspection | if some other graph broke earlier it would still be killed |
| AL-G8 | every CE/CCE value at s=.56,.58,.60 is the LP optimum −m | NUMERICAL + exact witness; LP solved by HIGHS | the collapse lemma is the proof; the computation is only calibration |

## 8. What is not claimed / blockers / next step

- No corridor movement. No new spectral point is produced: the only explicit complement-interpolation candidate is killed (edgeless graph); the surviving candidates are W1-SPEC-03 and W1-TENSOR-02.
- The GAME route makes three sharp statements: (i) the equilibrium/CE/CCE LP dual is vacuous for G2 (proved); (ii) the W32.3 window plus C5/G27 separation and multiplicativity do not imply soundness (killed interpolation); (iii) the all-n LC target can be read as second-variation stability of the replica-symmetric overlap q, with missing lemma Θ_n≥0.
- Unresolved: independent dup_check review (pending CRO); G2 global optimality; all-n C1 / SP. No RT-CAL rerun yet; all gates reported as self-declared pending independent verification.
- Next step (cheap): run the §5 CE LP independent — <1 s; and test a two-replica / Hessian block on the n=2 branch against C1, reported to W1-IT/W1-SPEC.

*End of W1-GAME.*
