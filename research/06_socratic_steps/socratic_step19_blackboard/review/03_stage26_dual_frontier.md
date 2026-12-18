# Review digest 03 — Stage 26: CORE_THEORY_MAP, PLAN, dual/, frontier/, recovery_audit/

Reader partition: `research/05_exact_theta_stages/stage26_theta_c7/{CORE_THEORY_MAP.md, PLAN.md, dual/, frontier/, recovery_audit/}`.
(`integration/`, `primal/`, `synth/` belong to another reader; `scratch/` ignored.)

This file is appended to as reading proceeds. Sections 1–8 of the brief are assembled at the end
(search for "FINAL SECTIONS"); the running notes below are the raw per-file account.

## 0. File inventory (git ls-files)

| path | files | md | py | json | other |
|---|---|---|---|---|---|
| CORE_THEORY_MAP.md | 1 | 1 (27 KB, 104 lines) | | | |
| PLAN.md | 1 | 1 (174 KB, 597 lines) | | | |
| dual/ | 279 | 70 | 129 | 76 | 2 png, 1 gif, 1 cpp |
| frontier/ | 64 | 16 | 32 | 16 | |
| recovery_audit/ | 1 | 1 (50 KB) | | | |

Total markdown ≈ 1.39 MB. dual/ has cycles 1–23 (cycle 1–2 as top-level files, cycle 3–5 as topic
sub-directories, cycle 6–23 as one report per cycle). frontier/ has cycles 8–23 only.

---

# RUNNING NOTES

## A. CORE_THEORY_MAP.md (Rev 99, dated Dec 14 2026) — read in full

It is a "living theory map" last revised at Stage 41; only its header is Stage-41; §3 is still titled
"Stage 36 Complete … Entering Stage 37" (stale relative to header).

- §1 ground truth: Lean corridor 3.258840066218353 ≤ Θ ≤ ϑ = 7cos(π/7)/(1+cos(π/7)) ≈ 3.317667207394096.
  d=700 "C23" checkpoint 3.258840754746108517194270523056 (`joint_physical_c23.json`; 258,639,591 side pairs +
  242,011,000 terminal pairs = 500,650,591 pairs, 0 conflicts; "independently verified", NOT in-repo Lean).
  Gap width 0.058826452648 = 1.7731% of ϑ.
  Lean-certified structural facts: Θ(C7bar) ≥ 2.056599295491104 (97.47% of ϑ(C7bar)=1+sec(π/7)≈2.109916264),
  Θ_lin(C7bar)=7^{1/3} (90.66%); Θ(C7⊠C7bar)=7; W32.3 complement-sacrifice lock (`ComplementDuality.lean`):
  any ⊠-submultiplicative Φ in Δ(G) with Φ(C5)=√5 and Φ(C7)<ϑ(C7) must have Φ(C7bar) ∈ (2.109916264, √5];
  continuous-torus equivalence (`ContinuousTorusAndCatalytic.lean`): Θ(C7) = asymptotic unit-cube L∞ packing
  rate on (R/3.5Z)^d; **Non-Perron obstruction (`NonPerronBarrier.lean`): ϑ(C7) is a cubic algebraic integer with
  conjugates [3.317667, 1.274127, −11.591794] so no finite nonnegative integer transfer matrix (regular language,
  finite substitution, periodic finite automaton) can have growth rate exactly ϑ(C7).**
  ← This is an EARLY, Lean-certified form of the Step-19 Galois obstruction (same conjugate 1.2741).
- §2.1 "Class A" (claimed true impossibilities, each with stated hidden assumption):
  UB-1 conic/SDP/2-point/1-marginal-quantum/sublinear-round hierarchies (hidden assumption: relaxes {0,1}
  integrality to moments / 1-marginal operators / o(n)-coordinate or fixed-k marginals). Includes "K14-1:
  ϑ'(C7^8, d_H ≥ 4)^{1/8} = ϑ(C7)", `LOCAL_LIFTS.md` fixed-k local lifts, Las_1.5 d=5 cliff, 2-point torus
  Cohn–Elkies.
  UB-2 rank/polynomial/tensor/polymatroid/single-graph topological (Haemers and fractional Haemers = 3.5 over
  every field; projective rank; all ⊠-closed s-tensor fitting supports; quantum/classical polymatroids;
  C*/vN projection norms; Box-complex; …). Hidden assumption: matrix/tensor fitting, operator monotonicity on
  vertex-transitive graphs, single-graph integer/conic normalisation.
  UB-3 1-point, 1D-line, fixed-r torus slices (Thm D20-2, "exact breaking point r ≥ n/2"), OA P3^d-local decay
  (D22-2, D23-2), 3-line DNN impossibility (D21-1), decoupled translation-invariant block-cover floor
  (U22-1: β_r ≥ ϑ^r, β_1 ≥ (7+ϑ)/3 = 3.4392), K2 ±3 leak (D22-3: cos²(3π/7) per K2 axis), PAIR_LP (S26-C6-4),
  STABILITY.md (F14), Viennot/Shearer, single-basis UT_k, untruncated Las_2+CLQ3/4 on C7^3 ([33.90,34.20]).
  LB-1 fixed abstract port monoids (≤134,825 LP), pure single lattices (α_lat(C7^3)=31<33), convex-window
  Meyer sets, Gaussian fields, restricted automata, rank ≤3 binary linear-projection encoders (<3.2336).
- §2.2 "Class B/C reopened" list (things said to have been killed prematurely or by arbitrary cutoffs):
  (1) physical 5D coordinate rectangle expansion (Astra6.2 moved LB 3.2588400662→3.2588407507589744);
  (2) **five "unmined" dual engines in `stage26_theta_c7/dual/`**: disjoint-box amortised gluing
  (D_avg > 4.972337 ⟹ Θ<ϑ; ≥5 ⟹ ≤√11), directed routing energy (53/16 = 3.3125 < ϑ "already crossed on
  synchronized products"), commuting Hall matchings ((45/49)^t vs 100% on C5), 2-component collision-energy
  barrier 1/9 + 33→32 opposite-handedness loss, SEPARATOR_COUNTS (e^{0.0005 n} near-partners) — "sidelined
  across Stage 26 Cycles 6–18";
  (3) genuine d ≥ 8 non-face-sharing Keller/Mackey cube packings and non-convex windows never built;
  (4) Gen 24/25 Thm G78(c) equalised 4-triple kernel (η_eq = −0.094413 on C7 vs +0.309017 on C5) never lifted;
  (5) coupled multi-observer subcube-Kraft, coupled {0,1}-idempotent Galois doubling 1+2+4=0, inverse-U³;
  (6) Las_3^+, Las_2+SA_3/SA_4, COP(0.75), Viennot P4, non-PSD quantised potential truncated by caps.
  NOTE: item (2) is contradicted by later text in the same file (§3: Stage 36 "Thm T3-1: all synchronized product
  7-bag atlases ≤ 3.0 < 53/16", "permanently closed standalone Theory 3a"); the §2.2 list was not updated.
- §4 "unexplained anomalies": physical-vs-abstract port gap; routing-energy crossing 53/16; d ≥ 8 Keller blind
  spot; why Θ(C7bar) reaches 97.47% of ϑ nonlinearly but 90.66% linearly.
- §5 operating rules (no kill-first gates, no micro-caps, Class A/B/C labelling).


## B. PLAN.md (Rev 99, 597 lines, read in full) — running notes

PLAN.md is a reverse-chronological stack: Stage 41/40/39/38/37/36 "current decision" headers at the top
(lines 1–100), then the original Stage-26 swarm charter (§1–2), then one "roadmap table + audited verdict
matrix" pair per Stage-26 cycle (§3 onward). Its cycle verdict matrices are condensed copies of the dual /
frontier / primal cycle reports; the theorem names used below are the ones PLAN gives.

### B.1 Stage 36–41 headers (outside Stage-26 proper, but in this file)
- Stage 41: `Thm CS41-All-s-PR` + `CS41-Cross-All-s` [conditional on S34 T2.1/T2.2(1)]: all ⊠-sound partition-rank
  invariants and all "R1 crossing sums" at every order s ≥ 2 are ≥ H_f = 3.5 on C7. `CS41-G27-Inertia`:
  α(G27^n) ≤ (7^n+5^n)/2. Las_2^+ and Las_2^signed are supermultiplicative; full-block Las_2(C7^4) pos ∈
  [114.63044, 116.37658], hence "Opus Cor A41-4": L_∞^+(C7) ≥ 3.2721 > C23 — fixed-level Las_2 "formally
  retired" for Θ(C7) as a way to get below C23 (but limit still open in [3.2721, ϑ]; matches review brief).
  Las_2 signed on G27^4 ≥ 2855.2095 ⇒ L_∞^signed(G27) ≥ 7.30987 > 7 [conditional on A41-1 δ_b].
  C23 code is 680/710 = 95.77% captured by two rotated "Dual-Bohr" frames. Θ_lin(C7)<ϑ work: rank-1 shear
  `th_219`, 2-block floors c_ϑ' ≥ 0.978739, c_ϑ ≥ 0.997838; Edmonds 3-block basis-minimisation named as next.
  Stage-42 options: (1) all-n UB mechanisms inside the unsealed window (W32.3 non-complement-symmetric Φ,
  sub-partition-rank, deg = cn multivariate SOS); (2) Θ_lin(C7)<ϑ endgame; (3) aperiodic/growing-dimension primal
  above C23 (targets d=5: 368, d=6: 1198, d=7: 3904, d=8: 12721).
- Stage 40: `A39-1` erratum; ℓ_p / oblique idempotent seal (p=2 unique); single-letter pr(T) ≥ 4 across all 18
  maximal 4-tensor families of C7; empirical "Law M3-D1" (optimal codes amplify (±3,±3,±3) Fourier modes at d=3,
  suppress 4–9× below nulls at d=4..7); U-erasure barrier for symmetric GPI.
- Stage 39: `T1-OR-SEAL` / Consequence A39-1: every signed Las_2 point with Lovász-shaped (OR-supported) y_2 is
  capped at 3^n on C7 and 7^n on G27 → any Las_2 primal reaching ϑ must put mass on mixed edge/non-edge pairs.
  `Thm T4-BUT` block-upper-triangular Lovász convolution.
- Stage 38: universal submodularity wall (every modular/submodular valuation ≥ 3.5^n); signed Las_2(C7^2) =
  10.0127612 > Las_2^+ = 10.0085966; Q1 (lim Las_2(C7^n)^{1/n} =? ϑ) open "on the e^{−0.010231 n} low-weight
  blocks"; A38-3 random-MIS null.
- Stage 37: O_p spectral points extended to all p; ϑ_2(C7bar) = 7/3 exact; exact independence polynomial of C7^3
  (33/33 real-negative roots); 784/980 = 80% "−I breaking" on C7^2 codes vs 0% on C5^2.
- Stage 36: random-container LFIC' complete; box-dual floor L ≥ 3.288013; `Thm 36-T3.1 + Lemma A36-1`: 2-level
  keyed-flat codes achieve Θ(C7) while annihilating all nonzero modes ⇒ universal inverse theorems carry zero
  leverage (Inv(P,τ) ⇔ τ ≥ Θ). Theory 3a closed: "all synchronized product 7-bag atlases ≤ 3.0 < 53/16".

### B.2 Stage-26 charter (§1–2)
Litmus test sentence before every experiment; banned drift sinks (finite-power trophies, [13,8]_7 grinding,
fixed abstract Letter.sep monoids, premature Lean, linear-only UB isolation). Workers: theory-integrator,
dual-theorist, frontier-inventor (from cycle 8), primal-architect, cross-field-synth (auditor). All Gemini 4 Neon.
Two upper-bound programmes named throughout: **U-A** = non-conic Φ in Δ(G) passing W32.3; **U-B** = NL-1 (linear /
edge-tolerant "ordered" branch, aiming at Θ_lin(C7) < ϑ via F(M) contraction for M ∈ GL_d(F_7)) and NL-2
(binary/{0,1} phase-rigidity for unrestricted codes).

### B.3 Cycle verdict matrices as PLAN states them (cycles 1–12; detail in the cycle reports below)
- C1: S26-B1 (Fujishige principal partition + Brascamp–Lieb: max_C B(C) ≤ (7/9)^7 = 0.172182 at 2k=14;
  0.146019 < 0.148093 at 2k=18), S26-B2 (all-K sparse-rational contraction), S26-C1 (ψ̂_2 carrier asymmetry law:
  zero Fourier mass on {0,±2}^{2m}\{0} for optimal C5 crystals vs forced negative odd-n_3 carrier on C7:
  −1 + (0.384043·7^ε)^n). Kills: U-B2a relative Gowers U³ (refuted by S_8), U-B2b physical-space 3-conjugate Galois
  norm (E[Φ^{σ1}]→0 trivial voids + 1.4296^n σ_2 slack). `Thm S26-A1`: six non-conic U-A seals; "minimal break is
  r = 11 at k = 2: √11 = 3.316625 < 3.317667" (integer co-normal target). Four primal rigidity walls.
- C2: S26-C2-1 (KL–Shearer contraction F_shift ≤ exp(−0.01977765 m/Δ)), S26-C2-2 (6th-moment law M_6(H) ≥
  7^{−0.383701 n}; coloop-free C ≤ F_7^6 at ≤ 7^{−0.460589 n}), S26-C2-3 (σ²(I) ≥ 0.554958^n and cubic
  T^{(3)} ≤ −3/4 − (σ²−1/2)² + …; **0/19 odd-±3 zero-sum triples on C7 vs 1+1−2 ≡ 0 mod 5 on C5** = the exact
  C5-vs-C7 arithmetic separator at k=3), S26-C2-4, S26-C2-O3 (bootstrap obstruction sealing
  Kneser/polar/Frankl–Wilson/volume families for the k=2, r=11 co-normal target).
- "C3" in PLAN §3.8 is actually the *fused cycle 6* (Astra6.2 commit 2a748f6 merged; the dual/ directories
  cycle3_*, cycle4_*, cycle5_* are Astra6.2's work, imported). C6: S26-C6-1..4 (F(M_0+E) ≤ 7^{rank E} F(M_0);
  V−V=V PSD bound; pierces "Barrier O1-1" below 7-ary GV δ=0.235; PAIR_LP 3-word extension refuted (238/243 via ±2
  twin overload); EF[5,3]_7 is 100% pointwise a_*-quiet).
- C7: S26-C7-1..5 (all 8 simplex regimes <1; defect-tolerant Krawtchouk-square closing "IntermedSparseRat";
  d=4 bipartite LP 1.2207→1.0000). Seals: single-shell M_2, support-only 4-body PSD, single-observer R_q / H(X|Y),
  pure {0,±3}^n checkerboard. C0(k): closed-form 5/8-quiet C5 family to d=206 at 99.84% of 20/9.
- C8: S26-C8-1..5 (bipartite Sanov pinning; Bochner positivity min ŝ = +0.060514; b=2 RG contraction);
  frontier-inventor's first cycle: F1-A (mix1 parity Ward identity; 0/19 odd-n_3 triples and 0 n_3=3 zero-sum quads
  on C7 vs 6 and 8 on C5), **F1-B(b): explicit 2-atom 1-point joint law proves no 1-point marginal moment inequality
  can prove Θ<ϑ**, F1-CT (circ7m: Q_circ7m(a) = min(Θ(C7), 7m/(1+(4m−2)a)); m=5, a=17/32 ceiling 3.313609 < ϑ;
  zero-overload hypercube discrepancy equivalence max_y 2^{−n} Σ_σ χ_C(y+σ) ≤ (16/17)^n), F2-A..D (W32.3 seals:
  all vN projection reps, tropical rank, Sym²+PPT, Hausdorff–Young).
- C9: F9-PSD-Exact / F9-WN (all unweighted 2-point Parseval attacks sealed), F9-Qw / F9-NL-Mom
  (E[(Y_2−1)^{2k}] ≥ 7^{−0.383701 n} vs white-noise 7^{−0.130479 kn}; margin +0.26869 n at 2k=10), F9-B1 (width-4
  box discrepancy: Q_{B4}(τ) = min(Θ(C7), 7τ/4)), F9-Env, F9-TensorS, F9-Flat3, F9-Sp (Schatten-p I-fitting is
  entanglement-unsound: H_27 8.423 < 9); α(C5 ⊠ H27) = 13 exact MILP. Dual: S26-C9-1..9, 46/46 bosses.
- C10: F10-Galois-Act (t_opt = 0.526048, ρ_2 = 0.810298, k=3 block 0.789144), F10-Block-Duality (no k-block
  exact-D_act PSD kernel contracts M_2 faster than white noise 0.775769), Trap R325-G10 (at R = 3.25884075 the
  on-C crater alone forces G_10 ≥ 7^{+0.213530 n}; R_crit = 2.573744), F10-Cross, F10-SecFloor (0.789071^n),
  F10-Spec-Unique, **F10-SZ-Fix: Legendre-dual Strassen–Zuiddam witnesses 7C5⊔H27 (24.472 < 24.5), 15C5⊔2H27
  (−0.312% below both ϑ and H_f^R)**. Dual: C10-1 (single-kernel active-cone PSD ceiling +0.016841; EF[5,3]^m at
  +0.015934), C10-2DSeal, C10-3, C10-5; 61/61 bosses.
- C11: F1-B(b)++ 4-atom "Mirror-Crater law" kills all 1-point Y_2^off / tilts / KL(P_bulk‖Unif); mirror-atom lock
  on C ± 3e_j; **F11-Helmholtz: the three Galois-conjugate fields (U_1, μ_2^n Y_2, Y_3) obey exact 7-point axis wave
  equations and Galois integer Trace/Norm rigidity |Norm(Q_y)| ≥ 1 on C_n + {0,±1}^n**; F11-Krawtchouk-Halo
  (≥ 7^{0.690183 n} off-C points with |Y_2−1| ≥ 7^{−0.051432 n} ≫ σ_wn = 7^{−0.065239 n}); remaining gap 0.080310 n
  (−0.210789 n vs −0.130479 n). F11-Q4a/b seals. Dual: C11-1..5; rank-distance necessity F(I+UV^T) = 7^{−r} + …;
  71/71 bosses.
- C12: "naive Galois Norm/Trace" killed in historical audit (2.7105^n slack; U-B2b / Thm S42). F12-Posterior-Sharp,
  F12-Posterior-Product-Rigidity (assuming Θ=ϑ, along the DIRECTIONAL quiet sequence every fixed-k posterior
  marginal → i.i.d. q_{a_*}^{⊗k}; 70.6774% of H(q_{a_*}) = 0.74664826 nats/coord locked in Ω(n)-order
  correlations), F12-RKHS-Wall (pure-mix1 RKHS + Y_2 ≥ 0 capped at 7^{−0.210789 n}), F12-Coupled-Halo-Barrier,
  F12-Z3-MultiBall-Seal ({0,3}^n ⊔ {1,4,5}^n ⊔ {2,6}^n attains 3.123766^n), F12-Phase-Map. Dual: C12-1..5,
  88/88 bosses.
- C13: **S26-C13-1 ("Conj C6-A2 closed", "Lean-4-ready", not formalised): for every M ∈ GL_d(F_7),
  F_{q5}(M) ≤ exp(−1.77450662e−5 · min_{P,Σ} rk_{F_7}(M − PΣ))** (P permutation, Σ diagonal) with no expansion/degree
  hypotheses; with C11 forge11d (F(I+UV^T) = 7^{−r}+…) this is an iff characterisation. 104/104 bosses. Sole
  remaining linear gap for Θ_lin(C7)<ϑ: signed 3-block sum on the "11.76% Δ_2 interior island" ((0.29,0.32,0.39),
  gap +0.026565, ‖g_5‖_1 = 1.71256 > 1). Guard **G1-PT: C5 prefix trees obey F12-Posterior-Product-Rigidity
  verbatim at 75.1564% MI** (so that theorem does not separate C5 from C7). F13-TwoTemp-Gibbs (0.18690550 n
  conservation; Y_2-support ≥ 5.80665486^n = 7^{0.903950 n}; Y_2|_C ≡ 1 crater), F13-Stability-Exact-Hessian
  (closed forms in Q(c); converse threshold Σ_j I(X_j;Z) > 1.044612 I(X;Z)), **F13-Level2-Lift: unconstrained 3-word
  Level-2 Terwilliger PSD satisfies Θ_Terw,L2(C7) ≥ 35^{1/3} = 3.27106631 > C23 (423-orbit M = 35.00 witness on
  C7^3)**, **F13-Helly2-Collapse: 1D C7 is Helly-2 (0/133 empty) vs C5 Helly-3 (30/125); forbidding one quiet-triple
  orbit oid=196 {0,(1,0,2),(2,1,0)} drops the C7^3 SDP 34.370731 → 29.132994 (−15.24%)**, F13-Hall-Private2,
  F13-Pointed-Heat-Seal (asymptotic collapse of cycle3_pointed_flow ≤ log(ϑ/R) + log L_max / n → 0).
- C14: K14-1: **ϑ'(C7^8, d_H ≥ 4)^{1/8} = 3.31766721 = ϑ(C7) exactly** → fixed-k Helly-2 quiet-tuple SDPs sealed
  asymptotically (the C13 −15% collapse does not survive tensoring). "Z(M) additive anti-closure shock".
  S26-C14-1: Edmonds 3-block reduction H' = [I | M^T | N^T], |Z(M)| ≥ 3^{m_3'} − 1, and zero-slack Schrijver
  pushforward ϑ(C7bar)^{m_3'} ≤ ϑ'(G_M) ≤ ϑ(G_M) ≤ (ϑ(C7)²/7)^{d'} = 1.57241653^{d'}; any uniform (1−δ)^d
  contraction on ϑ'(G_M) across L_0(M)=1 would prove Θ_lin(C7)<ϑ. S26-C14-2 (all 2016 GL_2(F_7): 448/448 explicit
  1-mode C7 homomorphisms; every 2×2 block-diagonal M obeys m_3 ≤ d/2, R ≤ 3/5). 118/118. F14-ContCE-Seal
  (continuous Cohn–Elkies on (R/3.5Z)^n = ϑ^n exactly, all n), F14-ThreeTemp-Uncond (unconditional Y_2-supp ≥
  5.331869^n), F14-Keller-Slice, F14-Stability-Channel-Seal (all 1-letter channels; 7ϑ^{−β} = 2 at β = 1.044612),
  F14-W323-NonConic-Seals (Lee–Yang/complex fugacity, co-normal target homs, 2D ℓ_p/ℓ_q Bessel).
- C15: S26-C15-2 (exhaustive GL_3(F_7), 33,784,128 matrices → 9,732 orbits: max_{d=3} ϑ'(G_M) = 3.36538639 =
  1.498574³; "Block-size ≤ 3 seal": every linear code with M = ⊕M_i, d_i ≤ 3 has 7^R ≤ 3.255476 < ϑ),
  S26-C15-3 ("Blade 15-A2" 3-point additive-parallelogram pushforward ϑ'_cube), 130/130. F15-NL-Fiber-Schrijver
  (coordinate-split fiber Grams are Schrijver-primal-feasible for every nonlinear code), F15-Y2-Parity-Skew,
  F15-Y2-Even3-Forcing (dichotomy: Var(Y_2) ≤ μ_2² or forced positive "Even3" peaks).
- C16: S26-C16-1..3 (Z_u(M) = 3-AP midpoints; Roth-type 3-AP cubing pierces Stage 25's (7/9)^d 2nd-moment wall at
  k=3; first d=7 exact replay; 134/134). F16-Galois-Y2-3AP (exact identity q_3 + q_1 ≡ 1 in Q(cos 2π/7);
  Galois-doubling support collapse S_013 ∩ (−2)^{−1}S_013 = {0,±3} ↦ {1,6}; 3-AP cumulant of Y_2 → 0 on quiet codes),
  **F16-Crater-p6-PhaseTransition: exact c_3 = (1+2A_2³)/(1+2A_2)³ ≡ 1/7; p=6 is the unique even moment whose
  crater-vs-Gaussian crossover R_6^* = 7 c_2^{3/4} = 3.3052063811 lies strictly inside (C23, ϑ)**: any code at rate
  in (3.30520638, ϑ] must have variance ≥ 0.77967138^n > b_WN(A_2)^n = 0.77576934^n or be super-Gaussian
  (m_6/(15 m_2³) ≥ 1.01516573^n); "zero C5 analogue".
- C17: K17-1 "nuclear kill": tensor-power blow-up m_2(C_0^{⊠k}) = r_2^k − 1 kills all non-tensor-stable Y_2 moment
  upper bounds (this retroactively kills the C16 p=6 route as an upper-bound mechanism). K17-2 circulant 3-tensor
  CVZ. S26-C17-1..2 (rational F_{q3} duality: Σq_3 = 7/3, F_{q3}(I_1) = 133/81, EF53: 9653/6561; GL_4 record
  ϑ' = 5.40465268; 141/141). F17-NL-Fiber-Fq3-HoleIntersection (tensor-multiplicative nonlinear lift of F_{q3}
  and Z(M)), F17-HypercubePacking-Galois3AP (unit cubic x³ − 3x² − 4x − 1 = 0 for the {0,1}-cube Galois 3-AP
  multipliers; A(C) = C + {0,1}^n disjoint hypercube packing), F17-YLov-Galois-Subcube-Beta-Seal (period-2 identity
  1 = t_1 + Σ t_1^{2j} seals all 1-point Subcube-Kraft / N_4 extensions of U-B2b), k=6 F10-Galois-Act crossover
  ρ_6 ≤ 0.77776180 < (ϑ/7)^{1/3} = 0.77967138.
- C18 ("anti-sprawl"): F18-UTk staircase barrier: on upper-triangular staircases UT_k single-basis Schrijver
  ϑ'(G_M)^{1/d} rises 1.4526, 1.4915 (d=3, exact 3.31766721), 1.5113 (d=4, exact 5.21675475), 1.5211, 1.5268 → F_0
  = 1.572417 while true m_3 ≤ d/2 ("phantom inflation") ⇒ single-basis Cayley ϑ/ϑ' attacks closed; endgame
  redirected to direct projected-cube m_3 subadditivity and multi-basis gauge selection. K18-A6 (only the first
  term of the block-triangular lifting lemma holds). No-go atlas K18-1, K18-2, K18-A1..A5, K18-B1-Final, K18-B2.

**PLAN.md omission:** the revision log stops at Rev 45 (cycle 18) and the file has NO roadmap/verdict entries for
cycles 19–23 (the "recovery" cycles, Rev 46–~87), although dual/ and frontier/ contain cycle19–23 reports and the
C23 record d=700 code comes from cycle 23. The top of the file then jumps to Stage 36–41 headers. The swarm
architecture paragraph (lines 104–110) still describes the Cycle-8 roles.

## C. dual/ — per-file notes

### C.1 dual/CYCLE1_REPORT.md (dual-theorist, cycle 1; verifier `verify_cycle1_dual.py`, mpmath.iv dps 50)
Setting for the "NL-1 / linear" branch (used through cycle 18): linear code U = H^⊥ ≤ F_7^n with double-basis parity
check H = [I_d | M^T | N^T], M ∈ GL_d(F_7), d/n = R_W^* = 0.38370130; A = {−1,0,1}^d; N_a(M) = #{(u,v) ∈ A²:
u + M^T v = a}; hole set Z(M) = {a : N_a = 0}; F(M) a Bhattacharyya-type contraction functional.
- **Thm S26-B1** (proved, iv(50) DP over all coloop-free principal partitions): |Z(M)|/7^d ≤ M_{2k}(M) and
  E_M[M_{2k}] ≤ C_{2k} β_{2k}^d with β_14 = (7/9)^7 = 0.17218238 < 0.21746257 (3rd-block injectivity floor) and
  β_18 = 0.14601904 < 0.14809253 (NL-1 edge-tolerant floor), β_20 ≤ 0.14462667. Averaged over M (generic M), not
  deterministic. Tools: Fujishige dual principal partition, Brascamp–Lieb Hölder on the base polytope.
- 3-line discrete vertex-isoperimetry on Z_7^d: |S − {−1,0,1}^d| ≥ 3^d |S|^{log_2(4/3)} for every nonempty S
  (Lovász extension + Minkowski; equality at k=1,2). Reusable lemma.
- 1D Z_7 (p→2) hypercontractivity cannot beat 7/9 (numerical scan, "clean negative seal").
- **Thm S26-B2** (proved): for K-sparse-rational M = S_1 S_2^{-1}, F(M) ≤ (1−δ_K)^{⌈r_mono(M)/(4K^5)⌉}, δ_K explicit,
  Δ_L² ≥ 0.61743823, R = 9.55679.
- **Thm S26-A1** six non-conic U-A seals on a 12-graph calibration suite (S_27 = srg(27,16,10,8), H_27 =
  srg(27,10,1,5), rk_R(I − A(H_27)) = 7 with Lorentzian signature (6,1); ϑ(C5⊠H27) = 20.1246, H_f = 17.5):
  (1) any sound ⊗-submultiplicative spectral sum Σ f(σ_i) on fitting matrices gives ≥ 3.874340 on C7;
  (2) indefinite signature mixing forces weight c ≥ 1; Hadamard splitting (Lovász∘Haemers) breaks C5⊠H27 to 15.65
  only by being unsound on S27⊠H27 (3×7 = 21 < 27); (3) non-normal spectral radius / asymmetric bilinear / stable
  rank unsound on small graphs; (4) non-edge pair-orbit Vrana–Zuiddam: diagonal IS of C7⊠C7bar puts 14/49 weight on
  edges; (5) k-party positive maps cannot cut the Lovász primal because X_*^{⊗k} is a separable product state;
  (6) integer co-normal targets: k=1 impossible, minimum is r = 11 on C7^{⊠2} (√11 = 3.316625 < ϑ = 3.317667).
  Also: non-edge 3-IS orbit histograms; Lovász X_* entry ratio x_2/x_3 = 2.246980 = A_2 vs 3-IS ratio 2.0.
- Kills: U-B2a relative Gowers-U³ (pinwheel switching S_8 drives U3 coherence 1.000 → 0.318 on optimal C5 codes);
  **U-B2b 3-conjugate physical-space Galois norm: exact min_norm = 1.000000 on C7^{2,4,5} (and 0 on J_4), but
  E[Φ_I] = 7^{−εn} → 0 gives trivial 1·1·1 voids and σ_2 = 2.246980 absorbs |Φ_I − 1| exponentially
  (L3_prod_root 1.85 → 2.46).** (This is the first appearance in Stage 26 of a product-over-Galois-conjugates
  functional; it was retired as an *upper-bound* mechanism, status "Minute-5 kill", numerical.)
- **Thm S26-C1** (proved; "2-line Galois proof"): for every optimal independent set I ⊂ C5^{⊠2m} (|I| = 5^m), Lovász
  tightness forces 1̂_I(ξ) = 0 on {0,±1}^{2m}\{0}; applying σ_2: ζ_5 ↦ ζ_5² to the algebraic integer 1̂_I(ξ) ∈ Z[ζ_5]
  gives 1̂_I = 0 on {0,±2}^{2m}\{0} too. On C7^n every independent set of size 7^{−εn}ϑ^n satisfies the exact
  Plancherel identity Σ_{ξ ∈ {0,±1,±3}^n\{0}} ψ̂_2^{⊗n}(ξ) P_I(ξ) = (Z_1/Z_2)^n ϑ^n/|I| − 1 = −1 + (0.384043·7^ε)^n
  (μ_2 = [1, A_2, 0,0,0,0, A_2]/Z_2 is the Galois-conjugate Lovász kernel, supported on edges).
- Stated next steps: deterministic high-moment M and unbounded-degree M for NL-1; couple S26-C1 with idempotence
  7^n 1̂_I = 1̂_I * 1̂_I; k=2 integer co-normal target r = 11.

### C.2 dual/CYCLE2_REPORT.md (dual-theorist, cycle 2; `verify_cycle2_dual.py`)
Erratum to cycle 1: R = 11.23489802 (not 9.55679). Notation: S_5 = {0,1,2,5,6}, ψ_5(t) = (1/5)Σ_{x∈S_5} cos(2πtx/7),
q_5 = (5/7)|ψ_5|², H(q_5) = 1.01673466 nats; F_shift(M;b) = Σ_x sqrt(q_5^{⊗d}(x) q_5^{⊗d}(Mx+b)).
- **S26-C2-1** (proved, iv(50)): exact identity KL(Z‖q_5^{⊗d}) + KL(MZ+b‖q_5^{⊗d}) = 2 ln(1/F_shift(M;b)) for the
  Bhattacharyya midpoint Z; Shearer–KL superadditivity ⇒ F_shift(M;b) ≤ exp(−0.01977765 m/Δ) (m = # non-monomial
  rows, Δ = max column degree), c_KL^* = 0.03955530 attained at (c_1,c_2,c_3) = (2,0,0). Rank-s stability
  F(M_0+E) ≤ 7^s max_b F_shift(M_0;b).
- **S26-C2-2** (proved): full-code 6th moment M_6(H) ≥ 7^{−0.38370130 n}(1−o(1)) for any edge-light linear code
  (η < 0.180874), versus all coloop-free C ≤ F_7^6 at ≤ 7^{−0.460589 n} — i.e. a rate-R_W^* edge-free linear code
  must be +0.076888 n "super-random" in M_6. X-ray of EF[10,6]_7 and EF[12,7]_7: 91–96% of M_6 is the Gaussian
  term 15 M_2³ (M_2 inflated ~10×).
- S26-C2-4: |K(t,c)| table; distance constant 11.6582 → 8.2126 / 7.7611.
- **Two remaining deterministic barriers named:** Barrier O1-1 (linear-weight K = cd gap in "Conj C6-A2"; needs a
  joint Ω(d)-dimensional finite-field Darmois–Skitovich/BSG stability theorem); Barrier O1-2 (deterministic inverse
  6th-moment extraction).
- **S26-C2-3** (proved, 6 lines): with Y = (7^n/|I|)(μ_2^{⊗n} * 1_I) ≥ 0, E Y = 1: σ²(I) ≥ A_1^n(1−o(1)) =
  0.554958^n; κ_3 ≥ σ⁴ − σ² ≥ −1/4; Y|_I ≡ δ_n = (0.384043·7^ε)^n (the "crater"); hence
  T^{(3)}_{A*} + T^{(3)}_Z ≤ −3/4 − (σ² − 1/2)² + O(δ_n). Every zero-sum triple in {0,±1,±3}^n has an even number
  of ±3's. Honest gap stated: needs a matching *upper* bound |T_Z^{(3)}| < 3/4 from small additive energy — not
  provided. Benchmarks table for C7^d codes d=2..6 (10, 33, 108, 343, 359, 1118).
- Seals: O2-A mixed (μ_2,μ_1) cubic (μ_1*1_I freezes; DC slack 14.305586^n); all-cuts O2-B Schmidt/Fourier entropy
  uncertainty (counterexample `Fiber_EF63_x_RandSlopeShiftI5_d8` on C5^8).
- S26-C2-O3: ϑ(C7^{⊠2}) = 11.00691570, H_f = 12.25, ⌈49/11⌉ = 5 > ϑ(C7bar)² = 4.45174664; any sound target S_11
  must itself have Θ(S_11) ≤ 11 < min(ϑ(S_11), H_f(S_11)) — "an open problem in Δ(G)"; hence budget ≤ 10%.
  (Status: this is a reduction/bootstrapping observation, not an impossibility proof. Abandoned, not refuted.)

### C.3 Astra6.2-authored notes in dual/ (plain-prose style; cycles "2–5" of the external Astra6.2 line, merged at 2a748f6)
These files are written in a different, careful style (explicit scope statements, "gives no improved capacity
bound"), each with a standalone verifier. They are the "unmined treatises" that Stage-26 cycles 12–13 later cite.

**CYCLE2_BLOCK_COMPRESSION.md** (verifier `verify_cycle2_block_compression.py`, weights `cycle2_block_fourier_weights.json`)
- Quotient inequality (proved): for H = [B | N] (d rows, b prefix, m suffix cols), S = B·A_b,
  Q_B = Cay(F_7^d, S\{0}), e = |ker H ∩ A_n| (incl. 0): **(7/ϑ)^m ≤ e · ϑ(Q_B)**. Proof via colouring Cay(F_7^m, D)
  and a homomorphism of C7^{⊠m}[U] into the complement of Q_B.
- Consequence (proved): every edge-free linear code obtained by adjoining arbitrary columns to a direct sum of the 2
  Stage-26 or 18 Stage-25 five-check blocks has rate ≤ 7^{(5+t)/(10+t)} ≈ 3.235239589301, t = 1/(1−R) ≈ 2.6061939061.
  Scope: restriction on the parity-check matrix only.
- Seven exact Fourier (positive-definite function) certificates of ϑ(Q_B) for the exceptional blocks: 4.23990907,
  5.30440515, 5.75222127, 5.11667718, 5.40659864, 6.61269152, 4.51323570 (rational arithmetic using isolating
  intervals for roots of 8z³+4z²−4z−1 = 0).
- Rank estimate: |ln F(M) − ln F(M_0)| ≤ rank(M−M_0) ln 7; proved direction −ln F(M) ≤ r(M) ln 7 with r(M) =
  min_P rank(M−P); the reverse inequality −ln F(M) ≥ c·r(M) "remains open" here (it is what cycle 13's S26-C13-1
  later claims with c = 1.77e−5). d=1, M=(2) forces c ≤ 0.08314.
- Limitation stated: bounded-width block extraction contributes exactly zero when block width < min distance of ker H.

**CYCLE2_FOUR_POINT_COFACES.md** (verifier `verify_four_point_cofaces.py`)
- Question: can the exact Stage-22 d=4 pair+triple moment witness (at the Lovász objective M = ϑ^4) be extended to
  cardinality-consistent 4-point moments? Reduction (proved): equivalent to a single fractional incidence problem,
  0 ≤ h_U ≤ c_U = min triple, Σ_w h_{T∪w} = (M−3) t_T. Necessary row test passes for all 3,130 inequivalent triples,
  min ratio in [2.72786793797, 2.72786793855]. **Joint feasibility remains open** (never solved).

**CYCLE2_MIXED_CUBIC.md** (verifiers `verify_cycle2_mixed_cubic.py`, `verify_record_square_skew.py`)
- C(I) = Σ X Y² (X = μ_1^{⊗n}*f, Y = μ_2^{⊗n}*f) cannot force anything: DC term exceeds the physical floor by
  > M²(50/49)^n; for any amplitude vanishing on supp μ̂_1, C = D identically.
- Exact identity: 1 + D_act = ϑ^n/M. Hence M^{1/n} → ϑ iff log(1+D_act) = o(n) — it does **not** make D_act small
  (thinning by e^{−√n} keeps rate, forces D_act ≥ e^{√n} − 1). Any proof using D_act → 0 needs an extraction theorem.
- **Exact homometric pair**: P = {(0,0,0),(3,0,6),(0,5,1)}, Q = {(0,0,0),(5,0,5),(3,1,3)} in F_7^3, I_± = P ± Q: two
  9-word independent codes with identical full pair-difference multisets but H_{I+}(s,t) − H_{I−}(s,t) =
  2st⁵+2s²t⁴+2s³t³ ≠ 0. So complete 2-point data on genuine codes do not determine the cubic; Δκ_3 =
  6a_2⁶/(7³p³z_2⁹), and T_Z^{(3)} differs by ≈ −1.15. Products I_± × B^k stay homometric with different cubics at
  rates → rate(B).
- κ_3 ≥ 0 is false in general: I = {0,3} ⊂ C7 has −0.111 < κ_3 < −0.110 (uses a_2³ − 2a_2² − a_2 + 1 = 0, E U³ = 7/4).
  For all 980 ten-word codes of C7² (3 orbits: 392, 196, 392) κ_3 ∈ {0.0575, 0.0800, 0.2046} > 0; C7 3-word:
  0.1327; the 33-word C7³ code: 0.1142.
- **Padding obstruction (proved)**: finite α values + supermultiplicativity alone cannot give bounded defect along
  record dimensions (explicit abstract sequence with b_n ≤ ϑ^n e^{−c√n} yet rate → ϑ).
- **Strict-record selection (proved, conditional on Θ = ϑ)**: "ϑ^n cannot be integral because it has a distinct
  positive conjugate (7/z_2)^n", so under Θ = ϑ infinitely many n are strict records r_n = α(C7^n)^{1/n} ↑ ϑ. For a
  maximiser I in a strict-record dimension: Pr_I[X_B ∈ K] ≤ r_n^{−b} for any clique K on b coordinates; no Cartesian
  factorisation across any coordinate split; single-coordinate marginals satisfy p_j + p_{j+1} ≤ 1/r_n,
  p_j ≥ 1 − 3/r_n, |p̂(s)| ≤ (7/r_n − 2)/|1+e^{2πis/7}|; and Σ_{k≠0} |p̂_B(k)|² Π cos²(πk_j/7) ≤ (7/(2r_n))^b − 1.
  Stated open step: control the dual sum with reciprocal inclusion probabilities, or a signed estimate.
  ← This is an explicit earlier use of the Galois conjugate of ϑ^n (non-integrality) to *select* a subsequence.
- Proposed follow-up never done: globally consistent nonnegative 3- and 4-point counts extending the W21.3 pair,
  coupled to local cubic moments; the homometric pair as unit tests.

**CYCLE3_ANCHORED_MOTIF.md** (verifier `verify_cycle3_anchored_motif.py`)
- Three-word motif T = {(0,0),(2,3),(3,0)}, centre x = (2,1): T ⊂ I ⟹ X(x) = a² z^{−n} (X = Lovász smoothing
  K*1_I), ratio to required flat value exactly a² = 0.3079785 (a = 1/(2cos π/7)). The Stage-22 d=4 triple witness
  puts mass 913/10^6 on this orbit (#3106) ⇒ exact local obstruction to extending *that* triple to degree-2 Boolean
  moment PSD (full degree-2 moment matrix needed; local 4-point probabilities alone do not force it).
- Rate inequality: if a fraction v of centres is forced by the motif, D = ϑ^n/M − 1 ≥ v(1−c)²/(1+2vc(1−c)), c = a².
  But v ≤ M C(n,2) 36/7^n — exponentially small at ϑ-rate. Not forced even on maximisers: 392/980 C7² maximum codes
  contain the motif, 588 do not; the 33-, 108-, 367-word codes avoid it.
- Hall matching lemma: for max independent I and any independent J the confusability bipartite graph has a
  matching saturating J. Projected lower bounds p_B(N_H[S]) ≥ α(H[S]) α_{n−b}/M. **The uniform marginal satisfies all
  two-sided single-marginal conditions** ⇒ any rate argument must couple marginals or use higher-point information.

**CYCLE3_COMMUTING_TRANSPORTS.md** (verifier `verify_commuting_transports.py`)
- Characterisation theorem (proved): a max code I ⊂ Z_q^n (q ≥ 5) admits pairwise-commuting admissible Hall matchings
  for all translations t iff I is a *rounded character code*: I indexed by a finite abelian group K with
  φ_j(x) = ⌊λ_j(x) + c_j⌋ mod q, λ_j: K → R/qZ homomorphisms, and the radius-1 boxes around λ(K) cover Z_q^n.
- Exhaustive: all 3 classes of the 980 maximum C7² codes: best circular order covers 45 of 49 translations; none
  admits complete commuting matchings. C5 line {(i,2i)}: 25/25; C7 {0,2,4}: 7/7. All three C7² classes are rounded
  subgroups with λ(k) = (7k/10, 21k/10) mod 7 (covering fails at exactly 4 translations).
- Product theorem (proved): R(I×J) = R(I)R(J) for the best covered fraction; so products of t max C7² codes have
  coverage exactly (45/49)^t.
- Kernel covering test: complete coverage needs 7^n ≤ 2^n Σ_{g∈K}(3/2)^{z(g)}; primitive labels need rate ≥ 7/2
  (excluded for n ≥ 3 since 3³ + (2ϑ)³ < 7³).
- Stated status: "A connection from this distinction to unrestricted asymptotic capacity remains a hypothesis."
  Needs (missing) a link from near-ϑ rate to approximate simultaneous matchings + a stability theorem.

**CYCLE3_SWITCHED_PENTAGON.md** (verifier `verify_cycle3_switched_pentagon.py`) — the control that kills the above as a
universal statement: C = {(i,2i,j,s_i j)} ⊂ F_5^4 with s_0 = 2, s_i = 3 otherwise is ϑ-optimal (25 = √5^4), has trivial
translation stabiliser, normalised additive energy 337/625, admits no rounded labelling, and *every* complete
matching system generates a nonsolvable group (A_5 ≤). Irreducible versions (no Cartesian split) exist. Stability
warning: exact transport coherence fails under 4 deletions + 4 insertions. Conclusion: only an existence-based
selection or quantitative approximate coherence theorem could survive; none supplied.

**CYCLE3_KEYED_SELECTION.md** (verifier `verify_cycle3_keyed_selection.py`) — "keyed flattening" (the origin of the later
Lemma A36-1 / "G1 keyed-flat" gate): any sequence of independent C7 codes can be replaced, at the same limiting rate,
by codes J = {(Φ(w)+uG, uH)} in which **all projections onto any b = o(n) coordinates are exactly uniform**, min
Hamming distance > b, normalised additive energy preserved exactly, and every nonzero Fourier mode of weight ≤ b
vanishes. A unit Fourier spike on a fully supported active frequency can also be planted. Consequences: any converse
based on mandatory short differences, low-order marginals, bounded-support anchors, or per-mode amplitude bounds is
falsified. Linear strength b = δn would cost positive rate (ball-packing in the dual of K). Finite check: 3,430
words in 14 dims from the 10-word C7² code.

**CYCLE3_RATE_SELECTION.md** — selection operations at fixed asymptotic rate: (i) exact uniform block composition
(type class + translated Cartesian product; gives Fourier identities Σ_j f̂(k + e_j a) = 0); (ii) Cartesian powers
force κ_3(U_t) = m_3^t − 3m_2^t + 2 ≥ (m_2^t−1)(m_2^t−2) ≥ 0 for large t. But T_{A*}^{(3)} + T_Z^{(3)} → −∞ along
powers when root rate > 7/z_2: "a sign conclusion … can coexist with arbitrarily large negative total coupling".
A strict-gap proof needs a signed estimate at exponential scale with all product factors accounted for.

**cycle3_affinity/RESULT.md** (verify.py; expected.json) — linear subproblem. If each of two disjoint output-coordinate
groups can read out one of two linear readouts from each of k disjoint input pairs (2×2 invertible P_i; k_1 with one
zero entry, k_2 with none), then F(M) ≤ 0.915^{k_1} 0.771^{k_2}. Edge-free high-degree family M = [[A,A],[B,−B]]
(triangular A,B with diagonal 2): F ≤ 0.771^k, 6^{k(k−1)} matrices, outside every fixed sparse-rational bound. Exact
falsifier of universal pair extraction: archived 5×5 benchmark B_0 has zero such readouts. Status: proved bound on
a subfamily; "neither a universal extraction nor a nonlinear capacity bound follows".

**cycle3_box_gluing/** (README, CATALYST_DIMENSION, CONTEXTUAL_AMBIGUITY, SLACK_HOLONOMY; scripts replay.py,
check_fiber_substitutions.py, check_contextual_ambiguity.py, check_slack_holonomy.py, catalyst_dimension.py)
- **Exact gluing identity (proved, any finite graph H, any m ≥ 1):**
  α(C7^{⊠m} ⊠ H) = max_Y Σ_x ν_m(J_x) = 2^{−m} max_Y (Σ_s |Y_s| − Σ_x d_m(J_x)), where Y_s are inclusion-maximal
  independent sets of H indexed by s ∈ Z_7^m, J_x = {s : x ∈ Y_s}, ν_m = max number of disjoint side-2 boxes in J,
  d_m = uncovered deficit. m=1: d_1(J) = number of odd runs on the 7-cycle. Full 7×7 grid has deficit 9 (10 squares).
- Rate target: with A_n = α(C7^n), D_n := 49 − 4A_{n+2}/A_n is the minimum normalised loss. Pointwise D_n ≥ 5 is
  FALSE (D_3 ≤ 149/33 < 5 because A_5 ≥ 367, A_3 = 33). **Amortised hypothesis (open, unrefuted):
  liminf (1/t)Σ_{j<t} D_{2j} ≥ 5 ⟹ Θ(C7)² ≤ 11; any liminf strictly above 49 − 4ϑ² ≈ 4.972337 ⟹ Θ < ϑ.**
  Lovász alone already gives liminf ≥ 4.745321 (chord bound with l = 10, u = 49/4). So the programme needs
  +0.227 of average loss beyond what ϑ gives. No mechanism for this supplied.
- Control: with H = complement of the prefix graph, loss is zero (diagonal code; complement-product theorem) ⇒
  any positive loss must distinguish an actual strong power of C7 from its prefix complement.
- Physical test: all 6 projections of the 108-code and all 10 of the 367-code replay exactly; uncovered volume 9–51
  and 22–43. Fiber-promotion test: x^5 ≥ 367 − N(T) + |T|x; 12,005 integer flow networks certify N(T) ≥ 3.260|T| ⇒
  these promotions cannot beat the current lower bound.
- Zero-loss sections: |2^m c_r − a| ≤ E; zero loss forces 2^m | α(H) and (m=1) a closed 7-walk in the graph on
  independent a/2-subsets.
- CATALYST_DIMENSION: min number of heptagon coordinates to embed a diameter-≤2 twin-free graph L as an induced
  subgraph = biclique cover number of the complement; complement of C_ℓ needs ⌈ℓ/2⌉: pentagon first fits in 3
  coords, complement-heptagon in 4.
- CONTEXTUAL_AMBIGUITY: F(Y) = Σ_{k=2}^{6} (−1)^k Σ_i |∩_{j<k} Y_{i+j}| − 4|∩_i Y_i|. Parity-trade construction: two
  physical atlases agreeing on all proper-subset intersection data (≤ 6 layers) whose lifted sizes differ by
  4⌊a_m/64⌋ ≥ (1/56 − o(1)) a_{m+1}. So no point estimate from ≤6-wise summaries; also pair-intersections + max
  odd-cycle count do not determine the loss (30 vs 26 on C7²).
- SLACK_HOLONOMY: for any seven bags with deficient-Hall bijections f_i, #odd cycles of the loop permutation
  P = f_6∘…∘f_0 ≤ 7a − 2F(Y) (a certificate of loss); 2-coordinate version Σ_r h_r ≤ 49a − 4F_2(Y). Sharp on the
  33-word cube (cycle type (1,1,1,7) → 4 = 70 − 66). Controls: equality when all bags equal; zero loss on the
  complement heptagon. "No such asymptotic lower estimate is known here."

**cycle3_deformation/** (README, CHIRAL_DENSITY, HIDDEN_DIMENSION, ROBUST_SECTIONS; check_slides.py, section_test.py,
plot_slide.py, slide_components.json, section_result.json, three_square_slide.gif)
- Continuous-motion theorem (proved): between integer configurations of M labelled centres on (R/7Z)^n with
  d_∞ ≥ 2, a feasible continuous path exists iff a finite sequence of *coordinated unit slides* (a subset of centres
  moves one unit along one axis) exists. A subset can slide +1 on axis k iff it is closed under successors in the
  axis-k directed contact graph; a labelled packing is rigid (translations only) iff every axis contact graph is
  strongly connected.
- **Exact C7² result: the 980 optimal 10-packings form exactly two continuous path components (490 each), exchanged
  by reflection ("handedness")**; local knight-score s_C(p) (neighbours at ±(1,2) minus ±(1,−2)) detects it; scores sum
  to ±10 or ±12. Opposite-handed packings share ≤ 6 positions; **one vacancy suffices (and is necessary) to change
  handedness**.
- Consequence: in a C7³ code, if two *adjacent* suffix-pair sections are both size 10 with opposite handedness, the
  code has ≤ 32 words ("33 → 32 opposite-handedness loss"). Checked against all 1,016 orbits of optimal 33-codes
  (5,154 adjacent saturated pairs all equal-handed); 25 of the 1,016 orbits do contain non-adjacent opposite sections.
  Sharp: explicit 32-word witness with scores −10/+10.
- Minimum slide sets: 33-code: 27, 33, 1 centres on the three axes; 367-code: 367, 367, 1, 1, 367 (i.e. the
  367-code has single-centre unit slides on two axes — never exploited afterwards as far as these files say).
- CHIRAL_DENSITY: a negligible-rate colour guard (K = n^4 colours encoded in {0,2,4}^g) makes the marked density of
  non-singleton 2-coordinate sections vanish on every original coordinate pair; outer-code concatenation gives
  rate-Θ codes surviving deletion of any b(N) = o(N) coordinates. ⇒ any rate argument needing positive density of
  full/opposite-phase sections on *every* near-rate sequence fails; only theorems about exact finite maximisers or
  that price unsaturated volume survive.
- HIDDEN_DIMENSION: every closed neighbourhood in C7^n contains 2^n mutually distinguishable words ⇒ doubling
  constant ≥ 2^n, so no fixed-dimensional metric model (dimension ≥ n needed; kissing numbers exclude R³ for n=4, R⁴
  for n=5); VC dimension of neighbourhoods ≥ n ⇒ no fixed-parameter bounded-complexity semialgebraic incidence rule;
  3-manifold realisations need Ricci lower bound K ≥ ([n log 2 − log 125]_+/10)².
- ROBUST_SECTIONS: s(x,y) = # coordinates at circular distance ≥ 2. Replacement sequences with min s > b(N) = o(N) at
  the same rate (also preserving normalised additive energy via (w, Bw, 2Bw)). Positive-fraction erasure resistance
  costs rate: if every section on b-blocks has size ≤ 1 then M ≤ Θ^{n−b}. Reciprocal-degree bound
  E_x[1/(1+d_B(x))] ≤ α_{n−b}/M. **Guard-stable multiplicative statistic Z_I(p) = M^{−1}Σ_{x,y∈I} p^{s(x,y)} with
  Z_I(p) ≥ (M/ϑ^n)(1 − p + pϑ)^n**; the reverse pointwise bound is false (10-word square: Z(1/2) = 97/20 >
  ((1+ϑ)/2)²).

**cycle3_energy/** (README, BUBBLE_GEOMETRY, CHIRAL_BARRIER, COATING, EXACT_BARRIER; check_energy.py, check_barrier.py,
check_coating.py, plot_bubbles.py)
- Motzkin–Straus form: min_μ E_n(μ) = 1/α(C7^n), E_n(μ) = Σ μ(x)μ(y) 1[x~y or x=y]; hence
  **Θ(C7) = lim (min_μ E_n(μ))^{−1/n}**. A uniform lower bound E_n(μ) ≥ r^{−n}, r < ϑ, would improve the upper bound.
  Overlap-*area* variant gives only 7/2.
- Ground states: minimisers are products of simplices (A_n confusability classes of mass 1/A_n); connectivity of
  the minimum set = connectivity of the graph of max codes differing in one word. For C7²: 2,156 edges, two
  490-vertex components = the two handedness classes.
- **Exact barrier theorem (proved; verifier check_barrier.py + independent referee in synth/cycle3_minimax): over all
  continuous paths in the 49-simplex joining opposite-handed ground states, min max E = 1/9** (rise 1/90 above 1/10),
  attained by the one-vacancy route; straight interpolation peaks at 3/25. Proof via negative-definite planes on
  every mixed face (all 240,100 opposite pairs checked). CHIRAL_BARRIER gives the weaker quantitative statement
  F(p) = 0 ⟹ E(p) > 1001/10000 via unbiased rounding. Scope stated: "concerns the two-dimensional physical square;
  an asymptotic capacity inequality requires a separate argument."
- Shared-film/surface results (COATING): fraction of cube surface shared ρ ≤ 2/3 in every dimension, with equality
  iff I is a product of independent triples (rate 3) — also for real centres; ρ averages under products. Forbidding
  every positive-area shared facet leaves capacity unchanged (single-check outer code); forbidding all contact
  gives exactly Θ(C7bar). Exit probability (1−ρ)/2 ∈ [1/6, 1/2] carries no rate information.
- BUBBLE_GEOMETRY: the 7 words 0, ±e_1, ±e_2, ±e_3 of C7³ are realised exactly by an octahedral sphere cluster;
  Euclidean distance separates confusable from distinguishable words in ≤ 3 coordinates but not 4.
- Open problem named: charge vacancies and matching defects across growing numbers of coordinates without
  double counting, or construct correlated distributions that evade the charge.

**cycle3_gluing_census/** (README, ROUTING_ENERGY; check.py, check_routing.py)
- Parity relaxation p(H) of the m=1 gluing identity on H = C7²: no odd family of ≤7 maximum square bags XORs to zero
  (phase argument over F_2[z]/(z^7−1)) ⇒ p(H) ≥ 2 ⇒ α(C7³) ≤ 34 from this order-free relaxation (true value 33).
- **All 7 bags cannot be maximum at the cube optimum**: in all 3,048 (orbit × axis) cases of the 1,016 optimal
  33-codes some adjacent union lies in no maximum square bag; restricting bags to maximum cardinality gives exactly 32.
- Odd-cycle bound is sharp (=4) on every raw optimal cube cut. But full bags alone have no positive odd-cycle
  guarantee: explicit 7 maximum bags with unique perfect matchings, loop = single 10-cycle, lift 24.
- **ROUTING_ENERGY**: Γ = max_K min_σ [1/2 + σ^T K σ/(2a)] over mixtures K of legal loop permutations; **D = 7a − 2F ≥ aΓ**
  (proved). Tensor behaviour: reversible K with least eigenvalue ≥ −β gives D_t/a^t ≥ (1−β)/2 on all synchronised
  products; reversibility fails on real 33-code atlases (orbit 0: no reversible routing in all 21 cases; orbit 88:
  antisymmetric certificate). Directed estimate via K = J/a + V: orbit 88 gives ‖V‖_2 < 79/100 ⇒ D_t/10^t ≥ 1/4.
  **A full-bag heptagon atlas (7 maximum square bags, no dummies, lift 28) has ‖V‖_2 < 5/8 ⇒ D_t/10^t ≥ 3/8 and
  F_t ≤ (53/16)·10^t on every synchronised product; 53/16 = 3.3125 < ϑ.** The file itself immediately qualifies this:
  "This particular atlas is suboptimal … its adjacent-intersection capacities alone also bound F_t/10^t by a quantity
  tending to zero. These product controls do not bound unrestricted heptagon capacity." Needed for a converse:
  normalised deficit exceeding 7 − 2ϑ = 0.3646655 on a suitably averaged log scale across dimensions; uniform loss
  of that size already fails from α_1 = 3 to α_2 = 10. "Establishing the required large-dimension recurrence, or
  proving a trade between weak mixing and a different physical loss, remains open."

**cycle3_incidence/RESULT.md** (verify_joint.py, triple_weights.json) — **answers CYCLE2_FOUR_POINT_COFACES:** there IS a
translation- and signed-permutation-invariant family of jointly consistent Boolean marginals on all ≤4-subsets of
C7^{⊠4}, zero on edges, with fixed-cardinality sums at the real objective M = ϑ^4, extending the Stage-22 pair/triple
witnesses (explicit integer trial allocation + exact simultaneous correction; ‖r‖_∞ < 1.964e−8, slack ≥ 2.930e−8,
correction < 2.024e−10). Products give ϑ^{4t} for all t. ⇒ **local 4-site Boolean consistency + cardinality (SA_4-type)
constraints permit the Lovász rate asymptotically.** Not covered: conditioned PSD, higher-degree-monomial
cardinality conditions, weighted fourth-site convolution (the d=4 pair already fails Stage-23 conditioned PSD).
Tier: exact rational/interval verifier.

**cycle3_pointed_flow/** (README, ENTROPY_AND_PRIVATE_PAIRS; check_heat.py, check_entropy.py)
- Basepoint heat monotone V_{p,T}(s) = P^{T−s}[(P^s f)²](p), nonincreasing in s, multiplicative on products.
  Averaged return R_C(t) = ⟨f, P^t f⟩/|C| with the Lovász kernel: R_C(1) = (ϑ/7)^n, R_C(∞) = |C|/7^n — monotonicity
  alone recovers Lovász. A converse would need R_C(T(n)) ≤ e^{−εn} R_C(1) for all codes: "the missing step".
  (Cycle 13's F13-Pointed-Heat-Seal later says this collapses asymptotically.)
- "In the heptagon, the irrationality of every positive power of ϑ(C7) rules out identical finite attainment, by its
  larger-modulus algebraic conjugate" (cross-ref primal/cycle3_fibonacci/README.md — other reader's partition).
- Occupied-cell entropy deficit D_C(t) = n log 7 − H(Y + Z_t), additive on products, monotone, guard-stable; but at
  one lazy step the 10-word square already has D/2 < 0.01339 < log((7/2)/ϑ) = 0.05350.
- Partition inequality: log|C| ≤ Σ_S log α_{|S|} + D_P(Y); false as an all-code small-correlation lemma (guards).
- Exact optimisers: every exact optimiser has ≥ nM unordered private-coordinate pairs (Caro–Wei on the puncture
  graph). But the feedback (tree-translation) concatenation gives capacity-approaching families with vanishing
  weighted private-partner density; on C5 even exact optimisers in all even dimensions have E J_{1/2} < 10.

**cycle3_twistor/** (README, RIEMANNIAN_GRID, OBSERVERS, TWISTOR_MARGIN; check_incidence.py, observer_hits.py,
plot_geometry.py, heptagon_geometry.png)
- Exact projective-line incidence model of one heptagon (L_j through Vandermonde points v_j, v_{j+1} in CP³);
  words = tuples of lines. Obstructions (proved): 14 words of C7² admit no faithful assignment of distinct lines in
  any projective space over any field (odd-cycle 2-colouring of concurrent/coplanar clique types); 17-word version
  with repeats; 7 words 0, ±e_i of C7³ cannot be single lines in CP³ (Plücker form nondegenerate); isotropic-vector
  representations need dimension ≥ 2n+2. Tensor flats W_x = ⊗U_{x_i} intersect exactly for confusable words but give
  no bound. Any scalar bracket/fitting matrix route collapses to Haemers = 7/2.
- RIEMANNIAN_GRID: smooth periodic Riemannian metrics on (R/7Z)^n reproduce d_∞ on grid words to factor 1+ε; for each
  fixed n a metric whose max unit-ball packing (real centres) equals α(C7^n). Intrinsic product metrics stop at n=3.
  Volume ceiling: any equal-volume-region model gives ≥ (7/2)^n. **Sharpness + uniqueness theorem (proved): among all
  real unit Gram representations of C7^n with zero inner product on distinguishable pairs, the average inner product
  over pairs moving by one in every coordinate is ≤ a^n (a = 1/(2cos π/7)), with equality iff the Gram matrix is exactly
  the tensor power (I + aA(C7))^{⊗n}; equality forces every character with nonzero frequency in {0,±3}^n into the
  kernel.** (A rigidity statement for the product Lovász *representation*; relevant to hypothesis (H×).)
- TWISTOR_MARGIN: real-slice twistor fibres are pairwise disjoint (cannot encode even P_3); menu-of-geometries
  counting bound: a certificate promising every translate of an optimiser mean region mass ≥ r^{−n} needs
  K e^b ≥ (7/(2r))^n geometries — at r = ϑ, ≥ 1.054958132^n.
- OBSERVERS: 3 closed-neighbourhood probes identify the 7 words 0, ±e_i (⌈log_2(2n+1)⌉ in general); explicitly noted
  to be a different operational task from zero-error coding.

**cycle4_theta_face/** (README, ROBUST_CODES, SEPARATOR_COUNTS, STABILITY; check_face.py) — SOURCE OF THE "EXCESS OPTIMAL
FACE" RESULT quoted in the review brief.
- **Theorem (proved on paper; small finite-field replay check_face.py):** let P_n = set of diagonals of optimal X in the
  trace-one primal ϑ-SDP of C7^n (max ⟨J,X⟩, X ⪰ 0, tr X = 1, X_xy = 0 on edges; optimum T^n). With S = {3,−3}: every
  p ∈ P_n has p̂(t) = 0 for t ≠ 0 unless (1) t has ≥ 2 nonzero coordinates and (2) some coordinate of t lies in S; and
  conversely every such frequency is attainable (both sine and cosine perturbations). Hence
  **affine dim P_n = 7^n − 5^n − 2n** (n=1,2,3: 0, 20, 212). One letter has a rigid (uniform) optimal marginal; pairs
  can carry correlations at zero SDP cost. Ingredients worth reusing: slack T^nK − J has Fourier kernel
  Z_n = {0} ∪ {k : some k_i ∈ S}; identity X·1 = T^n diag X at every optimum; each one-letter marginal of an optimal
  diagonal is itself optimal (Gram contraction with F^{⊗(n−1)}); explicit translation-invariant optimal matrix from
  a random-order law ρ on frequencies; full-row-rank evaluation matrix on I_t = Z_n ∩ (Z_n + t).
  NB: this is the face of optimal *primal* diagonals, not of dual certificates; and the statement in the brief
  ("its rational part needs one coordinate in each distance class") is NOT in this file — it must come from Step 19.
- STABILITY.md (proved; coarse rational inequalities): for any independent C ⊂ C7^n, X uniform on C, any finite side
  information Z: **log|C| − I(X;Z) ≤ n log T − (1/500) Σ_j E_Z max_{k∈{1,2,3}} |p̂_{j,Z}(k)|²** — a quantitative one-letter
  bias cost. For k = 3 (the kernel frequency of F) uses a perturbed Gram F_t = (F + tB + 8t²I)/(1+8t²).
  Corollary: codes whose letter probabilities are multiples of 1/q satisfy |C|^{1/n} ≤ T exp(−r(7−r)/(3000q²)),
  r = q mod 7 — a strict cap for every bounded-input-rank binary table encoder (q = 2^R), though sup_R B_R = Θ.
  (Cycle 13 sharpens constants 143–445×; cycle 14 "seals" the memoryless/1-letter version as unable to bound Θ.)
- ROBUST_CODES.md: for every 1 < R < Θ(C7) there are codes of rate > R with uniform projections on every ⌊δn⌋
  coordinates AND ≥ βn physically distinguishing coordinates per pair. Then for any observation Z:
  Σ_j E b_j(Z)² ≤ (2n/t) I(X;Z) — an o(n)-nat observer sees vanishing bias. (Linear strength needs a fixed rate margin.)
- SEPARATOR_COUNTS.md: |D| V_t ≤ α_n for sets with all s > 2t (insert x + E_t, E_t ⊂ {0,2,4}^n of weight ≤ t);
  pointwise for an exact maximiser every observer x has ≥ V_t codewords with s(x,c) ≤ t. Numerical consequence
  (integer-verified): any code with |C| ≥ 3.25884^n has all but exp(−0.0008n+o(n)) of its words with ≥ exp(0.0005n)
  partners at s ≤ n/200. "Determining whether these partners force an unavoidable joint loss when sections are
  glued is open."

**cycle4_upper/** (README, COLLECTIVE; check.py, pair_certificates.json, exception_free_certificates.json)
- Fixed-frame conditioned handle bound U(R) = |R| + min{tr Q : Q ⪰ 0, v_x^*Qv_x ≥ 1 on residual S} ≤ T^n. A nonneg
  completion p ≥ 0, G_n p = 1, p|_R = 1 proves U(R) = T^n (no saving).
- **Exact classification (proved; certificates over Q(a), a³ = 2a² + a − 1):** conditioning on two words improves the
  Lovász bound iff their nonzero distance pattern is (2), (3) or (1,3); each saves ≥ 3/100 in every dimension; every
  other pair (via five positive certificates (1,2),(2,2),(2,3),(3,3),(1,1,3)) and every single marked word saves
  exactly zero. Finite corollary: in dimension 14 any code containing an exceptional pair has ≤ 19,573,093 words
  (integer Lovász bound 19,573,094; 19573094 < T^14 < 19573094.03).
- But the graph D_n forbidding all three exceptions has **ϑ'(D_n) = ϑ(D_n) = T^n for every n ≥ 4** (explicit spectral
  certificates n = 4..7, products) ⇒ the 2-point SDP (even with nonnegativity) cannot finish; and keyed guard
  codes avoid all exceptional pairs at capacity rate. Open finite question: must an exact maximiser at n = 14
  contain an exceptional pair?
- COLLECTIVE.md: observer reading s_R(y) = Σ_{r∈R} G_n(y,r); any s_R(y) > 1 kills the completion and gives
  U(R) ≤ T^n − Σ_{y∈D}(s_R(y)−1)_+². Max reading at one observer is (2a)^n; (2a)² < T. Counterexamples: binary
  Hamming [63,57] mapped to ±1 gives s_R(0) = 2^57 a^63 > 6 though every pair is individually completable; high-rate
  families with linear separation and overflow; but also exponentially many jointly completable roots exist.
  "Their savings in a restricted handle bound do not establish an unrestricted capacity improvement."

**cycle5_collective/** (README, POSTERIOR, VISIBLE_PARTNERS; check.py)
- **Quiet-code capacity theorem (proved; exact):** reading K_a(y,x) = a^{h(x,y)}·1[x observed at y], load
  L_C(y) = Σ_{x∈C} K_a(y,x); C is *quiet* if L_C ≤ 1 everywhere. Then for every 0 < a < 1
  **Q(a) = min(Θ(C7), 7/(1+2a))**. At a_* = 1/(2cos π/7) quiet codes retain full Θ(C7). Q(3/5) = 35/11 exactly.
  Q(1) = Θ(C7bar). For a ≤ 1/2 quietness is automatic (Kraft on sign-cube faces: Σ 2^{−h} ≤ 1).
  Construction: independent uniform shifts at prefix-tree nodes (max load ≤ Kt) → Hamming thinning → random
  retention; resulting codes have, at *every* observer, load after removing the largest term ≤ 1/t, and (with a
  Gilbert outer code) linear physical separation with exponentially small secondary readings.
- **Reformulation of the main problem (proved): Θ(C7) = ϑ(C7) iff every weight a_* < a < 1 has zero exponential
  integrality gap (integer quiet packings attain the fractional rate 7/(1+2a)).** Rational discriminator inside the
  open corridor: at a = 9/16 the fractional rate is 56/17 ≈ 3.29411765; either quiet packings attain it (⟹ Θ ≥ 56/17)
  or Θ = Q(9/16) < 56/17. Finite conditions are integer: Σ 9^h 16^{n−h} ≤ 16^n. Quiet optimum in C7² is 8 (vs 10).
- POSTERIOR.md: for two posterior draws at the same observer, E[s(X,X')|Y=y]/n ≥ 2[h_2^{−1}(H(π_y)/n)]². For every code
  with M ≥ (16/5)^n typical observers have extensive posterior entropy. Exact identity (oriented cubes):
  log M = n log 7 − n h_2(p) − D(P_Y‖U) − I(Y;Z), p = 2a/(1+2a). Along a quiet sequence attaining 7/v:
  I(Y;Z)/n → p log(2a) (≈ 0.0548586 nats at a_*, conditional on Θ = ϑ; unconditional at a = 3/5), pair-distance
  lower bound → ≈ 0.0173545. Exact sign-error profile lim I(Y;Z_δ)/n = p[log(2a) − h_2(δ)]_+ is attained by an actual
  quiet sequence ⇒ no improvement from a universally stronger bound on this scalar entropy curve.
- VISIBLE_PARTNERS.md: partner graph for a prescribed b-set S (distances ≤ 2 inside S, ≤ 1 outside) has independence
  number ≤ B^b T^{n−b}, B = 7/T = ϑ(C7bar-type radius-2 heptagon); Caro–Wei ⇒ E 1/(1+d_S(X)) ≤ B^bT^{n−b}/|C|. At rate
  16/5 nearly every word has exponentially many visible partners on every prescribed tenth of coordinates, yet the
  quiet codes have exponentially small collective nonleading signal. **Iterating positive overflow corrections cannot
  change the exponent**: total saving ≤ |R|; on a quiet code no positive saving at all. "The unresolved rate
  discriminator is information beyond one-point nonnegative loads."

**cycle5_observers/** (BOUNDARY, CUBE_WEIGHT_INTERVAL, DIRECTIONAL, FACES, LOCAL_LIFTS, PAIR_LP, PREFIX_SUPPORT,
RATIONAL_TEST, TOLERANCE, TRIPLE_MASKS; check_faces.py, check_pair_lp.py, check_rational.py, check_tolerance.py,
check_triples.py)
- BOUNDARY: weight a_n = e^{−c_n/n} → 1: limit rate Θ(H) (H ≅ C7bar, ≤ 1+sec(π/7)) if c_n ≤ log 2 + o(1); 7/3 if
  c_n → ∞; at c = 200 already ≥ 17/8 > Θ(H). Full function at fixed c > log 2 open.
- CUBE_WEIGHT_INTERVAL: quiet 3-coordinate codes are the same family for every a ∈ (l, u], l²+4l³ = 1 (0.556693095),
  2u²+2u³ = 1 (0.565197717), containing 9/16. In any dimension the feasible family changes only at algebraic
  irrational weights (rational root theorem).
- **DIRECTIONAL (proved):** for any compact menu K of one-letter templates (k(−1),1,k(+1)), k(±1) ≤ A < 1, row-sum max ρ,
  the rate of codes passing every observer × every per-coordinate template choice (chosen after seeing the code) is
  **min(Θ(C7), 7/ρ)**. Extends to any family of N_n adaptive tests with log log(3+N_n) = o(n), including finite-state
  observers with o(n) bits of memory. Adaptive direction rules that react to the contributing letter change the test
  (two words (−1,−1),(+1,+1): A(A+B) = 135/128 > 1 with A = 15/16, B = 3/16; subcode cap (256/135)^m) but lie outside
  the theorem's quantifiers — "an unrestricted converse using such a test would need an additional theorem".
- FACES: visible words at one observer ↔ disjoint faces of the sign cube {±1}^n (h fixed signs, size 2^{n−h}); pairwise
  separator count = number of opposing fixed signs. Max reading with ≥2 separators per pair: max(1, (2a)^n/2); first
  overload at the Lovász weight in **n = 7** (6+1 parity block, 64 words, 64a^7 > 1; 2c^6 > 1 > 2c^7 for c = cos π/7).
  General distance-d formulas (perfect codes attain). m words pairwise separated in exactly one coordinate need
  n ≥ m−1 (Graham–Pollak) with max reading (2^{d+1}−m)a^d + (2m−2^{d+1})a^{d+1}. Relation to binary box codes
  (Langberg–Schwartz–Tamo).
- **LOCAL_LIFTS (proved):** at a = 9/16 the relaxation with every observer-load row multiplied by up to k_n Boolean
  literals (log(2+k_n) = o(n)), plus first-order moment PSD, plus all valid quiet inequalities on ≤ r_n variables,
  has rate exactly 56/17 — subexponential local lifts cannot detect an integrality gap. Witness: pair kernel P_t by
  first-nonzero-block recurrence from the archived 4-coordinate Schrijver certificate; moments on ≥3 indices are 0.
  **It fails at the next PSD level:** E[(X_i − Σ_{j≠i} X_iX_j)²] = s(2−m) < 0 — "identifies the specific three-word
  information missing"; whether a different level-2 PSD witness reaches 56/17 "remains open".
- **PAIR_LP (proved):** the positive 2-word correlation relaxation U_n(a) (p(0)=1, p ≥ 0, p̂ ≥ 0, p = 0 on nonzero ternary
  displacements, K_n*p ≤ 1 at every displacement) satisfies 1 + e_a[min(T,B)^n − 1] ≤ U_n(a) ≤ min(T,B)^n; at a = 9/16
  explicit one-letter array p(±2) = 27/34, p(±3) = 6/17 gives the factor **238/243** in every dimension. The construction
  also passes all causal directional template rules. Extra genuine two-observer slack inequality
  7^n/m − 2ρ^n + (K*K*p_C)(d) ≥ 0 cuts the array at n = 1 but still allows the fractional rate after dilution.
  ⇒ "a strict exponential upper bound will need additional information about which arrays are realised by codewords".
  (Cycle 6's S26-C6-4 later claims to refute 3-word quiet extensions of this "238/243" array.)
- PREFIX_SUPPORT: a global Motzkin–Straus pair inequality kills the lift in its original block order
  (ω(H_t) = ω(H)^t ≤ 115^t < M^t), but after averaging over coordinate permutations every reordered cut passes and the
  clique rate of the averaged support is exactly Θ(C7). Open: realisability of the averaged numerical moments.
- **RATIONAL_TEST: q_3(9/16) = 26 exactly** (26-word witness; 27 excluded by two exhaustive slice searches + a
  standalone verifier in synth/cycle5_review). 26^{1/3} < √10. A quiet cube code with a translation period has ≤ 21
  words. All 1,016 orbits of 33-codes overload at this weight (78–118 overloaded observers each).
  Scripts: check_rational.py, check_nine_anchor.py, check_quiet27_no_nine.py, check_four_slices.py,
  check_periodic.py, extend_cube_slices.cpp.
- TOLERANCE: with only toleranced load rows L_C ≤ 1 + ε_n (no separate zero-error test): rate is B = 7/(1+2a) whenever
  log(1/ε_n) = o(n) (even if B > Θ), and min(Θ, B) once ε_n ≤ a^{n−o(n)}. At a = 1/2, ε_n = (99/100)^n admits sets of
  rate ≥ 10/3 > ϑ. For rational a = u/v, tolerance < v^{−n} is exact. (These "TOL_Rand" sets become the standard
  ghost/null in cycles 13–18.)
- TRIPLE_MASKS: in a common sign chart, D_xy ∩ D_yz ∩ D_zx = ∅ and D_xy ⊕ D_yz ⊕ D_zx = {i : all three offsets
  occur}. Conditional triple constraint T ≤ min(m−2, 2A_{n−2})·P with total (m−2)P; sharp, "no demonstrated
  exponential consequence". Graham–Pollak aggregate B_1 ≤ n(B_{≥2} + 3^n) is passed by the 238/243 array in every
  dimension. Open: a single triple law with all anchor marginals + mixed-corner bounds + PSD.

(End of Astra6.2-authored material. dual/cycle3_*, cycle4_*, cycle5_* have no "report" with theorem numbers; their
results are cited in later cycles by file name: PAIR_LP, LOCAL_LIFTS, STABILITY, ROBUST_CODES, SEPARATOR_COUNTS,
FACES, DIRECTIONAL, POSTERIOR, VISIBLE_PARTNERS, TOLERANCE, SLACK_HOLONOMY, Q(a).)

### C.4 dual/cycle6_fused/CYCLE6_REPORT.md (dual-theorist; `certify_cycle6_theorems.py`, `verify_cycle6_dual.py`)
(First cycle after merging Astra6.2. From here the reports are again in the "swarm" style: dense, superlatives,
"iv(50)-certified". PLAN §3.9 summarises accurately; additions/caveats below.)
- S26-C6-1: ŝ(u) = [2.02632806, 0.99560588, 0.42359822, 0.52567180] > 0 ⇒ by Poisson summation on C_M = {(z,Mz)}
  F_shift(M;b) ≤ F(M); so F(M_0+E) ≤ 7^{rank E}F(M_0). Chernoff–Shearer table c_Chern(Δ), limit 0.07434625.
- S26-C6-2 (V−V=V): for edge-free linear C with dual V: |V ∩ {±1}^n| = |V ∩ {±2}^n| = |V ∩ {±3}^n| ≤ (2u_1)^n ϑ^n/|C|
  = 1.10991626^n ϑ^n/|C|. Seal: F_7^×-invariant complete-weight MacWilliams–Delsarte LP for n = 3..14 converges to
  ϑ(C7) (n=14: 3.317362) — the linear-code Delsarte LP does not separate Θ_lin from ϑ; folding the PSD shell caps
  changes it by 0.000000.
- S26-C6-3: view F(M) as the complete weight enumerator of the [2d,d]_7 code C_M; three elementary bounds
  (composition Plotkin–Johnson, multinomial t-wise Markov, Krawtchouk-square) + interval box cover over the
  3-simplex ⇒ F(M)^{1/d} ≤ γ(δ) < 1 whenever min distances of C_M and its dual are ≥ δN, δ ≥ 0.235
  (γ(0.235) ≤ 0.994220; primal-only δ = 0.350: 0.888278). Remaining: 0 < δ < 0.235.
- S26-C6-4: (a) twin exclusion: max_o (K_a(o,0)+K_a(o,d)) = a^{c_2}(1+a^{c_1})1[c_3=0]; so any a-quiet code (a > 1/2) has
  p_C = 0 on the 2n pure ±2 twins, while the PAIR_LP one-letter array puts 7/9 there ⇒ that array has no 3-word quiet
  extension (LP infeasible n = 1, 2). **Caveat (reader's note): Astra's LOCAL_LIFTS witness already vanishes on the pure
  distance-two difference (it uses the 4-coordinate Schrijver certificate), so S26-C6-4(a) does not touch it; the
  56/17 relaxation question was left where LOCAL_LIFTS left it (fails only at level-2 PSD).**
  (b) pointwise two-kernel sandwich 0 ≤ 1_C ≤ L_a ≤ min(1, L_{A_2}), zero-set lock {L_a = 0} = {Y_2 = 0};
  EF[5,3]_7 (H_5 = [[1,0,1,1,3],[0,1,2,4,1]], 343 words, rate 3.214096) is pointwise a_*-quiet (0/49 overloaded
  cosets), 2/49 at 9/16. (c) seals: finite-n free 3-word quiet LP fails Gate G1 on (C5, 5/8) (1.2247 < 20/9 although
  Q_{C5}(5/8) = 20/9 is attained asymptotically); SEPARATOR_COUNTS pigeonhole has a 76.82× entropy deficit and holds
  on C5 too.
- Stated remaining: needs "an exponentially tight upper bound |T_Z^{(3)}(C)| < 3/4" — never obtained.

### C.5 dual/cycle7_endgame/CYCLE7_REPORT.md (Dec 10 2026; `certify_cycle7_theorems.py`, `verify_cycle7_dual.py`)
Linear branch (Option 1): S26-C7-1 dual-Poisson form F(C_M) = Σ_{u∈C_M^⊥} s_dual^{⊗2d}(u), s_dual = [0.76588001,
0.37630365, 0.16010507, 0.19868526] (Σ = √5 exactly); 3-factor hierarchical Krawtchouk basis; 8 interval-certified
regimes (table in report; δ ≥ 0.224 symmetric, primal-only δ ≥ 0.300). Pure t-wise moments stall at δ ≈ 0.2225.
S26-C7-2/3: shortening 2.0263280507^s, puncturing √5^s, column/row-localised perturbation 2.3975836830^s (dense
rank-s still saturates 7^s), block-triangular submultiplicativity F(Tri(M_i)+E) ≤ 7^{rank E}ΠF(M_i), exact
Fourier-bridge identity with block contractions ρ(I_1) = 4/5, ρ(B_2) = 0.847066, ρ(S_2) = 0.874126, ρ(B_4) = 0.898429.
S26-C7-4: E_{C_M}[Q_r²] ≤ E_Unif[Q_r²](1 + Σ_{0<wt(u)≤2r} λ_f(ρ)^{wt u}), λ(0.224) ≤ 0.36658535.
S26-C7-5(A): d=4 bipartite (L,R) MacWilliams LP 1.220721 → 1.000000 (sharp at M = I_4). (B) Barrier O1-2 single-shell
seal: 1-word M_2(V) bounds cannot reach −0.127900 (max +0.004528 at GV) ⇒ must attack M_6(V) directly.
Nonlinear branch (Option 2) — three honest seals (S26-C7-5(C)):
 (i) support-only 4-body bipartite-PSD SDP has c_opt = 0 on both C5 and C7 (indefinite rank-2 momentum slice
     B_0[ξ,η] = ½K̂(ξ)K̂(η)(K̂(ξ)+K̂(η)));
 (ii) single-observer two-kernel ratios R_q(a,b) and H(X|Y) pinch: visible counts N(h_{u1}) = 1.363111^n,
     N(h_{A2}) = 1.342822^n are both below the P_3^{⊠n} Kraft ceiling 1.618790^n; C5 family C0_I5k_d206 already at
     98.02% of the ceiling; H(X|Y) pinch is an identity equivalent to D_KL(P_Y‖U) ≤ ln(1/α) on both C5 and C7;
 (iii) "checkerboard" sign law (−1)^{c_2+c_3} on pure {0,±3}^n modes is exact on 13/13 quiet codes but carries 0% of
     σ² on EF[5,3]_7 and decays 81.3% → 6.4% (d = 3..6) on disordered codes; 99.93% of T3_Z lives on ±1-mixed modes
     ("mix1"), where (3,−1,−1) breaks the sign lock.
Open targets stated: (1) asymptotic bipartite bound for matrices whose primal and dual codes both have dense
low-weight subcodes; (2) Barrier O1-2 via 3-block tilted Prékopa–Leindler / Edmonds 2-column swap on M_6(V);
(3) "multi-step global {0,1}-integrality (1̂_C * 1̂_C = 7^n 1̂_C) phase-rigidity obstruction across mix1" or a
non-conic Φ in the W32.3 window.

### C.6 dual/cycle8_breakthrough/CYCLE8_REPORT.md (`certify_cycle8_theorems.py`, `verify_cycle8_dual.py`)
Linear branch only ("Corner A1" = Conj C6-A2: F(M)^{1/d} < 1 uniformly unless M is near a signed permutation;
"Corner A2" = Barrier O1-2: signed 3-block/6th-moment sum).
- S26-C8-1 bipartite Sanov pinning (3 lines; uses only that M is a bijection L↔R): F(C_M)|_p ≤ (d+1)^6
  exp(−d D_KL(p‖q_5)), F_dual|_p ≤ (d+1)^6 exp(−d D_KL(p‖q_dual)); q_dual = (0.58657220, 0.28320887, 0.05126727,
  0.07895167), q_5 = (5/7, 0.18554169, 0.08885475, 0.01131784) (class masses). 11 interval-certified regimes
  (primal_only ≥ 0.165; dual_only ≥ 0.235).
- S26-C8-2 matroid Shearer–Sanov: any balanced [n,Rn]_7 code V has |V ∩ Type_n(p)| ≤ exp(Rn H_mult(p)).
- S26-C8-3A/B/C: G_B(0,v) > 0; E_{u,v}|G_B(u,v)|² = 7^{−k}; half-split Parseval kills rank-s bridges up to s < 0.5d.
- S26-C8-5a/b: block-factorised I_{bs} + U A V^T: b ≥ 3 by quotient-Hölder (ρ_3^* … 0.914578^d etc.), b = 2 by "RG"
  F(I_{2s}+UAV^T) ≤ F_{ν_2}(I_s + 2A), ν_2 = q_5*q_5, min ŝ_2 ≥ 0.09306177, c_KL(ν_2) ≥ 0.04895996.
- **S26-C8-4A (valid for every independent set, linear or not; verified to 1e-12..1e-14):** differentiating the
  edge-free identity 7^n/(|I|(1+2α)^n) = 1 + Σ_{ξ≠0} μ̂_α(ξ)P_I(ξ) at α = u_1 gives
  Σ_{ξ≠0, c_3(ξ)=0} (0.46950054 c_1(ξ) + 3.42542754 c_2(ξ)) φ_7(ξ) P_I(ξ) + (1+cos π/7) S_1(I) = n(1+2u_1)(1+D_act(I)),
  S_1 = mass on the c_3(ξ) = 1 shell. Near-Lovász codes must carry S_1 ≈ 1.10991626 n (1.841× random) on that shell.
- S26-C8-4B honest seal: all 1-word unsigned shell bounds on V fail at the shoulder p ≈ (0.66, 0.29, 0.01, 0.04);
  Barrier O1-2 "strictly requires multi-word signed phase cancellation in M_6(H)".
- Remaining after C8: a general non-block subspace-quotient structure theorem (A1); signed 6-tuples (A2).

### C.7 dual/cycle9_breakthrough/CYCLE9_REPORT.md
Linear branch. Kernel facts: q̂_5 = [1, 4/5, 3/5, 3/5, 3/5, 3/5, 4/5] (exact rationals); min s_dual ≥ 0.16010507.
- S26-C9-1 exact quotient–fibre KL chain rule ⇒ F(M) ≤ BC(ν_V, ν_W) for any projection V (no block hypothesis).
- **4-pair law** (a real defect caught pre-lock): F_{q5}(M) = F_{q5}(M^{-1}) = F_{qdual}(M^{-T}) = F_{qdual}(M^T) but
  F_{q5}(M) ≠ F_{q5}(M^T) in general (star-shear M_3: 0.82622628 vs 0.81470469). Only the views
  (M,q_dual), (M^{-1},q_dual), (M^T,q_5), (M^{-T},q_5) bound F_{q5}(M).
- S26-C9-3+ entropy-collision submatrix theorem: H_2(ν_W) > s' H_1(q) ⟹ F(M) < 1 exponentially; slopes 0.587647
  (q_dual), 0.438942 (q_5); sparsity ladder to b_eff ≥ 3. C9-7 rank-r shift decomposition F(E+UV^T) ≤ 7^r F(E);
  C9-8 cut factorisation F([[A,C],[B,D]]) ≤ 7^{rk B} F(A)F(D). 46/46 "bosses".
- **S26-C9-5** (α = A_2, where μ̂_{A_2}(±2) = 0): every surviving dual word v has 2v in the active cone; for all
  p > 2.798707: Σ_{v≠0} |μ̂_{A_2}(v)|^p ≤ (|μ̂_{A_2}(1)|^p/φ_7(2))^{d_min(V)} D_act. Corollary: "2-line proof that no
  linear code attains exactly ϑ(C7)^n" (D_act = 0 would force μ̂_{A_2}(v) = 0 for all v ≠ 0). At 2k = 10 rank-1 term
  beats −R_W whenever d_min(V) ≥ 0.281640 n.
- S26-C9-9 Schur-PSD ellipse cap: K(a,b) = φ_7(a−b) on {0,±1} is PD (det K_2 ≥ 0.07068760); interval certificates
  L_{2.52} < 0, L_{2.55} < 0, L_{2.80} < 0 globally. Remaining M_2^{(A_2)} gap +0.035106 at p = (0.48, 0.4525, 0,
  0.0675).
- Benchmark: irreducible edge-free AdvEF_MinM2_d4_n10 is sub-Gaussian at all orders
  (M_10/945M_2^5 = 0.4481).

### C.8 dual/cycle10_endgame/CYCLE10_REPORT.md
- S26-C10-1 "Galois K_7-PSD envelope": for g ∈ {1,2,3} K_7^{(g)}(a,b) = φ_7(g(a−b)) = μ_0 + 2μ_1 cos(2πg(a−b)/7)
  (μ_0 = ϑ/7 = 0.473952458199) dominates rank-one d_{g,θ}d_{g,θ}^T; gives type-count bound
  (1/n) ln|V ∩ Type(p)| ≤ min_{g,θ}[−2Σ p_a ln|d_{g,θ}(a)|] + ε ln 7. (Here "Galois" = using all three multiplier
  classes g of F_7^×, i.e. the three conjugate Lovász kernels.) Raw linear L_2^{(A_2)} bound +0.016841.
- S26-C10-2: that rank-one envelope is exactly asymptotically tight for the single-kernel active-cone PSD
  minimisation (group averaging + Sinkhorn/entropic OT) — "zero remaining slack inside single-kernel active-cone PSD".
- Calibration: EF[5,3]_7^{⊕n/5} attains +0.015934 — so the single-kernel linear ceiling is essentially achieved by an
  existing code; linear route via M_2 cannot close.
- S26-C10-NL: for any code, A_C(x) = |C ∩ (C−x)|/|C| ∈ [0,1] ⇒ A_C² ≤ A_C lifts the three kernel bounds to nonlinear
  quiet codes. "Trap R325-G10": R_crit = 1 + 2|μ̂_{A2}(1)|² + 2|μ̂_{A2}(3)|² = 2.57374449; at R = 3.25884 the on-C crater
  alone forces G_10 = M_10/(945 M_2^5) ≥ 7^{+0.213530 n}: finite-d sub-Gaussianity (0.24–0.29 at d=5) is a finite-size
  artefact (log_7(945)/5 = 0.704).
- S26-C10-2DSeal: on {−1,0,1}² the unique optimal edge-supported PSD kernel is (u_1, u_1²), W = (7/ϑ)² = 4.45174664
  (dual multipliers λ_03 = 2.21983253, λ_33 = 1.23191411). [A small exact instance of "the optimal dual of a product
  is the product of duals" — cf. hypothesis (H×).]
- S26-C10-3 (bounded-degree disjoint-column BC: ρ_wt2(q_dual) ≤ 0.976242, ρ_wt2(q_5) ≤ 0.980417), S26-C10-5 (greedy
  low-cut peeling; 2D torus grids ≤ 0.983747^d). 61/61. Remaining: φ-rank-expanders with sublinear degree.

### C.9 dual/cycle11_quorum/CYCLE11_REPORT.md
- Linear: S26-C11-1 (Fiedler–Markham nullity: rk((M^{-1})_{S^c,T}) = rk(M_{T^c,S}) ⇒ expansion is 4-view invariant;
  hub-dropping at zero cost), S26-C11-2 (exact MacWilliams dual of C9-6:
  F^{2/β} ≤ ((1+6p)/(1+p(C_β−1)))^d E_{V∼(q*q)^{⊗d}}[((1−p)/(1+6p))^{‖A^T V‖_0}]; γ/α ≤ 2.480313), S26-C11-3
  (I + UV^T of linear rank killed when ρ < 0.395463 δ_U), S26-C11-4 (10/10 → 71/71).
- **S26-C11-5 guards for the nonlinear track (important negative results):**
  (a) **{0,3}^{o(n)} × C product-factor trap**: C_1 = {0,3} has L_{w_t} ≡ 1 for all t, max Y_2 = 1.431468, Y_3|_{C_1} ≡ 1,
  Y_2(0) = 0.637063; padding any code with {0,3}^{√n} keeps rate and all "F9-Qw" quietness but drives
  r_3 → 0, W_3^{(3)} → 0, E[Y_2Y_3²]/E[Y_3²] → ∞, E[U_2Y_2²] → 0, and makes E[Y_2 Y_2^{(2)} Y_3] = (−0.353543)^{√n}
  oscillate in sign. ⇒ any universal contradiction must be an exponential-rate separation or forbid o(n)
  low-rate factors.
  (b) constructive P_5^{⊠n} single-ball seal: explicit product independent sets inside one radius-2 ball satisfy
  L_{w_t}(0) ≤ 1 for all t at rate 2.673012^n (> 5ϑ/7 = 2.369762) — single-ball packing arguments sealed.

### C.10 dual/cycle12_quorum/CYCLE12_DUAL_REPORT.md (2026-12-11)
- S26-C12-1 Spectral-Doeblin: θ_spec(q) = 1 − max_{u≠0}|q̂(u)|²: 0.536771385469 (q_dual), 9/25 (q_5); exact 3-way
  identity Σ_y p^{‖y‖_0}(1−θ)^{‖Ay‖_0} = E_J[W_{ker A_J}(p)] = (1+6p)^d E_J E_V[((1−p)/(1+6p))^{‖A_J^T V‖_0}];
  matrices with t = 4 disjoint row-bases closed via Edmonds matroid partition. Constants p = 2.46e−13,
  term_good^{1/d} ≤ 1 − 1.7e−15 — i.e. contraction rates are astronomically close to 1 (qualitative only).
- S26-C12-2: exact decompositions of q_dual*q_dual (31.19% Unif + 68.81% binary; 91.71% pure ternary); exact F_7
  Littlewood–Offord table (ternary crosses τ_MW = 0.730050 at m = 3: 20/27); counterexample B = 1(e_1+e_2)^T + I_k
  (Pr[‖BV‖_0 ≤ 4] = 279/729 at k=6) ⇒ "linear rank-distance from weight ≤ 2" is the right invariant.
- S26-C12-3: BlockSplit thresholds α_crit(q_5) = 0.436610, α_crit(q_dual) = 0.482825: global MacWilliams contraction
  needs φ-rank-expansion. S26-C12-4: 17/17 → 88/88.
- S26-C12-5 (nonlinear cross-lift, a seal): w_* = 0.814501515349 root of h_2(w)+w ln a_* = 0;
  P_z(A_2)^{1/n} = 3.12376577961 = 1.19966020406·μ_2, μ_2 = (1+2A_2)ϑ/7 = 2.60387547161. Explicit zero-edge
  constructions hit the full single-ball A_2-peak on all 2-ball shifts and the 3-ball cluster {0,1,2} (alphabets
  {0,3}^n, {1,5}^n, {2,6}^n) ⇒ multi-ball Z_3 packing blueprint 12-A2(a) sealed. Corridor constants table
  (p_* = 0.526047541801, H(π_{a*}) = 0.309769726219, M_obs = 1.36311118922, white-noise pair floor ½p_*² =
  0.138363008117).
- Stated remaining: an F_7 ternary Littlewood–Offord concentration theorem under rank-distance (linear); "global
  Ω(n)-order multi-observer posterior correlations carrying the remaining 0.746648 nats/coord" (nonlinear).

### C.11 dual/cycle13_quorum/CYCLE13_DUAL_REPORT.md (2026-12-11)
- **S26-C13-1 (paper proof in the report, constants interval-certified, 126+30 constructive tests; NOT Lean):**
  for every M ∈ GL_d(F_7): F_{q5}(M) ≤ exp(−c·min_{P∈S_d, Σ∈{±1}^d} rk(M − PΣ)), c = 1.77450662058e−5.
  Lemma 1: ρ_2(M) = max r with S, disjoint R_1, R_2, M_{R_1,S}, M_{R_2,S} invertible ⇒ F ≤ exp(−0.006787121962 ρ_2(M))
  (K_4(q_dual) = 1.61154564749 < C_0(q_dual) = 1.88964992603). Lemma 2 (inclusion-maximal Schur complement):
  ∃ monomial PD with rk(M − PD) ≤ 8ρ_2(M). Lemma 3: scaling entries {2,3,4,5} each cost γ_scale = 0.920221455521.
  With forge11d this is an iff: F decays exponentially ⟺ rank distance to signed permutations is Ω(d).
  **Scope:** this closes "Conj C6-A2" (a statement about the two-block functional F(M)); it does NOT prove
  Θ_lin(C7) < ϑ. The report itself says so: ρ_2(M) cannot force |Z(M)|/7^d < 0.217463^d (EF[5,3]'s block B_2 has
  ρ_2 = d/2 with |Z|/7^d = (2/7)^d), and including the third block under |ψ_w| costs ‖g_5‖_1 = 1.71255977 > 1 per
  coordinate. "Sole remaining linear theorem": control the *signed* 3-block sum Σ_{v∈V} ψ̂_2(v) on the 11.76% Δ_2
  island (606/5151 grid points, peak gap +0.0265646931 at p = (0.29, 0.32, 0.39)).
- S26-C13-3: Lemmas 1 and 3 hold for 867/867 strictly positive 3-face tilted kernels.
- S26-C13-4 nonlinear lift audit: lifts verbatim to NL-1 (BSG + F_7-PFR linear subspace), but for general
  {0,1}-indicators Cauchy–Schwarz between disjoint coordinate projections loses (√7/ϑ)^n = 0.797473^n.
- S26-C13-5: box-gluing constants re-certified (4.74532104; 4.97233720; D_3 = 149/33); **pointed-flow collapse**:
  R_C(2)/R_C(∞) = 1 + D_act(C) ≤ (ϑ/R)^n and (1/n) ln(E V_{p,2}(1)/E V_{p,2}(2)) ≤ 2 ln(ϑ/R) → 0 — "raw one-step
  pointed heat-variance loss collapses to 0 per coordinate as R ↑ ϑ without an independent geometric force pushing
  D_act away from 0". 1D Helly: C7 0/133 empty co-visible triples (Helly number 2), C5 30/125 (Helly 3).

### C.12 dual/cycle14_quorum/CYCLE14_DUAL_REPORT.md — linear endgame re-architected around the quotient graph G_M
- S26-C14-1A (6-line proof, Edmonds matroid union + intersection): every edge-free linear code of rate R > 1/2
  shortens to a 3-block normal form H' = [I | M^T | N^T], L_0(M) = 1, rk(N^T) = m_3' = ((2R'−1)/(1−R')) d'; so
  |Z(M)| ≥ 3^{m_3'} − 1 (at R_ϑ: m_3/d = 0.6061939061, 3^{m_3/d} = 1.9463816301).
- **S26-C14-1B (5-line proof): ϑ(C7bar)^{m_3'} ≤ ϑ'(G_M) ≤ ϑ(G_M) ≤ (ϑ(C7)²/7)^{d'} = 1.5724165284^{d'}, with exactly zero
  slack at R = R_ϑ** (ϑ(C7bar)^{m_3/d} ≡ ϑ²/7). G_M = Cayley graph on F_7^d whose non-neighbours of 0 are Z(M).
  Hence Θ_lin(C7) < ϑ ⟸ any uniform (1−δ)^d improvement of ϑ'(G_M) over the product kernel
  f_0 = μ_{a*}^{⊗d} * M^T μ_{a*}^{⊗d} across all L_0(M) = 1. [A crisp reduction: the linear problem is exactly "is
  the product Lovász/Schrijver dual optimal for the two-basis quotient graph" — cf. (H×).]
- S26-C14-2: all 904 L_0 = 1 matrices in GL_2(F_7): 456 with Z = ∅, 448 with explicit 1-mode homomorphism to C7bar
  (ϑ ≤ 2.109916). Every 2×2-block-diagonal M (arbitrary N) has R ≤ 3/5.
  **Honest red-team: max_{L_0=1} ϑ'(G_M)^{1/d} grows with d: 1.000000, 1.452555, 1.498574, 1.521248, 1.523329 (d=1..5,
  d ≥ 3 by simulated annealing, i.e. lower estimates of the max) vs target 1.572417.**
- S26-C14-3: 14/14 → 118/118; crown boss CyclicIrredZeroEF53_d4_n10 ([10,6]_7, no EF53 subcodes): Lovász ϑ = 4.63802
  but Schrijver ϑ' = 4.45174664 = ϑ(C7bar)² exactly ⇒ m_3 ≤ 2 (ϑ' strictly sharper than ϑ here).
- S26-C14-4 diagnostics: two-sided even central moments (2k = 4,6) blow up from right-tail spikes — use one-sided
  Laplace tilt; random-code variance of the signed sum decays as 0.775769337382^n; P_V(t) ≡ 7^d on edge-free
  linear codes so all derivatives P_V^{(k)}(A_2) vanish.
- S26-C14-5 seals: K14-2 E_u‖C_u‖·ϑ(C7bar) = 3.000 exactly (naive covering graph); K14-1 quiet-triple bound
  3a_*² = 0.9239355851 < 1.
- Next target stated: a non-product Schrijver dual (f ≤ 0 allowed on Z(M)) beating f_0 uniformly, or a
  3-point/ternary-cube Delsarte/Lasserre relaxation on G_M.

### C.13 dual/cycle15_quorum/CYCLE15_DUAL_REPORT.md
- S26-C15-1: ϑ'(G_M) = 1 + 1/γ_*(Z(M)) (von Neumann minimax); LP-free sparse FFT-MWU dual certificates beat
  1.572417^d on five extremisers d = 3..6 (e.g. d=6: 11.813275 with 85 Fourier modes).
- S26-C15-2 (exhaustive, zero-LP verifier): GL_3(F_7): 33,784,128 matrices → 9,732 B_3×B_3 orbits with L_0 = 1:
  996 empty Z; 4,050 with 1-mode C7 hom; 4,670 with 1-mode C7bar hom; 16 by explicit Schrijver dual weights.
  max ϑ'(G_M) = 3.3653863896 = 1.4985744070³ (Lovász max 3.3877563362). Zero additive-parallelogram closure pairs
  ⇒ max_{d=3} m_3 ≤ 1 (no [8,5]_7 edge-free linear code). Corollary: block sizes ≤ 3 ⇒ R ≤ 0.60657208,
  7^R ≤ 3.25547561 < ϑ (for arbitrary N).
- S26-C15-3 "Blade 15-A2": Z_u(M) = {v ∈ Z : u±v ∈ Z} = F_7^d \ (S_M + {−u,0,u}); ϑ(C7bar)^{m_3} ≤ ϑ(C7bar)·max_u
  ϑ'(G_{M,u}). On all d ≤ 5 record extremisers every nonempty Z_u has a 1-mode homomorphism: d=5 record
  ϑ' = 8.302658 → 4.45174664 (m_3 ≤ 2); SA_d5 → 7.000000 (m_3 ≤ 2.6062). 130/130.
- S26-C15-4: fibre-Gram cross-lift checked on EF[5,3]_7.

### C.14 dual/cycle16_quorum, cycle17_quorum, cycle18_quorum (linear endgame continued)
- C16 (S26-C16-1..3): iterated "ternary-cube" counting Σ_{u_1..u_k∈Z}|Z_{u_1..u_k}(M)| ≥ (2k+3)^{m_3} − O((2k+1)^{m_3});
  k-step cubing kill ladder for hole density ρ_0: 0.278055^d (k=0), 0.378302^d, 0.595967^d, 0.787453^d (k=3, exceeds
  Stage 25's (7/9)^d second-moment wall), 0.902874^d (k=4). 3-AP identity T_3(Z) = 7^{−d}Σ f̂(ξ)² f̂(−2ξ) =
  Σ_a f(a)(f*f)(2a) ("Galois-doubling" = the map ξ ↦ −2ξ). LP-free towers: d=6 skew-circulant record → ϑ'_cube,2 =
  ϑ(C7bar)³ = 9.392813 (m_3 ≤ 3 sharp); first d=7 (7^7 = 823,543) matrix → 4.451747 (m_3 ≤ 2). 134/134.
  Table of 14 matrices with |Z|, F, β, T_3/DC. Next vector named: Kelley–Meka density increment on Z(M).
- C17 (S26-C17-1..3): F_{q3}(M) = Σ_ξ Πq_3(ξ_j)Πq_3((Mξ)_j) = (7^d/9^{2d}) Σ_{a∈S_M} c_M(a)² ≥ 7^d/|S_M|;
  rational constants Σq_3 = 7/3, F_{q3}(I_1) = 133/81, F_{q3}(2I_1) = 91/81, w_dual = [9,4,1,0,0,1,4]/19,
  γ_scale = 13/19, F_{q3}(EF53) = 9653/6561; random-GL first moment E[F_{q3}(M) − 1] = ((7/3)^r − 1)²/(7^r − 1).
  **Honest scope:** C13-1 contraction only pushes F_{q3} below (133/81)^d, not below 1; "Regime III"
  (EF53^{⊕√d} ⊕ dense) is non-empty, so global F_{q3} = 7^{o(d)} cannot exclude sublinear-block mixtures; resolved only
  by Kronecker multiplicativity of ϑ' on blocks ≤ 3. New GL_4 Schrijver record 5.40465268 = 1.524726^4 (matrix
  [[1,2,6,0],[2,0,0,1],[4,2,4,2],[2,5,6,1]]), still m_3 ≤ 2. 141/141. Seals K17-1 (for any nonconstant Y ≥ 0 with
  EY = 1: r_6 > r_2³, so on tensor powers m_2 → ∞ and m_6/(15m_2³) → ∞; certified on EF[5,3]: Y_Lov r_2 = 1.005654632647),
  K17-2 (every Z_7-circulant 3-tensor has uniform marginals ⇒ CVZ diagonal-balanced functional = 7). Unit cubic
  x³ − 3x² − 4x − 1 = 0 for μ_3(k) = (1+ω^{−k})²(1+ω^{2k}) = 2 + 4cos(2πk/7) + 2cos(4πk/7), values
  [8, 4.048917339522, −0.692021471630, −0.356895867892] — "algebraic units of norm +1".
- **C18 (S26-C18-1..3) — the linear ϑ'(G_M) route is closed by its own authors:** exact Cayley duality
  ϑ(G_M) = 7^d/ϑ(G_M-complement) ≤ F_0^d with baseline primal p_0 = w_Lov^{⊗d} * (M^T w_Lov^{⊗d}); block-triangular
  lifting lemma (first term only: ϑ(G_M) ≤ F_0^{d_1} ϑ(G_{M_2}); the swapped term is false — K18-A6).
  **UT([2], b, EF53), d=3, b = (3,1): the line F_7×{0} meets Z(M) in {2,3,4,5}, an induced copy of C7 inside G_M, giving
  ϑ(G_M) = ϑ'(G_M) = ϑ(C7) = 3.31766721 exactly (zero slack in the lifting lemma), while exhaustively m_3 ≤ 1.**
  Staircase UT_k: ϑ'^{1/d} = 1.4526, 1.4915, 1.5113, 1.5211, 1.5268 (d = 2..6) rising toward F_0 = 1.5724 while
  m_3 ≤ d/2: "phantom inflation" +17% to +91% of ϑ, ϑ' over the true projected-cube quantity ϑ(C7bar)^{m_3}.
  No-go atlas K18-A1..A5, K18-2. Two remaining all-d questions named: (Path I) block-triangular subadditivity
  m_3(UT(M_1,B,M_2)) ≤ m_3(M_1)+m_3(M_2) plus a global cube-free bound on N^T B_1^{m_3}\{0} ⊆ Z(M); (Path II) a
  non-Bochner Schrijver primal witness on UT_k(EF53). Neither was completed in Stage 26 (see cycles 19–23 below).

### C.15 dual/cycle19_recovery/CYCLE19_DUAL_REPORT.md ("recovery" phase: after a forensic audit — see §E — the swarm
dropped the linear branch and kill-first gates; tracks U-R2a/b, U-R3 all target unrestricted codes. PLAN.md has no
entry for cycles 19–23.)
- **D19-1** (identity, verified numerically to 1e-12 on codes and symbolically for constants): closed form of the
  "Gen-24 Thm G78(c)" 4-triple kernel in t_1 = 1/(2cos π/7): w_3 = 1/(2+3t_1), w_2 = t_1w_3, w_1 = (1+t_1)w_3,
  η_eq = −0.0944127133, q_* = 0.0862679245. Lifted kernel Φ_G78(a,b) has rows a = ±1 identically zero and row a = 0
  equal to the normalised Lovász dual eigenvalue λ̃_Lov(4b). Consequence: under ξ ↦ 4ξ the cubic (bispectrum) form
  reduces to a 2-point form: Σ Φ^{⊗n}(ξ,η)1̂_C(4ξ)1̂_C(4η)1̂_C(−4(ξ+η)) = 7^{2n}Σ_{x,y∈C} h_1^{⊗n}(y−x) − ϑ^n M²
  = 7^n Σ_{ζ∈S_5^n\0} ĥ_1^{⊗n}(ζ)|1̂_C(ζ)|², with h_1(0) = q_*, h_1(±3) = (1−q_*)w_1/2, 7ĥ_1(0) = ϑ, ĥ_1(±3) = 0.
  "100% C7-specific" (C5 minimax = +cos(2π/5) > 0). Normalised value: 0.954–1.024 on nonlinear champions vs 0.009790
  on linear EF53 ("104× split"). Also 1-shell equipartition per axis: E_j(C) = 2t_1 + pinch (champions 1.1288–1.1608
  vs 2t_1 = 1.109916; EF53 anisotropic 0.991–1.236).
- **D19-2**: along every 7-point line through a codeword, exact Lovász saturation would lock the 4 middle slice
  potentials of P_4 ⊠ P_3^{m} to (q*(2), q*(3), q*(3), q*(2)) = (0.80193774, 0.35689587, …). Exact MILP: discrepancy
  ε_m(C7) = (1−t_1)t_1^{2m} for m = 1,2,3 (vs 0 on C5), and an explicit chain construction gives ε_m ≤ (1+2t_1)t_1^m → 0.
  ⇒ any O(1)-observer line obstruction decays exponentially; needs "global periodic closure mod 7 across
  intersecting axes". Empirical: 3-AP idempotence coherence ρ_idem = +0.257..+0.380 on champions vs ≈ 0 for
  random-phase surrogates; "Galois triad" (1+2+4 ≡ 0 mod 7) coherence κ_Gal negative globally (−0.096, −0.290,
  −0.097) but positive on the Lovász-free core A_n^* (+0.147, +0.208). [numerical, small codes d ≤ 5]
- **D19-3**: (a) zero-SDP "NONPSD-QV" (non-PSD quantised-potential with dipole vector field) finite-d bounds,
  interval-certified: **C7²: 10.809494 (root 3.287780; α = 10); C7³: 36.358303 (root 3.312846; α = 33)**; gate
  C5³: 11.178117 < 5^{3/2} — and then 11.178117·√5 = 24.995 < 25 = α(C5⁴), i.e. the bound is **not submultiplicative**
  (finite-d only). (b) Las_2 + maximal-clique Sherali–Adams: C7²: 10.008576 → 10.000001 with CLQ3+CLQ4; **C7³
  (54,538² moment matrix, 105,906 cuts, L-BFGS, not an exact SDP solve): pinned in [33.90, 34.20] > 33.1767 = 10ϑ**
  ⇒ Las_2+CLQ does not restore submultiplicativity; needs degree-6 blocks. (c) Shearer fractional clique cover:
  ϑ(G) ≤ χ̄_f(G) ≤ 1/p_1(Ḡ) ≤ P_n(Ḡ)^{1/n} for every G ⇒ Viennot/independence-polynomial-root bounds are ≥ χ̄_f
  (C7: 3.5 ≤ 5.791288).
  Scripts: `run_ur3_las2_clq_lbfgs.py`, `certify_cycle19_dual.py`, `verify_cycle19_dual.py`.

### C.16 dual/cycle20_recovery/CYCLE20_DUAL_REPORT.md
(Corridor header now cites "C19 d=700 world record 3.2588407516490791".)
- **D20-1 (proved; all n; every independent set):** zero-diagonal kernel h_zd supported on {±2,±3}:
  h_zd(±2) = q*(3)h_3 = 0.06233038, h_zd(±3) = h_3 = ϑ/(14(1+q*(3))) = 0.17464585, 7ĥ_zd(0) = ϑ, ĥ_zd(±3) = 0, with
  ratios to Lovász dual eigenvalues exactly −cos(π/7) and +cos(2π/7). Theorem:
  |7^{2n} Σ_{x,y∈C, all coords at distance 2 or 3} h_zd^{⊗n}(y−x) − ϑ^n M²| ≤ cos(π/7) ϑ^n M(ϑ^n − M).
  Corollary: any code with M > 0.473952 ϑ^n has ≥ (1 − cos(π/7)(ϑ^n/M − 1))·0.387685^n M² pairs at full Hamming
  distance with every coordinate a non-edge. Impossible on C5 (ĥ_zd(±2) = +0.138197 ≠ 0).
- **D20-2 (seal, proved with explicit witnesses):** closed 2D torus slices Z_7² × P_3^m: exact MILP m=1 gives
  ε_2D = 0.204767 (1.494× the open-line value, chiral curl −10.97; C5: 0), but for every fixed r ≥ 1
  lim_m min_S max_k |Y_S(k,0) − 1| = 0 at rate O(t_1^m) (explicit 4-colouring witnesses m = 12, 16, 20: 1.0e−3, 2.5e−5,
  3.3e−6). ⇒ all fixed-codimension r-torus single-slice Subcube-Kraft relaxations sealed (r = O(1)).
- **D20-3:** NONPSD-QV with quadrupole: C7³ ≤ 36.356082 (root 3.312778); **first zero-SDP certified C7⁴ bound below
  ϑ⁴ = 121.152193: 121.117372 (root 3.317429; relative gap 0.0287%)**; C5⁴ stays ≥ 25.04 (sound). Gap to ϑ^d shrinks
  fast with d (1.79% → 0.44% → 0.029%); tensor-amortised lift H^{(d)} obstructed for pure slice-local W.

### C.17 dual/cycle21_recovery, cycle22_recovery, cycle23_recovery
Lower-bound checkpoints quoted in headers (from the primal track, other reader): C19 3.2588407516490791; C20
3.2588407519456132; C21 3.2588407522318566; C22 3.2588407544420205; C23 3.2588407547461085.
- **D21-1 "3-line DNN impossibility" (proved):** X_Lov(u) = (ϑ/49)(1 + 2t_1 cos(6πu/7)) is PSD, entrywise ≥ 0,
  zero on edges, trace 1, ⟨X_Lov, J⟩ = ϑ; so ⟨X_Lov^{⊗d}, L^{⊗(d−k)} ⊗ Q^{⊗k}⟩ ≡ 1 for all d, k: **no PSD + nonnegative
  (doubly-nonnegative / ϑ') dual can certify the mixed-kernel quantity Ψ_{d,k}(C7) < ϑ^d.** Fixed-k collapse:
  supermultiplicativity forces lim Ψ_{d,k}^{1/d} = ϑ for fixed k (need k = θd). Induced-fibre hierarchy
  α(C7^d) ≤ Θ_fiber(d,k) ≤ Ψ^∞_{d,k} ≤ Ψ_{d,k} ≤ ϑ^d with exact MILP values: Θ_fiber(C7²,1) = 10;
  **Θ_fiber(C7³,2) = 30 + ϑ = 33.317667** (30 singletons + one embedded C7 fibre); Θ_fiber(C7⁴,3) ≥ 33ϑ = 109.483;
  Ψ_{3,1} ≥ (7+ϑ)ϑ = 34.230586; α(C7² ⊠ P_4) = 20.
- **D21-2 (proved, all n, all r):** conservation law for K_{n,r} = h_zd^{⊗(n−r)} ⊗ M_Lov^{⊗r}:
  (M² − cos(π/7)M(ϑ^n − M))/ϑ^r ≤ (7^{2(n−r)}/ϑ^{n−r}) Σ_{x,y∈C} h_zd^{⊗(n−r)}(head) M_Lov^{⊗r}(tail) ≤ (M² + M(ϑ^n − M))/ϑ^r.
  Nullspace redistribution diagnostic for the D20-2 seal: optimising w ≥ 0 over the (7^r − 5^r)-dimensional
  ±3-nullspace (w(0)=1, w|_{N(0)}=0, M_Lov^{⊗r}w = 1) drops the minimum max-clique mass T_min(r):
  1.158834, 1.076233, 0.999208 (r=3), 0.928156 (r=4; D22-2) — ratio ≈ 0.9287 per step — so the fractional object
  passes single-clique constraints from r = 3 on; "breaking D20-2 at r ≥ n/2 requires discrete {0,1}-integrality".
  [NB: (7^r − 5^r) is the same count as the leading part of the excess-face dimension 7^n − 5^n − 2n.]
- **D21-3 / D22-3 / D23-1,2 — the NONPSD-QV finite-d ladder (interval-certified, zero SDP; all gates on C5 exact):**

  | graph | bound | root | relative gap below ϑ^d | true α (for scale) |
  |---|---|---|---|---|
  | C7² | 10.614694 (two-centre v=(2,2), D23-2) | 3.258020 | 3.56% | 10 |
  | C7³ | 36.344076 (D22-3) | 3.312413 | 0.474% | 33 |
  | C7⁴ | 121.099012 (D21-3) | 3.317303 | 0.0439% | ≤ 112 |
  | C7⁵ | 401.930481 (D23-1) | 3.317647 | 0.00303% | ≥ 367 |
  | C7⁶ | 1333.507582 (D23-1) | 3.3176654 | 0.00033% | — |
  | H_7 = C7² ∪ E_(2,2) | 10.608794 | | 3.62% | 9 |
  | H_7^{⊠2} | 121.092468 | | 0.0493% | |

  These beat ϑ^d at each fixed d ≤ 6 but the gap shrinks roughly ×8–10 per dimension, and the method is not
  submultiplicative (D19-3). **D22-2 proves why: single-centre P_3^d-local fixed-order multipole NONPSD-QV decays as
  O(d·t_1^{d})** (strength-2 orthogonal-array cosets OA(M_d,d,2,2) kill all dipole and quadrupole moments while
  approximating Σ t_1^{‖u‖_1} = 1); D23-2B extends the decay to two-centre versions. D23-1C: the (d−1)-th
  "sine multipole" leak is 0.753020^{d−1}·4.451747 (→0) whereas block-anisotropy leaks grow 4.451747^{d−2}.
  So this is a finite-d sharpening tool, not an asymptotic mechanism — the reports say "escape via E_(2,2)-conditioned
  NONPSD-QV and (d−1)-th sine multipoles" but no all-d uniform δ(d) floor was obtained.
- D22-1: on the 4 extreme vertices V0..V3 of F_Lov(C7²) (from frontier Thm U21-3) ⟨h_zd^{⊗2}, x⟩ ≡ ϑ⁴/49² =
  0.05045906 (no 2-point combination separates them); (3,3)-mass f_33 = t_1² on V0,V1 and 1 − t_1² on V2,V3.
  Exact MILPs: α(C7² ∪ E_(2,2)) = α(C7² ∪ E_(2,2) ∪ E_(0,3)) = 9; α(C7² ∪ E_(2,2) ∪ E_(3,3)) = 7.
  ϑ_{u1}(C7² \ N[0]) = ϑ² − 1 = 10.006916 on the 40-vertex graph H_40.
- D22-3 bridge: every K_2 axis leaks ≥ cos²(3π/7) = 0.049516 on the ±3 carrier; K_2^{d−k} × P_3^k boxes accumulate
  (3.5/ϑ)^{d−k} drag.
- D23-3: Θ_fiber(C7⁴,2) over product-type fibres = (30+ϑ)ϑ = 110.53693192 > 10ϑ² = 110.06915699 (0-edge witness: one
  full C7² + 30 row-C7's); exact Cholesky certificate ϑ(H_40) ≤ 9.95577301 < ϑ² − 1.

## D. frontier/ — per-file notes (frontier-inventor; first report is cycle 8, Dec 10 2026)

### D.1 frontier/cycle8_breakthrough/CYCLE8_FRONTIER_REPORT.md (`cycle8_frontier_cert.py`, `verify_cycle8_frontier.py`)
- **Explicit table of the three Galois-conjugate Lovász kernels** K_a(x) = 1[x=0] + a·1[x=±1], a_r solving 1 + 2a_r c_{4−r} = 0:

  | r | a_r | killed mode | K̂(0) = 1+2a_r | ϑ^{(σ_r)} = 7/(1+2a_r) |
  |---|---|---|---|---|
  | 1 (Lovász) | +0.5549581320873712 | ±3 | +2.109916264174742 | +3.317667207394096 |
  | 2 (σ_2) | +2.246979603717467 | ±2 | +5.493959207434934 | +1.274126679085435 |
  | 3 ("non-Perron") | −0.8019377358048383 | ±1 | −0.6038754716096766 | −11.59179388647953 |

  Σ ϑ^{(σ)} = −7, Π ϑ^{(σ)} = −49 (i.e. y³ + 7y² − 49y + 49, the Step-19 polynomial). The Stage-26 nonlinear programme is
  built on the fields Y_r = normalised K^{(r)⊗n} * 1_I: Y_1 = L_{a*} (Lovász load), Y_2 ≥ 0 (σ_2 field, the main
  object), Y_3 (signed kernel). **These are exactly the "three places of ϑ" of Step 19, evaluated on codes.**
- **F1-A (proved; exhaustive enumeration of zero-sum tuples):** for ANY subset I ⊆ Z_7^n and any S ⊆ [n], split
  Y_2 = L^+ + L^− by parity of the number of ±3 frequencies in S. Then E[(L^−)³] = 0, E[(L^+)²L^−] = 0, and the
  sign-flipped field M_{2,S} = L^+ − L^− has E[M^k] = E[Y_2^k] for k = 1,2,3. Reason: the 19 zero-sum triples in
  {0,±1,±3}³ mod 7 all have an even number of ±3's; no zero-sum 4-tuple has three ±3's (only perms of (3,−1,−1,−1)).
  On C5 the analogous counts are 6 odd triples and 8 quadruples. Code-set lock Y_2|_I ≡ γ_n = (ϑ^{(σ2)})^n/|I| ≈ 0.384043^n
  ("crater": on codewords the σ_2-field equals (1.2741/R)^n).
- F1-B(a): E[L^+(L^−)²] ≥ (σ_−²)². **F1-B(b) (meta-obstruction, explicit construction):** a 2-atom 1-point joint law
  (L_a ≡ 1, L_2^+ ≡ 1, L_2^− ~ Unif{±1}, 1_I on a ρ-subset of {L_2^− = −1}, …) satisfies every 1-point marginal moment,
  all Ward identities, nonnegativity and code-set locks ⇒ no 1-point marginal moment inequality on
  (1_I, L_a, L_2^±, L_3, L'_{a*}) can refute Θ = ϑ. Survivors named: multi-observer coupling (y_1 ≠ y_2) and global
  {0,1}-idempotence 1̂_I * 1̂_I = 7^n 1̂_I.
- F1-C: derivative tower ∂_a^k at a_* gives exact linear conservation laws on each c_3(ξ) = k shell for every
  independent set (k=1,2,3 verified ≤ 2.3e−15); L'_{a*}|_I ≡ 0, E[L'] = 0.947905 n·|I|/ϑ^n, Var ≤ 0.809542 n·|I|/ϑ^n.
  Third-conjugate kernel: K̂^{(3)} is negative only at DC (−0.603875; 0 at ±1; +1.356896 at ±2; +2.445042 at ±3),
  so R_3 = K^{(3)} + 0.086268·J ⪰ 0.
- **F1-CT (proved by transferring the quiet-code construction):** Q_{circ_7m}(a) = min(Θ(C7), 7m/(1+(4m−2)a)) →
  min(Θ(C7), 7/(4a)). For m ≥ 3, a > 1/2 both ±2 and ±3 twins are forbidden (d_H ≥ 2). m=5, a=17/32: ceiling
  3.313609 < ϑ. Equivalent continuous statement: Θ(C7) ≥ 56/17 iff unit-cube packings C ⊂ T_{3.5}^n exist with
  density (16/17)^{n(1−o(1))} and zero hypercube overload max_y 2^{−n}Σ_{σ∈{±1/2}^n} χ_C(y+σ) ≤ (16/17)^n.
  (A second family of fractional ceilings 7/(4a) strictly inside the corridor, with integrality-gap reformulation.)
- F2-A..D (W32.3 seals): (A) any von Neumann algebra projection representation gives ≥ ϑ(G) (3-line GNS);
  (B) tropical fitting rank of C_{2k+1} ≥ k+1, K_m blow-up unsound; (C) Sym² and Sym²+PPT 2-copy SDPs are not
  submultiplicative (C5: 2.058171, 2.035202 < √5; C7·C7bar: 6.557494 < 7); (D) Hausdorff–Young I-fitting umbrella
  ≤ ϑ(C7bar) on the complement ⇒ ≥ ϑ(C7).
- Roadmap named: Highway B1 (multi-observer zero-overload hypercube discrepancy); Highway B2 (the
  "proved-to-exist" spectral point Φ* separating C5 ⊠ H27: Φ*(H27) ≤ 7, Φ*(C5) < 2.5, via non-linearisable semiring
  valuations, "complement-triangle incidence algebras").

### D.2 frontier/cycle9_breakthrough/CYCLE9_FRONTIER_REPORT.md
- F9-B1: discrete width-4 box count N_4(b) = |C ∩ (b + {0,1,2,3}^n)| (1_{0,1}*1_{0,2} = B_4): Q_{B4}(τ) = min(Θ, 7τ/4);
  identity Σ_{ε∈{0,1}^n} N_4(b+3ε) = Σ_{x∈C} 2^{n−h(x, b+3·1)} (since {0,1,2,3} ∩ {3,4,5,6} = {3}); white-noise
  "mix1 bandpass" share ρ_bp^n = 0.978001533687864^n → 0 (the 90% seen at d = 5 is a finite-size effect).
- **F9-Qw (proved by the Astra shift-tree construction, extended to any finite bank of nonnegative kernels on Z_7^k):**
  at every rate R < Θ there is ONE code sequence simultaneously quiet for all kernels in the bank: subcritical
  kernels (w(0)=1, max<1, W < (7/R)^k): 1 ≤ L_w ≤ 1+η^n on C, < 1 off C; supercritical kernels: 0 ≤ Y_w ≤ Kn(1+δ)^{n/k}
  pointwise, hence 0 ≤ Y_2(y) ≤ e^{o(n)} and E[Y_2^p] ≤ e^{o(n)} for all p. **This is the master "WLOG" tool of
  cycles 9–18, and simultaneously the master obstruction (any inequality these codes satisfy carries no information).**
- F9-PSD-Exact: w_* = t_*w^{(1)} + (1−t_*)w^{(2)}, w^{(2)}(x) = w^{(1)}(3x) the Galois rotation, t_* = a_*/(1+a_*) =
  1/(1+2cos π/7) = 0.356895867892209: ŵ_*(0) = 7/ϑ, ŵ_*(1) = ŵ_*(3) = 1.08814600002 > 1, ŵ_*(2) = 0.268749868. So quiet
  codes have exponentially small Parseval mass on frequency types with p_2 = 0 (and by rotation p_1 = 0, p_3 = 0).
  Exact survivor polytope for 1-letter PSD kernels: 4-vertex simplex S_7 = {p : q̂(j) ≤ 0, j=1,2,3} of volume ratio
  exactly 1/49; forces p_0 ≤ 1/7.
- **F9-WN (10-line proof):** with 3·C(k,2) pair-difference PSD kernels on Z_7^k, the quiet code's Parseval mass
  concentrates on frequencies whose empirical letter distribution is δ-close to uniform. Double-edged: WLOG
  reduction AND proof that **no unweighted 2-point Parseval inequality on P_C(ξ) can separate Θ from ϑ**.
- **F9-NL-Mom:** on C7 there is a NONNEGATIVE kernel K^{(2)} = (1, A_2, 0,0,0,0, A_2) with K̂^{(2)}(±2) = 0 (because both
  cos(4π/7) < 0 and cos(6π/7) < 0); on C5 the analogue has a_2 = −1.618 < 0, so "C5 admits NO nonnegative Y_2 field".
  [Reader: this is precisely the Step-19 fact that ϑ(C7) has a second POSITIVE conjugate 1.2741 while √5's conjugate
  is negative — Stage 26 already used the positivity of the σ_2 place as its C7-vs-C5 separator.]
  Consequence: Y_2 = (2.60387)^{−n} → 0 on C ⇒ E[(Y_2−1)^{2k}] ≥ (R/7)^n = 7^{−0.3837013 n} for all k, vs white-noise
  Gaussian (0.77576934)^{kn}: separated for 2k ≥ 6 (margins +0.00774 n, +0.13821 n, +0.26869 n at 2k = 6, 8, 10).
  So a rate-ϑ code needs super-white-noise Var(Y_2) or huge connected cumulants. (Later: Trap R325-G10 in C10 and
  K17-1 in C17 show this cannot be turned into an upper bound: the crater alone already forces it at the
  achievable rate, and tensor powers blow all such moments up.)
- F9-Env (3 lines): for any base Φ_0 ≥ α, Φ_0(K_1)=1: the semiring envelope Φ̂_0(G) = sup_H Φ_0(G⊠H)/Φ_0(H) ≥
  max(|V|/Φ_0(Ḡ), limsup Φ_0(G^k)^{1/k}) ⇒ every ϑ-dominated base (all Lasserre levels, Sym², ϑ^+, SA, min(ϑ,H_f))
  has envelope ≥ ϑ(C7); any base with Φ_0(C7bar) = 2 gives ≥ 3.5. Escape rule: need Φ_0(C7bar) > 2.10991626.
- F9-TensorS (classification, exhaustive for s = 3, 4 + general proof): a support pattern Ω for order-s fitting
  tensors is ⊠-closed iff K_s ∈ Ω, Ω closed under intersection, and H_* = ∩Ω is K_s or contains an induced P_3; then
  tensor rank, slice rank, geometric rank all ≥ minrk(G) (≥ 3.5 on C7). s=3: exactly 4 of 256 supports.
- F9-Flat3: the four ⊠-closed flattened 3-tensor operator-norm SDPs all exceed ϑ (C7: 5.808786, cherry1 4.818580).
- F9-Sp: Schatten-p (p<1) I-fitting is sound, submultiplicative, and beats ϑ on H_27 (8.423118 < 9 at p = 0.1) but
  on cycles is ≥ clique-cover values (C7: 4.4461 at p = 0.2).
- Calibration: α(C5 ⊠ H27) = 13 (exact MILP); Θ(C5⊠H27) ∈ [6√5, 17.5]; by Strassen duality on 100·C5 ⊔ H27 a
  spectral point Φ* with Φ*(C5) ≤ 2.2461, Φ*(H27) ≤ 7, Φ*(S27) ≥ 27/7, Φ*(C5⊠H27) ≤ 15.7225 exists (non-constructive).

### D.3 frontier/cycle10_endgame/CYCLE10_FRONTIER_REPORT.md
- F10-Galois-Act: P_k = {w ≥ 0 on Z_7^k, w(0)=1, max_{x≠0}w<1, ŵ ≥ 0, Σw = (7/ϑ)^k}. For any w ∈ P_k and R = ϑe^{−ε} < Θ
  there is a w-quiet code with Σ_{ξ≠0} P_C(ξ)Πψ_w(ξ^{(ℓ)}) ≤ D_act(ε) = (1+η^n)e^{εn} − 1. Contraction of extensive-weight
  mix1 mass: ρ_k^{wt}(p=2) = 0.81029845 (k=1, t_opt = 0.52604754), 0.80162087 (k=2, non-separable weight on (±3,±3)),
  0.78914353 (k=3); white-noise limit 0.77576934. "First theorem stronger for nonlinear than linear codes": on a
  fixed linear code V = 2V so the kernel mixture is not coordinatewise (EF[5,3]: L_{w_topt}(0) = 1.574395 > 1; naive
  linear use fails by 2.264× — a bug caught pre-lock).
  [Status: this is a statement about the *existence of quiet codes at rates below Θ* with small weighted mix1 mass —
  it is a WLOG normal form, not an upper bound on Θ.]
- **F10-Block-Duality (2-line proof):** for every k and every w ∈ P_k, Σ_{ξ≠0}ψ_w(ξ) = ϑ^k − 1, hence
  max_{ξ ∈ mix1^k\0} |λ(ξ)|^p/ψ_w(ξ) ≥ (a_p^k − 1)/(ϑ^k − 1), a_p = 1 + 2|λ(1)|^p + 2|λ(3)|^p. For p ≤ 1.15751317
  (incl. p=1) the per-coordinate ratio is ≥ a_p/ϑ ≥ 1 for all k (1.05313734 at p=1); for p = 2 the limit is the
  white-noise value 0.77576934. ⇒ no k-block exact-D_act PSD kernel beats white noise in M_2 or contracts L_1.
- F10-Cross: exact identity φ_7(1)λ(1) = a_* ⇒ Cov(U_1, Y_2) = Σ_{ξ∈{0,±1}^n\0} P_C(ξ) a_*^{c_1} ≥ 0 always; with the
  Galois-rotated U_2: Cov(U_2,Y_2) = Σ_{mix1\0} P_C(ξ)(0.246980)^{c_1}(−0.445042)^{c_3}: +0.182018^n on white noise,
  corr −0.9785 on EF[5,3], −0.4634 on the 33-cube. [numerical on small codes]
- F10-SecFloor: any rate-ϑ independent set has off-diagonal secondary reading ≥ (3a_*ϑ/7)^n − a_*^n = 0.78907131^n.
- Trap R325-G10 (guard): see C.8.
- **F10-SZ-Fix (rigorous; corrects a cycle-9 slip — Θ is superadditive on ⊔, so Θ(100C5 ⊔ H27) ≤ 100√5+7 was not
  proved):** α((aC5 ⊔ bH27)^n) = Σ_k C(n,k)a^k b^{n−k} α(C5^k ⊠ H27^{n−k}) with each term ≤ min(5^{k/2}9^{n−k}, 2.5^k7^{n−k})
  gives Θ(aC5 ⊔ bH27) ≤ min_θ (a√5^{1−θ}2.5^θ + b·9^{1−θ}7^θ): 7C5⊔H27 ≤ 24.47205220 < min(24.65247584 [ϑ], 24.5 [H_f]);
  8C5⊔H27 ≤ 26.84307889; 15C5⊔2H27 ≤ 51.33945063 (< 51.5). Hence by Strassen duality a spectral point strictly
  below both ϑ and H_f on these graphs exists (non-constructive). min_c rank_{F_p}(I + cA(H27)) = 7 for p = 2,3,5,7.
  [This is the program's cleanest "there are spectral points we do not know" exhibit — same phenomenon as Step 19's
  asymptotic-spectrum item; C7 has no analogous witness because H_f(C7) = 3.5 > ϑ.]
- F10-Idem-Fit: scalar fitting M_uu = 1, M_uv = c on non-edges is ⊠-closed iff c ∈ {0,1} (Haemers vs Lovász);
  idempotent-algebra dimension = fractional Haemers. F10-Spec-Unique: rank is the unique sound, clique-normalised,
  submultiplicative monotone singular-value sum on I-fitting matrices.

### D.4 frontier/cycle11_quorum/CYCLE11_FRONTIER_REPORT.md  ← closest Stage-26 precursor of Step 19's Galois work
- **F11-Helmholtz (exact; verified to 3e−15 on 8+3 codes):** for an independent set C and any y ∈ Z_7^n let
  Q_y(t) = Σ_k b_k(y) t^k ∈ Z_{≥0}[t], b_k(y) = #{x ∈ C : y − x ∈ {0,±1}^n, wt(y−x) = k} (the local distance enumerator
  in the radius-1 cube). Evaluate at the three roots of t³ − 2t² − t + 1 = 0 (a_* = 0.5549581321, A_2 = 2.2469796037,
  σ_3 = −0.8019377358; a_*A_2σ_3 = −1; companion of X³ + 7X² − 49X + 49 via X = 7/(1+2t)):
  (Q_y(a_*), Q_y(A_2), Q_y(σ_3)) = (Lovász load, μ_2^n Y_2, Y_3) — "the Galois triad".
  (1) on C all three equal 1; (2) each field satisfies an exact 7-point wave equation along every axis
  (Σ_s cos(6πs/7)Q_{y+se_j}(a_*) = 0; Σ_s cos(4πs/7)Y_2(y+se_j) = 0 (and the sine version); Σ_s cos(2πs/7)Y_3(y+se_j) = 0);
  (3) at codewords: Δ_3 − t_*Δ_1 − 1.4450418679·Δ_2 = |σ_3|(1 − γ_n) = 0.8019377358(1−γ_n) ("mirror-atom"
  amplification at x ± 3e_j); **(4) Tr(Q_y) and Norm(Q_y) = Q_y(a_*)Q_y(A_2)Q_y(σ_3) are integers at every y, and
  |Norm(Q_y)| ≥ 1 on every covered point y ∈ C + {0,±1}^n** (irreducibility) — so Y_3 has no zeros there;
  (5) no C5 analogue: C5 has only two conjugates, the second negative, and Y_3 ≡ 1 on I_5^m.
  [Reader: Norm(Q_y) is a pointwise product over the three places of ϑ of an integer local enumerator — compare
  Step 19's "places-of-ϑ identity" and Galois entropies J, J′. Stage 26 found the integrality but, in cycle 12
  (K1), killed "naive Galois Norm/Trace" as an upper-bound mechanism for having 2.7105^n slack — see D.5.]
- **F11-Krawtchouk-Halo:** applying F9-Qw to w_{t*}(z) = t_*^{wt(z)}, t_* = a_*/3 = 0.18498604, and iterating the wave
  equation gives, at zero rate loss, ≥ 7^{0.690183 n} off-C points with |Y_2 − 1| ≥ 7^{−0.051432 n} (white-noise rms
  7^{−0.065239 n}), and L_p floors beating the 4-atom ceiling for p ≥ 6 by tiny margins (+0.000271 n at p=6).
  Exact optimality seal: all S_n-symmetric mix1-annihilators on Hamming balls cap at 7^{−0.210789 n} < 7^{−0.130479 n}
  (Bin(n,2/7) Krawtchouk); remaining gap 0.080310 n.
- F11-Cubic-Dissect: h_2 = k_{Y2}*k_{Y3}² = (3.8901, 2.8901, 1.4450, 0) has 46.0192% of its mass on forbidden edges;
  single-z "Z_3" knapsack ceiling 3.123766^n (1.199660^n slack) seals single-ball Z_3.
- F11-3Wave-Exact: "Probe 1C" identity (1−2M/N)f_B = W_3wave + C_cross + Q_BB is exact but tautological when f_B ≡ 0.
- F11-Q4a: no cone modification of the Lovász SDP that is ≤ ϑ everywhere can be submultiplicative and beat ϑ(C7)
  (via Lean `ComplementDuality.no_functional_le_lovasz_beats_c7`); exact rational Bose–Mesner certificates:
  ϑ(H27) = ϑ'(H27) = ϑ^+(H27) = 9, rank_Q(A − I) = 7, (A−I)(A+5I) = 5J.
- F11-Q4b: Stanley–Reisner/clique-complex homological invariants are ≥ |V| − ω + 1 (Auslander–Buchsbaum): C7 ≥ 6.
- Next named: couple the wave-halo across distinct codewords / conjugates using Y_2 ≥ 0 and integer Trace/Norm.
