# Step 23 Convocation — seat `conjecturer` (task-31): the betting sheet for Θ(C₇)

**Seat:** conjecturer · **Date:** 2026-12-16 · **Anchor:** origin/main `58723bb` · **Dir:** `research/06_socratic_steps/socratic_step23_convocation/conjecturer/`
**Read:** STEP23_BRIEF; ROUND5/6/7 syntheses; BLACKBOARD; HYPOTHESIS/KILL/ASSUMPTION ledgers; WORKING_STATE tail; Step-20 Branch-A brief; Step-21 spectral-synth admissibility calculus; H22-015 α_w; W6-1 (Li O); Round-6 ILas₂; mixed-LM ROUND5_NOTE.
**Companion:** `value_suspects.py` → `value_suspects.json` (stdlib, <1 s; asserts the numbers quoted here). **Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].
**Symbols:** θ=ϑ(C₇)=3.3176672073940954; Θ_lo=3.2588407547461085; θ_w:=ϑ_w(P*)^{1/5}=3.258910229 (P*=C₅[359,19,8,8,348]); ρ_d=α(C₇^d)/θ^d; κ=log(θ/Θ)=lim −(1/d)log ρ_d.

## 0. One screen

- **Bet: Branch B (Θ<θ) 0.65 — Branch A (Θ=θ) 0.35.** Basis in §1; this is a prior-composition bet, not a new theorem.
- **Value:** conditional on B, Θ≤3.30 with p=.75 (θ−Θ≥.0177). P(closed-form algebraic)=.60 unconditional; the named
  suspects are θ (.35), the affine mixed-LM value 3.278704 (.05), an unnamed algebraic spectral value (.20), and a
  non-closed-form limit (.40). **θ_w=3.258910229 is not a value suspect** — it is the next *lower-bound landmark* (p=.50).
- **Missing object (if B):** a new extreme point f∈Δ(𝒢) inside the forced window of §3. My bets: G1-tight f(C₅)=√5 (.60),
  strict complement surplus f(C₇)f(C̄₇)>7 (.55), f(C₇)∈[3.26,3.30] (.60), not a limit of any fixed-level SDP family on the board.
- **Route (conditional on B):** new classical spectral point .20 · entanglement-assisted (O, Θ*) .20 · weighted-pentagon
  fixed-type gap .20 · unbounded-level SDP limit .15 · direct structural .25 (§3 S3).
- **Obstruction:** integrality/cancellation, not a missing convex inequality (§4): we bet the θ-ceiling extends to all d; the
  only way below θ is a genuinely non-conic point. The missing object is a **cancellation design** matching the θ-tight difference-type profile.
- **Three bets that cost something:** (i) TN4>θ⁴ by a valid point (.65); (ii) weighted-pentagon tightness
  C(C₅;p*)=λ(C₅;p*) (.50); (iii) O(C₇)<θ is FALSE (.80) — I bet against the cheapest live shot.
- **Cheapest decisive falsifier anywhere on the board:** Li's O(C₇) full indefinite-S SDP (7×7 matrices). A certified
  O(C₇)<θ proves Branch B outright and kills every Branch-A bet in one stroke; a negative costs one small solve.

## 1. The wager, with prices

| # | proposition | p |
|---|---|---:|
| W1 | Θ(C₇)=θ (Branch A) | .35 |
| W2 | Θ(C₇)<θ (Branch B) | .65 |
| W3 | B ⇒ Θ≤3.30 (gap macroscopic: θ−Θ≥.0177) | .75 |
| W4 | B ⇒ first proof is not an unbounded-level SDP limit | .85 |
| W5 | first window point is G1-tight: f(C₅)=√5 | .60 |
| W6 | first window point is complement-tight: f(C₇)f(C̄₇)=7 | .45 |
| W7 | first window point comes from the entanglement-assisted spectrum (O, Θ*) | .40 |
| W8 | weighted-pentagon tightness C(C₅;p*)=λ(C₅;p*) (⇒ Θ≥3.25891023) | .50 |
| W9 | O(C₇)<θ (Li indefinite-S SDP) | .20 |
| W10 | the first proof uses arithmetic/integrality essentially | .65 |

**Why .65 for B.** (i) Every equality Θ(G)=θ(G) with an elementary proof on the board is either a finite-power
witness (C₅: α(C₅²)=5=θ²) or an algebraic identity (vertex-transitive self-complementary: Θ=θ=√n); C₇'s θ is a
degree-3 irrational (min poly x³+7x²−49x+49; other roots 1.274126679, −11.591793886), so equality needs an infinite
approximate attainment of a kind never written down here — and the known obstructions to ρ_d→1 are structural
(NonPerronBarrier; conservation law; 7/8 jamming; the record's fixed-5-D-core rate is 1.8% short). (ii) The record stops at
98.23% of θ, at a plateau κ_d≈.0179 (d=5,10,20,700), not at a descent to 0. (iii) Every known spectral point is ≥θ (most equal θ) — but that is what a hard problem looks like, and after Li 2026 'all known spectral points ≥θ' is
no longer a closed list. I hold no positive evidence for B beyond this asymmetry; I hold no positive evidence for A
either, which is why it is not .8. **What would move me:** any certified f(C₇)<θ (→.95); a weighted-pentagon strict
gap (→.9); a construction above 3.30 (→.85 B, but W3 dies); O(C₇)≥θ certified + L_NC=θ proved + θ-ceiling d4 held
(→.55); an explicit θ-achieving family would collapse A to 1 (longshot).

## 2. Exact-value conjectures

| suspect | value | p(Θ=this) | how it would arise | cheapest falsifier |
|---|---:|---:|---|---|
| θ (Branch A) | 3.3176672073940954 | .35 | the limit is the Lovász value; no closed form below θ | any certified f(C₇)<θ; any θ-ceiling failure |
| affine mixed-LM | 3.278704 | .05 | (L_int) ⇒ affineness ⇒ Θ=Θ_mix(1/2)²/θ; 3.278704 is the 3-pt Aitken estimate of Θ_mix(1/2) [E′ now proved] | (L_int) counterexample; all-d f(θ)<chord; only affineness+Aitken is killed by Θ_lo>3.278704 |
| new algebraic value | ∈(3.25884,3.30] | .20 | value of a new spectral point (finite SDP optimum), or an algebraic limit | find the point; compute its minimal polynomial |
| non-closed-form limit | — | .40 | limsup of a non-attained sequence; capacity of an infinite weighted family | an algebraic relation for Θ |

`[Conjecture] V1.` P(Θ algebraic)=.60 unconditional (θ .35 + other algebraic .25); conditional on B this is .38. The
only *named* competitor to θ is 3.278704: proof_architect's O1b proves (E′), so the chain is (L_int) ⇒ affineness ⇒
Θ=Θ_mix(1/2)²/θ, and 3.278704 is the 3-point Aitken estimate of Θ_mix(1/2) — not implied by affineness alone. I price
it .05 because (L_int) is on a cliff at d=7 (needs Ψ₇₆≥4026.3 vs best 3786.6) and Aitken is not a bound. No other
named algebraic number is in play (θ_w is a lower-bound landmark; 7^{3/5}=3.214096 is the linear-capacity conjecture).

`[Conjecture] V2.` If B, the gap is not a hair: θ−Θ≥.0177, i.e. Θ≤3.30, p=.75. The record's own deficit exponent
κ_d=−(1/d)log(α_d/θ^d) sits at .018190 (d=5), .018142 (d=10), .018069 (d=20), .017890 (d=700) — a plateau, not a
descent; no lower bound has reached 98.3% of θ. Falsifier: an explicit family with rate >3.30 (p=.25 by this bet);
equivalently Θ would have to land in (3.30,θ) — the window I treat as the less likely .25 tail.

## 3. The missing object: what a point below θ must look like

**Already forced** (Step-21 admissibility filter, `screen_candidates.py`; [Proved] from θ, W32.3, monotonicity).
For f∈Δ(𝒢) with x=f(C₇)<θ, c=f(C₅), y=f(C̄₇):
- x∈[Θ_lo,θ); c∈[√5,5/2]; y∈(7/x, min(c,7/3)]; hence **y>θ(C̄₇)=2.109916** and **xy>7** (strict complement surplus);
  y≤√5 if G1-tight. Window: x=Θ_lo→y∈(2.148003,2.236068]; x=3.30→(2.121212,2.236068]; x=3.31→(2.114804,2.236068].
- if c=√5: the W32.3 triple crossing Δ(7/3)>0, Δ(5/2)=0, Δ(3)=0, Δ(7/2)<0, and g_φ(12/5)>2.143594 if x<3.265544.
- no mean/interpolation of known points enters the window: a window point is a **new extreme point**; and it is
  not a Rényi ϑ_α (all ≥θ), nor a Schatten-p/Haemers/tensor point (3.5 or ≥θ).

`[Conjecture] S1.` A first window point will be **G1-tight** (c=√5; .60), carry **strict** complement surplus (y>7/x;
.55), and have x∈[3.26,3.30] (.60). Test: run any candidate through the filter (1 s). Falsifier: a certified window
point with c>√5 (kills the G1-tightness guess only; the window facts are [Proved] and cannot fail).

`[Conjecture] S2.` The first point will NOT be a limit of any fixed-level SDP family on the board (Delsarte/type-LP,
DNN mixed-LM, Las₂⁺, tracial NC, θ-ceiling): all of those are θ-tight at every level tested. It will be a genuinely
non-conic point. Falsifier: a limit <θ from one of them (L∞(Las₂⁺)<θ, L_NC<θ, Θ_mix(θ)<θ). Specific bets:
θ-ceiling holds at d=4 (.70), L_NC=θ (.70), L∞(Las₂⁺)=θ (.80), Θ_mix(θ)→θ (.60 given B).

`[Conjecture] S3.` Route distribution, conditional on B: new classical spectral point .20 · entanglement-assisted
point (O, Θ*) .20 · weighted-pentagon fixed-type gap .20 · unbounded-level SDP limit .15 · direct structural .25.
This is my answer to 'which route closes'. Favourite single object: the **entanglement-assisted** one — Li 2026 made
Θ*(C₇)≤O(C₇) a live sub-θ question for the first time, and the cheap Hermitian-fitting bounds (5.8→5.5) are not
certificates. My least favourite: another finite-level SDP.

`[Conjecture] S4.` A first point will be the value of an optimization whose dimension grows with n (a capacity-like
object), not a fixed finite SDP: every finite-level family tried lands on θ. Falsifier: an explicit finite-dimensional
optimization certifying a value <θ on an admissible pair (that would be a proof of B, so no complaint).

**If A: the witness checklist (from the record + O1–O4).** Any θ-achieving family must (i) have ρ_d=e^{−o(d)},
hence (conservation law) weighted Fourier mass on the ±3 modes →1; (ii) be non-keyed with cancellation (O2);
(iii) be aperiodic/growing-state (NonPerronBarrier; O3); (iv) evade every fixed-level SDP constraint (S2).
A candidate must pass all four; none known does. It cannot be a C₅-style finite witness (θ is irrational).
[Idea] An explicit Branch-A ansatz: a growing substitution whose 0-1 Fourier profiles approach the LP-optimal
±3 profile with ρ_d=e^{−o(d)}. If A, my rate guess is −log ρ_d between log d and n^{1/2} (p=.3); falsifier: an
A-proof with a slower rate.

## 4. The obstruction and the route

`[Conjecture] O1 — integrality, not inequality.` The gap is the integrality gap of the θ-tight Delsarte LP: every
convex consequence of 2-point (type) data gives exactly θ^d (Q-ψ is strength-blind to d=12; θ-ceiling d=2,3 [Numerical]), and
every tested semidefinite lift whose limit is θ stays θ. The missing statement is not a better inequality but a
realizability statement: the θ-optimal inner distribution has a rigid support profile (the ±3 face) that no 0-1 set
approaches at rate 1−o(1). A proof of B must fail on the relaxation (use a non-convex/nonlinear input). Falsifier:
any purely linear (LP) all-d strengthening that drops the Delsarte value.

`[Conjecture] O2 — the cancellation/closure obstruction.` [Proved] Fourier idempotence Ŝ∗Ŝ=7^d Ŝ; if supp(Ŝ) is
additively closed it is a subgroup, so S is a keyed code (union of cosets). Conjecture: the keyed family stays
strictly sub-θ (.70; best keyed d=4 105<108, d=5 343<367); every Branch-A family must be **non-keyed with genuine
cancellation**. I bet the keyed limit is Θ_lin=7^{3/5}=3.214096 (Conjecture L; .50), at most 3.24; falsifier: an
explicit keyed family with rate→θ. Missing object = a **cancellation design** on the θ-optimal (mixed ±1/±2/±3) difference-type profile.

`[Conjecture] O3 — global, growing state.` NonPerronBarrier (Lean) forces any θ-achieving family to be aperiodic or
growing-state; every bounded-block / transfer-matrix / product construction is capped below θ (product-fake lemma).
Prediction: the achieving family, if any, has state dimension growing with n; no fixed-gadget recursion beats ~3.26.
Falsifier: a finite-state or fixed-block construction →θ.

`[Conjecture] O4 — the true obstruction is the θ-face's arithmetic.` The ±3 concentration of the conservation law (a difference-type axis, not Fourier weight)
plus Galois balance over ℤ[ζ₇] leave no integer 0-1 spectrum at the θ-face; a proof should expose a positive
lower bound on the weighted Core-energy leakage from arithmetic (norms/conjugates), not from analysis. Falsifier:
a purely analytic (non-arithmetic) construction attaining θ.

## 5. Forecasts for the live sub-questions (price = my probability the call is right)

| # | question | call | p |
|---|---|---|---:|
| F1 | Tracial_NC(C₇⁴) > θ⁴=121.152193 (valid point or certificate) | yes | .65 |
| F2 | ILas₂(C₇³) | 33 | .55 |
| F3 | θ-ceiling at d=4 (scalar-profile & DNN) holds | yes | .70 |
| F4 | C(C₅;p*)=λ(C₅;p*) (weighted pentagon tight) | yes | .50 |
| F5 | O(C₇)<θ (full indefinite-S SDP) | no | .80 |
| F6 | mixed-LM affineness (θ↦log Θ_mix linear) | holds | .40 |
| F7 | tracial limit L_NC=θ | yes | .70 |
| F8 | L∞(Las₂⁺)=θ | yes | .80 |
| F9 | α(U_lowe_K6)=367 (bracket 367..370) | 367 | .45 |

F1: threshold θ⁴=121.152193; best valid point 121.130202, SCS heuristic 121.234920 (above). F1='yes' also kills the
tracial route. F4='yes' ⇒ Θ≥3.25891023, a +6.95e−5 lower-bound gain (not a solution). F5='no' is my anti-bet on the
cheapest live shot (cheap Hermitian fits are 5.5–5.8≫θ; O is not known to help on cycles). F2: 33 means ILas₂=α(C₇³);
34 keeps the door open. F3 costs one 35-type eigenmatrix; if it fails the scalar-profile route opens.

## 6. Cheapest decisive tests (information per hour)

1. **Li O(C₇) indefinite-S SDP (7×7):** a feasible (S,{Q_g}) with ratio<θ is a complete proof of B (p=.20).
2. **TN4 validity push:** raise the valid feasible point above 121.152193 (or certify ≤). Decides F1.
3. **θ-ceiling d=4** via the 35-type eigenmatrix (Round-6 L7): confirms/refutes the meta-pattern behind O1/F3.
4. **ILas₂(C₇³)∈{33,34}** (integer program on 406 orbit moments): the first nonlinear integrality door.
5. **Weighted-pentagon type gap at P*:** C(C₅;p*) vs λ (small LP). Strict gap ⇒ B via Thm D2; equality ⇒ Θ≥3.25891023.
6. **Window screen** any candidate f through `screen_candidates.py`: 1 s, mandatory before believing a drop.
7. **α(U_lowe_K6)≥368** CP-SAT (bracket 367..370): only 368–370 could beat C23; lower-bound only.

## 7. Cross-pollination

Read `../combinatorics_architect/README.md` (20:49; they also read this memo and cite O1/O4/W10). Their new data:
exact optima are NOT quasirandom in the linear-character sense — a **Bragg peak**: an affine hyperplane carries
0.295–0.40 of S (random null .16–.22), top |Ŝ(ℓ)|/|S|=.674 (d=5), .685 (d=4), at the best hyperplane normal; nested
hyperplane flags exist; #maximising-lines (1 vs 2) recovers the 588/392 class split. Two fusions:
- **AMR × O1.** Their affine-marginal realism is a non-convex, non-coordinate necessary condition — exactly the kind
  of input O1 says Branch B needs (a direction not fixed by D7≀Sn symmetry; invisible to every type-LP).
  **Fused [Conjecture] S5:** every S⊂C₇^d with |S|/θ^d≥.9 has some ℓ≠0 with |Ŝ(ℓ)|≥.5|S| (data .674/.685).
  Falsifier: a near-optimal S with max_ℓ |Ŝ(ℓ)|/|S|<.3. A concrete candidate for the missing non-LP inequality.
- **Bragg × O4/O2.** The ±3 face is a *difference-type* axis; their character Hamming-weight distribution
  (wt4 .513, wt5 .412 at d=5) is another axis — no conflict. But it sharpens O2/O4: a cancellation design must
  accommodate a mixed-support character spike, not only low-weight ±3 mass; and the d=7 optimum is block-like
  (best ℓ weight-2), i.e. gluing artefact, so any AMR law must be stated for genuinely new families. Their
  proposed `number_theorist` pairing (Gauss-sum valuation of the top |Ŝ(ℓ)|) is the natural next read.

Second memo read: **`algebraic_geometer`** (20:50; also cross-read this memo). Its θ-rank τ(C₇^n)=min Lasserre level
exact, with lemma AG-1: τ(C₇^n)≤T on an infinite subsequence ⇒ Θ=L_T. With my F8 (L_T=θ) this gives a concrete
target: **if Θ<θ then τ(C₇^n)→∞** (solve τ(3), τ(4), …); its flat-extension defect is the determinantal form of my
O1 'integrality, not inequality'. It agrees with F5 (their p≈.15), and its AG-1 corroborates the route mix: a B
proof cannot be a bounded-θ-rank argument. Its AG-3 also restates O(C₇) as an indefinite-projection variety
(rank-one d=7 without symmetry first) — a sharper trial design than the generic indefinite-S SDP.

Third memo read: **`proof_architect`** (20:50; also read this memo). Back-correction accepted: my §2 line 'any
Θ_lo>3.278704 kills affineness' was invalid — only affineness + exact Aitken is killed. They prove (E′) unconditionally
(so (L_int) alone ⇒ affineness) and show (L_int) is back on a cliff at d=7 (needs Ψ₇₆≥4026.3 vs 3786.6). §2 is
fixed accordingly, and I adopt the (L_int)-alone wording. They agree O(C₇)<θ is the cheapest decisive shot and that
the θ-ceiling is a no-go; their block trace-norm O(C₇) ansatz is identically 7 (dead), so the live O(C₇) trial is
non-orthogonal Q_g / factorised block fitting.

## 8. Honest caveats

- Every 'p=' above is a personal bet, not a derived probability. The most uncertain is W3: P(a construction beats
  3.30)=.25, and that single number would flip my value view more than any other.
- [Proved]/[Numerical] facts are cited from the record; the only new arithmetic here is `value_suspects.py`.
- Archive checks before writing: 'exact value conjectured C7 capacity theta', 'asymptotic spectrum point below
  theta', 'conjecture strict inequality Lovasz theta C7', 'theta ceiling conjecture all d scalar profile',
  'keyed family cannot reach theta nonkeyed cancellation', 'rate of convergence deficit rho_d', 'affineness
  falsifier 3.278704 Theta_mix'. Nearest prior conjectures: Step-20 `00_BRIEF.md` §1 (Branch A/B); Step-21
  `spectral_synth` §1 (admissibility); Step-27 universes. No prior Step-23 conjecturer memo exists.
- No commits; wrote only under `step23_convocation/conjecturer/` (README, value_suspects.py/.json).

## 9. Source map

- θ / window: Step-20 `00_BRIEF.md` §1; Step-21 `spectral_synth/README.md` §1.2–1.3; `screen_candidates.py`.
- record, deficit table: `PROBLEM_ANATOMY_PHYSICS.md:22`; WORKING_STATE d=700; `value_suspects.py` here.
- θ_w: `socratic_step19_blackboard/blackboard/r3_pentagon_reduction_digest.md`; STEP21_SYNTHESIS §1.5.
- affine 3.278704: `wave1/spectral_architect/ROUND5_NOTE.md` §0(c), §3. TN4: `wave1/rep_tracial_quantum/ROUND7_TRAcial.md`.
- θ-ceiling/DNN: ROUND5_SYNTHESIS §0.1; round6 `cross_theory` CT-A. ILas₂: round6 `archive_synth` L2; α(U_lowe_K6): L1.
- O(C₇): round6 `wildcard2` W6-1. Keyed/cancellation: STEP21 `construct_synth` M1/M3.
- NonPerron / 7-8 jamming / conservation: Step-20 `03_BRANCH_A_BRIEF.md`; discovery_v5 §4.1. Q-ψ: STEP21_SYNTHESIS.
