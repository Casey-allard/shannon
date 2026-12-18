# Socratic Step 22 — The Grand Blackboard: dispatch plan for a large expert team to decide Θ(C₇)

**Status:** ready to dispatch. **Anchor:** `origin/main` = `3276242` (2026-12-16, Step 21 committed). **Campaign dir:** `research/06_socratic_steps/socratic_step22_grand_blackboard/`.
**Companion files:** `EXTERNAL_FRONTIER_AUDIT.md` (late-2026 OpenAI/Anthropic scan), `PROBLEM_ANATOMY_PHYSICS.md` (first-principles meaning in physics and other sciences). Previous state: `../socratic_step21_breakthrough/STEP21_SYNTHESIS.md`.

> **The goal is the exact value of Θ(C₇).** Every seat, every round, every test exists to move toward Θ(C₇) = ϑ(C₇) or Θ(C₇) < ϑ(C₇). There are **no arbitrary time/cutoff limits**: a branch ends only when a proof, a counterexample, or a genuine duplication closes it. We do not stop because a route gets hard; we change assumptions and return from a new direction.

---

## 0. The decision situation in eight lines

- **Corridor (unchanged):** `3.258840066218353 ≤ Θ(C₇) ≤ ϑ = 3.3176672073940954` (Lean), audited `3.258840754746108517194270523056 < Θ(C₇)` (d=700 C23). Both branches open.
- **Step 20:** a proof of Θ < ϑ has only **two faces** — (I) a new asymptotic-spectrum point f with f(C₇) < ϑ, or (II) an n-uniform level-≥2 SDP analysis beating the LP rate. Every known spectral point has f(C₇) ≥ ϑ.
- **Step 21 closures:** Q-Ψ **strength-blind** for d=1..12 (no Delsarte-level MR lever; exact Farkas at boundary); char-7 D1 n=3 **negative**; keyed-coset OA construction **negative** at d≤5; spectral candidates screened; no new theorem decides Θ.
- **Step 21 survivors:** weighted-pentagon fixed-type gap (S1); strength-blind OA blueprint without a construction; Face II level-3 data but no n-uniform ansatz and G27 control blocked; tracial n=4 (S2), mixed Lovász–Motzkin (S3); char-7 7-integrality check; α(U_lowe_K6) unresolved (evidence 367).
- **The literature frontier did not move** (no sub-ϑ claim in 2026).
- **But the 2026 AI-math wave is huge:** OpenAI's *Ten Advances* (Aug 1) includes a new n-uniform coding bound (moving-subspace/representation graphs) improving MRRW, plus sphere-packing Fourier sign-uncertainty; the OpenAI repo has 752 manuscripts/380 families through Dec 14; Anthropic/Alpöge produced 41 Lean-verified number-theory theorems (Dec 7–16), RH and Euler/Navier–Stokes blowup claims (Nov 20 / Sep 14). The repo's cycle-16 review already tried some OpenAI imports (and closed specific variants); the late wave and several deeper translations are **untried**.
- **The operating conclusion:** we need a permanent, adversarial, cross-pollinating theory court that keeps the goal fixed and attacks the two faces from many independent directions. This document is its charter.

---

## 1. Design principles

1. **Goal primacy.** Every hypothesis card must answer in three lines: *If this is true, how do we get from it to Θ(C₇) exactly?* If the answer is "it is interesting", it is a side note, not a seat.
2. **Break assumptions, not just methods.** Every proposal names the hidden assumption of the previous attempts that it breaks (e.g. "constant degree", "product compatibility", "submodularity", "finite certificate", "phase-blindness", "local projection dilution", "monotone convexity"). The Assumption Ledger is the real map of the battlefield.
3. **Prior-art honesty.** archive_search + LEAD_READ_NOTES + git log before calling anything new. Prior hits are diagnostic (which assumption died), never a ban. Every card carries a novelty column.
4. **Calibrate every claim.** W32.3 complement-sacrifice window; C5 gate G1 (linear and keyed-flat C₅⁴); G27 positive control (≤7, not 9); G0/A38-3 nulls. A candidate that over-kills C₅ is dead.
5. **Adversarial certification.** No seat grades its own claim. Red Team tries to kill it; Calibration Marshal reruns it; an independent code path must reproduce numerics; a Lean proof (or exact certificate) is the gold standard.
6. **Cross-pollination is mandated, not encouraged.** Round 2 requires every chair to attack at least two other cards and to propose at least one fusion of two other chairs' ideas. A seat that only repeats its own Round-1 card is not promoted.
7. **No arbitrary caps / no quit language.** No "stop after X hours", no "at most Y candidates", no "if this fails, give up". Difficulty is not evidence against a route; a proof or counterexample is.
8. **Compute is there to be used.** wick has 32 cores / 59 GB RAM / 1.4 TB NVMe; the RTX 4090 is currently used by an unrelated UOR job. CPU rooms can run; if the GPU frees, we plan to use it. Small tests first, but no artificial small-test ceiling.
9. **Write everything down.** The ledger (not any seat's context) is the campaign's memory. No result is real until it is in the ledger and, if it matters, in `memory/WORKING_STATE.md`.

---

## 2. The venue — a Grand Blackboard with ledgers

All in `research/06_socratic_steps/socratic_step22_grand_blackboard/`:

| file | owner | content |
|---|---|---|
| `BLACKBOARD.md` | Blackboard Secretary | the living front page: current 5 best paths, arguments, open contestations, next test |
| `HYPOTHESIS_LEDGER.md` | Secretary + all | one row per hypothesis card H22-###, state: raised → sharpened → tested → surviving/refuted → promoted |
| `ASSUMPTION_LEDGER.md` | all | every shared assumption used by any argument ("all known spectral points ≥ϑ", "any fixed-level relaxation limits to ϑ", "finite certificates cannot decide", "the optimum is a product of 5-D cores", ...), with who might break it |
| `KILL_LEDGER.md` | Red Team | refuted branches + exact reason + the hidden assumption that actually failed |
| `NOVELTY_REGISTER.md` | Secretary | for every claimed new idea: nearest prior result, archive query, verdict new/re-derivation |
| `ROUND_<k>_SYNTHESIS.md` | Lead | after every round: scores, decisions, next assignments |
| `STEP22_REPORT.md` | Lead | final reconciliation: what was found, what was closed, what survives |

**Hypothesis card (mandatory fields)**

```
H22-### <short name>                        Owner: <seat>     State: raised
Claim (exact, one sentence):
Type: [new spectral point | n-uniform bound | construction | structural lemma | exact computation]
Assumption broken: <which hidden assumption of prior attempts>
Nearest prior (path:line or citation):
Why not sealed: <which seal family it escapes and how>
Path to Θ(C₇): <if true, the 3-line route to Θ<ϑ or Θ=ϑ>
First test: <exact finite computation / inequality / counterexample; success & kill criteria>
Calibration: W32.3 / G1 / G27 / G0 — <expected values / what would fail>
Cost estimate / compute needed:
```

**Score (1–5 each, set by Red Team + Lead after Round 2)**
*decision leverage*: could this decide Θ? · *assumption escape*: genuinely breaks a listed assumption? · *precision/testability*: exact statement + decisive first test? · *calibration fit*: passes the quartet? · *novelty*: not in the ledger? · *feasibility*: can we compute/test it now?
Promotion rule: any card scoring ≥4 average on leverage+escape+precision goes to a deep dive. The rest gets a precise kill reason, not silence.

---

## 3. The Court — seats and charters

The "large team" is a **roster of ~30 roles**, executed in waves. In this harness, up to 8 subagents run concurrently; a wave is 6–8 seats for one full sitting. Seats are not one-shot: a promoted chair keeps its brief across rounds. (No role is a full-time blocker; command roles are held by the Lead or an assigned deputy.)

### 3.1 Command and court officers

| seat | role | duties |
|---|---|---|
| **C0 Chief Reasoner** | Lead | owns the goal, the plan, final synthesis; argues with everyone; makes the call on promotion; never delegates the goal. |
| **C1 Blackboard Secretary** | integrator | maintains BLACKBOARD, HYPOTHESIS_LEDGER, NOVELTY_REGISTER; turns raw memos into cards; keeps the one-screen state; writes ROUND synthesis with lead. |
| **C2 Lord Red Team** | adversary | attacks every card against the seal map; hunts counterexamples, duplicate claims and hidden assumptions; owns KILL_LEDGER; has veto on "we already tried this". |
| **C3 Calibration Marshal** | referee | runs the quartet on every candidate functional; designs controls; insists on dual-solver / exact certificates; independent zero-shared-code replay. |
| **C4 Formalizer** | Lean 4 | promotes only zero-sorry candidates into isolated ShannonC7 modules; axiom audit; no overclaim. |
| **C5 Scout** | literature/intel | daily scan (OpenAI, Anthropic, arXiv, other 2025–26) → translates mechanisms to Θ(C₇), maintains the import list. |
| **C6 Compute Marshal** | systems | wick resources, jobs, cancellation, reproducible logs, no leaked binaries; keeps the FTS index fresh. |

### 3.2 The six Schools (core mathematical faculty)

Each School has 3–4 chairs. Chairs from different schools are deliberately given overlapping "seed asks" so they meet in the middle.

**School I — Asymptotic spectrum, tensor geometry, duality**
- **I-1 Spectral Point Smith.** Build a normalised, monotone, ⊔-additive, ⊠-multiplicative f with f(C₇)<ϑ; use the admissibility window (x∈[3.2588,ϑ), y∈(7/x,7/3], c≥√5) as filter; test every candidate on C5/G27/C7⊠C̄7.
- **I-2 Euclidean Tensor Price chair.** Translate the Nov-24 "Euclidean geometry in the asymptotic spectrum of tensors" (Euclidean prices, CAT(0), sunflowers) into a graph-spectrum point; compute on C₇, C₅, G₂₇; check W32.3.
- **I-3 Convex-Corner / Entropy chair.** Vrana's convex-corner functor: search low-dimensional corner families; entropy / information inequalities as a route to a corner whose f(C₇) lies in the window.
- **I-4 Spectrum Duality chair.** Non-monotone polynomial inequalities (Wigderson–Zuiddam §9), spectral interval structure, spectrum distance; is a "new point" constructible as an infimum/limit of known ones? (No mixtures — that collapses.)

**School II — Coding theory, Delsarte, association schemes**
- **II-1 Type-LP / beyond-LP chair.** Q-ψ was strength-blind at LP level; add **idempotence Cauchy–Schwarz** (Ŝ∗Ŝ=7^d Ŝ) and the 2026 **exact-size integrality/capacity cuts** (Tseng–Yu 2612.18146); test whether the value drops at d≤8.
- **II-2 Moving-Subspace / Honeycomb chair.** Import OpenAI *Ten Advances* Ch.2 (moving stabilizer subspaces, representation graphs) and the 2026 honeycomb hierarchy (Gay–Jerónimo–Liu 2608.20287) to the `(D₇≀S_n,S_n)` non-strong Gelfand pair; matrix-valued transitions are the untried part.
- **II-3 OA & Algebraic Construction chair.** Grow-strength OAs; q=7 Kerdock/Gray/AG codes; keyed coset-OA; designs in the C₇ association scheme; must beat 367/108/33 small records first.
- **II-4 Metric / Non-linear Code chair.** C₇^d as Chebyshev/Lee-metric codes; classical coding constructions, lifting, shortening, exact-size bounds.

**School III — Extremal and additive combinatorics**
- **III-1 Containers / hypergraph-removal chair.** Hypergraph containers, dependent random choice, transference; can any give sub-ϑ rate for the C₇ strong-power graph?
- **III-2 Polynomial method / tensor rank chair.** Polynomial method, slice/partition rank, Strassen support functionals — only where a new non-⊗-stable invariant is proposed (all standard ones are sealed).
- **III-3 Additive combinatorics chair.** Bohr sets, sum-free/skew sets, sumsets, PFR, sunflowers (2026 exponential sunflower bound), dissociated sets; combine with the Π/phase structure on ℤ₇^n.
- **III-4 Flag algebras / graph limits chair.** Finite flag-algebra SDPs; limits of C₇^n; flag-algebraic inequalities; whether any n-uniform flag-algebra family can outrun Delsarte.

**School IV — Geometry of numbers, packing, harmonic analysis**
- **IV-1 Lattice / L∞ torus packing chair.** Discrete Z₇^n Chebyshev packings, continuous (R/3.5Z)^n, lattice-free packings, 6D 1,092 record, higher-dimensional constructions, Keller-type periodic-tiling ideas.
- **IV-2 Fourier sign-uncertainty / Cohn–Elkies chair.** The 2026 sharp Fourier certificates and sign-uncertainty results; can a Fourier positivity certificate for the torus packing beat ϑ, or prove a strict obstruction?
- **IV-3 Harmonic analysis / restriction chair.** Kakeya/local smoothing/restriction estimates; uncertainty principles; Chebotarev support floor; new Fourier-support inequalities for Ŝ.
- **IV-4 Ehret / lattice-points chair.** Ehrhart volume, nearest-vector and lattice-count methods; exact enumerations.

**School V — Statistical physics, probability, optimization**
- **V-1 Hard-core lattice gas chair.** Θ(C₇) as high-activity limit of the hard-core partition function; phase transition, Lee–Yang zeros, free energy, planted models, low-temperature expansion.
- **V-2 Spin-glass / cavity chair.** Replica/cavity/AMP predictions; whether random CSP heuristics or replica symmetry breaking explain the 367/108 plateau or suggest a construction.
- **V-3 Entropy / large deviations chair.** Shearer, Han, submodularity, entropy method; the entropy reading of MR and OA strength; new entropic inequalities at growing block size.
- **V-4 SDP / SOS hierarchies chair.** Lasserre, theta bodies, sum-of-squares asymptotics; the level-3 Face-II structure; representation reduction; can an n-uniform family be constructed?

**School VI — Algebra, representation theory, quantum information**
- **VI-1 Wreath-representation chair.** Representation theory of D₇≀S_n / S_n≀D₇, Gelfand pairs, multiplicity, zonal spherical functions; matrix-valued transitions; exact decomposition of the moment matrices.
- **VI-2 Tracial / operator-algebra chair.** Tracial capacity Θ_tr, fixed-level tracial SDP, operator systems, noncommutative geometry; tracial n=4.
- **VI-3 Quantum capacity chair.** Entanglement-assisted capacity Θ*, quantum independence, nonlocal games, θ_α (all ≥ϑ), quantum graph parameters; any new quantum point that could beat ϑ on C7.
- **VI-4 Arithmetic / Galois chair.** det(B₇)=2, cyclotomic units, p-adic valuation / height / Galois invariants, arithmetic tensor geometry; the 7-integrality check of the Step-1 certificate.

**School VII — Wildcards and external methods**
- **VII-1 External Breakthrough Translator.** Maintains the 2025–26 OpenAI/Anthropic/other frontier audit → import list; one new transferable technique per round.
- **VII-2 The Wildcard.** No portfolio; must propose one genuinely out-of-field mechanism per round (dynamical systems, QFT, biology, information geometry, ...); the Red Team tries to kill it.
- **VII-3 The Devil's Advocate.** Argues the *opposite* branch (if the court leans Θ<ϑ, builds the best case for Θ=ϑ and vice versa); also maintains "what would make me change my mind".

---

## 4. External frontier audit — what may be importable (summary; details in EXTERNAL_FRONTIER_AUDIT.md)

**Already audited in the repo** (`research/01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md` + scoreboard): OpenAI *Ten Advances* (Aug 1, 2026) and the OpenAI math repo through Nov 24 — Euclidean tensor geometry F379, moving-subspace Ch. 2, F095 hyperbolicity cones, F107 9/4 matrix multiplication, F119, F266, F172, F126 etc. Cycle 16 closed several *specific* variants (e.g. the scalar 2-point / finite-level 3-point LS₁ SDPs on (D₇≀Sₙ,Sₙ), orthogonal moving-subspace ratio D/d_E ≥ θ in that formulation, `𝕊^N` hyperbolicity cones, F379 clique gates). Do not rerun these.

**New / not yet imported (audit to complete in EXTERNAL_FRONTIER_AUDIT.md):**
- **Anthropic (2026):** 41 Lean statements announced Dec 7 (abc, effective Roth/Mordell, Vojta, Bombieri–Lang, Zilber–Pink, Fueter–Pólya, Lang–Silverman, Skolem decidability, ...); independent Lean verification (Sutherland) Dec 12–16; RH/GRH claim Nov 20; 3D Euler finite-time blowup (Buckmaster–Alpöge–Coiculescu, Sep 14) and companions.
- **OpenAI late 2026:** Dec 12 (12 manuscripts: 8 transcendence, 3 Diophantine — abc/Vojta/Zilber–Pink, 1 Extended RH for Dedekind zeta), Dec 14 Beal / Erdős–Mollin–Walsh, Dec 4 exotic 4-spheres; and the full 752-manuscript/380-family openai/math repo.
- **Potentially relevant already-listed items to revisit deeply:** Euclidean tensor prices (Nov 24), exponential sunflower bound (Nov 24), local smoothing / Kakeya (Oct 26), sharp Fourier certificate for planar circle packing (Sep 23), "Euclidean capacity propagation and Fourier restriction to the sphere" (Sep 24), hyperbolicity cones without SDP lifts (Oct 5), exact-size code bounds / MRRW improvements / honeycomb (2025–26 coding-theory wave).

**Import hypotheses to seed (from `EXTERNAL_FRONTIER_AUDIT.md` §3; all [Idea], ranked there):**

- **I1 — valuation-weighted ("Smith–Haemers") spectral point.** Arithmetic tensor geometry / adelic comparison: replace rank by `P_λ(T)=log Σ_j |d_j|_p^{−λ}` (Smith factors), interpolating rank_Q (λ→0) to rank_Fp (λ→∞); a genuinely new candidate spectral point. First test: Smith normal form of the C₇ fitting matrix; scan p∈{2,3,5,7}, λ; must give √5 on C5, ≤7 on G27, fit W32.3 window.
- **I2 — Stepanov–Bombieri multiplicity + tensor rank increase** (the ERH/Dedekind proof architecture, Dec 12). Not a relaxation and not a degree bound. First test: on F₇^d (d=2,3; α=10,33) build the smallest Bombieri pair from the independence relation; can it beat Delsarte?
- **I3 — adelic product-formula ledger.** Couple an archimedean spectral value with p-adic/Smith data via Σ loss ≤ λ h∞. First test: an integral C₇ fitting matrix; compute h∞ and local Smith values; try the 2-place (θ, H_f^{F7}) version first.
- **I4 — two-error rank stability → quantitative approximate packing.** Apply the arithmetic-tensor-geometry Thm 1.1 (norm + divisibility error) to near-extremal sets. First: flattening/wire defect of the optimal 10/33/108/367 sets vs the theorem bound; must beat random null.
- **I5 — effective sum–product (Erdős–Szemerédi) as nonlinear constraint.** Needs the finite-field effective form (not the number-field statement). First: |S+S|, |S·S| for the 33-set and 367-set (minutes).
- **I6 — auxiliary-PDE Fourier method (local smoothing, Oct 26).** A multi-scale inequality rather than a 2-point statistic. First: discrete d=1 analogue on Z₇; must not collapse to Parseval; then d=2,3 against α=10,33; C5 gate.
- **I7 — quadratic-form rank from first/second moments** (Anthropic ζ-zero 67.25%, Aug). Non-diagonal quadratic-form rank certificate. First: formulate on C₇² in the D₇≀S₂ commutant; can it beat level-2 and pass C5²/G27?
- **I8 — Hadamard constructions → OA/keyed-coset.** 12 new Hadamard orders (Anthropic). Test whether one yields an OA/d=4 keyed code >105 or a nonlinear OA of strength≥2 over Z7.
- **Already-seeded 2025–26 coding-theory imports:** moving-subspace / representation-graph (matrix-valued for the non-strong D₇≀Sₙ pair); honeycomb hierarchy (Gay–Jerónimo–Liu 2608.20287); exact-size integrality/capacity cuts (Tseng–Yu 2612.18146); Fourier sign-uncertainty / sharp Fourier certificates; sunflower bound; hyperbolicity cones beyond the closed 𝕊^N cases; Ehrhart/nearest-vector lattice tools.

**What not to do:** rerun Q-ψ grid (closed); rerun the closed cycle-16 OpenAI variants; chase sub-C23 finite trophies; re-derive the Galois obstruction; any fixed-level Las₂/void-SOS; the ≥10-day [13,8]₇ DFS; any "spectral point fishing" without a functional.

---

## 5. The seeded attack board (what chairs argue first)

Start from Step 21's surviving fronts (step21 synthesis §3):

| id | question | state after Step 21 | natural owners |
|---|---|---|---|
| **A** | weighted-pentagon fixed-type gap C(C5,p*)<λ(C5,p*) → Θ(C7)<ϑ via Thm D2; first test type-refined fractional Haemers / D5≀Sₙ type LP at n=2,3; P* data | open, highest-priority candidate | I-1/I-3/II-1 |
| **B** | strength-blind OA blueprint: add idempotence Cauchy–Schwarz and exact-size cuts to Q-ψ; OA constructions; low-weight mass collapse observed | open, no construction | II-1, II-3, III-3 |
| **C** | Face II level-3: n-uniform non-product SDP; honeycomb/moving-subspace; G27 control reduction | open, control-blocked | II-2, VI-1, V-4 |
| **D** | tracial n=4 (Tracial_NC roots 3.000, 3.2096, 3.2786; Aitken 3.3126 ∈ [Θ_lo,ϑ)) | open, missing datum | VI-2, V-4 |
| **E** | mixed Lovász–Motzkin Θ_mix(θ): Θ<ϑ ⇔ ∃θ Θ_mix(θ)<ϑ; "is θ↦log Θ_mix(θ) affine?" | untouched | I-4, V-4 |
| **F** | char-7 7-integrality of Step-1 certificate; other exceptional primes | n=3 char-7 negative | VI-4 |
| **G** | α(U_lowe_K6) exact (and K7/K8); CP-SAT running; if 368-set then corridor moves | unresolved, evidence 367 | VI-1 / compute |
| **H** | external imports from §4 (moving-subspace, honeycomb, Euclidean prices, Fourier sign-uncertainty, ...) | untested or partly closed | VII-1 + all |
| **I** | wildcard / cross-field hypotheses | open | VII-2 |

Cross-pollination pairings to force in Round 2 (examples):
- **A × I**: weighted pentagon ↔ new spectral point (Vrana refinement/theory).
- **B × II-2**: strength-blind OA profile ↔ moving-subspace/honeycomb.
- **C × VI-1**: level-3 SDP ↔ wreath representation decomposition.
- **D × V-4**: tracial capacity ↔ level-3/Lasserre hierarchy.
- **IV-2 × V-1**: Fourier certificates ↔ hard-core gas Lee–Yang.
- **VII-1 × any**: e.g. Euclidean prices ↔ weighted pentagon; sunflowers ↔ OA; local smoothing ↔ support floor.

**Assumption ledger (first entries; all must be attacked):**
- "All known spectral points have f(C₇)≥ϑ" (only about the known list).
- "The Delsarte/type-LP level is the LP limit; any stricter condition must be nonlinear" (Q-ψ; could fail at higher level).
- "Any finite certificate either restates AR or is a spectral point" (Σ-7; only about assembled certificates).
- "Fixed-level Las₂/void-SOS are retired" (true; but a genuinely different growing-level object may not be).
- "The record's list of known spectral points is exhaustive" (not proven).
- "C₇^n optima are asymptotically OA-like" (empirical only; could be the opening).
- "Every construction found is a product of 5-D cores" (structural, not a theorem).


**Physics-native seed hypotheses (from `PROBLEM_ANATOMY_PHYSICS.md` §4; all [Idea]):**

- **H1 — two-replica 1RSB with a type-overlap kernel + annealed–quenched bridge.** Break the one-body Guerra sign obstruction. First test: annealed–quenched gap at n=2 (49-dim Gaussian); type-overlap PSD from the 980 optimal C7² codes; C5 gate.
- **H2 — twisted (orbifold) thermodynamics on the C₁₄→C₇ double cover.** First test computed: R₁=0.9976, R₂=2.68×10⁻¹³, I(C₁₄^⊠2,1)=1.2038×10²⁵ — the naive counting twist-ratio is **killed** (not a smooth exponential; limit +0.4176); only a structural twisted-SDP version survives.
- **H3 — real-space RG / block decimation on the 7-state boundary (k=2: 49 states).** Does decimation generate ±2/±3 couplings? First test: one decimation step from W_s; does the RG eigenvalue predict the 0.01789 gap? C5 vs C7 must differ.
- **H4 — nonlinear entropy-power (SDPI) inequality on the full-support W_{s₀} kernel.** First: evaluate on the exact d=2 optimiser; equality on C5; kill on conic walls.
- **H5 — 6-body (level-3) pseudo-calibration / three-body effective interactions.** First: D₇≀S₃ level-3 at n=3 + symmetry-reduced G27 control.
- **H6 — growing-degree (deg=cn) adaptive Positivstellensatz / Alon–Tarsi.** First: degree-4/6 symmetric Positivstellensatz on C7²/C7³ with the Boolean ideal.
- **H7 — unsynchronized all-axis 7-loop holonomy (discrete gauge flux).** First: holonomy profile on d=2,3 optima + d=4,5 champions; a violation of 0.3647 would disprove Θ=ϑ.

**The physics diagnosis in one line:** every sealed mechanism is a functional of finitely many local marginals, in a linear/conic cone, of a tree or periodic ansatz; a winning mechanism must break **integrality, globality, nonlinearity, aperiodicity** (and be complement-asymmetric under W32.3).

---

## 6. Campaign rhythm (rounds, no deadlines)

- **Round 0 — Recon & brief.** This plan, EXTERNAL_FRONTIER_AUDIT, PROBLEM_ANATOMY. Everyone reads the 1-page base brief and the ledger.
- **Round 1 — Hypothesis storm (independent).** 8–10 chairs, no chat before writing: each writes 1–2 cards (mandatory template) from its school plus one cross-school seed.
- **Round 2 — Cross-pollination court.** All cards posted; every chair writes ≥2 attacks and ≥1 fusion (new mechanism formed from ≥2 others' cards). A *Fusion Court* of 3 chairs reads all pairs and proposes combined mechanisms.
- **Round 3 — Adversarial sift & scoring.** Red Team + Calibration Marshal + Lead score cards; KILL_LEDGER written; select 2–4 deep-dive prongs. No clock cutoff.
- **Round 4 — Deep dives & probes.** Each selected prong gets a taskforce: exact statement, smallest decisive test, computation, attempt at all-n theorem; **dual-solver / zero-shared-code** certification; then blackboard re-convene.
- **Loop 2–4.** A surprise (positive or negative) resets the ranking. Every round writes a ROUND synthesis and updates state.
- **Escalation:** if a prong yields a theorem/certificate → Lean/Formalization, then the corridor claim is re-checked; if it dies, its hidden assumption goes into the KILL_LEDGER so the team does not return to it.
- **Always-on:** Scout (external), Secretary (ledger), Red Team (duplication), Calibration; background compute jobs may run across rounds.

---

## 7. First dispatch (ready now; 1 sitting)

**Wave 0 (done):** external-audit + physics-anatomy → `EXTERNAL_FRONTIER_AUDIT.md`, `PROBLEM_ANATOMY_PHYSICS.md`.
**Wave 1 — the first Grand Blackboard (8 seats, chosen for maximal diversity):**

| # | seat | first assignment (deliverable: 1–2 hypothesis cards) |
|---|---|---|
| 1 | **Spectral-point architect** (I-1/I-4) | Window filter; try one new spectral point: Euclidean-price functional and/or weighted-pentagon/type-adaptive corner. |
| 2 | **Coding-hierarchy architect** (II-2) | Moving-subspace + honeycomb to D₇≀Sₙ; first calculation at C₇²; is matrix-valued transition the missing thing? |
| 3 | **Type-LP beyond-LP architect** (II-1) | Add idempotence Cauchy–Schwarz and exact-size integrality/capacity cuts; run d≤8; does the value move? |
| 4 | **Geometry/Fourier chair** (IV-2/IV-3) | Import 2026 Fourier sign-uncertainty / local smoothing into the torus packing; new Fourier certificate/inequality. |
| 5 | **Statistical physicist** (V-1/V-2) | Hard-core / spin-glass reading: new order parameter or phase-transition mechanism; concrete test. |
| 6 | **Representation / tracial / quantum chair** (VI-1/VI-2/VI-3) | Wreath decomposition of the level-3 moment matrix; tracial n=4; any new quantum point? |
| 7 | **Extremal / additive combinatorist** (III-1/III-3) | Containers/sunflowers/union-closed: a mechanism not in the seal map; first test. |
| 8 | **Wildcard / external translator** (VII-1/VII-2) | One out-of-field mechanism + one external-transplant; must pass the assumption-escape criterion. |

Each first assignment ends in a template card + a short "what would make me abandon it" line. Then Round 2 (cross-pollination) starts.

---

## 8. Evaluation: what counts as a win

- **Ceiling outcome:** a proof of Θ(C₇) < ϑ(C₇) or Θ(C₇) = ϑ(C₇) (any valid route).
- **High-value intermediate:** a new asymptotic-spectrum point (f(C₇)<ϑ, f(C₅)=√5, f(G₂₇)≤7, W32.3 window) or an n-uniform SDP family with limsup <ϑ (G₂₇ control ≤7); a certified 368-set (moves corridor to 3.2600); a proved linear/weighted-pentagon/T4-DenseV step; a new exact finite α; a formal new theorem that kills a live assumption.
- **Not enough by itself:** restating a seal; a finite-n improvement that does not change the rate; another unverified numerical omen; another survey.
- **Rule:** any number carried to the board is either exact, dual-certified, or explicitly labelled [Numerical].

---

## 9. Resources & logistics

- **wick:** 32 cores, 59 GB RAM, 1.4 TB NVMe; GPU busy (unrelated UOR job) → CPU now, GPU only if free. Use `/home/callard/shannon/.venv/bin/python` (py3.12; numpy/scipy/sympy/cvxpy/highspy/ortools). Keep large files off `/tmp` (use /mnt/nvme2tb or scratch).
- **Repo:** `/home/callard/shannon` at `3276242`; FTS5 index at `memory/ARCHIVE_INDEX.sqlite` (4,756 files / 82,017 chunks); use `scripts/archive_search.py` before any claim.
- **Team capacity:** 8 concurrent agents; a wave is 6–8 seats; the full 30-seat roster runs across waves. Each seat writes its own dir; no commits from seats; Lead commits the round.
- **Discipline:** `CUDA_VISIBLE_DEVICES=""` unless GPU clears; no leaked ELF binaries; progress logs `flush=True`; no silent arbitrary kill-gates; every job has a name and a log.
- **Truth anchors:** `memory/WORKING_STATE.md`; `docs/OPEN_PROBLEMS.md`; `STEP21_SYNTHESIS.md`; `docs/BREAKTHROUGHS.md` §7; `review/LEAD_READ_NOTES.md` duplication table.
- **If a branch cannot be killed but looks hopeless:** put it on the Assumption Ledger under "assumption we cannot yet break", not in the trash. The next round may attack that assumption.

---

## 10. Optional input from the owner (none blocks the plan)

1. If you have unpublished intuitions, put them in `research/06_socratic_steps/socratic_step22_grand_blackboard/OWNER_INPUT.md`; the court will read them.
2. Do we have permission to use the RTX 4090 once the UOR job ends (mostly idle otherwise)? (default: yes, ask at that time via the ledger if unclear.)
3. Any cross-family auditors or model APIs you want us to add? We have the agent-team harness; external CLIs are limited on wick.

---

### One-line answer to "what do we actually do on Monday?"

**Launch Wave 1's eight-seat Grand Blackboard from the table in §7, run the mandated cross-pollination round, then send only the 2–4 surviving mechanisms to deep probe. Keep the goal fixed on Θ(C₇); no arbitrary limits; the ledger remembers everything.**