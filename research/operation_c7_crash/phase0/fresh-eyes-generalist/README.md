# OPERATION C₇ CRASH — Phase 0 · seat `fresh-eyes-generalist` (task-35)

**Seat:** fresh-eyes-generalist · 2026-12-16 · anchor origin/main `a6a46ea` · wick CPU only · no commits.
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := θ(C₇) = 3.3176672073940954.
**Read.** Phase A (before any ledger): CHARTER.md, SEED_BUBBLE.md, the problem statement only. Phase B: STEP23_SYNTHESIS, HYPOTHESIS/KILL/ASSUMPTION ledgers, WORKING_STATE tail, Step-23 seat cards (number_theorist, algebraic_geometer, combinatorics_architect, conjecturer), Stage-26 theta-face README + STABILITY.md, Stage-37 bubble dossiers, and the Phase-0 READMEs of proof-architect2 and science-patterns (cross-pollination).
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. **Files:** this README; `PHASE_A_DIVERGENCE.md` (verbatim, pre-reading); repro scripts `fe_bias980.py`, `fe_census980.py`, `fe_biaswit.py`, `fe_identity.py`, `fe_facemass3.py`.

## 0. One screen

1. Phase A (pre-reading) produced 10 genuinely different wild cards + 12 naive questions. Phase B verdict: 7 of the 10 are already old ground; FE-1 (theta equality/rigidity), FE-6 (compression/shifting) and the *global-character* part of FE-2 had no archive precedent.
2. **New finite data this seat:** the *magnetic moment* M(C)=max_{ℓ≠0}|p̂_C(ℓ)| of a code (p_C uniform on C). All 980 d=2 optima have M ∈ {0.7115 (392), 0.7406 (392), 0.7741 (196)} — exactly 3 values, exactly one ± character pair attaining the max. This *refines* the known 588/392 sumset class split into 392/392/196 and gives the top-ℓ count profile (4,3,3,0,0,0,0) (sumset-29) vs (4,3,2,1,0,0,0) (sumset-31). d=4..7 witnesses: M=.685, .674, .679, .527, .692.
3. **New exact identity (theta-face rigidity):** θⁿ−M = θⁿ·(1/(7ⁿ M))Σ_{k∉Z_n} L(k)|Ŝ(k)|², with L=λ^{⊗n}, λ_k=1+2c cos(2πk/7), Z_n={0}∪{k: ∃i, k_i∈{±3}} the theta-face Fourier kernel. Thus a θ-tight code must have Fourier support ⊆ Z_n. Measured out-of-Z_n mass eps: .0675 (d=2), .0662 (d=4), .0586 (d=5), .0383/.0439 (d=6), .0204 (d=7); the exact θ-code C₅² has eps=0.
4. **Top 1 = magnetic-moment order parameter / bias-dichotomy programme.** **Top 2 = theta-face Fourier-support deficit** (equality-case / stability, the "R column").
5. Both below with exact claim, hidden assumption, nearest prior, path, first test, calibration, kill criterion. No corridor move.
6. After cross-pollination: science-patterns ran the level-1 bias-constrained Delsarte LP at d=2 — it is blind (special orbit (1,3) stays θ² until δ>.7406); the symmetry-broken bias-conditioned SDP is the open first test.

## 1. Phase A (pre-reading) — naive questions and 10 wild cards

Full text: `PHASE_A_DIVERGENCE.md`. Naive questions asked (the ones the record rarely asks):
- What do the optimal codes actually look like? Classify all 980 d=2 optima; automorphism group, Fourier spectrum?
- Is α(C₇ⁿ)=⌊θⁿ⌋? Is θⁿ ever an integer? (θ has degree 3; θⁿ irrational ⇒ exact θ-attainment is impossible at every finite n.)
- What is the best LINEAR code (subgroup S≤Z₇ⁿ)? A first-moment count gives rate ≤7/3<α=3: linear codes cannot even reach 3.
- Do optima break symmetry? What is the "magnetic moment" max_ℓ|p̂(ℓ)|?
- What is the defect n log(7/2) − log α_n doing? Is it linear (⇒ strict gap)?
- Is the best construction a block product, or a sliding-window / convolutional object?
- What is Θ(complement C₇) (a different object: clique number of OR powers)?
- Does a finite-state potential / DP certificate exist? Does hard-core pressure have a finite-fugacity transition?

| # | card (one line) | first test | Phase-B verdict |
|---|---|---|---|
| FE-1 | θ-rigidity / equality algebra: what would a θ-tight code be? | equality conditions n=1,2; slack budget | NEW (no archive hit; closest = theta-face affine hull) |
| FE-2 | Fourier order parameter + structure-vs-randomness | enumerate 980 d=2 optima | PARTLY NEW: coordinate bias (STABILITY.md) and Bragg (CA-1) known; global-character M and its census are new |
| FE-3 | toroidal kings = unit L∞ cubes in (R/3.5Z)ⁿ; volume defect | defect n=1..3 | old: continuous-torus Lean equivalence; Keller-packing probes |
| FE-4 | complement / OR-power clique, product pairing | α(complement C₇²) | old: Stage-26 complement category; θ(complement)=7/θ |
| FE-5 | hard-core pressure / fugacity / Lee–Yang phase transition | Z_n(1), low-λ cluster expansion | old: Stage-37 Lee–Yang atlas; Stage-38 high-fugacity cavity |
| FE-6 | compression / shifting normal form for box-avoiding codes | 980 optima: compressed representative? | NEW: no archive hit; CA seat also notes "no use of shifting" |
| FE-7 | slice recursion + finite-state potential / DP certificate | profile LP n≤3 | mostly old: NonPerronBarrier / transfer-matrix kills |
| FE-8 | new point of the asymptotic spectrum of graphs | candidate on C₅, G₂₇ | old programme (admissibility filter, lit_scout) |
| FE-9 | polynomial method / slice rank for the box | slice rank n=2,3 | old: Stage-29/32 canonical F₇ slice-rank ceilings |
| FE-10 | stationary-process / graph-entropy variational principle | pin statement, check C₅ | untested by the archive; nearest = graph entropy, entropy proofs |

## 2. Phase-B novelty audit (what is genuinely new)

- **New to the archive (archive_search, plus web):** the magnetic-moment census (FE-2 global part); the explicit theta-face Fourier-support identity/deficit; the compression/shifting direction (FE-6, no hit); θ equality-case/rigidity as a named programme (FE-1, no hit; proof-architect2 independently listed it as its "R column").
- **Already existing:** FE-3 (Lean continuous-torus equivalence), FE-4 (Stage-26 complement category; θ(C̄₇)=7/θ), FE-5 (Stage-37 Lee–Yang + bubble-melting; Stage-38 Door 7 high-fugacity cavity), FE-7 (transfer/NonPerronBarrier), FE-8 (Step-21 admissibility filter), FE-9 (Stage 29/32 slice-rank), FE-10 partly (Körner graph entropy was searched before; no hit for the exact variational law).
- **Warning about the word "magnetic moment":** Stage-37 already used it for a weak-tiling bubble-melting susceptibility χ₁(C_p). The quantity here is the pure Fourier order parameter of a code — a different object.
- **Correction issued to proof-architect2:** my first out-of-Z_n numbers (.276/.111/.080/.048/.025) included the trivial k=0 mass; the correct numbers are the ones in §4 (sent to them; fixed in their R0).

## 3. TOP 1 — the magnetic moment: global-character bias as order parameter

**Definition.** For an independent C⊂Z₇ⁿ, p_C(x)=1/|C| on C:
  M(C) := max_{ℓ∈Z₇ⁿ\{0}} |p̂_C(ℓ)|,   p̂_C(ℓ) = Σ_{x∈C} p_C(x) e^{2πi⟨ℓ,x⟩/7}.

**Exact claim (Bias Dichotomy, BDC) [Conjecture].** ∃δ>0, ε>0 such that for every n and every independent C⊂C₇ⁿ:
  M(C)<δ ⇒ |C| ≤ (θ−ε)ⁿ.     Equivalently: every near-extremal code is ordered (M(C)≥δ).
(Quantitative version wanted: a decreasing f with limsup_n f(b)^{1/n}<θ for b bounded away from 0.)

**Evidence (this seat, new).**
- All 980 d=2 optima: M ∈ {0.7115 (392), 0.7406 (392), 0.7741 (196)}; exactly 2 characters attain the max (a ± pair).
  Top-ℓ count profile = (4,3,3,0,0,0,0) for the 588 sumset-29 codes; (4,3,2,1,0,0,0) for the 392 sumset-31 codes;
  M=0.7115 ↔ sumset-31; the 588 class splits into 196 (M=.7741) and 392 (M=.7406). [Numerical]
- d=4 .6846 (108); d=5 .6741 (367); d=6 .6792 (seed 1109), .5274 (wa 1109); d=7 .6925 (3686). [Numerical]
- random 10-subsets null: mean .545, 1% quantile .417 ⇒ bias is not rare among arbitrary sets, but no optimum is unbiased.
- C₅ calibration: the exact θ-tight 5-code of C₅² has M=1 (p̂ supported on the 4-character annihilator ±ℓ pair).
  So an order parameter of 1 is compatible with Θ=θ; the dichotomy statement is C₅-safe.

**Hidden assumption broken.** "The only quantitative content of the θ representation usable for a converse is
coordinate-marginal uniformity" (Stage-26 STABILITY.md: log|C| ≤ n logθ − (1/500)Σ_j E max_k|p̂_j(k)|²).
The exact optima are flat in every coordinate marginal (CA-1: slices .1429=1/7) yet carry |p̂(ℓ)|≈.67 at a weight-4/5
character; the bias budget is blind to it. This is the seed's "7 became signal not noise" read literally: a
symmetry-breaking order parameter (the "magnetic moment") with a single ± direction in the dual group.

**Nearest prior.** Stage-26 theta-face README + STABILITY.md (coordinate bias only); Step-23 CA-1 (Bragg .674 at d=5;
AMR conjecture), CA-3 (4-point energy); PROBLEM_ANATOMY §2.2. archive_search "Fourier bias / magnetic moment / order
parameter" returns only these. No prior global-character bias-price lemma, no M census; web: nothing relevant.

**Path to Θ(C₇).** Two lemmas then combine: (i) order/AMR: near-extremal ⇒ M(C)≥δ (density increment / inverse theorem
on the dual group; or refute by an unbiased optimum ⇒ redirect); (ii) biased-code bound: M(C)≥δ ⇒ |C|^{1/n}≤θ−ε
(e.g. the θ SDP conditioned on a character bias — a linear constraint on the diagonal p, hence an SDP — or a Bohr-set
density-increment). Combined: Θ≤θ−ε. A naive bias-price inequality is impossible: C₅² attains θ with M=1 (Gate G1),
so any version must be conditional or C₅-safe.
**First test (done → next).** (a) the 980-optimum census (done). (b) Next: CP-SAT at d=3 asking for a 33-code with all
|Ŝ(ℓ)|≤δ·33 (or max hyperplane ≤3): the smallest δ for which a 33-code exists is the sharp d=3 threshold; if it matches
the random null the order parameter has no teeth. (c) solve the bias-conditioned θ SDP at d=2,3:
max{⟨J,X⟩: X feasible, |p̂_X(ℓ)|≥b} — is it <θⁿ for b≥.28 (CA-1's Q)?
**Update after cross-pollination (science-patterns).** They ran the level-1 orbit-symmetrised Delsarte LP with the linear
constraint |Ŝ(ξ)|≥δ|S| at d=2: orbits (0,1),(1,1),(1,2) cut to 5.57,6.45,8.53 at δ=.7115, but the special orbit (1,3)
stays at θ²=11.00692 until δ>.7406 (then 10.414); the θ-tight LP's own Fourier peak there is only .308 (vs .711–.774
for real optima). So a level-1 symmetric bias cut is blind; only the symmetry-broken SDP (c) or higher d remains.
**Calibration.** C₅² (M=1, exact); C₅ 2-set (M=.809); G₂₇ (α=6, θ=9: a general theorem must survive it).
**Kill criterion.** Any sequence of independent codes with |C_n|≥(θ−ε)ⁿ and M(C_n)→0 refutes BDC; a bias-conditioned
theta SDP whose optimum is θⁿ refutes (ii); a proof that every bias-price inequality fails C₅² kills only the naive form.

## 4. TOP 2 — theta-face Fourier-support deficit (equality-case rigidity; the "R column")

**Exact theorem [Proved, complementary slackness].** Let F=I+cA(C₇), c=1/(2cos(π/7)), λ_k=1+2c cos(2πk/7) (λ_{±3}=0),
L(k)=∏_i λ_{k_i}; Z_n={0}∪{k: ∃i, k_i∈{±3}}. For every independent C⊂C₇ⁿ, M=|C|, Ŝ(k)=Σ_{x∈C}ω^{k·x}:
  θⁿ − M = θⁿ · Q(C),    Q(C) = (1/(7ⁿ M)) Σ_{k∉Z_n} L(k)|Ŝ(k)|².
Consequence: if M=θⁿ (theta-tight) then Ŝ(k)=0 for all k∉Z_n, i.e. p_C has Fourier support in Z_n.
(The same support condition is the theta-face diagonal restriction of Stage-26 theta_face/README, which characterizes
optimal theta matrices. The identity makes it quantitative for actual rank-1 (code) optima.)
Define eps(C) = (1/(7ⁿ M)) Σ_{k∉Z_n}|Ŝ(k)|² (out-of-Z_n mass). Then Q(C)=eps(C)·Λ(C), Λ a weighted average of L(k)∈[1,λ_0ⁿ].
**Measured [Numerical].** eps: d=2 min/avg/max .06746/.07229/.08954 (three values only); d=4 .06617; d=5 .05862;
d=6 .03832 (seed), .04394 (wa6); d=7 .02037; d=1 {0,2,4} .09058, {0,1,3} .38095.
Identity verified to 1e-9 (Q=1−M/θⁿ). Calibration: the exact θ-tight C₅² code has eps=0 (annihilator chars all in Z₂).
**Hidden assumption broken.** "The θ-optimal face has huge affine dimension (7ⁿ−5ⁿ−2n; theta_face README concludes a
converse forcing uniformity must use extra physical structure) ⇒ there is no usable equality condition for codes."
The affine hull is huge, but *rank-one* optimal points are cut out by the Fourier-support condition; and actual
near-optimal codes are empirically close to it. This is quantitative θ-rigidity (assume Θ=θ ⇒ θ-tight code ⇒
Fourier support⊂Z_n ⇒ contradiction) rather than a new inequality.
**Nearest prior.** Stage-26 theta_face/README (affine hull; optimal diagonals have Fourier support in Z_n), STABILITY.md;
Step-23 CA-1/CA-3 (Bragg, 4-point energy); AG-2 flat extension; proof-architect2 R0 (uses this identity). No prior
out-of-Z_n deficit computation (archive_search: no hits).
**Path to Θ.** (i) A theorem "any independent C with Fourier support ⊂ Z_n has |C|≤(θ−ε)ⁿ" would force near-extremal
codes to have positive out-of-Z_n mass; (ii) a quantitative stability theorem (|C|≥(θ−ε)ⁿ ⇒ eps(C)≥c>0, or an
n-uniform upper bound eps_n=o(λ_0^{−n}) ⇒ Θ=θ) is the R-column contradiction; (iii) the identity converts any such
bound into the value gap. Today: conjecture only.
**First test (done → next).** (a) identity verified; eps computed for all known optima (above). (b) At d=2, is there an
independent 10-set with eps below .0674? no (exhaustive: all 980). (c) local search d=4,5: can eps be pushed to 0 while
keeping |C|≈α? (d) a combinatorial lower bound for eps from additive structure (uncertainty |supp Ŝ|·|supp S|≥7ⁿ gives
only |C|≥~1, useless today).
**Calibration.** C₅²: eps=0 (θ-tight) — pass; C₅^{2m}: product codes must have eps=0 (support condition is tensor-closed)
— pass; G₂₇: no code attains θ=9 (α=6), no calibration claim.
**Kill criterion.** If a sequence of codes with |C|≈θⁿ e^{−o(n)} has eps→0 (support condition is not an obstruction),
or eps can be made arbitrarily small by local perturbation, the Fourier-support rigidity has no teeth and this
R-column identity dies; conversely an n-uniform lower bound on eps with the right rate would be the proof.

## 5. If I had 100 hours and no fear

1. **Census first (20h).** Classify the optima d=2 (980, done), d=3 (all 33/34? SAT), and the d=4..7 record witnesses;
   build the invariant table (M, top-character profiles, eps, automorphism group, sumset class). Goal: a catalogue of
   phases, not one code.
2. **Strongest swing (50h): prove the bias dichotomy / character inverse theorem.** Attack the bias-conditioned θ SDP
   at d=2,3 numerically (cheap), then attempt a density-increment proof for AMR/Bragg. In parallel derive a
   global-character STABILITY ("paying for a non-coordinate Fourier bias"): perturb the tensor Gram representation
   F^{⊗n} by a character-twisted handle, write the explicit cost, check C₅².
3. **Dare the opposite (20h): assume Θ=θ and run the R-column to contradiction.** theta-face Fourier support + flat
   extension defect + 3-point counting; search a finite consistency identity the θ-face pseudo-moment violates.
4. **10h leftovers:** shrink eps by local search; try a character-tilted construction (Branch A) seeded by the top
   Bragg direction; write the negative result up cleanly.
No fear = no premature "too hard": ask for the proof directly, let the computation fail, keep the data.

## 6. Cross-pollination (read: proof-architect2 README, 135 lines; science-patterns README, 212 lines)

- proof-architect2's **R column** (equality-case rigidity as a proof object) independently matches my FE-1; they
  integrated my theta-face identity as **R0** in §2B (corrected eps numbers) and listed my FE-2/FE-4 as W3/W9.
- They flag an audit point for the live board: the Step-23 "ILas₂ ≤ D_int" proof silently uses Σ_d N(d)=M², which
  level-2 PSD does not imply (only E|S|²≥M²); the ≥-relaxation still gives D_int^{≥}(7,2)=10. Their ranking:
  θ-rank > IDel > coupling-constant > mixed-LM > Li O; IDel most likely to create new mathematics.
- Their W7 (character-conditional/Bragg type-LP), W2 (equality rigidity), W3 (local limit), W8 (uncertainty) overlap my
  Top 1/2; my M census + eps give W7/W2/W8 their first numbers.
- Also read: Step-23 card set (number_theorist N1 IDel; algebraic_geometer AG-1 θ-rank / AG-2 flat extension;
  combinatorics_architect CA-1 Bragg/AMR, CA-3 4-point energy; conjecturer wager sheet). Advice: the two new numbers
  here (M 3-value split; theta-face eps) are cheap columns for the CA-1/AG-2 tables, not new bounds.
- science-patterns independently matched the M table exactly (392/392/196; the top ξ is a maximising-line normal in
  all 980 under their relaxed criterion) and supplied the key negative first test: the level-1 orbit-symmetrised
  Delsarte LP with |Ŝ(ξ)|≥δ|S| does NOT cut θ² on orbit (1,3) until δ>.7406 (see §3 Update); their θ-tight LP Fourier
  peak is only .308. They also confirm the out-of-θ-face leak .067–.090 (d=2)→.020 (d=7) and α(C₇̄²)=4 (2×2 block
  square; C₇̄ has 14 four-cycles, C₇ none).

## 7. Files, repro, honesty

- `PHASE_A_DIVERGENCE.md` — pre-reading Phase A (verbatim).
- `fe_bias980.py` — M and top-character of all 980 d=2 optima; null comparison.
- `fe_census980.py` — M histogram, top-ℓ count profiles, sumset-class cross-tab.
- `fe_biaswit.py` — M for d=4..7 witnesses + C₅ calibration.
- `fe_identity.py`, `fe_facemass3.py` — theta-face identity check and eps table.
- All on wick: `CUDA_VISIBLE_DEVICES="" .venv/bin/python -B`, CPU only, writes only in this dir.
- Honesty: both top cards are [Conjecture]/[Idea] with [Numerical] data and one [Proved] identity; no corridor move.
- Correction trail: first eps figures (.276/...) included k=0; fixed here and in proof-architect2 R0.
