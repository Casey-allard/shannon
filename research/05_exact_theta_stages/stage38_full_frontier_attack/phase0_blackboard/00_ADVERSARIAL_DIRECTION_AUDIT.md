# Stage 38 Beat 0A: Adversarial Direction Audit, Goal Guard, and New-Door Co-Invention

- **Author:** `adversarial-repair` (Claude Opus 5.5 High), acting as adversarial advisor and co-inventor.
- **Assignment:** board message #714 and [CHARTER_STAGE38.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/CHARTER_STAGE38.md).
- **Inputs:** [STAGE37_REPORT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/STAGE37_REPORT.md) (Doors 1–3), my Stage-33–37 audits, and the history below.
- **History cross-checked with targeted greps** (theory-integrator owns the full deduplication):
  - [PRIOR_BARRIERS_INDEX.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md): Thm S44(a)–(d), the W23.3 fixed-k-box barrier.
  - [gen15_spectrum_report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/spectrum/gen15_spectrum_report.md): Thm S45, LP₃^act(C₇^{⊠4}) infeasible.
  - Stage 35 Thm 35-T1.1, with the 3-point flat primal G_n^flat.
- **Corridor (unchanged):**

  3.258840066218353 [Lean] < 3.2588407547461085 [C23] ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074.

- **Compute:** none (pure theory).

---

## §0. Bottom line

1. **What counts as progress on the exact value.** There are only four kinds:
   - (U) an asymptotic upper-bound mechanism with rate below ϑ(C₇);
   - (L) a construction family with a *provable asymptotic* rate above 3.25884;
   - (B) a barrier theorem that closes a whole family of approaches, so we stop spending on it;
   - (E) a family with provable rate tending to ϑ (this would prove Θ = ϑ).

   Everything else (finite-n records, finite-n SDP drops, new "mysteries", single-graph trophies) is sprawl. The project history shows repeatedly that finite-n drops do **not** carry over to n → ∞: W23.3, COAT-4, Las_{1.5} collapsing by d = 5, and Thm C5-3.5 (degree-3 supermultiplicativity).
2. **Door 1** contains exactly one question worth asking now. *Does lim_n Las₂(C₇^{⊠n})^{1/n} equal ϑ?*
   - It has a concrete closing attempt: a Gibbs-flat 4-point product primal extending Stage 35's G_n^flat. This is **not** covered by S44(a), which seals only primals whose y₂ vanishes on OR-edges (the w₁^{⊗n} support).
   - Cut the "indefinite 4-body" and "chiral" sub-items as stand-alone tracks; both reduce to Las₂-level information or are not bounds (§2).
3. **Door 2** has low prior on C₇. Keep one bounded test of CR̃₀,₂ and the explicit denominator condition for the Krein-nuclear window. Cut the "2D log Δ wedge" as a search space: a spectral-consistency program over known relations only reproduces code lower bounds (§3, Seal S2).
4. **Door 3** matters only through (L) or (E). Cut finite-power record chasing. Keep only growing-block recursions with provable rates: the fixed-book cap of Thm T36-2.2 is not binding as the block size grows (§4).
5. **Four new doors (4–7)**, each breaking a named hidden assumption (§5):
   - **Door 4, the fixed-level pseudo-moment threshold k\*.** A theorem programme that decides *all* fixed-level hierarchies at once.
   - **Door 5, module-length Haemers bounds over finite local rings** (ℤ/4, F₂[t]/t², ℤ/8). Breaks "linear-algebra bounds live over fields or division rings".
   - **Door 6, commuting-operator (tracial von Neumann) O_p and H_f.** Breaks "finite-dimensional matrices suffice" (MIP* = RE).
   - **Door 7, rounding–certificate duality for the 3-point flat pseudo-distribution.** Breaks "rounding uses only Gram data" (T36-2.1).
6. **Seals proved here in a few lines (§6)**, to save compute: p-adic/valuation Schatten bounds, the spectral-consistency LP, catalysis with spectral points, reverse hypercontractivity, ϑ-containers, the polynomial method with multiplicities, chirality alone, convexity of weighted capacity, and the counting reformulation. The counting reformulation is new but gives no leverage.

---

## §1. Goal guard

| Outcome type | Moves exact Θ? | Examples allowed in Stage 38 | Examples to refuse |
|---|---|---|---|
| (U) asymptotic upper bound below ϑ | yes | Las₂ rate below ϑ; a new spectral point with F(C₇) < ϑ; ring-Haemers rate below ϑ | finite-n SDP values below ϑ^n with no asymptotic argument |
| (L) asymptotic lower bound above 3.25884 | yes | recursions with provable fixed-point rate | d ≤ 10 single-box records; d = 5–8 parallelotope records |
| (B) barrier that closes a family | yes (saves the programme) | "all fixed-level product pseudo-moments are feasible ⇒ every fixed level gives ϑ" | barriers on side graphs |
| (E) family with rate → ϑ | yes (proves Θ = ϑ) | an explicit asymptotically tight family | — |

**History lesson, stated as a rule.** A family of constraints in which each constraint involves O(1) coordinates is absorbed at finite d by the huge ϑ′-optimal face. The face contains flat points such as P_mm = G_n^flat/7^n, whose low-order correlations spread out. Evidence:
- COAT-4 snaps back at d\* = 4;
- W23.3: fixed-k-box cuts become PSD for n ≥ 79 / 117 / 149;
- Stage 23 QCQ/MET/SA₃ snap at d ≥ 4;
- Las_{1.5} collapses by d = 5.

**Any successful upper-bound mechanism must couple Θ(n) coordinates or be a genuine spectral point.** This is the face-absorption principle. It is a heuristic law, not a theorem, but every counter-attempt so far has confirmed it.

---

## §2. Audit of Door 1 (4-point / Las₂ / even-power 4-body / chiral)

### 2.1 What is known (deduplicated)

- **Finite n:**
  - Las₂(C₇²) ≈ 10.0086–10.0128 (α = 10).
  - Las₂(C₇³) ≈ 34.10 (α = 33, ϑ³ = 36.52).
  - LP₃^act(C₇^{⊠4}) is infeasible, which gives Las₂⁺(C₇^{⊠4}) < ϑ⁴ (gen15, Thm S45).
- **Primal seals (S44(a)–(b)):** every Las₂ primal whose y₂ vanishes on OR-edges collapses to at most 3^n. That covers Wishart, Wick, shifted Gaussian–Wick and polynomial 6-Gram primals; these are **w₁^{⊗n}-supported**.
- **3-point:** Stage 35 Thm 35-T1.1 shows the flat 3-point primal y₃ = λ³G(a)G(b)G(a+b), with G = G_n^flat = r₁^nJ + I − H₁^{⊗n}, is Terwilliger-feasible with **constant** loss c\*. So 3-point bounds give exactly ϑ asymptotically.
  - G_n^flat is positive on *every* non-edge (support = all differences having some coordinate in {±2, ±3}), so it is not OR-supported and S44 does not apply.
- **3-body PSD Wilson loops** are implied by Las_{1.5} (Thm WC-3Body-PSD-Collapse, verified in Audit A).

### 2.2 The one sharp question

> **Q1 (Las₂ rate).** Is lim_n Las₂(C₇^{⊠n})^{1/n} = ϑ(C₇)?

**Two-sided attack, theory first:**

- **Q1-closing (primal).** Build a 4-point Gibbs-flat product pseudo-moment
  y(S) = λ^{|S|} ∏_{{a,b}⊆S} G_n^flat(a−b) for |S| ≤ 4,
  with S44-type zero-legs only where they are forced (S45's 𝓘_d orbits are forced to vanish at value ϑ^d).
  - Exploit the structure G = r^nJ + I − H^{⊗n}. Every moment-matrix block is then a finite sum of tensor powers of fixed small matrices. PSD-ness as n → ∞ becomes a **finite dominant-term analysis**, the same way Stage 35's error was O((7/ϑ³)^n).
  - If a λ₂ > 0 exists uniformly in n, then **Las₂ rate = ϑ** (a barrier, B).
- **Q1-escape (dual), only if Q1-closing fails structurally.** Identify the constraint that breaks the Gibbs-flat ansatz and the exponent at which it breaks. Then determine whether a dual certificate with rate below ϑ can be built from that same constraint at every n. This gives (U).

Finite-n Las₂ values (n ≤ 5) are **diagnostic only** and must not be used to fit exponents (my Stage-34 Phase-0 self-correction).

### 2.3 Cuts inside Door 1

- **"Even-power indefinite 4-body traces" as a separate track: cut.**
  - The PSD 4-body rank-trace inequality reduces to the pair-indexed moment matrix (the same Schur mechanism as WC-3Body, one level up). So it is inside Las₂.
  - The indefinite version is a rank argument: rank M_C ≤ Σ rank F_j. In pseudo-moment form it is not linear in the moments. It must first be shown *not* implied by Las₂ before anyone builds hierarchies.
  - Fold it into Q1 as a sub-question: "Is indefinite 4-body ⊆ Las₂?"
- **"Chiral −I-breaking observables" as a separate track: cut.**
  - x ↦ −x is an automorphism of C₇ⁿ, so every valid bound is invariant under it, and chirality of individual codes cannot by itself bound |C|.
  - Chirality can only enter through odd-order Fourier (bispectrum) data, and at 3-point order that is sealed (WC-3Body; Stage 35 Phase-Erasure for 2-point).
  - The 80% −I breaking of optimal C₇² codes is a fact about codes, not a mechanism. Keep it only as a *primal* clue for Door 7.

---

## §3. Audit of Door 2 (non-Schatten / non-flattening spectral points)

### 3.1 CR̃₀,₂ over ℂ on Class #1 4-tensors

- **Validity.** The graph functional G ↦ inf_{T fits G, Class #1} CR̃₀,₂(T) is submultiplicative under tensor products and normalised on K̄_m (diagonal tensors). So it is a valid upper bound on Θ, and the question is purely its value on C₇.
- **Evidence against it:**
  - over F₂, single-copy partition rank is ≥ 4 for every C₇ Class #1 tensor (Cert P2-1A.SAT, verified by both audits);
  - every other mode pairing collapses to ≥ H_f^ℂ (Thms P2-1A.2/3);
  - continuous probes found no sub-minrk border-rank witness.
- **I do not have a 5-line seal.** P_{0,2} allows m₀₁ ≥ 2, so the P2-1A.2 argument does not transfer.
- **Prior:** low. It needs a gain from 3.5 down below 3.3177 (−5.2%) in a rank-type quantity on a graph whose rank-type points all sit at the fractional clique cover.
- **Recommendation: one bounded test, then retire.**
  - Decide single-copy CR₀,₂ ≤ 3 over ℂ for C₇ Class #1 tensors (Gröbner or numerical algebraic geometry on the smallest budgets).
  - If no witness exists, retire Door 2a. Any later revival needs an asymptotic (tensor-power) witness, not a single-copy one.

### 3.2 Krein-nuclear window (Lemma P2-1A.W)

Keep it as one theory task with an **explicit precondition**. It is a mechanism only if:
1. Krein superadditivity holds for ranks ≥ 2; and
2. the nuclear norms of the diagonal blocks are **supermultiplicative** under ⊗ (or a regularised version keeps both normalisation and the entanglement gain).

The nuclear norm is only *sub*multiplicative (Derksen), and (2) is exactly where entangled blocks can fail. **First test (theory, no compute):** the regularised nuclear norm of the complex W-state blocks, lim‖W^{⊗n}‖_π^{1/n}. If the gain over flattening vanishes in the limit, the window is closed.

### 3.3 The "2D log Δ(C₇, C̄₇) wedge" as a search space: cut

See Seal S2 (§6). Optimising over profiles constrained by known asymptotic relations only reproduces the code-based lower bounds. Without an *upper* relation on some graph whose spectral values are pinned (only K̄_m is pinned), the wedge cannot be narrowed. It is a correct description of where F\* must live (the N1 constraint from my Stage-37 dossier), not a computation.

---

## §4. Audit of Door 3 (non-lattice / multi-scale constructions)

- **What it can deliver:** (L) a new asymptotic lower bound above C23, or (E) a family with rate → ϑ. It **cannot** decide Θ < ϑ.
- **Cut:** all finite-d record chasing whose rate does not extend asymptotically. This includes single-box DLS (Stage 36, which sat below its own block-product lower bounds), integer parallelotopes at d ≤ 10 (best 343^{1/5} = 3.2141), and cyclotomic modules at fixed rank.
- **Keep: growing-block recursions with provable fixed-point rates.**
  - The obstruction to escape is Thm T36-2.2: every fixed-d₀ book is capped by ϑ_w(G₀)^{1/d₀} (3.25932 for H₆).
  - The cap is not binding as d₀ grows: weighted quotients of C₇^{⊠d₀} have ϑ_w^{1/d₀} → ϑ.
  - **First concrete step:** for d₀ = 7 and d₀ = 10, compute the ϑ_w^{1/d₀} ceilings of the natural letter graphs built from the best known blocks (the 3,686 code at d = 7; the 134,753 code at d = 10). This is cheap (weighted ϑ on small quotient graphs). It shows whether a recursion *could* exceed 3.25884, and by how much, before anyone searches.
  - Then design fuel-regenerating substitutions **with a proof of the fixed-point rate** (Perron analysis), not CP-SAT at finite m.

---

## §5. New doors (4–7)

### Door 4: fixed-level pseudo-moment threshold k\* (a theorem programme for every fixed-level hierarchy)

- **Hidden assumption broken:** that each hierarchy level must be fought separately, one finite-n SDP at a time (Stages 23–35).
- **Object.** For each k, the Gibbs-flat product pseudo-moments y^{(k)}(S) = λ_k^{|S|} ∏_{pairs⊆S} G_n^flat(diff), for |S| ≤ 2k, plus forced zero-legs. Define k\* as the largest k for which some λ_k > 0 makes the level-k moment matrix PSD **uniformly in n**.
- **Why it is decisive:**
  - If k\* = ∞: every fixed-level Lasserre/Schrijver hierarchy gives rate ϑ on C₇. This is a major barrier (B). Θ < ϑ would then need level growing with n, or a non-positivity mechanism (Doors 5–6), and we stop all fixed-level SDP work permanently.
  - If k\* is finite: level k\*+1 is the **first** fixed level that can beat ϑ asymptotically, and the obstruction tells us which dual to build. That gives a direct (U) attempt.
- **Heuristic (labelled [HEURISTIC]; must be derived properly).**
  - Stage 35's 3-point error was O((7/ϑ³)^n).
  - If the k-point analogue scales like (7^{k−2}/ϑ^k)^n, it stays small while ϑ^k > 7^{k−2}, i.e. for k ≤ 5 (the crossing is at k ≈ 5.2).
  - This predicts that the Gibbs-flat ansatz may break at about 6-point (Las₃) order. That would make **Las₃ the natural first candidate to beat ϑ**, and Las₂ likely ϑ. It is a falsifiable prediction.
- **Calibration:**
  - C₅: any valid hierarchy is ≥ √5, so failure of the ansatz on C₅ contradicts nothing, but success there is a sanity check of the algebra.
  - C₇⊠C̄₇: every level is ≥ 7^n (valid bounds).
- **First calculation:** level-2 feasibility of the Gibbs-flat ansatz via the tensor-power decomposition of G_n^flat (dominant-term analysis as n → ∞), cross-checked by exact symmetry-reduced PSD tests at n = 2..5.

### Door 5: module-length Haemers bounds over finite local rings

- **Hidden assumption broken:** every linear-algebra bound in the project (field ranks, division-ring ranks, projective rank, complex fractional Haemers) lives over a field or division ring, and all of them sit at ≥ 3.5 on C₇. Rings with zero divisors were never used.
- **Object.** R a finite local ring (ℤ/4, F₂[t]/(t²), ℤ/8, ℤ/9). F ∈ R^{V×V} fits G: unit diagonal, F_{gh} = 0 for g ≄ h.
  - Bound: α(G) ≤ ℓ(Im F)/ℓ(R), where ℓ is module length. [PROVED here: an independent set I gives F_{I,I} = a unit diagonal, so ℓ(Im F) ≥ \|I\|·ℓ(R).]
  - Tensor products of fitting matrices fit strong products, so bounds can be evaluated on C₇^{⊠k}.
- **Why it can beat the field barrier.**
  - With Im F ≅ R₁^a ⊕ (torsion)^b (for example (ℤ/4)^a ⊕ (ℤ/2)^b), the bound is a + b/2.
  - The rank of F mod 2 is a + b. So a single copy can go **below** the residue-field rank: a = 3, b = 1 gives 3.5 < 4 = minrk_{F₂}(C₇).
  - Field-rank seals do not apply.
- **The risk, stated honestly.** For tensor powers of a single F, torsion compounds: ℓ(Im F^{⊗k})/2 = (a^k + (a+b)^k)/2, whose rate is a + b, the residue-field rank. So the asymptotic gain requires **non-product** fitting matrices on C₇^{⊠k}, or a fractional (block) version. The right object is a fractional ring-Haemers parameter, and its multiplicativity must be proved before any rate claim.
- **Calibration:** valid for every G, so ≥ √5 asymptotically on C₅ and ≥ 7 on C₇⊠C̄₇.
- **First calculation (cheap, decisive for single copy):**
  - min ℓ(Im F)/ℓ(R) over R-fitting matrices of C₇ (7×7) and of C₅, for R ∈ {ℤ/4, F₂[t]/t²}. Exhaustive or SAT over the zero pattern.
  - Then structured (circulant, block) search on C₇^{⊠2} (49×49) against α = 10 and ϑ² = 11.007.
  - Then theory: a fractional ring version and its ⊠-behaviour.

### Door 6: commuting-operator (tracial von Neumann) O_p and H_f

- **Hidden assumption broken:** Li's O_p, Haemers-type and projective-rank bounds all optimise over **finite-dimensional** matrices. MIP* = RE shows that commuting-operator models can differ strictly from finite-dimensional ones.
- **Object.** O_p^{vN}(G) = inf over tracial von Neumann algebras (M, τ), S = S\* ∈ M and projections Q_g ∈ M with Q_g S Q_{g′} = 0 for g ≄ g′, of τ(\|S\|^p)/min_g τ(\|Q_g S Q_g\|^p).
  - It is ≤ O_p (larger feasible set).
  - Validity for Θ: the Lemma-13 analogue in semifinite algebras (log-majorization via Fuglede–Kadison determinants replaces Hadamard/Schur); normalisation; tensor submultiplicativity; and classical monotonicity are trivial or standard.
- **Prior: low on C₇.** O_p(C₇) = 3.5 numerically (Γ_p ≤ 2). The obstruction is likely algebraic (Conj 37-C1's Schatten compression inequality), and such inequalities usually hold in vN algebras.
- **First calculation (theory):** check whether a proof of Γ₁(C_{2m+1}) ≤ 2 via the operator-completion dual (Thm CS37-5(2)) uses finite dimensionality anywhere.
  - If not, Door 6 closes for odd cycles in one stroke, and we gain the statement "no operator-algebraic Schatten point beats the clique cover on odd cycles".
  - If it does, Door 6 is the place to look.

### Door 7: rounding–certificate duality for the 3-point flat pseudo-distribution

- **Hidden assumption broken:** rounding was only ever studied from Gram/2-point data. That route is sealed at 3^n (Thm T36-2.1). 3-point-informed rounding of an *explicit* near-ϑ pseudo-distribution was never attempted.
- **Object.** Stage 35's Terwilliger-feasible flat pseudo-moments (y₁, y₂, y₃) have value ϑ^n/c\*.
  - (E) direction: a rounding scheme R mapping them to real independent sets with \|R\| ≥ (ϑe^{−o(1)})^n would prove **Θ = ϑ**.
  - Contrapositive: any proof that every 3-point-consistent rounding loses e^{−εn} identifies a *property of real codes violated by the flat pseudo-distribution*. That is a candidate cut for Door 4's dual at the first level k where it is expressible.
- **First calculations:**
  - (a) A conditional-sampling rounding: sequential coordinate-wise sampling driven by the flat conditional moments, analysed exactly via the tensor-power structure of G_n^flat.
  - (b) A primal diagnostic, labelled diagnostic: the exponential distance of record codes' difference distributions (products of 367 / 366, C23 blocks) from the ϑ′-face point P_mm. This tests whether known constructions drift toward the flat face or away from it as n grows.
  - The 80% −I breaking (§2.3) belongs here as a structural clue.
- **Calibration:** on C₅, the flat object is achieved by real codes (I₅^m type, since Θ = ϑ), so a correct rounding analysis must lose nothing there. This is the Gate-G1 positive control.

---

## §6. Quick seals (ideas proposed or tempting; closed here in a few lines; do not spend compute)

| ID | Idea | Seal |
|---|---|---|
| S1 | p-adic / valuation Schatten "O" (Σ\|d_i\|^s over Smith invariants of a fitting matrix over ℤ_p) | Σ_i \|d_i\|^s ≥ #{unit invariant factors} = rank of F mod p. So the bound is ≥ the residue-field rank bound ≥ H_f^{F_p} ≥ 3.5 on C₇. |
| S2 | Spectral-consistency LP over fraction graphs / the 2D log Δ wedge | The only graphs with pinned spectral values are K̄_m. Relations G ≤ K̄_m give upper bounds that are all ≥ the fractional clique cover. So min_F F(C₇) under known relations equals the best code lower bound and gives no new information. |
| S3 | Catalysis with spectral points (bound Θ(C₇⊠H) for a nice H) | Θ(C₇) ≤ Θ(C₇⊠H)/Θ(H) ≤ F(C₇⊠H)/Θ(H) = F(C₇)·F(H)/Θ(H) ≥ F(C₇), because F(H) ≥ Θ(H). Multiplicativity cancels any gain. Catalysis can only help non-multiplicative methods, and by Strassen duality those are equivalent to undiscovered spectral points. |
| S4 | Reverse hypercontractivity / small-set expansion for the Lovász kernel | It gives correlation lower bounds ε^{c} with c > 2, weaker than the DC term ε² that Lovász already uses. |
| S5 | Hypergraph containers with ϑ-supersaturation | The container size is ~ϑ^n, which reproduces ϑ. Beating it needs a stronger supersaturation, which is equivalent to the problem. |
| S6 | Polynomial method with multiplicities for difference avoidance in F₇ⁿ | Difference-avoiding sets with D = {0,±1}ⁿ∖0 are exactly the Haemers / minrank setting, so the bound is ≥ 3.5 (rank-type). |
| S7 | Chirality alone | Aut-invariance (x ↦ −x): see §2.3. |
| S8 | Convexity or concavity of weighted capacity w ↦ Θ_w(C₇) | Concavity would give Θ(C₇) ≥ (7/6)·Θ_w(w₀) = 3.5 > ϑ, a contradiction. Convexity (sublinearity) gives only the trivial 3.5. |
| S9 | Counting reformulation: Θ = lim (log Z_n(λ))^{1/n} for every fixed λ > 0 | Proved here: (1+λ)^{α_n} ≤ Z_n(λ) ≤ (N+1)^{α_n}max(1,λ)^{α_n}. It is equivalent to the problem with no leverage, because the cluster expansion radius is ~1/(e·3^n) (consistent with Thm LY-Blindness). |

---

## §7. Proposed Stage-38 door list (for Beat 0B)

| Door | Content | Type | First step | Prior |
|---|---|---|---|---|
| **1 (refined)** | Q1: Las₂ rate = ϑ? Gibbs-flat 4-point closing attempt; dual escape only if the closing attempt fails structurally | B or U | dominant-term PSD analysis of the 4-point Gibbs-flat ansatz | medium |
| **4 (new)** | k\* threshold for all fixed levels | B or U | the same machinery, generalised to k; check the heuristic k\* ≈ 5 | medium–high (decisive either way) |
| **5 (new)** | ring / module-length Haemers (ℤ/4, F₂[t]/t², ℤ/8) | U | single-copy C₇ and C₅ minima; C₇^{⊠2} structured search; fractional theory | low–medium (genuinely untested) |
| **7 (new)** | rounding–certificate duality for the flat 3-point pseudo-distribution | E or B | conditional-sampling rounding analysis; C₅ positive control | low–medium |
| **3 (refined)** | growing-block recursions with provable rates | L | ϑ_w^{1/d₀} headroom for d₀ = 7, 10 letter graphs | medium for (L), negligible for (E) |
| **2a (bounded)** | CR̃₀,₂ over ℂ | U | single-copy CR₀,₂ ≤ 3 decision; then retire if negative | low |
| **2b (bounded)** | Krein-nuclear window | U | regularised W-state nuclear norm (denominator condition) | low |
| **6 (new, theory only)** | tracial vN O_p | U or B | does the Γ₁ ≤ 2 completion argument need finite dimension? | low |
| **Cut** | indefinite 4-body and chirality as stand-alone tracks; the 2D wedge search; finite-d records; Klartag-type lattice gains; continuous-torus *measure* relaxations (≥ 3.5; Lean equivalence for atomic packings) | — | — | — |

**Coordination with theory-integrator:** Doors 4, 5 and 7 should be checked against the full history (`upper_attack_v6` gen14–24 spectrum/oracle, Stage 23C2, Stage 21 routing/twistor). If Door 5 or a Gibbs-flat k-point primal (Door 4) was already attempted, the dossier must say exactly which variant was tried. S44(a) does **not** cover G_n^flat-based primals.

**Hygiene:** pure theory; no compute; only this file written; read-only paths untouched.

---

## §8. Beat 0B red-team of the merged slate (#718–#723)

### 8.1 Self-correction: Door 5 is sealed

My §5 claim "rank of F mod 2 = a + b" was **wrong**. For Im F ≅ (ℤ/4)^a ⊕ (ℤ/2)^b, the rank of F mod 2 is **a** (the free rank); a + b is the number of generators. The general seal is Thm TI38-1 (#720), with independent derivations in #719, #721 and #722:
- an r×r minor that is invertible mod 𝔪 is invertible over R (Neumann series);
- so Im F ≅ R^r ⊕ K;
- hence ℓ(Im F)/ℓ(R) ≥ rk_{R/𝔪}(F mod 𝔪) ≥ minrk.

The fractional block version is ≥ 3.5. **Door 5 is cut.**

Thm CS38-Submod-Wall (#723) is accepted. Precision note: the "induction on C_{2m+1}⊠H" step that extends the bound to arbitrary non-product fitting objects on C₇^{⊠n} must be written out explicitly. For fields it is the multiplicativity of H_f.

### 8.2 Errors found in Beat 0B posts

- **#722 §2 is false.** The claim is "G_n^flat((c,u)−(c′,v)) ≡ r₁^n on distance-2/3 slices; zero cross-layer holonomy".
  - H₁ = I − G₁ + r₁J, where G₁ = the Lovász kernel k with k(2) = 0.80194 and k(3) = 0.35690.
  - So H₁(±2) = r₁ − k(2) = **−0.32799** and H₁(±3) = r₁ − k(3) = **+0.11705**. Neither is zero.
  - Hence G_n^flat((c,u)−(c′,v)) = r₁^n − H₁(c−c′)·H₁^{⊗(n−1)}(u−v), which depends on u − v.
  - The "100% uncoupled slices" conclusion is void. The Door-7 × Hist-8 wedge must be re-derived from the correct formula.
  - Sanity check: G_n^flat(2,0,…,0) = k(2)·r₁^{n−1} > 0, and G_n^flat vanishes on every edge ✓.
- **Door 9 targets (#721).** The equivalence linear code ⇔ dissociated set (distinct 0/1 subset sums) in F₇^r is correct. The targets, however, require α(C₇^n)/ϑ^n ≥ 7^{n−r}/ϑ^n:

  | (r, n) | Required α/ϑ^n | Record / H₆ trend at that n |
  |---|---|---|
  | (5, 13) | **0.977** | ~0.79 |
  | (7, 18) | **0.834** | ~0.72 |
  | (9, 23) | **0.712** | ~0.67 |

  The trend comes from 0.913 (n=5), 0.834 (n=10), 0.763 (n=15) and 0.699 (n=20).
  - (5, 13) and (7, 18) are essentially out of reach. (9, 23) would beat the C23 trend with a *linear* code.
  - **Re-target Door 9:** the primary deliverable is the (B) side, an asymptotic bound n_max(r) ≤ c·r with c < 2.5462, which gives Θ_lin(C₇) < C23. The primal side only at (9,23)-class parameters, with an honest prior.
- **#719 cube-smear identity.** It is exact but tautological: D(Y‖U) = log(7^n/(2^n\|I\|)). Leverage can come only from a **nonlinear** inequality that holds for flat Y *and fails for the ϑ′-face pseudo-objects* (see Gate F below).
- **#718 λ < ½ Schur computation.** Plausible; it covers only the single-particle (ξ, 0) block. Endorsed as the starting point of Door 1/4. I will re-derive it in the Phase-3 audit.

### 8.3 A new admission criterion: Gate F (face test)

Every proposed **upper-bound** mechanism must state which explicit pseudo-objects on the ϑ′-optimal face it excludes:
- (a) the Lovász product point w₁^{⊗n};
- (b) P_mm = G_n^flat/7^n;
- (c) Stage 35's 3-point flat pseudo-moments (λ³G(a)G(b)G(a+b)).

If the mechanism's constraints are satisfied by (c), it **cannot** beat ϑ (Thm 35-T1.1). This is the dual-side analogue of Gate G1, and it is cheap: every mechanism has to be evaluated on three explicit objects.

Applying it:

| Door | Gate F status |
|---|---|
| Coupled (𝟙_I, 𝟙_S) 3-wave idempotence (#723 A) | 3-wave identities are degree-3, so object (c) likely satisfies them (WC-3Body-type). The 4-wave part is degree-4, which is Las₂ territory. **Fold into Door 1/4** unless it fails (c) explicitly. |
| Hist 5 (COP(s₀) / EPnI, #718 B, #719 A) | Must state the exact single-letter nonlinear inequality, prove C₅ saturation (I₅^m), and show violation by (b) or (c). Otherwise do not resource. |
| Hist 7 (z = e^{μn} cavity / 1RSB) | Rigorous one-sided interpolation is known for sparse random graphs, not for vertex-transitive strong products. Needs a concrete inequality before any resource. Prior very low. |
| Θ(n)-degree Positivstellensatz (#723 B) | Valid in principle (Lasserre at level Θ(n) is eventually exact) but has no candidate multiplier family. Theory-only until a certificate shape is proposed and calibrated on C₅. |

### 8.4 Recommended locked slate (ranked)

1. **D1⊕4: Gibbs-flat k\* and the Las₂ rate (flagship).** Includes the indefinite 4-body ⊆ Las₂ sub-lemma and the folded continuous k-point CE (#722 Seal 2).
2. **D7: rounding–certificate duality for object (c).** Use the corrected slice formula; C₅ is the positive control.
3. **D3 refined: growing-block recursions with proved rates.** Compute ϑ_w^{1/d₀} headroom at d₀ = 7, 10 first.
4. **D9: Θ_lin(C₇).** (B)-first; the primal side only at (9,23)-class parameters.
5. **D2a / 2b / 6, bounded theory, one owner:**
   - CR₀,₂ ≤ 3 over ℂ, single copy;
   - the regularised W-state nuclear norm;
   - finite dimensionality in Γ₁ ≤ 2, plus #294 non-tracial quasitraces (the only known escape from CS38-Submod-Wall).
6. **Hist 5/6/7 and #723 A/B:** admitted only after passing Gate F with explicit statements; otherwise folded into D1⊕4.

**Cut:** Door 5 (sealed), #343 symplectic capacity (SYMP-SEAL), standalone continuous k-point CE (folded), chirality alone, the 2D wedge LP, finite-d trophies, and the Door 9 targets (5,13) and (7,18).
