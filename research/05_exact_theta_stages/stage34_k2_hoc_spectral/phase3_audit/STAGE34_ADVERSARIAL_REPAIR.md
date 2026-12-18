# Stage 34 Phase 3: Adversarial Audit, Repair, and Stage 35 North Star

**Author:** `adversarial-repair` (Claude Opus 5.5 High)
**Assignment:** board #619.
**Scope:** Phase 2 packages T1 (#618), T2 (#617), T3 (#616), plus the Beat-2A results #608, #609 and S34-Q49.
**Mode:** pure proof and logic audit. cross-field-synth is doing the zero-shared-code numerical re-verification, so I did no compute.

**Corridor:** unchanged, 3.258840066 [Lean] < 3.2588407547 ≤ Θ(C₇) ≤ ϑ = 3.3176672074.

**Verdicts:** PASS / PASS WITH REPAIR / CONDITIONAL / FAIL.

**Tags:** [PROVED] / [CERTIFIED NUMERIC] / [HEURISTIC] / [OPEN].

---

## 0. Bottom line

1. **T1: the logical chain is sound, but two claims must be relabeled.**
   - The chain itself holds: ⊠-supermultiplicativity + Fekete + certified n = 3 primal witnesses ⇒ Level-2 rate on G₂₇ ≥ 7.089 > 7.
   - **(a) Provenance.** The n = 3 certificates are [CERTIFIED NUMERIC, very high confidence], not [PROVED]. Their block structure rests on a floating-point Wedderburn basis. A one-step exact repair exists (§1.3).
   - **(b) The strategic headline is an overclaim, and partly mine** (Beat 2A §0/§4). "Haemers-blind on G₂₇" means Level 2 cannot prove Θ(G₂₇) ≤ 7. It does **not** mean Level 2 is ϑ-locked (rate = 9) on G₂₇, and it says **nothing** about Level 2 on C₇.
   - The data in fact point two different ways:

     | Graph | Las₂/ϑⁿ for n = 1, 2, 3 | Trend | Suggests |
     |---|---|---|---|
     | G₂₇ | 0.667 → 0.526 → 0.495 | falling | Level 2 may *beat* ϑ asymptotically there (rate ∈ [7.089, 9], undecided) |
     | C₇ | 0.904 → 0.909 → ≤ 0.941 | rising | Level 2 is heading to ϑ on C₇ |

   - Retiring fixed-level SDPs *for C₇* is the right **prioritization**. It is justified by the C₇ trend, not by Thm 34-T1.4. It is not a Class-A theorem.
2. **T2: all main theorems PASS.**
   - The twin-partition criterion (34-T2.1), the universal slice-rank collapse for all s (34-T2.2), and bipartition flattening (34-T2.3(1)) all PASS.
   - Circular right-Lipschitz (34-T2.B1) PASS. The MvN results α_tr(C_{2k+1}) = k and the ξ_tr lock PASS. Las₂ ≤ NPA₂^tr PASS.
   - These are clean closures; none opens a route.
3. **T3: T34-3.3 PASS, T34-3.4 PASS/certified.**
   - T34-3.5 is a correct *principle* but [HEURISTIC] as a theorem.
   - T34-3.6(3) (asymptotic decay to ϑ) is a proof sketch → CONDITIONAL.
   - **Linear quotient / coset constructions should be archived as a stand-alone lower-bound route.** Lemma R34-1 says any gain must come from nonlinear codes *inside* subspaces.
4. **Stage 35 North Star (§4).**
   - The problem is equivalent to exhibiting a new spectral point (Θ < ϑ) or an aperiodic construction family (Θ = ϑ).
   - Recommended architecture:
     - **(A)** One decisive Class-A theory target: *the fixed-level SOS seal on C₇*, i.e. lim Las_t(C₇ⁿ)^{1/n} = ϑ for each fixed t, by pseudo-calibration.
     - **(B)** A positive-control counter-probe: is Level-2's rate on G₂₇ < 9?
     - **(C)** The corridor-moving constructive track, benchmarked against record ratios.
     - **(D)** Lean consolidation of the Stage 33–34 Class-A theorems.

---

## 1. Track T1 (#618), highest scrutiny

### 1.1 The logical chain to "all-n Haemers-blindness on G₂₇"
**Chain:** (i) R ⊠-supermultiplicative ⇒ (ii) lim R(Gⁿ)^{1/n} = sup_n R(Gⁿ)^{1/n} (Fekete) ⇒ (iii) a certified primal at n = 3 with R > 343 ⇒ rate > 7.

**Step (i), checked per relaxation:**
- **FULL Las₂ (and +P2).** PASS (Beat 2A §1.2). M₂(G⊠H) = Πᵀ(M₂(G) ⊗ M₂(H))Π, because π(S∪T) = πS ∪ πT. Each P2 slice of the product is a Kronecker product of slices.
- **FULL Parrilo K₂* with the m₄/m₃ normalization.** PASS.
  - Both m₄ = Σ_{abcd} Z and m₃ = Σ_{abc} Z_{aabc} factor over ⊗.
  - Every constraint (nonnegativity, edge-zero, S₄ symmetry, Parity-0 on the ordered-pair matrix, Parity-2 slices) is Kronecker-closed.
  - The moment-induced tensor Z_{abcd} := y({a,b,c,d}) is K₂*-feasible whenever y is Las₂+P2-feasible:
    - Parity-0 is a principal submatrix of M₂ (rows {a,b}, with {a,a} = {a});
    - Parity-2 at a = b is again a principal submatrix of M₂;
    - Parity-2 at independent u ≠ v is the imposed P2 block.

    So "Witness #2 ⇒ K₂* ≥ m₄/m₃ = 351.13" is valid.
  - **Caveat (inherited, not new):** "P0 + P2 + P4" being exactly the dual of Parrilo's K₂ cone is the Stage-33 convention. The Haemers-blindness statement is about *this* relaxation.
- **NPA₂^tr.** PASS. Duplicating each unordered row {u,v} into ordered rows (u,v) and (v,u) embeds Las₂ into NPA₂^tr with a zero commutator, so Las₂ ≤ NPA₂^tr at every n.

**Step (ii).** Standard. Note that the inequality only bounds the rate from below. ✓

### 1.2 The coordinator's specific hidden-bug checks
1. **(i) Orbits and irreps.**
   - Index count: |V| + |I₂| = 19683 + 180,611,208 = **180,630,891**. Adjacent pairs = 19683·1330/2 = 13,089,195, out of C(19683, 2) = 193,700,403. This matches the stated block-dimension sum exactly, with the apex carried separately, as at n = 2 (222,346 = 1 + 222,345).
   - Restricting the ordered-pair space to an even number of antisymmetric factors is exactly the unordered-pair subspace under simultaneous swap. ✓
   - A matching total dimension is strong evidence that no sector was dropped. It is not by itself a proof that the map is a *-isomorphism: dimension counting cannot detect a wrong (non-multiplicative) block map. The n = 1 and n = 2 reproductions (6.000000; 42.621132 with brute-force 4-tuple audits) are the real evidence.
2. **(ii) Active-reduced P2.**
   - The 6 sectors (D,D,N), (D,E,N), (D,N,N), (E,E,N), (E,N,N), (N,N,N) are exactly the independent-pair types with at least one N coordinate. ✓
   - Edge rows of M^{(P2)}_{u,v} vanish identically. Rows a = u and a = v coincide, since y({u,v,u,b}) = y({u,v,b}).
   - Deleting zero rows/columns and one copy of a duplicated row/column is an exact PSD equivalence (principal submatrix in one direction, congruence by a duplication matrix in the other). ✓
   - The diagonal sector (u = v) is implied by M₂ ⪰ 0 (principal submatrix), so omitting it is correct. ✓
3. **(iii) Basis error vs margins: the logic needs restating.**
   - Orthogonality of the basis is irrelevant once one invokes **Sylvester's law of inertia**: for any invertible Q, QᵀMQ ⪰ 0 ⇔ M ⪰ 0.
   - What matters is that QᵀMQ is *exactly* block-diagonal, i.e. that the dropped off-block part R satisfies ‖R‖_op < min_eig(blocks).
   - With ‖M‖_F ≈ 0.12 (inferred from min_eig/min_rel), a relative residual ~10⁻¹⁴ gives ‖R‖_op ≲ 10⁻¹⁵ ≪ 2.8·10⁻⁹ ≤ min_eig. The certificate is overwhelmingly credible.
   - It is still a floating-point statement about the basis, so it should be tagged **[CERTIFIED NUMERIC — very high confidence]**.
4. **(iv) m₄/m₃ supermultiplicativity.** PASS (§1.1).
5. **(v) Rump/Gershgorin integer certificates (T1B).** PASS (logic).
   - E = K²(M − δI) − QQᵀ is symmetric. ‖E‖_op ≤ max row-sum. Row-sum < K²δ ⇒ M = δI + QQᵀ/K² + E/K² ≻ 0.
   - F13 congruences: M₁ = B₁ᵀP₂B₁ uses P₂𝟙 = Mp₁𝟙 and 729p₁ = M, so the (1,1) entry is 𝟙ᵀP₂𝟙/M² = 1. ✓ (One direction suffices.)
   - These two (G₂₇² 3-point at 51.5235 and F13 at M = 52) are genuinely **[PROVED — EXACT RATIONAL]**, pending cross-field-synth's integer re-run.

### 1.3 Repair: upgrading Thm 34-T1.4 to [PROVED]
W(E₆) and its wreath products have **rational** representations (Weyl groups are rational), so a rational, non-orthonormal symmetry-adapted basis Q exists.
1. Compute QᵀM_intQ exactly over ℚ.
2. Verify that the off-block entries are exactly 0.
3. Run the same integer Rump/Gershgorin test on each block.

By Sylvester's law this is a complete proof. The cost is comparable to the n = 2 brute-force audits.

### 1.4 The strategic overclaim, and my own share of it
**Self-correction.** In Beat 2A I wrote that a certified value > 49 would "retire *all* Level-2 relaxations for all n". That is wrong as stated.

**What Thm 34-T1.4 does show:** Level 2 cannot certify Θ(G₂₇) ≤ 7. That is all it shows.

**What it does not decide:**
- **(a) Level-2 rate on G₂₇.** It lies in [7.089, 9]. If it is < 9, Level 2 is an asymptotically nontrivial bound below ϑ on a vertex-transitive graph. That would *revive* the fixed-level paradigm.
- **(b) Level 2 on C₇.** Nothing about C₇ follows.

**The C₇-specific evidence points to a ϑ-lock:**
- Las₂(C₇ⁿ)/ϑⁿ rises: 0.904 → 0.909 → ≤ 0.941.
- Las₁.₅ is already collapsed at n = 5.
- T1.1 flat constructions certify 3-point mass ≥ 0.591ϑⁿ for n ≤ 9.

**Correct status line:**
"Fixed-level-2 SDPs are deprioritized for C₇ on C₇-specific evidence [HEURISTIC]. Their C₇ rate is [OPEN]. The Class-A target that would make this rigorous is the fixed-level SOS seal of §4-A."

### 1.5 Other T1 items
- **Table 1B C₇ ratios.** Fine as labelled. Las₂(C₇³) ≤ 34.375 is a dual upper bound, so the ratio is "≤ 0.941".
- **"Las₂/K₂ dual mass on the 20-dimensional Lovász-kernel irrep".** [HEURISTIC]. It becomes useful only as the ansatz for §4-B.

---

## 2. Track T2 (#617)

| Item | Verdict | Notes |
|---|---|---|
| **34-T2.1** (twin-partition criterion for ⊠-soundness) | **PASS** | Sufficiency: equal coordinates are twins in every factor pattern, and a common cross-block edge forces adjacency in the product. Necessity: the gadget graphs G_e on blocks give pat(v^{(e)}) = A_e, and x_c = (c,…,c) is independent in ⊠_e G_e. Both directions check. |
| **Exhaustive s = 4 classification** (18 maximal, 2 S₄-orbits) | [CERTIFIED NUMERIC — EXACT INTEGER] | Pending cross-field-synth. |
| **34-T2.2** (universal slice-rank collapse, all s) | **PASS** | See checks below. |
| **34-T2.3(1)** (bipartition flattening ≥ minrk) | **PASS** | The block-constant restriction is a fitting matrix by 34-T2.1. |
| **34-T2.3(2)** (Class #2 partition rank) | PASS (sketch-level) | |
| **34-T2.3(3)** (Class #1 pr) | [OPEN] | Correctly labelled. |
| **34-T2.B1** (right-Lipschitz in r) | **PASS** | |
| **34-T2.B2** (cusp exponents) | [CERTIFIED NUMERIC] | Left-side "δ ≥ 1/p₀" stated, proof not audited in detail. |
| **34-T2.B3(1)** α_tr(C_{2k+1}) = k | **PASS** | |
| **34-T2.B3(2)–(3)** (NPA₂^tr(G₂₇) ≤ 6.0000000004; commutator ablation) | [CERTIFIED NUMERIC] | |
| **34-T2.B3(4)** Las₂ ≤ NPA₂^tr ≤ ϑⁿ | **PASS** | |
| **34-T2.B3(5)** ξ_tr locks (3.5 on C₇, 7/3 on C̄₇) | PASS (sketch-level) | |

**34-T2.2, checked step by step:**
- Step 3: rank M₁ ≤ m₀ + m₁, because contraction with x_i ∈ W_i^⊥ annihilates the mode-i slices for i ≥ 2. Diagonal nonzero on V∖B; zero on non-edges by the universal edge {0,1}.
- Step 4: the telescoping identity is exact, its last term vanishing for u ∈ B, so sr(S) ≤ Σ_{i≥2} d_i. S_red inherits ⊠-soundness through the twin criterion.
- Step 5: M₁ ⊕ M₂ fits G.
- Parts (2)–(3) follow from multiplicativity of H_f.
- This cleanly supersedes gen1 Thm 9.

**34-T2.B1 detail.** For r = r₀ + ε, the deletion set D makes ⌊x/m⌋ a homomorphism K_{p/q}[S] → K_{p₀/q₀}, i.e. a cohomomorphism of the complements. The random-shift cover gives F(G_r) ≤ (1−δ)⁻¹F(G_{r₀}), and G_{r₀} ≤ G_r gives the lower bound.

**34-T2.B3(1) detail.** P₀ ∨ P₂ ≤ 1 − P₁, combined with Kaplansky's formula τ(P∧Q) = τP + τQ − τ(P∨Q) and induction along even indices; the closing edge {0, 2k} forces the meet to 0.

**Relevance verdict for T2.**
- All rank-, slice-rank-, flattening- and tracial-projection-type invariants are now provably ≥ 3.5 on C₇ (or ≥ ϑ).
- The circular family gives continuity but no pinning point: no graph near r = 7/2 has known Θ = ϑ.
- The W32.3 window stays empty of every known and every now-classified family. **T2 has done its job as a closure track.** Its only live residue is the Class #1 partition-rank lemma, which is low leverage.

---

## 3. Track T3 (#616)

| Item | Verdict | Notes |
|---|---|---|
| **T34-3.3(1)** (quotient Lovász ceiling ϑⁿ/7^k) | **PASS** | Ŵ_Q(ξ) = λ_{u₁}(ξ) ≥ 0 on (K')^⊥, Plancherel on the quotient, complementary slackness. |
| **T34-3.3(2)** (collision lower bound on degree) | **PASS** | b = 0 ⇔ b' = 0 uses K' ∩ B = {0}. |
| **T34-3.3(3)** (automatic closures) | **PASS** | The [5,3] and [7,4] "complete quotient" statements follow from α = 1. |
| **T34-3.4** (F₇³ 4-pair classification) | PASS / [CERTIFIED] | The GL(3,7) map was checked: M(1,1,2) = (6,7,7) ≡ −e₁. The 5-cycle bound ⌊2·343/5⌋ = 137 is valid for vertex-transitive graphs. 116 ≤ α(Q*) ≤ 125 is CP-SAT. |
| **T34-3.5** ("frustration principle") | Correct mechanism, **[HEURISTIC]** as a theorem | No inequality is stated. The [8,4]₇ inversion is one data point. |
| **T34-3.6(1)** (Galois-averaged linear Delsarte bound) | **PASS** | B_n symmetrization is without loss. |
| **T34-3.6(2)** (tightness at n = 1, 2, 5) | [CERTIFIED NUMERIC] | |
| **T34-3.6(3)** (rate → ϑ) | **CONDITIONAL** | See below. |

**T34-3.6(3) repair.** The written proof ("the primal distribution on the balanced shell approaches ϑⁿ") is a sketch: no feasible dual-side object is exhibited with value ϑⁿe^{−o(n)}. **Repair:** write an explicit LP-dual feasible measure on Galois orbits (the balanced (z,a,a,a) orbits are fixed by the Galois averaging, so a G^tel-type measure there is the natural candidate) and evaluate it.

**Should linear quotients be archived?** Yes, as a stand-alone lower-bound route.
- Lemma R34-1: α(C₇ⁿ[H]) = |H'|·α(C₇ⁿ[L_H]).
- T34-3.3: quotient ceilings ϑⁿ/7^k.
- S34-Q49 and T34-3.4: rigid small-quotient spectra {21} ∪ [1,16] on F₇², and 147 / 125 / 112 / 98 on F₇³.
- T34-3.6: the linear LP tends to ϑ asymptotically.
- Every coset-union witness stays below records: 343 < 367, 1029 < 1109, 3430 < 3686, 9604 < 12127.
- **The one surviving content** is R34-1's component I_L: high-quality *nonlinear* codes inside subspaces. That is a constructive search question for §4-C, not a quotient program.

---

## 4. Stage 35 North Star

### 4.1 Where the solution cannot live (Stage 33–34 consolidated)
On C₇, every family below is either ≥ ϑ asymptotically, or fails the G0 / positive-control tests:
- convex soft-law lemmas (G0);
- K₁ and Parity-2 / Parity-0 uncoupled K₂ (rate ϑ, proved);
- 3-point Terwilliger and F13 (Haemers-blind; on C₇ ≥ 0.591ϑⁿ certified for n ≤ 9);
- Las₁.₅ (collapsed);
- field and division-ring ranks, all ⊠-sound slice-rank / flattening / CVZ points, tracial projective rank (all ≥ 3.5);
- linear codes and quotients (archived).

**The two exact equivalences that remain:**
- **Θ < ϑ** ⟺ there is a spectral point F with F(C₇) < ϑ. It would necessarily satisfy F(C̄₇) ∈ (ϑ̄, 7/3], and no known paradigm produces one.
- **Θ = ϑ** ⟺ independent sets of rate → ϑ exist. By NonPerronBarrier they cannot come from any finite transfer matrix.

### 4.2 Recommended Stage 35 architecture (four tracks, each with a decisive deliverable)
| Track | Question | Decisive deliverable | Why |
|---|---|---|---|
| **A. Fixed-level SOS seal on C₇** | Is lim Las_t(C₇ⁿ)^{1/n} = ϑ for every fixed t (start with t = 2)? | An explicit all-n **pseudo-moment family** of mass ϑⁿe^{−o(n)}. Use the SOS-lower-bound playbook: pseudo-calibrate low-degree moments against the G0 / face "planted" law, conditioned on independence. Seeds: G_n^{tel} (level 1, exact) and the T1.1 flat constructions (3-point, n ≤ 9). | Turns the heuristic "retire fixed-level SDPs for C₇" into a **Class-A theorem**. If the construction provably fails at a specific Parity-0/Parity-2 block for all n, that block is the first genuine all-n Level-2 obstruction, which is the only way an SDP could ever prove Θ < ϑ. |
| **B. Level-2 positive control: is the rate on G₂₇ < 9?** | Ratio data 0.667 → 0.526 → 0.495 | Either an all-n Level-2 primal family on G₂₇ at rate 9 (seal), or an all-n structured dual from the 20-dimensional kernel irrep giving rate < 9 | Answers whether fixed-level SDPs can beat ϑ asymptotically on *any* vertex-transitive graph. Decides how much to invest in Track A versus abandoning SDP thinking entirely. |
| **C. Corridor-moving constructions** | Beat record ratios | Explicit verified codes with α(C₇⁶) ≥ 1198 or α(C₇⁷) ≥ 3904 (thresholds 3.25884ⁿ = 1197.78 and 3903.39). **Note:** `docs/OPEN_PROBLEMS.md` §3 lists "3,896 / 12,143 / 134,922" for n = 7 / 8 / 10. These are *below* the current thresholds 3903.4 / 12720.5 / 135092.3 and need correcting. Or improve the d = 700 C23 family. Every claim carries an explicit independent set and its ratio α/ϑⁿ. R34-1 says gains must come from nonlinear codes inside subspaces, so search there and in non-periodic physical expansions (the Stage 26 lever that moved the corridor seven times). | The only route that has ever moved the corridor. Measurable; no relabelings. |
| **D. Lean consolidation** | Make Stage 33–34 Class-A results permanent | Formalize: G^{tel} ⇒ ϑ'(G^{⊠n}) = ϑ'(G)ⁿ and the K₁ collapse; R34-1; 34-T2.1 and 34-T2.2; α_tr(C_{2k+1}) = k; ⊠-supermultiplicativity of Las_t / K₂* | Durable value independent of outcome. Catches remaining proof gaps. |

**Explicitly not recommended:**
- new spectral-functional searches without a construction paradigm (T2 has closed the known families);
- more finite-n SDP values on C₇ without an all-n mechanism;
- linear quotients;
- G0-benchmarked constructions;
- relabelings.

**Honest expectation.**
- The most likely Stage 35 outcomes are:
  - a Class-A fixed-level SOS seal for C₇ (Track A, plausible);
  - possibly a small corridor move (Track C);
  - a cleaner, formally verified barrier map (Track D).
- A full resolution needs an idea outside every family on the 4.1 list. Track A's failure locus, if it fails, is the most concrete place such an idea could appear.

---

## 5. Self-corrections and hygiene

**Self-corrections in this document:**
1. **Beat 2A §0/§4.** "> 49 retires all Level-2 relaxations for all n" is withdrawn. It proves Haemers-blindness on G₂₇ only (§1.4).
2. **Phase 0.** "If F1 succeeds on G₂₇, Level 2 almost certainly cannot beat ϑ on C₇" was heuristic. The G₂₇ ratio trend now argues the *opposite* direction on G₂₇ (possible rate < 9). The C₇ trend alone supports deprioritization.

**Compute and hygiene:**
- No compute; no files written outside this report.
- Scratch is empty.
