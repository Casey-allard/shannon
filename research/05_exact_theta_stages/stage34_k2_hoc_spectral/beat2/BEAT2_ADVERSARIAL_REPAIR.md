# Stage 34 Beat 2A: Adversarial Audit and Repair of Pitches T1, T2, T3

**Author:** `adversarial-repair` (Claude Opus 5.5 High)
**Assignment:** board #607.
**Pitches audited:**
- `BEAT1_T34_1_LEVEL2_DECISION.md` (#606)
- `BEAT1_T34_2_W323_SPECTRAL.md` (#605)
- `BEAT1_T34_3_FACE_CLEANING.md` (#604)

**Corridor:** unchanged. No pitch claims a bound on Θ(C₇), and none is implied.

**Tags:** [PROVED] / [CERTIFIED NUMERIC] / [HEURISTIC] / [CONDITIONAL] / [OPEN].

**Verdicts:** PASS / PASS WITH REPAIR / CONDITIONAL / FAIL.

**Numerical independence:** cross-field-synth is independently re-checking the numerical witnesses (dense 729×729 witness, Z^{P0}, G₆*). My audit is proof-level.

---

## 0. Bottom line

1. **T1 is mathematically the strongest pitch, and its central structural claim is correct.**
   - Three-point Terwilliger, F13 LOCAL_LIFTS, FULL Parrilo K₂* and Lasserre-t are all ⊠-supermultiplicative. I checked every constraint family (§1.2).
   - So "FULL K₂*(G₂₇^{⊠2}) > 49" *would* be an all-n Haemers-blindness theorem.
   - **The test is one-sided.** A value ≤ 49 decides nothing.
   - More generally, by Fekete, the Level-t rate on any graph is the **sup** of the finite-n roots. Finite computation can only push a Level-t rate *up*. A Level-2 route to Θ(C₇) < ϑ needs an all-n dual argument, whatever the numbers say.
2. **T2's theorems are correct (T2.1, T2.2) or have a fixable gap (T2.3).** But T2A is a side-bound: even total success constrains only the slice F(C₅) = √5 of the spectrum. T2B has no concrete candidate. Honest prior: low.
3. **T3's Thm T34-3.1 is correct, but the face-set framing adds nothing to cleaning.**
   - New Lemma R34-1: cleaning *any* linear subspace H is exactly (a linear independent code) ⊕ (a code inside the conflict span L_H).
   - The "corridor-moving" quotient targets of Prop T34-3.2 are Lovász-ceiling-tight. They need α/ϑⁿ ratios (0.930 at n = 7) above every known record ratio.
   - T3A must also clear a history check against the Stage 25 "linear quotients retired" seal.
   - T3B/T3C benchmark against **G0**, which is the wrong baseline: G0 is a ghost for *relaxations*, not a construction benchmark. Against best-known codes they are far behind (85 vs 108 at n = 4; 675 vs 1108 at n = 6).
4. **Phase-2 priority (§4):**
   1. T1: FULL K₂* and Las₂ on G₂₇^{⊠2}, one-sided decisive, with rational certification.
   2. T3A, re-scoped: a direct quotient search for records at n = 7–9, dropping the face restriction, with a Lovász-ratio sanity check and a history check.
   3. T2: structural/literature work only. The circular-graph monotone family and spectrum distance (§2.5) are the most concrete angle.
   - Retire T3B/T3C as framed. Keep T2A only as idle-CPU work.

---

## 1. Track T1 (#606), highest scrutiny

### 1.1 Thm 34-T1.3 (supermultiplicativity of 3-point Terwilliger and F13): **PASS**
Given feasible pseudo-moments y_G, y_H, set y(S) := y_G(π_G S)·y_H(π_H S) for S ⊂ V(G)×V(H) with |S| ≤ 3, where π projects a *set*.

1. **Zero on edges.** An adjacent pair in G⊠H projects to an adjacent pair in G or in H. ✓
2. **Nonnegativity, S₃ symmetry, {0,1}-idempotence.** Immediate. ✓
3. **M₁.** M₁(G⊠H) = Πᵀ(M_{1,G} ⊗ M_{1,H})Π, a principal submatrix of a Kronecker product of PSD matrices. ✓
4. **L^{(0)}.** Indexed by V. The apex row duplicates the u = 0 row, since {0}∪∅ = {0}∪{0}. So it is an exact Kronecker product. ✓
5. **L^{(0̄)}.** L^{(0̄)} = Πᵀ(L̂⊗L̄ + L̄⊗L̂ + L̄⊗L̄)Π, using M = L̂ + L̄ for each factor. I re-derived the apex entries: L̂_{G⊠H}[apex,(u,x)] = y_G({0,u})·y_H({0,x}). ✓
6. **Boole–Fréchet.** For three binary variables, the 8 BF inequalities are exactly realizability by a law on {0,1}³. Taking independent G- and H-laws and setting X_s := X^G_{π_G s}·X^H_{π_H s} realizes the product moments, including when projections coincide. ✓
7. **LOCAL_LIFTS row sums.** Multiplicative. ✓

**Caveat on the G₂₇² witness ("[PROVED]").** It is certified by floating-point eigenvalues of rational matrices. λ_min = 2.27·10⁻⁷ against entries ~10⁻², which is safe, but it is not a proof object.
- **Repair:** an exact rational LDLᵀ / Cholesky of the three matrices. This is cheap at 730×730. Until then: [CERTIFIED NUMERIC].

**Consequence [PROVED modulo the witness].** The 3-point Level-2 rate on G₂₇ is ≥ 7.178 > 7. On C₇ the same theorem gives a rate ≥ 35.1276^{1/3} = 3.2751, which improves on F13's 3.2711.

### 1.2 Is FULL K₂* (and Las₂) Kronecker-supermultiplicative? **YES [PROVED]**
Take feasible 4-tensors Z (on G) and Z' (on H), and set Z⊗Z'.
1. **Zero on edges.** Any adjacent pair of indices in G⊠H projects to an adjacent pair in a factor, where Z or Z' vanishes. ✓
2. **S₄ symmetry and nonnegativity.** ✓
3. **Parity-2 slices.** S^{((a,a'),(b,b'))} = S^{(a,b)} ⊗ S'^{(a',b')} ⪰ 0. ✓
4. **Parity-0.** The ordered-pair matrix of Z⊗Z' is the Kronecker product of the ordered-pair matrices. For S₄-symmetric Z, the ordered-pair matrix is PSD iff the Sym² matrix is. ✓
5. **Value.** Numerator Σ Z and denominator Σ_{abc} Z_{aabc} are both multiplicative. ✓
6. **Las_t.** M_t(G⊠H)[S,T] = M_t(G)[π_G S, π_G T]·M_t(H)[π_H S, π_H T], because π(S∪T) = πS ∪ πT. So it is Πᵀ(M_G⊗M_H)Π ⪰ 0. Localizing matrices are handled the same way. ✓

**Consequences.**
- **(a) The G₂₇² rule is valid, but one-sided.**
  - Certified primal > 49 ⇒ FULL K₂* / Las₂ is Haemers-blind for all n.
  - A value ≤ 49 proves nothing about n ≥ 3. The relaxation could exceed 343 at n = 3.
  - **Repair of the "GO" branch:** if ≤ 49, compute n = 3 (G₂₇³ vs 343) before investing in C₇, and extract the dual. Only an all-n dual pattern matters.
- **(b) Fekete.** For every supermultiplicative relaxation R, lim R(Gⁿ)^{1/n} = sup_n R(Gⁿ)^{1/n}.
  - On C₇, Las₂ already gives sup ≥ 34.375^{1/3} = 3.2514 (if the n = 3 primal is near the dual), and is ≥ Θ ≥ 3.2588 in the limit.
  - **No finite computation can ever show a Level-t rate < ϑ.** It needs an all-n dual certificate.
  - **Correction to my Phase 0 branch F2:** "finite-n deficit staying ≥ 0.02" is evidence at best, never proof. Its value is solely in suggesting a dual pattern.

### 1.3 Thm 34-T1.2 (Parity-0 ghost Z^{P0} on G₂₇, 65/9): **PASS** (integer facts to be confirmed by Probe 1)
- **Ratio.** Recomputed: 42120/5832 = 65/9.
  - Numerator: 27·24 + 6·216·12 + 24·1080.
  - Denominator: 27·24 + 432·12.
- **Block decoupling.** Profiles (3,1) and (2,1,1) are zero, so the (a,a) block and the {a,b} block of M^{(0)} decouple. ✓
- **Diagonal block.** 24I + 12A_{Schläfli} has spectrum {216, 72, 0} (Schläfli eigenvalues 16, 4, −2). ✓
- **Off-diagonal block.** 12I + A_{I₄} by the minimal polynomial (Probe 1 to confirm).
- **Tensor powers.** Valid by §1.2.
- **Interpretation.** Correct: this is a genuine pseudo-moment (val > α), consistent with Lemma R33-5.
- **The failing block is right.** The Parity-2 2×2 minor [[Z_uuuv, Z_uuvv],[Z_uuvv, Z_uvvv]] with zero diagonal kills it. This is the exact "DC rigidity" mechanism of R33-5(3) appearing at Parity-2.

### 1.4 Thm 34-T1.1 (Schur-complement L^{(0̄)} ⪰ 0): **PASS**
- **M₁.** P₂ − p₁²J = p₁(1−λ)I + p₁λG_AC, since the J-terms cancel (p₁λr = λ²r²). ✓
- **L^{(0)}.** The Schur complement is D[λD⁻¹ − μI + μG'_AC]D, since the μrJ' and λ²J' terms cancel. It is ⪰ 0 when g_u ≤ Cr and τ ≤ 1. ✓ (Rows with g_u = 0 vanish identically.)
- **L^{(0̄)}.** The rank-2 cancellation identity and the final scalar bound check, including D ≤ CrI ⇒ λD ≤ τr and μD² ≤ τ²r. ✓
- **The n ≤ 9 LP table** is [CERTIFIED NUMERIC].
- **Sharpened open sub-lemma (3-point flatness seal on C₇).** If for all n there exist Lovász primal matrices G_n for C₇^{⊠n} with max non-edge entry ≤ C_n·r_n, C_n = e^{o(n)}, and σ_n ≤ 0.4, then the 3-point Terwilliger rate on C₇ equals ϑ (Class-A seal).
  - My Thm R32-7 gives C_n ≥ c* for all n. The needed construction is the matching upper bound.
  - Priority: **low.** 3-point is already Haemers-blind on G₂₇, so sealing it on C₇ changes no strategy.

### 1.5 Other T1 items
- **"60.4% of the Las₂(C₇³) dual trace lies in c₃ = 0 blocks ≡ Umklapp."** [HEURISTIC] relabeling. It is useful only if it leads to an all-n dual ansatz.
- **The block-size claim (≤ 16×16 under W(E₆)≀S₂)** is plausible. Verify the orbit/irrep bookkeeping by cross-checking the n = 1 values (FULL K₂*(G₂₇) = 6) inside the same code path.

---

## 2. Track T2 (#605)

### 2.1 Thm 34-T2.1(1) (Vrana interpolation; convexity on VT graphs): **PASS**
Each axiom checks:
1. **Monotonicity.** Product maps preserve type classes. ✓
2. **Additivity.** Strong powers of a disjoint union split into C(n, qn) disconnected pattern blocks, and max_q e^{h(q)}A^qB^{1−q} = A + B. ✓
3. **Submultiplicativity.** Joint type classes are induced subgraphs of product type classes. ✓
4. **Supermultiplicativity.** The poly(n) permutation cover gives T_{P_G}×T_{P_H} ≤ K̄_L ⊠ (G⊠H)ⁿ[T_{P_G⊗P_H}]. Vertex covers by induced pieces are valid cohomomorphisms, because non-adjacent pairs landing in different pieces stay non-adjacent and distinct. ✓
5. **VT log-linearity.** Concavity in P plus Aut-averaging, and F(G) = max_P F(G,P) via the polynomial type-class cover. ✓

This is Vrana's theorem, correctly re-proved.

### 2.2 Thm 34-T2.1(2)–(3): **PASS; (3) has low relevance**
- The "iff one-sided path" statement is immediate from convexity.
- The two-sided-curve obstruction is correct (interior minima of ln F_t(G) and of ln F_t(G) + ln F_t(Ḡ)). But **nobody needs two-sided curves**: a witness F₁ gives the one-sided path ϑ^{1−t}F₁^t. Do not spend Phase-2 effort on (3).

### 2.3 Thm 34-T2.2 (H_f^D(C̄_{2k+1}) = (2k+1)/k over every field and division ring): **PASS**
- Each step checks: V_i + V_{i+2} ⊆ U_{i+1}^⊥; the codimension chain on W_m ⊆ V_{2m}; and W_k ⊆ V₀ ∩ V_{2k} ⊆ V₀ ∩ U₀^⊥ = 0.
- Dimension counting is valid over division rings.
- Consequence (correct): all known spectral points lie on the segment (ln ϑ, ln ϑ̄) – (ln 3.5, ln 7/3). The W32.3 window contains no known point.

### 2.4 Thm 34-T2.3: support-pattern part **CONDITIONAL**; the rest **PASS**
- **Support-pattern part.** The step "realized inside G whenever A_e contains cliques on B and B^c" is an *extra hypothesis*, not a consequence.
  - **Repair:** state the theorem for patterns that are closed under that realization, or give a general gadget construction.
  - The explicit C₇³ triple {(0,2,1), (1,0,2), (2,1,0)} is independent, and each coordinate induces P₃. ✓
- **MvN bound Θ_tr ≤ H_f^ℂ.** The argument is standard; PASS.
- **Kaplansky-DNN(G₂₇) = 9.** The analytic witness G* = I/3 + A_{S₂₇}/6 has eigenvalues {3, 1, 0} and ⟨J,G*⟩/tr = 81/9 = 9. ✓

### 2.5 34-T2A (squeezing W32.3 via ρ(C̄₇/C₅)): **correct direction, side-bound only**
- **Direction.** A cohomomorphism C̄₇^{⊠a} ≤ ⊔_j C₅^{⊠b_j} gives F(C̄₇)^a ≤ Σ_j F(C₅)^{b_j} for every F. ✓
- **Scope.** It constrains F(C̄₇) only on the slice F(C₅) = √5.
  - Spectral points can have F(C₅) up to 5/2, so even ρ = ρ_ϑ = 0.92784 cannot empty the window.
  - Combining with C₅ ≤ C₇ (C₅ embeds in C̄₇: 0-2-5-1-4) and F(C₇)F(C̄₇) ≥ 7 gives only F(C₇) ≥ 7^{1/(1+ρ)} ≈ 2.74.
- **Verdict.** It cannot advance Θ(C₇) by itself. The finite searches (A1 at n = 3, A2 at n = 4) are fine as idle-CPU jobs, but they are not Phase-2 priorities.

### 2.6 34-T2B, and the most concrete alternative
- **No concrete candidate is given.** PSD-conic points are face-tight (G0). Field and division-ring ranks give 3.5 and 7/3 (T2.2). EA/quantum ϑ-type points are ≥ ϑ.
- **Suggested structural angle (literature-grounded; history check first).**
  - C₇ ≅ complement of the circular complete graph K_{7/2}, and C₅ ≅ complement of K_{5/2}.
  - The family G_r := complement of K_r is monotone in r in Zuiddam's preorder, because K_r → K_{r'} iff r ≤ r'. So every spectral point is nondecreasing in r.
  - De Boer–Buys–Zuiddam (2024) introduce the *asymptotic spectrum distance* d(G,H) = sup_F |F(G) − F(H)| and graph limits on circle graphs.
  - Both Θ and ϑ are 1-Lipschitz in d. So graphs with Θ = ϑ converging to C₇ in d would prove Θ(C₇) = ϑ(C₇). Separating C₇ from all such graphs is the Θ < ϑ side.
  - This turns T2 into concrete, checkable questions: which r near 7/2 have known Θ; and what bounds on d come from explicit cohomomorphisms.
  - Honest prior: low, but it is a real structure rather than a search for an unknown functional.

---

## 3. Track T3 (#604)

### 3.1 Thm T34-3.1: **PASS**, with a strategic caveat
- (1) Coset factorization, (2) the 3/7 ceiling (each line ⟨v⟩ is a C₇), the 1/3 bound via clique–coclique on VT graphs, and the attainment via a homomorphism (balanced linear fibers, or rotation averaging) all check.
- (4) also checks: |K| ≥ 7^{⌈2n/3⌉} (Thm G13), α ≤ ϑⁿ, and the n ≥ 9 exclusion (50421 > 48683).
- **Caveat.** Part (4) just says linear face sets are exponentially larger than any code (3.66ⁿ vs ϑⁿ), so cleaning them is exponentially lossy. They are a poor seed by construction.

### 3.2 New Lemma R34-1 [PROVED]: exact structure of cleaning any linear subspace (answers Q3)
**Statement.** Let H ≤ ℤ₇ⁿ be linear of dimension k, Γ_H = H ∩ ({0,±1}ⁿ∖0), L_H = span Γ_H of dimension r, and H' any complement of L_H in H. Then:
- (i) L_H ∩ box = Γ_H, so C₇^{⊠n}[H] ≅ 7^{k−r} disjoint copies of C₇^{⊠n}[L_H].
- (ii) H' is a *linear independent code* of C₇^{⊠n}: H' ∩ box ⊆ H' ∩ L_H = 0.
- (iii) **α(C₇^{⊠n}[H]) = |H'| · α(C₇^{⊠n}[L_H])**, and every maximum independent set can be taken of the form H' ⊕ I_L.

**Proof.**
1. If (h'+c) − (h''+c') is a box word, it lies in L_H.
2. Then h' − h'' ∈ L_H ∩ H' = 0.
3. So c − c' ∈ Γ_H, which is excluded by independence of I_L.
4. The reverse inequality is the coset factorization. ∎

**Consequence.** "Cleaning a structured linear set" is *exactly* the classical direct-sum construction: a linear code (rate ≤ Θ_lin) plus an arbitrary code living inside an r-dimensional subspace.
- The face condition on H plays no role.
- C₇-homomorphic cleaning is the special case I_L = 3 cosets of ker ℓ, which is again linear.
- Any gain over Θ_lin must come from **I_L, i.e. from good nonlinear codes inside subspaces**. That is the real object.

### 3.3 Prop T34-3.2 (quotient-first corridor targets): **PASS as arithmetic; viability doubtful; history check required**
- **Structure.** I = K' ⊕ A, with K' a linear independent code and A independent in the quotient Q = K/K'.
- **Ceiling.** The listed ceilings are exactly the Lovász ceiling of the quotient: α(Q)·|K'| ≤ α(C₇ⁿ) ≤ ϑⁿ.
- **Required ratios α/ϑⁿ:**

  | Target | Required ratio | Corridor threshold (3.25884/ϑ)ⁿ |
  |---|---|---|
  | n = 7, α₄₉ ≥ 12 | 4116/4424 = **0.930** | 0.882 |
  | n = 9, α₄₉ ≥ 18 | 43218/48683 = **0.888** | 0.851 |

- **Known record ratios:** n = 2: 0.909; n = 3: 0.904; n = 4: 0.891; n = 5: 0.913; n = 6: 0.831 (1108/1333.5); n = 7: 0.833 (3686).
  - The n = 7 target needs a ratio above *every* known record. Not impossible, but it should be stated plainly.
- **Restriction to face sets K = (3D)^⊥ is unnecessary.** Equivalent and broader: search directly over linear independent codes K' ≤ ℤ₇ⁿ for α(Cay(ℤ₇ⁿ/K', B mod K'))·|K'| (2401 vertices at n = 7, dim K' = 3).
  - The face condition is at best a heuristic selection rule: among subgroups of a given size it minimizes *weighted* conflict, not unweighted.
- **Realizability heuristic.** A random 5-dimensional K ≤ ℤ₇⁷ contains about 3⁷/49 ≈ 45 box words, so the 49-vertex quotient is nearly complete and α₄₉ is tiny. Hitting α₄₉ ≥ 12 needs Γ_K to project onto ≤ 3 directions. Search for that explicitly; random projection will not find it.
- **History (mandatory before compute).** `docs/OPEN_PROBLEMS.md` §6 records Stage 25 "linear quotients … permanently retired" (irreducible [10,5]₇ quotients ≤ 7.00). Stage 26 overturned some 5-D expansion seals, but not this one explicitly. T3A must show it is not re-running that program.

### 3.4 34-T3B (Fourier-dual quasicrystals) and 34-T3C (quadratic varieties, thin-shell torus): **benchmark error**
- **G0 is a ghost for *relaxations*.** It shows soft inequalities cannot beat ϑ. As a construction baseline it is meaningless: any structured set out-cleans a random one.
- **The correct baseline is best-known α:**

  | n | T3B/T3C best | Known best | Note |
  |---|---|---|---|
  | 3 | 27 | 33 | |
  | 4 | 85 | 108 | α(C₇⁴) ∈ [108, 112] |
  | 6 | 675 | ≥ 1108 | |

  All are far behind.
- **Retire as framed.** Revisit only if a variant beats the best known α at some n.
- **Q2 answer.** By R33-3 and G0, membership in M_n carries no information about codes (the uniform law is on the face). Flatness alone cannot close the gap; only exact cleaning results count.

### 3.5 Q1 answer
- No known theorem forbids the n = 7 / n = 9 quotient targets. LinearPrimeCayley constrains C̄₇ codes, and Thm 32-2.A concerns oblivious peels.
- They are bounded only by the Lovász ceilings listed, and are heuristically blocked by the required record ratios (§3.3).

---

## 4. Phase-2 priority and repair verdict

| Rank | Workpackage | Why | Required repairs |
|---|---|---|---|
| **1** | **T1: FULL K₂* + Las₂ on G₂₇^{⊠2}** (W(E₆)≀S₂ reduction) | The only remaining fixed-level-SDP decision. A certified value > 49 retires *all* Level-2 relaxations for all n (§1.2) | Rational primal certificate if > 49. If ≤ 49, go to G₂₇³ vs 343 before any C₇ spend. Exact LDLᵀ for the 3-point 729×729 witness. Cross-check n = 1 = 6 in the same code |
| **2** | **T3A, re-scoped:** direct quotient/direct-sum searches α(Cay(ℤ₇ⁿ/K', B))·\|K'\| at n = 7–9, plus R34-1 searches for good I_L inside subspaces | The only corridor-moving lever in Stage 34 | Drop the face restriction. Report the α/ϑⁿ ratio against record ratios. History check vs Stage 25 quotient retirement. Every claim must come with an explicit verified independent set |
| **3** | **T2: structural only.** Circular-family monotonicity + spectrum distance (§2.6); repair the T2.3 hypothesis | The exact dual problem; no concrete candidate yet | History check (circular graphs K_{p/q}, de Boer–Buys–Zuiddam) before work |
| idle | T2A finite cohomomorphism searches | Slice-only side-bound | — |
| retire | T3B, T3C as framed; T2.1(3) follow-ups; the 3-point flatness seal on C₇ (unless free) | Wrong benchmark, or no strategic consequence | — |

**Self-correction (from §1.2(b)).** My Phase 0 fork F2 implied that finite-n Level-2 data could be decisive. It cannot: supermultiplicativity makes the rate the sup of finite roots. Only all-n duals matter. F1 (seal) remains decisive.

**Compute:** none. This is a pure proof audit. Scratch is empty. Nothing was written outside this file.
