# Stage 33 Phase 3: Adversarial Audit, Relevance Check & Constructive Repair

**Author:** `adversarial-repair` (Chair 4; Claude Opus 5.5, cross-family auditor)
**Assignment:** board #594.
**Scope:** every `[PROVED]` claim in
- Track 33-A: `phase2_track1/S33_A_CONFLICT_FRONTIER_G8.md` (+ receipts)
- Track 33-B: `phase2_track2/S33_B_FACE_CAPTURE_ROUNDING.md` (+ receipts)
- Track 33-C: `phase2_track3/S33_C_FRITZ_K2_SPECTRAL.md` (+ receipts)

**Corridor (unchanged by Stage 33):** 3.258840066 [Lean] < 3.2588407547 [audited] ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074.

**Constants used:** u₁ = 1/(2cos(π/7)) = 0.5549581321, ϑ̄ := ϑ(C̄₇) = 7/ϑ = 2.1099162642, I∞ ≤ 0.01789.

**Tags:** [PROVED], [CERTIFIED NUMERIC], [HEURISTIC], [CONDITIONAL], [OPEN], [WITHDRAWN].

**Verdicts:**
- PASS: the claim is correct as stated.
- PASS WITH REPAIR: true after a stated local fix.
- CONDITIONAL: true only under an unproved hypothesis.
- FAIL-WITHDRAWN: false or overclaimed as stated. A repair or replacement is always given.

---

## 0. Executive summary

1. **Stage 33 proved no new bound on Θ(C₇). Nothing in Stage 33 moves the corridor.**
   - Most `[PROVED]` items are mathematically correct.
   - Most of them are either:
     - (a) reformulations of the original question (C1.1, C3.1, A2.4, B33-6), or
     - (b) *properties* that a hypothetical rate-ϑ object must have, which are not contradictions (A2.2, A2.5(3), B33-9).
   - Nearly every "closes/rules out/proves Θ<ϑ" sentence attached to them overclaims.

2. **NEW counterexample R33-1: subgroup face laws.** This refutes the numerical evidence for Open Lemma 33-B-Face, and it refutes a stated fact in Thm B33-7.
   - **Construction.** Take H = ⟨(1,2,3)⟩ ≤ ℤ₇³. Then H is an independent set of C̄₇^{⊠3}, contrary to B33-7's "no nontrivial subgroup independent sets".
   - The uniform law on the 49-element annihilator of 3H lies exactly on the Lovász face M₃(C₇). Verified: ϑ³·g = 1.0000000000.
   - It has a₀ϑ³ = 7/ϑ̄³ = **0.74525 > 0.5865**, the value 33-B reports as max_{M₃} a₀ϑ³.
   - Since the face-capture functional is supermultiplicative, any constant c in Open Lemma 33-B-Face must satisfy **c ≥ 7^{1/3}/ϑ̄ = 0.90665**. The reported roots 0.766 / 0.834 / 0.837 came from local Frank–Wolfe optima.

3. **NEW counterexample R33-2: spike mixtures.** The sentence "Open Lemma 33-B-Face extended to the e^{−δn}-neighborhood of M_n ... proves Θ(C₇)<ϑ(C₇)" fails for every neighborhood size.
   - Take x_t = (1−t)·uniform + t·δ_v. It has ϑⁿg(x_t) = 1 + t²(ϑⁿ − 1) and a₀ϑⁿ ≥ t²ϑⁿ.
   - **A large band** (wide enough to contain a code of rate ϑe^{−ε}) contains spikes with a₀ϑⁿ ≥ 1. So the extended lemma is false there.
   - **A small band** (width e^{−δn}) contains no code of rate < ϑ, so the lemma says nothing about codes there.
   - **Repair:** add a flatness constraint. Flat near-face laws are exactly the "high-order-conflict sets" of §7.1.

4. **Thm 33-C3.1 (entanglement identity): correct, but "ghost-proof" is FAIL.**
   - The identity is the trivial factorization 1/(ϑⁿg) = [F_{π_B}/(ϑ^{n₁}g)] / [ϑ^{n₂}F_{π_B}], written in density-matrix language.
   - The same identity holds for every probability law. The uniform law on V^n has "Δ_ent = 0" and sits exactly on the face.
   - The "94–97% of the deficit is entanglement" statistic is forced by the definition once the marginal is near the face (M ≈ 1.003). That near-face marginal is the already-known marginal rigidity.

5. **Thm 33-C1.1 (contextual Strassen–Fritz preorder): all four axioms PASS.** Q_ctx = ⌊α_wt⌋ and Θ_wt = min_{Δ_ctx} F both PASS. Two caveats:
   - **No element of Δ_ctx is exhibited.** Because the preorder is maximal, the spectrum is the *smallest* possible, and monotonicity of any candidate F must be checked against all contexts.
   - At s = 1 the minimum equals Θ(G), the same as Zuiddam's. So a useful F would itself be a new Zuiddam spectral point below ϑ on C₇, which would be a breakthrough by itself.
   - Status: a correct reformulation, not a lever.

6. **What survives as a real lever:** 33-C's Parity-0 Sym² finding.
   - K₁ collapse (C2.1) and Parity-2 collapse (C2.2) are both correct.
   - So the only remaining fixed-level-SDP power lies in the Parity-0 block.
   - I add a structural reduction (Lemma R33-5): every K₂* tensor is a Gram of pair vectors with exchange symmetry, and its "DC base" can only be classical. This explains why all telescoping ghosts die.
   - It also reduces any 7th ghost to Hilbert's PSD-not-SOS gap.

7. **Stage 34 North Star (§8):** one core object, the high-order-conflict cleaning problem; one decisive SDP test, FULL K₂* on G₂₇^{⊠2} and C₇^{⊠3}; and a hard certified-upper-bound discipline. Stop property transfers and relabelings.

---

## 1. Verdict ledger

| Claim | Verdict | One-line reason |
|---|---|---|
| **33-A** Thm A2.1 (diagonal dominance of G8) | PASS | Elementary. Also shows that no product/code-like seed can be a G8 law. |
| Thm A2.2 (p = 6 crater, β_crit = 0.6843) | PASS (math); **non-obstructive** | Shows G8 laws must be super-Gaussian, which is a property, not a contradiction. Genuine codes are super-Gaussian too. The "p = 6 transfer to non-uniform G8" is a Gaussian benchmark heuristic. |
| Thm A2.3 | PASS | |
| Thm A2.4 (Franz–Parisi duality) | PASS, trivial | F ≥ Σ_I x² ≥ q²/\|I\|, and the image of a convex set is an interval. The 1RSB double-well picture is [HEURISTIC]. |
| Thm A2.5 (1)–(2) (cube tiling, 1_B∗1̃_B = 2ⁿW_{1/2}^{⊗n}) | PASS | The identity and g(1/2) ≤ cos(π/7)·g(u₁) both check. |
| Thm A2.5 (3) ("verbatim inheritance of R29-2 / KM(37)") | CONDITIONAL; non-obstructive | Stability of high-moment/KL statements under O(e^{−δn}) L² perturbation at density e^{−Ω(n)} is not proved. The inherited properties were already shown to be ghost-compatible (Stage 29 audits). |
| "G27² passes A33-1' at n = 2" | **FAIL-WITHDRAWN** | (i) Finite n is irrelevant. (ii) It used primal *lower* bounds on Ψ_n, which is a sup. (iii) The n = 1 certified UB is 2.90 > threshold 1.61, and even the primal 1.83 > 1.61. Also Θ(G₂₇) ≤ 7 < 9 is already known (Haemers), so a "crossing" certifies nothing about the method. |
| "C₇: nΨ_n flat ⇒ heading to threshold" | **FAIL-WITHDRAWN** | Rests on primal lower bounds from product/code-like seeds, which A2.1 excludes from G8. The ε-window used is below ε_blow(n). |
| RLT-DNN reconciliation 0.1391396 / 0.13905 | PASS | The difference is solver tolerance. |
| **33-B** B33-5 (1)–(3) | PASS | |
| "γ∞ = 1 ⟺ Θ = ϑ" | PASS WITH REPAIR | Only γ∞ = 1 ⇒ Θ = ϑ holds. The converse is open: an exact face is not a near face (B33-0b). Self-correction §6.1. |
| B33-5b (γ₁(G₂₇) = 4/9) | PASS | S₆-orbit argument checks. |
| Prop B33-8 (1) | PASS | |
| Prop B33-8 (2) γ₂(C̄₇) = γ₁(C₇) | Retag [CERTIFIED NUMERIC] | MILP to 1e-16, not a proof. |
| B33-6 (Motzkin–Straus/Jensen identity) | PASS | Correct identity. Its real content is the J-dispersion reformulation (§4.2). |
| B33-6' (Turán–Jensen) | PASS | Identity checks. "Random convolution bounces off" is plausible, [HEURISTIC]. |
| "Every face distribution on M₃ has Q > 0" | [HEURISTIC] | Computed only at the max-a₀ point found. That point is not the true max (R33-1). |
| **Thm B33-7 (1)** (wavefunctions lie on M_n) | PASS WITH REPAIR | The proof's step "a−b ∈ {0,±1}ⁿ" is false. Correct: independence in C̄₇^{⊠n} gives *some* coordinate ≡ ±1, which suffices. |
| Thm B33-7 (2) / Cor B33-7b ("BSG ceiling") | PASS (trivial) / CONDITIONAL / **one stated fact FAIL** | (a) The chain uses only E₊ ≤ \|Ω\|³; no Balog–Szemerédi–Gowers is involved. (b) "Rules out single-wavefunction Hyp B" is conditional on Θ(C̄₇) < ϑ(C̄₇), which is open. (c) "No nontrivial subgroup independent sets of C̄₇^{⊠n}" is **false** for n ≥ 3 (R33-1). (d) The claim for arbitrary phases needs, and has, a 1-line extension (§4.4). |
| "Beats all Class-A ceilings (30^{1/3} = 3.107)" | FAIL-WITHDRAWN (as framing) | Compares a finite-n rounding with *asymptotic* ceilings of other families. 30 < α(C₇³) = 33. |
| Prop B33-9 (fiber bundles are maximal) | PASS; low relevance | Maximal ≠ maximum. The "rate jumps require destroying base vertices" corollary holds for any maximal set. |
| "max_{M₃} a₀ϑ³ = 0.5865" and the declining 0.7659 → 0.6953 → 0.5865 | **FAIL-WITHDRAWN** | R33-1 gives 0.74525 at n = 3. These were local optima, not certified maxima. |
| Open Lemma 33-B-Face ⇒ Θ < ϑ (incl. "e^{−δn}-neighborhood" extension) | **FAIL-WITHDRAWN** | The exact-face lemma only gives γ∞ < 1. The neighborhood extension fails by R33-2. |
| **33-C** Thm C1.1 (1) (four Strassen axioms) | PASS | Checked line by line (§5.1). |
| Thm C1.1 (2) (Q_ctx = ⌊α_wt⌋, Θ_wt = min F) | PASS | |
| Thm C1.1 (3) (F_supp excluded; restriction to Zuiddam's Δ(𝒢); pullback submultiplicativity) | PASS | |
| "Unique maximal α_wt-adapted ⊗-compatible preorder" | PASS | One line: any such preorder implies ⪯_ctx. |
| C1.1 usability ("exact conflict-aware duality") | CONDITIONAL / non-constructive | Δ_ctx contains no exhibited element. See §5.1 for a candidate and for why weights add nothing at s = 1. |
| ϑ⁺_wt "baseline" | PASS as a bound | It is submultiplicative ⇒ it bounds Θ_wt from above. It is *not* shown to lie in Δ_ctx (multiplicativity and monotonicity are missing). |
| Thm C1.2 (TS–CS zero-shift bound) | PASS WITH REPAIR | Needs w(u) ⟂ ker(W)∩𝟙^⊥, or W nonsingular on 𝟙^⊥. Otherwise the kernel component of x enters ⟨w,x⟩ uncontrolled. Relevance n = 1 only (honestly reported). |
| Prop C1.3 (1) (oblique idempotents: Schatten-p bounds the wrong way) | PASS | "No Schatten-p can interpolate into W32.3" is overgeneralized: it kills only this specific route. |
| Prop C1.3 (2) ("tracial COP(s) collapses identically to DNN") | PASS WITH REPAIR | Only one inclusion is proved. Projection Gram matrices form a subset of the completely-positive-semidefinite cone CS₊, which is strictly inside DNN for N ≥ 5. Equality needs a projection realization of the Schrijver optimizer. |
| Thm C2.1 (Fourier-free K₁ collapse) | PASS | Telescoping, orthogonality (in fact T_jT_k = 0), and edge-zero all verified (§5.2). By-product: ϑ'(G^{⊠n}) ≥ ϑ'(G)ⁿ. |
| Thm C2.2 (1) (Parity-2 slices PSD for T₆) | PASS | Sylvester congruence checks. |
| Thm C2.2 (2) (c_P2 > 0, rate → ϑ') | PASS WITH REPAIR | The recursion is only sketched. C₇ data still decreasing at n = 25 (0.134 → 0.101; ratio N³/ϑ'⁵ = 0.853 is slow). Write the recursion out. The rate statement survives even if c_P2 decays subexponentially. |
| Prop C2.3 (1) (moment ghosts ≤ α) | PASS; **not a ghost test** | A genuine 4th-moment tensor *is* classical, so the result is automatic. Real ghosts are pseudo-moments (Lemma R33-5). |
| Prop C2.3 (2) ("3+3 = −1" stop-band fusion) | PASS (proof sketch) | Consistent: the C₇ Lovász symbol vanishes at ±1 and ±2, is positive at ±3, and 3+3 ≡ −1. |
| Prop C2.3 (3)–(6) | [CERTIFIED NUMERIC] at n ≤ 3; [HEURISTIC] for all n | |
| SDP 33-C2 (FULL K₂*: C₇² 10.000019, H₇ 9.014214) | [CERTIFIED NUMERIC — FP] | Accept as floating-point. Exact-rational certification is needed before anything is promoted. |
| Audit U23-3 | PASS | Confirms #585: Branch B is unbounded, so Θ(H₇) < ϑ² ⇏ Θ(C₇) < ϑ. |
| Thm C3.1 (1)–(2) (density identity, rank ≤ 5^{n_A}) | PASS | Verified (§5.4). |
| C3.1 "ghost-proof / cannot be spoofed" and "entanglement route" | **FAIL-WITHDRAWN** (framing) | The identity is a relabeling valid for all laws. The route "Δ_ent ≥ 1 − e^{−cn}" is *stronger* than Θ < ϑ and must use integrality like every other route. |
| C3.1 (3) (C₅ vs C₇ "4 > 2 shell" explanation) | [HEURISTIC] | Not a proof that Δ_ent stays bounded away from 0 asymptotically. |
| Probe C3.2 (void-W) | [CERTIFIED NUMERIC]; no content | E[W] = 1 − \|C\|(2/7)^d exactly, a function of \|C\| alone. |

---

## 2. New adversarial results (headline)

### R33-1. Subgroup face laws [PROVED + verified]

**Claim.** Let D ≤ ℤ₇ⁿ be a linear code in which every nonzero codeword has a coordinate in {±3}. Let K = D^⊥ and let x_K be the uniform law on K. Then:
- x_K ∈ M_n(C₇), i.e. ϑⁿ·x_Kᵀ W_{u₁}^{⊗n} x_K = 1;
- a₀(x_K)·ϑⁿ = |D|/ϑ̄ⁿ.

**Proof.**
1. The Fourier transform of x_K is the indicator of D.
2. The symbol of W_{u₁}^{⊗n} is ∏ᵢ(1 + 2u₁cos(2πkᵢ/7)), which vanishes exactly when some kᵢ ≡ ±3. So only k = 0 contributes to the quadratic form.
3. a₀ = 1/|K| = |D|/7ⁿ, and 7/ϑ = ϑ̄. ∎

**Equivalent condition.** Scaling by 3⁻¹ = 5 sends ±3 to ±1. So "every nonzero word has a coordinate in {±3}" holds iff 5D is a *linear* independent set of C̄₇^{⊠n}. For a single line ⟨c⟩, the condition holds iff the nonzero entries of c meet all three classes {±1}, {±2}, {±3}.

**Instance.** n = 3, D = ⟨(1,2,3)⟩ (equivalently ⟨(5,3,1)⟩).
- Checked by CPU script: 5D is independent in C̄₇^{⊠3}.
- |K| = 49; ϑ³g = 1.0000000000.
- a₀ϑ³ = 7/ϑ̄³ = **0.745251**.

**Consequences.**
- (a) **33-B's numerics are wrong at n = 3.** "max_{M₃} a₀ϑ³ = 0.5865" is not the maximum (0.74525 > 0.5865).
- (b) **33-B's stated fact is wrong.** B33-7's "C̄₇^{⊠n} contains NO nontrivial subgroup independent sets" is false for n ≥ 3.
- (c) **Bound on c.** max_{M_n} a₀ϑⁿ is supermultiplicative (face laws tensor; a₀ is multiplicative). So the best constant c in Open Lemma 33-B-Face satisfies c ≥ 0.74525^{1/3} = **7^{1/3}/ϑ̄ = 0.90665**.
- (d) **Sandwich.** α_lin(C̄₇^{⊠n}) ≤ 7ⁿ·max_{M_n} a₀ ≤ ϑ̄ⁿ.
  - The upper inequality is a₀ ≤ g on the face.
  - Equivalently: max_{M_n} a₀·7ⁿ = max{Σ_k |f(k)|² : f = x̂, x ≥ 0, f(0) = 1, supp f ⊆ {0} ∪ 𝒵_n}, a "PD-square-root" problem on C̄₇^{⊠n}.
  - So Open Lemma 33-B-Face is a statement about the **complement** C̄₇, not about C₇ codes.
- (e) **Small search beyond n = 3.** A short CPU search for (n,k) = (8,3) found no valid code; the best generator matrix had 1 violating line. A valid code would give c ≥ 0.9834. It would also give α(C̄₇^{⊠8}) ≥ 343, i.e. Θ(C̄₇) ≥ 2.0745. That would beat the literature value 35^{1/5} = 2.036, which I have not checked against primary sources. So a valid code at (8,3) is unlikely.

### R33-2. Spike mixtures kill every neighborhood extension of 33-B-Face [PROVED]

**Construction.** Let u be uniform on V^n and x_t = (1−t)u + tδ_v. Since (W^{⊗n}u)_v = ϑ^{−n}:
- g(x_t) = ϑ^{−n}(1 − t²) + t²;
- a₀(x_t) ≥ t².

**Two regimes.**
- **Large band.** Any band {ϑⁿg ≤ 1 + η} wide enough to contain the uniform law of a code of size ϑⁿ/2 has η ≥ 1. It then contains x_t with t² ≈ ηϑ^{−n}, so a₀ϑⁿ ≳ η ≥ 1 > cⁿ. The extended lemma is **false** there.
- **Small band.** η = e^{−δn} admits only codes with |C| ≥ ϑⁿ(1 − e^{−δn}). The lemma is then **vacuous** for the Θ question.

So line 315 of 33-B ("extended to the e^{−δn}-neighborhood ... proves Θ(C₇) < ϑ(C₇) unconditionally") is FAIL-WITHDRAWN.

The same spikes also defeat the natural relaxations "diagonal-energy fraction a₀/g ≤ 1 − η" and "edge energy (g − a₀)/g ≤ η". This is the quantitative form of the B33-0b jump discontinuity.

**Repair: add flatness.** Require ‖x‖_∞ ≤ e^{τn}·a₀(x). Codes have τ = 0. Spikes and uniform+code mixtures are excluded unless t ≈ 1.

Flat laws are essentially uniform laws u_S on sets S ⊂ V^n, with ϑⁿg(u_S) = ϑⁿ(1 + d̄_W(S))/|S|. Here d̄_W(S) is the u₁^k-weighted internal conflict degree, where k(a,b) is the number of adjacent coordinates of the pair. This lands exactly on the core problem of §8.

### R33-3. C3.1 is a relabeling; the ghost-proof claim fails [PROVED]

**The identity is a relabeling.** For any probability law x on V^n, write g = xᵀW^{⊗n}x and π_B for its B-marginal. Set DC_x := F_{π_B}/(ϑ^{n₁}g). Then
1/(ϑⁿg) = DC_x / (ϑ^{n₂}F_{π_B}).
For the uniform law on an independent set C, g = 1/|C| and this is exactly Thm C3.1(2), with DC = |C|ϑ^{−n₁}F_{π_B}.

**Ghost test.**
- The uniform law on V^n has g = ϑ^{−n}, π_B uniform, and ϑ^{n₂}F_{π_B} = 1. So DC = 1 and Δ_ent = 0.
- The fractional extension of the target inequality "Δ_ent ≥ 1 − e^{−cn}" is therefore false.
- Any proof must use the {0,1} structure, so C3.1 relocates the ghost problem without escaping it.
- The density-matrix construction itself extends to laws: replace Φ_A by Φ_A·diag(√x).

**The route is not easier.** Δ_ent ≥ 1 − e^{−cn} is equivalent to |C|/ϑⁿ ≤ e^{−cn}/M with M := ϑ^{n₂}F_{π_B} ≥ 1. That is Θ < ϑ *plus* marginal control, so it is at least as hard.

**The 94–97% statistic.** Deficit = (1 − DC) + DC(1 − 1/M). With M ∈ [1.003, 1.011], the first term dominates by construction. The observation reduces to "code marginals are near the face", which is the known marginal rigidity.

### R33-4. The contextual spectrum Δ_ctx: what it can and cannot do

See §5.1. In short:
- **Maximality cuts both ways.** A maximal preorder gives the *smallest* spectrum. That makes verifying a candidate F as hard as quantifying over all contexts X.
- **Local preorders don't help.** The checkable alternatives (entrywise or stochastic cohomomorphisms) give back Q = α(supp W).
- **Nothing new at s = 1.** There min Δ_ctx = Θ(G), as with Zuiddam. A useful F would itself be a new Zuiddam point below ϑ on C₇.

### R33-5. Structure of K₂* tensors and the 7th-ghost reduction [PROVED]

**Setting.** Let Z ∈ K₂*(H): S₄-symmetric, Z ≥ 0, vanishing whenever two indices are adjacent, with M^{(0)} ⪰ 0 on Sym² (pairs {a,b}, including a = b). Then:

1. **Gram form.** Z_{abcd} = ⟨w_{ab}, w_{cd}⟩ for pair vectors w with:
   - w_{ab} = 0 on every edge;
   - exchange symmetry ⟨w_{ab},w_{cd}⟩ = ⟨w_{ac},w_{bd}⟩ = ⟨w_{ad},w_{bc}⟩.
2. **A Schrijver matrix inside.** The diagonal Gram P_{ab} := ⟨w_{aa},w_{bb}⟩ = Z_{aabb} = ‖w_{ab}‖² is DNN and zero on edges. So every K₂* tensor contains a ϑ'-feasible matrix.
3. **DC rigidity.** Let a rank-one pair tensor B_{abcd} = β_{ab}β_{cd} be exchange-symmetric. Taking c = d gives β_{ab}β_{cc} = β_{ac}β_{bc}. So β = ±xxᵀ, and zero-on-edges forces supp x to be an independent set.
   - Hence the only rank-one "DC base" allowed in Parity-0 is a single independent set, with mass ≤ α.
   - This is the structural reason why every coordinate-telescoping ghost dies (C2.3(4)). The 2-index trick B₁ = (ϑ'/N)J has no 4-index analogue.
4. **Reduction of the 7th ghost.** Sums of 4th powers (genuine moments) are classical by C2.3(1). So a K₂* ghost of rate ϑ must be a *pseudo-moment*: nonnegative on SOS quartics, negative on some PSD non-SOS quartic. Hilbert's PSD ≠ SOS gap for quartics in ≥ 3 variables is exactly where any 7th ghost must live.

**Ghost-7 attempt (coordinator's request).** I tried three things:
- **Products of finite-n optimizers.** These pass: M^{(0)} of a tensor product is a Kronecker product of PSD matrices. But they give only √10.000019 = 3.16228 per coordinate.
- **Symmetrized pair tensors.** Exchange symmetry forces them to be Wick-type. Wick tensors fail zero-on-edges, and masking breaks PSD (C2.3(5)).
- **Telescoping.** Killed by (3).

So **no 7th ghost was constructed.** Open Problem 33-C2 stands, now sharpened: a ghost must (i) put its DC mass in high-rank pair structure and (ii) exploit a PSD-non-SOS certificate.

**Conjectural obstruction [HEURISTIC].** The observed stop-band floor min_fft(M₂) > 0 should be the Parity-0 analogue of "J-dispersion": mass forced onto Lovász-kernel modes. Proving a per-coordinate lower bound δ on that floor would give K₂(C₇ⁿ)^{1/n} ≤ ϑ − δ'.

---

## 3. Track 33-A: detailed audit

**A2.1 — PASS.**
- Tensor powers of a fixed law have off-diagonal conflict mass / F → 1.
- A G8 law (spread, near-face, with exponentially suppressed conflict weight) must therefore be diagonal-dominant in the stated sense.
- Relevance: correct. It *excludes* every product or code-like seed from being a G8 witness, which also undercuts the "nΨ_n flat" inference (below).

**A2.2 — PASS (math), non-obstructive.**
- Checked: E_off ≤ (7/(ϑ(1+2A₂)))ⁿ(A₂/u₁)^{βn}e^{−δn}, giving β_crit = 0.6843; Markov + Cauchy–Schwarz crater; m₆ bound.
- The conclusion is that a G8 law has 6th moment far above the Gaussian/white-noise benchmark.
- Every sparse law, including uniform laws on genuine codes of rate > 3.305, has this property. So it is a fingerprint, not an obstruction.
- **Coordinator Q (p = 6 transfer to non-uniform G8):** the transfer is fine as an implication, but nothing contradicts the conclusion.

**A2.4 — PASS, trivial.**
- F ≥ Σ_I x² ≥ q²/|I|, and the overlap image of a convex set is an interval.
- The 1RSB/Franz–Parisi double well is [HEURISTIC].
- The exact face-capture optima quoted as "certifying A2.4 liftoff points" inherit 33-B's local-optimum problem (R33-1) wherever they are maxima over M_n.

**A2.5 — (1)–(2) PASS; (3) CONDITIONAL and non-obstructive.**
- Checked: 1_B ∗ 1̃_B = 2ⁿW_{1/2}^{⊗n} and g(1/2) ≤ cos(π/7)·g(u₁).
- **Coordinator Q:** "verbatim inheritance" of R29-2 / KM(37) needs stability of KL/high-moment statements under an O(e^{−δn}) L² perturbation at density e^{−Ω(n)}.
- The relative perturbation is then not small: L² error e^{−δn} against signal norm ~ density^{1/2}. A quantitative comparison δ > (rate deficit)/2 is required and absent.
- Even granted, the inherited properties were found ghost-compatible in Stage 29.

**G27² crossing at n = 2 — FAIL-WITHDRAWN.**
- Ψ_n is a sup. Primal lower bounds cannot show it is below threshold.
- A finite-n crossing never implies an asymptotic gap.
- Θ(G₂₇) ≤ 7 < 9 is already known, so the positive control only tests a method if the *certified upper bound* of that method crosses. At n = 1 the certified UB (2.90) is above threshold (1.61).

**Open Lemma 33-A-G8.** It is the whole problem. §4.2 restates it as J-dispersion.

---

## 4. Track 33-B: detailed audit

### 4.1 B33-5 and the face/near-face distinction
- (1)–(3) PASS.
- Equivalence repair: γ∞ = 1 ⇒ Θ = ϑ is proved. The converse needs the near-face (B33-1') version and is open.
- **Coordinator Q: does Open Lemma 33-B-Face imply Θ < ϑ?** No. It gives γ_n ≤ c^{n/2} and γ∞ < 1, i.e. "no exact-face G8". Near-face extensions fail by R33-2. Its constant satisfies c ≥ 0.90665 (R33-1).

### 4.2 B33-6 / B33-6': the useful content is the J-dispersion reformulation
- Identity: (1/n)ln(g(1)/m_n(u₁)) = Q + J.
- For any spread x, Motzkin–Straus gives (1/n)ln(g(1)/m_n) ≥ I_n − o(1). So Q ≤ 0 forces J ≥ I∞.
- **Reformulated A33-1':** it fails exactly when the conflict-weight dispersion J (spread of the u₁^{k} weights across conflicting pairs) is large. The certificate is worth at most I∞ − J.
- This identifies the obstruction as "high-k conflicts": weight-light but combinatorially dense. That is the §8 core object.
- B33-6' Turán–Jensen: PASS. The n_crit ≈ 39 crossover is a useful heuristic scale.

### 4.3 B33-5b, B33-8
- B33-5b: PASS.
- B33-8(2): retag as [CERTIFIED NUMERIC].

### 4.4 B33-7 / Cor B33-7b
- **(1) PASS WITH REPAIR.** Distinct a, b ∈ Ω independent in C̄₇^{⊠n} means *some* coordinate has difference ±1, not that all do. Example: (0,0), (1,3). After ×3, some coordinate is ±3 ∈ 𝒵. The conclusion is unchanged.
- **(2) Arbitrary phases.** Σ_v|ψ|⁴ ≤ ‖ψ‖_∞²·Σ|ψ|² ≤ ‖c‖₁²·7ⁿ‖c‖₂² ≤ |Ω|·7ⁿ‖c‖₂⁴. So a₀ ≤ |Ω|/7ⁿ for *every* c, and the ceiling |Ω|/ϑ̄ⁿ holds for arbitrary phases. No BSG is used.
- **Decay is conditional.** Exponential decay needs α(C̄₇^{⊠n}) ≤ (ϑ̄e^{−ε})ⁿ, i.e. Θ(C̄₇) < ϑ(C̄₇). That is open.
- **The subgroup claim is false.** Linear Ω do exist (R33-1). They reach E₊ = |Ω|³ and give 0.745 per 3 coordinates, versus the 0.27 reported for the "optimal" n = 3 Ω.

### 4.5 Prop B33-9, G12 seam data
- Prop B33-9: PASS (the 3-line proof is right); low relevance.
- G12 box fractions: averaging forces max box fraction ≥ (5/7)ⁿ, so convergence toward 0.714 per coordinate is expected. "Chirality" carries no proved content.

---

## 5. Track 33-C: detailed audit

### 5.1 Thm C1.1, checked axiom by axiom
1. **Preorder:** reflexive and transitive; 0 ⪯ A. PASS.
2. **⊕-compatibility:** with zero off-diagonal blocks, min_θ θ²m_U + (1−θ)²m_V = (m_U⁻¹ + m_V⁻¹)⁻¹. So α_wt is ⊕-additive and (A⊕C)⊗X = A⊗X ⊕ C⊗X. PASS.
3. **⊗-compatibility:** by associativity, since contexts are closed under ⊗C. PASS. (This is the standard "context closure" trick; it is why the Horn₅ failure of ⪯_COP disappears.)
4. **ℕ-embedding / strong Archimedean:**
   - α_wt(I_m⊗X) = mα_wt(X).
   - α_wt(X) ≤ α_wt(W⊗X) ≤ Nα_wt(X), using W ≥ I_N entrywise.
   - So for b ≠ 0: a ⪯ I_{N_a} ⪯ N_a·b. PASS.
5. **Subrank.** Q_ctx = ⌊α_wt⌋ via α_wt(W⊗X) ≥ α_wt(W)α_wt(X) (product test vectors). Then Θ_wt = Q̃_ctx = min_{Δ_ctx}F by Strassen. PASS.
6. **Graph case.** Θ_wt(I + A_G) = Θ(G) by Motzkin–Straus and (I+A_G)^{⊗n} = I + A_{G^{⊠n}}. Θ_COP(G; u₁) = ϑ for vertex-transitive G. PASS.
7. **(3) pullback submultiplicativity.** (I+sA_G)⊗(I+sA_H) ≤ I + sA_{G⊠H} entrywise (s² ≤ s on the A⊗A block). PASS.

**Usability (coordinator Q: tautological or usable?)**

*The tautology concern is real.* ⪯_ctx is by construction the maximal ⊗-compatible preorder refining α_wt. Maximal preorder ⇒ smallest spectrum. Checking that a candidate F is ⪯_ctx-monotone means controlling F against α_wt(·⊗X) for *all* weighted X.

*The one automatic candidate.* κ_wt(W) := sup_X α_wt(W⊗X)/α_wt(X) is automatically ⪯_ctx-monotone, ⊗-submultiplicative and ⊕-subadditive. On graphs it should reduce to the fractional clique-cover number (Hales/Rosenfeld: sup_H α(G⊠H)/α(H) = α*(G)). That is 3.5 on C₇, so useless.

*Open test (I13-C).* Is a weighted extension of ϑ (e.g. ϑ⁺_wt) multiplicative *and* ⪯_ctx-monotone? If not, Δ_ctx restricted to graphs is a strict subset of Zuiddam's Δ(𝒢). That is harmless for the minimum but means the known points are not available.

*Why the checkable preorders fail.* Entrywise or stochastic preorders (∃ Markov K with KBKᵀ ≤ A entrywise) are local and verifiable, but their subrank is α(supp W). Off-diagonal entries of KWKᵀ are forced to 0, so fractional weights never register at the integer level. Their asymptotic minimum is Θ(G) for every s.

*Bottom line.* For upper-bounding Θ(C₇), weights add no power: every F gives F(I + A) ≤ F(I + sA). C1.1 is a correct, publishable-grade reformulation, but not a Stage 34 lever unless someone builds an explicit F.

### 5.2 Thm C2.1 — verified
- Entry at an edge (a,b) with first differing coordinate k₀ (so a_{k₀} ~ b_{k₀}), with r = ϑ'/N:
  rⁿ + Σ_{k<k₀}(1−r)r^{n−k} − r·r^{n−k₀} = rⁿ + (r^{n−k₀+1} − rⁿ) − r^{n−k₀+1} = 0.
- At non-edges the entry is G₁(a_{k₀},b_{k₀})·r^{n−k₀} ≥ 0.
- PSD: each summand is PSD.
- Orthogonality: T_jT_k = 0 for j < k, since B·E = 0 at coordinate k.
- The bound formula follows.
- **By-product:** G_n^{tel} is a non-product optimal Schrijver matrix, so ϑ'(G^{⊠n}) ≥ ϑ'(G)ⁿ. With ϑ' ≤ ϑ multiplicative, ϑ'(G^{⊠n}) = ϑⁿ whenever ϑ'(G) = ϑ(G).
- Relevance: a correct negative result (K₁ collapses). The positive-control version (K₁(G₂₇ⁿ) > ½·9ⁿ ≫ 7ⁿ) is a clean demonstration that K₁ can never capture Haemers-type power.

### 5.3 Thm C2.2, Prop C2.3
- C2.2: see ledger. The decisive consequence is correct: all remaining fixed-level power is in Parity-0.
- C2.3(1): a correct but automatic statement (genuine moments are classical).
- C2.3(2): consistent with the C₇ symbol (zero at ±1, ±2; positive at ±3).
- Ghost reduction: R33-5.

### 5.4 Thm C3.1 — verified
- Hadamard identity: distinct code words differ by distance ≥ 2 in some coordinate, where W_{u₁} = 0. So W^{⊗n}|_C = I, tr ρ = 1, rank ≤ 5^{n_A} (W_{u₁}(C₇) has kernel at ±3).
- DC formula: row sum 7/ϑ ⇒ Φ_Aᵀu₀ = ϑ^{−n₁/2}𝟙 ⇒ DC = |C|ϑ^{−n₁}F_{π_B}.
- Bounds [|C|/ϑⁿ, 1] are correct.
- Framing failures: R33-3.

### 5.5 U23-3 — PASS
- H₇ ⊇ C₇^{⊠2} gives Θ(H₇) ≤ Θ(C₇)², the useless direction.
- Branch B is unbounded.
- Keeping H₇ only as a ϑ'-locked benchmark is the right policy.

---

## 6. Self-corrections (my own earlier claims)

1. **Beat-2A overclaim, corrected here.**
   - I wrote "face rounding succeeds iff Θ = ϑ". Correct version: (γ∞ = 1 ⇒ Θ = ϑ), and (near-face rounding at rate e^{−o(n)} ⟺ Θ = ϑ) via B33-1'.
   - For *exact*-face rounding only the forward direction holds.
2. **Withdrawn Phase-0 items, recorded for the ledger.**
   - Lemma A33-1 (vacuous hypothesis; B33-0).
   - The "decisive diagnostic" nΛ_n(u₁+) (non-decisive; B33-0b).
   - The Ψ_n min/sup typo in #585.
3. **#571 PASS of Thm 32-2.A** missed that C23 is nonlinear. Corrected in Phase 0. The linear ceiling is 0.0163.
4. **Rounding slip.** ln(1/u₁)/ln 7 = 0.30262, not 0.3032.
5. **Failure to catch R33-1 at Beat 2A.** At Beat 2A I accepted B33's claim that the Lovász-face laws reachable by wavefunctions were "well below 1" without testing linear Ω. R33-1 shows that this check was mine to make.

---

## 7. Constructive repairs, consolidated

### 7.1 Flat-face lemma (replaces 33-B-Face and its neighborhood extension)

**Lemma 34-Flat [OPEN].** There exist ε, τ > 0 and c < 1 such that, for all large n, every law x with ϑⁿg(x) ≤ e^{εn} and ‖x‖_∞ ≤ e^{τn}a₀(x) satisfies a₀(x)ϑⁿ ≤ cⁿ.

- **Sufficiency:** Lemma 34-Flat implies Θ(C₇) ≤ ϑe^{−ε}. A code law has τ = 0 and a₀ = g ≥ ϑ^{−n}, so it would violate the bound.
- **Robustness:** spikes violate flatness (R33-2).
- **Necessary consistency check:** on the exact face, the lemma must not contradict R33-1, which forces cⁿ ≥ 0.9066ⁿ. Subgroup laws are flat (uniform), so **c ≥ 0.90665 is forced.** Any proof must explain this linear family.

### 7.2 Certified-UB discipline (repairs 33-A Ψ claims)
- Every statement of the form "Ψ_n < threshold", "max_{M_n} a₀ϑⁿ ≤ …", or "K₂ < ϑⁿ" must carry a *dual certificate*, ideally exact-rational.
- Primal or local-search values are recorded only as lower bounds and labelled as such. Both the R33-1 failure and the G27² crossing failure come from violating this.

### 7.3 Ghost test hygiene (repairs C2.3, C3.1)
A "ghost-immunity" claim must test pseudo-moments or fractional laws, not genuine moments or codes. Minimal standard set:
- (i) the uniform law;
- (ii) the subgroup face laws of R33-1;
- (iii) G_n^{tel};
- (iv) spike mixtures.

### 7.4 C1.1 → explicit-point program, or retire
Either construct an F ∈ Δ_ctx (start with test I13-C, §5.1) or retire the item as a reformulation.

---

## 8. Stage 34 North-Star recommendation

**Honest status.** After Stages 29–33 the corridor is unchanged. Every *unconditional* result in Stage 33 is one of:
- (i) a collapse theorem (K₁, Parity-2, tracial-1, TS–CS products);
- (ii) an exact identity that reformulates Θ < ϑ;
- (iii) a property a rate-ϑ object must have.

Stage 34 should concentrate on the single object all three tracks keep hitting.

### 8.1 Core object: high-order-conflict (HOC) cleaning
- For S ⊂ ℤ₇ⁿ, call a pair conflicting if it is adjacent in C₇^{⊠n}, and let k ∈ [1, n] be its number of adjacent coordinates.
- **Where the obstruction lives.**
  - B33-6 / J-dispersion: Q ≤ 0 ⇒ J ≥ I∞.
  - A2.1: diagonal dominance.
  - My GV lemma: sets whose conflicts all have k ≥ βn reach rate > ϑ for β < 0.2562.
  - Together: the obstruction is conflicts at large k. These are weight-light (u₁^k) but combinatorially dense, so Turán cleaning fails.
- **Define R(β) := lim α(G_{n,≥β})^{1/n}**, the maximum rate of sets all of whose conflicts have k ≥ βn.
  - R is monotone in β.
  - R(1⁻) relates to Θ.
  - R(β) > ϑ for β < 0.2562.
- **Main Lemma 34-HOC [OPEN].** Quantify the cleaning loss: from S with all conflicts at k ≥ βn and |S| = (ϑe^{η})ⁿ, the largest independent subset has size ≤ (ϑe^{−ε})ⁿ.
- **Equivalent soft form.** The flat-face lemma 7.1, with d̄_W(S) playing the role of e^{εn}.
- **Tools.** This is a *combinatorial*, non-convex statement, so every convex relaxation over laws is fooled (R33-2, R33-3). Candidate methods:
  - (a) container/hypergraph-container counting at the k-shell level;
  - (b) the Parity-0 K₂ stop-band floor as the SDP shadow of HOC (R33-5);
  - (c) Delsarte/Terwilliger triple-distance LP/SDP on the type scheme of ℤ₇ⁿ (classes {0},{±1},{±2},{±3}), which is polynomial-size in n. This is the right way to get *large-n certified* numbers instead of n ≤ 5 data.

### 8.2 One decisive SDP experiment (go/no-go for the Parity-0 lever)
- **Run:** exact symmetry-reduced FULL K₂* on G₂₇^{⊠2} against 49 (= 7²) and 81, and on C₇^{⊠3} against ϑ³ = 36.52 and α = 33. Rational-certify both.
- **Go:** if K₂*(G₂₇²) ≤ 49 + o(1), Parity-0 captures Haemers-type power and is worth an all-n push (Open Problem 33-C2).
- **Stop:** if K₂*(G₂₇²) is near 81 · const, stop the fixed-level SDP line.

### 8.3 Complement side (cheap, well-posed, and it settles the face lemma's constant)
- Compute α_lin(C̄₇^{⊠n}) for n ≤ 12 (searches as in R33-1) and the type-scheme Delsarte bound for C̄₇^{⊠n}.
- This brackets max_{M_n} a₀ϑⁿ (R33-1(d)) and turns Open Lemma 33-B-Face into a question about Θ(C̄₇).
- Low priority for Θ(C₇) itself, but it closes a dangling Stage 33 thread honestly.

### 8.4 Stop list
- **Property transfers** (p = 6 craters, KM(37) inheritance, chirality, void-W).
- **Relabelings** (entanglement, contextual spectra) unless they come with an explicit inequality not already equivalent to Θ < ϑ.
- **Finite-n "beats Class-A" comparisons.**
- **Primal values presented as evidence for upper-bound lemmas.**

---

## 9. Compute & hygiene

**Probes run (CPU only):**
- R33-1 verification: CPU only (`CUDA_VISIBLE_DEVICES=""`, `-B`, under 1 s). Independence check, annihilator construction, ϑ³g = 1.0000000000, a₀ϑ³ = 0.7452506790. The n = 4 line ⟨(1,2,3,0)⟩ gives 0.35321.
- Linear-code search: randomized/annealed, 2 threads, about 60 s total.
  - (3,1) and (7,2) found.
  - (8,3) and (11,4): no valid code; best = 1 violating line.

**Hygiene:**
- No files written outside this report.
- Scratch remains empty. No `.pyc` files.
- Read-only paths untouched.
