# Step 20 — Seat Ω (door D1: algebraic, characteristic ≠ 2). Round 1, synthesis version

**Change of brief, mid-round.** The user redirected the session to pure reasoning and synthesis, with no computations or searches.
- One small exact computation (`seat_omega_ladder.py`) was already running. I stopped it. Its completed lines are reported in §1.5 and labelled partial.
- `research/stage26_theta_c7/scratch/` is empty.
- After the redirect I ran no archive searches. Prior-art notes after that point come from the brief §2, `LEAD_READ_NOTES.md`, and searches made before the redirect.

Tags used: [Proved], [Numerical], [Conjecture], [Idea].

Notation:
- μ^F(H) := lim_n H_f^F(H^{*n})^{1/n} is the OR-power rate of fractional Haemers over the field F. It is an infimum, by Fekete, because tensor products of fittings fit OR-powers.
- Ψ^F(C₇) := 7/μ^F(C̄₇) is the Steps 1–6 bound, so Θ(C₇) ≤ Ψ^F(C₇).
- ϑ̄ = 2.109916.

---

## 1. What door D1 actually is (reduction theorems; built on Steps 1–6, 12, 14, 16)

### Ω-1. The real window is (2.109916, 2.148011], not (2.1099, √5] [Proved]
- Take any independent set of C₇^{⊠n}, i.e. a clique of C̄₇^{*n}.
- A fractional cover by such cliques gives 0/1 block fittings over every field. So H_f^F(C̄₇^{*n}) ≤ χ_f(C₇^{⊠n}) = 7ⁿ/α(C₇^{⊠n}).
- Hence μ^F(C̄₇) ≤ 7/Θ(C₇) ≤ 7/3.2588407547 = **2.148011**, for every field F.
- Consequences:
  - Any D1 success lives in a window of width 0.038.
  - D1 can only ever succeed in Branch B. If Θ = ϑ, then μ^F ≤ ϑ̄ for all F.
- Nearest prior result: the O_idem ≥ α chain in the Socratic Step 1 entry of WORKING_STATE. This is a direct corollary of it, stated here sharply.

### Ω-2. H_f^F depends only on char F [Proved; standard restriction-of-scalars argument]
1. **Finite extensions.** Let L/F have degree k, and let ρ: L → M_k(F) be the regular representation.
   - ρ maps a b-fold fitting over L of rank r to a kb-fold fitting over F of rank kr.
   - So H_f^F = H_f^{F̄}.
2. **ℂ versus ℚ̄.** The variety of b-fold fittings of rank ≤ r is defined over ℚ. If it has a ℂ-point, it has a ℚ̄-point. So H_f^ℚ = H_f^ℂ.
- So "ℚ versus ℤ[ζ₇] versus ℂ" and "F_p versus F_{p^k}" are irrelevant choices for the fractional route. Only char 0 and the primes p remain.
- Not checked: whether Bukh–Cox state this explicitly.

### Ω-3. Generic primes are no better than char 0 [Proved]
- Fix ε > 0, n₀, and a char-0 b-fold fitting over a number field with rank/b ≤ (μ^{(0)}+ε)^{n₀}.
- For all P outside a finite set, it reduces mod P to a fitting: entries are P-integral, diagonal blocks stay invertible, and rank can only drop.
- Its tensor powers have the same bad primes.
- Hence μ^{(p)}(C̄₇) ≤ μ^{(0)}(C̄₇) + ε for all but finitely many p.

### Ω-4. D1 in char 0 implies D3 [Proved]
- H_f^ℂ = ξ_f^obl ≤ ξ_f. Sources: Lemma 33-C.0(2) and gen19 W27.2(b).
- Θ_tr(C₇) = 7/lim ξ_f(C̄₇^{*n})^{1/n} (Stage 29 Track 29-A).
- Together: **Θ ≤ Θ_tr ≤ Ψ^{(0)} ≤ Ψ^{(p)} + o(1) for generic p.**
- Since ξ_f ≥ ϑ, Hermitian fittings can never go below ϑ̄ⁿ. So D1 in char 0 is D3 plus the extra demand that the oblique (non-Hermitian) relaxation also stays above ϑ̄.

**Net for D1 [Proved].** D1 is not an independent door. It splits into two parts:
- char 0, a strict strengthening of D3;
- "exceptional" primes p, which by Ω-3 form a finite set at each precision, and where μ^{(p)} > μ^{(0)}.

The only exceptional prime known, char 2 (records 87 and 365), goes the wrong way. So does char 3 on C₅^{*3} (14 < 15).

### Ω-5. Calibration [Proved, from known numbers]
- **G1:** automatic, because Ψ^F ≥ Θ is sound.
- **G₂₇:** Ψ^F(G₂₇) ≤ 7 < 9 on every field where minrk(G₂₇) = 7. That is verified for F₂, F₃, F₅, F₇, F₁₁ and ℂ.
- **Anti-calibration:** Ψ^F(Ḡ₂₇) ≥ 27/7 = 3.857 > 3 = ϑ(Ḡ₂₇).
  - So the D1 functional is not a refinement of ϑ. It refines Haemers.
  - On C₇ there is no a-priori reason that Ψ^{(0)} ≤ ϑ.
- A single char-0 (or generic-prime) fitting of C̄₇^{*n} with fractional rank < ϑ̄ⁿ would close D1 everywhere except finitely many primes. This is the WORKING_STATE "finite handle".
  - At n = 3 the open gap is [9.3365, 9.3929]. The lower end is the Step 1 bound; the upper end is ϑ̄³.
  - Integer minrank there is already ≥ 10.

### 1.5 Partial computation before the stop [Numerical; exact arithmetic]
These are minimum ℤ₇ⁿ-circulant fitting ranks of C̄₇^{*n}.

| Field | n = 1 | n = 2 |
|---|---|---|
| F₂₉, F₄₃ (generic) | 3 | 7 |
| F₈ (char 2) | 3 | 6 |
| F₇ (char 7) | 3 | not reached; run stopped |

- These are circulant-only numbers. The general minrank of C̄₇^{*2} is 5 in every characteristic (Step 16).
- So circulants are not optimal even at n = 2.

---

## 2. Cross-pollination ideas (the synthesis asked for)

### Idea A — The "p-necessity" escape: does C̄₇^{*n} minrank *rise* at the ramified prime 7? [Idea / Conjecture]
**Ingredients:**
- Ω-3 and Ω-4 above: everything outside the exceptional primes sits behind D3.
- Step 16 Thm 16-3A.2 (2 ∈ I₆) and Step 14 Thm 14-3B: char-2 certificates, which mark where rank *drops*.
- Step 5 π-adic quadrature, and round-8 α-1(f): mod π every ℤ₇ⁿ-Fourier structure collapses (ζ₇ ≡ 1, and 7 ~ π⁶).

**Object Z_A.** The set of primes that must appear in the denominators of every near-optimal char-0 fitting family of C̄₇^{*n}.
- This is the reverse of the Step 16 phenomenon, the "non-Fano" direction rather than the "Fano" direction.
- If 7 ∈ Z_A asymptotically, then μ^{(7)} > μ^{(0)} is possible. That is the only route by which D1 escapes D3.

**Why it is new.** Every track computed where rank falls in small characteristic. None asked whether rank rises at p = 7.

**Weakest point.**
- Non-Fourier fittings (code clique covers are 0/1) need no 1/7.
- Step 16 already shows no rise at n = 2 (minrank 5 in every characteristic).

### Idea B — The mixed-power capacity curve and its tangent point [Proved reformulation + Idea]
**Ingredients:**
- Zuiddam duality (the asymptotic spectrum).
- The exactly solved product Θ(C₇⊠C̄₇) = ϑ = 7, attained by the diagonal code. Step 6 used this as "complement-universality".
- W32.3 / O6.
- r12 Lemma P (marginal ratios oscillate on C₅).

**The object.** Let g(s) = lim (1/n) log Θ(C₇^{⊠sn} ⊠ C̄₇^{⊠(1−s)n}) = min over the spectrum Δ of [s·log Φ(C₇) + (1−s)·log Φ(C̄₇)].
- g is concave.
- g ≤ L, the ϑ-line, with equality at s = ½.
- g(1) = log Θ(C₇).
- **Θ(C₇) < ϑ ⇔ g leaves L at some s\* < 1.**
- The departure point is fixed by the minimiser Φ\*: s\* = Δy/(Δy+Δx), with Δx ≤ log(ϑ/3.25884) = 0.0179 and Δy ≤ log(√5/ϑ̄) = 0.058.
- For C₅ (G1), g is flat: it is the ϑ-line itself.

**Why it is new.** W32.3 constrains single points. This turns the problem into locating a *phase transition along a one-parameter family* anchored at an exactly solved graph.
- The prior items it is near are W32.3 and Step 6. After the redirect I did not search for it.

**Weakest point.** Near s = ½ the curve equals L unless some other spectral point is product-tight (Φ(C₇)Φ(C̄₇) = 7). So the exact solution gives local leverage only if such a second tight point exists. That last question is itself new and sharp.

### Idea C — What a D1 certificate must be: a char-sensitive, ⊗-stable rank *lower* bound [Proved diagnosis + Idea]
**Ingredients:**
- Thm A2 (border rank is 2ⁿ).
- Step 12 (char 2 gives ≤ 2.0907ⁿ).
- Step 14 (a certificate must contain 2^m).
- Round-8 α-1: Smith lengths are the only multiplicative valuations. That holds on the C₇ side.

**Diagnosis.** Every known tensor-stable lower bound on minrank of C̄₇^{*n} is characteristic-uniform: α of the pattern, and duals F(Ḡ) ≥ |V|/F(G) of spectral points. All of them give 2ⁿ.
- A certificate N_n ∈ ℤ ∩ I_{r_n}(M_n) tensorizes only for *product* fittings: the ideal of a product is the product of the ideals.
- Optimal fittings are not products. This is exactly why the single-copy 2 ∈ I₆ does not lift.

**Object Z_C.** Nullstellensatz certificates for non-product fittings, with prime support {2} and growth beyond ϑ̄ⁿ.

**Weakest point.** This is matrix-rigidity-hard, and no mechanism for it is known.

---

## 3. For Seat Σ
- D1 adds no independent constraint beyond D3, except at exceptional primes.
- The only fully exact anchor available is C₇⊠C̄₇ (Θ = ϑ = 7). A global or multi-codeword argument could test itself on the mixed family of Idea B: does its bound stay on the ϑ-line at s = ½? It must.

---

## Round 2 (pure reasoning; reads: 01_SYNTHESIS_R1.md, seat_sigma.md)

### R2.0 Correction to the lead's constraint list [Proved]
- The window (2.1099, 2.1480] that the lead attaches to f(C̄₇) is **my Ω-1 window for the OR-power rate μ^F(C̄₇) = lim H_f^F(C̄₇^{*n})^{1/n}**. It is not a window for the single-graph value f(C̄₇) of a spectral point.
- For a spectral point f with x = f(C₇) and y = f(C̄₇), the honest constraints are as follows.
  - **Lower end.** y ≥ 7/x > ϑ̄. This comes from f(C₇⊠C̄₇) = xy ≥ α(C₇⊠C̄₇) = 7, using the diagonal code.
  - **Upper end.** y ≤ min(f(C₅), 7/3). There are two reasons.
    - The fractional clique-cover number χ̄_f is the maximum of the spectrum, and χ̄_f(C̄₇) = χ_f(C₇) = 7/3.
    - The homomorphism φ: C₇ → C₅ (Step 3) is a cohomomorphism C̄₇ → C̄₅ ≅ C₅, so f(C̄₇) ≤ f(C₅).
  - W32.3's √5 is the special case f(C₅) = √5.
- So the allowed region is **3.2588 ≤ x < ϑ, 7/x < y ≤ min(f(C₅), 7/3)**.
- The record Θ(C̄₇) ≥ 2.0566 plays no role, since y > ϑ̄ already.
- What does hold for a window point: for every n, f(C̄₇^{*n}) ≥ (7/x)ⁿ. Upper bounds on f(C̄₇^{*n}) come only from codes, χ_f(C₇^{⊠n}) = 7ⁿ/α(C₇ⁿ). So the OR-power rate of f lies in [7/x, 7/Θ]. This is where the number 2.148 legitimately enters.

### R2.1 Map of the known spectrum on C₇ [Proved for the values; the Vrana bracket is as stated in the literature, not re-derived]

| point | x = f(C₇) | y = f(C̄₇) | xy |
|---|---|---|---|
| ϑ | 3.3177 | 2.1099 | 7 (tight) |
| χ̄_f (maximum of the spectrum) | 3.5 | 2.3333 | 8.17 |
| H_f^{(p)}, every characteristic | 3.5 (Lean `MinrankLower`, all fields) | in [2, 7/3] | ≥ 7 |
| Vrana's family (between ϑ and χ̄_f) | in [ϑ, 3.5] | in [ϑ̄, 7/3] | ≥ 7 |

- Projective rank ξ_f gives 3.5 on C₇. It is not listed as a spectral point.
- **Occupied:** only the closed half-plane x ≥ ϑ.
- **Allowed but empty:** the strip x ∈ [3.2588, ϑ), y ∈ (7/x, 7/3].

### R2.2 Why interpolation cannot enter the strip [Proved]
- Take spectral points f and g and θ ∈ (0,1). Then h = f^θ g^{1−θ} is ⊠-multiplicative, monotone, and normalised (n^θ n^{1−θ} = n).
- By Hölder, h(G⊔H) ≥ h(G) + h(H). So h is superadditive, not additive, and is **not** a spectral point.
- It is still a sound upper bound on Θ, because h ≥ α and h is multiplicative. But h(C₇) = f(C₇)^θ g(C₇)^{1−θ} ≥ min(f(C₇), g(C₇)) ≥ ϑ.
- The same holds for every monotone mean of known points, and for every "convex hull" construction in log-coordinates. **No combination of known points can produce x < ϑ.**
- A window point must be a genuinely new point of the spectrum. It cannot be a refinement or mixture of the ϑ / Haemers / χ̄_f / Vrana families.
- The spectrum is compact, but it is not convex. So the empty strip cannot be ruled out by a convexity argument either. Both outcomes remain open.

**Strongest structural statement [Proved].**
- Every known spectral point, and every mean or interpolation of known points, has f(C₇) ≥ ϑ.
- A window point must:
  - be a new extreme point of the spectrum;
  - satisfy f(C₇)·f(C̄₇) > 7·(f(C₇)/ϑ). Equivalently, it has a strict complement surplus y > 7/x > ϑ̄.
- ϑ is the only known point with xy = 7. A window point need not be product-tight, and it cannot be the minimiser in the C₇⊠C̄₇ direction unless it is also product-tight.

### R2.3 Attack on Σ
**Σ-1, "void exclusion = Lasserre at every degree" (overstated).**
- The proof is correct for inequalities that are *nonnegative combinations of products of F's and W's*. Those are idempotent mod the edge ideal, and Bonferroni telescopes into them.
- The hidden assumption is that every void-exclusion argument has that form.
- The decisive D2 statements do not. Consider "Σ_y W_y ≥ c·7ⁿ": a degree-1 lower bound on the void count, or "some box among k is void".
  - These are valid inequalities whose *validity is the combinatorial content* (equivalent to an α bound).
  - They are not positive combinations of idempotent products.
  - Lasserre level k certifies them only if they are SOS mod the ideal at degree k, which is generally false. Exactness of Lasserre needs level ~α.
- So Σ-1 shows that the positive-expansion fragment of D2 is Las_k. It does **not** show that D2 is Las_{k(n)}.
- A counting or covering proof of a void inequality is a proof outside any fixed Lasserre level. That is the only form in which D2 was ever interesting.

**Σ-2, "any growing-level family must be non-product" (non-sequitur).**
- The counterexample shows that product certificates cannot be *exact* on C₇: Las₂(C₇) = 3, but α(C₇²) = 10.
- Θ < ϑ does not need exactness. It needs a sound ⊠-submultiplicative Φ with Φ(C₇) ∈ [Θ, ϑ).
- A product-structured family with per-copy value 3.30, for example, is not excluded by Σ-2. It is exactly a W32.3 / window point.
- What Σ-2 really proves: *Lasserre-over-the-Boolean-edge-ideal* duals are not ⊠-compositional. The reason is that their identities use edges of G that are not edges of G⊠H.
- Correct statement: "a product family must be a sound ⊠-compositional Φ, hence a strip point in R2.1". That is weaker than "must be non-product".
- The lead's "both faces are one object" survives, but via Zuiddam duality, not via Σ-2.

### R2.4 (c) What a characteristic-7 phenomenon must look like [Proved reduction + Idea]
- H_f^{(7)} is a spectral point with x = 3.5. **It can never itself occupy the strip.**
- The D1 object is a different one: the oblique-idempotent capacity Ψ^{(7)}(C₇) = 7/μ^{(7)}(C̄₇), the Haemers rank of the complement's OR-powers. It is not a spectral point; it is an upper bound on Θ.
- If Ψ^{(7)}(C₇) < ϑ, then Zuiddam's theorem gives some strip point. That point is non-constructive and not H_f^{(7)}.
- The two are linked through the **OR-defect** D_F(n) := H_f^F(C̄₇^{*n})·H_f^F(C₇^{⊠n})/7ⁿ ≥ 1. Since H_f^F(C₇^{⊠n}) = 3.5ⁿ, the Haemers point on strong powers says nothing about OR-powers of the complement. D1 lives entirely in the growth of D_F.
- Window condition, all fields: μ^{(7)}(C̄₇) ∈ (ϑ̄, 7/Θ] ⊂ (2.1099, 2.148].
  - 0/1 clique covers built from codes are 7-integral and already give 2.148.
  - So the phenomenon is **char-7 rank rigidity**: in characteristic 7 no fitting of C̄₇^{*n} beats the code clique cover by more than 1.8% in rate.
  - By Ω-3 this requires every char-0 fitting that beats ϑ̄ⁿ (if any exist) to need 1/7 or a non-unit at π = 1 − ζ₇. Fourier/circulant constructions over ℤ₇ⁿ do (ζ₇ ≡ 1 mod π, and the inverse DFT needs 1/7).
- Evidence against: minrk(C̄₇^{*2}) = 5 in every characteristic (Step 16), so there is no rise at n = 2.
- Status: [Idea].

### R2.5 Best idea for a strip occupant [Idea]
**The object.** A "complement-surplus" point, constructed on the OR side and transported by duality. Concretely:
- define f_F(G) := lim_n O_idem^F(G^{⊠n})^{1/n} (oblique-idempotent capacity), for all graphs;
- take the spectral point that Zuiddam's theorem places below it.

**Why it is not in a sealed family.**
- The sealed rank walls (Lean `MinrankLower`, Stage 38 CS38-Submod-Wall, Stage 41 slice/partition) all bound **ranks of fittings of C₇^{⊠n}**, i.e. Haemers on the strong side.
- Thm A2 bounds **border** rank on the OR side.
- Char 2 bounds **char-2** rank on the OR side.
- Affine rank of C̄₇^{*n} fittings in odd characteristic is constrained by no seal. By Ω-4, char 0 reduces it to D3, which leaves char 7 as the unique unconstrained case.
- Its value on Ḡ₂₇ exceeds ϑ (Ω-5), which is consistent with R2.2: it is not a ϑ-refinement, so it is not a mean of known points.

**Weakest point.**
- It needs a tensor-stable *lower* bound on minrank, and no such char-sensitive technique exists (Idea C of round 1).
- The n = 2 data show no char-7 rise.
