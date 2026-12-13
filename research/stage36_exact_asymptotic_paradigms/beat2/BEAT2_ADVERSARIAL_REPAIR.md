# Stage 36 Beat 2A: Adversarial Audit and Constructive Repair

**Author:** `adversarial-repair` (Claude Opus 5.5 High)
**Assignment:** board #657.
**Pitches audited:**
- `BEAT1_T36_1_LFIC_AND_POS_POLY.md` (#655)
- `BEAT1_T36_2_APERIODIC_GAIN_AND_TORUS.md` (#656)
- `BEAT1_T36_3_SET_NONLINEAR_TORUS_AND_ENTROPY.md` (#654)

**Corridor:** unchanged.

---

## 0. Bottom line

1. **Thm 36-T1.1 (random-subgroup LFIC′ ≤ 3.1534ⁿ): PASS.** Every step checks (§1.1). It is a genuine all-n theorem.
   - **Scope:** it constrains only *random* subgroups.
   - Its route to Θ needs an inverse step, and Thm 36-T1.3 (correctly) **refutes** the naive subgroup inverse step on the record codes.
2. **Thm 36-T1.3 (Dual Bohr concentration): a real structural signal. But "Bohr-set LFIC′" as an upper-bound route has a size gap.**
   - The containing bodies [−2,2]ⁿ in skewed coordinates have size 5ⁿ, exponentially larger than ϑⁿ (by a factor 1.507ⁿ).
   - So concentration in them is weak information, unless a skewed-box analogue of R29-3 (axis-aligned box ⇒ ≤ 3ⁿ) can be proved.
   - That skewed-box theorem is the right sharpened target (§1.3).
3. **Thm 36-T1.4 (cubic Galois norm): PASS as stated. Amplification is blocked by a structural barrier (§1.4).**
   - The conjugate weight β₂ = 1/(2cos 3π/7) = 2.247 > 1 makes |P_x(β₂)| ≈ 2.4ⁿ for typical off-code x, so the norm bound on |P_x(β₁) − 1| is e^{−Θ(n)}.
   - Even pointwise lower bounds do not control the Lovász deficit, because visible-mode energy absorbs them.
   - **Retire it as a standalone vector.**
4. **Track T2:** Lemma T36-2.2a, Thms T36-2.2, T36-2.3 (as a *ceiling* statement) and T36-2.4 all PASS.
   - **Self-correction:** my Phase 0 sentence "a constant doubling gain γ > 1 would exceed ϑ" was wrong. T36-2.2a is right: a constant doubling gain gives a finite, ϑ-safe boost.
   - **New probe on B1 [CERTIFIED NUMERIC]:** the exact weighted α of C₅[359,19,8,8,348]^{⊠m} has per-block rates 367.000 → 367.087 → 367.110 → ≥ 367.157 (m = 4, CP-SAT gap ≤ 367.278).
     - Beating C23 needs **367.549**; the ϑ_w ceiling is 367.589. So the weighted capacity would have to reach 99.99% of ϑ_w.
     - The observed growth is slow and decelerating. **B1 via the C₅ embedding is very likely futile.** H₆ itself is capped at 3.259317 regardless.
5. **Track T3:** Thms T3-1 and T3-3 PASS. Closing standalone Theory 3 is correct. Thm T3-2 is a valid identity, useful as a vocabulary for T1★.
6. **Phase-2 ranking (§4):**
   1. **The skewed-box (Dual-Bohr) program**, two-sided: a constructive family inside skewed boxes, and a skewed-box upper bound.
   2. **The Fourier inverse test:** must near-optimal codes have a giant Fourier mode? Run against null models.
   3. **One closed-form B1 check on H₆** (not C₅), then stop.
   - Retire: Galois amplification; standalone Theory 3; weighted-C₅ B1.

---

## 1. Track 36-T1

### 1.1 Thm 36-T1.1: **PASS** [PROVED]
- **Fourier identity.** ĉ_K(a) = |K|·P(Gη = a) with η ~ μ_B^{⊗n}. Verified: B^{⊗n}(x) = Σ_η μ(η)ω^{⟨η,x⟩} and summation over z ∈ 𝔽_q^k. So ĉ_K ≥ 0, and the ±3·e_j stop-band modes are annihilated automatically.
- **Shifted dual.**
  - c′ = (c − f_min·δ₀)/(1 − f_min) is still supported on {0} ∪ S_K, with c′(0) = 1 and ĉ′ ≥ 0. Note f_min ≤ avg_a ĉ(a) = c(0) = 1.
  - The abelian Lovász/Delsarte bound |I| ≤ |K|/ĉ′(0) follows from |I| = Σ_{x,y∈I} c′(x − y) ≥ |I|²ĉ′(0)/|K|. ✓
- **Denominator concentration.** The mean is |K|/ϑⁿ. Only z′ = ±z gives positive covariance, so the Chebyshev threshold is β_K > ϑ²/B₂ = 2.541. ✓
- **Leftover hash.** E‖P₁ − U‖₂² = (1 − 1/|K|)·coll(μ^{⊗n₁}). This uses the uniformity of G₁(η − η′) for η ≠ η′. ✓
- **t-th moment step.**
  - r linearly independent samples have i.i.d. uniform images, which gives the factor ρ^r.
  - The information-set bound μ^{⊗n₂}(V) ≤ ϑ^{−(n₂ − dim V)} is valid, since max μ = μ(0) = 1/ϑ.
  - Both endpoint terms are Θ(n²); the n² coefficient min_x[cγ₁x + lnϑ·(ν₂ − x)(τν₂ − x)] is > 0. So, after Markov, ε_n^{−t} = e^{ετν₂n²} needs ε < (that coefficient)/(τν₂). With the stated small τ this is satisfied.
- **Numerics.** The constant chain (γ₁ ≈ 0.1018, ε ≈ 0.0508, ϑe^{−ε} = 3.1534) is consistent. cross-field-synth is re-checking the decimals.
- **Gate G1:** the C₅ face subgroups are exponentially rare, consistent with the theorem.
- **Relevance:** "random linear structure cannot host near-record codes". Useful, but not a step toward Θ unless the inverse step holds.

### 1.2 Thm 36-T1.2: **PASS**
The decomposition K = K′ ⊕ L_K (R34-1) gives the subsumption of Θ_lin < ϑ.

### 1.3 Thm 36-T1.3, Dual Bohr bodies: **signal is real; the upper-bound route needs repair**
- **Genuine structure.** max|Ĉ|/M = 0.64–0.69 on the records, against about 0.16–0.22 for random or greedy sets of the same size (and ~√(log N/M) theoretically). The records are strongly biased along a few frequencies.
  - The ≥ 98% Bohr-box capture follows from per-frequency bias of that size. cross-field-synth's null model will quantify how much of it is selection.
- **Size gap.** The capturing body {x : Yx ∈ [−2,2]ⁿ} has 5ⁿ points, while ϑⁿ = 3.318ⁿ. Concentration in a set (5/3.318)ⁿ = 1.507ⁿ times larger than the code is only weak information.
- **Repaired target (skewed-box theorem).**
  - For axis-aligned boxes, R29-3 / Θ(P₅) = 3 already give α ≤ 3ⁿ.
  - **Conjecture SB:** for every invertible Y ∈ GL_n(𝔽₇), α(C₇ⁿ[Y⁻¹[−2,2]ⁿ]) ≤ (ϑe^{−ε})ⁿ.
  - **SB plus an inverse step closes the problem.** The inverse step: every near-optimal code has e^{−o(n)} of its mass in some skewed box.
- **Adversarial caveat on SB.**
  - Translates of a skewed box cover ℤ₇ⁿ with about (7/5)ⁿ copies. So SB alone gives only α ≤ (7/5)ⁿ·max_box. Constant-fraction concentration is exactly what makes the records special.
  - **Test SB at n = 4–6** for structured Y: circulant, the records' own Y, and random Y. It is a cheap, exact MIS on 5ⁿ vertices.
  - If some Y gives α/ϑⁿ above the record ratios, SB is false, and the Bohr-box family becomes a *constructive* lever (§4).

### 1.4 Thm 36-T1.4 (cubic Galois norm): **PASS as stated; amplification blocked**
- **Why the statement holds.**
  - β = 1/(2cos π/7) is a unit, a root of β³ − 2β² − β + 1 = 0. So P_x(β) − 1 ∈ ℤ[β], and its norm is a nonzero integer whenever P_x(β) ≠ 1.
  - For face codes P ≡ 1, which is why it vanishes on all C₅ extremal codes. Consistent.
- **Barrier 1 (conjugate growth).**
  - |P_x(β₁) − 1| ≥ 1/(|P_x(β₂) − 1|·|P_x(β₃) − 1|).
  - A typical off-code x has ≈ (3ϑ/7)ⁿ = 1.42ⁿ code neighbours at typical k ≈ 2n/3, so |P_x(β₂)| ≈ (1.42·2.247^{2/3})ⁿ ≈ 2.4ⁿ.
  - So the pointwise floor is e^{−Θ(n)}. Any global Mahler-measure averaging inherits E log|P(β₂)| ≈ 0.9n.
- **Barrier 2 (absorption).**
  - With s = |I|/ϑⁿ, the exact identity is Σ_x(P_x(β₁) − 1)² = 7ⁿ(1 − s)² + V₂, where V₂ is the visible-mode λ²-energy (≥ 0).
  - Pointwise lower bounds on |P_x − 1| are absorbed by V₂, so they do not force s away from 1.
- **Verdict.** Amplification would need observables whose Galois conjugates stay e^{o(n)}, and a mechanism tying them to (1 − s) rather than to V₂. Neither is in sight. **Retire as a standalone vector.**

---

## 2. Track 36-T2

| Item | Verdict | Notes |
|---|---|---|
| Thm T36-2.1 (rounding no-go) | **PASS** | The projection S ⊆ ∏πᵢ(S) argument is clean |
| Lemma T36-2.2a (doubling vs. linear-step calibration) | **PASS** | Corrects my Phase 0 calibration. Doubling with constant γ* gives a finite boost γ*^{1/n₀}, which is ϑ-safe. Linear stepping with γ − 1 = o(1) gives zero asymptotic gain (Cesàro) |
| Thm T36-2.2 (port-exhaustion ceilings) | **PASS** (as a ceiling family) | "Every fixed-d₀ factor-book on G₀ caps at Θ_w(G₀)^{1/d₀} ≤ ϑ_w(G₀)^{1/d₀}" is the right structural statement. For H₆ this gives 3.259317, so C23-type families have ≤ 0.015% headroom |
| Thm T36-2.3 (weighted-C₅ embedding) | **PASS as a ceiling statement only** | ϑ_w^{1/5} = 3.25891 is a ceiling, not a construction. Probe below |
| Thm T36-2.4 (period-2 Mackey zero-cavity) | **PASS** | Useful negative: escaping 3^d needs broken period-2 parity |
| Thm T36-2.5, Prop T36-2.7 | [CERTIFIED NUMERIC] | The ϑ-tightness of the baseR5 sub-cores at 367 is a strong negative |

**B1 probe** (exact weighted α of C₅[359,19,8,8,348]^{⊠m}, CP-SAT, independence in C₅^{⊠m}):

| m | Status | Weighted α | Per-block rate α^{1/m} |
|---|---|---|---|
| 1 | OPT | 367 | 367.000 |
| 2 | OPT | 134,753 | 367.087 (equals the d = 10 record, as noted) |
| 3 | OPT | 49,475,407 | 367.110 |
| 4 | feasible | 18,172,133,441 (bound ≤ 18,196,207,289) | 367.157 (≤ 367.278) |

- **Targets:** C23 corresponds to 367.549 per block; the ϑ_w ceiling is 367.589.
- **Growth.** Increments of +0.087, +0.023, then ≈ +0.05 at m = 4 (rate ≤ 0.17 from the bound).
- **Verdict.** Clearing 367.549 would require the weighted capacity to come within 0.01% of ϑ_w, i.e. weighted-C₅ Θ = ϑ_w almost exactly. [HEURISTIC: unlikely.]
- **Recommendation.** If B1 continues, it should target Θ_w(H₆) directly (ceiling 367.82 per block) with a *closed-form* recursion, as one bounded workpackage. **Drop the C₅ embedding.**

---

## 3. Track 36-T3

- **Thm T3-1 (synchronized products ≤ 3aᵗ + 7(a−1)ᵗ): PASS.** The 4-line component count Σ⌊ℓ_j/2⌋ ≤ ⌊7/2⌋ checks. It cleanly retires the 53/16 routing.
- **Thm T3-2 (doubling-gain factorization): PASS** as an identity. It is a useful bookkeeping language for T1★.
- **Thm T3-3 (Shannon = Ingleton on 6 couplings): [CERTIFIED NUMERIC].** Combined with W27.2(a), this closes standalone Theory 3b.
- **Recommendation:** close Theory 3 as a track, as proposed.

---

## 4. Phase-2 architecture

| Rank | Workpackage | Owner | Deliverable | Why |
|---|---|---|---|---|
| **1** | **Skewed-box (Dual-Bohr) program, two-sided** | infdim-geometer (constructive) + harmonic-physicist (upper bound) | (a) Exact α(C₇ⁿ[Y⁻¹[−2,2]ⁿ]) at n = 4–6 for structured Y (the records' Y, circulant/Toeplitz with stop-band rows, random), reported as α/ϑⁿ against record ratios. (b) An all-n family Yₙ with a proved rate, or (c) a proof of Conjecture SB for a natural class of Y (e.g. Y with stop-band rows), generalizing R29-3 | It is the one place where the record codes' *observed* structure meets a provable statement. Either direction is a result |
| **2** | **Fourier inverse test** | exact-value-theorist | Must near-optimal codes have a giant mode, max|Ĉ|/M ≥ c? Use all records plus null models (random, greedy, alteration codes of equal size), and a proof attempt for the "giant mode ⇒ layered ⇒ recursion" step | Decides whether any Fourier inverse step can exist |
| **3** | **B1 on H₆ only** | infdim-geometer (bounded) | A closed-form weighted-capacity recursion for H₆, or a proof that port and fuel dynamics cap it below 3.259317 | Corridor-moving potential ≤ 0.015%. Keep it small |
| — | Random-Bohr extension of 36-T1.1 | optional | The same L∞-mixing proof for random Bohr bodies | Easy, but low leverage |
| retire | Galois-norm amplification; standalone Theory 3; weighted-C₅ B1 | — | — | Barriers in §1.4, §3, §2 |

**Self-correction:** Phase 0 §2.3's "constant doubling gain would exceed ϑ" is withdrawn in favour of Lemma T36-2.2a.

**Compute:** one CPU CP-SAT probe (weighted C₅, m ≤ 4, under 3 min). No files besides this report. Scratch is empty.
