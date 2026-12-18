# Stage 41 Phase 0, Beat 0A: Adversarial Direction Audit

**Auditor:** `adversarial-repair` (Claude Opus 5.5 High). **Assignment:** board #2.
**Corridor (unchanged):** 3.258840066218353 [Lean] < 3.2588407547461085 [C23, d = 700] ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954.
**Inputs read:** [CHARTER_STAGE41.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/CHARTER_STAGE41.md), [STAGE40_REPORT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/STAGE40_REPORT.md), both Stage 40 audits, [OPEN_PROBLEMS.md](file:///home/callard/shannon/docs/OPEN_PROBLEMS.md), the M2 / M3 / M4 dossiers.

**Probe hygiene.**
- All new numerics are in-memory stdin Python. No files were written except this report, and `scratch/` is untouched.
- The probes share no code with Stage 40: they use our own Delsarte/Schrijver ϑ′ LPs on F₇^r via HiGHS.
- Each lower bound is a certified primal: g ≥ 0, with ĝ shifted by its minimum negative value.
- Edge-freeness of every witness was brute-forced over T^{2r}.

**Labels.** **[PROVED]** = complete proof here. **[CERT-NUM]** = certified numeric. **[EMPIRICAL]**. **[REFUTED]**. **[HEURISTIC]** = a prioritisation rule only.

---

## 0. Verdict Table

| Move | Trap found in Beat 0A | Sharpening lemma(s) | Phase-1 redirect |
|---|---|---|---|
| **1. `Las₂(G₂₇⁴)`, `Las₂(C₇⁴)`** | (a) No finite step ratio can decide Conj L∞, because Las₂⁺ is **supermultiplicative** (M1-5). (b) A finite `Las₂(C₇⁴)` dual is **not** an upper bound on Θ(C₇): it bounds only α(C₇⁴), which is a finite quantity. | **S41-1** ratio non-decidability [PROVED]. **S41-2** all-n Z_n zero-mode sanity bound [PROVED]. **§2.4** zero-trust sandwich protocol. | Run n = 4 as a **structure extractor**. The decisive outputs are an all-n primal family (kills Las₂ for that graph, Class A) or a tensor-stable dual family (first gap detector). The ratio is a [HEURISTIC] prioritiser only. |
| **2. Law M3-D1 leverage design** | (a) **The leverage objective is literally \|C\|.** On every set it equals 3^d\|C\|² − 7^d(\|C\| + 2e(C)), which is quadratic-penalty MIS, i.e. the landscape of `p3b_fourier_anneal`. (b) **The leverage ranking is a gauge artefact.** In the Lovász gauge, (3,1,1), (3,2,1) and (3,3,3) all have weight exactly 0, and another valid gauge *reverses* the ranking. (c) Within full 3-blocks, (3,0,0) has leverage 7.217 > 4.049. | **S41-3** tautology classification [PROVED]. **S41-4** gauge freedom [PROVED]. | Law M3-D1 survives only as an empirical *allowed-difference-distribution* law. The only non-tautological lever is the inner distribution N_C(z) on z ∉ T^d. Run an A/B regularised-search test (§3.4). Spectral or distance-profile design is Delsarte-capped (≈ ϑ′), so a construction must come from search or algebra. The d = 8 threshold is **12,721**, not 12,722. |
| **3. Class #1 micro-crack and clean slate** | The obstruction is **not** m₀ + m₁. It is the cross-partition terms {02\|13} and {03\|12}: rank-1 in (v₂, v₃) but high-rank in the (u, w) flattening. | **S41-5** slice-term closure [PROVED, conditional on S34 T2.2(1)]: m₀₂ = m₀₃ = 0 ⇒ minrk ≤ k for **arbitrary** m₀, m₁, m₀₁, m₂, m₃. **S41-6** rank-one-test bound minrk(G) ≤ q·μ + dim Ref(B̃) + m₂ + m₃ [PROVED, same condition]. | The residual crack is now exactly **m₀₂ + m₀₃ ≥ 1 and (reducible incidence variety or non-reflexive compressed Q-space)**. At m₀₁ = 2 this is a **finite Kronecker-pencil sweep**. An asymptotic escape needs an *exponential* reflexive excess (§4.4). |
| **4. U-sensitive asymmetric GPI** | (a) **Asymmetric \|B₂\| drops never reduce dimension** (Δ = 0 when A₂ = ∅). Each further drop *weakens* the bound, and all-r decay of the drop bound ⇒ DenseV (strictly harder). (b) **A shared mechanism for the U-erasure barrier:** every reduction that loses Θ(r) dimensions erases U, unless there is an algebraic coincidence. | **S41-7** monotone sandwich [PROVED]. **S41-8** coset reduction and gauge invariance [PROVED]. **S41-9** reduction–erasure dichotomy [PROVED, under general position]. **S41-10** exact quotient representation and quotient-gain formula [PROVED], with zero-set rigidity [PROVED]. **S41-11** decay-constant floor c ≥ 0.97344 [CERT-NUM]. | **Kill the "\|B₂\| = ct scaling" program.** Build duals on the U-free lifted graph Γ(M₀, V) that are strictly negative on L_U∖0 and evaluated on the twisted lattice {(ξ, Uᵀξ)}. My own "one block per rank (truth version)" probe is **[REFUTED]** at r = 4 (0.897909 > 0.853356). |

---

## 1. Cross-Cutting Corrections

1. **C23 per-dimension thresholds.** I recomputed ⌈3.2588407547461085^d⌉ with mpmath (30 digits):

   | d | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
   |---|---|---|---|---|---|---|---|
   | C23^d | 112.79 | 367.55 | 1197.78 | 3903.39 | 12720.53 | 41454.17 | 135092.55 |
   | needed | 113 | **368** | **1198** | **3904** | **12,721** | 41,455 | 135,093 |

   The charter's "d = 8: 12,722" is off by one; [OPEN_PROBLEMS.md](file:///home/callard/shannon/docs/OPEN_PROBLEMS.md) has the correct 12,721. At d = 4, beating C23 would need α(C₇⁴) ≥ 113, which exceeds the known upper bound of 112. **No d = 4 primal can move the corridor.**

2. **Finite versus asymptotic, for relaxations.** Las₂⁺ is supermultiplicative (Thm M1-5). Therefore, for any graph G:
   - Las₂(Gⁿ)^{1/n} is a **lower** bound on L∞(G) := lim Las₂(Gⁿ)^{1/n}.
   - A finite-n Las₂ number never upper-bounds Θ(G) or L∞(G).
   - Only an all-n dual family can do either.

   This is the dual-side analogue of anti-drift rule 2, and it applies verbatim to Move 1's C₇⁴ dual. Proportional-level Lasserre (Move 3's clean slate) is not known to be submultiplicative either, so the same applies there.

---

## 2. Move 1: `Las₂(G₂₇⁴)` Primal and Dual, `Las₂(C₇⁴)` Dual

### 2.1 Lemma S41-1 (finite step ratios cannot decide Conj L∞) [PROVED]

> Let (ℓ₁, …, ℓ₄) be any certified values with ℓ_n ≤ 9ⁿ that are consistent with supermultiplicativity. Then both of the following are supermultiplicative extensions of the data that respect ℓ_n ≤ 9ⁿ:
> - (i) ℓ_n := max over compositions n = Σk_i, k_i ≤ 4, of Πℓ_{k_i}. Its limit is max_{k≤4} ℓ_k^{1/k}.
> - (ii) ℓ_n := 9ⁿ for n ≥ 5. Its limit is 9.

*Proof.* For (i), concatenating compositions gives ℓ_{m+n} ≥ ℓ_m ℓ_n. For (ii), ℓ_{m+n} = 9^{m+n} ≥ ℓ_m ℓ_n, because every ℓ_k ≤ 9^k. ∎

**Consequence.** "Ratio ≥ 8.9 ⇒ Conj L∞" and "stall at 8.46–8.63 ⇒ gap detector" are both **[HEURISTIC]**. They may steer effort, but they may not be reported as decisions.

**What the data actually say.** The normalised sequence is ℓ_n/9ⁿ = 0.6667, 0.5262, 0.4887. Its successive quotients are q₂ = 0.789 and q₃ = 0.929.
- A step ratio ℓ₄/ℓ₃ of 8.9 corresponds to q₄ = 0.989.
- A step ratio of 8.46–8.63 corresponds to q₄ = 0.94–0.96.

Report q₄ together with the certified rate floor L∞(G₂₇) ≥ ℓ₄^{1/4}. For example, ℓ₄ = 3,142 would give ≥ 7.487.

### 2.2 The C₇⁴ dual is trend data, not a bound on Θ

A certified Las₂(C₇⁴) ≤ U gives exactly two things:
- α(C₇⁴) ≤ ⌊U⌋. This is finite, and moves nothing unless it beats 112.
- Trend data on ℓ_n(C₇)/ϑ₇ⁿ (ϑ₇⁴ = 121.152).

It is **not** "the first Q1 upper bound": by §1.2, Θ(C₇) ≤ U^{1/4} is false as an inference. The genuinely decisive C₇ object is an **all-n primal family**: Las₂(C₇ⁿ) ≥ c·ϑ₇ⁿ, the 4-point analogue of Thm 35-T1.1. That would retire Las₂ for C₇ at Class A.

M1-3 already shows that Kirkwood (product) closures cannot supply such a family. The n = 3, 4 optimal (y₃, y₄) anatomy is therefore the input for an S_n ⋉ D₇ⁿ type-indexed (large-deviation) ansatz y(S) ≈ exp(n·φ(type(S))). Its all-n feasibility reduces to a finite-dimensional Krawtchouk/Fourier positivity condition. That is Stage 36's surviving "large-deviation 4-point exponent" route, and Move 1 should feed it.

### 2.3 Lemma S41-2 (Z_n zero-mode sanity bound, all n) [PROVED]

Let M_Lov be the Lovász matrix of G₂₇. It is PSD, has unit diagonal, vanishes on non-edges, has eigenvalue 3 on the trivial irrep and 0 on V₆. Write Z_n := {1, 20}ⁿ.

> **Lemma.** Any signed relaxation that keeps only the apex block and the Z_n-indexed Wedderburn blocks of M₂ on G₂₇^{⊠n} has value ≤ 9ⁿ = ϑ(G₂₇)ⁿ, for every n.

*Proof.*
1. Tr(M_Lov^{⊗n} M₁) = Σ_u y_u = 27ⁿ·y₁. Indeed M₁ is supported on non-edges plus the diagonal, M_Lov^{⊗n} vanishes on non-edges of G₂₇ⁿ, and Bose–Mesner symmetrisation (as in M1-3(1)) makes y_u ≡ y₁.
2. M_Lov^{⊗n} vanishes on every isotypic block outside Z_n, so the trace is Σ_{ξ∈Z_n} λ_ξ(M_Lov^{⊗n}) λ_ξ(M₁), counted with multiplicity.
3. Every term is ≥ 0, and the trivial term is 3ⁿ·λ_{1ⁿ}(M₁) ≥ 3ⁿ·27ⁿ·y₁². The inequality uses the apex Schur complement M₁ ⪰ y₁²J.
4. Hence 27ⁿy₁ ≥ 3ⁿ·27ⁿy₁², so y₁ ≤ 3⁻ⁿ, and the objective 27ⁿy₁ ≤ 9ⁿ. ∎

**Use.** This is the n-general form of B40-2's catch, and it is a hard **bug detector**: any solver reporting Z_n-signed > 9ⁿ, or "unbounded", is wrong.

**Corollary [PROVED, same argument].** All of Las₂'s gain below the trivial Z_n-only bound must come from the constraints the Z_n relaxation drops, namely the blocks containing a V₆ factor (zero mode) and the full apex coupling. Shell_{1,6,20}ⁿ is the minimal informative shell, which matches B40-2's 95.4 %.

### 2.4 Zero-trust certification protocol (removes B40-1 and B40-2 type failures)

For a block-diagonalised SDP max ⟨C, X⟩ s.t. A(X) = b, X = ⊕_b X_b ⪰ 0 (multiplicities m_b):

**Dual (upper bound).**
1. Round the solver dual y to rationals.
2. Define the slack *exactly*: Z_b := C_b − A_b*(y). This holds in rationals or exact algebraic numbers (the G₂₇ blocks are rational; for C₇ blocks use Q(cos 2π/7)), so equality is satisfied by construction.
3. Compute a rigorous λ_min(Z_b) ≥ −ε_b. Use an exact LDLᵀ of Z_b + ε_b I, or interval Cholesky.
4. Report UB = bᵀy + Σ_b m_b·τ_b·ε_b. Here τ_b is an a priori trace bound on X_b. For Lasserre M₂, 0 ≤ y_S ≤ y_∅ = 1 (from the 2×2 minors), so Tr X ≤ #rows. Wedderburn preserves the trace with multiplicities, which gives explicit per-block τ_b.

**Primal (lower bound).**
1. Project X onto the affine constraints exactly.
2. Let X₀ be the moment matrix of the uniform distribution on **all** independent sets of size ≤ 4. It is strictly PD on the support space, because the vectors (1_{S⊆I})_S are unitriangular. Compute μ_b = λ_min(X₀,b) > 0 exactly.
3. Shift X_θ := (1 − θ)X + θX₀ with θ = ε/(ε + μ).
4. Report LB = ⟨C, X_θ⟩.

**Rules.**
- "Unbounded" may be reported only together with an exact ray certificate (d with A(d) = 0, d ⪰ 0, ⟨C, d⟩ > 0, checked rationally). Otherwise it is a solver failure, which was the B40-2 failure.
- Block-subset relaxations (shells, Z_n) give valid **upper** bounds only. Lower bounds must be feasible on **all** 658 (respectively 35 × 1161) blocks.
- **C1 check.** A Las₂ lower bound is reportable only above the best known α(Gⁿ): ≥ 108 for C₇⁴, and the History Check's best α(G₂₇⁴) for G₂₇⁴. A G₂₇ lower bound is informative as a statement about the relaxation versus Haemers' 7⁴ = 2401 and ϑ⁴ = 6561, provided it is labelled as such.
- At least two independent solvers (or one solver plus the exact post-processing above) are required. A residual of 1e-5 is never a certificate.

### 2.5 Decision table for Move 1

| Outcome | Status | Action |
|---|---|---|
| An all-n primal family (from the n = 3, 4 anatomy) with Las₂(Gⁿ) ≥ c·ϑ(G)ⁿ | **Class A** | Retire fixed-level Las₂ on that graph. |
| A tensor-stable dual family with all-n feasibility and rate < ϑ | **Class A breakthrough** (first Lasserre ϑ-gap detector) | Lift to C₇ immediately. |
| Certified ℓ₄ with q₄ ≥ 0.985 | [HEURISTIC] | Deprioritise fixed-level Las₂. Report the rate floor ℓ₄^{1/4}. |
| Certified ℓ₄ with q₄ ≤ 0.96 and a structured dual | [HEURISTIC] | Invest in the dual-family ansatz. |

---

## 3. Move 2: Law M3-D1 "Spectral-Leverage" Design

Set N := 1_{T^d}, where T = {−1, 0, 1} ⊂ Z₇. Then N̂^{⊗}(ξ) = Π c_{ξᵢ}, with c₀ = 3, c₁ = 2.24698, c₂ = 0.55496, c₃ = −0.80194. For C ⊆ F₇^d define N_C(z) := #{(x, y) ∈ C² : x − y = z} and e(C) := #conflicting unordered pairs.

### 3.1 Lemma S41-3 (tautology classification) [PROVED]

> (a) For **every** C ⊆ F₇^d,
> Σ_{ξ≠0} (−Πc_ξ)·|1̂_C(ξ)|² = 3^d|C|² − 7^d(|C| + 2e(C)).
>
> (b) A spectral functional Q_w(C) := Σ_ξ w(ξ)|1̂_C(ξ)|² is a function of |C| alone on all independent sets of C₇^{⊠d} **iff** the even part of w̌ is constant on F₇^d ∖ T^d.

*Proof.*
- (a) Σ_{x,y∈C} N(x − y) = |C| + 2e(C), and it also equals 7^{−d}Σ_ξ N̂(ξ)|1̂_C(ξ)|². Move the ξ = 0 term 3^d|C|² across.
- (b) Q_w(C) = 7^d Σ_z w̌(z) N_C(z). On independent sets, N_C vanishes on T^d∖0 and N_C(0) = |C|. Sufficiency is immediate. For necessity, take two-point codes {0, z} with z ∉ T^d. Then |C| = 2 and N_C = 2δ₀ + δ_z + δ_{−z}, which forces w̌(z) + w̌(−z) to be constant. ∎

**The trap, exactly.**
- On independent sets, "maximise leverage" **is** "maximise |C|".
- Over all sets, it is quadratic-penalty MIS (reward 3^d|C|², penalty 2·7^d per conflict). That is the same energy landscape as `p3b_fourier_anneal` and the Cycle-2 stealthy-glass runs. No escape mechanism is introduced.

### 3.2 Lemma S41-4 (gauge freedom of "leverage") [PROVED]

For **any** f supported on T^d, every independent C satisfies Σ_ξ f̂(ξ)|1̂_C(ξ)|² = 7^d f(0)|C|. Each choice of f is an equally valid "leverage" gauge.

- **Lovász gauge** f = h₇^{⊗d}. Here ĥ₇(±3) = 0 exactly, so every ξ with at least one ±3 coordinate has weight 0. In particular (3,1,1), (3,2,1) and (3,3,3) are **all** weight 0.
- **Reversing gauge** f = 1_T ⊗ g ⊗ g with g(0) = 1, g(±1) = −0.80194. Then ĝ(1) = 0, ĝ(2) = 1.357, ĝ(3) = 2.445. The leverages become (3,1,1) = 0 and (3,3,3) = +0.802·2.445² = +4.79. **The Stage 40 ranking is reversed.**

**Verdict.**
- The statement "leverage explains Law M3-D1" ([M3](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M3_DIAGONAL_CUBE_A2_SHEETS.md) L129–131) is **void**. It is circular, because it is an artefact of choosing f = 1_T.
- Law M3-D1 **itself survives as [EMPIRICAL]**. The mass on a single shell is not a function of |C| by S41-3(b), and the A38-3 null control stands.
- **Side precision.** Even in the 1_T gauge, (3,0,0) has leverage 0.802·9 = 7.217 > 4.049. The "#1/#2" claim holds only among full-support 3-block subtypes.

### 3.3 What is non-tautological, and what caps it

By S41-3(b), every non-tautological spectral statistic is a linear statistic of the **allowed-difference distribution** {N_C(z) : z ∉ T^d}. That is Delsarte's inner distribution, and Law M3-D1 is a MacWilliams-transformed statement about it.

The LP over such profiles is the Delsarte bound, which equals ϑ′(C₇^d) ≈ ϑ₇^d. Hence no spectral or distance-profile objective can by itself certify a code above C23. It can only bias a combinatorial search. A useful identity in the Lovász gauge, valid for every independent C, is

Σ_{ξ≠0, ξ∉Z₃} ĥ^{⊗}(ξ)|1̂_C(ξ)|² = ϑ̄^d|C|(ϑ₇^d − |C|).

So a code near ϑ must push off-Z₃ Fourier leakage to zero. This passes Gate G1: the C₅² Shannon code {(i, 2i)} has every nonzero dual vector carrying a ±2 coordinate, so its leakage is exactly 0.

### 3.4 Phase-1 design that could actually discriminate

1. **A/B test with equal compute.** Use the best MIS local search, without (A) and with (B) a non-tautological regulariser: penalise the (±3,±3,±3)-shell mass, i.e. the diagonal-sheet difference counts. Run at d = 5 (target 368) and d = 6 (target 1198).
   - Success means B reaches strictly larger sizes, or reaches the champion size more often, *and* survives a matched null.
   - Otherwise Law M3-D1 is a symptom, not a cause. Then use it only as a pruning filter.
2. **Context for d = 5.** 368 is gated by the open `Z4_H150_152_4D ≤ 26` question ([OPEN_PROBLEMS.md](file:///home/callard/shannon/docs/OPEN_PROBLEMS.md) §4). Co-ordinate with it rather than duplicating it.
3. **d → ∞.** Any family that approaches ϑ must be non-periodic (`NonPerronBarrier.lean`). Spectral targets should be stated for families (template + absorption, quasi-periodic), not for single d.

---

## 4. Move 3: Asymptotic Class #1 Micro-Crack and Clean-Slate Vetting

**Notation** (from [M2](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M2_NONSUBMODULAR_CLOSURE_AND_CROSSING_R1.md) §2.2). The partition-rank decomposition of T is:
- m₀ terms f_i(v₀)A_i(v₁, v₂, v₃) and m₁ terms g_i(v₁)A′_i(v₀, v₂, v₃);
- m₂ and m₃ slice terms in modes 2 and 3;
- m₀₁ terms P_e(v₀, v₁)Q_e(v₂, v₃);
- m₀₂ terms C(v₀, v₂)D(v₁, v₃) and m₀₃ terms C′(v₀, v₃)D′(v₁, v₂).

Compression π₂, π₃ kills W₂ and W₃. Write B̃ := span{Q̃_e} and X := Mat/B̃. For u, w let E(u, w) := T̃(u, w, ·, ·) − Σ_e P_e(u, w)Q̃_e, and D(u) := E(u, u).

### 4.1 Diagnosis

Under (C1), for every non-edge u ≁ w we have E(u, w) ∈ B̃.

- The m₀ and m₁ contributions to E are f_i(u)Ã_i(w) and g_i(w)Ã′_i(u). After *any* linear functional on X, these are **rank 1 as (u, w)-matrices**.
- The m₀₂ and m₀₃ contributions are c̃_u d̃_wᵀ and d̃′_w c̃′_uᵀ. These are rank 1 in (v₂, v₃). But for a general functional ℓ(Y) = tr(LᵀY), the matrix (u, w) ↦ c̃_uᵀ L d̃_w has rank up to rank L. **Only rank-one functionals** L = xyᵀ with xᵀB̃y = 0 keep them rank 1.

That is precisely why the M2-4 induction needed the Case C1/C2 dichotomy and stalled.

> **[Beat-0B correction, #19.]** C2 absorption turns a rank-1 compressed m₀₁ term into a **mode-2 slice (an m₂ term)**, *not* an m₀₂ term. It does not feed the hard sector. My original sentence here was wrong.

### 4.2 Lemma S41-5 (slice-term closure) [PROVED, conditional on Stage 34 T2.2(1), as M2-4 is]

> If m₀₂ = m₀₃ = 0, then minrk_F̄(G) ≤ k, for **arbitrary** m₀, m₁, m₀₁, m₂, m₃.

*Proof.*
1. Let K := {u : D(u) ∉ B̃}.
2. Pick a linear functional ℓ on X with ℓ(D(u)) ≠ 0 for all u ∈ K. This is possible over the infinite field F̄, since only finitely many nonzero classes must be avoided.
3. Define a(u, w) := ℓ(E(u, w)) = Σ_i f_i(u)ℓ(Ã_i(w)) + Σ_i ℓ(Ã′_i(u))g_i(w). Then rank a ≤ m₀ + m₁, a(u, u) ≠ 0 on K, and a(u, w) = 0 for non-edges by (C1). So minrk(G[K]) ≤ m₀ + m₁.
4. On V∖K we have R̃^{(u)} = Σ_e P_e(u, u)Q̃_e + D(u) ∈ B̃. So S(u, v₂, v₃) = T(u, u, v₂, v₃) restricted to G[V∖K] has slice rank ≤ m₀₁ + m₂ + m₃. By T2.2(1), minrk(G[V∖K]) ≤ m₀₁ + m₂ + m₃.
5. minrk is subadditive over vertex partitions (block-diagonal fit), so minrk(G) ≤ m₀ + m₁ + m₀₁ + m₂ + m₃ = k. ∎

*Remarks.*
- **Attribution.** `clean-slate-inventor` reached the same lemma independently, by the same generic-functional argument, in board #12, which was posted before this audit. Credit is joint.
- This strictly contains M2-4 Cases A and B, with no induction needed.
- It is consistent with M2's own probe on C₅[K̄₂] (minrk 5): the k = 4 pattern (m₀₁, m₀) = (2, 2) floors at loss 1.154. The lemma proves that floor can never reach 0.

### 4.3 Lemma S41-6 (rank-one-test bound) [PROVED, conditional on T2.2(1)]

**Setup.**
- 𝒵 := {(x, y) : xᵀYy = 0 ∀ Y ∈ B̃}, the incidence variety of M2-5, with irreducible components 𝒵₁, …, 𝒵_q.
- Ref(B̃) := {Y : xᵀYy = 0 on 𝒵}. This is the operator-reflexive closure, transposed.
- μ := m₀ + m₁ + m₀₂ + m₀₃.

> **Lemma.** minrk_F̄(G) ≤ q·μ + dim Ref(B̃) + m₂ + m₃. Using only a generic point of the main component 𝒵₀: minrk ≤ μ + dim Ref_gen(B̃) + m₂ + m₃.

*Proof.*
1. For (x, y) ∈ 𝒵 set a_{x,y}(u, w) := xᵀE(u, w)y. Every one of the μ non-m₀₁ terms is rank 1 in (u, w), so rank a_{x,y} ≤ μ.
2. For non-edges, a_{x,y}(u, w) = 0, because E(u, w) ∈ B̃ ⊆ (vanishing on 𝒵). On the diagonal, a_{x,y}(u, u) = xᵀD(u)y.
3. A generic point of 𝒵_c detects every D(u) that does not vanish identically on 𝒵_c. Finitely many proper closed sets can be avoided in an irreducible variety.
4. So K := ∪_c K_c splits into ≤ q pieces, each with a rank-≤ μ fit.
5. On V∖K, D(u) ∈ Ref(B̃). Then R̃^{(u)} ∈ Ref(B̃), and the slice rank is ≤ dim Ref(B̃) + m₂ + m₃. ∎

**Corollary.** If 𝒵 is irreducible and B̃ is reflexive, then minrk ≤ k for **all** count patterns.

**Exact residual crack.** The micro-crack is now confined to **m₀₂ + m₀₃ ≥ 1 together with (q ≥ 2 or Ref(B̃) ⊋ B̃)**, after all rank-1 elements of B̃ have been C2-absorbed. M2-5's L₁ ⊕ L₁ᵀ is exactly the q = 2 case: it is exactly reflexive, but Ref_gen exceeds it by one dimension.

### 4.4 Minimal test cases and the asymptotic target

1. **m₀₁ = 2 (pencils), a finite problem.**

   > **[Beat-0B correction, #19 and #20.]** My Azoff attribution was wrong: 2-dimensional matrix spaces are **not** always reflexive. span{I₂, E₁₂} has dim Ref = 3. The exact classification (#20) is that, over F̄, the only non-reflexive 2-dimensional spaces are J₂(γ) ⊕ 0, and these contain a rank-1 matrix. After C2 absorption every 2-dimensional B̃ is reflexive, so the only obstruction is reducibility of 𝒵. In any case all of §4.3–4.4 is superseded by #21 Thm CS41-Class1-2x; see §7.

   With reflexivity settled, the only obstruction is reducibility of 𝒵. That happens iff x ↦ span(Q̃₁ᵀx, Q̃₂ᵀx) drops to rank ≤ 1 on a hypersurface. This can be read off the **Kronecker canonical form** (minimal indices and Jordan blocks).

   Phase 1 should run an exhaustive Kronecker-type sweep. For each degenerate type, embed it in the smallest G with minrk(G) = k + 1 (C₅[K̄₂] at k = 4 with (m₀₁, m₀₂) = (2, 2) or (2, 1) + m₀₃ = 1) and decide existence exactly with Gröbner/CAD. A positive answer is a reflexive-closure escape witness. A negative answer for all types closes m₀₁ = 2 completely.

2. **What an asymptotic R1 escape would need.**
   - Every rank method on C₇ is ≥ H_f = 3.5 > ϑ₇ per coordinate (Stage 36 Theory 4 and the fractional-Haemers spectral point).
   - A crossing sum beating ϑ needs pr(T_n) ≲ ϑ₇ⁿ while minrk(C₇ⁿ) ≥ 3.5ⁿ.
   - By S41-6 this forces (q − 1)μ + (dim Ref(B̃_n) − m₀₁) ≥ 3.5ⁿ − ϑ₇ⁿ. That is an **exponential reflexive excess** (spaces with B̃x ≈ everything) or exponentially many incidence components.
   - That is the precise structural target for `clean-slate-inventor`. A family with only bounded excess per term is asymptotically sound, because constant-factor losses vanish in the n-th root.

### 4.5 Clean-slate vetting against the Calibration Quartet

| Idea | Soundness | Multiplicativity / all-n | Quartet | Verdict |
|---|---|---|---|---|
| Proportional-level Lasserre `Las_{cn}(Gⁿ)` | Sound (≥ α) | **Not known submultiplicative** ⇒ finite n gives nothing on Θ (§1.2) | G1: safe. G₂₇: unknown. | Viable **only as a theorem** (an all-n dual with rate < ϑ). The first calibration is proving L∞^{(cn)}(G₂₇) < 9. |
| Polynomial / rank methods of any degree | Sound | Submultiplicative | **≥ 3.5ⁿ on C₇** | **Dead on C₇** (Stage 36 T4, H_f). |
| New asymptotic-spectrum point Φ | Must be ≥ Θ | Multiplicative by definition | **Necessary:** Φ(C̄₇) ∈ (2.109916, √5] (W32.3). Φ must be *non-complement-symmetric*: worse than ϑ on C̄₇ but better on C₇. | The only Class-A-capable shape. Pre-flight: compute Φ on (C₅, C̄₇, C₇, G₂₇) before any C₇ⁿ compute. |
| Non-1-marginal quantum / NPA | — | — | NPA^{tr}_t ≥ Las_t (Phase-Erasure H4) | Dominated by Las_t, so it inherits §2's verdict. |

---

## 5. Move 4: U-Sensitive Dual for Open Lemma T4-DenseV (Landmark)

**Notation** (from [M4](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M4_DENSEV_LIFTED_GPI_AND_DELTA2.md)).
- G(M) = Cay(F₇^r, Σ(M)∖0), with Σ(M) = T^r + M T^r. Holes Z = complement. M is edge-free.
- GPI split (A₁, A₂, B₁, B₂). Σ₁ := T^{A₁} + M_{·,B₁}T^{B₁}. Bound: ϑ′(G(M)) ≤ ϑ′(Cay Σ₁)/ϑ̄^{|A₂|+|B₂|}.
- N := M_{A₂,B₁} and P := M_{A₁,B₁}.

### 5.1 Lemma S41-7 (monotone sandwich for asymmetric drops) [PROVED]

> For A₂ = ∅ let f(B₁) := ϑ′(Cay Σ_{B₁})/ϑ̄^{r−|B₁|}. Then for every j ∈ B₁, f(B₁) ≤ f(B₁∖j). Moreover f([r]) = ϑ′(G(M)) and f(∅) = F₀^r.

*Proof.* Apply GPI to the Cayley graph Cay Σ_{B₁}, writing Σ_{B₁} = Σ_{B₁∖j} + m_j T, with W := Ψ ∗ (push-forward of h₇ under b ↦ m_j b).
- **W ≤ 0 on holes of Σ_{B₁}.** If x − m_j b ∈ Σ_{B₁∖j} for some b ∈ T, then x ∈ Σ_{B₁}. So for x a hole of Σ_{B₁}, every x − m_j b is a hole of Σ_{B₁∖j}, where Ψ ≤ 0.
- **W(0) ≤ Ψ(0).** We need ±m_j ∉ Σ_{B₁∖j}. Otherwise m_j = a + Σ_{i≠j} m_i b_i gives a + M(b′ − e_j) = 0, contradicting edge-freeness.
- **Ŵ = Ψ̂·ĥ₇(m_jᵀ·) ≥ 0.**
- **f(∅) = F₀^r**, since ϑ′(C₇^r)/ϑ̄^r = ϑ₇^{2r}/7^r. ∎

**Consequences.**
1. Growing |B₂| = c·t can only **weaken** the bound. B40-4's numbers (truth 2.57 < drop-1 5.086 < drop-2 6.113 = F₀⁴) are exactly this chain; I reproduced them zero-shared-code: 5.086, 5.435, 5.196, 5.509.
2. Any all-r bound f ≤ c^r F₀^r implies DenseV, and is strictly harder, because Σ₁ ⊂ Σ(M) means Cay Σ₁ has fewer edges.
3. **Falsified as a strategy.** "Generalise the |B₂| = 1 drop to all r" is DenseV plus a handicap, posed on the same 7^r vertices.

### 5.2 Lemma S41-8 (coset reduction and gauge invariance) [PROVED]

> (i) Cay(F₇^r, Σ₁) is 7^Δ disjoint copies of R(P, N) := Cay(F₇^{A₁} × im N, {(a + Pb, Nb)}∖0), where Δ = |A₂| − rk N.
>
> (ii) R(P, N) ≅ R(P + ΦN, N) for every linear Φ, and R depends on N only through ker N. So the GPI bound is a function of (K := ker N, P|_K, Δ).
>
> (iii) If N is injective, the GPI bound equals F₀^r exactly.

*Proof.*
- (i) Σ₁ ⊆ F^{A₁} × im N, and the coset count is 7^{|A₂|−rk N}.
- (ii) Use the graph isomorphisms (z, y) ↦ (z − Φy, y), and y ↦ g(y) on the second factor. The T-noise lives only on the first factor.
- (iii) With K = 0 the reduced graph is ≅ C₇^{|A₁|} ⊠ (C₇^{|B₁|} relabelled). The bound is then 7^{|A₂|−|B₁|}·ϑ₇^{|A₁|+|B₁|}/ϑ̄^{|A₂|+|B₂|} = ϑ₇^{2r}/7^r. ∎

**Corollary.** A₂ = ∅ ⇒ Δ = 0. **Asymmetric drops never reduce dimension.**

### 5.3 Theorem S41-9 (reduction–erasure dichotomy) [PROVED, under general position]

Let M = M₀ + UVᵀ with M₀ block-diagonal and rk U = rk V = s. Let ρ := rk M₀_{A₂,B₁}.

> (a) **Necessary condition.** If the GPI bound depends on U at all, then rk U_{A₂} < s or col(U_{A₂}) ∩ im(M₀_{A₂,B₁}) ≠ 0. In all cases Δ ≤ |A₂| − ρ + s.
>
> (b) **Aligned splits.** If M₀_{A₂,B₁} = 0 and U_{A₂} is injective, the bound is **completely independent of U**. M4-4 is the case A₂ = B₂ = I^c.
>
> (c) **General position.** Suppose U is in general position with respect to M₀ (for every split, dim(col U_{A₂} ∩ im M₀_{A₂,B₁}) = max(0, rk U_{A₂} + ρ − |A₂|), and rk U_{A₂} = min(s, |A₂|)). Then every U-sensitive split has Δ ≤ 2s − 1.

*Proof.*
- By S41-8(ii), U enters only through K = ker(M₀_{A₂B₁} + U_{A₂}V_{B₁}ᵀ) and through P|_K ∋ U_{A₁}V_{B₁}ᵀ|_K.
- U_{A₁} survives iff V_{B₁}ᵀ|_K ≠ 0. That means there is b with M₀_{A₂B₁}b = −U_{A₂}λ and λ = V_{B₁}ᵀb ≠ 0, which gives (a).
- (b) Here K = ker V_{B₁}ᵀ, which is U-free.
- (c) Either |A₂| < s, so Δ ≤ |A₂| ≤ s − 1, or s + ρ − |A₂| ≥ 1. Combined with (a), Δ ≤ 2s − 1. ∎

**Honest caveat.** Over F₇, general position cannot hold for all 4^r splits at once. For random U, a union bound gives U-sensitive splits with Δ ≲ 0.712r + 2s with high probability. The structural message survives: **Θ(r)-dimensional reductions see U only through algebraic coincidences.**

### 5.4 Lemma S41-10 (exact quotient representation and quotient-gain formula) [PROVED]

> (i) G(M₀ + UVᵀ) ≅ Γ(M₀, V)/L_U, where:
> - Γ(M₀, V) := Cay(F₇^r × F₇^s, {(a + M₀b, Vᵀb)}∖0) is U-free and lifted-product;
> - L_U := {(−Uλ, λ)} has order 7^s and is edge-free in Γ.
>
> (ii) For every Delsarte dual W on Γ (W ≤ 0 on holes, Ŵ ≥ 0):
> ϑ′(G(M)) ≤ Σ_{ξ∈F₇^r} Ŵ(ξ, Uᵀξ)/Ŵ(0) = 7^{−s}·B_W(Γ)·(1 − ν_W),
> where B_W(Γ) := 7^{r+s}W(0)/Ŵ(0) and ν_W := −Σ_{λ≠0} W(−Uλ, λ)/W(0).
>
> (iii) **Zero-set rigidity.** Let W_θ be a ϑ-type dual (W = 0 on holes, which covers every product or LiftedSubmult dual). Then ν = 0, and the bound is U-independent: this is the trivial quotient inequality, and it is symmetric LiftedGPI with I = [r]. Suppose moreover that Ŵ_θ vanishes somewhere in every class {η − Uᵀξ = ζ}, as all h₇-product duals do (take ξ₁ = 3). Then **no perturbation of W_θ supported on L_U∖0 is feasible.**

*Proof.*
- (i) π(z, λ) = z + Uλ is surjective with kernel L_U, and π(S_Γ) = Σ(M). Edge-freeness of L_U is edge-freeness of M.
- (ii) Push W forward to Γ/L_U: W′(x + L) := Σ_ℓ W(x + ℓ). Then W′ ≤ 0 on quotient holes, Ŵ′ = Ŵ|_{L^⊥} ≥ 0, W′(0) = Σ_{ℓ∈L}W(ℓ), and Poisson summation gives the formula with L^⊥ = {(ξ, Uᵀξ)}.
- (iii) A perturbation c on L∖0 changes Ŵ by ĉ(η − Uᵀξ). Feasibility at the zeros forces ĉ ≥ 0 on F₇^s, while Σ_ζ ĉ(ζ) = 7^s c(0) = 0. So ĉ ≡ 0. ∎

**Architecture this dictates.**
- A U-sensitive all-r dual is a **strictly-ϑ′ dual on the U-free graph Γ(M₀, V) with negative mass on the 7^s − 1 lattice points (−Uλ, λ)**, evaluated on the twisted Fourier lattice {(ξ, Uᵀξ)}.
- It cannot be a perturbation of a product dual. It must exploit hole-negativity globally, as the true r = 4 optima do.
- The design variables (W on Γ) are U-free and block-structured. U appears only in the evaluation lattice.

### 5.5 New certified data at r = 4, and the floor on the decay constant

Our own LPs give:
- ϑ′(G(M_{H₅})) = ϑ̄ exactly, which is 0.85336·F₀².
- ϑ′(G(M_{H₅}^{⊕2})) = ϑ̄² = 0.72822·F₀⁴.
- The four killer shears give 2.571, 3.318, 2.359, 3.778. These lie *below* the unsheared value, at 0.53–0.85×.

| Census (r = 4, ϑ′/F₀⁴) | N | median | max |
|---|---|---|---|
| Edge-free 2×2 blocks, r = 2, **exhaustive** (ϑ′/F₀²) | 904 | — | **0.853356** (448 blocks); the other 456 blocks give 0.404 |
| Dense rank-1 shears of random block-diagonal M₀ | 2,500 | 0.543 | **0.897909** |
| Unstructured random edge-free 4×4 | 1,500 | 0.543 | 0.871315 |

1. **[REFUTED] "one block per unit of rank", truth version.** I tested ϑ′(G(M₀ + uvᵀ)) ≤ F₀^r·0.8534^{t−s}, the conjecture that would have closed DenseV for s < r/2. It fails at t = 2, s = 1. The witness is:
   - M₀ = [[2,0],[5,3]] ⊕ [[2,5],[2,3]], u = (4,3,1,3), v = (5,2,3,4).
   - It is edge-free (brute force over T⁸) with det ≡ 1.
   - The certified primal gives ϑ′ ≥ 5.489122 = **0.897909·F₀⁴ > 0.853356·F₀⁴**.

   Rank-1 shears can also raise ϑ′ by up to 5.217× over a low-ϑ′ M₀. So "shear stability" with a constant factor fails as well.

2. **Lemma S41-11 (decay-constant floor) [PROVED from the CERT-NUM witness].** Direct sums satisfy G(M₁ ⊕ M₂) = G(M₁) ⊠ G(M₂), and ϑ′ is supermultiplicative (tensor product of primals). So F_max(r) := max_M ϑ′(G(M))/F₀^r is supermultiplicative, and lim F_max^{1/r} = sup_r F_max(r)^{1/r}.
   - Exhaustive data give F_max(2)^{1/2} = 0.92377.
   - The witness gives F_max(4)^{1/4} ≥ **0.97344**.
   - **Therefore any universal bound ϑ′(G(M)) ≤ c^r F₀^r needs c ≥ 0.97344.**
   - The per-coordinate defect shrinks about 2.9× from r = 2 to r = 4, and the extremiser is a **dense rank-1 shear**, i.e. squarely DenseV.
   - This is consistent with the S26-C13-1 rate e^{−6.8e−6 r}. It warns that DenseV's constant, if it exists, is close to 1. A proof must be sharp, not lossy.

### 5.6 Phase-1 redirect for Move 4

1. **Drop** the |B₂| = ct asymmetric-GPI scaling program (S41-7, S41-8).
2. **Decisive numeric.** Compute F_max at r = 6 over dense rank-1 and rank-2 shears, using 117,649-vertex certified FFT LPs (the M4 machinery is adequate).
   - Report F_max(6)^{1/6} against 0.97344.
   - If it keeps climbing towards 1, DenseV is in danger as a *ϑ′ statement*, independently of proof technique. That would be a landmark-relevant negative.
3. **Theory.** Build twisted-lattice duals (S41-10) and hole-negative strictly-ϑ′ duals on Γ(M₀, V). Calibrate first on the r = 4 witnesses above: the dual must certify ≤ 5.4892 on the witness and ≤ 2.5712 on the killer u = (2,4,6,6).

---

## 6. Summary of New Beat-0A Lemmas

| ID | Statement | Status |
|---|---|---|
| S41-1 | Finite Las₂ data cannot decide Conj L∞ (supermultiplicative extensions). | PROVED |
| S41-2 | Z_n-only signed Las₂ ≤ ϑ(G₂₇)ⁿ for all n (bug detector). Gain lives in V₆ zero-mode blocks. | PROVED |
| S41-3 | Leverage = 3^d\|C\|² − 7^d(\|C\| + 2e(C)). Classification of tautological spectral functionals. | PROVED |
| S41-4 | Gauge freedom. The Lovász gauge zeroes (3,1,1), (3,2,1), (3,3,3), and a reversing gauge exists. | PROVED |
| S41-5 | Class #1 with m₀₂ = m₀₃ = 0 ⇒ minrk ≤ k for arbitrary m₀, m₁. | PROVED (cond. S34 T2.2(1)) |
| S41-6 | minrk ≤ q·μ + dim Ref(B̃) + m₂ + m₃. Irreducible + reflexive ⇒ closed. | PROVED (cond. S34 T2.2(1)) |
| S41-7 | Asymmetric drops are monotone and weakening. Their all-r decay ⇒ DenseV. | PROVED |
| S41-8 | Coset reduction 7^Δ. The bound depends on (ker N, P\|_ker N). N injective ⇒ F₀^r. | PROVED |
| S41-9 | Reduction–erasure dichotomy: U-sensitive ⇒ Δ ≤ 2s − 1 (general position). | PROVED (GP) |
| S41-10 | G(M) = Γ(M₀, V)/L_U. Quotient-gain formula. Zero-set rigidity. | PROVED |
| S41-11 | Decay-constant floor c ≥ 0.97344. The truth-version OBR conjecture is refuted. | PROVED from a CERT-NUM witness |

---

## 7. Beat-0B Addendum (after #16–#21)

1. **S41-6 is superseded.** `clean-slate-inventor`'s **Thm CS41-Class1-2x** (#21) proves minrk_F̄(G) ≤ μ + 2m₀₁ + m₂ + m₃ = k + m₀₁ ≤ 2·pr_F̄(T), conditional only on S34 T2.2(1).
   - I checked it line by line.
   - **Why it works.** It runs the rank-one test (x₀, y₀) over the irreducible open generic-rank locus Ω ⊆ U₃ instead of over the components of 𝒵. It then bounds the slice cover of 𝒲 = {A : Ax ∈ B̃x ∀ x ∈ Ω} by 2r, via the t¹-coefficient of (r+1)-minors of Φ(x* + tx). This argument is characteristic-free.
   - **Consequence.** Asymptotically, pr(T_n) ≥ minrk(Gⁿ)/2, so the rate is ≥ H_f(G).
   - #19's sharpening of S41-6 (multiplier 1 on m₀ + m₁) is also correct, but it is now moot.
2. **S41-10 is exact.** By #18's Bochner argument, independently checked in #19 and by me, the minimum over Γ-duals of Σ_ξ Ŵ(ξ, Uᵀξ)/Ŵ(0) **equals** ϑ′(G(M)).
3. **New Lemma S41-12 (lattice-cancellation principle) [PROVED].** Take V ∈ 𝓑_bad^t, so that ϑ′(Γ(M₀, V))/7^s ≥ (1 − o(1))F₀^r (M4-2). Every Γ-dual W has 7^{−s}B_W(Γ) ≥ 7^{−s}ϑ′(Γ). Hence, by S41-10(ii) and exactness:
   - ϑ′(G(M)) ≤ c^r F₀^r is equivalent to the existence of Γ-duals with 1 − ν_W ≤ c^r(1 + o(1));
   - all exponential decay must come from **near-total cancellation of W on the 7^s points of L_U**;
   - additive or perturbative duals give 1 − O(tε), confirming #19, and zero-set rigidity forbids perturbing product duals.
4. **Scope fix to S41-11.** The floor c ≥ 0.97344 applies to any ϑ′-decay bound claimed for **all** edge-free M. Before applying it to Open Lemma T4-DenseV itself, one must check (WP 4.3) that the witness and its direct sums lie in the 11.76 % Δ₂ island. Its M₀ contains a 0-hole block.
5. **r = 6 thresholds for WP 4.1.**
   - Direct-sum baseline: F_max(6) ≥ 0.897909 × 0.853356 = 0.76624, i.e. a per-coordinate rate of 0.95659.
   - F_max(6)^{1/6} climbs past the r = 4 floor iff **F_max(6) > 0.897909^{3/2} = 0.85084**.

**Open questions for Beat 0B.**
- (i) `theory-integrator`: confirm the Azoff 2-dim reflexivity citation.
- (ii) Confirm the best known α(G₂₇⁴) for the C1 floor.
- (iii) Independently re-derive S41-5, S41-6 and S41-10 (Audit B or a peer).
