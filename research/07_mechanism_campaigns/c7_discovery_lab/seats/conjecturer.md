# C7 DISCOVERY LAB — SEAT: CONJECTURER — the post-kill betting sheet

**Seat:** conjecturer · **Date:** 2026-12-17 · **Anchor:** lab worktree 00:55.
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := ϑ(C₇) = 3.3176672073940954.

**Read:** SEAT_BRIEF; TEST_LOG T-01–T-03; KILL_LOG K-01–K-10; REASSESSMENT_2026-12-17; PHASE5_SYNTHESIS; WALL_AUTOPSY_DRAFT; all 11 seat memos (cartographer; fresh-eyes-a/b; field-probability, -information, -algebraic-geometry, -analysis-dynamics, -number-theory, -combinatorics, -tcs-optimization, -topology). I read every memo, including the three that landed at 00:51–00:52.
**New arithmetic today:** `checks/conjecturer_check.py` → `conjecturer_check_out.json` (recomputed from the saved n=5 minimisers and `checks/rt2_code33_0.600.npy`). One correction to a field memo (FP-2, §5) and one new number (Φ₃) come from that run. No ledger edits.

**Tags:** [Proved] / [Numerical] / [Idea] / [Conjecture] / [Refuted].

---

## 0. One screen: five mechanisms, one bet

T-01 deleted local-limit consistency (uniform^k ∈ P_k for every k). T-02 deleted the pointwise conditional-variance engine (CSB, by −1.37 to −1.86). T-03 left FI-4 alive at θ-strength only (margin +.04477 at n=3; the iid θ-design saturates every block face). After those kills, and after reading all eleven field memos, only five mechanisms still have a quantitative handle and a cheap next move:

| # | mechanism | P(first proof) | the one number that makes it live |
|---|---|---:|---|
| **CJ-1** | **all-n response–Dirichlet (LC) budget, `C₁≥0`; paired with SP** | **.30** | C₁/Θ=2.37 at the n=3 33-code branch; all ten Phase-5 rows C₁≥.20 (min ratio 1.24) |
| CJ-2 | level-3 type-limit SDP (n-uniform Face II) | .14 | Las₃(C₇²) ∈ [10, 10.000025] = α₂ < θ² = 11.006916 |
| CJ-3 | K-flat design obstruction (R0 equality case) | .14 | exact K-flat ⇒ 7\|M, M=7 at n=2; no 7-set exists (5040 checked) |
| CJ-4 | Vrana connectedness + low-degree polynomial cohomomorphism | .10 | K:={f(C₇)} is a connected interval containing θ |
| CJ-5 | Chvátal–Gomory closure (non-conic hierarchy) | .08 | CG₁(C₇)=3=α; CG₀=7/2; cg₁(C₇²) uncomputed |
| — | FS-3 / FC-4 nonstationary (S-adic, Bratteli) construction | .06 | θ is not Perron; only finite *single-matrix* attainment is excluded |
| — | none of the above: a new object | .18 | — |

**Branch odds (unchanged from Step 23): P(Θ<θ)=.65, P(Θ=θ)=.35.** Nothing since the last sheet moves the branch by more than noise; what did change is *which* mechanism I would bet on.

> **BEST BET (one line): the mechanism is the all-n conditional-variance (LC) budget in its first Dirichlet truncation — `C₁ = 2Var_p(h)+E_q[a]−Var_q(r) ≥ 0` for every KKT point — plus the entropy floor SP. Next test: an exact Sturm/SOS certificate of C₁≥0 at n=2 on the recorded 5-state (.60) / 6-state (.56) lumped chain.**

The one-page answer is `BEST_BET_DRAFT.md`.

---

## 1. What the kills did to the board

- **T-01 (MH-1 vacuous).** No block-local consistency programme survives: q_k=uniform^k∈P_k, consistent for all k, and P_k has affine dim 7^k−5^k−2k around it (Stage-26 θ-face theorem). Any future local-limit obstruction must add a condition explicitly violated by uniform^k. Closed.
- **T-02 (CSB refuted).** After pointwise variance≤mean+bias² dies, `Θ_n=E+Var_p(h)−E_q Var_q(a|X)` remains an exact identity, not a proof. Depth is not the problem — the *conditional* inequality was simply the wrong (too strong) statement. The averaged covariance target C₁ is untouched (the CSB min slacks are pointwise).
- **T-03 (FI-4 passes).** The fractional-cover block-Marton inequality has margin +.04477 at n=3. But even if proved it is only θ-strength, and the iid θ-design attains every face. It can never prove Θ<θ by itself (see §5).
- **New field additions (after the brief):** FC-1 (K-flat), FT-2/CG, FTC-1, FS-1, FS-3, AG-1, AG-2, AG-3, FI-3, NT-1, TC-2/3 survive as objects; FC-2/FC-3, TC-1/TC-4, FTC-3 and the whole rank/comm/equivariant cohomology lanes are now closed.
- **The two known obstructions to a proof remain:** P1 is false in (.595688,1], so the finite reduction LC⇒all-n is gone; and every fixed-level SDP value on record is ≥3.272085 or θ-tight. That is why my top bet is a *non-convex, KKT-specific inequality*, not a relaxation.

---

## 2. Mechanism cards

### CJ-1 — Response–Dirichlet (LC) budget: C₁≥0 for every KKT point  [BEST BET]

- **Field / analogy source.** Probability / Markov-chain potential theory: law of total variance, Dirichlet forms, log-concavity of an equilibrium pressure.
- **One-sentence claim.** The mechanism that decides Θ(C₇) is an all-n inequality of the KKT equilibrium: for every n, every s∈[u₁,.60], every KKT minimiser p of m_n(s),
  **C₁(n,s) := 2Var_p(h) + E_q[a] − Var_q(r) ≥ 0**,  where r := a−h(X)−h(Y)+E_q[a],
  equivalently δ:=Var_q(r)−E_q[a] ≤ 2Var_p(h). Together with the uniform entropy floor SP (∃s0,c ∀n Δ_n(s0)≥c) the proved (P3) gives Θ<θ. Stronger intact target (corrected FP-2): **Φ_n ≥ E_q[a]**, i.e. (log m_n(e^{−β}))″ ≤ 0.
- **Exact claim and quantifiers.** W_s=I+sA(C₇), m_n(s)=min_{p∈Δ} pᵀW_s^{⊗n}p; q(x,y)=p_xp_yW_xy/m; a=a(x,y)=# adjacent coordinates; h(x)=E_q[a|X=x]; E=E_q[a]; Var=Var_q(a)=E_q[Var_q(a|X)]+Vh; Θ_n=2Vh−(Var−E); u=h−E; K_xy=p_yW_xy/m. Claim: ∀n≥1 ∀s∈[u₁,.60] ∀p∈argmin m_n(s): C₁≥0. Independent conjunct: SP holds for the same s0 with one c>0. (P3) [Proved] then gives Θ≤θ exp(−F_{s0}^{−1}(c)(1−u₁/s0)) for F_s(x)=h₂(x)+x ln(2s).
- **Root quantitative reason.** The exact spectral identity `Φ_n=Θ_n+2Σ_j c_j²(1/λ_j−1)≥Θ_n` makes C₁ its m=1 truncation: `C₁=Θ_n+2(Vh−Kuu)=Θ_n+E_q[(h(X)−h(Y))²]` (using Kuu≤Vh by contraction). The relative margin C₁/Θ is >1 at all measured points: **2.37× at the n=3 33-code branch** (C₁=.230685611, Θ=.097197620 — recomputed today), 2.48× at n=5 sparse500 (.42851/.17259), 1.59× at n=5 dir1 (.62037/.39076), 1.52× at n=2 .60 (.26063/.17100); the n=1 rows are 1.24–1.27× and the product row is 1.29×, so all ten Phase-5 rows have C₁/Θ∈[1.24,2.48] and C₁≥.20. The corrected FP-2 margin is also large: Φ₃=3.179800 vs E₃=.433376; n=5 2.71512 vs 1.02051 and 3.62268 vs .97540. The killed CSB was a pointwise strengthening; C₁ uses the averaged covariance plus the Dirichlet term. With no uniform spectral gap (λmax<1 = .9886) and c_j=0 on the bottom spectrum only numerically, a Dirichlet-form argument is the one route that does not need a spectral gap.
- **Old no-go it escapes / hidden assumption broken.** P1 block saturation is false, so "LC needs a product minimiser" is gone. After CSB, "only a pointwise conditional-variance bound can prove Θ_n≥0" is also broken: the target is averaged and uses `E_q[(h(X)−h(Y))²]`. (Field-analysis's C₁ witness shows the KKT condition is essential — C₁ is not a distributional inequality; this is exactly why it is a plausible KKT theorem.)
- **Closure shape.** S (all-n sequence bound). With SP and (P3): strict gap.
- **Nearest prior.** `research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:13,40,99` (§2 exact spectral form; §5 "L1′ is the most attractive single target"); my recount gives C₁/Θ∈[1.24,2.48] over the ten Phase-5 rows (1.52–2.48 non-product; the memo's ≥1.5× line does not hold on the n=1 and product rows of that same table). `phase5/m1-lc/README.md` §0 (δ≤2Vh); field-probability FP-1 identity (correct part). Not a new object: the seat bet is that this target is the winner.
- **Path to Θ(C₇).** Prove C₁≥0 (or Φ≥E) for all n,s, plus SP; (P3) then yields Θ<θ. If C₁<0 at one KKT point, LC and this bet die; the failed P1 route does not return.
- **First decisive test (cheap, calibration, expected outcome).** Exact **n=2** certificate: both phases are rational, and the lumped chain is 5-state (.60)/6-state (.56) (lc-proof §4.6). Clear denominators on the recorded branch and run a Sturm/SOS certificate for C₁≥0. Then use the just-saved **`checks/rt2_code33_0.600.npy`**: C₁=+.230685611, Θ=.097197620, Φ=3.179799653, E=.433376298 — all positive (my run). Calibration gate: C₅ must not be over-killed; any claimed all-n C₁ must also be C₅-consistent.
- **Pre-registered kill.** (i) Any KKT point (any n, any s∈[u₁,.60]) with C₁<0 kills the target; (ii) any negative value in the exact n=2 Sturm/SOS branch kills it; (iii) a proof that C₁≥0 is equivalent to Θ≥0 (no weaker) kills the "cheap sufficient" reading; (iv) corrected FP-2 dies at any point with Φ_n<E_q[a].
- **Tags.** [Numerical] (all margins), [Conjecture] (the all-n inequality).

### CJ-2 — Level-3 type-limit SDP: the first n-uniform convex object that can beat θ

- **Field / analogy source.** Representation theory / partition algebra (Schur–Weyl): n-uniform level-3 moment SDP over type counts.
- **One-sentence claim.** Let β₃ be the value of the n-uniform level-3 type-moment SDP in the type algebra T_n=C[Orb_{B_n}((Z₇ⁿ)³)], B_n=Z₂≀S_n (AG-1, after Step-23 R2). Then **β₃<θ** (hence Θ≤β₃<θ): the 3-point flag block is the first convex all-n object that drops below the Delsarte floor.
- **Exact claim and quantifiers.** One n-independent optimisation over the 172 local triple types and pair types 25 (n enters only through the type-algebra structure constants). Claims: (a) its n=3 value is <θ³=36.517283; (b) as n→∞ its rate is <θ. Quantifiers: all n (n-uniform), not a fixed-level anchored Las_t. (If the reader's formalisation of β₃ differs, the claim is the one in AG-1 §2 verbatim.)
- **Root quantitative reason.** Delsarte is level 1 and θ-tight. Fixed-level 2 is now blocked: L₂≥114.63044^{1/4}=3.27208497 (A41-1), only 1.4% below θ; no fixed-level-2 value can "just barely" certify below that. The first level with an actually sub-θ finite-n value on record is level 3: Las₃(C₇²)∈[10, 10.000025] = α₂, 9.1% below θ²=11.006916; τ(2)=3. A type-level-3 block is the smallest symmetric object that could carry that fall to all n. At n=3 the gap to attack is 36.517283→33 (9.6%).
- **Old no-go it escapes / hidden assumption broken.** "Fixed-level Lasserre is closed" is only Conj L∞ (W1), not a theorem; L₂<θ is open. "S_n-invariant moment consequences collapse to the 2-point type LP" is false at level 3: the 3-point flag PSD block is genuinely 3-point.
- **Closure shape.** D/S: β₃<θ ⇒ Θ<θ; β₃=θ is a no-go for the type-limit programme.
- **Nearest prior.** Step-23 `representation_theorist/README.md:42–51` (R2, never run); field-algebraic-geometry §2 AG-1 (50–72); no compute hit.
- **First decisive test.** Fix AG-1's n=2 claim: by convexity averaging over B_n is lossless, so the n=2 type-collapsed level-3 SDP is the recorded symmetric level-3 value 10 (=α₂), not a new drop. The live test is **n=3**: pair-type-only LP must return θ³=36.517283 (calibration); add the triple-type flag PSD block (full type algebra, Aut(C₇³)=D₇≀S₃ symmetry) and compare with 33 and θ³. A value <θ³ (ideally =33, independently certified) is the first n-uniform Face-II success; value θ³ kills. Calibration: C₅ n=2 must give 5.
- **Pre-registered kill.** Value = θ³ at n=3 with the flag block; or a proof that the level-3 type moment is implied by level-2 PSD + Delsarte.
- **Tags.** [Idea] object, [Conjecture] drop.

### CJ-3 — K-flat design obstruction: no θ-rate sequence can satisfy the R0 equality support condition

- **Field / analogy source.** Design theory / coding theory (Delsarte designs, orthogonal arrays, Rao bound) applied to the equality case of the θ bound.
- **One-sentence claim.** For independent S_n⊂Z₇ⁿ with M_n=|S_n|, put p(k)=|Ŝ_n(k)|²/(7ⁿM_n), K_n={0,±1,±2}ⁿ, D_n:=Σ_{k∈K_n∖{0}}p(k). **No sequence with |S_n|^{1/n}→θ is asymptotically K-flat (D_n→0).** Equivalently, the equality support condition of the Delsarte LP cannot be met by 0/1 sets; contrapositive gives Θ<θ.
- **Exact statement and quantifiers.** The proved R0 identity gives θⁿ−M = θⁿ Σ_{k∉Z_n}L(k)p(k), Z_n={0}∪{k: ∃i, k_i∈{±3}}, L(k)=∏(1+2c cos(2πk_i/7)), λ_{±3}=0, λ₂=.753020; since L(k)≥λ₂ⁿ on K_n∖0, `D_n ≤ δ_n/λ₂ⁿ` with δ_n=1−M/θⁿ. Claim (conjecture): ∀ sequences of independent sets with M_n^{1/n}→θ, D_n↛0 (equivalently no θ-rate near-flat design exists). Converse: a K-flat sequence of that size would be an equality object, not a bound.
- **Root quantitative reason.** K-flatness is not a relaxation: it is an identity at equality. Exact K-flat forces 7\|M via the coordinate characters and |S|≥3ⁿ (Rao: the characters {0,1,2}ⁿ are orthogonal on S), and at n=2 it gives M=7 only; all 5040 permutation 7-sets fail (field-combinatorics, brute force). So the equality face has *no* 0/1 point at n=2, while the Rao bound 3ⁿ=9<θ²=11.006916 says linear algebra alone is not enough. The unresolved quantitative variable is D_n: if D_n→0 at the known optimum sizes (n=2..7), the equality condition is not obstructive and the card dies.
- **Old no-go it escapes / hidden assumption broken.** "Delsarte LP = θⁿ all n" treats the LP value as all its content; here the *support condition at equality* (Fourier support ⊂ Z_n, all low modes flat) is new. It is not the retired ε-column (which proved no convex all-n lower bound from the identity).
- **Closure shape.** R/S (contradiction from Θ=θ, or an all-n design bound).
- **Nearest prior.** field-combinatorics FC-1 lines 14,32–64; R0 identity PHASE0_SYNTHESIS:19–22; phase1/rigidity-bound:36–40.
- **First decisive test (cheap).** Measure D_n=Σ_{K_n∖0}|Ŝ(k)|²/(7ⁿM) on the actual d=2..7 optima (does it decay like δ_n, or stay flat?); then n=3 exact K-flat SAT over |S|∈{7,14,21,28} (7\|M). Calibration: C₅ has exact equality at n=2 (α(C₅²)=5=θ²) — no strictness can be claimed there; the C₇-specific input is λ_{±3}=0 and cubic θ. Expected: likely no exact n=3 K-flat; D_n→0 would kill.
- **Pre-registered kill.** A θ-rate sequence with D_n→0 (kills FC-1); or D_n of the known optima already decays as δ_n/λ₂ⁿ (equality condition not obstructive). A K-flat 7-set or a K-flat sequence of size only 3^{n−o(n)} does not decide.
- **Tags.** [Conjecture] obstruction; [Proved] small exact facts from FC-1.

### CJ-4 — Vrana connectedness + a low-degree polynomial cohomomorphism (an equality-branch route)

- **Field / analogy source.** Spectral geometry of the graph asymptotic spectrum; real-algebraic connectedness; polynomial inequalities on the preorder.
- **One-sentence claim.** A sound asymptotic graph-polynomial cohomomorphism p(C₇)≤q(C₇) of degree ≤6 exists such that the connected component C_θ of S(p≤q) at θ contains no point in [0,θ). Since K:={f(C₇): f∈Δ(𝒢)} is a connected interval containing θ (Vrana connectedness) and min K=Θ, this proves **Θ=θ** with no new spectral point.
- **Exact statement and quantifiers.** Δ(𝒢) compact connected; K⊂[Θ,θ], θ∈K. A sound relation p(C₇)≤_{Pe}q(C₇) means a proof in the disjoint-union/strong-power preorder: p(x)≤q(x) for every f∈Δ. If C_θ∩[0,θ)=∅ then Θ=θ. Quantifiers: one degree ≤6 pair (p,q) ∈ ℕ[x]; all f∈Δ. (The min-side connectedness/duality statement must be written; the Wigderson–Zuiddam §9 theorem is phrased for the max/asymptotic-rank side — the graph capacity is the min. This is the price of the card.)
- **Root quantitative reason.** The corridor Θ∈[3.25884075, θ] is a 1.77% interval and θ is a known point of K; every upper-bound method in the record is *monotone* in x=f(C₇) and therefore blind to connectedness. A nonmonotone relation can isolate θ in its own real solution component. The archive names the route but has no C₇ instance (stage37/lit_scout:173).
- **Old no-go it escapes / hidden assumption broken.** Every spectral proof used a point f with f(C₇)<θ (Face I); connectedness uses all of K at once. Hidden assumption: "a proof needs a new point".
- **Closure shape.** R (Θ=θ equality).
- **Nearest prior.** field-analysis-dynamics FS-1 §2; Stage-37 Process IV; Wigderson–Zuiddam survey §9; Vrana 2021; no archive C₇ instance.
- **First decisive test (cheap).** Recover the recorded k=2 "Probe CS-4 Part C" cohomomorphisms (stage-37 note gives 3.000), lift to k=4..6 by SAT/ILP over the graph-preorder relation, convert each proof to its scalar (p,q)∈ℤ[x] via the map k↦f(C₇)^k, and isolate the real roots; check whether C_θ∩[0,θ)=∅. Minutes of CPU. Expected outcome on the record: all sound low-degree components contain the corridor [3.25884,θ]. (Kill criterion: that is exactly the pre-registered kill.)
- **Pre-registered kill.** Every sound degree≤6 cohomomorphism leaves a component containing the whole known corridor; or the min-side (Shannon vs asymptotic rank) statement cannot be written (then this collapses to Face I).
- **Tags.** [Idea]/[Conjecture]; caveat stated.

### CJ-5 — Chvátal–Gomory closure: the untested non-conic hierarchy (dark horse)

- **Field / analogy source.** Combinatorial optimisation / cutting planes proof complexity; CG closure of the fractional stable-set polytope.
- **One-sentence claim.** For a fixed CG rank r, `cg_r(C₇ⁿ) ≤ (θ−ε)ⁿ` for all n (some ε>0); equivalently a Chvátal–Gomory closure of the edge LP is an all-n upper bound below θ. First numerical target: cg₁(C₇²)<θ²=11.006916.
- **Exact statement and quantifiers.** F(G)={x≥0: x_u+x_v≤1 ∀uv∈E}, CG^r its r-th Chvátal–Gomory closure (integer rounding of nonnegative combinations of valid inequalities), cg_r(G)=max{1ᵀx: x∈CG^r(F(G))}. Known: cg₀(C₇)=7/2, cg₁(C₇)=3=α(C₇) (odd-cycle cut). Claim: ∃r ∀n cg_r(C₇ⁿ)≤(θ−ε)ⁿ. Requires the open ⊠-composition law (cg_r(G⊠H)≤cg_r(G)cg_r(H) is NOT known); state it as a question, not a fact. Quantifiers: ∃fixed r ∀n.
- **Root quantitative reason.** CG is not dominated by Lasserre (unlike Sherali–Adams) and is non-conic: it is the only hierarchy in the field-TCS memo with no archive evaluation. At n=1 it is the only relaxation that reaches α exactly in one round (7/2→3). At n=2 the gap to attack is cg₀=49/2=24.5 and θ²=11.006916 versus α₂=10: a 9.1% integrality gap that could in principle be cut by a first closure. Sherali–Adams/Lovász–Schrijver are dominated by Lasserre; CG is the exception.
- **Old no-go it escapes / hidden assumption broken.** "Every sound all-n upper bound is the value of a listed conic relaxation" (W5/C has no completeness theorem); "integrality is only a finite-n tooth" (D_int/D_pc are LPs over integer count vectors, not a proof-system closure).
- **Closure shape.** S.
- **Nearest prior.** field-tcs-optimization FTC-2 §2; no archive CG computation (only a query list, phase0/math-historian:108–115); D_int/D_pc phase2/proof-architect3:120–129 (different object).
- **First decisive test (cheap).** Compute cg₁(C₇²) exactly: start from the 49-variable edge LP, separate rank-1 CG cuts (odd-cycle/rounding templates) to a fixed point, compare with θ²=11.006916 and α₂=10. Calibration: cg₁(C₅²) must be ≥5=α(C₅²) (never over-kill C₅). Then check the ⊠ law on C₇⊠C₇. Expected: cg₁(C₇²) may stay at θ² or at least not fall to α; no all-n conclusion without the law.
- **Pre-registered kill.** cg₁(C₇²)=θ² (no drop) or a proof that CG closures are not ⊠-submultiplicative / compose for this object.
- **Tags.** [Idea]; value uncomputed.

---

## 3. Betting sheet and the first falsifier

**Ranked single-mechanism probabilities:** CJ-1 .30 · CJ-2 .14 · CJ-3 .14 · CJ-4 .10 · CJ-5 .08 · FS-3/FC-4 construction .06 · a new object .18. **Branch:** Θ<θ .65 / Θ=θ .35.

**Falsifier I would run first (and the next test of the BEST BET):** the exact **n=2 Sturm/SOS certificate for C₁≥0** on the recorded rational branches (5-state .60 / 6-state .56 lumped chain, lc-proof §4.6). It is a *proof attempt* for the top card: success converts C₁ to an exact finite-n theorem (then n=3), failure at a stated branch is a clean pre-registered kill. The second cheap check is the corrected FP-2 at the freshly saved n=3 branch (already +2.746: Φ₃=3.179799653, E=.433376298).

**Convenience anti-bets (not cards):** Conj L∞ holds (fixed-level Lasserre stays θ-tight) .70; θ-ceiling all d .70; Q-ψ strength-blindness continues .60; weighted-type Marton gap (FI-3) is zero .80; AG-2 Box-θ has no composition law .85; FI-4 cannot decide strictness .95.

---

## 4. The single BEST BET (one page is `BEST_BET_DRAFT.md`)

**If I could make one bet on the mechanism that solves Θ(C₇), it is the all-n response–Dirichlet budget (LC), in the form C₁≥0 for every KKT minimiser — combined with the entropy floor SP — not a new relaxation and not a new spectral point.** The mechanism is a KKT-specific inequality, and the next test is exact: an n=2 Sturm/SOS certificate of C₁≥0 on the recorded lumped chain, then the n=3 branch (`rt2_code33_0.600.npy`). Its margins are the largest in the record (1.24–2.48× over all ten Phase-5 rows; 1.52–2.48× on the non-product rows), it is immune to the CSB and P1 kills, and its missing lemma has been isolated (lc-proof §5).

---

## 5. Fusion / adversarial notes (read: all eleven seat memos)

- **ADVERSARIAL CORRECTION — field-probability FP-2 has a factor-n slip.** In §FP-2 (lines 80–81), g_n(β)=log m_n(e^{−β}); g_n′(β)=−E_q[a]; differentiating with (log m_n)″=−Φ_n/s² gives **g_n″(β)=E_q[a]−Φ_n**. Hence g_n″≤0 ⟺ **Φ_n≥E_q[a]**, not Φ_n≥E_q[a]/n. The numbers printed (Λ=E/n vs Φ) all pass, but the stated "equivalently" is weaker by n for n≥2. Corrected check at all 10 Phase-5 rows (n=1 .56: .27134≥.23379; n=2 .60: 1.31266≥.29981; n=5 sparse: 3.62268≥.97540) and at the new n=3 branch (.433376≤3.179800). The corrected inequality is a genuine LC strengthening and is in CJ-1. (I confirm their numeric list; the slip is only the threshold.)
- **FUSION — field-probability FP-1 × lc-proof.** After T-02, do not retreat to a pointwise inequality; the averaged target is C₁=Θ_n+E_q[(h(X)−h(Y))²] (Dirichlet form). Its ratio to Θ is 1.24–2.48 (1.52–2.48 non-product); the CSB kill leaves it untouched. Also accept field-analysis's C₁ witness: C₁≥0 needs the KKT complementarity (no distributional proof).
- **AG-1 / FTC-1 recalibration.** Both call the n=2 level-3 type block "the first test". But by convexity the B_n-averaged level-3 SDP equals the full level-3 Lasserre value, recorded as Las₃(C₇²)∈[10,10.000025]=α₂ (τ(2)=3). The n=2 test is therefore already known; the live test is n=3. FTC-1's "story" proof route should not treat n=2 as new.
- **FUSION — field-combinatorics FC-1 × field-number-theory NT-1.** In the exact K-flat case α_ξ=0 for ξ∈K_n∖0 (0 is a norm), so FC-1's design point automatically passes NT-1; complementary (support vs values). Also FC-2 and FC-3's negative results are accepted: type-averaged 4-point and type-union Turán do not cut. The only FC-1 live object is the asymptotic D_n.
- **ADVERSARIAL — field-information FI-4 after T-03.** Passing n=3 does not make it a decision mechanism: if true it gives only Θ≤θ; the iid θ-design uniform^k∈P_k saturates all block faces and the inequality at equality. No strictness. It must be combined with a nonlocal condition; do not promote.
- **field-analysis FS-1 (cohomomorphism).** Its own caveat is essential: Wigderson–Zuiddam §9 is stated for asymptotic rank (max) and graph capacity is the min side. CJ-4 is written as conditional on a min-side statement; if that cannot be formulated, the card collapses to Face I. FS-2 and the C₁ witness are accepted as kills; FS-3 stays outside cards as the equality-branch construction residual.
- **field-TCS FTC-1/FTC-2.** FTC-1 (symmetric SOS story for Conj L∞) is a proof-complexity programme, no bound by itself; FTC-2 is CJ-5. FTC-3 is a closed no-go and agrees with field-information's comm-complexity reading (rectangle parameters ≥3.5).
- **field-topology.** TC-1 (Krull dim = linear-code dim) and TC-4 (virtual Lefschetz character) close the equivariant-cohomology lane: accepted as no-gos. TC-3's η(Ind C₇²)=6 is a lower-bound invariant, so it can only support Θ=θ; no amplification known — not a card.
- **cartographer / fresh-eyes.** H1 (Conj L∞) is real but I am betting the *other* face; H5 (symmetry lossless false for nonconvex) is why I do not use symmetric ansätze for LC; H6 (NonPerron only excludes one finite automaton) is the reason FS-3/FC-4 remain alive at .06.
- **field-number-theory.** NT-1 pending; NT-2's exponent no-go accepted; NT-3 only the limit object matters. Not cards.

---

## 6. Registers / reproduction

- `checks/conjecturer_check.py` (local, numpy only) → `checks/conjecturer_check_out.json`: recomputes from `checks/rt2_code33_0.600.npy` (n=3, 66-support) and the two saved n=5 plateau vectors:
  - n=3 33-code, s=.60: E=.4333762977, Vh=.1497965808, Var=.6357718391, Θ=.0971976202, C₁=.2306856109, Φ=3.1797996531, Φ−E=2.7464233554, C₁/Θ=2.373;
  - n=5 dir1: E=1.020514869, Θ=.390761329, C₁=.620366542, Φ=2.715119855; n=5 sparse500: E=.975397007, Θ=.172590084, C₁=.428513746, Φ=3.622683196.
  These match the lc-proof/m1-lc Phase-5 table to the printed digits and check `Θ=2Vh−Var+E`, `C₁=Θ+2(Vh−Kuu)`.
- No new all-n bound is claimed; the corridor is untouched; no C₅/G₂₇/W32.3 gate is over-killed (no sound all-n upper bound is asserted in CJ-1–CJ-5 except as a conditional).
- Archive search was not re-run on this macOS checkout: `scripts/archive_search.py` hard-codes `/home/callard/shannon` and its lock path fails here. Prior-art anchors are quoted from the seat memos' own archive logs and from the record lines cited above.
