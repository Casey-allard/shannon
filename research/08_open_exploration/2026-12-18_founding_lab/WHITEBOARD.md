# WHITEBOARD — The Shannon capacity of C_7

**Session:** 2026-12-17 · founding laboratory · timeline tree `tree-e66fae5b61591497`

**Entry benchmark:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C_7) ≤ ϑ(C_7) = 3.3176672073940954.

**No corridor movement.** The new mathematics of this session proves neither a better lower bound, nor a better upper bound, nor a valid all-n strict-gap mechanism.

**External record seen during the session (not a result of this lab).** A Zenodo note dated 2026-12-16 ("Row-dependent substitutions in a code for the seven-cycle") gives a 700-coordinate code of size M. Its own `verify.py`, `check.py`, and `bounds.py` were downloaded and replayed: all exited 0, and the exact interval is 3.258840854198368095938177042064889497 ≤ M^(1/700) ≤ 3.258840854198368095938177042064889498. If this external certificate is accepted, the lower endpoint becomes 3.258840854198368095938177042064 (a gain of 9.9452259761e-8 over the prompt benchmark); the upper bound is unchanged, and no proof mechanism moves. Replay record: `research/08_open_exploration/2026-12-18_founding_lab/checks/external_record/README.md`. It is recorded here only for honesty; the session's own claims are audited at the prompt benchmark.

Thirty directional questions were written before choosing candidates: `research/08_open_exploration/2026-12-18_founding_lab/QUESTIONS.md`. Five probes, one adversarial audit, and their scripts live under `research/08_open_exploration/2026-12-18_founding_lab/`.

---

## 1. ONE-SENTENCE QUESTION

**Does some fixed-depth split closure of the Lovász theta body have exponential rate strictly below ϑ(C_7) — i.e. is there k ≥ 1 and ε > 0 with t_k(C_7^⊠n) ≤ (ϑ(C_7)−ε)^n for all sufficiently large n?**

This is the only promoted all-n candidate left by the session. Every other direction examined was reduced to a known value, a false statement, or a tautology.

---

## 2. FACT SHEET

Labels: **PROVED** = written argument; **EXACT** = exact integer/rational identity or exhaustive finite statement; **NUMERICAL** = floating-point computation only. "Known" is used where the session only re-derived or rechecked prior work.

### 2.1 Operator-valued two-point Delsarte collapses to scalar θ  [PROVED; new this session]

Let G be a finite abelian group and let Δ_G ⊆ G\{0} be a forbidden difference set (for C_7^n it is {0,±1}^n\{0}). Let f be a scalar Delsarte dual kernel: f̂(χ) ≥ 0 for all characters χ, and f(x) ≤ −1 for every allowed nonzero difference x ∉ {0} ∪ Δ_G. For every independent A, the Fourier sandwich and the uniform sign bound give

    |A|(1 + f̂(0)/|G|) ≤ f(0) + 1    ⇒    |A| ≤ 1 + f(0).

Now let S be a unital operator system and F: G → S a self-adjoint kernel with F̂(χ) ≥ 0 in the operator order and F(x) ≤ −1 for all allowed nonzero differences. For every state φ on S, the scalar compression φ∘F is a feasible scalar Delsarte kernel. Therefore every independent A satisfies |A| ≤ 1 + φ(F(0)) for every state φ. In the matrix case S = M_d(C), inf_φ φ(F(0)) = λ_min(F(0)), so |A| ≤ 1 + λ_min(F(0)) ≤ 1 + tr F(0)/d.

Optimising over F cannot beat the scalar Delsarte optimum: every state compression is scalar feasible, so every value is at least the scalar optimum, while the scalar lift F = f·I_d attains equality. For C_7^n the scalar Delsarte optimum is ϑ(C_7)^n. The same proof works for any unital operator system and for completely positive constraints (Choi vector states give the same compressions). This is a state-reduction no-go, not a numerical observation.

**Matrix autocorrelation form.** If W: G → M_d(C) has W(0)=I_d, W=0 on Δ_G, W(x) ⪰ 0 (matrix PSD), and Ŵ(χ) ⪰ 0, then w(x)=tr W(x)/d is a feasible scalar primal distribution. Hence the matrix primal has the same optimum as the scalar one (ϑ on C_7^n for every n and every d). Adding or dropping sign constraints can only weaken it.

**Block-PSD escape = blow-up, exactly.** The variant that replaces scalar PSD by d×d block PSD with X_ij=0 on edges has value B_d(G)=ϑ(G[K̄_d])=d·ϑ(G). The lower bound is X_G⊗J_d/d; the dual upper bound follows from d M_G⊗I_d + J_N⊗(d I_d−J_d) ⪰ 0, using dI_d−J_d ⪰ 0. For d=2 the tested values were 2ϑ(C_5), 2ϑ(C_7), 2ϑ(C_7²) and 18=2·9; d=1,3 also matched d·ϑ(G). After normalization there is no gain. [PROVED; numerically matched on C_5, C_7, C_7², G_27 to 1.1e−7 by `checks/matrix/`.]

### 2.2 Entropy collapses and an exact difference-entropy falsifier  [PROVED / EXACT unless noted]

* **Körner graph entropy.** For every finite graph G, exp(max_P H(G,P)) = χ_f(G). For C_7 this is 7/3 < α(C_7)=3, so it is not even an n=1 upper bound. It also fails multiplicativity: χ_f(C_5²)=5 ≠ (5/2)²=25/4 [known minimax identity, explicitly rechecked in this session; values exact].
* **Complement entropy.** exp(max_P H(Ḡ,P)) = χ_f(Ḡ) = α*(G), the fractional clique cover number. This is a genuine spectral point, but on C_7 it equals 7/2 = 3.5 > ϑ(C_7), and on C_7^n it is (7/2)^n. It gives no strict gap.
* **Theta corner.** Marton/Vrana's theta-corner entropy is the entropy of TH(C_7̄), not TH(C_7); its uniform value is log ϑ(C_7). With the uncomplemented theta body one gets log(|V|/ϑ)=log(7/ϑ)=log 2.109916… instead. For C_5 the two coincide because C_5 is self-complementary. Conclusion unchanged: the theta corner reproduces ϑ exactly, no strict gain. [Correction adopted from the adversary audit; numerical SDP check: exp H_TH(C7)(U)=2.10991627, exp H_TH(C7bar)(U)=3.31766720.]
* **Rényi / Sibson edge channel.** For the symmetric edge channel of C_q at uniform input, the Sibson mutual information equals log(q/2) for every Rényi order α ∈ (0,∞); verified at α = 0.1,0.25,0.5,2,5,20 to 1e−11. Thus it is 2.5 on C_5 and 3.5 on C_7. The Stage-14 universal inequality gives the graph Rényi capacity ≥ α*(G)=q/2, not below ϑ. No order returns √5 on C_5.
* **SDPI direction.** For uniform stationary noise on Z_q, the exact 1-D strong-data-processing constant is η_q=cos²(π/q), and SDPI gives (1−η)D_X ≤ n log 2 for an independent set, i.e. only a lower bound on |I|: q=7 gives M^(1/n) ≥ 0.1762 < 1, q=5 gives 0.6725 < 1. Vacuous and in the wrong direction for an upper bound.
* **Cube-smear EPnI.** F_n(β)=max_p [H(p)−β H(X | X+U_n)] with U_n uniform on {0,1}^n satisfies F_n(1)=n log(q/2). For every fixed β ≥ 1 (more generally β_n=o((1−2δ/q)^{−n})) the per-letter rate collapses to log(q/2), i.e. 3.5 on C_7 and 2.5 on C_5; it cannot equal √5 on C_5. [Prior theorem CS38-D5-1, rechecked structurally; no new bound claimed.]
* **Difference entropy, n=2 falsifier.** Take the exact independent 10-code in C_7²: (0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5). For X,Y iid uniform on it, D=X−Y is supported on 33 of the 41 allowed differences. Its Shannon entropy is H(D)=3.2656922478 and its Rényi-2 entropy is 3.0922431739, whereas 2 log ϑ(C_7)=2.3985237752. Hence the natural difference-entropy route H(D) ≤ n log ϑ(C_7) is false already at n=2. The C_5² diagonal 5-code is a subgroup, H(D)=log 5, and its Ruzsa distance H(D)−H(X) is 0 (to 2e−16), so a positive Ruzsa-doubling step would over-kill C_5. [EXACT entropy evaluation; explicit code verified.]
* **Difference min-entropy.** For any graph G, sup over distributions supported on an independent set of exp H_∞(X−Y) equals α(G): uniform on a maximum independent set has max difference multiplicity exactly M, and every P has P(X=Y) ≥ 1/|supp P|. It equals α, not a multiplicative upper bound; α(C_5²)=5 > (α(C_5))²=4. Its Fekete rate is tautologically Θ.

### 2.3 Auxiliary-graph and complement-sacrifice facts  [PROVED / EXACT]

* **Correct division lemma.** Supermultiplicativity gives Θ(G⊠H) ≥ Θ(G)Θ(H). Hence for every capacity upper bound U ≥ Θ(C_7⊠H) and every lower bound L ≤ Θ(H), Θ(C_7) ≤ U/L. Equality of Θ under products is not assumed (it is false in general).
* **Lovász quotient is tight, never strict.** U=ϑ(C_7⊠H)=ϑ(C_7)ϑ(H) and L ≤ Θ(H) ≤ ϑ(H) imply U/L ≥ ϑ(C_7). Every recorded spectral point f has f(C_7) ≥ ϑ(C_7), so f(C_7⊠H)/L = f(C_7)f(H)/L ≥ ϑ(C_7) as well. A strict lift would require a genuinely new product-specific upper bound U < ϑ(C_7)L.
* **Finite α is not a capacity bound.** Exact branch-and-bound/slice-DP values include α(C_7⊠C_5)=7, α(C_7⊠C_7̄)=7, α(C_7⊠G_27)=19, α(C_7⊠K_m)=3, α(C_7⊠KG(5,2))=12, α(C_7⊠KG(6,2))=15, α(C_7⊠KG(7,2))=18. Dividing the first by √5 gives 3.1305, the second relevant quotient 19/6=3.1667, and 3/1=3, all below the certified lower bound, which proves they are not upper bounds on Θ. They are lower slabs. The G_27 slice DP has 2,764 independent-set states and 24,651 compatibility edges; exact optimum 19.
* **W32.3 window is nonempty, not contradictory.** Any sound submultiplicative Φ with Φ(C_5)=√5 and Φ(C_7)<ϑ(C_7) must obey Φ(C_7)Φ(C_7̄)≥7, hence Φ(C_7̄) ∈ (7/ϑ(C_7), √5] = (2.1099162642, 2.2360679775]. At Φ(C_7)=3.2588407547 the lower allowed complement value is 2.148003; the rational pair (33/10,70/33) has product 7 and lies in the window. W32.3 is a filter only. It does not construct Φ.
* **Complement equality is not strictness.** Θ(C_7⊠C_7̄)=7 exactly (α=7), and L ≤ Θ(C_7̄) ≤ ϑ(C_7̄) forces 7/L ≥ ϑ(C_7). So the complement cannot produce a strict quotient.

### 2.4 Theta SDP geometry, stability, and arithmetic  [exact until labelled NUMERICAL]

* **Exact small optima.** For C_7 at n=1 the primal optimum is unique (rank 3), with eigenvalues (0.4739524582, 0.2630237709, 0.2630237709); the dual optimum is unique. At n=2 the dual optimum is unique (its linear system has rank 197/197, condition number 9.95), while the full primal optimal face has dimension 132. Ranks 8, 9 and 25 all occur; C_5² has the compensating rank-1 exact optimum from its 5-code, and its nonzero Fourier support is exactly the kernel character set.
* **A rank-8 real theta-optimal matrix for C_7².** A saved real factor V (25×8) gives X=BVVᵀBᵀ with trace 1.0000000000000018, objective 11.006915699018126=ϑ(C_7)², minimum eigenvalue −6.5e−17, rank 8, maximum edge entry 4.1e−14. This is below the previously observed product-umbrella rank 9. It is NUMERICAL (a saved float factor), not an exact rational certificate. [Adversary rebuilt it independently.]
* **Complementary-slackness identity (R0).** With p_C(k)=|1̂_C(k)|²/(7^n|C|), Z_n={0}∪{k: some k_i∈{±3}}, and L(k)=∏λ_{k_i}, λ_{k}=1+cos(2πk/7)/cos(π/7), one has exactly

      1 − |C|/ϑ^n = Σ_{k∉Z_n} L(k) p_C(k).

  Let ε(C)=Σ_{k∉Z_n} p_C(k), λ_2=0.7530203963, L_max=λ_1 λ_0^{n−1}. Then λ_2^n ε(C) ≤ 1−|C|/ϑ^n ≤ L_max ε(C). On the 980 exact C_7² 10-codes the identity reproduces to 7.6e−16 and ε∈[0.06745563,0.08954212]. For n=2 the correct lower margin is 0.04070634 (the earlier script value 0.02405324 used λ_2 instead of λ_2²). For fixed Q the scalar relaxation has min ε=Q/L_max=0.02562456 at n=2, and it also admits constant ε=0.05 with Q=0.02835. Thus scalar Fourier mass alone permits a constant out-of-kernel fraction with exponentially tiny gap. [Identity is known prior work; this session fixed the quantifier/margin and sharpened the scalar relaxation.]
* **Two logical traps repaired.** Fekete gives Θ=ϑ only as η_n=log(ϑ/|C_n|^(1/n))→0, i.e. 1−|C_n|/ϑ^n=1−e^{−nη_n} can stay near 1 (e.g. M_n=ϑ^n e^{−√n} is supermultiplicative). It does NOT give relative gap 1−|C_n|/ϑ^n→0. Conversely a uniform constant fraction gap Q_n≥c is compatible with Θ=ϑ; one needs Q_n≥1−e^{−cn}. Thus the R0 identity is a reformulation, not an independent inequality.
* **Cubic irrationality has the wrong rate.** ϑ satisfies x³+7x²−49x+49=0 with conjugates 1.2741266791 and −11.5917938865. ϑ^n is irrational for every n and ≥1. The norm lower bound is |ϑ^n−M| ≥ 1/(4(ϑ·11.5917938865)^n), relative ≥1/(4(ϑ²·11.5917938865)^n)≈127.59^{−n}; it decays exponentially and cannot force the linear log-gap needed for Θ<ϑ. Integrality gives only M≤⌊ϑ^n⌋=ϑ^n−O(1), whose nth root still tends to ϑ. [prior K-04/W9; rechecked.]
* **What a stability proof would need.** By R0, a Boolean weighted-Fourier gap `Q_n(C)≥1−e^{−cn}` for all independent C is literally equivalent to the desired exponential upper bound. It is not an independent lemma. A missing prerequisite is an amplification statement from Θ=ϑ to relative gap→0; Fekete does not supply it.

### 2.5 Reproduction and audit

Independent reruns in `research/08_open_exploration/2026-12-18_founding_lab/checks/adversary/` reproduced the entropy audit, the matrix-Delsarte SDPs, the theta face computations and rank-8 witness, the stability checks, the exact gadget alphas, and the wildcard calibration; all exit 0 and match. The adversary audit (`seats/adversary.md`) accepted the negative claims after three corrections: the theta-corner complement convention, the λ_2² margin, and the split-closure tail quantifier. Those corrections are incorporated above. No promoted claim was found to duplicate a sealed archive result in the FTS check.

---

## 3. NEW DEFINITIONS (only the nonstandard or newly formalised objects)

**This session invented no new nonstandard mathematical object that survived.** The following two objects are recorded so the only candidate is unambiguous; neither is claimed as a new source of a bound.

### 3.1 State-testable two-point Delsarte class (formal container introduced here)

For a finite abelian group G and a unital operator system S, let D^op_2(G,S) be the set of self-adjoint F:G→S such that F̂(χ)≥0 in the operator order for all characters and F(x)≤−1 for every x∉{0}∪Δ_G. Its optimum is min_F min_{state φ} [1+φ(F(0))]. Section 2.1 proves this is exactly the scalar Delsarte value for C_7^n (namely ϑ(C_7)^n). The class is new notation; it does not add a new bound.

### 3.2 Theta split-closure hierarchy (standard split closure, specialised to C_7^n)

Let TH(G) be the Grötschel–Lovász–Schrijver theta body of G. For P⊆R^{V}, a split is an integer vector π and integer π_0 with the disjunction πᵀx≤π_0 or πᵀx≥π_0+1; define

    SC(P) = ∩_{π,π_0} conv( (P∩{πᵀx≤π_0}) ∪ (P∩{πᵀx≥π_0+1}) ),
    P_n^0 = TH(C_7^⊠n),   P_n^{k+1} = SC(P_n^k),   t_k(n) = max{1ᵀx : x∈P_n^k},   λ_k = limsup_n t_k(n)^{1/n}.

Every independent set is in every P_n^k, so α(C_7^⊠n) ≤ t_k(n) ≤ ϑ(C_7)^n. This is the standard split closure from integer programming; its application to C_7 powers is new to the archive (FTS found no prior C_7 split-closure work). The first open value is t_1(2).

---

## 4. CANDIDATE THEOREMS

### 4.1 C-1 — Split-closure strictness  [conditional theorem PROVED; hypothesis OPEN]

**Statement.** There exist k≥1, ε>0, and n_0 such that t_k(C_7^⊠n) ≤ (ϑ(C_7)−ε)^n for all n≥n_0. **Sign:** upper bound on a maximum. **Quantifiers:** ∃k fixed, ∃ε>0, ∃n_0, ∀n≥n_0. **Consequence.** Then Θ(C_7)=lim_n α_n^{1/n} ≤ limsup_n t_k(n)^{1/n} = λ_k < ϑ(C_7), proving the strict branch.

**Why it is the promoted candidate.** It is a convex outer hierarchy built from the strongest one-round theta body, with integer disjunctions added. No archive record names it; the closest existing object is the (different) Chvátal–Gomory closure candidate. It does not assume multiplicativity and does not swap n-limits: α_n≤t_k(n) is pointwise for every n.

**Smallest falsifier.** Compute t_1(C_7²) and compare with ϑ²=11.006915699018139 and α₂=10. If t_1(2)=ϑ², the first split level is blind (this kills only k=1 at n=2, not k≥2 or all n). If t_1(2)<ϑ², one has a concrete finite cut to inspect, but still no all-n implication. The adversary's numerical probes: a single-vertex split at n=1 reaches α (C_5→2, C_7→3); at n=2 the same one-variable split gives 11.0069157334592, which is within solver tolerance of ϑ² (no drop detected). General split directions and compositions are untested.

### 4.2 C-2 — Other open programmes (not facts, not advanced this session)

* **Weighted-type Marton gap.** Does there exist a probability P on V(C_7) with C(C_7,P) < ϑ(C_7,P)? The logarithmic theta refinement is concave and vertex-transitivity makes the uniform P a maximizer; a gap at a different maximiser or all maximisers would be needed. No new test was run here; it remains an archive-level idea.
* **A new tensor-closed convex-corner functor B.** It would give a spectral point by Vrana's bijection. It must satisfy exp H_{B(C_5)}(U)=√5 and exp H_{B(C_7)}(U)<ϑ(C_7) while remaining additive/multiplicative; by the W32.3 filter its value on C_7̄ must lie in (2.109916,√5]. No such functor is known.
* **Boolean weighted-Fourier gap (BL).** ∃c>0,n_0 such that Q_n(C)=(7^n|C|)^{-1}Σ_{k∉Z_n}L(k)|1̂_C(k)|² ≥1−e^{−cn}. By R0 this is equivalent to the desired exponential upper bound; it is a reformulation, not an independent relaxation.
* **New nonlinear SDPI on the full-support W_s0 kernel.** The record has an unexecuted idea but no written inequality. Any candidate must first pass C_5=√5, the W32.3 window and the calibration suite, and must not collapse to a lower bound on |I|.

---

## 5. WHAT WAS KILLED (exact obstruction)

1. **Operator-/matrix-valued two-point Delsarte as an improvement.** Killed by the state-reduction theorem: every state compression is scalar feasible, so the optimum equals the scalar Delsarte optimum (ϑ(C_7)^n). The block-PSD escape is exactly the independent blow-up and equals d·ϑ(G); after normalisation, no gain. Partial vanishing that destroys state feasibility has no inherited bound.
2. **Körner graph entropy as an upper bound.** exp max_P H(C_7,P)=7/3<α(C_7)=3; and χ_f(C_5²)=5≠25/4. It fails both the upper-bound direction and tensor multiplicativity. The complement entropy is valid but equals 7/2>ϑ.
3. **Rényi/Sibson and cube-smear entropy-power routes.** Uniform-input Rényi value is log(q/2) for every order; the universal Rényi capacity is ≥α*=q/2, i.e. 3.5; cube-smear fixed-β rate also collapses to q/2; SDPI gives only a vacuous lower bound |I|≥... and the direction is opposite.
4. **Difference-entropy upper bound.** The explicit C_7² 10-code has H(D)=3.26569225 and H_2(D)=3.09224317 > 2log ϑ=2.39852378. The natural inequality H(D)≤n log ϑ is FALSE at n=2. Ruzsa distance is 0 on the exact C_5² 5-code. Difference min-entropy is exactly α(G), not multiplicative.
5. **Auxiliary-graph / complement-sacrifice shortcut.** Finite α values cannot be divided to bound Θ (7/√5=3.1305, 19/6=3.1667, both below the certified lower bound). Lovász product and all known spectral points give U/L≥ϑ. The W32.3 window is feasible (e.g. 33/10,70/33), not contradictory. The exact product Θ(C_7⊠C_7̄)=7 cannot be turned into strictness because 7/L≥ϑ.
6. **Theta stability / rank / irrationality / Fekete shortcuts.** Constant-fraction gap does not imply Θ<ϑ; Fekete does not give relative gap→0; the R0 scalar relaxation allows constant out-of-kernel mass; rank is not rigid (rank 8 exists); cubic norm gives only a 127.59^{-n} relative bound; integrality gives only −O(1); all are insufficient. The needed Boolean weighted-Fourier gap is equivalent to the target.
7. **One-variable split at n=2 (probe only, not a kill of W-1).** It numerically returns ϑ² to 3.4e−8 and shows that the obvious first split family is blind; it leaves general splits and higher k open.

---

## 6. NEXT MOVES

1. **Compute t_1(C_7²) for the full split closure, not only a single-vertex split.** Enumerate integer split directions π with the D_7≀S_2 symmetry; separate one split at a time and intersect the convex outer approximations. Sound compare values: α₂=10, ϑ²=11.0069156990. Expected consequence: equality kills the first level only; a strict drop gives a finite cut and is still not an all-n bound.
2. **Search for a fixed-depth uniform split witness.** Either produce k, ε, n_0 with t_k(C_7^n)≤(ϑ−ε)^n for all n, or prove a structure theorem that every fixed-depth split closure has rate ϑ (an L_∞-type wall). The latter would be a genuine impossibility theorem for this standard integer-programming hierarchy.
3. **Test whether split cuts compose under strong powers.** Look for a product law SC(P⊠Q) vs SC(P)⊠SC(Q), or an explicit obstruction; without such a law no finite t_k computation reaches all n.
4. **Resolve the external lower record.** If accepted, update the working corridor to 3.258840854198368…<Θ(C_7)≤3.3176672073940954 and record its provenance; its final target is not Lean-rebuilt by its authors. This is bookkeeping, not a new mechanism.
5. **Any new convex-corner functor must pass the four filters before computation:** C_5 gives √5; C_7 is <ϑ; C_7̄ lies in (2.109916,√5]; and it is additive under disjoint union and multiplicative under strong product. Never accept a pointwise tuple of numbers as a construction of Φ.
6. **Do not reopen the five closed families** (operator Delsarte, ordinary entropy/SDPI/difference entropy, auxiliary gadgets, theta stability, common rank/irrationality arguments) without a new hypothesis that explicitly breaks the obstruction written above.

---

**What new mathematical object did we invent, and what would it prove?** We invented no new nonstandard object that survived. The new content is a proved state-reduction no-go for all operator-valued two-point Delsarte relaxations, an explicit rank-8 theta-optimal matrix for C_7² (NUMERICAL), several exact falsifiers of entropy and stability routes, and one conditional programme: the theta split-closure hierarchy would prove Θ(C_7)<ϑ(C_7) if some fixed depth has λ_k<ϑ(C_7). That existence is open. This session is therefore an audit plus one no-go theorem, not a discovery, and it leaves the corridor unchanged.
