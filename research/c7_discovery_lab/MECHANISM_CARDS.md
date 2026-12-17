# C7 DISCOVERY LAB — MECHANISM CARDS (Sprint 3 survivors)

**Date:** 2026-12-17. **Corridor unchanged:** $3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954$.
**Scoring:** proof-architect Sprint 3 tournament (six axes N/Q/S/F/C/R, /30), with red-team-1 corrections noted. Full score table and audit details: `TOURNAMENT_DRAFT.md`, `seats/proof-architect.md`, `seats/red-team-1.md`.

Pre-audit top five: FI-4 25, NT-1 24, FS-1 22, FP-2 22, AG-1 22. After red-team-1 corrections: NT-1 22, AG-1 20. The same five lines were retained for Sprint 4 deep dives; no card is proved and no corridor claim is made.

---

## FI-4 — Fractional-cover block-Marton inequality  [Idea; first test PASSES]

- **One-sentence claim:** Block-Marton extends from partitions to fractional coordinate covers: $\log|C|\le\sum_j\alpha_j\Lambda_{B_j}(q_j)$ for every independent $C\subseteq Z_7^n$ and every $B_j\subseteq[n]$, $\alpha_j>0$, $\sum_{j:i\in B_j}\alpha_j=1$.
- **Field/analogy source:** information theory / Shearer entropy, fractional covers, weighted theta.
- **Exact quantifiers:** $\forall n\,\forall$ independent $C\subseteq Z_7^n\,\forall(B_j,\alpha_j)\,\forall w_j>0$; with $q_j$ the $B_j$-marginal of uniform $C$ and $\Lambda_B(q)=H(q)+\max_{x\in TH(C_7^B)}\sum_v q_v\log x_v$. A sufficient strengthening (not equivalent; RT2): $\theta(C_7^n,\prod_j w_j^{\alpha_j})\le\prod_j\theta(C_7^{B_j},w_j)^{\alpha_j}$ for all $w_j$. **This strengthening (FSθ) is numerically false** at n=2 (5/12 random-weight trials, ratios up to 4.80) and n=3 (2/2 trials) under SCS (T-07; CLARABEL pending); the weight-only proof route is dead. The exact missing lemma is the code-aware Λ-Shearer defect inequality (M) in `seats/fi4-prover.md`.
- **Old no-go escaped / hidden assumption broken:** block-Marton was only for disjoint partitions; this asks whether weighted theta satisfies a fractional/overlapping Hölder inequality. Partitions are proved (E5).
- **Closure shape:** S (all-n inequality). It is θ-strength only: the iid uniform θ-design saturates every block face, so by itself it cannot prove strictness.
- **Nearest prior:** r6_branchA Thm A1.3 (partition version); no archive hit for overlapping/fractional block-Marton.
- **Path to Θ(C7):** prove the inequality (missing code-aware Λ-Shearer defect) or a strengthened nonlocal/correlation version. It gives $\Theta\le\theta$, not strictness, at equality. Conjecturer/RT2 treat it as a test target only, not an engine.
- **First decisive test (corrected 2026-12-17 by RT2):** the lead's first run mistakenly used the 66-support KKT-p marginals (margin +.04477). The true uniform 33-code (33 words, 0 conflicts) gives H=3.2024451212, Λ₂=2.3560458252, 2.3509693795, 2.3557956152, 1/2ΣΛ₂=3.5314054100, margin +.0348978485 over log33=3.4965075615; it still PASSES (CLARABEL/SCS agree <3e−7). Two more 33-code orbits: +.04072, +.04842. n=4 108-code all six pairs with **α=1/3** passes, margin +.108763 (α=1/2 is not a cover). Also directly test the sufficient weighted form with random w_j. Λ₃ at the 33-code (343-state theta-body SDP) is not yet computed (OOM/time).
- **Calibration / kill:** no C5 claim; uses exact 0-conflict code. Kill on any code/cover with RHS < log|C|, or if the weighted Hölder lemma is false.
- **Tags:** [Idea] + [Numerical pass].

---

## NT-1 — Hasse-norm (local–global) relaxation $D_{HN}$  [Idea]

- **One-sentence claim:** every Delsarte Fourier value $\alpha_\xi=|\widehat S(\xi)|^2$ of a code is a norm from $Q(\zeta_7)/Q(\zeta_7)^+$, so imposing the local Hilbert-symbol norm condition gives a new relaxation $D_{HN}$ with $\alpha\le D_{pc}\le D_{HN}\le\theta^n$.
- **Field/analogy source:** number theory / local–global Hasse norm theorem; cyclotomic fields.
- **Exact quantifiers:** $K=Q(\zeta_7)^+$, $L=Q(\zeta_7)=K(\sqrt{-7})$; an HN profile of size $M$ has $\alpha_{\xi}=\alpha_{-\xi}$, Galois covariance, total positivity, $\alpha_\xi\in N_{L/K}(L^\times)$ (equivalently $(\alpha_\xi,-7)_v=+1$ at all places), and the Delsarte equations. $D_{HN}(7,n)=\max M$; the all-n target is $\exists\epsilon>0\,\forall n: D_{HN}(7,n)\le(\theta-\epsilon)^n$.
- **Old no-go escaped / hidden assumption broken:** only Galois trace/positivity and finite count-vector enumeration were used before; the norm-group condition is a new thin-set arithmetic restriction. The correct inclusion is **$D_{pc}\le D_{HN}$** (not the reverse).
- **Closure shape:** S (all-n supermultiplicative relaxation; Fekete limit $L_{HN}$).
- **Nearest prior:** phase0 number-theory-deep W5 line 25 (explicitly untested Hasse–Minkowski direction); no prior computation.
- **Path to Θ(C7):** prove $L_{HN}<\theta$; a finite n=2 test is $D_{HN}(7,2)\le10$ (exclude M=11).
- **First decisive test (pending):** parametrise the 28-dimensional n=2 Delsarte optimal face (get the inversion right: $\alpha_\xi=M\sum_d a_d\zeta^{\xi d}$ — red-team-1 caught the missing factor $M$), test local norm parity at inert primes then Hilbert symbols at all places. One admissible M=11 point refutes the card. C5 is automatically consistent (count profiles are norms), so C5 is not evidence for C7.
- **Tags:** [Idea].

---

## FS-1 — Non-monotone polynomial cohomomorphism + spectrum connectedness  [Idea/Conjecture]

- **One-sentence claim:** a sound polynomial inequality $p(f(C_7))\le q(f(C_7))$ for all spectral points, whose real solution component at θ avoids $[0,\theta)$, would prove $\Theta(C_7)=\theta$ via connectedness of the graph asymptotic spectrum, with no new point.
- **Field/analogy source:** real algebraic geometry of the asymptotic spectrum; Vrana connectedness; Wigderson–Zuiddam polynomial cohomomorphisms.
- **Exact quantifiers:** $\exists p,q\in\mathbb N[x]$ and a finite graph-preorder derivation proving $\forall f\in\Delta(\mathcal G):p(f(C_7))\le q(f(C_7))$, such that the connected component $C_\theta$ of $\{x\ge0:p(x)\le q(x)\}$ containing θ has $C_\theta\cap[0,\theta)=\emptyset$. Then $K=\{f(C_7)\}$ is an interval (Vrana), contains θ (Lovász point), has min Θ (Strassen–Zuiddam), so $\Theta=\theta$.
- **Old no-go escaped / hidden assumption broken:** all prior upper bounds used monotone scalar inequalities; connectedness lets a non-monotone relation cut. The existence of such $(p,q)$ is the entire open lemma.
- **Closure shape:** R (equality branch only; cannot prove strictness).
- **Nearest prior:** Wigderson–Zuiddam §9 and Stage-37 Process IV; no C7 instance. Red-team-1 verified the implication (the survey theorem is for asymptotic rank; graph version only needs connectedness and duality).
- **First decisive test:** recover the recorded 'Probe CS-4 Part C' cohomomorphism polynomials, verify all induced-subgraph cases, and check whether any degree≤6 sound relation isolates θ from the known corridor. The recovered quadratic relations have roots 3.0 and 2.56, so they do not isolate θ. A sound contradiction to this route would leave $[3.25884,\theta)$ in the component.
- **Calibration:** a valid polynomial proof must not prove $\Theta(C5)<\theta$; G27 must remain valid (7<9).
- **Tags:** [Idea]/[Conjecture].

---

## FP-2 — Quenched second concavity in β: $\Phi_n\ge E_q[a]$  [Numerical; Conjecture]

- **One-sentence claim:** for $g_n(\beta)=\log m_n(e^{-\beta})$, $g_n''(\beta)\le0$, equivalently $\Phi_n(s)\ge E_q[a]=n\Lambda_n(s)$, stronger than log-concavity of $m_n(s)$ (LC).
- **Field/analogy source:** large deviations / thermodynamic pressure / spectral response.
- **Exact quantifiers:** $\forall n\ge1\,\forall s\in[u_1,.60]\,\forall$ KKT minimiser $p$: $\Phi_n(s;p)=2\langle u,(K|_T)^{-1}u\rangle-(\operatorname{Var}_q(a)-E_q[a])\ge E_q[a]$. Equiv. $\Phi_n\ge n\Lambda_n$. (The earlier field memo wrote $\Phi_n\ge E_q[a]/n$; red-team/conjecturer corrected this factor-n error.)
- **Old no-go escaped / hidden assumption broken:** after the P1 refutation no product minimiser is available; after T-02 the pointwise CSB path is dead. This is an averaged KKT-specific curvature inequality that survives both.
- **Closure shape:** S. It implies LC; with SP and (P3) gives $\Theta<\theta$.
- **Nearest prior:** phase5 lc-proof spectral identity $\Phi_n=\Theta_n+2\sum c_j^2(1/\lambda_j-1)$; m1-lc $\delta\le2\operatorname{Var}(h)$; new object is the threshold $E_q[a]$ at fixed n.
- **First decisive test (passed on all tested points):** all 10 Phase-5 rows pass the corrected inequality; independently checked at the n=3 33-code branch .60: $\Phi=3.179799649$, $E=.433376298$; .62: $\Phi=1.709597949$, $E=.364637491$; $\Theta=.097197620$ at .60. No violation. (K has six λ=1 components; include all in the inverse.)
- **Kill:** any KKT point with $\Phi_n<E_q[a]$; a proof it is equivalent to LC/tautology; failure of the conjugate-response sign. Tags [Numerical]/[Conjecture].

**Best-bet variant (conjecturer CJ-1, not separately scored):** the first Dirichlet truncation
`C1 = 2Var_p(h)+E−Var_q(r) = Θ_n+Eq[(h(X)−h(Y))²] ≥0` (equivalently δ≤2Var(h)).
The ratio C1/Θ is 1.24–2.48 over all 10 Phase-5 rows (2.37 at the 33-code .60 point: C1=.230686, Θ=.097198). Next exact test: n=2 Sturm/SOS certificate for C1≥0 on the 5-state .60 / 6-state .56 lumped chains; any KKT C1<0 kills it. Full one-page: BEST_BET.md.

---

## AG-1 — Level-3 type-limit SDP  [Idea/Conjecture]

- **One-sentence claim:** $L_3:=\lim_n \operatorname{Las}_3(C_7^n)^{1/n}<\theta$, i.e. an n-uniform level-3 Lasserre type SDP over the wreath-product algebra beats the Delsarte LP floor. The exact n=3 translation-state count is $K=15,444$ (20 χ-orbits, 65 isotypic blocks, largest 15,444²); the $G_3=D_7\wr S_3$ orbit counts for independent sets are 1, 16, 406, 22,248 for sizes 1–4 (sizes 5–6 still to enumerate). The 25/172 counts are B1 local alphabets, not level-3 SDP variables.
- **Field:** representation theory / Schur–Weyl/partition algebra.
- **Exact quantifiers:** $\exists\epsilon>0\,\exists N\,\forall n\ge N: \operatorname{Las}_3(C_7^n)\le(\theta-\epsilon)^n$. The live n=3 calibration target is <θ³=36.517283.
- **Old no-go escaped:** 'fixed-level Lasserre closed' is only Conj L∞; level 2 is only bounded by L2≥3.27208497. Level 3 is the first genuinely 3-point PSD block.
- **Closure shape:** D/S. Nearest prior: Step-23 R2 (uncomputed), theta-rank, AG-1 memo.
- **First test (calibration now closed):** the $D_7\wr S_3$ Delsarte type LP at n=3 (20 difference types) has HiGHS optimum 36.51728326918372 = θ³ with dual certificate. The actual n=3 level-3 value is still open. The live cheap symmetry-consistent target is the 423-dimensional B3-trivial χ=0 block (or the χ=0 10-block 3042 max). n=2 level-3 is already known (Las₃(C7²)∈[10,10.000025]). Larger symmetry reductions: 2925 pair-type classes and 862,924 triple-type classes (moments |S|≤3 only).
- **Kill:** all-n degree-3 value =θ, or level-3 adds no cut; calibration must give C5=5.
- **Tags:** [Idea]/[Conjecture].

---

## Next tier (screened, not deep-dived)

- **FC-1 K-flat design** — θ-tightness forces low Fourier mass to vanish; exact K-flat ⇒ 7|M and |S|≥3ⁿ; n=2 5040 permutation check has no K-flat 7-set. Missing: exclude θ-rate asymptotically K-flat sets. [Idea]. Score 22.
- **AG-2 PSD sign-rank Box-θ** — Φ_Box=1+r_+(G), Φ_Box(C7²)≤11<θ²; needs secant/catalecticant rank bound; no all-n proof; fixed n=2 value 10 vs 11. [Idea]. Score 22→20 after RT1 (Θ_Box≤θ was an overclaim).
- **FTC-2 Chvátal–Gomory closure** — cg₁(C7)=3=α; cg₁(C7²) uncomputed; missing ⊠ composition law. [Idea]. Score 22.
- **AG-3 exchangeable non-uniform θ-design** — affine-hull radius c_k in P_k; no bound, equality-branch object; same as the only residual local-limit question after MH-1. [Idea]. Score 22.
- **FTC-1 symmetric SOS stories** — proof-complexity programme for Conj L∞; merge with AG-1; no finite test beyond calibration. Score 21.
- **FI-3 weighted-type Marton gap** — needs log-scale fix (red-team-1); weighted-type test for C7 never run. [Idea], score 18→16.
- **TC-2 Fadell–Husseini index** of Ind(C7^n) — new all-n invariant, no inequality known; **TC-3** homology connectivity η₂=6 equality branch; **FS-3/FC-4** S-adic/Bratteli constructions; **NT-3** L_pc; **CAR-2** symmetry-broken θ-ceiling; **CAR-1** Conj L∞; **CAR-3** SDPI never written.

---

### Red-team corrections applied to this file
- `uniform ∈ S(H) for every H` is false (P3 counterexample). Only vertex-transitive graphs (and therefore C7^k) have uniform ∈S. T-01 proof uses vertex-transitivity; no harm.
- FI-4 n=4 fractional cover weights are 1/3 (not 1/2).
- NT-1 Fourier inversion is $\alpha_\xi=M\sum_d a_d\zeta^{\xi d}$; live memo order $D_{pc}≤D_{HN}$ is correct.
- AG-1: the 25/172 counts are B1 local alphabets, not level-3 Lasserre variables; the n=3 calibration is θ³ (ag1-tester), and AG-2's $\Theta_{Box}≤θ$ is not proved.
- FI-3 needs logs in its capacity equalities; no qualitative change.

