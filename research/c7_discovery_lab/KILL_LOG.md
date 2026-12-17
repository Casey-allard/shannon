# C7 DISCOVERY LAB — KILL LOG

**Date:** 2026-12-17 · **Corridor unchanged:** $3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954$.

This log records the Lab's sharp kills and first-check refutations. A kill is local to the stated hypothesis: none claims to close $\Theta(C_7)$.

## K-01 — MH-1 `EXCH-θ` exchangeable consistency is vacuous  [PROVED + NUMERICAL]

**Claim killed.** If no consistent family $q_k\in P_k$ (the θ-optimal k-block laws) exists, then $\Theta<\theta$ (phase5 mechanism-hunter `MH-1`).

**Reason.** $P_k=\operatorname{argmax}_{q}\Lambda_k(q)=\{x/\theta^k:x\in TH(C_7^{\boxtimes k}),\,\sum x=\theta^k\}$. For every vertex-transitive graph, uniform $\in S(G)$ (r6_branchA:151–155), so $(\theta^k/7^k)1\in TH(C_7^{\boxtimes k})$; equivalently the tensor powers of a θ-optimal diagonal are θ-optimal (r6_branchA:256). Hence $q_k=\text{uniform}^{\otimes k}$ is permutation-invariant, deletion-consistent, and in $P_k$ for every $k$. The consistency system is always feasible and no finite-k infeasibility can ever prove $\Theta<\theta$.

**Independent confirmations.** Lead (CLARABEL+SCS feasibility at k=1,2; `checks/mh1_triviality_check.py`), field-probability, field-algebraic-geometry, field-information. This also matches the earlier G27 ghost theorem (any purely block-Marton argument would prove $\Theta(G_{27})=9$).

**What survives.** Any genuine local-limit obstruction must add a condition violated by uniform$^{\otimes k}$; block-local E5 cannot do it. Recorded as KILL; remove MH-1/MH-2/CAR-4 from the tournament.

## K-02 — CSB conditional self-bounding inequality (field-probability FP-1)  [NUMERICAL REFUTATION]

**Claim killed.** For every KKT minimiser of $m_n(s)$ and every $x\in\operatorname{supp}p$: $\operatorname{Var}_q(a|X=x)\le h(x)+(h(x)-E)^2$. It implies $\Theta_n\ge0$ by averaging and passed 110 n=2 support points (0 violations).

**Refutation.** At the saved n=5 plateaus and the n=3 33-code branch the pointwise inequality fails by huge margins: min slack −1.370 (136/1438 viol.) dir1; −1.859 (293/1168) sparse500; −.457 (19/66) 33-code .60; −.454 (17/56) 33-code .62. Identities and Θ match the Phase-5 table. See TEST_LOG T-02, `checks/csb_test.py`, `checks/csb_test_out.json`.

**What survives.** The averaged identity $\Theta_n=E+\operatorname{Var}_p(h)-E_q[\operatorname{Var}_q(a|X)]\ge0$ is exact, not a proof. CSB was only a sufficient pointwise strengthening; its death leaves LC/Θ untouched. (A first lead script had an E[a²] bug; the corrected numbers equal the Phase-5 table to quoted digits.)

## K-03 — Conditional negative dependence / conditional real-rootedness as a proof engine for LC  [NUMERICAL REFUTATION]

Field-probability FP-3. $E_q\operatorname{Var}_q(a|X)\le E_q[a]$ (CNA) fails at n=5 sparse500 .60: 1.10739>.97540. Conditional pgfs have a non-real root at 12/20 n=2 .60 support points (conditional log-concavity fails 4/20). Therefore no ordinary negative-dependence/Lorentzian argument can prove $\Theta_n\ge0$; the surviving identity needs the positive $\operatorname{Var}_p(h)$ term.

## K-04 — Height/norm gap on the R0 defect has the wrong exponent  [PROVED NO-GO]

Field-number-theory NT-2. For $M<\theta^n$, the algebraic integer norm gives $|\theta^n-M|\ge\prod_{i=2,3}(|\sigma_i\theta|^n+\theta^n)^{-1}\sim38.457^{-n}$ (exponent 3.65 in base e) whereas $\Theta=\theta$ needs only $\theta^n-\alpha_n=o(\theta^n)$ (exponent 1.20n). The norm gap cannot contradict equality. (C5 at equality is consistent.)

## K-05 — Annealed / Prékopa–Leindler lift of LC  [FIRST-GATE REFUTATION]

Field-analysis FS-2. The candidate joint convexity (p,s)↦pᵀW_s^{⊗n}p fails already at n=1: the tangent Hessian is negative. LC cannot be proved by this annealing lift.

## K-06 — Arikan 1993 list-of-k bound does not apply to C7  [PROVED SCREEN]

Field-information FI-2. The C7 edge channel is 1-uniform ($C_1>0$): the theorem only gives k=1, i.e. the Shannon/fractional-clique-cover bound log(7/2)=3.5 > θ. Forcing k=2 would give the false number log2. No list-decoding escape.

## K-07 — Combinatorial first checks  [REFUTED]

- **FC-2:** four-point autocorrelation energy (allowed support size 7ⁿ−3ⁿ+1) and triangle-count inequalities are valid but leave the n=2,3 type-LP at the θ^n floor (11.006915699, 36.517283269).
- **FC-3:** all 127 type-union shell Turán inequalities at n=2 leave the LP at θ² except the tautological ω=α₂ one; next would have to be non-type flags.
- **FC-1 n=2 exact K-flat:** K-flat implies 7|M and M≤θ², so M=7; all 5040 permutation 7-sets checked, none is K-flat. (This does not yet kill the asymptotic question.)

## K-08 — Topological over-scope and virtual-character reading  [PROVED NO-GO / CORRECTION]

Field-topology. TC-1: Krull dim $H^*_{Z_7^n}(\operatorname{Ind}C_7^n;F_7)$ = max box-free subspace dimension = linear-code dimension (0,1,1,2,3 for n=1..5) — a lower-bound datum, the hoped-for new upper bound collapses to the linear-code lane. TC-4: the translation-equivariant Lefschetz character is virtual (m1=0; m2=−2,−5,−6); the record's positive 3/5/6 (dim 267) is a leftover of the retracted H₃=267 claim (true β6=125, β7=392). Spectral multiplicativity is dead.

## K-09 — Communication-complexity and rank/partition-rank lanes  [PROVED NO-GO]

Field-TCS FTC-3: rectangle/communication-complexity parameters are exhausted at fractional clique-cover 3.5>θ. Field-combinatorics confirms slice rank/partition rank collapse ≥3.5ⁿ; geometry-of-numbers, degree-2 SDP and flag-algebra lanes remain θ-tight per the existing ledger.

## K-10 — Other scout-level first checks (no promotion)

- NT-3's finite $D_{pc}(7,3)$ tooth is ≤1 and not an all-n amplifier; only the limit $L_{pc}$ is an object.
- TC-3 gives η(Ind C7)=1, η(Ind C7²)=6 (beats old 4.44 floor) but topology→α is only a lower-bound arrow (equality branch).
- AG-3's exchangeable θ-design must add a condition explicitly violated by uniform^k; its $c_k$ radius question is now the only meaningful version.
- FT-2 Chvátal–Gomory and FS-3 S-adic/JSR remain [Idea]-only; no first bound claimed.

## Reopened/not killed (for contrast)
LC/Θ_n≥0, FP-2 β-curvature, FI-4 fractional-cover block-Marton (first test PASSES, T-03), NT-1 Hasse-norm (first test pending), FS-1 cohomomorphism, FI-3 weighted-type gap, AG-2 Box-θ, FC-1 asymptotic K-flat, τ(3)/L2.


## K-11 — Weighted-theta Shearer (FSθ), the natural proof route for FI-4  [Numerical, SCS; dual-solver pending]

FI-4 prover tested `log θ(C7^n, ∏_j w_j^{α_j}) ≤ Σ_j α_j log θ(C7^{B_j}, w_j)`, the sufficient weight-only strengthening. Random Gaussian w: n=2 mixed cover 5/12 trials violate (ratios 1.014–4.798); n=3 pair cover both trials violate (2.168, 2.033). SCS optimal; calibration θ(C7)=3.31766685, θ(C7²)=11.00691650, θ(C7³)=36.5172832692. No CLARABEL re-solve before stop. FSθ is false; this kills the natural proof but not FI-4. The exact missing step becomes a code-aware Λ-Shearer defect inequality (seats/fi4-prover.md §5).

