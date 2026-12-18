# C7 DISCOVERY LAB — RED TEAM 1

**Seat:** red-team-1 · 2026-12-17 · anchor: current working tree
**Assignment:** independently re-verify TEST_LOG T-01 and T-02 (own code, no look at checks/csb_test.py before computing), then adversarially audit the strongest field-scout cards: NT-1, NT-2, FI-3, FS-1, AG-2.
**Verdict:** T-01 and T-02 are both confirmed. The five named cards survive their core implications, but I found arithmetic/quantifier slips in NT-1, NT-2, FI-3, AG-2 (and in AG-1, FI-4's next test). Details and scores below.

## 0. Reproducibility

My own code, independent of the lead's:
- checks/red_team_1_verify.py → checks/red_team_1_verify_out.json (T-02, all 4 rows)
- checks/red_team_1_t01.py → checks/red_team_1_t01_out.json (T-01 theta-body feasibility k=1,2)

I wrote both from the definitions only, computed first, and only then compared to TEST_LOG. I did read checks/mh1_triviality_check.py before designing my T-01 SDP (it is not the CSB script). I did not open checks/csb_test.py until after my T-02 numbers existed.

## 1. T-01 — CONFIRMED (proof + own numerics)

Thm A1.3(b) (research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_branchA.md:151–155) gives S(G)={x/θ(G):x∈TH(G), Σx=θ(G)} and "for vertex-transitive G, S(G) contains uniform". I re-derived that sentence: take x* maximizing Σx over TH(G); average over Aut(G). The average is a constant vector (vertex-transitive) and still in TH(G) (convexity), with sum θ. So x̄=(θ/N)1 and uniform=x̄/θ ∈ S(G). Thus for G=C7^⊠k (vertex-transitive) uniform lies in S(C7^⊠k); q_k = uniform on [7]^k is exchangeable and deletion-consistent (π_{k−1}q_k=q_{k−1}). The consistency system is feasible for every k; MH-1/CAR-4 can never fire. I did not need the product claim (r6:256): vertex-transitivity alone suffices at every k. Λ's normalisation is not used.

Own CLARABEL check (lifted theta-body feasibility: Y≽0, Y00=1, Y0,1:=diag(Y1:,1:), Y_uv=0 on edges; same feasibility SDP, my code):

| k | max Σx (should be θ^k) | θ^k | uniform x=θ^k/7^k feasible | negative control 1.01x |
|---|---:|---:|---|---|
| 1 | 3.317667207324 | 3.317667207394 | optimal, min eig −7.48e−10 | infeasible |
| 2 | 11.006915841577 | 11.006915699018 | optimal, min eig −7.19e−10 | infeasible_inaccurate |

Diag residual ≤1.1e−11 at k=2. A k=3 membership SDP was killed by memory (exit 137), not needed for the all-k proof. Verdict: T-01 [Proved], numerics corroborate.

Minor overgeneralisation spotted in the new audits (not in TEST_LOG): TOURNAMENT_DRAFT:45 / proof-architect say "uniform ∈ S(H) for every H". False: for H=P3 (θ=2, α=2) CLARABEL gives θ(P3)=2 and x=(2/3,2/3,2/3) infeasible in TH(P3) (SDP status infeasible); P3 is not vertex-transitive. The valid statement is the vertex-transitive one; T-01 is unaffected.

## 2. T-02 — CONFIRMED numerically, CSB [Refuted]

I rebuilt p on 7^n from the stored supports (sp5_locmin_dir1_S.npy, sp5_locmin_sparse500_S.npy) and weights, and the 343-vectors /tmp/p1proof_code33_0.600.npy and .620.npy. With W_s=I+sA(C7), m=pᵀW_s^⊗n p, q(x,y)=p_x p_y W_xy/m, a(x,y)=Σ_i A7[x_i,y_i], h(x)=Σ_y q(x,y)a(x,y)/p_x, and Var_q(a|X=x)=Σ_y q a²/p_x−h(x)²:

| point | supp | E | Vh | E Var(a|X) | Θ_n | CSB min slack | violations/supp |
|---|---:|---:|---:|---:|---:|---:|---:|
| n=5 dir1, s=.60 | 1438 | 1.020514869033 | .261082197955 | .890835738145 | .390761328843 | −1.370376794279 | 136 |
| n=5 sparse500, s=.60 | 1168 | .975397007234 | .304580407961 | 1.107387331121 | .172590084074 | −1.859468426658 | 293 |
| n=3 33-code, s=.60 | 66 | .433376297681 | .149796580816 | .485975258269 | .097197620228 | −.457359359465 | 19 |
| n=3 33-code, s=.62 | 56 | .364637491062 | .141933458832 | .433817120144 | .072753829749 | −.453838530029 | 17 |

All 24 quoted numbers equal TEST_LOG to the printed digits. Var−(EVar+Vh) ≤8.9e−16; E+Vh−EVar = E+2Vh−Var to ≤2e−16; m also matches (.002715897326 / .002719283185 / .028604639495 / .028978109480). Witnesses: dir1 index 13208 (h=.61757, conditional Var=2.15031, slack=−1.37038); sparse 14748; code33 .60/.62 index 251. CSB is false pointwise, not marginally. T-02 [Refuted] confirmed.

## 3. Adversarial audit of the named cards

### NT-1 ordering — PASS; but the Fourier-inversion sketch misses a factor M
- The live memo has α≤D_pc≤D_HN≤θⁿ at 13,44,50; there is no reversal. The inclusion D_pc≤D_HN is correct: every count profile is an HN profile (α_ξ=|z(ξ)|²=z·σ(z)=N_{L/K}(z), totally positive; α_{kξ}=σ_k(α_ξ)). K=Q(ζ7)⁺, L=K(√−7)=Q(ζ7), the extension is cyclic, so Hilbert symbols (α_ξ,−7)_v=+1 at all places is the right Hasse condition (including the 3 real places; totally positive covers those).
- ERROR (line 61): with a_d=(7ⁿM)^{-1}Σ_ξ α_ξ ζ^{-ξd}, Fourier inversion is α_ξ = M Σ_d a_d ζ^{ξd}, NOT Σ_d a_d ζ^{ξd}. Check n=1, C={0,2,4}, M=3: |Ŝ(1)|²=.30797853 but Σ_d a_d ζ^d=.10265951=α/3. This missing factor 11 at n=2,M=11 would corrupt any parametrisation of the 28-dim face; fix before the Hasse test.

### NT-2 exponent — PASS numerically; fix the domain quantifier
- Verified: min poly x³+7x²−49x+49; roots θ=3.3176672073940954, σ₂θ=1.2741266790854494, σ₃θ=−11.5917938864795; N(θ)=−49; θ|σ₃θ|=49/|σ₂θ|=38.45771445; ln=3.6495407 vs lnθ=1.1992619 (ratio 3.04). L₁=.0146068197, L₂=.00054461716, L₃=1.6257631e−5, L₄=4.444427e−7, L₅=1.1766203e−8 (all correct; θ⁴=121.152193, θ⁵=401.942659).
- QUANTIFIER SLIP (line 72): "for all integers M: if M<θⁿ then … ≥ 1/[...]" is false for negative M: the triangle inequality needs 1≤M<θⁿ (or |M|≤θⁿ). The one-sentence claim (line 68) says 1≤M<θⁿ and is correct. No effect on the no-go.
- "the exponents differ by a factor 3" is fine (3.6495/1.1993). Minor wording: "needed o(e^{1.20n})" means θⁿ−α_n=o(θⁿ).

### FI-3 weighted-type claim — missing LOG in both equalities
- As printed: Θ(C7[q]) = max_P[C(C7,P)+ΣP_i log q_i] and θ_w(q)=max_P[λ(C7,P)+ΣP_i log q_i]. Both must be logs: **log Θ(C7[q]) = …**, **log θ_w(q) = …**. At q=1 the RHS is max_P λ(C7,P)=log θ=1.1992619, not θ=3.3176672 (Marton's λ and the type capacity are log-scale; C(C5,U)=λ(C5,U)=log√5). The log-correct form is r3_literature_weighted_pentagon.md:35,39.
- The same slip is inherited from phase0/information-theory/README.md:68–69. The qualitative claim ∃P: C<λ (equivalently ∃q: Θ<θ_w) is unaffected. Minor: q∈R₊⁷ needs the weighted-theta extension (C7[q] is a graph only for integer q).

### FS-1 cohomomorphism — implication VALID; no arithmetic error found
- Re-checked the set argument. K={f(C7):f∈Δ(𝒢)} is a compact connected subset of R, hence an interval; θ∈K; min K=Θ by Strassen duality. (Vrana–Zuiddam Cor 7.6 states Δ(s)=[Θ(s),Θ̄(s)] for every nonempty graph.) If p≤q holds for all f∈Δ then K⊆S(p≤q); connectedness gives K⊆C_θ. If C_θ∩[0,θ)=∅ then Θ=θ; otherwise (ii) Θ≥min C_θ. (iii) equality-only is correct.
- Caveats: Wigderson–Zuiddam Cor 1.2 is stated for complex k-tensors k≥3; the graph version needs connectedness + duality, not W–Z Thm 9.3 (max/asymptotic-rank side; FS-1 itself flags this). "Cohomomorphism" is the W–Z preorder name, not a new theorem. The existence of (p,q) with the required component is entirely open. I found no numerical or quantifier slip.

### AG-2 — arithmetic data correct; two overstatements
- Checked: Φ_Box(C7)=3<θ, Φ_Box(C7²)≤11<θ²=11.006915699, Φ_Box(C7³)≤42>θ³=36.517283; θ is cubic; α(C7²)=10 and Φ(C7)²=9<10 shows Φ is not submultiplicative. Φ≥α.
- OVERCLAIM (line 88): "Θ_Box := liminf Φ_Box(C7^n)^{1/n} ∈ [Θ(C7), θ]". The lower end is proved (Φ≥α_n + Fekete); the upper end needs an all-n bound and is NOT established by the cited data. The known values give roots 3, 3.3166, 3.476 (>θ) at n=3. No general Φ_Box≤θ exists (Φ_Box(C5)=3>√5=θ(C5), Stage 27 table). State the ≤θ end as a target, not a fact.
- "invariant under blow-ups": literally false for vertex blow-up (α(C7[q])=qα → Φ≥qα). Only the Stage-27 fractional blow-up equivalence K̄_{7m/2m}^{⊠n}↔C7^{⊠n} is meant; reword.
- "Φ_Box is monotone for co-homomorphisms": direction matches the Stage-27 pull-back statement; the W–Z "cohomomorphism preorder" is the homomorphism order — terminology only.

### Additional arithmetic slips in the same scout cluster
- AG-1 (line 52/56/70): 172 is the number of **local** triple types (|Z7³/±|=172), not the number of B_n-orbits at n=2 = C(172+1,2)=**14878** (Step-23 representation_theorist: "triple types n=1,2: 172, 14878"). Pair types at n=2 are C(25+1,2)=325, not 25. So the advertised "cheap" n=2 3-point block has 14878 types (still sparse, but not 172).
- FI-4/T-03 next falsifier: n=4, all six pairs with α=1/2 is NOT a fractional cover (each coordinate lies in 3 pairs → Σα=3/2). Correct symmetric value α=1/(n−1)=1/3 (n=3's α=1/2 is fine). Same slip at TOURNAMENT_DRAFT:37 and proof-architect:159.
- field-probability.md:62 says "0 violations … worst slack (rhs−lhs)=−.0747,…" — negative rhs−lhs is a violation; sign convention slip. T-02 confirms CSB fails at n=5. (Also line 50 calls Θ_n "2Vh−(Var−E)" correctly; no problem.)

## 4. Scores after audit (6 axes N/Q/S/F/C/R from TOURNAMENT_DRAFT)

| card | total | change and reason |
|---|---:|---|
| FI-4 | 25 | unchanged in substance; fix the n=4 α to 1/3 |
| NT-1 | 24 → 22 | −S: Fourier-inversion parametrisation misses M (fixable) |
| FS-1 | 22 | unchanged; implication correct, existence only |
| AG-1 | 22 → 20 | −S: n=2 has 14878 triple types, not 172 (test cost understated) |
| AG-2 | 22 → 20 | −Q: Θ_Box≤θ asserted; blow-up wording |
| FI-3 | 18 → 16 | −S: missing log in both weighted-type equalities |
| NT-2 | unscored no-go | stands; add 1≤M<θⁿ |

I agree with the field consensus on the direction of all five target cards; these are correction notes, not refutations. No corridor move.

## 5. Memos read and explicit adversarial notes

Read: field-number-theory.md, field-information.md, field-analysis-dynamics.md, field-algebraic-geometry.md, field-probability.md (the five target memos, relevant sections fully); plus skimmed field-topology.md, field-tcs-optimization.md, field-combinatorics.md, conjecturer.md, proof-architect.md.
- Adversarial → field-number-theory NT-1/NT-2: the factor-M inversion slip and the M<θⁿ quantifier gap above.
- Adversarial → field-information FI-3: the log scale slip; FI-4: the n=4 cover weight.
- Adversarial → field-algebraic-geometry AG-2: Θ_Box∈[Θ,θ] is an overclaim; AG-1: n=2 type count is 14878.
- Adversarial → field-analysis-dynamics FS-1: no error; caveat: Cor 1.2 is k≥3 tensors and the graph statement comes from connectedness + duality.
- Adversarial → field-probability: CSB now refuted at n=5 (T-02); line 62's negative "worst slack" sign should be corrected. FP-2's factor-n error is already recorded.
- Adversarial → proof-architect/TOURNAMENT: "uniform∈S(H) for every H" false (P3 counterexample); n=4 α=1/2 cover invalid.
