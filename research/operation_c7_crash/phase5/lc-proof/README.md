# OPERATION C₇ CRASH — Phase 5 · seat `lc-proof` (task-67): all-n LC — spectral form, truncation hierarchy, missing lemma

**Seat:** lc-proof · 2026-12-17 · anchor origin/main `4ab9c35` · wick, CPU only, no commits.  
**Read:** PHASE5_BRIEF; PHASE4_SYNTHESIS; phase3/m1-lc; phase4/m1-lc; phase5/m1-lc; phase1/itgap-proof §2; red-team5 message (.62 correction).  
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.  
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. Only this README written; all scripts in `/tmp/lcproof/` on wick (ephemeral).

## 0. One screen

1. **[Proved] Exact spectral form of the LC gap.** With K's p-orthonormal eigenpairs (λ_j,ψ_j), c_j=⟨u,ψ_j⟩_p (ψ_0=1, c_0=0):
   `Φ_n = Θ_n + 2Σ_{j≥1} c_j²(1/λ_j−1)` and `2⟨u,K^{-1}u⟩ = 2Σ_{m≥0}⟨u,(I−K)^m u⟩_p`. Hence a
   **hierarchy of sufficient conditions** `C_m := Θ_n+2Σ_{k=1}^m⟨u,(I−K)^k u⟩_p`: `Φ_n ≥ C_m`, C_0=Θ_n, C_m↑Φ_n.
   `C_1 = Θ_n+E_q[(h(X)−h(Y))²] = 2Var_p(h)+E_q[a]−Var_q(r)` (r=a−h(X)−h(Y)+E) is exactly m1-lc's `δ≤2Vh`; it is strictly weaker than Θ≥0 and has a larger margin. [Numerical] C_1>0 at all 10 KKT points in §5 (binding n=5 sparse500: C_1=.4285 vs Θ=.1726).
2. **[Proved] Three equivalent forms of Θ_n:** Θ=2Vh−(Var−E) = 2⟨u,Ku⟩+E−Var_q(r) = 2Vh+Σ_i μ_i²−2Σ_{i<j}Cov_q(a_i,a_j).
3. **[Refuted] support-formula route at n=2.** For n=1 the branch value 1/(1ᵀW_S^{-1}1) is log-concave for every graph/support (spectral proof, §4.2). At n=2 the same formula is NOT log-concave: 32/66 random PD-throughout supports have (log f_S)″>0. So the KKT condition cannot be dropped from a support-level proof.
4. **General-graph LC:** exact support enumeration on random weighted graphs (n=2) finds no violation; one multistart 'violation' was a false positive. Still [Conjecture]; no general proof.
5. **Structure [Numerical]:** at n=2 the h-level partition is the orbit partition of a 4-element automorphism group (5 orbits of size 4 at .60; 4×4+1 at .56) and is exactly lumpable (spread 3.3e−16); K reduces to a 5-state (.60) / 6-state (.56) chain with spectrum equal to the invariant sector. Not a proof.
6. **Exact missing lemma** = L1 (Θ): `2Var_p(h)+E_q[a] ≥ Var_q(a)` at every KKT point; equivalently L2 `Var_q(r)≤E_q[a]+2⟨u,Ku⟩`, L3 `2Σ_{i<j}Cov_q(a_i,a_j)≤2Vh+Σμ_i²`; sufficient L1′ `Var_q(r)≤E_q[a]+2Vh` (C_1≥0). No proof, no counterexample, no corridor move.

## 1. Setup (from phase3/4 m1-lc; unchanged)

W=W_s^{⊗n}, W_s=I+sA(C₇), m_n(s)=min_{p∈Δ} pᵀWp; p a KKT/minimiser, S=supp p, m=pᵀWp, q(x,y)=p_xp_yW_xy/m,
a=d_H, E=E_q[a], Var=Var_q(a), h(x)=E_q[a|X=x]=Σ_i h_i(x), μ=E, u=h−μ, K_xy=p_yW_xy/m (reversible wrt p),
Vh=Var_p(h), Kuu=⟨u,Ku⟩_p, r:=a−h(X)−h(Y)+E.  Exact envelope identity (phase3):
`s²(log m_n)″ = Var−E−2⟨u,K^{-1}u⟩ = −Φ_n`,  `Φ_n=2⟨u,K^{-1}u⟩−(Var−E)`,  `Θ_n=2Vh−(Var−E)`.
K|_T∈(0,1] ⇒ ⟨u,K^{-1}u⟩≥Vh ⇒ Φ_n≥Θ_n; LC ⇔ Φ_n≥0; Θ_n≥0 is the sufficient target.

## 2. [Proved] Spectral form and the truncation hierarchy (new)

K is reversible (p_xK_xy=p_yK_yx), so it has a p-orthonormal eigenbasis: Kψ_j=λ_jψ_j, λ_j∈[0,1], ψ_0=1. Write u=h−μ=Σ_{j≥1}c_jψ_j, c_j=⟨u,ψ_j⟩_p=⟨a,ψ_j(X)⟩_q (c_0=0). Then ⟨u,K^{-1}u⟩=Σ_{j≥1}c_j²/λ_j and

    (S1)  Φ_n = Θ_n + 2Σ_{j≥1} c_j²(1/λ_j−1) ≥ Θ_n .

Since 1/λ=Σ_{m≥0}(1−λ)^m for λ∈(0,1] and Σ_j c_j²(1−λ_j)^m = ⟨u,(I−K)^m u⟩_p, we get

    (S2)  Φ_n = Θ_n + 2Σ_{m≥1}⟨u,(I−K)^m u⟩_p ≥ C_m := Θ_n+2Σ_{k=1}^m⟨u,(I−K)^k u⟩_p ,   C_m↑Φ_n .

C_0=Θ.  For m=1: `⟨u,(I−K)u⟩_p = ½E_q[(h(X)−h(Y))²]` (Dirichlet form of the reversible chain), so

    C_1 = Θ_n + E_q[(h(X)−h(Y))²] = Θ_n+2(Vh−Kuu) = 2Vh + E − Var_q(r)

i.e. `C_1 = Θ_n+2(Vh−Kuu) = 2Vh+E−Var_q(r)` (using Var=2Vh−2Kuu+Var(r), m1-lc's corrected covariance identity). C_1≥0 is *exactly* m1-lc's 'δ≤2Vh' condition (δ=Var(r)−E), now recognized as the m=1 member of an increasing sufficient hierarchy:

    Θ_n = C_0 ≤ C_1 ≤ C_2 ≤ ... ↑ Φ_n ,   C_m≥0 ⇒ LC.

Numerically C_m is already positive at m=1 with a much larger margin than Θ; e.g. n=2, s=.60: C_0=.1710, C_1=.2606, C_2=.3380, C_3=.4069, C_4=.4685, C_5=.5239, Φ=1.3127 (n=2,.56: .1712,.2874,.3896,.4810,.5634,.6382 vs Φ=3.0417).
Equivalently: LC follows if the interaction variance Var_q(r) is bounded by E+2Σ_{k≤m}⟨u,(I−K)^k u⟩ for some m (m=0: Θ; m=1: C_1).

**Reading of (S1).** λ_j are the eigenvalues of the response operator. Numerically c_j² sits only on the top of the spectrum: at s=.60 (support 20) the spectrum is
.0025, .0036², .0391, .0562², .1454², .3304², .8671², .9605², .978, .9886², 1³, and c_j²=0 (≤1e−28) on all except
λ=.0391 (.0151; 16% of Vh, 58% of the response), .1454² (.0336; 36%, 35%), .8671² (.0118; 13%, 2%), 1³ (.0331; 35%, 5%).
So the response ⟨u,K^{-1}u⟩=.6645 is dominated by ONE small eigenvalue (.0391); the smallest eigenvalues (≤.0036) carry none and the λ=1 component only 5%. A spectral-gap bound cannot be used: the largest eigenvalue <1 is .9886, and λ_min=.0025. What is missing is a structural reason for the *orthogonality* c_j=0 on the sub-.039 part (numerically exact; traceable to symmetry in part, §4.6).

## 3. [Proved] Equivalent forms of Θ_n (elementary algebra)

(a) Θ=2Vh−(Var−E).   (b) Θ=2⟨u,Ku⟩+E−Var_q(r)  (from Var=2Vh−2Kuu+Var(r), m1-lc).
(c) Θ=2Vh+Σ_i μ_i²−2Σ_{i<j}Cov_q(a_i,a_j), with a_i=1[x_i∼y_i], μ_i=E_q[a_i].  Proof: a_i∈{0,1}, a=Σa_i ⇒ Var(a)=Σ(μ_i−μ_i²)+2ΣCov, E=Σμ_i.

Form (c) is the cleanest 'all-n statistic' form: the obstruction is the total pairwise covariance of the coordinate conflict indicators; e.g. at n=5 sparse500: 2Vh=.6092, Σμ_i²=.1904, 2ΣCov=.6269 ⇒ Θ=.1726. (Negative-association/FKG signs are not available: p is not a product and both signs of individual Cov occur in random p tests.)

## 4. Proof strategies tried (verdicts)

### 4.1 Spectral decomposition (§2) — [Proved] identity, no sign proof
Gives (S1)–(S2) and the hierarchy; the remaining task is a lower bound on Σc_j²/λ_j. No spectral gap (largest eigenvalue <1 is .9886 at .60); a CS bound Σc_j²/λ_j ≥ Vh²/Kuu is m1-lc's CS criterion; the numerically exact orthogonality c_j=0 on the bottom of the spectrum has no proof.

### 4.2 Support-formula log-concavity — [Proved] n=1, [Refuted] n=2
[Proved] For any symmetric A and any S with W_S=I_S+sA_S≻0 on an interval: f_S(s)=1/(1ᵀW_S^{-1}1) is log-concave.
Proof: diagonalise A_S=Σμ_ku_ku_kᵀ; 1ᵀW_S^{-1}1=Σ_k c_k/(1+sμ_k), c_k=(1ᵀu_k)²≥0; each term is log-convex since (log(1/(1+sμ)))″=μ²/(1+sμ)²≥0; sums of log-convex functions are log-convex. Hence log f_S is concave.
This gives an alternative proof of LC for n=1 inside any phase (for every graph).
[Refuted] for n=2: W_S(s)=W_s^{⊗2}|_S is quadratic in s and the conclusion is false. Random-support test (supports drawn from 49 states, only those with W_S≻0 on [.35,.65]): 66 valid supports, 32 had (log f_S)″>0 (max +.99). So a fixed-support rational argument does not prove LC₂; the KKT condition (which selects S) must enter. (Repro: branch.py.)
Also [Numerical]: at n=2 the h-level partition is lumpable (4.6), so the branch formula is a 5-variable rational function, but its log-concavity still requires the KKT-selected support.

### 4.3 Variational / Cauchy–Schwarz test functions — no proof
Φ≥ max_{f∈L²(p)}[2⟨u,f⟩−⟨f,Kf⟩]−(Var−E). Needed response = (Var−E)/2: .00655 at n=2 .56, .00817 at .60.
Test functions (n=2 .56 / .60): f=u → .1503/.1385 (the good one); f=u² → .0592/.0492; u³ → .0811/.0522; h → .0157/.0486; coordinate indicators 1[x_i=t] → all ≤ −.028 (fail); sign(u) → −.135/−.213; e^u → −.906/−.936. Optimal f=K^{-1}u is a function of h alone (within-h-level variance ≤2e−25) and is monotone in h; no closed form found. So all 'natural' test functions except u fail; no proof.

### 4.4 General-graph LC (W2) — [Conjecture], no counterexample
Exact enumeration over all supports of W^{⊗2} (KKT check) for random nonnegative symmetric weighted graphs (2–3 vertices), 16 s-points: 0 violations; multistart on 4-vertex weighted: no true violation (a reported 'violation' was a multistart false positive: exact value is piecewise linear). Phase-3 data (all 4-vertex classes etc.) stand. No general-graph proof; if LC is a general graph theorem, a negative-dependence/Lorentzian proof is still missing.

### 4.5 Tensor power / induction — no recursion found
- m_2(s)<m_1(s)² (e.g. .60: .093257<.094206) ⇒ no single-letter lower bound; the bound m_{n+1}≥m_n m_1 is false (n=1).
- m_{n+m}≤m_nm_m (product trial) is the wrong direction for second derivatives: (log m_{n+m})″ ≤ (log m_n)″+(log m_m)″ does not follow from a pointwise inequality. P1 (product minimiser) + equality would give additivity, hence LC-all-n ⇐ LC_1,LC_2 (n=1 proved, n=2 Sturm on branches, conditional on global optimality), but P1 is a separate open obligation.
- No valid tensorization inequality (of Brascamp–Lieb / log-Sobolev type) for the *minimum* was found; the only entropy–energy statement is the Phase-1 tautology. No new induction.

### 4.6 Symmetry and lumpability [Numerical] — reduction, not a proof
At n=2 the automorphism group of (support,p) has order 4; its orbits are exactly the h-levels: 5×4 at .60, 4×4+1 (fixed 48=(6,6)) at .56. The h-level partition is exactly lumpable for K (block-sum spread 3.3e−16): the lumped chain is 5-state (.60) / 6-state (.56), spectrum of the invariant sector = {.0391,.1454,.8671,1,1} (.60) / {.0138,.118,.2089,.8521,1,1} (.56). The eigenspaces meeting u are this invariant sector (consistent with c_j=0 outside). This explains the spectrum/sparsity numerically but gives no all-n statement (the lumped chain changes with n).

### 4.7 Brascamp–Lieb / log-Sobolev — no route found
The natural entropy-gap quantity (Phase-1 Δ_n) is a different object; its only general inequality is the tautology H(p)≥−log⟨p,Wp⟩. A tensorizing entropy-power/BL inequality would have to beat the product value, impossible since m_2<m_1². Recorded as an unused door, with no candidate inequality.

## 5. The exact missing lemma (one quantified obligation)

**Lemma L (all-n response–variance; target).** For every n≥1, every s∈[u1,.60], and every KKT/local minimiser p of m_n(s):
   L1:  `2Var_p(h) ≥ Var_q(a) − E_q(a)`  (⇔ Θ_n≥0).
Equivalent forms: L2 `Var_q(r) ≤ E_q(a)+2⟨u,Ku⟩_p`;  L3 `2Σ_{i<j}Cov_q(a_i,a_j) ≤ 2Vh+Σ_i μ_i²`.
Sufficient (weaker, more slack, C_1): **L1′** `Var_q(r) ≤ E_q(a)+2Var_p(h)` ⇔ C_1≥0 ⇔ Θ_n+E_q[(h(X)−h(Y))²]≥0.
Even weaker: any C_m≥0, or the CS criterion 2Vh²≥(Var−E)Kuu (m1-lc).

**Status.** L1/L1′/C_m ≥0 at every KKT point in our data (10 points, §6; plus 20 n=3 u₁ KKT points via m1-lc's 2Var(h)−δ≥.6956). Holds at all 3 n=1 points trivially (VE<0). No proof, no counterexample. L1′ is the most attractive single target: it is a pure Dirichlet-form bound `Θ_n + Dirichlet(h) ≥ 0`, has ≥1.5× relative slack everywhere tested, and is strictly weaker than Θ.

## 6. Numerical evidence (all values reproduce phase3/4/5 tables to 1e−13; m=1e−3)

| point | s | E | Var−E | Vh | Kuu | Θ | C_1 | Φ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| n=1 | .56 | .23379 | −.05466 | .05355 | .03421 | .16176 | .20045 | .27134 |
| n=1 | .58 | .23217 | −.05390 | .05511 | .03424 | .16413 | .20586 | .28770 |
| n=1 | .60 | .22996 | −.05288 | .05653 | .03410 | .16595 | .21082 | .30504 |
| n=2 u₁ | .554958 | .38807 | .01622 | .09585 | .03338 | .17548 | .30042 | 2.45536 |
| n=2 | .56 | .36678 | .01309 | .09215 | .03406 | .17122 | .28742 | 3.04173 |
| n=2 | .58 | .32937 | .01306 | .09103 | .04067 | .16899 | .26970 | 1.07366 |
| n=2 | .60 | .29981 | .01634 | .09367 | .04886 | .17100 | .26063 | 1.31266 |
| n=5 dir1 plateau | .60 | 1.02051 | .13140 | .26108 | .14628 | .39076 | .62036 | 2.71512 |
| n=5 sparse500 plateau | .60 | .97540 | .43657 | .30458 | .17662 | .17259 | .42851 | 3.62268 |
| n=5 product p₁⊗p₂⊗p₂ | .60 | .82958 | −.02020 | .24387 | .17127 | .50794 | .65314 | 2.93036 |

Check identities at n=2 .60: 2Vh−Var+E=.18734−.31615+.29981=.17100; 2Kuu+E−Var(r)=.09772+.29981−.22652=.17100; 2Vh+Σμ²−2ΣCov=.18734+.04491−.06128=.17097. Φ via (S1): Θ+2Σc²(1/λ−1)=.17100+1.14166=1.31266.
n=5 rows are the two Phase-4 near-KKT plateau points (on-support ≤2e−15; dual slack −7e−7/−2.4e−6) and the n=5 product KKT point; their Φ,Θ match Phase 4 to 1e−13.

## 7. Honest negatives / next tests

- No proof of L1, L1′/C_1, LC, or general-graph LC. No corridor move.
- Next: (i) prove L1′ (Dirichlet form) or a C_m; (ii) use the lumped n=2 chain (5–6 states) to attempt an exact SOS/algebraic proof of C_1 at n=2 — the only finite case not already Sturm-covered; (iii) look for an operator inequality 2K^{-1}≽2I+L or a sum-of-squares certificate using the KKT slack η=Wp−m1≥0; (iv) prove n=2 all-graph LC (if true, it is a clean standalone theorem).
- [Red-team5 message adopted] the 'P1 fails at .62' boundary was a stale n=1 minimiser artefact; LC may extend beyond .60. All statements here are in the required window [u1,.60] and are unaffected. (Their corrected n=1 .62 branch: support {0,1,3,5}.)

## 8. Repro (wick, ephemeral `/tmp/lcproof/`)
`n2spec3.py` (spectral table, c_j²/λ_j), `Cm.py` (C_m hierarchy), `n1stats.py` (n=1), `n5cov.py` (n=5 covariance form), `branch.py` (support formula failure), `varitest2.py` (test functions), `lump3.py`/`orbits.py` (lumpability/symmetry), `genlc2.py`/`searchlc2.py`/`exactviol.py` (general-graph LC), `addstruct.py`/`respf.py` (additive/test-function structure), `phat.py` (Fourier), `adist.py` (a-distribution), `pointC1.py` (pointwise C_1 attempt: fails; r²≤a+… fails for pairs with a=0).