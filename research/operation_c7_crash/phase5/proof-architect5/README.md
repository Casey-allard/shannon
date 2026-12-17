# OPERATION C₇ CRASH — Phase 5 · seat `proof-architect5` (task-71): the exact LC/P1 leaf, quantifier normal form, finite-check audit

**Seat:** proof-architect5 · 2026-12-16 · anchor origin/main `4ab9c35` · wick, CPU only, no commits.  
**Read:** PHASE5_BRIEF; PHASE4_SYNTHESIS; phase4/{m1-lc,phase3-redteam}; phase3/{m1-lc,m1-sp5}; phase2/{entropy-mechanism,proof-architect3}; phase1/itgap-proof; phase5/{m1-lc(corrected),theta-rank}; red-team5 message.  
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.  
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. Scripts `/tmp/proofarch5/*.py` on wick (ephemeral); only this README written.

## 0. One screen

1. **The exact missing leaf is one inequality.** With §1 notation:
   **(LC–Φ)** ∀n≥1, a.e. s∈[u1,3/5], every minimiser p of m_n(s): `Φ_n(s;p) := 2⟨u_p,(K_p|_T)^{-1}u_p⟩_p − (Var_q(a)−E_q(a)) ≥ 0`.
   It is *equivalent* to LC (s↦log m_n(s) concave on [u1,3/5]); all other named targets are sufficient forms: `Θ≥0 ⇒ CS ⇒ Φ≥0` [Proved implications, §2].
2. **One quantified obligation:** `(O) ∃s0∈(u1,3/5), c>0: [∀n ∀s∈[u1,s0] (LC–Φ)] ∧ [∀n Δ_n(s0)≥c]` ⇒ `Θ ≤ θ exp(−c(1−u1/s0))` (R30-1 + (P3), both [Proved]).
   A single-inequality form with no case-split is `(O′) ∃s0∈(u1,1), c>0 ∀n∀s∈[u1,s0]: Λ_n(s)≥c` ⇒ Θ≤θe^{−c ln(s0/u1)} (R30-1 alone); LC+SP ⇒ (O′) with c→c·u1/s0.
3. **Finite check: conditional yes, exactly at P1.** `(G2)+(P1) ⇒ LC ∀n` [Proved, §3]: LC₁ is a 1-line theorem for every graph, LC₂ is exact Sturm on the two rational phases (conditional on G2), P1 makes log m_n a block sum. Under P1, SP reduces to n=1,2. The non-finite residue is exactly P1; no induction proof found. The natural candidate `(log m_{n+2})″ ≤ (log m_n)″+(log m_2)″` fails at an n=5 near-KKT point. G2 (n=2 global optimality) is the one open finite gate; only s=u1 is proved.
4. **Late correction adopted (red-team5; independently reproduced here).** The record's `P1 fails at s=.62` was an artefact of a stale n=1 minimiser (support {1,2,3,4,6}). Brute force over all 127 supports gives m₁(.62)=.309160305 on {0,1,3,5}, Δ₁=.184132; then m₃=m₁m₂ to 7e−18, so **P1-value holds at .62** (and through ≥.65). LC persists: Φ₂=.7194, Φ₃=.8098. Conditional bound improves: s0=.62, c=Δ₂(.62)=.157282 ⇒ **3.30570** (P3) / 3.30482 (interval). The '.62 boundary' evidence is withdrawn.
5. **Audit:** 12 items in §4. Main: LC₂ conditional on G2; P1-value ≠ P1-uniqueness (non-product minimiser exists at .62); LC alone does not give Θ<θ (needs SP); Φ/Θ/CS are minimiser-only; Phase-5 ANOVA/(I),(II) retracted (m1-lc corrected); tangent inverse needs 1ᵀv=0 not pᵀv=0; `.9898` at .58 is .976695 (red-team4 already corrected it, seat README not updated).
6. No corridor move. No new proof; no counterexample.

## 1. Dictionary and quantifier normal form

`C7`: Cayley graph on Z₇, x~y ⇔ y−x∈{±1}; A adjacency; W_s=I+sA; W_s^{⊗n}; m_n(s)=min_{p∈Δ(Z₇ⁿ)} pᵀW_s^{⊗n}p. `u1=1/(2cos(π/7))` is the smallest s with W_s⪰0 (λ_min(W_s)=1−2s cos(π/7)); `θ=7cos(π/7)/(1+cos(π/7))`; m_n(u1)=θ^{−n}, m_n(1)=1/α(C₇ⁿ).

For a minimiser p: S=supp p; a(x,y)=#{i:x_i~y_i}; q(x,y)=p_xp_yW_xy/m; E=E_q[a]; Var=Var_q(a); h(x)=E_q[a|X=x]; u=h−E; K_xy=p_yW_xy/m (reversible Markov kernel, K1=1); T={v∈R^S: 1ᵀv=0}; ⟨f,g⟩_p=Σ p_x f_xg_x. Then `⟨u,K^{-1}u⟩_p = m_n(s)·uᵀ(W_S|_T)^{-1}u` (a `pᵀv=0` solve is wrong: gives .295 instead of Φ₂(.60)=1.31266).
`Φ_n(s;p):=2⟨u,(K|_T)^{-1}u⟩_p−(Var−E)`, `Θ_n(s;p):=2⟨u,u⟩_p−(Var−E)`, `Λ_n(s)=s m_n′/(n m_n)=E_q[a]/n` (a.e.), `Δ_n(s)=min_{p∈argmin m_n(s)}(H(p)+ln m_n(s))/n`, `F_s(x)=h₂(x)+x ln(2s)`.

```
LC_n  : ∀s∈[u1,s0] a.e.  (log m_n)″(s) ≤ 0          LC : ∀n≥1 LC_n
Φleaf : ∀n ∀s ∀p∈Argmin m_n(s): Φ_n(s;p) ≥ 0        (⇔ LC, a.e.; K_p|_T≻0)
Θ     : ∀n ∀s ∀p∈Argmin: Θ_n(s;p) ≥ 0              (⇒ Φ; KKT-only)
CS    : ∀n ∀s ∀p∈Argmin: 2Var_p(h)² ≥ (Var−E)⟨u,Ku⟩ (⇒ Φ; KKT-only)
SP    : ∃s0∈(u1,3/5) ∃c>0 ∀n: Δ_n(s0) ≥ c
ITGAP : ∃s0>u1 ∃c>0 ∀n ∀s∈[u1,s0]: Δ_n(s) ≥ c       (⇒ Θ<θ via (P1))
P1    : ∀n ∀s∈[u1,3/5]: m_n(s)=m_1(s)^{n mod 2} m_2(s)^{⌊n/2⌋}   (P1-value)
G2    : ∀s∈[u1,3/5]: the two-phase rational branch is a global minimiser of m_2(s)
R30-1 : (1/n)ln α(C₇ⁿ) = lnθ − ∫_{u1}^{1} Λ_n(s) ds/s   [Proved]
(P3)  : LC on [u1,s0] + Δ_n(s0)≥c ∀n ⇒ Θ ≤ θ exp(−F_{s0}^{−1}(c)(1−u1/s0))  [Proved]
```

Note (P3) needs both conjuncts: LC alone does not imply Θ<θ (it constrains only curvature, not the slope scale); SP alone needs the interval/ITGAP version.


## 2. The leaf and its sufficient forms

**Missing Lemma (LC–Φ) — exact statement.** ∀n≥1, for a.e. s∈[u1,3/5] (one-sided derivatives at the finitely many breakpoints), for every minimiser p of m_n(s) with K_p|_T≻0: `Φ_n(s;p) := 2⟨u_p,(K_p|_T)^{-1}u_p⟩_p − [Var_{q_{p,s}}(a)−E_{q_{p,s}}(a)] ≥ 0`. Equivalent to `LC`: s↦log m_n(s) concave. Equivalently (all s): `Ψ_n:=−Φ_n = s²(log m_n)″ ≤ 0`. It is *not* a statement about arbitrary p.
**First falsifier.** one (n,s,p) with p a *global* minimiser and Φ<0. Cheapest: n=5/6/7 KKT-point searches; none found (T-LC-5/7; the n=5 plateau points are not global). A negative Φ at a merely local/near-KKT point refutes only the local-branch inequality (§4 A9).
**Assumption a proof must use.** KKT/SONC: all sufficient inequalities fail for random p (§2 below), so no purely probabilistic/Cauchy–Schwarz proof exists. The two quantitative sufficient targets are Θ≥0 (n=2 margin 11–17×) and CS (n=2 margin 22–38×); both are [Numerical] only. A proof of any of these (or of (O)) is the live target.

**Envelope identity** [Proved+verified, Phase 3]. With W=W_s^{⊗n}, p a minimiser, for a.e. s:
 ` (log m_n)″(s) = −Φ_n(s;p)/s² = [(Var−E) − 2⟨u,(K|_T)^{-1}u⟩_p]/s².`
 ` m′=mE/s`, `E_q[a|X]=h`, `g=W′p−m′1=(m/s)u`, `p′=−(W_S|_T)^{-1}g` on T; envelope m″=mE_q[a(a−1)]/s²−2gᵀM_Tg (factor 2 included). Also `Θ⇒CS⇒Φ` [Proved]: CS by Cauchy–Schwarz `⟨u,u⟩²≤⟨u,Ku⟩⟨u,K^{-1}u⟩`, Θ⇒CS since `⟨u,Ku⟩≤⟨u,u⟩` (K|_T⪯I).
**All three are minimiser-only** (KKT/SONC essential): CS fails for 95/76/62 per 1000 sparse random p at u1/.58/.60 (phase5/m1-lc). So 'sufficient' always means 'at every minimiser'. The corrected phase-5 covariance identity is `Var=2Var_p(h)−2⟨u,Ku⟩+Var_q(r)`; its surviving sufficient form is `δ:=Var_q(r)−E ≤ 2Var_p(h) ⇒ CS` (δ≤0 fails at n=5 sparse500). The earlier ANOVA/(I),(II) claim is [Refuted].

**n=2 table, recomputed with T={1ᵀv=0} (matches the Phase-3 Φ values: 2.45536 at u1, 1.31266 at .60).**

| s | E | VE | Var_p(h) | ⟨u,Ku⟩ | ⟨u,K^{-1}u⟩ | Φ₂ | Θ₂ | CS | ρ=Kuu/Var |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .554958 | .38807 | +.01622 | .09585 | .03338 | 1.23579 | 2.45536 | .17548 | 33.93 | .3482 |
| .56 | .36678 | +.01309 | .09215 | .03406 | 1.52741 | 3.04173 | .17122 | 38.10 | .3695 |
| .58 | .32937 | +.01306 | .09103 | .04067 | .54336 | 1.07366 | .16899 | 31.19 | .4468 |
| .60 | .29981 | +.01634 | .09367 | .04886 | .66450 | 1.31266 | .17100 | 21.98 | .5216 |

Block additivity check at .60 [Numerical]: Φ₃=1.61770=Φ₁+Φ₂ (.305038+1.312665), Θ₃=.33696=.165951+.171005; Φ₄=2.62533=2Φ₂, Θ₄=.34201=2Θ₂; |S₂|=20, |S₃|=100, |S₄|=400. So under P1 all n are block sums (as claimed).

## 3. Can LC be reduced to a finite computational check?

### 3.1 Conditional finite-reduction theorem [Proved]
**Theorem F.** Assume `G2` and `P1`. Then (a) LC holds on [u1,3/5] for every n; (b) Δ and Φ,Θ are block sums: Δ_{2k}=Δ₂, Δ_{2k+1}=((2k)Δ₂+Δ₁)/(2k+1), Φ_n=Σblocks, Θ_n=Σblocks.
*Proof.* (a) P1 ⇒ log m_n = (n mod 2)log m₁ + ⌊n/2⌋log m₂. LC₁ holds for **every graph** (m₁(s)=min_p[‖p‖²+s pᵀAp] is an infimum of affine functions with q_p(s)≥‖p‖²>0 ⇒ concave and positive ⇒ log-concave). LC₂ is exact Sturm on the two rational phases S21/S20 (s*=.5635461759667169), *conditional on G2*. (b) product laws make H, E, Var, Var(h), ⟨u,K^{-1}u⟩ additive. ∎
*Status of hypotheses.* G2 is [Numerical]; proved only at s=u1 (W_{u1}⪰0+FOC). For s>u1 the best finite certificate K2 (degree-8 SOS) stops at dual gap 1.35e−4 (.60), 1.07e−4 (.58), 3.6e−5 (.56). P1 is [Numerical]: KKT at n≤6, FISTA n=7, and now value equality at .62 (see §3.4). **So the finite part is exactly G2; the induction part is exactly P1.**

### 3.2 What is not finite
* P1 is an equality for all n. No finite list of instances implies it; no 'n=2 plus induction' step is known. A finite check cannot substitute for an amplifier. We tested the natural curvature-subadditivity candidate
  `(T) (log m_{n+2})″ ≤ (log m_n)″ + (log m_2)″`  (would give LC_{n+2} from LC_n,LC₂).
  At .60: c₁=(log m₁)″=−.8473, c₂=−3.6463. n=1→3: equality −4.4936. n=3→5: product −8.1399 equality; but the n=5 dir1 near-KKT plateau gives (log m₅)″=−7.5420 > −8.1399 ⇒ **(T) fails** [Numerical]; sparse500 −10.0630 does satisfy it. So (T) is not an all-KKT theorem; its global-minimiser status is untestable without P1.
* The 'sharp boundary' at .62 is gone (§3.4), so there is currently **no boundary witness** that the window [u1,.60] is essential; LC/P1 may extend to ~.65.
* LC itself is a global (all-n) analytic statement about m_n; n=2 'plus an induction' would need a new tensorization lemma of the same strength as P1. No candidate survived a first test.

### 3.3 What a finite certificate would have to look like (for other seats)
(i) close G2 exactly (rational/interval branch-and-bound, K3, or a copositive/SOS certificate close to 1.35e−4); (ii) prove P1 by (BP) 'every global minimiser at n≥3 is a product' or an equivalent tensorization inequality. (BP) needs an exact structural argument: second-order tests are *vacuous* for P1 (W on the product support is a tensor of PD blocks ⇒ the product is the unique strict local min on its face). An all-n SOS/Positivstellensatz certificate (n-uniform degree) is the θ-rank TR-A analogue. We state these as the three finite-check avenues; none is currently available.

### 3.4 The .62 correction (adopted; independently reproduced)
Brute force over all 127 supports at s=.62 gives the true n=1 minimiser: support {0,1,3,5}, m₁=.309160305, H=1.358027, Δ₁=.184132 (the stored grid point {1,2,3,4,6}, m₁=.309240164, H=1.503815, Δ₁=.330178, is a stale local minimiser). With the true m₁: m₁m₂=.029098808008=m₃ (7e−18), and Δ₃=.166232=(Δ₁+2Δ₂)/3 (not .2149). So **P1-value holds at .62**; the stored p₃ is a non-product minimiser of the same value (minimiser-uniqueness fails there — irrelevant to LC). Corrected values: Φ₁=.09047, Φ₂=.71938, Φ₃=.80985=Φ₁+Φ₂; Θ₁=.09047, Θ₂=.16901, Θ₃=.25948. LC is intact at .62: (log m₂)″=−1.8714, (log m₃)″=−2.1068. Conditional bounds: (s0=.60,c=.181535)→3.30725 / interval 3.30671; (s0=.62,c=.157282)→**3.30570** / interval 3.30482; c=.14164→3.31011. [all conditional on LC+SP].

## 4. Audit of current claims (what is [Proved], what is conditional, what needs fixing)

| # | claim / issue | status after audit |
|---|---|---|
| A1 | 'n=2 LC exact by Sturm' | [Proved *conditional on G2*]; only s=u1 has unconditional n=2 global optimality. Quote it conditional. |
| A2 | P1 wording 'minimiser p₁^{n mod 2}⊗p₂^{⌊n/2⌋}' | Use **P1-value** (value equality) for LC; P1-uniqueness ('every minimiser is a product') is false at .62 [Numerical]. P1-value ⇒ the product IS a minimiser. |
| A3 | 'All-n M1 (LC) is the bottleneck' | LC alone does **not** give Θ<θ. Need (LC)+(SP), or ITGAP. (P3) is [Proved]; SP is only n≤5 data. |
| A4 | 'Φ_n≥0 ⇔ (log m_n)″≥0' | a.e.-s statement, at minimisers with K|_T≻0; at branch/phase points take one-sided derivatives. Not an identity at arbitrary p. |
| A5 | 'Θ≥0 sufficient' etc. | minimiser-only (KKT/SONC). CS fails for 95/76/62 per 1000 sparse random p at u1/.58/.60. |
| A6 | phase-5 ANOVA/(I),(II) | **retracted** by m1-lc after red-team5: E[r|X]≠0; correct `Var=2Var(h)−2⟨u,Ku⟩+Var(r)`, δ=Var(r)−E; δ≤2Var(h)⇒CS survives; δ≤0 fails sparse500. |
| A7 | tangent inverse | use T={1ᵀv=0}. A pᵀv=0 solve gives Φ₂(.60)=.295 instead of 1.31266 (my own near-miss; flagging for reproducers). |
| A8 | '.9898 largest eig <1 at .58' (phase4/m1-lc L54) | wrong: .58=.976695, .60=.988560, u1=.989759. Corrected by phase4 red-team, still in the seat README. |
| A9 | T-LC-5 ('any n=5 KKT Φ<0 refutes LC') | the two n=5 plateau points are near-KKT (dual slack −7.1e−7/−2.4e−6), m₅ 4.7–5.0e−5 above product: a negative Φ there would refute only a local-branch inequality. Local evidence only. |
| A10 | Δ convention | Δ_n = min over argmin (worst minimiser); SP 'n≤5 computed' is data; c=.181535 at .60. Extend: .62 data above. |
| A11 | .62 'P1 fails' / Δ₃<product | **withdrawn** (§3.4); correct Δ₁=.184132, Δ₃=.166232; P1-value holds through ≥.65. |
| A12 | spectral gap 'contraction bound' claims | K spectrum: u1 has eig 1 mult 2 (comps 13+8), .58/.60 mult 3 (6+6+8). No usable gap bound (largest<1 is .9767/.9886). |

**Audit of quantifier order.** The remaining leaf has the form ∀n∀s∀p∈Argmin (one block), with the outer ∃s0,c in (O). No hidden swap of ∀n and ∃c is present in (P3): s0,c are fixed before n. For (P1) the amplification is ∀n (no ∃c). SP is ∃s0,c∀n — its n-uniformity is exactly what 'n≤5 data' does not give.

## 5. Repro (wick /tmp/proofarch5)
`a1.py` spectral n=2; `a5.py` Φ at .62 (after tangent fix); `a6.py` tangent identity check; `a10.py` brute-force n=1 over 127 supports (.56–.65); `a11.py` corrected .62 Φ/Θ and extended conditional bounds; `final_check.py` n=2 table + block additivity; `a7.py` K spectra. All with OMP_NUM_THREADS=1, CUDA_VISIBLE_DEVICES="".
