# OPERATION C₇ CRASH — Phase 2 · seat `bias-mechanism` (task-47)

**Seat:** bias-mechanism · **Date:** 2026-12-16 · **Anchor:** origin/main 01cd173 · wick CPU only · no commits.
**Question:** the bias separator — can bias be a *mechanism* (not an equality statistic)?
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. Files in this dir: `bias_product_check.py`, `map_check.py`, `bias_galois_and_minbias.py`, `d3_face_verify.py`, `d3_33code_sa2.py`, `d3_33code_sa3.py`, `d3_33code_sa4.py`, `d3_33code_local_search.py`, `verify_sa_results.py`, `levelmass_lp.py`, `int_level_bias.py`, `d3_face_223_SCS.npy`, `d3_face_223_CLARABEL.npy`.

## 0. One screen

1. [Refuted, correction] "bias is multiplicative M(C×D)=M(C)M(D)" is FALSE for the all-character bias. [Proved] M_all(C×D)=max(M_all(C),M_all(D)); only the full-support (primitive) bias M_prim is multiplicative. Verified: M_all(C)=.71152116, M_all(C×C)=.71152116, M_prim(C×C)=.50626237=M_prim(C)². Powers of a biased code do NOT become unbiased; the Phase-1 objection "BDC only at rate→θ because products become unbiased" is void.
2. [Numerical] d=3 all-orbit bias-only cut is really blind: θ-face max bias at (2,2,3) is .74351 (SCS; value 36.51714) and .75344 (CLARABEL; value 36.517281, θ³=36.5172833, min eig −1.0e−6, trace .999996). Only orbit-conditioned BC cuts: BC((1,1,3),.7077)=36.2405<θ³.
3. [Numerical] SA 33-codes: global-bias range at least [.54596, .76573] (witness .70767); 7/7 valid 33-codes have top orbit type {±1,±1,±3}. No unbiased 33-code found; a valid 33-code at .54596<.7435 means a d=3 BDC threshold >.7435 is false at n=3 (ε≈.11), so the d=3 all-orbit BC is not a proof-of-concept.
4. [Proved no-go + Idea] A scalar multiplicative "biased spectral point" cannot move the rate: any |C|≤θⁿg(M_prim(C)) with inf g>0 is asymptotically vacuous (tensor powers dilute the constant). The correct multiplicative object is a bias-slice capacity Θ_δ (B2), not a scalar parameter.
5. [Numerical negative] "bias + integer level count" does not cut d=3 either: integer vector n=[15,8,1,0,0,1,8] (Σ=33) has bias .74336 ≈ face max .74351. And in the kerℓ-reduced SDP, coordinate-marginal flatness is automatic (kerℓ-averaging makes all 1-marginals uniform), so that coupling is vacuous too.
6. [Idea] The only all-n bias architecture is B1: (BDC_θ + exponential bias-price). It survives the multiplicativity correction, but has NO proof and the surviving relative deficits shrink (d2 .043 → d3 .0075 at the observed orbit).

## 1. Exact bias algebra and new small facts

Let ω=e^{2πi/7}, p_C=1_C/M, p̂_C(ℓ)=Σ_x p_C(x)ω^{ℓ·x}, M_all(C)=max_{ℓ≠0}|p̂_C(ℓ)|, M_prim(C)=max_{all ℓ_i≠0}|p̂_C(ℓ)|.

**(1.1) Product laws [Proved, 2 lines].** p̂_{C×D}(ℓ,ℓ′)=p̂_C(ℓ)p̂_D(ℓ′); since (ℓ,0) and (0,ℓ′) are admissible:
  M_all(C×D)=max(M_all(C),M_all(D),M_all(C)M_all(D))=max(M_all(C),M_all(D));   M_prim(C×D)=M_prim(C)M_prim(D).
[Numerical] optimum #0 of the 980 d=2 optima: M_all=M_prim=.711521164; C×C in Z₇⁴ has M_all=.711521164 (top (1,3,0,0)), M_prim=.506262367=.711521164². So "bias is multiplied" holds only for M_prim; the top character of most witnesses has zero coordinates (d4 (0,6,1,4), d5 (0,1,3,6,1), d6wa (2,2,2,2,2,0)), so M_prim is the weaker invariant.

**(1.2) Level concentration [Numerical, LP].** If the law q of Y=ℓ·X has |q̂(1)|=m then max_a q_a ≥ .22252 / .31665 / .40002 / .73440 at m=.5/.7115/.7741/.9 (HiGHS; optimum at m=.7115 is the 3-point law (.31665,.31665,0,0,0,0,.31665)). So bias m forces ≥.317 of C onto one hyperplane {ℓ·x=a}. For optimum #0, top ℓ=(1,3) has level counts (4,3,1,0,0,0,2) → .71152. A 9-code with M_all=.5264 exists (SA), so bias is not a function of size.

**(1.3) Galois [Numerical].** |Ŝ(ℓ)|²∈Z[ζ₇]⁺ has conjugates |Ŝ(2ℓ)|²,|Ŝ(4ℓ)|² and integer norm. For optimum #0, top ℓ=(1,3): |Ŝ|²=50.63, |Ŝ(2,6)|²=4.24, |Ŝ(4,5)|²=.135 (product ≈29.0); conjugate biases .2059,.0368. Large bias does not force large Galois companions (agrees with rigidity seat E7: norm bound exponentially weak).

**(1.4) Kerℓ-averaging kills the marginal-flatness coupling [Proved].** In the bias-conditioned θ-SDP at fixed ℓ, averaging X over translations by kerℓ preserves feasibility, objective and bias, and makes diag X constant on every ℓ-level. Then every coordinate marginal is uniform (each level meets every coordinate value equally often, ℓ≠0). Hence adding the Stage-26 stability constraint "1-marginals uniform" to the bias SDP is vacuous: it is automatic in the reduced problem.

## 2. What the θ-relaxation actually prices

**Price curve, n=2** (red-team3, quoted; consistent with bias-sdp): max bias over {⟨J,X⟩≥t, X feasible}: t=θ²: .50054; θ²−1e−5: .21082; θ²−1e−3: .23921; θ²−1e−2: .30174; 10.9: .46536; 10.8: .55304; 10.6849: .63001; 10.5354: .71152; t=10: .82692. Smooth trade-off, no cliff. BC(.7115)=10.53544 (max over orbits 10.68493 at (3,3), phase π/7) < θ²=11.00692 but >α₂=10 (gap .535): the bias SDP cannot prove α₂=10 and is not an equality-rigidity separator.

**n=3 face maxima** (my re-verification): at (2,2,3): SCS .7435102 (value 36.517136, min eig −1.56e−6, trace .9999978); CLARABEL .7534371 (value 36.5172813, min eig −1.0e−6, trace .999996); θ³=36.5172833. Preliminary: (2,3,3) .7353; (1,1,3) .5084; (1,2,3) .6438; (1,3,3) .6366. At δ=.7077 all-orbit BC=θ³ (blind exactly at (2,2,3),(2,3,3)); observed-orbit BC((1,1,3),.7077)=36.2405.
**Affine-hull LP** (rigidity-mechanism): β^aff₂(1,3)=.69202, (2,3)=.80194, (3,3)=.55496; β^aff₃=1.0 at (3,2,1), (1,1,3)=.69202. Ladder: affine hull > θ-face PSD > observed optima.
**33-code SA** (`d3_33code_sa2/3/4.py`; all sets size 33 and independent, verified): max M_all=.76573 (3 seeds), min .54596 (3 seeds); witness .70767. 7/7 top orbit type {±1,±1,±3} — d=3 chosen-orbit data consistent, unproved. Across n the top orbit type is not stable (d4 (1,1,3); d5 (1,1,1,3); d6 seed (3,0,…); d6wa (2,2,2,2,2,0); d7 (3,1,0⁵); rigidity seat).

## 3. Synthesis matrix — bias × method

| fusion with | what it gives | missing closure | verdict |
|---|---|---|---|
| θ-SDP / BC | d2 BC(.7115)=10.535; d3 obs-orbit 36.2405 | all-n BC_n(δ)≤(θ−c)ⁿ | B1 |
| multiplicity | M_all max-law, M_prim product | — | [Refuted] Phase-1 objection; B2 |
| R0 identity | λ_ℓ=0 on Z_n = exactly where bias lives: R0 contributes zero | — | dead for bias |
| D_pc / level counts | integer n=[15,8,1,0,0,1,8] bias .74336≈face max .74351 at (2,2,3) | none | integer-level coupling negative at d3 |
| coordinate marginals | kerℓ-average ⇒ automatic uniform | — | coupling vacuous, (1.4) |
| level-2/3/tracial | bias is linear in diag X; no bias-conditioned level-2 run exists | — | untested |
| entropy (IT-GAP) | IT-GAP minimisers are biased: M_all=.555/.591/.639 (PA3) ⇒ bias-conditioned Δ untried; no identity links m to Δ_n | — | fusion F1 |
| uncertainty / additive | hyperplane mass ≥.317 at m=.7115; no increment (CA-2 negative) | density increment | B5 |
| θ-rank / spectral point | {M_all≥δ} product-closed ⇒ Θ_δ | Θ_δ<θ | B2 |
| construction | 33-code bias range [.546,.766]; min-bias 9-code .526 | — | BDC evidence weak |

## 4. Mechanism cards

### B1 — BDC_θ + exponential bias-price (the all-n bias architecture) [Idea; conditional proof]
**Claims.** (H1) BDC_θ: ∃δ>0 ∀ε>0 ∃n₀ ∀n≥n₀ ∀ independent C⊂Z₇ⁿ: |C|≥(θ−ε)ⁿ ⇒ M_all(C)≥δ.
(H2) bias-price: ∃δ>0 ∃c>0 ∀n large ∀ independent C: M_all(C)≥δ ⇒ |C|≤θⁿe^{−cn} (or ≤(1−η)θⁿ).
**[Proved, 3 lines]** H1+H2 ⇒ Θ<θ: Θ=θ ⇒ pick ε<ηθ and C with |C|≥(θ−ε)ⁿ ⇒ bias≥δ ⇒ |C|≤(1−η)θⁿ ⇒ θ−ε≤(1−η)θ ⇒ ε≥ηθ, contradiction.
**Old no-go broken.** (i) multiplicativity objection [Refuted, §1.1]; (ii) "bias-conditioned SDP at n=2 is only a constant-factor cut" is the wrong shape for H2 — H2 must be exponential in n, which the n=2 curve neither gives nor excludes.
**Why a mechanism.** Two independent load-bearing hypotheses: H1 is a rank-one/integrality character inverse theorem (no known engine; stage26 pricing pushes bias down, not up); H2 is an SDP/analytic statement.
**Stability cannot give H1 [Proved-negative].** The θ-optimal face contains bias-0 points (translation-average any optimum; X₁⊗X₁ at n=2 has uniform diagonal), so no statement "value→θ ⇒ bias≥c" from SDP/stability can hold; the proven bias price (E4) bounds bias above, the opposite direction. H1 must be a rank-one/integrality character inverse theorem.
**Nearest prior.** Phase-0 FE-2 (magnetic moment); Stage-26 STABILITY.md (E4): log|C|≤nlogθ−(1/500)Σ_j b_j² — prices only coordinate bias b_j, which the same inequality forces to 0 at θ-rate (self-defeating). No global-character bias-price exists.
**First test.** Whether a threshold making H2 bite at d=3 can hold: at d=3 all-orbit BC is blind for δ≤.7435 and a valid 33-code has bias .54596 (so H1 with δ>.7435 fails at n=3, ε≈.11). Hence no finite-d3 proof-of-concept; the first decisive computation is BC at d=4 (orbit-conditioned if needed) to see whether the relative deficit (d2 .043 → d3 .0075 observed orbit) keeps shrinking or stabilises.
**Kill.** (H1) a sequence with |C_n|≥(θ−ε)ⁿ and M_all→0; (H2) a bias≥δ code with |C|≥(1−o(1))θⁿ; or a proof that all-orbit BC_n(δ)^{1/n}→θ for every δ.

### B2 — Bias-slice capacity Θ_δ and the no-go for a scalar multiplicative biased spectral point [Proved no-go + Idea]
**Def.** Θ_δ:=limsup_n (max{|C|^{1/n}: C⊂Z₇ⁿ indep., M_all(C)≥δ}), Θ_0=Θ. [Proved] the class is product-closed (M_all max-law) ⇒ limsup exists (=sup_n) and Θ_δ≤θ. This is the only natural multiplicative "biased spectral point".
**No-go [Proved].** No inequality |C|≤θⁿg(M_prim(C)) with inf_{(0,1]}g>0 can imply Θ<θ: apply to C^{×k}: |C|^{1/n}≤θ·g(M_prim(C)^k)^{1/(kn)}≤θ·g₀^{1/(kn)}→θ. Any constant-factor bias price is absorbed by tensor powers; one needs a per-coordinate (exponential) price, or Θ_δ<θ itself.
**Quantifiers.** ∀n,∀C,∀k. **Old no-go broken:** the Phase-1 claim that products force unbiased at the same rate (false for all-character bias; true only for M_prim, which is ≤M_all with top chars often zero).
The bias-conditioned SDP is well-defined for every n by the kerℓ reduction, but BC_n(δ) is not multiplicative; only the Fekete limit Θ_δ is spectral-point-like.
**Path to Θ:** prove Θ_δ<θ for the δ of H1 (then B1 closes). **First test.** d=2: Θ_{.7115}≥√10=3.162 (10-code), BC₂ gives ≤√10.535=3.2458. There is no n≥3 BC_n(δ)^{1/n}; computing BC₄(δ)^{1/4} at an observed orbit is the decisive number. **Kill.** Θ_δ=θ for all δ>0 (biased near-θ sequence); or BC_n(δ)^{1/n}→θ.

### B3 — Orbit-resolved θ-face cut at d=3 (and why chosen orbit is not yet a mechanism) [Numerical + Conjecture]
**Data.** θ-face max: (2,2,3)=.74351 (SCS)/.75344 (CLARABEL), (2,3,3)=.7353, (1,1,3)=.5084. At observed bias .7077, conditioning on (1,1,3) gives 36.2405<θ³, all-orbit gives θ³. 7/7 valid 33-codes found have top orbit type {±1,±1,±3}; bias range [.54596,.76573].
**Conjecture (d3 only).** every 33-code has its max |p̂| in orbit type (1,1,3) [not proved; SA from one witness may be biased].
**Why not (yet) a mechanism.** (a) even if true, BC((1,1,3),δ)>33 for the observed δ (the 33-code is feasible), so it refines a finite value, not a rate; (b) top-orbit type is not stable across n; no all-n chosen orbit exists; (c) SA is not a census: one 33-code with blind top orbit kills it.
**First test.** CP-SAT/exhaustive census of 33-codes by top orbit; recompute β_face(1,1,3) with CLARABEL (currently SCS .5084). **Kill.** a 33-code with top orbit not (1,1,3); or a near-θ sequence whose top orbits escape a chosen set.

### B4 — Bias × D_pc: top level-count vector coupled to the θ-face [Idea → first test negative]
**Objects.** At top ℓ: n=(n_0,…,n_6)∈Z≥0⁷, Σn=M, |Σn_aω^a|=mM; Galois triple (|z|²,|σ₂z|²,|σ₄z|²)∈T_M (D_pc); n_a is the level-count statistic of the count vector.
**First test done [Numerical negative].** At the blind orbit (2,2,3) the θ-face maximiser has level marginal [14.72,8.48,.55,.11,.11,.55,8.48] (×1/33); the integer vector [15,8,1,0,0,1,8] has bias .74336 ≈ face max .74351. So imposing integral level counts does not cut the d=3 blind orbit. D_pc(7,2)=10 kills M=11 without bias anyway.
**What survives.** Couple D_pc to a different observable (full Galois triple of the top character; 2-point counts of level slices). **Kill.** a θ-face point with bias≥.7077 at (2,2,3) and an integer level-count vector realisable in T_M (first test indicates likely) ⇒ coupling vacuous.

### B5 — Bias ⇒ level-set condensation and a hyperplane density-increment recursion [Idea; data negative]
**Claim [Numerical, LP].** bias m ⇒ ∃a: |C∩{ℓ·x=a}|≥(.317 at m=.7115)M; the optimal level profile is 3-point-like {a−1,a,a+1}.
**Idea.** Induct on top 2–3 levels; recurse. **Blocked.** CA-2: induced hyperplane graph has α ≫ θ^{n−1} (d5: 7·α(G_ℓ)=924 ≫ θ⁵=402); plain shortening is useless; no density increment known.
**First test.** three-level slab induced graph at d=2 has α=10 (optimum); compute whether α(slab) ≤ θ^{n−1}·(subexp) uniformly. **Kill.** a near-θ sequence whose level profile defeats the recursion; or α(slab graph) ≫ θ^{n−1} at d≥4 (expected).

## 5. Fusion / adversarial attack note

Peer memos read (2): `phase2/rigidity-mechanism/README.md` (163 lines) and `phase2/proof-architect3/README.md` (149 lines) — the only Phase-2 memos in the directory when this was written; lead will run the dedicated fusion pass.

**Agreements.** Both peers independently derive the same M_all-vs-M_prim correction (Phase-1 multiplicativity line void) and quote my d3 θ-face re-verification (.7435/.7534) and 33-code witnesses. proof-architect3 independently verified my two 33-code witnesses (0 bad pairs, FFT bias .545960/.765729); its two-obligation lemma (BU_δ + BD_δ) is exactly my B1 (H2 + H1); it also proves M_all(C)>0 for every nonempty independent C, hence Θ=sup_{δ>0}Θ_δ (the bias-slice capacity of B2 is exhaustive).

**Borrowed / fused.** From rigidity-mechanism: β^aff, D=ε+2Σ_jp(3e_j), top-orbit instability, and R-2 (block-Marton bias cap β_k) as the all-n-shaped partner of B1's H2; its R-3 Galois floor. From proof-architect3: (i) bias × IT-GAP: the recorded IT-GAP minimisers are strongly biased — M_all=.554958 (n=1,u1), .591009 (n=2,u1), .638763 (n=2,.60) — so a bias-conditioned IT-GAP (prove Δ_n≥c only for M_all≥δ) is untried and finite at n=2 (49 vars); this is a genuine fusion with B1: it could replace H2 by an entropy-gap statement; (ii) θ-rank × bias: rank of the θ-face max-bias point is unknown (the rank-9 d=2 optimum has bias 0).

**Hostile audit of my own cards (and their counterparts).**
- B1 has no engine for H1; stability gives bias upper bounds (E4); the θ-face has bias-0 optima; the d3 33-code at .546 kills any threshold >.7435 at n=3 (ε≈.11). BDC is compatible with data only because no data reaches rate→θ.
- B2 no-go (constant-factor bias prices vacuous) also hits the d=2 BC value 10.535 (ratio .957); asymptotically empty without H2. With proof-architect3's Θ=sup_δΘ_δ, showing Θ_δ<θ for one δ is equivalent to the whole bias lane.
- The θ-face bias max is PSD-specific and smooth (price curve), not equality rigidity (red-team3).
- kerℓ-averaging (§1.4) kills the bias+marginal-flatness coupling; B4 first probe negative (integer level counts already .74336); B3 chosen-orbit d3 data is SA-only (starts from one witness).
- Attack borrowed from proof-architect3 on R-2: localization (large global p̂ ⇒ large k-block p̂) is unproved and likely false for spread characters (top chars at d2 (1,3) and d3 (1,1,3) are full support); β_k may →1.
- My attack on the equality-case D/δ evidence (agreeing with proof-architect3): the D/δ drop 1.24→.13 is confounded by δ (δ=.168 at d6/d7 vs .087–.109 at d3–d5), and d3–d7 are single witnesses.
- Retraction: early unverified .6605 (2,2,3)-type and .8223 came from a faulty random initialiser (sets of size <33); discarded.

## 6. If I could make one bet

I would not bet on a pure bias mechanism. The bias separator is real but smooth: the θ-SDP prices bias (.50054 at θ² n=2; .7435 at θ³ n=3 all-orbit blind) and the only all-n completion (B1) needs a rank-one character inverse theorem (H1) that no current tool gives, plus an exponential bias-price (H2) contradicted in spirit by the shrinking observed-orbit relative deficit (.043 at d2 → .0075 at d3). My best use of bias is as a diagnostic constraint on constructions (BDC_θ in the rigidity seat A7 checklist; if BDC is true a θ-tight code must be globally biased) and as the input to a joint invariant whose second coordinate is not marginal flatness (e.g. block-Marton local-limit bias cap β_k, R-2). Bet: if bias enters a closure it does so through a conditional/block price (R-2 type) plus Galois/count-vector integrality, not through the scalar all-orbit BDC.

## 7. Files, repro, honest negatives

- `bias_product_check.py` — M_all/M_prim product law (980 optimum #0, C×C); `map_check.py` — flat-index map + top-level counts; `levelmass_lp.py` — level-mass LP; `int_level_bias.py` — integer level-count bias .74336.
- `bias_galois_and_minbias.py` — Galois conjugates, level counts, min-bias 9-set SA (.5264).
- `d3_face_verify.py` + `d3_face_223_{SCS,CLARABEL}.npy` — re-solve/verify θ-face max at (2,2,3) (prints trace, level marginal, bias, value, min eig).
- `d3_33code_sa2.py`/`sa3.py`/`sa4.py` → `d3_33code_sa_results.json`, `…sa3.json`, `…sa4.json`; `verify_sa_results.py` checks size=33, independence, top orbit.
- Honest negatives: d3 all-orbit bias-only cut blind; d3 chosen orbit not a mechanism; integer-level coupling negative; kerℓ-averaging kills marginal coupling; no bias-price or BDC theorem; no corridor move.
- Repro: `CUDA_VISIBLE_DEVICES="" /home/callard/shannon/.venv/bin/python -B <script>` in this dir.
