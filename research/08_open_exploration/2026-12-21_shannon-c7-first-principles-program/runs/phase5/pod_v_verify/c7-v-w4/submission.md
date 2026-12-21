# c7-v-w4 — Phase-5 independent audit: H3 constant for rho2 (Pod S) and G_p lower bounds (Pod A)

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-77`
**Window:** 2026-12-21 15:13–15:22 EST. Write scope: `runs/phase5/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 16 candidates (`S5-01..S5-09`, `A5-01..A5-06`, `ALL5-01`).

## 0. FINAL ANSWER — any complete proof? H3/C status?

**NO complete proof exists in the audited Pod S or Pod A material.** Corridor unchanged:
`3.2588407547461085 < Theta(C7) <= theta(C7)=3.3176672073940954`.

**H3 (`rho2(G box H) <= C rho2(G)rho2(H)`), Pod S:**
- **Universal finite constant C remains OPEN.** No upper bound on C is proved, and no
  upper bound on C is even numerically claimed. Only a **size-dependent** bound is proved:
  `rho2(G box H) <= C(G,H) rho2(G)rho2(H)` with
  `C(G,H)=min(|V(G)|/rho2(G), |V(H)|/rho2(H)) <= min(|V(G)|,|V(H)|)` (w3 slice-marginal
  proof; valid, but grows with |G|; no Fekete constant closure).
- **`C < 1.3041886882` is NOT proven; it was the Phase-4 conditional hypothesis, not an
  upper bound.** It is now **numerically excluded** by the exact 21-set in Q²:
  `rho2(Q²) >= alpha(Q²) >= 21` and (recorded Phase-4 w1 dual) `rho2(Q) <= 4.006566105809835`
  imply any H3 constant satisfies
  **`C >= 21/4.006566105809835² = 1.3082015799109814`** (exact fraction
  `280000000000000000000000000000/214034292802989145985882436363`), which exceeds
  `theta(Q)/4 = 5.216754752740532/4 = 1.3041886881851330` by `.00401289172585`.
  If `rho2(Q)=4`, `C>=21/16=1.3125`. So `C=5/4=1.25` is dead too.
  **Rigor caveat:** `rho2(Q)<=4.00656610581` is a **numerical rounded-dual residual bound**
  (float cosine blocks, PSD margin 8.24e-6, dual objective 4.00001 + residual sum .006556;
  `|x_v|<=1`), **not an exact rational PSD certificate**. Exact disjunction without it:
  `[rho2(Q) >= sqrt(21/(5/4)) = 4.0987803064]` OR `[H3 with C<=5/4 fails]`; for general
  `C<theta(Q)/4`, `[rho2(Q)>=sqrt(21/(theta(Q)/4))~4.0128]` OR fails. Numerical primal
  values ~4.000000 from two solvers strongly contradict the first alternative, but a
  fully exact refutation needs an exact/interval cert of `rho2(Q)<4.0128`. I did not
  rerun the SDP; I independently verified the 21-set, the arithmetic, and the provenance
  of the upper bound.
- **Exact calibration:** `rho2(C5)=2`, `alpha(C5²)=5`, `theta(C5²)=5` ⇒ `rho2(C5²)=5`;
  hence **`C>=5/4=1.25` exact** (C=1 false). This alone allows C=5/4; only the Q² 21-set
  + numerical `rho2(Q)` bound kills it.
- **Strongest recorded lower bound — Paley13:** `alpha(P13)=3`, `alpha(P13²)=13`.
  I independently verified both by HiGHS MILP (`alpha(P13)=3`, dual −3; `alpha(P13²)=13`,
  fixing origin by translation, 120 free vertices, 2160 edges, optimal, dual −13).
  `theta(P13)=sqrt13`, `theta(P13²)=13` ⇒ `rho2(P13²)=13` exact sandwich; w2 SCS reports
  `rho2(P13)≈3.000000000062`. Hence `R(P13,P13)≈13/9=1.4444444444`; conservative
  `rho2(P13)<=3.01` gives `C>=1.4348627499`. This is numerical only in `rho2(P13)` (no
  exact rational cert), but strengthens C≥1.3082; **still a lower bound on C, not an
  upper bound**. Pod S root at wrap flags Paley13 as w2-reported/not independently
  re-certified; my audit independently verifies the alpha values; the rho2(P13)≈3 is SCS only.
- **No unbounded-ratio family found.** Small census: all 207 unlabeled graphs 2≤n≤6 have
  max `alpha(G²)/alpha(G)²=1.25`; all 1326 pairs |V|≤5 max ratio 1.25; 45 structured pairs
  max 1.25. Mycielski complements have `rho2=2`, `alpha(M_k²)=5` ⇒ R=5/4 constant despite
  theta growing. No family with `Theta/rho2→∞`; hence H3 not refuted.
- **Closure implications:** if constant C exists, iteration gives
  `rho2(G^n)<=C^{n-1}rho2(G)^n`, hence `Theta(G)<=C rho2(G)` for all G and
  `C>=sup_G Theta(G)/rho2(G)`; a family with `Theta/rho2→∞` refutes finite C. With
  `C>=1.3082`, the Phase-4 route is dead: `F2(Q)=limsup rho2(Q^n)^{1/n} <= C rho2(Q)`
  gives `4C>=5.2328 > theta(Q)=5.21675`, so H3 no longer yields `F2(Q)<theta(Q)`
  (the old `C=5/4` gave 5<theta). Finite C would still give Fekete existence/quasi-spectral
  point but no strict C7 upper bound without `liminf rho2(C7^n)^{1/n}<theta`.
  **H3 with larger C remains OPEN; no F2(Q)<theta from H3 after correction.**

**Pod A `G_p` (block Schatten/pinching), phase 5:**
- **Block-identity lemma:** `G_p(G)>=n^p` for all 0<p≤1; for C7 `G_p(C7)>=7^p`, so
  `G_p(C7)>=theta(C7)` for **p>=log_7 theta=0.6162986960946103**. Valid; gives no
  `G_p<theta` strict point (it is a lower bound on an upper-bound functional) and no Theta bound.
- **Partition-pinching DP improves the closed range to p>=p*:**
  `p* = log_2((sqrt(25+8theta)-5)/2) = 0.12381820485186351...`, from partition
  `A={0,2,4,5}=K2⊔2K1` (`G_p=2^p+2`) and `B={1,3,6}` independent (`G_p=3`):
  `B(p)=2^{p-1}(5+2^p) >= theta` for p>=p*. Proof chain: pinching inequality
  `||E(M)||_p^p <= k^{1-p}||M||_p^p` for arbitrary orthogonal projections (phase-average
  `Z=Σω^i P_i` + Rotfel'd–Thompson subadditivity `||A+B||_p^p<=||A||_p^p+||B||_p^p`);
  component additivity (exact); K2=2^p exact; independent set=m; block identity.
  I verified arithmetic: `log_7theta=.6162986960946103`, `p*=.12381820485186334`
  (bisection) vs lead `.12381820485186351`, `B(p*)-theta=-4.4e-16`; w5 reproduces
  lead dp2 (max diff 0.0). **Valid, conditional on the cited standard Rotfel'd–Thompson
  subadditivity** (not re-proved from scratch); only `0<p<p*=0.12381820485` remains open.
  This is a lower bound on `G_p`, not a strict `G_p<theta` point and not a Theta upper bound.
- **w5 “violation: True” is a false positive, not a refutation of pinching.** The naive
  test raised floating ~1e-16 “zero” singular values to p<1 (each contributes ~0.69 at
  p=.01), giving ratios up to 2.217/3.06. With relative threshold 1e-9·norm zeroing
  numerical zeros, my independent 4000-sample retest (p=.01,.05,.1,.3,.5,.9,1.0) gives
  max ratio ≤.99999924; w4/w5 later tests also report `viol_gen=False`; w5
  verify_block_identity notes threshold fix. The rank-dependent sharper candidate
  `sum m_i^p/N^p` IS false (ranks [1,2], p=.5 ratio=2^{1-p}=1.414>1.394), but that is a
  separate candidate inequality, not the general `k^{1-p}` pinching. **Pinching DP bounds
  stand; do not cite the naive “violation True” log as counterexample.**
- **Small-p p<p* OPEN:** no subtheta G_p value/counterexample. w3:
  limsup_{p→0} G_p(C7) ≤ 7/2 = H_f(C7) (clique witness N7), liminf ≥7/2 not proved
  (only lower ≥Theta_lo); product-top-k conjecture numerical d=1,2,3 only. w1:
  rank≥8 d=2 lower bound not proved; complex multistart at p=.005–.12 global best equals
  N7 `3.5*2^p`; no counterexample; paths P3–P6 numerical only; replacing path values
  gives zero DP threshold gain. No strict point.
- **No new fractional Haemers/Q_H upper <theta:** box secant remains finite-level
  (`r_+∈[3,5]`, rank5 fit `Phi_box=6>theta`; `1+r_+` not submultiplicative); Haemers
  fields no rank≤5; theta/theta'=theta; G_p feasible upper best `6.3984>theta`; no d≥2
  presentation below theta. All negative/finite-level caveats correct; no finite-only
  Theta overclaim. Pod A root `PHASE5_RESULTS.md` appeared at 15:20 EST and was read;
  consistent with worker/lead outputs; no overclaim. Even paths P_{2m} exact G_p=m2^p
  (bipartition pinching + matching upper) noted; no effect on C7 threshold.

## 1. Independent receipts (my scripts; `outputs/`)

| check | result | artifact |
|---|---|---|
| Q² 21-set and C lower bound vs theta(Q)/4 | PASS: 21 distinct, 210 pairs 0 conflicts; `C_lower=280000.../214034...=1.3082015799109814`; `theta(Q)/4=1.3041886881851330`; exceeds by `.00401289172585`; `C>=21/16=1.3125` if rho2=4. rho2(Q) upper 4.006566105809835 is numerical dual (float PSD margin 8.24e-6, residual sum .006556, not exact rational) | `outputs/audit_h3.out` |
| Paley13 alphas | PASS HiGHS MILP: `alpha(P13)=3` (dual −3); `alpha(P13²)=13` (fix origin, 120 free vertices, 2160 edges, optimal dual −13, 3.36 s). With `rho2(P13²)=13` exact and `rho2(P13)≈3.000000000062` SCS: C≥13/9≈1.444444, conservative ρ2≤3.01 ⇒1.434863 | `outputs/audit_paley13.out` |
| G_p thresholds and pinching retest | PASS: log_7θ=.6162986960946103; p* from B(p)=2^{p−1}(5+2^p)=θ is .12381820485186334 vs lead .12381820485186351; B(p*)−θ=−4.4e-16. Naive pinching float max ratio up to3.06 at p=.01 (tiny singular values^p artifact); thresholded retest max ≤.99999924 for p=.01,.05,.1,.3,.5,.9; no true violation | `outputs/audit_gp.out` |

## 2. Verdict table

VF = valid/proved fragment; C = conditional; R = refuted; O = overclaim; P = prior-art/compliance; OPEN.

| id | object | verdict |
|---|---|---|
| S5-01 | H3 universal finite C; no unbounded family | **OPEN / honest negative** |
| S5-02 | C5 calibration C≥5/4 exact | **VALID exact calibration** |
| S5-03 | Q² 21-set ⇒ C≥1.30820158; kills C≤5/4/ <θ/4 numerically | **VALID arithmetic+21-set; CONDITIONAL/NUMERICAL on rho2(Q) upper**; C<1.3041887 not proven, numerically excluded; no C upper |
| S5-04 | Paley13 C≥~1.44444 (≥1.43486 conservative) | **VALID exact alphas + NUMERICAL C lower bound** (strongest recorded; rho2(P13) SCS only) |
| S5-05 | size-dependent H3 theorem C(G,H)≤min(|G|,|H|) | **VALID PROVED FRAGMENT** (no constant; no Fekete closure alone) |
| S5-06 | Is C<1.3041886882 proven/numerical? no upper C; lower bounds only | **OPEN / conditional-numerical**; C<1.3041887 numerically excluded; exact disjunction caveat; H3 larger C open |
| S5-07 | closure laws: Θ(G)≤C rho2(G), F2(Q)≤C rho2(Q), C≥sup Θ/rho2 | **VALID conditional/law analysis**; with C≥1.3082, 4C≥5.2328>θ ⇒ no F2(Q)<θ; H3 open |
| S5-08 | small census/pairs/structured; exact partial equality θ=ρ2 ⇒ R=1 | **VALID finite calibration + theorem**; no unbounded family; Paley13 exception |
| S5-09 | Pod S root overall | **OPEN / honest negative with rigor caveats** (H3 open; C<1.304 dead numerically; no C upper) |
| A5-01 | block identity G_p≥n^p; C7 p≥.6162986961 closed | **VALID PROVED FRAGMENT** (no strict G_p<θ; no Theta bound) |
| A5-02 | pinching DP G_p(C7)≥θ for p≥p*=.12381820485186; closed form | **VALID PROVED FRAGMENT** (given standard Rotfel'd–Thompson); new range closure; no strict point |
| A5-03 | small-p p<p* open; rank≥8 d2 open; no counterexample; top-k conjecture numeric | **VALID OPEN/NEGATIVE** |
| A5-04 | no new fractional Haemers/Q_H upper<θ; box/G_p finite-level caveats | **VALID NEGATIVE/CONDITIONAL** |
| A5-05 | pinching violation false positive resolution | **VALID RESOLUTION** (naive w5 “violation True” artifact; pinching stands; rank-sharpened candidate false separate) |
| A5-06 | Pod A overall (root absent cutoff) | **OPEN / honest negative** (G_p range improved; no complete proof/strict bound) |
| ALL5-01 | FINAL no complete proof; H3 open; C lower bounds only | **OPEN / EXPLICIT NO COMPLETE PROOF** |

## 3. Key audit findings

1. **The Phase-4 C<1.3041887 route is dead only with the numerical rho2(Q) upper**. The
   21-set is exact and independently verified; the inequality `C>=21/rho2(Q)^2` is exact.
   `rho2(Q)<=4.006566105809835` is a rounded-dual numerical bound (min eig 8.24e-6,
   dual_obj 4.00001 + residual sum .006556 using `|x_v|<=1`; block Fourier cosines are
   floating, no exact rational PSD). Hence `C>=1.30820158>theta(Q)/4=1.30418868819` is
   numerically certified; an unconditional exact proof needs exact/interval rho2(Q)
   upper <4.0128 (or <4.09878 for specifically killing C≤5/4). Root states this caveat;
   no overclaim if read with it. **No upper bound on C is proved or numerically claimed.**
2. **Paley13 strengthens the lower bound, not an upper bound.** I independently verified
   `alpha(P13)=3` and `alpha(P13²)=13` by MILP; `rho2(P13²)=13` exact sandwich. The
   remaining `rho2(P13)≈3` is SCS numerical; conservative 3.01 gives C≥1.43486,
   optimistic 3.00000000006 gives 1.44444. Root at wrap had not re-certified Paley13;
   my audit verifies alphas, not the rho2 upper.
3. **Size-dependent H3 bound is valid but not constant.** w3's marginalization proof
   correctly gives `C(G,H)<=min(|G|,|H|)`; it does not imply finite C, Fekete, or a
   Theta bound. K_n makes it unbounded.
4. **Closure after correction.** Constant H3 ⇒ `Theta(G)<=C rho2(G)` all G and
   `C>=sup_G Theta/rho2`; no unbounded family found. With C≥1.3082, `F2(Q)<=C rho2(Q)`
   gives at least `4C>=5.2328>theta(Q)=5.21675`, so no strict F2(Q)<theta from H3.
   Only asymptotic `liminf rho2(C7^n)^{1/n}<theta` could give a bound; unproved.
5. **G_p block identity valid; p≥.6162986961 closed.** Verified log_7θ and proof.
6. **Pinching DP valid; p≥.12381820485 closed.** Proof via phase averaging and
   Rotfel'd–Thompson subadditivity; DP additivity and exact bases K2=2^p, independent=m;
   B(p)=2^{p−1}(5+2^p); arithmetic matches. p<p* open; no G_p<θ strict point.
7. **w5 “violation True” false positive.** Near-zero singular values raised to p<1
   masquerade as ~0.69 contributions; thresholding zero singular values gives no
   violation in my 4000-sample retest or w4/w5 later tests. The rank-dependent candidate
   constant `sum m_i^p/N^p` is genuinely false (ranks [1,2], p=.5: 2^{1-p}=1.414 vs
   1.394), but the general `k^{1-p}` pinching is not refuted. Cite w4/w5 final, not the
   naive w5 pinching_dp_verify log alone.
8. **No fractional Haemers/Q_H upper <theta**; earlier phase4 negative status holds.
   No finite-only Theta claim; corridor unchanged.
9. **Pod A root:** PHASE5_RESULTS.md/BLOCKER/LEDGER appeared at 15:20 EST and were read;
   consistent with worker/lead outputs, no overclaim; even paths P_{2m} exact G_p=m2^p
   (bipartition pinching + matching upper) noted, no effect on C7 threshold.

## 4. Coverage
Polled phase5 dirs 15:13–15:22 EST. Pod S root PHASE5_RESULTS.md/README/BLOCKER/LEDGER
15:19 EST read; worker w1–w5 outputs/READMEs read. Pod A worker/lead outputs w1,w3,w4,w5
and lead G_p files read; root absent at 15:19:33. Anything later not audited.
