# PHASE 37 RESULTS — Pod E: convex mixtures of n9 crystals; partial search finds no drop/negative; 2 pair scans interiors above endpoints; full simplex optimization incomplete

**Program:** Shannon C7 first-principles program · **Phase:** 37 (goal round 36)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-179`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline — partial search, no drop/negative found

1. **No mixture value below n9 R2 `.006290758767` or Rphi `.429682791149`,
   and no R2/Rphi≤0 found in completed evaluations.** Search coverage is
   **limited/partial**; full simplex/SLSQP optimization was **not** completed.
2. **w3 theory (verified):** convex `p=Σλ_j p_j` of uniform n9 H_j=K_j⊥
   crystals stays in P9; all face points satisfy `Wp=θ^-9 1` ⇒
   `m=θ^-9`, `p_i^TWp_j=θ^-9` all pairs, `Z0=Nθ^-9=2.415977352616`.
   Exact row law: `μ_{k,x}(d)=W_d 1_{x+d∈H_k}/Z0` is a probability on box
   offsets for EVERY x; mixture row `K_x(x+d)=Σ_kλ_k μ_{k,x}(d)`,
   `p_x=Σ_kλ_k1_{x∈H_k}/N`. H−L entropy concavity ≥`.882103906111`
   (equality only same H/coset). K1(n9best) and K2(n9Rphi-min) share line
   row: rank(K1+K2)=5, intersection dim4 size2401. **No general
   convexity/concavity theorem** for R2/Rphi along distinct-crystal
   mixtures; R_J Jensen-before-log/R_full can be negative at endpoints;
   mixing could in principle reduce Jensen gaps or shift target; no
   monotonicity proof either way. Phase31 same-H coset mixtures had interiors
   above vertices; not proof for distinct H_j.
3. **w2: 12 n9 crystals assembled; only 2 pairs scanned (dense t-grid,
   0.0–1.0 step0.1) on simplex edges:**
   - **n9best–n9Rphi-min:** interiors strongly ABOVE endpoints; best R2 at
     t=0 n9best `.006290758767`; best Rphi at t=1 n9Rphi-min
     `.429682791149`. Sample R2/Rphi: t=.1 `.304424/.774439`; t=.2
     `.549099/.960169`; t=.5 `.939978/1.256520`; t=.9 `.577470/.793072`;
     endpoints t=0 `.006291/.516432`, t=1 `.261451/.429683`. No drop/≤0.
   - **n9best–n9scan_greedy_1 (R2 .424640/Rphi .680415):** interiors above;
     best R2 and Rphi both at t=0 n9best; sample t=.1 `.303102/.776831`;
     t=.5 `.988372/1.299495`; t=.9 `.688088/1.002556`; t=1
     `.424640/.680415`. `any_pair_R2_le_0=False`,
     `any_pair_Rphi_le_0=False`, `any_below_n9_R2=False`,
     `any_below_n9_Rphi=False`. Other 10 crystals (incl local Rphi
     improvements) not pair-scanned; no multi-weight/SLSQP/projected
     optimization performed.
4. **w4 partial:** only endpoints verified (4 crystals): n9best
   R2 `.006290758767`/Rphi `.516431574789`; n9 Rphi-min
   `.261451487651`/`.429682791149`; Phase35 local Rphi `.444148282`
   (R2 `.266929029979`); Phase35 R2-improved `.118952243392`/Rphi
   `.529604242087`). All hitting true. Exact mixture evaluator/search NOT
   completed in w4; no mixture minima claims.
5. **w1:** exact mixture evaluator/2-way scans NOT delivered; w5 PTC PASS2/2 docs present; w2 docs present. Missing/incomplete mixture optimization is a blocker, not negative evidence.

## 1. Audit / missing

w3 mixture theory/row law docs present; w2 12-crystal set +2 exact pair scans docs/output present; w4 endpoints-only partial docs present; w5 PTC **PASS 2/2** docs present: independent exact coset-reduced mixture evaluator audited K1/K2 rank5/intersection dim4 size2401/union97 cosets/cweight1/49/Z0=2.415977352616; grid t.25 R2 .650018827861/Rphi1.035452667144,t.5 .939978155608/1.256519525908,t.75 .850674145693/1.107898941649 far above endpoints; audited w2 pair scan/w3 ranks/w4 endpoints; no drop/≤0. ****w1 now complete docs present:** exact 2-crystal mixture evaluator via combined-syndrome classes (3 crystals: n9best, n9Rphimin, n9localRphi; all pairs rank5,mult2401,97 support classes,Z0=2.415977352616 constant); endpoints n9best `.0062907587671055/.516431574789`, n9Rphimin `.261451487651/.429682791149`, n9localRphi `.136762120178/.464076115061`; pair grids21/11/11 points all minima at endpoints, interiors higher, no pair below global minima/negative; primary n9best↔n9Rphimin R2 range `.006290759–.954053671`, Rphi `.429682791–1.256931243`, mid `.939978/1.256520`; M≥3 not in w1; scalar1D optimizer non-unimodal/local near endpoint not used for minima.** **Missing:**
exhaustive pair scans (2/66 pairs), multi-weight simplex/SLSQP/projected
optimization, w1 exact evaluator, w5 audit; no proof mixtures cannot beat
vertices; no all-n proof; no R2/Rphi counterexample. Search nonexhaustive;
no exact/global cert. No invalid support-E L; R_J/R_full already refuted;
H−L positive; no H−L/TRMI refutation. If uniform R2≥c n or Rphi≥c n proved ⇒
H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification
unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4
global OPEN. Corridor unchanged; EOH out of scope.
