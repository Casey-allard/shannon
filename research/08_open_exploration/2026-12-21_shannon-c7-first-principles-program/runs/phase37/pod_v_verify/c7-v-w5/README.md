# c7-v-w5 (Phase 37) — P9 mixtures m=θ^-9 constant, no convexity theorem; only2/66 pair scans interiors above endpoints; no drop below n9/≤0; w1 mixture endpoints invalid artifact; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase37.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Convex mixture theory — m=θ^-9 constant; no convexity/concavity theorem

- `P9={p≥0,Σp=1,Wp=θ^{-9}1}` convex; every uniform coset crystal
  `p_j=1/N` on `H_j=K_j^⊥`, N=117649, lies in P9 with `Wp_j=θ^{-9}1`.
  Hence mixture `p=Σλ_jp_j`: `Wp=θ^{-9}1`, **`m=p^TWp=θ^{-9}` constant**,
  and cross `p_i^TWp_j=θ^{-9}` for all pairs. `Z0=Nθ^{-9}=2.415977352616`.
  Pod S w3 wording "m may include cross terms" is misleading; cross terms
  are fixed θ^{-9}, not free; Pod E w3 is correct.
- **Exact row law:** `μ_{k,x}(d)=W_d 1_{x+d∈H_k}/Z0` over `d∈D9` is a
  probability for every x/component; mixture row
  `K_x(x+d)=Σ_kλ_kμ_{k,x}(d)`; X distribution `p_x=Σ_kλ_k1_{x∈H_k}/N`.
  Entropy concavity `H(p)≥lnN ⇒ H−L≥.882103906111` (equality only same
  H/coset). Support next symbols `{−1,0,1}` size≤3; four centered types
  remain.
- **No convexity/concavity theorem for R₂/Rφ:** `C_i` is nonlinear
  quadratic/rational in λ, prefix conditionals depend on mixed rows, target
  rational; φ concave but C nonlinear. Same-H coset Phase31 interiors above
  vertices is empirical, not theorem for distinct K. R_J/Rfull endpoints
  can be negative; mixing could in principle reduce Jensen gaps or shift
  target; no monotonicity proof either way.

## 1. Valid mixture evaluations — no drop below n9, no R₂/Rφ≤0

- **Pod E w2:** 12 crystals but **only 2/66 pairs scanned**, dense t-grid
  0…1 step .1; no multiweight/SLSQP/projected.
  - `n9best–n9Rphimin`: interiors strongly above endpoints. t=.1
    `.304424/.774439`; t=.2 `.549099/.960169`; t=.5 `.939978/1.256520`;
    t=.9 `.577470/.793072`; t=0 `.006290758767/.516431574789`; t=1
    `.261451487651/.429682791149`. Min R₂ at t=0, min Rφ at t=1.
  - `n9best–n9scan_greedy_1` (R₂ .424640/Rφ .680415): interiors above;
    t=.1 `.303102/.776831`; t=.5 `.988372/1.299495`; t=.9
    `.688088/1.002556`; t=1 `.424640/.680415`; min both at t=0.
  - `any_pair_R2≤0=False`, `any_pair_Rphi≤0=False`, below-n9 both False;
    other 10 crystals unscanned.
- **Pod E w4:** only endpoints of 4 crystals verified: n9best
  `.006290758767/.516431574789`; n9Rphimin `.261451487651/.429682791149`;
  local `.266929029979/.444148282248`; R₂-improved
  `.118952243392/.529604242087`; no mixture evaluator/minima claim.
- **Pod S w4 single-coset scan:** 3078 tested; best R₂ support[0,154],
  weights[.99999,1e−5]: R₂=.006311023178, Rφ=.516542618228,
  R_J=−.020803743136, Rfull=.003184166329; best Rφ support[0,193]:
  R₂=.006325159338, Rφ=.516487096770; `lower_R2_count=0`,
  `lower_phi_count=0`, `improvement_candidates=[]`; all above n9best.
  Pod S w2 cosets_search 343 evals best I R₂ baseline `.006290758767`,
  Rφ `.516431574791`, weights `{0:1}`; no improve.
- **Scope:** completed valid evaluations find **no value below n9 R₂
  `.006290758767` or Rφ `.429682791149`, and no R₂/Rφ≤0**. Full
  simplex/SLSQP/projected optimization **not completed**; 10/12 crystals
  unscanned; no proof mixtures cannot beat vertices; no counterexample; no Θ.

## 2. Pod E w1 mixture endpoints — invalid artifact, discard

- `w1/outputs/mixture_n9.json` endpoint0 (t=0 n9best):
  total_mass `1.0000000000000007`, **R_J=−23.03231159822515, R₂=8.294240258503153,
  Rφ=11.523184591487272, HminusL=12.366911572419992**.
  endpoint1 (t=1 n9Rphimin): **R_J=−24.70759628988341,R₂=14.010305686899427,
  Rφ=15.05785041789803**. These are impossible: true n9best
  `R₂=.006290758767,Rφ=.516431574789,H−L=.882103906111,R_J=−.0208225701`;
  true n9Rphimin `R₂=.261451488,Rφ=.429682791,R_J=.202629573`. Values
  exceed possible entropy sums — normalization/conditional weighting bug.
- Root E PHASE37_RESULTS says w1 exact evaluator/2-way scans missing;
  w1 script updated20:16:06 after old output but no corrected JSON at poll.
  **Discard w1 mixture values**; w2/Pod S/w4 valid endpoints supersede.

## 3. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P21; R₂/Rφ positive tested incl n21
  (synthesis36 n21 R₂ min updated `.050201623218` at n12bestR2⊕n9bestR2,
  Rφ min1.011856245252); n9 best R₂ `.006290758767` and global Rφ
  `.429682791149` unchanged. Phase33 G3 local rigorous n9 interval
  `R_J+G3∈[.006262318627346,.006262716117766]>0`, c3≥.00069581318, not
  uniform. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid min H
  +.04705074; K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926;
  c_cap retracted; Q baseline w4 vertex .159996678354<p2 .161684483225;
  p2 min sampled P2 R_J/B2.
- **Hygiene:** root E20:16:05 present; root S absent at poll; w1 invalid
  artifact flagged; w2 only2/66 pairs; w4 endpoints only; Pod S w2/w4 more
  searches pending; no Pod T; binary npys prior flagged; no npy from me; no
  pycache. **No complete proof; no corridor movement.**
