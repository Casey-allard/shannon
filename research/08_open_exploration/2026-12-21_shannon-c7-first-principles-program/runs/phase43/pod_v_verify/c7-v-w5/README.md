# c7-v-w5 (Phase 43) — P5 setup/known line + structural product vertices valid (H×p2 R₂.392719957/Rφ.584176014 equal product minima, no drop); NO random P5 LP vertices (w4 timeout; highspy kModelEmpty bug; w1 singular invalid negative artifact); lines no lower; no R₂/Rφ≤0; no proof/Θ; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase43.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. P5 setup/known line + valid structural product vertices

- **Setup:** A=R^{⊗5} shape(3125,16807), nnz759,375, rank3125, dim13682,
  b=θ⁻⁵=.0024879170669000715, sum implied; W1 rank5. Pod E w4 retry now
  uses correct `D1=u1*Amat` (Phase42 bug corrected). Known line
  L[1,2,3,0,0] support2401,res2.60e−18: E[a]=1.816343046713,
  target1.069576499444, Cfull=.077457449500, **R₂=1.488450032658,
  Rφ=1.632356445115, R_J=Rfull=1.488450032658**; Pod S w1/w2 agree.
- **Product vertex theorem:** if each factor is a vertex (W restricted
  support injective), tensor product support product and W restricted
  product support tensor injective ⇒ vertex. w3 verifies p1 support5 rank5,
  p2 support21 rank21, H support49 rank49.
  - **H×p2 support1029 valid vertex:** E[a]=1.152316174650,
    target=.678555905266, Cfull=.360334759551,
    EC[.587847182779137,1,1,.739722287782224,.850666652606242],
    **R₂=.392719957156914, Rφ=.584176013899459,
    R_J=.315947742545449, Rfull=.342165886701463**. Equals prior n5
    product minima `.392719957/.584176014`—**no drop below target**.
  - p1^5 support3125 vertex: R₂=1.319815131038284, Rφ=1.639784660981710.
  - p1×H×p1 support1225: R₂=.609177263503966, Rφ=.808404527346334,
    R_J=.491251017888652.
  - All positive; no R₂/Rφ≤0; no drop/no lower than product minima.
- **No random-objective P5 LP vertex at poll:**
  - Pod E w4 retry: one highs-ipm run, time_limit28,presolve true,time
    28.189563s, success False, status1, "Time limit reached (HiGHS
    Status13: model_status Time limit reached; primal_status Feasible)",
    no p/vertex; lp_runs only that. Feasibility status not optimal vertex;
    timeout not infeasibility.
  - Pod S w2 highspy: 4 attempts all `kModelEmpty`, successFalse, nit−1,
    A_resid null, seconds.08–.22s (presolve on/off,solver default/ipm);
    **empty-model/API bug, NOT genuine timeout/infeasibility**; vertices[].
  - Pod S w1 basis `line_vertex` error "Matrix is exactly singular";
    `product_vertex` singular pseudo-inverse candidate is INVALID (below).
  - Pod E w2 probe no output; Pod S w5 early `pass:false`; roots absent poll.

## 1. Invalid artifact — Pod S w1 singular basis `product_vertex`

- Reported x_min=−15.29375092615, x_max=13.289725802626,
  sum_x=1.000000000000012, **face_residual=.0137365942643,
  maxrowres=41.9872367464**, support934; apparent eval R₂=.073664364917,
  Rφ=.160789787303, R_J=.018765903863, Rfull=.022556514919.
- **Not p≥0/feasible P5 (negative entries magnitude15.29, A residual42),
  not a vertex; low R₂/Rφ are artifacts. Discard.** Valid H×p2 evaluation
  is separate support1029,res4.2e−15. `line_vertex` solve singular.

## 2. P5 lines/cosets — all far above product minima

- Pod S w4 all1360 hitting lines n5, D27–33.
  - best R₂ line[0,1,3,2,2] D33: **R₂=1.286922578024**, Rφ1.501033679800,
    R_J1.235223732407, Rfull1.406787399908, E2.315848214160,
    target1.363716413939, Cfull.062630442708.
  - best Rφ line[1,3,2,2,2] D33: R₂1.306001904161, **Rφ=1.486162931279**,
    R_J1.244529935737, Rfull1.451641301183, E2.421208183428,
    target1.425758959985, Cfull.056280888419.
  - h3_line coset mixtures tested142 best R₂ baseline support[0],weights[1],
    R₂1.488450032659, R_J1.488450032659, Rφ1.632356445116, Rfull1.488450032659
    (no lower).
- All line/coset values far above product minima `.392719957/.584176014`;
  no R₂/Rφ≤0; no drop/counterexample/proof/Θ.

## 3. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P21; R₂/Rφ positive tested n4/n5/n6/
  n9/n21 incl G. P5 structural product H×p2 `.392719957/.584176014` best;
  p1^5 1.319815/1.639785; line 1.48845/1.632356; line best1.286923/1.486163;
  no random P5 LP vertices. P4 valid vertices positive far above n3/n9;
  n6 R₂ min `.021955432225`, Rφ-min `.296847404346` other orbit/order;
  n21 best R₂ `.050201623218`, Rφ1.011856245252; n9 `.006290758767/
  .429682791149` unchanged. Phase33 G3 local rigorous n9 interval
  `R_J+G3∈[.006262318627346,.006262716117766]>0`, c3≥.00069581318, not
  uniform. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid min H
  +.04705074; K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926;
  c_cap retracted; Q baseline w4 vertex .159996678354<p2 .161684483225;
  p2 min sampled P2 R_J/B2.
- **Hygiene:** roots E/S absent at poll; no pycache phase43 at poll; no npy
  from me (Pod S saved `vertex_product.npy` invalid artifact, not by me).
  Pod E w4 D1 corrected; w2 highspy kModelEmpty API bug flagged; w1 invalid
  negative pseudo-inverse artifact flagged; valid products/lines only.
  No Pod T; binary npy prior flagged. **No complete proof; no corridor
  movement.**
