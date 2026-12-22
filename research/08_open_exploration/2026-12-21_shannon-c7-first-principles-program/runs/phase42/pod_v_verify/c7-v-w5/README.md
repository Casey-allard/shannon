# c7-v-w5 (Phase 42) — P4 HiGHS vertices valid (support625) honest R₂ .904–1.04/Rφ1.118–1.225 far above n3/n9; Pod E w4 P4 values REFUTED by D1 missing u1 (claimed Rφ .412<n9 artifact; corrected1.1858); P5 no vertices (timeouts not infeasibility); no R₂/Rφ≤0; no proof/Θ; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `scripts/independent_p4_eval.py`,
`scripts/audit_p4_lp.py`, `outputs/prior_art_phase42.txt`,
`outputs/independent_p4_vertices.json`, `outputs/audit_p4_lp.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. P4 HiGHS vertices valid — honest values far above n3/n9

- **Setup:** P4 vars2401, constraints625, affine dim1776, A=R^{⊗4} nnz
  50,625, b=θ⁻⁴1. Pod S w2 **16/16 n4 attempts HiGHS status0 success**,
  A residual~1e−15…e−13, support625 generic BFS.
- **My independent evaluator (validated by matching Pod S w2 saved
  vertices to printed digits):**
  - vertex_n4_0_gaussian: support625, sum1.0000000000000573, Ares2.45e−15,
    E[a]=1.552975443377, target=.914489166271, Cfull=.195161143096,
    EC[.500619470867,.578607325649,.704482080806,.890415110813],
    **R₂=.948095114326, Rφ=1.160974094287, R_J=.790910956591,
    Rfull=.719440520557**.
  - vertex_n4_1_sparse: support625, sum1.0000000000000013, Ares6.90e−16,
    E[a]=1.464750095958, target=.862536558295, Cfull=.236041257694,
    **R₂=.904327573585, Rφ=1.118161538302, R_J=.739496757501,
    Rfull=.581212110204**.
  - All16 attempts minima: R₂ `.917125515762` (sparse_max), Rφ
    `1.127723719958` (sparse_min), R_J `.735985794852`, Rfull
    `.548970415108`; all positive. Range R₂~.904–1.04, Rφ~1.118–1.225.
    Known n4 line L[1,2,3,0] support343: R₂=.784850621874,
    Rφ=.892423554035, R_J=Rfull=.784850621874.
  - **All valid P4 vertices far above n3 H `.081251211/.152490662` and n9
    `.006290759/.429682791`. No drop/no R₂/Rφ≤0.** Pod S w1 early saved
    vertex eval failed log0 on zero-mass prefix; Pod S w2 fixed `digits_n`
    mutation; my independent evaluator confirms values.

## 1. CRITICAL: Pod E w4 P4 values invalid — D1 missing u1 factor; claimed Rφ<n9 REFUTED

- Pod E w4 reported six Gaussian P4 vertices sample0 **R₂=.215188752169,
  Rφ=.412254432700, R_J=.072396293928, E=2.951700424314,
  target=1.738146003289**, sample1 R₂=.222243306377, Rφ=.423420859754,
  R_J=.071965374525; README claimed **Rφ .412254 below n9 baseline
  .429682791**.
- **Independent rerun same objective rng seed20270805:** identical
  fun−1.1319590006659306,status0,residual1.266e−14,support625,minp0,
  sum1.0000000000000755. My independent conditional evaluator gives
  **E[a]=1.638070153959, target=.964598259281, Cfull=.180122961634,
  Eneg=1.953334755459 (matches Pod E Eneg!), R₂=.988736496178,
  Rφ=1.185802176709, R_J=.845944037936, Rfull=.749517281845.**
  Sample1 (fun−1.1205582686658784,res1.384e−15): E[a]=1.627246370244,
  target=.958224537798, Cfull=.173693602011, **R₂=.990679722612,
  Rφ=1.191857275989, R_J=.840401790760, Rfull=.792237902170.**
- **Cause:** script `D1=Amat` adjacency entries1; correct E[a] operator
  should `D1=u1*Amat` (weighted adjacency u1 on ±1). Missing factor u1
  `.554958132087`; Pod E E=2.9517 vs correct1.63807 (=2.9517·u1); target
  inflated by `.773547744009`; R₂/Rφ/R_J low by same constant. Eneg matches.
  **All six w4 P4 absolute R₂/Rφ/R_J/target/E are invalid artifacts; Rφ
  .412254 below n9 is REFUTED; corrected Rφ1.1858/1.1919 >n9; R₂~.989.**
  No drop/≤0/counterexample from w4. P5 timeouts unaffected. Pod S w2
  values independently correct.

## 2. P5 — no vertices returned; timeouts are not infeasibility

- Pod E w4 P5 two Gaussian runs: success False, status1, message
  "Time limit reached (HiGHS Status13: model_status Time limit reached;
  primal_status Infeasible)", time26.1985s/51.4151s, fun/p None.
  Solver time-limit failure is NOT P5 infeasibility.
- Pod S w2 n5 only known_line; Pod S w1 n5 empty; Pod E w2 probe no
  output; Pod S w5 early only. **Zero P5 vertices; no P5 R₂/Rφ values.**
- Known P5 line L[1,2,3,0,0] support2401,Ares2.6e−18,sum1:
  R₂=1.488450032658642, Rφ=1.632356445115662, R_J=Rfull=1.488450032659.
  Positive. No drop/counterexample/proof/Θ.

## 3. Theory/carried/hygiene

- **Dims:** W1 rank5. P4 vars2401,constraints625,dim1776,A nnz50,625,
  b=θ⁻⁴1. P5 vars16807,constraints3125,dim13682,A nnz759,375,b=θ⁻⁵1.
  Generic vertices support625/3125; known crystals support343/2401.
  Nonlinear R₂/Rφ not minimized at vertices automatically; random
  objectives sample normal cones not uniform. No vertex-min theorem.
- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P21; R₂/Rφ positive tested n4/n5/
  n6/n9/n21 incl G. P4 valid vertices R₂~.904–1.04,Rφ1.118–1.225; P5 no
  vertices; n6 R₂ min .021955432225,Rφ-min .296847404346 other orbit/order;
  n21 best R₂ .050201623218,Rφ1.011856245252; n9 `.006290758767/
  .429682791149` unchanged. Phase33 G3 local rigorous n9 interval
  `R_J+G3∈[.006262318627346,.006262716117766]>0`, c3≥.00069581318, not
  uniform. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid min H
  +.04705074; K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926;
  c_cap retracted; Q baseline w4 vertex .159996678354<p2 .161684483225;
  p2 min sampled P2 R_J/B2.
- **Hygiene:** roots E/S absent at poll; no pycache phase42 at poll; no npy
  from me (independent JSON only); Pod S saved npy in phase42 not by me.
  Pod E w4 D1 bug flagged/refuted; Pod S w1 early eval bug fixed; Pod S w2
  16/16 valid; P5 timeouts not infeasibility. No Pod T; binary npy prior
  flagged. **No complete proof; no corridor movement.**
