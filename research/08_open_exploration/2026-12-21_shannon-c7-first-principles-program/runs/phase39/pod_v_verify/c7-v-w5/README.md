# c7-v-w5 (Phase 39) — no valid general 7D hitting K delivered (w4 crash/retry, Pod S residual222); cover theory expected U703.067 not233; known n21 baselines positive; no R₂/Rφ≤0/drop; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase39.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. General 7D hitting construction — no valid K delivered at poll

- **Pod E w4 crashed** `AttributeError: 'NoneType' object has no attribute 'T'`
  at line83 `K=C.T` because `build_cover()` returned None; initial log
  `points (823542,7)` plus traceback; retry log only `points (823542,7)`, no
  K/JSON/values. No general K accepted.
- **Pod E w2** output dir empty (scripts `00_test_greedy.py`,
  `01_general_n21_search.py` only); **Pod E w1** no new Phase39 general K
  JSON (old outputs only). Pod E w5 report `PASS` covers only n9 baseline +
  inventory/claims audit and itself records w2 empty, w1 no new general K,
  w4 crash.
- **Pod S w4 greedy cover** systematic I7+14 columns: `bad_set_size=78124`,
  history uncovered decreasing 53124→…; `local_best_residual=222` uncovered
  after local repair, `local_columns` 14 (not21), not hitting; wall9.85.
  Note "Random greedy may not reach zero; known hitting K21 evaluated
  separately in Phase36/38."
- Pod S w1 general_covers only script at poll; Pod S w3 general theory only;
  Pod S w5 early `pass:false`, `audit_complete:false`; roots E/S absent poll.
- **Thus no valid general/random/greedy 7D hitting K≤F7²¹ was constructed or
  evaluated by workers at poll; no general K R₂/Rφ values, no drop below n9,
  no R₂/Rφ≤0, no counterexample.** No proof general K cannot improve; no
  all-n proof; no Θ.

## 1. Cover theory — arithmetic correction to brief

- `K` dim7 hitting `{3,4}`: 21 columns ℓ_i∈(F7⁷)*; **42 affine hyperplanes**
  `{ℓ_i=3},{ℓ_i=4}` in K=F7⁷ cover all **823542 nonzero vectors**
  (PG(6,7)137257 points). Each size7⁶=117649; incidences
  `42×117649=4,941,258`; average multiplicity `6.00000728560292`.
  q_cover=2/7, q_uncovered=5/7.
- For a fixed nonzero vector with 21 iid columns: uncovered probability
  **`(5/7)^21=.0008537117341039423`**, covered **`.999146288265896`** (not
  .9997). Expected uncovered **`U=823542·(5/7)^21=703.0674689274289`** (not
  brief/lead 233; lead's `.000283` was wrong).
- Independent-vector Poisson heuristic `P(U=0)≈e^{-703.07}~10^{-305.34}`;
  union bound `P(U≥1)≤703.07` useless. `E[U]<1` needs
  `m*=ln823542/ln(7/5)=40.48289382` columns ~2×21. Correlations/algebraic
  structure can raise hitting probability (n9 empirical ~2e−4 vs independent
  heuristic), so heuristic is not a rigorous lower bound. Greedy covers
  ~2/7 per column; 21 columns avg multiplicity6; repair/local search needed.
  GL(7,7) row ops unchanged; column perms hitting-preserve but R₂/Rφ
  order-dependent; triangular shears/diagonal blocks hitting; general moves
  need full823542 test. No obstruction; no proof general improves.

## 2. Known n21/n9 baselines retained (all positive)

- n9best D39: R₂ .006290758767102833, Rφ .5164315747890063,
  R_J −.02082257009973043, Rfull .003175784868794329.
- n21 direct AB D4563: R₂ .09383272862286, Rφ 1.18535381253169.
- n21 direct C/D D4719: R₂ .05020162321796, Rφ 1.171275675179,
  R_J C −.015467806188 / D −.029714103487, Rfull .099518007026.
- seven_lines D2187: R₂=R_J=Rfull .568758477621, Rφ 1.067434640676.
- Phase36 shear baseline n6bestR2⊕n9bestR2⊕line: best R₂ .121268174000908,
  Rφ 1.157844119309, D4563 (from Phase36 w2, not re-evaluated now).
- Known n21 min R₂ synthesis36 `.050201623218` at n12bestR2⊕n9bestR2;
  min Rφ `1.011856245252` at 2×n9Rphimin⊕line. All positive; none below n9.

## 3. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P21; R₂/Rφ positive tested incl n21;
  n9 minima `.006290758767/.429682791149` unchanged. Phase33 G3 local
  rigorous n9 interval `R_J+G3∈[.006262318627346,.006262716117766]>0`,
  c3≥.00069581318, not uniform. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121;
  B2 valid min H+.04705074; K2/TK only R2; B1 P2 new min .1703205175864;
  c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex .159996678354
  <p2 .161684483225; p2 min sampled P2 R_J/B2.
- **Hygiene:** no pycache in phase39 at poll; no npy from me; w4 crash/retry
  no K; w2 empty; w1 no new general K; Pod S greedy residual222; Pod S w5
  early passfalse; Pod E w5 PASS only baseline/inventory audit; roots absent
  at poll; no Pod T; binary npys prior flagged. **No complete proof; no
  corridor movement.**
