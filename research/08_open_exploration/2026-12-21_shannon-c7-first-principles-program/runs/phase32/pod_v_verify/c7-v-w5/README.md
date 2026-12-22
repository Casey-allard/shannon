# c7-v-w5 (Phase 32) — L=ln3 envelope short by .000944 (c_env −.0001049); support refinements fail; 3-moment positive certificate invalid (dual slack negative); alpha record

**No complete proof or R2/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase32.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. L=ln3 support-sharpened envelope — fails n9 positive certificate by .000944

- **Support bound valid:** q_i support≤3 ⇒ `C_i=Σq_i²∈[1/3,1]`,
  `Y_i=−lnC_i∈[0,L=ln3=1.0986122886681]`; `g_i=E[Y]+ln E[e^{-Y}]≥0`,
  `R2=RJ+Σg`.
- **Baseline moments:** EC `[.650216816902,.819798773254,.610892988374,
  .818746807189,1,.735823056298,1,1,1]`; μ=`[.430449407248,.201015804015,
  .510114940819,.200706920045,0,.313551501677,0,0,0]`; var(Y)=
  `[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0]`.
  Actual gaps `[0,.002319436706,.017281463891,.000726528389,0,
  .006785899881,0,0,0]`; sum `.0271133288668353`; RJ=−.020822570099732;
  R2=.006290758767103.
- **Sharp G formula:** `G(μ,v)=ln[(d²e^{v/d}+v e^{-d})/(d²+v)]`, d=L−μ,
  two-point extremizer `{a=μ−v/d,L}`. With **L=ln3**, G levels
  `[0,.001819287419,.012555848653,.000552130479,0,.004951196315,0,0,0]`;
  **ΣG=.01987846286594698** (root .01987846 confirmed; w1–w4 agree; my
  independent level1 `.001819287419359`). `RJ+ΣG=−.0009441072337848<0`;
  shortfall to zero **.000944107233785**; **c_env=(ΣG+RJ)/9=
  −.000104900803754 negative**. L=ln3 mean+variance envelope still cannot
  certify R2≥0 at n9.
- **13 crystals (w4):** only n9best `RJ+G=−.00094411` negative; positive:
  n9 K6+line +.25855456, n9 K*+line +.10178141, n6 K +.17730335,
  n6 K* +.02053020, n9 3lines +.24375363, n12 K*+K* +.04106039,
  n12 K6+K6 +.35460670, n12 K6+K* +.19783355, n15 K*+n9best +.01958609,
  n15 K6+n9best +.17635924, n15 K*+K*+line +.12231161, H n3 +.08125121.
  No R2/Rφ counterexample.

## 1. Support refinements do not close the gap

- Baseline **max support per level** `[3,3,3,3,1,3,1,1,1]`; support masses:
  l1 all3; l2 0/.207041/.792959; l3 .100206/.171278/.728516;
  l4 0/.464006/.535994; l5 all1; l6 .100206/.145621/.754173; l7–9 all1.
  No level maxsupport2-only. `L_i=ln(max_support_i)` gives L=ln3 at random
  levels, 0 at deterministic ⇒ **same ΣG .019878462865947, same shortfall
  .000944107**.
- Support-class mixture envelope: sumG_class `1.72016552398e−05`,
  RJ+G=−.0208053684445 far worse. Random n6 647-crystal scan:
  `positive_shortfall_count=0`, worst L3 shortfall `−.0161861693629`,
  support `−.018678`; no closure.

## 2. 3-moment G3 claim — numerically invalid certificate

- Pod S w2 raw G3 levels: l1 `.002319523369806786`, l2 `.017264810756418836`,
  l3 `.000726606510193156`, l5 `.006774438250302606`;
  **ΣG3=.027085378886721384**; would give `RJ+ΣG3=+.0062628088>0`.
  Pod S w5 recompute ΣG3=.027085146353011236, RJ+G=+.006262576253,
  cenv3=+.000695841806, `pass test True`.
- **But G3 is NOT a verified lower bound:** w2 G3>**actual** gap at l1
  (.00231952337>.002319436706) and l3 (.00072660651>.000726528389);
  `dual_min_f_minus_q_dense` negative l1 −7.834e−8, l2 −4.026e−8,
  l3 −9.956e−8, l5 −9.911e−8 — dual polynomial violates e^{-y} somewhere.
  w5 recompute likewise G3>actual at l1 (.002319438932>.002319436706);
  negative slack l1 −1.045e−8, l2 −3.354e−8, l3 −1.178e−8,
  l5 −8.785e−9; its "pass" ignores negative dual slack. Primal moment
  residual ~3e−15 but dual violation ~1e−8 and no interval/error control;
  total sum below actual by only 2.8e−5 while levels exceed actual.
  **Claimed positive R2/certificate NOT VALID.** No counterexample to R2
  positivity either; actual R2=.006290758767>0.
- Pod S w1_moments_crystals baseline is broken: reports D_size1, EC=1, RJ=0,
  H−L=−4.9556 and `baseline_validation all_match False` ECmaxdiff .3891,
  mu .5101, var .029922, k3 .0129276; discard. Pod S w4 atomic envelope
  valid; w5 3moment pass invalid. No valid higher-moment certificate.

## 3. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P15; R2/Rφ positive tested incl n15;
  L=ln3 envelope fails positive c at n9; actual H−L positive. H u1 Rφ
  .15249066,R2=RJ=Rfull .08125121; B2 valid min H+.04705074; K2/TK only R2;
  B1 P2 new min .1703205175864; c_H=.027083737 stands; corrected mixture
  Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q baseline w4
  vertex .159996678354<p2 .161684483225; p2 min sampled P2 R_J/B2.
- **Hygiene:** Pod S w1 moments invalid, w5 G3 negative slack invalid pass,
  w2 G3 dual negative; w4 support scan/13 crystals valid; Pod E w1–w4
  agree; roots absent poll; no Pod T; binary npys prior flagged; no npy
  from me; no pycache. **No complete proof; no corridor movement.**
