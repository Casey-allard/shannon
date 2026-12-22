# c7-v-w5 (Phase 54) — lead correction confirmed: corrected n9 C1 G `.409825940066` (candidate) / `.40986717` (LP exact), both BELOW Rφ `.429682791`; earlier `.45707` used wrong `−lnE[C]` direction. Pointwise g≤φ holds numerically on dense grids/local refinement (interior margin ≥1.75e−7) but **not rigorously interval-proved**. G>0 all14 tested crystals (min `.151265960332` n3 line) incl negative-R₂ D171 `.456027`/D149 `.528418`; richer b* finite margin `.416840955` on tested11. Finite-crystal conditional margins only; no universal G/M≥0 proof, no all-n Rφ positivity, no Θ proof/counterexample; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md` (7 candidates),
`scripts/build_submission.py`, `scripts/check_n9_bounds.py`,
`outputs/prior_art_phase54.txt`, `outputs/independent_n9_C1_corrected.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. Lead correction confirmed — corrected Jensen/G values

- `g(C)=α(−lnC)+β(1−C)`, candidate α=−.8025, β=2.4934.
- `G=ΣE[g(C_i)]−target=αΣE[−lnC_i]+βΣ(1−EC_i)−target
  =α(R2+target)+β(n−ΣEC_i)−target`.
- **Earlier `.45707` wrongly used `−Σln EC_i=RJ+target=1.9110895` instead of
  `ΣE[−ln C_i]=R2+target=1.9699114`** (Jensen direction).
- My independent full conditional trie on n9 C1 K `[[1,0,4,3,5,1,0,6,0],
  [0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`: D41,
  Z2.41597735261586, E[a]2.9012878582537067, target1.7084599282760002,
  EC `[.533201218661,.559679248907,.595346567130,.859303956955,
  .968896464983,1,1,1,1]`, **Elog_sum=1.969911415927482**,
  sumEC=7.516427456635836, R₂.2614514876514815, R_J.2026295731376719,
  Rφ=.429682791149131, Rfull−.0471444425205576.
  **G_candidate=.40982594006640105, margin Rφ−G=.01985685108273.**
  Matches Pod E w1/w2/w4 `.4098259400664`.
- **Pod E w3 LP-optimal two-basis** α=−.80258411,β=2.49353947,t=.40986717
  (binding n9C1); lead `.409867` is LP optimum, slightly above rounded
  candidate by4.12e−5. **Both BELOW n9 Rφ `.429682791149`**, never above.
- No inflated claim: G positive at n9C1 but G<Rφ; correct margin `.01986`.

## 1. Pointwise g≤φ — numerical evidence only, not rigorous

- Dense grids 20046/300029/200k + local refinement: **no violation**;
  equality only C=1. Breakpoint margins C=1:0; 1/2 .002697792959; 1/3
  .317981983658; 1/4 .628745585919; 1/5 .906291837162; 1/6 1.151813109950;
  1/7 1.370303043672. g(1/7)=.575607105383<ln7; g(1)=0.
- Interior refined min margin **1.754721599586e−7 at C=.9999999779875688**
  (Pod E w1); w3 min1.06686e−9 at C=.9999999999. βmax(α−.8025)≈2.49343
  at C≈.55061; candidate β below by~2.7e−5. Near1 φ~δ/2 ln(4/δ) dominates
  linear g=(α+β)δ (α+β1.6909). **NOT rigorous:** no interval/analytic proof;
  w3 explicitly dense numerical evidence only; Pod S w2 envelope script
  failed SyntaxError. Conditional feasibility; no violation found.
- Consequently Rφ≥G on tested crystals is conditional on numeric g≤φ.

## 2. G values all known crystals — positive, but < Rφ

Candidate G (w1/w2/w4 agree), all positive:
n3 line `.151265960332` (min G; min margin `.001224702622`); n6 Rphimin
`.293383055876`; n6 R2min `.288053566659`; n6 Kstar `.281680094768`; n6
leadK `.270103361736`; n9 C1 `.409825940066`; n9best `.423939782160`; n9
local `.408972851928`; n12 D141 `.532043143907`; D171 negative-R₂
`.456026973143`; D149 negative-R₂ `.528418049260`; n15 `.683309104239`;
n18 `.819651880133`; n21new `.941869083973`; n21old `.970917840464`.
**All G>0; all Rφ−G>0; G<Rφ always.** Negative-R₂ D171/D149 gain positive
G `.456/.528`.

## 3. LP objectives and richer b*

- **Pointwise worst margin LP degenerate:** g(1)=φ(1)=0 for any αβ, so min
  margin always0 at C=1; w2/w4 return α≈1,β0 (the −lnC baseline), no
  positive worst margin possible.
- Other objectives: Pod E w1 max sumG α−.933705029759,β2.665418150655,
  sumG7.513895875942; max minG14 α−.961840160394,β2.701770095038,
  t=.152490725766. w4 aggregate α−1.052492499660,β2.817792168593; w4
  minimax α1β0. w3 five-crystal minimax α−.80258411,β2.49353947,
  t=.40986717≈rounded candidate. Candidate is rounded minimax G optimum
  for that five-crystal set, not pointwise worst-margin optimum.
- **Pod S w3 b* basis {1,lnC,C,C²}:** β `[−.942052341731,−.978519908607,
  2.885712484042,−1.943660142411]`, original a0=1.943660142311,
  a1=.978519908607,a2−2.885712484042,a3−1.943660142411; **ρ=.416840954663**
  all11 known crystals, minimum n9C1; D149 margin `.607540820372`; D141perm
  `.526229924459`; n18 `.833681909326`; n21 `.943070879122`; full[1/7,1] fit
  ρ.416840855903,max violation3.38e−8 numeric; support2 ρ.416840832;
  excluding D149 identical. Stronger than R₂ on every tested crystal.
- **Limit:** any pointwise b≤φ gives M_b≤Rφ every crystal; LP is over finite
  known crystals/grid; no universal all-P_n/all-n positivity proof, no
  lower bound beyond tested, no all-n positivity proof, no Θ.

## 4. Carried/hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open; corridor unchanged. Rφ records: n21 `.998936099358` new additive,
  n18 `.859365582298`, n15 `.721743971163`, n12 `.569253308209`, n9
  `.429682791149`, n6 `.296847404346`, n3H `.152490662954`; all positive.
  R₂ positivity refuted Phase46/47 (most-negative −.098152577055 D149);
  R_J/Rfull earlier refuted. Rφ sole live positive relaxation unproved
  all-n. H u1 Rφ.15249066; B2 min H+.04705074; K2/TK only R2; B1 P2 new
  min .1703205175864; c_H=.027083737 stands; corrected mixture
  Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q baseline w4
  vertex `.159996678354`; p2 min sampled P2 R_J/B₂.
- **Hygiene:** roots absent at our poll; no pycache phase54 at poll; no npy
  from me; no Pod T. Lead correction confirmed; earlier w4 uncorrected
  EC/G values not used; only corrected w1/w2/w4 G and w3 theory; Pod S w2
  script SyntaxError; Pod S w3 b* numeric grid tolerance; w5 early
  baselines only. **No complete proof; no corridor movement.**
