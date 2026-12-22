# c7-v-w5 (Phase 62) — newest n12 D153v2 baseline `.5590882802896169` (R₂.33406636697896674, R_J.25179456745263495, Rfull−.1444046802902026) independently brute-validated: rank4/hitting_bad0/2400/full D153; beats Phase61 `.5642481330892415` by `.0051598528` and old D141 `.5692533082091198` by `.0101650279`, still above n9 `.429682791149`; positive Rφ/R₂, no Rφ≤0/no below n9/no negative R₂. All66 swaps/all288 edits/exact order DP/deep multi-start searches find **no genuine lower value**—only baseline ties/rounding/coarse grid offsets. Finite stochastic no global/all-n proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables (entry count **6 candidates**): `README.md`, `submission.json`,
`submission.md`, `scripts/build_submission.py`, `scripts/verify_baseline_D153v2.py`,
`outputs/prior_art_phase62.txt`, `outputs/independent_phase62_D153v2_baseline.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. Newest D153v2 baseline — independent full validation

**K RREF order0..11:** `[[1,0,0,0,2,2,0,0,0,3,0,0],
[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],
[0,0,0,1,0,4,6,5,6,0,2,0]]`.

- My independent `scripts/verify_baseline_D153v2.py` →
  `outputs/independent_phase62_D153v2_baseline.json`: **rank_F7=4 (RREF
  pivots0,1,2,3); brute all2400 nonzero F7⁴ codewords hitting_bad=0; full
  box3¹² D=153**; weight_hist `{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,
  10:32,11:14,12:2}`; Z3.241831803464918, E[a]4.029036883450887,
  target2.372549157898806, Cfull.10772813676838937.
  EC=`[.5418187041866394,.5568211828526175,.5921258261958289,
  .5506063177165665,.7801609648632548,.9749345865338874,1,
  .9688964649833945,1,1,1,1]`.
  Ephi=`[.6507251176026211,.6351617225526481,.5968850973128528,
  .6552982285825799,.31284255391912247,.03657321343061594,0,
  .04415150478798238,0,0,0,0]`; Elog=`[.6128238276187205,.5856644090493013,
  .5279673707227148,.6050922524592014,.3006364813601184,.0328000417275718,
  0,.04163114194014429,0,0,0,0]`.
  **Rφ=.5590882802896169, R₂=.33406636697896674,
  R_J=.25179456745263495, Rfull=−.1444046802902026.**
- Workers: Pod E w3 `.5590882802896195/.3340663669789712/
  RJ.25179456745263584/Rfull−.14440468029020392`; Pod S w5
  `.5590882802896164/.3340663669789663/RJ.25179456745262874/
  Rfull−.1444046802902026`; Pod E w4 `.5590882802896155`; Pod S w4
  `.5590882802896151`; Pod S w2 `.5590882802865407` (diff3.07e−12
  rounding); Pod S w1 state `.5590882802896218`; all agree within rounding.
- **Record beats Phase61 order `.5642481330892415` by `.005159852800`;
  Phase60 D153 `.5650165430524434` by `.005928262763`; old D141
  `.5692533082091198` by `.010165027920` (~1.79%). Still ABOVE n9
  `.429682791149` by `.129405489140`.** Positive Rφ/R₂; R₂ positive
  .334066 not negative; no Rφ≤0/no below n9/no negative R₂. D153v2 new
  row space/weight hist differs Phase60 D153 base (7:20 vs18, etc) though
  same D=153/Z.

## 1. Neighborhoods and exact order DP — no improvement

- **All66 swaps:** Pod S w2 best remains identity baseline
  `.5590882802865407`; min R₂ `.13442345045716` positive; signflip diff0.
  Pod E w1 swaps below0 best baseline; Pod E w2 best baseline tie; Pod E
  w4 coarse min `.559097191660` high by8.91e−6. No improvement.
- **All288 single edits:** Pod S w2 rankok288, hit123, sec.39; best edit
  `[1,11,3]` `.5590882802865402`≈baseline; greedy multi-edit empty; row
  replacements worse. Pod E w3 raw288 rank_drops0,hitting_failures165,
  feasible123; Pod E w2 rankfail0,hitfail165,feasible123,best
  `.5590882802896151` equal baseline within1.3e−15; Pod E w4 feasible123,
  rankfail0,hitfail165,coarse best high8.91e−6. Best feasible R₂
  `.330688728568` positive. No improvement/no Rφ≤0/no negative R₂.
- **Exact order DP (Pod S w2):** all12! min_sumEphi
  `2.9316374381860992` at order[0,1,2,3,4,7,5,6,8,9,10,11],
  Rφ.5590882802865407 vs identity sum2.9316374381884285,Rφ.5590882802896164
  diff2.3e−12 rounding = tied identity optimal. min_sumEneg
  order[0,9,3,4,1,11,2,5,6,7,8,10],R₂.0637359215686839,Rφ.6807799100733032
  positive (higher Rφ). 1200 random perms/2500 anneal none. Pod E w1
  orderSA12 restarts×2500=37297 evals best identity baseline.

## 2. Deep multi-start searches — no genuine lower value

- **Pod E w1 complete 35.04s:** best overall baseline
  `.5590882802896151`, improvement0.0, below False; 66 swaps; 288 edits
  rankfail0,hitfail165,feasible123 unique123; orderSA12×2500=37297 evals;
  2 subspace chains, 5060 proposals, 1506 hits, 1401 unique spaces incl
  baseline, refined top6.
- **Pod E w2 complete 46.85s:** baseline `.5590882802896164`,
  R₂.3340663669789663; 66 swaps best baseline; 288 edits rankfail0,
  hitfail165, feasible123, best `.5590882802896151`~baseline; orderSA8×140
  baseline; general SA/evolution30 restarts/gen30,1364 unique spaces+1074
  unique orders,3150 attempts,1240 hitting-feasible; best baseline,
  below_baseline False, any_Rφ≤0 False.
- **Pod E w4 complete 42.1s:** exact baseline `.5590882802896155`;
  swaps/edits coarse min `.559097191660` high8.91e−6; hill steps0; SA8×120;
  evo59 gens,pop28,proposals3418,rankfail249,hitfail2012,evaluated2229,
  cache322; best grid coarse high artifact, exact baseline.
- **Pod S w4:** 573 tested/valid,552 unique,30.1s; best
  `.5590882802896151` delta−1.33e−15 rounding, below False; best R₂
  `.0132830642852957` old D171,Rφ.638258822395 positive (known old witness,
  not new negative; prior −.0981526); Rφ≤0 False.
- **Pod S w1 deep at poll:** proposals66000, valid7938, unique7756,
  107.23s, chain12, step1175, archive400, complete False; globalbest
  baseline `.5590882802896218` diff5e−15; no lower; w5 semi-audit flagged
  partial. Root S headline no genuine lower; Pod E root no improvement.
- **Finite stochastic/local searches are not global n12/order minimum proof;
  no all-n proof/counterexample/Θ.**

## 3. Theory, records, carried/hygiene

- D153v2 new row space vs Phase60 D153 base: same D=153/Z but different
  weight hist; D alone not unique descriptor. EC/Elog/Ephi concentrated
  levels1–6,8; separating prefixes none injective size4/5,size6=45,
  size7=189,size8=246; injective6-prefix trailing deterministic target.
  Order DP tied identity; deep searches no lower. Global n12 minimum
  unproved; no all-n/no Θ.
- **Records:** n12 newest Rφ `.5590882802896164–.6169`; n9 `.429682791149`
  lower; n6 `.296847404346`; n3H `.152490662954`; n15 `.721743971163`; n18
  `.859365582298`; n21 absolute `.9989360993582488`; all positive. R₂
  positivity refuted Phase46/47 (most-negative −.098152577055 D149); new
  record R₂ positive. Rφ sole live relaxation all-n unproved. α(C7⁴)
  authority only `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33,
  α(Q_H²)=21; θ(Q),θ-tightness,Θ(C7) open; corridor unchanged. c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap
  retracted; Q baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂.
- **Hygiene:** roots E/S present; no pycache phase62 at poll; no npy from me;
  no Pod T. Independent baseline audit matches workers; rounding differences
  ≤3.07e−12 flagged; Pod E w4 coarse grid high8.91e−6 flagged; Pod S w1 deep
  partial flagged; root E says w1 deep complete (Pod E w1) vs Pod S w1 deep
  separate partial—noted. **No complete proof; no corridor movement.**
