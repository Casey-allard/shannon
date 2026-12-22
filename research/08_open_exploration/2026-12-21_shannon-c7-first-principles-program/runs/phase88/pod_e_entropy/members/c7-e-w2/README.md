# Phase 88 — Pod E — member c7-e-w2 (independent verification + exhaustive local probes + fresh search)

Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All work is under `runs/phase88/pod_e_entropy/members/c7-e-w2/`. Corridor unchanged; no all-n proof; EOH out of scope.

## HEADLINE — independent exact audit PASS of w1's order-optimized n9 candidate

Peer w1's identity-order candidate (RREF rank3 piv `[0,1,4]`, D=47):
`K = [[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]`
is independently verified: rank 3, pivots `[0,1,4]`, hitting **bad 0 / 342**
(direct all-342 enumeration and 342-bit masks agree), D=47 (RREF free-column
enumeration and direct all-3^9 signed-vector brute force give the same D set),
weight histogram `{0:1,3:2,4:2,5:4,6:10,7:18,8:10}`,
`R_phi = 0.424673436802961885716771661069982422585017638194077252719538...`.

My independent exact 2^9 Boolean-lattice order DP on this D set (all 9! orders)
confirms a strictly lower coordinate order and reproduces the reported
**order-optimized K (RREF, piv `[0,2,4]`, rank3, D47)**:

```
K_opt = [[1,4,0,5,0,6,1,6,4],
         [0,0,1,0,0,1,0,3,5],
         [0,0,0,0,1,4,2,4,6]]      sha16 f6cf1b9ffa37d333
```

Exact converged Decimal (prec 180; stable far beyond):
* **R_phi = 0.418965287216710978404973951786552010057955954587119094621847036944813251045241393729518323535792169556815964342266626769591495350733069489255808788898049106552344504466129749071720**
* R2   = 0.142756565792351010563480208229452186371470107371155175553098363473258025839189471211336794765867167157510562805809667441734163672150491761232161190034625067263540249199930798506200
* R_J  = 0.087209453713094078247523074262141225693021026016349813633499703565543608031975857543079780378336056129867669007927145162850278710742710034171662882924359700426917832925706016153851
* R_full = −0.124523242835678548741501465833916270703942189786336993863466553583775536551653144419753712024679331286530385835473409869360185594025481934311955235597521179464607153759163283622660
* HminusL = 0.882103906111356573198942658114172963500414408632462322147333541337252519420317917042555555597655149169788595826671255152689748311711120451653604246621466395618100817241286489441821

Checks: rank3, RREF, pivots `[0,2,4]`, hitting bad0/342 (direct + mask),
D_enum set == D_brute (3^9) set, D=47, hist, float vs Decimal,
and two distinct optimal-order materialisations (parent order
`[0,2,1,3,4,5,6,7,8]` and my DP minimiser `[0,2,1,3,8,7,6,5,4]`, RREF
`6a5364138b3c7b72`) give **exactly equal** Decimal R_phi.
D deltas: opt − Phase87 D41 record (.4270261299565181565...) =
**−0.0080608427398071781066216685688862395383...**; opt − w1 identity =
**−0.0057081495862509073117977092834304125270...**. R_phi > 0, R2 > 0.

### n30 propagation (exact additive witness; full Cartesian product audit pending w3/w5)

`n30 = n21 D7721 ⊕ K_opt(n9 D47)`, rank 10, D = 7721×47 = 362887.
With audited n21 D7721 witness `R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624055208973637589...`:

* **candidate n30 R_phi = 1.365863097384830186889053855643199396950355641365399121943467260697275656566138757488422191038206041790440646010846906483481821452148647024279866121456878961727278524993027741131454**
* current n30 record n15² = 1.374969912101972638782747962297746921391588197063639487425773986052... → **delta −0.009106814717142451893694106654547524441...**
* beats Phase87 n30 record (n21⊕D41, 1.3739239401246373649956...) by **−0.008060842739807178106621668568886239538...**
* w1 identity D47 gives n30 = 1.3715712469710810942008515649266298094774... (delta vs n15² −0.00339866513089154458...).
* threshold n9 R_phi to beat current n30 record via n21: `0.428072101933853430298668058444...`.

## What was done (fresh seeds 880101..880104, 880301)

1. `scripts/01_verify_baseline.py` (**PASS 36/36**, `outputs/01_verify_baseline.json`):
   independent exact verification of the Phase87 new n9 record baseline
   `K=[[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],[0,0,1,0,4,4,0,5,2]]`
   (sha16 `4d73b4b942934bd8`): rank3, piv `[0,1,2]`, hitting bad0/342 direct+mask,
   D=41 enum == brute 3^9, hist `{0:1,3:2,4:4,5:4,6:6,7:14,8:8,9:2}`,
   float/Decimal100/180 metrics, order DP identity optimum with 756 optimal
   orders. **Precision-tail note:** w5's "180" stability strings differ in the
   last ~2 fractional digits (`...55020`) from the higher-precision phase87 w5
   propagation reference (`...550181818...`); my prec-220 Decimal agrees with
   that high-precision reference to 201 fractional digits and rounds at 180
   fractional digits to `...550182`. All digits through 175+ are identical.
2. `scripts/02_exhaustive_colrepl.py` (`outputs/02_exhaustive_colrepl.json`):
   * exhaustive single-column replacements around Phase87 record: 9×343=3087
     raw vectors → 430 feasible hitting → 206 unique new keys; **0 lower**,
     4 float ties within 1e-12 (exact-tie Decimal deltas 0); best = baseline.
   * exhaustive two-column replacements: 36 pairs ×171² = 1,052,676 raw rep
     pairs → 28,872 feasible hitting pairs → **23,914 unique new keys**;
     **0 lower**, 486 float ties; best = baseline .42702612995651834.
3. `scripts/03_local_probes.py` (`outputs/03_local_probes.json`, seed 880301):
   around Phase87 record: 162 single-entry edits (65 hitting rank3, 59 unique),
   12,636 two-entry edits (2012 hitting, 1487 unique), 432 column shears
   (186 hitting, 84 unique), 45/54 column scalings (9 hitting, 1 unique),
   36 swaps, and **30,000 fresh random-gauge GL(3,7) structural probes**
   (single/two-entry, sparse row lift, row replace; 1964 hitting rank3, 1890
   unique keys). All **0 strictly lower**; best nontrivial ties the baseline
   exactly (Decimal delta 0E-129).
4. `scripts/04_validate_peer_best.py` (**PASS 17/17**,
   `outputs/04_validate_peer_best.json`): exact audit of w1 identity candidate
   and order-optimal materialised K_opt, both order conventions, exhaustive
   single-column sweep around K_opt (3087 raw → 286 feasible → 135 unique keys,
   **0 lower**, 0 ties; best nontrivial .4372242859), and exact n30 propagation
   via n21 D7721.
5. `scripts/05_search88.py` (adapted from phase87 w2; fresh seeds
   **880101..880104**, 15 s each): 4 quick fresh multi-strategy workers started
   from K_opt: `sa wide`, `colsa`, `ils wide`, `struct`; **165,428 proposals,
   68,843 exact feasible evals, 53,699 unique-state evals**, D observed 27..55,
   accepted 1030/1139/2101/1921. Every worker's best = the starting K_opt
   .4189652872167111; **no lower found**. (Deep multi-minute wave was not
   launched: pod lead sent FINALIZE NOW; this is a 60 worker-second wave + all
   exhaustive probes.)
6. `scripts/06_pair_gauge_around_order_optimal.py`
   (`outputs/06_pair_gauge_around_order_optimal.json`):
   * exhaustive two-column replacements around K_opt: 1,052,676 raw rep pairs
     → 17,660 feasible → **16,643 unique new keys**; **0 lower**, 11 float
     ties; best = K_opt.
   * fresh random-gauge GL(3,7) structural probes around K_opt: 30,000
     proposals (seed 880301) → 1,212 unique new keys; **0 lower**, 58 float
     ties; best nontrivial exact tie K_opt .4189652872.

## Best found by this member

* No state strictly below the order-optimal K_opt
  `.418965287216710978404973951786552010057955954587...` was found.
* Around the Phase87 D41 record `.4270261299565181565...`: exhaustive
  1- and 2-column replacement (23,914 + 206 new keys), all entry/shear/swap
  probes and 30,000 random-gauge probes found **none lower**. Around K_opt
  its own exhaustive 1-/2-column neighbourhood (135 + 16,643 new keys) and
  30,000 random-gauge probes also found none lower.
* Best value is therefore w1's order-optimized D47 K_opt (audited here);
  best fresh search value = same K_opt.

## Caveats
* Finite/exhaustive-local + short stochastic search is not a global proof.
* n30 propagation is exact Decimal additive using the audited n21 D7721
  witness; w5/w3 independent full-product audit recommended.
* K_opt closes the peer candidate; independent audit by w5 requested.

## Outputs / scripts index
| file | purpose |
|---|---|
| `scripts/n9_lib88.py` | independent n9 rank-3 evaluator (new baseline; D enum, brute D, Decimal trie, order DP, D helpers) |
| `scripts/01_verify_baseline.py` | baseline exact verification 36/36 PASS |
| `scripts/02_exhaustive_colrepl.py` | 1- and 2-column exhaustive sweeps around record |
| `scripts/03_local_probes.py` | exhaustive entry/shear/scale/swap + 30k random-gauge probes |
| `scripts/04_validate_peer_best.py` | peer identity + order-optimal K_opt audit + n30 propagation 17/17 PASS |
| `scripts/05_search88.py` | adapted fresh search engine |
| `scripts/06_pair_gauge_around_order_optimal.py` | pair sweep + 30k random-gauge around K_opt |
| `outputs/01_verify_baseline.{json,log}` | baseline evidence |
| `outputs/02_exhaustive_colrepl.json` | full single/pair sweep evidence |
| `outputs/03_local_probes.json` | local probe evidence |
| `outputs/04_validate_peer_best.{json,log}` | peer/K_opt/n30 exact evidence |
| `outputs/04_search_w2b_*.json`, `outputs/04_w2b_*.log` | fresh search workers |
| `outputs/06_pair_gauge_around_order_optimal.json`, `outputs/06_pair_gauge.log` | K_opt pair+gauge evidence |
| `outputs/start_order_optimal.json` | start state used for fresh workers |
| `submission.json` | machine-readable summary |
