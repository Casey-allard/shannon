# Phase 94 - Pod E - member c7-e-w2

Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All work under `runs/phase94/pod_e_entropy/members/c7-e-w2/`. Fresh seeds new94xxxx.

## HEADLINE - NEW n30 RECORD independently validated (w1 candidate); propagation to 26 lengths

* **New n30 best** `K_new = [[U,K21],[K9,0]]` (B-first order; cols 0..8 = n9 coords y,
  cols 9..29 = n21 coords x), `U[:,5] = -t*`, `t*=(0,0,3,0,0,6,0)`.
  Rows identical to w1 `outputs/03_candidate_new_best.json::candidate_rows`.
* Independent validation: **28/28 PASS** (`outputs/05_validate_new_best.json`):
  rank **10**, pivots `[0,2,4,5,9,10,11,12,13,20]`;
  `D = 355543` distinct rows, `K_new D^T = 0`; built independently from factor cosets:
  `y5=0` (11 rows of D9) -> D21 (7721), `y5=+-1` (18+18 rows) -> coset21(+-t*) (7517 each);
  `11*7721 + 36*7517 = 355543`; weight histogram matches.
  **Full DIRECT hitting scan bad 0 / 282,475,248** (38 s, 8 workers).
* Exact Decimal (coset-trie additive formula, prec180):
  `R_phi = 1.365633219567450054111526131447831309342704772765494516826427521211847346856622356155473839333801520500956160997826710034360495316550503081027156670262269426446134445777377070509066806623752177343132143617632710173648620`
  `Delta vs baseline = 0.00022987781738013277752772419536808760765086859990460511703973948542830970951640`
  `R2 = 0.7568640988301635113502409493425987147244860216052365370510723627274374387982502538026121863736001880849609150297885478868457339941649387737343283479683382376382779836318974912796744521508089260620249621096480666327502659` (> 0)
  `R_J = 0.506492382140259958033035012100700575704290873026267953875462735913630180935376270173229726814765456304540262753677371467603801952055093508892577844029711756616275462161430098302608518192264453060431825847676571571707173`
  `R_full = -0.690798414387365405246758712618628888789039394333067747372178029583354882959396116295224020281332483010894576990063270413053739506589462630376639616481012548276230099848304474973600496992847050822920071040958778254624740`
  `Ea = 10.73988975753990923133718956446634500595874818305910676052326893915326943031040398039005989481938704968528212119481003384887948615230030204372717555526368288704867190304792142987939354313236996079881489670781842438536469`, `Z = 18.92239902041132303014853349940095956890505526242466870220122994167269666375897730043855943111757158975107361681135151052330561306487615630195049201043997443002992342454736545945384911719133707174245583867300538363248293`, `C_full = 0.003575961979598349840146957899179031230722081032943172154081568103802341349792131319857804606982338748894816007613605429579858463890669386223583082839187278889878093881363834377130080515694991584243111982191270837643134753`
* Direct float C trie over all 355543 rows: `R_phi 1.3656332195772753`,
  `R2 0.7568640988358473`; coset-additive formula `R_phi 1.3656332195672256`
  (diff 1.0e-11); exact Decimal `1.365633219567450054...`; w1 additive_float
  `1.3656332195674619` agrees to 1.2e-14.
* Coset mechanism: `R21(t*) = 0.9463024739082153692898300171208804309262...`
  `< R21(0) = 0.946897810168119208484...`; coset R2 `0.6308457233504686... > 0`.

## Baseline audit (36/36 PASS, `outputs/01_verify_baseline.json`)

K30 = blockdiag(K21 D7721 rank7 piv[0,1,2,3,4,7,11], KORDER n9 D47 rank3 piv[0,2,4]):
rank10, RREF self, piv `[0,1,2,3,4,7,11,21,23,25]`, `D30=362887=7721*47`,
D30 lex digest `b804b2de81b56d5147dc3bc70998f31a31d03e47309c2d2e4f9304027168ea71`
(matches w5/brief), weight hist convolution, D21 MITM (10|11) set-equal,
`D21 lex digest a2c86ba19b091cc5850fce7c3ebefb3672e0c75a17382a9ea8b7b39d3e007ec2`.
Hitting full direct: n21 bad 0/823542, n9 bad 0/342, n30 bad 0/282475248.
Exact Decimal baseline R_phi:
`1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774113145351539472006043450955536175362`
(brief token matches first 177 chars; remaining token tail is a working-precision
artifact, cf phase92/93 w5). R2 `0.74633557298904251316943523856821236773962419485877234394266931589585567224557011` > 0.

## n21 coset search for lower targets (`outputs/06_*`)

* Exhaustive all targets of Hamming weight 0..3 (8359 targets): minimum = t* and -t*
  (size 7517, float R 0.9463024739079753), `n_below_tstar=0`; next best target
  `1.0027838771915976` > baseline 0.9468978101679006.
* Fresh-seed SA over all F7^7 targets: seeds 941101..941108, 90 s, **19,338 evals**,
  best = t*, `improved_on_tstar=False`.
* Conclusion: no lower coset target than t* found; no lower candidate noted.

## Factor searches - no lower n21 or n9

* **n9** (`outputs/02_n9_*`): structural exhaustive single-column 286 feasible canon,
  single-entry 162, two-entry 12636, shear 432, scaling 45 -> 0 lower, best baseline
  0.41896528721670934. Two-column over per-column feasible products: 30,308 proposals,
  6,272 valid -> 0 lower. Three-column over products: 1,514,136 proposals, 52,160 valid
  evals -> 0 lower. Fresh-seed SA 8 workers seeds 940211..940218, 60 s, **350,398 evals**
  -> 0 below baseline.
* **n21** (`outputs/03_n21_struct.json`, `outputs/00_feasibility_counts.log`):
  exact feasible single-column canonical replacement total **1,014,380** across 21
  columns (sizes [2058, 33614, 588, 67228, 4, 67228, 67228, 98, 28, 4, 392, 235298, 2, 28, 33614, 14, 235298, 235298, 686, 33614, 2058]).
  Exhaustive sweep: 9,467 proposals, 7,638 evals valid -> **0 lower**, 66 ties, best
  baseline 0.9468978101679006; includes all 882 single-entry edits, 2,520 shears,
  105 scalings, and exhaustive single-column replacements for all 12 low-count columns
  ([[0, 2058], [2, 588], [4, 4], [7, 98], [8, 28], [9, 4], [10, 392], [12, 2], [13, 28], [15, 14], [18, 686], [20, 2058]]).
  Not completed at FINALIZE: sampling of large feasible columns (~1.008M vectors),
  n21 SA/ILS/beam/evolution waves.

## F1/F2 mixing reduction and new-best interpretation (`scripts/mix94.py`)

* Hitting/Fourier identity: cosets of K21 and K9 have equal u^wt mass
  (Z9 coset rel spread 9.19e-16).
* F1 `[[K21,0],[W,K9]]` in natural A-then-B order:
  `R_phi(W)=R_phi21+sum_s P_W(s) R_phi9(s)`. Complete n9 coset spectrum (343 syndromes):
  unique minimum at s=0 `0.41896528721670934`, second `0.49164382229636`,
  max `0.86179073070993`. Hence every non-gauge F1 W is strictly worse than baseline;
  formula vs direct C trie verified on zero/col5/col13/dense W (diff <=1e-11).
* F2 `[[K21,U],[0,K9]]` in **B-first** order:
  `R_phi(U)=R_phi9+sum_{y in D9} p9(y) R21(-U y)`; verified vs direct B-first
  trie on zero/single/dense U (diff <=2.5e-11). The new best is exactly F2 with
  `U[:,5]=-t*`; it is the first improvement over the baseline n30.
* F2 natural A-first order has no product reduction; direct natural-order samples
  were not completed before FINALIZE.

## Propagation of Delta (exact additive DP, `outputs/07_propagation.json`)

Delta = 0.00022987781738013277752772419536808760765086859990460511703973948542830970951640.
`R_phi` additive for direct sums; valid compositions include `n30_new (+) k*n21`
and products of `n30_new`.

* **Improved lengths <= 300** (26): `[30, 48, 51, 69, 72, 90, 93, 111, 114, 132, 135, 153, 156, 174, 177, 195, 198, 216, 219, 237, 240, 258, 261, 279, 282, 300]`;
  every one lowers by exactly Delta.
* n48 new = `2.18578192322747821996929402102121218748911250754504156427287613074202768750404525`
* n51 new = `2.31253102973556926259560603530447869623510445954377454414804774496430975237751972`
* Periodic `n30_new (+) k*n21`: `R = R30_new + k*R21`; lowers by Delta for all k>=0
  (k=1 is n51=2.31253102973556926259560603530447869623..., k=2 is n72
  3.2594288399036884710796859391...).
* Unchanged records: n42 (old 1.8937956203 < n30'+n12 1.9247215),
  n45 (2.0462862833 < n30'+n15 2.0531182), n54 (2.4528839006 < n30'+n24 2.4650217),
  n57 (2.5812805764 < n30'+n27 2.6047472),
  n60 (2.7139443240 < n30'^2 2.7312664391), and n24,n27,n33,n36,n39,n63.
* Full table of 26 improved lengths with compositions and Decimal80 values in JSON.

## Scripts / outputs

* `scripts/01_verify_baseline.py`, `scripts/hitter.py` - baseline 36/36 audit + parallel direct hitting.
* `scripts/lib94.py`, `scripts/codes94.py`, `scripts/solver94.py` - D7721/K9 constants,
  MITM DEngine, C-trie wrapper, general hitting-feasibility solver.
* `scripts/02_n9_search.py` - n9 exhaustive structural/two-col/tri-col + SA; outputs `02_n9_*`.
* `scripts/03_n21_search.py` - n21 exhaustive struct + sample/SA/ILS/beam/evolution modes;
  outputs `03_n21_struct.json` (other modes not run before FINALIZE).
* `scripts/mix94.py`, `scripts/04_n30_mix.py` - F1/F2 evaluators and waves (theorem/cosets/
  f1wave/f2exh/f2random/f2natural modes; only mix94.py checks run inline, f2exh stopped
  at FINALIZE).
* `scripts/05_validate_candidate.py` - 28/28 new-best validation, Decimal180/220 convention.
* `scripts/06_coset_search.py` - lowweight exhaustive + SA target search.
* `scripts/07_propagation.py`, `scripts/08_finalize.py` - propagation and final roll-up.
* `outputs/01_verify_baseline.*`, `02_n9_*`, `03_n21_struct.*`, `04_f2exh.log` (stopped),
  `05_validate_new_best.*`, `06_coset_*`, `07_propagation.json`, `08_final_summary.json`.

## Honest limitations

Finite/local/stochastic searches only; no global optimality proof for n21/n9/n30; no
all-n proof; no unconditional Theta; corridor unchanged; EOH out of scope. FINALIZE
arrived during remaining waves: exhaustive F2 single/two-entry sweep, n21
sampled/SA/ILS/beam/evolution, F1 waves and direct natural-order F2 samples were
stopped/not completed. Decimal symmetry of +t*/-t* differs by 3e-209 from rounding
order (tolerance check 1e-170 passes); exact Rphi computed fresh.
