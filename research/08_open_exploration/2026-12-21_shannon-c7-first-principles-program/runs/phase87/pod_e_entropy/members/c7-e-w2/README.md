# Phase 87 — Pod E — member c7-e-w2 (independent deep fresh search on n9)

**HEADLINE (supersedes the pre-search snapshot): NEW n9 R_phi RECORD.**
Fresh-seed multi-strategy search from K9 found a strictly lower n9 rank-3
hitting code with **D=41**:

* RREF (validated representative):
  `[[1,0,0,5,3,0,5,6,1],[0,1,0,0,0,0,0,5,3],[0,0,1,0,0,5,3,1,4]]`
* rank 3, pivots `[0,1,2]`, **bad 0 / 342** nonzero words (mask + direct all-342
  enumeration), D=41 (RREF 3^6 enum == brute all 3^9 signed vectors),
  D weight hist `[1,0,0,2,4,4,6,14,8,2]`, D sha256
  `39e46b27a6a7c1119596be7700a7baf73dd65e3f5a8c1547ec41aea8dc784c5f`.
* Exact converged Decimal160:
  **R_phi = 0.4270261299565181565115956203554382495962722011936333328053721042167994303022618271319959511658910887294536149230296658977522311824256467372661078767730714278207**
  R2 = 0.2494375174796327912335279172393201029903145745455230372658772822532779652643425369860993013394696459
  R_J = 0.1990919538928001779856959558251869529265291228780226737012280578227531518492899447798656722157921503
  R_full = -0.0268797130249618531984234399933933345581026578381497445953721702525711887511226410592729897635297320
  HminusL = 0.8821039061113565731989426581141729635004144086324623221473335413372525194203179170425555555976551492
* Baseline K9 exact Decimal160 R_phi:
  `0.4296827911491300394628315783631082538116940130880591088119356195219645011692190931120490731475667080840597511296425072804382376998441091110319825141986538431970`
  **delta = -0.002656661192611882951235958007670004215421811894425776006563515305165070866957265980053121981675619...**
  (delta R2=-0.012013970171848335..., delta R_J=-0.003537619244868075...).
* R_phi positive, R2 positive. 10 distinct RREF keys tie at this exact
  minimum; first-found key from `w2_sa_single`:
  `[[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],[0,0,1,0,4,4,0,5,2]]`
  (identical exact R_phi/R2/R_J/R_full and D weight hist).
* Exact order DP (2^9 Boolean lattice over all 9! orders) on the new D:
  optimum R_phi is exactly the identity value (opt order
  `[0,8,7,2,3,6,5,4,1]`, Decimal equal to identity; no coordinate order lower).

## n30 propagation: **TRIGGERED**

n30 = n21 D7721 ⊕ new n9 D41: rank 10, D=7721*41=316561, R_phi additive.

* n21 audited exact R_phi witness (phase87 w5):
  `0.946897810168119208484079903856647386892399686778280027321620223752...`
* new n9 exact R_phi: `0.427026129956518156511595620355...`
* threshold for n9 to beat current n30 record:
  `0.428072101933853430298668058441...` — new n9 is below it.
* **candidate n30 R_phi = 1.373923940124637364995675524212085636488671887971913360126992327969...**
* current n30 record n15² =
  `1.374969912101972638782747962297746921391588197063639487425773986052`
* **improvement = -0.001045971977335273787072438085661...**
* old n21⊕n9-baseline was 1.3765806013172492479469... (worse than n15²).
* Independent propagation audit recommended (w3/w5); our check is exact
  Decimal additive using the independently audited n21 witness; no full
  316,561-row product D trie was rebuilt here due finalize-now instruction.
* Other n9 products do NOT beat current records: n9²=0.8540522599 > n18
  record 0.8201487036; n9³=1.2810783899 > n27 record 1.2437452145;
  n15+n9=1.1145110860 > n24 record 1.0993884731.

## What was done (all under fresh 87xxxx seeds)

Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

1. `scripts/n9_lib.py`: independent n9 rank-3 evaluator (342-bit masks,
   RREF free-column 3^6 D enum, vec/Decimal trie, 2^9 order DP).
2. `scripts/01_verify_baseline.py` (**PASS**, outputs/01_verify_baseline.json):
   K9 rank3 piv[0,1,6], bad0/342 direct+mask, D41 RREF==brute, Decimal80/120
   agree, baseline R_phi/R2/R_J/R_full exact, identity order global R_phi
   optimum (float tie with DP opt).
3. `scripts/02_exhaustive_colrepl.py`: exhaustive single-column replacements
   around K9: 9x343=3087 vectors, 172 unique RREF states, 4 ties within 1e-9,
   **0 strictly better**; best nontrivial R_phi 0.43739955725452656 D41.
4. `scripts/02b_exhaustive_pairrepl.py`: exhaustive TWO-column replacements
   around K9: 36 pairs x 171² reps, 26984 raw feasible, **21095 unique new
   states**, 410 exact ties within 1e-12, **0 strictly better**.
5. `scripts/03_local_probes.py`: exhaustive single-entry edits of K9 (162
   proposals -> 57 unique feasible states), exhaustive two-entry edits
   (12636 proposals -> 1336 unique states, 31 ties), column shears (432 ->
   78 unique), column scalings (45 -> 9 feasible = sign gauge), plus 6000
   seeded random-gauge GL(3,7) row-edit/lift/replace probes (352 unique);
   **0 strictly better**.
6. `scripts/04_search87.py`: fresh-seed deep multi-strategy search from K9
   (all moves preserve rank3/hitting; D allowed to change):
   sa single, sa wide, colsa, ils wide, evo wide, beam, pure order, struct.
   Seeds **870101..870108** (distinct prior 84xxxx/85xxxx/86xxxx blocks).
   Totals: **583,133 proposals, 310,828 exact evals, 137,125 unique-state
   evals summed**; D observed range 27..55 (13 distinct D values) in
   structural/wide workers (order worker fixed D41). Five strategies found
   the new best (sa_single, sa_wide, colsa, ils_wide, struct); evo/beam/order
   completed best=baseline. No R_phi<=0, no negative R2.
7. `scripts/05_validate_new_best.py` (**all checks PASS**,
   outputs/05_validate_new_best.json): gathered 269 distinct RREFs from all
   search archives (239 with float < 0.430), exact Decimal100 ranking -> 10
   exact-minimum ties; full independent validation of representative
   (rank3, RREF, direct hitting 342, masks, D brute 3^9 == RREF enum, D=41,
   hist, Decimal160 metrics, exact order DP, exhaustive single-column
   replacement 3087 vectors -> 172 unique states, 0 strictly lower, best
   tied), and n30 propagation.

## Per-worker search summary

| tag | strategy | seed | sec | proposals | exact evals | unique evals | best R_phi (float) | new? |
|---|---|---:|---:|---:|---:|---:|---:|---|
| w2_sa_single | sa | 870101 | 25.0 | 28986 | 24335 | 19974 | 0.42702612995651834 | YES |
| w2_sa_wide | sa_wide | 870102 | 25.0 | 49343 | 21469 | 19204 | 0.42702612995651856 | YES |
| w2_colsa | colsa | 870103 | 10.0 | 22603 | 21901 | 14228 | 0.42702612995651856 | YES |
| w2_ils_wide | ils_wide | 870104 | 10.0 | 41135 | 16400 | 13676 | 0.42702612995651834 | YES |
| w2_evo_wide | evo_wide | 870105 | 25.0 | 105153 | 44059 | 17780 | 0.4296827911491301 | no |
| w2_beam | beam | 870106 | 25.01 | 176884 | 81645 | 15084 | 0.4296827911491301 | no |
| w2_order | order | 870107 | 25.0 | 81132 | 81132 | 18938 | 0.4296827911491301 | no |
| w2_struct | struct | 870108 | 25.01 | 77897 | 19887 | 18241 | 0.42702612995651834 | YES |

Note: the first 25s wave completed; parent instructed FINALIZE NOW, so colsa/ils
were rerun at 10s after an empty-archive init bug fix; no further waves launched.
All outputs/scripts are persisted under this member directory.

## Caveats

* Finite/incomplete stochastic search is not a global proof; no all-n proof
  and no unconditional Theta claim; corridor unchanged; EOH out of scope.
* New n9 R_phi is still positive and R2 positive; no counterexample to
  positivity.
* Propagation n30 figure should be independently audited by w3/w5.
