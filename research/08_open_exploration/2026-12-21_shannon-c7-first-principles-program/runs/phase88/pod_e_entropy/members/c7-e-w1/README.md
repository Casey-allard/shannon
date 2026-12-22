# c7-e-w1 (p88-w1) — Phase 88: NEW n9 R_phi record 0.4189652872167109784… + exact validation + n30 propagation

**Status: STRICT NEW n9 R_phi RECORD FOUND, INDEPENDENTLY VALIDATED, PROPAGATED.**
R_phi > 0 still (no `R_phi <= 0`); no global proof; corridor unchanged; EOH out of scope.

## New n9 record

Order-optimized K (canonical RREF, **rank 3, pivots `[0,2,4]`, n=9, hitting bad 0/342, D=47**):

```text
K_new = [[1, 4, 0, 5, 0, 6, 1, 6, 4],
         [0, 0, 1, 0, 0, 1, 0, 3, 5],
         [0, 0, 0, 0, 1, 4, 2, 4, 6]]
```

Exact **Decimal200** (prec 50/80/120/160/200 converge; independent own9_eval and
fast9 agree):

- `R_phi = 0.41896528721671097840497395178655201005795595458711909462184703694481325104524139372951832353579216955681596434226662676959149535073306948925580878889804910655234450446612974907172038883637457935947583327596394`
- `R2    = 0.14275656579235101056348020822945218637147010737115517555309836347325802583918947121133679476586716715751056280580966744173416367215049176123216119003462506726354024919993079850619996690019833174308015085567874`
- `R_J   = 0.08720945371309407824752307426214122569302102601634981363349970356554360803197585754307978037833605612986766900792714516285027871074271003417166288292435970042691783292570601615385128084110997373086958466379803`
- `R_full= -0.12452324283567854874150146583391627070394218978633699386346655358377553655165314441975371202467933128653038583547340986936018559402548193431195523559752117946460715375916328362266011628682038235376998376755505`
- `D = 47`, weight histogram `{0:1, 3:2, 4:2, 5:4, 6:10, 7:18, 8:10}`; hitting **bad 0/342** (342-bit masks, vectorized brute, pure-Python scalar scan, own9 row-space scan all agree); D by RREF free-column enumeration equals independent direct `3^9 = 19,683` signed-vector scan; every row satisfies `K d^T = 0 mod 7`.
- `float fast9 = 0.4189652872167111`, `own9_eval = 0.41896528721671134`.
- Delta vs Phase-87 new n9 record `.4270261299565181565…`: **-0.0080608427398071781066216685688862395383162466065142381835…** (strict).

A second independently obtained order-DP K is exactly tied at the same Decimal200:
`[[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]]` (piv `[0,2,4]`, D47;
`06_validate_order1.json`, checks PASS, order DP identity optimal, 120 optimal orders).

### Provenance (fresh seeds 88xxxx)

- Fresh worker **gsC** (`gauge_sa`, seed **880606**, chain 2 step 89, move `col_all`, 9.2 s) found
  `0.42589707801132604`, D47, by exhaustive single-column replacement of an archive state.
- Same worker then found identity-order `0.4246746060055513` (chain 19 step 620, `canon_entry`, 91.2 s)
  and `0.4246734368029623` (chain 22 step 381, `order_insert`, 100.2 s), D47, piv `[0,1,4]`.
- State best as found at FINALIZE: `K=[[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]`,
  exact Decimal200 `R_phi = 0.424673436802961885716771661069982422585017638194…` (validated, `06_validate_newbest_gsC_latest.json`).
- Exact order DP over all `9!` coordinate orders for that D set (Boolean-lattice DP over 2^9 subsets) gives
  **min R_phi `0.4189652872167109784…`**, identity-relative delta `-0.0057081495862509073…`, **120 optimal orders**.
  Permuting coordinates to an optimal order yields the validated `K_new` above (parent-reported order-optimized K,
  independently revalidated; `06_validate_order_opt_parent.json`, checks PASS). Its own order DP confirms identity is
  already an exact global optimum (delta 0, 120 optimal orders).

## Exact validation of `K_new` (`06_validate_order_opt_parent.json`)

- rank 3, pivots `[0,2,4]`, bad 0/342 (4 independent hitting methods).
- D47 fast-vs-direct equal, weight hist as above, D SHA256-sorted `1c7b2fc460ace656…` (order1 variant `40008c154312645b…`).
- Decimal 50/80/120/160/200 convergence; exact R_phi/R2/R_J/R_full above.
- Order DP over all 9!: identity global optimum, delta 0, 120 optimal paths.
- Exhaustive local probes around `K_new`: single-column replacements all 9×343 vectors screened → 286 feasible
  rank-3 hitting replacements; 162 single-entry edits (46 feasible); 432 column shears (130 feasible);
  45 column scalings (9 feasible); 36 coordinate swaps (36 feasible); 512 column sign flips (512 feasible, max float
  delta 2.2e-16); 58,482 sparse row additions support ≤3 (7,446 feasible) and 58,482 sparse row replacements
  (432 feasible). **0 float-below candidates; no strictly better candidate in any section.**
- New-best validation wall: 4.15 s (order1 equivalent: 9.94 s); `06_validate_order1.json` PASS.

## Phase-87 baseline verification (`01_baseline.json`, all PASS)

Phase-87 record `K4d73b4b942934bd8 = [[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],[0,0,1,0,4,4,0,5,2]]`:
rank 3, pivots `[0,1,2]`, hitting bad 0/342 (4 methods), D=41, weight hist
`{0:1,3:2,4:4,5:4,6:6,7:14,8:8,9:2}`; fast/own float agree to <1e-13; converged Decimal200
`R_phi = 0.42702612995651815651159562035543824959627220119363333280537210421679943030226182713199595116589108872945361492302966589775223118242564673726610787677307142782066162810232358655018181837970556519333026814272660`,
which agrees with the brief Decimal180 to its printed precision (difference `1.818…e-177`).
Baseline fast float `0.42702612995651834`, own `0.42702612995651856`.
Exact order DP for the baseline D41 set: identity exact optimum, delta 0, **756 optimal orders** (`02c_order_dp.json`).

## Exhaustive local probes around the Phase-87 record (`02_local.json`, `02b_colpair_s*.json`)

- **All single-column replacements**: all 9 columns × 343 vectors = 3,087 screened; 430 feasible rank-3
  hitting replacement evaluations (9 cache hits); **0 below baseline**.
- **All two-column replacements**: all 36 pairs, **115,488 candidates**, all 115,488 feasible rank-3 hitting
  (`rank_fail=0`), **113,477 distinct exact evals** (+2,011 cache hits), D values varied; **0 float-below**,
  **0 strict lower**. 4/4 shards complete.
- **Single-entry edits**: 162 tested, 65 hitting; **column shears**: 432 tested, 186 feasible; **row gauge**:
  54/54 RREF-identical; **column sign flips**: 512/512 feasible exact tie (max float delta 6.66e-16, D41);
  **coordinate swaps**: 36/36 feasible no lower; **sparse row add support≤3**: 58,482 tested / 8,722 feasible;
  **sparse row replace support≤3**: 58,482 tested / 384 feasible. **None below baseline.**
- Float-below list empty; Decimal160 audit of top distinct buckets finds no strict lower.

## Deep FRESH structural search (seeds 880101/880202/880303/880404/880505/880606/880707)

Seven simultaneous workers, modes `gauge_sa`, `wide_ils`, `beam_evo`, `col_sa`, `polish_ils`, `gauge_sa`, `col_sa`;
all seeds distinct from prior phases. Launched with `--seconds 300`; parent issued **FINALIZE NOW** at ~150 s elapsed,
workers were stopped and final state snapshots (`complete=false`, elapsed 148.5–151.5 s) are recorded honestly.
Moves included random-gauge GL(3,7) mixing, single/multi-entry edits, column shears/scalings, constructive and
exhaustive single-column replacements, two-column constructive replacements, rank-1 perturbations, sparse row
add/delete edits, row replacements, crossover+re-RREF, order swaps/inserts/shuffles, kicks and hitting repair.
Totals: **998,002 proposals**, **800,451 exact feasible rank-3 hitting evals**, 155,157 cache hits, 42,394 hitting
rejections, 0 rank failures, **172 chains**, **9,071 accepted moves**, D varied over
`{27,33,35,37,39,41,43,45,47,49,51,53}`. Worker bests: gsB/wiB/beB/csB/piB/csC stay at baseline `.4270261299565183`
(D41); **gsC = `.4246734368029623` (D47)** with 3 strict-improvement history entries.
Per-worker logs/outputs: `03_{gsB,wiB,beB,csB,piB,gsC,csC}_state.json` and `03_*.log`.

**Archive order-DP scan** (`08_archive_order_scan.json`): fast float exact Boolean-lattice order DP over all
**840** archived candidates (120 per worker) finds **no candidate/order below the new record** (threshold
best-1e-9). Archived order minima: gsC `0.4189652872167111`, gsB/wiB `0.42364870824644396` (also below the
Phase-87 record but above the new best), others `0.42702612995651856`.

## Propagation to n30 (`04_summary.json`, `06_validate_order_opt_parent.json`)

`n30 = n21 D7721 ⊕ n9_new (D47)`: rank **10**, `D = 7721 × 47 = 362,887`.
Additive block-order `R_phi = R_phi(n21 D7721) + R_phi(n9_new)`:

- `n21 D7721 R_phi` (prior audited Decimal) `= 0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027971389032610141557753502405732584`
- **n30 candidate `R_phi = 1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986611473804910655234450446612974907172038883637457935947583327596394`**
- Phase-87 n30 record `1.3739239401246373649956755242120856364886718879719133601269923279692618358231591908908998186683049609630782965916099456116425572838412242722901652026…`
- **Improvement = 0.0080608427398071781066216685688862395383162466065142381835250672719861792570204334024776276300989…** (strict).
- Using the as-found identity-order `.4246734368029618857…` would give additive n30 `1.3715712469710810942008515649266298094774…` (also below the Phase-87 n30 record but above the order-optimized n30 candidate).

The additive block-order formula was verified in Phase-87 w5 propagation audit (43/43 PASS); no new n30 kernel
was materialized in this finalize window — the candidate is the audited product formula applied to the validated
n9 value, with D product and rank reported.

## Honest limits

Finite stochastic search stopped at ~150 s by parent FINALIZE NOW; exact local/exhaustive probes cover the
Phase-87 record (single+two-column etc.) and the new best (single-column, entry/shear/scale/swap/sign/sparse-row);
two-column exhaustive was not rerun around the new best. No global optimality proof over all rank-3 n9 matrices or
over all D sets; order DP is exact over all 9! orders for a fixed D set. No all-n proof, no unconditional Theta;
corridor unchanged; EOH out of scope. R_phi remains positive.

## Files

Scripts: `fast9.py`, `n9_lib88.py`, `own9_eval.py`, `01_verify_baseline.py`, `02_local.py`, `02b_colpair.py`,
`02c_order_dp.py`, `03_search88.py`, `04_finalize.py`, `06_validate_candidate.py`, `08_scan_archive_order.py`.

Outputs: `01_baseline.json`; `02_local.json` + log; `02b_colpair_s0..s3.json` + logs; `02c_order_dp.json` + log;
`03_{gsB,wiB,beB,csB,piB,gsC,csC}_state.json` + logs; `03_gsC` history; `04_summary.json` + log;
`06_validate_order_opt_parent.json` + log (primary new best); `06_validate_order1.json` + log (tied independent
order-DP K); `06_validate_newbest_gsC_latest.json` + log (as-found `.4246734368…` state best);
`06_validate_newbest_gsC.json` + log (earlier `.424674606…` snapshot); `07` none; `08_archive_order_scan.json` + log;
`cand_*.json` snapshots. Submission: `submission.json`.
