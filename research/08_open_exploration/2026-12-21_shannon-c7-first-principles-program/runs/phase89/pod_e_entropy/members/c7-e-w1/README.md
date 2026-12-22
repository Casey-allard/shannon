# c7-e-w1 (p89-w1) — Phase 89: K_ORDER baseline verified, exhaustive/constructive local probes and deep fresh search — NO strictly lower n9 found

**Status: NO STRICTLY LOWER n9 R_phi candidate found. Baseline `K_ORDER` (D47, rank 3, piv
[0,2,4], hitting bad 0/342, R_phi `.418965287216710978404973951786552…`) independently
verified PASS. R_phi stays positive; no `R_phi <= 0`; no global optimality proof; corridor
unchanged; EOH out of scope.**

## 1. Baseline verification (`outputs/01_baseline.json`, `06_validate_baseline.json`, all PASS)

`K_ORDER = [[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]`.

- Canonical RREF, rank 3, pivots `[0,2,4]`.
- Hitting **bad 0/342** by three independent methods: 342-bit column masks, scalar brute over
  all 342 nonzero words `c ∈ F7^3`, and the own9 row-space scan.
- Signed kernel: `build_D_rref` (3^6 free-column enumeration) set-equal to direct scan of all
  `3^9 = 19,683` signed vectors with `K d^T = 0 mod 7`; **D = 47**; weight histogram
  `{0:1, 3:2, 4:2, 5:4, 6:10, 7:18, 8:10}`; D SHA256 (sorted rows +1) `99ff36ab…` matching
  Phase-88 w2 `lexDsha25699ff36ab…`.
- Exact **Decimal200** (also prec 80/160 agree to all 180 printed brief digits; delta ≤ 4e-181):
  - `R_phi = 0.41896528721671097840497395178655201005795595458711909462184703694481325104524139372951832353579216955681596434226662676959149535073306948925580878889804910655234450446612974907172038883637457935947583327596394`
  - `R2 = 0.14275656579235101056348020822945218637147010737115517555309836347325802583918947121133679476586716715751056280580966744173416367215049176123216119003462506726354024919993079850619996690019833174308015085567874` (>0)
  - `R_J = 0.08720945371309407824752307426214122569302102601634981363349970356554360803197585754307978037833605612986766900792714516285027871074271003417166288292435970042691783292570601615385128084110997373086958466379803` (>0)
  - `R_full = -0.12452324283567854874150146583391627070394218978633699386346655358377553655165314441975371202467933128653038583547340986936018559402548193431195523559752117946460715375916328362266011628682038235376998376755505`
  - `HminusL` float = `0.8821039061113567` (matches brief `.882103906111356573…` to 1e-14).
- Independent from-scratch evaluator `own9_eval.py` (direct 3^9 kernel, pure-Python trie,
  general two-valued-extremizer phi minimization): `R_phi = 0.41896528721671134`,
  `R2 = 0.1427565657923515`; agrees with fast9 to <1e-11.
- **Exact all-9! order DP** (`02c_order_dp_KORDER.json`, Decimal prec 80): identity order is
  the exact global minimum, delta 0, **120 optimal orders**, reported optimal order
  `[0,1,2,3,4,5,6,7,8]`; 120 tied paths, 3.08 s. Float order DP identity optimal (120 optimal
  paths).
- `06_validate_candidate89.py --tag baseline` → all checks PASS, 5.5 s.

## 2. Fast exact evaluator (reused/adapted from Phase-88 w1, verified above)

`fast9.py` (342-bit hitting masks, direct 3^6 signed kernel, numpy trie DP; ~1.0 ms per D47
eval), `n9_lib89.py` (RREF, cached `Eval88`, Decimal80/160/200 `decimal_stats`, direct 3^9
kernel, mask-transpose tools), `order_util89.py` (exact float Boolean-lattice order DP over
2^9 subsets, ~0.04 s at D47; returns optimal order), `own9_eval.py` (independent evaluator).
Adapted baseline = `K_ORDER`; all outputs are canonical RREF after rank-3 check.

## 3. Exhaustive / constructive local probes around `K_ORDER` (`outputs/02_local.json`)

| Probe | Candidates | Hitting / feasible rank-3 | Strictly lower |
| --- | --- | --- | --- |
| Single-column replacements (9 × 343) | 3,087 | 286 | 0 |
| Exhaustive two-column replacements (all 36 pairs, all hitting pairs) | 70,640 hitting pairs | 70,640 (rank_fail 0; **68,560 distinct RREF keys**) | 0 |
| Single-entry edits | 162 | 46 | 0 |
| Two-entry edits (exhaustive, separate `02e_two_entry.json`) | 12,636 | 1,045 hitting / 1,007 feasible | 0 |
| Column shears | 432 | 130 | 0 |
| Column scalings (a ∈ 2..6) | 45 | 9 | 0 |
| Coordinate swaps | 36 | 36 | 0 |
| Elementary row gauge ops | 54 | 54 RREF-identical | 0 |
| Column sign flips | 512 | 512 (max Δ 2.2e-16, all D47) | 0 |
| Sparse row adds, support ≤ 3 | 58,482 | 7,446 | 0 |
| Sparse row replacements, support ≤ 3 | 58,482 | 432 | 0 |
| Constructive 3-column replacements (fresh seed 890001) | 264,402 attempts → 25,000 evals | 25,000 (24,950 distinct keys) | 0 |
| Constructive 4-column replacements (fresh seed 890002) | 537,590 attempts → 25,000 evals | 25,000 (24,998 distinct keys) | 0 |

Notes: two-column enumeration is exhaustive over all pairs that can hit (`rem = U_uncovered &
~mask[v]`, second column ranges over the exact `allowed_bits(trans, rem)`; `rem == 0` admits all
343 vectors). `tested == feasible == 70,640` because only hitting pairs are constructed;
`rank_fail = 0`. This is a superset of the 171-sign-class-rep screen (`36×171² = 1,052,676`
screened pairs) because all 343 vectors (including sign variants) are enumerated. Local probe
evals total **121,162 exact feasible evals** in 247 s; float-below-baseline-1e-12 list empty;
the best local value is the baseline (float tie within 2.2e-16); Decimal160 audit of top 30
distinct buckets and all below candidates: **any_strict_decimal_lower = false**.

## 4. Deep fresh random-gauge structural search (`outputs/03_*.json/log`, `04_summary.json`)

Seven simultaneous single-thread workers, **fresh seeds 890101/890202/890303/890404/890505/
890606/890707** (distinct from all prior phases), modes `gauge_sa`, `wide_ils`, `beam_evo`,
`col_sa`, `polish_ils`, `order_ils` (new mode), `col_sa`. Moves: random-gauge GL(3,7) row
mixing, single/multi-entry edits (canonical & gauge), exhaustive single-column replacement
(`col_all`), constructive covering 1/2-column replacements, column shears/scalings/random,
rank-1 perturbations, sparse row add/lift/replace, crossover+re-RREF, order swap/insert/
shuffle, **`order_dp`** (exact float order-DP coordinate reordering), kicks, hitting repair,
fresh random-matrix restarts with repair (`--fresh-prob` 0.10–0.25). D was free to change.

Budget was 420 s per worker; the parent issued **FINALIZE NOW** at ~234–241 s elapsed, workers
were stopped and their last checkpointed states persisted honestly (`complete=false`).

- **1,018,399 proposals**, **736,900 exact feasible rank-3 hitting evaluations**, 38,321
  hitting rejections, **0 rank failures**, 243,178 cache hits, **171 chains**, **8,953
  accepted moves**, 1,344.8 s aggregate eval time.
- D values observed among feasible evals: `{27,33,35,37,39,41,43,45,47,49,51,53,55}`.
- Per worker bests all equal the baseline `.4189652872167111` (D47); **0 strict-improvement
  history entries**; `strict_decimal_improvement_any = false`; new-best finding = **none**.
- `order_dp` moves: 1,820 attempts, 251 feasible reordered candidates, 251 accepted; best
  value attained = baseline tie.
- Per-worker counters are in `04_summary.json`; raw snapshots
  `outputs/03_w*_final_snapshot.json` (identical to last checkpointed `03_w*_state.json`).

## 5. Archive order-DP scan (`outputs/08_archive_order_scan.json`)

Exact float order-DP minimum over all 9! orders for every distinct RREF key in the 7 worker
`archive_top` lists (120 each) plus `best`, and the top-200 local archive: **942 new keys
scanned, 0 below `.4189652872167109784 − 1e-9`**. Lowest archive order minima are float ties of
the baseline (e.g. `.41896528721671067`, within 4e-16). No order-optimized lower candidate.

## 6. Propagation / additive effects

No lower n9 candidate was found, so the n30 record is unchanged:
`n30 = n21 D7721 ⊕ K_ORDER`, rank 10, D = 7721×47 = 362,887, additive
`R_phi = 1.365863097384830186889053855643199396950…` (Phase-88 w5 propagation audit 38/38
PASS). Any future lower n9 with R_phi below `.4189652872167109784` would lower additive n30
by exactly Δ = old − new and improve the n30 record; thresholds for other products in the
Phase-88 brief: n9² needs `< .41007435` to beat n18 `.8201487037`, n9³ needs `< .41458174` to
beat n27 `1.2437452145`, and n15+n9 needs `< ~.411904` to beat n24 `1.09938847`. At the
current value n9² `0.8379305744…` > n18, n9³ `1.2568958617…` > n27, no other additive
improvement arises. No R_phi ≤ 0, no negative R2/RJ; R_phi remains the only live positive
entropy relaxation.

## 7. Honest limits

Finite stochastic search, stopped early at parent FINALIZE NOW (~240 s of a 420 s plan);
since the wave was cut short, the 1.02M proposals / 737k evals are what the checkpointed
states contain. Exhaustive probes cover single columns, all hitting two-column replacements,
single/two-entry edits, shears/scalings/swaps/sign flips/row-gauge ops, sparse row add/replace
support ≤3; three/four-column probes are 25,000 fresh-seed constructive samples each, not
exhaustive. Archive order-DP scan covers worker archive_top lists + local top-200, not every
evaluated key. No global optimality proof over rank-3 n9 matrices or over all hitting codes; no
all-n proof, no unconditional Theta; corridor unchanged; EOH out of scope. `col_pair` search
move had 0 feasible returns in this run (the constructive pair generator returned None); all
other moves behaved as tabulated, and all strict-best gating used validated evaluators; the
baseline and every reported metric were independently re-verified.

## Files

- Scripts: `fast9.py`, `n9_lib89.py`, `order_util89.py`, `own9_eval.py`,
  `01_verify_baseline.py`, `02_local89.py`, `02e_two_entry89.py`, `02c_order_dp89.py`,
  `03_search89.py`, `04_finalize89.py`, `06_validate_candidate89.py`,
  `08_scan_archive_order89.py`.
- Outputs: `01_baseline.json`+log, `02_local.json`+log, `02e_two_entry.json`+log,
  `02c_order_dp_KORDER.json`+log, `03_w{A_gs,B_wi,C_be,D_cs,E_pi,F_oi,G_cs2}.log`,
  `03_w*_state.json`, `03_w*_final_snapshot.json`, `04_summary.json`+log,
  `06_validate_baseline.json`+log, `08_archive_order_scan.json`+log.
- Submission: `submission.json`.
