# W3 Phase-18 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-124, tree-6be26c8968d658d3). **Scope:** only `runs/phase18/pod_s_spectral/w3_scan_rj_rfull/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## Definitions / validation

R_J=Σ_i−ln(E C_i)−target (valid ≤R2 by Jensen); C_full=Σ_x p_x C_x, C_x=Σ_yK_x(y)²; R_full=−lnC_full−target (unproved candidate per Pod E). Evaluator reproduces Pod E phase17: H .0812512111/.0812512111; p1 .2049999034/.2049999034; p2 **.2346965315/.2609146756**; p1³ .6149997102/.6149997102; p1⊗p2 .4396964349/.4659145790; uniform n3 2.1107982324/2.1107982324; H×H R_J=.1625024222.

## Scan results

### n3 / n2
- 12 random P3 LP vertices (support125): min **R_J=.50921057**, min **R_full=.47428273**; all positive >H.
- 60 random convex mixtures (H, vertices, p1³,p1⊗p2,uniform): min **R_J=.57579958**, min **R_full=.49898016**; all positive >H.
- Known: H .08125121 both; p1³ .61499971 both; p1⊗p2 .43969643/.46591458; uniform2.11079823 both; p1 .20499990 both; p2 .23469653/.26091468.
- 7 H-coset lines: min along lines equals H .08125121 for both; interior barriers, no below-H dip.
- n2 local: p2 RJ=.23469653,Rfull=.26091468; 10 random n2 vertices; all lines p2→random above p2 for RJ and Rfull. No negative.
- None R_J≤0/R_full≤0, none below H.

### n6 R_J from saved exact Phase17 rows (R_full not stored; gap)

| point | support | R_J | R2 | Rφ |
|---|---:|---:|---:|---:|
| H×H baseline |2401|**.1625024222**|.1625024222|.30498133|
| .5 H×H+.5 H_g⊗H_h, g=h=(1,0,0) |4802|.944454|1.02918985|1.20124595|
| .5 H×H+.5 H_g⊗H_h, g=h=(1,1,1) |4802|.944454|1.02918985|1.20124595|
| .5 H×H+.5 H_dir124⊗H_dir124 |4753|.748136|.91678990|1.08657318|
| outer p_t t=.001 |16807|.164654|.16528311|.31299309|
| t=.01 |16807|.184076|.19033138|.36535961|
| t=.1 |16807|.383778|.44220546|.71050970|
| t=.5 |16807|1.364236|1.51138333|1.77628182|
| p_outer t=1 |16807|**2.239112**|2.30191149|2.46088731|

All n6 R_J ≥ baseline .16250242; t=.001 closest but strictly above; no dip/negative. R_full for nonproduct n6 points **not computed** (sparse6_lib stores E C_i not C_full); tensor products additive R_full: H×H=.16250242, p1⊗p2=.46591458, etc; no product below H×H.

## Distribution / sample bounds

n3:12 vertices+60 mixtures+7 coset lines; n2:10 vertices+10 lines; n6:baseline+3 mixes+5 outer t (R_J). All values at/above H/H×H; none ≤0. Min remains H/H×H: RJ=Rfull=.0812512111 (H n3); RJ(H×H)=.1625024222. No below-H candidate; no w5 flag. R_full comparison: p2 .26091>RJ .23470; p1⊗p2 .46591>RJ .43970; uniform/p1cub/H equal; no evidence R_full approaches zero; n6 nonproduct R_full unexplored.

## Verdict / gaps

**Evidence:** R_J/R_full positive and ≥H on all tested n3/n2 points; n6 R_J≥H×H on all9 saved points; min remains H/H×H. **Not proved:** global positivity/uniform lower bound; R_full validity (unproved; per-x fails in Pod E); R_full for n6 nonproduct/outer; larger random mixture budget. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.

## Files

- `scripts/seq_lib.py`, `scripts/01_scan.py` → `outputs/01_scan_rj_rfull.json`
- `README.md`, `submission.md`
