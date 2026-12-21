# Pod S / W3 Phase 18 — scan of R_J and R_full at u1 (n=3, n=6 samples)

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-124, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase18/pod_s_spectral/w3_scan_rj_rfull/` only |
| status | phase-18 complete; **no point below H/H×H and none ≤0**; R_J/R_full scan on n3/n2 plus saved n6 R_J; R_full for n6 outer/mixes not computed (gap) |

## 0. Definitions and validation

At u1: \(C_i=\sum q_i^2\), target \(=E_q[a]\ln(1/u_1)\); \(R_J=\sum_i-\ln(E_q[C_i])-\)target (valid by levelwise Jensen, \(R_J\le R_2\)); \(C_{\rm full}=\sum_x p_x C_x\), \(C_x=\sum_yK_x(y)^2\); \(R_{\rm full}=-\ln C_{\rm full}-\)target (unproved candidate, not a valid lower bound per Pod E phase17). Evaluator reproduces Pod E phase17:
H .0812512111/.0812512111; p1 .2049999034/.2049999034; p2 **.2346965315/.2609146756**; p1³ .6149997102/.6149997102; p1⊗p2 .4396964349/.4659145790; uniform n3 2.1107982324/2.1107982324; H×H R_J=.1625024222.

## 1. n=3 / n=2 scan

* **Known:** H RJ=Rfull=.08125121; p1cub .61499971/.61499971; p1xp2 .43969643/.46591458; uniform 2.11079823/2.11079823; p1 .20499990/.20499990; p2 .23469653/.26091468.
* **12 random P3 LP vertices** (support125): min **R_J=.50921057**, min **R_full=.47428273**; all positive and >H.
* **60 random convex mixtures** (H, vertices, p1cub, p1xp2, uniform): min **R_J=.57579958**, min **R_full=.49898016**; all positive and >H. (Minima may occur at different mixtures.)
* **7 H-coset lines** (1−t)H+t H_g: endpoints equal H by symmetry; min along lines equals H .08125121 for both; interior barriers above H; no dip below.
* **n2 local:** p2 RJ=.23469653,Rfull=.26091468; 10 random n2 vertices; all lines p2→random stay above p2 for RJ and Rfull (all_lines_above true). No negative dip.
* No R_J≤0/R_full≤0 and no point below H in n3/n2 samples.

## 2. n=6 points (R_J exact from saved Phase17 evaluator rows; R_full not stored)

Saved exact Phase17 sparse evaluations provide per-level E C_i; recomputed R_J:
| n6 point | support | R_J | R_2 | R_φ |
|---|---:|---:|---:|---:|
| H×H baseline | 2401 | **.1625024222** | .1625024222 | .30498133 |
| .5 H×H+.5 H_g⊗H_h, g=h=(1,0,0) |4802|.944454|1.02918985|1.20124595|
| .5 H×H+.5 H_g⊗H_h, g=h=(1,1,1) |4802|.944454|1.02918985|1.20124595|
| .5 H×H+.5 H_dir124⊗H_dir124 |4753|.748136|.91678990|1.08657318|
| p_t outer, t=.001 |16807|.164654|.16528311|.31299309|
| p_t outer, t=.01 |16807|.184076|.19033138|.36535961|
| p_t outer, t=.1 |16807|.383778|.44220546|.71050970|
| p_t outer, t=.5 |16807|1.364236|1.51138333|1.77628182|
| p_outer t=1 |16807|**2.239112**|2.30191149|2.46088731|

All R_J at or above H×H baseline .16250242; t=.001 (.164654) is closest but strictly above; no dip/negative. R_full for these nonproduct n6 points was **not computed** (sparse6_lib stores E C_i but not C_full=E_q[C_x]); gap. For tensor products R_full is additive: H×H=.1625024222, p1⊗p2 factor values sum .46591458, p1³ .61499971 etc; no sampled product below H×H; best P3 factor remains H.

## 3. Distribution / sample bounds

* n3: 12 random LP vertices +60 mixtures +7 coset lines; n2:10 random vertices +10 lines; n6: baseline+3 nonproduct mixtures+5 p_outer p_t (R_J). All exact R_J/R_full values at or above H/H×H; none ≤0.
* Min found remains H/H×H: RJ=Rfull=.0812512111 (n3 H), RJ(H×H)=.1625024222; Rfull H×H=.1625024222 by additivity. No point with R_J≤0 or R_full≤0; no below-H candidate; no w5 candidate flagged.
* R_full comparison: at nondeterministic rows p2 .26091>RJ .23470, p1xp2 .46591>RJ .43970; uniform/p1cub/H equal; no evidence R_full approaches zero; n6 nonproduct R_full unexplored.

## 4. Files

* `scripts/seq_lib.py` — copied Phase16 evaluator, extended to return C_full, R_J, R_full; validated against Pod E.
* `scripts/01_scan.py` → `outputs/01_scan_rj_rfull.json` — known points, random vertices/mixtures, coset/n2 lines, n6 saved R_J.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict / gaps

**Evidence:** R_J and R_full positive and ≥H on all tested n3/n2 points; n6 R_J≥H×H on all9 saved points; min remains H/H×H. **Open/not proved:** global positivity/uniform lower bound; R_full validity (Pod E says unproved, per-x fails); R_full for n6 nonproduct/outer points; random Dirichlet mixtures beyond current budget. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
