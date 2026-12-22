# Phase 53 / Pod S / c7-s-w2 — n21 18+3 shears from D141-based n18 records

**Write scope:** this directory only (`runs/phase53/pod_s_spectral/w2_n21_D141_family/`).
No git/installs/pycache/other-pod writes.

## Result: no Rphi below .569253308208 or ≤0; primary s=0 equals additive 1.0185914

n21 construction: K21 rows `(K18_i|s_i e1)i1..6` + `(0_18|L3)`, L3=(1,2,3);
D3∩L⊥={0,±v}, v=(1,1,6) ⇒ s∈F7^6.  For direct-product K18 blocks,
D21(s)=D18×{0} ∪ [block syndrome product for d3=+v] ∪ [for d3=−v].
All built K21 rows rank7/hitting all823542 nonzero/0bad (witness verified).

### Primary D141⊕K6min (n18 Rphi .866100712543, D1551)

**s=0 baseline: D21=4653, Rphi=1.0185913755017753 (=.866100712543+
.152490662954, matches additive to 5e−15), R2=.5947952367195848,
R_J=.4954854610518762, Rfull=.08212047282792811,
Ea=6.346920952313383, target=3.7374644105426595,
Cfull=.021936905378639963.**
97 evals (12.8s): 37 sparse support≤1 (single nonzero s_j), 60 random s,
hill checks single-coordinate: **best Rphi remains s=0 1.0185913755017753**;
no shear lowered Rphi; no Rphi below additive1.0185914, none below .569253,
none ≤0.

### Other n18 records (same shear construction)

| K18 record | D21 at s0 | Rphi s0 | R2 s0 | evals | best Rphi |
|---|---:|---:|---:|---:|---:|
|D141⊕K6min|4653|**1.018591375502**|.594795236720|97|same s0|
|D141⊕K6star|4653|1.049938549618|.453587554745|66|same s0|
|D141⊕K6bestR2|4653|1.049166021341|.444795878995|66|same s0|
|D141⊕two_lines|3807|1.026725297061|.585342868947|baseline only|—|
|n9phi²|—|—|—|not run|—|

D141_K6star baseline R_J=.3291963216421192, Rfull=.08212047282792811,
Ea=6.346920952313382, target=3.737464410542659, Cfull=.021936905378639966;
K6bestR2 R_J=.3380255262584493,Rfull=.08212047282792767,Ea,target,Cfull same.
two_lines baseline values from `run.log` (samples were still running at wrap);
n9phi² not started before wrap.

## Witness (`02_witness.json`)

Full 7×21 rows for primary best s=0 (D141 K12 rows1–4 + K6min rows5–6 +
L3 row7); **rank7, hitting True all823542 nonzero/0bad, D4653**, all values above.

## Coverage gaps/caveats
- Primary 97 evals (sparse≤1+60 random+hill), other records66 each; **not
  exhaustive** 117649 s, no local coordinate-order/permutation search, no
  general twists beyond s_i e1, no mixtures.  two_lines samples and n9phi² not
  completed before wrap.
- **No Rphi below .569253308208 or ≤0; no n21 lower than additive1.0185914**;
  best found remains s=0.  No global minimum/counterexample claim; all numeric
  double; no exact certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_n21_families.py`
- `outputs/01_n21_families.json`, `02_witness.json`, `03_summary.json`, `run.log`
