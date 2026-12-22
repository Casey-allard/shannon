# Phase 93 — Pod E — member c7-e-w2 (independent baseline audit + fast exact n18/n27 evaluators + deep factor-n18 and direct n27 mixing search)

Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All work under `runs/phase93/pod_e_entropy/members/c7-e-w2/`. Corridor unchanged; no global proof; EOH out of scope.

## HEADLINE — NO strictly lower n18 or n27 candidate; no R_phi <= 0; baseline remains best

Completed fresh-seed phase93 searches (seeds `new93xxxx`): **730,381 exact n18
candidate evaluations + 2,921 exact n27 mixing evaluations = 733,302**.
Zero candidates strictly below baseline; zero R_phi <= 0; R2 stayed positive on
all validated candidates. No propagation triggered.

Baseline verification (`outputs/01_verify_baseline.json`, fresh phase93 run):
**29/29 PASS** in 22.08 s, reproducing the brief exactly:

* `K27 = blockdiag(K18 D2069, K9 K_ORDER D47)`, rank 9, RREF = itself,
  pivots `[0,1,2,3,5,9,18,20,22]`; rank K18 = 6, rank K9 = 3;
* `D18=2069`, `D9=47`, `D27=97243 = 2069*47`; full n27 D built independently by
  MITM equals D18 x D9 as a set; weight histogram = convolution; D27 digest
  (lex rows+1) `35dff0d76adae190742ae3452e53f1c47e86fc30afeaaae93be3be86ba601b86`;
* hitting: factor bad 0/117648 (n18), 0/342 (n9); full direct n27 scan
  bad 0/40,353,606; factor cover identity 117648*343+342 = 40,353,606;
* Decimal180 R_phi
  `1.239113990876739144262741841359932888204363689366666142068295646474993591692664289029043718730903476340323221466891811088800612212873447956408262223999060622003075792366434546213464`
  matches brief digit-for-digit; R2 `0.663764922297322901380576199142177579844694974763353388748992 > 0`;
  R_J `0.45875967978467033685... > 0`; R_full `-0.49065779007062331961...`;
  n18/n9 factor Decimals `.820148703660028165857767889573380878146407734779547...`
  and `.418965287216710978404973951786552010057955954587119...`;
* 24 random interleavings: max |R_phi - R_phi18 - R_phi9| = 1.54e-12.

## New structural finding: exact 23-code R_phi plateau in the n18 single-column neighbourhood

The EXHAUSTIVE single-column replacement sweep around K18 (all 18 columns x
feasible vectors modulo +-; 72,455 candidates, 52.28 s, 4 workers) found
**0 strictly lower candidates and 23 exact ties** at R_phi =
`0.820148703660028165857767889573380878146407734779547...` (float64 delta
within 3.6e-15). Exact validation of all 23 (`outputs/07_plateau.json`):

* every tie: rank 6, pivots `[0,1,2,3,5,9]`, hitting **bad 0/117648**,
  `D = 2069`, identical weight histogram;
* **11 distinct rowspaces (RREF)** and **11 distinct kernels (D digests)**,
  i.e. the plateau is genuinely larger than gauge copies of baseline;
* all 23 have R_phi exactly equal to baseline to 180/300-digit Decimal
  precision (residuals `<= 8e-329`, i.e. Decimal rounding noise;
  `outputs/07_plateau.json` `ties_300digit_distinctD_check`);
* the first non-plateau feasible single-column neighbour is at
  `+0.0061273916267` (R_phi `0.8262760952867563...`), so the plateau is
  separated from all other single-column replacements by a positive gap.

No tie lowers R_phi. This reproduces and extends Phase91 w2's `D2069` factor
record: the record value is attained by at least 11 distinct n18 codes.

## Completed deep searches (fresh phase93 seeds)

### n18 factor (any lower n18 by Delta lowers n27 = n18 (+) KORDER by Delta)

| search | seeds | proposals / evals | result |
|---|---|---|---|
| EXHAUSTIVE single-column replacements (all 18 columns, 72455 feasible mod +-) | deterministic tag 930001 | 72,455 evals | 0 below; 23 exact plateau ties; best delta 0 (-3.6e-15 float noise) |
| Deep order SA/ILS (C trie, swaps/insertions/3-cycles, random restarts) | 930501..930533 | 597,894 evals, 184,795 accepted, 150 restarts | **0 below**, best identity order, R = 0.8201487036600228 |
| Fixed-gauge SA/ILS single+pair+triple feasible moves, 8% random-gauge restarts | 930101, 930108 | 10,965 evals, 1,984 accepted, 39 restarts | 0 below; best baseline |
| Random-gauge SA smoke (every cycle fresh GL(6,7) gauge) | 930101, 930108 | 1,767 evals (8 s smoke) | 0 below, 0 accepted: uniform random-gauge proposals mostly far worse |
| EXHAUSTIVE single-entry edits of K18 (108 entries x 6 values) | deterministic | 648 proposals, 312 valid | 0 below; 15 float ties |
| EXHAUSTIVE two-entry edits of K18 (C(108,2) x 36) | deterministic | 208,008 proposals, 47,819 valid | 0 below; 214 float ties |
| EXHAUSTIVE column shears v_j -> v_j + d v_i | deterministic | 1,836 proposals, 918 valid | 0 below; 23 float ties |
| EXHAUSTIVE column scalings v_j -> a v_j (a=2..6) | deterministic | 90 proposals, 18 valid | 0 below; 18 float ties (= +-1 gauge copies) |
| C-accelerated exact evaluator/toolkit (`fast18.py`,`fast18_c.c`,`solver18.py`,`dec91.py`) | - | - | ~2.7 ms/exact n18 eval single core (speedup ~10x vs phase91 lib91); C trie ~0.7 ms; solver18 exact hitting-constraint sampler |

Ties in the structural sweeps are float-band ties (`|delta| <= 1e-10`; best
magnitudes ~1e-15); they were not individually Decimal-validated except the 23
single-column plateau ties, which are exact to 300 digits.

### Direct n27 mixing / independent structural probes

F1 `K'=[[K18,0],[W,K9]]`, F2 `K'=[[K18,U],[0,K9]]`; rank 9 + hitting
40,353,606 guaranteed by the phase91 theorems; D' rebuilt exactly from the
factor kernels; metrics by C trie (float64; baseline matches lib91 to 1.4e-12).

| search | seeds | evals | result |
|---|---|---|---|
| F1 random multi-column W (sparse/dense) | 930701..930718 | 880 | 0 below baseline; best baseline (best delta > 0) |
| F1 SA/ILS over W entries/columns | 930741 | 1,097 (700 accepted, 3 restarts) | 0 below; 3 ties; best baseline |
| F2 random multi-column U (sparse/dense) | 930801..930818 | 410 | 0 below; best baseline |
| F2 SA/ILS over U | 930841 | 372 (71 accepted, 1 restart) | 0 below; best baseline |
| F2 EXHAUSTIVE single-column U with hamming weight 1 (9 cols x 6 coords x {1,2,3}) | deterministic 930881 | 162 | 0 below; best baseline |

All observed F1/F2 mixing candidates (except exact ties) are strictly worse than
baseline; uniform random mixing typically gives R_phi ~1.5 (F1) / ~2.2 (F2).

### Totals

* n18 search evaluations: **730,381** (72,455 exhaustive single-column +
  597,894 order + 10,965 SA + 49,067 exhaustive structural-valid).
* n27 mixing evaluations: **2,921**.
* combined exact candidate evaluations: **733,302**.
* strictly below baseline: **0 (n18), 0 (n27)**; R_phi <= 0: **none**.

## Propagation (no candidate -> nothing lowered)

No strict lower candidate exists, so no propagation is triggered and all
records are unchanged:

* n27 baseline R_phi `1.239113990876739144262741841359932888204363689...`,
  rank 9, D 97243, pivots as above;
* n48 = n21 (+) n27 = `2.186011801044858352746821745216580275096763...`
  (lowers by Delta for any lower n27; also by Delta for any lower n18);
* n51 = n21^2 (+) n9 = `2.312760907552949395373...` (independent of n18/n27;
  needs n27_new < `1.213372434431179862854933674650...`);
* n57 current best n21^2 (+) n15 = `2.581280576387224736359533788862...`
  (independent of n18/n27; n30 (+) n27 needs n27_new <
  `1.215417479002394549470479933218...`);
* n60 current best n21^2 (+) n18 = `2.713944323996266582825927697286...`
  (lowers by Delta for any lower n18; via n33 (+) n27 needs n27_new <
  `1.207958233538532168678775203241...`).

Corresponding n18 thresholds (subtracting exact n9 R_phi
`0.418965287216710978404973951786552010057955954587119...`): to beat n51
`n18_new < 0.79440714721446888444995972286...`; to beat n57 via n30+n27
`n18_new < 0.79645219178568357106550598143...`; to beat n60 via n33+n27
`n18_new < 0.78899294632182119027380125145...`. Current n18 = 0.8201487...
exceeds all thresholds by > 0.0237.

## Deliverables / scripts / outputs

* `README.md`, `submission.json`, `submission.md`, `scripts/`, `outputs/`.
* `scripts/01_verify_baseline.py` — 29-check exact n27/n18/n9 baseline audit
  (reuses phase91 w2 `lib91.py` frames `D_rref`, `D_mitm`, `trie_stats`,
  `hitting_scan`, `trie_decimal`).
* `scripts/02_n18_exhaustive_single.py` — exhaustive n18 single-column sweep.
* `scripts/03_n18_sa_deep.py` — random-gauge/fixed-gauge SA/ILS on n18 with
  exact hitting-constraint solver moves (single/pair/triple).
* `scripts/04_order_deep.py` — deep order SA/ILS (C trie).
* `scripts/05_n18_structural_exhaustive.py` — exhaustive single/two-entry,
  shear and scaling sweeps around K18.
* `scripts/06_n27_mix_deep.py` + `scripts/mix93.py` — direct n27 F1/F2 mixing
  evaluators and searches.
* `scripts/07_plateau_analysis.py` — exact validation of the 23 plateau ties.
* `scripts/08_finalize.py` — compiles `outputs/08_final_summary.json` and
  `submission.json`.
* `scripts/lib91.py`, `scripts/dec91.py`, `scripts/mix91.py` — phase91 w2
  frames reused (unchanged copies; mix91 used only as reference).
* `scripts/fast18.py`, `scripts/fast18_c.c`, `scripts/solver18.py` — new phase93
  fast exact toolkit. Rebuild C accelerator if binary is absent:
  `clang -O3 -shared -fPIC -o outputs/_libfast18.dylib scripts/fast18_c.c -lm`
  (`fast18.load_clib` falls back to `scripts/_libfast18.dylib`).
* `outputs/01_verify_baseline.{json,log}`, `outputs/02_n18_single*`,
  `outputs/03_sa_fixed*`, `outputs/04_order_n18deep*`,
  `outputs/05_n18_*`, `outputs/06_mix_*`, `outputs/07_plateau.*`,
  `outputs/08_final_summary.json`.

## Reproduce (selected)

```
cd runs/phase93/pod_e_entropy/members/c7-e-w2
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
clang -O3 -shared -fPIC -o outputs/_libfast18.dylib scripts/fast18_c.c -lm
$PY -B -W error scripts/01_verify_baseline.py
$PY -B -W error scripts/02_n18_exhaustive_single.py 4
$PY -B -W error scripts/04_order_deep.py n18deep 3 200 930501
$PY -B -W error scripts/05_n18_structural_exhaustive.py all 4
$PY -B -W error scripts/06_n27_mix_deep.py f1rand 2 70 930701 f1rand
$PY -B -W error scripts/07_plateau_analysis.py 2
$PY -B -W error scripts/08_finalize.py
```

## Honest limitations

Finite/local/stochastic searches only: no global optimality proof for n18 or
n27, no all-n proof, no unconditional Theta; corridor unchanged; EOH out of
scope. Exhaustiveness holds only for the named neighbourhoods (n18
single-column replacements, single/two-entry edits, shears, scalings; n27 F1
single-column is the phase91 sweep, F2 weight-1 single-column here). Deeper
n18 SA/pair/triple moves and n27 F1/F2 multi-column mixing are sampled, not
exhaustive. No new best candidate exists, so no candidate-level n27 direct
validation/propagation was required beyond the baseline audit and plateau
validation. The compiled `.dylib` is a build artifact and can be removed;
source is kept and rebuild is one clang command.
