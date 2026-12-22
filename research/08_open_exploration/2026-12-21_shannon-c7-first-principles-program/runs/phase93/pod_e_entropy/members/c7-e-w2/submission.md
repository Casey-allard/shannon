# Phase 93 — Pod E — member c7-e-w2 — FINAL

**Result: NO strictly lower n18 or n27 candidate; no R_phi <= 0; baseline remains best; no propagation triggered.**

Baseline verification 29/29 PASS (22.08 s), exact match to brief:
rank 9, pivots `[0,1,2,3,5,9,18,20,22]`, D18=2069, D9=47, D27=97243,
D27 digest `35dff0d76adae190742ae3452e53f1c47e86fc30afeaaae93be3be86ba601b86`,
hitting bad 0/40,353,606 (full direct), Decimal180 R_phi
`1.239113990876739144262741841359932888204363689366666142068295646474993591692664289029043718730903476340323221466891811088800612212873447956408262223999060622003075792366434546213464`,
R2 `0.663764922297322901380576199142177579844694974763353388748992 > 0`,
interleaving additivity max dev 1.54e-12.

Completed fresh-seed (`new93xxxx`) searches: **730,381 exact n18 evals +
2,921 exact n27 F1/F2 mixing evals = 733,302**, 0 strictly below baseline,
R2 positive throughout.

* **n18 EXHAUSTIVE single-column replacements**: 72,455 candidates (18 columns,
  feasible lists [147,2401,4802,2,4802,42,4802,2,49,16807,1,16807,2401,2401,147,
  16807,28,7]), 0 below, 23 exact R_phi ties. **New plateau finding**: the 23
  ties are 11 distinct rowspaces and 11 distinct kernels (D=2069 each, rank 6,
  hitting bad 0/117648, same weight histogram), all exactly equal to baseline
  R_phi at 300-digit Decimal precision (residuals <= 8e-329, rounding noise).
  First non-plateau neighbour delta `+0.0061273916267`.
* **n18 order SA/ILS deep**: 597,894 evals, 184,795 accepted, 150 restarts,
  0 below; identity order optimal in all explored cycles.
* **n18 SA/ILS fixed gauge** (single+pair+triple feasible moves, 8% random-gauge
  restarts): 10,965 evals, 1,984 accepted, 39 restarts, 0 below.
  Random-gauge-every-cycle smoke: 1,767 evals, 0 accepted, 0 below.
* **n18 exhaustive structural edits**: single-entry 648 proposals/312 valid,
  0 below, 15 ties; two-entry 208,008 proposals/47,819 valid, 0 below, 214
  ties; column shears 1,836/918 valid, 0 below, 23 ties; scalings 90/18 valid,
  0 below, 18 ties.
* **n27 direct F1/F2 mixing** (rank9+hitting by theorem; D rebuilt exactly):
  F1 random 880 evals; F1 SA 1,097 evals/700 accepted/3 restarts (3 ties);
  F2 random 410 evals; F2 SA 372 evals/71 accepted/1 restart; F2 exhaustive
  weight-1 single-column 162 evals. All 0 below baseline; best baseline.
* New phase93 toolkit: `fast18.py`, `fast18_c.c`, `solver18.py` (~2.7 ms/exact
  n18 eval, C trie ~0.7 ms; exact hitting-constraint feasible-set solver).

Propagation: none triggered. Records unchanged: n27 R_phi
`1.239113990876739144262741841359932888204363689...`; n48 `2.1860118010448583527...`;
n51 `2.312760907552949395373...`; n57 best `n21^2 (+) n15` `2.581280576387224736...`
(independent of n27/n18); n60 best `n21^2 (+) n18` `2.713944323996266582...`
(lowers by Delta if n18 lowers; via n33+n27 needs n27_new <
1.207958233538532168678775203241...). n27 thresholds unchanged: n51 needs
n27_new < 1.213372434431179862854933674650..., n57 via n30+n27 <
1.215417479002394549470479933218..., n60 via n33+n27 <
1.207958233538532168678775203241....

Deliverables: `README.md`, `submission.json`, `submission.md`, `scripts/`
(01–08 + lib91/dec91/mix91 reused phase91 w2 frames + fast18/solver18/fast18_c.c),
`outputs/` (per-experiment JSON/logs, `07_plateau.json`,
`08_final_summary.json`). Honest limits: finite/local/stochastic only, no
global optimality proof for n18/n27, no all-n proof, corridor unchanged,
EOH out of scope.
