# Phase 59 / Pod S / c7-s-w2 — n21 other-family cross-check (partial at wrap)

**Write scope:** this directory only (`runs/phase59/pod_s_spectral/w2_n21_other_bases/`).
No git/installs/pycache/other-pod writes.

## Status: primary support≤2 sample only; secondary families not run at wrap

Primary family **(a) n18 D141⊕K6min** (D1551,Rphi .8661007125431222) extended to n21
via K21 rows `(K18_i|s_i e1)i1..7 +(0_18|L3)`, s∈F7^7.

- **s=0 baseline reproduced:** D4653, **Rphi=1.0185913755017753,
  R2=.5947952367195848, R_J=.4954854610518762, Rfull=.08212047282792811,
  Ea=6.346920952313383, target=3.7374644105426595,
  Cfull=.021936905378639963.**  Equals additive
  .8661007125431222+.152490662954=1.018591375497 (float).
- **171 total evals (s0 +170 nonzero support≤2 candidates),47.0s** before wrap;
  support≤2 set has577 candidates (not completed).  Random/secondary sampling
  did not start before wrap.
- **Best Rphi remains s=0 1.0185913755017753** (no sampled shear lowered Rphi).
- Best sampled R2 **.5441249472285095** at s=[0,0,0,0,4,6,0] (Rphi at this s
  not logged; ≥best Rphi); lower R2 but not Rphi target.
- No Rphi below additive s0, below global n21 best `.9989360993582488` (other
  family), below n18 `.859365582278`, below n12 `.569253308208`, and no Rphi≤0.

## Families not completed (coverage gaps)
- (b) D141⊕H3² (D1269/Rphi .874234634) n21 shears: not run.
- (c) D141⊕K6star, D141⊕K6bestR2, D141×n9bestRphi(.998936099,D5781) n21
  shears: not run.
- (d) only partial primary support≤2; no random thousands/low-syndrome/local
  neighborhoods, no local orders, no full K21 witness verification beyond s0
  from Phase53 (D4653,rank7,hitting all823542/0bad recorded there).
- Sign/order/local search not done.

## Caveats
Partial result only; no target/counterexample claim; no global minimum/all-n
proof; all numeric double; no exact certificate; no finite-only Theta(C7) claim.
`run.log` saved (progress to evals170 at44.8s; killed at wrap).

## Files
- `scripts/01_crosscheck.py`
- `outputs/01_crosscheck_partial.json`, `02_summary.json`, `run.log`
