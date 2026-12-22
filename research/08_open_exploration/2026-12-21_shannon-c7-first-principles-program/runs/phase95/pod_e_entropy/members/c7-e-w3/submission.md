# c7-e-w3 Phase 95 submission — FINAL

**Role:** baseline verification, F2 formula theorem/tests, validator,
all-copy propagation thresholds.  No global Θ(C7) claim; corridor unchanged.

## Verified current baseline records

- **n27 = K18 D2069 ⊕ K9 D47**: rank 9, pivots `[0,1,2,3,5,9,18,20,22]`,
  full hitting scan **bad0 / 40,353,606**, D=**97,243** via Cartesian and
  direct (14,13) MITM, digest `cd1f409f…36dd946`,
  `R_phi=1.23911399087673914426274184135993288820436368936666614206829564647499…`
  matching AUTH27 to <1e-130 for all metrics.
- **n30new = F2 B-first `[[U,K21],[K9,0]]`, U[:,5]=−t\***: rank 10, pivots
  `[0,2,4,5,9,10,11,12,13,20]`; hitting by F2 factor theorem (K21 bad0/823542,
  K9 bad0/342); T21 cosets 0,±t* sizes 7721/7517/7517 (MITM and independent
  F7^7 syndrome DP); D=**355,543**=11·7721+36·7517, digest `e4940adf…2aa8`;
  weighted Z21 constant over all 823,543 targets;
  `R_phi=1.36563321956745005411152613144783130934270477276549451682642752121184…`
  matching AUTH30NEW <1e-150; Δ(old additive−new)=
  `0.00022987781738013277752772419536808760…`.

## F2 formula and exact tiny tests (75/75 PASS)

With `q_y ∝ u^{wt(y)} Z_m(−Uy)` the decomposition
`R_phi(new)=R_phi_pref(q)+Σ_y q_y R_phi(T_m(−Uy))` is exact for all
`K_m,K_9,U`. If `K_m` is hitting, Fourier vanishing gives
`Z_m(t)=const` and `q_y=p9(y)`, so
`R_phi(new)=R_phi(9)+Σ_{y∈D9}p9(y)R_phi(T_m(−Uy))` is exact.
Non-hitting `K_m` counterexample: Z_m varies and p9 formula fails by
0.026796903…, while corrected q formula remains exact.  Tiny brute cases
also verify D-formula, weights, marginals, Z product and U=0 additivity.

## Propagation / thresholds (baseline Phase94 factor table)

DP over `{3,6,9,12,15,18,21,24,30new}` reproduces current n27/n30/n57/n60.
**Correction:** current n48 is `30new+18=2.185781923227478…`, not the stale
brief value 2.186011801044…; hence lowering n27 improves n48 only if
`x27<1.2388841130593590` (Δ>0.00022987781738).

Key all-copy thresholds (full tables in `outputs/03_propagate_thresholds.json`):

| candidate | auto lengths | key conditional thresholds |
|---|---|---|
| lower n27 | 27 only | n48 <1.23888411305936; n51 <1.21314255661380; n54 <1.22644195031293 (2 copies); n57 <1.21564735681977; n60 <1.20854845982745 (**2·27+6**, easier than single-copy 1.20795823354) |
| lower n30 | `{30+21k}∪{48+21k}` | n57 <1.34216658551049; n60 <1.35697216199813 (2 copies); n63 <1.34410138377535 (**2·30+3**, easier than single-copy 1.33470734005); n66 <1.35880132723890 |
| lower n18 | `{18+21k}∪{27+21k}` | n36 <0.81719138310955; n42 <0.79847410799744; n45 <0.81366049803659; n51 <0.81252303684229; n54 <0.81850113440675; n57 <0.81719138310955 |

DP periodic families `30+21k`/`48+21k` (n30new) and `18+21k`/`27+21k`
(n18) verified to NMAX=300.

## Validator

`scripts/04_candidate_validator.py` checks rank/RREF, hitting (F2/block
factor theorems or full brute/projective scan), exact D (F2 cosets,
Cartesian, MITM), exact Decimal metrics, LOWER/TIE/WORSE and threshold
propagation.  Self-tests on baseline n18/n27/n30 all TIE and PASS.

**Bonus:** w1-reported n24 F2 mix `[[U,K21],[K3,0]]` (K3=[[1,2,3]],
U[:,0]=−t*) independently validated by w3: rank 8, D=22,755,
`R_phi=1.0992368116137702827292274094384518782140527388852955470126…`,
**lower** than current n24 1.0993884731217695… by 0.0001516615080…;
7/7 checks PASS.  This is a peer candidate, not discovered by w3; other
peer-reported new records (n33…n51) were not validated here and are **not**
in the baseline DP of `03`.

## Files

`README.md`, `submission.json`, `scripts/{own_lib,hit_lib,mitm30_lib,baseline_data_95,01_verify_baselines,02_f2_small_exact,03_propagate_thresholds,04_candidate_validator}.py`,
and `outputs/` JSON+logs for all runs listed in `submission.json`.
