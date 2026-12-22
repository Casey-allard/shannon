# Phase 89 / W4 — independent factor/product verification and additive records

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase89, tree-6be26c8968d658d3)
**Write scope:** `runs/phase89/pod_s_spectral/w4_independent_products/` only.
**Full-kernel MITM/direct D rebuild used; no D-slicing.**

## 0. Bottom line

### (1) New n9 D47 record — K variant discrepancy resolved

Two RREF matrices appear in Phase88 outputs:
- JSON `new_records.n9_order_optimized_record.K`:
  `[[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]]`;
- w1 `06_validate_newbest_gsC_latest.json order_optimized_K` /
  `PHASE88_RESULTS.md`:
  `[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]`.

**Independent full-kernel MITM4+5 verification found both are distinct RREF
representatives with identical D/metrics to float precision:**
D=**47**, rank3, hittingbad0/342, Z=2.4159773526158603, D-weight hist
`[1,0,0,2,2,4,10,18,10,0]`, **Rphi `.41896528721671067`** (lead Decimal
`.4189652872167109784`, diff−3e−16), **R2 `.1427565657923504`**
(lead `.1427565657923510`), RJ/Rfull/E/target/Cfull in JSON. Both hit all
342 nonzero. The discrepancy is only which RREF matrix was written in which
file; **no numerical discrepancy**. w1 variant is named canonical
`K9_w1`; direct products use it, and JSON variant has same metrics.

### (2) Direct full products vs additive sums

Factor witnesses independently verified full-kernel:
- n18new D2069, Rphi `.8201487036600725`;
- n21current D7721, Rphi `.9468978101684291`;
- n12current D153, Rphi `.5590882802896218`;
- n9 Kopt D47, Rphi `.41896528721671067`.

Direct full D sets materialized via cartesian product of full-kernel factor D:
- **n27=n18⊕n9:** D=**97,243**, direct Rphi `1.2391139908745492`,
  R2 `.663764922294078`; additive predicted (our float factors)
  `1.2391139908767832` / `.6637649222973845`; diffs −2.23e−12 / −3.31e−12
  (float64 accumulation rounding over27 levels; matches lead additive
  values within ~2e−12). Direct full metrics in JSON.
- **n30=n21⊕n9:** D=**362,887**, direct Rphi `1.3658630973940715`,
  R2 `.7463355730030807`; additive predicted
  `1.3658630973851398` / `.7463355729895016`; diffs +8.93e−12 / +1.36e−11
  (float64 rounding over30 levels). Lead additive target
  `1.3658630973848302`; direct within ~9e−12. Factor theorem:
  product distribution => prefix conditionals factorwise independent;
  Rphi/R2/RJ/Rfull/E/target additive, Cfull/Z multiplicative, exact in
  exact arithmetic; magnitudes of rounding flagged.

### (3) Additive records (factor theorem arithmetic, exact products)

| record | decomposition | D | rank | Rphi | R2 | RJ | Rfull | E | target | Cfull | Z |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **n48** | n21⊕n18⊕n9 |750,813,203|16|**2.186011801045212**|1.267343929494536|.874928547076687|−.958833109209289|16.898233517975|9.950737822164|.000124412896558|110.449032027191|
| **n51** | n21²⊕n9 |2,801,850,527|17|**2.312760907553569**|1.349914580186653|.919547188297111|−1.060873881113012|18.033640600631|10.619336595457|.000070601249569|148.203866356604|
| **n54** | n21²⊕n12 |9,120,917,673|18|**2.45288390062648**|1.541224381373277|1.084132302036666|−1.080755318567537|19.019537897153|11.199894646501|.000040300796379|198.864449963119|

- **n48** vs old lead record2.1906430246775965:
  **improvement `.004631223632384`** (lead predicted .0046312236327366;
  diff3.5e−13 factor rounding). Equivalence arithmetic verified:
  n39⊕n9 = (n21+n18)+n9 = n30⊕n18 = (n21+n9)+n18 =2.186011801045212
  (within factor rounding). New n48 record.
- **n51** prior DP min with old factors `.2.3218677222700927`; new
  n51=2.312760907553569 → **improvement `.009106814716524`** (new record).
- **n54** prior DP min old factors `2.4528839006258547` used the same
  decomposition n21²+n12; new arithmetic2.45288390062648 differs only
  +6.25e−13 rounding → **not a new record** (same existing decomposition/
  record within rounding). Lead prior check flagged.
- **No Rphi≤0/counterexample; all lifts positive; no finite-only Θ(C7)
  claim.**

## 1. Method / files

- MITM full D rebuilds: n18 split9+9 D2069; n21 split10+11 D7721; n12
  split6+6 D153; n9 split4+5 D47; direct cartesian D27 D97243 and D30
  D362887 materialized (no slicing); fast_stats full stats/EC in JSON.
- Full hitting checks all nonzero coefficient rows (up to823,542 n21; n18
  117,648; n12 2400; n9 342); ranks as above.
- Additive products use exact factor metrics; D products/ranks sums by
  product theorem; no materialization attempted for 7e8–9e9 scale records.
- Wall2.85s.
- [scripts/01_phase89_verify.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase89/pod_s_spectral/w4_independent_products/scripts/01_phase89_verify.py>)
- [outputs/01_phase89_verify.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase89/pod_s_spectral/w4_independent_products/outputs/01_phase89_verify.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase89/pod_s_spectral/w4_independent_products/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase89/pod_s_spectral/w4_independent_products/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
