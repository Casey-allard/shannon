# Phase 50 / Pod S / worker `c7-s-w1` — broad n12 R_phi shear scan over screened n9 bases

**Write scope:** only `runs/phase50/pod_s_spectral/w1_multi_base_shears/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**No n12 R_phi below the D141 record `.5692533082091198` found, and no R_phi≤0 counterexample.**
- Screened **2405 n9 hitting bases** (5 known + 2400 random common-base shears over four K6 bases; 16.92 s): known n9bestRphi remains the lowest n9 R_phi `.429682791149`; best random n9 base has R_phi `.449338067` (many distinct φ give same value).
- Scanned **all 343 s∈F7^3 shears** for **11 bases** (known C1 validation + 10 top random unique bases): **3773 evaluations, 73.39 s**. Best n12 R_phi remains known C1 s=[0,0,0]: **.5821734541027817** (D=123, R2=.3427026987401347, RJ=.283880784226318, Rfull=.0341067685680954, Ea=3.665535821365, target=2.158496975282, Cfull=.111625725111). Best random-base min R_phi `.6018287302486593` at s=[0,0,0]. Best R2 found `.1912863440498578` (base Rphi_min_r319, s=[3,6,5], R_phi=.655872804562).
- Prior five-base scan Phase44 refs also above record: min R_phi by base n9bestRphi .582173454, n9bestgap .609059909, n9bestR2 .616756646, orbit5 .625041983, orbit6 .625667455.
- **No beat of `.5692533082091198`; no R_phi≤0.** No L-variation/local K9 mutation×343 runs due wrap. No finite-only Θ claim.

## 1. Base screening (`outputs/01_screen_bases.json`, 16.92 s)

- Known bases validated: n9bestR2 .006290758767/.516431574789; n9bestRphi .261451487651/.429682791149; orbit6split .271504684115/.481310713513; orbit5split .111998319064/.480685241426; bestgap .125286163881/.483797849567.
- Random common-base family K(φ) rows `[v1|φ[:,0]],[v2|φ[:,1]],[0|L]` for four K6 bases (lead, Kstar, R2min, Rphi-min); 600 random φ each (2400 total), all hitting; D9 sizes33–41. Lowest random n9 R_phi **.449338067** (R2 .253206) for Rphi_min-family bases; top40 list and K rows saved. No random n9 base beat known C1 `.429682791149`.

## 2. All343 shear scans (`outputs/02_scan_shears_many.json`, 73.39 s)

For each base K9: verified rank3/hitting bad0; enumerated D9=K⊥∩D9; for all s∈F7^3 built D12 = (D9,0) ∪ (preimages of −s with v=(1,1,6)) ∪ (preimages of s with −v), weights u1^wt; evaluated R_phi/R2/RJ/Rfull/Ea/target/Cfull via Phase36 n21 prefix-DP evaluator. 11×343=3773 evals.

| base | D9 | D12 range | min R_phi (s) | min R2 (s) | sec |
| :--- | ---: | :--- | :--- | :--- | ---: |
| known_C1_n9bestRphi | 41 | 119–169 | **.582173454103 (s[0,0,0])** | .278329658040 (s[1,4,5]) | 9.08 |
| Rphi_min_r84 | 33 | 99–161 | .601828730249 (s0) | .207823275086 (s[3,6,2]) | 6.89 |
| Rphi_min_r127 | 33 | 99–161 | .601828730249 | .201934957606 (s[2,3,2]) | 10.73 |
| Rphi_min_r189 | 33 | 99–161 | .601828730249 | .198227421942 (s[3,4,1]) | 8.04 |
| Rphi_min_r214 | 33 | 99–161 | .601828730249 | .195805952078 (s[5,5,4]) | 6.65 |
| Rphi_min_r225 | 33 | 99–161 | .601828730249 | .213079705227 (s[2,0,3]) | 5.24 |
| Rphi_min_r293 | 33 | 99–161 | .601828730249 | .198227421942 (s[4,2,5]) | 5.38 |
| Rphi_min_r319 | 33 | 99–161 | .601828730249 | **.191286344050** (s[3,6,5]) | 5.13 |
| Rphi_min_r328 | 33 | 99–161 | .601828730249 | .207823275086 (s[1,1,1]) | 5.39 |
| Rphi_min_r466 | 33 | 99–161 | .601828730249 | .191286344050 (s[0,0,2]) | 4.76 |
| Rphi_min_r531 | 33 | 99–161 | .601828730249 | .213983755848 (s[1,4,5]) | 5.74 |

Best R_phi witness overall: known C1 s=[0,0,0], full K12 rows = C1 rows with last3 `[0,0,0]` appended to each of first3 rows plus row4 `[0_9|1,2,3]`; D=123; values in BEST_Rphi JSON (R2 .342702698740, R_phi .582173454103, RJ .283880784226, Rfull .034106768568, Ea3.665535821365, target2.158496975282, Cfull.111625725111). This is same as product n9bestRphi⊗L3 already found; does not beat D141 Phase29/47 record `.569253308209`.

## 3. Coverage/limits

- 11 bases×343 shears done; screening2405 bases. No L choice variation (8 hitting lines), φ representative beyond common-base family, GL2/row changes, or local K9 mutation×all343 done due lead wrap.
- No R_phi<.5692533082091198, no R_phi≤0; R_phi all positive. D-trie float64; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_screen_bases.py` (16.92 s), `02_scan_shears_many.py` (73.39 s).
- `outputs/01_screen_bases.json`, `02_scan_shears_many.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
