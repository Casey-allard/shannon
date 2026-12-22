# c7-e-w2 — Phase 66: n18new = n15new ⊕ line and additive n21/n24 combos

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, parent `c7-pod-e`) |
| Phase / tree | 66 / `tree-6be26c8968d658d3` |
| Write scope | only this member directory |
| Status | **FINAL — n18new verified; no new n21/n24 record** |
| Headline n18new | rank **6**, pivots `[0,1,2,4,5,15]`, hitting bad **0 / 117648** (brute), D **1617**, R_phi **.8544368358573498** (full product D-trie; additive .8544368358573413) |
| Previous n18 | D153 ⊕ K6_Rphimin, rank6, D1683, R_phi **.8559356846309796** (brief .8559356846309742); n18new improves by **.001498848774** |
| n21 | no new combo beats old D153⊕C1: new A .9987935772450358, B 1.0069274988109957, old **.9887710714387508** |
| n24 | no new combo beats old D153²: new A 1.1512842401986205, B 1.131628964052755, C 1.7088736717146977, old **1.1181765605792249** |

Corridor unchanged: `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.
These are finite additive constructions, not an all-n proof or a Θ(C7) claim.

## 1. Independent evaluator and n15new baseline saved-output check

`scripts/lib_eval.py` is a fresh implementation (standard library + numpy) of RREF/rank over F7, exact `phi(C)` two-valued extremizer, brute hitting, signed-kernel meet-in-the-middle D extraction, and the full prefix-trie sequential evaluation (order 0..n−1). No prior phase code is imported.

Factor records were independently recomputed from the RREF rows in the briefs (saved to `outputs/01_verify_factors.json`; all checks pass, wall 0.03 s):

| Factor | rank | pivots | hitting bad / nonzero (brute) | D | R_phi | R2 | R_J | R_full | H−L |
| :--- | ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| n15new | 5 | [0,1,2,4,5] | 0 / 16806 | 539 | .7019461729036909 | .4291714627587333 | .3182126942523320 | −.18767988723644136 | 1.4701731768522652 |
| line123 `[1,2,3]` | 1 | [0] | 0 / 6 | 3 | .1524906629536505 | .08125121108865302 | .08125121108865302 | .08125121108865302 | .2940346353704522 |
| K6_Rphimin | 2 | [0,1] | 0 / 48 | 11 | .29684740434135803 | .17195478994956348 | .14589101945006488 | .04817111107854677 | .5880692707409045 |
| n9 C1 | 3 | [0,1,6] | 0 / 342 | 41 | .42968279114913055 | .2614514876514815 | .2026295731376715 | −.047144442520557606 | .8821039061113567 |
| n12 D153 | 4 | [0,1,2,3] | 0 / 2400 | 153 | .5590882802896151 | .33406636697896497 | .25179456745262696 | −.14440468029020348 | 1.1761385414818086 |

n15new was also checked against the saved Phase 65 outputs:

- `runs/phase65/pod_s_spectral/w1_n15_anneal/outputs/03_validate_best_n15.json`: `K15_best` equals the brief RREF exactly; our rank/D/hitting/`E_a`/`target` equal saved values exactly; max abs differences for R_phi, R2, R_J, R_full are +3.997e−15, +8.88e−16, −1.78e−15, −4.44e−16; max |EC diff| 6.66e−16.
- `runs/phase65/pod_s_spectral/w5_phase65_audit/outputs/phase65_w1_new_record_verification.json`: rank5, D539, bad0; R_phi .7019461729036856 (ours +5.33e−15), R2 +4.44e−16, R_J −3.11e−15, R_full −4.44e−16; C_full diff 2.78e−17.
- These are float64/φ-rounding differences (~1e−15), not different values. The brief's .7019461729036891 lies between the saved w1/w5 readings and ours.

## 2. n18new construction and verification (`outputs/02_n18new.json`)

Construction: block rows `[n15new rows | 0^3]` plus `[0^15 | 1,2,3]` (18 columns, 6 rows). It is already RREF.

| Quantity | Independent result |
| :--- | ---: |
| rank / pivots | **6** / `[0,1,2,4,5,15]` |
| nonzero codewords brute checked | **117648** = 7^6−1 |
| hitting bad | **0** |
| D direct MITM split 9+9 | **1617** |
| D direct MITM split 8+10 | 1617; equal to 9+9 (signed tuples and weights) |
| D(product D15new × Dline) | **1617**; signed set exactly equals direct D; max weight diff 3.47e−18 |
| R_phi | **.8544368358573498** (full product D-trie); direct D-trie .8544368358573489; additive level-array sum .8544368358573413 |
| R2 | **.5104226738473869** |
| R_J | **.3994639053409532** (direct .3994639053409563; additive .39946390534098475) |
| R_full | **−.10642867614778861** |
| H−L | **1.764207812222724** |
| E_a / target / C_full | 5.79095590796649 / 3.4100773858161406 / .03674883664773287 |

Checks vs brief predictions: rank6, D1617, bad0 exact; R_phi +1.01e−14, R2 +8.88e−16, R_J −3.88e−14, R_full −1.61e−15, H−L +1.20e−14 (all float64 φ/summation rounding). Full product trie vs additive arrays: max scalar difference R_phi 8.44e−15, R_J 3.15e−14, R2/R_full 4.44e−16; level arrays EC 1.27e−14, Elog 6.66e−15, Ephi 5.55e−15, EH 5.22e−15. Direct D-trie and full product D-trie agree to R_phi 9e−16.

n18new beats the previous n18 record D153⊕K6min (independently recomputed: rank6, D1683, bad0/117648, R_phi **.8559356846309796**, brief .8559356846309742) by **.001498848774** (−0.175%). It remains positive and far above n9 .429682791149.

## 3. Additive combos (`outputs/03_combos.json`)

All products were built as explicit block-diagonal rows, RREF/rank checked, and tested with brute nonzero hitting where rank ≤ 8. Every materialized product also has an independent direct-MITM D check: direct D signed set equals the product D set exactly, with max weight difference 3.47e−18. Full explicit product D-trie statistics were computed for every product except n24_C; additive factor level arrays match the full product trie to ≤8.7e−14 (R_phi), ≤1.4e−12 (R_J), ≤5.4e−14 (R2).

| Combo | rank | D | hitting bad / nonzero | R_phi | R2 | R_J | R_full | H−L |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| n18 old = D153⊕K6min | 6 | 1683 | 0 / 117648 | .8559356846309796 | .5060211569285329 | .3976855869026350 | −.09623356921165671 | 1.7642078122227196 |
| n21 A = n15new⊕K6min | 7 | 5929 | 0 / 823542 | .9987935772450358 | .6011262527082897 | .46410371370202963 | −.13950877615789414 | 2.058242447593156 |
| n21 B = n18new⊕line | 7 | 4851 | 0 / 823542 | 1.0069274988109957 | .5916738849360326 | .4807151164294514 | −.02517746505913543 | 2.058242447593169 |
| n21 old = D153⊕C1 | 7 | 6273 | 0 / 823542 | **.9887710714387508** | .5955178546304438 | .4544241405896754 | −.19154912281076086 | 2.058242447593175 |
| n24 A = n18new⊕K6min | 8 | 17787 | 0 / 5764800 | 1.1512842401986205 | .6823774637968967 | .5453549247915133 | −.0582575650692414 | 2.3522770829636217 |
| n24 B = n15new⊕C1 | 8 | 22099 | 0 / 5764800 | 1.131628964052755 | .6906229504101846 | .5208422673909450 | −.23482432975699918 | 2.3522770829636297 |
| n24 C = n18new² | 12 | 2614689 | structural (see below) | 1.7088736717146977 | 1.0208453476947739 | .7989278106819127 | −.21285735229557723 | 3.528415624445448 |
| n24 old = D153² | 8 | 23409 | 0 / 5764800 | **1.1181765605792249** | .6681327339579024 | .5035891349066093 | −.28880936058040696 | 2.3522770829636137 |

- **n21:** neither new option beats the old absolute record D153⊕C1. A is worse by +.010022505806; B is worse by +.018156427372. Old record remains lowest among these (`old record our .9887710714387508`, brief .9887710714387481).
- **n24:** none of the three new options beats old D153². A worse by +.033107679619; B worse by +.013452403474; C worse by +.590697111135. D153² remains lowest among these additive candidates (`our 1.1181765605792249`, brief 1.1181765605792).
- **n24_C n18new²:** rank12 (pivots `[0,1,2,4,5,15,18,19,20,22,23,33]`), D=1617²=2,614,689. Brute hitting over 7^12 is infeasible; hitting is proved structurally: for any nonzero coefficient pair `(a,b)`, at least one block is nonzero, and each n18new block was brute-verified hitting (bad0/117648), so that block has a coordinate in {3,4}. Its exact sequential statistics are the additive concatenation of the two independently computed n18new factor tries (proved by block independence; verified on all materializable products). Full explicit 2.6M-leaf trie was not materialized.
- Exact additive prediction checks vs brief: n21 A R_phi +3.59e−14, R2 +2.90e−13; n21 B R_phi −4.22e−15; n21 old R_phi +2.66e−15; n24 A R_phi −3.79e−13; n24 B R_phi −2.45e−13; n24 C R_phi −3.02e−13; n24 old R_phi +2.49e−14. All are float64 approximations to the same values.

## 4. Honest limits

- All numeric values are deterministic float64 evaluations of exact finite combinatorial objects; no rational/interval certificate was produced. "Exact" above means exact enumeration/product structure, with observed rounding at ~1e−13 or below.
- Hitting for n18new, n21 A/B/old, n24 A/B/old and all factors is brute over every nonzero coefficient vector; n24_C uses the exact structural direct-sum proof from the brute-verified n18new factor.
- D product set equality was checked by direct MITM for n18new, n18 old, both n21 new options, n21 old, n24 A, n24 B and n24 old; n24_C D is exact by the block-separation theorem and has 2,614,689 leaves (not materialized).
- No new search was performed in this member; only the requested constructions and comparisons. No global optimality claim among all additive or non-additive subspaces; no R_phi≤0/all-n positivity proof; no unconditional Θ(C7) claim.

## 5. Files and reproduction

| File | Content |
| :--- | :--- |
| `scripts/lib_eval.py` | independent evaluator (RREF, φ, brute hitting, MITM D, full trie, additive levels) |
| `scripts/01_verify_factors.py` | factor records + saved Phase 65 n15new comparison |
| `scripts/02_n18new.py` | n18new construction, brute hitting, D splits/product, full product trie |
| `scripts/03_combos.py` | n18 old, n21/n24 combos, ranks/hitting/D/metrics/comparisons |
| `outputs/01_verify_factors.json` | all factor metrics/levels/checks |
| `outputs/02_n18new.json` | n18new full result and checks |
| `outputs/03_combos.json` | all combo results, full trie vs additive, direct D checks |
| `outputs/04_final_summary.json` | compact machine-readable summary |
| `submission.json` | member submission |

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase66/pod_e_entropy/members/c7-e-w2
for s in 01_verify_factors 02_n18new 03_combos; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/$s.py
done
```
Total runtime ~10 s on the pinned Python.
