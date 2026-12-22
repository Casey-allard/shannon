# c7-e-w5 — Phase 85 independent PTC audit of n15 D563 baseline and peer candidates

**Member:** `c7-e-w5` (Pod E `pod_e_entropy`), Phase 85, timeline `tree-6be26c8968d658d3`.
**Final status: PASS** — baseline 29/29 checks pass (0 failed); candidate snapshot `045801`: 385 distinct n15 RREF codes audited, 72 exact baseline ties, 0 strictly lower, 0 invalid near/lower; new best found: **False**.
**Write scope:** only `runs/phase85/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (3.15.0 (main, Oct  9 2026, 11:16:41) [Clang 21.0.0 (clang-2100.3.34.2)]; numpy 2.5.4).
**Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`. Rφ remains positive; no Rφ≤0, no negative R2. Finite ordered-code evaluations only: no global optimality proof, no all-n positivity proof, no Θ(C7) claim; EOH out of scope.

## Bottom line (concise PASS/FAIL)

| Item | Independent verdict |
|---|---|
| n15 D563 baseline (brief canonical RREF, pivots [0,1,2,5,9]) | **PASS** — rank 5, exact RREF, exhaustive hitting bad **0/16806** by two independent enumerations, D **563** (4 MITM splits + direct 3^15 agree, set-equal), Rφ float `0.6874849560509873` Decimal `.68748495605098631939…` (180-digit below), R2 `0.42503544806341464` > 0 |
| Candidate/new best from w1/w2/w3 outputs | **No strictly lower candidate in snapshot; all near-band candidates are exact baseline ties** — distinct audited 385, near-band 73, ties 72, near-higher 1, lower 0, invalid 0 |
| n30 = n15² / n36 = n21 D7721 ⊕ n15 propagation | **Not triggered (no lower candidate); baseline propagation dry-run audited: n30 = 2·Rφ15 and n36 = Rφ21 + Rφ15 reproduce prior records** |
| Rφ ≤ 0 or negative R2 anywhere? | **No.** Baseline Rφ>0, R2>0; all audited near-band candidates tie baseline Rφ and inherit positive R2/RJ, negative Rfull. |

## 1. Baseline audit — `outputs/ptc_phase85_baseline_audit.json`, log `outputs/01_baseline_audit.log`

Method (own implementation in `scripts/audit_lib.py`):
- `rref_mod7` / rank / pivots over F7; brief matrix verified to already be exact RREF (`K == RREF(K)`).
- Hitting: exhaustive enumeration of all `7^5 = 16807` coefficient words tested two independent ways — (A) vectorized base-7 digits in numpy, (B) pure-Python odometer incrementally adding rows; both give bad **0/16806** nonzero (0 including zero).
- `D = {d ∈ {-1,0,1}^15 : K d^T ≡ 0 mod 7}` (zero included): exact MITM syndrome matching with splits (7,8), (8,7), (6,9), (9,6) — all four sets equal; plus brute scan of all `3^15 = 14,348,907` box vectors — identical set. Validity: all rows in box, syndrome zero, unique. SHA-256 lex digest `477579e3ba387e918bd614e0c4ed51b283ce0638caaee37db2031a52bde92123`.
- Metrics: sequential prefix trie with `p(d) ∝ u^wt(d)`, `u=1/(2cos(π/7))`; `phi(C)` two-valued extremizer in float64 and Decimal (own Machin π + Taylor cos, own Decimal `phi`); computed at precisions 100 and 180; `HminusL = ln Z` identity verified to <1e−170.

Baseline exact values (float64 / 180-digit Decimal; brief float claims agree within ≤8.9e−16):

| quantity | value |
|---|---|
| Rφ | `0.6874849560509873` / `0.68748495605098631939137398114887346069579409853181974371288699302624473443464273461026205869551658491265633242069628423364114497388461712125335342240169080592230846581846535957414` |
| R2 | `0.42503544806341464` / `0.42503544806341433726032863732801512171457763714488458426138162418652986564836038552983760217448356785137797254257004441479041225139285254565127949750526929868443313363863658499644` |
| R_J | `0.30796384157479073` / `0.30796384157479248330859024620276245797557420109209023685240128706968161015165149809936347884061718302737541335137965412295991400500691201029479737681868868063840243120282574604798` |
| R_full | `-0.2749749750577499` / `-0.27497497505775135785856983828970276767422413914326038061115420035419265643314139615121574008231342548274668691373190340289689705744085864397522975809169126682245929099274619282251` |
| H−L | `1.4701731768522612` / `1.47017317685226095533157109685695493916735734772077053691222256889542086570052986173759259266275858194964765971111875858781624718618520075275600707770244399269683469540214414906966` |
| Ea | `5.228641366336081` / `5.22864136633608102234187343983436087778265126312563339614943916986196919076615532996980315311060657880896933505920747749024601626610980589904644005436498126694866095629379121739624` |
| target | `3.0789513795739736` / `3.07895137957397413007349959731811257790031032243472792345091778338390839381834346995762180484531368609785107255271710211512476042890699524433302007262902609077797556843020621441200` |
| Z | `4.349988393135243` / `4.34998839313524180696937357932033202379782053539197250499463687277721739312773071100853810293350739908038876068334956671147877914914038335177063886723984124945933791820506501985698` |
| C_full | `0.060568737339024195` / `0.0605687373390242447044061207493708815693763885525678975823835667031680896444335255676332776557696820501876627061633297484350703250866340496013879885096834099730756644745573230689682` |
| D / hitting | **563** / bad **0/16806** nonzero (total 16807) |
| rank, pivots | `5`, `[0, 1, 2, 5, 9]`; is RREF: True |

Baseline weight histogram (exact): `{"0": 1, "3": 2, "4": 4, "5": 10, "6": 12, "7": 28, "8": 44, "9": 70, "10": 98, "11": 100, "12": 106, "13": 66, "14": 20, "15": 2}`.

All 29 baseline checks pass (0 failed).

### Phase 67 w1 order-polished matrix diagnostic

The phase-67 w1 raw rows printed in its validation JSON (`pivots [0,1,3,5,7]`) are NOT the brief canonical matrix; independently auditing them gives the same D weight histogram and D=563 but Rφ = `0.68789607552801995077020127911611803234248628880105563639496772693514…` (worse than the record) and a different D set. The brief's canonical RREF (`pivots [0,1,2,5,9]`) is the record matrix and reproduces the full claimed Decimal; it is the one audited as the Phase 85 baseline. This confirms the record value belongs to the canonical RREF, not to the order in which w1's raw Rows were printed.

## 2. Candidate poll — `outputs/ptc_phase85_candidates_audit.json`, `outputs/ptc_phase85_candidate_inventory.json`

Snapshot `045801` at 2026-12-22T09:58:37Z; peer files observed: **97**; raw n15 matrix occurrences: 789; distinct RREF codes: **385**.

- Near-band (float Rφ ≤ baseline + 2e−3): **73**, each Decimal-100 audited.
- Exact baseline ties (Decimal Rφ matches baseline through ≥60 digits): **72**.
- Strictly lower: **0**.
- Near-band but higher: **1**.
- Invalid near/lower (hitting bad≠0, D invalid): **0**.

### Near-band ties (top, all exact ties at Decimal-100)

| sha16 | rank | pivots | D | float Rφ | reported min | n provenance |
|---|---|---|---|---|---|---|
| `2ba926a22ff8f6f3` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509868 | 0.6874849560509864 | 1 |
| `6c878c710642610d` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `5e0fead125fc5ac9` | 5 | [0, 1, 2, 5, 10] | 563 | 0.6874849560509868 | 0.6874849560509864 | 2 |
| `c7e127e859666f34` | 5 | [0, 1, 2, 5, 10] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `e159d763b4b1971a` | 5 | [0, 1, 2, 5, 10] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `0f332e007a52172e` | 5 | [0, 1, 2, 5, 7] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `a39b9a1fe771c65a` | 5 | [0, 1, 2, 5, 7] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `f257952b972cce10` | 5 | [0, 1, 2, 5, 8] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `ad5b949961a60cf1` | 5 | [0, 1, 2, 5, 8] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `864f225fccb5e14c` | 5 | [0, 1, 2, 5, 10] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `10516e9066fe96db` | 5 | [0, 1, 2, 5, 7] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `5c206404408fca93` | 5 | [0, 1, 2, 5, 7] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `c53a6b44aa3d48f8` | 5 | [0, 1, 2, 5, 7] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `bf338ca33b0e8188` | 5 | [0, 1, 2, 5, 7] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `ad2fddb4b1eb11d4` | 5 | [0, 1, 2, 5, 7] | 563 | 0.6874849560509868 | 0.6874849560509868 | 2 |
| `58b27fa9138f551e` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509864 | 61 |
| `ff6b6e976481415a` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509859 | 3 |
| `2e3c38794d45bdce` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509864 | 1 |
| `cf3098d4edd31b9e` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509864 | 2 |
| `ca4a81709158267c` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509864 | 1 |
| `f5eaf048c38c8794` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509864 | 1 |
| `0c220175d6e39981` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509864 | 2 |
| `3ce7b5f24fa5aa4f` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509864 | 1 |
| `5f1daf19971770df` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509864 | 1 |
| `6251ab2295542567` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509864 | 1 |
| `2a2eb21f21d56bde` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509868 | 5 |
| `d27e70fcc6a7c705` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509868 | 2 |
| `87cba17540f07084` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509868 | 1 |
| `d7e42bee8535a090` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509868 | 2 |
| `56903ffc3d990797` | 5 | [0, 1, 2, 5, 9] | 563 | 0.6874849560509873 | 0.6874849560509868 | 1 |

### Near-band but strictly worse

- `f7a7bd3dec0008b8` rank 5 pivots [0, 1, 2, 5, 8] D 563 float Rφ 0.6881558867857573 Decimal Rφ `0.688155886785756287155906989445355313413496671313606705012131283730768219623379834889453938684853212` Δfloat `0.0006709307347700921`

Worse-than-band codes are listed in the inventory with float metrics only (not Decimal-audited); they cannot beat the baseline since their float Rφ exceeds it by >2e−3 (thousands of float ulps).

Peer files observed in this snapshot:

- `members/c7-e-w1/README.md` (3713 bytes, mtime 2026-12-22T09:57:38Z)
- `members/c7-e-w1/outputs/01_baseline.json` (3267 bytes, mtime 2026-12-22T09:50:56Z)
- `members/c7-e-w1/outputs/01_baseline.log` (3287 bytes, mtime 2026-12-22T09:50:56Z)
- `members/c7-e-w1/outputs/02_colrepl.log` (3693 bytes, mtime 2026-12-22T09:51:46Z)
- `members/c7-e-w1/outputs/02_colrepl_base_state.json` (55099 bytes, mtime 2026-12-22T09:51:46Z)
- `members/c7-e-w1/outputs/03_beA.json` (88577 bytes, mtime 2026-12-22T09:56:57Z)
- `members/c7-e-w1/outputs/03_beA.log` (487 bytes, mtime 2026-12-22T09:56:57Z)
- `members/c7-e-w1/outputs/03_beA_state.json` (88577 bytes, mtime 2026-12-22T09:56:57Z)
- `members/c7-e-w1/outputs/03_gsA.json` (88537 bytes, mtime 2026-12-22T09:56:56Z)
- `members/c7-e-w1/outputs/03_gsA.log` (489 bytes, mtime 2026-12-22T09:56:56Z)
- `members/c7-e-w1/outputs/03_gsA_state.json` (88538 bytes, mtime 2026-12-22T09:56:56Z)
- `members/c7-e-w1/outputs/03_gsB.json` (88509 bytes, mtime 2026-12-22T09:56:56Z)
- `members/c7-e-w1/outputs/03_gsB.log` (489 bytes, mtime 2026-12-22T09:56:56Z)
- `members/c7-e-w1/outputs/03_gsB_state.json` (88510 bytes, mtime 2026-12-22T09:56:56Z)
- `members/c7-e-w1/outputs/03_wiA.json` (88225 bytes, mtime 2026-12-22T09:56:57Z)
- `members/c7-e-w1/outputs/03_wiA.log` (369 bytes, mtime 2026-12-22T09:56:57Z)
- `members/c7-e-w1/outputs/03_wiA_state.json` (88226 bytes, mtime 2026-12-22T09:56:57Z)
- `members/c7-e-w1/outputs/04_gauge_sample.json` (844 bytes, mtime 2026-12-22T09:57:09Z)
- `members/c7-e-w1/outputs/04_gauge_sample.log` (845 bytes, mtime 2026-12-22T09:57:09Z)
- `members/c7-e-w1/outputs/05_finalize.log` (317 bytes, mtime 2026-12-22T09:57:38Z)
- `members/c7-e-w1/outputs/05_summary.json` (14416 bytes, mtime 2026-12-22T09:57:38Z)
- `members/c7-e-w1/scripts/01_verify_baseline.py` (5102 bytes, mtime 2026-12-22T09:50:50Z)
- `members/c7-e-w1/scripts/02_colrepl.py` (4998 bytes, mtime 2026-12-22T09:51:12Z)
- `members/c7-e-w1/scripts/03_search85.py` (18166 bytes, mtime 2026-12-22T09:55:58Z)
- `members/c7-e-w1/scripts/04_gauge_sample.py` (1763 bytes, mtime 2026-12-22T09:57:04Z)
- `members/c7-e-w1/scripts/05_finalize.py` (11994 bytes, mtime 2026-12-22T09:57:37Z)
- `members/c7-e-w1/scripts/fast15.py` (11941 bytes, mtime 2026-12-22T09:49:48Z)
- `members/c7-e-w1/scripts/n15_lib85.py` (12731 bytes, mtime 2026-12-22T09:55:23Z)
- `members/c7-e-w1/scripts/n15eval.py` (12071 bytes, mtime 2026-12-22T09:49:48Z)
- `members/c7-e-w1/scripts/phi_collision.py` (1333 bytes, mtime 2026-12-22T09:49:48Z)
- `members/c7-e-w1/submission.json` (14249 bytes, mtime 2026-12-22T09:57:38Z)
- `members/c7-e-w2/outputs/01_baseline_summary.json` (567 bytes, mtime 2026-12-22T09:52:02Z)
- `members/c7-e-w2/outputs/01_baseline_validation.json` (4648 bytes, mtime 2026-12-22T09:52:02Z)
- `members/c7-e-w2/outputs/01_verify_baseline.log` (889 bytes, mtime 2026-12-22T09:52:02Z)
- `members/c7-e-w2/outputs/02_sweep_best.json` (816 bytes, mtime 2026-12-22T09:53:05Z)
- `members/c7-e-w2/outputs/02_sweep_n15.json` (25137 bytes, mtime 2026-12-22T09:53:05Z)
- `members/c7-e-w2/outputs/02_sweep_n15.log` (1426 bytes, mtime 2026-12-22T09:53:05Z)
- `members/c7-e-w2/outputs/03_saA_state.json` (1866 bytes, mtime 2026-12-22T09:56:53Z)
- `members/c7-e-w2/outputs/03_saB_state.json` (1865 bytes, mtime 2026-12-22T09:56:53Z)
- `members/c7-e-w2/outputs/03_saC_state.json` (1861 bytes, mtime 2026-12-22T09:56:53Z)
- `members/c7-e-w2/outputs/04_orderA_state.json` (2164 bytes, mtime 2026-12-22T09:56:54Z)
- `members/c7-e-w2/outputs/04_orderB_state.json` (2167 bytes, mtime 2026-12-22T09:56:55Z)
- `members/c7-e-w2/outputs/05_beam_state.json` (1276 bytes, mtime 2026-12-22T09:56:53Z)
- `members/c7-e-w2/outputs/05_ils_state.json` (1161 bytes, mtime 2026-12-22T09:56:54Z)
- `members/c7-e-w2/outputs/06_tools.json` (4724 bytes, mtime 2026-12-22T09:53:30Z)
- `members/c7-e-w2/outputs/06_tools_n15.log` (872 bytes, mtime 2026-12-22T09:53:30Z)
- `members/c7-e-w2/outputs/07_colwalk_state.json` (1452 bytes, mtime 2026-12-22T09:57:28Z)
- `members/c7-e-w2/outputs/08_validate_candidates.log` (237 bytes, mtime 2026-12-22T09:57:19Z)
- `members/c7-e-w2/outputs/08_validation.json` (4610 bytes, mtime 2026-12-22T09:57:19Z)
- `members/c7-e-w2/outputs/FINAL_SUMMARY.json` (9928 bytes, mtime 2026-12-22T09:57:51Z)
- `members/c7-e-w2/outputs/submission.json` (2905 bytes, mtime 2026-12-22T09:57:51Z)
- `members/c7-e-w2/outputs/wave_logs/beam.log` (1593 bytes, mtime 2026-12-22T09:56:53Z)
- `members/c7-e-w2/outputs/wave_logs/colwalk.log` (343 bytes, mtime 2026-12-22T09:57:10Z)
- `members/c7-e-w2/outputs/wave_logs/ils.log` (749 bytes, mtime 2026-12-22T09:56:54Z)
- `members/c7-e-w2/outputs/wave_logs/orderA.log` (527 bytes, mtime 2026-12-22T09:56:54Z)
- `members/c7-e-w2/outputs/wave_logs/orderB.log` (433 bytes, mtime 2026-12-22T09:56:55Z)
- `members/c7-e-w2/outputs/wave_logs/saA.log` (1044 bytes, mtime 2026-12-22T09:56:53Z)
- `members/c7-e-w2/outputs/wave_logs/saB.log` (1042 bytes, mtime 2026-12-22T09:56:53Z)
- `members/c7-e-w2/outputs/wave_logs/saC.log` (1044 bytes, mtime 2026-12-22T09:56:53Z)
- `members/c7-e-w2/scripts/01_verify_baseline.py` (8353 bytes, mtime 2026-12-22T09:52:00Z)
- `members/c7-e-w2/scripts/02_sweep_n15.py` (5401 bytes, mtime 2026-12-22T09:52:43Z)
- `members/c7-e-w2/scripts/03_struct_sa.py` (19150 bytes, mtime 2026-12-22T09:54:14Z)
- `members/c7-e-w2/scripts/04_order_sa.py` (8864 bytes, mtime 2026-12-22T09:54:26Z)
- `members/c7-e-w2/scripts/05_beam_ils.py` (22135 bytes, mtime 2026-12-22T09:54:54Z)
- `members/c7-e-w2/scripts/06_tools_n15.py` (11121 bytes, mtime 2026-12-22T09:53:23Z)
- `members/c7-e-w2/scripts/07_colwalk.py` (7079 bytes, mtime 2026-12-22T09:55:11Z)
- `members/c7-e-w2/scripts/08_validate_candidates.py` (8437 bytes, mtime 2026-12-22T09:56:59Z)
- `members/c7-e-w2/scripts/09_finalize.py` (10344 bytes, mtime 2026-12-22T09:57:51Z)
- `members/c7-e-w2/scripts/base_data.py` (856 bytes, mtime 2026-12-22T09:50:12Z)
- `members/c7-e-w2/scripts/dec_lib.py` (5729 bytes, mtime 2026-12-22T09:51:43Z)
- `members/c7-e-w2/scripts/n15_lib.py` (9069 bytes, mtime 2026-12-22T09:50:12Z)
- `members/c7-e-w2/scripts/search_lib.py` (8530 bytes, mtime 2026-12-22T09:51:07Z)
- `members/c7-e-w2/submission.json` (2905 bytes, mtime 2026-12-22T09:57:51Z)
- `members/c7-e-w3/outputs/00_summary.json` (29308 bytes, mtime 2026-12-22T09:57:47Z)
- `members/c7-e-w3/outputs/01_verify_baseline.json` (29062 bytes, mtime 2026-12-22T09:52:31Z)
- `members/c7-e-w3/outputs/01_verify_baseline.log` (225 bytes, mtime 2026-12-22T09:52:31Z)
- `members/c7-e-w3/outputs/02_guidance.json` (155975 bytes, mtime 2026-12-22T09:53:12Z)
- `members/c7-e-w3/outputs/02_guidance.log` (1069 bytes, mtime 2026-12-22T09:53:12Z)
- `members/c7-e-w3/outputs/03_probes.json` (677647 bytes, mtime 2026-12-22T09:53:56Z)
- `members/c7-e-w3/outputs/03_probes.log` (346 bytes, mtime 2026-12-22T09:53:56Z)
- `members/c7-e-w3/outputs/05_propagation.json` (28686 bytes, mtime 2026-12-22T09:57:23Z)
- `members/c7-e-w3/outputs/05_propagation.log` (162 bytes, mtime 2026-12-22T09:57:24Z)
- `members/c7-e-w3/outputs/critical_words.json` (4888 bytes, mtime 2026-12-22T09:52:31Z)
- `members/c7-e-w3/scripts/01_verify_baseline_85.py` (21793 bytes, mtime 2026-12-22T09:52:26Z)
- `members/c7-e-w3/scripts/02_feasibility_guidance_85.py` (25678 bytes, mtime 2026-12-22T09:53:10Z)
- `members/c7-e-w3/scripts/03_probes_85.py` (23469 bytes, mtime 2026-12-22T09:53:50Z)
- `members/c7-e-w3/scripts/04_build_submission_85.py` (11807 bytes, mtime 2026-12-22T09:57:47Z)
- `members/c7-e-w3/scripts/05_propagation_85.py` (23498 bytes, mtime 2026-12-22T09:56:34Z)
- `members/c7-e-w3/scripts/baseline_data_85.py` (7084 bytes, mtime 2026-12-22T09:52:05Z)
- `members/c7-e-w3/scripts/hit_lib.py` (5242 bytes, mtime 2026-12-22T09:50:44Z)
- `members/c7-e-w3/scripts/mitm_lib.py` (2313 bytes, mtime 2026-12-22T09:50:44Z)
- `members/c7-e-w3/scripts/neighbor_lib.py` (3862 bytes, mtime 2026-12-22T09:50:44Z)
- `members/c7-e-w3/scripts/own_lib.py` (23167 bytes, mtime 2026-12-22T09:50:44Z)
- `members/c7-e-w3/submission.json` (29308 bytes, mtime 2026-12-22T09:57:47Z)
- `members/c7-pod-e/README.md` (4417 bytes, mtime 2026-12-22T09:57:58Z)
- `members/c7-pod-e/outputs/lead_phase85_summary.json` (6161 bytes, mtime 2026-12-22T09:57:58Z)
- `members/c7-pod-e/submission.json` (7325 bytes, mtime 2026-12-22T09:57:58Z)

## 3. Propagation audit (n30 = n15², n36 = n21 D7721 ⊕ n15) — `outputs/ptc_phase85_propagation_audit*.json`

Not triggered: no strictly lower n15 candidate was found in the audited snapshot, so the n30/n36 record-improvement claims do not arise. The propagation machinery was nevertheless validated on the baseline (dry run; see `outputs/ptc_phase85_propagation_audit_baseline.json`):

- n30 baseline `2·Rφ15` = `1.374969912101972638782747962297746921391588197063639487425773986052489468869285469220524117391033280` (record prefix matches `1.3749699121019736`).
- n36 baseline `Rφ21 + Rφ15` = `1.634382766219105527875453885005520847588193785310099771034507216778707139955540098369165926197930583` (matches prior Decimal-80 record `1.634382766219105527875…`).
- baseline dry-run checks: 43 total, 0 failed.

### Structured claim scan over peer JSON/log/text files

- True improvement boolean flags (`strict_new_best_found`, `new_best_found`, `strict_decimal_improvement`, etc.): **0**.
- Explicitly-labelled Rφ fields (keys `R_phi`/`Rphi`/...) with float/Decimal value strictly below baseline by >1e−9: **0**.
- Log/text lines where an `R_phi`/`Rphi` label is followed by a value in (0.5, baseline−1e−9): **0**.

## 4. Peer snapshot status at report time

```json
{
 "c7-e-w1": {
  "exists": true,
  "n_files": 31,
  "submission": {
   "status": "BASELINE_HOLDS",
   "verdict": null,
   "summary": null
  },
  "final_files": [
   "01_baseline.json",
   "01_baseline.log",
   "02_colrepl.log",
   "02_colrepl_base_state.json",
   "03_beA.json",
   "03_beA.log",
   "03_beA_state.json",
   "03_gsA.json",
   "03_gsA.log",
   "03_gsA_state.json",
   "03_gsB.json",
   "03_gsB.log",
   "03_gsB_state.json",
   "03_wiA.json",
   "03_wiA.log",
   "03_wiA_state.json",
   "04_gauge_sample.json",
   "04_gauge_sample.log",
   "05_finalize.log",
   "05_summary.json",
   "README.md",
   "submission.json"
  ],
  "last_mtime_utc": "2026-12-22T09:57:38Z"
 },
 "c7-e-w2": {
  "exists": true,
  "n_files": 43,
  "submission": {
   "status": "FINAL",
   "verdict": "BASELINE_ONLY_NO_STRICT_IMPROVEMENT",
   "summary": null
  },
  "final_files": [
   "01_baseline_summary.json",
   "01_baseline_validation.json",
   "01_verify_baseline.log",
   "02_sweep_best.json",
   "02_sweep_n15.json",
   "02_sweep_n15.log",
   "03_saA_state.json",
   "03_saB_state.json",
   "03_saC_state.json",
   "04_orderA_state.json",
   "04_orderB_state.json",
   "05_beam_state.json",
   "05_ils_state.json",
   "06_tools.json",
   "06_tools_n15.log",
   "07_colwalk_state.json",
   "08_validate_candidates.log",
   "08_validation.json",
   "FINAL_SUMMARY.json",
   "README.md",
   "submission.json",
   "submission.json"
  ],
  "last_mtime_utc": "2026-12-22T09:58:14Z"
 },
 "c7-e-w3": {
  "exists": true,
  "n_files": 23,
  "submission": {
   "status": null,
   "verdict": null,
   "summary": null
  },
  "final_files": [
   "00_summary.json",
   "01_verify_baseline.json",
   "01_verify_baseline.log",
   "02_guidance.json",
   "02_guidance.log",
   "03_probes.json",
   "03_probes.log",
   "05_propagation.json",
   "05_propagation.log",
   "README.md",
   "critical_words.json",
   "submission.json"
  ],
  "last_mtime_utc": "2026-12-22T09:58:27Z"
 },
 "c7-pod-e": {
  "exists": true,
  "n_files": 3,
  "submission": {
   "status": "NO genuine improvement below n15 D563 Rphi.6874849560509868/no\u22640; w5 FINAL PASS docs,w1 FINAL COMPLETE docs;w2/w3 outputs present final docs pending;w1 exhaustive17748 evals+probe574+short4workers2203props none below;n30/n36 unchanged; only w2/w3 final docs pending.",
   "verdict": null,
   "summary": null
  },
  "final_files": [
   "README.md",
   "lead_phase85_summary.json",
   "submission.json"
  ],
  "last_mtime_utc": "2026-12-22T09:57:58Z"
 }
}
```

## 5. Artifacts

- `scripts/audit_lib.py` — own F7/hitting/D/MITM/trie/Decimal library.
- `scripts/01_audit_baseline.py` → `outputs/ptc_phase85_baseline_audit.json`, `outputs/01_baseline_audit.log`.
- `scripts/02_scan_and_audit.py` → `outputs/ptc_phase85_candidates_audit.json`, `outputs/ptc_phase85_candidate_inventory.json`, `outputs/ptc_phase85_poll_<tag>.json`, `outputs/02_scan*.log`.
- `scripts/03_audit_propagation.py` → `outputs/ptc_phase85_propagation_audit_baseline.json` (and `_<sha16>.json` for a lower candidate), logs `outputs/03_propagation*.log`.
- `scripts/04_final_report.py` → `README.md`, `submission.json`, `outputs/ptc_phase85_report.json`, `outputs/ptc_phase85_report.txt`.

## 6. Verdict and limitations

**PASS.** Baseline n15 D563 exact: rank5 pivots[0,1,2,5,9], exhaustive hitting 0/16806 by two independent enumerations, D=563 by four MITM splits + direct 3^15 scan, Decimal180 Rphi/R2/RJ/Rfull reproduced. No new best: all audited near-band candidates exact ties or worse, no invalid candidate.

Finite audits only. The search by w1/w2/w3 is stochastic/partial; absence of a lower candidate in the audited outputs is not a proof that none exists, and nothing here proves Rφ>0 asymptotically or changes the corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`. EOH out of scope.
