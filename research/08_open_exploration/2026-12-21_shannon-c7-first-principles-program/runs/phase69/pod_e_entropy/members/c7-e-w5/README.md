# c7-e-w5 — Phase 69 independent PTC audit: PASS (baselines exact; w2 new n18 best D2069 verified; R_phi still positive)

**Member:** `c7-e-w5` (`p69-w5`), Pod E `pod_e_entropy`, Phase 69.
**Timeline ref:** `tree-6be26c8968d658d3`.
**Write scope:** only `runs/phase69/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (3.15.0, numpy 2.5.4, scipy 1.18.1).
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`. All finite ordered-code evaluations are exact for the specified code; stochastic search is not a global optimality proof, no all-n positivity proof, no Theta(C7) claim; EOH out of scope.

## Bottom line (concise PASS/FAIL)

| Item | Independent verdict |
|---|---|
| **n15 baseline** D563, canonical identity RREF rows from PHASE69_BRIEF | **PASS** — rank 5, pivots `[0,1,2,5,9]`, rows are RREF, hitting bad **0 / 16806** (exhaustive over F7^5), D **563** (MITM 7+8, MITM 6+9, direct 3^15 all agree; digest `6a71381c…`), R_phi exact Decimal70 `0.687484956050986319391373981148873460695794098531819743712886993026255` (float `0.6874849560509873`) |
| **n18 baseline** D1689, `block_diag(K15, line(1,2,3))` from PHASE69_BRIEF | **PASS** — rank 6, pivots `[0,1,2,5,9,15]`, rows are RREF, hitting bad **0 / 117648** (exhaustive over F7^6), D **1689 = 3 x 563** (MITM 9+9 and 8+10 agree; equals exact Cartesian `D15 x Dline`, digest `42355a62…`), R_phi exact Decimal70 `0.839975619004636643425494162141596622596040592326133229646757603641232` (float `0.8399756190046332`) |
| **NEW n18 best from w2** (`outputs/best_known.json`, also `final_summary.json`, `03_search_summary.json`, all `w*_state.json`) | **PASS — NEW n18 R_phi record** exact Decimal70 `0.820148703660028165857767889573380878146407734779547047446448609530270` (float `0.8201487036600268`), delta vs baseline `-0.019826915344608477567726272568215744449632857546586182200308994110962`; rank 6, pivots `[0,1,2,3,5,9]`, hitting bad **0 / 117648**, D **2069** (MITM 9+9, 8+10, 10+8 agree; every d satisfies K d^T = 0 mod 7), digest `3a34cd5b…`; R2 `0.5210083565049718908…`; positive. |
| **Parent-flagged w2 n18 candidate** `.8201612758671692` (D2069) | **PASS** — independently reproduced Decimal70 R_phi `0.820161275867168799260231056142660320796033773050030991088136007041663` (float `0.8201612758671666`); R2 float `0.5210033463093322`, R_J `0.37158423649860817`, R_full `-0.3661345472349451`, D 2069, bad 0/117648. Superseded by the newer w2 best `.820148703660029` above. |
| R_phi <= 0 or negative R2 anywhere? | **No.** New n18 best has R_phi > 0, R2 > 0; still above n9 `.429682791149131`. No candidate with R_phi <= 0 found in any scanned sibling output. |
| Peer poll (w1/w2/w3, pod_s) | w1 n15 best remained at baseline `.6874849560509868` through all snapshots taken during this audit; w2 superseded several n18 candidates (`.835256882426`, `.832375946687`, `.826431492598`, `.820161275867`) with `.820148703660029` D2069. Final peer scan summary in `outputs/ptc_phase69_report.json` / `ptc_phase69_peers_audit.json`. |

## 1. Baseline audit — `outputs/ptc_phase69_baseline_audit.json`, log `outputs/01_baselines.log`

Method: library `scripts/audit_lib.py` (independent F7 / hitting / D-MITM / brute / phi / float+Decimal trie), plus a **second naive dict-trie implementation** and a two-valued-extremer check of `phi(C)` written inside `scripts/01_baselines.py`.

- `rref_mod7` / rank / pivots over F7; verify rows equal their own RREF.
- Hitting: enumerate **all** `7^rank` coefficient vectors, test every nonzero word for a coordinate in `{3,4}`.
- `D = {d in {-1,0,1}^n : K d^T == 0 (mod 7)}` (zero included) by exact meet-in-the-middle syndrome matching with two splits; n15 additionally by brute enumeration of all `3^15 = 14,348,907` box vectors; n18 additionally as the exact Cartesian product `D15 x D_line`.
- Sequential prefix-trie statistics with `p(d) ∝ u^{wt(d)}`, `u = 1/(2cos(pi/7))`, in float64 and 70-digit Decimal; `H - L = ln Z` checked to `< 1e-60`; naive trie agrees within `1.1e-14` (n15) / `2.4e-14` (n18).
- Brief claims all reproduced: max |float - brief| = `7.2e-16` (n15), `1.07e-14` (n18); "exact Decimal" brief prefixes `.68748495605098631939` and `.83997561900463664342` are truncations of our Decimal70 values (difference `< 1.4e-20` / `< 5.5e-20`).
- Provenance: the PHASE69 n15 rows equal the RREF of the Phase-67 final w1 record after its stated column order (`ORDER_P67`), giving pivots `[0,1,2,5,9]`; the PHASE69 n18 rows equal Phase-67 w2 `outputs/best_known.json` `K` exactly.

**Baseline values (float64 / exact Decimal70):**

| quantity | n15 baseline | n18 baseline |
|---|---|---|
| R_phi | `0.6874849560509873` / `0.687484956050986319391373981148873460695794098531819743712886993026255` | `0.8399756190046332` / `0.839975619004636643425494162141596622596040592326133229646757603641232` |
| R2 | `0.42503544806341464` / `0.425035448063414337260328637328015121714577637144884584261381624186543` | `0.5062866591520647` / `0.506286659152067319499440228893405139312737734640160536543580424611122` |
| R_J | `0.30796384157479073` | `0.38921505266343903` |
| R_full | `-0.2749749750577499` | `-0.19372376396909852` |
| H-L | `1.4701731768522612` | `1.764207812222712` |
| Ea | `5.228641366336081` | `5.992889329447285` |
| target | `3.0789513795739736` | `3.5289884265796934` |
| C_full | `0.060568737339024195` | `0.035605161609234826` |
| Z | `4.349988393135243` | `5.836946568352741` |
| D | `563` (3 independent computations agree) | `1689` = `563 x 3` (Cartesian exact) |
| hitting | `0/16806` (total 16807) | `0/117648` (total 117649) |
| rank, pivots | `5, [0,1,2,5,9]` | `6, [0,1,2,5,9,15]` |

Line(1,2,3) factor: rank 1, pivots `[0]`, hitting bad `0/6`, D=3 (`[[-1,-1,1],[0,0,0],[1,1,-1]]`), R_phi Decimal70 `0.1524906629536503240341201809927231619002464937943134859338706106149056`. Lift identities checked at Decimal70: `R_phi(18) - R_phi(15) - R_phi(line) = 7.14e-71`; `R2(18) - R2(15) - R2(line) = 7.31e-71`.

## 2. New n18 best from w2 — `outputs/ptc_phase69_new_best_audit.json`, log `outputs/03_new_best_audit.log`

The audit script reads w2's outputs and independently evaluates every distinct rank-6 6x18 candidate record it contains. At audit time there were **134 distinct 6x18 candidate matrices** in w2 outputs; the 12 distinct matrices with claimed R_phi < 0.8203 were audited deeply (135 checks, 0 failures).

### 2.1 Current w2 best (equals `best_known.json`)

`K18_best` (RREF rows, pivots `[0,1,2,3,5,9]`):

```
[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],
 [0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],
 [0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],
 [0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],
 [0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],
 [0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
```

- rank **6**, pivots `[0,1,2,3,5,9]`, rows are exactly RREF.
- Hitting: **bad 0 / 117,648** nonzero words (117,649 total) by exhaustive scan of F7^6.
- D: **2069**; MITM splits 9+9, 8+10, 10+8 all give the same 2069-row set (digest `3a34cd5b9c87a46b3f2245e9e8f68f6c4dd061360773cf7b62b9ba4a9f14368c`); every reported d satisfies `K d^T = 0 mod 7`; all d unique and in `{-1,0,1}^18`.
- Weight histogram: `{0:1, 3:2, 4:4, 5:12, 6:16, 7:38, 8:68, 9:100, 10:152, 11:184, 12:274, 13:412, 14:414, 15:262, 16:104, 17:24, 18:2}` (total 2069; no weight 1 or 2).
  Note: this is **different** from the D1689 baseline histogram, yet Z is equal to 15 digits; `u = 1/(2cos(pi/7))` satisfies `u^3 - 2u^2 - u + 1 = 0` (residual `1e-73` at Decimal70), so different integer weight enumerators can give the same Z. Z recomputed directly from the histogram in Decimal70 agrees with the trie Z to `7.7e-71`.
- Exact stats (70-digit Decimal; float64 in parentheses):
  - R_phi `0.820148703660028165857767889573380878146407734779547047446448609530270` (`0.8201487036600268`)
  - R2 `0.521008356504971890817095990912725393473224867392198213195894017414507` (`0.5210083565049679`)
  - R_J `0.371550226071576258607469329578994978162013007243367213014573412349838` (`0.37155022607156596`)
  - R_full `-0.366134547234944770865391760945192772458576210540207338554415633357279` (`-0.36613454723494465`)
  - H-L `1.764207812222713146397885316228345927000828817264924644294667082674651` (`1.7642078122227094`) = ln Z
  - Ea `6.359843424194514652563341934984383364694653323195957266240061865100671`, target `3.745073971007465758864822510750642310504377260134188050339790529663742`, C_full `0.03408358381113030580249588149557289609435473541247580779104772729024173`
- Improvement over n18 baseline: `ΔR_phi = -0.019826915344608477567726272568215744449632857546586182200308994110962` (exact Decimal70); R2 change `+0.0147216973529…` (regresses but stays positive); R_J and R_full also improve. R_phi > 0, R2 > 0, R_phi > n9 `.429682791149131`.
- **NEW n18 best confirmed.** w2's embedded claims (R_phi .820148703660029, R2 .5210083565049728, R_J .37155022607157884, R_full -.36613454723494376, D 2069, rank 6, pivots, hit_bad 0, E_a, target, C_full, Z) all agree with our independent values within `1.3e-14`.

### 2.2 Parent-flagged candidate `.8201612758671692`

Found in w2 `w*_state.json` `archive_top` (three distinct representatives tied; see audit JSON). Audited from scratch:

- rank 6, pivots `[0,1,2,3,5,9]`, hitting bad **0 / 117648**, D **2069** (three MITM splits agree; digest `e783e591b8dc3df5f10be96ed811a0fd4c225f1f7eaf54621b3f2fcefcdcc3d7`).
- R_phi exact Decimal70 `0.820161275867168799260231056142660320796033773050030991088136007041663` (float `0.8201612758671666`); R2 `0.5210033463093322` (float), R_J `0.37158423649860817`, R_full `-0.3661345472349451`; delta vs baseline `-0.019814343137467844165263105998936301800006819276102238558621596599569`.
- Parent-quoted values (.8201612758671692, R2 .5210033463093384, R_J .37158423649861794, R_full -.36613454723494376) agree within `9.8e-15`.
- **PASS**, superseded by `.820148703660029`.

### 2.3 Other audited superseded candidates

All 12 distinct matrices with claimed R_phi < 0.8203 pass every check: values `.8201487036600281/.820148703660029` (3 distinct tied codes incl. `best_known` candidate), `.8201601732874404` (3), `.8201612758671692` (3), `.8202624855098715` (3). All have rank 6, D 2069, hit bad 0, R_phi > 0. The `best_known.json` rows are one of the three tied `.820148703660` representatives (cand1; digest `3a34cd5b…`); the other two tied representatives (digests `66142b4a…`, `96b11ffc…`) have the same weight histogram (hence same Z), same R2/R_J/R_full and same R_phi to all 70 Decimal digits. Which of the tied representatives is chosen does not change any reported statistic.

## 3. Peer polling / sibling scan

`scripts/02_scan_peers.py` scans JSON outputs under `phase69/pod_e_entropy/members/{c7-e-w1,c7-e-w2,c7-e-w3,c7-pod-e}` and the Phase-69 root, plus (separately marked origin `pod_s`) `phase69/pod_s_spectral`. It extracts every 15/18-column integer matrix, dedupes by (RREF rowspace, evaluation order), and independently evaluates rref/rank/pivots, exhaustive hitting, D with two MITM splits, float trie stats, embedded-claim comparison, and Decimal70 audit of the lowest candidates / any candidate near or below baseline. Snapshot metadata (file list, mtimes, sizes, distinct candidate counts, lowest per dimension) is written to `outputs/ptc_phase69_peers_audit.json`; the final aggregate is `outputs/ptc_phase69_report.json` / `.txt` with log `outputs/04_final_report.log`.
During polling: w1 n15 never beat baseline `.6874849560509868`; w2 progressed through `.835256882426`, `.832375946687`, `.826431492598`, `.820161275867`, `.820160173287`, `.820262485510`, then `.820148703660029` (D2069). Earlier n18 candidates are superseded; the latest w2 `best_known.json` is the audited `.820148703660029` candidate above.

**Final peer snapshot `2026-12-22T00:31:18-0500`** (`outputs/ptc_phase69_peers_audit.json`, log `outputs/02_scan_peers.log`): **38 JSON files** scanned (all final artifacts present: w1 `final_best.json`, `summary.json`, `submission.json`, archives/checkpoints; w2 `best_known.json`, `final_summary.json`, `06_validation.json`, `w*_state.json`, `submission.json`; pod root `PHASE69_RESULTS.json`, `POD_REPORT.json`, `ROSTER.json`, `lead_phase69_summary.json`; w3 outputs), **579 distinct candidate evaluations**, **579 valid codes** (all rank 5/n15 or rank 6/n18 with hitting bad 0, D verified with two MITM splits), **4 deep-flagged new-bests** (the three tied `.820148703660028…` representatives plus `.820160173287439…`; the focused audit additionally covers all 12 candidates with claimed R_phi < 0.8203), **0 candidates with R_phi <= 0**, **0 unresolved claim failures**, **0 attribution ambiguities** (every embedded claim in final peer JSONs agrees with our independent evaluation within 1e-11 relative / 1e-11 absolute tolerance). Lowest n15 found: `.6874849560509863…` D563 (tie with baseline, pivot `[0,1,2,5,9]` identity and equivalent permuted-order w1 representations); lowest n18 found: `.82014870366002816585…` D2069, rank 6, pivot `[0,1,2,3,5,9]`, hitting bad 0/117648. Final aggregate verdict: **PASS** (`outputs/ptc_phase69_report.json` / `.txt`, log `outputs/04_final_report.log`).

## 4. Files

- `scripts/audit_lib.py` — independent from-scratch F7 / hitting / D-MITM / brute / phi / float+Decimal trie library.
- `scripts/01_baselines.py` → `outputs/ptc_phase69_baseline_audit.json`, `outputs/01_baselines.log`.
- `scripts/02_scan_peers.py` → `outputs/ptc_phase69_peers_audit.json`, `outputs/02_scan_peers.log`.
- `scripts/03_new_best_audit.py` → `outputs/ptc_phase69_new_best_audit.json`, `outputs/03_new_best_audit.log`.
- `scripts/04_final_report.py` → `outputs/ptc_phase69_report.json`, `outputs/ptc_phase69_report.txt`, `outputs/04_final_report.log`.
- `scripts/05_watch_peers.py` → `outputs/peer_watch.log` (snapshot metadata of sibling outputs over polling).
- `submission.json` — machine-readable verdict summary.
