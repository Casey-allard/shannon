# c7-e-w5 — Phase 67 independent PTC audit: PASS (baselines exact; w1 new n15 best & w2 lifted n18 best verified)

**Member:** `c7-e-w5` (Pod E `pod_e_entropy`), Phase 67, timeline `tree-6be26c8968d658d3`.
**Final status: PASS** — 58/58 baseline checks + 17/17 new-candidate checks pass; peer candidate scan: 3573 claim comparisons, 8 multi-matrix attribution ambiguities resolved to sibling matrices, 0 unresolved failures, 0 candidates with Rφ≤0.
**Write scope:** only `runs/phase67/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (3.15.0, numpy 2.5.4, scipy 1.18.1).
**Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`. Finite ordered-code evaluations only: stochastic search is not a global optimality proof, no all-n positivity proof, no Θ(C7) claim; EOH out of scope.

## Bottom line (concise PASS/FAIL)

| Item | Independent verdict |
|---|---|
| n15 baseline `K15` | **PASS** — rank 5, pivots `[0,1,2,4,5]`, hitting bad **0/16806** (exhaustive), D **539** (MITM 7+8 = direct 3^15 enumeration, sets equal), Rφ `.7019461729036831534…` (float `.7019461729036829`) |
| n18 baseline `K18 = K15 ⊕ line(1,2,3)` | **PASS** — rank 6, pivots `[0,1,2,4,5,15]`, hitting bad **0/117648** (exhaustive), D **1617** = 539×3 (MITM = exact cartesian D15×Dline), Rφ `.8544368358573334774…` (float `.8544368358573311`) |
| **NEW w1 n15 best** (D563, order-polished) | **PASS — new n15 Rφ record** `.68748495605098631939…` (float `.6874849560509877`), Δ vs baseline `−.014461216852696834`; rank 5, pivots `[0,1,3,5,7]`, hitting bad **0/16806**, D **563** (two MITM splits + direct 3^15 agree), K rows RREF. R2 `.425035448063414337…` also improves baseline R2 `.4291714627587311` |
| **NEW w2 lifted n18 best** (`best_known.json`) | **PASS — new n18 Rφ record** `.83997561900463664342…` (float `.8399756190046332`), Δ vs baseline `−.014461216852696834`; rank 6, pivots `[0,1,2,5,9,15]`, hitting bad **0/117648**, D **1689 = 3×563** (two MITM splits agree), order identity, K rows RREF. R2 `.506286659152067319…` also improves baseline `.510422673847382` |
| Is the n18 record an exact lift of the n15 record? | **YES** — 60-digit exact: `Rφ18 − Rφ15 − Rφ_line = −3.0e−58`; `R2_18 − R2_15 − R2_line = −2.9e−58` (line(1,2,3) factor: Rφ `.15249066295365032403…`, R2 `.081251211088653…`). `w2 K18 = block_diag(K15[:,order], line)`; same D factor 3× and same Rφ gain. |
| Rφ ≤ 0 or negative R2 anywhere? | **No.** Both new candidates have Rφ>0 and R2>0. No candidate with Rφ≤0 found in any scanned sibling JSON. |
| Sibling outputs (w1/w2/w3/w4) | Scanned every JSON under `members/` at final pass: 0 claim disagreements for the audited candidates (see `outputs/ptc_phase67_peers_audit.json`). w3 intermediate .696/.8486 superseded (not needed, but its JSON structures were parsed harmlessly). |

## 1. Baseline audit — `outputs/ptc_phase67_baseline_audit.json`, log `outputs/01_baseline_audit.log`

Method: library `scripts/audit_lib.py` written from scratch.

- `rref_mod7` / rank / pivots over F7.
- Hitting: enumerate **all** `7^rank` coefficient vectors, test every nonzero word for a coordinate in `{3,4}`.
- `D = {d ∈ {-1,0,1}^n : K d^T ≡ 0 (mod 7)}` (includes zero) by exact meet-in-the-middle syndrome matching; for n15 cross-checked against brute enumeration of all `3^15 = 14,348,907` box vectors; for n18 cross-checked against exact cartesian product `D15 × Dline` (set equality, 1617 rows).
- Sequential prefix-trie statistics with `p(d) ∝ u^{wt(d)}`, `u = 1/(2cos(π/7))`, computed in float64 and independently at 70-digit `Decimal` (own π via Machin + Taylor cos, own `phi_dec` two-valued extremizer). `phi(C)` spot-checked against scipy SLSQP multi-start (never below formula), explicit attained two-valued distribution, and 120k random-simplex samples (no violation; max `phi−H = −6.86e−4`).
- Cross-checks: Phase65 w1 `n15eval.py` (identical to 0.0 for n15), Phase66 w5 `ptc_lib.trie_stats` dict trie (n15 Δ ≤ 2.2e-15, n18 Δ ≤ 1.6e-14 — float accumulation order only).

**Baseline values (float64 / exact 70-digit Decimal):**

| quantity | n15 baseline | n18 baseline |
|---|---|---|
| Rφ | `0.7019461729036829` / `0.701946172903683153414401716018326028470618280894711308959036737918712` | `0.8544368358573311` / `0.854436835857333477448521897011049190370864774689024794892907348533700` |
| R2 | `0.4291714627587311` | `0.510422673847382` |
| R_J | `0.3182126942523382` | `0.3994639053409865` |
| R_full | `−0.1876798872364418` | `−0.10642867614778817` |
| H−L | `1.4701731768522608` | `1.7642078122227125` |
| Ea | `5.02670794485529` | `5.790955907966493` |
| target | `2.9600403388104235` | `3.4100773858161424` |
| C_full | `0.06251426854509566` | `0.03674883664773277` |
| Z | `4.349988393135242` | `5.83694656835274` |
| D | `539` | `1617` |
| hitting | `0/16806` (total 16807) | `0/117648` (total 117649) |
| rank, pivots | `5, [0,1,2,4,5]` | `6, [0,1,2,4,5,15]` |

All PHASE67_BRIEF claims matched within ≤ 1.34e−14 (float64 rounding order); brief "exact Decimal" digits `.7019461729036831534` and `.8544368358573334774` reproduced to 19 decimal places (own Decimal values agree to < 5e−19). `H−L = ln Z` verified to < 2e−67 at 70-digit Decimal.

Line(1,2,3) factor: rank 1, pivots `[0]`, hitting bad `0/6`, D=3 (MITM = direct), Rφ `.15249066295365032403…`, R2 `.081251211088653…`, R_J `.08125121108865213`, R_full `.08125121108865258`, H−L `.2940346353704521`.

## 2. New candidates audit — `outputs/ptc_phase67_new_best_audit.json`, log `outputs/03_audit_new_best.log`

### 2.1 NEW n15 best from w1 (`outputs/02_checkpoint.json` → `best`)

```
K15_best = [[1,0,3,0,4,0,1,0,2,1,0,0,0,0,0],
            [0,1,2,0,0,0,3,0,0,1,0,0,0,0,6],
            [0,0,0,1,0,0,0,0,0,0,2,0,5,3,0],
            [0,0,0,0,0,1,0,0,0,4,0,0,0,0,5],
            [0,0,0,0,0,0,0,1,5,0,0,5,3,0,0]]
order = [0,1,3,2,4,7,10,6,11,14,8,12,9,13,5]
```

- Rows are exactly RREF (pivots `[0,1,3,5,7]`), rank 5.
- Hitting: **bad 0 / 16,806** nonzero words (16,807 total) by exhaustive scan of F7^5.
- D: **563**; MITM split 7+8, MITM split 6+9, and brute enumeration of all `3^15` box vectors give identical sets (SHA-256 digest `1782749bd184b5d5b5b75e10653307ec71db8f663cc3ab904556997251f534f1`).
- Exact metrics in the stated coordinate order (60-digit Decimal; float64 in parentheses):
  - Rφ `0.68748495605098631939137398114887346069579409853181974371266` (`0.6874849560509877`)
  - R2 `0.42503544806341433726032863732801512171457763714488458426122` (`0.42503544806341464`)
  - R_J `0.30796384157479248330859024620276245797557420109209023685380` (`0.30796384157478984`)
  - R_full `−0.27497497505775135785856983828970276767422413914326038061083` (`−0.2749749750577499`)
  - H−L `1.47017317685226095533157109685695493916735734772077053691166` (`1.4701731768522621`) = ln Z, Z = `4.349988393135243`
  - Ea `5.228641366336081`, target `3.0789513795739736`, C_full `0.0605687373390242`
- Improvement over baseline: `ΔRφ = −0.0144612168526968340230277348694525677748241823628915652463767` (exact Decimal 60); `ΔR2 = −0.0041360146953168…`.
- **NEW n15 best confirmed**, Rφ still positive (`R2 > 0`).
- Claim agreement: w1 claimed Rφ `.6874849560509868` (matches our Decimal/float to 8.9e−16), R2 `.42503544806341464` (0.0), R_J `.3079638415747943` (4.4e−15), R_full `−.2749749750577495` (4.4e−16), H−L `1.4701731768522612` (8.9e−16), Ea/target exact, D 563, rank 5, pivots `[0,1,3,5,7]`, bad 0.

### 2.2 NEW n18 best from w2 (`outputs/best_known.json`)

```
K18_best = [[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0,0,0,0],
            [0,1,0,2,0,0,0,3,0,0,0,0,6,0,3,0,0,0],
            [0,0,1,0,0,0,2,0,0,0,0,5,0,3,0,0,0,0],
            [0,0,0,0,0,1,0,0,5,0,5,3,0,0,0,0,0,0],
            [0,0,0,0,0,0,0,0,0,1,0,0,5,0,3,0,0,0],
            [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
order = identity [0..17]
```

File rows equal the PHASE67 parent-message literal rows exactly. Rows are RREF (pivots `[0,1,2,5,9,15]`), rank 6.
- Hitting: **bad 0 / 117,648** nonzero words (117,649 total) by exhaustive scan of F7^6.
- D: **1689 = 3 × 563**; MITM split 9+9 and split 8+10 give identical sets.
- Exact metrics (60-digit Decimal; float64 in parentheses):
  - Rφ `0.83997561900463664342549416214159662259604059232613322964623` (`0.8399756190046332`)
  - R2 `0.50628665915206731949944022889340513931273773464016053654313` (`0.5062866591520647`)
  - R_J `0.38921505266344546554770183776815247557373429858736618913568` (`0.38921505266343903`)
  - R_full `−0.19372376396909837561945824672431275007606404164798442832836` (`−0.19372376396909852`)
  - H−L `1.76420781222271314639788531622834592700082881726492464429109` (`1.764207812222712`) = ln Z, Z = `5.836946568352741`
  - Ea `5.992889329447285`, target `3.5289884265796934`, C_full `0.035605161609234826`
- Improvement over baseline: identical `ΔRφ = −0.014461216852696834023…`; R2 improves by `.0041360146953147…`; Rφ still positive (`R2 > 0`).
- **NEW n18 best confirmed.**
- Lift identity (60-digit): `Rφ18 − Rφ15_new − Rφ_line = −3.0e−58`; `R2_18 − R2_15_new − R2_line = −2.9e−58`. w2 describes it as `K18 = block_diag(K15[:,order], line(1,2,3))`, so D factor 3 and equal Rφ gain are exactly consistent.
- Claim agreement: w2 claimed Rφ `.8399756190046381` (Δ 4.9e−15), R2 `.5062866591520687` (Δ 4.0e−15), R_J `.3892150526634497` (Δ 1.07e−14), R_full `−.19372376396909718` (Δ 1.34e−15), D 1689, rank 6, pivots `[0,1,2,5,9,15]`, hit_bad 0. All within 2e−14.

**Scope of "new best":** these are the best *audited* finite rank-5 n15 / rank-6 n18 ordered hitting codes among sibling outputs at the final scan; w1's search is stochastic and incomplete, so this is not a global optimum proof and does not assert positivity/non-positivity for all n.

## 3. Sibling candidate scan — `outputs/ptc_phase67_peers_audit.json`, log `outputs/02_peers_audit.log`

`scripts/02_peers_audit.py` scans every JSON under `members/c7-e-w1..w4`, `members/c7-pod-e` and `phase67/*.json` (excluding this member), extracts every r×n integer matrix with r = expected rank (5 for n=15, 6 for n=18; 2 dual-basis matrices of other ranks are recorded and excluded), and evaluates each distinct (rowspace, evaluation order) independently: rref, exhaustive hitting, D by MITM with a second split, float trie metrics, and for the top-12 lowest-Rφ candidates per dimension a 60-digit Decimal audit + brute `3^15` D check (n=15). Claims embedded in the peer JSON are attributed only to the nearest record dict and compared (≤1e−11 relative tolerance). w1's `parents` list contains bare 5×15 matrices (crossover parent pool); those are audited as matrices with the checkpoint's evaluation order, not as records with claims.

**Final peer scan (2026-12-22T00:03:37-0500):** 34 JSON files, **428 distinct valid candidate evaluations** (192 n15, 236 n18; all 428 have hitting bad 0 and two-split D agreement), **40** distinct ordered candidates beat the old baselines, **3573 claim comparisons**, **8 multi-matrix attribution ambiguities resolved to the sibling matrix**, **0 unresolved failures**, max |claimed−computed| among agreed claims = 2.98e−14, **0 candidates with Rφ≤0**.
- Lowest n15 found: `.68748495605098631939137398114887346069579409853181974371257` (D563, pivots `[0,1,2,5,9]` = w2's column-permuted representation of the w1 new n15 best; Decimal agrees with the w1-ordered form to 1e−58).
- Lowest n18 found: `.83997561900463664342549416214159662259604059232613322964623` (D1689, pivots `[0,1,2,5,9,15]`, w2 `best_known.json` and 02/03/04/05 outputs).
- w3 intermediate `.8486226336` (D1641) is superseded by the w2 lift; w3's outputs were parsed harmlessly (no false candidate claims).
- The report is in `outputs/ptc_phase67_report.json` / `.txt` (log `outputs/04_final_report.log`).

## 4. Files

- `scripts/audit_lib.py` — independent from-scratch F7 / hitting / D-MITM / brute / phi / float+Decimal trie library.
- `scripts/01_baseline_audit.py` → `outputs/ptc_phase67_baseline_audit.json`, `outputs/01_baseline_audit.log`.
- `scripts/02_peers_audit.py` → `outputs/ptc_phase67_peers_audit.json`, `outputs/02_peers_audit.log`.
- `scripts/03_audit_new_best.py` → `outputs/ptc_phase67_new_best_audit.json`, `outputs/03_audit_new_best.log`.
- `scripts/peer_watch.sh` → `outputs/peer_watch.log` (poll metadata of sibling outputs).
- `scripts/04_final_report.py` → `outputs/ptc_phase67_report.json`, `outputs/ptc_phase67_report.txt`, `outputs/04_final_report.log` (aggregate PASS, 58 baseline + 17 new-best checks + 3573 peer claim comparisons, 8 attribution ambiguities resolved, 0 unresolved failures).
- `submission.json` — machine-readable verdict summary.
