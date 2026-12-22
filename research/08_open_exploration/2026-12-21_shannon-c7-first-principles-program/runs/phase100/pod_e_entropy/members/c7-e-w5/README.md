# Phase100 c7-e-w5 — Independent PTC audit (UPDATED after w3 Z correction)

**Verdict: PASS AFTER MANDATORY w3 Z CORRECTION + scope correction.** Old w3 `03_dfs_*_c21` all-three claim is **INVALID** (wrong Z). Corrected results: c21 proved for n21 and n24new via corrected 03 (exact Decimal/integer DFS), and for n30new via optimized float-gap DFS `05_opt_n30_c21.json`; c12 proved for n21 and n24new via optimized float-gap DFS; **c12 n30new NOT proved (node cap)**. Literal `H_B` over `a∉rowspace(K)` is 1 and must be replaced by `a|_W≠0`.

## 0. The w3 Z error and correction
- **Old (invalid):** `ZD = sum_pairs u^w = (Z_true−1)/2`, missing the zero row and factor 2 (D is sign-symmetric). Pair masses `2u^w/ZD` were inflated by `Z_true/ZD`:
  - n21: `2.2927318108357193…`
  - n24new: `2.2103165871598979…`
  - n30new: `2.1115922035728730…`
  Thus old forced-zero pruning was unsound; old `03_dfs_n21_c21` (31 nodes), old `03_dfs_n24_c21` (31 nodes), old `03_dfs_n30_c21` (31479 nodes, mtime 10:26:30) are all rejected.
- **Correct:** `Z = 1 + 2 Σ_pairs u^w`. w3 script now uses `Decimal(1)+Decimal(2)*sum(...)`. My exact `Z` from full D (`01_base_audit.json`) equals w3 corrected formula to >60 digits:
  - n21 `7.832192218161070491736…`
  - n24new `10.509473441956600183053…`
  - n30new `18.922399020411323030148…`

## 1. Corrected w3 DFS audit (mtime/content checked)
| output | status | nodes | closed_rank | closed_end | evidence |
|---|---|---|---|---|---|
| `03_dfs_n21_c21.json` (10:32:39) | corrected, proved | 487 | 244 | 0 | exact Decimal/integer DFS; c=.010540394276586788662… |
| `03_dfs_n24_c21.json` (10:32:47) | corrected, proved | 11889 | 5945 | 0 | exact Decimal/integer DFS; c same |
| `03_dfs_n30_c21.json` (10:26:30) | **STALE/REJECTED** | 31479 | 15740 | 0 | old wrong-Z output; not accepted |
| `05_opt_n30_c21.json` (10:35:48) | corrected, proved | 4509 | 73 | 0 | optimized float-gap DFS; pruned_S 2182; min_gap_force 4.60e−6, min_gap_prune 3.40e−5 |
| `05_opt_n21_c12.json` (10:34:34) | corrected, c12 proved | 26847 | 1527 | 0 | min_gap_force 3.72e−7, min_gap_prune 1.32e−5; pruned_S 11897 |
| `05_opt_n24_c12.json` (10:35:39) | corrected, c12 proved | 84599 | 4315 | 0 | min_gap_force 2.32e−7, min_gap_prune 6.60e−6; pruned_S 37985 |
| `05_opt_n30_c12.json` (10:37) | **NOT PROVED (cap)** | 11095 | 1098 | 0 | `ok=false, proved=false`, elapsed 83.5s; node cap hit, c12 n30 not closed |

- `05_opt` logic audited: same forced-zero DFS plus valid `S⊆span(F)` prune (if assumed-nonzero rows S lie in span of forced-zero rows F, any functional vanishing on F also vanishes on S ⇒ contradiction, so branch closes). Decisions are float64 but reported classification gaps (`min_gap_force`, `min_gap_prune`) are ≥2.3e−7 ≫ float64 rounding ~1e−15; thresholds are exact Decimal-derived. Accepted as robust float-gap proof, not exact rational arithmetic. c21 n21/n24 are exact Decimal/integer DFS.
- **Net corrected status:** c21 `outside≥.0105403942765868` proved for **n21, n24new, n30new**; c12 `outside≥.0681757329404058` proved for **n21, n24new** only (n30 pending). Since c21>.01054039 > Bmax21=.00499564578, the **outer-A=n21 hyperplane no-beat case is recovered for all three B** after correction.
- c12 n30 not closed (node cap) does not reopen outer A=n12: ideal-rate exclusion below (margins >.000396).

## 2. Independent exact base verification
Kernels rebuilt from pinned rows; `D_B` built independently (MITM n21/n24; exact coset decomposition n30); sets byte-equal to w1/w2 D arrays.

| B | n | rank K | D | dim W=span(D) | dim ker K | defect | Z | exact Rφ(0) |
|---|---|---|---|---|---|---|---|---|
| n21 | 21 | 7 | 7721 | 13 | 14 | 1 | 7.8321922181610704917… | 79 digits = pinned |
| n24new | 24 | 8 | 22755 | 14 | 16 | 2 | 10.5094734419566001830… | 79 digits = pinned |
| n30new | 30 | 10 | 355543 | 19 | 20 | 1 | 18.9223990204113230301… | 79 digits = pinned |

D digests: n21 `a2c86ba19b091cc5…`, n24new `3cf2fe205693a47a…` (=Phase95), n30new `e4940adf60cb58d2…` (=Phase95). Exact Decimal80 Rφ (`03_exact_Rphi.json`): `0.9468978101681192084…`, `1.0992368116137702827…`, `1.3656332195674500541…` match pinned strings. Weight enumerators and Z mixture identities confirmed to 120 digits.

## 3. Literal H_B counterexamples (scope correction)
W strict subset ker K; witnesses `a∈ann(W)\rowspace(K)` (P0=1, not rate counterexamples):
- n21 witness `[0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0]`
- n24new `[6,1,0,0,0,…]`
- n30new `[0,0,0,0,0,1,0,0,0,0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0]`
All independently verified: annihilate all D, not rowspace(K), P0=1. **No literal `H_B≤H_thr` accepted.**

## 4. Corrected-domain `H_B^W` and thresholds
- Weight≤2 exact max `P0=.90908101997352494` for all B: pairs n21 (1,6), n24new (4,9), n30new (10,15). Weight-1 max .745250678962933.
- w1 final search `.909081019973525` nonzero-W; w2 search `.909081019973525` nonzero-W, direct full-a check matches. Search-only.
- Exact: `H_thr21=.9894596057234142265…`, `H_thr12=.9318242670595941857…`; `c21=.0105403942765857734…`, **`c12=.068175732940405814250…` (not .068158)**; `Bmax21=.004995645777776147…`, `Bmax12=.032312056216634542…`; `H_crit_no_beat21=.9950043542222239…`; gain at H*=.909081: n21 `−.004539896445236`, n12 `−.001184904054244`.
- w3 c21 corrected proof gives outside≥.01054039 > Bmax21 → gain<δp* strictly; H_B^W≤.9894596<H_thr21 also holds. c21 proof suffices for no-beat.

## 5. Scope: rank split & outer n12
- Valid theorem requires `rank(U|_W)≥2` (ambient rank≥2 is NOT enough). If `rank(U|_W)≤1` but image not in span(t_A), hyperplane case still applies. Remaining open case: `U(W)⊆span(t_A)`, `Uy=ℓ(y)t_A`; `P(ℓ∈{±1})≤p*` unproved (search-only P1max .49685349/.49845663/.51019044 <p*).
- Outer A=n12 ideal effective-rate lower bounds at p* (exact R_B(0), R12_min=.5555363850341766): B=n21 `0.0454716887707…` (+.00039623 vs γ), n24new `0.0459140203022…` (+.00083856), n30new `0.0456976461627…` (+.00062219). Hence A=n12 cannot beat γ even ideally, independent of c12 n30.

## 6. Worker docs/poll status at cutoff 10:36:59 EST
- w1: scripts 01–03 + outputs (no README/submission yet); `02_hw_search.json` final nonzero-W matches .909081.
- w2: scripts 01–03, dfs.cpp, outputs incl `02_H_search.json` .909081; C++ c12 DFS still running (no result file at cutoff).
- w3: corrected scripts/outputs as table above; no README/submission yet.
- My c12 audit attempt `04_audit_c12_dfs.py` did not finish; superseded by w3 optimized `05_opt` results audited in `06_corrected_w3_audit.json`.

## 7. Reproduce
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.
Scripts: `01_base_audit.py`, `02_span_audit.py`, `03_exact_Rphi.py`, `04_audit_c12_dfs.py` (incomplete attempt), `05_ptc_summary.py`, `06_corrected_w3_audit.py`.
Outputs: `01_base_audit.json`, `02_span_audit.json`, `03_exact_Rphi.json`, `05_ptc_summary.json`, `06_corrected_w3_audit.json` + logs.

**Limits:** finite B only; c21 corrected n30 and c12 n21/n24 use float-gap optimized DFS (gaps ≥2.3e−7); c12 n30 not closed (node cap); effective-rank1 functional gap open; recurrence-only, no Θ claim, corridor unchanged.
