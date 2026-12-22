# c7-e-w5 / p68-w5 — Phase 68 independent PTC audit: **PASS**

**Member:** `c7-e-w5` (`p68-w5`, Pod E `pod_e_entropy`), Phase 68, timeline `tree-6be26c8968d658d3`.
**Final status: PASS** — 77/77 factor checks + 80/80 product checks + 98/98 peer-claim comparisons pass; 0 failed; 0 unresolved claim disagreements.
**Write scope:** only `runs/phase68/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (Python 3.15.0, numpy 2.5.4).
**Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`. Finite ordered-code evaluations only; no global-optimality/all-n claim; EOH out of scope.

## Bottom line

| Item | Independent verdict |
|---|---|
| n15 D563 factor (canonical RREF rows) | **PASS** — rank 5, pivots `[0,1,2,5,9]`, hitting bad **0/16806**, D **563** (MITM and direct `3^15` enumeration agree), Rφ exact `.6874849560509863193913739811488734606957940985318197437128…` (float `.6874849560509873`, brief `.6874849560509868`, Δ 4.4e−16). All brief stats R2/RJ/Rfull/H−L/Ea/target/Cfull/Z reproduced. |
| K6_Rphimin factor | **PASS** — rank 2, pivots `[0,1]`, hitting bad **0/48**, D **11** (MITM = direct `3^6`), Rφ exact `.2968474043413580240593243258670596325745465224837476893932…` (brief `.29684740434135826`). |
| n9 C1 factor | **PASS** — rank 3, pivots `[0,1,6]`, hitting bad **0/342**, D **41** (MITM = direct `3^9`), Rφ exact `.4296827911491300394628315783631082538116940130880591088119…` (brief `.429682791149131`). |
| **n21 = n15 ⊕ K6min** | **PASS — NEW n21 Rφ record** `.9843323603923443434506983070159330932703406210155674331061…` (float full trie `.984332360392357`, brief `.984332360392345`). Rank 7, pivots `[0,1,2,5,9,15,16]`, hitting bad **0/823542** (exhaustive brute), D **6193** = 563×11 (two MITM splits + factor cartesian agree), R2 `.596990238012977400…`, RJ `.453854861024856626…`, Rfull `−.226803863979204704…`, H−L `2.058242447593165337…`. |
| **n24 = n15 ⊕ n9C1** | **PASS — NEW n24 Rφ record** `1.1171677472001163588542055595119817145074881116198788525248…` (float full trie `1.1171677472001802`, brief `1.117167747200118`). Rank 8, pivots `[0,1,2,5,9,15,16,21]`, hitting bad **0/5764800** (exhaustive brute), D **23083** = 563×41 (two MITM splits + factor cartesian agree), R2 `.686486935714895463…`, RJ `.510593414712460737…`, Rfull `−.322119417578309540…`, H−L `2.352277082963617529…`. |
| Additivity (exact) | **PASS** — full product 70-digit Decimal trie equals factor sums/products: Rφ, R2, RJ, Rfull, H−L, Ea, target, lnZ, H additive; Z, C_full multiplicative. Max abs residual **4.99e−67** (n21), **4.81e−66** (n24); prefix-trie levels EP/EL/EC/EH equal factor-block concatenation to **≤5.13e−67**. |
| New records vs old | **PASS** — old n21 (D153⊕C1) exact Rφ `.988771071438745245125904168552049158104411395239881854228219…`, new improves by **.0044387110464009016752…** (brief predicted ~.004438711046). Old n24 (D153²) exact `1.118176560579230411326145180377881808585434764303645490832566…`, new improves by **.0010088133791140524719…** (brief predicted ~.001008813379). Both old records independently reproduced from the Phase-63 matrices. |
| Peer outputs (w1/w2/w3/pod root) | **PASS** — 16 JSON files scanned, **7 distinct candidates** (n6, n9, n15, n21 new, n21 old, n24 new, n24 old), all valid; **98 claim comparisons, 0 failures, 0 attribution ambiguities**, max |claimed−computed| = 8.70e−14; **2 new bests** confirmed; 0 candidates with Rφ≤0 or R2≤0. w1/w2 n21/n24 candidate matrices are the same rowspaces as the brief products and pass the 70-digit Decimal + additivity audit. |
| **Overall** | **PASS** (255 checks/comparisons, 0 failed) |

**Important tradeoff (verified, reported honestly):** the new records do not improve every R-statistic.
n21: R2 `.595517854630 → .596990238013` (**worse by +.00147238338**), RJ `.454424140590 → .453854861025` (better), Rfull `−.191549122811 → −.226803863979` (better).
n24: R2 `.668132733958 → .686486935715` (**worse by +.01835420176**), RJ `.503589134905 → .510593414713` (**worse by +.00700427981**), Rfull `−.288809360580 → −.322119417578` (better).
So these are new **Rφ (and Rfull) records** while trading R2 (and for n24 also RJ).

## Definitions (from-scratch library `scripts/audit_lib.py`)

- `K`: r×n matrix over F7; `C = rowspace(K)`.
- **hitting**: every nonzero c∈F7^r has some coordinate of cK mod 7 in {3,4}; checked exhaustively over all `7^r−1` nonzero words.
- `D = {d∈{−1,0,1}^n : K d^T ≡ 0 mod 7}` (zero included). Exact MITM syndrome matching; cross-checked against a different split and against direct enumeration (`3^n`) for n15/K6/n9 and against the factor cartesian product for n21/n24.
- `p(d) ∝ u^{wt(d)}`, `u = 1/(2cos(π/7))`, `Z = Σ_{d∈D} u^{wt(d)}`.
- Sequential prefix trie at level i: child masses `m_c` of a parent of mass M, `C_i = Σ_c (m_c/M)^2`.
  `target = E[wt]·ln(1/u)`; `Rφ = Σ_i E[φ(C_i)] − target`; `R2 = Σ_i E[−ln C_i] − target`; `RJ = −Σ_i ln E[C_i] − target`; `Rfull = −ln Σ_d p(d)^2 − target`; `H−L = H(p) − target = ln Z`.
- `φ(C)` = minimum Shannon entropy over distributions on ≤7 atoms with collision probability C (two-valued extremizer).
- Metrics are evaluated in the stated coordinate order; exact values below are 70-digit Decimal prefix-trie computations (float64 values differ by ~1e−14 from summation order).

## 1. Factor audit — `outputs/01_factor_audit.json`, log `outputs/01_factor_audit.log`

77 checks, 0 failed (3.6 s). For each factor: input rows are RREF, rank/pivots match the brief, exhaustive hitting bad 0, MITM D equals direct enumeration (set-level SHA-256 digest), float64 and 70-digit Decimal stats agree with each other and with every brief claim (float tolerance 1e−11; `H−L = ln Z` at <1e−60), and the brief Decimal prefix of n15 Rφ is reproduced.

| factor | rank, pivots | D (MITM = direct) | bad/nonzero | Rφ (70-digit Decimal) | R2 | RJ | Rfull | H−L |
|---|---|---|---|---|---|---|---|---|
| n15 D563 | 5, `[0,1,2,5,9]` | 563 = 563 | 0/16806 | `.6874849560509863193913739811488734606957940985318197437128` | `.42503544806341433726…` | `.307963841574792483…` | `−.274974975057751358…` | `1.470173176852260955…` |
| K6min | 2, `[0,1]` | 11 = 11 | 0/48 | `.2968474043413580240593243258670596325745465224837476893932` | `.17195478994956306317…` | `.145891019450064143…` | `.0481711110785466543…` | `.588069270740904382…` |
| n9 C1 | 3, `[0,1,6]` | 41 = 41 | 0/342 | `.4296827911491300394628315783631082538116940130880591088119` | `.26145148765148112667…` | `.202629573137668253…` | `−.047144442520558182…` | `.882103906111356573…` |

Other exact factor values: n15 Ea `5.228641366336081022…`, target `3.078951379573974130…`, Cfull `.0605687373390242447…`, Z `4.349988393135241807…`; K6 Ea `1.770391557605878310…`, target `1.042517385830276432…`, Cfull `.335985089359850690…`, Z `1.800508762396039440…`; n9 Ea `2.901287858253706609…`, target `1.708459928276000582…`, Cfull `.189889019427542120…`, Z `2.415977352615859966…`.
D digests: n15 `6a71381c3ee08c80cb71eec34d023ed30c5af56fece6ce1ad58f4345ce2d0c3b`; n9 `1e4ddf72fa586696ef85004a43833dcf95f50d4f45d6ea5e74dc0cc8ac9892c1`.

## 2. Product audit — `outputs/02_product_audit.json`, log `outputs/02_product_audit.log`

80 checks, 0 failed (30.4 s). Products are the literal blockdiag constructions from the brief; rows are RREF, rank/pivots equal the union of shifted factor pivots.

| product | rank, pivots | D (two MITM splits = factor cartesian) | brute hitting | Rφ (70-digit Decimal) | R2 | RJ | Rfull | H−L |
|---|---|---|---|---|---|---|---|---|
| n21 | 7, `[0,1,2,5,9,15,16]` | 6193 = 6193 = 563×11 | bad **0/823542** | `.9843323603923443434506983070159330932703406210155674331061` | `.59699023801297740044…` | `.453854861024856626…` | `−.226803863979204704…` | `2.058242447593165337…` |
| n24 | 8, `[0,1,2,5,9,15,16,21]` | 23083 = 23083 = 563×41 | bad **0/5764800** | `1.1171677472001163588542055595119817145074881116198788525248` | `.68648693571489546393…` | `.510593414712460737…` | `−.322119417578309540…` | `2.352277082963617529…` |

Other exact values: n21 Ea `6.999032923941959332…`, target `4.121468765404250562…`, Cfull `.02035019262726538598…`, Z `7.832192218161070492…`; n24 Ea `8.129929224589787631…`, target `4.787411307849974712…`, Cfull `.01150133814127167059…`, Z `10.509473441956600183…`.
D digests: n21 `b70edd8bc0077f599f8b6a07637ebb7b91f87c876711a50a57e904f7e2878d14` (splits 10+11 and 11+10); n24 `b306adebb953c3f3a6d14ab657319a65cf73da6e8f063e2433998817f6c616ac` (splits 12+12 and 13+11).

**Additivity:** at 90-digit Decimal working precision the full product trie minus factor sum is ≤4.99e−67 (n21) / ≤4.81e−66 (n24) for Rφ, R2, RJ, Rfull, H−L, Ea, target, lnZ, H; multiplicative checks for Z and C_full also pass. Level-wise `EP, EL, EC, EH` of the product equal concatenated factor levels to ≤5.09e−68 (n21) / ≤5.12e−67 (n24). Float64 full-trie vs Decimal differences are ≤1.8e−13 (summation order), as expected.

## 3. Old vs new records — in `outputs/02_product_audit.json` and report

Old record matrices `K12_D153` (rank 4, D=153, Rφ `.5590882802896152056630725901889409042927173…`), `K21_OLD = D153 ⊕ n9C1`, `K24_OLD = D153²` were rebuilt from the Phase-63 w1 matrices, brute-hit (0 bad), D computed by MITM (6273 / 23409), and full-trie float metrics computed from scratch.

| | old Rφ (exact additive Decimal) | new Rφ (exact 70-digit) | exact improvement | brief predicted | D old→new |
|---|---|---|---|---|---|
| n21 | `.988771071438745245125904168552049158104411395239881854228219…` | `.984332360392344343450698307015933093270340621015567433106165…` | `.004438711046400901675205861536116064834070774224314421122053…` | ~`.004438711046` | 6273→6193 |
| n24 | `1.118176560579230411326145180377881808585434764303645490832566…` | `1.117167747200116358854205559511981714507488111619878852524822…` | `.001008813379114052471939620865900094077946652683766638307744…` | ~`.001008813379` | 23409→23083 |

Full-trie float reproduction of the old records: n21 `.988771071438773` (Δ 2.49e−14 vs brief `.9887710714387481`), n24 `1.118176560579288` (Δ 5.95e−14 vs brief `1.1181765605792284`). Both new candidates beat the brief old record values and have Rφ>0, R2>0.

## 4. Peer output scan — `outputs/03_peers_audit.json`, log `outputs/03_peers_audit.log`, poll log `outputs/peer_poll.log`

Scanned all peer JSON under `members/c7-e-w1..w4`, `members/c7-pod-e`, and the pod root at 2026-12-22T00:11:05-0500 (16 files; w4 had no outputs — not in roster). Extracted every integer matrix with n∈{6,9,15,21,24} and expected rank, plus order permutations if claimed, and re-evaluated every distinct candidate from scratch: RREF/rank/pivots, exhaustive hitting, two-split MITM D, float trie; new-record candidates additionally got 70-digit Decimal trie and factor additivity.

- 7 distinct candidate evaluations, all valid: n6 (D11), n9 (D41), n15 (D563), n21 new (D6193, pivots `[0,1,2,5,9,15,16]`), n21 old (D6273), n24 new (D23083, pivots `[0,1,2,5,9,15,16,21]`), n24 old (D23409).
- **2 new bests found**: n21 Rφ float `.984332360392357` < old `.9887710714387481`; n24 Rφ float `1.1171677472001802` < old `1.1181765605792284`.
- **98 claim comparisons, 0 failures, 0 attribution ambiguities**; max |claimed−computed| = **8.70e−14** (float64 summation-order differences in H−L/RJ), all count/rank/pivot/D/hitting claims exact. Claims came from w1 (`01_phase68_w1_products.json`, `summary.json`, `submission.json`), w2 (`01_verify_factors.json`, `02_products.json`, `03_summary.json`, `submission.json`), w3 (`00_summary.json`, `01_factors.json`, `02_additivity_predictions.json`, `submission.json`) and pod root summaries (no matrices there).
- Independence: the peer n21/n24 matrices' RREF rowspaces equal the brief constructed products (`same_rowspace_as_brief_product=True`); their 70-digit Decimal values equal ours and pass factor additivity (max residual ≤~5e−66).
- w1/w2/w3 docs and submissions present; pod root `PHASE68_RESULTS.md/json`, `POD_REPORT.md/json`, `LEDGER.md`, `BLOCKER.md`, `ROSTER.json` present at final poll; no w4 directory/outputs.
- No candidate with Rφ≤0 or R2≤0 anywhere in the peer JSON.

## 5. Files and reproduction

```
scripts/audit_lib.py          # from-scratch F7/rref, hitting brute, D MITM/direct/cartesian, phi, float+Decimal prefix trie
scripts/01_factor_audit.py    # factors n15/K6/n9: outputs/01_factor_audit.json + log
scripts/02_product_audit.py   # n21/n24 construction, hitting, D, Decimal trie, additivity, old records: outputs/02_product_audit.json + log
scripts/03_peers_audit.py     # peer candidate/claim scan: outputs/03_peers_audit.json + log
scripts/04_final_report.py    # aggregate: outputs/ptc_phase68_report.json / .txt + outputs/04_final_report.log
outputs/peer_poll.log         # peer file appearance timeline
submission.json               # machine-readable verdict
```

Reproduce (from this directory; pinned interpreter):
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_factor_audit.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_product_audit.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_peers_audit.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_final_report.py
```

**Scope / honesty:** this is an audit of finite ordered hitting codes and their exact product/additivity identities. Search is not a global-optimality proof; no all-n positivity or Θ(C7) claim is made; the corridor is unchanged and EOH out of scope. Exact Decimal values are authoritative; float full-trie values differ by ≤~1.8e−13 due to level summation order. The new records trade R2 (and n24 RJ) for lower Rφ/Rfull.
