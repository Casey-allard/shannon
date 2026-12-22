# c7-e-w2 — Phase 68: independent construction/validation of n21 and n24 records

**Member:** `c7-pod-e/p68-w2` (Pod E). **Write scope:** only this member directory. **Status:** FINAL — all checks passed.

## Headline

- **n21 = n15 D563 (+) K6_Rphimin**: n=21, rank **7**, pivots **[0,1,2,5,9,15,16]**, D = **6193** = 563×11,
  hitting **bad 0 / 823542** (brute over every nonzero F_7^7 codeword),
  exact `R_phi = 0.984332360392344343450698307015933093270340621015567433106165178522870` (70-digit Decimal, additive = full trie),
  float full product trie `0.9843323603923402`.
- **n24 = n15 D563 (+) n9 C1**: n=24, rank **8**, pivots **[0,1,2,5,9,15,16,21]**, D = **23083** = 563×41,
  hitting **bad 0 / 5764800** (brute over every nonzero F_7^8 codeword),
  exact `R_phi = 1.117167747200116358854205559511981714507488111619878852524822612548233` (70-digit Decimal, additive = full trie),
  float full product trie `1.1171677472000434`.
- **New n21 record beats old n21 `.9887710714387481` (D153×C1) by magnitude 0.0044387110464009** (new−old `-0.004438711046400901675205861536116064834070774224314421122053852445193`)
  (old exact `0.988771071438745245125904168552049158104411395239881854228219030968063`).
- **New n24 record beats old n24 `D153² 1.1181765605792` by magnitude 0.0010088133791141** (new−old `-0.001008813379114052471939620865900094077946652683766638307744210343971`)
  (old exact `1.118176560579230411326145180377881808585434764303645490832566822892204`).

| product | rank | pivots | D | hitting bad/nonzero | 70-digit Decimal R_phi (additive) | float full product D-trie R_phi |
|---|---|---|---|---|---|---|
| n21 | 7 | [0, 1, 2, 5, 9, 15, 16] | 6193 | 0/823542 | `0.984332360392344343450698307015933093270340621015567433106165178522870` | `0.9843323603923402` |
| n24 | 8 | [0, 1, 2, 5, 9, 15, 16, 21] | 23083 | 0/5764800 | `1.117167747200116358854205559511981714507488111619878852524822612548233` | `1.1171677472000434` |

## Exact additive metrics (70-digit Decimal; new full-trie == additive sum to <1e-66)

| object | R_phi | R2 | R_J | R_full | HminusL |
|---|---|---|---|---|---|
| n21 new (n15 D563 + K6min) | `0.984332360392344343450698307015933093270340621015567433106165178522870` | `0.596990238012977400435275406325503855045773708768568912187674289592666` | `0.453854861024856625908343525240181348992736366787448894433096770965295` | `-0.226803863979204703518708253455231662497428038214358476286299118323075` | `2.058242447593165337464199535599736914834300286809078751677111596453627` |
| n24 new (n15 D563 + n9C1) | `1.117167747200116358854205559511981714507488111619878852524822612548233` | `0.686486935714895463931500281672249464273637661949694949983060031608227` | `0.510593414712460736571504390579138985388291933257035014328818366209483` | `-0.322119417578309539593386741878849696219374534762703340189418798668754` | `2.352277082963617528530513754971127902667771756353232859059556110232710` |
| n21 old (D153 + n9C1) | `0.988771071438745245125904168552049158104411395239881854228219030968063` | `0.595517854630446211499266709690250256968581387079796748207485274185851` | `0.454424140590315823304548462480240421423533737689663400846052387593572` | `-0.191549122810762063920113000811223748245826361248062758365988282481093` | `2.058242447593165337464199535599736914834300286809078751677111596453589` |
| n24 old (D153 + D153) | `1.118176560579230411326145180377881808585434764303645490832566822892204` | `0.668132733957930169656190130692031828819042724549972764971613733528368` | `0.503589134905295140083268636207727788021632011049437246739270616907652` | `-0.288809360580407764370592194444153639401351931257239597575447368333036` | `2.352277082963617528530513754971127902667771756353232859059556110232676` |

Additivity: for the contiguous block-diagonal order (n15 coordinates then new factor), the signed
kernel is `D(n15) × D(new factor)` with multiplicative weights, so the sequential-trie level arrays
interleave by concatenation: `EC`, `Elog`, `Ephi`, `EH` concatenate, `E_a` and `target` add,
`C_full` multiplies, and every R-statistic adds **exactly**. Verified numerically by independently
running (i) a float full product-D trie, (ii) the additive concatenation of factor level arrays, and
(iii) a 70-digit `Decimal` full product-D trie vs the `Decimal` additive sums:

- n21 float |additive − full trie|: R_phi 1.155e-14,
  R2 5.329e-15, R_J 3.793e-13,
  R_full 0.000e+00, H−L 1.243e-14.
  Decimal70 |full trie − additive|: {"R_phi": "2.95E-67", "R2": "3.13E-67", "R_J": "6.17E-67", "R_full": "8.84E-67", "HminusL": "1.64E-67"}.
- n24 float |additive − full trie|: R_phi 8.082e-14,
  R2 2.931e-14, R_J 9.379e-13,
  R_full 0.000e+00, H−L 7.105e-15.
  Decimal70 |full trie − additive|: {"R_phi": "1.48E-67", "R2": "4.95E-67", "R_J": "4.905E-66", "R_full": "1.650E-66", "HminusL": "1.143E-66"}.

(The float R_J error ~1e-13 is cancellation in `-sum log(E[C_i])` when the conditional collision
probability is ~1; the Decimal values are authoritative.)

## Factor verification (all from the brief's printed RREF rows)

| factor | n | rank | pivots | D | hitting bad/total | 70-digit Decimal R_phi | all checks |
|---|---|---|---|---|---|---|---|
| n15_D563 | 15 | 5 | [0, 1, 2, 5, 9] | 563 | 0/16806 | `0.687484956050986319391373981148873460695794098531819743712886993026272` | True |
| K6min | 6 | 2 | [0, 1] | 11 | 0/48 | `0.296847404341358024059324325867059632574546522483747689393278185496598` | True |
| n9C1 | 9 | 3 | [0, 1, 6] | 41 | 0/342 | `0.429682791149130039462831578363108253811694013088059108811935619521961` | True |
| D153_old | 12 | 4 | [0, 1, 2, 3] | 153 | 0/2400 | `0.559088280289615205663072590188940904292717382151822745416283411446102` | True |

- All four factors are already in RREF; every D element was re-checked to satisfy the mod-7 signed
  kernel equation and to carry weight `u^wt`, `u=1/(2 cos(pi/7))`; weight histograms are in
  `outputs/01_verify_factors.json`.
- Factor float metrics match the brief within 1e-12; exact Decimal R_phi of n15 D563 is
  `0.687484956050986319391373981148873460695794098531819743712886993026272`, matching the brief's exact Decimal.

## Constructed matrices

n21 = block_diag(n15 D563, K6min):
  `[1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0]`
  `[0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3, 0, 0, 0, 0, 0, 0]`
  `[0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0, 0, 0, 0, 0, 0, 0]`
  `[0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0]`
  `[0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3, 0, 0, 0, 0, 0, 0]`
  `[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 4, 6, 2]`
  `[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 2, 0]`

n24 = block_diag(n15 D563, n9C1):
  `[1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]`
  `[0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0]`
  `[0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]`
  `[0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]`
  `[0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0]`
  `[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 4, 3, 5, 1, 0, 6, 0]`
  `[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 0, 0, 4, 0, 5, 3]`
  `[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 3]`

## Verification performed

1. **Rank/RREF/pivots**: accepted only if RREF of the block-diagonal rows equals the rows themselves (yes for both); pivots as listed.
2. **Hitting**: exhaustive brute force over every nonzero coefficient vector `a in F_7^rank`: bad 0/823542 for n21 and 0/5764800 for n24. Factor hitting also brute-forced (all bad 0).
3. **D two independent ways**:
   - product of independently computed factor signed-kernel sets (`D15 × D11`, `D15 × D41`) with multiplicative weights;
   - direct signed meet-in-the-middle on the full block-diagonal RREF (n21 split 10+11, n24 split 12+12).
   Both give D=6193 and D=23083 with **equal signed sets** and weights agreeing to 3.5e-18; every
   leaf has zero signed mod-7 residual and weight `u^wt`.
4. **R_phi / R2 / R_J / R_full / H−L**: float full product-D trie, direct-D trie (n21 identical, n24 to 3.6e-15),
   additive factor arrays, and 70-digit Decimal full trie vs additive arithmetic.
5. **Old records recomputed independently with the same evaluator**:
   - old n21 = D153 (+) n9C1: rank 7, D=6273 (direct MITM/product set equal), float full trie R_phi `0.9887710714387508`, Decimal `0.988771071438745245125904168552049158104411395239881854228219030968063`;
   - old n24 = D153 (+) D153: rank 8, D=23409 (direct MITM/product set equal), float full trie R_phi `1.1181765605792249`, Decimal `1.118176560579230411326145180377881808585434764303645490832566822892204`.

## Reproduce

From this member directory, with pinned Python:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_factors.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_products.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_summary.py
```

Observed wall: factors 2.1 s (warm cache), products 60.3 s (n21 9.9 s, n24 45.7 s including the
40.7 s 70-digit Decimal full trie), summary <1 s.

## Files

- `submission.json` — machine-readable summary (matrices, metrics, checks, comparisons).
- `README.md` — this report.
- `scripts/lib_eval_w2.py` — self-contained independent float evaluator (MITM D, sequential trie, additive).
- `scripts/lib_decimal_w2.py` — independent 70-digit Decimal sequential-trie evaluator.
- `scripts/01_verify_factors.py`, `scripts/02_products.py`, `scripts/03_summary.py` — verification pipeline.
- `outputs/01_verify_factors.json`, `outputs/02_products.json`, `outputs/03_summary.json` (+ `.log`s).

## Scope

Finite-power record/certificate verification only. No asymptotic or unconditional `Theta(C_7)`
claim is made; the certified corridor is unchanged. The old-record float strings quoted from the
brief differ from our recomputation only in the last few float ulps (e.g. old n21
`0.9887710714387481` vs our `0.9887710714387508`); the exact Decimal old values are given above.
