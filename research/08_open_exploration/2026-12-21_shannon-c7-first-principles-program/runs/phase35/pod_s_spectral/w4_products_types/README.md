# Phase 35 / W4 — conditional support types and envelopes at n12/n15/n18 products

**Worker:** `c7-pod-s/c7-s-w4` (task-174, tree-6be26c8968d658d3)
**Write scope:** `runs/phase35/pod_s_spectral/w4_products_types/` only.

## 0. Bottom line

- Extracted exact conditional support shapes, sizes, probabilities and
  collision `C_i(u)`/Y laws for six crystals: n9 baseline, n18 direct
  n9bestR2², n12 K*⊕K* (unpermuted), n12 K*⊕K* order-min, n15
  n6bestR2⊕n9bestR2, n15 plus line.
- **Only four normalized support types occur, and the n9 baseline already
  realizes all four:** `s1` (size1), `s2_d1` (two adjacent symbols, distance1),
  `s2_d2` (two symbols distance2, i.e. {−1,+1}), `s3_1,1,5` (contiguous
  {−1,0,1}). **No new type** appears in any product/order. Distance3 size2 is
  impossible because conditional symbols are subsets of `{x−1,x,x+1}`
  (d_i∈{−1,0,1}).
- Support-size-conditioned envelope `barG_size` matches Phase32:
  n9 .027110716433 (residual2.6124e−6), n18 2×(residual5.2249e−6)...
  R_J+ΣbarG_size positive in all cases. **Type-conditioned envelope
  `barG_type` (partition by level+normalized shape) equals the actual gap
  numerically for all six crystals** (residual≤1e−12), so **support-type
  conditioning closes all gaps** in tested products; all R2 positive.
- Verified known values: n9 R2 `.006290758767`; n12 K*⊕K* order-min
  `.043910864451` (target .043910864); n15 n6bestR2⊕n9bestR2
  `.028246190993`; n18 n9bestR2² `.012581517534`; D sizes39,121,429,1521.

## 1. Type classification / spectra

At each level i and prefix u, conditional symbols y_i are a subset of
`{x_i−1,x_i,x_i+1}` mod7 (from W_{u1} rows). Up to translation/negation:

| type | representative | note |
|---|---|---|
| s1 | {0} | deterministic |
| s2_d1 | {0,1} | adjacent pair (distance1) |
| s2_d2 | {−1,1} | non-contiguous pair (distance2; no 0) |
| s3_1,1,5 | {−1,0,1} | full contiguous triple |

n9 baseline type masses by active level (levels with mass>0):
- i0: s3 1.000
- i1: s3 .793, s2_d2 .207
- i2: s3 .729, s1 .100, s2_d1 .171
- i3: s3 .536, s2_d1 .299, s2_d2 .165
- i5: s3 .754, s1 .100, s2_d1 .146
- others deterministic s1.

Product examples:
- n18 n9R2² repeats the same 9-level spectrum twice; no new types.
- n12 K*⊕K* unpermuted: levels0/6 s3 1; level1/7 s3 .851,s2_d2 .149;
  level2 s1 .909,s2_d1 .091; level3 s3 .745,s1 .255; etc.
- n12 K*⊕K* order-min: level1/5 s3 .851,s2_d2 .149; level2 s3 .661,s1 .222,
  s2_d2 .117; level6 s3 .661,s1 .222,s2_d1 .117; same four types.
- n15 n6bestR2⊕n9bestR2: n6 factor levels: s3 1, s3 .851/s2_d2 .149,
  s3 .661/s1 .339, s1 .883/s2_d1 .117; then n9 levels as above; all four
  types, no new.
All type masses/meanY/varY/G/C atoms per level are in JSON.

## 2. Envelopes and gaps

| crystal | n | D | R_J | R2 | gap Σg | barG_size | barG_type | R_J+barG_type |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| n9 baseline | 9 | 39 | −.020823 | **.006290758767** | .027113328867 | .027110716433 | .027113328867 | .006290758767 |
| n18 n9bestR2² | 18 | 1521 | −.041645 | **.012581517534** | .054226657734 | .054221432867 | .054226657734 | .012581517534 |
| n12 K*⊕K* | 12 | 121 | −.040796 | .061494215950 | .102290455869 | .102290455869 | .102290455869 | .061494215950 |
| n12 K*⊕K* order-min | 12 | 121 | .005355 | **.043910864451** | .038556100538 | .038556100538 | .038556100538 | .043910864451 |
| n15 n6bestR2⊕n9R2 | 15 | 429 | −.032391 | **.028246190993** | .060637676436 | .060635064002 | .060637676436 | .028246190993 |
| n15 plus line | 18 | 1287 | .048860 | **.109497402081** | .060637676436 | .060635064002 | .060637676436 | .109497402081 |

`n15 plus line` is width18 (n15 K plus h3); its gap equals n15 factor gap
(line/H3 gap0), R2 adds H3 R_J .081251. Order-min n12 matches target
`.04391086445`; all barG positive.

- `barG_size` uses partition by support size only; residuals are level4
  support2 internal variance (n9/n18/n15 ~2.6e−6 per block) and zero for K*
  products.
- `barG_type` refines partition by normalized shape; within each
  (level,type) class Y is effectively constant for these crystals, so
  barG_type=actual gap to floating precision. `R_J+ΣbarG_type=R2>0` all.
  Support-type-conditioned envelope therefore closes gaps in the tested
  product/order crystals; no envelope loss due new types (none exist).

## 3. Assessment

All product/order crystals use only the same four support shapes already
present at n9 baseline; no new shape/type appears. Shape-conditioned envelope
closes all tested gaps exactly/numerically; size-conditioned envelope has
tiny residual but still positive R2. No counterexample to R2 positivity; no
all-n/distribution-free proof; no finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_support_types.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase35/pod_s_spectral/w4_products_types/scripts/01_support_types.py>)
- [outputs/01_support_types.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase35/pod_s_spectral/w4_products_types/outputs/01_support_types.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase35/pod_s_spectral/w4_products_types/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
