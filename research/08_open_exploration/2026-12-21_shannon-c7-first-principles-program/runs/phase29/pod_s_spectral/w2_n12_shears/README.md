# Phase 29 / Pod S / c7-s-w2 — n12 rank-1 shears of n9 hitting K9

**Write scope:** this directory only (`runs/phase29/pod_s_spectral/w2_n12_shears/`).
No git/installs/pycache/other-pod writes.

## Construction/hitting

`K12 = span{(k9,0):k9 in K9} + span{(u,L)} <= F7^12`, `L=(1,2,3)` in last3,
`u in F7^9 mod K9` (quotient dim6, **7^6=117,649 cosets per K9**).
Every shear is hitting: t!=0 → last block tL is nonzero multiple of hitting line L,
so hits {3,4}; t=0 → nonzero K9 vector hits. Hitting fraction **1 (117649/117649 per
K9)**; witness matrices verified by brute hitting test. 5 K9 keys: `bestR2`,
`bestRphi` (rows given in assignment), `leadK6_plus_L`, `Kstar_plus_L`,
`three_lines`.  Total possible shears 5*117,649=588,245; **sampled/hillclimbed 1,745
per key =8,725 evaluations** (800 full-free +400 first-six-supported +400 sparse +
u=0 + hillclimb; see scripts/02).

## Evaluator and direct-sum validation

Uniform K12⊥ has translation-invariant row `D=K12⊥∩{0,±1}^12`, weight W_d/Z; built
from `D9K9=K9⊥∩D9` (33..41 elements) and d3 solutions of `L·d3=-u·d9` in D3
(3 or4 each); |D12|=81..151 at u=0.  Exact prefix DP over12 coordinates gives
EC_i,E[−lnC],E[phi(C)],target,R_J,R2,R_phi (`scripts/trie_lib.py`).
n9 direct validation: bestR2 R2=.006290758767,Rphi=.516431574791;
bestRphi R2=.261451487651,Rphi=.429682791139; K6lead+line
R2=.271504684115,Rphi=.481310713521; Kstar+line .111998319064/.480685241416;
three_lines .243753633266/.457471988858.  n12 u=0 equals n9 + H-line
(R2+.081251211089, Rphi+.152490662954), confirming product additivity.

## Minima over sampled shears (per K9; all include u=0)

| K9 key | u0 R2 | u0 Rphi | best R2 | best Rphi | best R_J |
|---|---:|---:|---:|---:|---:|
|bestR2|.087541969856|.668922237744|**.087541969856**|.668922237744|**.034997508545**|
|bestRphi|.342702698740|.582173454092|.342702698740|**.582173454092**|.259126685477|
|leadK6_plus_L|.352755895203|.633801376474|.352755895203|.633801376474|.244991021315|
|Kstar_plus_L|.193249530152|.633175904368|.193249530152|.633175904368|.117247265911|
|three_lines|.325004844355|.609962651811|.325004844355|.609962651811|.304045347694|

- **For every key the minimum R2 and R_phi over sampled/hillclimbed shears is at u=0
  (direct sum); no shear lowered R2 or R_phi below the split baseline.**
- Global sampled minima: **R2=.08754196985575646 (bestR2, u=0)**;
  **R_phi=.5821734540916532 (bestRphi, u=0)**; R_J=.034997508545 (bestR2, a shear)
  >0.  **No R2<=0, no R_phi<=0, no R_J<=0.**
- Compared to n6 minima (.02195543 R2, .29684740 Rphi) and n9 minima (.00629076 R2,
  .42968279 Rphi): n12 sampled minima are larger (new positive n3 line contribution
  adds R2 .0812512111, Rphi .1524906630); no lowering below n6/n9.
- R_J shears can be lower than direct (bestR2 direct .0604286→.0349975;
  bestRphi direct .2838808→.2591267) but remain positive.

## Witnesses (`outputs/03_witnesses.json`)

Full 4x12 basis matrices for best R2 (u=0), best Rphi (u=0), and best R_J shear per
key; all verified hitting True, rank4, D12 sizes81..151.  Example bestR2 direct:
rows = K9 rows padded 3 zeros, plus [0,0,0,0,0,0,0,0,0,1,2,3].

## Caveats
Sampled/heuristic search (1,745 of117,649 shears per key), not exhaustive; only
L=(1,2,3) and fixed coordinate order (K9 rows order, L last3) used; R2/Rphi are
order/prefix-dependent, so no global order-minimum claim.  All floats; no exact
rational certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/trie_lib.py`, `scripts/01_setup_n9.py` (setup data via
  `outputs/01_setup_n9.json`), `scripts/02_n12_shear_search.py`
- `outputs/01_setup_n9.json`, `02_n12_shear_search.json`, `03_witnesses.json`,
  `04_summary.json`
