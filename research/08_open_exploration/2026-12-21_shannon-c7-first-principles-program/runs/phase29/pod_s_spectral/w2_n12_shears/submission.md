# Phase 29 submission — n12 rank-1 shears of n9 hitting K9

**Worker:** c7-s-w2 (task-156, tree-6be26c8968d658d3).

## Construction
`K12=K9x0+span{(u,L)}`, L=(1,2,3), u in F7^9 mod K9: **117,649 shears per K9**.
Every shear hitting: t!=0 last block tL hits {3,4}; t=0 K9 hits; fraction
117649/117649 per K9; witness matrices brute-verified hitting. 5 K9 keys: bestR2,
bestRphi, leadK6_plus_L, Kstar_plus_L, three_lines.  **8,725 shears sampled/hillclimbed**
(1,745/key: 800 full-free+400 first6-supported+400 sparse+u=0+hillclimb).

## Evaluator validated
D-trie on D12=K12⊥∩{0,±1}^12 built from D9K9 (33–41) and D3 solutions; |D12|=81–151
at u=0; exact prefix DP over12 coords. n9 direct values: bestR2 R2=.006290758767,
Rphi=.516431574791; bestRphi .261451487651/.429682791139; leadK6+line
.271504684115/.481310713521; Kstar+line .111998319064/.480685241416; three_lines
.243753633266/.457471988858. n12 u=0 = n9 + H-line (.081251211089 R2,
.152490662954 Rphi), confirming additivity.

## Minima over sampled shears (all at u=0 for R2/Rphi)

| key | u0 R2 | u0 Rphi | best R2 | best Rphi | best R_J |
|---|---:|---:|---:|---:|---:|
|bestR2|.087541969856|.668922237744|**.087541969856**|.668922237744|**.034997508545**|
|bestRphi|.342702698740|.582173454092|.342702698740|**.582173454092**|.259126685477|
|leadK6_plus_L|.352755895203|.633801376474|.352755895203|.633801376474|.244991021315|
|Kstar_plus_L|.193249530152|.633175904368|.193249530152|.633175904368|.117247265911|
|three_lines|.325004844355|.609962651811|.325004844355|.609962651811|.304045347694|

- **No shear lowered R2 or R_phi below split; minima at u=0 for every key.**
- Global sampled minima: **R2=.08754196985575646**, **R_phi=.5821734540916532**,
  R_J=.034997508545 (shear) — all >0; **no R2/R_phi/R_J<=0**.
- n12 minima are larger than n6 minima (.02195543/.29684740) and n9 minima
  (.00629076/.42968279): positive new line contribution; no lowering.
- R_J shears can lower below direct (bestR2 .0604286→.0349975; bestRphi
  .2838808→.2591267) but remain positive.

## Witnesses / caveats
`outputs/03_witnesses.json` gives full4x12 basis matrices for best R2/Rphi/R_J per
key; all hitting True, rank4, D12 81–151.  Search sampled/heuristic (not exhaustive);
only L=(1,2,3) and fixed coordinate order (K9 rows order,L last3); R2/Rphi
order-dependent, no global order-minimum claim.  All floats; no exact certificate; no
finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/trie_lib.py`, `scripts/02_n12_shear_search.py`
- `outputs/01_setup_n9.json`, `02_n12_shear_search.json`, `03_witnesses.json`,
  `04_summary.json`
