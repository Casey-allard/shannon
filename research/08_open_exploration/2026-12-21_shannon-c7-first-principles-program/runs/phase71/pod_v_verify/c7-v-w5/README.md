# c7-v-w5 (Phase 71) — **SNAPSHOT EVIDENCE ONLY: NO genuine lower n18 candidate below FINAL D2069 `.8201487036600299` at 00:40:24; no Rφ≤0/no counterexample/proof/Θ; PodE w2/w1 searches still running, PodS w1 partial → no negative proof.**

Independently verified final n18 D2069 baseline (rank6,piv `[0,1,2,3,5,9]`, hit117648 bad0,D2069,Rφ`.8201487036600326`,R₂`.5210083565049728`). No lower at snapshot: PodS w1 partial props650 valid277 baseline; PodS w4 900 attempts/506 tested/506 valid/488 unique/165.41s baseline rounding; PodS w2 order1922/free edits432 hit205/two58 hit12/rows30 hit1 no lower; PodE w2 running budget420s wall~279–285s at00:40:24 (later wall~319–321s still baseline), all states baseline; PodE w1 states baseline plus w18 reported `.8201487036600281` which independent exact audit shows `.8201487036600317` vs baseline `.8201487036600326` (−9e−16) = rounding/equivalent tie, **not genuine lower**. No new n18 lower → Phase70 n21 `.9726393666137003` D6207 / n24 `1.1169961080013806` D22759 unchanged; n15 `.6874849560509868`; all positive; no active stale factor/no int64 overflow/no raw-order error. Finite partial searches not global/all-n/no negative proof/no Θ; Rφ sole live relaxation unproved; R₂ positivity refuted; α record. **Entry count 7.**

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p71_candidates.py`,
`outputs/prior_art_phase71.txt`, `outputs/independent_phase71_pode_w1_states.json`,
`outputs/final_sha256.txt`. Pinned env; only in-scope writes; no
git/installs/pycache; no npy from me.

## 0. Final n18 D2069 baseline — independently verified

Canonical RREF identity rows:
`[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],
[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],
[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]`.

My `scripts/audit_p71_candidates.py` → `outputs/independent_phase71_pode_w1_states.json`:
**rank_F7=6,pivots[0,1,2,3,5,9],brute all117648 nonzero hitting_bad0,independent
MITM D2069**, hist `{0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,
12:274,13:412,14:414,15:262,16:104,17:24,18:2}`, Z5.836946568352741,
Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113029,
Rfull−.3661345472349433,H−L1.7642078122227134; **my Rφ`.8201487036600326`,
R₂`.5210083565049728`,R_J`.3715502260713177`.** Pinned final
`.8201487036600299` (Decimal .028165...); PodE w2 baseline exact
`.8201487036600299` diff0; PodS w1 seed `.8201487036600725`; w4/w3
`.8201487036600312`; all rounding≤4e−14.

## 1. No new lower at snapshot 00:40:24 — evidence only

- **Pod S w1 partial deep SA:** seeds include `n18_D2069_final` D2069
  `.8201487036600725` plus old D1689/D1617 etc historical. At snapshot
  proposals650, valid277, unique276, 91.58s, archive, completeFalse; chains
  bestchain `.820818234/.847222276/.859748481` etc all >baseline; globalbest
  baseline `.820148704` D2069. No lower. Root S00:37:15 reports no lower.
- **Pod S w4 independent evolution:** attempts900,tested506,valid506,unique488,
  wall165.41s; best baseline rounding; order polish no lower.
- **Pod S w2 orders/edits:** baseline correct final D2069 evaluator
  `.8201487036631887` (offset3.16e−12); signflip diff0;153 swaps best identity;
  order unique1922 evals best identity; best alternative R₂
  `.21300250132395782` positive, Rφ higher. Single free edits432 tried,
  rankok432, hit205,26.3s best baseline; two-entry58 rankok58,hitting12,best
  `.8362582942142067` D2027,R₂.5438857076153782 positive higher; rows30
  hitting1,best1.0458346053990595 higher; DONE76.9s; no lower.
- **Pod E w2 running deep search:** baseline exact `.8201487036600299`; budget
  420s started00:35:40; at snapshot wall~279–285s; all states w0–w3,w6,w8,
  w18,w9 best `.8201487036600299` D2069,R₂.5210083565049737,piv
  [0,1,2,3,5,9], completeFalse; no IMPROVED/PEER BEST lines. Later quick check
  00:41:04 wall~319–321s still baseline. **No lower; search not finished at
  snapshot→final state required.**
- **Pod E w1 wave searches:** states w0–w3,w8,w10 baseline
  `.8201487036600299`; `w18_state` completeTrue reported
  `.8201487036600281` (lower than pin by1.8e−15). My independent exact audit
  of its K: rank6,piv[0,1,2,3,5,9],hit117648bad0,D2069,hist same,Z/Ea/target/
  Cfull/Rfull/R2 same; exact Rφ `.8201487036600317` vs baseline
  `.8201487036600326` = −9e−16. **Evaluator rounding/equivalent tie, NOT
  genuine lower record.** Pod E w3 baseline/factors/guidance; w5 baseline
  audit; no lower candidate.
- **All searches partial/running/stopped at checkpoints → evidence only, no
  negative proof.**

## 2. Stale-factor/rounding/overflow/order audit

- **No active stale factor:** all Phase71 active baselines/bests use final
  n18 D2069 `.820148703660`; PodS w1 historical seeds include old D1689/D1617/
  D1683/D1681 and old n15 D563 as reference but globalbest remains final D2069
  baseline. No active D1689 `.839975`/D2101 `.826431`/D2099 `.832375`/n15D563
  `.687485` factor in n18 search. No discrepancy.
- **Rounding ties flagged:** PodE w1 w18 `.8201487036600281` reported lower
  by1.8e−15 but independent `.8201487036600317` vs baseline `.8201487036600326`
  −9e−16; same rank/D/hist/R2 → not genuine lower. PodS w2 baseline
  `.8201487036631887` diff3.16e−12; PodS w1 seed `.8201487036600725`
  diff4.3e−14; w3/w4 `.8201487036600312` ~3e−14; all evaluator rounding.
- **Overflow/order:** our syndrome/MITM/trie computations int64-safe
  (entries<7,n18) or Python ints, no overflow. Candidate w18 K rank6/hitbad0/
  D2069,piv[0,1,2,3,5,9]; no raw-key/order hidden lower.
- **No new n18 lower at snapshot → no new propagation to n21/n24**; Phase70
  records remain current: n21 `.9726393666137003` D6207; n24
  `1.1169961080013806` D22759. Any later completed n18 lower would require
  independent n18⊕line/K6min audit; none at snapshot.

## 3. Records/carried/hygiene

- Current snapshot records: n15 final D563 `.6874849560509868`; n18 final
  D2069 `.8201487036600299`; n21 Phase70 `.9726393666137003` D6207; n24
  Phase70 `1.1169961080013806` D22759; n12 `.5590882802896169`; n9
  `.429682791149` lower absolute; all positive. R₂ positive at records; no
  Rφ≤0/no negative R₂/no proof/Θ.
- R₂ positivity refuted Phase46/47 most-negative −.098152577055 D149; Rφ
  sole live positive relaxation all-n unproved. α(C7⁴) authority only
  `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21;
  θ(Q),θ-tightness,Θ(C7) open; corridor unchanged. c_H=.027083737 stands;
  corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap retracted;
  Q baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂; no Pod T.
- **Hygiene:** PodS root present00:37:15; E root absent our poll; no pycache
  phase71 at poll; no npy from me; no Pod T. Snapshot evidence only; PodE
  w2/w1 running and PodS w1 partial → final state required; any later genuine
  lower supersedes. **No complete proof; no corridor movement.**
