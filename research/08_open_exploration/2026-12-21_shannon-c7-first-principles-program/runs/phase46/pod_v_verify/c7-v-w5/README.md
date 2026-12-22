# c7-v-w5 (Phase 46) — MAJOR: genuine R₂≤0 counterexamples at n12 independently verified (swap[6,11] R₂=−.0916543248882; edit row3col7=5 R₂=−.0123149022748), refuting R₂ positivity; Rφ remains positive .631184/.658238 and H−L1.176138541482 positive; no complete Θ proof and no Θ/H−L counterexample; w5 edits "all positive" text stale; alpha record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R₂ positivity is REFUTED.** Corridor unchanged `3.258840745≤Θ(C7)≤3.317667207`; Θ(C7) open.

Deliverables: `README.md`, `submission.json`, `submission.md` (7 candidates),
`scripts/build_submission.py`, `scripts/verify_n12_candidates.py`,
`outputs/prior_art_phase46.txt`, `outputs/independent_n12_candidates.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. MAJOR — two genuine valid crystals with R₂<0

### Witness A — swap[6,11] of D171 witness
- K = `[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],
  [0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]`
  (D171 K columns reordered order[0,1,2,3,4,5,11,7,8,9,10,6]).
  **Independent enumeration (mine + Pod E w1/w2/w4 + Pod S w5):**
  rank4,2400/2400 nonzero hit bad0, D171, Z3.241831803464918,
  E[a]=4.128111492897206, target2.430890490582186, Cfull.10750839906863441,
  EC `[.610108659401,.736183350345,.556482508802,.877068779215,
  .858232830971,.821753512865,.814984284600,.814480015128,1,1,1,1]`.
  **R₂ = −.0916543248881605 < 0**, Rφ=+.631184166760447,
  R_J=−.154220326134426, Rfull=−.200704186986727. Matches workers ≤e−13.
- Mechanism: permutation preserves D/weights/E[a]/target/Cfull, but reorders
  prefixes so EC levels7,8 drop from1,1 to .814984/.814480, Eneg
  2.339236 < target2.430890.

### Witness B — single-entry edit row3 col7 0→5
- K = `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
  [0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]`.
  **Independent:** rank4,bad0/2401,D149,Z3.241831803464918,
  E[a]=3.93151689969175,target2.315123286148564,Cfull.108724494008195,
  EC `[.619099591118,.755359142063,.568525442647,.896602162471,
  .807790870229,.745963071261,.725074309340,1,1,1,1,1]`.
  **R₂=−.0123149022747651 < 0**, Rφ=+.658238108060677,
  R_J=−.053207557048799,Rfull=−.0961851117712391. Matches Pod E w1 and Pod S
  w5 values.
- **w5 edits conclusion text says "All positive; no negative" while its own
  record reports best_R2 −.012314902274761—internally contradictory/stale
  template error; flag. Values are negative.**
- **Both witnesses: H−L=ln2401−12lnθ=1.176138541482 >0. Rφ remains POSITIVE
  (.631184 / .658238).** Therefore R₂ positivity is **REFUTED** as universal
  property/lower-bound route; this is **NOT a Θ(C7)/H−L counterexample**.
  R_J/Rfull negativity already known/allowed. Rφ remains live unproved
  positive; best tested n12 Rφ remains `.573899143626`, n9 `.429682791149`.

## 1. Exhaustive D171 local search/all66 swaps/all288 edits

- **D171 baseline** verified: rank4 pivots[0,1,6,7],bad0,D171,
  E[a]4.128111492897,target2.430890490582,Cfull.107508399069,
  R₂.013283064285296,Rφ.638258822395036,R_J−.059821711058444,
  Rfull−.200704186986727,H−L1.176138541482 (Pod E w1/w5 + Phase45 mine).
- **All66 swaps:** best R₂ swap[6,11] negative above; best Rφ swap[4,6]
  order[0,1,2,3,6,5,4,7,8,9,10,11], K
  `[[4,5,0,5,1,1,2,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
  [0,0,0,0,1,0,0,2,3,2,0,0],[0,0,0,0,5,0,0,0,0,1,2,3]]`, D171,
  R₂.082276316423264,Rφ.595788038084921,R_J−.003073381449728,
  Rfull−.200704186986727. Best Rφ .595788 > prior n12 `.573899143626`.
- **All288 single-entry edits:** rank_fail0,hitting_fail206,feasible82.
  Best R₂ edit[3,7]:0→5 negative above; best Rφ edit[1,2]:4→3 D171
  R₂.013283064285296,Rφ.638258822395041 (=base) no improvement.
- Pod E w4 initial `ValueError matmul` dims fixed; subsequent log valid
  swaps; `D171_search.json` 0 bytes at poll (log values used). Pod E w2
  local_search/verify_neg present and confirm; Pod S w1 exhaustive edits,
  w2 local, w3 structure present; Pod S w5 report headings swaps
  "NEGATIVE R2 FOUND" but edits conclusion stale contradictory. No Rφ≤0;
  no Rφ counterexample; no all-n proof; no Θ proof/counterexample.

## 2. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open; corridor unchanged. **R₂ positivity now REFUTED at n12 by two
  genuine crystals;** R_J/Rfull positivity previously refuted. Rφ remains
  positive on negative-R₂ witnesses (.631184/.658238) and best tested values:
  n9 Rφ `.429682791149`, n12 Rφ `.573899143626`, n21 min Rφ
  `1.011856245252`. n9 R₂ `.006290758767` is still lowest positive tested
  but R₂ route is dead as a positivity bound. Phase33 G3 local rigorous n9
  interval `R_J+G3∈[.006262318627346,.006262716117766]>0`, c3≥.00069581318
  remains a finite n9 statement; R₂ refutation removes its significance as
  general positive target. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid
  min H+.04705074; K2/TK only R2; B1 P2 new min .1703205175864;
  c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex .159996678354
  <p2 .161684483225; p2 min sampled P2 R_J/B2.
- **Hygiene:** roots absent at poll; no pycache phase46 from me; no npy from
  me; no Pod T; binary npy prior flagged. w5 edits "all positive" text stale/
  contradicting its own negative best_R2 flagged. **No complete Θ proof;
  no Θ/H−L counterexample; corridor unchanged.**
