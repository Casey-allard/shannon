# c7-v-w5 (Phase 53) — VALID NEW n21 additive Rφ low `.998936099358` = D141opt `.569253308209` ⊕ n9C1 `.429682791149` (block sum, rank7/hitting823542, D5781, R₂.603040723332, Rfull−.094446291860), below old n21 `.1.011856245252` by `.012920145894` but still above n18 `.859365582298` and n9 `.429682791149`; no full 117649 Rφ scan completed; no Rφ≤0/no below n18/no counterexample/proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase53.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. VALID NEW n21 additive Rφ low `.998936099358`

- K21 = block diag(K12opt, K9C1): K12opt rows `[[6,4,4,0,0,3,1,4,0,2,0,6],
  [6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],
  [2,2,4,6,2,2,1,2,4,0,3,6]]` (zeros last9) ⊕ K9C1 rows
  `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`
  shifted last9. rank7=4+3 direct sum; hitting all823542 by direct sum;
  D=141×41=5781.
- **Components:** n12 D141opt Rφ.5692533082091198,R₂.341589235681164,
  R_J.268343230513,Rfull−.0473018493392723,D141; n9C1
  Rφ.4296827911491305,R₂.2614514876514817,R_J.2026295731376686,
  Rfull−.0471444425205576,D41. **Sums** Rφ `.9989360993582503` (Pod S
  w3/w5 `.9989360993582488`), R₂ `.603040723332646` (w3 .6030407233324804),
  Rfull `−.0944462918598299` (w3 −.094446291859558), per-symbol
  `.047568385684`; match≤3e−13.
- **LOWER old n21 record `1.011856245252`** (n9C1²⊕line) by
  `.012920145894`, lower product1.0185913755. **Still ABOVE n18 record
  `.859365582298` by `.139570517060` and above n9 `.429682791149`/n12
  `.569253308209`; positive.** Not nonproduct shear gain—direct product;
  no Rφ≤0/no below n9/no below n18/no all-n proof/Θ.

## 1. Base1 n9C1² shear scan — partial only, no improvement

- Pod E w1 `status=partial_full_scan_not_completed`. K18 trie D1681,
  R₂.522902975302965,Rφ.859365582298268. **K21 s0 product D5043,
  R₂.604154186391611, Rφ1.0118562452519155, R_J.4865103573637235,
  Rfull−.0130376739524625**; optimized baseline same; hitting brute
  K18 all117648 True, K21base all823542 True; symmetry s~−s maxdiff
  1.78e−15; canonical58825/full117649. **Partial 2500/58825 canonical
  =4.25% (~2.13% all shears), wall38.1s, projected~896s, killed; best Rφ
  seen1.011856245251905 s0; best R₂ .539781145691 positive; observed D
  5043–9745; below counts0.** Not coverage remaining.
- Pod E w4 only5/117649 samples (s0,e0..e3); s0 grid
  `.011864730003838` high by8.48475e−6 vs exact (coarse phi-grid; R₂
  exact .6041541863916136); e0 1.223122971726,D5289; e1
  1.248883389752,D5453; e2 1.120329719605,D6437; e3 1.223122971726,D5289;
  all above s0; base2 not run; no below/negative.
- Pod S w4 independent partial: only two s0 baselines—n9C1²
  D5043,R₂.6041541863916176,Rφ1.011856245251924; D141K6min
  D4653,R₂.5947952367193841,Rφ1.0185913755041502; third base TypeError
  `get_block`, zero nonzero shears completed; beat flags False. **No full
  117649 Rφ scan; no shear below new low or n18/n9/≤0.**

## 2. Base2/D141-family samples — no improvement

- Pod S w2: D141⊕K6min⊕H3 s0 **D4653,Rφ1.0185913755017753,
  R₂.5947952367195848,R_J.4954854610518762,Rfull.08212047282792811**,
  Ea6.346920952313383,target3.7374644105426595,Cfull.02193690537864; **97
  evaluations** sparse/random/hill, best remains s0. D141⊕K6star⊕H3
  D4653,Rφ1.049938549618259,R₂.4535875547449728,66 evals best s0; best R₂
  `.435174692198` at s[0,0,0,0,0,2], Rφ1.088617816947 worse. K6bestR₂
  D4653,Rφ1.049166021341,66 evals best baseline. D141⊕two_lines D3807,
  Rφ1.026725297061,R₂.5853428689472597 baseline only samples incomplete.
  No Rφ<.569253/no≤0/no below new n21 low.
- Pod S w1 broad script only; Pod E w2 probe only; no full Base2 scan.

## 3. Theory/coverage, carried/hygiene

- **Shear family:** K21(s) rows `[K18_i|s_i w]` i1..6 plus `[0^18|L]`,
  w=3⁻¹V=(5,5,2), s∈F7⁶=117649, symmetry s~−s canonical58825. D21 range
  Base1 **4723–9873**, unique268, min s[3,5,0], max s[0,0,3], s0 D5043,
  generic>5043; group counts39–64, D=1681+2 count(s). Pod E w3 histogram
  consistent. Rφ≥R₂ pointwise. Gains: beat n18 `.859365582298` from new
  `.998936099358` needs `.139570517080`=13.97%; beat n12 `.569253308209`
  from new needs `.429682791149`=43.01%; observed n18 shear gain
  `.008134`=0.93%; no impossibility proof; no lower bound beyond R₂; no
  full117649 Rφ; no all-n positivity proof/noΘ.
- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open; corridor unchanged. R₂ positivity refuted Phase46/47 (most-negative
  −.098152577055 D149); R_J/Rfull earlier refuted. Records: **n21 new
  `.998936099358`**, n18 `.859365582298` (n9C1²; note new n21 is D141×n9),
  n15 `.721743971163`, n12 `.569253308209`, n9 `.429682791149`, n6
  `.296847404346`, n3H `.152490662954`; positive. Rφ sole live positive
  relaxation unproved all-n; Phase49 finite-state closure fails/negative
  formal cycles nonrealizable. H u1 Rφ.15249066; B2 min H+.04705074;
  K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737 stands;
  corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap
  retracted; Q baseline w4 vertex `.159996678354`; p2 min sampled P2
  R_J/B₂.
- **Hygiene:** roots absent at poll; no pycache phase53 at poll; no npy from
  me; no Pod T. w1 partial correct; w4 five coarse samples s0 high
  8.485e−6; Pod S w4 aborted third base; Pod S w2 sampled only; w5
  semi-audit notes no full independent recompute. Phase52 synthesis
  corrections (w2 trailing bug self-corrected later, w3 D range corrected)
  noted, not reused. **No complete proof; no corridor movement.**
