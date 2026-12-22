# c7-v-w5 (Phase 45) — original n12 D149 witness verified; swap3,4 cuts R₂ to .019390791; refined edit[3,6]=5 D171 independently verified new n12 R₂ .013283064285 (still above n9 .006290759 by .006992306, Rφ>prior .573899); best n12 Rφ remains .573899143626; no R₂/Rφ≤0; no global proof/Θ; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `scripts/verify_n12_refine.py`,
`outputs/prior_art_phase45.txt`, `outputs/independent_n12_refine.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. Original n12 D149 witness verified

- K rows `[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
  [0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]`; rank4
  pivots[0,1,6,9]; hitting2400/2400 bad0; **D149**, Z3.2418318034649185;
  hist `{0:1,3:4,4:2,5:6,6:10,7:12,8:30,9:38,10:30,11:14,12:2}`.
  E[a]=3.843092805525,target2.263053643645,Cfull.111023022267,Eneg
  2.303482577260,Ephi2.925052624050; EC `[.623792648511,.760238050651,
  .570762776482,.828811842075,.917331229676,.821129504015,.617637757783,
  1,1,1,1,1]`; **R₂=.0404289336148280, Rφ=.661998980404619,
  R_J=−.003234735523714, Rfull=−.065035952278428**. Pod V w4/w5, Pod S w2,
  Pod E w2/w3/w4 agree ≤~1e−12.
- Beats semigroup 2a `.04391086445` in R₂ by .00348193; still far above
  n9 `.006290758767`; Rφ above prior n12 best `.573899`; no Θ counterexample.

## 1. All66 swaps/hill/SA — swap3,4 cuts R₂ to .019390791

- **swap[3,4]**, perm[0,1,2,4,3,5,6,7,8,9,10,11]: K row0
  `[4,5,0,5,2,1,1,3,4,4,0,0]`, other rows same; D149, rank4, hit bad0,
  E[a]/target/Cfull unchanged. **R₂=.0193907911701241, Rφ=.647015195134226,
  R_J=−.0209309321666895, Rfull=−.065035952278428**; Pod E w2/w4, Pod S w2,
  Pod V w4 agree.
- **swap[3,6]** best single-swap Rφ: R₂=.108498900120924,
  Rφ=.613381437983576, R_J=.06929442961964. Hill Rφ order
  `[0,1,2,5,6,4,3,7,8,9,10,11]`: R₂=.16449530878735,
  Rφ=.597010947054738, R_J=.111944386256.
- Pod E w2 2200 evaluations incl SA/random restarts: no R₂ below
  `.019390791170124544`; random best R₂ .065439219400; min Rφ (hill)
  `.597010947` **> prior n12 Rφ best `.573899143626`**. All66 swaps exact;
  no R₂ below n9; no R₂/Rφ≤0; no global order proof.

## 2. Refined NEW n12 R₂ best — D171, independently verified

- Pod S w2 edit `[3,6]=5` on swapped K:
  K `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
  [0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]`.
- **My independent enumeration over all F7⁴ coefficients and all3¹²
  offsets:** rank4,2401 codewords, hitting_bad0, **D171**,
  Z3.2418318034649185, E[a]=4.128111492897206, target2.430890490582186,
  Cfull.10750839906863441, EC `[.610108659401,.736183350345,.556482508802,
  .877068779215,.858232830971,.821753512865,.653111651334,1,1,1,
  .924794924654,1]`, **R₂=.013283064285295687, Rφ=.6382588223950365,
  R_J=−.05982171105843648, Rfull=−.20070418698672698**; hist `{0:1,3:2,
  4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12}`.
- Matches Pod S w2 refine/final witnesses `.013283064285307233 /
  .638258822403627 / −.059821711058423 / −.200704186986727` to ~e−12;
  Pod S final witnesses confirms bestR₂ hit True bad0 rank4 D171.
- **New n12 R₂ minimum `.0132830642853`** < old `.040428933615` / 2a
  `.043910864451`; **still ABOVE n9 `.006290758767` by .006992305518
  (~2.11×)**; Rφ `.638258822` > prior n12 Rφ best `.573899143626` and n9
  `.429682791149`. **Best n12 Rφ remains `.573899143626`.** Pod S final
  bestRφ K rows `[[4,5,0,5,1,1,2,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
  [0,0,0,0,0,1,0,0,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]` D149,
  R₂.089007499543,Rφ.602250733694>prior best.
- No R₂/Rφ≤0; no drop below n9; no Θ counterexample; no global proof.
  Pod V w4 audit covered original/swap/hill only; **this refine was verified
  by my independent script** + Pod S w2 final witnesses.

## 3. Theory/status/carried/hygiene

- **Theory:** coordinate permutation preserves rank/hitting and D offset
  multiset; R₂/Rφ order-dependent. Single-entry edit changed D149→171.
  All66 swaps+hill/SA/random2200+99 edits are local; no S12 exhaustive or
  global optimal-order lower bound; no product/KKT/all-n proof.
- **Status:** Pod E w1 `outputs/n12_order_opt.json` invalid/truncated JSON at
  poll (26758 bytes, JSONDecodeError line2097 col7)—do not rely; w2/w4 and
  Pod S w2/Pod V w4 valid. Pod E w5 PASS covers initial witness + permutation
  search; refined edit later Pod S w2 refine/final + our independent check.
  Roots E/S absent poll; no pycache phase45 at poll; no npy from me; no
  Pod T.
- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P21; R₂/Rφ positive tested; n12 R₂
  best updated `.0132830642853`, n12 Rφ best `.573899143626`; n9 best R₂
  `.006290758767`, Rφ `.429682791149` unchanged and still tighter; n21
  `.050201623218/1.011856245252`; n18 `.012581517534`; n15
  `.028246190993`; n6 a `.021955432225`; P5 product `.392719957/.584176014`.
  Phase33 G3 local rigorous n9 interval
  `R_J+G3∈[.006262318627346,.006262716117766]>0`, c3≥.00069581318, not
  uniform. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid min H
  +.04705074; K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926;
  c_cap retracted; Q baseline w4 vertex .159996678354<p2 .161684483225;
  p2 min sampled P2 R_J/B2. **No complete proof; no corridor movement.**
