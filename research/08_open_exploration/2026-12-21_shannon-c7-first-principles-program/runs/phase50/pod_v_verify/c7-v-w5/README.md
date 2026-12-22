# c7-v-w5 (Phase 50) — all343 shears ×5 n9 bases (1715) audited: min Rφ `.582173454` (> n12 record `.569253308` and > n9 `.429682791`); min scanned R₂ `.040428933615` positive; order swaps/D141 edits no Rφ improvement; no Rφ≤0/no below n9/no new minimum/counterexample/proof; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R₂ positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase50.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. All343 shears ×5 n9 bases — no Rφ≤0/no below n9/no record improvement

- **Coverage:** five bases n9bestR2,n9bestRφ C1,n9orbit6split,n9orbit5split,
  n9bestgap; **343 shears each =1715 evaluations**. Pod E w2 `shear_scan`
  and Pod E w5 independent full scan both report343/base; w4 prior5+newC1
  also full343 scans. Rank4/hitting checked; D ranges99–175.
- **Per-base min Rφ (w2/w5):**
  - n9bestR2: s[1,6,6],D157,R₂.227861134815,Rφ**.616756646360**,
    R_J.150672669889,Rfull−.158918839353; min R₂ s[1,4,4]/w2 s[0,6,4],
    D151,R₂.049675300895,Rφ.656772267922,RJ−.001812738626.
  - **n9bestRφ C1: s[0,0,0],D123,R₂.342702698740,
    Rφ=.58217345410278**, R_J.283880784226,Rfull.0341067685681; min R₂
    s[1,2,5],D145,R₂.278329658040,Rφ.668320757086.
  - orbit6split: min Rφ s[0,0,2],D143,R₂.362208262976,Rφ.625667454901;
    min R₂ s[0,0,0],D117,R₂.352755895203,Rφ.633801376467.
  - orbit5split: min Rφ s[0,0,2],D121,R₂.202701897925,Rφ.625041982814,
    R_J.125492899490,Rfull.096342222157; min R₂ s[2,0,0],D117,
    R₂.174836667606,Rφ.671855171700.
  - n9bestgap: min Rφ s[1,6,3],D151,R₂.200699885389,Rφ.609059909037,
    R_J.144378400017,Rfull−.074102654180; min R₂ s[3,0,5]/w4 s[4,2,2],
    D149,R₂.040428933615,Rφ.661998980405,RJ−.003234735523714
    (original positive witness).
  - D ranges: bestR₂117–169; bestRφ119–169; orbit6 117–175; orbit5 99–169;
    bestgap99–163.
- **Global scanned minima:** Rφ **`.58217345410278`** at n9bestRφ
  s[0,0,0] D123; R₂ **`.04042893361483`** at n9bestgap D149 positive. **No
  Rφ≤0; no Rφ below n9 `.429682791149`; no improvement below n12 record
  `.5692533082091198`** (best shear `.582173454` > record by `.012920146`).
  w4 new C1 scan reported `.582177696097` at[0,0,0], 4.24e−6 above
  prior/w2/w5 `.582173454103` at nominal same base—RREF/orientation
  convention flagged; both far above thresholds. Hitting_bad0 at minima;
  rank4. No counterexample/proof/Θ.

## 1. Order swaps / D141 local edits — no Rφ improvement

- **Pod E w2 order swaps (five bases):** order_summary best Rφ
  `.5821734541027812`, identity, R₂.342702698740,R_J.283880784226,
  Rfull.0341067685681,D123. Best R₂ over orders `.08592059200642055`,
  order[0,1,2,3,4,5,6,8,7,9,10,11],Rφ.663334875509,RJ.027253874099,
  Rfull.096342222157,D121—positive, far above n9. No Rφ improvement/no
  negative.
- **Pod S w2 local around n12 D141 record:** start Rφ.5692533081966134,
  R₂.3415892356811727,D141,rank4,hit True bad0; sign flip col0 diff0.
  All288 single edits: rankok288,hitting104,tested104,0.3s;
  **best_Rφ `.5692533081966134` equals start**; best_R₂
  `.3279016816290796` (lower positive R₂, Rφ higher). Top Rφ edits
  [3,3,6],[3,4,5],[3,10,4] baseline. No Rφ≤0/no D141 improvement.
- **Record unchanged:** n12 Rφ `.5692533082091198` (R₂.341589235681164);
  no Rφ≤0/no negative-Rφ counterexample/no global proof.

## 2. Shear structure, records, carried/hygiene

- **Shear model:** 343 shears s∈F7³; D12 `{(δ,0):K9δ=0}∪{(δ,V):K9δ=−s}
  ∪{(δ,−V):K9δ=s}`, V=(1,1,6), L=(1,2,3) satisfying L·V=0; rank4/hitting
  verified per scan. Shear/order changes collision profile; weights/target
  from D set; no convexity/lower-bound theorem; no global K search; no
  all-n proof.
- **Records:** n12 Rφ `.5692533082091198`; n15 current low `.726389806580`
  (lower than product `.726530195` used Phase49 by .000140389); n18
  `.859365582298`; n21 `1.011856245252`; n3H `.152490662954`; n6
  `.296847404346`; n9 `.429682791149`—all positive. R₂ positivity REFUTED
  Phase46/47 (most-negative −.098152577055 D149); Phase50 scanned min R₂
  `.040428933615` positive original D149 witness, no new negative. Rφ sole
  live positive relaxation, unproved all-n.
- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open; corridor unchanged. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121;
  B2 valid min H+.04705074; K2/TK only R2; B1 P2 new min .1703205175864;
  c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex .159996678354
  <p2 .161684483225; p2 min sampled P2 R_J/B2.
- **Hygiene:** roots absent at our poll; no pycache phase50 at poll; no npy
  from me; no Pod T. w2/w5 full scans valid; w4 tiny convention diff
  flagged; Pod S w4/w1 scripts only at poll; Pod E w1 no outputs.
  **No complete proof; no corridor movement.**
