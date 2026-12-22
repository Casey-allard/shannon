# c7-v-w5 (Phase 51) — VALID NEW n15 Rφ record `.721743971163` (optimized D141+line D423, rank5/bad0, R₂.422840446770), lower old `.726389806580` by `.004645835417` but still > n9 `.429682791149`; n18 record `.859365582298` unchanged, valid twists no improvement; CRITICAL Pod E w2 n15 `.569253` and n18 `.429683/.569253` twist values are invalid partial-D artifacts (`improved_n18=True` false); no Rφ≤0/no below n9/no proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase51.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. VALID NEW n15 Rφ low `.721743971163`

- K15opt = optimized D141 n12 rows from Phase47 **direct-sum** line L=(1,2,3):
  `[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],
  [0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],
  [0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]`.
- Pod E w5 independent: **rank5,pivots[0,1,2,5,12],hitting_bad0/16806,D423**,
  Z4.349988393135242,Ea4.576529394707506,target2.694947024712384,
  Cfull.06529130629111; **R₂=.42284044676981924,
  Rφ=.7217439711627711**, R_J=.349594441601782,Rfull=.03394936174938.
  Pod S w1 s[0,0,0,0]: `.7217439711627698`, R₂.422840446769817,
  R_J.3495944416017722; Pod E w2 product: `.7217439711627702`,
  R₂.42284044676981747,R_J.34959444160178377. Additivity
  `.5692533082091198+.152490662954=.721743971163`;
  R₂ `.341589235681164+.081251211089=.422840446770`.
- **Lower old n15 record `.726389806580`** (old-order D141 `.573899143626`+line)
  by `.004645835417`; lower product `.726530195490`. **Still ABOVE n9
  `.429682791149` and n12 `.569253308209`; positive.** No Rφ≤0/no below
  n9/no Θ. w4 coarse product `.721748952837` is HIGH by4.98e−6 phi-grid/base
  artifact; R₂ matches.

## 1. n18 — record unchanged, valid twists no improvement

- **n9C1² record** `.8593655822982713`, R₂.5229029753029795,D1681,
  rank6,bad0/117648,R_J.4052591462752897,Rfull−.09428888504111566 verified
  Pod E w5; doubles n9 (R₂.261451487651,Rφ.429682791149). n12opt×n6min
  product D1551, Rφ.8661007125431222 (w2 .8661007125504785), R₂.51354402563077
  above.
- **Pod S w2 valid n18 twist search:** 234 evals,7.0s; best Rφ
  `.8661007125431222` at identity, D1551,R₂.51354402563077,
  R_J.4142342499632097,Rfull.0008692617392740409 equals baseline; best R₂
  `.42607559575840437` positive at Phi `[[6,0,6,3,5,1],[4,0,4,2,1,3],
  [2,0,2,1,4,5],[2,0,2,1,4,5]]`,Rφ.9476429176202599. No twist below
  `.859365582298`; no below n9; no Rφ≤0. n18 record unchanged.

## 2. CRITICAL — Pod E w2 invalid partial-D values (reject)

- **n15:** w2 `shears_n12new` best_Rφ `.5692533082091202` at
  s[0,0,0,1],D141,R₂.3415892356811647 = n12 block only, **not full n15**.
  Full K15opt⊕line D423,Rφ.721743971. Its formula returns partial syndrome
  subset; rank/hitting not checked. **Reject n15 `.569253` minimum.**
- **n18:** w2 `twists_C1_C1` rows all D41,Rφ.429682791149; `twists_n12new_n6`
  rows all D141,Rφ.569253308209—first block only. `eval_twist` loops only
  D9×D9 or D12×D6 pairs returning partial subset, not full K18⊥ D-trie;
  rank/hitting n18 not checked. **`improved_n18_record=True` is FALSE/
  artifact** from comparing partial block values to real `.859365582298`.
  Reject w2 n18 twist values/improvement. Valid w2 products
  `.859365582298`, `.866100712550`, `.721743971` stand.
- **w5 gap:** w5 member_claims w2 verdict says w2 output dir empty at audit
  run; did not audit the updated w2 file, so bugs uncaught. Do not use w2
  best n15/n18 twist claims.

## 3. Other coverage/theory, carried/hygiene

- **Pod S w1 n15 scan:** 600 rows from optimized D141; min Rφ
  `.7217439711627698` s[0,0,0,0]D423; min R₂ `.3885111020123051`
  s[1,4,5,1]D523,Rφ.7964508079054,R_J.289632172988,Rfull−.171124683300
  positive; no lower. **Pod E w4:** partial60 perms+48 shears; best Rφ
  `.721748952837` coarse high4.98e−6, bestR₂ `.3488741249286069` perm38;
  n18 not evaluated.
- **Theory:** direct-sum additivity Rφ(A⊕B)=Rφ(A)+Rφ(B), R₂ additive,
  D product; old-order D141+line `.726389806580`; optimized-order new n15
  `.721743971163`; n18 C1² `.859365582298`; n12opt×n6min `.866100712550`.
  General n15 shears s∈F7⁴/7⁴ classes and orders change D/trie; no
  convexity/general lower bound/exhaustive all shears/orders; no all-n
  proof; no Θ.
- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open; corridor unchanged. R₂ positivity refuted Phase46/47 (most-negative
  −.098152577055 D149); R_J/Rfull earlier refuted. Rφ record list: new n15
  `.721743971163`, n18 `.859365582298`, n12 `.569253308209`, n9
  `.429682791149`, n6 `.296847404346`, n3H `.152490662954`; positive. Rφ
  sole live positive relaxation unproved all-n. H u1 Rφ .15249066,
  R₂=RJ=Rfull .08125121; B2 valid min H+.04705074; K2/TK only R2; B1 P2
  new min .1703205175864; c_H=.027083737 stands; corrected mixture
  Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q baseline w4
  vertex `.159996678354`; p2 min sampled P2 R_J/B₂.
- **Hygiene:** roots absent at our poll (root E later); no pycache phase51 at
  poll; no npy from me; no Pod T. w2 invalid partial-D flagged; w5 missed
  updated w2; w4 coarse high4.98e−6 flagged; Pod S w1/w2 valid. **No
  complete proof; no corridor movement.**
