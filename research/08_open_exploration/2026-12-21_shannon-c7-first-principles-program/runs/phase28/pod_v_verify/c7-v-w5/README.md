# c7-v-w5 (Phase 28) — n9 hitting P9 crystals; no R2/Rφ≤0 found (min R2 +.00629, Rφ +.42968); n9 R_J/Rfull negative; H−L .882103906111; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/prior_art_phase28.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line — no R2≤0/Rφ≤0 found at n9

- **Construction/trie verified:** 3D `K≤F7^9` hitting `{3,4}` ⇒ K⊂A9 and
  `K∩{0,±1,±2}^9={0}`; uniform p on K⊥ (size `7^6=117649`) satisfies
  `W^{⊗9}p=θ^{-9}1` ⇒ exact P9 u1 minimizer. For `D=K⊥∩{0,±1}^9`,
  `W_d=u1^{wt(d)}`, `Z=Σ_D W_d`, row `K_x(x+d)=W_d/Z` independent of x;
  prefix D-trie computes collision distribution once; target=`E[a]ln(1/u1)`,
  `E[a]=ΣW_d wt/Z`; `R2=ΣE[−ln C_i]−target`, `Rφ=ΣEφ(C_i)−target`;
  actual **H−L=6ln7−9lnθ=.882103906111>0**.
- **Direct sums additive (verification):**
  - `K6⊕L3`: D39, E[a]=2.776535152101, target=1.634997724655,
    **R2=.271504684115, Rφ=.481310713513**, Rfull=.01590421027,
    R_J=.18689997809 positive. `.190253473026+.081251211089` and
    `.328820050559+.152490662954` match exactly.
  - `K*⊕L3`: D33, E[a]=2.534639520717, target=1.492554432836,
    **R2=.111998319064, Rφ=.480685241426**; matches K*+line.
  - Three m3-line blocks: D27, E[a]=2.292743889334, target=1.350111141017,
    **R2=.243753633266, Rφ=.457471988861**; Rfull=R_J=R2=.2437536333.
  Pod S w1 trie/Pod S w5/Pod E w1/w2 agree; float64 numeric only.
- **Pod E w2 greedy scan (updated 5064 n9 hitting planes from5000 attempts):**
  **any_R2≤0 False, any_Rφ≤0 False; any_RJ≤0 True, any_Rfull≤0 True.**
  - **min R2=+.0168677471799865** at greedy_3113 (Hcube39): E[a]=2.801243955546,
    Cfull=.191527553174, Rfull=+.003175784869, R_J=−.000315681992688,
    R2=+.016867747180, Rφ=+.519132699345.
  - **min Rφ=+.432682737283096** at greedy_430 (Hcube41): E[a]=2.776535152101,
    Cfull=.194704671871, Rfull=+.001273647007, R_J=.137854738561,
    R2=.187077158211, Rφ=.432682737283.
  - **min Rfull=−.077177144824216** at greedy_1 (Hcube43): R_J=.309302365807,
    R2=.424640250600, Rφ=.680414989889.
- **Pod S w4 shear/local search (3125 coupled/shear K9 tests, 101 n6 bases):**
  **best R2=+.006290758767102833 positive** at K rows
  `base_key[4,5,0,2,5,1,5,3,4,5,5,6]`, phi `[[1,6],[0,1],[0,1]]`, A_size39,
  Cfull=.191527553174, E=2.801243955546, Rfull=+.003175784869,
  R_J=−.020822570099733, **R2=+.006290758767**, Rφ=+.516431574789, EC
  `[.650216816902,.819798773254,.610892988374,.818746807189,1,
  .735823056298,~1,~1,~1]`. **best Rφ=+.429682791149 positive** at
  K `[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]`,
  Cfull=.189889019428, E=2.901287858254, Rfull=−.047144442521,
  R_J=.202629573138, R2=.261451487651, Rφ=.429682791149.
  `negative_metrics_count=1874` includes Rfull/R_J negatives; **no R2/Rφ≤0
  found**. This shear R2 is lower than w2's min but still positive. Combined
  tested minima: **R2 +.006290758767, Rφ +.429682791149, both positive**.
- **n9 negative relaxations:** R_J negative at w2 greedy_3113
  `−.000315681993` and shear best_R2 point `−.020822570100`; Rfull negative
  min `−.077177144824` w2 and `−.047144442521` shear. At all these points
  R2/Rφ remain positive and actual H−L `.882103906111>0`; only R_J/Rfull
  relaxations fail. No R2≤0/Rφ≤0 point found; **R2/Rφ uniform positivity
  remains open; no proof; no Θ bound.** Searches nonexhaustive (5064 greedy +
  3125 shear); no general classification; float64 no interval/rational cert.

## 1. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity already refuted on P6/P9; R2/Rφ positive tested;
  H u1 Rφ .15249066,R2=RJ=Rfull .08125121; B2 valid min H+.04705074; K2/TK
  only R2; B1 P2 new min .1703205175864; c_H=.027083737 stands; corrected
  mixture Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Rfull/R2
  not ordered; Q baseline w4 vertex .159996678354<p2 .161684483225; p2 min
  sampled P2 R_J/B2; n2 identity≤1.55e−15. No Pod T phase28.
- **Hygiene:** Pod S w5 Phase28 early `pass false` pending w2/w4 (direct sums
  verified); Pod S w1 `01_n9_eval_orders` base reports `K9_hitting_bad=119`
  despite L9_size39 and matching baseline—its order search unreliable; do not
  cite hitting status from it without audit. Pod S w4 `negative_metrics_count`
  includes Rfull/RJ; not R2/Rφ. Pod E w2 output grew 6.9MB for5064 planes;
  values updated after earlier314-plane summary (min R2 dropped from .09707
  to .01687; still positive). Scans nonexhaustive. Binary npys prior flagged;
  no npy from me. Roots absent at poll; no Pod T; no pycache from me.
  **No complete proof; no corridor movement.**
