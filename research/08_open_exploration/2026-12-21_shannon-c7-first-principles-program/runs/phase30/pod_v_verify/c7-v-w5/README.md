# c7-v-w5 (Phase 30) — n15 5D hitting P15 crystals; no R2/Rφ≤0 (n15 minima R2 +.03703787, Rφ +.77753265); n9 local no R2 improvement; H−L 1.47017318; alpha record

**No complete proof or R2/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase30.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line — no R2≤0/Rφ≤0 at n15

- **Geometry/identity:** 5D `K≤F7^15` hitting `{3,4}` has size16807
  (16806 nonzero), `K∩{0,±1,±2}^15=0`, K⊂A15; uniform p on K⊥ size
  **282,475,249=7^10** exact P15 u1 minimizer `W^{⊗15}p=θ^{-15}1`.
  MITM split7+8 generates 2187+6561 signed halves, matches5 syndromes,
  total **8748 offsets** vs 3^15=14,348,907. **H−L=10ln7−15lnθ
  =1.47017317685226>0**.
- **Direct sums additive, R2/Rφ positive:** K6+n9shear D507, E[a]=4.813531144535,
  Cfull=.062515717320, Rfull=−.062171215949, R_J=.084826196800,
  **R2=.196544231793, Rφ=.845251625348**; K*+n9shear D429, E[a]=4.571635513152,
  Cfull=.064350402068, Rfull=+.051346895947, R_J=−.041220690059,
  **R2=.037037866742, Rφ=.844626153262**; K6+K6+line R2=.461758157141,
  Rφ=.810130764072; K*+K*+line .142745427039/.808879819899;
  K6+K*+line .302251792090/.809505291986; line^5 .406256055/.762453300.
  Additivity matches ≤1e−14; Pod E w1 trie15/w3/w4 agree.
- **Pod E w2 updated 268 planes (was56):** `any_R2≤0=False`, `any_Rφ≤0=False`.
  - **min R2=.03703786674205434** at K*+n9shear.
  - **min Rφ=.8088798198991873** at K*+K*+line: E[a]=4.305031078323,
    Cfull=.066359705478, Rfull=+.177593433246, R_J=.040454971169,
    R2=.142745427039.
  - **min Rfull=−.693963327863** at shear_lead_lead_20: Hcube795,
    E[a]=6.011025437648, Cfull=.058093309617, Rfull=−.693963327863,
    R_J=.350152094095, R2=.635855110650, Rφ=.970192372933.
  - No R2/Rφ negative examples.
- **Pod E w4 final 311 shears/335 hits:** `negative_R2=[]`, `negative_Rφ=[]`.
  - **min R2=+.03703786674205345** at K*+n9best D429,
    Rφ=.844626153262, Rfull=+.051346895947.
  - **min Rφ=+.777532645768** at `n12(K*+2lines)+line_sh26`, basis
    `[[4,2,1,4,3,0,0,0,0,0,0,0,0,0,0],[4,3,1,1,0,2,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,1,2,3,0,0,0,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]`; D363, E[a]=4.305031078323,
    Cfull=.066359705478, Rfull=+.177593433246, R2=.283953109013.
- **Combined n15 tested minima: R2 +.03703786674205, Rφ +.777532645768,
  both positive.** n15 R2 is lower than n12 best `.043910864` but still above
  n9 minima `.006290758767/.429682791149`; no crossing below n9. No R2≤0/Rφ≤0;
  268 planes +311 shears/335 hits evaluations; nonexhaustive; float64 no
  exact minima/certificate.
- **n15 negative relaxations:** R_J negative at K*+n9shear `−.041220690059`;
  Rfull negative at K6+n9shear `−.062171215949`, shear min `−.693963327863`,
  etc. R2/Rφ remain positive; H−L=1.47017317685226>0; only those relaxations
  fail. No R2/Rφ counterexample; no Θ bound.

## 1. n9 local optimization — no R2 improvement

- **Exhaustive all 9! coordinate orders** (512-subset DP) for n9 best-R2
  K rows `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],
  [0,0,0,0,0,0,1,2,3]]`: **min R2=.006290758767102833 at identity order**;
  no order lowers R2. min Rφ for this K `.4640451913723722` (improved from
  .516431574789) at another permutation; 512 independent sign flips invariant
  maxdiff0; Rfull order-invariant .003175784868793885.
- **Row edits:** 162 single-entry edits, all rank3, 41 hitting, **no R2
  improvement**; R2 hillclimb 5184 evaluations best same `.006290758767`
  steps0; 300 multiedit trials, 0 improvements. Rφ hillclimb 8586 evals best
  `.472840297436` (worse than w1 all-order `.46404519` for same K).
- **Independent strong search:** 13909 tests shear/random/hillclimb/
  permutations/row-ops/SA: best R2 baseline `.006290758767102833`,
  `lower_than_baseline_R2_count=0`, `negative_R2_count=0`; best Rφ
  `.4296827911491303` same prior other K, positive. Global n9 Rφ min remains
  +.429682791149; no R2 lower; no counterexample; local/random coverage only.

## 2. Theory / hygiene

- 5D hitting K ↔ PG(4,7) 2801 points/16806 nonzero vectors each with some
  coordinate ±3 (cover all three magnitude classes); `K∩{0,±1,±2}^15=0`,
  K⊂A15; uniform K⊥ exact P15 minimizer. Tested n15 R2/Rφ positive; n15
  does not beat n9 minima; R_J/Rfull negative only relaxations; actual H−L
  positive; no counterexample to R2/Rφ/Θ; uniform R2/Rφ positivity unproved;
  no all-n proof; no Pod T.
- **Hygiene:** Pod E w2 grew56→268 planes, min R2 stayed K*+n9shear
  .037037866742, min Rφ changed to K*+K*+line .808879819899; w4 final
  311 shears/335 hits min Rφ `.777532645768` lower at
  n12(K*+2lines)+line_sh26; root E absent at poll; Pod S w5 early
  `pass false` pending w1/w2/w4; core direct sums verified? n9 all-order Rφ
  `.46404519` lower than w2 hillclimb `.47284` but global n9 Rφ
  `.429682791149` other K still lower; no R2 lower than baseline
  `.006290758767`; no R2/Rφ≤0; nonexhaustive; float64 no interval/rational
  cert; binary npys prior flagged; no npy from me; no pycache.
- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P15; R2/Rφ positive tested incl n15;
  H u1 Rφ .15249066,R2=RJ=Rfull .08125121; B2 valid min H+.04705074; K2/TK
  only R2; B1 P2 new min .1703205175864; c_H=.027083737 stands; corrected
  mixture Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q
  baseline w4 vertex .159996678354<p2 .161684483225; p2 min sampled P2
  R_J/B2. **No complete proof; no corridor movement.**
