# c7-v-w5 (Phase 60) — **MAJOR VALID NEW n12 Rφ RECORD `.5650165430524434`** (general rank4 hitting K, RREF rows below, D153, R₂.34329714899081676, R_J.25736918678560894, Rfull−.1475734498964143). Independently brute-validated rank4/hitting_bad0/2400/full3¹² D153; beats old D141 `.5692533082091198` by `.0042367651567` (~0.744%); **still above n9 `.429682791149`**; positive Rφ/R₂, no Rφ≤0/no below n9. Other searches no lower; stochastic finite no global minimality/all-n proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables (entry count **5 candidates**): `README.md`, `submission.json`,
`submission.md`, `scripts/build_submission.py`, `scripts/verify_n12_candidate.py`,
`outputs/prior_art_phase60.txt`, `outputs/independent_new_n12_candidate.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.
Computation stopped at lead closing; validation accepted.

## 0. NEW VALID n12 Rφ RECORD — candidate and independent receipt

**K rows (RREF, coordinate order 0..11):**
```
[[1,0,0,0,4,0,3,2,3,0,0,1],
 [0,1,0,0,2,0,3,1,6,2,0,4],
 [0,0,1,0,0,2,0,2,0,0,3,0],
 [0,0,0,1,0,0,5,0,3,0,0,0]]
```
- Source: Pod S w2 `01_search.json best_Rphi`, `derivation=anneal_mut`;
  evals_valid_hitting11973, distinct11973, perms3500, random hits3, 52.4s.
- **My independent full audit** (`scripts/verify_n12_candidate.py`,
  `outputs/independent_new_n12_candidate.json`):
  - **rank_F7=4, pivots columns0,1,2,3.**
  - **All2400 nonzero F7⁴ codewords brute checked: hitting_bad=0.**
  - Full box3¹² enumeration **D=153**; weight_hist `{0:1,3:2,4:4,5:8,
    6:8,7:18,8:34,9:34,10:26,11:16,12:2}`.
  - Z=3.2418318034649185, E[a]=4.034708077850381,
    target=2.3758887122106733, Cfull=.10770974002124674.
  - EC=`[.556706433843101,.5918465348337797,.5416174782452955,
    .9248320761911814,.5479046517551006,.7945015207451233,1,1,1,1,1,1]`.
  - **Rφ=.5650165430524434, R₂=.34329714899081676,
    R_J=.25736918678560894, Rfull=−.1475734498964143.**
  - Pod S w2 reported `.5650165430592486`/`.5650165430592464`, diff~6.8e−12
    (evaluator φ rounding); Pod S w5 `.5650165430524439`; Pod V w4
    `.5650165430524434`; lead `.5650165430592486`; R₂/R_J/Rfull agree.
- **Below old n12 D141 record `.5692533082091198` by `.004236765156676`
  (~0.744%). Still ABOVE n9 `.429682791149` by `.135333751903`.** Positive
  Rφ/R₂; no Rφ≤0/no below n9/no R₂≤0. General rank4 hitting K, not shear.
- Pod S w2 intermediate `.565061569590974`, `.565031875670976` (D153,
  evals3955) superseded by final `.565016543059`; intermediate K not
  archived; only final validated.

## 1. Other search coverage — no lower candidate

- Pod S w1: proposals60075, valid29986, unique13385, 15.64s; best D141
  `.5692533082091233`, no lower (tie old record).
- Pod S w4: 452 tested/438 unique, wall18.51s; best `.5692533082091193`
  difference−4.4e−16 rounding noise, `genuine_below_record=False`;
  best_R₂ `.0005645459703491618` D171, Rφ.5987458024 positive (not global
  R₂ min; R₂ positivity already refuted by negative-R₂ witnesses).
- Pod E w1: 71 generations, 1108 unique exact evals, 209787 bad calls,
  repairs1792 successes91; best D141 `.5692533082081185`, no lower.
- Pod E w2: best `.5692533082091193`, `below_record=False`,
  `any_Rphi_le0=False`; best_R₂ −.09165432488816005 known D171 witness.
- Pod E w4: best `.569258290646327` D141, high by~5e−6 from coarse φ grid;
  no lower. Pod S root/w5 and lead updated new record; Pod E root still says
  "no new best" because only Pod E workers; Pod E w5 missed w2 audit—flagged.
- **Stochastic searches finite budgets; no global n12 minimality proof/no
  all-n proof/no Θ/counterexample.**

## 2. Theory, carried/hygiene

- GL4 row ops/RREF preserve row space/hitting/Rφ; coordinate column
  permutation changes order and can change Rφ/R₂/R_J while D multiset/Z/
  E[a]/target invariant. General rank4 hitting K spaces searched by
  evolutionary/annealing moves; new candidate RREF pivots0,1,2,3,D153.
  Valid new n12 record but not proven optimum; no Θ proof/counterexample.
- **Records:** NEW n12 Rφ `.5650165430524434` D153; n9 `.429682791149`
  (lower); n6 `.296847404346`; n3H `.152490662954`; n15 `.721743971163`;
  n18 `.859365582298`; n21 absolute `.9989360993582488` additive
  D141opt⊕n9C1; all positive. Old n12 D141 `.5692533082091198` superseded.
  R₂ positivity refuted Phase46/47 (most-negative −.098152577055 D149);
  Rφ sole live positive relaxation, all-n unproved. α(C7⁴) authority only
  `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21;
  θ(Q),θ-tightness,Θ(C7) open; corridor unchanged. c_H=.027083737 stands;
  corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap
  retracted; Q baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂.
- **Hygiene:** roots S/E present; no pycache phase60 at poll; no npy from me;
  no Pod T. w2 final validated by our full brute audit, Pod S w5, Pod V w4,
  lead; diff~6.8e−12 rounding flagged; intermediate K unavailable; w4 coarse
  φ high~5e−6 flagged; Pod E root/w5 stale w2 missing flagged. **No complete
  proof; no corridor movement.**
