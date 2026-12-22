# c7-v-w5 (Phase 61) — **MAJOR VALID NEW n12 Rφ RECORD `.5642481330892415`** via D153 coordinate-order permutation(s); R₂.33927419078881726, R_J.2557037819542396, Rfull−.1475734498964143; independently brute rank4/hitting_bad0/2400/full D153 both orders. Beats Phase60 D153 `.5650165430524434` by `.0007684099632` and old D141 `.5692533082091198` by `.0050051751198`; **still above n9 `.429682791149`**; positive Rφ/R₂, no Rφ≤0/no below n9. All66 swaps and all288 edits no improvement; new record needs multi-swap order. Other order searches reproduce same value (Pod E w2 second perm); finite no global/all-n proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables (entry count **7 candidates**): `README.md`, `submission.json`,
`submission.md`, `scripts/build_submission.py`, `scripts/verify_order_candidate.py`,
`outputs/prior_art_phase61.txt`, `outputs/independent_order_candidate.json`,
`outputs/independent_order_candidate_PodEw2.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. NEW VALID n12 Rφ ORDER RECORD

- **Base D153 K RREF:** `[[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],
  [0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]`.
- **Convention:** Pod S w2 `D[:,perm]` ≡ `K[:,perm]` (new coord k=old
  perm[k]). **Primary permS `[0,1,2,4,5,9,3,8,11,6,7,10]`** → K_ordered rows
  `[[1,0,0,4,0,0,0,3,1,3,2,0],[0,1,0,2,0,2,0,6,4,3,1,0],
  [0,0,1,0,2,0,0,0,0,0,2,3],[0,0,0,0,0,0,1,3,0,5,0,0]]`.
- **Second independent order permE `[0,1,2,4,5,8,6,9,7,10,11,3]`** attains same
  exact value (Pod E w2 `02_verify_new` K_rref
  `[[1,0,0,4,0,0,5,0,2,0,1,6],[0,1,0,2,0,0,0,2,1,0,4,5],
  [0,0,1,0,2,0,0,0,2,3,0,0],[0,0,0,0,0,1,4,0,0,0,0,5]]`).
- **My independent full audits** (`scripts/verify_order_candidate.py`,
  `outputs/independent_order_candidate*.json`), both perms:
  - **rank_F7=4; all2400 nonzero F7⁴ codewords brute hitting_bad=0;
    full box3¹² D153.**
  - **Rφ=.5642481330892415, R₂=.33927419078881726,
    R_J=.2557037819542396, Rfull−.14757344989641386.**
  - Z3.2418318034649185, E[a]4.034708077850381, target2.3758887122106733,
    Cfull.10770974002124674.
- Pod S w2 reported `.5642481330958686`/R₂`.33927419078882615`/R_J
  `.25570378195425425` (Rφ diff6.63e−12 evaluator rounding); Pod E w2 exact
  `.5642481330892415`/`.3392741907888168`/`.2557037819542396`; lead own
  `.5642481330958686` agrees.
- **Below Phase60 D153 `.5650165430524434` by `.0007684099632` (~0.136%
  relative); below old D141 `.5692533082091198` by `.0050051751198` (~0.879%).
  Still ABOVE n9 `.429682791149` by `.13456534194`.** Positive Rφ/R₂; no
  Rφ≤0/no below n9/no R₂≤0. Pure coordinate permutation of D153.

## 1. All66 swaps — no improvement

- Pod S w2: 66 evals; best Rφ baseline `.5650165430592486`, identity;
  best R₂ `.2194956745284884` at perm[0,1,2,10,4,5,6,7,8,9,3,11] with
  Rφ.5947637262065144 (higher Rφ, positive). Greedy single steps0.
- Pod E w2 final: 66 swaps, min Rφ `.5650165430524434` tie baseline at
  swap[3,6]; min R₂ `.21949567452847907` positive. Pod E w4 coarse min
  `.56502300602676` high by6.46e−6. Signflip diff−4.44e−16 invariant.
- **No single swap improves; new record requires multi-swap order.**

## 2. All288 single edits — no improvement

- Counts: **raw288, rankfail0, hitfail183, feasible105** (Pod S w2
  rankok288,hitting_tested105; Pod E w2/w4 agree). Pod S w2 seconds.37;
  Pod E w2 unique feasible105.
- Pod S w2 best edit `[0,0,6]`: D153, Rφ`.5650165430592482`≈baseline,
  R₂.34329714899082653,R_J.2573691867856249; top edits `[0,0,6]`,`[1,1,6]`,
  `[2,2,6]` baseline; edit_order_opt_top3 all baseline no improvement.
- Pod E w4 coarse best `.56502300602676` high6.46e−6,D153; Pod E w2 best
  edit `[1,1,6]` D153 Rφ`.565016543052443` baseline tie.
- No edit below baseline/new order record; no Rφ≤0/no negative R₂.

## 3. Order searches — independent corroboration and coverage

- **Pod S w2:** total_evals16337, cache_unique_perms16337, seconds29.9;
  all66 swaps best baseline; greedy single steps0; multistart random
  perms+swap hillclimb found `.5642481330958686` at permS; other multistart
  values `.56426346566`, `.56504411799`, `.56506156`; best R₂ over orders
  `.06668604284844148` at perm[2,10,4,7,0,9,5,3,6,11,1,8],
  Rφ.6818876320814118 positive; best R_J .022767166016904 same perm;
  seconds_total30.6.
- **Pod E w2:** independent SA10 runs×180 steps + baseline/random hillclimb
  restarts, unique_orders_evaluated2740, timing10.32s; best Rφ
  `.5642481330892415` at permE, D153,R₂.3392741907888168,
  R_J.2557037819542396; `below_record=True`, `any_Rphi_le_0=False`.
  **Two distinct perms attain same exact value—independent corroboration.**
  (Early mid-write partial output showed huge 2.5 values; final
  `01_d153_search.json` is corrected—only final read used.)
- Pod E w4 hill/SA1210 trials coarse best `.565023006` high6.46e−6.
- Pod S w4 evolution: tested562/unique549, wall28.3s; best `.5650165430524434`
  equals baseline within6.8e−12, `genuine_below_D153_record=False`; best R₂
  −.0918590784753 at D173,Rφ.626351 positive (not new most-negative; prior
  −.0981526). Pod S w1 anneal snapshot valid_evaluated4685, best baseline
  `.5650165430524496`, no lower at poll.
- **Finite order searches (16337;2740;562 tested) not exhaustive S12/global
  proof; stochastic no all-n/no Θ/counterexample.**

## 4. Theory, carried/hygiene

- Coordinate permutation preserves rank4/hitting all2400/D size153/weights/Z/
  Ea/target/Cfull/Rfull; Rφ/R₂/R_J are order-dependent. New record from
  nonlocal multi-swap permutation; single swaps/edits no improvement; two
  distinct perms same exact value. Global permutation minimum unproved; no
  exhaustive S12; no all-n proof/no Θ.
- **Records:** n12 NEW Rφ `.5642481330892415`; n9 `.429682791149` lower; n6
  `.296847404346`; n3H `.152490662954`; n15 `.721743971163`; n18
  `.859365582298`; n21 absolute `.9989360993582488`; all positive. R₂
  positivity refuted Phase46/47 (most-negative −.098152577055 D149);
  candidate R₂ positive. Rφ sole live relaxation all-n unproved. α(C7⁴)
  authority only `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33,
  α(Q_H²)=21; θ(Q),θ-tightness,Θ(C7) open; corridor unchanged. c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap
  retracted; Q baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂.
- **Hygiene:** roots absent at poll; no pycache phase61 at poll; no npy from
  me; no Pod T. Pod S w2 diff6.63e−12 rounding flagged; Pod E w2 early
  mid-write partial huge values discarded/final corrected; Pod E w4 coarse
  high6.46e−6 flagged; Pod S w4 baseline tie rounding flagged. **No complete
  proof; no corridor movement.**
