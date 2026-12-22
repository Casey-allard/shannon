# c7-v-w5 (Phase 65) — **CORRECTED/ERRATUM: GENUINE NEW LOWER n15 Rφ RECORD `.7019461729036891`, D539, rank5, pivots[0,1,2,4,5], hit16806 bad0; R₂.42917146275873774, R_J.31821269425234355, Rfull−.1876798872364409**; beats additive `.7115789432432664` by `.009632770339577`. Early Phase65 “NO lower/baseline best” claim was STALE/REFUTED by continued Pod S w1 anneals; valid intermediates `.7103198771689812 D451`, `.7092178782848841 D445`, `.7041730700917772 D563` superseded. Still positive and above n9 `.429682791149` by `.272263381755`; no Rφ≤0/no below n9. **Anneals still running/incomplete at our poll 23:36 → FINAL STATE REQUIRED; any later lower supersedes.** Stochastic anneal no global/all-n proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables (entry count **7 candidates**, corrected): `README.md`,
`submission.json`, `submission.md`, `scripts/build_submission.py` (historical
early build), `scripts/update_with_new_record.py` (correction applied),
`scripts/verify_n15_baseline_hitting.py`, `scripts/verify_new_n15_lower.py`,
`outputs/prior_art_phase65.txt`, `outputs/independent_n15_baseline_verify.json`,
`outputs/independent_new_n15_candidates.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. ERRATUM — early no-lower claim REFUTED

Our earlier Phase65 README/submission and v1 FINAL message (based on early
poll/w4/Ew1 finite budgets) said “NO new lower”; **that was STALE and is
withdrawn**. Pod S w1 anneals continued after our cutoff and found genuine
lower records. This was acknowledged from lead's correction and independently
re-verified from saved rows:

- `.7103198771689812` D451 (chain6 step112; my `.710319877168974`)
- `.7092178782848841` D445 (state a chain6 step392; my `.7092178782848748`)
- `.7041730700917772` D563 (state c chain5 step450; my `.7041730700917697`)
- **`.7019461729036891` D539 (state b; my `.701946172903686`) — NEW LOWEST**
- Sequence: additive baseline `.7115789432432664` → `.710319877169` →
  `.709217878285` → `.704173070092` → **`.7019461729036891`**.

## 1. NEW n15 record — independent full audit

Saved K from Pod S w1 `outputs/01_n15_state_b.json` / lead
`own_n15_candidate_recheck.json`:
```
[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
 [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],
 [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
```
order0..14 identity.

My independent `scripts/verify_new_n15_lower.py` →
`outputs/independent_new_n15_candidates.json`:

- **rank_F7=5; RREF pivots[0,1,2,4,5]; vectorized brute all16806 nonzero
  F7⁵ codewords hitting_bad=0; independent MITM D=539**.
- weight_hist `{0:1,3:4,4:2,5:8,6:18,7:16,8:42,9:82,10:78,11:88,12:110,
  13:68,14:20,15:2}`; Z4.349988393135242.
- **My exact trie: Rφ=.701946172903686, R₂=.4291714627587333,
  R_J=.3182126942523311, Rfull−.18767988723644136**,
  E[a]5.026707944855289, target2.9600403388104226,
  Cfull.06251426854509569.
- Lead own recheck `.7019461729036891/.42917146275873774/
  .31821269425234355/−.1876798872364409`, E[a]/target/Cfull same; Pod S w1
  `03_validate_best_n15.json` `.7019461729036869`,D539,rank5,bad0,hitting
  16806,Z4.349988393135243. Differences ~3e−15 evaluator rounding.
- **Beats additive baseline `.7115789432432664` by `.009632770339577`
  (~1.354%).** Valid intermediates now superseded:
  `.7092178782848841` D445 R₂.45130048704429626,R_J.3427806904367259,
  Rfull−.1979741216846609; `.7041730700917772` D563
  R₂.42370691965691387,R_J.3120127398060837,Rfull−.30030990315534467;
  `.7103198771689812` D451 R₂.42724015613522415.
- **Still ABOVE n9 `.429682791149` by `.272263381755`** and above n12
  `.559088` as absolute; positive Rφ/R₂; R₂ `.429171` positive not negative;
  no Rφ≤0/no below n9/no counterexample/no proof/no Θ.

## 2. Final-state caveat — anneals still running at poll

At our final poll 23:36 all three Pod S w1 states were still incomplete:

| state | best Rφ | D | proposals | valid | unique | sec | chain | step |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| a | .7092178782848837 |445|22372|4021|3947|272.55|14|650|
| **b** | **.7019461729036891** |**539**|12380|2787|2740|213.55|12|520|
| c | .7041730700917812 |563|12380|2629|2592|214.49|12|520|

`complete=False` for all at poll; **final state required**, any later lower
supersedes `.7019461729036891`. This is a finite stochastic anneal, not a
global n15 minimum proof/all-n proof/no Θ.

## 3. Earlier valid-but-not-final observations

- Additive baseline `.7115789432432664` (rank5,D459) remains a valid factor
  identity; my brute all16806 hitbad0, D459, earlier exact metrics valid.
  It is no longer the best n15 record.
- Pod S w2 local neighborhoods all450 single edits rankok450/hit270/best
  baseline; two-entry60/row40/shears3/swaps105/order3151 baseline—all valid
  only for local moves around additive baseline; later multi-step anneals
  escaped to lower `.7103,.7092,.70417,.701946`.
- Pod S w4 MITM evolution594/Ew1 landscape59.21s/random200 hitting0 remain
  valid finite-budget negatives; their earlier “no lower” was not final.
- Pod S root `PHASE65_RESULTS.md` timestamp23:33:09 was stale vs later anneal
  states; earlier v1 final message withdrawn. **No local/anneal result proves
  global optimum or Θ.**

## 4. Records/carried/hygiene

- **n15 NEW record `.7019461729036891` (my `.701946172903686`), rank5,D539**;
  additive `.7115789432432664` superseded; intermediates superseded.
- Other records: n12 `.5590882802896169`; n9 `.429682791149` lower absolute;
  n18 `.855935684630974`; n21 `.988771071438747`; n24 best
  `1.118176560579232`; positive. R₂ positivity refuted Phase46/47
  most-negative −.098152577055 D149; R₂ `.429171` positive. Rφ sole live
  positive relaxation all-n unproved. α(C7⁴) authority only
  `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21;
  θ(Q),θ-tightness,Θ(C7) open; corridor unchanged
  `3.2588407547461085≤Θ≤3.3176672073940954`. c_H=.027083737 stands;
  corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap retracted;
  Q baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂; no Pod T.
- **Hygiene:** no pycache from me at phase65 poll; no npy from me; no Pod T.
  Early no-lower claims withdrawn; root S/w4 earlier timelines stale vs later
  w1 anneal states. New record independently full brute/MITM/trie audited.
  **No complete proof; no corridor movement.**

**Final poll update 23:36:44:** all three states still `complete=False`;
a valid4534 sec316.36 chain16 step650 best `.7092178782848837` D445;
b valid3206 sec244.36 chain14 step520 **best `.7019461729036891` D539**;
c valid3068 sec246.85 chain15 step77 best `.7041730700917812` D563.
No further lower at this poll; final state remains required.
