# Pod S — PHASE 60 RESULTS (task-240, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase60/pod_s_spectral/`. **Status:** Phase-60 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** independent global/evolutionary n12 hitting-subspace R_phi search;
validate candidates; seek lower/counterexample.

# HEADLINE: NEW n12 R_phi RECORD .5650165430592486 (D153) found by w2
# evolutionary/anneal search and independently verified by w5 and lead; beats
# old D141 record .5692533082091198 by .00423676515. Still above n9
# .429682791149129; Rphi positive, no Rphi≤0. R2 positive .3432971489908265.

**New record witness (full 4×12 RREF rows over F7, order as given):**
```
[[1,0,0,0,4,0,3,2,3,0,0,1],
 [0,1,0,0,2,0,3,1,6,2,0,4],
 [0,0,1,0,0,2,0,2,0,0,3,0],
 [0,0,0,1,0,0,5,0,3,0,0,0]]
```
- **rank4; hitting all2400 nonzero bad0; D=153**, Z=3.241831803464918.
- **Rphi=.5650165430592486 (w2); w5 clean p36.stats .5650165430524439; lead
  fast_stats_m3 .565016543052451; difference ~6.8e−12 rounding/grid.**
- **R2=.3432971489908265 (w2/w5; lead .34329714899082653); RJ
  .25736918678560894; Rfull −.14757344989641386; Ea4.034708077850381; target
  2.3758887122106733; Cfull .10770974002124675.**
- **EC=[.5567064338431019,.5918465348337796,.5416174782452955,
  .9248320761911815,.5479046517551005,.7945015207451235,1,1,1,1,1,1].**
- Beats old D141 n12 Rphi .5692533082091198 by .00423676515 (0.744% relative);
  **still above n9 best .429682791149129 by .13533375191; no Rphi≤0; no R2≤0
  (R2 positive .3433).** Earlier w2 interim .565031875670976 was superseded by
  final .5650165430592486. Witness file `w2_global_random/outputs/01_search.json`,
  `02_witness_verified.json`; docs README/submission present.

---

## 1. w2 independent global/evolutionary search (new record)
`scripts/01_search.py`,52.4s, **11973 valid hitting evals,11973 distinct
hitting subspaces**, evals include random anneal seeds + D141/K*²/D149/D171/K6r2
annealed mutations. Random phase:3508 valid? log random hits3; best old D141.
Anneal phase: from D141 found interim .565031875670976 (D153); final
.5650165430592486 D153 came from **anneal2 K6r² lineage** (block tensor seed),
via mutation-annealing on hitting subspaces. Seeds D141,D149,D171,Kstar²,K6r²;
5 seeds×4 reps×900 steps single-entry/column-swap mutations with SA acceptance. Also best sampled R2
.02766333635717766 at a separate K (still positive above Phase46 negative R2
vertices; not Rphi target). Independent direct3^12 enumeration+trie_lib.eval_D
matches final Rphi/R2/RJ/Rfull/D153; w5 and lead independently reproduced.
w2 docs present. New D153 profile likely different from D141 general rank4;
exact rows above; D range/other top candidates in01_search.json.

## 2. w4 independent evolutionary search (no genuine below old record)
Own evaluator/2400 hitting checker/RREF canonicalizer;4 seeds×2 restarts×140
mutations: **452 evaluated,452 valid hitting,438 unique subspace/order states,
wall18.5s.** Best Rphi .5692533082091193 vs old record .5692533082091198:
delta −4.4e−16 rounding noise, `genuine_below_record:false`; D141,R2
.3415892356811643,RJ.2683432305131226,Rfull−.047301849339272284; no Rphi≤0.
**Bonus new low positive R2 .0005645459703491618 at D171 candidate:**
Rphi .5987458024108716,RJ−.08322629035091245,Rfull−.20070418698672698,
E4.128111492897207,target2.4308904905821866,Cfull.10750839906863438; full RREF
K [[1,0,4,1,1,2,0,0,6,5,0,4],[0,1,2,2,5,3,0,0,2,0,0,2],
[0,0,0,0,0,0,1,0,1,4,0,5],[0,0,0,0,0,0,0,1,2,5,4,3]]; rank4,hitting2400 bad0;
positive R2 (not global min; Phase46 negative R2 lower), Rphi not target. w4
docs/output present. w4 did NOT find w2's new record (small 452-eval budget).

## 3. w3 search theory/symmetry (complete; docs present)
Hitting: columns v_j∈F7^4, ∀nonzero c∈F7^4 ∃j c·v_j∈{3,4}; equivalently 24
hyperplanes cover2400 vectors or K∩A^12={0},A=F7\{3,4},|A|=5; naive random
prob tiny; strong global property. Rank profiles validated: D141 rank4,first9=4,
last3=3,MI3ln7; D149neg/D171 first9=4,last3=2,MI2ln7; pure shear first9=3,
last3=2,MIln7; hitting not tied fixed profile. **GL4 row invariance |GL4(7)|=
27,811,094,169,600; canonical RREF. Column sign flips ±1 size4096 preserve
hitting/D/weights/conditionals/Rphi,R2,RJ,Rfull with fixed order; D141 sign
orbit2048,stabilizer2.** Coordinate perms S12 preserve hitting/D/target/Rfull
but Rphi order-dependent. λ∈F7* other than±1 doesn't preserve alphabet.
Rank4 subspaces Gaussian binomial [12 choose4]_7≈1.3197383365348436e27; sign
quotient upper~3.2e23. D141 low Rphi from high target+small φ gap+6
deterministic tail levels; no universal lower bound. n12 below n9 .429682791149
needs .1395705 (24.51%) cut from old, or .135334 now from new record; no
theorem forbids; no new lower beyond w2. Global search design: canonicalize,
construct systematic/[I4|A]/block/high-MI profiles, nontrivial column mutations
v_j→v_j+δe_i/replace/swap plus hitting repair, coordinate-order hillclimb,
CP-SAT/SAT/backtracking disjunctive hitting clauses or penalty annealing;
diversity quotient GL4/sign; validate direct D/trie/rank/hitting; Rphi≥R2
rigorous. docs present.

## 4. w5 audit/status/open
w5 urgent audit final **pass:true,audit_complete:true** on w2 new record:
rank4,all2400 nonzero hitting bad0,D153,Z3.241831803464918,p36.stats Rphi
.5650165430524439,R2.34329714899081676,RJ.2573691867855956,Rfull
−.14757344989641386,Ea4.034708077850381,target2.3758887122106733,Cfull
.10770974002124672; matches w2 within~6.8e−12; new record beats old by
.00423676516, still above n9 .429682791149129,Rphi positive/no≤0. w4 audit from
summary:452 tested,438 unique,best .5692533082091193 rounding noise,new low
positive R2 .0005645459703491618 not target; w3 theory qualitative; w1 still
running only log/state at wrap no completed archive audited. Semi-audit caveat:
w2 witness independently recomputed; search/evolutionary path not independently
reproduced; w4 from summary; no finite-only Θ. **Open:** new n12 Rphi record
.5650165430592486,D153 verified; still above n9 .429682791149129; no Rphi≤0; no
new negative R2 (new record R2 positive; Phase46 negative R2 remains); global
minimum not proven; w2 search11973 evals/52s not exhaustive; w1 running/no final
archive; evolutionary path not independently reproduced; Rphi positivity/
all-n proof absent; float64 only; no exact/interval cert; no finite-only Θ;
corridor unchanged.

## 5. Files
`PHASE60_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_evolutionary/` (partial
fallback), `w2_global_random/`, `w3_search_theory/`,
`w4_independent_evolution/`, `w5_phase60_audit/`.
