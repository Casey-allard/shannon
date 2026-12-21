# c7-v-w5 (Phase 3) — focused independent audit of Q_H and Q_H²

| Field | Value |
| :--- | :--- |
| Agent | `c7-v-w5`, direct worker of Pod V (`c7-pod-v`) |
| Tree / shared task | `tree-6be26c8968d658d3` / `task-65` |
| Campaign root | `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program` |
| Write scope ONLY | `runs/phase3/pod_v_verify/c7-v-w5/` (phase0–2 read-only; never edit other pods) |
| Focus | Q_H=Cayley(Z7²,S_H); Q_H²; α(Q_H)=4; independent exact/interval α(Q_H²); θ/θ′ certificates; Haemers/PSD; strict upper bounds; algebraic/structural claims; prior art/novelty |
| Status | FINAL; phase3 Pod L artifacts audited up to 14:23 ET; poller stopped; no writes outside scope |

Deliverables: this README, `submission.json`/`submission.md` (9 candidates),
`scripts/` (11 scripts), `outputs/` (captured stdout/JSON). Pinned env
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`; no
git, no installs, no `__pycache__` created by me.

## 0. Bottom line

**No complete proof, no equality `Θ(Q_H)=θ(Q_H)`, and no strict upper bound
`Θ(Q_H)<θ(Q_H)` exists in the audited Phase-3 Pod L results or my checks.**
Q_H θ-tightness remains **OPEN**; the conditional theorem is unchanged
(if Θ(Q_H)=θ(Q_H) then Θ(C7)=θ; conversely if Θ(C7)<θ then
Θ(Q_H)≤Θ(C7)³/7<θ(Q_H)).

**Rigorous new finite interval: `21 ≤ α(Q_H²) ≤ 23`**, i.e. α(G′)∈[20,22]
where G′ is the 1672-vertex non-neighbour graph of the origin in Q².

- Lower **21** verified from Pod L w1's ILS C++ 21-set (independently checked:
  21 distinct points, 0 bad pairs in Q², projections 21×21).
- Upper **24** from Pod L w3's fibre bound was independently verified.
- **I strengthened the upper to 23**: all maximal cliques of Q are 1379
  (49 size-8 + 1330 size-7); the row-fibre integer LP
  `max Σ m_x`, `m_x∈{0,..,4}`, `Σ_{x∈C}m_x≤4` for every maximal clique C,
  has HiGHS optimum **23**. Using only the 49 size-8 cliques gives optimum 24,
  which explains Pod L lead's relaxation value.
- **Pod L lead's `exact_alpha_q2_milp.json` claiming exact α(Q²)=24 and a
  24-set S is REFUTED**: S has **76 bad pairs** in Q²; their MILP has only
  98 row/column fibre constraints over 49 size-8 cliques and **no Q² conflict
  edges**. Its optimum 24 is a relaxation upper bound, not exact α and not a
  witness. Must be retracted.
- Pod L lead **retracted** the exact-24 claim at 14:22:47 ET (`exact_alpha_q2_milp.RETRACTED.txt`; JSON now `RETRACTED:true`, reason: only row/column fibre inequalities, no pairwise conflict edges, returned 24-set has 76 conflicts, rigorous_interval [21,23]); the lead reproduced my upper23. Their new `structural_milp_q2.py` (full conflict edges + maximal cliques: 449,747 rows, 1.66M nnz) only started at 14:22:56; no result at final poll.
- No exact α(Q²); full MILPs time-limited (my 1672-var/444,588-row HiGHS run
  timed out at 180 s with only an incumbent of size 14; Pod L w1 full-conflict
  ILP still pending at poll). All-n asymptotics untouched: √21=4.5826 and the
  1029-word lift rate 3.1774 are below θ(Q)=5.21675/C7 checkpoint; finite-level
  numbers are not Θ bounds.

## 1. Object and calibration independently verified

Files `scripts/qh_phase3.py`, `outputs/qh_phase3.txt/.json`.

- Definition: H=⟨(1,b,c)⟩≤F7³, bc≡±1 mod7, eight lines
  (b,c)=(2,3),(2,4),(3,2),(3,5),(4,2),(4,5),(5,3),(5,4).
  π(x,y,z)=(y−bx, z−cx) mod7 has kernel H; S_H=π({−1,0,1}³∖{0}) distinct;
  S0=S_H∪{0}; Q_H=Cay(F7²,S_H).
- All eight: |S|=26, 637 edges, 26-regular, connected (BFS), same spectrum;
  explicit GL(2,7) M mapping each S_H to S_(1,2,3):
  (0,2,6,3),(0,2,1,3),(0,1,1,0),(0,1,6,0),(0,1,6,0),(0,1,1,0),(0,2,1,3),(0,2,6,3).
  One GL orbit confirmed; matches Pod L phase2 invariants.
- Spectrum (value:multiplicity): 26:1, 10.344814283:2, 2.740938811:6,
  1.801937736:6, 0.445041868:6, −0.829084811:2, −1.246979604:6,
  −1.515729472:2, −2:6, −2.335125604:6, −6.405813207:6.
- α(Q)=4: my HiGHS MILP optimum 4; brute independent 3-sets=1372,
  4-sets=735; symmetric S0; no loops.
- θ(Q)=θ(C7)³/7=−35+98y−42y², y=2cos(π/7) = **5.216754752740535**
  (my ratio 5.216754752740535 vs poly 5.216754752740542, diff 7.1e−15
  roundoff; exact identity proven by Pod V w3 mod minimal polynomial).
  My CLARABEL SDP θ(Q)=5.216754757053237 (SDP tolerance ~4e−9 vs exact).
- Pod V w3 SDP: Schrijver θ′(Q)=5.216754752740534=θ(Q);
  θ′(Q²)=θ(Q)²; complement θ=9.392812643580514. Delsarte LP same.
  No screen separates Q or its powers from θ(Q).

## 2. α(Q²): lower bound 21 (verified)

Files `outputs/podl_witness21_verify.txt`, `podl_witness20_verify.txt`;
witness `runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_cpp.json`
(set_Gprime 20 indices), also `q2_21set.json`, `verify_q2_21.txt`.

- Phase-3 Pod L w1 ILS C++ found G′ size20 ⇒ total 21 at 55.25 s
  (`q2_ils_cpp_log.txt`: `[55.25s] ILS best G' size=20 (total=21)`).
- Independent verification: reconstruct allowed list from `q2_meta.json`
  (1672 ids) and Q² point decoding id→(V[id//49],V[id%49]); generated
  allowed list exactly equals meta allowed; witness = origin + allowed[set_Gprime];
  21 distinct, **bad_pairs=0**, includes origin; projection sizes 21 and 21
  (a function graph). PASS.
- Pod L w1 `verify_q2_21.txt`: Q² independent True; lifted 1029 words into
  C7^6 independent, rate 1029^{1/6}=3.1774; Q³ product size84 (rate 4.38);
  √21=4.58257569495584, gap to θ(Q)=0.63418. Finite only; below the
  certified C7 lower checkpoint 3.25884, no global improvement.
- Earlier 20-sets: phase2/phase3 w1 q2_meta incumbent_set_Q2 and w5
  q2_ils.json witness both size20, distinct20, bad0 (independently verified).
- My searches (`q2_search_phase3.py`, `q2_plateau_phase3.py`): 100k random
  greedy + 1M ILS max20 (seed2); plateau/tabu 12×40k max20 (seed11); warm-start
  plateau from the 21-set 4×120k max21 (no 22+ found). Pod L w5 721k ILS max20;
  w5 (1→2)/(2→3)/(3→4) swap checks around the 20-set no improvement.
  These are negative heuristics, not upper proofs.

## 3. α(Q²): upper 24 (Pod L w3, verified) and new upper 23 (mine)

### 3.1 w3 fibre bound 24 — VALID

Files `scripts/qh_fiberbound_phase3.py`, `outputs/qh_fiberbound_phase3.txt`;
Pod L w3 `fiber_bound_and_20set.json`.

Proof logic: for independent I⊂Q² let S_x={y:(x,y)∈I}. For any clique C of Q,
∪_{x∈C}S_x is independent in Q: if x=x′, within-fibre independence; if x≠x′
then x~x′ in Q, so y=y′ or y~y′ would make (x,y)~(x′,y′) in Q². Hence
Σ_{x∈C}|S_x|≤α(Q)=4.

Independent verification: Aut(Q)=translations (49)×linear stabilizer (6)=294.
w3 clique C0 size8 is a clique; its 294 group-element images have 49 distinct
cliques, each with multiplicity 6; every vertex covered 48 times (Σ sizes
2352=49×48). Summing over 294 images: 48|I| ≤ 294×4=1176 ⇒ |I|≤24.5 ⇒
**|I|≤24**. This proves α(Q²)≤24 (and α(G′)≤23). My script verified
linear stabilizer=6, Aut=294, clique size8, distinct images49, multiplicities
[6], coverage [48].

### 3.2 New upper 23 — row-fibre integer LP over ALL maximal cliques

Files `scripts/qh_fibre_ilp.py`, `outputs/qh_fibre_ilp.txt/.json`.

- Valid constraints: for independent I, m_x=|S_x|∈{0,1,2,3,4}; for every
  clique C of Q, Σ_{x∈C}m_x≤4 (same argument). Any clique lies in a maximal
  clique, nonnegative m, so impose on all maximal cliques.
- Bron–Kerbosch on the 49-vertex Q: **1379 maximal cliques = 49 of size 8 +
  1330 of size 7** (no other sizes). Clique number 8.
- Integer LP `max Σ m_x`, `m_x∈Z`, 0≤m_x≤4, `Σ_{x∈C}m_x≤4` for all 1379 C:
  HiGHS status optimal, **optimum 23**; saved optimal m vector sum23
  (binary vector 0/1 above).
- Same LP with only the 49 size-8 cliques: optimum **24** — exactly the
  relaxation value in Pod L lead's MILP. Including the 1330 size-7 maximal
  cliques cuts it to 23.
- Therefore **α(Q²)≤23**, so with verified lower 21:
  **21 ≤ α(Q_H²) ≤ 23**, α(G′)∈[20,22]. This is a rigorous finite bound,
  not an exact value; no asymptotic consequence.

### 3.3 Pod L lead "exact α(Q²)=24" — REFUTED / OVERCLAIM

Files `runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.json/.txt`,
`.../scripts/exact_alpha_q2_milp.py`; my audit in `outputs/qh_fibre_ilp.txt`.

Claim: status optimal, obj 23 + origin = total 24, dual −22, 1672 free
vertices, 49 cliques size8, 98 constraints, with S list of 24 points.

- Direct pairwise check of S in Q² (same H=(1,2,3)/S0 as their own script):
  size24, distinct24, row supports24, but **76 bad pairs**. First bad:
  ((0,3,1,0),(3,0,5,5)), ((0,3,1,0),(3,5,3,3)),
  ((0,3,1,0),(3,6,2,4)). **S is not an independent set.**
- Their MILP contains only the 98 row/column fibre clique inequalities
  over 49 size-8 cliques (S row/col max over these cliques=4/4, so S satisfies
  the relaxation) and **no Q² edge/conflict constraints**. Its optimum 24 is
  therefore a relaxation upper bound (matching my only-size-8 LP=24), not
  exact α and not a construction.
- Add all maximal cliques (incl. 1330 size-7) → 23, so exact 24 is impossible;
  true α lies in [21,23]. **Retract the exact=24 claim and the S witness.**
- Also note their own w4 audit (`phase3_audit.txt`) says certified interval
  `21 ≤ α(Q²) ≤ 24`; w3 upper24 valid; w1 lower21 valid. Pod L lead's result
  is inconsistent with these and with my stronger upper.

### 3.4 Exact α(Q²) attempts — open

- My independent MILP on G_allowed (1672 binary vars, 444,588 edge rows,
  889,176 nnz) `q2_milp_phase3.py`: HiGHS presolve 85 s, status 1 time limit at
  180 s, only incumbent G size13 ⇒ total14, no dual; no useful bound.
  `outputs/q2_milp_phase3.txt/.json`.
- Pod L w1 full-conflict ILP (`solve_q2_ilp.py`, 444,687 rows =444,588
  conflict edges +49×2 clique inequalities, time limit180 s) was still pending
  at final poll (`q2_ilp.txt` only constraint build line). If it finishes,
  its incumbent must be checked as a witness and its optimality certificate
  audited; do not cite unfinished.
- Pod L BnB C++: w1 110 s seeded clique19 no completed result at poll
  (`q2_bb_log.txt` only header); w4 25–30 s best size19 (total20), timed out;
  their ILS C++ 60 s found 21, long 180 s still running at poll. No exact α.
- Pod L lead integer Delsarte `delsarte_integer_Q2b.json`: M=27 timed out
  (60 s, no feasibility result); M=26 feasible only (not alpha upper proof).
  **No Delsarte integer conclusion**; do not cite M=27 timeout as refutation.
- Exact α(Q²) remains in {21,22,23}; no proof of 21,22,23.

## 4. θ/θ′/Haemers/PSD and strict upper bound status

- θ(Q)=5.216754752740535 exact; θ′(Q)=θ(Q); θ(Q²)=27.214530150240957;
  θ′(Q²)=θ(Q)²; Delsarte LP same (Pod V w3, Pod L phase2). Schrijver θ′
  supermultiplicative and θ multiplicative imply θ′(Q^n)=θ(Q)^n: can never
  separate Q.
- Haemers probes (Pod L phase2): constant-diagonal ranks (A,A+I) over
  F2,F3,F5,F7 = (42,49),(49,30),(49,49),(49,49); no admissible rank≤5;
  only symmetric F2 rank-5 ansatz ruled out by CSP; fractional Haemers not
  implemented. No Haemers/Haemers-type strict upper bound on Θ(Q).
- Fractional clique cover 49/8=6.125, complement θ=49/θ(Q)=9.3928 (worse).
- **No strict upper bound below θ(Q) found by any method; Q_H θ-tightness
  open.** No new algebraic/structural theorem closing it in phase3 artifacts
  at audit time. Any claim "α(Q²)=24 ⇒ ..." should not be used (refuted).
- Conditional theorem remains conditional only: if Θ(Q)=θ(Q) then Θ(C7)=θ.
  Finite α(Q²)≤23 gives rate upper at n=2 only (√23=4.7958<θ(Q)=5.2168),
  not an all-n upper on Θ(Q); do not promote.

## 5. Prior art / novelty

`outputs/prior_art_phase3.txt` (archive FTS) + phase2 record:
- **Q_H quotient concept PRIOR**: `research/01_spectral_and_upper_atlas/c7_new_math/cycle18/sift/cycle18_sift.md:12-30`,
  Thm S18.1 exhaustive k=1,2 subgroup quotients Q_H=C7^n/H; §1.2 explicit
  counterexamples refuting arbitrary-I coset projection upper bounds
  (only H-invariant sets). The 49-vertex θ-tightness specialization and
  α(Q_H²) interval are the new Phase-1/2/3 targets, not a new quotient concept.
- Q_H θ-tightness conditional theorem: Pod L phase1/2; not prior solved.
- Umbrella/Bessel defect prior (asymptotic_dual_attack Track1_UB; invention-first
  blackboard); weighted clique cover prior (Stage18LB Lean); TRMI/EOH new names
  (no exact archive hits); Q~ prior W1-TENSOR-03/stage11; F2/ρ2 prior
  Lasserre-2 lineage; VBP prior external row-dependent.
- No prior result found for exact α(Q_H²) or the [21,23] interval; novelty
  plausible for finite computation, not externally certified.

## 6. Errata / hygiene

1. **RETRACT** Pod L lead `exact_alpha_q2_milp` claim exact α(Q²)=24 and
   its 24-set S (76 bad pairs; model has only 98 row/col relaxation
   constraints, no Q² edges; optimum 24 is relaxation bound only).
2. w3 upper24 is valid but superseded by my upper23; w1 lower21 valid;
   cite **21≤α(Q²)≤23**.
3. Do not cite w1 `q2_milp`/Bnb unfinished or lead Delsarte M27 timeout as
   results; earlier phase2 invalid `q2_milp`/`q2_delsarte_lp` drafts already
   retracted.
4. Finite α(Q²)≤23, √21=4.5826, lift rate3.1774 are NOT Θ(Q) or Θ(C7)
   bounds; no all-n theorem.
5. Carried errata unchanged (theta_box prior art; G_p n^p trace derivation
   open block inequality; Stage27 rank24 refuted; homomorphism direction;
   integer obstruction shorthand; w1 Lemma4.3 gap; w2 scope; minrank G27;
   sign-θ nonpos; w4 weighted-clique sentence; no pycache violation seen from
   Pod L phase3? check; my scripts no pycache).
6. Phase3 Pod A/G_p not re-audited here (phase2 verdict stands); focus Q_H.

## 7. Scripts

| script | purpose |
| :--- | :--- |
| `common.py` | carried independent builders (C5/C7/G27, strong products, rank, theta SDP). |
| `qh_phase3.py` | independent Q_H build all 8 lines, GL orbit, spectrum, α(Q)=4 MILP + 4-set count, θ SDP, exact formula. |
| `qh_fiberbound_phase3.py` | independent verification of w3 upper24: Aut(Q) order294, clique images coverage48. |
| `qh_fibre_ilp.py` | enumerate all 1379 maximal cliques, integer row-fibre LP → upper23; audit lead S (76 bad pairs). |
| `q2_search_phase3.py` | random greedy + ILS independent-set search in Q² (max20). |
| `q2_plateau_phase3.py` | plateau/tabu search; warm-start from 21-set max21. |
| `q2_milp_phase3.py` | full-conflict MILP 1672 vars/444,588 rows, time-limited (no exact). |
| `prior_art_phase3.py` | archive FTS for Q_H / phase3 acronyms. |
| `build_submission.py` | builds submission.json/md. |

### 3.5 Retraction (14:22:47 ET)

Pod L lead retracted `exact_alpha_q2_milp` at 14:22:47 ET:
`exact_alpha_q2_milp.RETRACTED.txt` says "RETRACTED (Pod V audit c7-v-w1 + lead
confirmation). exact_alpha_q2_milp.py included ONLY 98 row/column fibre clique
inequalities (no pairwise Q^2 conflict-edge constraints). Its objective 24 is
only the fibre-relaxation upper bound, NOT an independent set and NOT a proof
that alpha(Q^2)=24. The reported '24-set' has 76 exact conflicts in Q_H^2.
Rigorous bounds at time of retraction: 21 <= alpha(Q^2) <= 23 ... upper: Pod V
row-fibre integer relaxation over all 1379 maximal cliques max sum m = 23,
reproduced by lead". `exact_alpha_q2_milp.json` now
`{"RETRACTED": true, "reason": "...", "rigorous_interval": [21,23], "do_not_cite": [...]}`.
Retraction verified; do not cite old file as alpha=24 or as a code. Lead's
`structural_milp_q2.py/txt` new full model (free1672, maximal cliques1379,
clique rows5159, edge constraints444588, total rows449747, nnz1658296) only
started 14:22:56 — pending, no result. Lead w2 `gprime_basis` SDS progress only.

## 8. Audit chronology (14:17–14:23 ET)

- 14:17–14:18: read PHASE2_SYNTHESIS; Pod L phase3 dirs; built Q_H; α(Q)=4, θ formula/SDP verified; started searches.
- 14:19: Pod L w5 phase3 ILS max20; w1 C++ ILS 60 s; lead Delsarte; w3 fibre bound posted.
- 14:20: verified 20 witnesses; my random greedy+ILS and plateau max20; started full MILP; audit w3 fibre bound.
- 14:20:50: w1 C++ ILS found 21-set; 14:21 verified 21-set bad0.
- 14:21: lead `exact_alpha_q2_milp.json` claimed24; verified S: 76 bad pairs → REFUTED.
- 14:21–14:22: my maximal-clique row-fibre ILP → upper23; warm-start plateau from21 max21; full MILP timed out; Pod L w1 long ILS/conflict ILP pending; wrote README/submission.
- 14:22:47: Pod L lead retracted exact-24 claim, reproduced my upper23; new structural full MILP started; w1 long ILS180s and full-conflict ILP still pending at 14:23:07 poll.
- Final poll 14:23 ET: no exact α(Q²); interval [21,23]; no strict upper/equality; no complete proof.
