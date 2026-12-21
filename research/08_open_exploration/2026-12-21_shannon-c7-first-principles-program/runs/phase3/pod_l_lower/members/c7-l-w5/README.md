# c7-l-w5 — Phase 3: large codes in Q^2, Q^n families and rate transfer

Worker `c7-l-w5`, Pod L, Phase 3. Read `PHASE2_SYNTHESIS.md` and this worker's
phase-2 outputs. Wrote only under this member directory; no git, installs,
subagents; Python `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Target.** `Q = Q_H` (`H=<(1,2,3)>`, all eight GL(2,7)-isomorphic):
49 vertices, degree 26, `α(Q)=4`, `θ(Q)=θ(C7)^3/7=5.216754752740535`.
Lifting: independent sets in `Q^n` ↔ `H^n`-invariant codes in `C7^{3n}` of
size `7^n|I|`.

**Status.** This worker's search found no independent set larger than **20**
in `Q^2`; the verified 20-set and its structure are recorded below. Later
verified results from the team (w1's `q2_ils_cpp.json`, verified by Pod V: a
21-set with zero conflicts, lifting to 1029 words in `C7^6`; Pod V row-fibre
integer relaxation over all 1379 maximal cliques, reproduced by the lead:
upper bound 23; w3's upper 24 superseded) give the **global certified
interval `21 ≤ α(Q^2) ≤ 23`**. This supersedes the [20,27.21] brackets in this
worker's earlier reports; the θ² upper bound 27.214530 remains a valid
(weaker) theta bound only. All-n product/linear/hom analysis done; finite
results only, no `Θ(C7)` claim.

## 1. Search for large independent sets in Q^2

`scripts/q2_ils.py`, `outputs/q2_ils.json`, `outputs/q2_ils_witness.txt`,
`outputs/q2_swap_checks.txt`:

- **Verified 20-set** (`outputs/q2_ils_witness.txt`, pairwise checked against
  `T×T` forbidden-difference definition). Started from deterministic random
  greedy seeds, `(1→2)`-swap improvement, plateau 1-swaps and
  ruin-and-recreate; **721,218 iterations in 45 s, no set >20 found**.
- The 20-set is locally maximal against **all `(2→3)` swaps** (190 pairs
  checked) and **all `(3→4)` swaps** (1140 triples checked); no `(1→2)` swap.
- A HiGHS MILP on `Q^2` (2401 binary variables, 873,964 edge constraints)
  did not return within the 45 s solver limit / 80 s wall timeout
  (`scripts/q2_milp.py`, `outputs/q2_milp_status.txt`); no certificate.
- **No set >20 was found by this worker's search**; in particular this
  search did not find a 21-set. **Global certified interval (later verified
  team results): `21 ≤ α(Q^2) ≤ 23`** (w1 verified 21-set in
  `q2_ils_cpp.json`, Pod V verified 21 words with zero conflicts, lift 1029
  words in `C7^6`; Pod V row-fibre integer relaxation over all 1379 maximal
  cliques gives upper 23, reproduced by the lead; w3's upper 24 superseded).
  The conditional `α(Q^2)=27` theta-rate test was **not triggered**; the
  theta bound `θ(Q)^2 = 27.214530150240957` is now superseded as an upper
  bound by 23. With the certified lower `α(Q^2)≥21`, the pure product family
  gives rate `√21 = 4.582575695` (`α=27` would give `5.19615`; `θ(Q)=5.21675`).

### Structure of the verified 20-set

`scripts/q2_structure.py`, `outputs/q2_structure.json`:

- Translated to contain 0 (translation is an automorphism of `Q^2`).
- Projections onto the two `Q` coordinates have sizes **19** (fibers:
  `1×18, 2×1`) and **13** (fibers: `2×7, 1×6`); `max fiber = 2`; not a
  Cartesian product (`19·13 ≠ 20`), not fixed by coordinate swap.
- Translation stabilizer is trivial (order 1); not a union of cosets.
- 400 ordered pair differences (including zero) give 233 supported
  differences with multiplicity histogram
  `1×136, 2×60, 3×24, 4×8, 5×4, 20×1`. Membership categories relative to
  `T = S∪{0}`: first outside `T`, second in `T`: 96; first in `T`, second
  outside: 90; both outside `T`: 46; zero: 1; **forbidden `T×T` differences:
  0**. Thus the set is genuinely non-product and non-coset, spread over the
  allowed mixed/outside coordinate patterns.

## 2. All-n families in Q^n

`scripts/q_families.py`, `outputs/q_families.json`:

- **Linear/coset codes:** every one of the 8 lines in `Z7^2` meets `S`
  (0 independent lines in `Q`; no nonzero linear/coset code in `Q`).
  In `Q^2` (group `Z7^4`) **112 of 400** lines are independent (size 7 codes,
  example `(0,1,0,2)`), rate if repeated `7^{1/4}=1.626577` — far below 20.
  No dim-2 subgroup can be independent in `Q^2` since `49 > θ(Q)^2=27.2145`.
- **Product families** (from verified `m2=20`, `α(Q)=4`):
  pure `Q^2` blocks: rate `20^{1/2}=4.472135955`;
  `Q^2×Q`: `(20·4)^{1/3}=4.308869380`;
  `(Q^2)^2×Q`: `(20^2·4)^{1/5}=4.373448296`.
  Since `4 < √20`, pure `Q^2` products are the best block product; rate is
  `m2^{1/2}`, fixed under taking more blocks. Direct greedy in `Q^3` gave 56
  (rate 3.825862) and the phase-2 product `Q^2×Q` gave 80 (rate 4.308869);
  no family exceeds `√20`.
- **Hom C7²→Q (168 bijective maps):** the transfer direction is the
  **pullback** direction: a hom `f:C7²→Q` pulls independent sets of `Q`
  back to independent sets of `C7²`, giving `Θ(Q)≤Θ(C7)²`. It does **not**
  push C7² codes forward into Q, because `S_H` strictly contains
  `M(B2\{0})` (26 vs 8). Tested explicitly: a verified optimal 10-word
  C7² code mapped by one of the 168 matrices has **24 conflicting pairs out
  of 45** in `Q` (not a Q-code). So known C7² codes cannot be directly
  imported; equivalently Q-codes are a restricted subclass of C7²-codes under
  each of the 168 relabelings.
- **Algebraic / circular analogues:** no all-n family approaching `θ(Q)` was
  found; linear/coset lines stop at size 7 and products repeat the base rate
  `√m2`. (No new circular-rounding analogue was constructed for Q.)

## 3. Rate target and conditional status

- `Θ(Q) ≤ Θ(C7)^3/7` (coset lift, equality case `Θ(Q)=θ(Q)`), and
  `Θ(Q) ≤ Θ(C7)^2` (hom `C7²↠Q`). Equivalently
  `Θ(C7) ≥ (7 Θ(Q))^{1/3}`.
- If `Θ(Q)=θ(Q)` then `Θ(C7)=θ`; if `Θ(C7)<θ` then
  `Θ(Q)≤Θ(C7)^3/7<θ(Q)`.
- To beat the certified lower checkpoint `B=3.2588407547461085` via Q one
  needs `Θ(Q) ≥ B^3/7 ≈ 4.9438`; the current global certified finite lower
  is `√21 = 4.582575695` (from the verified 21-set; this worker's own search
  gave `√20 = 4.4721`), so the gap remains.
- `α(Q^2)=27` was **not** found; no recursion/theta-rate family constructed.

## 4. Claim ledger

| # | Claim | Status |
|---|---|---|
| 1 | Verified independent 20-set in `Q^2`; 721k-iteration ILS found no >20; locally maximal to `r→r+1` for `r≤3` | finite witness + heuristic search |
| 2 | This worker: verified 20-set, no >20 found, MILP timed out. Global certified interval from later team results: `21 ≤ α(Q^2) ≤ 23` (w1 verified 21-set, Pod V verified 21 words and upper 23; lift 1029 words in `C7^6`); θ²=27.214530 is weaker and superseded as upper bound | finite witness + heuristic search / external verified updates |
| 3 | Structure of 20-set: projections 19/13, not product, trivial translation stabilizer, 233 supported differences, no forbidden differences | exact computation |
| 4 | No linear/coset line in Q; 112/400 independent lines in Q² (size7, rate1.6266) | exact computation |
| 5 | Product family rates: pure Q² √20=4.472136 (this worker's witness); with the verified 21-set pure Q² gives √21=4.582576; Q²×Q 4.308869; (Q²)²×Q 4.373448 | exact |
| 6 | Hom C7²→Q is pullback-direction; optimal C7² code maps to Q with 24/45 conflicts | exact computation |
| 7 | `Θ(Q)≤Θ(C7)^3/7`, `Θ(Q)≤Θ(C7)^2`; conditional `Θ(Q)=θ(Q)⇒Θ(C7)=θ` | proved inequalities |

## 5. Files / reproduce

- `scripts/q2_ils.py` → `outputs/q2_ils.{json,log}`, `outputs/q2_ils_witness.txt`
- `scripts/q2_structure.py` → `outputs/q2_structure.{json,log}`
- `scripts/q_families.py` → `outputs/q_families.{json,log}`
- `scripts/q2_milp.py` → `outputs/q2_milp_status.txt` (timed-out attempt)
- `outputs/q2_swap_checks.txt`, `README.md`, `submission.json`

Run with the pinned Python command; `q2_ils.py` respects `Q2_BUDGET` seconds
(saved run used 45 s).
