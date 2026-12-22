# Pod E — Phase 35 brief (goal round 34): Grassmannian local search over n9 3D hitting subspaces, optimize R2/Rphi

**Program:** Shannon C7 first-principles program · **Phase:** 35 (goal round 34)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-173` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase35/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

**Grassmannian local search over all 3D hitting subspaces K≤F7^9**:
RREF neighbor moves, shears, column swaps, generator replacements;
optimize `R2(K)` and `Rphi(K)` for uniform K⊥. **Seek `R2≤0` or below
`.006290758767`** (and record Rphi improvements below global min
`.429682791149` if any). Deliver PHASE35_RESULTS/blocker/ledger. No
unconditional Theta claim; EOH out of scope.

## Setup / baselines

- K 3x9 RREF over F7, dim3, hitting{3,4}: every nonzero k∈K has some
  coordinate 3/4; ⇔ K∩{0,±1,±2}^9={0}, K⊂A9; K⊥ size7^6=117649; uniform
  p=uniform K⊥ exact P9 u1 minimizer; H−L `.882103906111`.
- D-trie evaluator: D=K⊥∩{0,±1}^9 (3^9=19683 filter), W_d=u1^{wt}/Z,
  row translation-invariant; R2=Σ E[−ln C_i]−target,
  Rphi=Σ E[φ(C_i)]−target; target=E[a]ln1/u. Weighted determinant/rank
  over F7 and hitting check over 7^3−1=342 nonzero k words (or syndrome
  coverage).
- **n9 best-R2 shear** rows `(4,5,0,2,5,1,1,0,0)`,
  `(5,3,4,5,5,6,6,1,1)`, `(0,0,0,0,0,0,1,2,3)`: R2 `+.0062907587671`,
  R_J `−.0208225701`, Rphi `+.516431574789`, R_full `.003175785`,
  E[a]=2.801243956, D=39.
- Global n9 Rphi min `+.429682791149` at a DIFFERENT n9 shear (D39; Pod S
  outputs Phase29); R2 there `.??` (see prior outputs); n9 R2=Rphi min
  `+.006290758767` currently overall lowest tested R2 among n6/n9/n12/n15/n18.
- n6 R2 min `.021955432`/Rphi min `.29684740` (other orbit; w3 Phase34
  correction: n6 R2-min orbit Rphi `.327422050`); n12 best R2 `.043910864`/
  Rphi `.573899144`; n18 min R2 `.012581518`; all R2/Rphi positive.
- Previous limited searches: Phase29/30 PodS tried all9! coordinate
  permutations of n9best (no R2 lower); single-entry row edits/hillclimb
  no lower; n9 direct sums/shears positive. This phase asks broader
  Grassmannian local search.

## Moves to implement/test

1. **RREF pivot-neighbor moves:** change which columns are pivots (swap a
   pivot with a free column and re-RREF), update free-entry coefficients.
2. **Column swaps/permutations** of coordinate positions.
3. **Shears:** ambient coordinate shears/triangular transformations
   `x_i→x_i+λ x_j` on K (if hitting preserved; test); upper-block shears
   across blocks.
4. **Generator replacements:** replace one row/vector v_i by v_i+w outside
   span or change row by ±basis words; re-RREF and test dim/hitting.
5. **Entry edits:** change a free RREF entry by ±1/±2 mod7; single/multi
   entry; simulated annealing/tabu/random restart.

Check each neighbor rank3 and hitting (all342 nonzero words); evaluate
R2/Rphi; keep feasible improvements; track infeasible rate. Search both
objectives: R2 (seek ≤0/below .006290758767) and Rphi (seek below
.429682791149). Report exact basis rows/decimal values/coverage/best paths.

## Phase-35 tasks

1. **w1:** implement canonical RREF/hitting/D-trie and neighbor generators
   (pivot-neighbor/free-entry edits/generator replacement/column swaps);
   hillclimb from n9best for R2/Rphi; verify baseline values; report best
   feasible neighbor values/any drop.
2. **w2:** broad local search/simulated annealing/tabu/multi-start from
   n9best and n9 Rphi-min (locate prior rows) plus random hitting seeds:
   RREF neighbor moves/shears/column swaps/generator replacements; optimize
   R2 and Rphi; seek R2≤0/below .006290758767; report minima/coverage.
3. **w3:** theory/geometry of Grassmannian neighbor graph and hitting
   constraint; RREF degree/counts, which moves preserve hitting; local
   optimality checks; characterize obstructions/behavior of R2/Rphi;
   no overclaim.
4. **w4:** independent aggressive search: coordinate permutations/shears,
   generator replacements, random RREF free-entry/anneal, multi-start;
   optimize R2/Rphi; seek negative/drop; report minima/coverage.
5. **w5:** PTC audit: independent RREF/hitting/D-trie values at n9best and
   best candidates; audit w1–w4 minima/claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE35_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
