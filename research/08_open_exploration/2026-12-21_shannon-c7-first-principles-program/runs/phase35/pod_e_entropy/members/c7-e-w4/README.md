# c7-e-w4 — Phase 35: Grassmannian RREF local search n9; no genuine drop, no R2/Rφ≤0

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 35; same roster) |
| Target | aggressive RREF neighbor/shear/generator-replacement/annealing search over n9 3D hitting subspaces; optimize R2/Rφ; seek R2≤0 or below .006290758767 |
| Status | **No R2≤0, no Rφ≤0, no genuine drop below n9 R2 `.006290758767`.** Saved best R2 `.006290758767102167` at a D39 RREF plane — differs from baseline `.006290758767103943` only by 1.8e−15 float rounding, not a genuine improvement. Best Rφ `.444148282` from n9best R2-run; Rφ-min seed stays `.429683372` (our evaluator offset ~5.8e−7 from global `.429682791`, no below-global improvement). 4 search runs, 3000 proposals, 465 feasible evaluations, 2535 hitting failures; no negative. EOH out of scope; corridor unchanged. |

## 1. RREF/hitting/D-trie evaluator

n9 3×9 basis over F7; RREF canonicalization; hitting checked over all
7³−1=342 nonzero codewords; `D=K⊥∩{0,±1}^9` via 3^9=19683 filter;
`R2`, `Rφ` by trie over D with u1 weights; `φ` via vectorized lookup table
(100001 grid). Seeds: n9best rows `(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),
(0,0,0,0,0,0,1,2,3)` (R2 baseline .006290758767, Rφ .516431575) and
Rφ-min rows `(6,4,4,4,2,1,3,6,0),(6,6,1,4,2,2,0,3,4),(0,0,0,0,0,0,1,2,3)`
(Rφ .429682791, R2 .261451488). `scripts/01_grassmann_search.py`.

## 2. Search moves / results

Moves: free-entry edits ±1/±2 (multi-entry), random generator replacement,
row+random vector, ambient column shears, column permutations/signs.
Simulated annealing/hillclimb objective-specific from both seeds (750
iterations each, 4 runs); random hitting seeds were not successfully
generated in this shortened run (random cover helper returned none), so
coverage is the two deterministic seeds + local moves only.
Stats: 3000 proposals, rankfail0, hittingfail2535, **465 feasible
evaluations**. Results:
- **R2 search from n9best:** start `.006290758767102389`, best
  `.006290758767102167` (same to 1.8e−15; D39). Best RREF rows:
  `[[1,0,1,2,4,0,2,4,1],[0,1,2,3,2,0,0,2,5],[0,0,0,0,0,1,5,3,0]]`.
  No genuine lower R2; no negative.
- **Rφ search from n9best:** start `.516431575`, best **`.444148282`**
  (D33); RREF rows `[[1,0,0,4,5,2,4,4,6],[0,1,0,2,4,0,6,0,6],
  [0,0,1,0,0,0,4,0,5]]`. Above global Rφ-min `.429682791`.
- **R2 search from Rφ-min seed:** start `.261451488`, best `.118952243`
  (D47); RREF rows `[[1,0,0,0,4,2,5,5,4],[0,1,0,0,5,6,2,3,6],
  [0,0,1,4,0,0,5,0,5]]`; above n9 R2 baseline, no negative.
- **Rφ search from Rφ-min seed:** stays **`.429683372`** (same D41
  subspace up to evaluator grid offset; no below-global `.429682791`).
- Feasible neighbor infeasible rate ~84.5% due hitting; rank failures0.
  No R2≤0/Rφ≤0; no genuine below-baseline R2; no below-global Rφ.

## 3. Coverage / status

Coverage is limited/non-exhaustive: 2 seeds × 2 objectives ×750 anneal
proposals, 465 feasible neighbors; random-seed generation not completed;
no full RREF neighbor enumeration. No counterexample; baseline remains best
R2 `.006290758767`; global Rφ remains `.429682791`. No uniform proof; no
unconditional Θ claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_grassmann_search.py` → `outputs/grassmann_search.json`, `.log`
Read-only inputs: n9 best rows; n9 Rφ-min rows from Phase29 PodS
`w2_n12_shears/outputs/01_setup_n9.json`; prior briefs. Only this member
dir written; no pycache; no git.
