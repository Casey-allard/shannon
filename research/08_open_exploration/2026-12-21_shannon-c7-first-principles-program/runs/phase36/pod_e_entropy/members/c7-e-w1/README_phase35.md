# c7-e-w1 — Phase 35: Grassmannian RREF neighbor search at n9

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 35 (`task-173`) |
| Target | Canonical RREF(3×9/F7), hitting check over all342 nonzero words, D-trie; neighbor generators (free-entry ±1/±2, pivot/free swaps, all column swaps, shears, generator replacement); hillclimb from n9best for R2/Rphi |
| Status | **Implemented and run.** Baseline R2 `.006290758767103499`, R_phi `.5164315747890067`, D=39 verified. 535 unique neighbors, **179 feasible** hitting. **No R2 drop below baseline**: best feasible R2 neighbor is tied at `.006290758767103499` (different RREF, same metrics). Rphi hillclimb improves `.516431575 → .477095 → .473728 → .472757 → .468056 → .464076115`, then local optimum; this is **not** below global n9 Rphi min `.429682791149`. No negative R2/Rphi. No unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase34.md](README_phase34.md), [README_phase33.md](README_phase33.md).
Natural logs. `K` 3D subspace of F7^9, hitting `{3,4}`; `D=K⊥∩{0,±1}^9`;
weights `W_d=u1^wt/Z`; `R2,Rphi,RJ,Rfull` from D-trie as in Phases 28–34.

---

## 0. Outcome in one screen

1. **Canonical RREF implemented** (`scripts/grassmann_n9.py`): mod-7
   Gauss–Jordan to unique row-reduced echelon form; rank must be3; pivots
   recorded. Baseline n9best K canonicalizes to
   ```
   RREF = [[1,0,1,2,4,1,0,0,6],
           [0,1,2,3,2,5,0,1,3],
           [0,0,0,0,0,0,1,2,3]],  pivots [0,1,6].
   ```
   Hitting test enumerates all `7^3−1=342` nonzero combinations and checks
   each word has at least one coordinate in `{3,4}`; baseline hits true.
2. **Baseline D-trie values reproduced:** `D=39`,
   `R2=.006290758767103499`, `R_phi=.5164315747890067`,
   `R_J=−.0208225700997318`, `R_full=.0031757848687941`.
3. **Neighbor scan at baseline** (deduplicated canonical RREF; 535 unique
   neighbors; category raw/feasible):
   - free-entry edits ±1/±2 (18 free entries): 72 raw / **19 feasible**;
   - pivot↔free column swaps: 18 / **18 feasible**;
   - all 36 column transpositions: 36 / **36 feasible**;
   - ambient shears `col_i += λ col_j`, λ=±1,±2: 274 raw / **76 feasible**;
   - generator replacement `row_i → e_j + c row_i`, c=0,±1,±2: 135 raw /
     **30 feasible**.
   Total **179 feasible neighbors**. Best R2 feasible neighbor:
   `R2=.006290758767103499` (equal to baseline), `R_phi=.5164315747890067`,
   `R_J=−.0208225700997318`, `D=39`, category pivot/free swap, RREF
   ```
   [[1,0,1,2,4,1,0,3,5],
    [0,1,2,3,2,5,0,6,6],
    [0,0,0,0,0,0,1,3,5]]
   ```
   This is a different RREF but the same metric values (a symmetry-related
   representative); **no strict R2 drop**.
4. **R2 hillclimb from n9best:** step0 best neighbor equals baseline
   `.006290758767103499`; no strict improvement, stops at baseline (0 steps).
   Best feasible R2 over all179 neighbors is baseline-tied; no R2≤0 and no
   point below `.006290758767103499`.
5. **Rphi hillclimb from n9best:** strict improvements along shear/column
   swap moves:
   ```
   .516431574789 (D39)
   → .477095115039 (D41, shear)
   → .473728223230 (D39, shear)
   → .472757099014 (D39, col_swap)
   → .468055736393 (D39, shear)
   → .464076115061 (D39, col_swap, local optimum; next best equal .464076).
   ```
   Final RREF
   ```
   [[1,0,6,6,3,5,0,3,5],
    [0,1,2,5,2,3,0,4,4],
    [0,0,0,0,0,0,1,2,3]], pivots [0,1,6]
   ```
   Final metrics: `R2=.136762120178`, `R_phi=.464076115061`,
   `R_J=.086256898599`, `R_full=−.029818899864`, `D=39`.
   Rphi improved by `.05235546` from baseline, but **remains above the global
   n9 Rphi minimum `.429682791149`** (Phase28/29 other shear). No Rphi≤0.
   R2 along the Rphi path stays positive (`.136–.195`), not competitive with
   baseline `.00629`.
6. **No drop below n9best R2 `.006290758767` under these moves and no
   negative R2/Rphi.** No general Grassmannian search beyond one-step
   neighbors + these two hillclimbs from n9best; multi-start/annealing/global
   classification not in this w1 deliverable. No proof; no unconditional
   Theta claim.

---

## 1. Moves and feasibility details

- Free-entry edits: add δ∈{±1,±2} mod7 to one free RREF entry (18 entries,
  72 moves).
- Pivot/free swap: swap a pivot column with a nonpivot column and re-RREF
  (18 moves).
- Column swaps: all 36 coordinate transpositions then RREF.
- Shears: right ambient elementary shears `M[:,i]+=λM[:,j]` for ordered
  i≠j, λ∈{±1,±2} (288 raw, 274 unique canonical); this tests new subspaces
  not only coordinate permutations.
- Generator replacement: for each row i and coordinate j, replace row i by
  `e_j + c row_i`, c∈{0,±1,±2} (135 raw).
- All candidates re-RREF; rank<3 discarded; hitting checked via all342
  nonzero coefficient combinations; feasible candidates evaluated by D-trie.

---

## 2. Status / missing

**Verified:** RREF/hitting/D-trie; baseline; 535 neighbors (179 feasible);
R2 local optimum at baseline (no strict drop); Rphi hillclimb to
`.464076115061` (still > global min `.429682791149`); no negative values;
walk details in output.

**Open:** broad multi-start/annealing/tabu search and classification of all
n9 Grassmannian points; whether R2 can be lowered below `.006290758767`
remains open; no all-n proof; no unconditional Theta claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase35/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/grassmann_n9.py
```
New script `scripts/grassmann_n9.py` -> `outputs/grassmann_n9.json`. Uses
copied `phi_collision.py`, `entropy_lib.py`. No pycache/network/installs/git;
writes only this member directory.

---

## 4. Handoff to lead

- Canonical RREF/hitting/all342/D-trie done; baseline R2 `.0062907587671035`,
  Rphi `.5164315747890067`, D39; baseline RREF/pivots in README.
- 535 unique neighbors; 179 feasible; **best R2 neighbor tied at
  `.0062907587671035`, no strict drop**; R2 hillclimb stops immediately.
- Rphi hillclimb improves through 5 steps to `.464076115061` (R2
  `.136762120178`, D39, final RREF in README), then local optimum; still
  above global n9 Rphi min `.429682791149`; no Rphi≤0.
- No R2/Rphi negative; no lowering below n9best R2 in this w1; no
  multi-start/annealing beyond these; no proof; no unconditional Theta claim.
