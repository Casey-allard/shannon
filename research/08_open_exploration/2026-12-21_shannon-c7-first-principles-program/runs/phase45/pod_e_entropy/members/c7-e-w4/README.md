# c7-e-w4 — Phase 45: n12 witness coordinate permutations; swap(3,4) drops R2 to .01939079 (still > n9)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 45; same roster) |
| Target | coordinate-permutation order search from n12 non-product witness (K12 D149, R2 .040428933615, Rφ .661998980405); all66 swaps/hillclimb/SA/tabu; seek drop toward n9 `.006290758767`/`.429682791149` or ≤0 |
| Status | **Substantial R2 order drop:** witness verified D149/E3.843092806/Cfull .111023022/C_full invariant. **All 66 single swaps:** min R2 **`.019390791170`** at **swap(3,4)** (`perm [0,1,2,4,3,5,6,7,8,9,10,11]`), Rφ `.647015185`, R_J `−.020930932`, R_full `−.065035952`; this beats n12 semigroup 2a `.043910864` but remains **above n9 `.006290758767`**. Min Rφ **`.613381438`** at swap(3,6) (R2 .108498900). Greedy hillclimb for Rφ improves to **`.597010947`** at perm `[0,1,2,5,6,4,3,7,8,9,10,11]` (4 iterations). R2 hillclimb stops at swap(3,4). No R2/Rφ≤0; no below-n9. 24-restart hillclimb +6000-step SA were still running at deadline and killed; only swaps/hillclimb saved. EOH out of scope; corridor unchanged. |

## 1. Witness verification and invariance

Loaded `K12` 4×12 from Phase44 PodS
`w1_n12_nonsemigroup/outputs/02_verify_witness.json`; rank4/hitting2400;
enumerated D=K⊥∩{0,±1}^12 (D149, Z3.241831803465, E[a]3.843092805525,
Cfull .111023022267, target2.263053643645). D, E, Cfull, target are invariant
under coordinate permutation; only sequential R2/Rφ/R_J order changes.
Original order: R2 `.0404289336148`, Rφ `.6619989703` (grid interpolation
differs from witness .6619989804 by ~1e−8; R2/RJ exact), R_J
`−.00323473552`, R_full `−.06503595228`, matching witness.
`scripts/01_n12_perm_search.py`, `outputs/n12_perm_search.json`.

## 2. Permutation search results

### All 66 single swaps (from identity order)
- **Min R2: `.0193907911701241` at swap(3,4)**,
  perm `[0,1,2,4,3,5,6,7,8,9,10,11]`; Rφ `.647015185295`,
  R_J `−.020930932167`, R_full `−.065035952278`.
- **Min Rφ: `.613381437984` at swap(3,6)**,
  perm `[0,1,2,6,4,5,3,7,8,9,10,11]`; R2 `.108498900121`,
  R_J `.069294429620`, R_full `−.065035952278`.
- Original R2 `.040428934`; swap(3,4) lowers R2 by `.021038142` (52%).
  This beats prior n12 best 2a `.043910864`, but is still above n9 best
  `.006290758767` and positive.

### Greedy best-swap hillclimb
- From original for R2: 2 iterations (first swap(3,4), no further improving
  swap) → local minimum **R2 `.019390791170`**, perm `[0,1,2,4,3,5,6,7,8,9,10,11]`.
- From original for Rφ: 4 iterations → best **Rφ `.597010947055`**, perm
  `[0,1,2,5,6,4,3,7,8,9,10,11]`; R2/R_J/R_full for this perm were not
  saved before deadline. This beats swap(3,6) Rφ `.613381`.

No R2≤0/Rφ≤0; no below-n9 R2/Rφ. R2 best `.01939079` remains ~3.08× n9
`.00629076`; Rφ best `.597011` > n9 `.429683` but below original witness
`.661999`. R_J/R_full remain negative allowed.

## 3. Coverage / status

Completed: witness verify, all66 single swaps, greedy best-swap hillclimb
from original for R2 and Rφ. **Not completed:** 24 random-restart hillclimbs
and6000-step SA were still running at deadline (killed); no tabu/2-swap
beyond swaps; no saved path/minima for restarts. Evaluation D-trie ~fast
(D149); coverage partial but all single swaps exhaustive from witness.
No uniform proof; no unconditional Θ claim; EOH out of scope; corridor
unchanged.

## 4. Artifacts

* `scripts/01_n12_perm_search.py` → `outputs/n12_perm_search.json`, `.log`
Read-only input: Phase44 witness JSON. Only this member dir written; no
pycache; no git.
