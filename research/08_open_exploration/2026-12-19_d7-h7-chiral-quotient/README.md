# d=7 |H|=7 quotient and chiral-Möbius assault

| Field | Value |
| :--- | :--- |
| Status | closed (classification + focused search completed; no new d=7 record) |
| Started | 2026-12-19 |
| Question | Can d=7 |H|=7 quotients or non-product 7D chiral Möbius lifts break M=3686? |
| Builds on | `2026-12-19_chiral-nonproduct-d6-d7` (6c84d78b), Stage-12 quotient machinery |
| Assumption it breaks | The |H|=7 d=7 quotient branch left untested in 6c84d78b |

## Outcome

**No new d=7 record.** The best new full-space witness is **M=3325** (475
cosets in the v=[1,1,2,2,2,3,3] quotient), below the 3686 champion.  The
target 527 cosets = M=3689 was not reached.  No new d6/d7 packing improves the
Cycle-24-A d=700 composition lower bound.

## 1. Full |H|=7 1D-subgroup classification (d=7)

Canonical classes are the B7 signed-permutation classes of nonzero vectors
v∈Z7^7 with sorted absolute coordinates in {0,1,2,3}, after unit scaling, with
H=<v> required to intersect B1={0,±1}^7 only at 0.  Exact degree is
`|(H+B1)/H|-1`.

- Raw sorted nonzero classes: **119**.
- Valid non-degenerate classes: **98**; 21 invalid because H meets B1
  (their quotient cosets cannot be safely expanded).
- Full-support valid classes: **33**.
- Classes with quotient degree <1900: **6** (all low-support); minimum degree
  **1700** at v=[0,0,0,0,0,1,2], [0,0,0,0,0,1,3], [0,0,0,0,0,2,3].
- Next low-degree: degree 1862 at three support-3 classes.
- Full-support minimum degree is **2122**; the requested extensions
  [1,1,2,2,2,3,3], [1,2,2,2,3,3,3], [1,1,1,2,2,3,3] all have degree **2186**
  (edges 128,590,357 on 117,649 cosets; closed-neighborhood size 2187).
- Representative degree-1700 graph: v=[0,0,0,0,0,1,2] after rotation/scaling
  [1,2,0,0,0,0,0], deg_sp=1700, edges=100,001,650.

The full class table, support, degree, closed-neighborhood size, edge count and
requested-extension flags are in `results/d7_h7_classes.json`.  The quotient
graphs are Cayley graphs on the 117,649-coset quotient; the closed neighbourhood
is H+B1, of size deg+1.  I did not compute a separate maximum-clique table.

## 2. Search on top/low-degree quotients

**Lowest-degree class (v=[1,2,0,0,0,0,0] rotated):** a cold `coset_deep` run
(1000 iterations, 10 threads) best weight 2254 = 322 cosets.  This is far below
527; I did not decode or promote it.

**Best full-support class from the d6 shift lift: v=[1,1,2,2,2,3,3]**
(degree 2186).  A per-point chiral-shift lift of the verified d6 M=1099
witness chooses t∈Z7 per d6 point and maps y to the coset of (t,y), i.e.
syndrome y - t*v_tail.  Greedy blocked-coset search accepted:

| lift seed | accepted cosets |
|---|---:|
| d6 M=1099, v=[1,1,2,2,2,3,3] (100 random orders) | **471** |
| d6 M=1099, v=[1,1,1,2,2,3,3] | 342 |
| d6 M=1099, v=[1,2,2,2,3,3,3] | 301 |
| d6 M=1109, v=[1,1,2,2,2,3,3] | 240 |

After the d6 M=1099 shift lift: `coset_deep_warm` from 471 cosets reached
**474 cosets (M=3318)** in 3000 iterations/10 threads (21.3 s), then 8 parallel
seeds reached **475 cosets (M=3325)**.  Further 8 runs ×12000 iterations from
475 stayed at 475.  The decoded C7^7 witness is independently verified:
**M=3325, 3325 unique, 0 conflicts**, and has chiral concentration
**19.602670×** (seed_d7_3686 is 13.767472×).  Receipts:
`checks/d7_v1122233_M3325.txt`, `checks/verification_and_chirality.json`.

I did not attempt the 7D chiral Möbius wave initializations (the third seed
family requested): they remain untested.  The |H|=49 quotient and the 32-thread
local search from seed_d7_3686 were intentionally not rerun.

## 3. Downstream and verification

No witness above 3686 was found, so the d700 composition lower-bound check was
not triggered; the current Cycle-24-A value remains 3.2588407547489267.

`checks/verify_packing.py` performs an independent exact pairwise non-adjacency
check over all pairs, duplicate detection and range check.  The M3325 result is
a valid new non-product d7 quotient witness, but it does **not** improve the
record and is not promoted.

## Files

- `results/d7_h7_classes.json` — all 119 classes; 98 valid, degree/edge/support table
- `results/d7_full_support_shift_seeds.json` — accepted coset counts for each full-support class from d6 M1099 shift lift
- `checks/d7_v1122233_M3325.txt` — 475-coset d7 quotient witness unwrapped to C7^7
- `checks/verification_and_chirality.json` — pairwise verification and chiral concentration
- `search/classify_h7.py`, `search/chiral_shift_seed.py` — reproducible classification and lift generators
