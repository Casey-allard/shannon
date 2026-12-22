# c7-e-w4 — Phase 46: n12 **R2 NEGATIVE** via coordinate swap(6,11) of D171 witness

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 46; same roster) |
| Target | combined swap/edit local search around n12 D171 witness; verify rank/hitting/D-trie; seek below n9 or ≤0 |
| Status | **R2≤0 COUNTEREXAMPLE FOUND & independently confirmed:** swap coordinates **(6,11)** of D171 witness gives rank4, hitting bad0/2400, **D=171**, **R2 = −.09165432488816139** (negative!), Rφ **+.6311841635879785**, R_J −.154220326134, R_full −.200704186987. Edge H−L=1.176138541482>0 remains; Rφ positive. Original witness verified R2 .0132830642853 / Rφ .638258819391 / D171. Also single edit [3,7,0→5] gives R2 −.012314902275 at D149. No Rφ≤0; best hillclimb Rφ .5871870578 (swap(4,6) then swap(2,3)), still > n9 .429682791. EOH out of scope; corridor unchanged. |

## 1. Witness verification

Loaded D171 witness K0 rows from Phase46 brief/Phase45 record:
`[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]`.
Rank4, hitting bad0 over2400 nonzero codewords, D=171, E[a]=4.128111492897,
Z? (output), C_full=.111023022267? (order invariant), original **R2=.01328306428529524,
Rφ=.6382588193910337, R_J=−.0598217110584449, R_full=−.200704186986727** —
matches witness (Rφ grid diff ~3e−9). `scripts/01_D171_search.py`,
`outputs/D171_search.json`.

## 2. All66 swaps — negative R2

D/E/Cfull/target are permutation-invariant (D171); sequential order changes R2/Rφ/J.
- **Min R2: swap(6,11)** → K rows (original-basis columns swapped):
  `[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],
  [0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]`
  **D=171, rank4, hitting bad0/2400, R2=−.09165432488816139**,
  Rφ=+.6311841635879785, R_J=−.154220326134, R_full=−.200704186987.
  This is a genuine negative R2 face point (R2 is only a lower bound; its
  negativity does not refute H−L positive1.176138541482 or Rφ).
- Min Rφ among swaps: swap(4,6), Rφ=.5957880353118172, R2=.082276316423.
- R2 range across swaps includes negative; no Rφ≤0.

## 3. All288 single-entry edits (4×12×6)

rankfail0; hitting failures206; **82 hitting edits evaluated**.
- **Min R2 edit [3,7,0→5]:** K row4 becomes `[0,0,0,0,0,0,5,5,0,1,2,3]`,
  **D=149, R2=−.01231490227476595**, Rφ=.658238102603, R_J=−.053207557049,
  R_full=−.096185111771. Also negative R2!
- Min Rφ edit [3,11,3→4]: Rφ=.638258819391 unchanged to rounding (same as original), R2=.013283064285.
- No Rφ≤0; negative R2 from both swap and edit channels.

## 4. Greedy combined hillclimb

Neighbors: all66 swaps + all valid edits (rank4 & hitting). R2 hillclimb
from original: first step swap(6,11) → **−.091654324888**, then no further
improving neighbor (2 iterations; confirms local min within one swap/edit).
Rφ hillclimb: swap(4,6) → .5957880353, swap(2,3) → **.5871870577846119**
(R2=.096356606308), then stops (3 iterations); still > n9 Rφ .429682791.
No Rφ≤0. SA/tabu/random restarts beyond greedy were not completed; all
single swaps & edits exhaustive. `outputs/D171_search.json` has full rows.

## 5. Consequence / status

**R2 positivity is FALSE at n12** (negative values −.09165 and −.01231 at
valid rank4 hitting D171/D149 face points). R2 remains a valid lower bound
but useless there; **Rφ remains positive on all tested points** (best
Rφ .587187 > n9 .429683) and H−L positive. R_J/R_full positivity already
false; only Rφ (and true gap) survive as positive tested entropy targets.
No Rφ≤0; no unconditional Θ claim; EOH out of scope; corridor unchanged.

## 6. Artifacts

* `scripts/01_D171_search.py` → `outputs/D171_search.json`, `.log`
Read-only input: Phase45/46 witness rows. Only this member dir written; no
pycache; no git.
