# c7-e-w4 — Phase 40: verify general n21 G=[I7|C14]; limited systematic edits; no drop

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 40; same roster) |
| Target | independent local/random search from G=[I7|C14]; multi-entry edits/SA/tabu/perms/shears; verify hitting823542; MITM D-trie R2/Rφ; seek below n9 or ≤0 |
| Status | **G verified exactly:** rank7, hitting all823542 nonzero coefficients (fast test on 78124 bad systematic vectors gives0 failures), MITM10+11 D-trie **D=9533**, E[a]=8.334282935661, R2 **1.082317860029**, Rφ **1.594580776045**, R_full −.927891573025. Limited C14 systematic edit search: 9 random multi-entry trials, 3 hitting candidates evaluated (plus original); **no drop below G** on R2 (min remains1.08231786); best Rφ 1.584913431 (tiny below original 1.594580776) but far above n21 direct min1.011856 and n9 .429682791. No R2/Rφ≤0. EOH out of scope; corridor unchanged. |

## 1. G verification

Loaded read-only `runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json`,
G 7×21 `[I7|C14]`, rank7. Because G is systematic, hitting all823542
nonzero a∈F7^7 reduces to hitting the 78124 nonzero bad systematic vectors
a∈{0,±1,±2}^7 (the first7 coordinates already have a 3/4 iff a has one;
only those a need C14 part to hit {3,4}). Checked: **0 bad** over 78124.
MITM10+11 D-trie (3^10+3^11 offsets, syndrome matching F7^7) evaluated:
D9533, E[a]8.334282935661, C_full .018688330383, target4.907747567;
**R2=1.082317860029, Rφ=1.594580776045, R_full=−.927891573025**
(Pod V Rφ 1.594580738673 differs only by φ grid resolution ~4e−8).
`scripts/01_G_search.py`, `outputs/G_search.json`.

## 2. Limited local search (systematic C14 edits)

Moves: random multi-entry edits to C14 (1–3 entries each ±1/±2 mod7),
retain systematic form, fast hitting test over78124 bad vectors; evaluate
hitting candidates via MITM D-trie. 9 trials total → 3 hitting candidates
evaluated (plus original); 6 edits failed hitting. Results:
| candidate | D | R2 | Rφ | R_full |
|---|---:|---:|---:|---:|
| **G original** | 9533 | **1.082317860029** | 1.594580776045 | −.927891573025 |
| edit_t3 | 9147 | 1.112490326567 | 1.614406239343 | −.899575877850 |
| edit_t4 | 9563 | 1.083359165326 | 1.604817859441 | −.930841982863 |
| edit_t9 | 9237 | 1.099140879977 | **1.584913430889** | −.912946086856 |

No R2 improvement; Rφ best edit_t9 1.584913431 (slightly below original by
.00967) but still far above n21 direct min Rφ1.011856 and n9 .429682791.
No R2/Rφ≤0; no drop toward n9. R_full negative at all rows (allowed
relaxation; H−L=2.058242447593>0).

## 3. Coverage / missing work

Coverage is very limited: 9 C14 edit trials, 3 hitting evaluations, original
verified; **no SA/tabu hillclimb batches, no permutations/shears/triangular
transforms, no generator replacements/free-RREF moves, no random restarts**.
Thus no claim G is local/global minimum; only original + edits tested. MITM
evaluation ~2–3s per candidate (D9147–9563). No uniform proof; no
unconditional Θ claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_G_search.py` → `outputs/G_search.json`, `.log`
Read-only inputs: Phase39 PodS `w1_new_G.json`, prior values. Only this
member dir written; no pycache; no git.
