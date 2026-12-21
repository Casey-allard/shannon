# Phase 14 submission — `c7-s-w1`: row-fibre clique relaxation for `Q_H²`, `Q_H=(1,1,2,3)`

**Scope:** Phase 14, Pod S, task-113. Write scope only this directory.
**Verdict:** row-fibre clique LP/MILP computed; **upper320**, too weak to prove `α(G⊠G)≤225` or theta floor299. No finite-only `Theta(C7)` claim.

## 1. Graph and alpha witness verification

From read-only Phase-12 w3 outputs:
- `A_E_1123.npy`: 343×343 symmetric 0/1, zero diagonal, 27,440 ones, every degree80 (80-regular); simple graph G.
- `ind_E_1123_ils.npy`: 15 indices; `A[np.ix_(ind,ind)].sum()==0` — **zero conflicts**, size15. `α(G)=15` exact cited from Phase-12 Pod V; not independently recomputed.

## 2. Maximal clique enumeration (all cliques)

Bitset Bron–Kerbosch on G (343 vertices): **14,798 maximal cliques** in 0.3 s.
Size distribution: `{7:4851, 8:2058, 9:3430, 10:1715, 11:1029, 12:686, 13:686, 16:343}`; maximum clique size **16**. Full list saved as `outputs/cliques_1123.json` (14798 lists of vertex indices, 132,398 incidences).

## 3. Row-fibre integer program

For independent `S⊂V(G⊠G)`, row fibres `Y_x={y:(x,y)∈S}` and `m_x=|Y_x|`:
- each `Y_x` independent in G ⇒ `0≤m_x≤α(G)=15`;
- if `x~x'`, `Y_x∪Y_{x'}` independent in G (disjoint cross-nonadjacent) ⇒ `m_x+m_{x'}≤15`;
- more generally for every clique C of G, `Σ_{x∈C}m_x≤15`.

We enumerated all maximal cliques of G; imposing the clique inequalities for all maximal cliques covers every clique (any clique lies in a maximal clique and m≥0). LP/MILP:
```
maximize Σ_x m_x   s.t.  Σ_{x∈C} m_x ≤ 15 (all 14,798 maximal C),  0≤m_x≤15,  m_x integer.
```

Results:
| run | result |
| :--- | :--- |
| LP relaxation (HiGHS, 4.3 s) | **321.5625** |
| MILP (HiGHS 120 s, time limit reached) | incumbent **310** (`0:52, 1:272, 2:19`), dual upper bound **320**, gap .03226, not optimal |
| best upper recorded | **320** (MILP dual; LP321.56 weaker) |
| product baseline `α(G)²=15²` | 225 |
| `θ(G)²=17.307456172²` | 299.548039152 |
| integer theta floor | 299 |

Thus the row-fibre clique bound is **320**, far above225 and about20 above299. It does **not** prove product optimality (`α(G⊠G)≤225`) and does not recover the theta integer upper. The MILP incumbent `m` values are not an actual row-fibre configuration; column-set constraints and compatibility of actual independent sets `Y_x` are not represented by scalar `m_x`. Adding column constraints requires full `y_{xy}` variables; not implemented here. No additional valid inequalities beyond all cliques were used.

## 4. Search data

- `outputs/cliques_1123.json`: all maximal cliques; usable clique constraints for w2/w3 search.
- `outputs/01_rowfibre_cliques_lp.json`: graph/witness checks, clique distribution, LP/MILP values, bound comparison.

## 5. Files

- `scripts/01_rowfibre_cliques_lp.py` — verification, Bron–Kerbosch all maximal cliques, sparse clique LP and outputs (<5 s). The 120 s MILP result was obtained in a separate run and recorded in the JSON; script does not rerun MILP.
- `outputs/cliques_1123.json`, `outputs/01_rowfibre_cliques_lp.json`.
- `README.md`, `submission.md`.

No files outside scope modified; no git/installs/`__pycache__`; no finite-only `Theta(C7)` claim.
