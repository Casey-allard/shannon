# Phase 14 / Pod S / worker `c7-s-w1` — row-fibre clique cover for Q_H², Q_H=(1,1,2,3)

**Write scope:** only `runs/phase14/pod_s_spectral/w1_rowfibre_cover/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Graph `G=Q_H` (m=4 rep `(1,1,2,3)`): 343 vertices, 80-regular, 27,440 edges, simple symmetric. The Phase-12 w3 witness `ind_E_1123_ils.npy` has size **15** and **0 conflicts**; `α(G)=15` is cited from Phase-12 Pod V exact result (not recomputed here).

**All maximal cliques enumerated:** **14,798** (bitset Bron–Kerbosch, 0.3 s), distribution
`{7:4851, 8:2058, 9:3430, 10:1715, 11:1029, 12:686, 13:686, 16:343}`; clique number **16**.

**Row-fibre model** (for `S⊂V(G⊠G)` independent, `Y_x={y:(x,y)∈S}`, `m_x=|Y_x|`):
```
m_x ∈ {0,...,15};   Σ_{x∈C} m_x ≤ 15  for every maximal clique C of G;   maximize Σ_x m_x = |S|.
```
(Every edge/clique inequality is included because each edge lies in a listed maximal clique; a clique of size2 has m_x+m_{x'}≤15.)

| bound | value |
| :--- | ---: |
| LP relaxation (all 14,798 clique rows) | **321.5625** |
| HiGHS MILP, 120 s time limit | incumbent **310**, solver dual upper bound **320**, gap .03226 (time limit reached, not proven optimal) |
| best row-fibre upper recorded | **320** (MILP dual; LP weaker at321.56) |
| product baseline `15²` | 225 |
| theta upper `θ²=17.307456172²` | 299.548039152 |
| integer theta floor | 299 |

**Outcome:** the row-fibre clique relaxation is **too weak** to prove product optimality (`≤225`) or even the theta integer bound299: best upper320, far above225 (gap95) and ~20 above299. No independent set in `G⊠G` was constructed here; MILP m-values `(0:52,1:272,2:19)` are only a relaxation incumbent, not necessarily realizable row fibres/column sets. No finite-only `Theta(C7)` claim.

## Data for w2/w3 search

- `outputs/cliques_1123.json` — all **14,798 maximal cliques** as vertex-index lists (each index in `0..342` matching `A_E_1123.npy` ordering); can be used as clique constraints/tabu/separation lists.
- Maximal cliques of size16 count343 (one per translate orbit likely); size13/12 multiples343; all constraints gave the above LP/MILP.

## Why row-only constraints cannot reach225/299

The LP/MILP above uses only row counts `m_x`. It already includes all clique constraints of G (including edges): if `x~x'` then `m_x+m_{x'}≤α(G)=15`. Column-set constraints (`{x:y∈Y_x}` independent) and compatibility of actual independent sets `Y_x⊂G` are not representable by scalar `m_x`; adding them would require the full 0/1 matrix `y_{xy}` / column variables. No extra valid inequalities beyond cliques were implemented. The row-fibre bound320 is therefore an upper bound only and cannot certify `≤225` or `≤299`.

## Files / reproduce

- `scripts/01_rowfibre_cliques_lp.py` — verifies graph/witness, enumerates all maximal cliques, builds sparse clique matrix, solves LP, writes cliques/JSON (<5 s). MILP 120 s was run separately; result recorded in output.
- `outputs/cliques_1123.json`, `outputs/01_rowfibre_cliques_lp.json`.
- `README.md`, `submission.md`.

Run pinned: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_rowfibre_cliques_lp.py`. No `__pycache__`.
