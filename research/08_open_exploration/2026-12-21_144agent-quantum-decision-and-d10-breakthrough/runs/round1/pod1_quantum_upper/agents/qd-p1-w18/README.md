# qd-p1-w18 — Gap strip inequality `Tr V_{P_a} <= 3` (Round 1)

Pod 1 quantum-upper Gap Lemma sub-track; tree `tree-a7e8c2de89848c9d`;
shared task `task-35`. Read-only prior: prior campaign Round-2
`pod4_upper_round2` (`ROUPER_REPORT_R2.md` §4; w07/w08/w10) and Round-1
`pod4_quantum_alpha/upper` reports.

## Result in one paragraph

The general noncommuting Gap strip inequality `Tr V_{P_a} <= 3` /
`S_a = 7 - 2 Tr V_{P_a} >= 1` for all `d >= 4` remains **OPEN**: no proof, no
counterexample. We re-derived and exact-checked the strip/defect identities,
gave a new range reduction valid for all `d` and all density matrices `H`
(Lemma A), reduced the uniform-`H` problem to a subspace-dimension lemma
(SDL) and proved its direct-sum form with only the partial `7d/2` bound
(Lemma B). We proved the all-`d` **projection** subcase from published
results: `alpha_p(C7)=3` (Gribling–de Laat–Laurent arXiv:1708.09696 via the
PSSTW16 odd-cycle tracial rank, independently confirmed by the tracial
inertia bound `alpha_tr(C7) <= n(A(C7)) = 3`, arXiv:2107.02567). This closes
the w10 projection-rank question for every `d >= 1` and extends to
per-message mutually orthogonal decompositions (uniform-`H` PVMs). A
captured targeted numerical search (d=3, m=4, rank-1 pieces, prescribed
rank sum 12) was interrupted by the harness restart at `t=95/120`; its 18
zero-penalty profiles all had actual `sum dim V_i <= 9 = 3d`, so no
counterexample was found and no explicit `>3d` matrices exist in outputs.

## Files

| file | role |
|---|---|
| `GAP_STRIP_REPORT.md` | full rigorous report: definitions, identities, Lemma A/B, literature proofs, search record, open status |
| `submission.json` | machine-readable claim ledger |
| `README.md` | this guide |
| `scripts/finalize_outputs.py` | fast deterministic exact checks + log parse; writes the two JSON outputs below |
| `scripts/search_sdl.py` | complex Stiefel Adam penalty search for SDL ranges |
| `scripts/search_sdl_targeted.py` | targeted rank-profile driver importing `search_sdl.run_profile` |
| `outputs/strip_identities.json` | exact incidence identities, mod-4 table, C7 adjacency inertia, d=4 attainment, literature chain |
| `outputs/search_sdl_summary.json` | parsed captured search log, honest interrupted status |
| `outputs/search_sdl_d3m4.log` | captured stdout of the interrupted targeted search |

## Reproduce the fast exact checks and outputs

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/finalize_outputs.py
```

Expected: writes `outputs/strip_identities.json`,
`outputs/search_sdl_summary.json`; prints
`feasible events: 18 max total: 9` and `inertia: 3 4 0 n(A)= 3`.
No packages installed; no git; no protected paths; no `__pycache__`/`.pyc`/
binaries left.

## Exact content of the header's status

* `S_a = sum_b d(Q_{a,b}) = 7 - 2 Tr V_{P_a}`; `D = sum_a S_a = 49 - 4m`,
  `D ≡ 1 (mod 4)`; `S_a >= 1` for every row-pair ⇒ `D >= 9` ⇒ `m <= 10`.
* At `m=11` the average strip mass is `22/7 > 3`, so one violated strip
  already suffices.
* Proved: commuting/diagonal protocols (prior w07 R2-A + re-proof),
  all-`d` projection packings `sum_b rank P_b <= 3d` (new via literature),
  orthogonal within-message piece decompositions.
* Open: general PSD effects/nonorthogonal ranges; SDL/WSSI; no
  `alpha*(C7⊠2) <= 10` claim is made here.
