# c7-e-w4 — Phase 60: evolutionary/targeted general rank4 n12 search; no improvement over D141 record

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 60; same roster) |
| Target | independent evolutionary/targeted search over general rank4 hitting K≤F7^12 around D141/D149/D171/random; exact Rφ; validate best; seek below `.569253308209` or ≤0 |
| Status | **No new best, no Rφ below record, no Rφ≤0.** Best found is seed D141: D141, R2 `.341589235681`, Rφ **`.569258290646`** (our 10001-point φ grid; exact record `.569253308209` differs by +~5e−6 grid artifact). Search: population28, **80 generations**, 5,202 proposals, 1,559 unique evaluated, 381 cache hits, rankfail255, hitfail3010, elapsed30.4s; targeted all-swap/all-single-edit hillclimb from best found **no improving neighbor** (0 iterations). No candidate below record/≤0; record `.569253308209` stands. EOH out of scope; corridor unchanged. |

## 1. Evaluator and seeds

General rank4 K (4×12) over F7; RREF canonicalization; hitting brute over all
2400 nonzero codewords; MITM6+6 D=K⊥∩{0,±1}^12; exact D-trie Rφ/R2/RJ/Rfull
with φ grid10001. Seeds verified:
- **D141 record** rows from Phase47: D141, R2 `.341589235681`, Rφ
  `.569258290646` (grid; exact `.569253308209`).
- D171 WitnessA: D171, R2 `−.091654324888`, Rφ `.631184137586`.
- D149 WitnessB: D149, R2 `−.012314902275`, Rφ `.658238081028`.
All rank4/hitting bad0. `scripts/01_evo_n12.py`, `outputs/evo_n12.json`.

## 2. Search budget and results

Evolutionary population28 (elites6), 80 generations; mutations: multi-entry
edits ±1/±2, generator row replacement/row+random, column swaps/shears,
coordinate permutations, row crossover/inheritance; every child checked
rank4/hitting then evaluated with cache. Stats:
- proposals **5,202**; cache hits381; **unique evaluations1,559**;
  rankfail255; hitfail3,010.
- best history: at gen0 best D141 `.569258290646`; best stayed exactly
  D141 grid value through gen80 (no lower Rφ found).
- targeted greedy hillclimb from best over all66 swaps +288 single-entry
  edits: **no improving neighbor** (0 iterations); best remains D141.
- Other seeds/pop children with negative R2 (D171/D149 etc) all have Rφ
  ≥.631/.658, far above best; Rφ never approached below `.569258`.

Best candidate: D141 rows `[[6,4,4,0,0,3,1,4,0,2,0,6],
[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],
[2,2,4,6,2,2,1,2,4,0,3,6]]`; rank4, hitting bad0/2400, D141, R2
`.341589235681`, Rφ grid `.569258290646` (exact record `.569253308209`).
No new best validated; no Rφ≤0.

## 3. Coverage / status

Substantial stochastic search: 80 generations, population28, 1559 unique
evaluations from 3 seeds, mutations/crossover/order moves + exhaustive
single-swap/edit hillclimb at best. Search is non-exhaustive over the
huge Grassmannian [12 choose 4]_7; no global-min claim. No below-record or
negative counterexample found. No uniform proof; no unconditional Θ claim;
EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_evo_n12.py` → `outputs/evo_n12.json`, `.log`
Read-only inputs: Phase47 D141 rows, Phase46 D171/D149 rows. Only this
member dir written; no pycache; no git.
