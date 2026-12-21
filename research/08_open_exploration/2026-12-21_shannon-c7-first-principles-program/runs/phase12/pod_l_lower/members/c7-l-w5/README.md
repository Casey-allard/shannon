# c7-l-w5 — Phase 12: independent sets in the five m=4 theta-tight quotient graphs

Worker `c7-l-w5`, Pod L, Phase 12. Read `WILDCARD_IDEAS_2026-12-21.md`
(computational wildcard item 1). Wrote only under this member directory; no
git/installs/subagents/binaries; Python
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Target.** The m=4 independent-line quotients `Q_H = C7^⊠4/H` on 343
vertices with `θ(Q_H)=θ(C7)^4/7=17.307456172184565`, where `H≤F7^4` is an
independent line (`H∩D4={0}`). Find large independent sets by bitset ILS/tabu;
report verified witnesses; check lifts to C7^4.

## 1. Constructing the five graphs (`scripts/m4_search.py`)

- Of the 400 lines in `F7^4`, **360** are independent (`H∩D4={0}`), falling
  into **8 `Aut(D4)`-orbits** (`Aut(D4)=(C2)^4⋊S4`, order 384; orbit sizes
  32,96,32,48,48,48,32,24; `outputs/line_orbits.json`).
- Abelian-Cayley theta LP on the 343-vertex quotients
  (`outputs/line_theta.json`) shows exactly **five orbits** have
  `θ(Q_H)=θ(C7)^4/7=17.307456172184565`:

| `H` rep | `|S_H|` | `θ(Q_H)` | best independent set | lift size | lift rate |
|---|---:|---:|---:|---:|---:|
| `(1,1,1,3)` | 78 | 17.3074561722 | **14** | 98 | 3.146346284 |
| `(1,1,2,3)` | 80 | 17.3074561722 | **15** | **105** | 3.201085873 |
| `(0,1,2,3)` | 80 | 17.3074561722 | **14** | 98 | 3.146346284 |
| `(1,1,2,2)` | 76 | 17.3074561722 | **14** | 98 | 3.146346284 |
| `(1,1,1,2)` | 72 | 17.3074561722 | **15** | **105** | 3.201085873 |

  The other three independent-line orbits are not theta-tight:
  `(0,1,1,2)` θ=17.1801961276 (`|S|68`), `(0,1,1,3)` θ=15.3670249893
  (`|S|74`), `(0,0,1,2)` θ=11.0069156990 (`|S|62`).

- `Q_H = Cay(Z7^3, S_H)`, `S_H` = image of `D4\{0}` under `Z7^4→Z7^4/H`.
- Search (`scripts/m4_search.py`): bitset randomized greedy, `(1→2)`-swap
  improvement, plateau 1-swaps, ruin-and-recreate; 6 s per graph (plus 10 s
  retry on the two best graphs, same result 15); exhaustive `(2→3)`-swap
  check on all five best sets found none.
- **New verified witnesses:** independent sets of size **15** in
  `Q_H` for `H=(1,1,2,3)` and `H=(1,1,1,2)` (previous known ≥14 in one graph).
  All pairwise conflict checks exact; saved in `outputs/m4_witness_1.json`
  and `outputs/m4_witness_4.json` (also `m4_witness_best.json`).
- **No 16/17 witness found.** No recovery of a size-16/17 set; the best for
  the other three graphs is 14.

## 2. Lifts to C7^4

- An independent set of size `m` in `Q_H` lifts to the union of `H`-cosets in
  `C7^4`, a code of size **`7m`**; all five lifts were verified pairwise
  conflict-free: sizes 98,105,98,98,105.
- Lift rates `(7m)^{1/4}`: 3.146346284 (m=14), 3.201085873 (m=15), both below
  the certified lower bound `3.2588407547`.
- **Using the retained exact value `α(C7^4)=108`** (as given in the program
  brief) as an upper bound: `7m ≤ 108` implies `m ≤ 15`, so the two size-15
  witnesses are **optimal** (`α(Q_H)=15`) for those two quotient graphs;
  without that input only `α(Q_H)≤floor(θ(Q_H))=17` is proved by θ.
  No lift beats the d=4 record 108; a hypothetical size-16 lift (112 words)
  would contradict `α(C7^4)=108`.

## 3. Files / reproduce

- `scripts/m4_search.py` → `outputs/m4_search.json`, `outputs/m4_search.log`,
  `outputs/m4_witness_{0..4}.json`, `outputs/m4_witness_best.json`
  (witnesses for H=(1,1,2,3) and H=(1,1,1,2) are indices 1 and 4).
- `outputs/line_orbits.json`, `outputs/line_theta.json`, `outputs/p12_summary.txt`
- `README.md`, `submission.json`

Run with `PER_BUDGET=6 CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/m4_search.py`.
