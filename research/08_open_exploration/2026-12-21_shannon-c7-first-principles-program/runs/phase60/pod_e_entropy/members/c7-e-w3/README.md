# c7-e-w3 — Phase 60: `Gr(4,12)(F7)` RREF/GL4 invariance, coordinate order, hitting rarity and search guidance

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-239`) |
| Phase-60 target | theory canonical RREF/GL4 invariance, coordinate order, hitting constraint geometry/neighborhoods/search guidance; no overclaim |
| Status | `partial` — **theory only** (no evolutionary/search evaluation in this member; w1/w2/w4 run searches). Exact geometry: `Gr(4,12)(F7)` has `C(12,4)=**495**` RREF pivot charts; free entries `r(P)=Σ_i#{nonpivot c>p_i}` range **0–32**, mean **16**, histogram in JSON; `Σ7^r=[12 choose4]_7=**1.3197383365348436e27**` (formula verified). Chart adjacency (swap pivot↔free, symmetric difference2): every degree `4·8=**32**`, edges `495·32/2=**7920**`. Hitting: `K∩B12={0}`, `B12={0,±1,±2}^12` size `5^12=244,140,625`; test all2400 nonzero codewords. Random-vector heuristic: each word avoids `{3,4}` in all12 coords with prob `(5/7)^12`, expected bad words `2400·(5/7)^12=**42.33**`; independent `P(allhit)=e^{-42.33}≈**4.1e−19**` (correlations/structured K raise actual rate, as n9 random showed ~2e−4, but hitting is a rare nonconvex discrete constraint). GL4 row operations leave K/K⊥/D/trie metrics invariant → canonical RREF; column permutations preserve hitting, D relabeled/Z/weights/Ea/target/Cfull/Rfull/H−L but **change sequential R2/Rphi/RJ** → separate order optimization. Single-entry edits: `4·12·6=288` candidates, typically break hitting and may drop rank; coordinate swaps `C(12,2)=66` always hitting-safe; all perms `12!=479,001,600`. Search guidance: canonicalize RREF keys, use diversity/archives, hitting penalty/repair, structured seeds + general RREF mutants/crossover; no stochastic global proof; no new best/negative/Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. RREF chart geometry (`scripts/01_search_theory.py` → `outputs/01_search_theory.json`)

`Gr(4,12)(F7)` unique RREF per 4D row space, pivot set `P⊂{0..11}`, `|P|=4`: **495** charts. Free-entry count `r(P)=Σ_{i=1..4} #{nonpivot c>p_i}` ranges **0** (pivots at 8,9,10,11) to **32** (pivots0,1,2,3), mean **16.0**; histogram in JSON. `Σ_P 7^{r(P)}=[12 choose4]_7=((7^12−1)(7^11−1)(7^10−1)(7^9−1))/((7^4−1)(7^3−1)(7^2−1)(7−1))=**1,319,738,336,534,843,578,720,956,303**`, verified equal to chart sum.

Chart adjacency graph: pivot sets differing by swapping one pivot with one free column (symmetric difference2); degree `4×8=32`, edges `495·32/2=7920`. This is the pivot-neighbor move graph; within a chart free entries vary; RREF canonical key avoids duplicate row bases.

---

## 2. GL4 invariance and coordinate order

- **GL4(F7) row operations** leave row space `K`, `K⊥`, uniform crystal `p`, `D=K⊥∩{0,±1}^12`, trie and all order metrics invariant. RREF (fixed coordinate order) is unique; search should canonicalize/row-reduce to avoid the same subspace via different bases. Row-basis changes do not change hitting (all2400 codewords of K checked) or Rphi/R2/RJ/Rfull/D.
- **Coordinate/column permutations** preserve hitting and `D` up to relabeling, `Z`, weight multiset, `E[a]`, `target`, `C_full`, `R_full`, `H−L`, rank; they **do not preserve sequential R2/Rphi/RJ** (prefix conditional collisions reorder). D141 optimized-order record `.569253308209` vs identity-order `.573899143626` is an order effect on the same D141 plane. Order can be optimized per subspace (66 swaps, hillclimb/SA); interleaving changes trie sequence but not D.
- **RREF free-entry/pivot edits/generator replacement** change the subspace; may break hitting and/or rank. Rank4 must be checked; hitting all2400 codewords or `K∩B12={0}`.

---

## 3. Hitting constraint geometry / rarity

Hitting ⇔ `K∩B12={0}`, `B12={0,±1,±2}^12` size `5^12=244,140,625`; equivalently every nonzero codeword of rank4 K (2400) has a coordinate in `{3,4}`.

- Random rank4 heuristic: each nonzero codeword's coordinates roughly uniform; prob avoids `{3,4}` in all12 coords `(5/7)^12≈.01764`; expected bad words `2400×.017638=**42.33**`. Independent-vector P(all hit) `≈e^{-42.33}=**4.12e−19**`. Subspace words are correlated and structured K can raise the rate (n9 random searches found hitting planes ~2e−4 vs naive product tiny), but hitting is still a rare, nonconvex discrete constraint.
- Moves: coordinate permutations/column swaps always hitting-feasible (66 swaps; all `12!≈4.79e8` permutations); triangular upper-block shears preserve hitting when diagonal blocks hitting; general single-entry edits (`4·12·6=**288**`) and row replacements typically uncover a bad word and/or reduce rank; Phase35 n9 local feasible fractions were29/84–43/84 at optima, random arbitrary K far rarer. Lattice/neighborhood around a hitting plane may have sparse feasible moves.
- Hitting repair/penalty: track bad-word count over2400 (or box intersection), penalize infeasible candidates, repair by targeted row/entry edits or block/shear structure; do not discard infeasible candidates without diversity management.

---

## 4. Search guidance and no overclaim

1. Canonicalize every candidate to RREF key (row-space dedup); no need to sample GL4 row bases.
2. Separate **subspace search** (RREF pivot/free entries, generator/crossover + re-RREF, D-profile archive) from **order search** (coordinate swaps/hillclimb/SA for Rphi). Both matter; D invariant under order.
3. D-trie on `D=K⊥∩box` gives exact Rphi/R2/RJ/Rfull; D size alone not monotonic (n12 D119–169; D141 record; D39 n9), but D/weight profile is a useful archive/diversity descriptor.
4. Structured seeds (D141/D149/D171, direct sums, shears, block triangular) plus general RREF mutations/population crossover; maintain hitting feasibility/repair and diversity; substantial budget/restarts; stochastic search cannot prove global minimality.
5. Known bounds only `Rphi≥R2≥RJ`, `Rphi≥−target`, `Rphi≤H−L`; no monotonicity/obstruction theorem; no proof random search reaches below record or zero. No search/evaluation performed in this theory member; no new best/negative; no invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase60/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_search_theory.py` → `outputs/01_search_theory.json`, `outputs/01_run.log` | RREF chart count/r histogram/Gaussian binomial, adjacency degree/edges, hitting rarity estimate, move counts, GL4/order/hitting/search-guidance theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase59 synthesis, phase60 brief, prior n12 records. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Gr(4,12)(F7):495 pivot charts, r0–32 mean16, Σ7^r=[12 choose4]_7=1.31973833653484e27; adjacency degree32 edges7920 | exact combinatorics/verification | §1; JSON |
| GL4 row ops invariant K/K⊥/D/trie/metrics; column perms preserve hitting/D-relabeled invariants not sequential R2/Rphi/RJ; RREF edits/generator changes need rank/hitting check | theory | §2 |
| Hitting K∩B12={0},B size5^12; random expected bad2400(5/7)^12=42.33, independent P(allhit)≈4.1e−19; moves:66 swaps always feasible,288 single edits typically fail, triangular shears safe conditionally; n9 local feasible fractions29/84–43/84 | theory+arithmetic | §3; JSON |
| Search guidance RREF canonical/diversity/hitting repair/structured seeds+order optimization; no stochastic global proof; no new best/negative | theory/open | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
