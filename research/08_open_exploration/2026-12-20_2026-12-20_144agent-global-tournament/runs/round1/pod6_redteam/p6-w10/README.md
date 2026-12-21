# p6-w10 — Exact small-`d` independence/structure audit for `C7^⊠d`, `d = 1,2,3`

Directory: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w10/`

Deliverables:

- `script.py` — self-contained, deterministic exact checks + bounded HiGHS attempt.
- `output.json` — exact captured stdout of `script.py` on the delivered run.
- `submission.json` — machine-readable summary (not a candidate, gate not run).
- `README.md` — this file.

Run from the repository root:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w10/script.py
```

Final captured run: exit code 0, wall time **25.59 s** (`real 25.59`, `user 5.66`, `sys 0.21`, `/usr/bin/time -p`), of which 20.0 s is the explicitly capped `d = 3` HiGHS attempt. Python 3.15.0, numpy 2.5.4, scipy 1.18.1 (HiGHS), macOS, 8 CPUs. The script prints only JSON to stdout.

## 1. Result table

| `d` | vertices `7^d` | regular degree `3^d - 1` | edges | `alpha` | what we certify | one maximum independent set |
|---:|---:|---:|---:|---:|---|---|
| 1 | 7 | 2 | 7 | **3** | exact: exhaustive enumeration of all `2^7` subsets + HiGHS optimum | `[0, 2, 4]` |
| 2 | 49 | 8 | 196 | **10** | exact: explicit 181-node branch-and-bound clique-cover certificate, replayed by an independent verifier + HiGHS optimum | `[2, 11, 15, 20, 24, 28, 33, 37, 42, 46]` |
| 3 | 343 | 26 | 4459 | **33** (known; see below) | ours: explicit size-33 independent sets verified; certified upper bound **35** by the slice double-count proof; bounded HiGHS did **not** close to 33 | Lean `witness33` encoded: `[56, 126, 224, 42, 287, 204, 302, 22, 190, 107, 170, 268, 331, 93, 199, 297, 17, 80, 234, 102, 263, 172, 326, 250, 12, 75, 138, 236, 47, 153, 167, 265, 328]` |

`d = 3` exact value: `alpha(C7^⊠3) = 33` is already proved in the repository's read-only pure Lean 4 kernel file `ShannonC7/AlphaC7Cube.lean` (around lines 5509–5680): `alpha_c7_pow3_le` (`≤ 33`), `alpha_c7_pow3_ge_cube` (`≥ 33` via `witness33`), and `alpha_c7_pow3` (exact). We did **not** recompile or recheck Lean; we treated that as read-only context and independently verified a size-33 independent set against our own adjacency relation. Our own independent exact certification of the upper bound `≤ 33` is **not** achieved by the bounded HiGHS run in this artifact.

## 2. Graph definition and structure checks (all in `output.json`)

- Vertices: integers `0..7^d-1`, decoded as base-7 digit tuples `(v_0,...,v_{d-1})`, `v_i = (v // 7^i) % 7`.
- Adjacency: `u ~ v` iff `u != v` and for every coordinate `i`, `(u_i - v_i) mod 7 ∈ {0,1,6}`.
- Checked entrywise against `(A_C7 + I)^{⊗ d} - I` for `d=1,2,3` (`matches_(A_C7+I)^{tensor_d}-I_entrywise = true`). No self-loops (`trace = 0`), symmetric.
- `C7` is the Cayley graph `Cay(Z_7, {1,6})` and is a connected 7-cycle (`c7_cayley_check`).
- Degree regularity: every vertex has degree `3^d - 1` = 2, 8, 26 for `d=1,2,3`; closed-neighborhood size is `3^d`; edges `7^d(3^d-1)/2` = 7, 196, 4459.
- **Assignment correction (important):** the brief's phrase "confirm the `7^d-1` adjacency" is **false** for the strong product. `7^d - 1` = 6, 48, 342 is the degree of the complete graph `K_{7^d}`. The actual regular degree of `C7^⊠d` is `3^d - 1` = 2, 8, 26. This is recorded as `assignment_correction_degree` in `output.json`.
- Vertex-transitivity: for each `d`, all `7^d` translations `tau_a(v) = v + a (mod 7)` (coordinatewise) were explicitly checked to be adjacency-preserving bijections, and the orbit of `0` is all `7^d` vertices (`vertex_transitivity`).

## 3. Exact certificates — what is proved, and how to check it

### `d = 1` (exact, exhaustive)

All `2^7 = 128` subsets were enumerated and tested pairwise against the adjacency relation. Independent-set counts by size: `[1, 7, 14, 7, 0, 0, 0, 0]` (29 total, 7 maximum sets of size 3). Therefore `alpha(C7) = 3` and no independent 4-set exists. HiGHS MILP over the 7 edge cliques: optimal `3.0`, solver dual bound `3.0`, gap `0.0`, 1 node. Output keys: `d1.exactness_certificate`, `d1.highs_milp`.

### `d = 2` (exact, explicit branch-and-bound cover certificate)

- Primary certificate: `d2.exactness_certificate` in `output.json` contains the complete tree (181 nodes: 90 branch nodes, 91 cover leaves; 581 leaf cliques checked).
- Vertex `0` is forced by vertex-transitivity (any maximum independent set can be translated to contain it). After deleting `0` and its 8 neighbors, the candidate set is `H2 = V \ ({0} ∪ N(0))`, size 40.
- Certificate format:
  - `{"type":"cover","cliques":[...]}`: each listed set is a clique of `C7^⊠2`, and their union is exactly the current candidate mask. Any independent set takes at most one vertex per clique, so the leaf bound is `len(cliques)`.
  - `{"type":"branch","v":v,"exclude":node0,"include":node1}`: `v` is in the current mask; `exclude` certifies `mask \ {v}`; `include` certifies `mask \ ({v} ∪ N(v))` and contributes the chosen vertex `v` (bound `1 + bound(include)`). Node bound is `max(bound(exclude), 1 + bound(include))`.
- The replay verifier in `script.py` checks: each branch vertex is in its mask; each leaf clique has no non-edge pairs, lies inside the current mask, and the cliques cover the mask exactly; recomputes the root bound without trusting any claimed number. Result: computed root bound on `H2` is **9**; adding the forced vertex gives `alpha(C7^⊠2) ≤ 10`. The explicit witness of size 10 above is verified independent, so `alpha(C7^⊠2) = 10`. There is no independent 11-set.
- A second independent check is the HiGHS MILP over all 49 maximal cliques (`edge × edge`, size 4): optimal `10.0`, solver dual bound `10.0`, gap `0.0`, 1 node. Output keys: `d2.exactness_certificate`, `d2.highs_milp`, `d2.witness_verified_independent`.

### `d = 3` (known exact value 33; our independent bounds `33 ≤ alpha ≤ 35`)

What this artifact establishes independently:

1. **Lower bound 33.** Two explicit 33-vertex sets are verified pairwise non-adjacent and distinct:
   - `d3.witness` = integer encoding of the canonical `witness33` from `ShannonC7/AlphaC7Cube.lean` (base-7 digits: `(0,1,1),(0,4,2),...`); `witness_verified_independent = true`.
   - `d3.second_witness_from_exploratory_highs` = a different 33-set returned by an exploratory HiGHS run during this work; `second_witness_verified_independent = true`. (It is verified statically by `script.py`; it is not necessarily reproduced by the bounded 20 s attempt.)
2. **Upper bound 35, by the slice double-count written proof.**
   - Statement: for every finite graph `H`, if `I` is independent in `C7 ⊠ H`, write `S_i = {w ∈ V(H) : (i,w) ∈ I}`; then for each `i`, `S_i` and `S_{i+1}` are disjoint and `S_i ∪ S_{i+1}` is independent in `H`. Hence `|S_i| + |S_{i+1}| ≤ alpha(H)`; summing over `i ∈ Z_7` gives `2|I| ≤ 7 alpha(H)`, i.e. `alpha(C7 ⊠ H) ≤ floor(7 alpha(H)/2)`.
   - Chain: `alpha(C7) = 3` (exact above) gives `alpha(C7^⊠2) ≤ floor(21/2) = 10` (matching our exact `d=2` result); then `alpha(C7^⊠2) = 10` gives `alpha(C7^⊠3) ≤ floor(70/2) = 35`.
   - The local strong-product slice identity behind the lemma ("inside one slice adjacency is exactly `H`-adjacency; between adjacent slices adjacency is exactly equality-or-`H`-adjacency; non-adjacent slices have no edges") was checked exhaustively in code for `d=2` and `d=3` (`slice_double_count_proof.slice_structure_check_d2/d3.all_checks_passed = true`). This is a written proof, not merely a numerical observation.
3. **Bounded HiGHS attempt (explicitly not a certificate of exactness).** `d3.highs_bounded_attempt`: binary MILP on 343 variables with 828 inequality rows: 343 maximal-clique inequalities (`Q` size 8), 147 1-D line inequalities `≤ 3`, 21 single 2-D slice inequalities `≤ 10`, 294 pair-line inequalities `≤ 3`, 21 adjacent-pair-of-slices inequalities `≤ 10`, plus the translation symmetry break `x_0 = 1` (two rows). Time limit 20 s. Result: HiGHS status 1 (time limit reached), 7 nodes, primal selected-set size **31**, solver-reported dual bound **35.0**, gap `0.129032258`. The size-31 set from this bounded rerun is weaker than the explicit verified size-33 witnesses above; the solver dual bound 35 matches our written slice bound 35. The dual bound is solver-reported and is not a standalone proof of exactness.
4. **Why no exactness claim from us at `d=3`:** without a dual certificate or complete branch tree reaching 33, we do not claim our independent computation proves `alpha(C7^⊠3) ≤ 33`. Exploratory longer HiGHS runs (not part of `output.json`) found size 33 and dual bounds only 35–36, never closed to 33 within the attempted few-minute budgets. The exact value 33 is instead known from the repository's Lean kernel proof cited above.
5. **Assignment check "verify no independent set of size alpha+1 exists at d=1,2":** done for `d=1` by exhaustive counts (`counts[4] = 0`) and for `d=2` by the replayed branch certificate (root bound 9 on `H2`, hence no independent 11-set).

## 4. Status language — exact vs solver-reported vs reference

- **Computer-assisted exact arithmetic (independently checkable):** graph/strong-product/Cayley/degree/transitivity checks; `d=1` alpha `= 3` via exhaustive counts; `d=2` alpha `= 10` via replayed 181-node certificate plus verified size-10 witness; `d=3` `33 ≤ alpha` via verified explicit witnesses; `d=3` `alpha ≤ 35` from the slice double-count argument combined with exact `d=2`.
- **Solver-reported only (HiGHS `mip_dual_bound`):** `d=1` dual 3.0 (gap 0), `d=2` dual 10.0 (gap 0), `d=3` bounded run dual 35.0 (status 1, gap 0.129). For `d=1,2` the solver reports agree with independently verified exact certificates. For `d=3` the dual is not used as a standalone proof; the certified bound 35 comes from the written slice proof.
- **Proved (written proof):** slice double-count lemma and the `d=3` upper bound 35 (and `d=2` upper bound 10 as a corollary); details in §3 above.
- **Read-only repository reference (not re-run here):** `ShannonC7/AlphaC7Cube.lean` pure-kernel proof of exact `alpha(C7^⊠3) = 33`.

## 5. Killed / found; closed-bucket check

- **Found / corrected:** the brief's "`7^d - 1` adjacency" degree is false; actual degree `3^d - 1`. The relation defined is indeed the strong product `C7^⊠d`, with closed-neighborhood size `3^d`.
- **Killed:** nothing beyond that assignment error; no new candidate or `Theta(C7)` upper-bound mechanism is proposed. This is finite small-`d` ground truth for the `d=1..7` kill harness. No candidate gate was run (`is_candidate = false`, `gate_passed = false`).
- **Closest closed buckets:** Bucket 1 (volume/nonnegative packing/fractional clique cover) and Bucket 19 (`2^d`-cube hole-counting / parity defect). The slice double count is the existing parity/hole-counting mechanism, used only as a finite small-`d` bound; nothing here attacks or moves the `Theta(C7)` frontier.

## 6. Falsifier

- Any graph check failure in `output.json` (`matches_(A_C7+I)^{tensor_d}-I_entrywise`, Cayley, regularity, translations) or any explicitly verified witness not being independent falsifies the structural claims.
- A 12-vertex independent set in `C7^⊠2` refutes `alpha = 10`; a 4-vertex independent set in `C7` refutes `alpha = 3`; a 34-vertex independent set in `C7^⊠3` would refute the known Lean theorem `alpha_c7_pow3_le` (our own bound only rules out `≥ 36` via the slice proof and reports the bounded HiGHS dual 35).
- Smallest rerun: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error .../p6-w10/script.py` (exit 0 expected; compare with `output.json`, allowing the bounded HiGHS timing-dependent fields to vary in the 20 s attempt).
