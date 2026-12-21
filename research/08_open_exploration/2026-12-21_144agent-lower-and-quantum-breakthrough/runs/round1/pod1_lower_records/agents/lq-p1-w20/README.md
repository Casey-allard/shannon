# lq-p1-w20 — d=8 P4-tail / tail-lift / structured-symmetry search from the M=12143 seed

**Pod:** pod1_lower_records · **Agent:** lq-p1-w20 · **Round:** 1 (isolated)
**Best verified M for d=8:** **12143** (the read-only seed, exactly re-verified; **no M≥12144 witness found**).
**Status:** `computer-assisted (exact arithmetic)` for the seed verification and structural decomposition; the search for a larger lift is a **negative numerical search result** (not a proof of optimality of 12143). **No new record is claimed.** M=12143 equals the seed; it is NOT an intermediate improvement (needs ≥12144) and does NOT beat the certified baseline (d=8 threshold is **12721**).

## Exact verification of the seed (two independent methods)

Read-only input: `seeds/d8_M12143.txt`
SHA-256: `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59`
d=8, M=12143, all points distinct in `[0,6]^8`.

* **Method A (exact big-integer bitmask):** `S` is a Python big integer over `7^8=5,764,801` bits (base-7 packed index). The Minkowski sum `S + {-1,0,1}^8 mod 7` is computed with 8 cyclic digit-shift passes (`up`/`down` per coordinate using exact digit masks). Result: `popcount(S)=12143`, `popcount(S ∩ (S+{-1,0,1}^8))=12143` (only self pairs) ⇒ zero conflicts.
* **Method B (direct cyclic-coordinate/Chebyshev test):** for every point `i`, compare against all points in exact `int16` numpy arithmetic `(P-P[i]) mod 7` and count rows whose every coordinate is in `{0,1,6}`: `0` distinct conflicting ordered pairs ⇒ zero conflicts.

Both methods are run from `finalize_verify.py`; exact numbers are in `output.json` / `output.txt` (Method A ≈ 8–10 s, Method B ≈ 39–58 s on this machine).

Run:
```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  TMPDIR="$PWD/tmp" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error finalize_verify.py
```

## Structural analysis (exact)

The seed has a clean **fiber-lift / type-product** structure over `Z7^3 × Z7^5`:

* 1D slice counts per coordinate are in `output.json` (`one_dim_slice_counts`); the first three coordinates are structurally special (67 occupied prefix triples), coordinates 3..7 form 5D tails.
* **67 prefix triples** `u∈Z7^3`, partitioned into **6 types** with identical 5D tail sets:
  `|T| × #prefixes`: `367×3 + 359×25 + 341×5 + 26×5 + 8×10 + 8×19 = 12143`.
* Reading `ShannonC7/TandonDataLower.lean` read-only (same trie parse as the stage-21 materialization) gives **5 fibers in `Z7^5`** of sizes `[359, 8, 341, 26, 8]` (`tB5, tPH5, tXV5|tX05, tXH5, tPV5`). The seed is the lift of a **70-vertex `C5 × Z7^3` catalyst** `(h,u)` via `tau(h)=2h mod 5`: `(u, v)` for every `v` in fiber `tau(h)`.
* **Fiber cross-conflict matrix** (ordered conflicting-pair counts):
  ```
  [[359, 0, 1835, 149, 0],
   [0, 8, 0, 30, 11],
   [1835, 0, 341, 0, 21],
   [149, 30, 0, 26, 0],
   [0, 11, 21, 0, 8]]
  ```
  The zero-conflict compatibility graph on the 5 fibers is exactly a **5-cycle** `0-1-2-3-4-0`.
* **Allowed compatible fiber subsets** (mask, colors, union weight): `(∅,0)`, `{0}:359`, `{1}:8`, `{0,1}:367`, `{2}:341`, `{1,2}:349`, `{3}:26`, `{2,3}:367`, `{4}:8`, `{0,4}:367`, `{3,4}:34`.
  The six observed tail sets match `{0,1}` (3 prefixes, 367), `{0}` (25, 359), `{2}` (5, 341), `{3}` (5, 26), `{4}` (10, 8), `{1}` (19, 8); weighted sum = 12143.
* This reduces any fixed-fiber tail-lift to a weighted CSP on `Z7^3` (343 points): assign each point an allowed fiber subset; conflicting points (`all coords cyclic dist ≤1`, 4459 unordered pairs) must carry cross-compatible subsets. It is modelled exactly in `catalyst_model.py`; the seed assignment has objective 12143 and is feasible.

## Negative evidence for direct lifts / search attempts

All exact/structural and search receipts are captured:

* **No single-point extensions (exact):** single-prefix additions keeping all other types fixed = `[0,0,0,0,0,0]`; single-tail additions to each fiber while keeping compatibility with its compatible-fiber union = `[0,0,0,0,0]`. For every fiber, the closed 5D neighborhood of `fiber_c ∪ compatible fibers` covers all `16807 = 7^5` points (`fiber_neighborhood_cover_sizes` in `output.json`).
* **Coordinate ascent from the seed:** remains at objective 12143 (`coord_ascent_log.txt`).
* **Seeded simulated annealing on the 343-point catalyst CSP:** 2 restarts × 150,000 steps (T0=500, T1=2) best objective 12143 (`sa_11_log.txt`, `sa_11.json`); short 5,000-step run also 12143. No state >12143 observed.
* **Large-neighborhood search (LNS):** 200 destroy/rebuild iterations (radius-1 balls / random 8-30 point sets / sparse radius-2 sets; random greedy rebuilds) best 12143 (`lns_log.txt`).
* **Multi-start greedy coordinate ascent:** 40 random starts (noise/plain), best objective **10643** (`multistart_output.txt`) — below the seed.
* **MILP formulation (`catalyst_milp.py`, 3430 binary variables, 446,243 rows, 1,296,540 nonzeros):** the sign-correct solve was launched with a 60 s budget but had not finished when the session was interrupted; no result was saved. The earlier accidental wrong-sign run only returned the empty assignment (objective 0) and is not evidence. **No optimality claim for 12143 under the fixed-fiber CSP is made.**
* **No witness file `witness_d8_M*.json` is saved** because no candidate with `M ≥ 12144` was found. The seed remains a read-only input (not a new candidate witness). The verified baseline threshold is 12,721; 12,143 is 578 below it.

## Files

Scripts:
* `finalize_verify.py` — consolidated exact two-method verification, structural analysis, saturation checks; writes `output.json` and `output.txt`.
* `catalyst_model.py` — builds the fixed-fiber catalyst CSP model from `fibers.json`; seed assignment/feasibility/objective helpers.
* `catalyst_sa.py` — coordinate ascent from seed (`coord_ascent_log.txt`).
* `catalyst_search.py` — seeded simulated annealing on the catalyst CSP (`sa_11_log.txt`, `sa_11.json`).
* `catalyst_lns.py` — large-neighborhood search (`lns_log.txt`).
* `multistart.py` — 40-start random greedy coordinate ascent (`multistart_output.txt`).
* `catalyst_milp.py` — exact MILP formulation for the fixed-fiber catalyst CSP (solve not completed; no result claimed).
* `fiber_graph.py` — parses Lean fibers into `fibers.json`, computes compatibility graph/allowed subsets.
* `fiber_extend.py` — fiber augmentation check (0 candidates).
* `catalyst_info.py` — catalyst/Lean-fiber provenance parse (70 vertices, 67 triples, 5 fibers).
* `analyze_seed.py`, `analyze2.py`, `analyze3.py`, `analyze5.py` — exploratory structural analysis (slice counts, prefix/tail groups, compatibility matrix).
* `explore_lift.py`, `explore_lift2.py` — exploratory lift/saturation analysis.

Data / captured outputs:
* `output.json`, `output.txt` — exact verification + structural + negative-search receipt.
* `fibers.json` — parsed read-only Lean fiber coordinates (`tB5,tPH5,tXV5,tX05,tXH5,tPV5`).
* `multistart_output.txt`, `coord_ascent_log.txt`, `sa_11_log.txt`, `lns_log.txt`, `sa_11.json` — captured deterministic search logs/state (all best ≤12143; `sa_11.json` objective 12143).

## Falsifier

Re-run `finalize_verify.py`: if either exact method reports a non-self conflict pair (Method A `inter>12143`, or Method B `conflict_pairs>0`) then the seed verification is false. Any explicit 0-conflict `Z7^8` witness with `M ≥ 12144` refutes the "no improvement found in this seat's search" statement (and `M ≥ 12721` would beat the certified lower-bound baseline). Re-running a search script with a different random outcome does not refute the recorded negative search; producing a larger feasible catalyst/fiber-lift assignment does.

## Closed-bucket check

Closest buckets: 19 (cube hole-counting/parity) and 35 (KM spectral positivity) — neither is used. This is a direct constructive discrete independent-set / fiber-lift search (Pod 1 lower-bound mission), not an upper-bound engine; no closed bucket (1–37), no POD1C, no T4-SHEARER-TC-1118, and no single-vertex P3 local-field variance floor is revived.

## Blockers

The fixed-fiber lift is locally saturated (no single prefix/tail additions); the remaining improvement direction is a different catalyst assignment / different fiber sets or a genuinely new construction; the exact fixed-fiber MILP optimum is not settled.
