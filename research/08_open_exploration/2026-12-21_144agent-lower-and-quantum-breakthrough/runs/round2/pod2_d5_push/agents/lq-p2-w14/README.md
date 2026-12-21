# lq-p2-w14 — Round 2: symmetry-reduced / orbit-structured search in Z7^5

Agent `lq-p2-w14`, pod `pod2_d5_push`, task `task-30`, tree `tree-cf3b9aaf4be9b9c1`.
Round-2 reallocation from torus lane (torus/lattice/Bragg closed per SYNC_01 R2-3).
All writes confined to this directory. Round-1 outputs untouched.

## Outcome (honest)

**NO zero-conflict M >= 368 witness was found.** Nothing to submit as a new
discrete witness; no claim of a record. Best verified object remains the seed
itself (d=5, M=367, 0 conflicts, verified by `tools/pod2_exact.py`).
Target M=368 remains open in this lane.

## (a) Structure of the d=5 M=367 seed

Script: `analyze_seed.py`; captured output: `captured_analyze_seed.log`,
machine-readable `seed_analysis.json`.

* Exact verification: `verify_discrete` -> ok=true for three independent
  methods (kdtree 0 conflicting pairs; direct pair test; exact bitset with 0
  extra hits). `check_bound(367,5)`: meets_threshold=false (threshold 368).
* 1D slice profiles (counts over coordinate values 0..6):
  - coord0: [54, 52, 54, 53, 52, 52, 50]
  - coord1: [54, 52, 55, 49, 55, 50, 52]
  - coord2: [53, 52, 48, 56, 51, 56, 51]
  - coord3: [53, 52, 50, 55, 51, 55, 51]
  - coord4: [52, 52, 55, 52, 49, 54, 53]
  The seed is NOT near-uniform: slices range 48..56. 2D slice counts range
  4..11 (mean 7.49 over 49 cells in each of the 10 coordinate pairs).
* Difference-vector counts `c(d)=#{x in S: x+d in S}` (sum = 367^2 = 134689):
  8805 nonzero difference vectors occur; conflict mass
  `sum_{b != 0, b in {0,1,6}^5} c(b) = 0` exactly. 50 signed-permutation
  orbits of difference vectors are occupied.
* **Full set automorphism group inside Aut(C7^5)=D14^5 : S5 is trivial
  (order 1).**
  - Translation stabilizer: empty (`c(t)=367` only for t=0); also follows
    from 367 being prime not dividing |Aut| = 2^8 * 3 * 5 * 7^5.
  - Differences affinely span F7^5 (rank 5).
  - Signed-permutation matrices A with `c(A d)=c(d)` for all d: only `A = +I`
    and `A = -I`; of these only `A=+I, t=0` actually maps S to S, so the
    affine stabilizer in D14^5 : S5 is the identity only.
  - Consequence: no nontrivial symmetry can be assumed for this seed, and
    no point of S is distinguished by an automorphism. The 367 translated
    canonical profiles (multiset of B5 orbit types of S-p around each point p)
    are all distinct: 367 distinct profiles of multiplicity 1.
* B5 = {+-1}^5 : S5 orbit types occupied around the fixed origin:
  **48 of the 56 possible types** (sorted absolute-value multisets in
  {0,1,2,3} of length 5). Distribution in `seed_analysis.json`
  (`B5_point_orbit_types_occupied`).

## (b)/(c) Symmetry-reduced search

Script: `translate_search.py`; output `translate_type_scan.json`,
`captured_translate_scan.log`.

Family searched: independent sets invariant under a nonzero translation
`t in Z7^5` (order 7). Then S is the full preimage (size 7|I|) of an
independent set I in the quotient Cayley graph Q_t on Z7^5/<t> ~= Z7^4 with
connection set `D_t = canon(B)`, B={-1,0,1}^5. A valid order-7 orbit requires
no nonzero lambda*t in B ("good" direction); otherwise cosets self-conflict.
Target: |I| >= 53 cosets -> |S| >= 371 > 368 (any 7k >= 368 works; k=53).

Enumeration up to the full graph symmetry D14^5 : S5:

* All 2801 order-7 subgroups of Z7^5 enumerated; collapsed to **19 canonical
  direction types** (signed coordinate permutations + scalar multiples).
* **14 good types** (|D_t| = 189..243; remaining 5 types have a nonzero
  multiple in B and cannot occur).
* For each of the 14 good types a representative quotient Cayley graph on
  2401 vertices was built exactly and attacked with randomized greedy MIS
  (120 restarts warm-up). Best independent sets found: **37–38 cosets**
  (= 259–266 points in Z7^5), far below the 53 cosets needed. Full per-type
  table in `translate_type_scan.json`.
* Spectral context (float FFT eigenvalues of the quotient Cayley graph):
  adjacency max eigenvalue = |D_t| and min eigenvalue in [-64.96, -39.65],
  giving Hoffman bounds 357–506 vertices — far too loose to decide 53.
* No translation-invariant candidate reached 368; therefore no witness JSON
  was produced. The greedy result is a heuristic negative (not a proof that
  no translation-invariant size-53+ independent set exists); stronger exact
  MIS/ILP or local search was not completed before the Round-2 hard stop.

Prescribed slice patterns (assignment (c)): the seed analysis shows the
record-hitting slice profile would need e.g. four slices of 53 and three of
52 (368 total) or translation-invariant 53 per orbit; no such code was
constructed. Other subgroup families (reflections/sign-flips/permutations)
were not completed before the hard stop.

## Files

| file | role |
|---|---|
| `analyze_seed.py` | exact structural analysis of the M=367 seed (slices, differences, stabilizer, orbit types) |
| `seed_analysis.json`, `captured_analyze_seed.log` | its captured output |
| `translate_search.py` | translation-invariant quotient-graph construction + canonical type scan + greedy MIS |
| `translate_type_scan.json` | per-canonical-type: subgroup count, |D_t|, greedy best |I| |
| `captured_translate_scan.log` | captured scan log |
| `submission.json` | final valid submission record |
| `README.md` | this file |

No `__pycache__`, `.pyc`, compiled binaries or large temp files exist in this
directory; all files are source/JSON/text.

## Reproduce

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3

# seed analysis (exact; ~30 s)
$PY -B -W error analyze_seed.py > captured_analyze_seed.log

# translation-invariant quotient scan (exact graph build + greedy; ~20 s)
$PY -B -W error translate_search.py > captured_translate_scan.log

# seed verification with shared tool
$PY -B -W error ../../tools/pod2_exact.py <seed-derived witness if any>
```

## Status / blockers

* **Status:** numerical/heuristic negative search + computer-assisted (exact
  arithmetic) structural analysis of the seed. No new witness, no record.
* **Blockers:** hard stop before stronger MIS/local search; translation-family
  greedy only reaches 37–38 cosets; reflection/permutation subgroup families
  and slice-pattern constructions not completed.
* No upper-bound proposal; no closed bucket revived; no git operations.
