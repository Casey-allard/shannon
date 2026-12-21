# lq-p1-w03 — Round-2 d=5 `367 -> 368` push (Pod 1 `pod1_d6_push`, R2-2 / task-29)

**Assignment:** dedicated d=5 secondary route: find a verified 0-conflict
368-point set in `Z_7^5` (M=368 beats certified baseline `3.2588407547461085`,
root `3.259639438693`; shortest certified gain). Start from
`seeds/d5_M367.txt` and/or R1 plateau neighbors; use bit-parallel parallel
tempering / fixed-M=368 swap engine, zero-energy plateau walk, and exhaustive
k -> k+1 exact release moves for small k.

## Final result (honest)

- **Best verified M (d=5) = 367** — the read-only campaign seed, copied as
  `witness_d5_M367_seed_baseline.json`. It is a **baseline reference, NOT an
  improvement** (`367^(1/5) = 3.257865966783516 < 3.2588407547461085`;
  `baseline^5 = 367.5493800750...`; minimum M to beat baseline is 368).
- **No new d=5 witness of size >= 368 was found in Round 2.** There is **no**
  `witness_d5_M368*.json` because no 368-point 0-conflict set was obtained.
- Status: **`numerical`** (negative search evidence; heuristic and
  non-exhaustive — not a proof that `alpha(C_7^{boxtimes 5}) = 367`).
- No certified baseline beat / no corridor movement claimed.

### Exact baseline verification (both independent methods)

`witness_d5_M367_seed_baseline.json`
- SHA-256: `56a691427905dd52fe56e4e41c7edc269d114e179a68ad03f0ce7083f706b29f`
  (same canonical witness bytes as the Round-1 baseline copy).
- Own two-method verifier `verify_witness.py` -> `verify_seed_output.txt`:
  - Method A (big-integer closed-neighbourhood bitmask membership): **PASS**,
    M=367 distinct, union popcount 16807.
  - Method B (direct pairwise cyclic Chebyshev distance): **PASS**, all 67,161
    pairs separated by cyclic distance >= 2 in some coordinate.
  - Exact Fraction check `Fraction(367) > Fraction("3.2588407547461085")**5`:
    **False** (correctly labelled baseline only).
- Shared Pod-6 verifier
  `checks/verify_lower_and_quantum.py --witness witness_d5_M367_seed_baseline.json`
  -> `shared_verifier_baseline_output.txt`: **passed=1, failed=0**,
  sha256 matches, both methods `bigint_grid_shifted_union` and
  `direct_bucketed_cyclic_chebyshev`.

## What was executed in Round 2 (captured exact outputs)

### 1. Exhaustive k -> k+1 exact release moves on the M=367 seed, k=1,2,3

`exact_release_k23.py` -> `exact_release_k23_output.txt` and
`exact_release_k23_output.json` (exit 1 = no augmentation found):

- For every unselected vertex v let `T(v)` be its set of selected conflicting
  neighbours (`|T(v)| = c[v]`). Removing `R ⊆ S` makes available exactly
  `P(R) = {v : T(v) ⊆ R}`; an augmentation needs an independent `(k+1)`-subset
  of `P(R)`.
- Structuring by `T(v)`: c=1: 7 vertices (7 distinct owners, each with one
  child); c=2: 231 vertices (227 distinct conflict pairs); c=3: 1504 vertices
  (1472 distinct conflict triples).
- **k=1**: no augmentation (consistent with R1 `analyze_seed`, exhaustive
  2-move extension check: 0).
- **k=2**: 2738 pairs with nonempty pool; pools with `|P(R)| >= 3`: **0**;
  augmentation **none**.
- **k=3**: candidate triples enumerated = **91,038** (complete set: triples
  containing a c=2 pair, a c=3 triple, or combinations of c=1 owners; see
  script comments); pools with `|P(R)| >= 4`: **30**; augmentation **none**.
- Runtime ~3.4 s (incl. verification).
- Therefore the seed has **no** 1-, 2-, or 3-point release/reroute to 368
  (exhaustive over those move classes).

### 2. Bit-parallel fixed-M parallel tempering (PT) / simulated annealing

Engine `pt_bits.py` + driver `pt_run.py`: R replicas as uint64 bitsets over
`Z_7^5` (`W=263` words) with precomputed closed-neighbourhood masks for all
16,807 vertices; vectorized popcount energy evaluation; swap move `a -> b`
(`conf_a`, `conf_b`, `delta = conf_b - conf_a`, Metropolis `exp(-delta/T)`),
proposal mix of global random unselected `b` and local relocation
`b ∈ a + {-1,0,1}^5 \ {a}`; geometric temperature ladder; replica-exchange
sweeps between adjacent levels every 10 steps.

Three M=368 jobs (`final_summary.json` -> `pt_jobs_round2`; each has
`pt_<tag>_log.txt` with per-checkpoint E histograms and `pt_<tag>_best.json`
with the best checkpoint state):

| tag | R (C×L) | Tmin..Tmax | steps | elapsed | bestE | E=0? |
|---|---|---:|---:|---:|---:|---|
| pt368_a | 128 (8×16) | 0.15..3.0 | 15,000 | 36.5 s | **1** | no |
| pt368_b | 128 (8×16) | 0.10..2.2 | 16,000 | 38.8 s | **1** | no |
| pt368_c | 160 (10×16) | 0.20..4.0 | 12,000 | 36.4 s | **1** | no |

- All three reached minimum energy **E = 1** only; never E = 0 (never a 368
  witness). E = 1 means one conflicting pair; e.g. at the last checkpoint of
  pt368_a, 15 replicas sat at E=1 and 33 at E=2 with 16 temperature levels
  (cold levels mean E ~35, hot levels ~745); swap acceptance ~0.49.
- Two **M=367** PT jobs (fixed size 367, same engine; every replica reaching
  E=0 is an independent 367-set and gets exact T1/T2 extension tests in
  `pt_run.py: check_extension_for_367`):
  - `pt367_a` R=128, 4,000 steps, 32.5 s: 48–51 replicas at E=0 at last
    checkpoint; **no T1 (addable point) / T2 (remove-1-add-2) augmentation**.
  - `pt367_b` R=128, 3,000 steps, 28.2 s: 64 replicas at E=0; **no T1/T2
    augmentation**.
  - T1 check uses exact big-int union of the 367 closed-neighbourhood masks
    (uncovered vertex => 368). T2 recomputes all c[x] via bitset popcounts and
    looks for two non-adjacent c=1 vertices with the same unique selected
    neighbour (then remove that neighbour, add both => 368).
- Engine smoke captured: `pt_smoke_log.txt`, `pt_smoke_summary.json`,
  `pt_smoke_best.json` (M=367, R=32, 200 steps; consistency/timing).
- **All PT jobs were stopped at the lead's Round-2 wrap-up instruction** after
  only ~30–40 s each (3,000–16,000 vectorized steps => roughly 0.38–2.05
  million replica swap attempts per job). No long PT ramp completed.
  (`pt_run.py` was launched with 800k–1M step budgets; only the last
  checkpoint before the kill is on disk.)

### 3. Zero-energy plateau walk

`plateau_walk.py` is carried over in this directory from Round 1 unchanged
(zero-energy size-367 swap walk with T1/T2 extension tests). Round-1 results
(already recorded in the Round-1 deliverable, not a new Round-2 run): 200,000
steps, 0 stuck, best unselected `|c=1| = 15`, no 368; captured 1000-step run
`|c=1| = 14`, no 368. **No new plateau-walk process was launched in Round 2**
(the wrap-up order arrived while PT jobs were still in their first minute), so
the R2 plateau evidence is the T1/T2 checks performed inside the M=367 PT jobs
above plus the exhaustive k<=3 release check.

### 4. R1 seed analysis carried over (`analyze_seed.py`, R1 dir)

Seed c-histogram on unselected: `c=1:7, c=2:231, c=3:1504, c=4:3122, c=5:3681,
c=6:3887, c=7:2787, c=8:948, c=9:205, c=10:68`; selected c all 1; exhaustive
2-move extension 0; balanced 1D slices 48–56 per slice along each axis.

## Scripts and outputs in this directory

| file | role |
|---|---|
| `common.py` | shared `Z_7^5` structures (conflict graph, coords, seed loader) |
| `verify_witness.py` | own independent two-method exact verifier + exact Fraction threshold + SHA-256 |
| `exact_release_k23.py` | exhaustive k=1,2,3 `k->k+1` release moves from seed |
| `exact_release_k23_output.txt/.json` | captured exact output (all `augmentation_found: false`) |
| `pt_bits.py` | bit-parallel PT/SA engine (`PTBits`, `pt_swap`) |
| `pt_run.py` | PT driver with PT swaps, checkpointing, witness saving, T1/T2 extension checks for M=367 |
| `pt_pt368_a_log.txt`, `pt_pt368_a_best.json` | captured PT M=368 run (bestE 1) |
| `pt_pt368_b_log.txt`, `pt_pt368_b_best.json` | captured PT M=368 run (bestE 1) |
| `pt_pt368_c_log.txt`, `pt_pt368_c_best.json` | captured PT M=368 run (bestE 1) |
| `pt_pt367_a_log.txt`, `pt_pt367_a_best.json` | captured PT M=367 run (E=0 states, no T1/T2 extension) |
| `pt_pt367_b_log.txt`, `pt_pt367_b_best.json` | captured PT M=367 run (E=0 states, no T1/T2 extension) |
| `pt_smoke_log.txt`, `pt_smoke_summary.json`, `pt_smoke_best.json` | engine smoke capture |
| `witness_d5_M367_seed_baseline.json` | baseline witness (M=367, NOT an improvement), SHA-256 `56a69142...` |
| `verify_seed_output.txt` | own two-method exact verification (both PASS; beats baseline False) |
| `shared_verifier_baseline_output.txt` | Pod-6 shared verifier pass on baseline witness |
| `make_summary.py`, `final_summary.json` | summary assembler and machine-readable final summary with per-job numbers and artifact SHA-256s |
| `analyze_seed.py`, `test_bits.py`, `plateau_walk.py` | R1 tools carried over (available; `test_bits.py`/`plateau_walk.py` not re-run as separate R2 captures) |

Reproduce (pinned interpreter, from this directory):

```bash
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD/tmp"; mkdir -p "$TMPDIR"
$PY -B -W error verify_witness.py witness_d5_M367_seed_baseline.json > verify_seed_output.txt 2>&1
$PY -B -W error exact_release_k23.py > exact_release_k23_output.txt 2>&1   # exit 1 = no augmentation
$PY -B -W error pt_run.py pt368_test 15000 1101 368 8 16 0.15 3.0 10 1000 0.5
$PY -B -W error "../../../../../checks/verify_lower_and_quantum.py" \
     --witness witness_d5_M367_seed_baseline.json
```

## Falsifier

- **Any** `WITNESS_FORMAT.md`-compliant d=5 discrete witness with >=368
  distinct integer points in `[0,6]^5` having zero conflicts under both exact
  methods (own `verify_witness.py` and shared
  `checks/verify_lower_and_quantum.py --witness`) refutes the negative search
  report "no d=5 witness >367 found / best verified M=367". In particular a
  valid `witness_d5_M368*.json` would immediately beat the certified baseline:
  `Fraction(368) > Fraction("3.2588407547461085")**5` is True.
- Immediate falsifier that no 368 was found here: `ls witness_d5_M368*` — none
  exists in this Round-2 directory.
- Baseline witness claim is falsified if `verify_witness.py
  witness_d5_M367_seed_baseline.json` fails either method or its SHA-256
  differs from `56a691427905dd52fe56e4e41c7edc269d114e179a68ad03f0ce7083f706b29f`.

## Closed-bucket check

`closest_buckets: []`. This is a constructive lower-bound discrete witness
search in `Z_7^5` (exact independent sets / release moves / heuristic SA-PT).
It proposes no upper-bound, spectral, entropy, tensor, or continuous-torus
engine, so no Bucket 1–37 of `MASTER_OBSTRUCTION_MAP_2026-12-20.md` is revived
or dressed. Negative search results assert no impossibility and no upper
bound; they only report what the executed heuristics / exhaustive k<=3
releases did not find.

## Blockers / limitations

- **No 368-point 0-conflict set found.** No record improvement; best verified
  M = 367 baseline only.
- Extreme shared-machine contention during Round 2 (load average ~295 on 8
  cores); PT wall throughput was low (12k–16k vectorized steps in ~36–39 s per
  job, i.e. ~0.3–0.5 ms per vectorized step including all replicas).
- Round-2 wrap-up order stopped jobs after their first checkpoint; no long
  ramp, no new plateau-walk runs, no post-processing beyond the captured
  checkpoints.
- Searches are heuristic except the exhaustive k<=3 release check (which only
  rules out those specific move classes from the seed).
- Cleanup: `tmp/` removed, no `__pycache__`/`.pyc`/compiled binaries left.
