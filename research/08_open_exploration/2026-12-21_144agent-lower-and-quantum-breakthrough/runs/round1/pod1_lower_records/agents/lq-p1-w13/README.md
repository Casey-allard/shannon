# lq-p1-w13 — d=7 simulated annealing / parallel tempering (Pod 1, lower-bound records)

**Scope:** direct discrete lower-bound record attack for `d=7`, `Z_7^7`, i.e.
independent sets of `C_7^{\boxtimes 7}` (pairwise non-confusable integer points).
**Certified baseline to beat:** `Theta(C7) >= 3.2588407547461085`; minimal integer
`M` at `d=7` that actually beats it is **3904**. `M=3687..3903` would be
intermediate records only (NOT beating the certified baseline).

## Bottom line (honest status)

| item | result |
|---|---|
| best verified M (d=7) | **3686** (read-only seed `seeds/d7_M3686.txt`; exact 0-conflict PASS) |
| new verified witness found | **none** |
| improvement over seed | **no** (`M > 3686` zero-conflict set not found) |
| best energy reached by PT at M=3687 | **1** conflicting pair (NOT an independent set, NOT a witness) |
| seed maximal? | yes — every unoccupied vertex conflicts with ≥1 seed point |
| exhaustive 1→2 free-release augmenting move | **none** |

Status label: **numerical** (search attempt; exact verification of the read-only
seed and exact local-rigidity counts completed; no new record claimed).
The short PT runs are **not** a proof that M≥3687 is impossible. A longer/deeper
search is required to settle that.

## Exact results on the read-only seed `seeds/d7_M3686.txt`

SHA-256 `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a`.

- `M = 3686`, 3686 distinct points in `[0,6]^7`.
- Zero conflicts verified two independent ways:
  - **Method A** (Python big-integer bitmask over the 823543-bit vertex set;
    for all 2186 nonzero offsets in `{-1,0,1}^7` the coordinatewise mod-7
    translation of the mask is disjoint from it): **PASS**.
  - **Method B** (direct pairwise cyclic-coordinate Chebyshev test in numpy
    int64): **PASS**.
  - Energy computed from the forbidden-hit array: `conflicting_pairs = 0`.
- The seed is **maximal**: 819,857 unoccupied vertices, and the minimum `hit`
  over unoccupied vertices is 1 (no free vertex can be added directly).
  Unoccupied hit histogram (low values): hit=1: 1261, hit=2: 10278,
  hit=3: 19721, hit=4: 44575, hit=5: 52822, hit=6: 87113.
- **Exhaustive 1→2 free-release check** (`free_moves.py`): 1261 unoccupied
  vertices have `hit=1` (unique conflicting seed point). They fall into 1257
  release groups; 1253 groups are singletons and 4 groups have size 2. In all
  4 size-2 groups the two released vertices conflict with each other.
  Therefore there is **no** `x -> {y1,y2}` move with |released|=2 that is
  pairwise non-conflicting, i.e. **no independent set of size 3687 obtained by
  removing one seed point and adding two** from this seed.
- Sliding a point to a hit=1 vertex whose unique witness is that point is an
  energy-0 relocation (no size change); it does not augment cardinality.

## Seed structure diagnostics (`structure.py`)

The seed has a strong two-coordinate fiber structure over the last two
coordinates (5,6):
- 2D (coord5,coord6) fiber sizes over the projection on coords 0..4:
  `{2:338, 8:330, 10:32, 3:5, 7:5}` over 710 base keys in `Z_7^5`.
- occupied (5,6) cells: 21; coord5 slice counts `[375,726,375,387,714,375,734]`;
  coord6 slice counts `[383,714,387,375,726,375,726]`.
- pair marginals for pairs among 0..4 are spread (each pair covers all 49 cells),
  whereas (5,6) has only 21 occupied cells (high cells carry 347–367 points).
This is consistent with a product/lift-style construction near `367*10 = 3670`
plus local repairs; it was only used to choose the low-hit proposal pool.

## PT / SA engine (`pt_engine.c`)

C engine (source kept; temporary binary was under `/tmp/lq-p1-w13/` and deleted).
State: `M` occupied points in `Z_7^7`; `hit[v]` = number of occupied points whose
closed Chebyshev-1 ball contains `v`; `E` = number of conflicting unordered pairs
`= 1/2 * sum_{x in S} (hit[x]-1)`. Single-point relocate delta:
`delta E = (hit[y] - conflict(x,y)) - (hit[x]-1)`.
Proposal kernels:
- **target** (p=0.70): sample `y` from a fixed pool of low-seed-hit vertices
  (`hit_seed <= poolH`), choose a random occupied witness `x in B(y)` and
  replace `x` by `y` (delta = hit[y]-hit[x]); if `hit[y]==0`, replace a random
  occupied point (delta = -(hit[x]-1)).
- **slide** (p=0.15): random occupied `x`, random offset in `{-1,0,1}^7`,
  `y=x+off` (delta = hit[y]-hit[x]).
- **random** (p=0.15): random occupied `x`, uniform random unoccupied `y`.
Parallel tempering: `R` replicas on a geometric temperature ladder; adjacent
replica temperature labels swapped with the Metropolis PT rule
`min(1, exp((beta_i-beta_j)(E_i-E_j)))`. Initial states: seed + one extra pool
vertex (cold half uses hit=1 pool, hot half the full pool); M=3687.

### Captured short runs (both at M=3687)

| tag | R | T range | sweeps | poolH / pool | proposals | accepted | best E | E=0? |
|---|---:|---|---:|---|---:|---:|---:|---|
| round1final_a | 24 | 0.12–6.0 | 30000 | 4 / 75835 | 712616 | 162630 | **1** | no |
| round1final_b | 16 | 0.20–4.0 | 20000 | 3 / 31260 | 312238 | 75873 | **1** | no |

Logs: `output_pt_final_a_stdout.txt`, `output_pt_final_a_stderr.txt`,
`output_pt_final_b_stdout.txt`, `output_pt_final_b_stderr.txt`.
Saved states: `round1final_{a,b}_best_E1_step0.txt` (seed + one added pool
vertex: M=3687, exactly **1 conflicting pair**, NOT independent sets);
`round1final_{a,b}_final_best_E*.txt` (endpoint dump of the tracked best
replica; energy drifted to 6 and 34). None are witnesses; no
`witness_d7_M*.json` was written because no zero-conflict candidate exists.

## Files in this directory

Scripts (runnable, pinned interpreter):
- `common.py` — coordinate/index tables, neighbour maps, hit/energy utilities,
  exact two-method verifiers (big-int bitmask; direct cyclic coordinate test).
- `analyze_seed.py` — seed cardinality, conflict count, maximality, hit
  histogram, slice counts.
- `structure.py` — fiber/slice decomposition diagnostics.
- `free_moves.py` — exhaustive 1→2 free-release augmenting-move check.
- `final_summary.py` — exact two-method seed verification + threshold arithmetic
  + SHA-256 + conflict count of saved PT states; writes `output_verification.json`.
- `pt_engine.c` — C SA/PT engine (compile with
  `cc -O3 -march=native -o /tmp/lq-p1-w13/pt_engine pt_engine.c -lm`).

Captured outputs:
- `output_analyze_seed.txt`, `output_structure.txt`, `output_free_moves.txt`,
- `output_verification.json`, `output_verification_stdout.txt`,
- `output_pt_final_a_stdout.txt`, `output_pt_final_a_stderr.txt`,
  `output_pt_final_b_stdout.txt`, `output_pt_final_b_stderr.txt`,
- `output.json` (machine-readable summary),
- `round1final_{a,b}_*.txt` (non-witness best-energy states, see above).

## Reproduction

Prefix (hard rules):
```
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
TMPDIR=/tmp/lq-p1-w13 PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script.py>
```
- `analyze_seed.py` (~1.5 s), `structure.py` (~1 s), `free_moves.py` (~3 s),
  `final_summary.py` (~46 s; Method A big-int dominates).
- PT: compile `pt_engine.c` to `/tmp/lq-p1-w13/pt_engine`, then e.g.
  `pt_engine --seed <...>/seeds/d7_M3686.txt --M 3687 --R 24 --Tmin 0.12 --Tmax 6.0 --sweeps 30000 --poolH 4 --tag round1final_a --outdir <abs agent dir> --rng 20261221 --loops 5000`
  (~17 s; prints `FOUND_E0` and writes a state file if E=0 is ever reached).

## Falsifier

The claim "no verified zero-conflict d=7 set of size > 3686 found" is falsified
by any explicit list of 3687+ integer points in `[0,6]^7` passing both
`common.verify_method_a_bitmask` and `common.verify_method_b_fast` (or the
campaign verifier `checks/verify_lower_and_quantum.py`). The local-rigidity
claim is falsified by exhibiting an independent set of size 3687 obtained by
deleting one seed point and adding two. The claim "the seed is 0-conflict" is
falsified by any failing pair from `verify_method_b_fast`.

## Closed-bucket check

This work is a direct constructive lower-bound witness search in `Z_7^7`; it
does not propose any upper-bound engine or spectral point and does not revive
any closed bucket 1–37. Closest diagnostics are Bucket 19 (2^d-cube parity) and
Bucket 34 (hard-core/high-fugacity): neither is used as an upper-bound claim
here; the seed structure was only used to design proposal moves.

## Blockers / remaining work

No new record and no baseline-beating witness. Short PT never reached E=0 at
M=3687 (best E=1) and the seed is maximal with no 1→2 free-release move.
Remaining: exhaustive/randomised k-for-(k+1) neighbourhood search for k≥2
(e.g. 2→3 using hit=2 witness pairs), much longer multi-process PT/SA, or
variable-cardinality annealing; and the fundamental observation that d=7 needs
M≥3904 (not merely 3687) to beat the certified baseline.
