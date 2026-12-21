# lq-p1-w04 — d=5 exact 0-1 integer programming (SciPy/HiGHS)

Worker `lq-p1-w04`, Pod 1 (`pod1_lower_records`), 2026-12-21 lower-bound campaign.

## Bottom line (honest status)

- **No new lower-bound record was obtained. No d5 solution of size >= 368 was
  found or returned; no `witness_*.json` was created.**
- Best exact-verified `M` on disk in this work:

  | d | best verified M | source | beats certified baseline? |
  |---:|---:|---|---|
  | 2 | 10 | full 0-1 MILP, HiGHS Optimal, recovered points re-verified | no (`11` needed) |
  | 3 | 33 | full 0-1 MILP, HiGHS Optimal, recovered points re-verified | no (`35` needed) |
  | 4 | 108 | campaign seed `d4_M108.txt`, independently exact-verified here; MILP incumbent was only 91 (time limit) | no (`113` needed) |
  | 5 | 367 | campaign seed `d5_M367.txt`, independently exact-verified here; d5 MILP produced no incumbent | no (`368` needed) |

  Certified baseline: `Theta(C7) >= 3.2588407547461085`. Exact comparisons in
  `outputs/summary.json` (`beats_baseline: false` for all rows above).
- **d2 and d3** full 0-1 MILPs returned HiGHS `Optimal` with gap 0. The d2
  result is from scratch (only clique inequalities + 1-D line cuts `<=3` + WLOG
  origin fix). The d3 `Optimal 33` run includes the classical bound
  `alpha(C7^3) <= 33` as a valid global row; the auxiliary d3 run without that
  row was time-limited (incumbent 32, valid upper bound 36, gap 12.5%).
- **d4** full MILP (all fiber cuts) hit the 240 s time limit: HiGHS incumbent
  `M=91`, dual bound `121`, gap `32.97%`, 15 nodes. The 108-point campaign seed
  satisfies every model constraint (0 violated rows, max clique occupancy 1.0)
  after translation into the origin-fixed frame; it was checked in-model but
  could not be supplied as a warm start because `scipy.optimize.milp` has no
  MIP-start option. The MILP did **not** prove any optimal value for d=4.
- **d5** full MILP (16807 variables, 32768 rows, 1,058,841 nonzeros): requested
  `time_limit=60 s`, actual wall `153.82 s`; HiGHS log reports
  `Presolve: Time limit reached` at 153.24 s with **0 nodes, 0 LP iterations,
  no incumbent, no dual bound, no solution file**. The 367-point seed was
  checked in-model after translation: 0 violated constraints, max clique
  occupancy 1.0. No d5 witness `>=368` exists on disk.

## Formulation (full dense 0-1 IP, `scripts/milp_c7d.py`)

Variables `x_v in {0,1}` for all `v in Z_7^d` (`7^d` variables).
Constraints:

1. **Maximum-clique inequalities**: for every `t in Z_7^d`,
   `sum_{s in {0,1}^d} x_{(t+s) mod 7} <= 1` (`7^d` rows, `32*7^d` nonzeros at
   d=5). Every maximum clique of `C7^⊠d` is of the form `t + {0,1}^d`.
2. **WLOG origin symmetry break**: `x_0 = 1`. Any nonempty independent set can
   be translated to contain the origin, so max cardinality is unchanged. The
   other `3^d - 1` points of the closed conflict neighbourhood of 0 are fixed
   to 0 (already implied by the cliques through 0; fixed in bounds to help
   HiGHS presolve).
3. **Valid fiber-alpha cuts**, indexed by `j` = number of VARYING coordinates:
   for every coordinate fiber of dimension `j` (choose `j` coordinates to vary,
   fix the other `d-j` coordinates to any values), `sum_{v in fiber} x_v <=
   alpha_j`, where
   - `alpha_1 = 3` (a C7 line has independence number 3; trivial),
   - `alpha_2 = 10` (classical exact; also proved from scratch by the
     `d2_cuts1` run here: cliques + 1-D line cuts only -> HiGHS Optimal 10),
   - `alpha_3 = 33` (classical exact; `d3_allcuts_v2` attains 33 with the global
     row `<=33` supplied; `d3_cuts12` without it was time-limited at UB 36 /
     LB 32),
   - `alpha_4 = 121 = floor(vartheta(C7)^4)` (valid Lovasz-theta floor, not
     claimed exact),
   - `alpha_5 = 401 = floor(vartheta(C7)^5)` (valid Lovasz-theta floor, used
     only as the single global row for d=5).

Objective: maximize `sum_v x_v` (SciPy minimizes `-sum x`, so `fun = -M`).

### Pre-fix error and correction (kept for provenance)

The first version indexed the fiber cut by the number `k` of FIXED coordinates
and enforced `alpha_k` instead of `alpha_{d-k}`. That made cuts too tight for
`d=3` (spurious Optimal 21) and made the d=4 seed violate 28 rows; the error was
caught by the in-model seed feasibility check. After the fix (cuts indexed by
the number `j` of VARYING coordinates), `d3_allcuts_v2` returns Optimal 33 and
the d4/d5 seeds have 0 violated rows. The pre-fix outputs/logs are isolated in
`outputs/superseded/` and `logs/superseded/` with `outputs/superseded/NOTE.md`
and must not be cited as results.

## Exact verification

- `scripts/c7common.py` implements two independent exact zero-conflict tests:
  (i) big-integer bitmask: set `B` with bit `encode(p)` per point, closed
  conflict-neighbourhood mask `N(p)=AND_i triple[i][p_i]` for
  `p+{-1,0,1}^d mod 7`, pass iff `B & N(p) == {p}` for all `p`; and (ii) direct
  pairwise cyclic-coordinate / Chebyshev test (every pair separated by cyclic
  distance `>=2` in some coordinate). It also validates integer types, ranges
  `[0,6]`, distinctness, `len(points)==claimed_M`.
- `scripts/verify_witness.py` is the runnable witness-format CLI (prints and
  saves a JSON report with witness-file SHA-256 and canonical points SHA-256).
- `scripts/check_seeds.py` re-verified `seeds/d4_M108.txt` (M=108) and
  `seeds/d5_M367.txt` (M=367): both pass both methods with 0 conflicts
  (`outputs/seed_checks_d4_d5.json`); file SHA-256 prefixes match `seeds/README.md`.
- `scripts/collect_summary.py` re-runs the two-method verifier on every recovered
  solution file from disk and writes `outputs/summary.json`; all recovered sets
  listed below pass, and stored canonical point hashes match recomputation.

## Results table (primary + auxiliary runs)

HiGHS 1.12.0 via `scipy.optimize.milp` (SciPy 1.18.1, NumPy 2.5.4, Python
3.15.0, macOS arm64). `UB on M = -mip_dual_bound` for the maximization
objective.

| d | tag | cuts (j) | vars / rows / nnz | HiGHS status | incumbent M | UB on M | gap | nodes | wall s (requested limit) | recovered M verified |
|---:|---|---|---|---|---:|---:|---:|---:|---:|---:|
| 2 | `d2_cuts1` (aux) | [1] | 49 / 63 / 294 | Optimal (0) | 10 | 10 | 0 | 1 | 0.352 (30) | 10 pass |
| 2 | `d2_allcuts` | [1,2] | 49 / 64 / 343 | Optimal (0) | 10 | 10 | 0 | 1 | 0.093 (30) | 10 pass |
| 3 | `d3_cuts12` (aux) | [1,2] | 343 / 511 / 4802 | Time limit (1) | 32 | 36 | 12.5% | 637 | 120.042 (120) | 32 pass |
| 3 | `d3_allcuts_v2` | [1,2,3] | 343 / 512 / 5145 | Optimal (0) | 33 | 33 | 0 | 220 | 23.512 (180) | 33 pass |
| 4 | `d4_allcuts_v2` | [1,2,3,4] | 2401 / 4096 / 74431 | Time limit (1) | 91 | 121 | 32.97% | 15 | 240.173 (240) | 91 pass |
| 5 | `d5_allcuts_t60` | [1,2,3,4,5] | 16807 / 32768 / 1058841 | Time limit during presolve (1) | none | none | none | 0 | 153.823 (60) | none |

Notes from the raw logs:
- d4 log: root/dual bound `-121`; heuristic incumbent `-91` at 97.9 s;
  `Status Time limit reached; Primal bound -91; Dual bound -121; Gap 32.97%;
  Nodes 15; LP iterations 67098`; d4 seed report: `constraint_rows_violated: 0`,
  `max_clique_row_occupancy: 1.0`, translated by `[0,0,0,5]`.
- d5 log: `MIP has 32768 rows; 16807 cols; 1058841 nonzeros; 16807 integer
  variables`; after presolve reductions `32736 rows, 16564 cols...`;
  `Presolve: Time limit reached`; `Status Time limit reached; Primal bound inf;
  Dual bound -inf; Gap inf; Nodes 0; LP iterations 0`. scipy returned
  `fun=None, mip_dual_bound=None, mip_gap=None, mip_node_count=None`.
  d5 seed report: `constraint_rows_violated: 0`, `max_clique_row_occupancy: 1.0`,
  translated by `[0,0,1,0,4]`.
- `d4_allcuts_v2` recovered 91 points are a verified independent set but are
  NOT a record (91 < 108 seed); `d3_cuts12` recovered 32 points are verified
  but are NOT a record (32 < 33; its main role is the valid upper bound 36).

## Files

Scripts (all runnable, pinned Python only):
- `scripts/c7common.py` — encoding, seed parser, two-method exact verifier,
  point recovery from MILP x.
- `scripts/milp_c7d.py` — full dense 0-1 MILP builder + `scipy.optimize.milp`
  solver; saves `*_result.json` + `*_solution.json` (explicit integer points,
  recovery diagnostics, exact verification).
- `scripts/check_seeds.py` — read-only seed exact verification.
- `scripts/verify_witness.py` — standalone discrete witness JSON CLI verifier.
- `scripts/collect_summary.py` — re-verifies recovered sets from disk and
  writes `outputs/summary.json`.
- `scripts/selftest_verifier.py` — verifier self-test (good fixture passes exit 0;
  deliberately corrupted fixture with one inserted near-conflict fails both
  methods exit 1); result in `outputs/verifier_selftest.json` (`selftest_overall_pass: true`).

Captured exact outputs:
- `outputs/summary.json` — aggregate with exact baseline comparisons, all solver
  fields, re-verification, seed checks, caveats.
- `outputs/d2_cuts1_result.json`, `d2_cuts1_solution.json`
- `outputs/d2_allcuts_result.json`, `d2_allcuts_solution.json`
- `outputs/d3_cuts12_result.json`, `d3_cuts12_solution.json`
- `outputs/d3_allcuts_v2_result.json`, `d3_allcuts_v2_solution.json`
- `outputs/d4_allcuts_v2_result.json`, `d4_allcuts_v2_solution.json`
- `outputs/d5_allcuts_t60_result.json` (no solution file: no incumbent)
- `outputs/seed_checks_d4_d5.json`
- `outputs/verifier_selftest.json` — passing/bad fixture results of
  `verify_witness.py` CLI.
- `outputs/superseded/` — pre-fix runs, NOT valid results (see NOTE.md there).
- `logs/` — raw HiGHS/scipy stdout logs for each run above plus
  `collect_summary.log`, `check_seeds.log` and `verifier_selftest.log`;
  `logs/superseded/` for pre-fix.
- `outputs/SHA256SUMS.txt` — SHA-256 of every primary script/output/log/README/
  submission (generated at the end; excludes itself).
- `submission.json` — evidence-contract manifest.

No `witness_*.json` is present because no candidate record (`d5 M>=368`) was
found; `verify_witness.py` is ready to check any candidate that another run
produces.

## Reproduce (pinned interpreter/environment)

Let `A` be this directory (`.../runs/round1/pod1_lower_records/agents/lq-p1-w04`),
`R` the campaign root (`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough`),
and prefix every Python call with
`CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR="$A/tmp" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

```bash
# seed verification (read-only)
$PY "$A/scripts/check_seeds.py" --seeds-dir "$R/seeds" \
    --out "$A/outputs/seed_checks_d4_d5.json" --max-d 5

# d2 independent (cliques + 1-D line cuts only), d2 all cuts
$PY "$A/scripts/milp_c7d.py" --d 2 --cuts 1   --fix-origin 1 --time-limit 30  --mip-rel-gap 0 --tag d2_cuts1
$PY "$A/scripts/milp_c7d.py" --d 2 --cuts 1,2 --fix-origin 1 --time-limit 30  --mip-rel-gap 0 --tag d2_allcuts

# d3 with/without global alpha_3 row
$PY "$A/scripts/milp_c7d.py" --d 3 --cuts 1,2   --fix-origin 1 --time-limit 120 --mip-rel-gap 0 --tag d3_cuts12
$PY "$A/scripts/milp_c7d.py" --d 3 --cuts 1,2,3 --fix-origin 1 --time-limit 180 --mip-rel-gap 0 --tag d3_allcuts_v2

# d4 validation (seed checked in-model, no warm start)
$PY "$A/scripts/milp_c7d.py" --d 4 --cuts 1,2,3,4 --fix-origin 1 --time-limit 240 \
    --mip-rel-gap 0 --tag d4_allcuts_v2 --seed-file "$R/seeds/d4_M108.txt"

# d5 bounded attempt (60 s requested)
$PY "$A/scripts/milp_c7d.py" --d 5 --cuts 1,2,3,4,5 --fix-origin 1 --time-limit 60 \
    --mip-rel-gap 0 --tag d5_allcuts_t60 --seed-file "$R/seeds/d5_M367.txt"

# aggregate + independent two-method re-verification of recovered points
$PY "$A/scripts/collect_summary.py" --outputs-dir "$A/outputs" > "$A/logs/collect_summary.log"

# verify any future discrete witness (exit code 0 iff pass)
$PY "$A/scripts/verify_witness.py" path/to/witness.json --out report.json
```

## Claim status, falsifier, blockers

- **Claim status: `numerical`** (time-limited MILP evidence for d4/d5; exact
  solver Optimal for d2/d3 under the stated cuts; no new lower-bound record).
- **Falsifier**: the saved result JSONs and raw logs are the primary evidence.
  A claimed record would be falsified by `verify_witness.py` failing either
  exact zero-conflict method (or by the points not matching `claimed_M`); the
  d2/d3 `Optimal` statuses would be falsified by a valid independent set
  exceeding 10 / 33 or an invalid cut in the model. The d4/d5 time-limit
  statuses make no optimality claim.
- **Blockers**: `scipy.optimize.milp` exposes no MIP start, so the verified
  seeds could not be used as incumbents; the dense clique LP relaxation is weak
  (d4 dual bound 121 vs seed 108; d5 presolve did not finish within the
  requested 60 s, taking 153.8 s wall). No claim is made that M=368 is
  infeasible in d5; the exact IP simply was not solved in this bounded attempt.
- **Closed-bucket check**: this is a constructive finite-d 0-1 lower-bound
  search; no upper-bound/spectral proposal and no all-d asymptotic claim.
