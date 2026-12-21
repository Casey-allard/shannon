# qd-p3-w11 — fast exact d=10 checker, randomized/algebraic d10 search, witness audit

- **Agent:** `qd-p3-w11` (worker in Pod 3 `pod3_lower_bound`, seat **d10**)
- **Write scope:** this directory only. No git, no installs, no agents spawned.
- **Environment:** `CUDA_VISIBLE_DEVICES=""`, pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- **Status:** complete, honest negative search result + independent audit. **No witness with
  M > 134753 was verified in this seat; no baseline-beating witness exists in Pod 3.**
  Our own searches never exceeded the verified seed M=134705.

## Summary of results

| Result | Value | Evidence |
|---|---|---|
| Seed `d10 M=134705` independently verified by two custom exact checkers + pinned verifier | independent, 0 conflicts | `fast_checker_seed_report.json`, `coset_bitset_seed_report.json`, `pinned_verifier_seed_report.json` |
| Seed is **maximal**: 0 single-point-addable points in all 7^10 | `total_single_point_addable = 0` | `maximality_audit.json`, `fast_checker_seed_report.json` |
| Seed is **1-opt and 2-opt** exhaustively | no 1-swap or 2-swap strictly increases M | `exchange_analysis.json` |
| Natural gadget-block MILP optimum | 134705 (no larger block family) | `algebraic_block_search.json` |
| Sparse drop-and-refill ILS from seed (3 chains × 500 iters) | best = 134705, zero improving moves | `ils_chain{1,2,4}_summary.json` |
| Whole-block / subset-of-blocks drop-and-refill (63 completed trials) | best net gain 0 (M=134705) | `block_drop_results.json` |
| Sibling `w02` canonical-PS `d10 M=134753` independently verified | accepted, 12/12 pinned checks; also maximal (0 addable) | `sibling_reports/pinned_w02_d10_M134753_report.json`, `sibling_reports/coset_bitset_w02_d10_M134753_report.json`, `maximality_audit.json` |
| Lead's provisional `M=135002` cavity-262 extension | **REJECTED** (invalid; retracted). Explicit conflicting pair `[44744, 134938]`; our checker finds 9 bad fibers | `negative_evidence_M135002_rejected.json` |

**Best d=10 in Pod 3 (verified): M=134753** (w02 canonical-PS Gao product, sha256
`661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`), still 340 below the
d=10 baseline threshold **135093** (root 3.25802073729324 < 3.2588407547461085).
Our own best materialized witness is the unchanged seed M=134705
(`best_own_witness_d10_M134705_seed_copy.json`, byte-identical to
`seeds/d10_M134705.json`, sha256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`).

## 1. Fast exact checkers for Z7^10 (`C7^boxtimes 10`)

### 1a. `fast_checker.py` — separable cyclic box sums (general d≤10)
Exact integer indicator array over Z7^d (int32; 7^10 = 282,475,249 cells), applying
the 3-term cyclic rolling sum along each axis. `f(q)=|N(q)∩P|`; P independent iff
`f(p)==1` for every `p∈P`. No floating point. Seed run: `independent=true`,
`M=134705`, `max f=100`, `f==0` count = **0**, `f==1` count = 139598,
`seconds=110.52` (peak RSS ~2.06 GB; see `fast_checker_seed_time.txt`).
Cross-checked against the pinned verifier on the seed (`pinned_verifier_seed_report.json`:
`ok=true`, `accepted=true`, `status=verified`, 12/12 checks, sha `c44357...1027b`).

### 1b. `coset_bitset_checker.py` — coset bitsets (5+5 split), ~6 s on seed
Each fiber `Y_x` over a first-layer coset x∈Z7^5 is a 16807-bit bitset; with
`R_x = ∪_{y∈Y_x} N5(y)`, P is independent iff for every x and x'∈N5(x):
`|Y_{x'} ∩ R_x| = |Y_x|` if x'=x else 0. All counts are exact integer popcounts.
Seed: independent, `bad_fibers=0`, `nonempty_cosets=738`, `max_fiber_size=363`,
6.33 s. Also independently checked `w02 M=134753`: independent, `bad_fibers=0`,
`nonempty_cosets=710`, `max_fiber_size=367`, 9.81 s
(`sibling_reports/coset_bitset_w02_d10_M134753_report.json`).
Negative fixtures (`selftest_coset_checker.json`): added confusable point →
`independent=false, bad_fibers=5`; duplicate point → duplicate flagged; perturbed
seed point → false; 100-point subset → true.

### 1c. `maximality_audit.py` — exact single-point addability over all cosets
Using the coset bitsets: `(x,y)` is addable iff `y ∉ U_x := ∪_{x'∈N5(x)} R_{x'}`;
count = `Σ_x (16807 - popcount(U_x))`. Results (`maximality_audit.json`):
- seed M=134705: `total_single_point_addable=0`, 0 cosets with addable;
- w02 M=134753: `total_single_point_addable=0`, 0 cosets with addable.

This independently confirms the lead's corrected maximality statement for the w02
witness and the retraction of the provisional M=135002 extension.

## 2. Exact local-optimality of the M=134705 seed (`exchange_analysis.py`)

Every non-seed point q has blocker set `S(q)=N(q)∩I` with `f(q)=|S(q)|` computed
exactly from the 5+5 block factorization. Histogram: `f=0: 0`, `f=1: 139598`,
`f=2: 157048`, max 100.
- **1-swaps:** 4893 non-seed f=1 cavities attach to 4863 blockers (multiplicity:
  4834 blockers with 1, 28 with 2, 1 with 3). Exhaustive max independent cavities
  after removing any single blocker = **1**; improving 1-swaps = **0**.
- **2-swaps:** 157048 f=2 cavities over 151919 blocker pairs (mult 1:146820,
  2:5083, 3:2, 4:14). All 143057 candidate pairs (opening ≥3 cavities counting
  f=1 subsets) evaluated by exact max-independent-set: max independent cavities =
  **2**; improving 2-swaps = **0**.
Verdict: **seed is 1-opt and 2-opt**. Runtime 54.35 s.

## 3. Algebraic block-family search (`algebraic_block_search.py`)

Pool of natural gadget factor sets in Z7^5: `B(363), R(4), Q(4), PH(4), PV(4),
X0(349), XH(9), XV(9), I(367), X(367)`. Exact cross-independence matrix computed;
all 100 ordered blocks `(A,C)` with A,C independent; MILP (scipy HiGHS) over
pairwise block compatibility (cross-ind in first or second coordinate), 2400
incompatibility constraints. **Optimum = 134705**, exactly the known 7-block
family `{B×B, PH×X0, PH×XH, PV×XV, X0×PH, XH×PV, XV×PH}`; `exceeds_seed=false`
(`algebraic_block_search.json`). No block-family rearrangement in this pool beats
the seed.

## 4. Randomized swap / reoptimization search (`ils_search.py`)

Sparse iterated local search from the exact seed state without full-grid scans:
drop k random points (uniform or biased toward the 2900 routed-block points),
form the touched neighborhood union, decrement the exact int16 neighborhood-count
array, collect points with `f==0`, randomized greedy maximal refill (lazy
deletion), accept if `new_size >= cur` or with small probability `accept_worse_prob`;
exact integer count maintenance means every accepted state is exactly independent.
Three parallel chains, 500 iterations each (`ils_chain*_summary.json`):

| chain | params | iters | accepted | changed moves | new points introduced | best size | gain |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | seed 101, k=1..10, bias 0.50, excl 0.15, worse 0.02 | 500 | 345 | 200 | 608 | **134705** | 0 |
| 2 | seed 202, k=2..24, bias 0.60, excl 0.35, worse 0.03 | 500 | 232 | 217 | 1751 | **134705** | 0 |
| 4 | seed 404, k=1..16, bias 1.00, excl 0.50, worse 0.02 | 500 | 358 | 347 | 2107 | **134705** | 0 |

All chains explore plateau states (hundreds of new points swapped in) but **no
state exceeded 134705**; `improved_events=[]` in all three. Logs/stdout/stderr and
checkpoints are in the directory (`ils_chain*_{log,stdout,stderr,checkpoint}.txt/json`).

## 5. Whole-block / routed-subset drop-and-refill (`block_drop_test.py`)

For dropped block set D, exact `f_D(x,y)=f_base(x,y)-Σ_{i∈D} g_i(x)h_i(y)` on term
supports (exact int16). 64 trials defined: 6 single small routed blocks, 15 pairs,
20 triples, 15 quadruples, 6 quintuples, 1 all-six, plus `block0 B×B` last.
**63/64 completed** (the huge B×B drop refill was still running when the round
wrapped up and is excluded from claims); `block_drop_results.json`.
Best completed net gain = **0** (`block5 XH×PV` and `block6 XV×PH` end at 134705);
single small blocks otherwise net −2; all multi-block routed drops are negative
(e.g. dropping all six routed blocks: removed 2936, greedy added 1885, net −1051;
final M=133654). No positive net gain.

## 6. Sibling witness verification (audit support)

Inventory scanned all kind-tagged JSON witnesses under Pod-3 agent dirs (33 files,
many byte-identical copies of seeds). New d=10 witness in `w01..w10`: only
`qd-p3-w02/witness_d10_M134753_canonicalPS.json`.

| witness | d | M | sha256 | pinned verifier | our coset-bitset checker | maximality |
|---|---:|---:|---|---|---|---|
| `seeds/d10_M134705.json` | 10 | 134705 | `c44357cb…1027b` | accepted/verified, 12/12, 79 s | independent | 0 addable |
| `qd-p3-w02/witness_d10_M134753_canonicalPS.json` | 10 | 134753 | `661c3bf2…21e94` | **accepted/verified, 12/12**, 33.5 s | independent | 0 addable |
| `qd-pod3/rejected_artifacts/witness_d10_M135002_cavity_ext_REJECTED.json` | 10 | 135002 (claimed) | `7a7d8e2b…c4d7` | lead's report: rejected | **independent=false, bad_fibers=9**; explicit conflict pair `[44744,134938]` (cyclic diffs `[1,1,1,1,1,0,1,1,1,1]`) | not valid |

Pinned report for w02: `sibling_reports/pinned_w02_d10_M134753_report.json`
(`ok=true`, `accepted=true`, `status=verified`, root 3.25802073729324,
`beats_certified_baseline=false`, `meets_or_exceeds_minimal_target=false`,
minimal d10 target 135093). Pinned report for seed:
`pinned_verifier_seed_report.json`.
Also found in sibling dirs: `w15` and `w21` d11 witnesses M=411040
(sha `8b33ee95…` and `aa73fe4b…`), and `w23` d9 M=39636. Pinned verification for
the d11 witnesses was started but not completed before the round wrap-up
(interrupted; **no verification claim for d11**); they are below the d11 baseline
threshold 440246 and outside the `w01..w10` audit request.

## 7. Retraction / negative evidence for the provisional M=135002

The lead's provisional cavity coset 262 extension was caused by applying
`mask_last` to row 262 of the 2-D `(16807,263)` bitset array instead of the last
word column. Independent evidence recorded here:
- `maximality_audit.json`: w02 M=134753 has **0** single-point-addable points;
- `negative_evidence_M135002_rejected.json`: rejecting the quarantined artifact
  (`independent=false`, `bad_fibers=9`, conflict pair `[44744,134938]`).
The lead retracted the claim and quarantined the artifact under
`agents/qd-pod3/rejected_artifacts/`. It is **not** an independent set and must
never be cited as a witness or record.

## Exact commands (run from this directory)

```bash
export CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
CAMP=/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough
AG=$CAMP/runs/round1/pod3_lower_bound/agents/qd-p3-w11
cd "$AG"

# exact factor tables + cached f_base (regenerate after cleanup; ~12 s, 565 MB in _cache)
$PY -B -W error build_cache.py

# fast exact checkers on the seed and w02
$PY -B -W error fast_checker.py --witness "$CAMP/seeds/d10_M134705.json" --json-out fast_checker_seed_report.json
$PY -B -W error coset_bitset_checker.py --witness "$CAMP/seeds/d10_M134705.json" --json-out coset_bitset_seed_report.json
$PY -B -W error coset_bitset_checker.py \
  --witness "$CAMP/runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json" \
  --json-out sibling_reports/coset_bitset_w02_d10_M134753_report.json
$PY -B -W error maximality_audit.py \
  --witness "$CAMP/seeds/d10_M134705.json" --tag seed_d10_M134705 \
  --witness "$CAMP/runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json" --tag w02_d10_M134753 \
  --json-out maximality_audit.json

# exact local-optimality, block MILP, ILS, block drops
$PY -B -W error exchange_analysis.py
$PY -B -W error algebraic_block_search.py
$PY -B -W error ils_search.py --chain 1 --iterations 500 --seed 101 --kmin 1 --kmax 10 --bias 0.5 --exclude-removed-prob 0.15 --accept-worse-prob 0.02 --checkpoint-every 25
$PY -B -W error ils_search.py --chain 2 --iterations 500 --seed 202 --kmin 2 --kmax 24 --bias 0.6 --exclude-removed-prob 0.35 --accept-worse-prob 0.03 --checkpoint-every 25
$PY -B -W error ils_search.py --chain 4 --iterations 500 --seed 404 --kmin 1 --kmax 16 --bias 1.0 --exclude-removed-prob 0.5 --accept-worse-prob 0.02 --checkpoint-every 25
$PY -B -W error block_drop_test.py   # 63/64 trials completed; big B×B drop excluded

# pinned verifier (campaign-root cwd)
cd "$CAMP"
$PY -B -W error checks/verify_lower_and_quantum.py --witness seeds/d10_M134705.json \
  --json-out "$AG/pinned_verifier_seed_report.json"
$PY -B -W error checks/verify_lower_and_quantum.py \
  --witness runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json \
  --json-out "$AG/sibling_reports/pinned_w02_d10_M134753_report.json"
```

## Files / artifacts

- Checkers: `fast_checker.py`, `coset_bitset_checker.py`, `maximality_audit.py`, `block_model.py`, `build_cache.py`.
- Search/analysis: `exchange_analysis.py`, `algebraic_block_search.py`, `ils_search.py`, `block_drop_test.py`.
- Results: `fast_checker_seed_report.json`, `fast_checker_seed_time.txt`, `coset_bitset_seed_report.json`, `selftest_coset_checker.json`, `pinned_verifier_seed_report.json`, `pinned_verifier_seed_stdout.txt`, `maximality_audit.json`, `maximality_audit_stdout.txt`, `exchange_analysis.json`, `exchange_analysis_stdout.txt`, `algebraic_block_search.json`, `algebraic_block_search_stdout.txt`, `ils_chain{1,2,4}_{summary.json,checkpoint.json,log.txt,stdout.txt,stderr.txt}`, `block_drop_results.json`, `block_drop_stdout.txt`.
- Sibling audit: `sibling_reports/pinned_w02_d10_M134753_report.json` (+stdout/stderr/time), `sibling_reports/coset_bitset_w02_d10_M134753_report.json`.
- Negative evidence: `negative_evidence_M135002_rejected.json`.
- Materialized best own witness: `best_own_witness_d10_M134705_seed_copy.json` (sha256 `c44357…1027b`).
- `submission.json`, `MANIFEST.sha256`.

Hygiene: `_cache/` (565 MB f-table) was deleted at wrap-up; regenerate with
`build_cache.py` if re-running the cached scripts. No `__pycache__`, `.pyc`, or
compiled binaries remain in this directory.
