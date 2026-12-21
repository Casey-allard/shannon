# qd-p3-w17 — Piecewise-lattice domain-wall stitching & layered phase lifts in d=7,8

**Agent:** `qd-p3-w17` (Pod 3 `pod3_lower_bound`, Part B seat 6/12, seat "nonK5")
**Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
**Write scope:** this directory only. No git, no installs, no new agents, no GPU
(`CUDA_VISIBLE_DEVICES=""`), pinned interpreter
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, no `__pycache__`/binaries.
Read-only sources used: `COMMON_BRIEF.md`, `TARGETS.md`, `PRIOR_STATE.md`,
`CERTIFICATE_FORMAT.md`, the prior campaign seeds (d4 M108, d7 M3686, d8 M12143;
copied unchanged into `inputs/`), the prior pod reports, and this campaign's
`seeds/d6_M1120.json` and pinned verifier. No pod-1/2/4/5/6 outputs were read.

## Headline result (exact, honest)

**No baseline-beating witness and no new integer record was produced by this seat.**
Targets were d8 ≥ 12721 and d7 ≥ 3904 (baseline `B = 3.2588407547461085`); neither
was reached. Best verified objects remain the campaign seeds:

| object | d | M | root (verifier display) | beats baseline? | status |
|---|---:|---:|---:|---|---|
| d7 seed re-materialized | 7 | **3686** | 3.23227203208943 | no (needs 3904) | verified, baseline only |
| d8 seed re-materialized | 8 | **12143** | 3.239968212767 | no (needs 12721) | verified, baseline only |
| **new** cyclic layer-phase lift (this seat) | 8 | **8631** | 3.10461420021597 | no | verified exact, below seed |
| d6→d7 cyclic layer-phase lift (best MILP incumbent) | 7 | 2800 | — | no (below 3686 seed) | exact dense check, below seed |

All three witness files were independently accepted by the pinned verifier
`checks/verify_lower_and_quantum.py` v1.1.0 (`ok: true`, `accepted: true`,
`status: "verified"`, `beats_certified_baseline: false`); see
`outputs/verify_*.json` and `outputs/verify_*_stdout.txt`.

## Exact commands (run from this directory unless noted)

```bash
MY=".../runs/round1/pod3_lower_bound/agents/qd-p3-w17"
cd "$MY"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/analyze_seeds.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/test_cyclic_lift.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/bench_greedy.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/solve_seed_subset_milp.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/layered_bipartite.py
# d6->d7 cyclic-lift MILP sweep (9 of 10 planned shifts before wrap-up):
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/solve_d6_cyclic.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/materialize_witnesses.py

# pinned verifier (from campaign root):
cd "/.../2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
for w in witness_d7_seed_M3686 witness_d8_seed_M12143 witness_d8_cycliclift_M8631; do
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    checks/verify_lower_and_quantum.py \
    --witness "runs/round1/pod3_lower_bound/agents/qd-p3-w17/witnesses/$w.json" \
    --json-out "runs/round1/pod3_lower_bound/agents/qd-p3-w17/outputs/verify_$w.json"
done
```

Captured stdout/stderr of every run is in `outputs/*_stdout.txt`.

## What was tried and exact outcomes

### 0. Seed audit and exact structural measurements (`analyze_seeds.py`)

* d4 seed M=108, d7 seed M=3686, d8 seed M=12143, d6 seed M=1120 all pass the
  exact dense box-sum integrality check (`max_box_count_at_point == 1`).
* d7 slice profiles along each axis (sum 3686); coordinates 5,6 are strongly
  unbalanced (e.g. `[375,726,375,387,714,375,734]`), 0–4 nearly balanced.
* d8 slice profiles along each axis (sum 12143), e.g. axis0
  `[1817,1492,2178,1492,2178,1492,1494]`.
* Exact ordered-difference histograms: d7 seed has 641,981 of 823,543 difference
  vectors represented (max multiplicity 3686 at 0); d6 M1120 seed support and
  conflict tables saved in `outputs/diffhist_d*.npy`, `outputs/conflict_d*.npy`.
* For a layer-phase shift δ the number of ordered pairs of the seed with
  difference in `δ + {-1,0,1}^d` was tabulated for every δ. For d7 the smallest
  usable (δ outside the box) conflict count is **10,077**, at
  δ = [2,0,0,6,1,0,0] (and its negative); for d6 the minimum is **2,640**, at
  δ = [0,0,2,6,0,6] (and negative). No shift has zero conflicts on a full seed.

### 1. Cyclic layer-phase lift family (layered "interleaved periods" construction)

Ansatz: `S = {(t, c + t·δ) : t ∈ Z7, c ∈ C} ⊂ Z7 × Z7^d`. It is an independent
set in Z7^{d+1} of size `7|C|` iff `C` is independent in Z7^d and
`(C-C) ∩ (δ + box) = ∅` (δ must lie outside the box; otherwise even the same
`c` in consecutive layers conflicts). Equivalently `C` is an independent set of
the Cayley-type graph `H_δ` with forbidden differences
`box ∪ (δ+box) ∪ (-δ+box)`. Upper bound: `2|C| = |C ∪ (C+δ)| ≤ α(C7^⊠d)`, so
`|C| ≤ α(C7^⊠d)/2` (further ≤ θ^d/2).

* **d7→d8, subset of the d7 seed, exact HiGHS MILP**
  (`solve_seed_subset_milp.py`, `outputs/cycMILP_stdout.txt`): for
  δ=[2,0,0,6,1,0,0] the seed-vertex conflict graph has 3686 vertices, **10,077
  edges**, degree mean 5.468 max 25. MILP hit the 600 s time limit with incumbent
  **|C|=1233** (gap 0.269; no optimality certificate). Lifted set
  `outputs/cycMILP_d7_seed_C.npy` gives a valid zero-conflict d8 code of
  **M = 7·1233 = 8631** — independently exact-checked and pinned-verifier
  accepted (`witness_d8_cycliclift_M8631.json`). This is **below** the d8 seed
  12143, so not a record. Reaching d8 ≥ 12721 by this family would need |C| ≥ 1818,
  which was not attained (greedy/LP incumbents 1233–1313).
* **d6→d7, subset of the d6 M=1120 seed, exact HiGHS MILP**
  (`solve_d6_cyclic.py`, `outputs/d6_cyclic_milp_stdout.txt`,
  `outputs/d6_cyclic_milp_results.json`): 9 of the 10 planned best shifts were
  completed before the wrap-up directive (each 45 s limit); per-shift incumbent
  `|C|` was 71, 400, 393, 386, 366, 365, 353, 362, 359, lifting to d7 sizes
  **≤ 2800** (best 2800 at δ=[0,6,0,6,0,5]); all exact checked, all far below the
  d7 seed 3686. The family was terminated, not an optimality claim.
* Full-torus randomized greedy on `H_δ` is much weaker than the seeds: plain box
  greedy reached only d6 707 (seed 1120) and d7 2049 (seed 3686); `H_δ` greedy
  reached d6 303 and d7 867 (max over 4–8 trials, `bench_greedy.json`). Because
  any `H_δ` code of size |C| gives a d7/d8 code of size 7|C|, this shows the
  cyclic-lift route is quantitatively unattractive without a near-extremal C.

### 2. Two-translate layered / domain-wall stitching (`layered_bipartite.py`)

Layer view `Z7^8 = Z7 × Z7^7`: layers `L_t`, consecutive layers must satisfy
`(L_t - L_{t+1}) ∩ box = ∅`; non-consecutive layers are unconstrained.
Ansatz `L_t = A + φ_t` / `B + φ_t` with alternating phases 0, δ, using subsets
`A,B` of the d7 seed. A and B may coexist iff no edge of the bipartite conflict
graph (edge `(a,b)` iff `a-b ∈ δ+box`) joins them. For the 8 lowest-conflict
shifts δ (including [2,0,0,6,1,0,0]): **maximum bipartite matching = 3686 = n**
(perfect matching), so the maximum-weight independent-set LP is forced to
`max |A|+|B| = 3686`. The resulting layered codes (e.g. 6-layer alternation) are
valid exact codes but only **M = 3·3686 = 11058** for the alternating-pattern
instance (or 2·3686+... for the full-seed-plus-4-layers variant, identical
11058), **below** the d8 seed 12143 and below threshold 12721. Data:
`outputs/layered_bipartite_results.json`, `outputs/layered_bipartite_stdout.txt`.
This closes the pure two-translate alternating ansatz on the tested shifts: a
perfect matching leaves no Hall deficiency to exploit.

### 3. Domain-wall / layered LNS repair engine (`lns_engine.py`, `run_lns.py`)

Built an exact dense-count integer engine: `cnt[v] = #{s∈S : v∈s+box}` with
`S` independent iff `cnt[s]==1`; removals/additions via separable exact 3^d box
sums; randomized greedy maximal refill inside freed boxes (optional pool =
union of removed boxes). Move types implemented: random-k destruction,
coordinate-threshold **slab** removal (consecutive layers), linear-functional
half-space removal, and ball-blocker exchange. Exact validation (`boxsum`) after
every benchmarked batch. Benchmarks (`outputs/bench_greedy_stdout.txt`,
`outputs/analyze_seeds_stdout.txt` and the inline timing run):
* d8 build 5 s, single-slab refill ~2 s, **200 small random-k LNS moves in 54 s**
  with 103 equal-size plateau acceptances and **0 strict improvements**; a
  50-move earlier batch likewise 0 improvements. Final state remained size 12143
  and passed the exact dense independent-set check.
* Per the root ROUND-1 WRAP-UP directive, no long LNS run was launched and
  no further search was performed. The 200-move result is a bounded negative
  sample, not an optimality proof. All LNS code is deterministic given `--seed`
  and left runnable (`scripts/run_lns.py --d 7|8 --seconds ... --seed ...`).

### 4. Killed / not attempted

No polishing of d5 M=367 or d6 M=1120 in the K5 Bragg frame; no pure or defected
circulant/skew-circulant Bragg lattice search d=6..9; no unreduced CLARABEL lift;
no other pods' outputs read. The constructions above are non-lattice layered /
phase-defect / bipartite-stitch families, distinct from the killed tracks.

## Witness files and pinned verification

| witness | d | M | sha256 (file) | verifier result |
|---|---:|---:|---|---|
| `witnesses/witness_d7_seed_M3686.json` | 7 | 3686 | `a2e3b4f10d3c564ce1b3094714b678abebdf5dee7482fb4ffd6aa7865663b1e3` | verified, `beats_certified_baseline=false` |
| `witnesses/witness_d8_seed_M12143.json` | 8 | 12143 | `4405956b4af2f21618d5f566642eb9cfa690ca5575b29ad5d5c5c97ecf3dd35f` | verified, `beats_certified_baseline=false` |
| `witnesses/witness_d8_cycliclift_M8631.json` | 8 | 8631 | `628334e959e2da717a86e652c571aca8ebd6e6f800e3e44e41fa032ac9c143ba` | verified, `beats_certified_baseline=false` |

Verifier reports: `outputs/verify_witness_d7_seed_M3686.json` (sha
`1520145d...`), `outputs/verify_witness_d8_seed_M12143.json` (`dd40c66b...`),
`outputs/verify_witness_d8_cycliclift_M8631.json` (`159629ec...`). The d7/d8 seed
witnesses are exact read-only inputs re-materialized with `source` metadata and
are **baseline reproductions only**, labelled as such in `notes`.

## Artifacts

* `scripts/`: `wd_common.py` (exact encode/decode, dense box sums, independence
  check, difference histograms, witness writer); `analyze_seeds.py`;
  `test_cyclic_lift.py`; `torus_greedy.py`; `bench_greedy.py`;
  `solve_seed_subset_milp.py`; `solve_d6_cyclic.py`; `layered_bipartite.py`;
  `lns_engine.py`; `run_lns.py`; `materialize_witnesses.py`.
* `inputs/`: unchanged copies of prior read-only seeds d4, d7, d8
  (sha256 verified against prior `seeds/README.md`).
* `outputs/`: `analyze_seeds.json`, `test_cyclic_lift_stdout.txt`,
  `cyclic_lift_graphs.json`, `bench_greedy.json`, `cycMILP_stdout.txt`,
  `cycMILP_d7_seed_C.npy`, `d6_cyclic_milp_results.json`,
  `d6_cyclic_milp_stdout.txt`, `layered_bipartite_results.json`,
  `layered_bipartite_stdout.txt`, `materialize_witnesses_summary.json`,
  `verify_*.json`, `verify_*_stdout.txt`, difference/conflict tables.
* `submission.json`: machine-readable summary.

## Honest limitations

* No baseline beat; no new intermediate record beyond the seeds.
* MILP incumbents for cyclic lifts are not proven optimal (d7-seed MILP: 600 s
  time limit, gap 0.269; d6 sweep: 45 s each, 9/10 shifts, terminated).
* The LNS negative sample is bounded (200 + 50 moves), not a global search.
* Bipartite perfect-matching closure is exact for the tested shift list and the
  two-translate alternating ansatz only.
