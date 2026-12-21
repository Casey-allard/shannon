# lq-p3-w06 — Fiber substitution / row-dependent lift engine

**Pod 3 (composition / blow-up / asymptotic lift engine), Round 1.**
**Status: proved (written proof) for the strong fiber-substitution theorem and its baseline no-go; row-dependent search incomplete (hard-sync freeze).** No baseline-beating lift was found or claimed.

## Files

| file | purpose |
|---|---|
| `engine.py` | exact integer engine: seed parser, cyclic distance, two independent verification methods (box-neighborhood probe + direct Chebyshev), exact big-int baseline comparison `M*10^(16D) > 32588407547461085^D`, exact threshold search, α(C7^2)=10 branch-and-bound, fiber helpers |
| `solve_labeling.py` | row-dependent single-coordinate e=1 replacement: conflict graph, max-weight labeling ILP (HiGHS via scipy.optimize.milp), materializer |
| `run_experiments.py` | consolidated fast script for all lemma brute-force checks, strong-pattern tables, canonical full-support lifts, kills; **written but not executed before hard-sync freeze** |
| `results.json` | exact results already produced/observed (thresholds, α values, theorem, ILP runs, local expansion checks, kill records) |
| `witnesses/lq-p3-w06-discrete_z7-d2-M10-v1.json` | explicit exact discrete witness: maximum independent set of size 10 in Z7^2 (sha256 `e86805bf...`) |
| `kills/kill_records.json` | exact refutations of three dropped hypotheses (K1,K2,K3) |

## Commands (pinned env)

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error engine.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error solve_labeling.py
# consolidated verification script (not run before freeze):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_experiments.py
```

## Results

### 1. Strong fiber substitution (proved)

Base code `A ⊆ Z7^d`, replace coordinate i by fiber `F_{i,b} ⊆ Z7^{e_i}` when base symbol is b; lift `L = ∪_{a∈A} F_{1,a1} × … × F_{d,ad}`.

**Theorem.** If every fiber `F_{i,b}` is independent in Z7^{e_i} and, for every coordinate i and every distinct symbols b≠b' used in A, `F_{i,b}` and `F_{i,b'}` are externally separated (all cross pairs have cyclic Chebyshev distance ≥2 in some coordinate), then L is independent of size
`W(A) = Σ_{a∈A} ∏_i |F_{i,a_i}| ≤ ∏_i Σ_b |F_{i,b}| ≤ ∏_i α(C7^{e_i})`.

Proof: same-row words differ in a block whose fiber is independent; distinct-row words are separated at a block whose two fibers are cross-separated. For the size bound, note the union of all nonempty fibers in one coordinate is independent (cross-separation + internal independence), so `Σ_b |F_{i,b}| ≤ α(C7^{e_i})`, and expand the full product. Also, the Cartesian product of nonempty sets in the strong product is independent **iff every factor is independent** (verified exhaustively for all 127² pairs of nonempty subsets of Z7 in `run_experiments.py`; not executed before freeze).

**Sharp values:** `α(C7)=3` (exhaustive: 28 nonempty independent subsets = 7+14+7), `α(C7^2)=10` (exact branch-and-bound; witness in `witnesses/...d2-M10...json`).

**Consequence:** for `e_i ∈ {1,2}` every strong lift has rate at most `sqrt(10)=3.1622776601683795 < B=3.2588407547461085`; exact integer check `10·10^32 < 32588407547461085^2` is true. All `e`-patterns on all seeds are below baseline. Best pattern per seed is `e_i=2` everywhere: `D=2d`, `W=10^d`. (For seeds d=4..8: W=10^4..10^8 in D=8..16 versus thresholds 12,721 / 135,093 / 1,434,689 / 15,236,456 / 161,811,813 — all below.) In fact for any nonempty A the bound is attained by concentrating one maximum independent set (size α) on one symbol per coordinate, so `max W(A)=∏α_i`.

### 2. Weighted sizes on seeds

All five seeds (`d4_M108`, `d5_M367`, `d6_M1118`, `d7_M3686`, `d8_M12143`) have full symbol support 7 in every coordinate. d4..d7 exact box + direct checks pass; d8's direct Python pairwise check was stopped for time and its box check not recorded before freeze. For strong lifts with `e_i=2` the best W for seed d is `10^d`; no seed-dependent strong lift can exceed that. Canonical full-support weights `(2,2,2,1,1,1,1)` and materialization were scripted but not executed before freeze.

### 3. Row-dependent / weaker variant

**Condition C (proved sufficient):** row-dependent fibers `F_{i,a} ⊆ Z7^{e_i}`: (i) each `F_{i,a}` is independent; (ii) for every distinct rows a≠a' there is a coordinate i where `F_{i,a}`, `F_{i,a'}` are externally separated. Then the union is independent. This is strictly weaker than the strong symbol-level condition: example base `{(0,0),(2,2)}` with row0 fibers `{0}×{0}`, row1 fibers `{0}×{2}` gives lift `{(0,0),(0,2)}` independent via coord 1 although coordinate 0 symbols share fiber `{0}`. `run_experiments.py` contains exhaustive d=1 (14×28×28) and d=2 (independent base pairs in {0,1,2}² × 7⁴ catalog) checks; not executed before freeze.

**Search on d4 seed, e=1 single-coordinate replacement (ILP via `solve_labeling.py`):** conflict graph on rows (pairs confusable in remaining coords). Runs: coord0 W=108, coord1 no incumbent, coord2 W=108, coord3 W=108; each hit a 90 s HiGHS time limit. **No row-dependent lift improving on 108 was found; optimality/no-go is NOT proved.** All rows are non-isolated in the conflict graphs for d4..d6 (isolated=0), so e=1 size-3 fibers are unusable in the single-coordinate replacement model. Local expansion with neighbours fixed: histogram `{1:108}` in every d4 coordinate (no single row expandable).

### 4. Killed weakened hypotheses (exact witnesses in `kills/kill_records.json`)

- **K1** Drop internal independence: base `[(0)]`, e=1, fiber `{0,1}` → lifted points (0),(1) distance 1 conflict.
- **K2** Require cross-separation only for confusable base symbol pairs (dist≤1): base `[(0,0),(2,2)]` (both symbol pairs non-confusable), fibers coord0 `0→{0},2→{0}`, coord1 `0→{0},2→{1}` → lifted points `(0,0),(0,1)` conflict (coordinate distances [0,1]).
- **K3** Row-dependent fibers without external separation condition (ii): base `[(0,0),(2,2)]`, row0 `{0}×{0}`, row1 `{0}×{1}` → conflict `(0,0),(0,1)`.

## Baseline comparison (exact)

Baseline `B = 32588407547461085 / 10^16`. Exact thresholds computed by big-int binary search: d=4:113, 5:368, 6:1198, 7:3904, 8:12721, 9:41455, 10:135093, 12:1434689, 16:161811813. **No lift produced in this worker beats baseline.** The only explicit witness is d=2 M=10 (valid independent set, far below baseline).

## Limitations / Round-2 notes

- Hard sync interrupted execution of `run_experiments.py`; brute-force counts and canonical lift materialization are coded, not captured.
- Row-dependent condition C is sufficient but not necessary; exact necessity needs care when fibers overlap across confusable symbols. A genuine row-dependent construction with larger `e_i` (or multi-coordinate replacement) was not fully searched and remains open for Round 2.
- Strong coordinatewise substitution is provably dead for `e_i∈{1,2}` (rate ≤√10). To beat baseline, row-dependent fibers must exploit base-code slack in multiple coordinates simultaneously.
