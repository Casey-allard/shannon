# qd-p3-w12 — d=8 twisted-phase k0≠0 global BP / Warning Propagation decimation

- **Agent:** `qd-p3-w12` (Pod 3 `pod3_lower_bound`, Part B non-K5 high-d, seat 1/12)
- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Write directory:** `runs/round1/pod3_lower_bound/agents/qd-p3-w12/` (all writes only here; no git, no installs, no subagents)
- **Environment:** `CUDA_VISIBLE_DEVICES=""`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, numpy/scipy only (no binaries, no `__pycache__`)
- **Baseline:** `B = 3.2588407547461085`; d=8 beats iff `M >= 12721`; seed `d=8, M=12143` (root `3.239968212767`, **not** a baseline beat; it is the starting seed, re-verified here).

## 1. Bottom line (honest)

**No baseline-beating witness and no improvement over the M=12143 seed were found.**
Every candidate set produced here is exactly conflict-free and accepted by the pinned
verifier `checks/verify_lower_and_quantum.py` v1.1.0 (both independent discrete
methods: bigint shifted-union and direct bucketed cyclic Chebyshev). All 13 new
witnesses are **below M=12143**; the best verified object remains the re-verified
seed copy `witnesses/seed_d8_M12143.json` (M=12143).

| category | best tag | M | root M^(1/8) | beats B? |
|---|---|---:|---:|---|
| overall verified (seed copy, not new) | `seed_d8_M12143` | **12143** | 3.239968212767 | no |
| best **new** candidate (slab-release repair from seed) | `R0_slab0_drop0_k0_e0` | 11553 | 3.219858945368 | no |
| best from-scratch candidate (complex twisted BP) | `C1_complex_scratch_k0_seedBragg_11300000` | 6770 | 3.011782348096 | no |
| best from-scratch real BP (k0≠0) | `A3_real_scratch_k0_seedBragg_11300000` | 6607 | 3.002621142905 | no |
| k0=0 real-BP from-scratch baseline | `A0_real_scratch_k0_zero` | 6562 | 3.000057152110 | no |

**Lock-in break demonstrated (field level and set level).**
With the untwisted real scheme and `k0=0`, the initial field is the uniform
naive-mean-field fixed point, and every sweep stays exactly translation-invariant:
`p_std <= 2.33e-10` (float32 rounding), every nonzero Fourier mode is exactly `0.0`,
so decimation has only ties and no directional preference ("k0=0 Bragg lock-in").
With nonzero `k0` the marginal field is non-uniform **from iteration 0**
(e.g. `p_std(it0)=1.8e-3` for real `k0=e0`, `5.97e-3` for the seed Bragg mode
`(1,1,3,0,0,0,0,0)`, `3.55e-2` for generic `(1,2,3,4,5,6,1,2)`), and the complex
phase-tilted/Bloch-sector run locks onto the `k0=e0` sector with
`|F(k0)|/|F(0)|` growing to **0.9775** (all top modes are the six nonzero
harmonics of coordinate 0). The decimated final sets from different tilts are
essentially disjoint: the k0=0 baseline A0 shares only **9** of 6562 points with
A1 (`k0=e0`), **0** with A3 (seed Bragg mode), **10** with C1 (complex seed
Bragg); overlap of any from-scratch set with the seed is 6–17 / 12143.
Sizes move only modestly: A0 6562 -> A1 6578 / A3 6607; WP k0=0 6581 -> generic
W2 6680; complex 6705–6770. So the twist genuinely breaks the symmetry and
changes the basin, but the resulting from-scratch packings are far below the
structured seed (rate ~3.00–3.01 vs 3.24).

## 2. Exact formulation (and a correction to the brief's parenthetical)

Vertices are `v in Z_7^8` (`N = 7^8 = 5,764,801`); two distinct vertices conflict
iff their cyclic Chebyshev distance is `<=1` (i.e. `u = v + delta`, `delta in
{-1,0,1}^8 \ {0}`; 6560 neighbours). This is the independent-set problem of the
strong product `C7^{boxtimes 8}`.

**Correction:** the brief calls this "at-most-one in every 3^8 box". That is *not*
equivalent: a 3^8 box has L∞ diameter 2 and is not a clique — e.g. `v+e0` and
`v-e0` both lie in the box `N[v]` yet are at distance 2 and may coexist. The exact
local formulation is **at-most-one selected vertex in every 2^8 box** `{b,b+1}^8`
(a clique of size 256; every conflicting pair shares one), equivalently the
pairwise hard-core edges above. The engine uses the exact pairwise constraint;
all verifications are exact pairwise/bitset checks. (The 3^8 convolution in the
BP code is only a fast separable way to sum *marginal variables* over the 6560
conflict neighbours, not a 3^8-clique factor.)

### Message passing implemented (`scripts/bp_engine.py`)

Dense-graph / naive-mean-field ("cavity") global BP for hard-core packing with
activity `z` (`log z` included in the fields; `N(v)` = 6560 conflict neighbours;
`sigma` = logistic):

- **Real twisted-phase BP (scheme `real`):**
  `p_v = sigma(h_v)`,
  `h_v <- (1-eta) h_v + eta [ log z + eps * T_{k0}(v) - sum_{u in N(v)} p_u ]`,
  with directional phase tilt
  `T_{k0}(v) = sum_{j: k0_j != 0} cos(2*pi*k0_j*v_j/7 + phi_j)`.
  For `k0=0`, `T ≡ 0` by construction, and from the uniform fixed point the
  field remains exactly uniform (the k0=0 Bragg lock-in).
- **Complex twisted/Bloch-sector BP (scheme `complex`):**
  complex fields and marginals `p_v = sigma(h_v)` (complex logistic), initial
  `h_v(0) = h* + eps*T_{k0}(v) + i*(2*pi/7) k0.v` (phase tilt on every coordinate),
  same recursion. `k0=0` reduces to a real field.
- **Warning Propagation (scheme `wp`):**
  zero-temperature hard-support relaxation `w_v in [0,1]`,
  `w_v <- (1-eta) w_v + eta * clip(1 - sum_{u in N(v)} w_u, 0, 1)`, initialised
  from the positive part of the twist (and seed bias if any); same decimation.
- **Uniform fixed-point initialisation:** `h*` solves `h = log z - 6560 sigma(h)`
  (for z=4000: `h* = -6.1185`, `p* = 0.00220`); this avoids the violent
  oscillation seen when starting at `h = log z` (the uniform fixed point is
  linearly unstable; damping `eta=0.2` gives a spinodal/oscillatory patterned
  regime). The decimation score is the **time-averaged marginal** over the
  `iters` sweeps of each round.
- **Decimation:** each round runs `iters` sweeps on the currently allowed set,
  ranks allowed vertices by the (averaged) marginal, greedily accepts up to
  `batch` highest-score mutually non-conflicting vertices and forbids their
  closed 3^8 neighbourhoods, then reruns BP. A final greedy completion in score
  order makes the set maximal; the result is exactly verified internally and
  then materialised as a witness JSON and checked by the pinned verifier.
- **From-seed runs:** `seed_mode=destroy_slab` fixes all seed points outside a
  coordinate slab (forbids their neighbourhoods, keeps them in the selected set),
  releases the slab, and refills it by twisted BP decimation. We also attempted
  random 5% removal (`destroy_frac=0.05`), but the kept 95% still dominate the
  whole torus (`allowed=0`), so that diagnostic refills nothing; no result file
  was produced for those three attempts.

## 3. Exact commands (all runnable from this directory)

Pinned interpreter and environment used for every command:

```bash
export CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
```

Self-test of the engine (D=4 exact conflict detection, box-sum, tilt, phase):

```bash
$PY -B -W error scripts/bp_engine.py --selftest     # -> SELFTEST OK
```

Seed → witness JSON and pinned verification (already captured):

```bash
$PY -B -W error scripts/make_seed_witness.py \
    --seed ../../../../../seeds/d8_M12143.txt \
    --out witnesses/seed_d8_M12143.json
(cd ../../../../../ && $PY -B -W error checks/verify_lower_and_quantum.py \
    --witness "$PWD/witnesses/seed_d8_M12143.json" \
    --json-out "$PWD/reports/seed_d8_M12143_verifier.json")
```

All final experiments are the four shell drivers (each invokes `scripts/run_bp.py`
with the exact flags shown in the scripts and logs under `outputs/final/`):

```bash
bash scripts/run_final_A.sh    # real BP, from scratch: k0=0, e0, (1,1,0..), seed Bragg (1,1,3,0..), generic (1,2,3,4,5,6,1,2)
bash scripts/run_final_B.sh    # WP runs from scratch: k0=0, e0, generic
bash scripts/run_final_S.sh    # corrected from-seed random-destroy attempts (diagnostic: 95% kept still covers torus)
bash scripts/run_final_C.sh    # field probes + complex twisted BP runs (k0=seed Bragg, k0=e0)
bash scripts/run_final_D.sh    # from-seed slab-release repair: drop x0=0 with k0=e0 / k0=0, drop x0 in {0,1} with k0=e0
```

Representative individual command (exactly what the driver runs for A1):

```bash
$PY -B -W error scripts/run_bp.py --tag A1_real_scratch_k0_e0 \
  --scheme real --eps 1.0 --z 4000 --eta 0.2 --iters 6 --rounds 10 --batch 2000 \
  --k0 "1 0 0 0 0 0 0 0" --outdir outputs/final
```

Materialise all candidate witness JSONs and run the pinned verifier on all 14
(seed + 13 candidates):

```bash
for jf in outputs/final/*.json; do case "$jf" in *probe*) continue;; esac
  tag=$(basename "$jf" .json); [ -f "outputs/final/${tag}_points.npy" ] || continue
  $PY -B -W error scripts/make_witness.py --run-json "$jf" \
     --points-npy "outputs/final/${tag}_points.npy" \
     --out "witnesses/${tag}.json" --witness-id "qd-p3-w12-${tag}-v1"
done
(cd ../../../../../ && $PY -B -W error checks/verify_lower_and_quantum.py \
   $(for w in "$OLDPWD"/witnesses/*.json; do printf ' --witness %q' "$w"; done) \
   --json-out "$OLDPWD/reports/all_candidates_verifier.json")
```

Summary/diagnostics regeneration:

```bash
$PY -B -W error scripts/summarize.py    # -> reports/summary.json, reports/results_tables.md
$PY -B -W error scripts/diagnostics.py  # -> reports/diagnostics.json
```

## 4. Results (captured)

Full machine-readable results: `reports/summary.json`, `reports/results_tables.md`,
`reports/diagnostics.json`, per-run JSON/log/points in `outputs/final/`.

### 4.1 BP/WP decimation runs

| tag | scheme | k0 | seed mode | M | seed overlap | bragg_k0 | internal 0-conflict | sec |
|---|---|---|---|---:|---:|---:|---|---:|
| R0_slab0_drop0_k0_e0 | real | (1,0,0,0,0,0,0,0) | destroy_slab x0=0 | 11553 | 10364 | 0.0951 | True | 123.87 |
| R1_slab0_drop0_k0_zero | real | (0,0,0,0,0,0,0,0) | destroy_slab x0=0 | 11548 | 10370 | 1.0 | True | 119.77 |
| R2_slab0_drop01_k0_e0 | real | (1,0,0,0,0,0,0,0) | destroy_slab x0 in {0,1} | 11023 | 8921 | 0.1266 | True | 97.58 |
| C1_complex_scratch_k0_seedBragg_11300000 | complex | (1,1,3,0,0,0,0,0) | none | 6770 | 17* | 0.0445 | True | 244.88 |
| C2_complex_scratch_k0_e0 | complex | (1,0,0,0,0,0,0,0) | none | 6705 | 9* | 0.1130 | True | 246.54 |
| W2_wp_scratch_k0_generic_12345612 | wp | (1,2,3,4,5,6,1,2) | none | 6680 | 13* | 0.0125 | True | 84.57 |
| W1_wp_scratch_k0_e0 | wp | (1,0,0,0,0,0,0,0) | none | 6620 | 13* | 0.0332 | True | 77.73 |
| A3_real_scratch_k0_seedBragg_11300000 | real | (1,1,3,0,0,0,0,0) | none | 6607 | 17* | 0.0308 | True | 149.71 |
| W0_wp_scratch_k0_zero | wp | (0,0,0,0,0,0,0,0) | none | 6581 | 8* | 1.0 | True | 69.76 |
| A1_real_scratch_k0_e0 | real | (1,0,0,0,0,0,0,0) | none | 6578 | 15* | 0.1871 | True | 101.17 |
| A4_real_scratch_k0_generic_12345612 | real | (1,2,3,4,5,6,1,2) | none | 6563 | 6* | 0.0059 | True | 129.38 |
| A0_real_scratch_k0_zero | real | (0,0,0,0,0,0,0,0) | none | 6562 | 13* | 1.0 | True | 85.13 |
| A2_real_scratch_k0_11000000 | real | (1,1,0,0,0,0,0,0) | none | 6561 | 16* | 0.0342 | True | 83.22 |

`bragg_k0 = |F(k0)|/M` of the final set FFT (1.0 for k0=0 is the trivial total
mass). * = overlap computed in `reports/diagnostics.json` (the run JSON records
`seed_overlap=null` for from-scratch runs).

Slab-release budgets (`reports/diagnostics.json`): dropping the x0=0 seed layer
removes 1817 of 12143 points and fixes 10326; R0 refills only 1227
(67.5% of the removed slab), R1 refills 1222 (67.2%), giving M=11553/11548
(-590/-595 vs seed). Dropping x0 in {0,1} removes 3309, fixes 8834, refills 2189
(66.1%), M=11023 (-1120). So the BP refill is less dense than the seed's own slab.

### 4.2 Lock-in probes (no decimation, full Z7^8 field)

| probe | scheme | k0 | p_std(it0) | p_std(it1) | p_std(final) | F_k0/F0(it0) | F_k0/F0(max) |
|---|---|---|---:|---:|---:|---:|---:|
| probe_real_k0_zero | real | (0,0,0,0,0,0,0,0) | 2.33e-10 | 0.0 | 0.0 | 1.0 (trivial) | 1.0 |
| probe_real_k0_seedBragg_11300000 | real | (1,1,3,0,0,0,0,0) | 5.967e-3 | 1.658e-3 | 2.274e-3 | 0.0858 | 0.1841 |
| probe_real_k0_generic_12345612 | real | (1,2,3,4,5,6,1,2) | 3.554e-2 | 1.077e-3 | 3.683e-2 | 0.0011 | 0.0029 |
| probe_complex_k0_e0 | complex | (1,0,0,0,0,0,0,0) | 1.800e-3 | 1.541e-2 | 1.09e-10 | 0.4451 | 0.9775 |

(`probe_real_k0_e0` 20-sweep diagnostic is in `outputs/probe/`: same nonuniform
behaviour. The probe `p_std(final)` of the complex run is small because the last
saved iteration landed near zero mean; its max F(k0)/F0 = 0.9775 and top modes
are all six nonzero harmonics of coordinate 0. For real k0=0 `p_std(it0)=2.33e-10`
is float32 rounding of a uniform array; the mean-subtracted std is exactly 0 in
the log's printing and all nonzero Fourier modes are 0.0.)

### 4.3 Verification of all materialised witnesses

Pinned verifier report `reports/all_candidates_verifier.json`:
`ok=true`, `checked=14, passed=14, accepted_as_certificate=14, failed=0`
(both `bigint_grid_shifted_union` and `direct_bucketed_cyclic_chebyshev`),
every witness `beats_certified_baseline=false`. Seed copy report
`reports/seed_d8_M12143_verifier.json`: accepted, `M=12143`, root
`3.239968212767`, exact integer relation
`12143*10^128 < 32588407547461085^8` (below baseline; minimal d8 target 12721).
The internal exact check (`verify_points`: bitset cover + direct pairwise)
also reports 0 conflicting pairs for every run in `outputs/final/*.json`.
Witness SHA-256 values are in `outputs/final/make_witness.log` and
`submission.json`; seed copy sha256 `c1d7f1f7cca245fda7fce8397e0e819dcc82f7aa30b4d83e0a3b4f3fd576ffb0`.

## 5. Files

- `scripts/bp_engine.py` — exact constraint/grid utilities, real / complex
  twisted BP, WP, decimation, internal exact verifier, D=4 self-test.
- `scripts/run_bp.py` — CLI driver for one config.
- `scripts/field_probe.py` — field-dynamics probe (no decimation).
- `scripts/make_seed_witness.py`, `scripts/make_witness.py` — witness JSON materialisation.
- `scripts/run_final_A.sh`, `run_final_B.sh`, `run_final_S.sh`, `run_final_C.sh`, `run_final_D.sh` — exact experiment drivers.
- `scripts/summarize.py`, `scripts/diagnostics.py`, `scripts/seed_diag.py`, benchmark scripts.
- `data/d8_M12143_seed.txt` — copy of campaign `seeds/d8_M12143.txt` (relative path for seed runs).
- `outputs/final/` — per-run `*.json` metadata/history, `*.log`, `*_points.npy`, probe JSON/log/FFT-marginal; `outputs/pilot/` early pilot.
- `witnesses/` — 14 materialised `discrete_z7` witnesses (seed + 13 candidates).
- `reports/` — `summary.json`, `results_tables.md`, `diagnostics.json`,
  `all_candidates_verifier.json`, `seed_d8_M12143_verifier.json`.
- `submission.json` — machine-readable summary.

## 6. Honest limits / what is not claimed

- **No baseline beat, no new record, no corridor movement.** d8 threshold is 12721;
  the best verified witness is the seed M=12143; best new candidate is 11553;
  all from-scratch BP/WP outputs are ~6560–6770.
- The BP used is a dense-graph naive-mean-field ("cavity") formulation with
  separable 3^8 neighbourhood sums, not exact tree BP on the factor graph (the
  exact factor graph has 2^8-clique constraints and 5.76M vertices × 256 factors
  per vertex); complex/WP schemes are heuristic relaxations. The decimation is
  greedy in score order and the search is bounded (fixed sweeps/rounds/parameters),
  not exhaustive or an optimality proof.
- The k0=0 lock-in break is demonstrated as a field-level symmetry breaking from
  iteration 0 and a set-level change of basin (disjoint decimated sets, modest
  size differences); it does not translate into competitive packing densities at
  these parameters.
- Random removal of 5% of the seed still leaves the kept 95% dominating the torus
  (no allowed vertex), so from-seed repair must release a spatially coherent slab;
  the three slab-release refills recover only ~66–68% of the released population.
