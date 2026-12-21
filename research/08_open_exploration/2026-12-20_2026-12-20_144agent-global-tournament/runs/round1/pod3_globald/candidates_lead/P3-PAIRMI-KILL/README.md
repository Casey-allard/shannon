# P3-PAIRMI-KILL — 2-point Shearer/entropy margin (kill record)

**Candidate id:** `P3-PAIRMI-KILL` · **Species:** `species1` · **Agent:** `p3-w18` (Pod 3 `pod3_globald`)
**Status:** `killed` (finite-level numerical; not a proof, not a Θ(C₇) bound)
**Gate:** `gate_passed: false` — exactly one failing check: `species1.beats_local_decay.d5`

## What was tested

For the uniform random codeword X on a staged independent-set record code
I ⊂ Z₇^d, this candidate proposes the 2-point Shearer/entropy margin

$$M_d = \min_{I \text{ staged at } d}\; \frac{1}{\binom d2}\sum_{i<j} I(X_i;X_j),\qquad
I(X_i;X_j)=H(X_i)+H(X_j)-H(X_i,X_j)\ \text{(nats)},$$

with all marginals/joints taken from the exact empirical distributions of the stored
codewords. Higher is better; the frozen Species 1 gate asks for M_d > (3/7)^d at
d = 5, 6, 7 (and a finite d = 4 value). The claim under test is honestly framed as a
**kill test**: whether this 2-point pair-marginal entropy statistic can supply a
uniform-scale global-in-d obstruction on the staged record codes.

## Results (finite-level numerical, nats)

| d | staged codes (M) | margin M_d | baseline (3/7)^d | excess | ratio | beats baseline? |
|---|---|---|---|---|---|---|
| 4 | 108 | 0.051226601720 | 0.033735943357 | +0.017490658363 | 1.518458 | yes (advisory only) |
| 5 | 367 | **0.005476436065** | **0.014458261439** | **−0.008981825374** | **0.378776** | **NO — kills candidate** |
| 6 | 1109 | 0.007346234723 | 0.006196397759 | +0.001149836963 | 1.185565 | yes (marginal) |
| 7 | 3670, 3686 | 0.065837459419 | 0.002655599040 | +0.063181860379 | 24.791943 | yes |

Per-code mean / min / max pairwise MI (nats):

| code | d | M | mean | min (pair) | max (pair) |
|---|---|---|---|---|---|
| M108_d4 | 4 | 108 | 0.051226601720 | 0.012045981699 [1,2] | 0.122725621572 [2,3] |
| M367_d5 | 5 | 367 | **0.005476436065** | 0.001561073895 [1,4] | 0.009709261673 [1,3] |
| M1109_d6 | 6 | 1109 | 0.007346234723 | 0.001799580505 [0,1] | 0.025421300310 [1,5] |
| M3670_d7 | 7 | 3670 | 0.072377521876 | 0.000000000000 [0,2] | 1.470808476322 [0,1] |
| M3686_d7 | 7 | 3686 | **0.065837459419** | 0.000170395180 [0,5] | 1.349552319528 [5,6] |

At d = 7 the margin is the min over the two staged codes (M = 3686); d = 6 only
marginally clears its baseline (excess ≈ 1.15×10⁻³), so the profile is non-monotone
and the d = 5 collapse is not rescued by the larger-d values.

## Failing check and smallest falsifying witness

- Check: `species1.beats_local_decay.d5` (observed in `gate_result.json`):
  `margin = 0.005476436064994284`, `baseline_(3/7)^d = 0.014458261438686257`,
  `excess = -0.008981825373691974`, required `> (3/7)^5`.
- Smallest falsifying witness: the d = 5 code **M = 367**, loaded from
  `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt`
  (sha256 `d10f43a2b03eb020…`, 367 unique points, 0 adjacent pairs). Its mean
  pairwise MI is **0.005476436065 nats < (3/7)⁵ = 0.014458261439** — a deficit of
  0.008981825374 nats (ratio 0.378776), so the pair-marginal mutual-information
  structure collapses below the local-conditioning baseline at d = 5.

## What is proved / numerical / killed

- **Proved:** nothing. All numbers are finite-level numerical evaluations on five
  staged record codes; no all-d inequality is proved and no Θ(C₇) statement follows.
- **Numerical:** the table above, computed in 0.13 s by the standalone
  `evaluate.py` (stdlib only). The worker companion `workers_lead/p3-w18/script.py`
  also records the exact 7×7 per-pair matrices, min/max pair, and a 0-conflict
  independence audit (FFT autocorrelation, all five codes independent).
- **Killed:** the 2-point Shearer/entropy mechanism as a uniform-scale Obstruction —
  it fails the frozen gate at d = 5 (witness M = 367 above). d = 6 passes only
  marginally, and the huge d = 7 mean is driven by a few strongly correlated
  coordinate pairs (max pair MI ≈ 1.47 nats with other pairs at ~0), not by a
  uniform pair-marginal lower bound.

## Reproduce

```bash
cd .../runs/round1/pod3_globald/candidates_lead/P3-PAIRMI-KILL
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error evaluate.py
# from runs/round1/pod3_globald:
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-PAIRMI-KILL
# -> evaluator exit 0, 0.33 s; gate exit 2, passed false, failed_checks [species1.beats_local_decay.d5]
```

## Files

- `manifest.json` — Species 1 manifest (kill-test claim, definitions, novelty attestation).
- `evaluate.py` — standalone evaluator, prints only the species1 JSON object.
- `output.json` — captured evaluator stdout.
- `gate_result.json` — frozen verifier result (`passed: false`).
- `submission.json` — machine-readable kill record.
- Worker diagnostics: `../../workers_lead/p3-w18/` (`script.py`, `output.json`,
  `prior_art.py`, `prior_art_queries.json`, `submission.json`, `README.md`).

## Prior-art / novelty note

Closest closed buckets: **7** (entropic channel-capacity / induced-subgraph-cover
Shannon–ZY–Ingleton LP, rate ≥ 3.5), **18** (multi-mode Bohr-bias SDP blocked on an
inverse theorem), **19** (2^d-cube hole counting, asymptotically (2ϑ/7)^d → 0).
This candidate is none of these: it is a coordinate-marginal 2-point mutual
information statistic on the stored record codes, and it is retained as a **kill
record**, not a capacity/SDP/packing bound. Prior-art searches were run against
`memory/ARCHIVE_INDEX.sqlite` (FTS5, read-only) because `scripts/archive_search.py`
hardcodes `/home/callard/shannon`; queries and hit counts are in
`../../workers_lead/p3-w18/prior_art_queries.json` (e.g. `mutual information` → 49
hits, `Shearer` → 429, `pairwise mutual` → 45, `pairwise mutual information` → 0;
the FI-4 / Shearer–Marton hits in `c7_discovery_lab` concern fractional-cover
block-Marton channel bounds, not this coordinate-marginal diagnostic).
