# p3-w18 — Round-2 T-4: genuine all-d theorem attempt (entropy + global Fourier/clique)

**Workstream:** `t4_globald` (ORD-8, tree c5f2cc0dd3e255de) · **Agent:** p3-w18 · **Pod:** pod3_globald
**Status:** `numerical` — **all-d target inequality NOT proved**; only elementary
`M ≤ (7/2)^d` is proved. Intermediate entropy/Fourier shortcuts are **killed with exact
falsifiers**. A numerical-only candidate `T4-ENTROPY-FOURIER` formally passes the live
Species-1 gate (21/21 checks, 0.078 s).

## Files (all inside `runs/round2/t4_globald/contrib/p3-w18/`)

| file | content |
|---|---|
| `theorem_attempt.md` | complete theorem statement T4.1, proved lemmas L1–L6 with proofs, attempted proof chain, exact gap, falsifiers, LP no-go table, corrected-benchmark table |
| `script.py` | runnable: loads corrected benchmark, exact independence audit, entropy diagnostics, exact Fourier identities, LP no-go table → writes `output.json` (~4 s) |
| `output.json` | exact captured output of `script.py` |
| `prior_art.py` → `prior_art_queries.json` | 12 read-only FTS5 queries against `memory/ARCHIVE_INDEX.sqlite` |
| `candidates/T4-ENTROPY-FOURIER/` | `manifest.json`, standalone `evaluate.py`, `output.json`, `gate_result.json` (live gate v7 → `passed: true`, 21/21 checks), `README.md`, `submission.json` |
| `submission.json` | machine-readable contribution record |

## Theorem attempt in one paragraph

**Target T4.1 (open):** `∃ρ<ϑ(C₇)` with `|I| ≤ ρ^d` for every independent set
`I ⊆ C₇^{⊠d}`. With `X` uniform on `I`, `δ_d(I) = log 7 − (1/d)log|I|` and the genuine
all-d quantity `m_d(I) = δ_d(I) − log 2 = log(7/2) − (1/d)log|I|`, this is equivalent to a
uniform lower bound `m_d(I) > log(7/(2ϑ)) = 0.053501080915309696` for all `d,I`.
**Proved all-d (L1):** `m_d(I) ≥ 0`, i.e. `M ≤ (7/2)^d`, via the `2^d`-clique packing
`y = 1_{0,1}^d * x ∈ {0,1}` / clique Parseval identity with `W(χ)=∏(2+2cos(2πχ_j/7)) ≥ 0`.
Also proved: exact window identity `Σ_{e∈{0,±1}^d} r(e) = M` ⟺ `Σ_χ m(χ)K(χ)=7^d M` (L2);
sign/odd decomposition `N_odd − N_even+ = 3^d M² − 7^dM` (L3); fiber bound
`H(X_i|X_{−i}) ≤ log3` (L4); clique slice inequalities `N_i(t)+N_i(t+1) ≤ (7/2)^{d−1}` (L5);
Shearer/subadditivity (L6). **No proof of the target was found.**

## Exact gaps / falsifiers

1. **Entropy shortcut (a) killed:** `H(X) ≤ ½Σ_i H(X_i)` would imply `M ≤ 7^{d/2}`; the
   d=5 code `M=367` gives `H(X)=5.905361848055` vs `½ΣH(X_i)=4.862945347217` (deficit
   1.042416500838 nats; `7^{2.5}=129.64 < 367`). False.
2. **2-point Shearer/entropy margin (b) killed:** d=5 `M=367` mean pairwise MI
   0.005476436065 nats `< (3/7)^5 = 0.014458261439` (round-1 `P3-PAIRMI-KILL`, gate v5
   failed at `species1.beats_local_decay.d5`).
3. **Fourier second-moment route saturated at 7/2:** the exact symmetry-reduced LP over
   *all* spectral measures `0 ≤ m(χ) ≤ M²`, `m(0)=M²` satisfying the three exact global
   identities `Σm=7^dM`, `ΣmK=7^dM`, `ΣmW=7^d·2^dM` has optimum `M_LP(d)` with rate
   `3.317667, 3.385434, 3.421364, 3.465133, 3.496713, 3.497371, 3.498145, 3.499211`
   for d=2..9 (`M_LP/(7/2)^d → 1`, `M_LP/ϑ^d` grows to 1.62 at d=9). So the three exact
   Fourier/clique identities + amplitude bound cannot imply `ρ<ϑ`; at d=7 they still
   admit `M ≤ 6400.17` vs `3.30^7 ≈ 4262`.
4. **Missing step:** coupling the forced negative-`K` mass (L3) and the 0/1 integrality
   of `x`/`y` to an entropy deficit beyond `log 2`; the identities constrain only second
   moments and the LP extremal measures need not be realizable by 0/1 vectors.
   Target T4.1 itself has no counterexample (it is the open `Θ(C₇)<ϑ(C₇)` question).

## Corrected-benchmark numerical evaluation (finite-level only)

All five records re-audited here: unique points, **0 adjacent pairs**. d6 is the corrected
`M=1118` (`runs/round1/pod4_witness/data/d6_stage25_1118.txt`, sha256 `44dc8835…`).

| code | d | M | rate | `δ_d` | `m_d` (clique slack) | target gap | mean pair MI | `U_pair` | Shearer slack/coord |
|---|---|---|---|---|---|---|---|---|---|
| M108_d4 | 4 | 108 | 3.223709795 | 0.775377342274 | 0.082230161714 | +0.028729080799 | 0.051226601720 | 7.676742 | 0.748653 |
| M367_d5 | 5 | 367 | 3.257865967 | 0.764837779444 | 0.071690598884 | +0.018189517969 | 0.005476436065 | 9.712200 | 0.761368 |
| M1118_d6 | 6 | 1118 | 3.221614965 | 0.776027373436 | 0.082880192876 | +0.029379111961 | 0.020887352 | 11.582049 | 0.760459 |
| M3670_d7 | 7 | 3670 | 3.230263939 | 0.773346300334 | 0.080199119774 | +0.026698038859 | 0.072377522 | 13.245815 | 0.719695 |
| M3686_d7 | 7 | 3686 | 3.232272032 | 0.772724843594 | 0.079577663034 | +0.026076582119 | 0.065837459 | 13.285032 | 0.724676 |

Per-dimension margin `m_d = min over codes at d`: **d4 0.082230161714, d5 0.071690598884,
d6 0.082880192876, d7 0.079577663034**; gate baselines `(3/7)^d` = 0.033735943357,
0.014458261439, 0.006196397759, 0.002655599040. All pass numerically; values are
finite-level facts on five records, **not** an all-d proof.

Exact global Fourier identities pass to machine precision on all five records
(Parseval / window / clique-Parseval ratios = 1; signed-decomposition relative residuals
≤ 1.3e−15). Non-principal b-shell fractions (b=0..4): d4 `[.06929,.63424,.24134,.05220,
.00294]`, d5 `[.05993,.53565,.30116,.07925,.01448]`, d6 `[.04590,.37207,.34655,.17100,
.05078]`, d7(3670) `[.01751,.20049,.45723,.23961,.06372]`, d7(3686) `[.02046,.24186,
.42512,.22670,.06322]`; `max_{χ≠0}|x̂|/M` = 0.684613, 0.674063, 0.643811, 0.740581,
0.692482.

## Candidate `T4-ENTROPY-FOURIER`

- Metric: `entropy_clique_slack_per_coordinate` `m_d(I) = log(7/2) − (1/d)log|I|`,
  direction `higher_is_better`, units nats/coord; margin = min over corrected-benchmark
  records at d.
- Values: d4 0.0822301617136, d5 0.0716905988845, d6 0.0828801928762,
  d7 0.0795776630340.
- Frozen gate: **passed true**, `failed_checks: []`, 21/21 checks, evaluator exit 0,
  runtime 0.078 s. Note: the live `checks/verify_candidate.py` at run time reports
  `gate_version "2026-12-20-v7"` (sha256 `428ac551…`, updated 19:17 during Round 2),
  although the assignment text says v6; the candidate also satisfies the v6 Species-1
  inequalities (same formulas verified by hand against the v6 text read at 19:15).
- **Honest labels:** `proof_status = numerical only`; all-d target unproved; the proven
  all-d lower bound is merely `m_d ≥ 0`; `m_d` is the round-1 `P3-SIZE-ENTROPY` volume
  deficit minus `log 2` (same scalar information on records, now on the corrected
  benchmark) and is **not** a new obstruction bound or a Θ(C₇) bound.

## Reproduce

```bash
cd runs/round2/t4_globald/contrib/p3-w18
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py        # ~4 s
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error prior_art.py
cd candidates/T4-ENTROPY-FOURIER
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error evaluate.py > output.json
# from campaign root:
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
  --manifest runs/round2/t4_globald/contrib/p3-w18/candidates/T4-ENTROPY-FOURIER/manifest.json \
  --json-out runs/round2/t4_globald/contrib/p3-w18/candidates/T4-ENTROPY-FOURIER/gate_result.json
```

## Prior art

`scripts/archive_search.py` fails in this checkout (hardcodes `/home/callard/shannon`), so
`memory/ARCHIVE_INDEX.sqlite` FTS5 was queried read-only: `Shearer` 429, `mutual
information` 49, `entropy AND clique AND Fourier` 84, `clique AND packing AND independent
set` 185, `fractional clique cover` 400, `Parseval AND autocorrelation` 21, `Bregman` 20,
`strong product AND entropy` 70, `window identity Fourier independent set` 47,
`autocorrelation AND independent set` 59, `clique AND Boolean AND Fourier` 90,
`"local-conditioning"` 14. Closest closed buckets: **7** (entropic channel capacity /
induced-subgraph covers), **19** (2^d-cube hole counting), **21** (pure g-Parseval
water-filling). This attempt is none of those: it is the elementary clique-packing bound
re-proved via the clique Parseval identity, plus a failed attempt to strengthen it via
the window identity/entropy; no new bound is claimed.
