# p3-w16 — P3-B0-LEAK worker copy (Species 1, numerical)

- **Worker:** `p3-w16` (Pod 3 / `pod3_globald`)
- **Worker directory:** `runs/round1/pod3_globald/workers_lead/p3-w16/`
- **Packaged candidate:** `runs/round1/pod3_globald/candidates_lead/P3-B0-LEAK/` (canonical manifest/evaluate/output/gate_result)
- **Status:** `numerical` (float64 FFT; not a proof, not a $\Theta(C_7)$ bound)
- **Gate:** **PASSED** — `gate_passed: true`, 20/20 checks, `failed_checks: []`; evaluator exit 0 in 1.01 s inside the gate (harness run 1.82 s), limit 60 s.

## Assignment and object

Certified margin = for each $d$, the **minimum over staged record codes at $d$** (d4 M108; d5 M367; d6 M1109; d7 M3670 and M3686) of the non-principal $B_0$-leakage fraction.

For $I\subset\mathbb{Z}_7^d$ the indicator of a stored record independent set of $C_7^{\boxtimes d}$, with $\hat x(\chi)=\sum_{v\in I}e^{-2\pi i\,\chi\cdot v/7}$ and $B_0=\{0,\pm1,\pm2\}^d=\{0,1,2,5,6\}^d$ (complement per coordinate $\{3,4\}=\{\pm3\}$),

$$L_d(I)=\frac{\sum_{\chi\in B_0,\ \chi\neq0}|\hat x(\chi)|^2}{\sum_{\chi\neq0}|\hat x(\chi)|^2},\qquad m_d=\min_{I\in\mathcal{R}_d}L_d(I).$$

`metric_name = nonprincipal_b0_leakage_fraction`, `direction = higher_is_better`. Denominator exact by Parseval: $7^d M-M^2$; numerator from the full $7^d$-point FFT, cross-checked by the autocorrelation-kernel identity (relative residuals ≤ 1.91e-15).

## Values (exact captured evaluator floats)

| $d$ | staged record(s) | $M$ | leakage per record | margin $m_d$ (min) | baseline $(3/7)^d$ | $m_d/(3/7)^d$ | excess |
|---:|---|---:|---|---:|---:|---:|---:|
| 4 | M108 | 108 | 0.06928633812335198 | **0.06928633812335198** | 0.033735943356934604 | 2.0538× | +0.03555039476641738 |
| 5 | M367 | 367 | 0.05992911788323715 | **0.05992911788323715** | 0.014458261438686257 | 4.1450× | +0.045470856444550886 |
| 6 | M1109 | 1109 | 0.03868881731864768 | **0.03868881731864768** | 0.0061963977594369675 | 6.2438× | +0.032492419559210714 |
| 7 | M3670 | 3670 | 0.01750910457513196 | **0.01750910457513196** | 0.0026555990397587 | 6.5933× | +0.01485350553537326 |
| 7 | M3686 | 3686 | 0.02046061213721682 | (not selected) | 0.0026555990397587 | 7.7047× | +0.01780501309745812 |

d=7 minimum is attained by **M3670**. Heuristic $(5/7)^d$ values: 0.2603082 (d4), 0.1859344 (d5), 0.1328103 (d6), 0.0948645 (d7).

**Normalisation note.** `lib/seed_io.py::canonical_stats`'s `b0_nonprincipal_mass_fraction` is normalised by total Parseval mass (0.06616975, 0.05862050, 0.03832412, 0.01743108, 0.02036903); this candidate divides by the non-principal mass as assigned (values above), differing only by $1-\text{principal\_mass\_fraction}$.

**Audits** (all five record codes, in `output.json`): `independent_adjacent_pairs = 0`, `parseval_total_rel_residual = 0.0`, `nonprincipal_mass_rel_residual = 0.0`, `numerator_crosscheck_rel_residual ≤ 1.91e-15`, autocorrelation rounding deviation ≤ 2.3e-12.

## Gate

`passed: true`; d5/d6/d7 checks all true against $(3/7)^d$ with excesses +0.0454708564, +0.0324924196, +0.0148535055. d4 (0.0692863381 > 0.0337359434) is finite and above baseline.

## Honest scope (must not be over-read)

- This is a **finite-level Fourier leakage diagnostic** adjacent to **Bucket 22**'s $B_0$-leakage observation (`exp122`–`exp123`) and Bucket 18's heavy-mode analysis. It breaks no closed-bucket assumption, is **not a new obstruction**, and must **not** be quoted as a $\Theta(C_7)$ bound.
- It passes only because its empirical decay is slower than the local-conditioning baseline $(3/7)^d$ (per-step ratios 0.865, 0.646, 0.453 vs 0.429; $m_d/(3/7)^d$ grows 2.05→4.14→6.24→6.59), roughly consistent with a $(5/7)$-type heuristic. No all-$d$ theorem is proved.
- Values are numerical float64, not exact arithmetic.

## Files here and in the candidate directory

Here: `script.py` (self-contained evaluator, same code as candidate `evaluate.py`), `output.json` (byte-identical to candidate `output.json`), `submission.json`, `README.md`.
Candidate (`../candidates_lead/P3-B0-LEAK/` relative to pod root): `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`, `submission.json`, `README.md`.

Input seeds (repo-relative, read-only, unmodified):
`research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt`, `seed_d5_367.txt`, `seed_d6_1109.txt`, `seed_d7_3686.txt`;
`research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json`.

Reproduce (from repo root):

```
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-B0-LEAK
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error workers_lead/p3-w16/script.py
```

## Prior-art queries (recorded)

`scripts/archive_search.py` failed on this macOS checkout (hard-coded `/home/callard/shannon/.agents/state`); `memory/ARCHIVE_INDEX.sqlite` (`chunks_fts`) was queried read-only directly with:
`B_0 leakage Fourier Bohr`; `Bohr AND leakage`; `B_0 AND leakage`; `nonprincipal AND B_0`; `exp122`; `exp123`; `B_0 AND "mass fraction"`; `three-point correlation autocorrelation Z_7^d independent set`; `Fourier AND independent set AND record`.
Hits: MASTER_OBSTRUCTION_MAP Bucket 22 ($B_0$-leakage, exp122–exp123), Bucket 18 (Bohr modes), `lib/seed_io.py` ($B_0$ definition and mass fraction).

## Falsifier

Re-run `script.py`/`evaluate.py`/`gate_harness.py` from the stored seeds: falsified if any staged record has adjacent pairs ≠ 0, fails the Parseval/cross-check audits, disagrees with the values above beyond float64 tolerance, or if any $m_d$ for $d=5,6,7$ is ≤ $(3/7)^d$.
