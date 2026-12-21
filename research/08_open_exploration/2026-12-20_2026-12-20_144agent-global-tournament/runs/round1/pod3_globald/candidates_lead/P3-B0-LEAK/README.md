# P3-B0-LEAK — non-principal $B_0$-leakage diagnostic (Species 1, numerical)

- **Worker:** `p3-w16` (Pod 3 / `pod3_globald`)
- **Candidate directory:** `runs/round1/pod3_globald/candidates_lead/P3-B0-LEAK/`
- **Status:** `numerical` (float64 FFT; not a proof, not a $\Theta(C_7)$ bound)
- **Gate:** **PASSED** — `gate_passed: true`, 20/20 checks, `failed_checks: []`; evaluator exit 0 in 1.01 s inside the gate (harness run 1.82 s), limit 60 s.

## What is computed

For $I \subset \mathbb{Z}_7^d$ the indicator of a stored record independent set of $C_7^{\boxtimes d}$, with unnormalised Fourier transform
$\hat x(\chi) = \sum_{v \in I} e^{-2\pi i\,\chi\cdot v/7}$, let
$B_0 = \{0,\pm1,\pm2\}^d = \{0,1,2,5,6\}^d \subset \mathbb{Z}_7^d$ (per-coordinate complement $\{3,4\}=\{\pm3\}$) and define the **non-principal $B_0$-leakage fraction**

$$L_d(I) \;=\; \frac{\sum_{\chi \in B_0,\ \chi \neq 0} |\hat x(\chi)|^2}{\sum_{\chi \neq 0} |\hat x(\chi)|^2}\ \in [0,1].$$

The certified finite-level margin is the **minimum over the staged record codes at dimension $d$**:
$m_d = \min_{I \in \mathcal{R}_d} L_d(I)$ with
$\mathcal{R}_4=\{M108\}$, $\mathcal{R}_5=\{M367\}$, $\mathcal{R}_6=\{M1109\}$, $\mathcal{R}_7=\{M3670, M3686\}$.
`metric_name = nonprincipal_b0_leakage_fraction`, `direction = higher_is_better`.

Everything is computed over all $7^d$ Fourier coordinates from the stored coordinate files. The denominator is exact by Parseval, $7^d M - M^2$; the numerator is a float64 FFT sum, independently cross-checked by the autocorrelation-kernel identity $\sum_{\chi\in B_0}|\hat x(\chi)|^2 = \sum_e r(e)\prod_j K(e_j)$ with $K(t)=1+2\cos(2\pi t/7)+2\cos(4\pi t/7)$.

## Certified finite-level values

| $d$ | staged record(s) | $M$ | leakage per record | margin $m_d$ (min) | baseline $(3/7)^d$ | $m_d/(3/7)^d$ | excess $m_d-(3/7)^d$ | heuristic $(5/7)^d$ |
|---:|---|---:|---|---:|---:|---:|---:|---:|
| 4 | M108 | 108 | 0.06928633812335198 | **0.06928633812335198** | 0.033735943356934604 | 2.0538× | +0.03555039476641738 | 0.2603082049146189 |
| 5 | M367 | 367 | 0.05992911788323715 | **0.05992911788323715** | 0.014458261438686257 | 4.1450× | +0.045470856444550886 | 0.18593443208187066 |
| 6 | M1109 | 1109 | 0.03868881731864768 | **0.03868881731864768** | 0.0061963977594369675 | 6.2438× | +0.032492419559210714 | 0.13281030862990761 |
| 7 | M3670 | 3670 | 0.01750910457513196 | **0.01750910457513196** | 0.0026555990397587 | 6.5933× | +0.01485350553537326 | 0.09486450616421974 |
| 7 | M3686 | 3686 | 0.02046061213721682 | (not selected; min is M3670) | 0.0026555990397587 | 7.7047× | +0.01780501309745812 | 0.09486450616421974 |

`values` emitted by the evaluator: `d4 = 0.06928633812335198`, `d5 = 0.05992911788323715`, `d6 = 0.03868881731864768`, `d7 = 0.01750910457513196`. The $d=7$ minimum is attained by **M3670**, not M3686.

**Normalisation note.** `lib/seed_io.py::canonical_stats` reports `b0_nonprincipal_mass_fraction` normalised by the *total* Parseval mass (including the principal mode): 0.06616975, 0.05862050, 0.03832412, 0.01743108, 0.02036903 for M108, M367, M1109, M3670, M3686. This candidate instead divides by the non-principal mass $\sum_{\chi\neq0}|\hat x|^2$ as assigned, giving the values above. The two differ only by the factor $1-\text{principal\_mass\_fraction}$; the expected ranges in the assignment (~0.069, ~0.060, ~0.039, ~0.0175–0.0205) correspond to this non-principal normalisation.

**Audits recorded in `output.json`** (for every one of the five record codes):
`independent_adjacent_pairs = 0` (exact-integer autocorrelation from $|\hat x|^2$ inverse FFT; max rounding deviation ≤ 2.3e-12), `parseval_total_rel_residual = 0.0`, `nonprincipal_mass_rel_residual = 0.0`, and `numerator_crosscheck_rel_residual ≤ 1.91e-15`.

## Gate result

`checks/verify_candidate.py` (gate version `2026-12-20-v1`) reports `passed: true` with all 20 checks true, including:

- `species1.beats_local_decay.d5`: 0.0599291179 > 0.0144582614 — **PASS** (excess +0.0454708564)
- `species1.beats_local_decay.d6`: 0.0386888173 > 0.0061963978 — **PASS** (excess +0.0324924196)
- `species1.beats_local_decay.d7`: 0.0175091046 > 0.0026555990 — **PASS** (excess +0.0148535055)
- `d4` is required finite (0.0692863381) and also exceeds $(3/7)^4$ (advisory).

## What this is and is NOT

- This is a **finite-level Fourier leakage diagnostic** on the five staged record codes. It is directly adjacent to **Bucket 22**'s $B_0$-leakage observation (`exp122`–`exp123`: "actual d=4..7 codes still use 1.75–2.05% B_0 mass", macroscopic $B_0$ leakage decaying heuristically as $(5/7)^d$) and to **Bucket 18**'s full-rank heavy-mode analysis.
- It **breaks no closed-bucket assumption** and is **not a new obstruction**. It is packaged only because the roster requires a Species 1 candidate with a certified higher-is-better margin; it must **not** be quoted as a $\Theta(C_7)$ bound, an upper-bound mechanism, or evidence that any obstruction was overcome.
- It passes the numeric $(3/7)^d$ gate precisely because the measured leakage decays **slower** than the local-conditioning baseline: per-step ratios are $0.865$, $0.646$, $0.453$ versus $(3/7)\approx 0.429$, and $m_d/(3/7)^d$ grows $2.05\to4.14\to6.24\to6.59$. This slow decay is consistent with a macroscopic $(5/7)$-type heuristic, not with a new global certificate.
- Values are **numerical** float64 computations, not exact-arithmetic or interval-certified bounds; the audits above only check the floating computation and independence.

## Files

- `manifest.json` — Species 1 manifest (`candidate_id: P3-B0-LEAK`, `species: species1`, `source: {pod: pod3_globald, agent: p3-w16}`, novelty attestation with closest buckets `[22, 18]`).
- `evaluate.py` — standalone evaluator (no imports from `lib/`); prints only the Species 1 JSON object; reads the five seed files below; runtime ≈1.0–1.8 s.
- `output.json` — exact captured evaluator stdout (per-record diagnostics, min selection, caveat).
- `gate_result.json` — frozen verifier output (`passed: true`).
- `submission.json` — evidence-contract record (`is_candidate: true`, `gate_passed: true`, `status: numerical`).
- `README.md` — this file.

Worker copy: `runs/round1/pod3_globald/workers_lead/p3-w16/` (`script.py` = same evaluator, `output.json` byte-identical to candidate `output.json`, `submission.json`, `README.md`).

Input seed files read (repo-relative):
`research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt`,
`.../seed_d5_367.txt`, `.../seed_d6_1109.txt`, `.../seed_d7_3686.txt`,
`research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json`.
None were modified.

Reproduce (from repo root):

```
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-B0-LEAK
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error candidates_lead/P3-B0-LEAK/evaluate.py
```

## Prior-art search record

`scripts/archive_search.py` could not execute on this macOS checkout (it hard-codes a `/home/callard/shannon/.agents/state` path). The repository FTS5 index `memory/ARCHIVE_INDEX.sqlite` was therefore queried read-only directly over `chunks_fts` with these terms:

`B_0 leakage Fourier Bohr`; `Bohr AND leakage`; `B_0 AND leakage`; `nonprincipal AND B_0`; `exp122`; `exp123`; `B_0 AND "mass fraction"`; `three-point correlation autocorrelation Z_7^d independent set`; `Fourier AND independent set AND record`.

Relevant hits: `MASTER_OBSTRUCTION_MAP_2026-12-20.md` Bucket 22 (`exp122`–`exp123`, "Naive 3-Point S_3-Efficiency & Macroscopic B_0-Leakage"), `lib/seed_io.py` (B_0 definition and `b0_nonprincipal_mass_fraction`), and Bucket 18 Bohr-mode entries. No prior claim of a new obstruction from this margin was found (and none is made here).

## Falsifier

Re-run `evaluate.py` / `gate_harness.py` from the stored seeds. The diagnostic claim is falsified if (i) any staged record has a non-zero adjacent-pair count or fails the Parseval/cross-check audits, (ii) any recomputed $m_d$ disagrees with the values above beyond float64 FFT tolerance, or (iii) any $m_d$ for $d=5,6,7$ falls to or below $(3/7)^d$ (current excesses are +0.04547, +0.03249, +0.01485). The stated non-claim (that this is not a new obstruction or $\Theta$ bound) cannot be falsified numerically; it is a scope statement.
