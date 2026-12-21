# p3-w04 — P3-BOHR-LINF finite-level Fourier L-infinity bias margin

## Assignment result

Worker `p3-w04` of Pod 3 (`pod3_globald`), redirected per roster update to write only in
`workers_lead/p3-w04/` and `candidates_lead/P3-BOHR-LINF/`. Status: **numerical**
(finite-level only). Candidate `P3-BOHR-LINF` (`species1`) **passed** the frozen gate:
`gate_passed = true`, `failed_checks = []`, gate version `2026-12-20-v2`, gate exit
code 0, evaluator exit code 0, measured evaluator runtime 2.292427 s (< 60 s).

## Metric

For a staged independent-set record `I subset Z_7^d` with `M = |I|` and 0/1 indicator
`x = 1_I` on all `7^d` vertices, let `xhat(chi) = sum_{v in I} exp(-2*pi*i*(chi.v)/7)`
be the unnormalised DFT over all `7^d` characters. The global non-principal Fourier
L-infinity bias (dimensionless, in `[0,1]`) is

```
B_d(I) = max_{chi != 0} |xhat(chi)| / M
```

and the margin is the dimension-wise minimum over the staged records at that dimension:
`m_d = min_{I at d} B_d(I)`. Direction: **higher_is_better**.

## Per-code table (recomputed by `script.py`, captured in `output.json`)

| code | d | M | independent (adjacent pairs) | max non-principal abs xhat / M | argmax freq |
|---|---|---|---|---|---|
| M108_d4 (txt seed_d4_108.txt) | 4 | 108 | yes (0) | 0.6846130347527161 | [0, 1, 6, 3] |
| M367_d5 (txt seed_d5_367.txt) | 5 | 367 | yes (0) | 0.6740633834483571 | [0, 1, 3, 6, 1] |
| M1109_d6 (txt seed_d6_1109.txt) | 6 | 1109 | yes (0) | 0.6791843032152293 | [0, 0, 0, 0, 0, 3] |
| M3670_d7 (json d7_seed_3670_chiral.json) | 7 | 3670 | yes (0) | 0.7405813207414514 | [3, 6, 0, 0, 0, 0, 0] |
| M3686_d7 (txt seed_d7_3686.txt) | 7 | 3686 | yes (0) | 0.6924822313683227 | [0, 0, 0, 0, 0, 1, 3] |

Parseval relative residual was `0.0` for every code; the largest rounding residual in
the autocorrelation integer audit was `2.27e-12` (well below the `1e-6` guard). Seed
paths and sha256 digests are recorded in `output.json`.

## Gate values vs local-conditioning decay

| d | m_d | (3/7)^d | excess | ratio |
|---|---|---|---|---|
| 4 | 0.6846130347527161 | 0.033735943356934604 | 0.6508770913957814 | 20.2933 |
| 5 | 0.6740633834483571 | 0.014458261438686257 | 0.6596051220096709 | 46.6213 |
| 6 | 0.6791843032152293 | 0.0061963977594369675 | 0.6729879054557923 | 109.6095 |
| 7 | 0.6924822313683227 | 0.0026555990397587 | 0.689826632328564 | 260.7631 |

d=5,6,7 each strictly beat `(3/7)^d`, so all formal gate checks pass (d=4 is advisory).

## Prior-art search record

Queries run with `rg -n -i` over `research/` with `--glob '!**/runs/round1/pod*'`:
`Bohr bias`, `Bohr set bias`, `max.*xhat.*over.*M`, `max_nonprincipal_abs_xhat`,
`max_nonprincipal`, `Fourier L-infinity`, `bohr_linf`, `L-infinity Fourier bias`,
`Bohr-bias drop`, `full-grid Fourier`, `heavy-mode`, `exp111`,
`bohr.?bias|vartheta_\{?\\?text\{?bias|theta_bias`.

Hits: only the obstruction map's Buckets **17** (single-kernel L^{2q} Holder and
codim-1 Bohr theta_bias SDP, exp109-exp110), **18** (multi-mode Bohr-set dichotomy and
record-code heavy-mode/Bohr statistics, exp111-exp113), and **3** (Hilbert/PSD/Lovasz)
are adjacent. No prior packaged metric `bohr_linf_bias_margin` or full-grid
`max_{chi != 0} |xhat(chi)|/M` dimension-minimum table was found. The closest prior
numbers are exp111's per-code record statistics cited in the map; this candidate's
distinct content is the standalone, all-`7^d`-character L-infinity bias definition
with min-over-codes aggregation and an exact autocorrelation independence audit. It
is not a codim-1 Bohr SDP / l2 relaxation and does not use any closed-bucket
obstruction.

## What is finite-only / non-proof

- These are measured values on five fixed finite-level record codes (`d=4..7`).
  They are **finite/numerical**, not an all-d theorem and not a proof.
- The margin is a structural diagnostic of the Bohr-bias branch; it is not an
  inequality for all independent sets at size `(vartheta - eps)^d`.
- **Passing the gate is not an upper bound.** It does not establish any bound on
  `Theta(C_7)` or `alpha(C_7^{\boxtimes d})` and does not move the certified corridor
  (`3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` unchanged).
- Gate passing only marks the candidate eligible for adversarial verification by Pod 6.

## Falsifier

Recompute `B_d(I)` directly from the stored seed coordinate files with an independent
FFT. Any code with a nonzero adjacent-pair count in `{0,+1,-1}^d`, any disagreement
with the reported per-code values beyond `1e-12`, or any of `m_5, m_6, m_7 <= (3/7)^d`
refutes the finite-level claim and gate result.

## Files (all under `runs/round1/pod3_globald/`)

- `workers_lead/p3-w04/script.py` — independent recalculation: per-code table, argmax non-principal frequencies, sha256 inputs, baselines, ratios.
- `workers_lead/p3-w04/output.json` — captured stdout of `script.py`.
- `workers_lead/p3-w04/submission.json` — evidence-contract submission (`is_candidate: true`, `gate_passed: true`, `status: "numerical"`).
- `workers_lead/p3-w04/README.md` — this file.
- `candidates_lead/P3-BOHR-LINF/manifest.json` — Species-1 manifest.
- `candidates_lead/P3-BOHR-LINF/evaluate.py` — standalone evaluator (walks up to `lakefile.toml`).
- `candidates_lead/P3-BOHR-LINF/output.json` — exact evaluator stdout.
- `candidates_lead/P3-BOHR-LINF/gate_result.json` — frozen gate output (`passed: true`).
- `candidates_lead/P3-BOHR-LINF/README.md` — candidate short README.
