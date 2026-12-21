# p3-w08 — global clique/Fourier balance identity (intended Species-1 kill)

**Worker:** p3-w08 (Pod 3, `pod3_globald`). **Candidate:** `P3-CLIQUE-BALANCE` (in `../../candidates_lead/P3-CLIQUE-BALANCE/`).
**Status:** `killed` — frozen Species-1 gate returns `passed: false`, failing `species1.beats_local_decay.d5`, `.d6`, `.d7` as intended.
**Evidence label:** finite-level numerical verification (d=4,5,6,7) of an exact elementary identity; **no Θ(C₇) bound is claimed**.

## What is proved (elementary written proof)

For any independent set $I\subseteq\mathbb{Z}_7^d$ of $C_7^{\boxtimes d}$ with $M=|I|$, set $B=\{0,\pm1\}^d$, $r(e)=\#\{(a,b)\in I^2:a-b=e\}$, and $\hat x(\chi)=\sum_{a\in I}e^{-2\pi i\chi\cdot a/7}$. Then $r(0)=M$, $r(e)=0$ for $e\in B\setminus\{0\}$, so $\sum_{e\in B}r(e)=M$. Fourier inversion with
$k(\chi)=\prod_j(1+2\cos(2\pi\chi_j/7))$ ($k(0)=3^d$) gives
$$\frac1{7^d}\sum_\chi|\hat x(\chi)|^2k(\chi)=M,\qquad \sum_{\chi\ne0}|\hat x(\chi)|^2k(\chi)=7^dM-3^dM^2.$$
The normalized higher-is-better balance defect margin is
$$\mu_d(I)=\frac{3^dM^2-7^dM}{7^dM^2}=-\frac{\sum_{\chi\ne0}|\hat x(\chi)|^2k(\chi)}{7^dM^2}=\left(\frac37\right)^d-\frac1M.$$
It is strictly below the local-conditioning decay $(3/7)^d$ for every finite nonempty independent set, because $1/M>0$. Hence the exact clique-coupled Fourier balance alone cannot beat $(3/7)^d$ asymptotically; the mechanism is killed.

## What is only numerical (finite-level, d=4..7)

Full $7^d$ FFTs on the five stored canonical record codes; all codes verified unique, in range, independent (rounded autocorrelation on $B$ gives 0 adjacent pairs).

| code | d | M | identity residual (lhs−M) | max off-diag $\|r(e)\|,e\in B$ | $\mu_d$ | exact $\mu_d$ | baseline | excess |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| M108_d4 | 4 | 108 | 4.263e-14 | 6.69e-15 | 0.024476684097675352 | 6347/259308 | 0.03373594335693461 | −0.009259259259259259 |
| M367_d5 | 5 | 367 | 7.958e-13 | 2.61e-14 | 0.011733465798359287 | 72374/6168169 | 0.014458261438686261 | −0.0027247956403269754 |
| M1109_d6 | 6 | 1109 | 3.183e-12 | 3.86e-14 | 0.005294684504252118 | 690812/130472741 | 0.006196397759436969 | −0.0009017132551848512 |
| M3670_d7 | 7 | 3670 | −2.274e-12 | 3.69e-13 | 0.0023831194757260037 | 7202747/3022402810 | 0.002655599039758701 | −0.00027247956403269756 |
| M3686_d7 | 7 | 3686 | 8.185e-12 | 1.83e-13 | 0.0023843022410609256 | 7237739/3035579498 | 0.002655599039758701 | −0.00027129679869777537 |

Summary: max absolute identity residual $8.19\times10^{-12}$; max $|\sum_{e\in B}r(e)-M|$ $1.32\times10^{-11}$; max rounding residual $2.27\times10^{-12}$; max $|\mu_d-\text{baseline}|$ roundtrip $=6.94\times10^{-18}$. The non-principal Fourier form's raw absolute residual is $\le 7.63\times10^{-6}$ (it equals $7^d$ times the normalized residual); scaled by $7^{-d}$ it is $\le 9.27\times10^{-12}$ and its relative residual is $\le 5.61\times10^{-16}$. All deviations are floating-point rounding only. Per Pod-3 convention §4 the reported value at each $d$ is the minimum over staged codes at that $d$: d4 0.024476684097675352, d5 0.011733465798359287, d6 0.005294684504252118, d7 0.0023831194757260037 (M=3670; M=3686 is slightly higher).

## Gate

The candidate directory `candidates_lead/P3-CLIQUE-BALANCE/` holds `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json` (frozen `checks/verify_candidate.py`, gate exit 2). Failed checks with observed values:

- `species1.beats_local_decay.d5`: 0.011733465798359287 ≤ 0.014458261438686257
- `species1.beats_local_decay.d6`: 0.005294684504252118 ≤ 0.0061963977594369675
- `species1.beats_local_decay.d7`: 0.0023831194757260037 ≤ 0.0026555990397587
- `advisory.d4_above_local_decay`: d4 0.024476684097675352 ≤ 0.033735943356934604 (advisory only, recorded passed by gate)

Evaluator exit 0 in 0.55 s (gate run 0.72 s). All metadata/runtime/output checks passed.

## Prior art

`scripts/archive_search.py` errors on this macOS checkout (hard-coded `/home/callard/shannon/.agents/state`); I queried `memory/ARCHIVE_INDEX.sqlite` directly read-only (FTS5 `chunks_fts`) with the 20 queries recorded in `output.json` → `prior_art.queries`. Closest buckets: 12 (L4 / additive energy), 19 ($2^d$-cube hole parity), 26 (degree-4 frame / subcube-α cuts); Bucket 18 is context. `upper_attack_v6/gen1/fourier/gen1_proposal.md` has a different exact active-mode Parseval conservation law (convex combination over active Lovász modes), not the clique difference-set autocorrelation identity used here.

## Files

- `script.py` — standalone worker research script (loads all five codes, full-FFT verification, exact rational margins, prints JSON); exit 0 in 0.7 s.
- `output.json` — exact captured stdout of `script.py` (per-code residuals and margins).
- `submission.json`, `README.md`.
- Candidate deliverables: `../candidates_lead/P3-CLIQUE-BALANCE/` (relative to pod dir: `candidates_lead/P3-CLIQUE-BALANCE/`).

Reproduce (from `runs/round1/pod3_globald/`):

```bash
cd workers_lead/p3-w08 && CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-CLIQUE-BALANCE
```

Roster note: all writes went to `workers_lead/p3-w08/` and `candidates_lead/P3-CLIQUE-BALANCE/` per the lead's collision-avoidance redirect; the root-spawned `workers/p3-w08/` and `candidates/P3-CLIQUE-BALANCE/` directories were not touched.
