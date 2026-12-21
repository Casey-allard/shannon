# P3-CLIQUE-BALANCE — global clique/Fourier balance identity (Species 1, intended KILL)

**Worker:** p3-w08 (Pod 3, `pod3_globald`). **Status:** `killed` (gate failed as intended).
**Candidate ID:** `P3-CLIQUE-BALANCE`. **Metric:** `normalized_clique_fourier_balance_defect`, higher-is-better.
**Evidence label:** finite-level numerical verification (d=4,5,6,7) of an exact elementary identity. **No Θ(C₇) bound is claimed.**

## 1. Exact identity (written proof, elementary)

Let $I \subseteq \mathbb{Z}_7^d$ be an independent set of $C_7^{\boxtimes d}$ with $M=|I|$, $B=\{0,\pm1\}^d$, and
$$r(e)=\#\{(a,b)\in I^2 : a-b=e\}.$$
Independence says $r(e)=0$ for every $e\in B\setminus\{0\}$, and $r(0)=M$. Therefore
$$\sum_{e\in B} r(e)=M. \tag{1}$$
With $\hat x(\chi)=\sum_{a\in I} e^{-2\pi i \chi\cdot a/7}$ (unnormalised numpy `fftn`), Fourier inversion gives
$r(e)=\frac1{7^d}\sum_\chi |\hat x(\chi)|^2 e^{2\pi i\chi\cdot e/7}$. Summing (1) over $e\in B$ yields
$$\frac1{7^d}\sum_\chi |\hat x(\chi)|^2 k(\chi)=M,\qquad
k(\chi)=\sum_{e\in B}e^{2\pi i\chi\cdot e/7}=\prod_{j=1}^d\bigl(1+2\cos(2\pi\chi_j/7)\bigr),\qquad k(0)=3^d.$$
Subtracting the principal term $3^d M^2$:
$$\sum_{\chi\ne0}|\hat x(\chi)|^2 k(\chi)=7^dM-3^dM^2. \tag{2}$$
The certified **normalized higher-is-better balance defect margin** is
$$\mu_d(I):=\frac{3^dM^2-7^dM}{7^dM^2}
=-\frac{\sum_{\chi\ne0}|\hat x(\chi)|^2k(\chi)}{7^dM^2}
=\left(\frac37\right)^d-\frac1M. \tag{3}$$
All $7^d$ frequencies (all coordinates) enter through the product kernel $k$. Units: dimensionless fraction of $7^dM^2$. Baseline (local conditioning): $(3/7)^d$.

**Why this is a kill.** The leading normalized term of (3) is $3^dM^2/(7^dM^2)=(3/7)^d$, exactly the local vertex-conditioning decay. Since $1/M>0$ for every finite nonempty independent set, $\mu_d(I)<(3/7)^d$ **always**. The clique-coupled Fourier balance identity can therefore never beat the baseline at any dimension; the gate failure below is structural, not a finite-sample accident.

## 2. Numerical verification on the five canonical record codes

All codes loaded from their stored coordinate files (paths in `output.json`), verified unique, in range, and independent (rounded autocorrelation on $B$ gives 0 adjacent pairs on every code). FFT is over the full $7^d$ array.

| code | d | M | identity residual $\frac1{7^d}\sum_\chi|\hat x|^2k(\chi)-M$ | $\max_{e\in B\setminus\{0\}}|r(e)|$ | $\mu_d$ (float) | $\mu_d$ exact | baseline $(3/7)^d$ | $\mu_d-$baseline |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| M108_d4 | 4 | 108 | 4.263e-14 | 6.69e-15 | 0.024476684097675352 | 6347/259308 | 0.03373594335693461 | −0.009259259259259259 |
| M367_d5 | 5 | 367 | 7.958e-13 | 2.61e-14 | 0.011733465798359287 | 72374/6168169 | 0.014458261438686261 | −0.0027247956403269754 |
| M1109_d6 | 6 | 1109 | 3.183e-12 | 3.86e-14 | 0.005294684504252118 | 690812/130472741 | 0.006196397759436969 | −0.0009017132551848512 |
| M3670_d7 | 7 | 3670 | −2.274e-12 | 3.69e-13 | 0.0023831194757260037 | 7202747/3022402810 | 0.002655599039758701 | −0.00027247956403269756 |
| M3686_d7 | 7 | 3686 | 8.185e-12 | 1.83e-13 | 0.0023843022410609256 | 7237739/3035579498 | 0.002655599039758701 | −0.00027129679869777537 |

Summary (all finite-level, d=4..7): max absolute identity residual $8.19\times10^{-12}$; $\max|r(e)|$ over off-diagonal $e\in B$ $3.69\times10^{-13}$; max rounding residual $2.27\times10^{-12}$; $\max|\sum_{e\in B}r(e)-M|$ $1.32\times10^{-11}$. The absolute residual of the non-principal form (2) is $\le 7.63\times10^{-6}$ because it is $7^d$ times the normalized residual; after dividing by $7^d$ it is $\le 9.27\times10^{-12}$, and its relative residual is $\le 5.61\times10^{-16}$. The exact fractions for $\mu_d$ agree with the closed form $(3/7)^d-1/M$ exactly ($\mu_d-\text{baseline}=-1/M$ as a rational number).

**Reporting convention.** Per `POD3_DEFINITIONS.md` §4, the value at each $d$ is the minimum over staged record codes at that dimension. Only $d=7$ has two codes, so `values.d7` is the M=3670 value 0.0023831194757260037 (the M=3686 value is 0.0023843022410609256). Both are below baseline.

## 3. Frozen gate result

Command: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-CLIQUE-BALANCE`

- evaluator `evaluate.py`: exit 0, runtime 0.55 s, no stderr; gate run 0.72 s.
- `passed: false`, gate exit code 2; failed checks:
  - `species1.beats_local_decay.d5`: 0.011733465798359287 vs baseline 0.014458261438686257, excess −0.0027247956403269706
  - `species1.beats_local_decay.d6`: 0.005294684504252118 vs baseline 0.0061963977594369675, excess −0.0009017132551848491
  - `species1.beats_local_decay.d7`: 0.0023831194757260037 vs baseline 0.0026555990397587, excess −0.00027247956403269637
- all metadata/output/runtime checks passed; `advisory.d4_above_local_decay` recorded (d4 margin 0.024476684097675352 ≤ baseline 0.033735943356934604; d4 is advisory only).

Full per-check record: `gate_result.json`. Exact evaluator stdout: `output.json`.

## 4. Prior art / duplicate check

`scripts/archive_search.py` fails on this macOS checkout (hard-coded `/home/callard/shannon/.agents/state`); `memory/ARCHIVE_INDEX.sqlite` was therefore queried directly in read-only mode through its FTS5 `chunks_fts` table with 20 recorded queries (see `manifest.json` → `novelty.prior_art_queries` and `output.json` → `prior_art`). Closest closed buckets: **12** (L4 Cauchy–Schwarz additive-energy lower bound), **19** (2^d-cube hole/parity defect), **26** (degree-4 frame superoperator / 2-point subcube cuts); also Bucket **18** as context (heavy b=1 Fourier modes of record codes). Relevant prior hit: `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/fourier/gen1_proposal.md` derives a different *active-mode Parseval conservation law* (convex combination over the active Lovász set), not the clique difference-set autocorrelation identity (1)–(3). This candidate is not an SDP/LP/packing/Haar/3-tensor engine; it is an exact identity tested as a margin, and is killed because its leading rate equals $(3/7)^d$.

## 5. Files and reproduction

- `manifest.json` — Species-1 contract, definitions, source, novelty attestation.
- `evaluate.py` — standalone (<1 s) evaluator; loads the five stored codes, verifies (1)–(3) on the full $7^d$ FFT, prints gate JSON.
- `output.json` — captured evaluator stdout (per-code residuals, margins, exact fractions).
- `gate_result.json` — frozen verifier record (`checks/verify_candidate.py`).
- `submission.json`, `README.md`.
- Worker research copy: `runs/round1/pod3_globald/workers_lead/p3-w08/` (`script.py`, `output.json`, `submission.json`, `README.md`).

Reproduce (from `runs/round1/pod3_globald/`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-CLIQUE-BALANCE
```

Roster note: written to `workers_lead/p3-w08/` and `candidates_lead/P3-CLIQUE-BALANCE/` per the lead's collision-avoidance redirect; no writes were made to the root-spawned `workers/p3-w08/` or `candidates/P3-CLIQUE-BALANCE/` directories.
