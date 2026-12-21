# p4-w12 — Flat-spectrum independent sets in $C_7^{\boxtimes d}$, $d=4,5,6,7$

**Agent:** `p4-w12` (Pod 4, `pod4_witness`)  
**Status:** `computer-assisted (exact arithmetic)` for the independence claims; all Fourier numbers are **numerical** (double-precision FFT, not exact algebraic intervals).  
**Deliverables:** `script.py`, `verify_witness.py`, `output.json`, `captured_output.txt`, `verification_output.json`, `submission.json`, `witnesses/*.txt`.

## 1. Result in one paragraph

We deterministically construct and **exactly verify** four independent sets of
$C_7^{\boxtimes d}$ ($d=4,5,6,7$) whose Fourier spectra are flat and delocalized,
in sharp contrast to the strongly Bohr-structured record codes in the staged data.
Sizes are nontrivial relative to records (74–95\% of the record $M$) while
$\max_{k\ne0}|F(k)|/M$ is only $0.149$–$0.348$ (record codes: $0.674$–$0.692$).
All four files have **zero conflicting pairs** under two independent exact
verification methods and zero duplicate/out-of-range rows.

| $d$ | witness $M$ | record $M$ | $M/M_{\rm rec}$ | rate $M^{1/d}$ | record rate | $\max_{k\ne0}\|F(k)\|/M$ | record same | $L^4/{\rm DC}^4$ | record same |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | **103** | 108 | 0.954 | 3.18573 | 3.22371 | **0.34790** | 0.68461 | **1.56007** | 4.41166 |
| 5 | **314** | 367 | 0.856 | 3.15781 | 3.25787 | **0.27199** | 0.67406 | **1.38568** | 6.18343 |
| 6 | **942** | 1109 | 0.849 | 3.13094 | 3.21728 | **0.15184** | 0.67918 | **1.28614** | 4.28654 |
| 7 | **2746** | 3686 | 0.745 | 3.09915 | 3.23227 | **0.14908** | 0.69248 | **1.23464** | 8.34909 |

All numbers above are from `output.json` (`witnesses[d4..d7].fourier` and
`record_baselines`). Record files are the staged read-only seeds
`../data/seed_d4_108.txt`, `seed_d5_367.txt`, `seed_d6_1109.txt`,
`seed_d7_3686.txt`; contrary to the prompt's shorthand, `M=95` flat $d=4$ witness is **not**
present in this checkout (the figure appears only in the obstruction map); we did
not rely on it and construct a larger $M=103$ flat witness instead.

## 2. Construction (deterministic; no external data used for construction)

For each $d$ (`CONSTRUCTION` in `script.py`):

1. **Random greedy maximal independent set.** Scan a NumPy-random permutation
   `rng(seed=d)` of $\mathbb{Z}_7^d$; accept a vertex if none of its closed
   Chebyshev neighborhood $\{0,\pm1\}^d$ was accepted earlier.
2. **1→2 swap growth.** For $v\in I$, remove $v$; vertices whose unique blocker
   was $v$ become free. Greedily add a non-adjacent pair, increasing $M$ by 1.
   Repeat passes (deterministic RNG `rng(seed=100+d)`) until none remain.
3. **Plateau random walk (1→$k$ greedy fill).** For 100{,}000 iterations, pick
   $v\in I$ uniformly, remove it, and greedily re-add a maximal subset of the
   newly freed vertices in a random order. If $\ge2$ vertices are added, $M$
   increases; if exactly one is added it is an equal-size (1→1) plateau swap
   that continues the walk.

Progressions (`fourier.construction_steps` in `output.json`):

| $d$ | greedy $M$ | after 1→2 swaps | final $M$ | plateau growth events | plateau 1→1 swaps |
|---:|---:|---:|---:|---:|---:|
| 4 | 82 | 90 | 103 | 13 | 24,134 |
| 5 | 237 | 270 | 314 | 43 | 33,592 |
| 6 | 715 | 816 | 942 | 126 | 42,408 |
| 7 | 2030 | 2395 | 2746 | 351 | 50,129 |

No subgroup/coset-union witness was needed. A repository-wide text search for
`exp111`/`exp113`/`0.2987` found only the obstruction-map references (the
underlying experiment files are not in this checkout); no existing `M=95` flat
witness was available to verify.

## 3. Exact verification (not numerical)

Witness coordinate files (`witnesses/flat_d{d}_M{M}.txt`) contain one vertex per
line, base-7 digits in $(\mathbb{Z}/7\mathbb{Z})^d$; digit order is **least-significant
base-7 digit first** (so the integer index of row $v$ is $\sum_j v_j 7^j$).
All entries are in $\{0,\dots,6\}$; no duplicate rows.

`verify_witness.py` is standalone (imports only stdlib and NumPy; does not import
`script.py`) and checks every witness by two independent exact methods:

- **(A) Python big-int coordinate bitmasks** over positions in the set: for each
  position $i$, `AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1])` minus self must be 0.
- **(B) Vectorized pairwise coordinate differences** (integer arithmetic): count
  pairs with all coordinate differences in $\{0,1,6\}\pmod 7$.

| witness file | $d$ | parsed | unique | dup | malformed/out-of-range | conflicts (A) | conflicts (B) | pass | sha256 |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|---|
| `witnesses/flat_d4_M103.txt` | 4 | 103 | 103 | 0 | 0 | 0 | 0 | true | `3ebe427f4108d4688551d201fd043a7351a621bdff3e9fa46e1f3f6a20e91da6` |
| `witnesses/flat_d5_M314.txt` | 5 | 314 | 314 | 0 | 0 | 0 | 0 | true | `a56648416d55d7716c38807b1e4e564443e8ca91bbe17477da909bb61c6f89ea` |
| `witnesses/flat_d6_M942.txt` | 6 | 942 | 942 | 0 | 0 | 0 | 0 | true | `f4d7d548842976f24807eb50f97c45801eb15ca8ca9b7421d69598a82d6afc77` |
| `witnesses/flat_d7_M2746.txt` | 7 | 2746 | 2746 | 0 | 0 | 0 | 0 | true | `91b673b427dc893ae30667e3d57bc3564174ecb78b505144f839b6f94e4a39d8` |

`script.py` independently re-reads every written witness and checks it with an
in-set big-int bitmask verifier (`witnesses[d].exact_independence`), also
reporting `conflicting_unordered_pairs: 0` and `exact_pass: true` for all four.
For comparison, the same script also verified the staged record files used as
baselines: all have 0 conflicting pairs.

**Exact vs numerical.** Exact: vertex coordinates, set cardinality, parse
counts, duplicate/range checks, and zero-conflict verification (integer
arithmetic only). Numerical: everything under `fourier` (FFT double precision;
Parseval relative errors are reported in `output.json`: $0$ to $2.11\times10^{-16}$).
No optimality, asymptotic upper bound, or moving of the $\Theta(C_7)$ corridor is
claimed.

## 4. Fourier conventions and diagnostics

For $I\subseteq\mathbb{Z}_7^d$, $M=|I|$, $N=7^d$:
$$F(k)=\sum_{v\in I} e^{-2\pi i\,k\cdot v/7},\qquad \widehat{1_I}(k)=F(k)/7^d,\qquad F(0)=M.$$
`argmax_mode_k_least_significant_first` lists $k$ digits in the same convention.

- **Flatness ratio:** $\max_{k\ne0}|F(k)|/M$ (for a random set of size $M$, expected
  max is $\approx\sqrt{2\log N/M}$; here observed values are close to/above that scale).
- **$L^4$:** raw $\sum_k|F(k)|^4$ is in `L4_raw_sum_absF4`; normalized
  $\sum_k|\widehat{1_I}(k)|^4=\sum|F|^4/N^4$ is in `normalized_L4_sum_abs_fhat4`;
  **ratio to DC** is $\sum|\widehat{1_I}|^4 / \widehat{1_I}(0)^4=\sum|F|^4/M^4$
  (`L4_ratio_to_DC4`).
- **Effective support:** $(\sum_k|\widehat{1_I}(k)|^2)^2/\sum_k|\widehat{1_I}(k)|^4
  =M^2N^2/\sum_k|F(k)|^4$ (and fraction of $N$).
- **$B_0$ boxes:** $B_0=\{0,\pm1,\pm2\}^d$ has $5^d$ modes; reported mass is
  $\sum_{k\in B_0}|F(k)|^2/(NM)$ including DC (`B0_pm2_box_mass_including_DC`) and
  excluding DC (`..._nonDC`). Narrow box $\{-1,0,1\}^d$ similarly as `B0_pm1_*`.
- **$b$-weight classes:** `mass_by_hamming_weight_b0_to_d` uses
  $b(k)=\#\{j:k_j\ne0\}$; `mass_by_pm3_coordinate_count_b0_to_d` uses
  $b(k)=\#\{j:k_j\in\{3,4\}\}$ (coordinates $\pm3$), the convention that reproduces
  the map's record $b=1$ drop (record $d=7$: $0.2408\approx24.2\%$).
- **Heavy modes:** thresholds $t\in\{0.5,0.25,0.1,0.05\}$ on $|F(k)|/M$ for $k\ne0$;
  for each threshold we report count, $\mathbb F_7$-rank of the frequency rows,
  and Parseval mass share. Also relative-to-peak thresholds
  $|F(k)|>t\max_{k\ne0}|F(k)|$.

### Witness diagnostics (exact verification + numerical FFT)

| $d$ | $M$ | rate | max$\|F\|$ | max ratio | $L^4/{\rm DC}^4$ | eff. support (% of $N$) | $B_0^{\pm2}$ mass incl DC | $B_0^{\pm1}$ mass | Hamming $b=1$ mass | $\pm3$-count $b=1$ mass |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 103 | 3.18573 | 35.8335 | 0.34790 | 1.56007 | 348.31 (14.51%) | 0.10813 | 0.04562 | 0.00588 | 0.58061 |
| 5 | 314 | 3.15781 | 85.4048 | 0.27199 | 1.38568 | 2067.56 (12.30%) | 0.08629 | 0.02026 | 0.00116 | 0.46113 |
| 6 | 942 | 3.13094 | 143.0353 | 0.15184 | 1.28614 | 12127.96 (10.31%) | 0.06710 | 0.00885 | 0.00052 | 0.36757 |
| 7 | 2746 | 3.09915 | 409.3606 | 0.14908 | 1.23464 | 72850.29 (8.85%) | 0.05548 | 0.00388 | 0.00054 | 0.28671 |

### Record baselines (same formulas, staged read-only files)

| file | $d$ | $M$ | rate | max ratio | $L^4/{\rm DC}^4$ | eff. support (% of $N$) | $B_0^{\pm2}$ mass | $\pm3$-count $b=1$ mass |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `seed_d4_108.txt` | 4 | 108 | 3.22371 | 0.68461 | 4.41166 | 112.03 (4.67%) | 0.11115 | 0.60571 |
| `seed_d5_367.txt` | 5 | 367 | 3.25787 | 0.67406 | 6.18343 | 339.17 (2.02%) | 0.08046 | 0.52395 |
| `seed_d6_1109.txt` | 6 | 1109 | 3.21728 | 0.67918 | 4.28654 | 2625.47 (2.23%) | 0.04775 | 0.35003 |
| `seed_d7_3686.txt` | 7 | 3686 | 3.23227 | 0.69248 | 8.34909 | 5978.92 (0.73%) | 0.02484 | 0.24078 |
| `d7_WIT_STRIKE3_3670_coords.txt` | 7 | 3670 | 3.23026 | 0.77409 | 15.15699 | 3322.21 (0.40%) | 0.02362 | 0.20812 |

Heavy-mode counts/ranks (`|F(k)|/M>t`, $k\ne0$):

| object | $t=0.5$ | $t=0.25$ | $t=0.1$ | $t=0.05$ |
|---|---|---|---|---|
| witness $d=4$ | 0 (rank 0) | 20 (rank 4) | 728 (rank 4) | 1580 (rank 4) |
| witness $d=5$ | 0 (rank 0) | 2 (rank 1) | 894 (rank 5) | 7060 (rank 5) |
| witness $d=6$ | 0 (rank 0) | 0 (rank 0) | 66 (rank 6) | 11576 (rank 6) |
| witness $d=7$ | 0 (rank 0) | 0 (rank 0) | 22 (rank 7) | 1588 (rank 7) |
| record $d=4$ (108) | 16 (rank 4) | 58 (rank 4) | 300 (rank 4) | 926 (rank 4) |
| record $d=5$ (367) | 22 (rank 5) | 100 (rank 5) | 560 (rank 5) | 2190 (rank 5) |
| record $d=6$ (1109) | 4 (rank 2) | 148 (rank 6) | 1458 (rank 6) | 6098 (rank 6) |
| record $d=7$ (3686) | 16 (rank 7) | 364 (rank 7) | 2736 (rank 7) | 11840 (rank 7) |
| record $d=7$ (3670) | 48 (rank 7) | 522 (rank 7) | 3034 (rank 7) | 11218 (rank 7) |

At $t=0.5$ every witness has **zero** modes above half the DC value, whereas all
record codes have 4–48 such modes (with full rank $d$ for $d=5,7$). At
$t=0.25$ witnesses have only 0–20 modes (ranks 0–4), vs 58–522 modes of full rank
$d$ in records.

## 5. Honest comparison, limitations, and killed claims

- **Sizes vs records:** witnesses are 95.4%, 85.6%, 84.9%, 74.5% of the record
  cardinals at $d=4,5,6,7$; rate gaps are 0.038, 0.100, 0.086, 0.133. They are
  not record-breaking and we do not claim optimality.
- **Flatness:** all four have $\max|F|/M < 0.35$ (and $<0.28$ for $d\ge5$),
  far below the record range 0.674–0.774 and below the requested 0.5 threshold.
  Their effective Fourier support is 3–11$\times$ larger than the corresponding
  record codes, and their $L^4/\mathrm{DC}^4$ is 2.7–6.8$\times$ smaller.
- **$B_0$ honesty:** witness $B_0^{\pm2}$ mass (0.055–0.108) is lower than the
  random-set baseline expectation $(|B_0|-1+M)/N$ ≈ 0.30, 0.20, 0.14, 0.098,
  but it is **not** lower than the record codes at $d=6,7$ (records have unusually
  low $B_0$ mass 0.0478, 0.0248 because they are concentrated in other heavy
  modes). The refutation is of the *Bohr-structured / large-peak* claim, not of
  every possible "low-$B_0$" statistic.
- **What is killed:** the naive universal statement that independent sets of
  size comparable to records must be Bohr-structured with a heavy mode
  $\max|F|/M\gtrsim0.65$. Explicit witnesses of size 74–95\% of record already
  violate it with $\max|F|/M\le0.348$ and zero modes above $0.5M$.
- **Not established:** no claim about all large independent sets, no asymptotic
  upper/lower bound, no exact algebraic proof of the Fourier numbers (only
  double-precision FFT), and no claim that these heuristics reach a local/global
  maximum size. No candidate gate is invoked (`is_candidate=false`, `gate_passed=false`).
- **Closed-bucket check:** closest map buckets are **18** (multi-mode Bohr-set
  dichotomy) and **22** (naive 3-point efficiency / macroscopic $B_0$ leakage).
  These are obstruction/diagnostic buckets, not closed upper-bound engines; this
  work does not re-propose any of the five auto-rejected engines (fixed-level
  Lasserre/Terwilliger SDP, $\ell_2$/Hilbert PSD, field/submodular/Haemers rank,
  degree-2 RLT/Shor LP, scalar 3-tensor functor). It is a lower-bound witness
  construction and structural counterexample only.

## 6. Reproduce

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4-w12
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt 2> run_stderr.log   # ~72 s, rewrites witnesses/
cp captured_output.txt output.json
python3 -B -W error verify_witness.py > verification_output.json        # ~1 s, all_pass=true
```

`script.py` recomputes the complete JSON result (all witness diagnostics,
construction steps, and record baselines) deterministically from the fixed
NumPy seeds above. `output.json` is byte-identical to `captured_output.txt`.

### Files

- `script.py` — deterministic construction + in-script exact bitmask verification + Fourier diagnostics + record baselines.
- `verify_witness.py` — standalone exact verifier (two independent exact conflict-count methods).
- `output.json`, `captured_output.txt`, `run_stderr.log` — JSON output and progress log.
- `verification_output.json` — standalone verifier output (all four pass).
- `witnesses/flat_d4_M103.txt`, `witnesses/flat_d5_M314.txt`, `witnesses/flat_d6_M942.txt`, `witnesses/flat_d7_M2746.txt` — exact verified coordinates.
- `submission.json` — machine-readable submission.
