# p3-w08 — T-4: All-d clique–Fourier balance theorem and its precise impossibility

**Agent:** p3-w08 · **Pod:** pod3_globald · **Workstream:** t4_globald (Round 2, T-4, ORD-8)
**Tree:** c5f2cc0dd3e255de · **Status:** `proved (written proof)` for the all-d identity and impossibility; finite-level verification values on corrected record codes are `numerical` (float64 FFT) with exact rational margins/gaps.
**is_candidate:** `false` · **gate_passed:** `false` · **No Θ(C₇) bound is claimed.**

Deliverables in this directory: `script.py`, `output.json` (exact captured stdout), `submission.json`, `README.md`.

## 1. Theorem (all d ≥ 1, every finite independent set I of C₇^{⊠d})

Let $I\subseteq\mathbb{Z}_7^d$ be an independent set of $C_7^{\boxtimes d}$ with $M=|I|>0$, $B=\{0,\pm1\}^d$ (mod 7), and
$$r(e)=\#\{(a,b)\in I^2 : a-b=e\},\qquad e\in\mathbb{Z}_7^d.$$
Independence means distinct $a,b\in I$ are never adjacent, i.e. $a-b\notin B\setminus\{0\}$. Hence
$$r(e)=0\quad(e\in B\setminus\{0\}),\qquad r(0)=M,\qquad \sum_{e\in B}r(e)=M. \tag{1}$$
Put $x=\mathbf 1_I$ on $\mathbb{Z}_7^d$ and $\hat x(\chi)=\sum_{a\in I}e^{-2\pi i\chi\cdot a/7}$. Then $|\hat x(\chi)|^2=\sum_e r(e)e^{-2\pi i\chi\cdot e/7}$, so character orthogonality gives
$$r(e)=\frac1{7^d}\sum_\chi |\hat x(\chi)|^2 e^{2\pi i\chi\cdot e/7}. \tag{2}$$
Summing (2) over $e\in B$ and factorising the geometric sum,
$$k(\chi):=\sum_{e\in B}e^{2\pi i\chi\cdot e/7}=\prod_{j=1}^{d}\bigl(1+2\cos(2\pi\chi_j/7)\bigr),\qquad k(0)=3^d,$$
so by (1)
$$\frac1{7^d}\sum_\chi |\hat x(\chi)|^2 k(\chi)=M. \tag{3}$$
Separating $\chi=0$ ($|\hat x(0)|^2=M^2$, $k(0)=3^d$):
$$\sum_{\chi\ne0}|\hat x(\chi)|^2 k(\chi)=7^dM-3^dM^2. \tag{4}$$
Define the normalized higher-is-better balance defect margin
$$\mu_d(I):=\frac{3^dM^2-7^dM}{7^dM^2}
=-\frac{\sum_{\chi\ne0}|\hat x(\chi)|^2k(\chi)}{7^dM^2}
=\left(\frac37\right)^d-\frac1M. \tag{5}$$

### 1.1 Precise impossibility (all d)

Since $M$ is a finite positive integer, $1/M>0$. Therefore, for **every** $d\ge1$ and **every** finite nonempty independent set $I$ of $C_7^{\boxtimes d}$,
$$\mu_d(I)=\left(\frac37\right)^d-\frac1M<\left(\frac37\right)^d. \tag{6}$$
So the exact clique-coupled Fourier balance identity can **never** beat the local-conditioning baseline $(3/7)^d$ at any $d$, any size $M$. The leading normalized term of (3) is $3^dM^2/(7^dM^2)=(3/7)^d$ — exactly the local vertex-conditioning rate — and the remaining $-1/M$ correction is strictly negative. This is an all-d impossibility for this route/metric, not a Θ(C₇) bound.

**Gap quantification (exact):**
- absolute gap to baseline: $\Delta_d(I):=(3/7)^d-\mu_d(I)=1/M>0$;
- relative gap: $\Delta_d(I)/(3/7)^d=(7/3)^d/M\ge 1/3^d>0$ (using $M\le 7^d$);
- $|\mu_d|$ may be negative for very small $M$ (e.g. $M=1$), but (6) holds for every $M>0$; the record-code margins below are all positive.
- The identity (3)–(5) holds at every finite level; no asymptotic/limit argument is needed for (6).

## 2. Corrected benchmark and finite-level verification

Per SYNC_01 §3 E3, the canonical d=6 record is **M=1118**, not M=1109. Canonical codes used: d4 M=108, d5 M=367, **d6 M=1118**, d7 M=3670, d7 M=3686. The d6 file is `runs/round1/pod4_witness/data/d6_stage25_1118.txt` (one leading `#` comment line skipped; 1118 coordinate rows, sha256 `44dc8835…d8726a`, matching teammate p3-w01). Old d6 M=1109 is retained only as a superseded reference.

All canonical codes were loaded from their stored coordinate files, verified unique/in range/independent (rounded FFT autocorrelation on B: 0 adjacent pairs; max rounding residual 2.27e-12), and checked with the full $7^d$ FFT.

| code | d | M | identity residual $\frac1{7^d}\sum_\chi|\hat x|^2k(\chi)-M$ | Fourier-form residual $/7^d$ | max off-diag $\|r(e)\|$, $e\in B$ | $\mu_d$ (float) | exact $\mu_d$ | baseline $(3/7)^d$ | gap $1/M$ | relative gap |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|
| M108_d4 | 4 | 108 | 4.263e-14 | 4.849e-14 | 6.69e-15 | 0.024476684097675352 | 6347/259308 | 0.03373594335693461 | 0.009259259259259259 | 2401/8748 = 0.2744627343 |
| M367_d5 | 5 | 367 | 7.958e-13 | 8.866e-13 | 2.61e-14 | 0.011733465798359287 | 72374/6168169 | 0.014458261438686261 | 0.0027247956403269754 | 16807/89181 = 0.1884594252 |
| **M1118_d6** | 6 | **1118** | 1.819e-12 | 2.027e-12 | 4.37e-14 | **0.005301943376610494** | 697373/131531582 | 0.006196397759436969 | 0.0008944543828264759 | 117649/815022 = 0.1443507046 |
| M3670_d7 | 7 | 3670 | −2.274e-12 | 0.0 | 3.69e-13 | 0.0023831194757260037 | 7202747/3022402810 | 0.002655599039758701 | 0.00027247956403269756 | 823543/8026290 = 0.1026056871 |
| M3686_d7 | 7 | 3686 | 8.185e-12 | 9.264e-12 | 1.83e-13 | 0.0023843022410609256 | 7237739/3035579498 | 0.002655599039758701 | 0.00027129679869777537 | 823543/8061282 = 0.1021603016 |

**Summary (canonical codes):** max absolute normalized identity residual $8.19\times10^{-12}$; max $|\sum_{e\in B}r(e)-M|$ $1.32\times10^{-11}$; max $|r(e)|$ off-diagonal in B $3.69\times10^{-13}$; max rounding residual $2.27\times10^{-12}$; max margin-roundtrip residual $6.94\times10^{-18}$; max closed-form float residual $1.73\times10^{-18}$. The non-principal form (4)'s raw absolute residual is $\le 7.63\times10^{-6}$ because it equals $7^d$ times the normalized residual; divided by $7^d$ it is $\le 9.26\times10^{-12}$ with relative residual $\le 5.61\times10^{-16}$. All exact fractions for $\mu_d$ and gaps were verified in rational arithmetic (`fractions.Fraction`), including $\mu_d=(3/7)^d-1/M$ and gap $=1/M$ exactly.

**Per-dimension reported value** (Pod-3 convention §4: minimum over canonical record codes at that dimension; d=7 has M=3670 and M=3686, and M=3670 gives the smaller margin):

| d | reported $\mu_d$ | baseline $(3/7)^d$ | excess |
|---:|---:|---:|---:|
| 4 | 0.024476684097675352 | 0.03373594335693461 | −0.009259259259259259 |
| 5 | 0.011733465798359287 | 0.014458261438686261 | −0.0027247956403269754 |
| 6 | 0.005301943376610494 | 0.006196397759436969 | −0.0008944543828264759 |
| 7 | 0.0023831194757260037 | 0.002655599039758701 | −0.00027247956403269756 |

If this margin were entered into the frozen Species-1 gate, `species1.beats_local_decay.d5`, `.d6`, `.d7` would fail (and d4 is below baseline too). No candidate manifest is submitted: T-4 deliverable is the all-d theorem and precise impossibility, not a passing candidate. `is_candidate: false`, `gate_passed: false`.

**Superseded sensitivity (not canonical):** old d6 M=1109 gives margin 690812/130472741 = 0.005294684504252118, gap 1/1109 = 0.0009017132551848512, also strictly below baseline. The corrected M=1118 margin is 0.005301943376610494 (gap 1/1118); this matches teammate p3-w12's `clique_balance` values for the corrected benchmark to all printed digits.

## 3. Cross-checks with T-4 teammates (read-only)

- **p3-w01** (`corrected_benchmark.json`): corrected canonical table `(4,108),(5,367),(6,1118),(7,3670),(7,3686)`; d6 M=1118 file sha256 `44dc8835…d8726a`; both M=1118 sets independent, intersection 718, union 1518. Used here.
- **p3-w02** (corrected Fourier diagnostics): corrected d=6 values (b1=37.21%, max=0.6438, L4=4.1724, rank 6/6) confirm the d6 code identity/provenance; not needed for the algebraic identity.
- **p3-w12** (scaling audit): `clique_balance=(3/7)^d−1/M` agrees with all five canonical values here and the superseded M=1109 value; its summary confirms the non-beat of `(3/7)^d` at d5–d7.
- **p3-w23** candidate `T4-BOHR-LINF-1118` etc. are separate T-4 candidates; no overlap with this impossibility paper other than using the same corrected codes.

## 4. Prior art / bucket mapping

Closest closed buckets: **12** (L4 / additive energy), **19** (2^d-cube hole parity), **26** (degree-4 frame / subcube-α cuts); **18** is context (heavy b=1 record diagnostics). This is not a proposed upper-bound engine or SDP/LP/packing/3-tensor construction: it is the exact global Fourier transform of the clique difference-set autocorrelation, and the result is a kill/impossibility theorem. Read-only FTS5 queries (20 strings) are recorded in `output.json` → `prior_art.queries` and `submission.json`. The Round-1 `P3-CLIQUE-BALANCE` artifacts (same identity, finite-d kill record) are frozen and untouched.

## 5. Files / reproducibility

- `script.py` — standalone; loads corrected canonical codes directly (skips the one `#` header line of the d6 M=1118 file), audits independence, verifies (1)–(5) on the full $7^d$ FFT, computes exact rational margins/gaps, prints one JSON object. Exit 0, ~1 s, stderr empty, no third-party packages beyond NumPy.
- `output.json` — exact captured stdout of `script.py`.
- `submission.json` — machine-readable claim/status/all_d_proof_status/values/residuals.
- `README.md` — this file.

Run from this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

Hygiene: no `__pycache__`, `.pyc`, or binaries; no git commands; no protected paths edited; all new T-4 writes are inside `runs/round2/t4_globald/contrib/p3-w08/` only. Earlier PO-2 exploration under `runs/round2/po2_msquad/contrib/p3-w08/` was stopped on the Round-2 redirect and is unrelated to this submission.
