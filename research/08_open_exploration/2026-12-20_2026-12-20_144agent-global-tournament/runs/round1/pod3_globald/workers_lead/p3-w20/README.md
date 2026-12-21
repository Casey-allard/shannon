# p3-w20 — Independent zero-shared-code audit of Pod-3 canonical record codes and P3-BOHR-LINF

**Agent:** `p3-w20` · **Pod:** `pod3_globald` · **Subteam:** `adversarial_audit` · **Candidate:** no (`is_candidate: false`)
**Status:** computer-assisted (exact arithmetic) for coordinates / duplicates / adjacent pairs / autocorrelation integrality; **numerical** (IEEE-754 double) for `max_{chi != 0} |xhat(chi)| / M`.
**Finite-level only. Nothing here is a Θ(C₇) bound.**

## Deliverables

| File | Purpose |
| :--- | :--- |
| `script.py` | Standalone audit; imports only stdlib + numpy (+ optional scipy), **never** `lib/seed_io.py`, `lib/gate_harness.py`, or any candidate evaluator. |
| `output.json` | Full machine-readable result of the final run (`passed: true`, `failures: []`). |
| `submission.json` | Evidence-contract submission record. |
| `stdout.txt`, `stderr.txt` | Exact captured stdout/stderr of the final run (`stderr.txt` is empty, exit code 0). |

Reproduce (from any directory):

```bash
cd "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/workers_lead/p3-w20/script.py
```

## Inputs (read directly from stored files; no mod-7 reduction on load)

| Code | d | M | Stored file (repo-relative) |
| :--- | ---: | ---: | :--- |
| M108_d4 | 4 | 108 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` |
| M367_d5 | 5 | 367 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt` |
| M1109_d6 | 6 | 1109 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt` |
| M3670_d7 | 7 | 3670 | `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` |
| M3686_d7 | 7 | 3686 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` |

Comparison target: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/canonical_stats.json`.

## Audit table — per code

| Code | d | M | raw entries | points in 0..6 | wrong arity | non-integer | out of range | distinct / duplicates | direct adjacent pairs | autocorr adjacent pairs | max autocorr rounding resid | max_{χ≠0}\|x̂\|/M (own digits) | argmax χ (one of 2 conjugate maximizers) | canonical max abs Δ |
| :--- | ---: | ---: | ---: | :---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: | :--- | :--- | ---: |
| M108_d4 | 4 | 108 | 108 | yes (0..6) | 0 | 0 | 0 | 108 / 0 | **0** | **0** | 2.842e-14 | **0.6846130347527161** | [0, 1, 6, 3] | 1.110e-16 |
| M367_d5 | 5 | 367 | 367 | yes (0..6) | 0 | 0 | 0 | 367 / 0 | **0** | **0** | 1.705e-13 | **0.6740633834483571** | [0, 1, 3, 6, 1] | 6.939e-18 |
| M1109_d6 | 6 | 1109 | 1109 | yes (0..6) | 0 | 0 | 0 | 1109 / 0 | **0** | **0** | 2.274e-13 | **0.6791843032152293** | [0, 0, 0, 0, 0, 3] | 0.000e+00 |
| M3670_d7 | 7 | 3670 | 3670 | yes (0..6) | 0 | 0 | 0 | 3670 / 0 | **0** | **0** | 1.819e-12 | **0.7405813207414514** | [3, 6, 0, 0, 0, 0, 0] | 3.469e-18 |
| M3686_d7 | 7 | 3686 | 3686 | yes (0..6) | 0 | 0 | 0 | 3686 / 0 | **0** | **0** | 2.274e-12 | **0.6924822313683227** | [0, 0, 0, 0, 0, 1, 3] | 0.000e+00 |

All five agree with the values expected in the pod-lead brief (0.6846, 0.6741, 0.6792, 0.7406, 0.6925).

**Exact-checks detail.**
- Direct check = pure-Python `set` membership over every nonzero offset in `{0, +1, -1}^d` (mod 7), for **all** d = 4..7; offsets tested: 80, 242, 728, 2186, 2186. Directed adjacency count 0 for every code, hence unordered adjacent pairs 0. Runtime is dominated by this pure-Python d=7 check (see timing table).
- FFT autocorrelation: `r(e) = ifftn(|fftn(x)|^2).real`, all `7^d` entries rounded; for every code `max |r - round(r)| ≤ 2.274e-12 < 1e-6`, all entries are nonnegative integers, `r(0) = M`, `sum_e r(e) = M^2`, the `{0,±1}^d` neighborhood sum equals M, and `(neighborhood_sum - M)/2 = 0` unordered adjacent pairs. Direct and autocorrelation adjacency counts agree for every code.
- JSON header for M3670: `d=7`, `size=3670`, `len(vertices)=3670` all consistent.

**Fourier cross-checks (all codes).**
- `numpy.fft.fftn` (numpy 2.5.4): `|x̂(0)| = M` to <1e-9; Parseval `Σ|x̂|² / (7^d M) = 1.0` (float ratio exactly 1.0).
- Explicit direct complex sums `Σ_v exp(-2πi (χ·v mod 7)/7)` at zero frequency, the top-8 nonprincipal modes and 32 deterministic random frequencies (41 per code): max |complex diff| ≤ 1.044e-12, max magnitude diff ≤ 9.095e-13 vs numpy FFT; maximizer explicit magnitude matches numpy to ≤ 9.095e-13.
- `scipy.fft.fftn` (scipy 1.18.1) second implementation: max |complex diff| ≤ 9.113e-13 vs numpy; the nonprincipal maximum agrees to ≤ 2.22e-16 in `/M`.
- d=4 only: full dense Kronecker DFT matrix product `(W^{⊗4}) @ vec(x)` (2401×2401, `W[k,j]=exp(-2πi kj/7)`) agrees with numpy FFT to 2.109e-13 in complex amplitude and gives the same maximum 0.6846130347527161 (dense argmax is the conjugate tie [0,6,1,4]; numpy's first argmax is [0,1,6,3]; both maximizers are tie-valued, `n_maximizers=2`).
- Each code has exactly 2 maximizers within 1e-9·M (the conjugate pair ±χ).

**Other recomputed canonical fields** (all match canonical_stats.json): principal mass fraction 0.044981257809246146, 0.021836139703694888, 0.009426344465316322, 0.0044563550415703855, 0.004475783292432818; b1 total mass 0.6057111249172209, 0.5239530640642742, 0.35003215404094873, 0.1996004055252666, 0.240782317517753; b1 nonprincipal mass 0.6342400396538366, 0.5356495831951494, 0.3533630761177585, 0.20049387742674124, 0.2418648521821767; b0 nonprincipal mass 0.06616975148556692, 0.058620497292819596, 0.03832412319964641, 0.017431077788685193, 0.020369034871260117; all-mode L⁴ energy/M⁴ 4.411663730075399, 6.183431007024936, 4.286540301224855, 14.288909234401403, 8.349088025258194; heavy b=1 count (|x̂|/M > 0.25) 34, 52, 70, 72, 70 with F₇-rank 4, 5, 6, 7, 7.

## P3-BOHR-LINF margin vs local-conditioning decay

Definition audited (per `POD3_DEFINITIONS.md` §4): for each d, the minimum over the staged record codes at that dimension of `max_{χ≠0}|x̂(χ)|/M`, with `x̂(χ)=Σ_v x(v) exp(-2πi χ·v/7)` (unnormalised FFT). Higher is better.

| d | codes at d | P3-BOHR-LINF value (min over codes) | argmin code | (3/7)^d | strictly exceeds? | excess | ratio to (3/7)^d |
| ---: | :--- | ---: | :--- | ---: | :---: | ---: | ---: |
| 4 | M108_d4 | 0.6846130347527161 | M108_d4 | 0.033735943356934604 | yes (advisory) | 0.6508770913957814 | 20.293283 |
| 5 | M367_d5 | **0.6740633834483571** | M367_d5 | 0.014458261438686257 | **yes** | 0.6596051220096709 | 46.621330 |
| 6 | M1109_d6 | **0.6791843032152293** | M1109_d6 | 0.0061963977594369675 | **yes** | 0.6729879054557923 | 109.609539 |
| 7 | M3670_d7, M3686_d7 | **0.6924822313683227** | M3686_d7 (M3670 = 0.7405813207414514) | 0.0026555990397587 | **yes** | 0.6898266323285640 | 260.763098 |

All required d=5,6,7 values strictly exceed `(3/7)^d` (in fact they exceed even at d=4). **Caveat:** this value is the minimum over the five observed codes only; it is not a proved bound valid for all independent sets, not a certified global functional, and **not** a Θ(C₇) bound. Passing the numeric Species-1 inequality is eligibility for verification, not proof.

## Comparison with `canonical_stats.json`

- Every one of the 21 canonical keys per record was recomputed and compared: 12 float fields (absolute difference) and 9 exact fields (`name, d, M, n, independent, adjacent_pairs, heavy_b1_count, heavy_b1_f7_rank, max_nonprincipal_freq`; equality). No canonical key was left uncompared.
- **Max absolute discrepancy over float fields: `1.1102230246251565e-16`**, at `M108_d4.b1_mass_fraction_nonprincipal` (mine 0.6342400396538366 vs canonical 0.6342400396538367; 1 ulp). Per-record float max abs Δ: M108 1.110e-16, M367 6.939e-18, M1109 0.0, M3670 3.469e-18, M3686 0.0.
- **Exact-field mismatches: none** (`exact_mismatches = []`), including `max_nonprincipal_freq` for all five codes and `heavy_b1_count`/`heavy_b1_f7_rank`.
- `all_fields_match: true`.

### Discrepancies / observations

- **No data discrepancy and no failed check** (`passed: true`, `failures: []`).
- Documentation-label note (not a data error): `POD3_DEFINITIONS.md` §2's column `Σ_{χ≠0}|x̂|⁴/M⁴` lists nonprincipal-only values (3.4117, 5.1834, 3.2865, 13.2889, 7.3491), whereas `canonical_stats.json`'s `l4_energy_over_M4` is all-mode (including the principal contribution 1.0): 4.4117, 6.1834, 4.2865, 14.2889, 8.3491. Both are internally consistent; the audit reproduces both.
- Note on ties: the nonprincipal maximum is attained by a conjugate pair (2 maximizers per code); `max_nonprincipal_freq` in canonical_stats records the first in numpy's flat-index order, which is what the audit reproduces.

### Prior-art search

`scripts/archive_search.py` was attempted but cannot run in this macOS checkout: it is hard-coded to `/home/callard/shannon` and tries to create `/System/Volumes/Data/home/callard/shannon/.agents/state`. Fallback: direct read-only SQLite FTS5 queries on `memory/ARCHIVE_INDEX.sqlite` (`mode=ro&immutable=1`, no writes), for queries `3686 Fourier`, `exp111 record`, `seed_d7_3686`, `record codes xhat`, `Bohr heavy b1`, `BOHR LINF` (hits in other pods' worker dirs filtered out). Hits are the master obstruction map (Bucket 18 / exp111), stage-12 seed-preparation files, and Pod-3's own definitions/loader; no earlier zero-shared-code audit of these five codes was found. Queries/hits are recorded in `output.json → prior_art`.

## Runtime (single-threaded CPU, macOS arm64, Python 3.15.0, numpy 2.5.4)

| Code | load | pure-Python direct check | numpy FFT | autocorr check | explicit/ dense DFT | total |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| M108_d4 | 0.0003 s | 0.0043 s | 0.0028 s | 0.0002 s | 0.1658 s | 0.979 s |
| M367_d5 | 0.0006 s | 0.1778 s | 0.0008 s | 0.0011 s | 0.0018 s | 0.199 s |
| M1109_d6 | 0.0028 s | 1.5446 s | 0.0427 s | 0.0230 s | 0.0913 s | 1.744 s |
| M3670_d7 | 0.0940 s | 31.2188 s | 0.2439 s | 0.1382 s | 0.5198 s | 32.702 s |
| M3686_d7 | 0.0279 s | 20.3078 s | 0.0932 s | 0.0962 s | 0.2631 s | 21.106 s |

**Total wall-clock for the whole script (all checks, canonical comparison, prior-art queries, JSON write): 56.76 s.** The pure-Python exact direct check over all `{0,±1}^d` offsets at d=7 accounts for ~51.5 s; the FFT/autocorrelation/explicit-DFT checks together take <2 s.

## What is proved / exact vs. what is numerical

- **Exact integer arithmetic (computer-assisted):** all 5 codes are duplicate-free subsets of `{0,...,6}^d`, all 5, each point parsed without mod-7 reduction, and each has **0 adjacent pairs** by two independent methods (pure-Python set membership for d=4..7 and FFT-autocorrelation integer rounding with certified residual < 2.3e-12). Also `r(0)=M`, `Σr(e)=M²`, and Parseval identity.
- **Numerical (double precision, finite-level):** `max_{χ≠0}|x̂(χ)|/M`, its minimizing frequency, b-shell masses, L⁴ energy, F₇-ranks, and the d=5,6,7 comparisons with `(3/7)^d`. These are cross-validated by explicit sums at 41 frequencies/code, a full dense DFT matrix at d=4, and scipy's second FFT implementation, but no interval arithmetic is claimed.
- **Nothing killed, no candidate proposed.** The audit confirms the Pod-3 canonical record-code data and the arithmetic consistency of the P3-BOHR-LINF numbers; it does not and cannot establish any all-d Θ(C₇) statement.
