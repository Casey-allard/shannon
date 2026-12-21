# p3-w12 — Dimensional scaling audit across the Pod-3 margin portfolio

**Agent:** `p3-w12` (`pod3_globald`, subteam `scaling_analysis`)
**Status:** `numerical` — **finite-level only**; no Θ(C₇) bound is claimed; `is_candidate = false`, `gate_passed = false`.

This is a diagnostic audit, not a Species 1 candidate. For the five staged record codes
(`d4 M108`, `d5 M367`, `d6 M1109`, `d7 M3670`, `d7 M3686`) it computes 15 candidate margins
from the full `7^d` indicator/FFT, takes at each `d` the minimum over staged codes at that `d`,
and compares the result with the local-conditioning baseline `(3/7)^d`.

## Inputs and exactness checks

| Record | d | M | input path | independent | adjacent pairs | Parseval `Σ|ŷ|²/(7^d M)` |
|---|---:|---:|---|---|---:|---:|
| `M108_d4` | 4 | 108 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` | true | 0 | 1.0 |
| `M367_d5` | 5 | 367 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt` | true | 0 | 1.0 |
| `M1109_d6` | 6 | 1109 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt` | true | 0 | 1.0 |
| `M3670_d7` | 7 | 3670 | `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` | true | 0 | 1.0 |
| `M3686_d7` | 7 | 3686 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` | true | 0 | 1.0 |

Loaded read-only through `pod3_globald/lib/seed_io.py` (`load_points`, `independence_audit`,
`indicator`, `fourier`; all five independence audits pass with 0 adjacent pairs).
Cross-checks: the canonical-stat fields `max_nonprincipal_abs_xhat_over_M`,
`l4_energy_over_M4`, `b1_mass_fraction_nonprincipal`, `b0_nonprincipal_mass_fraction`,
`heavy_b1_count`, `heavy_b1_f7_rank` agree with `pod3_globald/canonical_stats.json` on all
five records to `<1e-9` relative; `clique_balance = (3/7)^d − 1/M` holds to `<7e-18`;
`slab3 ≥ 3/7` on every record; the complex trilinear identity
`Σ_{a+b+c=0} x̂(a)x̂(b)x̂(c) = 7^{2d} M` holds to relative error `≤4.02e-16`; the two
convolution implementations of `S3_abs` agree to `≤7.9e-16` relative.

## Definitions (all characters χ ∈ Z₇^d; x̂ unnormalised DFT; natural logs)

`B₀ = {0,±1,±2}^d`; `b(χ)` = number of coordinates of χ outside `B₀` (i.e. equal to ±3);
nonprincipal Fourier mass denominator `Σ_{χ'≠0} |x̂(χ')|²`.

1. `bohr_linf = max_{χ≠0} |x̂(χ)|/M`
2. `l4np = Σ_{χ≠0} |x̂|⁴/M⁴`
3. `b1_surplus = [Σ_{b(χ)=1}|x̂|² / Σ_{χ≠0}|x̂|²] − d·2·5^{d−1}/(7^d−1)`
4. `spec_ent = (log(7^d−1) − H(p))/d`, `p(χ)=|x̂|²/Σ_{χ'≠0}|x̂'|²`
5. `clique_balance = (3^d M² − 7^d M)/(7^d M²)`
6. `sixth_moment = Σ_{χ≠0}|x̂|⁶/M⁶`
7. `heavy_rank_frac = rank_{F₇}{χ : b(χ)=1, |x̂|/M ≥ 0.25}/d`
8. `slab3 = max_{j, cyclic 3-window W} Σ_{χ≠0, χ_j∈W}|x̂|² / Σ_{χ'≠0}|x̂'|²`
9. `size_entropy = log 7 − log(M)/d`
10. `fourier_l1l2 = (Σ_{χ≠0}|x̂| / √(Σ_{χ≠0}|x̂|²))^{1/d}`
11. `mean_pair_mutual_info = mean_{i<j} I(X_i;X_j)` in nats, X uniform on the code
12. `ipr_per_coord = (Σ_{χ≠0} p(χ)²)^{1/d}`
13. `collision = (1/7^d)·Σ_χ |x̂(χ)|⁴/M³`
14. `s3_eff = S3/S3_abs`, `S3 = 7^{2d}M`, `S3_abs = Σ_{a+b+c=0}|x̂(a)||x̂(b)||x̂(c)|` (triple cyclic convolution)
15. `b0_leakage = Σ_{χ≠0, χ∈B₀^d}|x̂(χ)|² / Σ_{χ'≠0}|x̂'|²`

## d = 4..7 scaling table (min over staged codes at each d)

Baseline `(3/7)^d` at d=4,5,6,7: `0.03373594`, `0.01445826`, `0.006196398`, `0.002655599`;
its per-dimension root is always `3/7 = 0.4285714…`.
`beats d5/d6/d7` is strict `>`: Y = beats, N = does not. `root_d = value_min^{1/d}` (`-` when value ≤ 0).
`OLS fit rate` = `exp(slope)` of `log(value_min)` vs `d` on d=4..7 (4-point diagnostic only).

| margin | d=4 value | d=5 value | d=6 value | d=7 value | ratio d5 | ratio d6 | ratio d7 | beats d5/d6/d7 | root d4 | root d5 | root d6 | root d7 | OLS fit rate | root > 3/7 at d5,d6,d7 |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|:---:|
| `bohr_linf` | 0.684613 | 0.674063 | 0.679184 | 0.692482 | 46.62 | 109.6 | 260.8 | YYY | 0.9096 | 0.9241 | 0.9376 | 0.9489 | 1.0042 | yes |
| `l4np` | 3.41166 | 5.18343 | 3.28654 | 7.34909 | 358.5 | 530.4 | 2767 | YYY | 1.3591 | 1.3897 | 1.2193 | 1.3297 | 1.2028 | yes |
| `b1_surplus` | 0.217573 | 0.163759 | 0.0346156 | −0.0651271 | 11.33 | 5.586 | −24.52 | YYN | 0.6830 | 0.6964 | 0.5709 | - | undefined | no (d7) |
| `spec_ent` | 0.469375 | 0.471649 | 0.324917 | 0.391922 | 32.62 | 52.44 | 147.6 | YYY | 0.8277 | 0.8604 | 0.8291 | 0.8748 | 0.9127 | yes |
| `clique_balance` | 0.0244767 | 0.0117335 | 0.00529468 | 0.00238312 | 0.8115 | 0.8545 | 0.8974 | NNN | 0.3955 | 0.4110 | 0.4175 | 0.4220 | 0.4592 | no (all) |
| `sixth_moment` | 1.11991 | 1.47852 | 0.485434 | 1.22647 | 102.3 | 78.34 | 461.8 | YYY | 1.0287 | 1.0813 | 0.8865 | 1.0296 | 0.9193 | yes |
| `heavy_rank_frac` | 1 | 1 | 1 | 1 | 69.16 | 161.4 | 376.6 | YYY | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | yes |
| `slab3` | 0.461712 | 0.440066 | 0.474049 | 0.459231 | 30.44 | 76.5 | 172.9 | YYY | 0.8243 | 0.8486 | 0.8830 | 0.8948 | 1.0058 | yes |
| `size_entropy` | 0.775377 | 0.764838 | 0.777374 | 0.772725 | 52.9 | 125.5 | 291 | YYY | 0.9384 | 0.9478 | 0.9589 | 0.9638 | 1.0006 | yes |
| `fourier_l1l2` | 2.35101 | 2.36959 | 2.4546 | 2.32697 | 163.9 | 396.1 | 876.3 | YYY | 1.2383 | 1.1883 | 1.1614 | 1.1282 | 1.0004 | yes |
| `mean_pair_mutual_info` | 0.0512266 | 0.00547644 | 0.00734623 | 0.0658375 | 0.3788 | 1.186 | 24.79 | NYY | 0.4757 | 0.3529 | 0.4409 | 0.6780 | 1.1103 | no (d5) |
| `ipr_per_coord` | 0.294952 | 0.303689 | 0.25839 | 0.283873 | 21 | 41.7 | 106.9 | YYY | 0.7369 | 0.7879 | 0.7981 | 0.8354 | 0.9727 | yes |
| `collision` | 0.198442 | 0.135022 | 0.0404064 | 0.0373687 | 9.339 | 6.521 | 14.07 | YYY | 0.6674 | 0.6700 | 0.5858 | 0.6253 | 0.5371 | yes |
| `s3_eff` | 0.351807 | 0.240658 | 0.110718 | 0.0947139 | 16.65 | 17.87 | 35.67 | YYY | 0.7702 | 0.7521 | 0.6930 | 0.7141 | 0.6242 | yes |
| `b0_leakage` | 0.0692863 | 0.0599291 | 0.0386888 | 0.0175091 | 4.145 | 6.244 | 6.593 | YYY | 0.5131 | 0.5695 | 0.5816 | 0.5611 | 0.6335 | yes |

Exact per-(margin,d) rows, including `value_min`, `min_code`, `values_by_code`, `baseline`,
`ratio`, `beats_baseline`, `root_d`, `root_over_local_root`, and `rate_class`, are in
`output.json` under `scaling_table` (60 rows) and `rate_fits` (per-margin OLS fit).

## Plain lists: which margins strictly beat (3/7)^d at d = 5, 6, 7

**Strictly beat `(3/7)^d` at all of d = 5, 6, 7 (12 of 15):**
`bohr_linf`, `l4np`, `spec_ent`, `sixth_moment`, `heavy_rank_frac`, `slab3`, `size_entropy`,
`fourier_l1l2`, `ipr_per_coord`, `collision`, `s3_eff`, `b0_leakage`.

**Do NOT strictly beat `(3/7)^d` at all of d = 5, 6, 7 (3 of 15):**
- `b1_surplus` — beats at d=5 (ratio 11.33) and d=6 (ratio 5.586), but at d=7 the minimum over
  codes is **negative** (M3670: −0.065127; M3686: −0.023756), so it fails at d=7 (ratio −24.52);
  no positive geometric root and no log-linear fit exist at d=7.
- `clique_balance` — fails at d=4,5,6,7; exactly `(3/7)^d − 1/M` is strictly below the baseline
  everywhere (ratios 0.7255, 0.8115, 0.8545, 0.8974 at d=4..7; roots 0.3955, 0.4110, 0.4175,
  0.4220 all `< 3/7 ≈ 0.4286`).
- `mean_pair_mutual_info` — beats at d=4,6,7 but fails at d=5 (value 0.00547644 vs baseline
  0.01445826, ratio 0.3788, root 0.3529 `< 3/7`); non-monotone across d.

**Per-dimension exceptions (beyond the three above):** at d=4 only `clique_balance` fails; at
d=6 only `clique_balance` fails; at d=7 `b1_surplus` and `clique_balance` fail; at d=5
`clique_balance` and `mean_pair_mutual_info` fail. Thus d=5 has 13/15 margins beating, and
d=6 and d=7 each have 14/15 beating.

## Rate consistency (`root_d = value_min^{1/d}` vs 3/7)

For positive values, `root_d > 3/7` is algebraically equivalent to `value_min > (3/7)^d`.
- **Consistent with a rate `> 3/7` at all of d=5,6,7:** the same 12 margins listed above
  (their roots at d=5,6,7 are all strictly above 0.4285714).
- **`b1_surplus`:** consistent with rate `> 3/7` at d=5,6 only; at d=7 the value is negative, hence
  **not consistent with a rate > 3/7** at d=7 (`rate_class = "<=3/7"` in `output.json`).
- **`clique_balance`:** roots 0.3955, 0.4110, 0.4175, 0.4220 at d=4..7 are all `<= 3/7`; it decays
  at rate approaching `3/7` from below (OLS fit rate 0.4592 happens to exceed 3/7 on the 4-point
  window because the ratio `value/baseline → 1`, but no finite d strictly beats the baseline).
- **`mean_pair_mutual_info`:** mixed; d5 root 0.3529 is `<= 3/7`, while d4,d6,d7 roots exceed 3/7
  (OLS fit rate 1.1103 is an artifact of the non-monotone d5 dip; the 4-point fit is diagnostic only).
- **OLS log-linear fit rate `> 3/7`** for 14/15 margins with a defined positive fit (all except
  `b1_surplus`, whose fit is undefined because of the negative d=7 value). The fit is a
  four-point finite-level summary and is not an asymptotic theorem.

## What the audit shows (and what it kills)

- The `(3/7)^d` baseline is exponentially decaying. Any margin that is `O(1)`, grows, or decays
  only polynomially/logarithmically in `d` beats it automatically at finite `d`; e.g.
  `bohr_linf`, `size_entropy`, `heavy_rank_frac`, `slab3`, `fourier_l1l2`, `l4np`, `sixth_moment`,
  `spec_ent`, `ipr_per_coord`, `collision`, `s3_eff`, `b0_leakage` all do so here. Such a finite-level
  beat is **not** a global-in-d obstruction and **not** a Θ(C₇) bound.
- `clique_balance` is analytically `(3/7)^d − 1/M`, so it can never strictly beat its baseline.
- `b1_surplus` is not even positive at d=7 on the staged codes (the minimum is attained by
  M3670 at −0.0651; M3686 is −0.0238), so it cannot be a higher-is-better margin at d=7 as
  currently defined.
- `mean_pair_mutual_info` is small and non-monotone: mean pair MI is 0.0512, 0.00548, 0.00735
  0.0658 at d=4..7 (the d=5 record has nearly independent coordinate pairs; at d=7 the mean is
  dominated by one strongly coupled pair in each code while the other 20 pairs are nearly
  independent).
- `heavy_rank_frac` saturates at 1.0 for every record (full F₇ rank `d/d`), as reported by exp111.
- `slab3` is bounded below by `3/7` for every code (the seven cyclic 3-windows for a fixed
  coordinate cover every character exactly three times, so their average mass fraction is
  `3/7`), so its beat of `(3/7)^d` is structural/trivial.
- `s3_eff` here is the assignment's all-modes ratio `S3/S3_abs` with `S3 = 7^{2d}M`; the value
  for `M3686_d7` is `0.09471` (and `0.16713` for `M3670_d7`). This is a different object from
  the B₀*-weighted `eff_0 = 0.1003` quoted for Bucket 22 / exp122 (and reproduced by same-pod
  p3_w11), so the two numbers should not be conflated.

## Prior-art / closed-bucket note

Closest closed buckets: **18** (multi-mode Bohr-set dichotomy / Bohr bias), **22** (naive 3-point
`S3` efficiency and B₀ leakage), **12** (L⁴ additive energy / Cauchy–Schwarz), **21** (pure
g-Parseval water-filling), **20** (ℓ∞ / degree-2 optimal-face), **27** (fixed-level Terwilliger
asymptotic decay baseline). This submission proposes no new bound and is `is_candidate: false`;
it only audits existing margins' finite-level scaling. Archive search attempted via
`scripts/archive_search.py` with queries on Bohr bias, spectral entropy, mutual information,
additive energy/collision/sixth moment, B0 leakage/S3 efficiency, slab/window Fourier mass, and
Bohr-set dichotomy; in this macOS checkout that CLI fails on a hardcoded Linux state path, so
prior-art checks were done by direct grep of `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
and same-pod references.

## Reproduction

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/workers_lead/p3-w12
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

`script.py` exits 0 (runtime ≈ 7.6 s on this machine), is warning-free under `-W error`, and
writes its single JSON object to stdout; `output.json` is the exact captured stdout.
Files: `script.py`, `output.json`, `submission.json`, `README.md`.
