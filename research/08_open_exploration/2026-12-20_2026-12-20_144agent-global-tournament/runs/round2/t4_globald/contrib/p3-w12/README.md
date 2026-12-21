# p3-w12 — Round 2 (T-4): corrected scaling/regression audit d=4..7 with d=6 M=1118

**Agent:** `p3-w12` · **Pod:** `pod3_globald` · **Workstream:** `t4_globald` (T-4, ORD-8)
**Status:** `numerical` — **finite-level only**; no Θ(C₇) bound is claimed; `is_candidate = false`, `gate_passed = false`.

This is a corrected rerun of the Round-1 p3-w12 scaling audit. The Round-1 d=6 record
M=1109 is replaced by the SYNC_01 E3 corrected benchmark **M=1118**. All 15 Round-1 margins
plus the supplementary gate-v6 metric `heavy_b1_mass_fraction` (P3-HEAVY-MASS) are recomputed
from the full `7^d` indicator/FFT on the canonical codes d4 108, d5 367, d6 1118, d7 3670/3686.
At each d the minimum over the canonical codes at that d is used (d=7 has two codes).
Round-1 artifacts were read only and are not modified.

## Inputs (all exactly verified: independent, 0 adjacent pairs, Parseval = 1.0)

| canonical code | d | M | path | sha256 |
|---|---:|---:|---|---|
| `M108_d4` | 4 | 108 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` | (see `output.json`) |
| `M367_d5` | 5 | 367 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt` | (see `output.json`) |
| `M1118_d6` | 6 | 1118 | `runs/round1/pod4_witness/data/d6_stage25_1118.txt` | `44dc8835…d8726a` |
| `M3670_d7` | 7 | 3670 | `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` | (see `output.json`) |
| `M3686_d7` | 7 | 3686 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` | (see `output.json`) |

The primary M=1118 code is the pod4 extraction of
`research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json`
(sha256 `0bbc6ad0…020d8f8`, vertices equal, verified in `e3_pair_check.provenance`).
Sensitivity codes (not canonical): the second distinct M=1118 set
`runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt` (from `d6_cycle2_champion.json`,
sha256 `5122a7cc…94e4a885`), and the old Round-1 d=6 code `seed_d6_1109.txt`.

E3 sanity check on the two distinct M=1118 sets: intersection **718**, union **1518**,
both size 1118 — matches SYNC_01 E3 exactly (`e3_pair_check.matches_E3_intersection_718_union_1518 = true`).

Exactness: Round-1 reproduction check re-evaluated d=4,5,7 and the old d=6 (M=1109) code on
all 15 Round-1 margin definitions and obtained **max relative difference 0.0** vs the frozen
Round-1 `output.json` (`round1_reproduction_check.reproduced_within_1e-12 = true`). The old
M=1109 d=6 values match the SYNC_01 Pod-3 gate-v6 table to `≤2.04e-8` absolute (reported
rounding). S3 complex trilinear identity relative error `≤4.02e-16`; two convolution
implementations of `S3_abs` agree to `≤8e-16`; `clique_balance = (3/7)^d − 1/M` to `<7e-18`.

## Definitions (same as Round 1; natural logs; `B₀={0,±1,±2}^d`; `b(χ)` = # coords outside B₀; nonprincipal mass denominator `Σ_{χ'≠0}|x̂(χ')|²`)

1. `bohr_linf = max_{χ≠0}|x̂(χ)|/M`
2. `l4np = Σ_{χ≠0}|x̂|⁴/M⁴`
3. `b1_surplus = nonprincipal b=1 mass fraction − d·2·5^{d−1}/(7^d−1)`
4. `spec_ent = (log(7^d−1) − H(p))/d`, `p(χ)=|x̂|²/Σ_{χ'≠0}|x̂'|²`
5. `clique_balance = (3^d M² − 7^d M)/(7^d M²)`
6. `sixth_moment = Σ_{χ≠0}|x̂|⁶/M⁶`
7. `heavy_rank_frac = rank_{F₇}{χ : b(χ)=1, |x̂|/M ≥ 0.25}/d` (alias `heavy_rank`)
8. `slab3 = max_{j, cyclic 3-window W} Σ_{χ≠0, χ_j∈W}|x̂|²/Σ_{χ'≠0}|x̂'|²`
9. `size_entropy = log 7 − log(M)/d`
10. `fourier_l1l2 = (Σ_{χ≠0}|x̂|/√(Σ_{χ≠0}|x̂|²))^{1/d}`
11. `mean_pair_mutual_info = mean_{i<j} I(X_i;X_j)` in nats, X uniform on the code
12. `ipr_per_coord = (Σ_{χ≠0} p(χ)²)^{1/d}`
13. `collision = (1/7^d)·Σ_χ |x̂(χ)|⁴/M³`
14. `s3_eff = S3/S3_abs`, `S3=7^{2d}M`, `S3_abs=Σ_{a+b+c=0}|x̂(a)||x̂(b)||x̂(c)|` (cyclic convolution)
15. `b0_leakage = Σ_{χ≠0, χ∈B₀^d}|x̂(χ)|²/Σ_{χ'≠0}|x̂'|²`
16. **SUPPLEMENTARY (gate v6 P3-HEAVY-MASS):** `heavy_b1_mass_fraction = Σ_{b(χ)=1, |x̂|/M≥0.25}|x̂|²/Σ_{χ≠0}|x̂|²`

## d = 4..7 scaling table (canonical: d4 108, d5 367, d6 **1118**, d7 min(3670,3686))

Baseline `(3/7)^d` = `0.03373594`, `0.01445826`, `0.006196398`, `0.002655599` at d=4,5,6,7
(root `3/7 = 0.4285714…`). `beats d5/d6/d7` is strict `>` vs baseline. `root_d = value_min^{1/d}`
(`-` if value ≤ 0). `fit` = OLS `exp(slope)` of `log(value_min)` vs d on d=4..7 (4-point diagnostic only).

| margin | d=4 | d=5 | d=6 (M=1118) | d=7 | ratio d5 | ratio d6 | ratio d7 | beats d5/d6/d7 | root d4 | root d5 | root d6 | root d7 | fit rate |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|
| `bohr_linf` | 0.684613 | 0.674063 | 0.643811 | 0.692482 | 46.62 | 103.9 | 260.8 | YYY | 0.9096 | 0.9241 | 0.9292 | 0.9489 | 0.9988 |
| `l4np` | 3.41166 | 5.18343 | 3.17236 | 7.34909 | 358.5 | 512 | 2767 | YYY | 1.3591 | 1.3897 | 1.2122 | 1.3297 | 1.1986 |
| `b1_surplus` | 0.217573 | 0.163759 | 0.0533205 | −0.0651271 | 11.33 | 8.605 | −24.52 | YYN | 0.6830 | 0.6964 | 0.6135 | - | undefined |
| `spec_ent` | 0.469375 | 0.471649 | 0.248339 | 0.391922 | 32.62 | 40.08 | 147.6 | YYY | 0.8277 | 0.8604 | 0.7928 | 0.8748 | 0.8885 |
| `clique_balance` | 0.0244767 | 0.0117335 | 0.00530194 | 0.00238312 | 0.8115 | 0.8556 | 0.8974 | NNN | 0.3955 | 0.4110 | 0.4176 | 0.4220 | 0.4592 |
| `sixth_moment` | 1.11991 | 1.47852 | 0.722073 | 1.22647 | 102.3 | 116.5 | 461.8 | YYY | 1.0287 | 1.0813 | 0.9472 | 1.0296 | 0.9566 |
| `heavy_rank_frac` | 1 | 1 | 1 | 1 | 69.16 | 161.4 | 376.6 | YYY | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| `slab3` | 0.461712 | 0.440066 | 0.46294 | 0.459231 | 30.44 | 74.71 | 172.9 | YYY | 0.8243 | 0.8486 | 0.8795 | 0.8948 | 1.0035 |
| `size_entropy` | 0.775377 | 0.764838 | 0.776027 | 0.772725 | 52.9 | 125.2 | 291 | YYY | 0.9384 | 0.9478 | 0.9586 | 0.9638 | 1.0004 |
| `fourier_l1l2` | 2.35101 | 2.36959 | 2.50466 | 2.32697 | 163.9 | 404.2 | 876.3 | YYY | 1.2383 | 1.1883 | 1.1654 | 1.1282 | 1.0025 |
| `mean_pair_mutual_info` | 0.0512266 | 0.00547644 | 0.0208874 | 0.0658375 | 0.3788 | 3.371 | 24.79 | NYY | 0.4757 | 0.3529 | 0.5248 | 0.6780 | 1.2326 |
| `ipr_per_coord` | 0.294952 | 0.303689 | 0.257571 | 0.283873 | 21 | 41.57 | 106.9 | YYY | 0.7369 | 0.7879 | 0.7977 | 0.8354 | 0.9724 |
| `collision` | 0.198442 | 0.135022 | 0.0396493 | 0.0373687 | 9.339 | 6.399 | 14.07 | YYY | 0.6674 | 0.6700 | 0.5839 | 0.6253 | 0.5361 |
| `s3_eff` | 0.351807 | 0.240658 | 0.0795177 | 0.0947139 | 16.65 | 12.83 | 35.67 | YYY | 0.7702 | 0.7521 | 0.6558 | 0.7141 | 0.6039 |
| `b0_leakage` | 0.0692863 | 0.0599291 | 0.0458955 | 0.0175091 | 4.145 | 7.407 | 6.593 | YYY | 0.5131 | 0.5695 | 0.5984 | 0.5611 | 0.6445 |
| *supp* `heavy_b1_mass_fraction` | 0.412204 | 0.290686 | 0.0970539 | 0.0556978 | 12.22 | 15.66 | 20.97 | YYY | 0.8013 | 0.7811 | 0.6779 | 0.6620 | 0.4916 |

Exact 60-row `scaling_table` (15 margins × d=4..7; `value_min`, `min_code`, `values_by_code`,
`baseline`, `baseline_exact`, `ratio_value_over_baseline`, `beats_baseline`,
`v6_relative_margin_beat`, `root_d`, `root_over_local_root`, `rate_class`) is in `output.json`.

## Plain lists: strict beats of (3/7)^d at d=5,6,7 (corrected d=6 = 1118)

**Strictly beat at ALL of d=5,6,7 (12 of 15):**
`bohr_linf`, `l4np`, `spec_ent`, `sixth_moment`, `heavy_rank_frac`, `slab3`, `size_entropy`,
`fourier_l1l2`, `ipr_per_coord`, `collision`, `s3_eff`, `b0_leakage`.

**Do NOT strictly beat at all of d=5,6,7 (3 of 15):**
- `b1_surplus` — beats d=5 (ratio 11.33), d=6 (ratio 8.605 after correction), fails d=7
  (minimum −0.0651271 < 0; ratio −24.52); no positive root/fit at d=7.
- `clique_balance` — fails at d=4,5,6,7; exactly `(3/7)^d − 1/M` (ratio 0.8115, 0.8556, 0.8974
  at d=5,6,7; roots all `< 3/7`).
- `mean_pair_mutual_info` — beats d=4,6,7, fails d=5 (0.00547644 vs 0.01445826, ratio 0.3788,
  root 0.3529 `< 3/7`); non-monotone.

**Per-dimension nonbeats:** d=4 `clique_balance`; d=5 `clique_balance` + `mean_pair_mutual_info`;
d=6 `clique_balance`; d=7 `b1_surplus` + `clique_balance`.
**No strict-beat status changed vs Round 1:** `d6_beat_flips_1109_to_1118 = []`,
`strict_beat_all567_set_changed = false`, and the second M=1118 variant (cycle2) also gives
no flips (`beat_flips_cycle2_vs_primary = []`). Supplementary `heavy_b1_mass_fraction`
beats at all d=4..7 as well.

## Which d=6 values change when M=1109 → M=1118

16 values are reported (15 portfolio + supplementary). **15 of 16 change**; only
`heavy_rank_frac` is unchanged (still exactly 1.0, full rank 6/6). Full table from `output.json`
(`d6_comparison.per_margin`), canonical `M1118_d6` = primary stage25 1118 code; `cycle2` is the
second distinct 1118 code (sensitivity); T/F = beats baseline at d=6 (old/new); `v6 T/T` =
passes exact gate-v6 relative margin `value > (3/7)^d·(1+1e-9)` at d=6 (old/new).

| margin | M=1109 d6 | M=1118 d6 | Δ abs | Δ rel | M=1118 cycle2 | beat old/new | v6 beat old/new | ratio new | root new |
|---|---:|---:|---:|---:|---:|:---:|:---:|---:|---:|
| `bohr_linf` | 0.679184303 | 0.643811095 | −0.0353732 | −5.2082% | 0.651090271 | T/T | T/T | 103.9 | 0.929237 |
| `l4np` | 3.2865403 | 3.17236046 | −0.11418 | −3.4742% | 3.23272155 | T/T | T/T | 512 | 1.212171 |
| `b1_surplus` | 0.0346156261 | 0.0533204931 | +0.0187049 | +54.0359% | 0.0549421315 | T/T | T/T | 8.605 | 0.613502 |
| `spec_ent` | 0.324916773 | 0.248338669 | −0.0765781 | −23.5685% | 0.2506601 | T/T | T/T | 40.08 | 0.792819 |
| `clique_balance` | 0.0052946845 | 0.00530194338 | +7.25887e-06 | +0.1371% | 0.00530194338 | F/F | F/F | 0.8556 | 0.417580 |
| `sixth_moment` | 0.485434099 | 0.722073108 | +0.236639 | +48.7479% | 0.733641368 | T/T | T/T | 116.5 | 0.947175 |
| `heavy_rank_frac` | 1 | 1 | 0 | 0.0000% | 1 | T/T | T/T | 161.4 | 1.000000 |
| `slab3` | 0.474049367 | 0.462940205 | −0.0111092 | −2.3435% | 0.463847299 | T/T | T/T | 74.71 | 0.879537 |
| `size_entropy` | 0.777374484 | 0.776027373 | −0.00134711 | −0.1733% | 0.776027373 | T/T | T/T | 125.2 | 0.958619 |
| `fourier_l1l2` | 2.45460218 | 2.50466189 | +0.0500597 | +2.0394% | 2.5041869 | T/T | T/T | 404.2 | 1.165355 |
| `mean_pair_mutual_info` | 0.00734623472 | 0.0208873516 | +0.0135411 | +184.3273% | 0.0195801328 | T/T | T/T | 3.371 | 0.524784 |
| `ipr_per_coord` | 0.258389783 | 0.257571139 | −0.000818645 | −0.3168% | 0.258381546 | T/T | T/T | 41.57 | 0.797657 |
| `collision` | 0.0404064054 | 0.0396492872 | −0.000757118 | −1.8738% | 0.0402228892 | T/T | T/T | 6.399 | 0.583946 |
| `s3_eff` | 0.110718005 | 0.0795177356 | −0.0312003 | −28.1799% | 0.079851486 | T/T | T/T | 12.83 | 0.655759 |
| `b0_leakage` | 0.0386888173 | 0.0458955285 | +0.00720671 | +18.6274% | 0.0459853962 | T/T | T/T | 7.407 | 0.598359 |
| *supp* `heavy_b1_mass_fraction` | 0.0792004444 | 0.0970539305 | +0.0178535 | +22.5422% | 0.0985007309 | T/T | T/T | 15.66 | 0.677905 |

Largest relative changes: `mean_pair_mutual_info` +184.3%, `b1_surplus` +54.0%,
`sixth_moment` +48.7%, `s3_eff` −28.2%, `spec_ent` −23.6%, `heavy_b1_mass_fraction` +22.5%,
`b0_leakage` +18.6%; smallest nonzero: `size_entropy` −0.17%, `ipr_per_coord` −0.32%,
`slab3` −2.34%, `collision` −1.87%.

**Beat flips: none.** At d=6 every margin that beat `(3/7)^6` under M=1109 also beats it under
M=1118, and `clique_balance` still fails; no exact gate-v6 relative-margin status flips either
(`d6_v6_relative_margin_flips = []`). The all-d5/d6/d7 strict-beat set is identical
(12 margins), so the Round-1 conclusion is robust to the E3 correction. The second M=1118
variant (cycle2) differs from the primary 1118 code by ≤6.3% per margin (largest
`mean_pair_mutual_info` −6.26%, most ≤2%) and also produces **no status flips**.

## Gate v6 margin check (13 Pod-3 gate-only passers from SYNC_01 §1)

Values at d4, d5, d6(old), d6(new canonical), d7=min(3670,3686); old/new = passes exact
gate-v6 relative-margin beat at all of d=5,6,7. Old d=6 values reproduce SYNC_01's table to
`≤2.04e-8` absolute (max over the 13).

| candidate_id | margin | d4 | d5 | d6 M=1109 | d6 M=1118 | d7_min | v6 all old/new | d6 flip |
|---|---|---:|---:|---:|---:|---:|:---:|:---:|
| `P3-B0-LEAK` | `b0_leakage` | 0.0692863381 | 0.0599291179 | 0.0386888173 | 0.0458955285 | 0.0175091046 | True/True | False |
| `P3-BOHR-LINF` | `bohr_linf` | 0.684613035 | 0.674063383 | 0.679184303 | 0.643811095 | 0.692482231 | True/True | False |
| `P3-BOHR-RANK` | `heavy_rank_frac` | 1 | 1 | 1 | 1 | 1 | True/True | False |
| `P3-COLLISION` | `collision` | 0.198442184 | 0.135022263 | 0.0404064054 | 0.0396492872 | 0.0373687087 | True/True | False |
| `P3-FOURIER-L1L2` | `fourier_l1l2` | 2.35100852 | 2.36958871 | 2.45460218 | 2.50466189 | 2.32697496 | True/True | False |
| `P3-HEAVY-MASS` | `heavy_b1_mass_fraction` | 0.41220422 | 0.290685794 | 0.0792004444 | 0.0970539305 | 0.0556977546 | True/True | False |
| `P3-IPR` | `ipr_per_coord` | 0.29495204 | 0.303689072 | 0.258389783 | 0.257571139 | 0.283872933 | True/True | False |
| `P3-L4-ENERGY` | `l4np` | 3.41166373 | 5.18343101 | 3.2865403 | 3.17236046 | 7.34908803 | True/True | False |
| `P3-PHASE-KILL` | `s3_eff` | 0.35180717 | 0.24065781 | 0.110718005 | 0.0795177356 | 0.0947138843 | True/True | False |
| `P3-SIXTH-MOMENT` | `sixth_moment` | 1.11991462 | 1.47851795 | 0.485434099 | 0.722073108 | 1.22646998 | True/True | False |
| `P3-SIZE-ENTROPY` | `size_entropy` | 0.775377342 | 0.764837779 | 0.777374484 | 0.776027373 | 0.772724844 | True/True | False |
| `P3-SLAB3` | `slab3` | 0.461711727 | 0.440066397 | 0.474049367 | 0.462940205 | 0.459230887 | True/True | False |
| `P3-SPEC-ENTROPY` | `spec_ent` | 0.469375436 | 0.471649277 | 0.324916773 | 0.248338669 | 0.391922003 | True/True | False |

All 13 still clear the formal v6 gate at d=5,6,7 after the correction (unchanged status: they
were gate-only finite-level diagnostics before and remain so; no proof-verified survivor is
created by this correction).

## Rescaling / size-artifact audit (`scaling_artifact_audit`)

- The size change M 1109 → 1118 is only `+0.8115%` (M^(1/6) 3.217278 → 3.221615, `+0.1348%`),
  yet margins move by up to `+184%` (`mean_pair_mutual_info`), `+54%` (`b1_surplus`), `+49%`
  (`sixth_moment`), `−28%` (`s3_eff`): the margins are O(1)/structure-sensitive diagnostics of
  the particular code, not smooth functions of M. Log-log elasticities to M at d=6 range from
  −41 (`s3_eff`) to +129 (`mean_pair_mutual_info`), with `size_entropy` ≈ −0.21 and
  `clique_balance` ≈ +0.17 the least sensitive. `heavy_rank_frac` is exactly size-insensitive
  at its saturated value 1.0.
- Per-margin OLS fit rates on d=4..7 (with M=1118 at d=6): 14/15 have positive defined fits and
  all 14 fit rates exceed `3/7`; `b1_surplus` is undefined because its d=7 value is negative.
  The ranking of rates is essentially unchanged from Round 1.
- Per-dimension roots and scaling kinds (`scaling_artifact_audit.per_margin`):
  - `heavy_rank_frac`: **saturated constant 1** (all d roots = 1.0; full F₇ rank d/d).
  - `bohr_linf`, `slab3`, `size_entropy`, `fourier_l1l2`: **O(1) bounded** over d=4..7
    (max/min < 1.15); `slab3 ≥ 3/7` structurally for every code (7-window average = 3/7);
    any of these beats the exponentially decaying baseline `(3/7)^d` trivially at every
    sufficiently large d.
  - `l4np`: values > 3 at all d (grows / nondecaying); roots > 1.2 > 3/7.
  - `spec_ent`, `sixth_moment`, `ipr_per_coord`, `collision`, `s3_eff`, `b0_leakage`,
    `heavy_b1_mass_fraction`: OLS fit rates in (3/7, 1) — slower than `(3/7)^d` on this window,
    but still finite-level diagnostics.
  - `mean_pair_mutual_info`: small non-monotone pair mutual information (fails d=5; d=6 changes
    by +184% but stays above its baseline; one strongly coupled coordinate pair dominates at
    d=7 and is code-dependent).
  - `b1_surplus`: positive at d=4,5,6 but negative at d=7 on both M=3670 and M=3686; log fit
    undefined.
  - `clique_balance`: exact identity `(3/7)^d − 1/M < (3/7)^d`, so it can never strictly beat
    the baseline; ratio approaches 1 from below.
- **Conclusion of the audit:** the apparent gains over `(3/7)^d` are rescaling artifacts of
  comparing the exponentially decaying local-conditioning baseline with O(1), growing,
  saturated, or subexponentially decaying margins. Replacing M=1109 by M=1118 changes d=6
  values materially (15/16 values move, several by 18–184%) but **flips no beat status, no
  v6 relative-margin status, and no all-d5/d6/d7 membership**. The corrected benchmark
  changes the numbers, not the qualitative audit conclusion; no all-d obstruction or Θ(C₇)
  bound is produced.

## Prior art / closed buckets

Closest buckets: **18** (Bohr/heavy-mode structure), **22** (S3 efficiency, B0 leakage),
**12** (L4 additive energy), **21** (g-Parseval water-filling), **20** (ell-infinity /
degree-2 optimal face), **27** (fixed-level asymptotic decay baseline). No new mechanism or
candidate is proposed; this is a numerical correction/scaling audit (`is_candidate: false`).
SYNC_01 §1/§3 (E3 correction) and the frozen Round-1 p3-w12 output are the direct references.
Prior-art CLI (`scripts/archive_search.py`) is unusable in this macOS checkout (hardcoded
Linux state path); prior-art checks were direct reads/greps of SYNC_01.md and the master map.

## Reproduction

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t4_globald/contrib/p3-w12
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

`script.py` exits 0 (runtime ≈ 8–12 s), is warning-free under `-W error`, prints one JSON object
to stdout; `output.json` is the exact captured stdout. Files in this directory:
`script.py`, `output.json`, `submission.json`, `README.md`.
