# p3-w21 — Round 2 T-4: corrected-benchmark scaling/rate audit (d=4..7, d6 M=1118)

**Agent:** `p3-w21` · **Pod:** `pod3_globald` · **Workstream:** `t4_globald` (T-4, ORD-8)
**Status:** `numerical`, finite-level only · **`is_candidate: false`**, **`gate_passed: false`** ·
**No Θ(C₇) bound, no all-d theorem, no corridor move.**

Deliverables in this directory: `script.py`, `output.json` (exact captured stdout),
`scaling_table.json` (machine-readable table), `submission.json`, `README.md`.
Runs in ~1.5–1.8 s, exit 0, warning-free under `-W error`, no `__pycache__`/binaries.

## 1. Corrected benchmark (SYNC_01 E3)

The only change from Round 1 is **d=6 M=1118 replaces M=1109**. Five canonical records
are used; the two distinct verified size-1118 d6 sets are both included at d6:

| code | d | M | path (repo-relative) | sha256 |
|---|---:|---:|---|---|
| M108_d4 | 4 | 108 | research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt | fe438f33… |
| M367_d5 | 5 | 367 | research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt | d10f43a2… |
| M1118_d6_chiral | 6 | 1118 | runs/round1/pod4_witness/data/d6_stage25_1118.txt | 44dc8835… |
| M1118_d6_cycle2 | 6 | 1118 | runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt | e66ea058… |
| M3670_d7 | 7 | 3670 | research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json | 6c167dea… |
| M3686_d7 | 7 | 3686 | research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt | a03c2231… |

E3 pair check recomputed: the two M=1118 sets intersect in **718** and have union **1518**
(`both_size_1118=true`, `matches_E3_intersection_718_union_1518=true`). All six codes are
independently re-verified here: 0 adjacent pairs, autocorrelation rounding residual
≤ 2.3e-12, Parseval relative error ≤ 1.2e-16. Old d6 M=1109 was **not** used.

**Policy.** Primary value at d = minimum over all corrected verified codes at d, so d6
uses both distinct M=1118 sets and d7 uses M=3670/M=3686. An alternative chiral-only-d6
series is also stored. The two policies differ only at d6 for `fourier_l1l2` (cycle2
2.5041869 < chiral 2.5046619) and `shearer_bregman_tc_per_coord` (cycle2 0.0819275 <
chiral 0.0821890); all required values otherwise coincide.

## 2. Margins audited

Per code, from the full 7^d indicator/FFT (unnormalised `xhat`, `p(chi)=|xhat|²/Σ_{χ'≠0}|xhat|²`):

1. `bohr_linf` = max_{χ≠0}|xhat(χ)|/M
2. `l4_nonprincipal` = Σ_{χ≠0}|xhat|⁴/M⁴ = L4_total − 1
3. `spec_entropy_deficit` = (log(7^d−1) − H(p))/d, nats per coordinate
4. `sixth_moment` = Σ_{χ≠0}|xhat|⁶/M⁶
5. `heavy_rank` = rank_{F7}{χ: b(χ)=1, |xhat|/M ≥ 0.25}/d
6. `slab3` = max over coordinate j and cyclic 3-window W of nonprincipal mass with χ_j∈W
7. `size_entropy` = log 7 − log(M)/d
8. `fourier_l1l2` = (Σ_{χ≠0}|xhat|/√Σ_{χ≠0}|xhat|²)^{1/d}
9. `ipr` = (Σ_{χ≠0} p(χ)²)^{1/d} (the Round-1 P3-IPR per-coordinate margin; raw IPR is auxiliary `ipr_raw`)
10. `collision` = Σ_χ|xhat(χ)|⁴/(7^d M³) = E_add/M³
11. `s3_eff` = S3/S3_abs, S3=7^{2d}M, S3_abs=Σ_{a+b+c=0}|xhat(a)||xhat(b)||xhat(c)|
12. `b0_leakage` = nonprincipal mass with χ∈B₀^d, B₀={0,±1,±2}^d

Two new T-4 margins found in the contrib tree were also computed from scratch:
`entropy_clique_slack_per_coordinate` = log(7/2) − log(M)/d (= `size_entropy` − log 2;
p3-w18 `T4-ENTROPY-FOURIER`) and `shearer_bregman_tc_per_coord` = TC(U)/d with
X uniform on I, V uniform on {0,1}^d, U=X−V mod 7, TC(U)=Σ_i H(U_i)−logM−d log2
(p3-w06 `T4-SHEARER-TC-1118`). `T4-BOHR-LINF-1118` (p3-w23) is a corrected alias of
`bohr_linf`. Supplementary Round-1 rows `heavy_b1_mass_fraction`, `b1_surplus`, `ipr_raw`
are also stored.

## 3. Main table (primary min over corrected codes at each d)

Baseline `(3/7)^d`: d4 `0.0337359434`, d5 `0.0144582614`, d6 `0.0061963978`, d7 `0.0026555990`.
Per-d root is `value^(1/d)`; OLS rate is `exp(slope)` of `log(value)` vs `d` on d=4..7.

| margin | d4 | d5 | d6 (M=1118) | d7 | root d4 | root d5 | root d6 | root d7 | OLS rate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `bohr_linf` | 0.684613035 | 0.674063383 | 0.643811095 | 0.692482231 | 0.909623 | 0.924145 | 0.929237 | 0.948858 | 0.998837 |
| `l4_nonprincipal` | 3.411663730 | 5.183431007 | 3.172360460 | 7.349088025 | 1.359069 | 1.389708 | 1.212171 | 1.329682 | 1.198551 |
| `spec_entropy_deficit` | 0.469375436 | 0.471649277 | 0.248338669 | 0.391922003 | 0.827714 | 0.860446 | 0.792819 | 0.874753 | 0.888477 |
| `sixth_moment` | 1.119914621 | 1.478517948 | 0.722073108 | 1.226469976 | 1.028718 | 1.081348 | 0.947175 | 1.029592 | 0.956571 |
| `heavy_rank` | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1.000000 |
| `slab3` | 0.461711727 | 0.440066397 | 0.462940205 | 0.459230887 | 0.824314 | 0.848601 | 0.879537 | 0.894785 | 1.003457 |
| `size_entropy` | 0.775377342 | 0.764837779 | 0.776027373 | 0.772724844 | 0.938379 | 0.947794 | 0.958619 | 0.963837 | 1.000424 |
| `fourier_l1l2` | 2.351008521 | 2.369588713 | 2.504186900 | 2.326974956 | 1.238265 | 1.188323 | 1.165318 | 1.128233 | 1.002445 |
| `ipr` | 0.294952040 | 0.303689072 | 0.257571139 | 0.283872933 | 0.736950 | 0.787927 | 0.797657 | 0.835362 | 0.972431 |
| `collision` | 0.198442184 | 0.135022263 | 0.039649287 | 0.037368709 | 0.667434 | 0.670010 | 0.583946 | 0.625277 | 0.536099 |
| `s3_eff` | 0.351807170 | 0.240657810 | 0.079517736 | 0.094713884 | 0.770152 | 0.752108 | 0.655759 | 0.714124 | 0.603864 |
| `b0_leakage` | 0.069286338 | 0.059929118 | 0.045895528 | 0.017509105 | 0.513053 | 0.569544 | 0.598359 | 0.561097 | 0.644463 |
| *new* `entropy_clique_slack_per_coordinate` | 0.082230162 | 0.071690599 | 0.082880192 | 0.079577663 | 0.535498 | 0.590327 | 0.660301 | 0.696579 | 1.004678 |
| *new* `shearer_bregman_tc_per_coord` | 0.082128016 | 0.071536210 | 0.081927455 | 0.077506299 | 0.535332 | 0.590072 | 0.659030 | 0.693959 | 0.996194 |
| *supp* `heavy_b1_mass_fraction` | 0.41220422 | 0.290685794 | 0.097053931 | 0.055697755 | 0.801269 | 0.781061 | 0.677905 | 0.661963 | 0.491560 |
| *supp* `b1_surplus` | 0.217572883 | 0.163759453 | 0.053320493 | −0.065127088 | 0.682970 | 0.696371 | 0.613502 | — | undefined |
| *aux* `ipr_raw` | 0.007568427 | 0.002583127 | 0.000292000 | 0.000148548 | 0.294952 | 0.303689 | 0.257571 | 0.283873 | 0.247276 |

**All 12 required margins have per-d root > 3/7 at every d=4..7** (equivalently value >
baseline), and **all 12 OLS rates exceed 3/7**. Both new T-4 margins also have per-d roots
> 3/7 and OLS rates > 3/7. Raw IPR (`ipr_raw`) is *below* baseline at all d=4..7
(0.00757 < 0.03374 at d4); the P3-IPR gate pass comes only from taking the d-th root.

## 4. Classification: automatic rescaling artifacts vs non-automatic excess

Exact per-d universal lower bounds computed by the script (and whether they already beat
baseline at the record sizes) separate the two:

| margin(s) | elementary universal lower bound | bound at d4 / d7 | beats baseline automatically? |
|---|---|---|---|
| `bohr_linf` | √((n−M)/(M(n−1))) from Parseval + max≥RMS | 0.0941 / 0.0164 | yes |
| `l4_nonprincipal` | (n−M)²/((n−1)M²) from Cauchy–Schwarz on χ≠0 | 0.1878 / 0.0601 | yes |
| `slab3` | 3/7 (pigeonhole over 7 cyclic 3-windows) | 0.4286 / 0.4286 | yes |
| `size_entropy` | log(7/θ)=0.74665 since M≤θ^d (Lovász θ) | 0.7466 / 0.7466 | yes |
| `fourier_l1l2` | ≥1 by L1≥L2 | 1 / 1 | yes |
| `ipr` (P3-IPR root) | raw IPR≥1/(n−1) ⇒ (n−1)^(−1/d) | 0.1429 / 0.1429 | yes (d≥3) |
| `collision` | ≥M/n from the principal mode (M>3^d) | 0.0450 / 0.00446 | yes for record-like M |
| `entropy_clique_slack_per_coordinate` | log(7/(2θ))=0.0535010809 from M≤θ^d | 0.05350 / 0.05350 | yes |
| `heavy_rank` | no positive universal bound; records saturated at 1 | 1 / 1 | saturated discrete, R1 refutes universal full rank |
| `sixth_moment` | (n−M)³/((n−1)²M³) from power mean | 0.00166 / 1.62e−5 | **no** |
| `spec_entropy_deficit`, `s3_eff`, `b0_leakage`, `shearer_bregman_tc_per_coord` | trivial 0 only (TC≥0; product codes I={0,2,4}^d give TC=0) | 0 | **no** |

Therefore:

- **Automatic normalization/Parseval/pigeonhole beats (7 required):** `bohr_linf`,
  `l4_nonprincipal`, `slab3`, `size_entropy`, `fourier_l1l2`, `ipr`, `collision`. Their
  values are O(1) or bounded below by a positive universal constant/rate whose per-d root
  exceeds 3/7, while the baseline `(3/7)^d → 0`. Their gate pass carries no obstruction
  content on its own. Also new `entropy_clique_slack_per_coordinate` is an algebraic shift
  of `size_entropy` and inherits the standard Lovász bound `log(7/(2θ)) = 0.0535010809`.
- **Saturated discrete artifact (1 required):** `heavy_rank = 1` at all d (full F7 rank
  d/d). R1 already refutes universal full rank (F7-subspace codes have rank 2/5, 3/7, …);
  saturated discrete equality trivially beats any decaying baseline.
- **Non-automatic excess — finite numerical only (4 required + 1 new):**
  `spec_entropy_deficit` (rate 0.8885), `sixth_moment` (0.9566), `s3_eff` (0.6039),
  `b0_leakage` (0.6445), and new `shearer_bregman_tc_per_coord` (0.9962). Their
  elementary lower bounds do not force the baseline beat at record sizes, so only these
  could in principle carry a non-tautological all-d statement. They do not: each is a
  finite-record diagnostic, strongly code-structure dependent (e.g. `sixth_moment` jumps
  1.479 → 0.722 → 1.226 across d5→d6→d7; `s3_eff` decays ≥3× then rebounds), and the
  corresponding standalone routes are closed/blocked in the Bucket 1–28 map (Bucket 12
  L4/additive-energy Cauchy–Schwarz, Bucket 18 Bohr/flat-spectrum inverse theorem blocked
  and R1/R2/36-T3.1, Bucket 22 phase/S3/B0 diagnostics, Bucket 7 entropy).

**Bottom line:** every numerical margin beats `(3/7)^d` after the M=1118 correction, but
8 of 12 are automatic/saturated rescaling artifacts; the remaining 4 (plus the new
T4-SHEARER total-correlation margin) are finite numerical diagnostics with no all-d proof.
No all-d theorem or Θ(C₇) bound is produced.

## 5. New T-4 margins found and cross-checks

Contrib scan found three T-4 candidates: `T4-BOHR-LINF-1118` (alias of `bohr_linf`,
values match exactly), `T4-ENTROPY-FOURIER` (new `entropy_clique_slack_per_coordinate`,
values match both policies), `T4-SHEARER-TC-1118` (new
`shearer_bregman_tc_per_coord`, values match the chiral-only d6 policy exactly; primary
all-corrected min at d6 uses cycle2 0.081927455). Their reported values are reproduced by
our independent computation from coordinates.

## 6. Exactness and reproduction

- Independence/autocorrelation: exact integer autocorrelation `r(e)` over all 3^d shifts
  (FFT-rounded after checking max residual < 1e-4; observed ≤ 2.3e-12) gives 0 adjacent
  pairs, `r(0)=M`, `Σr(e)=M²` for every code.
- `l4_nonprincipal = (7^d E_add − M⁴)/M⁴`, `ipr_raw = (7^d E_add − M⁴)/(7^d M − M²)²`,
  `collision = E_add/M³` are exact rationals from integer `E_add=Σ_e r(e)²`; stored as
  numerator/denominator strings in `output.json` and checked against float FFT values to
  ≤ 1e-12 relative.
- Everything else is float64 finite-level (spectral entropy, slab3, s3_eff, b0, etc.).
- `d6_pair` intersection/union recomputed exactly (718/1518).

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t4_globald/contrib/p3-w21
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

`script.py` prints the full JSON to stdout and rewrites `scaling_table.json` next to
itself. SHA-256 at final run: script `ff820ead…`, output `d0d25b6d…`, scaling_table
`3d4f6be0…` (recorded in `submission.json`).

## 7. Not claimed / falsifier

- No Θ(C₇) upper/lower bound, no all-d theorem, no corridor movement, no new candidate
  (`is_candidate=false`, `gate_passed=false`).
- Values are finite-level diagnostics on five fixed record codes; OLS rates over 4 points
  are descriptive, not asymptotic proofs.
- **Falsifier:** any recomputation disagreeing beyond 1e-9 relative (1e-12 absolute on the
  exact rational L4/IPR/collision) with a per-code or primary table entry; any corrected
  record margin ≤ (3/7)^d (equiv. root ≤ 3/7) at d=5,6,7; any independent set below a
  stated elementary universal lower bound; or an unrecorded T-4 candidate margin in the
  contrib tree.
