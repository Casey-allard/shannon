# p3-w02 — exp111 canonical Bohr/Fourier diagnostics (independent recomputation)

**Agent:** p3-w02 · **Pod:** pod3_globald · **Subteam:** spectral_bohr
**Status:** `numerical` (float64 FFT mass fractions; integer counts/ranks/autocorrelation/additive energy exact)
**Scope:** five staged record codes only — **finite-level diagnostics, not a Θ(C₇) bound, no corridor movement.**

Deliverables (this directory):
`script.py`, `output.json` (exact captured stdout), `submission.json`, `README.md`.

Reproduce:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
python3 -B -W error script.py > output.json
```

`script.py` loads the coordinate files directly (it does **not** import pod-root
`lib/seed_io.py`) and re-implements b(χ), F₇ rank, autocorrelation audit and the
additive-energy cross-check. Read-only comparison against
`runs/round1/pod3_globald/canonical_stats.json` reproduces that file to
`max_abs_diff = 0.0` on every compared field and every record.

## Inputs (staged, read-only)

| code | d | M | path (repo-relative) |
|---|---:|---:|---|
| M108_d4 | 4 | 108 | research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt |
| M367_d5 | 5 | 367 | research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt |
| M1109_d6 | 6 | 1109 | research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt |
| M3670_d7 | 7 | 3670 | research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json |
| M3686_d7 | 7 | 3686 | research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt |

SHA-256 of each file is recorded in `output.json` under `inputs`.

## Convention (canonical / exp111)

- `x` is the {0,1} indicator on Z₇^d; `xhat = numpy.fft.fftn(x)` **unnormalised**,
  `xhat(chi) = Σ_v x(v) exp(-2πi chi·v/7)`.
- `B_0 = {0,±1,±2}^d = {0,1,2,5,6}^d` in 0..6 coordinates; an **outside**
  coordinate is `±3 = {3,4}`; `b(chi)` = number of coordinates of chi in {3,4}.
- All **non-principal** fractions exclude the principal mode `chi = 0` and are
  normalised by `Σ_{chi≠0} |xhat|²`; "total" fractions use `Σ_chi |xhat|²`.
- Heavy b=1 modes: `b(chi)=1` and `|xhat(chi)|/M ≥ 0.25`.
- `L4` (assignment definition): `Σ_chi |xhat(chi)|⁴ / M⁴`.

## Main results

| code | d | M | non-principal b=1 mass | max_{chi≠0} \|xhat\|/M | L4 = Σ\|xhat\|⁴/M⁴ | heavy b=1 count | F₇ rank | single-coord 3-coset slab max (non-princ.) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 4 | 108 | **0.6342400397** (63.42%) | **0.6846130348** | **4.4116637301** | 34 | **4/4** | 0.4617117274 (46.17%) |
| M367_d5 | 5 | 367 | **0.5356495832** (53.56%) | **0.6740633834** | **6.1834310070** | 52 | **5/5** | 0.4400663970 (44.01%) |
| M1109_d6 | 6 | 1109 | **0.3533630761** (35.34%) | **0.6791843032** | **4.2865403012** | 70 | **6/6** | 0.4740493670 (47.40%) |
| M3670_d7 | 7 | 3670 | **0.2004938774** (20.05%) | **0.7405813207** | **14.2889092344** | 72 | **7/7** | 0.4737943091 (47.38%) |
| M3686_d7 | 7 | 3686 | **0.2418648522** (24.19%) | **0.6924822314** | **8.3490880253** | 70 | **7/7** | 0.4592308868 (45.92%) |

Full-precision values are in `output.json` (`records[*]`).

### Mass fraction by b = 0..d (non-principal normalisation)

| code | b=0 | b=1 | b=2 | b=3 | b=4 | b=5 | b=6 | b=7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 0.069286 | 0.634240 | 0.241336 | 0.052200 | 0.002938 | — | — | — |
| M367_d5 | 0.059929 | 0.535650 | 0.301161 | 0.079246 | 0.014476 | 0.009538 | — | — |
| M1109_d6 | 0.038689 | 0.353363 | 0.380273 | 0.168832 | 0.042917 | 0.011871 | 0.004055 | — |
| M3670_d7 | 0.017509 | 0.200494 | 0.457231 | 0.239611 | 0.063724 | 0.013972 | 0.007365 | 0.000095 |
| M3686_d7 | 0.020461 | 0.241865 | 0.425117 | 0.226705 | 0.063219 | 0.015296 | 0.006844 | 0.000493 |

### Mass fraction by b = 0..d (total normalisation)

| code | b=0 | b=1 | b=2 | b=3 | b=4 | b=5 | b=6 | b=7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 0.111151 | 0.605711 | 0.230480 | 0.049852 | 0.002806 | — | — | — |
| M367_d5 | 0.080457 | 0.523953 | 0.294585 | 0.077516 | 0.014160 | 0.009330 | — | — |
| M1109_d6 | 0.047750 | 0.350032 | 0.376689 | 0.167241 | 0.042512 | 0.011759 | 0.004017 | — |
| M3670_d7 | 0.021887 | 0.199600 | 0.455193 | 0.238543 | 0.063440 | 0.013910 | 0.007332 | 0.000094 |
| M3686_d7 | 0.024845 | 0.240782 | 0.423215 | 0.225690 | 0.062936 | 0.015228 | 0.006813 | 0.000491 |

The b=0 non-principal entry at d=4 is 6.93%; the pod-root field
`b0_nonprincipal_mass_fraction` is that mass divided by the **total**
(it equals 0.066170 at d=4), i.e. `b0_nonprincipal_mass_fraction_over_total` in
`output.json`; both are supplied.

### Top-6 non-principal modes (freq ; |xhat|/M)

- **M108_d4:** [0,1,6,3] 0.684613; [0,6,1,4] 0.684613; [3,6,0,6] 0.684607; [4,1,0,1] 0.684607; [1,3,6,6] 0.670214; [6,4,1,1] 0.670214 — all b=1.
- **M367_d5:** [0,1,3,6,1] 0.674063; [0,6,4,1,6] 0.674063; [1,3,6,6,0] 0.666271; [6,4,1,1,0] 0.666271; [1,1,0,1,4] 0.664897; [6,6,0,6,3] 0.664897 — all b=1.
- **M1109_d6:** [0,0,0,0,0,3] 0.679184; [0,0,0,0,0,4] 0.679184; [2,5,2,5,2,0] 0.532558; [5,2,5,2,5,0] 0.532558; [0,3,1,6,6,0] 0.436870; [0,4,6,1,1,0] 0.436870 (3rd/4th are b=0, rest b=1).
- **M3670_d7:** [3,6,0,0,0,0,0] 0.740581; [4,1,0,0,0,0,0] 0.740581; [0,0,1,0,1,3,6] 0.683617; [0,0,6,0,6,4,1] 0.683617; [0,0,1,3,6,6,0] 0.665025; [0,0,6,4,1,1,0] 0.665025 — all b=1.
- **M3686_d7:** [0,0,0,0,0,1,3] 0.692482; [0,0,0,0,0,6,4] 0.692482; [0,0,0,0,0,3,6] 0.675195; [0,0,0,0,0,4,1] 0.675195; [2,5,2,5,2,0,0] 0.532654; [5,2,5,2,5,0,0] 0.532654 (5th/6th are b=0, rest b=1).

`output.json` also contains top-6 **including** the principal mode (|xhat(0)|/M = 1)
and top-6 distinct non-principal magnitude shells (collapsing ±χ ties).

## What matches exp111 / the map, and what does not

1. **b=1 Parseval share `63.4% → 24.2%` — MATCHES for M3686_d7.**
   Recovered 63.4240% at d=4 (M=108) and 24.1865% at d=7 for **M3686**; the
   d=5 and d=6 values are 53.5650% and 35.3363%. The other d=7 record
   **M3670 gives 20.0494%**, so the map's "24.2% at d=7" is the M3686_d7
   value, not M3670_d7.
2. **Heavy b=1 F₇-rank full `d/d` — MATCHES for all five codes.**
   Counts/ranks: 34/4 (d=4), 52/5 (d=5), 70/6 (d=6), 72/7 (M3670), 70/7
   (M3686), all full rank. Heavy frequency lists are in
   `records[*].heavy_b1.modes`.
3. **`max|xhat|/M ≈ 0.65–0.71` — MATCHES four of five codes.**
   0.684613 (d=4), 0.674063 (d=5), 0.679184 (d=6), 0.692482 (M3686) lie in
   0.65–0.71; **M3670_d7 is 0.740581**, above the quoted range.
4. **`88–93%` mass in "3 consecutive cosets" — NOT reproduced by a
   single-coordinate 3-consecutive-coset slab.** With the literal slab
   definition (fix one coordinate `j` to a cyclic window `{c,c+1,c+2} mod 7`,
   maximise over `j` and `c`, denominator = non-principal mass), the maxima are
   only **46.17% (d=4), 44.01% (d=5), 47.40% (d=6), 47.38% (M3670), 45.92%
   (M3686)**. Alternative readings tested in `output.json`
   (`three_consecutive_coset_slab.sensitivity_*`):
   - union over **all** coordinates of one common 3-window (max over windows):
     98.96%, 99.48%, 99.50%, 99.81%, 99.76% (for window `{0,1,2}` specifically:
     90.72% → 97.81%);
   - three consecutive **Hamming shells b=1,2,3** (non-principal):
     **92.78%, 91.61%, 90.25%, 89.73%, 89.37%** — this is the only tested
     reading that lands in 88–93% across all five codes; with total
     normalisation it is 88.60%, 89.61%, 89.40%, 89.33%, 88.97%.
   No exp111 source file exists in the repository (see prior-art queries), so
   the exact intended statistic cannot be pinned down from the archive. The
   literal coordinate-slab statistic does not support the 88–93% sentence;
   the numbers are reported without forcing a match.
5. **Additive energy / L4:** computed L4 = 4.411664, 6.183431, 4.286540,
   14.288909 (M3670), 8.349088 (M3686). The map's phrase "E_add growing to
   13.69x random at d=7" is **not** reproduced by these five codes under this
   L4 definition; the two d=7 values differ from 13.69 and from each other.
   This is recorded as a finite discrepancy only.

## Exactness checks

- Independence audit (exact integer neighbour sum of the rounded inverse-DFT
  autocorrelation): all five codes have `adjacent_pairs = 0`, `unique = M`,
  autocorrelation rounding error ≤ 2.3e-12, `Σ_e r(e) = M²`, `r(0) = M`.
- Parseval: `Σ_chi |xhat|² = 7^d M` with float relative error `0.0` for all five.
- F₇ ranks and heavy counts are exact integers.
- `E_add = Σ_e r(e)²` is an exact integer and
  `L4 = 7^d E_add / M⁴` an exact rational:
  - M108_d4: E_add = 249,980, L4 = 150050495/34012224
  - M367_d5: E_add = 6,674,267, L4 = 112174405469/18141126721
  - M1109_d6: E_add = 55,111,833, L4 = 6483852040617/1512607274161
  - M3670_d7: E_add = 3,147,582,010, L4 = 259216913126143/18141126721000
  - M3686_d7: E_add = 1,871,432,138, L4 = 770602418612467/92297795433608
- Pod-root `canonical_stats.json` cross-check: maximum absolute difference
  `0.0` over all compared numeric fields (coefficients identical).

## Prior-art search (recorded)

All searches excluded `runs/round1/**`. Commands and outcomes:

1. `find research -path '*/runs/round1' -prune -o -iname '*exp111*' -print`
   → no exp111 source/report file exists outside `runs/round1`.
2. `rg -l --glob '!**/runs/round1/**' 'exp111' research`
   → only this campaign's README, COMMON_BRIEF, and the MASTER_OBSTRUCTION_MAP.
3. `rg -l --glob '!**/runs/round1/**' -i 'bohr.{0,30}(bias|heavy|condens)|heavy.{0,20}mode|b1_mass|max_nonprincipal|three.consecutive.coset' research`
   → Bohr heavy-mode prior art in Cycle 6/7, Stage 36/41, MAP Bucket 18; no
   earlier copy of this diagnostic table or its code.
4. `rg -l --glob '!**/runs/round1/**' -i 'consecutive coset|3-coset|3 coset|three.*cosets|slab' research`
   → generic slab/coset hits (Stages 29/34/40/41, Cycles 31/36); none defines
   the exp111 "3 consecutive cosets" statistic.
5. `rg -l --glob '!**/runs/round1/**' 'heavy_b1|b1_mass_fraction|b0_nonprincipal|max_nonprincipal|three_consecutive|consecutive_coset' .`
   → 0 files.

Closest closed bucket: **Bucket 18** (Multi-Mode Bohr-Set Dichotomy), with
Bucket 12 (L4 additive energy) and Bucket 17 (Bohr bias) as secondary
context. This submission is a **diagnostic recomputation inside a closed
bucket**, not a candidate and not a claim to break any closed assumption. It
breaks no closed assumption, passes no gate, and is `is_candidate: false`.

## What is NOT claimed

- No Θ(C₇) upper/lower bound, no asymptotic statement, no corridor movement.
- No claim that the five codes are optimal or that their spectra generalize.
- The 88–93% "3 consecutive cosets" wording is unresolved: the literal
  single-coordinate slab gives 44–47%; only the b=1..3 Hamming-shell
  alternative lands in 88–93%.
