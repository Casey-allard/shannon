# p3-w19 — T-4 exact arithmetic certification and claim audit (Round 2)

**Agent:** p3-w19 · **Pod:** pod3_globald · **Workstream:** t4_globald · **Tree:** `c5f2cc0dd3e255de`
**Status:** `computer-assisted (exact arithmetic)` for the integer/rational/cyclotomic certificates below; finite-level numerical cross-checks only.
**Scope:** finite-level benchmark and claim certification only — **no Θ(C₇) bound, no all-d theorem, not a candidate** (`is_candidate: false`, `gate_passed: false`).
This directory supersedes the aborted PO-2 contribution after the root gate-v7 redirect; PO-2 work was stopped and no PO-2 files are modified here.

Deliverables: [`script.py`](script.py), [`output.json`](output.json), [`exact_certificates.json`](exact_certificates.json), [`submission.json`](submission.json), this `README.md`, plus the three independent gate rerun records `independent_gate_T4-*.json`.

Reproduce (from this directory; ~4.9 s, stderr empty, no `__pycache__`/binaries):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

`script.py` writes `exact_certificates.json` next to itself and prints the full JSON report to stdout (captured as `output.json`).

---

## 1. Exact method (no float decides any certified value)

1. **Parsing/provenance.** Coordinates are parsed as integers and required to lie in `0..6` without mod reduction; size and uniqueness are exact. SHA-256 of each stored file is computed.
2. **Exact integer autocorrelation.** For every shift `e ∈ Z₇^d`, `r(e) = #{(a,b) ∈ I² : a−b = e mod 7}` is computed by exact int64 chunked pair-difference counting (`bincount` over base-7 encoded shifts) — **no FFT is used**. Exact identities checked: `r(0)=M`, `Σ_e r(e)=M²`, `Σ_{e∈{0,±1}^d} r(e)=M` (hence 0 adjacent unordered pairs).
3. **Exact additive energy / L4.** `E_add = Σ_e r(e)²` (integer) and `L4_total = 7^d E_add / M⁴`, `L4_nonprincipal = (7^d E_add − M⁴)/M⁴` are exact rationals. (`E_add` is also `#{(a,b,c,d)∈I⁴ : a−b+c−d=0} = (1/7^d)Σ_χ |x̂(χ)|⁴`.)
4. **Exact cyclotomic DFT in `Z[ζ₇]`.** Integer radix-7 butterfly transforms of `r(e)` give, for **every** frequency `χ ∈ Z₇^d`, exact integer coefficients `c_t(χ)` with `|x̂(χ)|² = Σ_{t=0}^6 c_t(χ) ζ₇^t` and `Σ_t c_t(χ)=M²`. Exact checks: all per-frequency sums equal `M²`; principal coefficient vector is `[M²,0,…,0]`; symmetry `c_t=c_{7−t}` (real values); total `Σ_χ |x̂(χ)|² = 7^d M`; row-sum relation `row0 − row1 = 7^d M` with rows 1..6 equal (representation is defined up to adding a constant to all coefficients).
5. **Rigorous rational interval enclosures.** `cos(2πt/7)` are enclosed by exact rational bisection of the roots of `8x³+4x²−4x−1=0` (brackets with opposite `p` signs and fixed-sign derivative). At scale `B=10^11`, integer floor/ceil bounds `L_t ≤ B cos(2πt/7) ≤ U_t` give, for every frequency, `L(χ)/B ≤ |x̂(χ)|² ≤ U(χ)/B` with width `≤ M²/B`. The global non-principal maximum is certified as `[max_{χ≠0} L(χ)/B, max_{χ≠0} U(χ)/B]` (ties/symmetric maxima are allowed and reported). All b-shell masses, heavy b=1 counts/masses and non-principal fractions are reported as exact rational intervals `[lower, upper]` (exact `Fraction` strings inside `output.json` and `exact_certificates.json`).
6. **Heavy b=1.** `b(χ) = #{j : χ_j ∈ {3,4}}`; heavy iff `b=1` and `|x̂|/M ≥ 1/4` ⇔ `|x̂|² ≥ M²/16`. Membership is certified with interval safety (`L ≥ ceil(M²B/16)` vs `U ≤ floor((M²B−1)/16)`); **0 ambiguous modes** in all 8 records.
7. **θ enclosure.** `cos(π/7) = −cos(6π/7)`; `f(c)=7c/(1+c)` increasing gives exact rational `θ` interval and exact floors of `θ^d`, `M/θ^d` intervals, and exact rational interval enclosures of `M^{1/d}` via integer `d`-th root bisection.

---

## 2. Corrected canonical benchmark — exact results

Canonical codes: d4 `M=108`, d5 `M=367`, **d6 `M=1118`** (`runs/round1/pod4_witness/data/d6_stage25_1118.txt`, the SYNC_01 E3 correction), d7 `M=3670` and `M=3686`. Old d6 `M=1109` and the second distinct d6 `M=1118` set (cycle2) are computed as sensitivity records.

| canonical code | d | M | file SHA-256 (prefix) | adjacent pairs | exact `E_add` | exact `L4_total` |
| :--- | :-: | ---: | :--- | ---: | ---: | :--- |
| `M108_d4` | 4 | 108 | `fe438f33338f…` | **0** | 249980 | `150050495/34012224` |
| `M367_d5` | 5 | 367 | `d10f43a2b03e…` | **0** | 6674267 | `112174405469/18141126721` |
| `M1118_d6_chiral` | 6 | 1118 | `44dc88356a46…` | **0** | 55406510 | `3259260247495/781155002888` |
| `M3670_d7` | 7 | 3670 | `6c167dea3c1d…` | **0** | 3147582010 | `259216913126143/18141126721000` |
| `M3686_d7` | 7 | 3686 | `a03c223141d1…` | **0** | 1871432138 | `770602418612467/92297795433608` |

Sensitivity records (exact): `M1118_d6_cycle2` sha `e66ea0589dfa…`, `E_add=56208070`, `L4_total=3306411613715/781155002888`; `M1118_d6_sprint25` sha `24459b31ee22…`, identical point list and exact values to chiral (`E_add=55406510`); `M1109_d6_superseded` sha `57cf1b4d244d…`, `E_add=55111833`, `L4_total=6483852040617/1512607274161`. All 8 records have 0 adjacent pairs.

### Certified non-principal maximum and heavy b=1 mass

| canonical code | certified max `|x̂(χ)|/M` interval | representative argmax χ | heavy b=1 count | certified heavy fraction interval |
| :--- | :--- | :--- | ---: | :--- |
| `M108_d4` | [0.6846130347489815, 0.6846130347542593] | `[0,1,6,3]` | 34 | [0.4122042201063728, 0.41220422010951724] |
| `M367_d5` | [0.6740633834445504, 0.6740633834499182] | `[0,1,3,6,1]` | 52 | [0.2906857944213464, 0.29068579442364] |
| `M1118_d6_chiral` | [0.6438110947893023, 0.643811094795009] | `[0,3,6,6,0,6]` | 64 | [0.09705393054082839, 0.09705393054212244] |
| `M3670_d7` | [0.740581320738376, 0.7405813207428338] | `[3,6,0,0,0,0,0]` | 72 | [0.07836539076800181, 0.0783653907686345] |
| `M3686_d7` | [0.6924822313646419, 0.692482231369764] | `[0,0,0,0,0,1,3]` | 70 | [0.05569775461042979, 0.05569775461108261] |

Exact representative-max amplitudes are certified globally over all `7^d−1` non-principal characters via the cyclotomic interval arrays (no FFT reliance). Other exact values in `output.json`: non-principal b=1 mass fraction intervals, all b-shell counts and mass intervals, non-principal parseval `7^d M − M²`, exact `E_add/M³` and `E_add/M⁴` rationals (e.g. `M1118_d6_chiral` collision `27703255/698707516`), threshold gaps, `M^{1/d}` and `M/θ^d` rational intervals, file byte sizes, top-3 mode intervals. Sensitivities: `M1118_d6_cycle2` heavy count 64, fraction [0.09850073089349906, 0.09850073089479139], max [0.6510902705863596, 0.6510902705919857]; old `M1109` heavy count 70, fraction [0.07920044438216838, 0.07920044438360824], max [0.679184303211569, 0.6791843032167899].

### Provenance / E3 set relations (exact integer counts)

| relation | result |
| :--- | :--- |
| `d6_stage25_1118.txt` (chiral/A) vs `d6_stage25_1118_cycle2.txt` (B) | intersection **718**, union **1518**, only-A 400, only-B 400, distinct |
| `d6_stage25_1118.txt` vs `d6_stage25_sprint25_1118.txt` | identical ordered point lists (same 1118-set) |
| chiral/A vs old `M1109` code | intersection **12**, union **2215**, only-1118 1106, only-1109 1097 |
| `d6_chiral_1118_champion.json` vs chiral txt | ordered-equal, set-equal (1118) |
| `d6_cycle2_champion.json` vs cycle2 txt | ordered-equal, set-equal (1118) |
| `d6_sprint25_champion.json` vs chiral/sprint25 txt | ordered-equal, set-equal (1118) |

### θ floors

Exact rational θ interval: `[541748455129/163291982367, 677185568913/204114977959]` (float ≈ 3.31766720739408). Certified floors `floor(θ^d)` for `d=1..7`: **[3, 11, 36, 121, 401, 1333, 4424]** — independently reproduces SYNC_01 E3 and p3-w01.

---

## 3. Independent comparison with T-4 teammate float outputs

`output.json → teammate_comparisons` records the comparisons; all are consistent:

* **p3-w01** (provenance, `computer-assisted exact`): 5/5 canonical rows match M, SHA-256, adjacent pairs 0, Parseval expected `7^d M`, float `M^{1/d}` and `M/θ^d` inside our rational intervals; θ floors equal.
* **p3-w02** (Fourier diagnostics, `numerical`): 7/7 records (5 canonical + old 1109 + cycle2) — M/sha match; exact `E_add`, exact rational L4 strings and heavy counts match **exactly**; reported `max_nonprincipal_abs_xhat_over_M` and `nonprincipal_b1_mass_fraction` lie inside our certified intervals.
* **p3-w12** (scaling, `numerical`): 7/7 records — SHA match; `bohr_linf` and `heavy_b1_mass_fraction` floats inside our intervals; `l4np` and `collision` match our exact rationals within `1e-12`.
* **p3-w20** (independent audit): 8/8 records — M, exact zero adjacent pairs, max non-principal amplitudes inside our intervals, Parseval ratios consistent.
* **Candidates** (all screened under my exact intervals):
  * `T4-BOHR-LINF-1118` (p3-w23): d4–d7 values all inside our certified amplitude intervals.
  * `T4-ENTROPY-FOURIER` (p3-w18): values match high-precision Decimal evaluation of `ln(7/2) − (1/d) ln M` from the exact integer M to `≤1e-12`.
  * `T4-SHEARER-TC-1118` (p3-w06): values match the worker's own numerical output; transcendental entropy evaluation, numerical only.

---

## 4. Claim audit (overclaim / numerical-as-proof check)

Full machine-readable table: `output.json → claim_audit`. Snapshot ~19:32 EST; **no mathematical overclaim found**. Three audit snapshots are stale (timing races), not mathematical errors.

| agent | stated status | overclaim? | finding |
| :--- | :--- | :--- | :--- |
| p3-w01 | computer-assisted exact | no | exact parts independently reproduced; floats labelled finite-level |
| p3-w02 | numerical | no | exact integer/rational fields match; float FFT stats inside our intervals; no all-d theorem |
| p3-w03 | numerical prior-art triage | no | route triage only, not a proof; cites already-proved archive theorem 36-T3.1, proposes R09 as open |
| p3-w06 | numerical; all-d obstruction **not proved** | no | candidate `T4-SHEARER-TC-1118` explicitly gate-only; universal positive TC lower bound refuted by `{0,2,4}^d`; completeness warning: no worker README/submission and no candidate README/submission at snapshot |
| p3-w08 | proved (written) for algebraic identity/no-go; numerical records | no | proof is exact algebra (autocorrelation + orthogonality + M>0); no numeric step used as proof; record values explicitly float64 FFT |
| p3-w12 | numerical | no | explicitly rescaling artifacts; log-linear fits on d=4..7 are not proofs |
| p3-w14 | finite-level benchmark/candidate audit | no | **stale snapshot**: `candidate_audits_passed=[false,false,false]` because manifests were absent at scan time; all 3 manifests exist now and pass v7 |
| p3-w15 | killed | no | route killed; no bound claimed |
| p3-w17 | proved (written) exact no-go; numerical diagnostics | no | uniform-vector no-go is exact algebra (clique-sum gives ρ≤7/2); weighted-Parseval table numerical; no candidate |
| p3-w18 | numerical only; target **not proved** | no | candidate `T4-ENTROPY-FOURIER` explicitly numerical-only; proved L1 `m_d≥0` exact; completeness warning: worker README/submission absent at snapshot (candidate has them) |
| p3-w20 | exact coordinates/autocorrelation; numerical FFT maxima | no | exact claims match ours; **stale candidate audit**: `candidates_passing_full_audit=0` because p3-w23 manifest did not exist at scan time |
| p3-w21 | numerical | no | scaling audit labels automatic normalization beats/finite artifacts; no bound claimed |
| p3-w23 | exact validator/gate; candidate numerical only | no | `T4-BOHR-LINF-1118` labelled finite-level diagnostic, not survivor; **staleness**: candidate README still says gate v6 while shipped gate now v7 (passes v7); `validation.json` snapshot lists files now present and predates the p3-w06 candidate |

Independent frozen-gate reruns (gate `2026-12-20-v7`, `--json-out` into this directory, nothing written in candidate dirs):
`T4-BOHR-LINF-1118`: passed true, 21/21 checks, failed `[]`, 1.326 s; `T4-ENTROPY-FOURIER`: passed true, 21/21, 0.049 s; `T4-SHEARER-TC-1118`: passed true, 21/21, 0.257 s. **A gate pass is provisional and none of these is an all-d theorem or a Θ(C₇) bound.**

`p3-w22` had no files at snapshot; not assessed.

---

## 5. What is exact, what is numerical, what is not claimed

* **Exact integer/rational:** file SHA-256/bytes, coordinate/size/uniqueness checks, full autocorrelation `r(e)` integer array (fingerprint SHA-256 included), zero adjacent pairs, `E_add`, exact rational L4 and L4-nonprincipal, all cyclotomic coefficients `c_t(χ)` and exact identities, exact b-shell counts, exact heavy counts (no ambiguous membership), rational interval enclosures (from exact rational cos root bisection) for maxima/masses/fractions, θ floor certificates, set intersections/unions/order equality.
* **Finite-level numerical cross-checks:** teammate float values (p3-w01/w02/w12/w20/w23) lie in our rational intervals; T4-ENTROPY-FOURIER values verified with 80-digit Decimal from integer M; T4-SHEARER-TC values not independently recomputed (entropy evaluation, numerical only).
* **Not claimed:** no Θ(C₇) upper or lower bound; lower-bound record codes only; no all-d theorem; no corridor movement; no claim that M=1118 or any record is maximal; no claim that any teammate proof has been formally verified beyond checking its exact-algebraic content and absence of numerical-only steps.

## Falsifier

Re-run `script.py`: refuted by any mismatching SHA-256, any out-of-range/duplicate coordinate, any nonzero exact `r(e)` for nonzero `e∈{0,±1}^d`, any `E_add` or rational L4 mismatch, any per-frequency cyclotomic sum ≠ `M²`, any teammate float outside our rational interval, any θ floor ≠ `[3,11,36,121,401,1333,4424]`, or intersection/union other than 718/1518 (or 12/2215 vs old 1109).
