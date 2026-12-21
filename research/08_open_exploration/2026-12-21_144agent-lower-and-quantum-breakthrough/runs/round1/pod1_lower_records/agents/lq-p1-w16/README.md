# lq-p1-w16 — d=8 Lovász-field reconstruction, exact void statistics, and deep-void insertion from the M=12143 seed

**Agent:** `lq-p1-w16` (Pod 1, lower-bound records)
**Assignment:** d=8 Lovász-field variance minimization and deep-void insertion from the M=12143 seed.
**Bottom line:** **No new record was constructed.** Best verified d=8 packing is still the read-only seed **M = 12143** (exactly 0-conflict, two independent exact methods). The seed is **maximal**: the exact integer field has `min Phi_count = 1`, i.e. **0 insertable points**. An exhaustive exact search shows **no 1-for-2 swap** exists either (all 2194 non-seed `Phi_count=1` satellites are pairwise conflicting inside each of the 326 multi-satellite groups). The weighted Lovász-kernel field has mean exactly `M/θ(C7)^8 = 0.8273007803...` and 1,153,426 deep voids (`< 0.7`), but no zero-count point; deep voids under the weighted kernel are therefore *not* insertable and yield no free insertion.

**Record honesty:** `12143` and every hypothetical `M ∈ [12144, 12720]` are **below** the certified baseline threshold. To beat `Theta(C7) >= 3.2588407547461085` at d=8 one needs **M ≥ 12721** (`12721^(1/8) = 3.2588558948146451`). No `witness_d8_M*.json` for a size >12143 exists in this directory because none was found/verified.

---

## 1. Prior-art search for exp143 / exp144 (presence/absence)

Searched the checkout read-only:

- `find . -iname '*exp143*' -o -iname '*exp144*'` → **no files** in the repository.
- `grep -rIl 'exp143\|exp144' --include='*.md' --include='*.py' --include='*.json' .` → only the campaign's own `COMMON_BRIEF.md`.
- The old 2026-12-20 tournament Round-2 orchestrator only records the *summary* exclusion "Single-vertex P_3^{⊠d} local Lovász-field Φ_I(x) has no variance floor (`min|Φ−1| ≤ 3.24e-7` by d=10)"; its planned verifier agent directory `r2_p4_w26` is absent. No definition or code for exp143/exp144 survives in this checkout.

Therefore the observable was **reconstructed from its mathematical definition**, as instructed. All conventions and both natural readings of `K_1` are documented explicitly in §2–§3.

## 2. Conventions and the two field reconstructions

Conflict graph is `C_7^{⊠8}` on `Z_7^8` (`7^8 = 5,764,801` vertices): `x ~ y` iff `x ≠ y` and every coordinate has cyclic distance `min(|x_j-y_j|, 7-|x_j-y_j|) ≤ 1`, i.e. `x − y ∈ Q^8 (mod 7)` with `Q = {−1,0,1}` and `|Q^8| = 3^8 = 6,561`. A 0-conflict set `I` is an independent set.

Let `Φ_I(x) = (1_I * K_1^{⊗8})(x)` (cyclic convolution on `Z_7^8`). Two readings of `K_1` were reconstructed and both are reported:

| Kernel | Definition | Why it matters | Exactness |
|---|---|---|---|
| **Binary indicator** (literal brief wording) | `K_1 = 1_{{-1,0,1}}` on `Z_7` | `Φ_count,I(x) = #{y ∈ I : x−y ∈ Q^8}` = exact number of conflicts of `x` with `I` (counting `x` itself if `x ∈ I`). Insertable ⇔ `Φ_count = 0`. `Φ_count ∈ Z≥0`; `min=1` here so **no insertable points** and (literal reading) **no deep voids `<0.7`** other than the non-existent zeros. | **Exact integers**: sparse integer accumulation (`int64` bincount) and FFT rounding agree on all 5,764,801 cells (`fft_rounding_max_abs_err = 3.20e-14`). |
| **Lovász-weighted kernel** (uses `c1`) | `K_1(0) = 1`, `K_1(±1) = c1`, `K_1(t) = 0` otherwise, with `c1 = 1/(2 cos(π/7)) = 0.5549581320873712...` | This is the natural kernel selected by the brief's `c1` note: `\hat K_1(±3) = 1 − 2·c1·cos(π/7) = 0` (the heavy `b=1` character vanishes) and `Σ_t K_1(t) = 1 + 2c1 = 1 + sec(π/7) = 7/θ(C7) = 2.1099162641747427`. Hence the mean field is exactly `M/θ(C7)^8`; for `M=12143` this is `0.8273007803091935`, matching the computed mean to machine precision. `Φ_lov(x)=Σ_{y∈I, x−y∈Q^8} c1^{ham(x−y)}`. | Support counts cross-checked exactly against the integer sparse convolution; `Φ_lov` itself is computed by float64 FFT and reported as a numerical diagnostic (values at seed points equal 1 to `1.11e-15`). |
| Scaled indicator (literal `K_1 = c1·1_Q`, for completeness) | `Φ = c1^8·Φ_count`, `c1^8 = 0.008996669316427364` | Max = `55·c1^8 = 0.4948 < 0.7`, so **all** 5,764,801 points are `<0.7`; the threshold is uninformative under this scaling. | exact from `Φ_count`. |

The weighted kernel `K_1(0)=1, K_1(±1)=c1` is the reconstruction that makes the brief's `c1` meaningful, produces the normalized field with mean `M/θ^d`, and gives a non-trivial deep-void set (`Φ<0.7`: 1,153,426 points).

## 3. Seed and exact verification

- Seed: `seeds/d8_M12143.txt` (read-only), `M = 12143`, `d = 8`.
- SHA-256 of seed file: `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59`.
- Coordinates parsed ignoring blank / `#` lines; all in `[0,6]`; all distinct.
- **Method A** (exact integer sparse convolution): `Φ_count(x)` accumulated over all 5,764,801 grid points; at every seed point `Φ_count = 1`, so `conflicts = Σ_{p∈I}(Φ_count(p)−1) = 0`.
- **Method B** (independent direct cyclic-Coordinate Chebyshev pairwise test, no convolution): 0 conflicting pairs.
- FFT vs sparse integer counts: equal on all cells; rounding error `3.197442310920451e-14`.
- Exact verifier `verify_witness.py` (same two methods, plus format/uniqueness checks) was run on:
  - the seed as a fixture → `valid: true`, 0 conflicts both methods (`verify_seed_output.txt`);
  - an intentional conflicting pair control → `valid: false`, 2 conflicts both methods (`verify_bad_control_output.txt`);
  - an intentional non-conflicting pair control → `valid: true`, 0 conflicts (`verify_good_control_output.txt`).

## 4. Exact `Φ_I` statistics for the M=12143 seed

All statistics over the full `7^8 = 5,764,801` grid. Exact integer histogram is in `output.txt`.

### 4.1 Binary indicator field `Φ_count = 1_I * 1_{Q^8}` (exact integers)

| Statistic | Value |
|---|---:|
| min | **1** |
| max | 55 |
| mean | 13.820116774195675 |
| std | 6.304223540793028 |
| sum | 79,670,223 = 12143 × 6561 |
| **insertable points (`Φ_count = 0`)** | **0** |
| **deep voids `Φ_count < 0.7` (i.e. `=0`)** | **0** |

Quantiles: 0% = 1; 0.1% = 1; 1% = 3; 5% = 5; 10% = 6; 25% = 9; 50% = 13; 75% = 18; 90% = 22; 95% = 24; 99% = 31; 99.9% = 40; 100% = 55.
Selected histogram: count 1: 14,337 (12,143 seed points + 2,194 non-seed satellites); 2: 41,279; 3: 87,152; 4: 143,882; 5: 152,770; 6: 302,259; …; 50: 213; 55: 8.

**Consequence:** the seed is a maximal independent set: no single-point insertion is possible; `void_zero_mask.npy` was identically all-False.

### 4.2 Lovász-weighted field `Φ_lov = 1_I * K_1^{⊗8}` (float64 FFT; support cross-checked exactly)

| Statistic | Value |
|---|---:|
| min | 0.13448841843394843 |
| max | 1.7486152010862641 |
| mean | 0.8273007803091935 (= 12143/θ(C7)^8, θ^8 = 14677.85391845239) |
| std | 0.16005289274622175 |
| **deep voids `Φ_lov < 0.7`** | **1,153,426** (20.0080800708% of the grid) |
| `Φ_lov = 0` | 0 (support of `K_1` is the same `Q`, and `Φ_count ≥ 1` everywhere) |
| `Φ_lov > 0` | 5,764,801 |

Quantiles: 0% = 0.134488; 0.1% = 0.268977; 1% = 0.418248; 5% = 0.545081; 10% = 0.619168; 25% = 0.727019; 50% = 0.835066; 75% = 0.939707; 90% = 1.023975; 95% = 1.067704; 99% = 1.160881; 99.9% = 1.293392; 100% = 1.748615.

**Consequence:** deep voids are abundant (`~20%` of the torus) but they are *not* insertable: every deep void still has ≥1 (weakly weighted) point inside its `Q`-box. Because `Φ_lov(x) > 0 ⇔ Φ_count(x) > 0`, the weighted kernel adds no insertable site and its deep voids cannot be used directly for greedy insertion.

## 5. Search evidence for `M > 12143`

- **Greedy insertion:** impossible, `Φ_count` has `min = 1` over the entire grid (0 insertable sites).
- **Exhaustive 1-for-2 swap search** (`search1.py`): for every non-seed point `x` with `Φ_count(x)=1`, `x` conflicts with a unique seed point `p(x)`. Removing `p` makes `p` itself and all satellites of `p` insertable. There are 2,194 such satellites over 1,866 distinct seed points (group sizes: 1,540 singletons, 324 pairs, 2 triples; no group larger than 3). For every group of size ≥2, all pairs of satellites were tested for mutual non-conflict; **none is mutually non-conflicting**. Hence no net `+1` (1-for-2) swap exists from the seed. This is exhaustive over all 1-for-2 swaps.
- **Variance-minimization/relocation/LNS:** not completed before the harness restart; no post-seed configuration was verified or persisted. No witness file for `M > 12143` was produced.
- **Best verified M per this agent's assignment (d=8):** **12143** (the read-only seed itself, exact two-method 0-conflict). Rate `12143^(1/8) = 3.2399682127669966`, below certified baseline `3.2588407547461085`. An intermediate integer record would be `M = 12144` (`3.2400015637869877`), still **not** beating the baseline; a certified improvement needs `M ≥ 12721` (`3.2588558948146451`). Neither was found.

## 6. Files

| File | Role |
|---|---|
| `analyze_seed.py` | Exact reconstruction of `Φ_count` (sparse integer + FFT cross-check), weighted `Φ_lov`, all statistics; writes `output.txt`, `counts.npy` (and regenerates `phi_lov.npy`, void masks if run). |
| `output.txt` | Captured exact JSON statistics from `analyze_seed.py`. |
| `stderr.txt` | Captured stderr of `analyze_seed.py` (progress + verification lines). |
| `counts.npy` | Exact int16 `Φ_count` field over the `7^8` grid, flat C-order (kept so `search1.py` is directly runnable; 11.5 MB). |
| `search1.py` | Exhaustive exact 1-for-2 swap search from `Φ_count=1` satellites. |
| `search1_output.txt`, `search1_stderr.txt` | Captured JSON result and stderr of `search1.py` (`one_for_two_found: false`). |
| `verify_witness.py` | Independent exact two-method verifier (sparse integer convolution; direct pairwise Chebyshev), format/SHA checks. |
| `verify_seed_input.json`, `verify_seed_output.txt` | Seed-as-fixture verification (`valid: true`, 0 conflicts, SHA-256 of fixture & canonical points). |
| `verify_bad_control_input.json`, `verify_bad_control_output.txt` | Negative control: conflicting pair detected by both methods. |
| `verify_good_control_input.json`, `verify_good_control_output.txt` | Positive control: non-conflicting pair accepted. |
| `submission.json` | Machine-readable submission record. |

Large regenerable intermediates `phi_lov.npy`, `void_lov_mask.npy`, `void_zero_mask.npy` were produced during the run and removed afterward to keep the directory small; `analyze_seed.py` recreates them. `counts.npy` was retained so `search1.py` remains runnable standalone.

### Rerun commands (from this directory, pinned interpreter)

```bash
SEED=$(cd ../../../../../ && pwd)/seeds/d8_M12143.txt
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_seed.py "$SEED" > output.txt
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error search1.py "$SEED" > search1_output.txt
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py verify_seed_input.json
```

(`analyze_seed.py` must precede `search1.py` if `counts.npy` is absent.)

## 7. Falsifier

- Any claimed new d=8 witness: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py <witness>.json` must exit 0 with both conflict counts 0 and `claimed_M == len(points) == claimed_M`, `M > 12143`, coordinates in `[0,6]^8`, distinct; a single conflicting pair or duplicate refutes it.
- A single point `x` with `Φ_count(x)=0` would refute the maximality claim: check `counts.npy[enc(x)] == 0` (none exists) or rerun `analyze_seed.py`.
- A pair of mutually non-conflicting satellites inside any `Φ_count=1` group would refute the 1-for-2 negative: `search1.py` reports `one_for_two_found: true` and writes a witness if so.
- The literal-indicator interpretation of `K_1` is falsified as a source of non-trivial `<0.7` voids by the exact `min Φ_count = 1`; the weighted-kernel reconstruction was adopted for the brief's `c1` note and is explicitly labelled.

## 8. Blockers / honest negative conclusion

- No improvement over `M = 12143` was found; no witness `M ≥ 12144` exists on disk.
- The seed is strictly maximal (no insertion) and has no 1-for-2 swap; larger LNS (`k-for-(k+1)` with `k ≥ 2`), conflict-cluster repacking, variance-annealing restarts, or algebraic constructions were not run within this interrupted session.
- Deep-void statistics are exact/complete for the given field definitions; they do **not** translate into insertable sites for this maximal seed.
- Closed-bucket check: this work is direct constructive lower-bound search on finite `Z_7^8` packings; it proposes no classical upper-bound engine or spectral certificate, so it stays clear of closed buckets 1–37 (closest in subject matter: 27 fixed-level Terwilliger, 19 hole-counting, 21 Parseval water-filling — none revived).
