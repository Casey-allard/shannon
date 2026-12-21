# p3-w01 — Canonical seed provenance and independence audit

**Status:** `computer-assisted (exact arithmetic)` · **finite-level only** · `is_candidate: false` · `gate_passed: false`

This is a provenance/independence audit of the five staged canonical Pod-3 record codes,
loaded directly from their actual stored coordinate files. It claims **no** $\Theta(C_7)$
bound, **no** asymptotic statement, and **no** corridor movement: it verifies finite record
codes at $d=4,5,6,7$ only.

## Artifacts and run command

- `script.py` — standalone runnable audit (stdlib + NumPy; does not import `lib/seed_io.py` or any other project code).
- `output.json` — exact stdout of the run below (18,918 bytes).
- `submission.json` — template-shaped submission record.
- `prior_art.md` — prior-art queries run (excluding `runs/round1/pod*`) and what they found.

```sh
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/workers_lead/p3-w01
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

Result: exit code `0`, stderr empty, wall time ≈2.5 s, `summary.all_checks_passed = true`.
Helper check: the independently parsed points equal `lib/seed_io.py load_points` output for all five
records, and a brute-force check of all $\binom{108}{2}=5778$ pairs of the $d=4$ code found 0 adjacent pairs.

## Provenance table

| Record | Stored file (repo-relative) | Bytes | SHA-256 |
|---|---|---|---:|---|
| `M108_d4` | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` | 864 | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` |
| `M367_d5` | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt` | 3670 | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` |
| `M1109_d6` | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt` | 13308 | `57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714` |
| `M3670_d7` | `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` | 84481 | `6c167dea3c1d0bfebbe01b0074cb7c25dfac0f5344702f63474f36fe9559d806` |
| `M3686_d7` | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` | 51604 | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` |

The 3670 JSON header is `d=7, size=3670, min_1d_slice=367, raw_inv=0`; `len(vertices)=3670`.
The four `.txt` files are 108 / 367 / 1109 / 3686 nonblank lines of 4 / 5 / 6 / 7 whitespace-separated integers.
Loader check: every raw coordinate (including the JSON) is an integer in `0..6`; the loader performs **no**
mod-7 reduction. `M` below is the actual parsed point count; it equals the expected M and the number of unique points.

## Exact audit table (finite-level)

$\vartheta(C_7)=7\cos(\pi/7)/(1+\cos(\pi/7))$ evaluated in float64 is `3.317667207394096`
(the map quotes `3.3176672073940954`; the ratios below use the script's `THETA` value).

| Record | $d$ | $M$ | unique | dup | coords | $3^d$ shift cells | nonzero directed adjacent shifts | adjacent unordered pairs | FFT mismatches | FFT max rounding residual | $\sum_\chi\lvert\hat x(\chi)\rvert^2$ | $7^dM$ | Parseval rel. err | $M^{1/d}$ | $M/\vartheta(C_7)^d$ |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `M108_d4` | 4 | 108 | 108 | 0 | 0..6 | 81 | 0 | **0** | 0 | `2.842170943040401e-14` | 259308.0 | 259308 | 0.0 | `3.2237097954706257` | `0.8914407336976096` |
| `M367_d5` | 5 | 367 | 367 | 0 | 0..6 | 243 | 0 | **0** | 0 | `1.7053025658242404e-13` | 6168169.0 | 6168169 | 0.0 | `3.257865966783516` | `0.9130655635523249` |
| `M1109_d6` | 6 | 1109 | 1109 | 0 | 0..6 | 729 | 0 | **0** | 0 | `2.2737367544323206e-13` | 130472741.0 | 130472741 | 0.0 | `3.217278013254208` | `0.8316385745511062` |
| `M3670_d7` | 7 | 3670 | 3670 | 0 | 0..6 | 2187 | 0 | **0** | 0 | `1.3642420526593924e-12` | 3022402810.0 | 3022402810 | 0.0 | `3.2302639388852024` | `0.8295380727171137` |
| `M3686_d7` | 7 | 3686 | 3686 | 0 | 0..6 | 2187 | 0 | **0** | 0 | `2.2737367544323206e-12` | 3035579498.0 | 3035579498 | 0.0 | `3.2322720320894334` | `0.8331545874755534` |

Additional per-record checks recorded in `output.json`:

- zero-shift exact autocorrelation $r(0)=M$: 108, 367, 1109, 3670, 3686;
- maximum count at any nonzero shift in $\{0,\pm1\}^d\bmod 7$: **0** for all five codes;
- FFT-rounded vs. exact-integer autocorrelation: 0 mismatches at all $3^d$ shift cells;
- FFT-rounded adjacent unordered pairs: 0 for all five;
- rounded inverse-FFT autocorrelation summed over all $7^d$ cells equals $M^2$ exactly
  (11664, 134689, 1229881, 13468900, 13586596; difference 0 in every case).

## What is checked and how

1. **File identity.** `sha256` computed over the raw stored bytes, plus byte size and absolute/relative path
   (absolute paths are in `output.json`; the repo root is `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon`).
2. **Coordinates and cardinality.** Strict parse (`d` integer tokens per nonblank line for `.txt`; JSON header
   `d=7`, `size=3670`, vertices length 3670). All raw coordinates are integers in `0..6`.
   `M = len(points) = len(set(points))` (no duplicates) for every code.
3. **Exact integer adjacency count.** With the indicator $x$ of the code as a set in $\mathbb{Z}_7^d$, for every
   shift $e\in\{0,\pm1\}^d\bmod 7$ the script computes
   $r(e)=\sum_{a\in I} \mathbf{1}_I(a+e\bmod 7)$ in exact NumPy `int64` (no floating point, no rounding).
   Two distinct points of $I$ are adjacent in $C_7^{\boxtimes d}$ iff their difference is in
   $\{0,\pm1\}^d\bmod 7$ and is nonzero. Hence
   $\#\{\text{adjacent unordered pairs}\}=(\sum_e r(e)-r(0))/2$. This is **0** for all five codes
   (all nonzero-shift counts are 0; nonzero directed sum 0).
4. **Independent FFT autocorrelation check.** With $x$ reshaped to `(7,)*d`, compute
   $\hat x=\mathrm{fftn}(x)$, $r_{\mathrm{fft}}=\mathrm{real}(\mathrm{ifftn}(|\hat x|^2))$.
   At all $3^d$ shift cells, `round(r_fft[e])` equals the exact integer $r(e)$ with 0 mismatches;
   the maximum rounding residual is recorded above and is far below the `1e-6` tolerance.
   The FFT-derived adjacent unordered pair count is 0. This cross-checks the integer enumeration
   with a completely different algorithm (float64 FFT, rounded only after residual check).
5. **Parseval.** Computed $\sum_\chi|\hat x(\chi)|^2$ in float64 and compared to the integer $7^dM$:
   `259308, 6168169, 130472741, 3022402810, 3035579498`; the float64 sum equals the integer exactly
   (absolute error `0.0`, relative error `0.0`; tolerance `1e-9` relative in the script).
6. **Scaling ratios.** $M^{1/d}$ and $M/\vartheta(C_7)^d$ are float64 evaluations reported to full
   Python `repr` precision (see table). They are finite-level numbers, not asymptotic limits.

## Exact versus numerical; what is not claimed

- **Exact integer/combinatorial facts:** SHA-256 digests, byte sizes, parse/cardinality/uniqueness,
  coordinate range `0..6`, the exact integer autocorrelation values and the fact that every code has
  **0** adjacent unordered pairs in $C_7^{\boxtimes d}$, and the FFT/exact agreement counts (0 mismatches).
- **Finite-level floating-point evaluations:** FFT rounding residuals, Parseval residual (0.0 here),
  $M^{1/d}$, $M/\vartheta(C_7)^d$.
- **Not claimed:** no $\Theta(C_7)$ upper or lower bound, no $d\to\infty$ or $d\ge8$ statement, no corridor
  movement, no candidate mechanism, no claim that these are maximum codes. This audit is not a gate
  candidate: `is_candidate = false`, `gate_passed = false`.
- **Prior art:** the record files are long-standing archived seeds used by many earlier stages
  (exp108/exp111 and others); the broad query found 202 files referencing them, and `W6_FI4.md` /
  `W6_INTEGRATION.md` already record the $d=4$ SHA-256 `fe438f...` and its 5778-pair check. The 3670
  JSON was written by `research/04_specialized_attacks/stage25_theta_c7/primal/build_d6_d7_d8_nonbase_seeds.py`
  as $I_{1,d=2}(10)\times W_{11}(367)$ (header `min_1d_slice=367`, `raw_inv=0`). No prior five-file
  hash+independence audit was found in the searched non-pod tree. See `prior_art.md`.

## Falsifier

Re-run `script.py`. Any of the following refutes the corresponding record claim: a SHA-256 mismatch;
a duplicate point; a coordinate outside `0..6`; any nonzero integer shift count $r(e)$ for a nonzero
$e\in\{0,\pm1\}^d\bmod7$; any FFT-rounded vs. exact-integer shift mismatch; a Parseval relative error
$\ge 10^{-9}$; or failure to print `"all_checks_passed": true` / exit 0.

## Closed-bucket check

Closest bucket: **18** (Multi-Mode Bohr-Set Dichotomy, which consumes the $d=4..7$ record codes from exp111).
This work is not a candidate mechanism and re-proposes nothing: it is a finite-level provenance and
independence audit of those existing record codes, breaking no closed assumption and claiming no bound.
