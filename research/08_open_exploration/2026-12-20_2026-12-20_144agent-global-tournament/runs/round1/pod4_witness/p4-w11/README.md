# p4-w11 — Coset-union / periodic independent codes and period-subgroup analysis

**Status:** `computer-assisted (exact arithmetic)` for all zero-conflict checks, period-subgroup computations, quotient/Fourier support facts, and the constructive periodic witnesses. Heuristic search claims about best quotient sizes are labelled numerical and are not optimality proofs. No asymptotic upper bound is claimed.

**Run command** (from this directory; runtime about 60 s on CPU):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > captured_output.txt
```

`output.json` is the exact JSON stdout of that run. `witnesses/` is written deterministically by `script.py` and contains all new explicit coordinate lists plus `manifest.json`.

---

## 1. Part (a): staged d8 codes, exact translation periods, Fourier structure

All four staged d8 files were parsed as F7^8 coordinates and verified independently by the standalone coordinate-bitmask verifier in `script.py`. Every staged record has `M` unique points, zero out-of-range coordinates, and **zero conflicting pairs**.

| staged file | M | rate M^(1/8) | conflicting pairs | period subgroup order | rank |
|---|---:|---:|---:|---:|---:|
| `data/d8_quotient_10633.txt` | 10633 | 3.186632467738 | 0 | **49** | **2** |
| `data/d8_stage21_12143.txt` | 12143 | 3.239968212767 | 0 | **1** (trivial) | 0 |
| `data/d8_venn_12119.txt` | 12119 | 3.239167066444 | 0 | **1** (trivial) | 0 |
| `data/d8_WIT_STRIKE3_12111_coords.txt` | 12111 | 3.238899709160 | 0 | **1** (trivial) | 0 |

SHA-256 hashes of the exact inputs are in `output.json` under `part_a.d8_records.*.sha256`.

### Translation period subgroup H for d8_quotient_10633 (exact)

`H = {t in F7^8 : I + t = I}` was computed exhaustively. Every period maps a fixed `u0 in I` to some `v in I`, hence `t = v - u0`; testing all distinct candidates from `u0` therefore covers all possible periods (no separate fiber-difference candidates are needed). All reported periods satisfy the full translation test, are closed under addition, and have order `7^rank`.

- **Generator basis (RREF, F7^8, 0-based columns):**
  - `b1 = (0, 1, 0, 0, 0, 4, 0, 3)`
  - `b2 = (0, 0, 0, 1, 0, 1, 0, 5)`
- **Pivots:** columns `1, 3`.
- **|H| = 7^2 = 49**, closed under addition, `closed_under_addition=true`, `equals_generated_subgroup=true`.
- **Occupied quotient cosets:** `10633 / 49 = 217` (out of `7^(8-2) = 117649` total cosets of F7^8/H).

### Exact Fourier support for d8_quotient_10633

Because `I + h = I` for all `h in H`, `hat 1_I(chi) = 0` unless `chi` annihilates H, i.e. `chi in H^perp` (dimension `8-2 = 6 < 8`). This is proved directly from periodicity and checked exactly on the quotient:

- The 217 occupied cosets form a subset of `F7^6 = F7^8/H`.
- For each of the `7^6 = 117649` characters, the exact cyclotomic-residue test (`sum_c zeta_7^{<chi,c>} = 0` iff all seven residue counts are equal, using the minimal polynomial `1+X+...+X^6`) was applied.
- **Exact Fourier support size = 117649 = all of H^perp**; every support character annihilates H; `min |hat| > 0.0424` (numerical cross-check; zero exact mismatches with FFT threshold), and the **F7-rank of the exact support is 6 < 8**.
- Numerical FFT support and exact cyclotomic support agree with 0 mismatches at tolerances `1e-8, 1e-6, 1e-4`.

This is an exact structural fact: the Fourier support of the periodic d8 10633 code lies in a rank-6 dual subspace and has full rank 6 inside it, not full rank 8.

### Comparison records 12143 / 12119 / 12111

All three have **trivial translation period subgroup** (exact exhaustive test, order 1). Full d=8 FFT diagnostics are labelled numerical in `output.json`:

| code | trivial |hat| | full support count (tol 1e-7) | top-50 frequency F7-rank | B1 shell heavy modes rank | B1 mass sum/|M|^2 |
|---|---:|---:|---:|---:|---:|
| 12143 | 12143 | 5,764,801 / 5,764,801 | 8 | 8 | 1.046653068982 |
| 12119 | 12119 | 5,764,801 / 5,764,801 | 8 | 8 | 1.051819849843 |
| 12111 | 12111 | 5,764,801 / 5,764,801 | 8 | 8 | 1.045940912684 |

`B1` is the `{0,1,6}^8` character shell (6561 modes). Parseval relative error was 0.0 (floating point) for all three. These FFT support counts are numerical (thresholded), not exact algebraic zero certificates; the exact period-trivial result is algebraic/direct.

---

## 2. Part (b): new periodic / coset-union independent sets

Construction: choose a linear subspace `H <= F7^d` with `H cap D = empty`, where `D={-1,0,1}^d \ {0}`. Then `H` itself is independent and the quotient conflict graph on `F7^d/H` has adjacency `S = image(D) \ {0}`. An independent set `C` in the quotient lifts to `I = union_{c in C}(c+H)` of size `|C| * 7^k`; it is exactly conflict-free because any conflict `x-y in D` would force the two cosets to be adjacent. `H`-periodicity is verified on each witness, so `hat 1_I` is supported in `H^perp` and its F7-rank is at most `d-k`.

All new witnesses were independently verified by the standalone bitmask verifier: **every one has zero conflicting pairs**, no duplicates, no out-of-range coordinates, and verified invariance under every basis generator of H.

| family | d | k | H basis (RREF) | occupied quotient cosets | M = |I| | rate M^(1/d) | staged record M | beats record? | Fourier rank bound d-k |
|---|---:|---:|---|---:|---:|---:|---:|---|---:|
| h2_k1 | 4 | 1 | `(1,0,0,2)` | 10 | **70** | 2.892507608519 | 108 | no | 3 |
| h4_k2 | 4 | 2 | `(1,0,1,2),(0,1,1,4)` | 2 | **98** | 3.146346283646 | 108 | no | 2 |
| h2_k1 | 5 | 1 | `(1,0,0,0,2)` | 32 | **224** | 2.951546323189 | 367 | no | 4 |
| h5_k2 | 5 | 2 | `(1,0,2,0,6),(0,1,2,0,1)` | 7 | **343** | 3.214095849716 | 367 | no | 3 |
| h2_k1 | 6 | 1 | `(1,0,0,0,0,2)` | 108 | **756** | 3.018239042161 | 1109 | no | 5 |
| h5_k2 | 6 | 2 | H5 on coords 0..4, zero last coord | 21 | **1029** | 3.177380523663 | 1109 | no | 4 |
| h2_k1 | 7 | 1 | `(1,0,0,0,0,0,2)` | 367 | **2569** | 3.069793468713 | 3686 | no | 6 |
| h5_k2 | 7 | 2 | H5 on coords 0..4, zero last two | 70 | **3430** | 3.199204611562 | 3686 | no | 5 |
| h2_k1 | 8 | 1 | `(1,0,0,0,0,0,0,2)` | 1109 | **7763** | 3.063752638474 | 12143 | no | 7 |
| h5_k2 | 8 | 2 | H5 on coords 0..4, zero last three | 224 | **10976** | 3.199304024304 | 12143 | no | 6 |

**Headline new periodic d=8 witness:** `witnesses/p4w11_d8_k2_M10976.txt`, `M=10976`, rate `3.199304024304`, period `H` of order 49 (`dim 2`, quotient rank bound `6`), exact zero conflicts, 224 occupied quotient cosets. It improves the prior periodic `d8_quotient_10633` (`M=10633`, rate 3.186632467738, |H|=49, 217 cosets) by `+343` points, but remains below the verified overall record `12143` (rate 3.239968212767). It is also below the verified records at d=4,5,6,7; no record is claimed.

### Construction details

- **h2_k1:** `H = < e0 + 2 e_{d-1} >` (order 7; avoids `D` since multiples give `(a,2a)` with at least one coordinate outside `{0,±1}`). On the two support coordinates the quotient is `K7` because the image of `D_2 union {0}` is all of `F7`; hence the lifted set is parameterised by `a in F7`, `(a, base_1, ..., base_{d-2}, 2a)`. Base codes: d=4 `BASE_D2` (10 points), d=5 `BASE_D3` (32 points), d=6 staged `seed_d4_108`, d=7 staged `seed_d5_367`, d=8 staged `seed_d6_1109`.
- **h5_k2:** `H5 = <(1,0,2,0,6),(0,1,2,0,1)>` embedded in coordinates 0..4 of F7^d. On F7^5 it avoids D (all 48 nonzero combinations checked), quotient size 343, connection-set size 122, and has an exact MILP/HiGHS maximum quotient independent set of size 7 (`C5_FREE` in `script.py`; status Optimal). In dimension d it is strong-product with `C7^{boxtimes(d-5)}`, so one takes the product with a base code in the last `d-5` coordinates: size 1 (d=5), 3 (d=6: `{(0),(2),(4)}` for C7), `BASE_D2` size 10 (d=7), `BASE_D3` size 32 (d=8).
- **h4_k2:** `H4 = <(1,0,1,2),(0,1,1,4)>` in F7^4; avoids D (checked over all 48 combinations), quotient connection-set size 40, and two nonadjacent quotient cosets `(0,0)` and `(3,1)` lift to `M=98`.

The lifted coordinates were generated deterministically and sorted; all have exact coordinate sums mod 7 and no conflicts. `witnesses/manifest.json` lists each witness path, SHA-256, H basis, M, rate, and rank bound.

---

## 3. What is exact vs. numerical / heuristic, and what failed or was killed

- **Exact:** all conflict counts for staged and new coordinates; all period-subgroup orders, bases, closure, rank; H-invariance of new witnesses; exact cyclotomic Fourier support for `d8_quotient_10633`; the count `|H|=49` and 217/117649 cosets; all construction algebra (`H cap D = empty`, lift independence).
- **Numerical labels:** full-FFT support counts and heavy-mode ranks for 12143/12119/12111; heuristic/local-search maxima; FFT magnitudes used only as cross-checks.
- **Failed / below-record exploratory attempts (not claimed as optimal):**
  - d=4, k=2: every valid 2D subspace (full enumeration; 6000 avoiding-subspace parameter rows with multiplicity) was checked for a quotient independent triple; none exists, so quotient alpha <= 2 and the lift is <= 98 (< 108). The explicit `M=98` witness realizes the maximum for H4.
  - d=5, k=2: all `140050` 2D subspaces were enumerated; `97240` avoid D, with connection sizes 122..228 (minimum 122). Heuristic/LS screening across the 34 size buckets found quotient independent sets of size at most 7; MILP on low-|S| representatives gave exact alpha=7 -> lift 343 (< 367). Heuristic screening is not an exhaustive optimality proof over all quotient graphs, but no larger lift was found.
  - d=5/6/7 k=1 and d=6/7 k=2 generic local searches were run (e.g. d=6 k=1 greedy+LS reached quotient 90 -> lift 630; d=6 k=2 reached 20 -> lift 980; d=7 structured H4 LS 58 -> lift 2842), all improved by the explicit product constructions above.
  - No d=4..8 periodic witness beats the verified overall records 108, 367, 1109, 3686, 12143.

## 4. Files

- `script.py` — standalone deterministic script (runs in ~60 s, stdlib + numpy).
- `output.json`, `captured_output.txt` — exact JSON output and captured stdout.
- `submission.json` — evidence-contract metadata.
- `witnesses/` — all new coordinate files + `manifest.json`.
