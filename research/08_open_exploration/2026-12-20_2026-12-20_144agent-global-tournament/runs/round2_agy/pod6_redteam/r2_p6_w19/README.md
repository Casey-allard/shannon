# `r2_p6_w19` — Independent Verification of $C_7^{\boxtimes d}$ Benchmark Records (`d=4..8`)

**Status:** `computer-assisted (exact arithmetic)` (core independence, maximality, uniqueness, cube-packing, hole-fraction, overlap, and $\mathbb{Z}[\rho]$ floor checks); supplemental FFT spectral diagnostics are explicitly marked `numerical`.  
**Candidate / Gate v8:** Not an upper-bound candidate (`is_candidate: false`, `gate_passed: false`).  
**Runtime:** `6.48s` total on pinned Python 3.15.0 (`numpy 2.5.4`, `scipy 1.18.1`).

---

## 1. Exact Arithmetic Verifications (`7/7 PASS`, Zero Floats)

Every staged witness file was checked for exact integer coordinates in `{0..6}`, exact cardinality, zero duplicates, and **zero conflicts under three independent exact integer methods**:

1. **Method 1 (`cube_packing`):** Exact disjoint $2^d$-cube packing $I + \{0,1\}^d \pmod 7$ using `np.bincount` into a `uint16` array of size $7^d$ (handles duplicates cleanly; exact iff `max_cube_occupancy == 1` and `covered_cells == sum_cube_occupancy == M * 2^d`).
2. **Method 2 (`pairwise_linf`):** Independent coordinate-only cyclic $L_\infty$ distance check (`all_pairs` for $d \le 6$; exact $x_0$-slice partition covering all unordered pairs with $d_{C_7}(x_0, y_0) \le 1$ for $d \ge 7$).
3. **Method 3 (`neighbor_offsets`):** Exact $3^d - 1$ nonzero neighbor-offset lookup in $\mathbb{Z}_7^d$ (reverse stride order vs Method 1), plus exact separable $d$-axis closed-neighborhood $N[I]$ dilation for maximality (`uncovered_count`).

| ID | $d$ | $M$ | $N = 7^d$ | SHA-256 (prefix) | Certified $M^{1/d}$ (floor, 16dp) | Exact Holes ($7^d - M2^d$) | Coverage $M2^d/7^d$ | Maximal (`uncov`) | 1D Slice min/max (ratio) | Func Axes | M1 / M2 / M3 |
|---|---:|---:|---:|---|---:|---:|---:|---|---|---|:-:|
| `d4_108` | 4 | 108 | 2,401 | `491d27b89b605990` | `3.2237097954706257` | 673 | 71.9700% | Yes (`0`) | 15/16 (`1.066667`) | `[3]` | PASS / PASS / PASS |
| `d5_367` | 5 | 367 | 16,807 | `ce245a1ebca732d2` | `3.2578659667835159` | 5,063 | 69.8756% | Yes (`0`) | 46/56 (`1.217391`) | `[]` | PASS / PASS / PASS |
| `d6_1109` | 6 | 1,109 | 117,649 | `19d5e13f704893c0` | `3.2172780132542078` | 46,673 | 60.3286% | Yes (`0`) | 21/320 (`15.238095`) | `[5]` | PASS / PASS / PASS |
| `d6_1118` | 6 | 1,118 | 117,649 | `44dc88356a469f9d` | `3.2216149645731530` | 46,097 | 60.8182% | Yes (`0`) | 95/202 (`2.126316`) | `[]` | PASS / PASS / PASS |
| `d7_3670` | 7 | 3,670 | 823,543 | `205476ce9aa28ec5` | `3.2302639388852026` | 353,783 | 57.0413% | Yes (`0`) | 367/734 (`2.0`) | `[6]` | PASS / PASS / PASS |
| `d7_3686` | 7 | 3,686 | 823,543 | `0ddd040020823bfe` | `3.2322720320894334` | 351,735 | 57.2900% | Yes (`0`) | 375/734 (`1.957333`) | `[]` | PASS / PASS / PASS |
| `d8_12143` | 8 | 12,143 | 5,764,801 | `79e5decb5fe82755` | `3.2399682127669967` | 2,656,193 | 53.9239% | Yes (`0`) | 1468/2184 (`1.487738`) | `[]` | PASS / PASS / PASS |

*Full 64-hex SHA-256 hashes, exact reduced fractions, 30-digit certified $M^{1/d}$ floors, and per-axis 1D histograms are in `output.json`.*

### Source Cross-Checks & Overlaps (Exact)
- **`d6_stage25_1118.txt` vs `research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json`:** `exact_set_equal = true` (`1118/1118`).
- **`d6_1109` vs `d6_1118`:** intersection `14`, union `2,213` (`1,095` only in `1109`, `1,104` only in `1118`).
- **`d7_3670` vs `d7_3686`:** intersection `10`, union `7,346` (`3,660` only in `3670`, `3,676` only in `3686`).

### Negative Self-Tests (Mutation Checks, `PASS`)
- `d=4` wrap-around neighbor injection: caught by M1 (`max_cube_occupancy = 2`), M2 (`6` conflicts), M3 (`12` ordered hits).
- `d=4` duplicate vertex injection: caught by M1 (`max_cube_occupancy = 2`), M2 (`1` conflict), M3 (`unique_count = 107`).
- `d=8` slice-boundary (`x_0 = 0` vs `x_0 = 6`) wrap-around conflict injection: caught by M1 (`max_cube_occupancy = 2`), M2 (`18` conflicts).

---

## 2. Exact $\mathbb{Z}[\rho]$ Algebraic Reference Constants ($\rho = 2\cos(\pi/7)$)

Minimal polynomial: $\rho^3 - \rho^2 - 2\rho + 1 = 0$. Exact integer identities verified:
- $\vartheta(C_7) = (-1, 6, -2) = -1 + 6\rho - 2\rho^2 \approx 3.317667207394095392\ldots$
- $\vartheta(\overline{C_7}) = (5, 2, -2) = 5 + 2\rho - 2\rho^2 \approx 2.109916264174742382\ldots$
- $\vartheta(C_7)\cdot\vartheta(\overline{C_7}) = (7, 0, 0) = 7$ exact in $\mathbb{Z}[\rho]$.
- Exact `Fraction` interval bisection ($10^{-70}$ width) certifies `floor(vartheta(C_7)^d)` for $d = 1..8$: **`[3, 11, 36, 121, 401, 1333, 4424, 14677]`**, and every power has $(c_1, c_2) \ne (0, 0)$ (degree-3 irrational over $\mathbb{Q}$).

| $d$ | $\vartheta(C_7)^d$ in $\mathbb{Z}[\rho]$ | Exact $\lfloor\vartheta(C_7)^d\rfloor$ | Best staged $M$ | Gap to floor | $M / \vartheta(C_7)^d$ (f64) |
|---:|---|---:|---:|---:|---:|
| 4 | `[2793, -7840, 3528]` | `121` | `108` | `13` | `0.891441` |
| 5 | `[-32585, 91238, -40474]` | `401` | `367` | `34` | `0.913066` |
| 6 | `[376957, -1056440, 470596]` | `1333` | `1118` | `215` | `0.838388` |
| 7 | `[-4372221, 12249902, -5450270]` | `4424` | `3686` | `738` | `0.833155` |
| 8 | `[50673105, -141985536, 63194320]` | `14677` | `12143` | `2534` | `0.827301` |

---

## 3. Numerical Reference Constants (`float64` $\mathbb{Z}_7^d$ FFT Diagnostics)

Using the canonical bad-coordinate weight $b_{34}(\chi) = \#\{j : \chi_j \in \{3, 4\}\}$ ($B_0 = \{b_{34} = 0\} = \{0,1,2,5,6\}^d$, excluding DC $\chi = 0$ from non-principal mass):

| ID | Parseval rel err | $\max_{\chi\ne 0}|\hat x(\chi)|/M$ | $B_0$ ($b_{34}=0$) | $b_{34}=1$ | $b_{34}\in\{1..3\}$ | 3-coset slab max | Heavy $b_{34}=1$ ($\ge 0.25M$) | $\mathbb{F}_7$ rank |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `d4_108` | `0.00e+00` | `0.682408` | `7.2497%` | `63.7228%` | `92.5109%` | `46.1217%` | `32` | `4/4` |
| `d5_367` | `0.00e+00` | `0.681036` | `6.0585%` | `53.2723%` | `91.5027%` | `44.0342%` | `50` | `5/5` |
| `d6_1109` | `0.00e+00` | `0.527448` | `4.4355%` | `38.6619%` | `89.0550%` | `46.6860%` | `52` | `6/6` |
| `d6_1118` | `1.13e-16` | `0.643811` | `4.5896%` | `37.2068%` | `88.9620%` | `46.2940%` | `64` | `6/6` |
| `d7_3670` | `0.00e+00` | `0.711264` | `1.7495%` | `19.6750%` | `88.4381%` | `47.3794%` | `66` | `7/7` |
| `d7_3686` | `0.00e+00` | `0.692482` | `2.0461%` | `24.1865%` | `89.3687%` | `45.9231%` | `70` | `7/7` |
| `d8_12143` | `0.00e+00` | `0.607904` | `1.2001%` | `15.5073%` | `83.0554%` | `45.6702%` | `98` | `8/8` |

### Sync Note vs `MASTER_OBSTRUCTION_MAP` §6 E2 / R3
- `witness_wa_c2_d7_from3686.txt` reproduces §6 E2 identically (`0.692482`, `24.1865%`, `89.3687%`, `45.92%`, `70` heavy $b_{34}=1$ modes at rank `7/7`).
- `d4_108`, `d5_367`, `d6_1109`, and `d7_3670` in the staged files above are distinct 0-conflict representatives from the ones summarized in §6 E2 / R3 (for instance, this `witness_wa_d6_func_1109.txt` has 1D-slice ratio `320/21 = 15.238095`, not `44.875`). Exact SHA-256 hashes in `output.json` lock each staged file unambiguously for Round-2 sync.
- `d8_12143` matches §6 E3 / R3 (`rate = 3.2399682128`, 1D-slice ratio `2184/1468 = 1.487738`).

---

## 4. Proved / Exact / Numerical / Killed Separation
- **Proved (by exhaustive exact finite verification):** Zero conflicts, uniqueness, maximality (`uncovered_count = 0`), cube coverage/holes, `d6_1118` source equality, same-$d$ overlaps, and $\mathbb{Z}[\rho]$ values/floors of $\vartheta(C_7)^d$ ($d=1..8$).
- **Numerical:** `float64` $\mathbb{Z}_7^d$ FFT spectral diagnostics (Parseval relative error $\le 1.13 \times 10^{-16}$).
- **Killed / Refuted:** None (all 7 staged benchmark witnesses passed). Note that all 7 remain finite lower-bound benchmarks with rates $\le 3.257866 < 3.258840$ (current certified Lean 4 lower bound on $\Theta(C_7)$).
