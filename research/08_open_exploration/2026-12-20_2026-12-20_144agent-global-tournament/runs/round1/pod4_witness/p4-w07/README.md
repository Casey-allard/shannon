# p4-w07 — Product-lift provenance for the high-`d` records

**Agent:** `p4-w07` (Pod 4, `pod4_witness`) · **Status:** `computer-assisted (exact arithmetic)`
**Scope:** finite lower-bound witnesses at `d = 1..8` and exact Cartesian-product structure only. **No asymptotic upper bound is claimed; rates `M^(1/d)` are finite diagnostics.**

All zero-conflict checks below are performed by the standalone script `script.py`
(exact Python big-integer bitmask arithmetic; no floating point enters the conflict
test). Every file hash is SHA-256. Run time ≈ 15 s; exit code 0 iff all checks pass.

---

## 1. Exact base witnesses (copied to `witnesses/base/`)

| d | M | rate `M^(1/d)` | conflicts | file | SHA-256 | provenance |
|---|---|---|---|---|---|---|
| 1 | 3 | 3.000000 | 0 | `seed_d1_3.txt` | `b7d98c22…` | constructed `{0,2,4} ⊂ Z_7`; classical `α(C_7)=3` |
| 2 | 10 | 3.162278 | 0 | `seed_d2_10.txt` | `78923624…` | decoded big-endian base-7 from Stage4 `seed_c7_d2_best.txt` tokens `6 17 19 4 30 44 32 35 8 21` (source SHA-256 `326e5c34…`) |
| 3 | 33 | 3.207534 | 0 | `seed_d3_33.txt` | `efd82d50…` | verbatim copy of `research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt` (extracted from Stage36 receipts; same file hash) |
| 4 | 108 | 3.223710 | 0 | `seed_d4_108.txt` | `fe438f33…` | Stage12 `plan_a1_cont_md/seeds/seed_d4_108.txt` (byte-identical to lead-staged copy) |
| 5 | 367 | 3.257866 | 0 | `seed_d5_367.txt` | `d10f43a2…` | Stage12 `plan_a1_cont_md/seeds/seed_d5_367.txt` (byte-identical to lead-staged copy) |

Alternative `d=2` witness from the Stage36 formula `c2[k]=((7k)//10 mod 7, (21k)//10 mod 7)`
(`probe_s36_3_g1_and_antibohr.py:525`) is also verified: 10 points, 0 conflicts,
saved as `witnesses/factors/alt_d2_stage36_formula_10.txt`. It is a different
point set from `seed_d2_10.txt` but lies in the same `D14 wr S2` orbit: applying
`x ↦ −x+4` to both coordinates of `seed_d2_10.txt` gives exactly the formula set
(recorded in `output.json`).

## 2. Exact verification of the staged records

| record | d | M | rate | conflicts | SHA-256 of coordinate file |
|---|---|---|---|---|---|
| `d6_1109_seed12` | 6 | 1109 | 3.217278 | 0 | `57cf1b4d…` |
| `d7_3686_seed12` | 7 | 3686 | 3.232272 | 0 | `a03c2231…` |
| `d8_12143_stage21` | 8 | 12143 | 3.239968 | 0 | `79e5decb…` |
| `d7_WIT_STRIKE3_3670_coords` | 7 | 3670 | 3.230264 | 0 | `49882cd1…` |
| `d8_WIT_STRIKE3_12111_coords` | 8 | 12111 | 3.238900 | 0 | `48285d23…` |

Re-decoding the raw integer files (`witnesses/sources/d7_WIT_STRIKE3_3670_integers.txt`,
`…d8_WIT_STRIKE3_12111_integers.txt`, big-endian base 7, last coordinate least
significant) reproduces the staged coordinate sets exactly (3670 and 12111 unique
points). All parsed counts equal unique counts; duplicates = out-of-range = 0.

---

## 3. Are the staged records pure Cartesian products? (all coordinate splits tested)

A set `S ⊂ Z_7^d` is a pure product for a coordinate partition `C | C^c` iff
`|proj_C(S)| · |proj_{C^c}(S)| = |S|`. Testing every coordinate subset `C`
(`k ≤ d/2`, i.e. all `Σ C(d,k)` unordered splits) covers every coordinate
permutation. Coordinate-wise translations `x ↦ x+t` and dihedral relabelings
`x ↦ ±x+t` act coordinate-wise and preserve the set of factorizing splits, so the
test is invariant under the full automorphism group `D14 wr S_d` of `C_7^{⊠d}`.

| record | d | M | splits tested | factorizing splits | verdict |
|---|---|---|---|---|---|
| `d6_1109_seed12` | 6 | 1109 | 41 | none | **NOT a pure product** (M=1109 is prime) |
| `d7_3686_seed12` | 7 | 3686 | 63 | none | **NOT a pure product** (`3686 = 2·19·97`, but no coordinate split factorizes) |
| `d8_12143_stage21` | 8 | 12143 | 162 | none | **NOT a pure product** (M=12143 is prime) |
| `d7_WIT_STRIKE3_3670_coords` | 7 | 3670 | 63 | **one:** coords `{5,6}` (10 pts) × `{0,1,2,3,4}` (367 pts) | **PURE PRODUCT: 367 × 10** |
| `d8_WIT_STRIKE3_12111_coords` | 8 | 12111 | 162 | **one:** coords `{5,6,7}` (33 pts) × `{0,1,2,3,4}` (367 pts) | **PURE PRODUCT: 367 × 33** |
| base `d4_108` | 4 | 108 | 10 | none | not a pure product |
| base `d5_367` | 5 | 367 | 15 | none | not a pure product |

### Factor identification (the subtle part)

* **`d7 3670` = `A × B`** with `A` on coordinates `0..4` (367 pts) and `B` on `5,6` (10 pts).
  - `A` is **exactly equal** (as a point set) to the big-endian base-7 decoding of
    `WIT_STRIKE2_D5_FINAL_d5_sz367.txt` = `CRYSTAL367_tid6_s1_15_s2_228.txt`
    (byte-identical files, SHA-256 `7bc2025f…`). It is **not** the staged Stage12
    `seed_d5_367.txt` (that 367-code is a different set / different histogram orbit).
  - `B` is an explicit 10-point independent set in `Z_7^2`:
    `[(0,0),(1,3),(1,5),(2,1),(3,6),(4,2),(4,4),(5,0),(6,2),(6,5)]`.
    It is **not** `seed_d2_10`, not the Stage36 formula, and not even `D14 wr S2`-equivalent
    to either (exhaustive search over coordinate permutations × `±x+t` per coordinate).
    Saved as `witnesses/factors/d7_WIT_STRIKE3_3670_coords_factorB_d2_10.txt` (0 conflicts).
* **`d8 12111` = `A × B`** with `A` on coordinates `0..4` (367 pts) and `B` on `5,6,7` (33 pts).
  - `A` is again exactly the decoded `WIT_STRIKE2`/`CRYSTAL367` d5 witness (not `seed_d5_367`).
  - `B` is an explicit 33-point independent set in `Z_7^3`, saved as
    `witnesses/factors/d8_WIT_STRIKE3_12111_coords_factorB_d3_33.txt` (0 conflicts).
    It is not `seed_d3_33` and not `D14 wr S3`-equivalent to it.
* Both unique factors are saved under `witnesses/factors/` and independently verified
  zero-conflict; rebuilding `A × B` reproduces the staged record set exactly.

**Provenance explanation (read-only repository source, not needed for the checks):**
`research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/c7_gpu_e8_master.cu`
lines 1200–1309 construct `make_prod7` (`v*49+w`, 5D block most significant) from
`ref367=base_X.txt`, `c367b=CRYSTAL367_tid6_s1_15_s2_228.txt`,
`c367c=WIT_CAL5_d5_sz367.txt`, each × `make_opt_d2()`, and `make_prod8` (`v*343+w`)
each × `make_opt_d3()`. `track1d.log` records `NUCLEATE-INIT … max_sz=3670` (D7)
and `max_sz=12111` (D8), exactly the sizes of these product seeds; the run never
exceeded them. This matches the extracted factors and the unique split found. The
`d2`/`d3` factors are the outputs of the CUDA host routines `make_opt_d2()` /
`make_opt_d3()` (greedy + random walk; RNG-dependent); we record them explicitly
instead of re-running that RNG.

**Answers:** `d7 3670` = `(WIT_STRIKE2 d5 367) × (explicit 10-pt d2 set)` — a pure
product, though *not* the product of the staged Stage12 d5 seed with either known d2
seed. `d8 12111` = `(WIT_STRIKE2 d5 367) × (explicit 33-pt d3 set)` — pure product.
`d6 1109`, `d7 3686`, `d8 12143` are not pure coordinate products at all (and
`1109`, `12143` are prime, so no nontrivial factorization by cardinality).

---

## 4. Exhaustive strong products of verified codes at d = 6, 7, 8

Every integer partition of `d` with at least two parts is built as the ordered
coordinate concatenation `I_{p1} × … × I_{pk}` of the verified codes (d1..d5 base
witnesses; d6 = 1109 and d7 = 3686 records for parts 6 and 7). By the standard
product bound, a strong product of independent sets is independent; each of the
**45** materialized products was additionally verified exactly from its coordinate
file (all 45 PASS with 0 conflicting pairs; files in `witnesses/products/`,
`M` matches expected). `d6`: 10 products, `d7`: 14, `d8`: 21.

### d = 6 (10 products)

| dims | factor sizes | M | rate | conflicts | status |
|---|---|---|---|---|---|
| 5×1 | 367×3 | **1101** | 3.213398 | 0 | PASS |
| 3×3 | 33×33 | 1089 | 3.207534 | 0 | PASS |
| 4×2 | 108×10 | 1080 | 3.203101 | 0 | PASS |
| 2×2×2 | 10×10×10 | 1000 | 3.162278 | 0 | PASS |
| 3×2×1 | 33×10×3 | 990 | 3.156985 | 0 | PASS |
| 4×1×1 | 108×3×3 | 972 | 3.147345 | 0 | PASS |
| 2×2×1×1 | 10×10×3×3 | 900 | 3.107233 | 0 | PASS |
| 3×1×1×1 | 33×3×3×3 | 891 | 3.102032 | 0 | PASS |
| 2×1×1×1×1 | 10×3×3×3×3 | 810 | 3.053146 | 0 | PASS |
| 1×1×1×1×1×1 | 3×3×3×3×3×3 | 729 | 3.000000 | 0 | PASS |

### d = 7 (14 products)

| dims | factor sizes | M | rate | conflicts | status |
|---|---|---|---|---|---|
| 5×2 | 367×10 | **3670** | 3.230264 | 0 | PASS |
| 4×3 | 108×33 | 3564 | 3.216767 | 0 | PASS |
| 6×1 | 1109×3 | 3327 | 3.185300 | 0 | PASS |
| 5×1×1 | 367×3×3 | 3303 | 3.182008 | 0 | PASS |
| 3×2×2 | 33×10×10 | 3300 | 3.181595 | 0 | PASS |
| 3×3×1 | 33×33×3 | 3267 | 3.177030 | 0 | PASS |
| 4×2×1 | 108×10×3 | 3240 | 3.173266 | 0 | PASS |
| 2×2×2×1 | 10×10×10×3 | 3000 | 3.138568 | 0 | PASS |
| 3×2×1×1 | 33×10×3×3 | 2970 | 3.134065 | 0 | PASS |
| 4×1×1×1 | 108×3×3×3 | 2916 | 3.125861 | 0 | PASS |
| 2×2×1×1×1 | 10×10×3×3×3 | 2700 | 3.091682 | 0 | PASS |
| 3×1×1×1×1 | 33×3×3×3×3 | 2673 | 3.087246 | 0 | PASS |
| 2×1×1×1×1×1 | 10×3×3×3×3×3 | 2430 | 3.045496 | 0 | PASS |
| 1×1×1×1×1×1×1 | 3×3×3×3×3×3×3 | 2187 | 3.000000 | 0 | PASS |

### d = 8 (21 products)

| dims | factor sizes | M | rate | conflicts | status |
|---|---|---|---|---|---|
| 5×3 | 367×33 | **12111** | 3.238900 | 0 | PASS |
| 4×4 | 108×108 | 11664 | 3.223710 | 0 | PASS |
| 6×2 | 1109×10 | 11090 | 3.203439 | 0 | PASS |
| 7×1 | 3686×3 | 11058 | 3.202282 | 0 | PASS |
| 5×2×1 | 367×10×3 | 11010 | 3.200541 | 0 | PASS |
| 3×3×2 | 33×33×10 | 10890 | 3.196160 | 0 | PASS |
| 4×2×2 | 108×10×10 | 10800 | 3.192846 | 0 | PASS |
| 4×3×1 | 108×33×3 | 10692 | 3.188837 | 0 | PASS |
| 2×2×2×2 | 10×10×10×10 | 10000 | 3.162278 | 0 | PASS |
| 6×1×1 | 1109×3×3 | 9981 | 3.161526 | 0 | PASS |
| 5×1×1×1 | 367×3×3×3 | 9909 | 3.158666 | 0 | PASS |
| 3×2×2×1 | 33×10×10×3 | 9900 | 3.158307 | 0 | PASS |
| 3×3×1×1 | 33×33×3×3 | 9801 | 3.154342 | 0 | PASS |
| 4×2×1×1 | 108×10×3×3 | 9720 | 3.151072 | 0 | PASS |
| 2×2×2×1×1 | 10×10×10×3×3 | 9000 | 3.120903 | 0 | PASS |
| 3×2×1×1×1 | 33×10×3×3×3 | 8910 | 3.116985 | 0 | PASS |
| 4×1×1×1×1 | 108×3×3×3×3 | 8748 | 3.109844 | 0 | PASS |
| 2×2×1×1×1×1 | 10×10×3×3×3×3 | 8100 | 3.080070 | 0 | PASS |
| 3×1×1×1×1×1 | 33×3×3×3×3×3 | 8019 | 3.076203 | 0 | PASS |
| 2×1×1×1×1×1×1 | 10×3×3×3×3×3×3 | 7290 | 3.039772 | 0 | PASS |
| 1×1×1×1×1×1×1×1 | 3×3×3×3×3×3×3×3 | 6561 | 3.000000 | 0 | PASS |

---

## 5. Best pure-product lower bounds vs verified records

| d | best pure product | partition | pure-product rate | verified record | record rate | record − product | gain |
|---|---|---|---|---|---|---|---|
| 6 | **1101** | 367×3 | 3.213398 | **1109** | 3.217278 | **+8** | +0.7266% |
| 7 | **3670** | 367×10 | 3.230264 | **3686** | 3.232272 | **+16** | +0.4360% |
| 8 | **12111** | 367×33 | 3.238900 | **12143** | 3.239968 | **+32** | +0.2642% |

The best pure products at d=7 and d=8 *are* the WIT_STRIKE3 records 3670 and
12111 (with the factors identified in §3). The d=6, d=7, d=8 record witnesses
`1109`, `3686`, `12143` are non-product gains of +8, +16, +32 over the best pure
product. The Stage21 d=8 record 12143 is a finite lower-bound witness only.

---

## 6. What is proved / verified / not claimed

* **Exact (computer-assisted, exact integer arithmetic):** all zero-conflict
  statements, the factorization verdicts (exhaustive over all coordinate splits),
  the non-equivalence of the extracted `d2`/`d3` factors to the staged base seeds
  under `D14 wr S_d`, and the exact equality of the `d5` factor to the decoded
  `WIT_STRIKE2`/`CRYSTAL367` witness.
* **Ordinary proof (not relied on numerically):** product of independent sets is
  independent in `C_7^{⊠(d1+d2)}`; `|proj_C(S)|·|proj_{C^c}(S)|=|S|` iff `S` is a
  Cartesian product; prime `M` rules out a nontrivial product.
* **Not claimed:** no asymptotic upper bound, no proof that `3686`, `1109`, or
  `12143` are optimal or maximal, no claim that non-product records cannot be
  further improved, no claims beyond the listed explicit witnesses.
* **Numerical only:** the rate values `M^(1/d)` are floating-point diagnostics.

## 7. Files and reproduction

```
p4-w07/
  script.py                 standalone recomputation (stdlib + numpy; ~15 s)
  output.json               exact JSON stdout of script.py
  captured_output.txt       same JSON captured from the run
  provenance.json           source archive hashes + witness file hashes + derivation notes
  submission.json           evidence-contract summary
  README.md                 this file
  witnesses/
    base/                   seed_d1_3, seed_d2_10, seed_d3_33, seed_d4_108, seed_d5_367
    records/                d6_1109_seed12, d7_3686_seed12, d8_12143_stage21,
                            d7_WIT_STRIKE3_3670_coords, d8_WIT_STRIKE3_12111_coords
    sources/                raw integer encodings of WIT_STRIKE3 d7/d8 and WIT_STRIKE2 d5
    factors/                extracted factors (A: d5 367; B: d2 10 / d3 33) + alt d2 formula
    products/               45 explicit product coordinate files (d6:10, d7:14, d8:21)
```

Reproduce (CPU only, no bytecode):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt   # exit 0, all_verification_checks_pass=true
cmp captured_output.txt output.json
```

`script.py` reads only files under `witnesses/` and rewrites
`witnesses/factors/`, `witnesses/products/`, and `provenance.json` deterministically.
Witness files are byte-identical copies of the read-only repository sources listed
in `provenance.json` (`source_archive`); no protected path was modified.
