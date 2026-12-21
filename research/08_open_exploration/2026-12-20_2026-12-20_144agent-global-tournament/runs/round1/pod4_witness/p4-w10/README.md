# p4-w10 — exact linear-subgroup independent codes over F₇ in C₇^{⊠d}

**Agent:** `p4-w10` (Pod 4, `pod4_witness`)  
**Status:** `computer-assisted (exact arithmetic)` for the subspace / box / zero-conflict verification; the Fourier-support and rank facts are proved linear algebra. FFT and direct character sums are only numerical confirmation with recorded residuals.

## 1. Result

A linear subspace `H ≤ F₇^d` is an independent set in `C₇^{⊠d}` (all coordinates in `Z₇ = F₇`) iff

```
H ∩ {−1,0,1}^d = {0}     (equivalently, no nonzero codeword has all coordinates in {6,0,1} mod 7).
```

Every coset `a + H` is then independent too: any two distinct points of a coset differ by a nonzero vector of `H`. Each `H` has size `7^k` for `k = dim H`.

Explicit witnesses were constructed and independently verified:

| d | k | \|H\| | \|H^⊥\| | rank = d−k | support fraction 7^{−k} | rate \|H\|^{1/d} | zero-conflict | size / staged record |
|---:|---:|---:|---:|---:|---:|---:|:---:|---|
| 4 | 2 | 49 | 49 | 2 | 0.02040816 | 2.645751 | PASS | 49 / 108 = 45.37% |
| 5 | 3 | 343 | 49 | 2 | 0.00291545 | 3.214096 | PASS | 343 / 367 = **93.46%** |
| 6 | 3 | 343 | 343 | 3 | 0.00291545 | 2.645751 | PASS | 343 / 1109 = 30.93% |
| 7 | 3 | 343 | 2401 | 4 | 0.00291545 | 2.302422 | PASS | 343 / 3686 = 9.31% |
| 7 | 4 | 2401 | 343 | 3 | 0.00041649 | 3.040277 | PASS | 2401 / 3686 = **65.14%** |
| 8 | 4 | 2401 | 2401 | 4 | 0.00041649 | 2.645751 | PASS | 2401 / 12143 = 19.77% |

Staged record sizes are the lower-record sizes documented in `POD_WORKER_GUIDE.md` / `../data/`: d=4: 108, d=5: 367, d=6: 1109, d=7: 3686, d=8: 12143.

### Generator matrices (RREF over F₇, rows are a basis of H)

```
d=4,k=2:  [[1,0,4,3],
           [0,1,5,0]]

d=5,k=3:  [[1,0,0,5,6],
           [0,1,0,1,5],
           [0,0,1,4,3]]

d=6,k=3:  [[1,0,0,1,2,4],
           [0,1,0,4,3,6],
           [0,0,1,2,2,6]]

d=7,k=3:  [[1,0,0,0,5,0,6],
           [0,1,0,0,3,2,2],
           [0,0,1,0,3,2,0]]

d=7,k=4:  [[1,0,0,0,5,0,6],
           [0,1,0,0,3,2,2],
           [0,0,1,0,3,2,0],
           [0,0,0,1,2,4,1]]

d=8,k=4:  [[1,0,0,0,2,6,3,5],
           [0,1,0,0,0,5,1,0],
           [0,0,1,0,0,1,4,4],
           [0,0,0,1,2,5,6,6]]
```

The `(7,3)` witness is the span of the first three RREF rows of the `(7,4)` witness (a 3-dimensional subspace of it), then row-reduced. Full random-search provenance (seeds/trials/raw matrices) is in `output.json`; the search is deterministic and re-run by `script.py`.

### Annihilator basis and derivation

For generator matrix `G` (k×d), the annihilator is

```
H^⊥ = { a ∈ F₇^d : G aᵀ = 0 }  (row space of a (d−k)×d nullspace basis).
```

It is obtained from the RREF of `G`: for each free column `f`, set `a_f = 1`, the other free coordinates to `0`, and each pivot coordinate `a_p = −R[row(p), f] mod 7`. These `d−k` vectors satisfy `G aᵀ = 0` exactly (`orthogonality_G_A_transpose_mod7_is_zero: true` in `output.json`). The RREF annihilator bases are:

```
d=4,k=2:  [[1,0,0,2],[0,1,4,4]]
d=5,k=3:  [[1,0,2,6,3],[0,1,1,4,6]]
d=6,k=3:  [[1,0,0,2,3,3],[0,1,0,1,4,3],[0,0,1,0,1,3]]
d=7,k=3:  [[1,0,0,0,4,1,0],[0,1,0,0,2,4,3],[0,0,1,0,5,6,4],[0,0,0,1,0,0,0]]
d=7,k=4:  [[1,0,0,2,4,1,0],[0,1,0,5,2,4,3],[0,0,1,4,5,6,4]]
d=8,k=4:  [[1,0,0,0,0,1,2,3],[0,1,0,0,0,2,3,0],[0,0,1,0,6,2,4,4],[0,0,0,1,3,6,5,4]]
```

### Fourier transform of `1_H` (proved; numerically confirmed)

For a character `χ_a(x) = exp(2πi (a·x mod 7)/7)` of `F₇^d`:

```
1̂_H(a) = Σ_{h∈H} χ_a(h) = |H| if a ∈ H^⊥, and 0 if a ∉ H^⊥     (unnormalized sum)
1̂_H(a)/7^d = 7^{k−d} = |H|/7^d = 7^{−k} on H^⊥, and 0 off H^⊥.
```

Proof: if `a ∈ H^⊥`, then `χ_a ≡ 1` on `H`. If `a ∉ H^⊥`, choose `h₀ ∈ H` with `χ_a(h₀) ≠ 1`; translation by `h₀` permutes `H`, so the sum is multiplied by `χ_a(h₀)`, forcing it to be `0`. Hence the support is exactly `H^⊥`, an F₇-subspace of dimension `d−k`, so its F₇-rank is `d−k < d`; all nonzero Fourier coefficients have the same magnitude `|H|/7^d` (flat on `H^⊥`). Parseval check: `7^{d−k} (7^{k−d})² = 7^{−k} = |H|/7^d`.

Numerical confirmation in `output.json` (full separable FFT of the indicator array, plus direct character sums at the zero frequency, annihilator-basis frequencies, unit vectors outside, and deterministic random frequencies):

| d,k | total freq. | near-zero count | near-\|H\| count | other | max abs FFT residual (unnormalized) |
|---|---:|---:|---:|---:|---:|
| 4,2 | 2,401 | 2,352 | 49 | 0 | 5.13e−15 |
| 5,3 | 16,807 | 16,758 | 49 | 0 | 5.68e−14 |
| 6,3 | 117,649 | 117,296 | 343 | 0 | 5.68e−14 |
| 7,3 | 823,543 | 821,142 | 2,401 | 0 | 5.68e−14 |
| 7,4 | 823,543 | 823,200 | 343 | 0 | 4.55e−13 |
| 8,4 | 5,764,801 | 5,762,400 | 2,401 | 0 | 4.55e−13 |

Direct character-sum worst residuals are `≤ 1.14e−13` (all `direct_dft_pass: true`). The support theorem itself is not numerical: it is the proved linear-algebra statement above; the FFT only checks it on the whole grid.

The annihilator weight histograms (Hamming weight of all `7^{d−k}` vectors of `H^⊥`) are recorded in `output.json`; e.g. `d=5,k=3`: `{0:1, 4:30, 5:18}`; `d=8,k=4`: `{0:1, 3:12, 4:36, 5:156, 6:540, 7:984, 8:672}`. The Fourier magnitude histograms are exactly the counts in the table above (`other = 0`).

## 2. Exact verification performed

`script.py` writes the coordinate list of each witness to `witnesses/d{d}_k{k}_{size}.txt`, re-reads the written file, and checks:

1. parsed/unique counts, duplicate count, out-of-range count;
2. **box check** via span enumeration: number of nonzero codewords in `{0,1,6}^d` is `0` for every witness;
3. **bitmask pairwise independence verifier** (own exact verifier in `script.py`): coordinate bitmasks `B[j][a]`; for each vertex `u`, `AND_j (B[j][u_j−1] | B[j][u_j] | B[j][u_j+1])` minus self has popcount `0` → `conflicting_pairs = 0`;
4. **independent naive all-pairs verifier** (second, logically independent method): row-by-row direct modular differences; `0` conflicting pairs and `0` bad rows for every witness;
5. coordinates in the file equal the sorted span enumeration; sha256 recorded.

All six witnesses have `conflicting_pairs = 0`, `forbidden_nonzero_codewords_in_span = 0`, `unique_count = M`, `duplicate_count = 0`, `out_of_range_count = 0`, `zero_conflict_pass = true`.

Witness sha256:

```
d4_k2_49.txt    5d93c102abfc645029c0548fe70805ce25b6a8460efbd819cb285528e77204ca
d5_k3_343.txt   a15ec08886b1d75b1d04e766bbe3a9e60d3f98f7a9977965bf2d71ec8fae2172
d6_k3_343.txt   b0a98c9c709931deec3e7f9bfb016fae87b25877d851c032725452c0fe324ddb
d7_k3_343.txt   dbe24af0d10a64d80f5814651eb4ef17c8aa1487602040b2bff6effcaf06695f
d7_k4_2401.txt  93bb480dfcb40d3ba8deee040f626d5aedeeacd425992579f910e6f652521ec7
d8_k4_2401.txt  5b8e11bbba2491776718cc58dfc5efeeb2076ee488de8ea6e3d712b0e3cc4fc9
```

## 3. Killed higher-k targets (honest accounting)

| target (d,k) | would-be size | exact kill |
|---|---:|---|
| (4,3) | 343 | θ(C₇)^4 = 121.152193 < 343; additionally exhaustive over all 400 hyperplanes of F₇^4: every hyperplane contains 8–26 nonzero box vectors. |
| (5,4) | 2,401 | θ(C₇)^5 = 401.942659 < 2,401; additionally exhaustive over all 2,801 hyperplanes of F₇^5: every hyperplane contains 26–80 nonzero box vectors. |
| (6,4) | 2,401 | θ(C₇)^6 = 1,333.511977 < 2,401 (1.80× over the Lovász-theta cap). |
| (7,5) | 16,807 | θ(C₇)^7 = 4,424.148958 < 16,807 (3.80× over cap). |
| (8,5) | 16,807 | θ(C₇)^8 = 14,677.853918 < 16,807 (1.145× over cap). |

Here `θ(C₇) = 7 cos(π/7)/(1+cos(π/7)) = 3.317667207394096`, and the standard Hoffman/Lovász bound gives `α(C₇^{⊠d}) ≤ θ(C₇)^d`. The exhaustive hyperplane checks in `script.py` are exact F₇ arithmetic (all nonzero linear functionals modulo scalar multiples; `all_hyperplanes_contain_a_nonzero_box_vector: true`). Bounded deterministic random searches also found `0` hits for all five killed sizes (`trials_attempted` 200, 200, 200, 100, 100); those searches are only confirmation, the theta/hyperplane arguments prove impossibility.

**Prior-art check (read-only):**
- The `[5,3]_7` code in `research/04_specialized_attacks/boolean_3wave_attack/analytic_theory/REPORT_ANALYTIC_THEORY.md` (parity-check `[[1,0,1,1,3],[0,1,2,4,1]]`, `L_343`) was verified exactly: kernel basis `[[6,5,1,0,0],[6,3,0,1,0],[4,6,0,0,1]]`, 0 forbidden codewords, 0 conflicting pairs, 343 unique points. The clean-room code `G=[I₃ | [[2,1],[1,3],[3,6]]]` from `research/08_open_exploration/2026-12-19_clean-room-ub-obstructions/README.md` was also verified (0 conflicts). Our `d=5,k=3` witness is an independently found RREF matrix (different subspace representation).
- The prior 343-point object `H₄ = (1,2,3,1)^⊥` at d=4 (used as a Galois-hyperplane adversarial test in the boolean 3-wave files) is **not** an independent set: its kernel contains 10 nonzero vectors in `{0,±1}⁴`, including `(1,1,1,1)` since `1+2+3+1 ≡ 0 mod 7`. This is consistent with the exact kill of `(d=4,k=3)` above.

## 4. Relation to records and refutation of a full-rank/full-support universal

These are finite-d lower-bound witnesses only; they do **not** claim any asymptotic bound or improvement.

Every witness is a linear subspace, so its Fourier support is exactly the proper subspace `H^⊥` of F₇-rank `d−k < d`, with all `7^{d−k}` nonzero Fourier coefficients equal to `|H|/7^d` and all other `7^d−7^{d−k}` coefficients exactly zero. This directly refutes any universal statement that "large independent sets in C₇^{⊠d} have full heavy-mode F₇-rank d/d / full-support Bohr structure":

- d=5: size **343** is **93.46%** of the staged record 367, yet its Fourier support has rank **2 < 5** (only 49 of 16,807 frequencies are nonzero, all equal magnitude 1/49).
- d=7: size **2401** is **65.14%** of the record 3686, yet support rank **3 < 7** (343 nonzero frequencies out of 823,543).
- d=8: size **2401** is 19.77% of the record 12143, with support rank **4 < 8**; d=6: 343/1109 = 30.93%, rank 3 < 6; d=4: 49/108 = 45.37%, rank 2 < 4.
- The flat-spectrum class here is explicit and exact (annihilator-supported), not merely a numerical near-flat random example. The sizes are honestly below the record lower bounds except that d=5 is within 6.54% of the record; no claim is made that linear subgroups can reach or exceed records asymptotically.

## 5. Files and reproduction

```
script.py                         # standalone deterministic recomputation (stdlib + numpy)
output.json                       # exact JSON artifact (same bytes as captured_output.txt)
captured_output.txt               # stdout of `python3 -B -W error script.py`
submission.json                   # evidence-contract metadata
README.md                         # this file
witnesses/d4_k2_49.txt            # full coordinate lists (comments start with #)
witnesses/d5_k3_343.txt
witnesses/d6_k3_343.txt
witnesses/d7_k3_343.txt
witnesses/d7_k4_2401.txt
witnesses/d8_k4_2401.txt
witnesses/generators.json         # generator / annihilator matrices and hashes
```

Reproduce from this directory:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt
cp captured_output.txt output.json
```

Runtime ~12 s on local CPU; `script.py` uses only stdlib + numpy. No `__pycache__`, `.pyc`, compiled binaries, or writes outside this `p4-w10/` directory were created. Current output sha256: `0a32e8a0584146a3bbe325ffd5c0b7a1972765f14a64cb851aa352817746e2c2`; `output.json` and `captured_output.txt` are byte-identical.

**Closed-bucket check:** closest buckets are 18 (Multi-Mode Bohr-Set Dichotomy / heavy-mode rank discussion), 17 (Bohr structure), 22 (macroscopic Fourier leakage). This work does not re-propose a closed upper-bound engine; it supplies exact finite-d lower-bound witnesses and a structural falsifier (proper-subspace flat Fourier support) for universal full-rank/full-support claims.
