# p4_w10 — `d=6,7` Algebraic / Cyclic / Multi-Coset / Quadratic-Shift / Piecewise-Linear Generator Sweep

## Scope & Honest Verdict
- **Goal:** Sweep non-standard multi-coset, quadratic-shift, piecewise-linear, quotient-graph `F_7`-subspace, and non-Toeplitz circulant/skew-circulant generators on `Z_7^6` and `Z_7^7` (avoiding exhausted 1-coset `3I+S` banded Toeplitz sweeps) to find structurally distinct high-`|I|` independent sets breaking homogeneity assumptions.
- **Record status:** **No new record found.**
  - Best `d=6` non-lift witness: **`M = 1029`** (`rate = 3.177381`, `92.04%` of true map record `1118` [§6 E3], `92.79%` of staged `1109`). (A reducible `3+3` split circulant `[3,0,1,0,-1,0]` with `det = 1296 = 36^2` reached `1089 = 33^2` in the initial pass and is explicitly classified as reducible, not a genuine 6D generator.)
  - Best `d=7` non-lift witness: **`M = 3430`** (`rate = 3.199205`, `93.05%` of staged `3686`).
  - Lifted baselines (`F3b`, `F6b`) reproduced `1101 = 3*367` (`d=6`) and `3670 = 10*367` (`d=7`) purely by importing `d5_367`, and are excluded from non-lift claims.
- **Status:** `computer-assisted (exact arithmetic)` for all saved witness cardinalities, `0`-conflict independence (`min L_inf >= 2 mod 7`), `F_7` affine ranks, slice balances, and modular HNF lattice determinants. The search coverage itself is finite/heuristic (`is_candidate: false`, `gate_passed: false` — this is a lower-bound witness/structure sweep, not a Species-1 all-`7^d` obstruction or Species-2 upper-bound functional).

## Scripts & Reproducibility
All commands run with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`:
1. [`sweep.py`](sweep.py) → [`output.json`](output.json), [`best_witnesses.json`](best_witnesses.json) (`68.72s`).
   - Replaced the naive Euclidean `column_hnf_det` (which suffered bigint coefficient blowup and hung on `d=7` F5) with exact **modular Domich–Kannan–Trotter HNF** modulo `D = |det(B)|` via Bareiss `_exact_int_det` + `_xgcd` (verified exact on `99/100` random 7×7 matrices, 1 skipped for `D > 6000`, 10/10 exact coset bijections).
   - Fixed nothing in `F6c` (`random_greedy_baseline` returned `0` because `greedy_prune_and_complete` exits on empty input); proper random-greedy baselines are reported in `deep_multicoset_sweep.py` Part C3.
2. [`deep_multicoset_sweep.py`](deep_multicoset_sweep.py) → [`deep_output.json`](deep_output.json), [`deep_witnesses.json`](deep_witnesses.json) (`73.41s`).
   - Fixed an initial `mode = tested % 4` bug in Part A (now `mode = attempts % 4`) and added strict irreducibility filtering (`gcd(d, nonzero_indices) == 1`) in Part B.

## Exact Verified Results (Zero-Shared-Code Pairwise `L_inf >= 2 mod 7` Verified)

### 1. Best Non-Lift Witnesses (`deep_witnesses.json`)
| Tag | `d` | `M` | `M^(1/d)` | Family / Generator | `stab` | `F_7` rank | `max_tv` | `b0` | `b1` | `max\|x̂\|/M` | `E_add/(M^4/7^d)` | Notes |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| `PartA_d7_k3` | 7 | **3430** | `3.199205` | Coupled `k=3` `F_7`-subspace (`10` cosets of `343`) | **343** | **5 / 7** | `0.0000` | `0.0381` | `0.2507` | `1.0000` | `109.01` | `0` holes; exact slice `[490]*7` all coords; basis `[[1,0,0,6,1,4,6],[0,1,0,3,0,3,5],[0,0,1,2,4,5,4]]` |
| `PartB_d7` | 7 | **3171** | `3.163522` | Irreducible mixed circulant `K=1` | `1` | `7 / 7` | `0.0063` | `0.0468` | `0.3276` | `0.6651` | `15.44` | `row0=[3,1,-2,-1,-2,2,1]`, `det=3376`, `r_min=1.90758`, `core=3165` + `6` holes |
| `PartA_d6_k3` | 6 | **1029** | `3.177381` | Coupled `k=3` `F_7`-subspace (`3` cosets of `343`) | **343** | **4 / 6** | `0.0000` | `0.0691` | `0.3575` | `1.0000` | `80.46` | `0` holes; exact slice `[147]*7` all coords; basis `[[1,5,0,0,3,3],[0,0,1,0,6,3],[0,0,0,1,4,3]]` |
| `PartB_d6` | 6 | **978** | `3.150575` | Irreducible skew-negacyclic `K=1` | `1` | `6 / 6` | `0.0147` | `0.0536` | `0.3513` | `0.6970` | `10.44` | `row0=[3,0,0,1,0,1]`, `det=1053`, `r_min=1.79487`, `core=953` + `25` holes |
| `PartA_d6_k2` | 6 | **931** | `3.124820` | Coupled `k=2` `F_7`-subspace (`19` cosets of `49`) | **49** | `6 / 6` | `0.0000` | `0.0753` | `0.3880` | `0.7393` | `15.02` | `0` holes; exact slice `[133]*7` all coords; basis `[[1,0,3,0,4,2],[0,1,1,2,1,1]]` |

### 2. Broad Family Sweep Summary (`sweep.py` + `deep_multicoset_sweep.py`)
- **Random-greedy baselines (Part C3):** `d=6`: `M=685` (`rate=2.969033`); `d=7`: `M=2043` (`rate=2.970951`).
- **Quotient-graph coset-count histograms (Part A):**
  - `d=6, k=2` (`45` subspaces, `|V|=49`): `{13: 1, 17: 4, 18: 31, 19: 9}` (max `19*49 = 931`; none reached `22*49=1078` or `23*49=1127`).
  - `d=6, k=3` (`40` subspaces, `|V|=343`): `{1: 6, 2: 26, 3: 8}` (max `3*343 = 1029`; `4*343 = 1372 > vartheta(C_7)^6 = 1333.7`, impossible).
  - `d=7, k=3` (`60` subspaces, `|V|=343`): `{6: 6, 7: 7, 8: 37, 9: 9, 10: 1}` (max `10*343 = 3430`; none reached `11*343=3773`).
- **Weak / killed non-lift families (near random-greedy baseline, flat spectra):**
  - `F2` multi-coset Korobov rank-1: `d=6: 807`, `d=7: 2136`.
  - `F3a/F3c` mod-`M` quadratic fibers / `F_7` quadratic cosets: `d=6: 717 / 714`, `d=7: 2100 / 2059`.
  - `F4a/F4b/F4c` piecewise-shifted cosets / sawtooth / multi-mode Bohr: `d=6: 730 / 739 / 794`, `d=7: 2203 / 2166 / 2192`.
  - `PartC1` true switched-slope piecewise-linear congruences: `d=6: 724` (`max|xhat|=0.3040`), `d=7: 2121` (`max|xhat|=0.4386`).
  - `PartC2` `F_{49}` conic/norm algebraic sets (`d=6`): `801` (`max|xhat|=0.4872`, `E_add/rand=1.87`).
- **Staged-record note:** On `witness_wa_d6_func_1109.txt`, exact FFT gave `M=1109`, `b0=0.04435`, `b1=0.38662`, `max|xhat|/M=0.52745` (top mode `[2,-2,2,-2,0,-2]`), confirming it is a different `1109`-set than the one quoted in map §6 E2 (`max|xhat|/M=0.679184`); `d7_3686` matches §6 E2 to 5+ decimal places (`b1=0.24186`, `max|xhat|/M=0.69248`).

## Closed-Bucket Attestation
- Closest buckets: **Bucket 18** (Multi-Mode Bohr-Set Dichotomy) and **Bucket 19** (`2^d`-cube hole counting). This is a witness/lower-bound sweep, not a candidate upper-bound relaxation; it does not use any auto-rejected SDP/Hilbert/Haemers/RLT/3-tensor family.
- Diagnostic value: `PartA_d7_k3` (`M=3430`, `rank=5/7`, `stab=343`) and `PartA_d6_k3` (`M=1029`, `rank=4/6`, `stab=343`) strengthen §6 R1's refutation of universal full-rank heavy-mode structure at `>92%` of record size with **full 7/7 (resp. 6/6) coordinate activity and zero empty 1D slices**, while `PartB_d7` (`M=3171`, `det=3376`, `stab=1`, `max_tv=0.0063`) establishes an explicit irreducible non-Toeplitz circulant benchmark far above random greedy (`2043`).
