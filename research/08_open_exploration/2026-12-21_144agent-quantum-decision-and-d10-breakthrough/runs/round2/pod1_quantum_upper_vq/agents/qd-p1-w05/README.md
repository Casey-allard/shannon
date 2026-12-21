# qd-p1-w05 — Round-2 VQ inequality redundancy check (task-41)

**Pod 1 / tree `tree-a7e8c2de89848c9d` / task-41.** Read-only source: current
corrected `runs/round2/pod1_quantum_upper_vq/model/` (the 11:22–11:23 export;
VQ Apsd sign erratum `+R -> -R` fixed). All used file SHA-256s were verified
against the current `VQ_MODEL_SHA256.json` by the script.

## Result: the 19/25/12 linear inequality structure is unchanged and sound

| quantity | exact value |
|---|---:|
| variables | 4957 |
| `A_ineq` rows / `rank_Q` | 44 / **21** |
| `E749` equalities / `rank_Q` | 749 / **749** |
| `E793` all equalities / `rank_Q` | 793 / **749** |
| `rank_Q([E749; A_ineq])` | **766** |
| row-space intersection `dim(rowspace(E749) ∩ rowspace(A_ineq))` | **4** |
| reduced variables (exact `x = T z`, `8T` integer) | 4208 |
| `rank_Q(A_ineq @ T)` / zero reduced rows | **17** / `[7,11,23]` |
| essential inequality rows `S19` | **19** |
| rows implied modulo equalities `D25` | **25** (exact nonnegative integer witnesses) |
| rows implied inequality-only `D12` | **12** (exact nonnegative integer witnesses) |
| inequality-only kept set `S32` | **32** |
| witness coefficient denominators | all **1** (hence divide 8) |

- `S19 = [1, 2, 6, 10, 14, 15, 18, 19, 22, 26, 27, 30, 31, 34, 35, 38, 39, 42, 43]`
- `D25 = [0, 3, 4, 5, 7, 8, 9, 11, 12, 13, 16, 17, 20, 21, 23, 24, 25, 28, 29, 32, 33, 36, 37, 40, 41]`
- `D12 = [0, 3, 4, 8, 12, 16, 20, 24, 28, 32, 36, 40]`
- Greedy row-space basis of rank 21 (not feasible-set preserving):
  `[0,2,3,5,8,9,12,13,16,17,20,21,24,25,28,29,32,33,36,37,41]`.
  As in Round 1, rank 21 does **not** justify dropping 23 rows; `S19` is
  linearly dependent (`rank 18`) yet every one of its 19 rows is necessary.

**Witness format** (same as Round 1): for a dropped row `d`,
`a_d = Σ_j λ_j a_j + Σ_k μ_k e_k`, with `λ_j ∈ Q_{≥0}` on kept inequality
rows, `μ_k ∈ Q` free on equality rows. For the full VQ model the only
equality rows used are `E749[0,1,2,20]` (`+b0`, `+b1`, `+b4`, `L-L_b`; note
these are sign-flipped relative to the Round-1 prior export). After the exact
parameterization `x = T z`, the same `λ` (with `μ=0`) gives exact reduced
model identities `Aint_d = Σ λ_j Aint_j`, where `Aint = A_ineq @ (8T)` is an
integer 44×4208 matrix supported only on columns `0..16`, and
`Aint z ≤ 8 b_ineq`. Exact Fraction substitution over all 4957 columns
passed for all 25 full-model witnesses; all coefficients are integers
(denominator 1 divides 8).

**Exact separating points:** for every row `s` of `S19`, the JSON/NPZ gives an
exact rational `z ∈ Q^17` (extend by zeros to `z ∈ Q^4208`, set `x=Tz`) that
satisfies `E749 x = 0` and **all other 43** reduced inequalities and strictly
violates row `s`. Thus all 19 rows are individually necessary even against the
full 44-row inequality set.

## Equality dependencies

`E749` is an exact independent basis (rank 749). The 44 `E793` rows omitted
from `E749` are all exactly reconstructed over Q in the `E749` basis (18 zero
rows + 26 nonzero dependent rows old/sum-rule dependencies; coefficient
triplets saved in `minimal_inequalities_vq.npz`). Low-variable equality rows:
`E749[0,1,2,20]` and `E793[0,1,2,27]`, spanning the same 4-dimensional
intersection with the inequality row space.

## VQ PSD blocks: no additional inequality row becomes implied/redundant

Checked the exact linear consequences from all PSD diagonal entries
(`1×1` principal minors): `s_rr = b_r - Apsd_row·x ≥ 0`.

- 1219 PSD diagonal entries total (old 22 blocks: 771; new VQ 10: 448).
- Unique nonzero diagonal signatures: old 316, all 32 blocks 479; VQ adds 163
  unique signatures, all involving high (`X/E/T`) variables.
- Low-variable-only diagonal directions from old blocks: `-p` (`old:A1_triv`
  rows 0,672), `-a0` (`old:M2_*` many rows), `-49L`
  (`clique_K:A1_triv` 5944,8611), `-4(a0+2a1+a4)` (`clique_K:A1_triv`
  7498,9283). The VQ low-only diagonals are **only duplicates/positive
  multiples**: VQ rows 19496,22163 = old `-49L`; VQ rows 21050,22835 =
  `11 ×` old `-4(a0+2a1+a4)`. No new low-only direction.
- Numerical HiGHS conic screen on the reduced 4208 model (old 22 vs all 32
  diagonal rows): implied inequality rows are exactly
  `[0,5,6,7,9,11,21,23]` in both cases; **newly implied by VQ = none**.
  Rows 7,11,23 are zero after eliminating `E749` (already equality-trivial);
  nonzero reduced rows implied by old PSD diagonals are `[0,5,6,9,21]`.
  Exact identities verified with integer `Tint=8T`: `P[0]@Tint=Aint[0]`,
  `P[3494]@Tint=Aint[6]`, `P[5944]@Tint=49*Aint[5]=49*Aint[9]=49*Aint[21]`.
- Among `S19`, only row 6 (`-a0 ≤ 0`) is additionally implied by old PSD
  diagonal entries (`old:M2_*`); this is reported, **not** used to remove any
  row. No PSD off-diagonal implication was used; all PSD blocks are unchanged.
  The 19-row model is therefore a sound equivalent reduction of the linear
  inequality system in the full VQ SDP.

## Files

- `scripts/vq_redundancy.py` — self-contained exact check (hashes verified
  against current model manifest; runs in < 5 s).
- `outputs/inequality_vq_check.json` — concise machine-readable report with
  counts, exact witnesses, equivalence multipliers, separating points, PSD
  diagonal summary, and all boolean checks (`all_checks_true: true`).
- `outputs/minimal_inequalities_vq.npz` — exact 19 rows, 25 witness λ/μ
  arrays, reduced integer `Aint` rows, separating points, equality dependency
  triplets.
- Clean 19-row solver files:
  - `outputs/VQ_Aineq19_full.npz`, `outputs/VQ_bineq19_full.npy`,
    `outputs/VQ_keep_ineq19_row_indices.npy`
  - `outputs/VQ_Aineq19_red4208_scaled8.npz`,
    `outputs/VQ_bineq19_red4208_scaled8.npy` (use with `z` variables:
    `Aint z ≤ 8 b`).
- `outputs/run_stdout.txt`, `submission.json`.

Run command:

```bash
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/vq_redundancy.py
```
