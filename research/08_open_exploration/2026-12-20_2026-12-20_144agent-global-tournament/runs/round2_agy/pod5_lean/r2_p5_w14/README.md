# `r2_p5_w14` — Bucket 30: Diagonal-Slice Haemers Embedding Lemma (Lean 4.32.2)

- **Pod:** `pod5_lean`
- **Status:** `proved (Lean)` (standalone pure `Init`-only Lean 4.32.2, **zero imports**, **zero `sorry`**, **zero warnings**, **zero custom axioms**)
- **Primary artifact:** [`../staging/Bucket30DiagSlice.lean`](../staging/Bucket30DiagSlice.lean)
- **Verification log:** [`compile_axioms.log`](compile_axioms.log) (`EXIT_CODE=0`)
- **Is candidate:** `false` (grounds closed Bucket 30; not a new upper-bound candidate for `Θ(C_7) < ϑ(C_7)`)

## Summary of Proved Theorems (Pure Lean 4.32.2 Kernel)

1. **Scalar Diagonal & Bipartition Slice Embedding:**
   - `diagSlice_isHaemers` / `diagSlice0_isHaemers`: for any graph `G`, mode `s : Fin k` (including slot `0` giving `M_{ij} = T_{i,j,...,j}`), and `k`-tensor `T` with `T(constTuple i) = 1` and `T(sliceTuple s i j) = 0` on non-edges, `diagSlice T s` is a valid Haemers matrix for `G`.
   - `bipartSlice_isHaemers`: generalizes to any bipartition `p : Fin k → Bool`.
   - `cliqueFitting_bipartSlice_isHaemers`, `cliqueFitting_diagSlice_isHaemers` (`k ≥ 2`), `middleCut12_34_isHaemers` (`k = 4`, `M_{ij} = T_{i,i,j,j}`), and `p3Fitting_diagSlice_isHaemers` (`k = 3`, all 3 modes `s ∈ {0, 1, 2}`).
2. **Strong-Product (`G ⊠ H`) Kronecker Functoriality:**
   - `bipartSlice_kron`, `diagSlice_kron`, `isBipartSliceTensor_kron`, `isDiagSliceTensor_kron`.
3. **Block (`m`-Block) Haemers Embedding:**
   - `isBlockHaemers_one_iff`, `blockBipartSlice_isBlockHaemers`, `blockDiagSlice_isBlockHaemers`.
4. **Exact Submatrix Embedding & Flattening-Rank Monotonicity:**
   - `bipartSlice_submatrix_flattening`, `diagSlice_submatrix_modeFlattening`, `blockBipartSlice_submatrix_flattening`.
   - `hasFactorRank_submatrix`, `flattening_rank_ge_bipartSlice_rank`, `modeFlattening_rank_ge_diagSlice_rank`, `blockFlattening_rank_ge_blockSlice_rank`.
5. **Constructive RREF Linear Algebra over an Arbitrary Field `F` (All Characteristics):**
   - `dimSpan_le_len`, `dimSpan_le_r`, `dimSpan_le_of_inSpan`, `indep_len_le_dimSpan`.
   - `dimSpan_submod`: Grassmann/submodular dimension inequality `dim(span(A ++ B)) + dim(span I) ≤ dim(span A) + dim(span B)` for `I ⊆ span A ∩ span B`.
   - `dimSpan_ortho_le` (A21.2): `dim(span U) + dim(span W) ≤ r` whenever `dot u w = 0` for all `u ∈ U, w ∈ W`.
   - `haemers_rank_ge_indep` (`S.length ≤ r`) and `blockHaemers_rank_ge_mul_indep` (`S.length * m ≤ r`).
6. **Bucket 30 Master Transport & Exact `C_5` / `C_7` Fractional Haemers Floors:**
   - `bucket30_bipartSlice_ge_Hf`, `bucket30_diagSlice_ge_Hf`, `bucket30_blockSlice_ge_Hf`.
   - `fracHaemers_C5_ge_5_2`: `5 * m ≤ 2 * r` over every field `F` (4-line A21.2 + submodularity certificate).
   - `fracHaemers_C7_ge_7_2`: `7 * m ≤ 2 * r` over every field `F` (4-line A21.2 + submodularity certificate).
   - `bucket30_C7_diagSlice_floor` (`7 ≤ 2*r ∧ 4 ≤ r`), `bucket30_C7_blockSlice_floor` (`7*m ≤ 2*r`), `bucket30_C7_middleCut_floor` (`7 ≤ 2*r ∧ 4 ≤ r`), `bucket30_C7_p3_floor` (`7 ≤ 2*r ∧ 4 ≤ r` for all 3 modes).
7. **Non-Vacuity & Exact Tightness over `F_2`:**
   - `c7_f2_diagSlice_tight`: explicit clique-cover `P_3` 3-tensor `c7WitnessT` on `C_7` over `F_2` (`Bool`) with `diagSlice c7WitnessT 0 = c7WitnessM` and exact mode-0 flattening rank `4`, matching `4 ≤ r`.

## Separation of Evidence

- **Proved (Lean 4.32.2, `Init`-only):** Every theorem listed above (17 `#print axioms` checks, only standard kernel axioms `[propext, Classical.choice, Quot.sound]`, zero `sorryAx`).
- **Exact / Numerical:** None claimed beyond the Lean-verified `F_2` witness and the scratch Python 3.15 LP check used solely to identify the sparse 8-term A21.2 + submodularity dual certificates for `C_5` and `C_7` (which are proved algebraically in Lean).
- **Killed / Refuted:** Not applicable (this formalization grounds Bucket 30's rank floor).

## Reproduction Command

```sh
/opt/homebrew/bin/lean research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/Bucket30DiagSlice.lean
```
