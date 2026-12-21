# `p5_w12` — `Z_7^d` Discrete Parseval & `B_0`-Avoidance Identity (Pure Lean 4.32.2)

**Status:** `proved (Lean)` (infrastructure module, `is_candidate: false`, `gate_passed: false`)  
**Lean module:** [`../staging/DiscreteParsevalZ7.lean`](../staging/DiscreteParsevalZ7.lean) (mirrored byte-identically at [`DiscreteParsevalZ7.lean`](DiscreteParsevalZ7.lean))  
**Compile & axiom log:** [`DiscreteParsevalZ7.lean.compile.log`](DiscreteParsevalZ7.lean.compile.log)  
**Independent exact-arithmetic cross-check:** [`script.py`](script.py) → [`output.json`](output.json)

## 1. What Is Proved in Pure Lean 4.32.2 (`Init` only, zero imports, zero `sorry`, zero `native_decide`)

Every theorem below compiles under `/opt/homebrew/bin/lean` (4.32.2) with **`exit_code=0`** and depends **only on `[propext, Quot.sound]`** (or `[propext]` alone; not even `Classical.choice` is used).

1. **Cyclotomic ring `Z7Ring ≅ Z[ζ_7] = Z[z]/(1+z+z²+z³+z⁴+z⁵+z⁶)`:**
   - Exact `Z`-basis `{1, ζ, ζ², ζ³, ζ⁴, ζ⁵}`, full commutative ring axioms (`Z7Ring.mul_assoc`, `Z7Ring.mul_comm`, distributivity), conjugation involution (`Z7Ring.conj_mul`, `Z7Ring.conj_conj`), integer embedding `embed`, squared modulus `absSq z := z * conj z`, and Galois action `galois k : ζ^j ↦ ζ^{kj}` for `k ≠ 0`.
2. **Character orthogonality on `Z_7`:**
   - `w_zero`, `w_add`, `w_neg`, `w_sub`, `w_mul_conj`, `w_mul_nat`, `galois_w`, `cyclotomic_sum_zero`.
   - `char_orthog_1d`: `∑_{x ∈ Z_7} w^{kx} = 7` if `k = 0`, else `0`.
   - `char_orthog_pair_1d` and `dual_orthog_1d`.
3. **1D Fourier analysis & balance equivalence:**
   - `dft7_inv`, `plancherel_1d`, `parseval_1d`, `parseval_1d_int`, `dft7_conv`.
   - `dft7Int_eq_zero_iff_balanced`: for `m : Fin 7 → Int` and `k ≠ 0`, `m̂(k) = 0 ↔ ∀ r s : Fin 7, m r = m s`.
   - `galois_closure_1d`: vanishing of any single nonzero Fourier coefficient kills all six nonzero coefficients (over `Z`, hence `Q`).
4. **General `d`-dimensional `Z_7^d` Fourier theory (all `d : Nat`, recursive `sumVec`):**
   - `char_orthog_nd`, `dual_orthog_nd`, `dftVec_inv`, `plancherel_nd`, `parseval_nd`, `parseval_nd_int`.
   - `wiener_khinchin_nd` and `wiener_khinchin_nd_int`.
   - `dftVecInt_eq_dft7_marginal` and **`dftVecInt_zero_iff_balanced`**: for any `f : Z_7^d → Z` and `χ ∈ Z_7^d`, `f̂(χ) = 0 ↔ ∀ r s : Fin 7, marginal d f χ r = marginal d f χ s`.
   - `seven_mul_marginal_eq_total_of_dft_zero` and `seven_dvd_total_of_dft_zero`.
   - `galois_closure_dftVecInt_zero` and `const_of_all_nonzero_dft_zero`.
5. **Exact `B_0^d`-avoidance identities (`B_0^d = {0, ±1, ±2}^d`):**
   - `avoidsB0_iff_all_B0_marginals_balanced`.
   - `avoidsB0_coord_slice_balanced`, `seven_mul_coordSlice_eq_total`, `seven_dvd_total_of_avoidsB0`.
   - `avoidsB0_implies_galois_closure_zero`.
   - **`avoidsB0_d1_const`** and **`avoidsB0_d2_const`**: every `Z`-valued (hence `Q`-valued) `B_0`-avoiding function on `Z_7^1` or `Z_7^2` is **constant** (`Z_7^* · (B_0^1 \ {0})` covers all `6/6` nonzero modes; `Z_7^* · (B_0^2 \ {0})` covers all `48/48` nonzero modes because e.g. `2·(1,3)=(2,6)∈B_0^2` and `2·(1,4)=(2,1)∈B_0^2`).
   - **`d3_galois_survives_iff_eight_lines`**: at `d = 3`, exactly 8 projective lines (signed permutations of `(1,2,3)`, `48` of `342` nonzero modes; `294` killed) survive `Z_7^* · B_0^3`.
   - `parseval_avoidsB0` and `parseval_avoidsB0_ind`: `M² + ∑_{χ ∉ B_0^d} |f̂(χ)|² = 7^d · ∑ f(u)²` (or `7^d · M` for `{0,1}`-indicators).
   - `times3_bijects_cbar7_nbr_to_B0` and `b0_avoiding_diff_is_cbar7_nonadj`: `×3 (mod 7)` (inverse `×5`) identifies `B_0^d` with the closed neighborhood `{0,2,3,4,5}^d` of `C̄_7^{⊠ d}`, so differences outside `B_0^d` map to non-adjacent pairs in `C̄_7^{⊠ d}`.
6. **Kernel-checked concrete witnesses (`decide` / exact algebraic reduction):**
   - Mode counts: `d=1` (`|B_0|=5, |A_0|=2`), `d=2` (`|B_0|=25, |A_0|=24`), `d=3` (`|B_0|=125, |A_0|=218`).
   - `plane123Ind (u) := 1_{u_0 + 2u_1 + 3u_2 = 0}` on `Z_7^3`: `size = 49`, `plane123Ind_avoidsB0`, every `χ ∈ B_0^3 \ {0}` marginal equals `7`, and exact Parseval `2401 + ∑_{χ ∈ A_0^3} |f̂(χ)|² = 16807` (`plane123Ind_parseval_exact : ... = embed 14406`).

## 2. Independent Numerical / Exact-Arithmetic Cross-Check (`script.py`)

- Exact integer arithmetic over `Z[ζ_7]` matches all Lean counts and the `d = 3` witness (`size=49`, `0` violations on `B_0^3 \ {0}`, all marginals `= 7`, `non_b0_parseval = [14406, 0, 0, 0, 0, 0]`, `full_parseval = [16807, 0, 0, 0, 0, 0]`, nonzero non-DC support = the 6 nonzero multiples of `(1,2,3)`).
- Additional `d = 4` mode count (Python only, not in Lean): `total=2401, B0=625, A0=1776, galois_killed=1632, galois_surviving=768`.
- **Important scope caveat (float64 demo in `script.py`):** Galois amplification (`m̂(k) = 0 ⇒ m̂(l) = 0`) holds for **`Z`- and `Q`-valued** functions, **NOT** for arbitrary `R`-valued functions. Explicit `d = 1` counterexample: `x(u) = (1 + 2 cos(6πu/7)) / 7` has `x̂(0) = 1`, `x̂(1) = x̂(2) = x̂(5) = x̂(6) = 0`, yet `|x̂(3)| = |x̂(4)| = 1`.

## 3. What Was Killed / Not Claimed

- **Initial draft error fixed:** An initial conjecture that the two `d = 2` lines `⟨(1,3)⟩` and `⟨(1,4)⟩` survive `Z_7^* · B_0^2` was **killed immediately** by `script.py` (`2·(1,3)=(2,6)∈B_0^2`, `2·(1,4)=(2,1)∈B_0^2`) and replaced by the stronger proved theorem `avoidsB0_d2_const` plus the true first nontrivial dimension `d = 3` (`plane123Ind`).
- **No upper bound on `Θ(C_7)` is claimed.** Closest closed buckets: **9** (Fourier hypercontractivity / Motzkin–Straus saddle), **12** ($U^2$ Cauchy–Schwarz), **17** (single-hyperplane Bohr bias), **21** (pure $g$-Parseval water-filling), **22** (naive $B_0$-leakage). This module provides exact Lean 4 algebraic foundations only and does not attempt any closed-bucket bound.
