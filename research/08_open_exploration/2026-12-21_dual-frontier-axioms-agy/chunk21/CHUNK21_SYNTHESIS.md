# Chunk 21 — Synthesis (`Alpha-Weight2-3-And-OA-Strength` + `Beta-F13-Splitting-Prime-Audit` + `Gamma-Verifier`)

- **Date:** 2026-12-23
- **Gamma-Verifier Verdict:** `OVERALL: PASS | failed=[]` (`7.771 s`, zero shared code, single-threaded)
- **Host Safety:** Strictly sequential, `OMP/OPENBLAS/VECLIB/MKL/NUMEXPR_NUM_THREADS=1`, `CUDA_VISIBLE_DEVICES=""`, zero multiprocessing, `< 35 MB` RAM peak.

## 1. Verified Findings

### Alpha (`alpha_weight2_and_oa_strength` — `4.596 s`, SHA-256 `eb54b82f4b1832369ec822fd5f7f214f6160c5ae5e77812b5e353e72d991285c`)
- **Independent Check:** `np.fft.fftn` matched all 5 audited codes (`C_5^4_lin`, `C_5^4_quad_kf`, `C_7^2_opt_10`, `C_7^3_M33`, `C_7^4_M108`) to `max_abs_diff = 1.243e-14`.
- **`C_5^4` linear vs. nonlinear calibration:** `C_5^4_lin` has `T_2 = 8.000000`, `T_3 = 8.88e-16` (`T_{123}/P_{tot} = 0.3333`); `C_5^4_quad_kf` shifts energy upward to `T_2 = 4.800000`, `T_3 = 6.400000` (`T_{123}/P_{tot} = 0.4667`).
- **Real `C_7^{2..7}` Fourier weight evacuation:** `(T_1 + T_2 + T_3) / P_{tot}` drops sharply with `d`:
  `1.0000 (d=2) -> 1.0000 (d=3) -> 0.4547 (d=4) -> 0.0543 (d=5) -> 0.0311 (d=6) -> 0.0243 (d=7)`.
  At `d=5`, `T_2 / T_2^{Lov} = 0.0087`; at `d=7`, `T_3 / T_3^{Lov} = 0.0360`, with `T_{>=4} = 217.0140` (97.57% of total energy).
- **Optimal-face OA-strength:** Exact `B_d`-symmetrized LP finds the Lovász optimal face (`sum a_free = vartheta^d - 1`) stays **feasible at `vt'/vt^d = 1.000000`** for:
  - `C_7` OA-2 (`T_1 = T_2 = 0`): `d = 4, 5, 6, 7, 8, 9, 10`
  - `C_7` OA-3 (`T_1 = T_2 = T_3 = 0`): `d = 5, 6, 7, 8, 9, 10`
  - `C_5` OA-2: `d = 4, 5, 6, 8`; `C_5` OA-3: `d = 8`
- **Real-code containment:** `C_7^4_M108` through `C_7^7_M3686` sit strictly inside the optimal-face `[min, max]` ranges for `T_1, T_2, T_3, T_{123}`. The two exclusions (`C_7^2_opt_10`, `C_7^3_M33`) occur solely because `M < vartheta^d` gives `P_{tot} > P_{tot}^{Lov}` (`3.9000 > 3.4517` at `d=2`; `9.3939 > 8.3928` at `d=3`).

### Beta (`beta_f13_splitting_prime_audit` — `2.052 s`, SHA-256 `f91564fc99fb95d08206bfba26ab9b92df679e6b80529cdbecacf96ad3daf191`)
- **Independent Check:** Pure-Python Gaussian elimination over `F_p` verified all 3 roots of `x^3 - x^2 - 2x + 1` for `p in {13, 29, 41, 43}`, `rank_{F_13}(I_7 + 3 A(Cbar_7)) = 4`, `rank_{F_13}(I_7 + r_j^{-1} A(C_7)) = 5` for all 3 roots, and `M_13 kron M_13` fitting `Cbar_7^{*2}` with `0` violations and exact rank `9`.
- **Splitting-prime resonance mechanism:** At `p = 13`, `r = 5` is a root of `x^3 - x^2 - 2x + 1 mod 13` (`5^3 - 5^2 - 10 + 1 = 91 = 7 * 13`), so `c = 3` simultaneously kills the trivial eigenvalue (`1 + 4*3 = 13 == 0 mod 13`) and the 2D `r = 5` eigenspace (`1 + 3*(5-1) = 13 == 0 mod 13`), dropping `rank_{F_13}(I_7 + 3 A(Cbar_7))` to `4`. At `p = 29, 41, 43` this coincidence cannot occur, so `min rank(I_7 + c A(Cbar_7)) = 5`.
- **Rank-3 symmetric circulants on `Cbar_7`:** Both `F_13` (`3/169`, sample `[1, 0, 2, 10, 10, 2, 0]`) and `F_29` (`3/841`, sample `[1, 0, 10, 17, 17, 10, 0]`) admit exactly 3 rank-3 symmetric circulants (one per Galois conjugate pair).
- **Strong / co-normal product barriers:**
  - `C_7^2`: `F_13` 2-orbit sweep (`I + a A_1 + b A_2`, `169` matrices) hits min rank `25` at `[[8, 12], [9, 3], [11, 4]]` (the 3 Kronecker squares `(I + r_j^{-1} A)^{otimes 2}`). `I + c A(C_7^2)` hits `37 (p=13)` and `41 (p=29, 41, 43)`.
  - `Cbar_7^{*2}`: `M_13 kron M_13` and `M_29 kron M_29` both have exact rank `9`. All `84` single-orbit and `126` pair perturbations mod `13` stay `>= 9`; `I + c A(Cbar_7^{*2})` hits `37 (p=13), 40 (p=29), 41 (p=41, 43)`.
  - Bukh–Cox floor `minrk_F(C_7^2) >= ceil(3.5^2) = 13 > vartheta(C_7)^2 = 11.006916`. No splitting-prime matrix hit `< 16` on `C_7^2` or `< 9` on `Cbar_7^{*2}`.

## 2. Proposed Next Wave — Chunk 22 (Lightweight, Single-Threaded)

1. **Alpha (`alpha_full_fourier_profile_and_oa_max`):** Compute the exact **maximum OA-strength `T_max(d)`** feasible on the Lovász optimal face (`C_7 d=2..10`, `C_5 d=2..8`), and the complete weight-by-weight Fourier profile `T_w` (`w = 0..d`) of real `C_7^{2..7}` codes via `B_d` orbit inner distributions `a_c` vs. the binomial Lovász profile `C(d, w)(q/vartheta - 1)^w`.
2. **Beta (`beta_fp_noncirculant_and_rational_factorization`):** Move beyond symmetric circulants and `I + c A`: test **asymmetric / non-circulant `F_p` low-rank completions** (`p in {2, 7, 13}`) on `Cbar_7^{*2}` (`49x49`) and `C_7^2` (`49x49`) via alternating rank-factor descent, plus test the **fractional / Haemers-sum** bound and Galois-averaged `Q(cos 2pi/7)` norms on the minimal Vrana poset.
3. **Gamma (`gamma_verifier`):** Independent zero-shared-code audit + SHA-256 invariance.
