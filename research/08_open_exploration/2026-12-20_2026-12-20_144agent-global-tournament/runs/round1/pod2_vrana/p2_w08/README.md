# p2_w08 (`pod2_vrana`) — Multi-Stage Asymmetric Matrix-Tensor Contraction

**Status:** `killed` (`is_candidate = false`, `gate_passed = false`)  
**Target buckets challenged:** 3 (Hilbert-Space/PSD/Orthogonal Rep), 14 (Clique 3-Tensor Functor), 24 (Non-Self-Dual Cone-Bessel & Scalar 3-Tensor Functors).

## Executive Verdict

Across 7 families (A–G) of 2-stage composition rules — lifting `G` into `M_n(R)`, `M_n(M_r(R))` (`r=2`), or non-commuting `M_2(R)^{n×n×n}`, applying a non-linear positive-preserving map `Phi` (Hadamard powers, `|M|^p`, `sgn(M)|M|^p`, `M o M^T`, ReLU, Gram `MM^T` / `M^T M`, operator modulus, spectral positive part `M_+`, Kubo–Andō geometric mean `(M^T M) #_t (M M^T)`, block determinant), and evaluating an asymmetric dual norm (spectral radius, `op2`, numerical radius, Schatten-`p`, mixed `(p,q)` norm, positive-cone quadratic max, asymmetric quantum functional `F_theta`) — **every family is killed** by a sharp structural obstruction: either collapse to Bucket 3 (`vartheta`) / Buckets 14 & 16 (`H_f = 3.5`), violation of Kronecker submultiplicativity (Gate 1), or violation of `alpha(G)` soundness.

## What Is Proved (Written Proofs + Exact Counterexamples)

1. **Non-commutative `M_n(M_r(R))` partial-trace collapse (Bucket 3):** For any `M in M_n(M_r(R))` with `M_ii = M_Ebar = I_r`, the normalized partial trace `Pi(M)_{ij} = (1/r) Tr(M_{ij})` is a completely positive contraction preserving `I_r -> 1`. Thus `||Pi(M)||_2 <= ||M||_2` and `lambda_max((Pi(M)+Pi(M)^T)/2) <= lambda_max((M+M^T)/2)`, locking every dominating norm `>= vartheta(G)` for all `r >= 1`. Verified numerically on `C_7, r=2` (`op2_block=6.080575 >= op2_pt=5.325495`, `lmax_sym_block=5.938955 >= lmax_sym_pt=5.296127 >= 3.317667`).
2. **Non-scalar `M_r(R)^{n×n×n}` diagonal-column Haemers floor (Buckets 14 & 16):** Whenever `T_{iii} = <r>` (copy tensor, required for `T_{Kbar_m} = <rm>`) and `T_{ijk} = 0` outside closed cliques, the `nr` diagonal columns `(j, b, j, b)` of the mode-1 flattening `F_{(1)}` form an `r`-block Haemers matrix of `G`. By Bucket 16 (`H_f^F(C_7) = 7/2` over every field), `rank(F_{(1)}) / r >= 3.5 > vartheta(C_7)`. This bound is **tight**: our `r=2` nilpotent `N_2` `P_3`-tensor hits exact rank `7` (`7/2 = 3.5` on `C_7`, `5/2 = 2.5` on `C_5`).
3. **Circulant/normal non-symmetric spectral radius floor (Bucket 3):** For normal matrices with `M_ii = M_Ebar = 1`, `|lambda_k| >= |Re(lambda_k)|`, so `rho(M) >= lambda_max((M+M^T)/2) >= vartheta(G)`.
4. **Exact signed-power bijection & nonnegative entrywise floor:** `x -> sgn(x)|x|^p` (`p > 0`) is a bijection on `R` fixing `{-1, 0, 1}` (no new bound). Any entrywise nonnegative `Phi` fixing `{0, 1}` gives `Phi(M) >= I + A_bar`, locking `>= lambda_max(I + A_bar) = 3.0` (`C_5`), `5.0` (`C_7`).
5. **Exact Kronecker-submultiplicativity counterexamples (`2×2`, verified in `output.json`):**
   - `pos_quad_max` on `D_1 = diag(1, -2)`: `val_1 = 1.0`, `val_kron = 4.0 > 1.0^2`.
   - `relu + rho` on `R_1 = [[1, -2], [-2, 1]]`: `val_1 = 1.0`, `val_kron = 5.0 > 1.0^2`.
   - `spec_pos + trace` on `R_1 = [[1, -2], [-2, 1]]`: `val_1 = 3.0`, `val_kron = 10.0 > 3.0^2`.
6. **Exact invertible (`eps = 0`) soundness kill for Kubo–Andō `(M^T M) #_t (M M^T)` on `P_3` (`alpha(P_3) = 2`):** While `sqrt(lambda_max((M^T M) #_t (M M^T)))` is genuinely non-linear, PSD-preserving, asymmetric in `t`, and exact Kronecker-multiplicative (`v1=0.789661, v2=1.353725, v_kron=1.068983, abs_err=5.66e-9` at `t=0.5`), explicit invertible `3×3` matrices violate `alpha(P_3) = 2` at every tested `t in {0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95}`:
   - `t=0.05`: `1.624351 < 2` (`det=-0.0001`)
   - `t=0.10`: `1.325947 < 2` (`det=-0.0001`)
   - `t=0.25`: `1.727613 < 2` (`det=-0.01`)
   - `t=0.50`: `0.789661 < 2` (`det=-0.01`)
   - `t=0.75`: `1.727613 < 2` (`det=-0.01`)
   - `t=0.90`: `1.325947 < 2` (`det=-0.0001`)
   - `t=0.95`: `1.624351 < 2` (`det=-0.0001`)
   At `t in {0, 1}`, it reduces to `||M||_2 >= vartheta(G)` (Bucket 3).

## What Is Only Numerical

- **Family A (non-circulant directed `M` + `rho`):** Nelder–Mead finds `rho(M) = 1.440127 < 2 = alpha(C_5)` (explicit `5×5` witness matrix saved in `output.json`) and `rho(M) = 2.292599 < 3 = alpha(C_7)`, proving dropping symmetry breaks Cauchy interlacing and destroys `alpha(G)` soundness.
- **Family B (operator, numerical radius, Schatten-`p`, mixed `(p,q)`, `pos_quad_max`, `spec_pos`):** Every sound `M_Ebar = 1` norm stays `>= vartheta(G)` (`Schatten-1: 7.311745`, `Schatten-0.5: 17.515079`, `mixed (1,inf): 5.1875` on `C_7`); `pos_quad_max` drops to `(2.0, 3.0, 1.0)` on `(C_5, C_7, Cbar_7)` but blows up on products (`C5_sq: 26.0 > 4.0`, `C7_sq: 30.0 > 9.0`, `C7_x_Cbar7: 9.0 > 3.0`) and fails `alpha(Cbar_7) = 2`.
- **Family C (dual PSD cone `X` + mixed `(p,q)` norm):** For `p,q < 1`, even `X_th` breaks submultiplicativity (`C5_sq: 12.624852 > 3.210244^2`). For `p,q >= 1, 1/p+1/q > 1`, the maximization over `X(G)` is supermultiplicative (rank-1 independent-set witness `X_I = (1/|I|) 1_I 1_I^T` attains exact `|I|`, so `max` hits `2` on `C_5` and `5 > 4` on `C_5^2`; `max_circ` only covered circulant matrices).
- **Family D (`M_n(M_2(R))` non-commuting lifts):** Across 3-restart optimizations, non-scalar/skew norms collapse to `<= 0.013` and values return to `vartheta(G)` (`hadamard_sq` returns to `3.0 / 5.0`); `r=2` Haemers Schatten-`p` quasi-norms (`p=0.25..1.0`) stay `>= 3.8516` (`C_5`) and `>= 5.7906` (`C_7`), above `H_f = 2.5 / 3.5`.
- **Family E (300 random real & `{-1,0,1}` non-commuting `r=2` 3-tensors on `C_7`):** `clique` min flattening rank is `12` (`12/2 = 6.0`; all 150 real samples have rank `14`), `P_3` random min rank is `12`, while structured nilpotent `N_2` `P_3` achieves the exact Haemers floor `7` (`7/2 = 3.5`).

## Gate Verification (`verify_candidate.py`)

`manifest.json` + `evaluate.py` run a diagnostic check of the non-linear symmetrizing map `Phi(M) = M o M^T` with `||Phi(M)||_2` (`M_ii = M_Ebar = 1`) through `checks/verify_candidate.py`:
- Runtime: `~19s` (`<= 60s`), exit code `0` for `evaluate.py`, exit code `2` for `verify_candidate.py` (`passed = false`).
- Single-graph values equal Lovász `vartheta` (`C5=2.236068`, `C7=3.317667`, `Cbar7=2.109916`; tiny solver-tolerance drift `~5.2e-9` on `C5` and `~2.5e-11` on `C7`).
- **Strict Gate 1 submultiplicativity failure** (matching the Bucket 3 / `cycle23_packing.md` non-PSD nuclear-norm blowup because `M_Ebar = 1` fails on `(edge, non-edge)` pairs): `C5_sq = 7.725425 > 5.0`, `C7_sq = 19.647475 > 11.006916`, `C7_x_Cbar7 = 19.647474 > 7.0`.

## Files

- `script.py` — Self-contained search across Families A–G (`14.04s`, `-B -W error`, zero warnings).
- `output.json` — Full numerical output and exact witness matrices.
- `manifest.json`, `evaluate.py`, `gate_result.json` — Diagnostic Species-2 gate run via `checks/verify_candidate.py`.
- `submission.json` — Tournament submission record (`status: "killed"`).
- `README.md` — This summary.
