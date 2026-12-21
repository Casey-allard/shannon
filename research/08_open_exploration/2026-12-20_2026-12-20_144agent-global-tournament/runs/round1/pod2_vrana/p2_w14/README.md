# p2_w14 — Jordan-Free Associative Algebra Handle Corner

**Pod:** `pod2_vrana`  
**Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest obstruction buckets:** Buckets `3`, `10`, `15`, `16` (plus Bucket `1` for the nonnegative idempotent cone).

## Goal & Broken Assumptions
We broke Bucket 3 & 10 Hermitian self-duality / Euclidean Jordan positivity and Bucket 16 tracial submodular rank by testing orthogonal/fitting handles in non-commutative, non-Jordan associative matrix algebras equipped with asymmetric trace-like linear functionals `tau_W(X) = Tr(W X)` (`W != W^T`, non-tracial).

## What Is Proved (Written Proofs + Machine-Precision Numerical Checks in `script.py`)
1. **Theorem T1 (Full `M_r(R)` idempotent-positive collapse):** If `tau_W(e) >= 0` for all oblique idempotents `e^2 = e` in `M_r(R)`, the affine family `e_t = (u + t z) v^T` (`v^T u = 1`, `v^T z = 0`) is idempotent for all `t in R`, forcing `v^T W z = 0` whenever `v^T z = 0`, hence `W = lambda * I_r`. Thus `tau_W` collapses to the standard trace (Haemers rank, Bucket 16: `H_f(C7) = 3.5`). Verified: `max_idem_err = 0.0`, affine slope `0.62`, skew-only slope `1.46`.
2. **Theorem T2 (Parabolic / block upper-triangular `P_{d1,d2}(R)` radical collapse):** Any `z` in the Jacobson radical `J` (Peirce block `e_1 J e_2`) gives idempotents `e_1 + t z` for all `t in R`, forcing `tau|_J = 0` and collapsing `tau` to a nonnegative combination of diagonal-block traces (Haemers ranks, Bucket 16). Verified: `max_idem_err = 0.0`, `tau(P_100) = 169.0`.
3. **Theorem T3 (Dual-number matrix algebra `M_r(R[eps]/(eps^2))`):** Every idempotent `P = E + eps B` obeys `EB + BE = B`, hence `EBE = (I-E)B(I-E) = 0` and `Tr(B) = 0` identically (verified over 50 random oblique idempotents: `max |Tr(B)| = 5.33e-15`), while non-scalar `W_1` is unbounded (`Tr(W_1 * 100B) = 641.89`).
4. **Theorem T4 (Nonnegative idempotent cone `M_r(R_+)` — Flor collapse):** Any off-diagonal positive weight `W_{ab} > 0` blows up on rank-1 nonnegative idempotents (`u = [1/t, t]`, `v = [t/2, 1/(2t)]` gives `tau_W = 5000.5` at `t=100`). Diagonal `W >= 0` reduces to fractional clique cover `bar_chi_f(C7) = 3.5` (Bucket 1).
5. **Exact norm-cap formula `C(W, kappa)`:** For `P^2 = P` with `||P||_2 <= kappa`, writing `P = Q + N` (`Q` orthogonal projection onto `im(P)`, `N = QN(I-Q)`) gives
   `C(W, kappa) = max(0, Tr(S), max_{1 <= rk(Q) <= r-1} [Tr(SQ) + sqrt(kappa^2 - 1) * ||(I-Q) W Q||_{S1}])`.
   For rank-1 `W = c c^T`, `C(c c^T, kappa) = (1 + kappa)/2` (verified to `<= 6.66e-16` across `kappa in {1.0, 1.05, 1.25, 1.5, 2.0}`).

## What Is Only Numerical (9-Key Species 2 Tests in `output.json` & `gate_result.json`)
- **Model A (Norm-bounded oblique idempotent handle):** Fixing optimal Lovasz `U` leaves `total_V_null_dim = 0` on `Kbar_2..4, C5, C7, Cbar7` for both rank-1 `W = c c^T` and `W = c c^T + K`, locking at Lovasz `vartheta` (`C5 = 2.2360679775`, `C7 = 3.3176672074`, `Cbar7 = 2.1099162642`). Relaxing orthogonality of `V` to the unconstrained single-vertex lower bound at `kappa = 1.25` fails all of Gate 1 (`Kbar_2 = 1.2857 < 2`, `C5_sq = 2.25 > 1.8817`), Gate 2 (`C5 = 1.3718 < sqrt(5)`), Gate 3 (`Cbar7 = 1.3260 < 2.1099`), and complement duality (`2.3107 < 7`).
- **Model B1 (Non-symmetric circulant spectral radius `rho(B)` — evaluated by `evaluate.py` + `verify_candidate.py`):** Exact SOCP over `B_ii = 1, B_ij = 1` on non-edges yields `Kbar_2=2, Kbar_3=3, Kbar_4=4`, `C5=2.2360679766`, `C7=3.3176672076`, `Cbar7=2.1099162648`, `C5_sq=7.7254248635`, `C7_sq=19.6474745325`, `C7_x_Cbar7=19.6474745342`. Killed twice: (1) `B_G kron B_H` does not preserve `B_ij=1` on non-edges of `G boxtimes H` (failing all three submultiplicativity checks); (2) signed non-symmetric `rho(B)` is not principal-submatrix monotone, so non-circulant cut-edge `B` drops below `alpha(G)` (`C5: 1.271901 < 2`, `C7: 1.766275 < 3`).
- **Model B2 / B2b (`||B||_{1->1}` and asymmetric circulant `||B||_{p->p}`, `p = 1.5, 3.0`):** `||B||_{1->1}` gives `C5=3, C7=5, Cbar7=3, C5_sq=17, C7_sq=41, C7_x_Cbar7=35`; asymmetric circulant `||B||_{p->p}` exceeds `vartheta` everywhere (`C7_p1.5 = 3.6445`, `C7_p3.0 = 3.6179`).
- **Model B3 (Non-symmetric `||B||_2`):** Symmetrizes to `vartheta` (`C7 = 3.3176672077`, asymmetry Fro norm `1.59e-5`).
- **Model C (Rank-1 asymmetric trace handle `tau_{L,R}(X) = c_L^T X c_R`):** AM-GM collapses to `c_L = c_R` (`vartheta`); max ratio over midpoint across 200 random pairs is `0.9370` (`C5`), `0.9684` (`C7`), `0.9947` (`Cbar7`).
- **Model D (Block-parabolic `P_{d,d}(R)` radical perturbation):** `radical_null_dim_per_vertex = 0` on `C5, C7, Cbar7`; collapses to `vartheta`.
- **Model E (True Kronecker-pattern `Y_{ij} = 0` on non-edges, accretive `Re eig(Y - J) >= 0`):** Circulant skew cancels identically in `Re eig`; non-circulant `Y` violates `alpha(G)` (`C5` at `0.75*vartheta = 1.677` achieves `min Re eig = +0.677`, `C7` at `0.75*vartheta = 2.488` achieves `+1.422`), and fails Kronecker closure (`(1+2i)^2 = -3+4i`).

## What Was Killed
Every tested Jordan-free associative-algebra handle corner (Theorems T1–T4 and Models A–E) is **killed**: none beats `vartheta(C7) = 3.3176672074` while passing the 3-gate filter.

## Reproducibility
- `script.py` -> `output.json` (full theorems + Models A–E + 9-key Species 2 tables)
- `evaluate.py` + `manifest.json` -> `gate_result.json` via `checks/verify_candidate.py`
