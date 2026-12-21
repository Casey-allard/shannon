# r2_p1g3_w2 — `k(d) = Omega(d)` `D_{14}^d rtimes S_d`-Equivariant Moment Truncation

**Pod:** `pod1_transplant` / **Subteam:** `g3_growing_level_algebra`  
**Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Script:** [`script.py`](script.py) | **Output:** [`output.json`](output.json) | **Submission:** [`submission.json`](submission.json)

## 1. Construction (No `n^d x n^d` Matrix Ever Formed)

We work in the exact `H_d = Z_2^d rtimes S_d`-orbit Bose–Mesner association scheme of `C_n^{\boxtimes d}` (`n = 5, 7`, `m = (n-1)/2`), indexed by Lee-weight compositions `alpha = (c_0, ..., c_m)` with `sum c_r = d`:

- `|O_d|` is only `6, 10, 15, 21` for `C_5^{2..5}` and `10, 20, 35, 56` for `C_7^{2..5}` (orthogonality relative error `7.1e-17` to `1.2e-15`).
- All `2^d`-clique orbits `C[tau, beta] = |Q_tau cap O_beta| / |O_beta|` are indexed by edge-type compositions (`5, 9, 14, 20` nontrivial cliques for `C_5^{2..5}`; `9, 19, 34, 55` for `C_7^{2..5}`).
- Valid clique-cover orbit caps: `alpha(O_c) <= |O_c| / 2^{c_m}` (since `+m ~ -m mod n`, the `2^{c_m}` sign flips on `|v_i| = m` form a clique).
- Exact small-subcube bounds: `alpha(C_5^{1,2,3}) = (2, 5, 10)` and `alpha(C_7^{1,2,3}) = (3, 10, 33)`.

Four nested relaxations were solved directly via `clarabel.DefaultSolver` (Python 3.15, `-B -W error`, zero warnings):

1. **`M0` (Delsarte LP):** Bose–Mesner Fourier positivity `F_orth @ y >= 0`, `y_0 = 1`, `y_edge = 0`.
2. **`M1` (`Delsarte + All 2^d-cliques + Caps + Subcube-alpha`):** `M0` plus all nontrivial `2^d`-clique orbits `K_tau(y) <= 1`, orbit clique-cover caps, and 1D/2D/3D subcube-`alpha` inequalities.
3. **`M2` (`EMR-Shell-Gram`):** Facially-reduced trivial-isotypic orbit-sum moment matrix `[[1, p^T], [p, Z]] = L R L^T >= 0` (PSD & entrywise nonnegative; `p = y/M`, `Z = E[N N^T | x_0=1]/M^2`) eliminating the `sum N_ne = M - 1` null-space, plus `clique x shell` and `clique x clique` (`full_matrix` for `C_5^{2..5}` and `C_7^{2..4}`; `diagonal_only` for `C_7^5`), diagonal Booleanity `N_alpha^2 >= N_alpha`, `N_alpha <= cap_alpha`, subcube-`alpha`, and `H_1` integer-gap inequalities `(H_1 - j)(H_1 - j - 1) >= 0`.
4. **`M3` (`EMR-Autocorr-k(d)`, degree `2p = 2*ceil(d/2) = Theta(d)`):** Scaled autocorrelation moments `U[r, alpha] = (1/|O_alpha|) sum_{z in O_alpha} (r(z)/M)^r` for `r = 0..2p` (`2p = 2, 4, 4, 6` for `d = 2, 3, 4, 5`) enforcing Schur-product Fourier positivity `F_orth @ (|O| * U[r, :]) >= 0` for all `r = 1..2p`, `[0, 1]` Hankel `(p+1)x(p+1)` and Lukács `p x p` PSD blocks on **every** non-edge orbit, integer-gap inequalities `(M u - j)(M u - j - 1) >= 0` (`j <= min(12, floor(M))`), plus all `2^d`-clique, orbit-cap, and subcube-`alpha` constraints.

## 2. Exact Witness Verification (0 Conflicts, All Constraints Satisfied)

| Witness | `K_max` (`<= 1`) | `F_min` (`>= 0`) | `T_min_eig` (`>= 0`) | `H_1` mean | Subcube means |
|---|---:|---:|---:|---:|---|
| `C_5^2 M=5` | `1.000000` | `-3.55e-17` | `+0.00e+00` | `0.000` | `sub1=1.000` |
| `C_5^4 M=25` | `1.000000` | `-4.55e-17` | `-7.23e-15` | `0.000` | `sub1=1.000, sub2=2.333, sub3=5.000` |
| `C_7^4 M=108` | `1.000000` | `+9.50e-06` | `-6.90e-16` | `0.370` | `sub1=1.093, sub2=2.417, sub3=15.444` |
| `C_7^5 M=367` | `1.000000` | `+1.96e-05` | `-3.13e-15` | `0.147` | `sub1=1.029, sub2=1.365, sub3=7.593` |

## 3. CLARABEL Results (`d = 2..5`, `C_5^d` vs `C_7^d`)

| Case | `|O|` | `vartheta^d` | `M0` | `M1` | `M2@M1` | `M2(B_0=0)` | `M3(2p)` @ `theta^d` | `M3(2p)` @ `floor(theta^d)` |
|---|---:|---:|---:|---:|---|---|---|---|
| `C_5^2` | 6 | `5.00000` | `5.00000` | `5.00000` | `optimal` | `optimal` | `optimal` (`2p=2`) | `optimal` (`5`) |
| `C_5^3` | 10 | `11.18034` | `11.18034` | `11.18034` | `optimal_inaccurate` | `optimal` | `optimal` (`2p=4`) | `optimal` (`11`) |
| `C_5^4` | 15 | `25.00000` | `25.00000` | `25.00000` | `optimal_inaccurate` | `optimal_inaccurate` | `optimal` (`2p=4`) | `optimal` (`25`) |
| `C_5^5` | 21 | `55.90170` | `55.90170` | `55.90170` | `optimal_inaccurate` | `optimal_inaccurate` | `optimal` (`2p=6`) | `optimal` (`55`) |
| `C_7^2` | 10 | `11.00692` | `11.00692` | **`10.50000`** | `optimal` | `infeasible` | `infeasible` (`2p=2`) | `infeasible` (`11`) |
| `C_7^3` | 20 | `36.51728` | `36.51728` | **`36.33154`** | `optimal_inaccurate` | `infeasible` | `infeasible` (`2p=4`) | `optimal` (`36`) |
| `C_7^4` | 35 | `121.15219` | `121.15219` | `121.15219` | `optimal_inaccurate` | `optimal_inaccurate` | **`optimal`** (`2p=4`) | **`optimal`** (`121`) |
| `C_7^5` | 56 | `401.94266` | `401.94266` | `401.94266` | `optimal_inaccurate` | `numericalerror` | **`optimal`** (`2p=6`) | **`optimal`** (`401`) |

**CLARABEL Receipt Audit (`output.json`):**
- **33/33 `optimal` solves** (all `M0`, all `M1`, all feasible `M3`, plus `C_5^2 M2`, `C_5^3 M2(B0)`, and `C_7^2 M2@M1`) satisfy every Gate-v8 receipt requirement: `max_duality_gap = 3.433e-08 <= 1e-7`, `min_dual_eig = +3.38e-16 >= -1e-9`, `max_eq_residual = 9.48e-13 <= 1e-8`.
- **9 `optimal_inaccurate` solves** (all `M2` on the degenerate face at `tol=1e-8`): `duality_gap` in `[9.49e-8, 1.265e-5]`, `min_dual_eig >= +7.245e-13`, `max_eq_residual <= 5.496e-14`.
- **1 solver error:** `C_7^5 M2(B_0=0)` (`diagonal_only`) returned `NumericalError` (not claimed certified).

## 4. Separation of Statuses

- **Proved (written proof):**
  1. Valid clique-cover bound `alpha(O_c) <= |O_c| / 2^{c_m}` and subcube-`alpha` coefficient identity.
  2. **Rank-1 + rounding-variance collapse mechanism:** Any Delsarte+clique optimal vector `y*` with clique slack `s_d = 1 - max_tau K_tau(y*) > 0` admits independent Bernoulli-rounded orbit counts `N_alpha in {floor(y_alpha*), ceil(y_alpha*)}` satisfying every univariate degree-`2k` (`k -> infinity`) diagonal/Hamming-shell/Bohr-shell Hankel, Lukács, and integer-gap constraint. The orbit-sum covariance `T = y* y*^T + diag(sigma^2)` passes both `clique x clique <= 1` and `clique x shell <= y*` whenever `max_tau (K_tau(y*)^2 + sum_alpha C_{tau,alpha}^2 sigma_alpha^2) <= 1` and `max_{tau,alpha} (K_tau(y*) + C_{tau,alpha} sigma_alpha^2 / y_alpha*) <= 1`.
  3. **Conditioning barrier for growing level `k(d) = o((7/3)^d)` (extending Bucket 27):** Deleting `k(d)-1` closed neighborhoods leaves at least `(1 - (k(d)-1)(3/7)^d) * 7^d` vertices, giving `vartheta(Nbar(S)) / vartheta(C_7)^d >= 1 - (k(d)-1)(3/7)^d` (`0.942167` at `d=5, k=5`; `0.984066` at `d=7, k=7`; `0.998119` at `d=10, k=10`). Note carefully: this lower-bounds pure conditioning relaxations, not the full uncompressed `las_{k(d)}` SDP.
- **Numerical (CLARABEL certified / diagnostic):**
  - `M0, M1, M3` (`33/33` `optimal`, `gate_v8_receipt_ok: true`); `M2` (`3` `optimal`, `9` `optimal_inaccurate`, `2` `infeasible`, `1` `NumericalError`).
  - Rank-1 + Bernoulli-variance check passes on **all** `C_5^{2..5}` and on **`C_7^5`** (`k_minmax = 0.88742`, `K2_r1+bern = 0.88742`, `Ksh_r1+bern = 1.00000`, `H_1 = 0.000`); on `C_7^4`, `K2_r1+bern = 0.89937 <= 1` while the uncoupled diagonal test gives `Ksh_r1+bern = 1.20616` (whereas coupled `M2(B_0=0)` is feasible at `theta^4`).
- **Killed:**
  - `D_{14}^d rtimes S_d`-equivariant diagonal/orbit-sum/autocorrelation moment relaxations (`M1`, `M2`, `M3` up to degree `2*ceil(d/2)`) fail to beat `vartheta(C_7)^d` for `d >= 4`. Breaking `d >= 4` requires either non-trivial `H_d` isotypic blocks beyond orbit sums (cf. Bucket 27) or a genuinely non-conditioning global coupling across all `7^d` coordinates.
