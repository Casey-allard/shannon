# p2_w07 — Cyclic 4-Tensor Trace-Contraction Corner

**Status:** `killed`  
**Pod:** `pod2_vrana`  
**Gate:** `verify_candidate.py` → `passed: false` (failed `gate3.C7_below_vartheta`: `7.0` vs `< 3.3176672073940958`, runtime `1.66s`)  
**Closest obstruction buckets:** `14, 24, 6, 13, 23`

## What Was Tested
We lifted Bucket 14's clique 3-tensor functor $T_G^{(3)}(c)$ to 4-index cyclic tensor-contraction corners breaking its scalar/clique/3-index assumptions:
1. **Clique 4-tensors & non-clique asymmetric 4-walk tensors** $T_{ijk\ell} = A_{ij} B_{jk} C_{k\ell} D_{\ell i}$ (chiral real/complex, pure forward $I+S_+$, alternating forward/backward, Lovász-weighted, and complement $\overline{C_7}$).
2. **Exact $(i,i,i,i)$ diagonal trace cancellation** $\operatorname{Tr}(ABCD) = 0$ (both real skew-symmetric and imaginary symmetric exact closed-form roots, plus 10 random asymmetric trace-zero trials on $C_7$, and explicit diagonal-subtracted $T_{iiii}=0$ control).
3. **Non-scalar bond-dimension $r=2,3$ MPS cyclic 4-tensors** $T_{ijk\ell} = \operatorname{Tr}(E^{(1)}_{ij} E^{(2)}_{jk} E^{(3)}_{k\ell} E^{(4)}_{\ell i})$ (non-commuting Pauli edges and matrix-level exact trace-zero on $C_7$).
4. **All 9 Species 2 keys + Gates 1–3** across five concrete functionals:
   - `F1`: raw signed 4-walk trace $\min \operatorname{Re}\operatorname{Tr}(W^4)$
   - `F2`: Schatten-4 fitting norm $\min \|W\|_4^4$
   - `F3`: 2-vs-2 flattening nuclear norm $\|T_{(ij),(k\ell)}\|_1$
   - `F4`: CVZ quantum functional $F_{(1/4,1/4,1/4,1/4)}(T_G^{(4)})$ via BGOWW $\mathrm{SL}_n(\mathbb{C})^4$ scaling
   - `F5`: asymmetric 4-walk Motzkin–Straus simplex corner $\phi_4(G) = (\min_{x \in \Delta_n} \operatorname{Re}\operatorname{Tr}(D_x W_1 D_x W_2 D_x W_3 D_x W_4))^{-1/3}$

## What Is Proved (Exact Algebraic Results)
1. **Diagonal-pinching lower bound on 2-vs-2 nuclear norm (`F3`):** For any 4-tensor $T_{ijk\ell}$ with $T_{iiii} = 1$, the $\Delta \times \Delta$ principal submatrix $M_{\Delta,\Delta}$ of $M_{(ij),(k\ell)}$ has diagonal $1$, so $\|M_{(ij),(k\ell)}\|_1 \ge \|M_{\Delta,\Delta}\|_1 \ge \operatorname{Tr}(M_{\Delta,\Delta}) = n$.
2. **Schatten-4 fitting lower bound (`F2`):** For any $W \in \mathbb{C}^{n\times n}$ with $W_{ii}=1$, Weyl + Jensen give $\sum \sigma_j^4 \ge n (\frac{1}{n}\sum \sigma_j)^4 \ge n |\operatorname{Tr} W|^4 / n^3 = n$, attained identically at $W = I_n$.
3. **Exact Haemers flattening rank floor:** Because $M_{\Delta,\Delta}$ (and the $(i,(j,j,j))$ submatrix) is a Haemers matrix of $G$, $\operatorname{rk}_{\mathbb{F}}(T_{\text{flat}}) \ge \mathcal{H}_f^{\mathbb{F}}(G) \ge 3.5$ on $C_7$.
4. **Exact multi-coordinate Fourier Hessian kill on `F5` (deceptive $c=0.75$ false-positive trap):** For $W = I + c A_{C_7}$ with eigenvalues $w_m = 1 + 2c\cos(2\pi m/7)$, $S_{a,b}(k) = \frac{1}{7}\sum_m w_m^a w_{m+k}^b$, and $dc = \frac{1}{7}\sum_m w_m^4$, the tangent Hessian eigenvalue of $p_4(x) = \operatorname{Tr}((D_x W^{\otimes d})^4)$ at uniform $x = \mathbf{1}/7^d$ on mode $\chi = (k_1,\dots,k_d) \ne 0$ is
   $$\frac{h_d(\chi)}{dc^d} = 4 \prod_{t=1}^d \frac{S_{1,3}(k_t)}{dc} + 2 \prod_{t=1}^d \frac{S_{2,2}(k_t)}{dc}.$$
   - The exact zero of $S_{1,3}(3)$ occurs at $c_0 = 0.6989672571$ (`phi_unif = 3.45803791 > vartheta(C7)`).
   - At $c = 0.75$, finite $d=1,2$ checks **falsely pass** all 9 Species 2 checks (`C5=2.348647`, `C7=3.288105 < 3.317667`, `Cbar7=2.249137`, `C5_sq=5.516141`, `C7_sq=10.811636`, `C7_x_Cbar7=7.365692`), with positive Hessian at $d=1$ (`+0.02143585`) and $d=2$ (`+0.00815471`). However, mode $(3, 1^{d-1})$ turns **strictly negative at $d \ge 3$** (`d=3: -0.00012457`, `d=4: -0.00501162`, `d=5: -0.00763640`, `d=6: -0.00878587`), directly verified on the $343 \times 343$ matrix $W_7(0.75)^{\otimes 3}$ (`eps=0.05`: `diff = -2.421460e-12 < 0`). Moreover, $W_G = I + 0.75 A_G$ is not universally functorial: $(I + 0.75 A_G)\otimes(I + 0.75 A_H) \ne I + 0.75 A_{G \boxtimes H}$.

## What Is Only Numerical
- **BGOWW $\mathrm{SL}_n(\mathbb{C})^4$ tensor scaling (`script.py` Exp. 1–3):** `31/31` valid cyclic 4-tensor instances (including exact trace-zero $\operatorname{Tr}(ABCD) = 0$, 10 random trace-zero trials, and non-scalar bond-dim $r=2,3$ Pauli/random MPS tensors) converged to maximally mixed marginals (`marginal_err <= 9.7e-12`), giving $F_{(1/4,1/4,1/4,1/4)}(T) = n$ identically (`0` nullcone hits).
- **Fourier support polytope LP (`Exp. 1–2`):** In every $\mathbb{Z}_n$-circulant 4-walk tensor (even with $\hat{T}_{0,0,0,0}=0$, support `342/343` on $C_7$), $(1/n,\dots,1/n)^4$ lies inside $\operatorname{conv}(\operatorname{supp}(\hat{T}))$, ruling out diagonal Fourier 1-parameter degenerations.
- **Asymmetric Motzkin–Straus grid scan (`Exp. 5`):** On the `31x31` real asymmetric $(c_+, c_-) \in [-1.2, 1.2]^2$ grid, the best point surviving mode-$(k, j^m)$ stability through $m=20$ achieves `dc = 8.485604` (`phi = 3.431920 > 3.317667`), well short of the target `dc > 9.392813`.

## What Was Killed (All 9 Species 2 Keys)
| Corner | `C5` | `C7` | `Cbar7` | Gate Failure |
|---|---:|---:|---:|---|
| `F1` raw signed 4-walk trace | `-25.0` | `-35.0` | `-15.75` | Fails Gate 2 (`C5 < sqrt(5)`) & complement duality |
| `F2` Schatten-4 fitting min | `5.0` | `7.0` | `7.0` | Fails Gate 3 (`C7 >= vartheta(C7)`) |
| `F3` 2-vs-2 nuclear norm (asym) | `6.888646` | `9.644095` | `12.950614` | Fails Gate 3 (`C7 >= vartheta(C7)`) |
| `F4` CVZ $F_{(1/4,1/4,1/4,1/4)}(T_G^{(4)})$ | `5.0` | `7.0` | `7.0` | Fails Gate 3 (`gate_result.json`: `passed: false`) |
| `F5` Motzkin–Straus 4-walk ($c=0.75$ trap) | `2.348647` | `3.288105` | `2.249137` | Non-functorial + $d \ge 3$ saddle kill on mode $(3,1^{d-1})$ |
| `F5` Motzkin–Straus (universal $c=1$) | `2.0` | `3.0` | `2.0` | Fails Gate 2 (`2.0 < sqrt(5)`) & Gate 1 on $C_5^{\boxtimes 2}$ |

## Files & Reproduction
- [script.py](script.py) → [output.json](output.json) (`38.58s`, exit `0`, `-W error` clean)
- [manifest.json](manifest.json) + [evaluate.py](evaluate.py) → [gate_result.json](gate_result.json) (`1.66s`, `verify_candidate.py` exit `2`, `passed: false`)
- [submission.json](submission.json)
