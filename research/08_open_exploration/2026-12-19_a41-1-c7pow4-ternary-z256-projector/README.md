# Stage 41 `A41-1` Audit & Bit-Exact Ternary / $\mathbb{Z}/256\mathbb{Z}$ Projector for $C_7^{\boxtimes 4}$

## Summary

- **Audit of existing Stage 41 Move 1 float64 witnesses (`A41-1`):** Does **not** close as-is (raw primal vectors $y$ were not persisted, only summary JSONs).
  - **$C_7^{\boxtimes 4}$ (`183` subblocks):** Exact Lovász-theta $k=0$ trace bound gives $\operatorname{Tr}(M_{\text{full}}(0)) \le 13.838$ (`pos`) / $13.877$ (`sgn`), so $\delta_{\text{FFT}} + \delta_{\text{basis}} \le 1.58 \times 10^{-12}$ (`pos`) / $1.97 \times 10^{-12}$ (`sgn`) already passes `strict_certified_min_eig_lb` ($4.621 \times 10^{-12}$ / $5.493 \times 10^{-12}$). The sole blocker is Higham matmul rounding on dense `eigh(Pi00)` projectors (`kc = 1,091`, $\||Q_0|\|_2 = 5.66$ at `k=(1,1,1,1)` `B0x[3,1]x1x1`), yielding $\delta_{\text{mm}} = 1.32 \times 10^{-10}$ (`pos`) / $1.64 \times 10^{-10}$ (`sgn`).
  - **$G_{27}^{\boxtimes 4}$ (`1,042` subblocks):** Bottleneck is 1-copy $116 \times 116$ `Q` Class 8 (`dim=64, mult=4`) with $\|Q_8 Q_8^T - I\|_2 = 2.209 \times 10^{-13}$ (Class 1: $5.163 \times 10^{-14}$), amplifying to $\varepsilon_{\text{Tucker}} = 4.885 \times 10^{-13}$ and $\delta_b = 6.93 \times 10^{-10}$ (pair blocks) / $1.17 \times 10^{-8}$ (`D`-blocks) vs $1.256 \times 10^{-11}$ (`pos`). Fix requires high-precision re-orthogonalization of 1-copy `Q` + stronger anchor ($\mu_0 \ge 10^{-6}$).

- **Bit-exact ternary / $\mathbb{Z}/256\mathbb{Z}$ projector for $C_7^{\boxtimes 4}$ (`c7_pow4_ternary_z256_projector.py`):**
  - Replaces dense float64 `eigh(Pi00)` with exact orbit-local primitive integer columns of $\Pi_{00}$ (using the Hadamard basis of $S_4$ `[3,1]`/`[2,1,1]`) decomposed into signed-digit ternary bitplanes ($u \in \{-1, 0, +1\}$).
  - **183 / 183 subblocks verified** across all `35 / 35` $k$-orbits (exact `(deg, dim)` multiset match against `m1_c7_fft_wedderburn_engine.py`, $\sum \text{deg}\cdot\text{dim} = 1{,}161$ on every orbit).
  - **161 / 183 (88.0%)** are 1-plane pure ternary $\{-1,0,+1\}$; **22 / 183 (12.0%)** are 2-plane ($\max|u|=2$, only `[2,1]`/`[2,2]`); **0 / 183** need $\ge 3$ planes.
  - **Zero $\mathbb{Z}/256\mathbb{Z}$ overflow:** `global_max_col_nnz = 96`, `global_max_plane_nnz = 96 <= 127` (`64` on 2-plane blocks). `366 / 366` `popcount` + `XOR` mod $\mathbb{Z}/256\mathbb{Z}$ dot-product checks passed with **`max_bit_err = 0`**.
  - **Updated `A41-1` perturbation bound:** $\delta_{\text{basis}} = 0$, $\delta_{\text{mm}} = 0$, $\delta_{\text{quant}}(2^{52}) = 3.48 \times 10^{-14}$, $\delta_{\text{FFT}} \le 7.89 \times 10^{-13}$ (`pos`) / $9.79 \times 10^{-13}$ (`sgn`) $\implies \delta_{\max} \le 8.24 \times 10^{-13}$ (`pos`, **5.6× headroom**) and $1.01 \times 10^{-12}$ (`sgn`, **5.4× headroom**) — closing `A41-1` for $C_7^{\boxtimes 4}$ with zero $\theta$-loss once applied to a saved primal witness $y$.

## Usage

```bash
python3 c7_pow4_ternary_z256_projector.py --verify-stage41
```
