# p6_w13 — Deterministic Duplicate/Kill Detector: Buckets 11–15

Pod: `pod6_redteam` | Status: `computer-assisted (exact arithmetic)` | Candidate: `false`

Runnable detector and self-verifier covering Buckets 11–15 from
`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`.

## Files

- [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w13/script.py) — live verifiers for Buckets 11–15, deterministic classifier (`detect_bucket_11_15` / `--classify`), 19/19 positive/negative control suite, and byte-for-byte determinism check.
- [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w13/output.json) — captured stdout of `script.py` run under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` (2.19s total, exit 0, zero warnings).
- [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w13/submission.json) — contract-compliant tournament submission.

## Usage

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --classify candidate.json
```

## What Is Proved / Certified (Exact Arithmetic or Closed-Form Proof)

1. **Bucket 11 — Croot–Lev–Pach / Tao polynomial slice rank on $\mathbb{F}_7^d$:**
   - Exact Gaussian elimination over $\mathbb{F}_7$ proves that for **general** (non-symmetric, non-circulant) polynomials fitting $C_7$, `dim(achievable diagonal) = 0` for all 2-var degrees $D_2 \le 3$ (28 non-edges; minimum feasible $D_2 = 4$) and all 3-var degrees $D_3 \le 9$ (294 non-clique triples; at $D_3=9$: 190 monomials, `r_nc = r_all = 189`; minimum feasible $D_3 = 10$: 226 monomials, `r_nc = 221`, `r_all = 222`, `dim_diag = 1`).
   - Calibration control: $C_5$ over $\mathbb{F}_5$ has minimum $D_2 = 2$.
   - Exact slice-rank bases: $\Gamma_7(2) = 6.1562048632$, $\Gamma_7(10/3) = 7.0$, $\Gamma_7(4/5) = 3.4310782149$, $\Gamma_7(3/4) = 3.2945993876$, with exact threshold $\tau^* = 0.7584233529$ where $\Gamma_7(\tau^*) = \vartheta(C_7) = 3.3176672073940954$.
2. **Bucket 12 — Low-order ($U^2$) Cauchy–Schwarz additive energy:**
   - Exact FFT computations verified on zero-conflict independent sets:
     - $C_5^1$ ($M=2$): `E_add/M^3 = 0.75`, `U3_ratio = 0.5`.
     - $C_5^{\boxtimes 2}$ ($M=5$): `E_add/M^3 = 1.0`, `U3_ratio = 1.0`.
     - $C_7^1$ ($M=3$): `E_add/M^3 = 19/27 = 0.7037037037`, `U3_ratio = 0.4074074074`.
     - $C_7^{\boxtimes 2}$ ($M=10$, three explicit zero-conflict witnesses): `E_add/M^3 in {0.454, 0.47, 0.494}`, `U3_ratio in {0.128, 0.144, 0.1608}`.
   - Exact $7 X_{\text{th}} = I + (\rho - 1) A_{d=2,5} + (2\rho - \rho^2) A_{d=3,4}$ identity verified (`1 + 2r_1 + 2r_2 = 3.317667207394`, `min_entry = 0.0`, `min_eig = -2.98e-16`).
   - Random-set baseline at $\vartheta(C_7)^d$: expected edge factor $3\vartheta(C_7)^2/7 = 4.7172495853$; vacuous $L^4$ Cauchy–Schwarz lower bound base $(3/7) = 0.4285714286$.
3. **Bucket 13 — Schatten-$p$ pinching ($p \ge 1$) & $\ell_p$-Bessel ($p < 2$):**
   - Exact integer polynomial verification in $\mathbb{Z}[\rho]/(\rho^3 - \rho^2 - 2\rho + 1)$ ($\rho = 2\cos(\pi/7)$):
     - `e_lov = 2 + rho - rho^2` (`e_lov * rho = [1, 0, 0]`)
     - `vartheta(Cbar_7) = 5 + 2*rho - 2*rho^2 = 2.109916264174742`
     - `vartheta(C_7) = -1 + 6*rho - 2*rho^2 = 3.317667207394096`
     - `vartheta(C_7) * vartheta(Cbar_7) = [7, 0, 0]` (exact)
   - Scalar Jensen proof for all $p \ge 1$: $(u_i^T X u_i)^p \le u_i^T X^p u_i$, so setting $Y = X^p$ ($\operatorname{Tr}(Y)=1$) places every Schatten-$p$ pinching corner pointwise inside $\operatorname{TH}(\overline{G})$, capping $C_7$ uniform radius at $\le \vartheta(C_7)^{-p}$ (`0.3014166092` at $p=1$, `0.1654820033` at $p=1.5$, `0.0908519723` at $p=2$, `0.0082540809` at $p=4$).
4. **Bucket 14 — Clique 3-tensor functor $T_G^{(3)}(c)$ (`auto-reject`: `any scalar 3-tensor functor`):**
   - $S_3$-symmetric $T_{C_7}^{(3)}(c)$: Fourier mode norm squared $1 + 4c\cos\theta_k + 4c^2(\cos^2\theta_k + 1 + \cos\theta_k)$ has discriminant $-16(1+\cos\theta_k) \le -1.584498 < 0$ for all $k$, proving $\operatorname{rank}(T_{(1)}) = \operatorname{rank}(T_{(2)}) = \operatorname{rank}(T_{(3)}) = 7$ for **all** $c \in \mathbb{R}$. Global infimum $\sigma_{\min}/\sigma_{\max} = 0.1320671194$ at $c \approx 0.535$ ($C_5$: `0.1881891046` at $c \approx 0.571$; discriminant $\le -3.055728 < 0$).
   - Asymmetric $T_{i,i,i\pm 1} = c$: $F_1, F_2$ are exact scaled isometries (rank 7, $\sigma_{\min}/\sigma_{\max}=1$); $F_3$ drops at minimum to rank 5 (at $c = -1/(2\cos(2\pi/7)) = -0.8019377358$), giving geometric-mean flattening lower bound $(7\cdot 7\cdot 5)^{1/3} = 6.2573247457 > \vartheta(C_7)$.
5. **Bucket 15 — Asymmetric $\ell_p \to \ell_q$ ($p > q$) & biorthogonal Lovász (`15b auto-reject`: `any l2/Hilbert norm`):**
   - **15a (universal Rademacher proof):** For all $1 \le q < p \le \infty$ and any real/complex $A$ with $A_{ii} = 1$, averaging over $\sigma \in \{\pm 1\}^n$ gives $\mathbb{E}[|(A\sigma)_i|^q] = \mathbb{E}[\frac{1}{2}(|1+Z_i|^q+|1-Z_i|^q)] \ge 1$ (strict for $q>1$ whenever $A \ne I_n$), hence $\|A\|_{p\to q} \ge n^{1/q-1/p} = \|I_n\|_{p\to q}$ and $\phi_{p,q}(G) = \|A\|_{p\to q}^{pq/(p-q)} \ge n$ ($5$ on $C_5$, $7$ on $C_7$).
   - **15b (Cauchy–Schwarz equality proof):** $\langle u_i, v_i \rangle = 1$ with $\|u_i\|_2\|v_i\|_2 \le 1$ implies $\|v_i - u_i/\|u_i\|_2^2\|_2^2 = \|v_i\|_2^2 - 1/\|u_i\|_2^2 \le 0$, forcing $v_i = u_i/\|u_i\|_2^2$ identically (collapses to Lovász $\vartheta$).

## What Is Only Numerical (or Cited From Map Without Local Source)

- Exact $\mathbb{R}^{n\times n}$ operator-norm evaluations (`K2(0.2, 0)`, `C7` circulant) use multi-start Nelder–Mead lower bounds (except $p=\infty$, which enumerates all $2^7=128$ vertices exactly) alongside the exact $2^7$-point Rademacher expectation check.
- Pinching contraction ratios $\|\mathcal{D}_I(X)\|_{S_p}/\|X\|_{S_p} \le 1$ and Jensen gap checks are sampled on deterministic seeded PSD matrices alongside the closed-form proof.
- Bucket 12 does not regenerate a $C_7^{\boxtimes 3}$ ($M=33$) witness; the map's $d=3$ values (`E_add/M^3=0.246`, `U3=0.0273`) are cited as external map context only.
- Bucket 13's `exp102` $\ell_{1.5}$-Bessel exact formula is not present in the local repository; its values (`C_5 b_1=2.160`, `b_1^2=4.665 < 5`, `C_7 b_1=3.036`) are cited faithfully from `MASTER_OBSTRUCTION_MAP_2026-12-20.md`.
- Note on Bucket 14: the map states `min_sv/max_sv >= 0.134` (likely from a coarse grid around $c=0.5$); the exact global infimum across all $c \in \mathbb{R}$ is `0.1320671194` at $c \approx 0.535$, still strictly positive and rank 7 everywhere.

## What Was Killed & Control Test Results

- **Killed buckets:** 11, 12, 13, 14 (auto-rejected: `any scalar 3-tensor functor`), and 15 (15b auto-rejected: `any l2/Hilbert norm`).
- **Control suite:** **19/19 passed**, including:
  - 13 true-positive kill controls (structured specs + disguised text aliases across all 5 buckets).
  - 6 negative controls (hypothetical escapes for each bucket + Haemers $G_{27}$ control), none falsely killed by Buckets 11–15.
  - Parameter-flip sensitivity check verified (`k=4, D=3` $\tau=0.75 < \tau^*$ passes; `k=4, D=4` $\tau=1.0 > \tau^*$ killed).
  - Byte-for-byte determinism verified across two full runs.
