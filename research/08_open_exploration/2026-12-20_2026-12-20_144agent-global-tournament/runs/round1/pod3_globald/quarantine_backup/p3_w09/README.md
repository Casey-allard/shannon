# p3_w09 — Global $2^d$-Clique-Packing vs Fourier Uncertainty on $\mathbb{Z}_7^d$

**Pod:** `pod3_globald`  
**Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest obstruction buckets:** 19 (hole counting), 17 (single-mode Bohr), plus connections to 9, 10, 12, 20, 21.  
**Auto-rejected families check:** Not in any of the 5 auto-rejected families (no fixed-level Lasserre/Terwilliger SDP, no standalone Hilbert/$\ell_2$ relaxation, no Haemers rank, no degree-2 RLT/Shor LP, no scalar 3-tensor functor).

## Summary Verdict

Transplanting exact and approximate Donoho–Stark (1989), Tao (2005), and Meshulam (2006) uncertainty principles directly to pairs $(x, y = \mathbf{1}_{\{0,1\}^d} * x)$ on $\mathbb{Z}_7^d$ (with $\operatorname{supp}(x)=I$ independent in $C_7^{\boxtimes d}$, $0 \le y \le 1$, hole indicator $h = 1 - y = \mathbf{1}_U$, and DC-killing parity kernel $K_- = (1,-1)^{\otimes d}$) **does not produce a certified all-$7^d$-coordinate margin beating $(3/7)^d$ at $d = 5, 6, 7$**. It kills $d=1$ rigorously via Meshulam and hole-set Donoho–Stark, then collapses exponentially for all $d \ge 2$.

We keep an explicit distinction between **proved exact results**, **exact numerical measurements on the 5 staged record codes**, and **what was killed**.

---

## 1. What Is Proved (Written Proof, Verified Numerically)

1. **Exact Fourier-support equivalence:** Because $7$ is odd, $\widehat{K}(\chi) = \prod_{j=1}^d (1 + e^{-2\pi i \chi_j/7}) \ne 0$ for every $\chi \in \mathbb{Z}_7^d$. Hence for every pair $(x, y = K * x)$ and $h = 1 - y$,
   $$\operatorname{supp}(\widehat{x}) \setminus \{0\} = \operatorname{supp}(\widehat{y}) \setminus \{0\} = \operatorname{supp}(\widehat{h}) \setminus \{0\}.$$
2. **Exact Donoho–Stark & Meshulam (2006) collapse for $d \ge 2$:**
   - Meshulam's lower bound on $\mathbb{Z}_p^d$ (piecewise-linear lower convex hull of $\{(p^k, p^{d-k})\}_{k=0}^d$) improves Donoho–Stark by at most $\sqrt{7} + 1/\sqrt{7} - 1 \approx 2.0237$.
   - Against $B_0$-avoiding vectors ($\operatorname{supp}(\widehat{x}) \subseteq \{0\} \cup B_{\ge 1}$, size $7^d - 5^d + 1$), Meshulam kills $d=1$ at $M = \lceil\vartheta(C_7)\rceil = 4$ (`ratio = 4/3 = 1.3333`) and Donoho–Stark on $h$ kills $d=1$ (`ratio = 6.3986`), but both decay exponentially to $0$ for $d \ge 2$ (`0.2514 -> 0.0868 -> 0.0217 -> 0.00349 -> 0.00197 -> 0.000405` for $x$; `0.3942 -> 0.0308 -> 0.00292 -> 0.000311 -> 0.0000357 -> 4.29e-6` for $h$).
   - Approximate $L^2$ Donoho–Stark on $B_0$ gives $\varepsilon_{\mathrm{DS}} = \max(0, 1 - \sqrt{|T|\cdot 5^d / 7^d}) = 0$ identically for all $d \ge 1$ on $x$ (since $(5\vartheta/7)^d = 2.3698^d > 1$) and for all $d \ge 2$ on $h$.
3. **1D Tao (2005) ceiling matches Bucket 19:** For every $v \in \{-1,0,1\}^d \setminus \{0\}$ and coset $L_{a,v} = a + \mathbb{Z}_7 v$, $|I \cap L_{a,v}| \le 3$ gives $|\operatorname{supp}(\widehat{x_a})| \ge 5$ whenever $x_a \not\equiv 0$, and for $v \in \{0,1\}^d \setminus \{0\}$, $|U \cap L_{a,v}| = 7 - 2|I \cap L_{a,v}| \in \{1,3,5,7\}$. Every 1D line independently allows $(|I\cap L|, |U\cap L|) = (3, 1)$ with flat hole DFT ($|\operatorname{supp}(\widehat{h_a})| = 7$, Tao $= 1+7=8$ tight), so 1D Tao cannot beat Bucket 19's $3(7/2)^{d-1}$ bound (rate $3.5$).
4. **Exact $B_0$ linear-duality collapse (Bucket 10):** For any $\lambda$ with $\operatorname{supp}(\widehat{\lambda}) \subseteq B_0$, $\langle \lambda, y\rangle = \langle \widetilde{K} * \lambda, x\rangle$ with $\operatorname{supp}(\widehat{\widetilde{K} * \lambda}) \subseteq B_0$. Thus linear duality on $(x, y)$ using $B_0 = 0$ and $0 \le y \le 1$ collapses identically to the Delsarte LP $= \vartheta'(C_7) = \vartheta(C_7) = 3.317667$.
5. **Exact $c \in \mathbb{C}^{\{0,1\}^d}$ norm invariance & sign flip:** Disjointness of $\{I + s\}_{s \in \{0,1\}^d}$ gives $\|c * x\|_p = \|c\|_p \|x\|_p$ for all $p \in [0,\infty]$. All $p=2$ identities reduce to autocorrelation-zero equations on $\{-1,0,1\}^d \setminus \{0\}$ (Buckets 12/20). The pair Plancherel identity
   $$\frac{1}{7^d}\sum_{\chi \ne 0} \bigl(2^d - |\widehat{K}(\chi)|^2\bigr) |\widehat{x}(\chi)|^2 = (4^d - 2^d)\frac{M^2}{7^d}$$
   flips sign on $B_{\ge 1}$ precisely at $d = 5$ (`+3.3240` at $d=4$ vs `-18.7039` at $d=5$, `-138.8158` at $d=6$, `-683.2630` at $d=7$), reproducing the `exp121` barrier.
6. **Subspace control:** In $\mathbb{Z}_7^3$, $H = (1,2,3)^\perp$ ($|H|=49$) satisfies exact $B_0 = 0$ (`b0_nondc_energy = 0.0`) and achieves exact Donoho–Stark (`1.0`) and Meshulam (`7.0`) tightness; only $y \le 1$ kills it (`max_y_at_theta3_sum = 1.490501 > 1`).

---

## 2. Exact Numerical Results (Not Certified Upper Bounds!)

All 5 staged record codes (`d=4, M=108`; `d=5, M=367`; `d=6, M=1109`; `d=7, M=3670`; `d=7, M=3686`), exact `C7^1, C7^2`, and `C5` controls (`C5^1, C5^2, C5^4` nonlinear keyed-flat) were verified with `y = 1_{0,1}^d * x` Boolean in `{0, 1}` across all `7^d` coordinates (exact zero-conflict check) and exact Parseval/convolution checks.

| Code | $d$ | $M$ | $M^{1/d}$ | $|U|/7^d$ | $(3/7)^d$ | $x$ $B_0$/rand | $h$ $B_0$/rand | $\lambda_{\max}(P_I Q_{B_0} P_I)$ | $\lambda_{\max}(P_U Q_{B_0} P_U)$ | Top pair share | 3-coset $x$ frac |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_d2_M5` | 2 | 5 | 2.2361 | 0.2000 | — | 0.000 | 0.000 | 0.4000 | 0.4000 | 0.5000 | 1.0000 |
| `C5_d4_kf` | 4 | 25 | 2.2361 | 0.3600 | — | 0.000 | 0.000 | 0.1600 | 0.6185 | 0.0833 | 1.0000 |
| `C7_d1_M3` | 1 | 3 | 3.0000 | 0.1429 | 0.4286 | 0.238 | 1.000 | 1.0000 | 0.7143 | 0.8415 | 1.0000 |
| `C7_d2_M10` | 2 | 10 | 3.1623 | 0.1837 | 0.1837 | 0.170 | 0.973 | 0.8122 | 0.7135 | 0.2596 | 0.9000 |
| `C7_d4_M108` | 4 | 108 | 3.2237 | 0.2803 | 0.0337 | 0.279 | 1.417 | 0.3933 | 0.7994 | 0.0439 | 0.8704 |
| `C7_d5_M367` | 5 | 367 | 3.2579 | 0.3012 | 0.0145 | 0.326 | 1.486 | 0.2793 | 0.8249 | 0.0207 | 0.8638 |
| `C7_d6_M1109` | 6 | 1109 | 3.2173 | 0.3967 | 0.0062 | 0.334 | 2.824 | 0.2291 | 0.8689 | 0.0053 | 0.7529 |
| `C7_d7_M3670` | 7 | 3670 | 3.2303 | 0.4296 | 0.0027 | 0.184 | 3.375 | 0.2226 | 0.9104 | 0.0045 | 0.8997 |
| `C7_d7_M3686` | 7 | 3686 | 3.2323 | 0.4271 | 0.0027 | 0.216 | 3.363 | 0.1998 | 0.8850 | 0.0043 | 0.8928 |

Key empirical observations (honestly flagged as measurements on witness codes, **not** certified upper bounds):
- **Hole-set $B_0$ enrichment:** While $x$ suppresses $B_0$ (`0.184x–0.334x` random at $d=4..7$), the hole indicator $h = 1 - y$ strongly concentrates in $B_0$ (`1.417x -> 1.486x -> 2.824x -> 3.375x` random), and $\lambda_{\max}(P_U Q_{B_0} P_U)$ climbs to `0.9104` at $d=7$ (`M=3670`), reflecting the growing hole fraction (`0.280 -> 0.430`) and empty cosets (`3` empty cosets for `M=3670`).
- **Single-mode energy vs coherent peak (Bucket 17):** Despite `max |xhat|/M = 0.692` and `89.3–90.0%` mass in 3 consecutive cosets at $d=7$, the single-mode pair share of total non-DC Parseval energy decays as $\sim M/N = (3.23/7)^d$ (`0.0439 -> 0.0043`).
- **1D line occupancy (Bucket 19/Tao):** Every staged code at $d=4..7$ has `0` saturated (occupancy-3) lines along coordinate axes and the all-ones diagonal, with `min_tao_x = min_tao_h = 8` and `mean_supp_xhat_nz = 7.000`.
- **Hausdorff–Young (`p=1.5`):** Strictly below the sharp constant `1` on all codes (`x`: `0.718 -> 0.502`; `K_- * x`: `0.498 -> 0.249` across $d=4..7$), because $\mathbb{Z}_7^d$'s sharp HY constant is `1` (attained by subgroup indicators).
- **DC-killing parity kernel $K_- = (1,-1)^{\otimes d}$:** Cancels all coordinate hyperplanes $\chi_j = 0$ and shifts `83–86%` of energy into $b \ge 3$ at $d=7$, but yields no certified upper bound beyond exact autocorrelation identities.

---

## 3. What Was Killed

- Exact Donoho–Stark, Meshulam (2006), $L^2$ $\varepsilon$-concentration DS, Hausdorff–Young, and Shannon entropy uncertainty on $(x, y = \mathbf{1}_{\{0,1\}^d}*x, h = 1-y, K_- * x)$ as certified Species-1 margins beating $(3/7)^d$ at $d=5,6,7$.
- 1D Tao (2005) on coordinate/clique lines as an improvement over Bucket 19's $3(7/2)^{d-1}$ ceiling.
- Any $B_0$-supported linear duality on $y$ as an improvement over Delsarte $\vartheta'(C_7) = \vartheta(C_7)$.
- Any standalone $p=2$ norm identity for $c * x$ ($c \in \mathbb{C}^{\{0,1\}^d}$) past the $d=5$ sign-flip barrier (`exp121`).

## 4. Files & Reproduction

- `script.py` -> `output.json` (full DS, Meshulam, Tao 1D, Bohr shell, HY, entropy, Plancherel identity, subspace control)
- `probe_bisupport.py` -> `bisupport_output.json` (Slepian–Pollak operators $P_I Q_{B_0} P_I$, $P_U Q_{B_0} P_U$, $P_U K Q_{B_{\ge 1}} P_I$, $B_0$ leakage, heavy-mode $\mathbb{F}_q$-rank, coset profiles)
- `submission.json`

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error probe_bisupport.py
```
