# p3_w06 — Coupled `x >= 0` + `y <= 1` Fourier-Physical Hybrid Inequality Past `d = 5`

**Status:** `numerical` (non-candidate; `is_candidate: false`, `gate_passed: false`)  
**Closest Buckets:** Bucket 21 (Pure $g$-Parseval Water-Filling, `exp120`) and Bucket 25 (Complete Degree-2 RLT-2 + Shor/PSD + `edge=0`, `exp126`–`exp127`).

## 1. What Is Proved (`proved (written proof)`)

### A. Exact `exp121` $d \ge 5$ Sign-Flip Decomposition (all $7^d$ coordinates)
For $x \in P_d(\vartheta)$ with $K = \mathbf{1}_{\{0,1\}^d}$, $y = K * x$, $w(\chi) = |\hat{K}(\chi)|^2 = \prod_{j=1}^d 4\cos^2(\pi\chi_j/7)$, and $S = \vartheta(C_7)^d$:
$$N \cdot 2^d S \cdot E_{\text{edge}}(x) = (4^d - 2^d) S^2 + \sum_{\chi \in H_+} (w(\chi) - 2^d)|\hat{x}(\chi)|^2 - \sum_{\chi \in H_-} (2^d - w(\chi))|\hat{x}(\chi)|^2,$$
where $H_+ = \{\chi \in B_{\ge 1} : w(\chi) > 2^d\}$ and $H_- = B_{\ge 1} \setminus H_+$.
Since $\max_{\chi \in B_{\ge 1}} w(\chi) = 4^d \cos^2(3\pi/7)$, $H_+ \ne \emptyset \iff 2^d > \sec^2(3\pi/7) \approx 20.1957 \iff d \ge 5$.

### B. Exact Coupled Bochner $B_0$-Clique Hybrid Inequalities
Let $g = 1 - y \ge 0$, $h = 1 - x - g = (K - \delta_0)*x \ge 0$, and $f_{\text{avg}} = 2^{-d}(K^- * y) - x \ge 0$ (whose Fourier multiplier on $B_{\ge 1}$ is **identically** the `exp121` sign-flip factor $w(\chi)/2^d - 1$). Each of $u \in \{x, g, h, f_{\text{avg}}, \alpha x + \beta g\}$ ($\alpha,\beta \ge 0$) is pointwise nonnegative on all $7^d$ coordinates and satisfies $\hat{u}(\chi) = 0$ for all $\chi \in B_0 \setminus \{0\}$.

**Theorem (5-line proof).** For any such $u \ge 0$ with $\hat{u}(0) = U$, and any $B_0$-clique $\mathcal{S} \subseteq B_{\ge 1}$ satisfying $\mathcal{S} - \mathcal{S} \subseteq B_0 = \{0, \pm 1, \pm 2\}^d$ (every maximal such $\mathcal{S}$ is a product of length-3 consecutive arcs in $\mathbb{Z}_7$; in particular $\{6,0,1\}^{d-1}\times\{3,4\}$ contains the `exp121` $H_+$ modes and $\{\pm 3\}^d$ contains all `exp120` water-filling modes), take $T(v) = \big|c_0 + \sum_{\chi \in \mathcal{S}} c_\chi \omega^{\chi \cdot v}\big|^2 \ge 0$. Because $\hat{u}(\chi - \chi') = U \delta_{\chi,\chi'}$ on $\{0\} \cup \mathcal{S}$, the Gram inequality $\langle u, T \rangle \ge 0$ gives $\begin{pmatrix} U & v^* \\ v & U I_{|\mathcal{S}|} \end{pmatrix} \succeq 0$, whose Schur complement yields:
$$\begin{aligned}
(B_x)\quad &\sum_{\chi \in \mathcal{S}} |\hat{x}(\chi)|^2 \le S^2, &
(B_g)\quad &\sum_{\chi \in \mathcal{S}} w(\chi)|\hat{x}(\chi)|^2 \le G^2,\\
(B_h)\quad &\sum_{\chi \in \mathcal{S}} |\hat{K}(\chi) - 1|^2 |\hat{x}(\chi)|^2 \le (2^d - 1)^2 S^2, &
(B_f)\quad &\sum_{\chi \in \mathcal{S}} \left(\frac{w(\chi)}{2^d} - 1\right)^2 |\hat{x}(\chi)|^2 \le (2^d - 1)^2 S^2.
\end{aligned}$$
Off the optimal face ($\rho < \vartheta$), the exact bound picks up the off-diagonal Toeplitz term: $\sum_{\mathcal{S}} |\hat{x}|^2 \le S \lambda_{\max}(M_{\mathcal{S}})$.

### C. Exact Flat-Spectrum $E_{\text{edge}} < 0$ Law
On $C_7^{\boxtimes d}$, $\frac{1}{14}\sum_{\chi \in B_0} w_1(\chi) = 0.97170539 > 0.94790492 = 2\vartheta(C_7)/7$ (and on $C_5$, $0.92360680 > 0.89442719 = 2/\sqrt{5}$). Consequently, any flat $B_{\ge 1}$ spectrum with $\Phi_d = 1$ yields $E_{\text{edge}}^{\text{flat}} < 0$ for all $d \ge 2$ (`-0.013160` at $d=2$ to `-0.221799` at $d=30$). Any Boolean independent set at $\vartheta^d$ must maintain a positive excess $\mathbb{E}_p[w/2^d] = \tau_d > \tau_d^{\text{flat}}$.

## 2. What Is Numerical (`numerical`, reproduced by `script.py` -> `output.json`)

- **Breaks Bucket 21 (`exp120` pure $g$-Parseval water-filling):**
  - `d=1`: `1.0000 -> 0.5029` (`1.99×`)
  - `d=2`: `2.3267 -> 0.6988` (`3.33×`)
  - `d=3`: `8.3857 -> 1.1676` (`7.18×`)
  - `d=4`: `25.6449 -> 1.3252` (`19.35×`)
  - `d=5`: `77.4978 -> 1.5045` (`51.51×`; `H+` dc-ratio `0.1168 -> 0.0943`)
  - `d=6`: `244.5702 -> 1.7050` (`143.45×`; `H+` dc-ratio `0.2632 -> 0.2066`)
  - `d=7`: `709.4633 -> 1.9223` (`369.07×`; `H+` dc-ratio `0.3856 -> 0.3103`)
  - Caps the $\{\pm 3\}^d$ adversary by $2^d\times$ and reduces the asymptotic growth base from `6.2526 / 2.1099 = 2.9635` toward $\vartheta(C_7)/3 = 1.105889$.
- **Breaks Bucket 25's completeness (`RLT-2 + C×C + PSD + edge=0`):**
  - Tightens `C7^1` (`0.506041 -> 0.502863`) and `C7^2` (`0.671096 -> 0.670760`).
  - Default Bucket 25 (`edge=0`) optimal pseudo-moments **violate** $(B_x)$ at all tested $d \ge 4$:
    `1.116981` (`d=4`), `1.744468` (`d=5`, on `{6,0,1}^4×{3,4}` containing `H+` mode `(0,0,0,0,3)`), `1.249156` (`d=6`), `1.764302` (`d=7`).
- **Calibration controls:** `C5^2_opt` gives `B_x = 1.0000`, `B_g = 1.0000`, and `edge0_opt_BochX = 1.0000`; `C5^4_nonlinear_keyed_flat` gives `B_x = 1.0000`, `B_g = 0.1975` (`identity_rel_resid <= 4.44e-33`).
- **Staged $C_7$ record codes ($\rho < \vartheta$, so $\hat{x}|_{B_0\setminus\{0\}} \ne 0$):** $H_+$ share of the DC term rises from `0.0000` (`d=4, M=108`) -> `0.0016` (`d=5, M=367`) -> `0.0742` (`d=6, M=1109`) -> `0.2449` (`d=7, M=3670`) / `0.2200` (`d=7, M=3686`). Because `max|xhat_{B_0\{0\}}|/M = 0.428–0.533`, raw `B_x` reaches `1.292–2.037` off-face as predicted by the off-face Toeplitz theorem.

## 3. What Was Killed / Refuted (`refuted` as a `d >= 4` Booleanity certifier)

Re-solving Bucket 25 (`RLT-2 + C×C + PSD + edge=0`) **with all Bochner $B_0$-clique cuts $(B_x, B_g, B_h, B_f)$ enforced simultaneously** still leaves $\Phi_d = 1.000000$ (`edge=0`) feasible at `d = 4, 5, 6, 7`. The minimum achievable `max_S B_x` ratio at $\Phi_d = 1, \text{edge}=0$ **decays exponentially**:
- `d=4`: `0.790669 < 1` (margin `0.0 < (3/7)^4 = 0.033736`)
- `d=5`: `0.705117 < 1` (margin `0.0 < (3/7)^5 = 0.014458`)
- `d=6`: `0.628250 < 1` (margin `0.0 < (3/7)^6 = 0.006196`)
- `d=7`: `0.560814 < 1` (margin `0.0 < (3/7)^7 = 0.002656`)

**Exact cause:** The fractional clique-cover number of $\mathrm{Cay}(\mathbb{Z}_7^d, B_0 \setminus \{0\})$ is $(7/3)^d = 2.333333^d > 2.109916^d = (7/\vartheta)^d$, so symmetrized spectra spreading mass across $B_{\ge 1}$ (while preserving the required `E_edge >= 0` weight excess $\tau_d$) satisfy every $B_0$-clique Bochner cut with ratio shrinking like $(3/\vartheta)^d = 0.904249^d$. Thus Bochner $B_0$-clique + RLT-2+C×C cuts do **not** beat `(3/7)^d` at `d = 5, 6, 7`.

## 4. Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

Runs in `8.51s` CPU-only and writes `output.json`.
