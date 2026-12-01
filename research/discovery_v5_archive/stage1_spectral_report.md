# Stage 1 Spectral & Fourier Diagnostic Report (`spectral-analyst`)

## 1. $C_5$ Calibration ($d=2$ Pentagon Code)

- **Exact 3D orthonormal representation** $\{u_x\}_{x \in \mathbb{Z}/5\mathbb{Z}} \subset \mathbb{R}^3 = V_0 \oplus V_1$ with handle $c = (1, 0, 0)$:
  $$u_x = \left(\sqrt{\lambda_0^{(5)}},\; \sqrt{\lambda_1^{(5)}} \cos\frac{2\pi x}{5},\; \sqrt{\lambda_1^{(5)}} \sin\frac{2\pi x}{5}\right), \qquad \lambda_0^{(5)} = \frac{1}{\sqrt{5}} \approx 0.4472135955,\quad \lambda_1^{(5)} = 1 - \frac{1}{\sqrt{5}} \approx 0.5527864045.$$
- **Verification**: $\|u_x\| = 1$ (max err $2.22\times 10^{-16}$), $\langle u_x, u_y \rangle = 0$ on non-edges $|x-y|\equiv 2,3 \pmod 5$ (max err $1.67\times 10^{-16}$), $\langle u_x, u_{x\pm 1} \rangle = \frac{1}{2\cos(\pi/5)} = \frac{\sqrt{5}-1}{2}$ (max err $1.11\times 10^{-16}$), $(c \cdot u_x)^2 = 1/\sqrt{5}$ (err $0$).
- **Pentagon code** $S_{C_5^2} = \{(x, 2x \bmod 5) : x \in \mathbb{Z}/5\mathbb{Z}\}$ ($|S|=5$):
  - $\{u_x\}_{x \in S}$ orthonormal in $\mathbb{R}^9$ (max err $2.22\times 10^{-16}$).
  - Bessel identity: $|S|/\theta(C_5)^2 = 1.000000000000000$, $\|\Pi_S c^{\otimes 2}\|^2 = 0.9999999999999998$.
  - Residual norm: $\|r_S\| = \|c^{\otimes 2} - \Pi_S c^{\otimes 2}\| = 1.829 \times 10^{-16} < 10^{-14}$.
- **Why $r_S = 0$ on $C_5^2$**: On $(\mathbb{Z}/5\mathbb{Z})^2$, $\hat{1}_S(\omega)$ is nonzero *only* at $\omega=(0,0)$ and the 4 modes $\{(1,2), (2,4), (3,1), (4,3)\}$ (each with $|\hat{1}_S(\omega)|^2 = 25$). All 4 nonzero modes have a coordinate in $\{\pm 2\}$, which is the exact **zero-eigenvalue kernel** of $C_5$'s Lovász matrix $W$ ($\mu_2=\mu_3=0$). Active nonzero Fourier energy is $2.27 \times 10^{-30} \approx 0$.

---

## 2. Exact 5D Orthonormal Representation of $C_7$

In $\mathbb{R}^5 = V_0 \oplus V_1 \oplus V_2$ (1D trivial $V_0 = \mathbb{R}c$, 2D $k=1$ irrep $V_1$, 2D $k=2$ irrep $V_2$; the $k=3$ irrep lies in the Lovász kernel $\mu_3 = 0$), with $c = (1, 0, 0, 0, 0)$ and $\theta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667207394096$:
$$u_x = \left(\sqrt{\lambda_0},\; \sqrt{\lambda_1} \cos\frac{2\pi x}{7},\; \sqrt{\lambda_1} \sin\frac{2\pi x}{7},\; \sqrt{\lambda_2} \cos\frac{4\pi x}{7},\; \sqrt{\lambda_2} \sin\frac{4\pi x}{7}\right),$$
where:
$$\lambda_0 = \frac{1}{\theta(C_7)} \approx 0.301416609167820,\qquad \lambda_1 = \frac{2}{7}\left(1 + \frac{\cos(2\pi/7)}{\cos(\pi/7)}\right) \approx 0.483434706180027,\qquad \lambda_2 = \frac{2}{7}\left(1 + \frac{\cos(4\pi/7)}{\cos(\pi/7)}\right) \approx 0.215148684652152.$$
- **Verification**: $\lambda_0 + \lambda_1 + \lambda_2 = 1$ (err $< 10^{-16}$); $\|u_x\| = 1$ (max err $3.33\times 10^{-16}$); $\langle u_x, u_y \rangle = 0$ on non-edges $|x-y| \in \{2, 3, 4, 5\}$ (max err $1.17\times 10^{-16}$); $\langle u_x, u_{x\pm 1} \rangle = \frac{1}{2\cos(\pi/7)} \approx 0.554958132087371$ (max err $< 10^{-15}$); $c \cdot u_x = +\theta(C_7)^{-1/2} > 0$ for all $x$ (so all signs $\epsilon_x = +1$, $\tilde{1}_S = 1_S$, and $(c\cdot u_x)^2 = 1/\theta(C_7)$ to $5.55\times 10^{-17}$).

---

## 3. Exact Bessel Identity & $D_7$-Irrep Residual Decomposition ($d = 1, 2, 3, 4, 5, 10$)

All witnesses $S_1(3), S_2(10), S_3(33), S_4(108), S_5(367), S_{5,\text{lin}}(343), S_{10}(134{,}753)$ were extracted from `/home/callard/shannon/ShannonC7/` (`SmallPowers.lean`, `Pow8Lower.lean`, `Pow20Lower.lean`) and independently verified for cardinality and pairwise non-adjacency in $C_7^d$ (including full C++ pairwise verification of $S_{10}$: `edges = 0`).

For any independent set $S \subset C_7^d$, let $\rho_d = |S|/\theta(C_7)^d$. Because $\epsilon_x \equiv +1$, we have the **exact Bessel and $D_7$-irrep identity**:
$$\|\Pi_S c^{\otimes d}\|^2 = \rho_d, \qquad \|r_S\|^2 = 1 - \rho_d = \underbrace{(1 - \rho_d)^2}_{\text{radial } V_0^{\otimes d}\text{ slack}} + \underbrace{\rho_d (1 - \rho_d)}_{\text{transverse } (c^{\otimes d})^\perp\text{ leakage}},$$
and on every $D_7$-irrep tensor sector $(n_0, n_1, n_2) \ne (d, 0, 0)$ (so $n_1 + n_2 \ge 1$):
$$\|P_{n_0,n_1,n_2} r_S\|^2 = \lambda_0^{d + n_0}\left(\frac{\lambda_1}{2}\right)^{n_1}\left(\frac{\lambda_2}{2}\right)^{n_2} \sum_{\substack{\omega \in \{0,1,2,5,6\}^d \\ \text{type}(\omega)=(n_0,n_1,n_2)}} |\hat{1}_S(\omega)|^2.$$
For $d \le 5$, this Fourier formula matches direct $(\mathbb{R}^5)^{\otimes d}$ projection to $\le 7.72\times 10^{-17}$. For $d = 10$, exact 5D block-product factorization over $(\mathbb{Z}/7\mathbb{Z})^5 \times (\mathbb{Z}/7\mathbb{Z})^5$ matches C++ direct summation on all weight-0/1/2 sums and 5 high-weight spot checks (max rel err $5.42 \times 10^{-12}$), and sums to $\rho_{10}$ with Bessel error $9.99\times 10^{-16}$ and Parseval rel err $1.03\times 10^{-15}$.

| Witness | $d$ | $|S|$ | $|S|^{1/d}$ | $\rho_d = |S|/\theta^d$ | $\delta_d = 1 - \rho_d^{1/d}$ | $\|r_S\|$ | $\|r_S\|^2$ | Radial $(1-\rho_d)^2$ | Transverse $\rho_d(1-\rho_d)$ | Bessel err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $S_1$ | 1 | 3 | 3.000000 | 0.904250 | 0.095750 | 0.309435 | 0.095750 | 0.009168 | 0.086582 | $5.55\times 10^{-16}$ |
| $S_2$ | 2 | 10 | 3.162278 | 0.908520 | 0.046837 | 0.302457 | 0.091480 | 0.008369 | 0.083112 | $8.88\times 10^{-16}$ |
| $S_3$ | 3 | 33 | 3.207534 | 0.903682 | 0.033196 | 0.310352 | 0.096318 | 0.009277 | 0.087041 | $8.88\times 10^{-16}$ |
| $S_4$ | 4 | 108 | 3.223710 | 0.891441 | 0.028320 | 0.329483 | 0.108559 | 0.011785 | 0.096774 | $1.11\times 10^{-15}$ |
| $S_2^2$ (prod) | 4 | 100 | 3.162278 | 0.825408 | 0.046837 | 0.417842 | 0.174592 | 0.030482 | 0.144110 | $4.44\times 10^{-16}$ |
| $S_5$ (PS) | 5 | 367 | 3.257866 | **0.913066** | 0.018025 | **0.294846** | **0.086934** | 0.007558 | **0.079377** | $1.11\times 10^{-16}$ |
| $S_{5,\text{lin}}$ | 5 | 343 | 3.214096 | 0.853356 | 0.031218 | 0.382942 | 0.146644 | 0.021505 | 0.125140 | $0.00$ |
| $S_{10}$ | 10 | 134,753 | 3.258021 | 0.834085 | **0.017978** | 0.407327 | 0.165915 | 0.027528 | 0.138387 | $9.99\times 10^{-16}$ |
| $S_5^2$ (prod) | 10 | 134,689 | 3.257866 | 0.833689 | 0.018025 | 0.407813 | 0.166311 | 0.027659 | 0.138652 | $6.66\times 10^{-16}$ |

### Scaling of Residual and Per-Coordinate Deficit
- **Per-coordinate Lovász deficit** $\delta_d = 1 - \rho_d^{1/d}$ decreases monotonically from $d=1$ ($9.58\%$) to $d=5$ ($1.80\%$), then plateaus between $d=5$ (`0.018025`) and $d=10$ (`0.017978`, $\Delta\delta = 4.7\times 10^{-5}$).
- **Global Lovász survival** $\rho_d$ stays near $0.89$–$0.913$ for $d=1..5$ (peaking at $d=5$ Polak–Schrijver: $\rho_5 = 0.913066$, $\|r_{S_5}\| = 0.294846$), then drops to $0.834085 \approx \rho_5^2$ at $d=10$.

---

## 4. Where the Slack Lives: $(\mathbb{Z}/7\mathbb{Z})^d$ Fourier & $D_7$-Irrep Leakage Fingerprint

| Witness | Transverse $(\bar{n}_0, \bar{n}_1, \bar{n}_2)/d$ | Top Transverse $D_7$-Irrep Sectors (share of $\rho_d(1-\rho_d)$) | Parseval DC ($\omega=0$) | Active Nonzero ($m_3=0$) | Kernel ($m_3 \ge 1$) | Edge-Nbr ($\{0,\pm 1\}^d\setminus 0$) |
|---|---:|---|---:|---:|---:|---:|
| $S_1$ | (0.000, 0.518, 0.482) | `[0,1,0]` (51.8%), `[0,0,1]` (48.2%) | 42.86% | 9.06% | 48.08% | 2.933% |
| $S_2$ | (0.095, 0.534, 0.371) | `[0,2,0]` (33.8%), `[0,1,1]` (29.5%), `[0,0,2]` (17.8%) | 20.41% | 6.85% | 72.74% | 1.330% |
| $S_3$ | (0.139, 0.419, 0.442) | `[0,2,1]` (33.5%), `[0,1,2]` (24.8%), `[1,0,2]` (10.8%) | 9.62% | 6.67% | 83.71% | 0.213% |
| $S_4$ | (0.170, 0.439, 0.391) | `[1,2,1]` (16.3%), `[1,3,0]` (15.8%), `[1,1,2]` (15.1%) | 4.50% | 6.80% | 88.70% | 0.223% |
| $S_2^2$ | (**0.526**, 0.280, 0.195) | `[2,2,0]` (32.2%), `[2,1,1]` (28.2%), `[2,0,2]` (17.0%) | 4.16% | 3.26% | 92.57% | 0.561% |
| $S_5$ | (0.175, 0.385, 0.440) | `[1,1,3]` (14.5%), `[1,2,2]` (13.5%), `[0,2,3]` (13.4%) | 2.18% | 5.82% | **92.00%** | **0.052%** |
| $S_{5,\text{lin}}$ | (0.170, 0.200, 0.630) | `[1,1,3]` (84.9%), `[0,1,4]` (15.1%) (all others $0$) | 2.04% | 12.24% | 85.71% | **0.000%** |
| $S_{10}$ | (**0.553**, 0.212, 0.235) | `[6,1,3]` (13.2%), `[5,2,3]` (12.5%), `[6,2,2]` (12.2%) | 0.048% | 0.623% | **99.33%** | **0.002%** |
| $S_5^2$ | (**0.569**, 0.201, 0.230) | `[6,1,3]` (13.9%), `[6,2,2]` (12.9%), `[5,2,3]` (12.8%) | 0.048% | 0.593% | 99.36% | 0.002% |

### Four Structural Findings

1. **Kernel Concentration & Suppression of Edge-Neighborhood Modes**:
   Optimal codes push $48.1\%$ ($d=1$) $\to 92.00\%$ ($d=5$) $\to 99.33\%$ ($d=10$) of total Parseval mass $7^d|S|$ into **kernel modes** ($m_3 \ge 1$, invisible to $W$), while driving **pure edge-neighborhood modes** $\omega \in \{0, \pm 1\}^d \setminus \{0\}$ down to $0.052\%$ ($d=5$) and $0.002\%$ ($d=10$).
2. **Active Fourier Mass Sits in $\pm 2$ Modes, Weighted Lovász Residual Peaks at Mixed $(n_0,n_1,n_2)$**:
   In the active zone $\{0, \pm 1, \pm 2\}^d \setminus \{0\}$, raw Fourier energy $|\hat{1}_S(\omega)|^2$ is heavily concentrated on $\pm 2$ ($V_2$) modes: at $d=5$, orbit `(0,0,5,0)` has mean $|\hat{1}_S|^2 = 2589.83/\text{mode}$ and `(0,1,4,0)` has $557.13/\text{mode}$ (vs `(0,5,0,0)`). However, Lovász's active mode weights satisfy $\lambda_0 = 0.301417$, $\lambda_1/2 = 0.241717 = 0.80194\,\lambda_0$, and $\lambda_2/2 = 0.107574 = 0.35690\,\lambda_0$. Damping by $(\lambda_2/2)^{n_2}$ shifts the weighted residual peak to `[1,1,3]` and `[1,2,2]` at $d=5$.
3. **Why Polak–Schrijver ($367$) Beats the Linear Code ($343$)**:
   $S_{5,\text{lin}}$ has 0 Fourier mass at Hamming weights $w=1,2,3$, puts $85.71\%$ into the kernel, and concentrates $100\%$ of its $12.24\%$ nonzero active mass onto just two orbits (`(1,1,3,0)` and `(0,1,4,0)`). $S_5$ ($367$) sacrifices $0.24\%$ of mass into weights $w=1,2,3$ in order to push kernel occupancy from $85.71\%$ up to $92.00\%$, cutting active nonzero energy by more than half ($12.24\% \to 5.82\%$) and transverse leakage from $0.12514$ to $0.07938$.
4. **Block-Product Signature in $S_{10}$ ($134{,}753$)**:
   In genuinely non-product optimal codes ($d=1..5$), the mean $V_0$-fraction $\bar{n}_0/d$ in transverse leakage stays low ($0.00 \to 0.175$) because weights $w \le d-2$ are heavily suppressed (`w <= 3` is $<5.5\%$ at $d=5$). By contrast, product/block-product constructions ($S_2^2$ and $S_{10}$) suffer a sharp spike to $\bar{n}_0/d = 0.526$ ($S_2^2$) and $0.553$ ($S_{10}$): cross-terms $\hat{1}_A(\omega^{(1)}) \cdot |B|$ amplify the weight $w \in \{4,5\}$ shell (`3.93%` of Parseval mass vs `0.58%` at `w=6`), creating dominant leakage in `[6,1,3]`, `[5,2,3]`, `[6,2,2]`.

---

## 5. Actionable Clues for Stage 2

- **For `upper-theorist` (breaking $\theta(C_7)$)**:
  - Any SDP/Lovász-type linear bound sees only $\tilde{w}(\omega)$ on $\{0,\pm 1,\pm 2\}^d$, where the normalized conservation identity is $\frac{1}{|S|} \sum_{\omega \in \{0,\pm 1,\pm 2\}^d \setminus \{0\}} (0.8019)^{n_1(\omega)} (0.3569)^{n_2(\omega)} |\hat{1}_S(\omega)|^2 = 1 - \rho_d$.
  - Unlike $C_5^2$ (where $100\%$ of nonzero mass fits inside the kernel $\{\pm 2\}$), any $\{0,1\}$-valued independent set on $C_7^d$ has $92\%$–$99.3\%$ of its Parseval energy locked in $\{\pm 3\}$-kernel modes at Hamming weights $w \approx d$ ($w=4,5$ for $d=5$; $w=8,9,10$ for $d=10$). To beat $\theta(C_7)$, a non-linear upper bound must **couple the $\{\pm 3\}$ kernel energy to the active $\{0,\pm 1,\pm 2\}$ leakage** via $1_S^2 = 1_S$ (hypercontractivity / Boolean Fourier stability / $L_1$–$L_\infty$ non-negativity constraints forcing active leakage $\ge c_0 > 0$ or exponential decay of $\rho_d$).
- **For `torus-explorer` (testing the $\sim 3.26$ plateau for $d=6..14$)**:
  - $S_{10}$ ($134{,}753$) gains only $+0.000396$ in $\rho_{10}$ over $S_5^2$ ($134{,}689$) because $96.2\%$ of $S_{10}$ is $g_5^B \times g_5^B$, leaving $55.3\%$ of transverse leakage trapped in the half-DC $n_0 \in \{5,6\}$ product shell.
  - Native $d \ge 6$ packings on $(\mathbb{R}/3.5\mathbb{Z})^d$ that break the $d=5$ block structure should be diagnosed by whether they suppress the $w \approx d/2$ active shell (driving $\bar{n}_0/d$ back down from $\sim 0.55$ toward $\sim 0.17$–$0.25$) and push weight-$w < d-1$ active mass down while preserving $>92\%$ kernel concentration.

## Reproducibility Artifacts
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/extract_witnesses.py`
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/verify_d10_indep.cpp`
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/spectral_analysis.py`
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral_metrics.json`
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/logs/{extract_witnesses,verify_d10_indep,spectral_analysis}.log`
