# `r2_p1g3_w1` — Growing-Level $k(d) = \lceil c \ln d \rceil$ Terwilliger/Lasserre Scaling on $C_7^{\boxtimes d}$ ($d = 2 \dots 12$)

**Pod:** `pod1_transplant` / **Subteam:** `g3_growing_level_algebra`  
**Verdict:** **Negative / Does NOT break Bucket 27's volume-deletion wall.** Growing $k(d) = \lceil c \ln d \rceil$ suffers a **double-exponential gap**: it destroys *all* permutation/sign-flip symmetry and blows up Lasserre block sizes super-exponentially at $k \asymp \ln d$, while leaving Bucket 27's closed-neighborhood deletion fraction $k(d)(3/7)^d \to 0$ exponentially fast (breaking it requires $k = \Omega((7/3)^d) = \Omega(2.333333^d)$).

---

## 1. Classification of Results (Strict Honesty Separation)

### Proved (written proof) & Computer-Assisted (exact arithmetic)
1. **Exact $\mathbb{Q}(\rho)$ cubic-ring constants** ($\rho = 2\cos(\pi/7)$, $\rho^3 - \rho^2 - 2\rho + 1 = 0$):
   - $\vartheta(C_7) = -1 + 6\rho - 2\rho^2 = 3.317667207394$, $\vartheta(\overline{C_7}) = 5 + 2\rho - 2\rho^2 = 2.109916264175$, exact product $= 7$.
   - Optimal Lovász matrix $X_{\text{th}} = \frac{1}{7}\operatorname{circ}(1, 0, r_2, r_3, r_3, r_2, 0)$ has $r_2 = -1 + \rho = 0.801937735805$, $r_3 = 2\rho - \rho^2 = 0.356895867892$, rank $3$ (nullity $4$), and exact closed-neighborhood quadratic form $q_N = \frac{3+2r_2}{7} = \frac{1+2\rho}{7} = 0.657696495944$.
   - $C_5$ calibration control: $\vartheta(C_5) = \vartheta(\overline{C_5}) = \sqrt{5}$, $r_{2,C_5} = (\sqrt{5}-1)/2$, $q_{N,C_5} = (2+\sqrt{5})/5 = 0.847213595500$.

2. **Exact $H_d = \mathbb{Z}_2^d \rtimes S_d$ Schur–Weyl decomposition ($\vartheta_3$, $k=3$, $s=1$):**
   - $\mathbb{R}[\mathbb{Z}_7^d] = (E \oplus O)^{\otimes d}$ ($\dim E=4, \dim O=3$) and $\mathbb{R}[N[0]] = (E_N \oplus O_N)^{\otimes d}$ ($\dim E_N=2, \dim O_N=1$).
   - Irreps indexed by bipartitions $(\lambda, \mu)$ with $|\lambda|+|\mu|=d$, $\ell(\lambda)\le 4$, $\ell(\mu)\le 3$:
     - $m_{\lambda,\mu}(V) = s_\lambda(1^4)\,s_\mu(1^3)$
     - $m_{\lambda,\mu}(\overline{N}(0)) = s_\lambda(1^4)\,s_\mu(1^3) - s_\lambda(1^2)\,s_\mu(1^1)$
   - Verified identities for all $d=1..12$: $\sum m_V \dim(\lambda,\mu) = 7^d$, $\sum m_{\overline{N}(0)} \dim(\lambda,\mu) = 7^d - 3^d$, $\sum m_V^2 = \binom{d+24}{d}$, $|V/H_d| = \binom{d+3}{3}$, $|\overline{N}(0)/H_d| = \binom{d+3}{3} - (d+1)$.
   - At $d=3$: **10** blocks, max block **`30×30`** on $V$ / **`27×27`** on $\overline{N}(0)$ — exact match to Bucket 27.

3. **Exact symmetry-collapse threshold for $k$-point Terwilliger $\vartheta_k$ ($s = k-2$ conditioned vertices):**
   - Under $H_d = \mathbb{Z}_2^d \rtimes S_d$, coordinates are distinguishable up to $\pm 1 \pmod 7$ iff their nonzero signature tuples in $\mathbb{Z}_7^{s-1}\setminus\{0\}$ differ up to sign, giving exactly $(7^{s-1}-1)/2$ nonzero $H_d$-colors.
   - Trivial pointwise stabilizer $|H_d(S)| = 1$ is achievable iff $d \le (7^{s-1}-1)/2 \iff s \ge 1 + \lceil\log_7(2d+1)\rceil \iff k \ge 3 + \lceil\log_7(2d+1)\rceil$:
     - $d = 2, 3$: $s_{\text{sym-break}} = 2$ ($k = 4$, 3 nonzero colors).
     - $d = 4 \dots 12$: $s_{\text{sym-break}} = 3$ ($k = 5$, 24 nonzero colors).
   - Explicit independent sets $S \in \mathcal{I}_{s_{\text{sym-break}}}(C_7^{\boxtimes d})$ with verified pairwise non-adjacency and $|H_d(S)| = 1$ are stored in `output.json` for every $d=2..12$.

4. **Exact Lasserre level-$r$ phase transition under full $\Gamma_d = D_{14}^d \rtimes S_d$ ($|\Gamma_d| = 14^d d!$):**
   - Using exact inclusion-exclusion $|\mathcal{I}_j(C_7^{\boxtimes d})| \ge \frac{1}{j!}\prod_{t=0}^{j-1}(7^d - t\cdot 3^d)$ (valid for $j\cdot 3^d < 7^d$), the trivial-irrep block satisfies $\log m_{\text{triv}}(d, r) \ge r d \ln 7 - r \ln r - d \ln 14 - d \ln d + O(d)$.
   - For $r(d) = \lceil c \ln d \rceil$:
     - **Trivial-block blowup threshold:** $c^* = 1/\ln 7 = 0.513898342$ (vs. $C_5$: $1/\ln 5 = 0.621334935$). For $c > c^*$, even the single trivial-irrep block grows as $\exp((c\ln 7 - 1)d\ln d)$.
     - **RMS/max-block threshold:** $c_{\text{rms}}^* = 1/(2\ln 7) = 0.256949171$ (from $\sum m_\rho^2 \ge D_r^2 / |\Gamma_d|$).

5. **Exact deletion-bound conditioning inequality & double-exponential gap:**
   - For any subset $D \subseteq V(C_7^{\boxtimes d})$ of fraction $f = |D|/7^d$, restricting the nonnegative optimal $B = X_{\text{th}}^{\otimes d}$ proves unconditionally:
     $$\vartheta(G - D) \ge \vartheta^d - \frac{f}{1-f}(\vartheta^d - 1).$$
   - For a single closed neighborhood $D = N[0]$ ($f = (3/7)^d$), exact product evaluation gives the sharper lower bound:
     $$\vartheta(\overline{N}(0)) \ge \frac{\vartheta^d(1 - 2(3/7)^d) + q_N^d}{1 - (3/7)^d}, \qquad q_N = \frac{1+2\rho}{7}.$$
   - For any $S \in \mathcal{I}_s$, $f_S \le s(3/7)^d$. Deleting a constant fraction $\delta$ requires $s \ge \lceil \delta (7/3)^d \rceil$. For $k(d) = \lceil c \ln d \rceil$ (any fixed $c > 0$), $k(d)(3/7)^d \to 0$ exponentially.

6. **Float64 moment-matrix scale disparity:**
   - Across levels $0 \dots r$, diagonal moment scales span $1$ down to $(\vartheta/7)^{rd}$, ratio $\vartheta(\overline{C_7})^{rd} = 2.109916264^{rd}$.
   - Exact $rd$ thresholds: `1e6` danger zone at $rd = 18.50$, `1e10` residual loss at $rd = 30.84$, `1e16` full IEEE-754 float64 collapse at $rd = 49.34$.

7. **Bucket 27 proof-gap clarification:**
   - Lower-bounding $\vartheta(G - \bigcup_{v\in S} N[v])$ lower-bounds $s + \max_S \vartheta(G - \bigcup_{v\in S} N[v])$, which is an **upper** bound on $\vartheta_{s+2}(G)$, not directly a feasible pseudo-moment lower bound on $\vartheta_{s+2}(G)$. (Bucket 27's numerical values `8.985237, 33.642745, 117.065010` at $d=2,3,4$ match $(1-(3/7)^d)\vartheta^d$, consistent with `MASTER_OBSTRUCTION_MAP` §6 E1.)

---

## 2. Exact Tables for $d = 2 \dots 12$

### A. $k = 3$ ($\vartheta_3$, $H_d$-reduced) & $k = 4$ ($\vartheta_4$, pointwise stabilizer $H_{a_0}\times S_{a_1}\times S_{a_2}\times S_{a_3}$)

| $d$ | $7^d$ | $k=3$ `#blks` | $k=3$ `max_V` | $k=3$ `max_Nb` | $k=3$ `symVars_Nb` | $k=4$ `sym(2^d)` | $k=4$ worst profile | $k=4$ `max_Nb` | `max_Nb` float64 GB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 49 | 5 | 12 | 10 | 119 | 28 | `(0,0,1,1)` | 31 | 0.0000 |
| 3 | 343 | 10 | 30 | 27 | 1,261 | 112 | `(0,1,1,1)` | 289 | 0.0006 |
| 4 | 2,401 | 19 | 60 | 58 | 9,514 | 378 | `(0,1,1,2)` | 1,264 | 0.0119 |
| 5 | 16,807 | 32 | 135 | 132 | 57,187 | 1,008 | `(0,1,1,3)` | 5,344 | 0.2128 |
| 6 | 117,649 | 54 | 270 | 267 | 291,079 | 2,646 | `(0,1,2,3)` | 21,664 | 3.4968 |
| 7 | 823,543 | 84 | 504 | 500 | 1,300,874 | 7,350 | `(0,1,3,3)` | 87,424 | 56.9445 |
| 8 | 5,764,801 | 129 | 840 | 836 | 5,228,534 | 18,480 | `(0,2,3,3)` | 350,464 | 915.1177 |
| 9 | 40,353,607 | 190 | 1,400 | 1,395 | 19,220,749 | 41,580 | `(0,3,3,3)` | 1,403,904 | 14,684.70 |
| 10 | 282,475,249 | 275 | 2,240 | 2,236 | 65,442,940 | 97,020 | `(1,3,3,3)` | 5,617,664 | 235,126.53 |
| 11 | 1,977,326,743 | 386 | 3,600 | 3,595 | 208,391,545 | 200,200 | `(1,3,3,4)` | 18,962,688 | 2,679,106.12 |
| 12 | 13,841,287,201 | 536 | 5,400 | 5,400 | 625,453,598 | 384,384 | `(1,3,4,4)` | 64,004,832 | 30,522,186.45 |

*(For $k=4$, the setwise swap $x \mapsto u-x$ gives an index-2 extension, reducing any single block size by at most a factor of $2$; `max_V / 7^d` is exact `1.0000` at $d=2,3$ and `0.5714` at $d=4$.)*

### B. Lasserre Level-$r$ Blowup & Exact Conditioning Thresholds ($d = 2 \dots 12$)

| $d$ | $\log_{10}|\Gamma_d|$ | $c=1$ `k=ceil(ln d)` | $k(3/7)^d$ | $s_{\text{del},1\%}$ | $s_{\text{del},10\%}$ | $s_{\text{del},50\%}$ | $s_{\text{rate}}(3.30)$ | $s_{\text{rate}}(\Theta_{\text{LB}})$ | $s_{\text{sym-break}}$ | Gap $s_{\text{del},10\%}/s_{\text{sb}}$ | $\log_{10} m_{\text{triv}}$ ($c=1$) | $\log_{10} m_{\text{triv}}$ ($c=2$) | $\log_{10}\kappa_{\text{scale}}$ ($\lceil\ln d\rceil$) | $\log_{10}\kappa_{\text{scale}}$ ($\lceil 2\ln d\rceil$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2.59 | 1 | `1.837e-1` | 1 | 1 | 3 | 1 | 1 | 2 | 0.50 | -0.90 | 0.40 | 0.65 | 1.30 |
| 3 | 4.22 | 2 | `1.574e-1` | 1 | 2 | 7 | 1 | 1 | 2 | 1.00 | 0.52 | 2.50 | 1.95 | 2.92 |
| 4 | 5.96 | 2 | `6.747e-2` | 1 | 3 | 15 | 1 | 3 | 3 | 1.00 | 0.48 | 3.35 | 2.59 | 3.89 |
| 5 | 7.81 | 2 | `2.892e-2` | 1 | 7 | 35 | 2 | 6 | 3 | 2.33 | 0.33 | 7.67 | 3.24 | 6.49 |
| 6 | 9.73 | 2 | `1.239e-2` | 2 | 17 | 81 | 6 | 17 | 3 | 5.67 | 0.10 | 9.15 | 3.89 | 7.78 |
| 7 | 11.73 | 2 | `5.311e-3` | 4 | 38 | 189 | 14 | 45 | 3 | 12.67 | -0.20 | 10.55 | 4.54 | 9.08 |
| 8 | 13.77 | 3 | `3.414e-3` | 9 | 88 | 440 | 37 | 118 | 3 | 29.33 | 5.73 | 17.95 | 7.78 | 12.97 |
| 9 | 15.87 | 3 | `1.463e-3` | 21 | 206 | 1,026 | 97 | 305 | 3 | 68.67 | 6.16 | 20.07 | 8.76 | 14.59 |
| 10 | 18.02 | 3 | `6.271e-4` | 48 | 479 | 2,392 | 249 | 784 | 3 | 159.67 | 6.55 | 22.15 | 9.73 | 16.21 |
| 11 | 20.21 | 3 | `2.688e-4` | 112 | 1,117 | 5,582 | 637 | 1,995 | 3 | 372.33 | 6.90 | 24.19 | 10.70 | 17.83 |
| 12 | 22.43 | 3 | `1.152e-4` | 261 | 2,605 | 13,023 | 1,617 | 5,033 | 3 | 868.33 | 7.21 | 26.19 | 11.67 | 19.46 |

---

## 3. Numerical `CLARABEL` Experiments (`status='optimal'`, Zero Warnings under `-W error`)

| Problem | Value | $1+\vartheta$ (or $2+\vartheta$) | Ratio to $\vartheta^d$ | `min_dual_eig` | `max_eq_residual` | `duality_gap` |
|---|---:|---:|---:|---:|---:|---:|
| $C_7^1\;\overline{N}(0)$ ($P_4$, $n=4$) | `2.000000` | `3.000000` | `0.904250` | `-2.40e-09` | `4.22e-14` | `6.19e-09` |
| $C_7^2\;\overline{N}(0)$ dense ($n=40$) | `9.747682` | `10.747682` | `0.976448` | `-1.02e-10` | `3.85e-15` | `3.77e-09` |
| $C_7^2\;\overline{N}(0)$ $H_2$-sym (`5` blks, max `10`) | `9.747682` | `10.747682` | `0.976448` | `-9.18e-10` | `1.60e-15` | `1.55e-08` |
| $C_7^2\;\overline{N}(0)$ Schrijver $\vartheta'$ | `9.633271` | `10.633271` | `0.966054` | `+1.87e-11` | `2.03e-13` | `1.64e-08` |
| $C_7^3\;\overline{N}(0)$ $H_3$-sym (`10` blks, max `27`, `124` edge orbits, `cond=4.90`) | `35.473454` | `36.473454` | **`0.998800`** | `-8.79e-10` | `1.98e-13` | `2.61e-07` (`8.25e-10` norm.) |
| $C_5^2\;\overline{N}(0)$ control ($n=16$) | `4.000000` | `5.000000` | `1.000000` | `-1.96e-10` | `1.20e-14` | `2.77e-09` |

- **$C_7^2$ all 7 $H_2$-orbits of $\{0, u\}$ ($2 + \vartheta(\overline{N}(0,u))$ / $2 + \vartheta'(\overline{N}(0,u))$):**
  - `[0,2]` (`n=34`, del `30.61%`): `10.367918` / `10.316653`
  - `[0,3]` (`n=31`, del `36.73%`): `10.060496` / `10.059323`
  - `[1,2]` (`n=33`, del `32.65%`): **`10.476126`** / `10.398190`
  - `[1,3]` (`n=31`, del `36.73%`): `10.455799` / **`10.406051`**
  - `[2,2]` (`n=32`, del `34.69%`): `10.000000` / `10.000000`
  - `[2,3]` (`n=31`, del `36.73%`): `10.092067` / `10.072903`
  - `[3,3]` (`n=31`, del `36.73%`): `10.000000` / `10.000000`
- **Key observation:** At $d=3$, deleting $N[0]$ ($27/343 = 7.87\%$) loses only **0.12%** of $\vartheta(C_7)^3$ (`36.473454 / 36.517283 = 0.998800`), whereas Bucket 27's full 3-point Terwilliger SDP $\vartheta_3(C_7^{\boxtimes 3}) = 35.127881$ beats it by `1.345573` strictly via global PSD coupling, not vertex deletion.

## 4. Killed / Refuted Claims
- **Refuted:** That $k(d) = \lceil c \ln d \rceil$ breaks Bucket 27's $k \cdot (3/7)^d \to 0$ deletion wall (false for every fixed $c > 0$ and every polynomial $k(d) = d^p$).
- **Not a candidate:** No new $\Theta(C_7)$ upper bound or Gate v8 candidate manifest is proposed (`is_candidate: false`).

## 5. Files
- `script.py` — reproducible Python 3.15 (`-W error`) exact Schur–Weyl, combinatorics, scaling, and `CLARABEL` SDP script
- `output.json` — full structured numerical/exact tables, explicit trivial-stabilizer sets ($d=2..12$), and `CLARABEL` receipts
- `submission.json` — tournament submission record
- `README.md` — this report
