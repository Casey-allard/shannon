# Stage 2 Upper-Bound Report (`upper-theorist`)

**Worker:** `upper-theorist` (Stage 2 Worker 1)  
**Target:** Break $\theta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$ using genuinely non-linear / non-conic / non-rank asymptotic upper-bound mechanisms across Tracks (A), (B), and (C) (capped at 6 distinct mechanisms).  
**Outcome:** **0/6 mechanisms survived to break $\theta(C_7)$** (6/6 rigorously falsified and immediately terminated under the Mandatory Day-1 Litmus Test and anti-spin discipline). Consequently, **no Stage 3 upper-bound breakthrough is claimed**, and $\Theta(C_7) \le 3.317667207395$ remains unbroken.  
**Resource Compliance:** Single-threaded (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`), memory-capped (`prlimit --as=2147483648` $\le 2$ GiB), all litmus runs $\le 4$s total, zero writes to `/home/callard/shannon/`, `papers/paper/`, `papers/arxiv_paper_c7_lower/`, or `LEDGER_V5.md`. Hard Exclusions (1)–(2) strictly respected.

---

## 1. Day-1 Litmus Summary Table

Mandatory litmus thresholds:
- **$C_5$**: must satisfy $\varphi(C_5) \ge \sqrt{5} \approx 2.2360679775$
- **$C_7$**: target $< \theta(C_7) \approx 3.3176672074$
- **$C_7^c$**: **KILL** if $\varphi(C_7^c) \le \theta(C_7^c) = 1 + \sec(\pi/7) \approx 2.1099162642$ (since $\varphi(C_7)\varphi(C_7^c) \ge \Theta(C_7 \boxtimes C_7^c) = 7$ forces $\varphi(C_7) \ge \theta(C_7)$ for any $\boxtimes$-submultiplicative functional)
- **$C_7^{\boxtimes 2}$**: must satisfy $\varphi(C_7^2) \ge 10$ and $\varphi(C_7^2) \le \varphi(C_7)^2$
- **$C_7 \boxtimes C_7^c$**: must satisfy $\varphi(C_7 \boxtimes C_7^c) \ge 7$ and $\varphi(C_7 \boxtimes C_7^c) \le \varphi(C_7)\varphi(C_7^c)$

| ID | Track | Mechanism | $C_5$ ($\ge 2.2361$) | $C_7$ ($< 3.3177$) | $C_7^c$ ($> 2.1099$) | $C_7^{\boxtimes 2}$ ($\ge 10$) | $C_7 \boxtimes C_7^c$ ($\ge 7$) | Time (s) | Verdict |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| **M1** | A1 | Boolean $1_S^2=1_S$ Kernel-Active Coupling (finite / asymp. CS) | `2.0000` / `5.0000` | `3.0000` / `7.0000` | `2.0000` / `7.0000` | `10.0000` / `49.0000` | `7.0000` / `49.0000` | `0.000` | **KILLED** (finite fails $C_5, C_7^c$; CS slack $>1$) |
| **M2** | A2 | Bonami–Beckner Level-$k$ + Hoffman on $(I + \beta A_G)^{\otimes d}$ | `4.960661` | `6.972226` | `6.922248` | `48.838157` | `48.847002` | `1.833` | **KILLED** (passes soundness, fails $< \theta(C_7)$) |
| **M3** | B1 | Continuous-Torus $(\mathbb{R}/L\mathbb{Z})^d$ Blichfeldt / Fiber-Gap | `2.500000` | `3.500000` | `2.333333` | `12.250000` | `8.166667` | `0.011` | **KILLED** (locked $\ge L = 3.5 > \theta(C_7)$) |
| **M4** | B2 | Multi-Scale Torus Discretization $C_{7m}^{(2m-1)}$ ($m=1..20$) | `2.236068` | `3.317667` | `2.109916` | `11.006916` | `7.000000` | `0.009` | **KILLED** ($C_7^c \le 2.109916$; collapses to $\theta$) |
| **M5** | C1 | Hypergraph-Container / Shearer Clique-Cover Entropy | `2.500000` | `3.500000` | `2.333333` | `12.250000` | `8.166667` | `0.003` | **KILLED** (converges to $\bar{\chi}_f(C_7) = 3.5$) |
| **M6** | C2 | 3-Tensor Injective Spectral Norm $\min_{T|_{\mathcal{I}_3}=1}\|T\|_\sigma^{2/3}$ | `2.000000` (`2.2009` $T\ge 0$) | `3.000001` | `2.000004` | `9.000006`* | `6.000013`* | `1.922` | **KILLED** (fails $C_5$, $C_7^c$, $\ge 7$, $\otimes$-submult) |

*\*Note on M6: Values shown for $C_7^2$ and $C_7 \boxtimes C_7^c$ are naive product extrapolations $v(G)v(H)$, which are invalid because $\|T_1 \otimes T_2\|_\sigma$ fails $\otimes$-submultiplicativity and triple-independence does not factor.*

---

## 2. Mechanism-by-Mechanism Analysis & 4-Line Anti-Spin Records

### Diagnostic Calibration of $C_7^c$, $C_7 \boxtimes C_7^c$, and Stage 1 Conservation Scaling
Before testing M1–M6, `stage2_upper/diag_witness_moments.py` and `stage2_upper/check_conservation_scaling.py` verified:
- **$C_7^c$ exact Lovász weights:** $\theta(C_7^c) = 1 + \sec(\pi/7) \approx 2.1099162642$, $w_0 = \frac{\cos(\pi/7)}{1+\cos(\pi/7)} \approx 0.473952$, $w_3 = w_4 = \frac{1}{2(1+\cos(\pi/7))} \approx 0.263024$, $w_1=w_2=w_5=w_6=0$, giving $\Phi_{C_7^c} = [1, 0, 0.801938, 0.356896, 0.356896, 0.801938, 0] \ge 0$. Thus $C_7^c$'s active irreps are $\{0, \pm 3\}$ and its kernel is $\{\pm 1, \pm 2\}$ (exact dual to $C_7$'s $\{0, \pm 1, \pm 2\}$ active / $\{\pm 3\}$ kernel).
- **$C_7 \boxtimes C_7^c$ diagonal saturation:** For $S_{\text{diag}} = \{(x,x) : x \in \mathbb{Z}_7\}$, every nonzero Fourier mode $(k, -k)$ has $k \in \{\pm 1, \pm 2\}$ (kernel of $C_7^c$) or $k \in \{\pm 3\}$ (kernel of $C_7$), yielding `nz_active_E = 0.0000000000` and $\rho_1 = 1$, just like $C_5^2$ (`C5^2: E2_A = 0, E2_K = 0.80000, L1_tot = 1.000`).
- **True Exponential Threshold in Lovász Conservation:** Dividing the Stage 1 identity by $\rho_d = |S|/\theta(C_7)^d$ and writing $\mu = 1_S/|S|$ gives:
  $$\sum_{\omega \in \{0,\pm 1,\pm 2\}^d \setminus \{0\}} \left(\frac{\lambda_1}{2\lambda_0}\right)^{n_1(\omega)} \left(\frac{\lambda_2}{2\lambda_0}\right)^{n_2(\omega)} |\hat{\mu}(\omega)|^2 = \frac{1 - \rho_d}{\rho_d}.$$
  For $S_1..S_5, S_{10}$, $(1-\rho_d)/\rho_d$ grows slowly (`0.1059 -> 0.1007 -> 0.1066 -> 0.1218 -> 0.0952 -> 0.1989`). Crucially, **proving $\rho_d \le 1 - c_0$ is insufficient** to beat $\theta(C_7)$: any upper bound beating $\theta(C_7)$ asymptotically must prove exponential decay $\rho_d \le e^{-\epsilon d}$, equivalently forcing $(1-\rho_d)/\rho_d = \Omega((1+\epsilon)^d)$.

---

### M1 [Track A1] — Boolean Idempotence ($1_S^2 = 1_S$) Kernel-Active Coupling
- **Mathematical Definition:** Decompose $f = 1_S = \alpha + f_{\mathcal{A}} + f_{\mathcal{K}}$ on an abelian Cayley graph $G$ on $A$ ($|A|=n$, $\alpha = |S|/n$), where $\mathcal{A} = \{\omega \neq 0 : w(\omega) > 0\}$ and $\mathcal{K} = \{\omega : w(\omega) = 0\}$. By $1_S^2 = 1_S$ and $0 \in S$, project $f^2 - f = 0$ onto $\mathcal{A}$ and evaluate $\mathbb{E}[f_{\mathcal{K}}^2 \Phi]$ against $\Phi(x) = \sum_\omega w(\omega)\chi_\omega(x) \ge 0$, which yields for $f_{\mathcal{A}}=0$: $\rho_d(1-\alpha) = 1 - 2\alpha + \alpha^2(n w_0)^d$ (giving only $\rho_d = 1 - O(w_0^d) \to 1$ as $d \to \infty$), and for general $S$, $|\mathbb{E}[f_{\mathcal{K}}^2 (\Phi - w_0^d)]| \le \|f_{\mathcal{K}}^2\|_2 \|\Phi_{\mathcal{A}}\|_2 \le \sqrt{\alpha} (\sum w(\omega)^2)^{d/2}$.
- **Anti-Spin Record:**
  - **Hypothesis:** Couple 92%–99.3% $\{\pm 3\}$-kernel Parseval mass of $1_S$ to active $\{0,\pm 1,\pm 2\}$ Lovász conservation via $1_S^2=1_S$ (either finite exact Boolean moments or asymptotic Cauchy-Schwarz on $\mathbb{E}[f_{\mathcal{K}}^2 \Phi_{\mathcal{A}}]$).
  - **Test:** Evaluated exact $d=1$ Boolean optimization and asymptotic CS growth factor $n\sqrt{w_0 \sum w^2}$ across $(C_5, C_7, C_7^c, C_7^2, C_7 \boxtimes C_7^c)$ (`stage2_upper/run_all_litmus.py`, `0.000s`).
  - **Exact Failure Reason:** Finite exact $1_S^2=1_S$ enforces integrality $\to \alpha(G)$, failing $C_5 \ge \sqrt{5}$ (`2.0 < 2.2361`) and $C_7^c > 2.1099$ (`2.0 <= 2.1099`); asymptotic CS moment relaxation yields growth factor $n\sqrt{w_0 \sum w^2} \in \{1.986, 1.846, 2.903, 3.410, 5.361\} > 1$ (exponentially slack, collapses to $\ge \theta(G)$), and $S_5, S_{10}, C_7^c$ already achieve broadband $\mathcal{K}$-cancellations with $\mathbb{E}[f_{\mathcal{K}}^3]/\alpha = 0.776$ ($S_5$) and $0.662$ ($C_7^c$ $d=2$).
  - **Pivot:** Switch to Track A2 (hypercontractive Level-$k$ + Hoffman negative-spectrum bound on $(I + \beta A_G)^{\otimes d}$).

---

### M2 [Track A2] — Bonami–Beckner Level-$k$ + Hoffman Negative-Spectrum Bound
- **Mathematical Definition:** For any regular graph $G$ on $n$ vertices and $\beta > 0$, $M_1 = I + \beta A_G$ vanishes on non-edges and equals $1$ on the diagonal, so $\langle 1_S, M_1^{\otimes d} 1_S \rangle = |S| = n^d \alpha$ for every $S \in \mathcal{I}(G^{\boxtimes d})$. Expanding in the tensor eigenbasis with $\mu_0 = 1 + \beta \deg(G)$ gives $\alpha^2 \mu_0^d + \sum_{k=1}^d \sum_{|\omega|=k} \mu(\omega) |\hat{1}_S(\omega)|^2 / n^{2d} = \alpha$. Bounding $E_k = \sum_{|\omega|=k} |\hat{1}_S(\omega)|^2 / n^{2d}$ via Diaconis–Saloff-Coste's exact $n$-point log-Sobolev hypercontractive inequality $\|T_\rho f\|_2^2 \le \|f\|_p^2 = \alpha^{2/p}$ ($p = 1 + \rho^{4/C_n}$, $C_n = \frac{2(n-1)\log(n-1)}{n-2}$) and optimizing $(\beta, p, x=k/d)$ yields a rigorous $\otimes$-tensorized upper bound on $\Theta(G)$.
- **Anti-Spin Record:**
  - **Hypothesis:** Combine Bonami–Beckner / Diaconis–Saloff-Coste Level-$k$ hypercontractivity on $\mathbb{Z}_n^d$ with Hoffman negative-eigenvalue cancellation on $(I + \beta A_G)^{\otimes d}$ to force exponential decay below $\theta(C_7)$.
  - **Test:** Optimized $(\beta, p, x=k/d)$ across $(C_5, C_7, C_7^c, C_7^2, C_7 \boxtimes C_7^c)$ (`stage2_upper/run_all_litmus.py`, `1.833s`).
  - **Exact Failure Reason:** Passes soundness (`C5=4.960661 >= 2.2361`, `C7c=6.922248 > 2.1099`, `C7^2=48.838 >= 10`, `C7xC7c=48.847 >= 7`), but fails to break $\theta(C_7)$ (`C7=6.972226 >> 3.317667`). Analytically, as $x = k/d \to 0^+$, $x \log(1/x) \gg x$, so the Level-$k$ upper bound $(r^2 e^{O(x\log(1/x))})^d$ always exceeds the negative-eigenvalue penalty $(|\mu_{\text{nz}}|/\mu_0)^{-xd}$ for any $r < 1$.
  - **Pivot:** Switch to Track B1 (Continuous-Torus $(\mathbb{R}/L\mathbb{Z})^d$ Blichfeldt / Brunn–Minkowski / Fiber-Gap bounds).

---

### M3 [Track B1] — Continuous-Torus $(\mathbb{R}/L\mathbb{Z})^d$ Blichfeldt & Fiber-Gap Bounds
- **Mathematical Definition:** For a packing $P = \bigsqcup_{x \in S} (x + [0,1)^d) \subset \mathbb{T}_L^d = (\mathbb{R}/L\mathbb{Z})^d$ ($L = 2.5$ for $C_5$, $L = 3.5$ for $C_7$, $\mathbb{T}_{3.5}^{2d}$ for $C_7^2$, discrete fiber analog $\bar{\chi}_f$ for $C_7^c, C_7 \boxtimes C_7^c$), apply Blichfeldt averaging $N \le L^d \cdot M(B)/\mathrm{Vol}(B)$ over test bodies $B$, Brunn–Minkowski halo expansion $P + [-t,t]^d$, and 1D fiber-gap / differential entropy chain rule $h(X) = \sum_{i=1}^d h(X_i | X_{<i})$.
- **Anti-Spin Record:**
  - **Hypothesis:** Continuous-torus $(\mathbb{R}/L\mathbb{Z})^d$ unit-cube packing geometry (Blichfeldt body expansion, Brunn–Minkowski halo, and 1D fiber-gap differential entropy) yields an upper bound $< \theta(C_7)$.
  - **Test:** Evaluated Box-Blichfeldt $\inf_s L \lceil s \rceil / s$, $\mathbb{R}^d$ shift-averaging $\mathbb{Z}^d$-count check on $B_2(R=1.2) \subset \mathbb{R}^4$ (`Vol=10.2328`, `mean Z^4 count=10.2095`, `max Z^4 count=16 >= Vol`), and fiber-gap bounds across the litmus suite (`0.011s`).
  - **Exact Failure Reason:** By shift-averaging $|(B - u) \cap \mathbb{Z}^d|$ over $u \in [0,1)^d$, ANY measurable body $B \subset \mathbb{R}^d$ satisfies $M(B) \ge \mathrm{Vol}(B)$, locking non-wrapping Blichfeldt at $\ge L^d$ (`3.5^d` on $\mathbb{T}_{3.5}^d > \theta(C_7)^d$); 1D fiber gaps leave $0.5/3.5$ only in $1$ of $d$ coordinates (`<= 3 * 3.5^{d-1}`), collapsing to $L = 3.500000$ asymptotically.
  - **Pivot:** Switch to Track B2 (Multi-scale continuous-torus circular discretization $C_{7m}^{(2m-1)}$ and shifted-grid clique amortization).

---

### M4 [Track B2] — Continuous-Torus Multi-Scale Grid Discretization $C_{7m}^{(2m-1)}$
- **Mathematical Definition:** Discretize $\mathbb{T}_L^d$ onto circular distance graphs $C_{2mL}^{(2m-1)}$ ($m \in \{1,2,3,5,10,20\}$, spacing $\varepsilon = \frac{1}{2m}$, edges $|i - j|_{2mL} \le 2m - 1$). Every $L_\infty$-1-separated packing in $\mathbb{T}_L^d$ maps bijectively under almost every grid shift $u \in [0, \varepsilon)^d$ to an independent set in $(C_{2mL}^{(2m-1)})^{\boxtimes d}$, allowing multi-scale Lovász / clique amortization across scales $m$.
- **Anti-Spin Record:**
  - **Hypothesis:** Discretizing $\mathbb{T}_{3.5}^d$ onto finer circular tori $C_{7m}^{(2m-1)}$ ($m=1..20$) and amortizing local clique/Lovász bounds separates continuous unit-cube packings below $\theta(C_7)$.
  - **Test:** Solved exact circulant Lovász LP on $C_{5m}^{(2m-1)}$ and $C_{7m}^{(2m-1)}$ for $m \in \{1, 2, 3, 5, 10, 20\}$ and checked $C_7^c, C_7^2, C_7 \boxtimes C_7^c$ (`0.009s`).
  - **Exact Failure Reason:** $\vartheta(C_{7m}^{(2m-1)}) = 3.3176672074$ identically for ALL $m = 1..20$ (and $\vartheta(C_{5m}^{(2m-1)}) = \sqrt{5}$ for all $m$), because $C_7$ embeds as an induced subgraph and Lovász's 5D representation extends directly to $\mathbb{T}_{3.5}$; simultaneously $C_7^c$ collapses to $2.1099162642$ ($\le 2.109916264$ kill rule) and $\bar{\chi}_f$ stays $3.5$.
  - **Pivot:** Switch to Track C1 (Hypergraph-Container / Shearer Clique-Entropy asymptotic capacity).

---

### M5 [Track C1] — Hypergraph-Container / Shearer Clique-Cover Entropy Capacity
- **Mathematical Definition:** Bound $\alpha(G^{\boxtimes d}) \le \log_2 |\mathcal{I}(G^{\boxtimes d})|$ via Shearer's entropy inequality over the maximal-clique hypergraph $\mathcal{C}_{\max}(G^{\boxtimes d})$: $\log_2 |\mathcal{I}(G^{\boxtimes d})| \le \min \{ \sum_{K} y_K \log_2(1 + |K|) : \sum_{K \ni v} y_K \ge 1,\; y_K \ge 0 \}$, plus maximal-clique container rate $\varphi_{\text{cont}}(G) = \lim_{d\to\infty} (\text{container cover size})^{1/d}$.
- **Anti-Spin Record:**
  - **Hypothesis:** Non-PSD hypergraph-container / Shearer clique-cover entropy rate on $\mathcal{I}(G^{\boxtimes d})$ yields an asymptotic upper bound $< \theta(C_7)$ while passing $C_7^c > 2.109916$.
  - **Test:** Computed exact maximal-clique LP (Bron–Kerbosch + HiGHS) and Shearer independent-set entropy bound across $(C_5, C_7, C_7^c, C_7^2, C_7 \boxtimes C_7^c)$ (`0.003s`).
  - **Exact Failure Reason:** Passes all soundness and $C_7^c > 2.109916$ gates (`C5=2.500000`, `C7c=2.333333`, `C7^2=12.250000`, `C7xC7c=8.166667`; $d=1$ Shearer $\log_2 |\mathcal{I}|$ bounds `3.9624, 5.5474, 4.6667, 28.4436, 22.9267`), but the asymptotic rate converges to $\bar{\chi}_f(C_7) = 3.500000 > \theta(C_7) = 3.317667$ because maximal cliques of $C_7^{\boxtimes d}$ are $K_2^{\boxtimes d}$.
  - **Pivot:** Switch to Track C2 (Non-PSD 3-Tensor Injective Spectral Norm $\min \|T\|_\sigma^{2/3}$ over independent triples).

---

### M6 [Track C2] — Symmetric Circulant 3-Tensor Injective Spectral Norm
- **Mathematical Definition:** Define $\varphi_{3\sigma}(G) = \min \{ \|T\|_\sigma^{2/3} : T \in \mathbb{R}^{n\times n\times n}\text{ symm. circulant},\; T_{ijk} = 1 \text{ whenever } \{i,j,k\} \in \mathcal{I}_{\le 3}(G) \}$, where $\|T\|_\sigma = \max_{\|x\|_2=\|y\|_2=\|z\|_2=1} |\langle T, x \otimes y \otimes z \rangle|$ is the non-PSD 3-tensor injective spectral norm (evaluated also under entrywise $T \ge 0$).
- **Anti-Spin Record:**
  - **Hypothesis:** Minimize the non-PSD 3-tensor injective spectral norm $\|T\|_\sigma^{2/3}$ over symmetric circulant 3-tensors satisfying $T_{ijk}=1$ on independent triples $\{i,j,k\}$.
  - **Test:** Ran cutting-plane ALS minimization on $C_5, C_7, C_7^c$ plus entrywise $T \ge 0$ check on $C_5$ and tensor-product entanglement test on Levi-Civita $\epsilon_{ijk}$ (`1.922s`).
  - **Exact Failure Reason:** **IMMEDIATE LITMUS KILL:** yields $C_5 = 2.000000 < \sqrt{5}$ (and `2.200947 < sqrt(5)` even for $T \ge 0$), $C_7^c = 2.000004 \le 2.109916$, and $C_7 \cdot C_7^c = 6.000013 < 7$. Fails $\otimes$-submultiplicativity both structurally (triple independence in $G \boxtimes H$ is not the AND of triple independence in $G$ and $H$) and norm-wise ($\|\epsilon \otimes \epsilon\|_\sigma = 1.1547 > \|\epsilon\|_\sigma^2 = 1.0$).
  - **Pivot:** Cap of 6 mechanisms reached; halt Stage 2 upper-bound search and synthesize structural barriers.

---

## 3. Structural Takeaways & Open Obstructions

1. **Complement-Product Lock ($\varphi(C_7)\varphi(C_7^c) \ge 7$):** Any $\boxtimes$-submultiplicative functional beating $\theta(C_7) \approx 3.317667$ **must** satisfy $\varphi(C_7^c) > 2.109916264$ (such as $\bar{\chi}_f(C_7^c) = 7/3$, vs. $\vartheta(C_7^c) = 2.109916$). Any functional that collapses to $\vartheta$ on $C_7^c$ (M4) or drops to $\alpha(C_7^c) = 2$ (M1 finite, M6) is structurally incapable of breaking $\theta(C_7)$.
2. **Extensive vs. Constant Lovász Slack:** Even a constant-factor Fourier stability gap ($\rho_d \le 1 - c_0$) does not move $\Theta(C_7)$ below $\theta(C_7)$; an asymptotic breakthrough via Track (A) requires proving **exponential** growth $\sum_{\omega \in \mathcal{A}} (\frac{\lambda_1}{2\lambda_0})^{n_1} (\frac{\lambda_2}{2\lambda_0})^{n_2} |\hat{\mu}(\omega)|^2 = \Omega((1+\epsilon)^d)$, which single-step $1_S^2=1_S$ Cauchy-Schwarz (M1) and Diaconis–Saloff-Coste Level-$k$ hypercontractivity (M2) fail to force.
3. **Continuous-Torus Blichfeldt & Multi-Scale Rigidity:** Any non-wrapping Blichfeldt test set $B \subset \mathbb{R}^d$ has $M(B) \ge \mathrm{Vol}(B)$ via $\mathbb{Z}^d$ shift-averaging (M3), and $m$-grid discretizations $C_{7m}^{(2m-1)}$ preserve $\vartheta = \theta(C_7)$ identically for all $m \ge 1$ (M4).

---

## 4. Reproducibility Artifacts

- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage2_upper/diag_witness_moments.py` (witness $C_5, C_7, C_7^c, C_7 \boxtimes C_7^c$ moments)
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage2_upper/check_conservation_scaling.py` (Stage 1 $\rho_d$ conservation scaling)
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage2_upper/test_m1_m2.py` (Track A1/A2 prototype)
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage2_upper/test_m3_m4_m5_m6.py` (Track B1/B2/C1 prototype)
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage2_upper/test_m5_m6_sharp.py` (Track C2 3-tensor injective norm & counterexample)
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage2_upper/run_all_litmus.py` (unified M1–M6 Day-1 litmus runner)
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage2_upper_metrics.json` (structured metrics JSON)
- `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/logs/{diag_witness_moments,check_conservation_scaling,test_m1_m2,test_m3_m4_m5_m6,test_m5_m6_sharp,run_all_litmus}.log`
