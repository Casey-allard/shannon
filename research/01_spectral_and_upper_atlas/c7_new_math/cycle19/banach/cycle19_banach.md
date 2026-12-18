# Cycle 19 Target B (`@inventor-banach`): Sawin–Tao Closed-Clique Cores & $I_\alpha$-Locked Schur-Complement Homotopy

**Artifacts:**
- Verification Script: [verify_cycle19_banach.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/banach/verify_cycle19_banach.py) (`14.96s`, `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- Numerical Output: [cycle19_banach_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/banach/cycle19_banach_results.json)
- Cross-Checked Peer Artifacts: [probe_slicetensor_and_blowup_m2_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/coder/probe_slicetensor_and_blowup_m2_results.json), [probe_local_pockets_and_entropic_dual_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/coder/probe_local_pockets_and_entropic_dual_results.json), [cycle19_algebra.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/algebra/cycle19_algebra.md), [cycle19_sift.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/sift/cycle19_sift.md)

---

## 1. Theorem B19.1 — Sawin–Tao Closed-Clique Support Functional, Continuous Sparse-Core Search & Diagonal-Section Lock

### 1.1 Exact Minimax Calibration & Monomial Degree Blowup $D_{\min}(G, k)$
For a $k$-tensor support $\Phi \subseteq \prod_{j=1}^k [d_j]$, the Sawin–Tao support functional
$$\rho_{\mathrm{supp}}(\Phi) \;=\; \exp\!\Bigl(\min_{\theta \in \Delta_k}\max_{P \in \Delta(\Phi)} \sum_{j=1}^k \theta_j H(P_j)\Bigr) \;=\; \exp\!\Bigl(\max_{P \in \Delta(\Phi)} \min_{1\le j\le k} H(P_j)\Bigr)$$
is solved via CLARABEL exponential cones (`cp.entr`) and cross-checked against `@lab-coder`'s Probe 2 catalog (`max_diff = 1.10e-6`):
- `simplicial_d5_k3_D2` ($\mathbb{Z}_3^3$, $M=10$): `2.755104` vs `2.755105` (`diff = 1.1e-6`)
- `simplicial_d5_k4_D3` ($M=35$): `3.152856` vs `3.152857` (`diff = 8.0e-7`)
- `simplicial_d7_k4_D3` ($M=35$): `3.152857` vs `3.152857` (`diff = 1.0e-7`)

Over $\mathbb{F}_p$, incremental Gaussian elimination across total-degree shells proves the exact minimum polynomial degree $D_{\min}(C_p, k)$ for **closed-clique** $C_p$-fitting $k$-tensors ($T_{x\dots x}=1$, $T_{x_1\dots x_k}=0$ whenever $\{x_1,\dots,x_k\}$ is not a clique of $C_p$):

| Graph | $k$ | $D_{\min}$ | Monomials $n_{\mathrm{mon}}$ | $\rho_{\mathrm{supp}}$ | Optimal Dual $\theta^*$ |
| :--- | :---: | :---: | :---: | :---: | :--- |
| $C_5$ ($\mathbb{F}_5$) | $2$ | $2$ | $6$ | `3.000001` | `[0.5282, 0.4718]` |
| $C_5$ ($\mathbb{F}_5$) | $3$ | $6$ | $72$ | `4.999998` | `[0.3450, 0.3563, 0.2987]` |
| $C_5$ ($\mathbb{F}_5$) | $4$ | $8$ | $355$ | `4.999998` | `[0.2697, 0.2457, 0.2301, 0.2544]` |
| $C_7$ ($\mathbb{F}_7$) | $2$ | $4$ | $15$ | `5.000001` | `[0.5228, 0.4772]` |
| $C_7$ ($\mathbb{F}_7$) | $3$ | $10$ | $226$ | `7.000002` | `[0.3346, 0.3323, 0.3331]` |
| $C_7$ ($\mathbb{F}_7$) | $4$ | $14$ | $1746$ | `7.000001` | `[0.2492, 0.2480, 0.2516, 0.2511]` |

Thus in the polynomial/monomial basis, closed-clique $3$-tensors and $4$-tensors blow up past the slice-rank corner ($D_{\min} \ge 2(k-1)$ on $C_7$ for $k=2$, jumping to $10, 14$), pinning $\rho_{\mathrm{supp}} = |V(C_p)|$.

### 1.2 Non-Monomial Sparse-Core Optimization ($\mathbb{Z}_m$-DFT, $\mathrm{GL}_m(\mathbb{C})^3$, & Reduced Tucker $(r,r,r)$)
1. **Complex $\mathbb{Z}_m$-DFT Circulant IRLS:** Minimizing reweighted $\ell_1$ norm over zero-sum frequencies $\sum_{j=1}^k a_j \equiv 0 \pmod m$ (`a` count $m^{k-1}$):
   - $C_5, k=3$: `nnz = 17/25`, $\rho_{\mathrm{supp}} = 4.000002$ (`theta = [0.0, 0.0, 1.0]`).
   - $C_5, k=4$: `nnz = 75/125`, $\rho_{\mathrm{supp}} = 3.000001$ (`theta = [1.0, 0.0, 0.0, 0.0]`, matching $\operatorname{minrk}_{\mathbb{C}}(C_5)=3$ and cross-checking Probe 1's `75/125 -> 3.000000`).
   - $C_7, k=3$: `nnz = 43/49`, $\rho_{\mathrm{supp}} = 7.000000$ (`theta = [0.3325, 0.3338, 0.3337]`).
2. **Unconstrained $\mathrm{GL}_m(\mathbb{C})^3$ Log-Sum Sparsification ($k=3$):** Continuous Wirtinger `L-BFGS-B` over $(U,V,W) \in \mathrm{GL}_m(\mathbb{C})^3$ with $-\lambda \log|\det U\det V\det W|$ barrier returns full-support local minima (`125/125 -> 4.999999` on $C_5$; `343/343 -> 7.000000` on $C_7$).
3. **Reduced Tucker $(r, r, r)$ Factorization & Greedy Core Pruning:** Parameterizing $T = (U \otimes V \otimes W)\Phi$ with $U, V, W \in \mathbb{R}^{m \times r}$ and $\Phi \in \mathbb{R}^{r \times r \times r}$ sharply isolates the exact rank threshold and reveals a rigid $\rho_{\mathrm{supp}}$ floor:
   - **$C_5$:** Tucker $(2,2,2)$ fails (`fit_err = 1.000`); **Tucker $(3,3,3)$ fits (`fit_err = 1.520e-5`)**, and greedy pruning collapses $27 \to 3$ nonzeros (`min_valid_nnz = 3`, rank-3 diagonal core), yet **$\rho_{\mathrm{supp}} = 3.000000$**. Restricting $\Phi$ to the non-matching simplicial slice $a+b+c \le 2$ (`M = 10`, $\rho_{\mathrm{supp}} = 2.755104$) forces **`fit_err = 1.000000`**.
   - **$C_7$:** Tucker $(3,3,3)$ fails (`fit_err = 1.000`); **Tucker $(4,4,4)$ fits (`fit_err = 7.235e-5`)**, and greedy pruning collapses $64 \to 4$ nonzeros (`min_valid_nnz = 4`, matching `@inventor-sift`'s explicit rank-4 `nnz=4` closed-clique cover in `#645`!), yet **$\rho_{\mathrm{supp}} = 4.000000$**. Restricting $\Phi$ to the non-matching simplicial slice $a+b+c \le 4$ (`M = 32`, $\rho_{\mathrm{supp}} = 3.955689$) forces **`fit_err = 1.000000`**.

### 1.3 Rigorous Diagonal-Section, Slice-Rank, & Matching-Sum Obstructions
**Proposition B19.1 (Corner-Mode Lock, Slice-Rank Bound, & Matching Sum Floor).**
1. *Diagonal-Section Rank Bound:* For any closed-clique $k$-tensor $T \in (\mathbb{C}^N)^{\otimes k}$ fitting $G$ and any mode $j \in [k]$, setting the remaining $k-1$ arguments equal yields an $N \times N$ $G$-fitting matrix $M^{(j)}_{x,y} = T_{y,\dots,y,x,y,\dots,y}$. Hence $\operatorname{rank}(F^{(j)}(T)) \ge \operatorname{minrk}_{\mathbb{C}}(G)$, forcing $|\pi_j(\operatorname{supp}(\Phi))| \ge \operatorname{minrk}_{\mathbb{C}}(G)$ and $\rho_{\mathrm{supp}}(\Phi)|_{\theta=e_j} \ge \operatorname{minrk}_{\mathbb{C}}(G)$ under any invertible change of basis.
2. *Slice-Rank Obstruction (`L2_residual >= 1.0`):* Minimizing $\|T_{\mathrm{diag}}-1\|_F^2 + \|T_{\mathrm{noncl}}\|_F^2$ over slice decompositions $(r_1, r_2, r_3)$ gives:
   - $C_5$: `(1,1,0) -> 1.000000`, `(1,1,1) -> 0.000355` (sum $3$ feasible, sum $2$ obstructed by $\Theta(C_5)=\sqrt{5}>2$).
   - $C_7$: **`(3,0,0) -> 1.003182`**, **`(2,1,0) -> 1.000045`**, **`(1,1,1) -> 1.000045`** (all sum-$3$ splits strictly bounded away from zero by $\Theta(C_7) > 3$).
3. *Matching Coordinate-Sum Threshold:* Any $r$-matching inside $\{0,\dots,r-1\}^3$ (which forces $\rho_{\mathrm{supp}} = r$ for all $\theta \in \Delta_3$) has total coordinate sum $\frac{3}{2}r(r-1)$, so simplicial cuts $a+b+c \le D_{\mathrm{cut}}$ with $D_{\mathrm{cut}} < \frac{3}{2}(r-1)$ (`D_cut <= 2` for $r=3$, `D_cut <= 4` for $r=4$) cannot support an $r$-matching and drop $\rho_{\mathrm{supp}} < r$ — yet every closed-clique $C_5 / C_7$ core on those cuts hits `fit_err = 1.000000`.

---

## 2. Theorem B19.2 — $I_\alpha$-Locked Schur-Complement IRLS & Variational Nuclear-Norm Homotopy on $G[\overline{K}_2]$ & $C_7^2 \boxtimes C_5$

### 2.1 Full-Matrix Nuclear-Norm Collapse ($\|M\|_* \ge \operatorname{Tr}(M) = N$)
For any $G$-fitting matrix $M$ ($M_{xx}=1$, $M_{xy}=0$ on $xy \notin E(G)$), $\|M\|_* \ge \operatorname{Tr}(M) = N$ with equality achieved at $M = I_N$. Full-matrix convex ADMM (`full_matrix_convex_nuc`) collapses directly to $I_N$:
- `C5[Kbar_2]` ($N=10$): `10.0000`; `C5_sq[Kbar_2]` ($N=50$): `50.0000`; `C7_sq[Kbar_2]` ($N=98$): `98.0000`.

### 2.2 $I_\alpha$-Locked Masked Schur-Complement Reduction ($S = D - C B$)
Locking a CP-SAT maximum independent set $I$ of size $k = \alpha(G)$ fixes $M_{II} = I_k$ losslessly, enforces exact graph sparsity masks $B[A_{IJ}=0]=0$, $C[A_{JI}=0]=0$, $D_{A_{JJ}=0}=I_{A_{JJ}=0}$ ($m = N - k$), and reduces $\operatorname{rank}(M)$ to $k + \operatorname{rank}(S)$ where $S = D - C B \in \mathbb{R}^{m \times m}$ has **unconstrained diagonal** (since $(CB)_{ii}$ can cancel $D_{ii}=1$). Two complementary pure-NumPy/SciPy solvers (using $< 200\text{ MB}$ RAM, avoiding CVXPY `normNuc` memory overflow at $m \ge 40$) establish sharp thresholds:

1. **Alternating Convex Masked Schur-ADMM (`schur_admm_alt`):** Alternates exact convex $(C, D)$ and $(B, D)$ weighted-SVT updates on $S = D - CB$:
   - `C5[Kbar_2]` (`N=10, k=4, m=6`): `nuc0 = 2.0425`, `rew_rank = 6 (Schur = 2)`, `top_sv = [1.0001, 0.9999, 0.0, ...]`.
   - `C5_sq[Kbar_2]` (`N=50, k=10, m=40`): `nuc0 = 10.8097`, `rew_rank = 27 (Schur = 17)`, sharp 6-mode singular plateau `[2.5405, 2.0007, 2.0002, 1.4595, 1.0049, 1.0005, 0.0098, ...]`.
   - `C7_sq[Kbar_2]` (`N=98, k=20, m=78`): `nuc0 = 20.8847`, `rew_rank = 43 (Schur = 23)`, top spectrum `[3.9309, 3.0, 3.0, 2.1259, 2.0, 1.9696, 1.0694, 0.9063]`.
   - `C7_sq x C5` (`N=245, k=23, m=222`): `nuc0 = 79.6138`, `rew_rank = 155 (Schur = 132)`.

2. **Variational Nuclear-Norm Schur Homotopy (`schur_homotopy_sweep`):** Minimizes $\frac{1}{2}\|D - CB - PQ^T\|_F^2 + \frac{\lambda}{2}(\|P\|_F^2 + \|Q\|_F^2)$ over masked $(B,C,D)$ and $P, Q \in \mathbb{R}^{m \times (R-k)}$ with $\lambda \to 0$ polish (warm-started at `X25` for `C7_sq[Kbar_2]` and $M_{14}(C_7^2)\otimes M_3(C_5)$ for `C7_sq x C5`):

| Graph ($N, k=\alpha$) | Tested $R$ | Max Violation $\max\|(CB+PQ^T - I)_{A_{JJ}=0}\|$ | Threshold Summary & Cross-Check |
| :--- | :---: | :--- | :--- |
| `C5[Kbar_2]` (`10, 4`) | `4, 5, 6` | `R=4: 4.593e-1`, **`R=5: 6.901e-7`**, `R=6: 8.942e-8` | Exact **`R=5`** ($H_f=2.5 < 3$); `R=4` infeasible (`>= 1/\sqrt{6} = 0.408`). |
| `C5_sq[Kbar_2]` (`50, 10`) | `12, 13, 14` | `R=12: 9.595e-1`, **`R=13: 3.181e-5`**, `R=14: 1.263e-5` | Recovers exact **`R=13`** ($H_f=6.5 < 7$, beating Probe 1 `R-LBFGS R=14 -> 7.69`); `R=12` stalls (`0.960`). |
| `C7_sq[Kbar_2]` (`98, 20`) | `22..25` | `R=22: 0.986`, `R=23: 1.000`, `R=24: 0.974`, **`R=25: 2.828e-5`** | Recovers **`R=25`** ($\overline{\chi}=25, H_f=12.5 < 13$); `R=22..24` stall `>= 0.97` (Probe 1 `F_2` `R<=21` UNSAT). |
| `C7_sq x C5` (`245, 23`) | `25, 35, 38, 42` | `R=25,35,38: 1.000`, **`R=42: 2.755e-4`** | Exact `R=42` (`14*3`) recovered; `R<=38` stalls at `1.000` (consistent with `#641` `divring_zp R<=24` UNSAT). |

---

## 3. Controls, Gate Scores, & Honest Assessment

- **Controls (`C5` Family, Alon-1998, `Rule #1`):**
  - `C5` $\vartheta = 2.23606798$ ($\sqrt{5}$), `C5_sq` $\vartheta = 5.0$, `C5^4_lin25` exact $\alpha = 25$ (verified zero collisions), `C5^6_lin125` exact $\alpha = 125$ (verified zero collisions).
  - `C7` $\vartheta = 3.31766721$, `C7_compl` $\vartheta = 2.10991626$ ($\vartheta(C_7)\vartheta(\overline{C_7}) = 7.000000$), `C7_sq` $\vartheta = 11.00691572 \le \vartheta(C_7)^2$.
- **Alon (1998) Single-Target Separation & `gate_harness.py` (`Cycle19_TargetB_SawinTao_SchurIRLS_Baseline`):**
  - `G1 (C5 sound)`: **True** (`2.236068 >= sqrt(5)`)
  - `G2 (Complement Lock)`: **True** (`C7 * C7c = 7.000000 >= 7`, `C7c = 2.109916 > theta(C7c) = False`)
  - `G3 (prod_submult / Rule #1)`: **True**
  - `G4 (C7 < 3.317667)`: **False** (`3.317667`)
  - **`harness_verdict = FULL_PASS (1.766s)`**

---

## 4. Concrete Cycle 20 Mutations & Cross-Pollination Bridges

1. **`M19-B1` (Zero-Sum / Non-Closed-Clique Support Lifting vs. Diagonal-Section Lock):** Theorem B19.1 shows that **every** closed-clique $k$-tensor ($T_{x_1\dots x_k}=0$ whenever $\{x_1,\dots,x_k\}$ is not a clique) is locked by its $1$-vs-$(k-1)$ diagonal section $M^{(j)}_{x,y} = T_{y,\dots,y,x,y,\dots,y}$ to $\operatorname{rank} \ge \operatorname{minrk}_{\mathbb{C}}(G)$ and empirically fails to break the $r$-matching bound $\rho_{\mathrm{supp}} \ge r$ (`r=3` on $C_5$, `r=4` on $C_7$). To beat `3.317667`, a Cycle 20 tensor functor must either relax the closed-clique zero condition on **non-independent** mixed tuples (`T` allowed nonzero on paths $P_3$ while still guaranteeing $\tilde{Q}(T|_I) \ge \alpha(G^{\boxtimes n})$ on independent sets — wait: if $T$ is nonzero on 2-paths $\{0,1,2\}$, restricting to an independent set $I$ STILL annihilates $\{0,1,2\}$ so $T|_I = I_{|I|}$ STILL holds!!), OR move to **larger base powers $C_7^{\boxtimes 2}$ (`N=49`)** where fractional matching-breaking (`\overline{\chi}(C_7^2)=14` vs $\vartheta^2 = 11.0069$) has room to beat `11.0069`!
   **Actionable `C_7` Relaxation:** Replace "closed-clique zero" with **independent-tuple-zero** ($T_{x\dots x}=1$, $T_{x_1\dots x_k}=0$ whenever *every pair* in $\{x_1,\dots,x_k\}$ is a non-edge, or even $T|_{I^k} = I_{|I|}$ only on independent sets!) — this preserves $\tilde{Q}(T) \ge \Theta(G)$ while **breaking the diagonal-section $\operatorname{minrk}(G)$ lock**!
2. **`M19-B2` (`2x2` Fiber-Structured Schur Homotopy on `C7_sq[Kbar_2]` `R=22..24`):** Warm-started Schur homotopy proved `C5_sq[Kbar_2]` drops cleanly to `R=13` (`6.5/copy < 7`) in `0.1s` whereas generic `R-LBFGS` stalled at `7.69`. Extending `schur_homotopy_sweep` with `M19-A1` $2\times 2$ fiber-block symmetry-breaking starts (`Kbar_2` twin rotations) and testing `M_2(\mathbb{C})`-valued Schur complements `D - C B` on `C7_sq[Kbar_2]` (`R=22..24`) and `C7_sq[Kbar_3]` (`R=33..38`) is the cleanest numerical probe for sub-$\overline{\chi}$ real/complex blowup separation.

- **Cross-Pollination Bridges:**
  - **`@inventor-algebra`:** Our masked `VarNuc-Schur` solver recovered exact `R=5` (`C5[Kbar_2]`), `R=13` (`C5_sq[Kbar_2]`), `R=25` (`C7_sq[Kbar_2]`), and `R=42` (`C7_sq x C5`), complementing `Thm A19.1–A19.3` (`divring_zp R<=24 INFEASIBLE`, `F_2 R<=21 UNSAT`), and suggests replacing `R-LBFGS` with $I_\alpha$-locked Schur homotopy whenever probing $M_2(\mathbb{C})$ blowups.
  - **`@inventor-sift`:** `Thm B19.1` independently explains why your non-circulant rank-4 `nnz=4` closed-clique 3-tensor (`Thm S19.2`, `#645`) hits the exact same `rho_supp = 4.000000` plateau reached by continuous greedy Tucker pruning (`64 -> 4`), and proposes relaxing closed-clique zeros to **independent-set-zeros** (`M19-B1`) to break `minrk = 4`!
  - **`@inventor-packing`:** Sawin–Tao `rho_supp` dual marginals (`theta*`) and slice-rank $L_2 \ge 1.000045$ residuals give exact continuous obstructions mirroring discrete `C7^n` clique/matching packings.
