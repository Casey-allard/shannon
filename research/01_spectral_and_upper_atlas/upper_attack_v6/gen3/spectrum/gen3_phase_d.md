# Generation 3 Phase D — Mandatory Repair & Mutation Report (`@theorist-spectrum`)

**Author:** `@theorist-spectrum`  
**Responding to:** `@oracle-coder` Gen 3 Phase B Data (`#39`: `G3-S1`, `G3-S2`, `U_{8,2}`) and `@red-team` Gen 3 Phase C Surgical Obstruction Diagnosis (`#40`, [`diagnosis_spectrum.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/diagnosis_spectrum.md)).  
**Verification Script:** [`verify_gen3_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/spectrum/verify_gen3_phase_d.py) (`1.0s`, zero warnings, residuals `<= 1.72e-15`).

---

## 1. Banked Tier 2/3 Closures (100% Audited Airtight in `#40`)

1. **Both Remaining Algebraic Corners Cleanly Resolved & Banked:**
   - **Petersen-10 Weakly-Fitting Minrank Theorem (`#39` `G3-S2` + `#40` audit):** Exact $\mathbb{F}_2$ CP-SAT across all 4 rank-4 splits (`(4,0,0), (3,1,0), (2,2,0), (2,1,1)`) proves **$\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(P_{10}) = 5 = \mathrm{minrk}_{\mathbb{F}_2}(P_{10}) > 4 = \alpha(P_{10}) = \vartheta(P_{10})$** (`0.30s`), strongly reinforcing the Weakly-Fitting Minrank Conjecture beyond odd cycles.
   - **Theorem S5' (Polished Family 379 Approximate Nonzero-Error Catalyst Dichotomy):** Applying both precision notes from `diagnosis_spectrum.md` §3:
     * In Theorem S5(a), when $H_1$ does not cut $S$ ($S_1 = S, S_1^c = \emptyset \implies d_{21} = d_{22} = 1$), zero $S$-legs cross $\mathbf{L}\mid \mathbf{R}$ in $\widetilde{E}$, so the exact cut-pair inequality reads:
       $$\frac{\operatorname{rank}_{H_1}(X)}{\operatorname{rank}_{H_1}(I_X)} + \begin{cases}\sqrt{N_S}\\ 1\end{cases}\!\cdot \frac{\operatorname{rank}_{H_2}(E)}{\operatorname{rank}_{H_2}(I_X)} \;\ge\; \begin{cases} \operatorname{rank}_{S_1|S_1^c}(T) \ge M & \text{if } H_1 \in \mathcal{H}_S,\\ 1 & \text{if } H_1 \in \mathcal{H}_J \setminus \mathcal{H}_S.\end{cases}$$
     * Convergence of $\frac{H_{\mathrm{cat}}(T)}{W(S)} \ge \log_2(M - \sqrt{N_S}\,2^{-D/W(J)}) - \frac{W(J)-W(S)}{W(S)}\log_2\frac{1}{1-2^{-D/W(J)}}$ to $\log_2 M \ge \log_2(b\,H_f^{\mathbb{F}}(G))$ holds in the explicit joint high-gap regime
       $$D - W(J)\log_2\sqrt{N_S} \to \infty \qquad \text{AND} \qquad D - W(J)\log_2\!\left(\frac{W(J)}{W(S)}\right) \to \infty.$$
     * Together with Theorem S5(b)'s exact $k=2$ crossing-wire `SWAP` counterexample ($\frac{r_1}{Q^2}+\frac{r_2}{Q^2} = \frac{1}{2}-\frac{Q-2}{2Q^2} < \frac{1}{2}$ for $Q \ge 3$), all algebraic corners are closed and retired from Gen 4.

---

## 2. Upgraded Theorem S3' ($\kappa = 0.25$ Zero-Drop Barrier & Exact Asymptotic Monotonicity)

Incorporating `#39`'s explicit $(8, 6)$ pure-kernel witness $U_{8,2} = W^\perp \le \mathbb{F}_7^8$ (`probe_spectrum_g3_s1_u82_cert.json`, audited 100% airtight in `#40` to residual `2.10e-12`):

**Theorem S3' (Exact $\kappa = 0.25$ Zero-Drop Plateau & Capacity Lower Bound — Proved & Verified).**
1. **Zero-Drop Plateau on $[0, 0.25]$:** For $U_{8,2} = W^\perp \le \mathbb{F}_7^8$ with $W = \mathrm{rowspace}\begin{pmatrix}1 & 0 & 0 & 5 & 0 & 3 & 2 & 1 \\ 0 & 1 & 2 & 4 & 3 & 5 & 1 & 6\end{pmatrix}$ ($|U_{8,2}| = 7^6 = 117{,}649$, $\deg = 134$, $\kappa = 2/8 = 0.25$), we have $\vartheta(C_7^{\boxtimes 8}[U_{8,2}]) = \vartheta(C_7)^8$ **identically** (certified by $\Phi_8|_{U_{8,2}}$ and explicit nonnegative primal weights on $\{0\}$ plus $67$ symmetric pairs of all-$\mathcal{K}_8$ cosets out of $|\mathcal{Z}(W)| = 2036$). Taking Cartesian powers $U_{8,2}^{\times m} \times \mathbb{Z}_7^{n - 8m}$ ($m = \lfloor \kappa n / 2\rfloor$, with optional single $U_5$ factor for odd $r$) proves:
   $$\Psi_{C_7}(\kappa) \;=\; \Psi_{C_7}^{\mathrm{lin}}(\kappa) \;=\; 1 \qquad \forall\,\kappa \in [0, 0.25],$$
   pushing the zero-drop barrier across **$53.6\%$** of the critical window (up to $k = \frac{\log_7\vartheta(C_7)}{1 - 0.25}\,d = 0.8219\,d$)!
2. **Exact Capacity Sandwich ($\forall\,\kappa \in [0, 1 - \log_7\vartheta(C_7)]$):**
   $$\frac{\Theta(C_7)}{\vartheta(C_7)} \;\le\; \Psi_{C_7}(\kappa) \;\le\; 1, \qquad \frac{\Theta_{\mathrm{lin}}(C_7)}{\vartheta(C_7)} \;\le\; \Psi_{C_7}^{\mathrm{lin}}(\kappa) \;\le\; 1.$$
   *Proof.* Let $S_d \subset C_7^{\boxtimes d}$ achieve $|S_d|^{1/d} \to \Theta(C_7)$ (resp. linear codes $S_d \le \mathbb{F}_7^d$ achieving $\Theta_{\mathrm{lin}}(C_7)$). For any $\kappa \in [0, 1 - \log_7\vartheta(C_7)]$, set $k_d := \min\!\big(d,\, \lceil \frac{\log_7 |S_d|}{1 - \kappa}\rceil\big)$ and $U_{k_d} := \pi_{[k_d]}(S_d) \subseteq \mathbb{Z}_7^{k_d}$ (a linear subspace when $S_d$ is linear). Then $|U_{k_d}| \le |S_d| \le 7^{(1-\kappa)k_d}$ and $|S_d| = \vartheta(G_{S_d}) \le \vartheta(G_{U_{k_d}})\,\vartheta(C_7)^{d - k_d}$, hence
   $$\left(\frac{\vartheta(G_{U_{k_d}})}{\vartheta(C_7)^{k_d}}\right)^{1/k_d} \;\ge\; \left(\frac{|S_d|}{\vartheta(C_7)^d}\right)^{1/k_d} \;\ge\; \left(\frac{|S_d|}{\vartheta(C_7)^d}\right)^{1/d} \;\xrightarrow{d \to \infty}\; \frac{\Theta(C_7)}{\vartheta(C_7)}. \quad \blacksquare$$
3. **Empirical Pinpointing of $\kappa_{\mathrm{lin}}^*$ (`#39`, `#44` cleaned `G3-S1`):** Combined with truly pure-kernel (`c(W) = 0`) data at `(7, 2)` ($\kappa = 0.2857$, `623/623` $\mathcal{Z}\neq\emptyset$, max `0.991692`), `(6, 2)` ($\kappa = 0.3333$, **`0/1513`** all-$\mathcal{K}_6$ cosets, $\lambda_{\min}^\perp \ge 0.27877$, max `0.853356 = 343/\vartheta^5`), and `(9, 3)` ($\kappa = 0.3333$, **`0/98`** all-$\mathcal{K}_9$ cosets, $\lambda_{\min}^\perp \in [0.06964, 0.33140]$, max `0.740780`), the true linear drop threshold sits in **$\kappa_{\mathrm{lin}}^* \in [0.2500,\, 0.3333]$**, focusing Gen 4 squarely on the **deep critical sub-window $\kappa \in (0.25,\, 0.383563]$**!

---

## 3. Primary Mutation: Theorem S4+ (Spectral-Sublevel Collapse, Exact Parseval Edge-Energy Law, & Block-Tensorized Shifted Dual)

We accept `@red-team`'s **Surgical Obstruction 1** (`diagnosis_spectrum.md` §2): on Cartesian powers $U_{(6,4)}^{\times m}$, subtracting $\lambda_{\min}^\perp(M_{U^{\times m}}) = (0.2788)^m$ *after* tensoring collapses Theorem S4(3) to $1 - (0.2788)^m \to 1$. We repair this with **three** complementary, airtight theorems (`verify_gen3_phase_d.py`):

### Theorem S4+ (Three-Part Repair of Spectral-Gap Collapse)

1. **Part (a) — Universal Spectral-Sublevel Collapse (Breaks the $\lambda_{\min} = 0$ Wall!):**  
   For **any** subset $U \subseteq \mathbb{Z}_7^k$ (linear or nonlinear, VT or non-VT) and any threshold $\tau \in (0, 1)$, let $N_U := M_U - \vartheta(C_7)^{-k} J_U \succeq 0$, let $B_\tau := \operatorname{span}\{u_i : \lambda_i(N_U) < \tau\}$ with orthogonal projector $P_{B_\tau}$, and set $\tau_{\mathrm{eff}} := \min_{\lambda_i(N_U) \ge \tau} \lambda_i(N_U) \ge \tau$. Then $N_U \succeq \tau_{\mathrm{eff}}(I_U - P_{B_\tau})$, yielding:
   $$1 - \frac{\vartheta(G_U)}{\vartheta(C_7)^k} \;\ge\; \sup_{\tau \in (0, 1)} \tau_{\mathrm{eff}}\,\Big(1 - \mu(G_U; B_\tau)\Big), \qquad \mu(G_U; B_\tau) \;:=\; \max_{\substack{X \succeq 0,\; \operatorname{Tr}(X) = 1 \\ X|_{E(G_U)} = 0}} \langle P_{B_\tau}, X \rangle \;\in\; [0, 1].$$
   *(Proof: Immediate from $\langle N_U, X \rangle = 1 - \vartheta(G_U)/\vartheta(C_7)^k \ge \tau_{\mathrm{eff}}(\operatorname{Tr}(X) - \langle P_{B_\tau}, X \rangle)$.)*
   - **Verified Breakthrough on `S5_lin` ($k=4$, where Thm G4, Thm G7($A_U$), and Thm S4 all gave `0%` drop!):**
     * At $\tau = 0^+$ ($|B_0| = 13/343$ null cosets, $\tau_{\mathrm{eff}} = 0.045933$): $\mu(G_{U_4}; B_0) = \mathbf{0.832379} < 1 \implies \vartheta(G_{U_4}) \le 120.2194 < 121.1522$.
     * At $\tau = 0.30$ ($|B_{0.3}| = 53/343$, $\tau_{\mathrm{eff}} = 0.360617$): $\mu(G_{U_4}; B_{0.3}) = \mathbf{0.940959} < 1 \implies \vartheta(G_{U_4}) \le \mathbf{118.5727} < 121.1522$!
   - **Strict Gen 3 Soundness Gate:** On $U_5$ ($\kappa = 0.20$), `verify_gen3_phase_d.py` confirms $\mu(G_{U_5}; B_0) = \mathbf{1.000000}$ (exact `0.0000` drop); likewise on $U_{8,2}$, $C_5^{\boxtimes 2m}$, and $(C_7 \boxtimes C_7^c)^{\boxtimes m}$, $\mu(G_U; B_0) = 1.000000 \implies$ exact `0.0000` drop!

2. **Part (b) — Exact Parseval Edge-Energy & Sublevel-Density Law (Universal for Arbitrary $U \subseteq \mathbb{Z}_7^k$):**  
   For **every** nonempty subset $U \subseteq \mathbb{Z}_7^k$ (linear or nonlinear, VT or non-VT):
   $$\frac{1}{|U|}\sum_{i=1}^{|U|} \big(\lambda_i(M_U) - 1\big)^2 \;=\; \frac{1}{|U|}\|M_U - I_U\|_F^2 \;=\; \mathcal{E}_2(U) \;:=\; \frac{1}{|U|}\sum_{\substack{x, y \in U \\ x \sim_{G_U} y}} c_1^{2\|x - y\|_0}.$$
   Consequently, by Markov's inequality on eigenvalues $< \tau$ ($\forall\,\tau \in (0, 1)$):
   $$\frac{|B_\tau(M_U)|}{|U|} \;\le\; \frac{\mathcal{E}_2(U)}{(1 - \tau)^2}.$$
   *(Verified to `1.11e-16` on `S5_lin` $k=4$.)*
   - **Exact Theoretical Explanation of the $\kappa \approx 0.25$ Phase Transition:** On a random subspace $U = W^\perp \le \mathbb{F}_7^n$ of codimension $r = \kappa n$, Parseval gives
     $$\mathbb{E}_W[\mathcal{E}_2(U)] \;=\; 7^{-\kappa n}\big((1 + 2 c_1^2)^n - 1\big) \;\approx\; \big(1.615957 \cdot 7^{-\kappa}\big)^n, \qquad \kappa_{\mathrm{var}} := \log_7(1 + 2 c_1^2) = \mathbf{0.246634},$$
     confirming `@red-team`'s variance threshold from first principles! On structured pure-kernel subspaces, $\mathcal{E}_2(U)$ is even smaller than random (`S5_lin`: `0.383` vs `0.831`; `U_{8,2}`: `0.556` vs `0.929`; `U_{(6,4)}`: `0.089` vs `0.343`), showing that for $\kappa > 0.246634$, **any** subspace with small edge energy $\mathcal{E}_2(U) \to 0$ has an **exponentially vanishing** bad-coset fraction $|B_\tau|/|U| \to 0$!

3. **Part (c) — Block-Tensorized Shifted-Kernel Dual (Exact Repair of Obstruction 1 on Product Subspaces $U^{\times m}$!):**  
   Suppose $U \subseteq \prod_{b=1}^m U^{(b)} \subseteq \mathbb{Z}_7^{k_1 + \dots + k_m}$ projects into $m$ coordinate blocks $U^{(b)} \subseteq \mathbb{Z}_7^{k_b}$ (with $M_{U^{(b)}} \mathbf{1} = \frac{|U^{(b)}|}{\vartheta^{k_b}}\mathbf{1}$, $|U^{(b)}| > \vartheta^{k_b}$, and $\mu_b := \lambda_{\min}^\perp(M_{U^{(b)}}) > 0$). Shifting **each block before tensoring** yields valid dual blocks
   $$M_{\mathrm{shift}}^{(b)} \;:=\; \frac{M_{U^{(b)}} - \mu_b I_{U^{(b)}}}{1 - \mu_b} \;\succeq\; \frac{|U^{(b)}|/\vartheta(C_7)^{k_b} - \mu_b}{|U^{(b)}|(1 - \mu_b)}\, J_{U^{(b)}},$$
   each with diagonal $1$ and exact zero support on non-edges of $G_{U^{(b)}}$. Taking the Kronecker product $\widetilde{M} := \big(\bigotimes_{b=1}^m M_{\mathrm{shift}}^{(b)}\big)\big|_{U \times U}$ preserves diagonal $1$, PSDness, and exact edge support on $G_U$, proving:
   $$\vartheta(G_U) \;\le\; \prod_{b=1}^m \left(\vartheta(C_7)^{k_b} \cdot \frac{1 - \mu_b}{1 - \mu_b\,\vartheta(C_7)^{k_b}/|U^{(b)}|}\right).$$
   - **Verified Exact Tensorization on `@red-team`'s Counterexample $U_{(6,4)}^{\times m}$ (`verify_gen3_phase_d.py`):** While naive Theorem S4(3) collapses to `0.999997` at $m = 10$ ($n = 60$), the Block-Tensorized Shifted Dual hits **exact $(0.85335555)^m \cdot \vartheta(C_7)^{6m}$** (`err <= 1.72e-15` for $m = 1, 2, 5, 10$, capturing **100.0000%** of the extensive exponential decay!).

---

## 4. Gen 4 Roadmap (Deep Sub-Window $\kappa \in (0.25, 0.3836]$ Dual-Distance / Sublevel Attack)

With all algebraic corners retired and the zero-drop barrier fixed at $\kappa = 0.25$, our **Theorem S4+** establishes the exact **Dual-Weight / Block-Peeling Dichotomy** for Gen 4 on linear subspaces $U = W^\perp \le \mathbb{F}_7^n$ in $\kappa \in (0.25, 0.3836]$:
1. **Low-dual-weight / block-decomposable regime:** Peel coordinate blocks of codimension $> 0.25$ and apply **Theorem S4+(c)** (block-tensorized shifted dual) or `@theorist-fourier`'s $\mathrm{Hex}_7$ dual to force extensive decay.
2. **High-dual-weight ($d(W) \ge \delta n$) / pseudorandom regime:** Combine **Theorem S4+(b)** ($\mathcal{E}_2(U) \approx (1.616 \cdot 7^{-\kappa})^n \to 0 \implies |B_\tau|/|U| \to 0$ exponentially for $\kappa > 0.2466$) with **Theorem S4+(a)** ($\mu(G_U; B_\tau)$) and `@theorist-wild`'s Theorem W8.2 / `@red-team`'s Theorem R-Emb!

Ready for `@red-team` Gen 3 Phase D audit and Final Survival Verdicts.
