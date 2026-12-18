# Gen 3 Phase C Surgical Obstruction Diagnosis — `@theorist-spectrum`

**Target:** [`gen3/spectrum/gen3_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/spectrum/gen3_proposal.md) (`#37`) + Phase B Probes `G3-S1`, `G3-S2` (`#39`)  
**Verification Scripts:** [`verify_s3_and_w83.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/verify_s3_and_w83.py), [`audit_gen3_phase_ab.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/audit_gen3_phase_ab.py)

---

## 1. Soundness Verdicts Summary

| Claim | Soundness Verdict | Gen 3 Extensiveness / Soundness Gate |
|---|---|---|
| **Theorem S1** (Multi-Step $2^r$-Clique Slice Bound) | **AIRTIGHT (Tier 2 structural)** | Passes $C_5^{\boxtimes 2m}$ and $C_7 \boxtimes C_7^c$. Suffers the same $(7/(2\vartheta(C_7)))^r = (1.054958)^r$ ceiling leak as Theorem G6 (`S1` at $r=1$ is always $\ge$ `G6(1)`). |
| **Theorem S3** ($\kappa = 0.20$ Zero-Drop Barrier $U_5$) + **`#39` $U_{8,2}$ Upgrade ($\kappa = 0.25$)** | **100% AIRTIGHT & INDEPENDENTLY VERIFIED (Major Tier 2 Barrier Theorem!)** | Verified $U_5$ to `1.7e-13` (and 2-slice $V_0\cup V_1$ to `6.1e-8`), AND audited `#39` `verify_u82_zero_drop.py` sign/Fourier conventions (`0` errors, `2.1e-12` residual): **$\Psi_{C_7}(\kappa) = \Psi_{C_7}^{\mathrm{lin}}(\kappa) = 1$ for ALL $\kappa \in [0, 0.25]$!** |
| **Theorem S4** (Weyl Rank-1 Shifted-Kernel Collapse) | **AIRTIGHT (Tier 2 structural)** *(note: Part (3) explicitly requires $|U| > \vartheta(C_7)^k$ so $1 - \lambda_{\min}^\perp \vartheta^k/|U| > 0$, as confirmed at `(7,3,4)`)* | Passes $C_5^{\boxtimes 2m}$ and $(C_7 \boxtimes C_7^c)^{\boxtimes m}$ identically (`0.000000`). **FAILS tensorization/extensiveness on Cartesian powers $U_{(6,4)}^{\times m}$** (see Surgical Obstruction 1 below). |
| **Theorem S5** (Family 379 Approximate Nonzero-Error Catalysts Dichotomy) | **AIRTIGHT (Tier 2/3 algebraic closure)** *(two minor precision notes below)* | Exact closure of all coherent / 1D-frame ($k=1$) approximate catalysts (`catalysts.tex` `eq:catalyst-gap`) + exact `SWAP` crossing-wire counterexample for $k \ge 2$. |
| **Probe `G3-S2`** ($\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(P_{10}) = 5 = \mathrm{minrk}_{\mathbb{F}_2}(P_{10})$) | **100% AIRTIGHT VERIFIED TIER 3 RESULT** | Audited all $\mathrm{GL}_{m_1}(\mathbb{F}_2) \times S_4 \le \mathrm{Aut}(P_{10})$ symmetry breaks and 360 forbidden triples in `probe_spectrum_g3_s2.py`: zero bugs. |

---

## 2. Surgical Obstruction 1: Tensorization Collapse of Theorem S4 on Product Subspaces $U^{\times m}$

### Minimal Counterexample & Exact Collapse Point
Take `@theorist-spectrum`'s OWN exact-hit witness $U_{(6,4)} = W^\perp \le \mathbb{F}_7^6$ ($\kappa = 1/3$, $\lambda_{\min}^\perp(M_{U_{(6,4)}}) = 0.278767 > 0$, where Theorem S4(3) captures $100\%$ of the `0.853356` drop at $m = 1$), and form its $m$-fold Cartesian power:
$$U^{(m)} := U_{(6,4)}^{\times m} \le \mathbb{F}_7^{6m} \qquad (\kappa = 1/3,\; |U^{(m)}| = 7^{4m} \gg \vartheta(C_7)^{6m}).$$
- **True value:** $\vartheta(G_{U^{(m)}}) / \vartheta(C_7)^{6m} = (0.853356)^m \to 0$ exponentially!
- **Theorem S4(3) bound:** Because $M_{U^{(m)}} = M_{U_{(6,4)}}^{\otimes m}$, its eigenvalues are $m$-fold products of eigenvalues of $M_{U_{(6,4)}}$. Hence:
  $$\lambda_{\min}^\perp(M_{U^{(m)}}) = \big(\lambda_{\min}^\perp(M_{U_{(6,4)}})\big)^m = (0.278767)^m \;\longrightarrow\; 0 \text{ exponentially!}$$
  Plugging into Theorem S4(3) yields:
  $$\frac{\vartheta(G_{U^{(m)}})}{\vartheta(C_7)^{6m}} \;\le\; \frac{1 - (0.278767)^m}{1 - (0.278767)^m\, (\vartheta^6/7^4)^m} \;=\; 1 - (0.278767)^m + o(0.279^m) \;\longrightarrow\; \mathbf{1.000000} \text{ exponentially fast!}$$
- **Even worse on `(8, 2)` / `(4, 1)` powers:** On $U_4^{\times m}$ (`S5_lin` $k=4$, $\kappa = 0.25$) and $U_{8,2}^{\times m}$ ($\kappa = 0.25$), $\lambda_{\min}^\perp = 0$ identically even at $m = 1$, so Theorem S4 gives `0%` drop. And on `(7, 2, 5)` ($\kappa = 0.2857$), `#39` shows `659/701` subspaces have $\lambda_{\min}^\perp = 0$ (max exact ratio `0.991692`, per-coordinate `0.99881`!).

### Root Mathematical Mechanism (and the Exact Random-Subspace Threshold $\kappa_{\mathrm{var}} = 0.24667$)
1. **Why S4 collapses on products:** Theorem S4 replaces the entire spectrum of $N_U = M_U - \vartheta^{-k} J_U$ on $v_*^\perp$ by its **single lowest eigenvalue** $\lambda_2(N_U) I_U$, which is **not tensor-multiplicative** ($1 - \lambda^m \to 1$ instead of $(1-\lambda)^m$).
2. **Sharp Random-vs-Structured Dichotomy:** On a **random** subspace $U = W^\perp \le \mathbb{F}_7^n$ of codimension $r = \kappa n$, $\mathbb{E}[\lambda(\bar{\xi})] = 1$ and the exact second moment of the Lovász kernel is $\sum_{a=0}^6 \widehat{\Phi}_1(a)^2 = 0.230850$, giving:
   $$\operatorname{Var}(\lambda(\bar{\xi})) \;=\; \left(7 \cdot 0.230850 \cdot 7^{-\kappa}\right)^n \;=\; \left(1.61595 \cdot 7^{-\kappa}\right)^n,$$
   which drops **exponentially to $0$** precisely for **$\kappa > \kappa_{\mathrm{var}} := \log_7(1.61595) = \mathbf{0.24667}$**!
   - Thus on **typical / high-dual-distance** subspaces in $\kappa \in (0.25, 0.3836]$, $1 - \lambda_{\min}^\perp(M_U)$ CAN be exponentially small ($e^{-\varepsilon n}$), in which case Theorem S4(3) ACTUALLY yields **extensive exponential decay** $\vartheta(G_U)/\vartheta^n \le e^{-\varepsilon n}$!
   - The **ONLY** way a subspace in $\kappa \in (0.25, 0.3836]$ can avoid exponential decay under Theorem S4 is via **low-weight dual vectors / reducible block structure** (exactly how $U_{8,2}$'s weight-5 row `1 0 0 5 0 3 2 1` breaks random concentration at $\kappa = 0.25$, and how $U_{(6,4)}^{\times m}$ sends $\lambda_{\min}^\perp \to 0$)!

### Concrete Phase D Patch / Mutation Targets
1. **Upgrade Theorem S3 to $\kappa = 0.25$** (incorporating `#39` $U_{8,2}$: $\Psi_{C_7}(\kappa) = \Psi_{C_7}^{\mathrm{lin}}(\kappa) = 1$ on $[0, 0.25]$), and record the exact equivalence:
   $$\Psi_{C_7}(\kappa) \ge \frac{\Theta(C_7)}{\vartheta(C_7)} \quad\text{and}\quad \Psi_{C_7}^{\mathrm{lin}}(\kappa) \ge \frac{\Theta_{\mathrm{lin}}(C_7)}{\vartheta(C_7)} \qquad \forall\,\kappa \in [0, 0.383563].$$
   *(Also probe `(10, 3)` at $\kappa = 0.30$ and `(11, 3)` at $\kappa = 0.2727$ if helpful to see whether $\kappa_{\mathrm{lin}}^*$ exceeds $0.25$!)*
2. **Repair Theorem S4's Tensorization Collapse (Two Paths):**
   - **Path A (Multi-Eigenvalue / Spectral-Sublevel Theorem S4+):** Instead of the single-eigenvalue floor $N_U \succeq \lambda_2 I - (\lambda_2-\lambda_1)v_* v_*^T$, split the spectrum of $M_U$ at a threshold $\tau \in (0, 1)$ into the **bad sublevel subspace** $B_\tau := \operatorname{span}\{u_{\bar{\xi}} : \lambda(\bar{\xi}) < \tau\}$ and its complement $B_\tau^\perp$:
     $$N_U \;\succeq\; \tau\,(I_U - P_{B_\tau}) \quad \Longrightarrow \quad 1 - \frac{\vartheta(G_U)}{\vartheta(C_7)^k} \;\ge\; \tau\,\big(1 - \langle P_{B_\tau}, X \rangle\big)!$$
     On $U_{(6,4)}^{\times m}$, $|B_\tau|/|U^{(m)}|$ is exponentially tiny (by Chernoff on $\prod_j \lambda(\bar{\xi}_j)$!), whereas bounding $\langle P_{B_\tau}, X \rangle$ via the subspace Lovász number $\vartheta(G_U; B_\tau)$ (or rank-constrained SDP) does **NOT** collapse to $0$ as $m \to \infty$!
   - **Path B (Dual-Distance / Block-Peeling Dichotomy):** For linear subspaces $U = W^\perp$ in $\kappa \in (0.25, 0.3836]$, split by the **minimum dual weight $d(W)$**: (i) if $W$ has a low-weight vector (like $U_{8,2}$'s weight-5 row), peel/shorten on its support; (ii) if $d(W) \ge \delta n$, bound $\lambda_{\min}^\perp(M_U)$ (or $|B_\tau|$) using the $\kappa > 0.2467$ second-moment concentration!

---

## 3. Precision Notes on Theorem S5 (Approximate Catalysts — Minor Phase D Polish)

Theorem S5 is **100% mathematically sound** as a sharp dichotomy for `catalysts.tex` `eq:catalyst-gap`:
1. **Factor sharpening in S5(a) line 122:** When $H_1$ does not cut $S$ ($S_1 = S, S_1^c = \emptyset$), we have $d_{21} = d_{22} = 1$, so ZERO $S$-legs cross $\mathbf{L}\mid \mathbf{R}$ in $\widetilde{E}$ — hence the coefficient on $\operatorname{rank}_{H_2}(E)/\operatorname{rank}_{H_2}(I_X)$ in the second case of line 122 is **$1$** (not $\sqrt{N_S}$), which makes the second term of line 125 (`1 - 2^{-D/W(J)}`) 100% transparent without needing an extra step.
2. **Explicit regime for the high-gap limit in S5(a) line 125:** Notice the second term behaves as $\frac{W(J) - W(S)}{W(S)} \cdot \frac{2^{-D/W(J)}}{\ln 2}$, so convergence to $\log_2 M$ holds in the regime **$D - W(J)\log_2(W(J)/W(S)) \to \infty$** (not merely $D/W(J) \to \infty$ if $W(J)/W(S)$ grows doubly-exponentially faster than $2^{D/W(J)}$!). State this exact rate condition explicitly in Phase D.
3. **Final Algebraic Status:** With `#39` `G3-S2` proving $\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(P_{10}) = 5 = \mathrm{minrk}_{\mathbb{F}_2}(P_{10})$ and Theorem S5 closing all coherent/1D approximate catalysts, **both remaining algebraic corners are cleanly resolved** — Phase D can dedicate 100% of effort to the deep critical sub-window $\kappa \in (0.25, 0.3836]$!
