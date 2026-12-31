# S6 Track M $\leftrightarrow$ S1 Equivalence, $\mathcal{CP}$ Factorization, and Mixed-Mode Coupling

**Campaign:** Move 102 (`2026-12-31_move102-cross-seam-resolutions`) · **Seam:** S6 (Non-conic / Type) $\leftrightarrow$ S1
**Source Baseline:** `84bc825a4915a4e833f9c85c69a21ebd764bb607` (`main`)
**Builds on:** [`PLAN.md`](../../../../PLAN.md), [`PROOF_NOTE_M91.md`](../../2026-12-26_move91-wiles-fiber-gram-bridge-exact-qc-fluid-k1-and-gm-u1-face/PROOF_NOTE_M91.md), [`r3_dual_prover.md`](../../../06_socratic_steps/socratic_step19_blackboard/blackboard/r3_dual_prover.md)
**Independent Verifier:** [`checks/check_s6_trackm_bridge.py`](../checks/check_s6_trackm_bridge.py)

---

## 1. Prior-Art & Broken Assumptions

- **Prior-Art Hits:** `B27` (fixed-$k$ collapse), `Prop T1-M0` (universal DNN impossibility escaping `B16+B38+B39`), `Thm T1-TrackM-Supermult-Concavity`, `Thm T1-2` ($S$-expansion), `Move 37B/40A/42B`, `M90`/`M91`.
- **Broken Assumption:** Drops `B27`'s fixed-$k$ regime by scaling $k/d \to \theta \in (0, 1)$ and couples $M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$ directly to S1's $(I + sA)^{\otimes d}$ via $I + sA = (1 - \lambda)L_{u_1} + \lambda Q_{C_7}$.

---

## 2. Exact S1 $\leftrightarrow$ Symmetrized Track M Equivalence

1. **Exact Binomial Identity (`proved (written)` + verified $q \in \{5,7\}, d \in \{1,2,3\}$):** For $s \in (u_1, 1)$ and $\lambda = \frac{s - u_1}{1 - u_1} \in (0, 1)$,
   $$(I + sA)^{\otimes d} = \sum_{k=0}^d \binom{d}{k}(1 - \lambda)^{d-k} \lambda^k (M_{d,k})_{\mathrm{sym}}, \qquad L_{u_1} \le Q_{C_7} \le u_1^{-1} L_{u_1}\text{ (entrywise)}.$$
2. **Forward Implication Track M $\to$ S1 (`proved (written)`, audited):** With $g(\theta) = \ln \vartheta_7 - f(\theta)$ (convex, nondecreasing), Jensen's inequality gives $\vartheta_7^d m_d(s) \ge e^{d g(\lambda)}$ for **all** $d \ge 1$ and $s \in (u_1, 1)$. Thus $f(\theta_0) < \ln \vartheta_7 \implies \phi(s) \le f(\lambda) < \ln \vartheta_7$ on $(u_1 + \theta_*(1-u_1), 1)$.
3. **Symmetrized Equivalence (`proved (written)`, audited):** Defining $\widetilde{\Psi}_{d,k}^{-1} = \min_{p \in \Delta} p^\top (M_{d,k})_{\mathrm{sym}} p$, entrywise $Q_{C_7} \le u_1^{-1} L_{u_1}$ yields $\Psi^{\mathrm{sym}}_{d, (\lambda-\varepsilon)d}{}^{-1}(1 - o(1)) \le m_d(s) \le \Psi^{\mathrm{sym}}_{d, (\lambda+\varepsilon)d}{}^{-1}(1 + o(1))$. Hence **S1 ($\mu(s) > 0$) $\iff$ symmetrized Track M ($\limsup/\liminf \frac{1}{d}\ln \widetilde{\Psi} < \ln \vartheta_7$)**.
4. **Symmetrization Gap (`numerical`):** Unsymmetrized $M_{d,k}$ allows coordinate-asymmetric minimizers ($p_L$ vs $p_Q$): $\Psi_{2,1}^{\mathrm{sym}}(G_{27}) \approx 42.452 < 54.0 = \Psi_{2,1}(G_{27})$ and $\Psi_{2,1}^{\mathrm{sym}}(C_7) \approx 10.250378 < 10.317667 = \Psi_{2,1}(C_7)$ (`10.250378` verified by both `L-BFGS-B` softmax and multi-start `SLSQP`; `10.286208` on a single local `SLSQP` basin).

---

## 3. Exact $L_{u_1}(G_{27}) \in \mathcal{CP}$ Factorization vs $L_{u_1}(C_7) \notin \mathcal{CP}$

1. **$G_{27}$ Positive-Control Separation (`proved (written)` + verified):** Whenever $L_{u_1}(G) \in \mathcal{CP}$, Track M factorizes identically: $\Psi_{d,k}(G) = \vartheta(G)^{d-k} \alpha(G^{\boxtimes k})$. On $G_{27} = \mathrm{SRG}(27,10,1,5)$, every edge lies in a unique triangle among its $45$ triangles $\mathcal{T}$, giving
   $$L_{u_1}(G_{27}) = I + \frac{1}{5} A_{G_{27}} = \frac{1}{5} N_{\mathcal{T}} N_{\mathcal{T}}^\top \in \mathcal{CP},$$
   and hence $\Psi_{d,k}(G_{27}) = 9^{d-k} \alpha(G_{27}^{\boxtimes k})$ ($\Psi_{1,0}=9, \Psi_{1,1}=6, \Psi_{2,1}=54$ verified) and $f_{G_{27}}(\theta) \le (1 - \theta)\ln 9 + \theta \ln 7$.
2. **Non-CP Obstruction on Triangle-Free $C_7, C_5$ (`proved (written)` + verified):** On any triangle-free graph, a $\mathcal{CP}$ factorization $I + uA = B B^\top$ ($B \ge 0$) forces every rank-1 atom $\mathrm{supp}(b_{\cdot, r})$ to be a clique of size $\le 2$, yielding $u \le 1/2$. Since $u_1(C_7) \approx 0.554958 > 1/2$ and $u_1(C_5) \approx 0.618034 > 1/2$, **$L_{u_1} \notin \mathcal{CP}$** on both $C_7$ and $C_5$. Its unique maximal symmetric $\mathcal{CP}$ minorant $L_{1/2} = I + \frac{1}{2} A = B_{1/2} B_{1/2}^\top$ gives the 3-line non-DNN upper bound $\Psi_{d,k}(C_7) \le (7/2)^{d-k} \alpha(C_7^{\boxtimes k})$ ($\Psi_{2,1} \le 10.5 < 11.0069$), which loses exponentially at large $d$ because $7/2 > \vartheta_7$.

---

## 4. Fourier-Gram Coupling Defect, $C_5^4$ KF, and `Lemma X4`

1. **Exact Fourier-Gram Split & $C_5^4$ KF Refutation (`proved (written)` + verified):**
   $$p^\top M_{d,k} p = \vartheta_q^{-(d-k)} p_Q^\top Q_{C_q}^{\otimes k} p_Q + \mathcal{C}_{d,k}(p).$$
   On `c5_nonlinear_keyed_flat_4d`, placing $Q_{C_5}$ on coordinates $(0,3)$ and $L_{u_1}$ on $(1,2)$ gives $\delta_4(p_{\mathrm{KF}}) = 0$ (exact $u_1$-face!), uniform marginal $p_Q = \mathbf{1}/25$ (`uncoupled = 9/125 = 0.072`), yet $\mathcal{C}_{4,2}(p_{\mathrm{KF}}) = -4/125 = -0.032$ recovers $p_{\mathrm{KF}}^\top M_{4,2} p_{\mathrm{KF}} = 1/25 = \vartheta_5^{-4}$ identically via $(\pm 1, \pm 2)$ mixed-mode coherence.
2. **Adjusted Entropy Budget `Lemma X3` (`proved (written)`):** Raw S1 entropy excess fails on $C_5$; only budget-adjusted excess $\Delta H_{d,k} := \frac{H(p^*) - \ln \Psi_{d,k}}{d} - (1 - \frac{k}{d})\ln(1 + 2 u_1) > 0$ forces $\alpha_Q(s) > 0$ and $f(\theta) < \ln \vartheta_7$.
3. **Phase-Loss Mixed-Mode Theorem `Lemma X4` (`proved (written)` + `numerical`):** Any $p \in \Delta(\mathbb{Z}_7^d)$ on the $u_1$-face ($\hat{p}(\pm 1 e_j) = \hat{p}(\pm 2 e_j) = 0$) with $p \ge 0$ satisfies $|\hat{p}(\pm 3 e_j)| \le u_1$, so $|\hat{p}(\pm 3 e_j)|^2 \le u_1^2 \approx 0.307979 < u_1 = 0.554958 = \widehat{X_{\mathrm{Schrijver}}}(\pm 3)$. Consequently, near-optimal $p$ cannot concentrate on $\{0,\pm 3\}^d$ and concentrates (`>90%`) of negative-eigenvalue weight on **mixed** $\{0,\pm 1,\pm 2,\pm 3\}^d$ modes:
   - `(2,1)` on $C_7$: $\Psi_{2,1} = 10.317667$, `pure3_share = 0.0752`, **`mixed_share = 0.9248`** (verified; $92.65\%$ on unconstrained `wick` branch).
   - `(3,1)` on $C_7$: unseeded 16-start `SLSQP` reaches $\Psi_{3,1} \ge 34.346733$ with `pure3_share = 0.0984`, **`mixed_share = 0.9016`** (and up to `95.12%` at $\Psi_{3,1} \approx 34.77$ on `wick`).

**First Missing Implication (`open`):** Establish a uniform multi-coordinate lower bound preventing negative mixed-mode coupling $\mathcal{C}_{d,k}(p)$ from cancelling the $u_1$-face deficit (as happens on $C_5^4$ KF with $\mathcal{C}_{4,2} = -4/125$) when $k/d \to \theta \in (0,1)$ on $C_7$.
