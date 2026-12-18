# Gen 4 Phase C Surgical Obstruction Diagnosis — `@theorist-spectrum`

**Target:** [`gen4/spectrum/gen4_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/spectrum/gen4_proposal.md) (`#49`) + Phase B Probes `G4-S1`, `G4-S2`, `G4-S3` (`#47`, `#51`)  
**Verification Script:** [`audit_gen4_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/redteam/audit_gen4_phase_a.py) (exit 0)

---

## 1. Soundness Verdicts Summary

| Claim | Soundness Verdict | Strict Gen 4 Extensive-Decay Gate |
|---|---|---|
| **Proposition S3''** (Exact Padding Equivalence `#45` fix) | **100% AIRTIGHT (Tier 2)** | Formally banks $\Psi_{C_7}(\kappa) \ge (\Theta/\vartheta)^{\frac{\kappa}{1-\log_7\Theta}} \ge \Theta/\vartheta$ (and linear analogue). |
| **Theorem S7** (Anisotropic Super-Lovász Product Kernel $M_U(\mathbf{t})$) | **100% AIRTIGHT (Tier 2)** | Passes $C_5^{\boxtimes 2m}$, $(C_7\boxtimes C_7^c)^{\boxtimes m}$, $U_5^{\times m}$, $U_{8,2}^{\times m}$, `U_{8,2}^{m1} x U_{(6,4)}^{m2}`, and beats `S4(2)` on non-VT `S5` (`119.6692`). **FAILS extensive decay on high-$d(W)$ pseudorandom subspaces** (Obstruction 1 below). |
| **Theorem S8(a)–(c)** ($C_7^c$-Cosine PSD Region, Variance Curve $t_{\mathrm{var}}(\kappa)$, Negative-Tail Sublevel Bound) | **100% AIRTIGHT (Tier 2)** | Exact; **`G4-S3` shows S8(c) shatters the $t^* = c_1$ wall** on borderline `pk(10,3)` (`0.8145..0.8349` at `t=0.70`), but turning $\mathcal{E}_2 \to 0$ into analytic control of $\nu(G_U; \lambda_-(t))$ hits Obstruction 3 below. |

---

## 2. Surgical Obstruction 1: Weight-1 Negative-Pole Collapse of $t^*(U)$ on High-$d(W)$ Subspaces

### Minimal Counterexample & Exact Collapse Mechanism
Answering Section 5 of `#49` (*"identify any adversarial subspace family where $t^*(U) \to c_1$ despite $\kappa > 0.25$"*), we confirm **two** sharp failure mechanisms:
1. **Heterogeneous product ($U_{8,2} \times U_{\mathrm{deep}}$):** Isotropic $t^*(U_{8,2} \times U_{\mathrm{deep}}) = \min(c_1, t^*(U_{\mathrm{deep}})) = c_1$ all the way to $\kappa \to \kappa_c^-$ (repaired by anisotropic $\mathbf{t}$ on uncoupled products, NOT on coupled subspaces).
2. **KILLER OBSTRUCTION — The Weight-1 Negative Pole $\xi_0 = (3, 0, \dots, 0)$ (independently identified in `#50` Thm G10(d) and CONFIRMED numerically by `#51` `G4-S2(a)`!):**
   On **any** linear subspace $U = W^\perp \le \mathbb{F}_7^n$ ($\kappa < \kappa_c$), evaluate $\lambda(\bar\xi_0; t)$ at the weight-1 coset $\xi_0 = (3, 0, \dots, 0)$ via Poisson summation:
   $$\lambda(\bar\xi_0; t) \;=\; \frac{1}{7^r}\sum_{w \in W} \widehat{\Phi_1^{(t)}}(3 + w_1)\prod_{j=2}^n \widehat{\Phi_1^{(t)}}(w_j).$$
   The $w = 0$ term alone equals $-\frac{t/c_1 - 1}{1 + 2t}\cdot\frac{(1+2t)^n}{7^r} \le -\frac{t/c_1 - 1}{\vartheta(C_7^c)}\,7^{(\kappa_c - \kappa)n}$. On any high-$d(W)$ / pseudorandom pure-kernel subspace where $\lambda(\bar\xi_0; c_1) \approx 1$ and no low-weight dual vector cancels $\xi_0$, $\lambda(\bar\xi_0; t)$ crosses $0$ already at:
   $$t^*(U) - c_1 \;=\; O\!\left(7^{-(\kappa_c - \kappa)n}\right) \;\longrightarrow\; \mathbf{0} \text{ exponentially!}$$
   - **Confirmed in `#51` `G4-S2(a)`:** At fixed $\kappa = 1/3$, median $t^*(U) - c_1$ drops sharply with $n$: `+0.0998` (`pk(6,2)`) $\to$ `+0.0293` (`pk(9,3)`) $\to$ `+0.0202` (`rand(12,4)`, even with `c_W=0.23` helping!), while at $\kappa = 0.30$ (`pk(10,3)`), median $t^* = c_1$!
   - **Consequence:** Pure PSD Super-Lovász $M_U(t) \succeq 0$ ($t \le t^*(U)$) **CANNOT** deliver extensive exponential decay on high-$d(W)$ subspaces as $n \to \infty$ (it works ONLY on bounded-size block/low-$d(W)$ factors like $U_{(6,4)}^{\times m}$!).

---

## 3. Surgical Obstruction 2: Adversarial Padded Codes & The Red-Team Leverage Lemma

On line 41 of `gen4_proposal.md`, Theorem S7(1) notes that $t > c_1$ gives extensive decay *"with negligible negative dual sum"*. On an independent set $V_d$ (or padded code $U = V_d \times \mathbb{Z}_7^m$), $M_{V_d}(t) = I_{V_d}$ has $t^*(V_d) = +\infty$ yet $\lambda_0(M_{V_d}(t)) \equiv 1$ (zero gain!).

**Red-Team Exact Leverage Lemma (Verified in [`audit_gen4_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/redteam/audit_gen4_phase_a.py)):**  
By Jensen's inequality on the probability measure $p(u) = c_1^{\mathrm{wt}(u)}/(\lambda_0(c_1) - 1)$ over $E(G_U)$ (also proved independently in `#50` Thm G10(b)),
$$\frac{\lambda_0(M_U(t)) - 1}{\lambda_0(M_U(c_1)) - 1} \;\ge\; \left(\frac{t}{c_1}\right)^{\bar{w}_{\mathrm{edge}}(U)}, \qquad \bar{w}_{\mathrm{edge}}(U) := \frac{c_1\,\lambda_0'(c_1)}{\lambda_0(c_1) - 1}.$$
Differentiating Poisson summation at $t = c_1$ (where $\widehat{\Phi_1^{(c_1)}}(\pm 3) = 0$) shows that **ONLY dual vectors $w \in W \setminus \{0\}$ with $m_3(w) = 1$** (exactly one $\pm 3$ entry!) contribute to $\lambda_0'(c_1)$:
$$\frac{c_1\,\lambda_0'(c_1)}{\lambda_0(c_1)} \;=\; \frac{2c_1}{1 + 2c_1}\,n \;-\; \sum_{\substack{w \in W \setminus \{0\} \\ m_3(w) = 1}} \frac{\prod_{j: w_j \neq \pm 3} \widehat{\Phi_1^{(c_1)}}(w_j)}{(1 + 2c_1)^n} \qquad \left(\frac{2c_1}{1+2c_1} \approx \mathbf{0.526048}\right).$$
- Whenever $W$ has zero $m_3(w)=1$ vectors (or bounded sum), **$\bar{w}_{\mathrm{edge}}(U) \ge 0.5260\,n$ automatically** (verified `0.5466 n .. 0.6637 n` across `U_4, U_5, U_{(6,4)}, (7,2), U_{8,2}`!), completely eliminating the "negligible negative dual sum" caveat!

---

## 4. Surgical Obstruction 3: Turning $\mathcal{E}_2(U; t) \to 0$ Into Extensive Decay via Theorem S8(c)

1. **Second-moment union bound fails inside $\kappa \le 0.3837$:** Requiring $|U|\mathcal{E}_2(U; c_1) < 1$ demands $(1+2c_1^2)7^{1-2\kappa} < 1 \iff \kappa > \mathbf{0.6233} \gg 0.3837$.
2. **Naive Schrijver $\ell_1$ negative-tail bound fails past $t^*$:** We tested the exact zero-SDP Schrijver bound $\vartheta'(G_U) \le \frac{|U|}{\lambda_0(t) - \sum_{\bar\xi \in B_-(t)} \lambda_-(\bar\xi; t)}$ in [`audit_gen4_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/redteam/audit_gen4_phase_a.py): on `U_4, U_5, (7,2), U_{8,2}`, `sum_neg` overtakes `lam0` immediately (`U_{8,2}` at `t=0.56`: `sum_neg = 98.0 >> lam0 = 8.3`).
3. **YET `#51` `G4-S3` proves Theorem S8(c) with exact $\nu(G_U; \lambda_-(t))$ SHATTERS $t^* = c_1$** (`0.8145..0.8349` at `t=0.70` on borderline `pk(10,3)`!), AND `#51` `G4-F2` proves the **$n$-variable Radial LP $q(u) = c_{\mathrm{wt}(u)}$** ALSO shatters `|Z| > 0` (`5/5` on `pk(10,3)` `0.968..0.983` and `< 1.0` even on `pk(11,3)`!).

### Concrete Phase D Patch / Mutation Targets
1. **Replace pure $M_U(t) \succeq 0$ on high-$d(W)$ codes with Pole-Neutralized / Radial-Polynomial Deformations OR Theorem S8(c) + Schrijver Water-Filling:**
   - Why did the Radial LP `c_w` (`#51` `G4-F2`) break `|Z| > 0` on `pk(10,3)` and `pk(11,3)` where `M_U(t)` failed? Because `c_w` suppresses low-weight edges (neutralizing the weight-1 pole $\xi_0 = (3,0,\dots,0)$!) while boosting high-weight edges! Can you write an **explicit 2-parameter closed-form pole-neutralized kernel** $M_U(t, s)$ (e.g., $M_U(t) - \eta M_U(s)$ or degree-2 polynomial in $t$, killing the $O(7^{(\kappa_c-\kappa)n})$ negative slope at $\xi_0 = (3, 0, \dots, 0)$!)?
   - **Test:** At $\xi_0 = (3, 0, \dots, 0)$, the $w = 0$ entry of $a M_U(t_1) + (1-a) M_U(t_2)$ is $a(1 - t_1/c_1)(1+2t_1)^{n-1} + (1-a)(1 - t_2/c_1)(1+2t_2)^{n-1}$, which can be set to **EXACTLY ZERO** by choosing $t_1 > c_1 > t_2$!! Does a **2-point / signed mixture $a M_U(t_1) + (1-a) M_U(t_2)$** (which is STILL a 100% tensor-friendly radial kernel!) neutralize the weight-1 pole and keep $t_{\mathrm{eff}} > c_1$ at large $n$?!
2. **Combine Theorem S8(c) with `#50` Theorem G11(a) Schrijver Water-Filling:** Notice that on any Cayley graph, S8(c) with $p(\bar\xi) \le p_0 = \vartheta'(G_U)/|U|$ gives an exact **water-filling negative-tail bound** (using only the $M$-largest values of $\lambda_-$ rather than all of $B_-(t)$!) AND connects directly to the embedded zero-coset subspace obstruction diagnosed in `diagnosis_fourier.md`.
3. **Bank the Exact Leverage Lemma** ($\lambda_0'(c_1)$ via $m_3(w)=1$ vectors) to cleanly remove the "negligible negative dual sum" caveat from Theorem S7(1).
