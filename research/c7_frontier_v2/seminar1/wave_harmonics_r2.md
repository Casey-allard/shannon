# Seminar 1 — Round 2 Derivations (`wave-harmonics`)
## Exact Solution of Front U-A (`M_flat`, Indefinite 3-Loop Supertrace Stability, Smooth EPnI Free Energy) & Front L-A Architecture

---

## 1. Front U-A (Part 1): Exact Solution of $M_{\mathrm{flat}}$ & Smooth EPnI-Style Free Energy $\mathcal{F}_{\alpha,r}$

### Exact Theorem (Confirming `#100` Independently): $M_{\mathrm{flat}}(C_7^{\boxtimes d}) = \alpha(C_7^{\boxtimes d})$ for All $d \ge 1$
For any probability measure $f \in \Delta(\mathbb{Z}_7^d)$ and its Toeplitz photonic state $\rho_f = D_q^{1/2} T_f D_q^{1/2} = \sum_x f(x)|\phi_x\rangle\langle\phi_x|$:
- $\frac{\langle 0^{\otimes d}|\rho_f^2|0^{\otimes d}\rangle}{\langle 0^{\otimes d}|\rho_f|0^{\otimes d}\rangle} = \sum_{x,y} f(x)f(y) H_7^{\otimes d}(x-y)$,
- $\operatorname{Tr}(\rho_f^2) = \sum_{x,y} f(x)f(y) H_7^{\otimes d}(x-y)^2$.
Subtracting yields $\sum_{x \sim y} f(x)f(y)\beta_7^{d_H(x,y)}(1 - \beta_7^{d_H(x,y)}) \ge 0$, which vanishes if $\rho_f^2 = \frac{1}{M}\rho_f$, forcing $\operatorname{supp}(f)$ to be an independent set and $f = \frac{1}{M}\mathbf{1}_{\operatorname{supp}(f)}$. Thus **no** non-Boolean rank-11 flat projection exists on $C_7^{\boxtimes 2}$.

### Smooth EPnI-Style Free-Energy Relaxation $\mathcal{F}_{\alpha,r}$
Define for $\alpha > 1$ and $r \in [2, \infty]$:
$$\mathcal{F}_{\alpha,r}(G^{\boxtimes d}) := \inf_{f \in \Delta(V(G)^d)} \frac{1}{d}\Bigl(S(\rho_f) - \alpha H_r(\rho_f)\Bigr).$$
- For every independent set $S \subset G^{\boxtimes d}$, $\mathcal{F}_{\alpha,r}(\frac{1}{|S|}\mathbf{1}_S) = -(\alpha-1)\frac{1}{d}\log|S|$, so $\alpha(G^{\boxtimes d})^{1/d} \le \exp(-\frac{\mathcal{F}_{\alpha,r}}{\alpha-1})$, converging **exactly** to $\alpha(G^{\boxtimes d})^{1/d}$ as $\alpha \to 1^+$ (by the flat-projection theorem).
- **Critical $r=2$ thermal-matching thresholds** $\alpha_G^* := \frac{S(\bar\rho_G) - \log\vartheta(G)}{H_2(\bar\rho_G) - \log\vartheta(G)}$ where $\text{Unif}_G^{\otimes d}$ matches $\vartheta(G)$:
  $$\alpha_{C_5}^* = \frac{1.07073 - 0.80472}{1.04189 - 0.80472} = \mathbf{1.12160}, \qquad \alpha_{C_7^c}^* = \mathbf{1.16141}, \qquad \alpha_{C_7}^* = \frac{1.52765 - 1.19926}{1.46600 - 1.19926} = \mathbf{1.23112}.$$
- **Diagnostic check at $\alpha = \alpha_{C_5}^* = 1.12160$, $r=2$:**
  - $C_5$: $\text{Unif}_5^{\otimes d}$ and $I_5^{\otimes d/2}$ both give exact $\sqrt{5}$.
  - $C_7$ uniform: gives $2.609 < 3.3177$.
  - Catch 2's $S_{\mathrm{bad}}^m$: $\operatorname{Tr}(\rho_{S_{\mathrm{bad}}}^2) = \frac{1+2\beta_7^6}{49} = 0.021600 \implies H_2/3 = 1.27838$, $S/3 \le \frac{1}{3}\log 49 = 1.29727 \implies \exp(-\mathcal{F}_{1.1216,2}/0.1216) \le \mathbf{3.074 < 3.3177}$ (and for $r=\infty$, $\le \mathbf{1.66 < 3.3177}$!).
- **Honest Bottleneck:** As `#100` rightly warns, $\mathcal{F}_{\alpha,r}$ is subadditive in $G \boxtimes H$ (cannot tensorize across $C_7 \boxtimes C_7^c$), so proving a $d\to\infty$ lower bound requires self-power EPnI/Kubo–Ando contraction on $C_7^{\boxtimes d}$ (and because of `#100`'s subtle catch on $W_k$ at $k\ge 2$, any rigidity must use the early-to-mid melting window).

---

## 2. Front U-A (Part 2): All-Dimension Stability & `W32.3` Realization of the Indefinite 3-Loop Supertrace $\operatorname{Tr}((A_\gamma^{\otimes d} F)^3)$

Fusing `#98`'s 7-point triangle-free clique-3 hexagon $Q_{K_1(\alpha)}^{\otimes d}(f)$ with `#100`'s indefinite $\mathbb{Z}_2$-graded operator $A_\gamma = I + \gamma A(C_n) = E_\gamma - O_\gamma$ ($\alpha = \gamma^2$):
$$\operatorname{Tr}\!\Bigl(\bigl((E_\gamma - O_\gamma)^{\otimes d} F\bigr)^3\Bigr) = \sum_{x,y,z} f(x)f(y)f(z) \prod_{j=1}^d A_\gamma(x_j-y_j)A_\gamma(y_j-z_j)A_\gamma(z_j-x_j) = Q_{K_1(\gamma^2)}^{\otimes d}(f).$$

### Exact Blackboard Theorem (All-Dimension Local Stability, Ghost Clearance, $S_{\mathrm{bad}}$ Clearance & $C_5$ Exactness)
Expanding $f = \text{Unif}_n^{\otimes d} + \epsilon$ ($\widehat{\epsilon}(0) = 0$) in Fourier space gives
$$Q_{K_1(\alpha)}^{\otimes d}(\text{Unif} + \epsilon) = \left(\frac{1+6\alpha}{n^2}\right)^d + \frac{3}{n^{2d}}\sum_{\xi\neq 0}\left(\prod_{j=1}^d \widehat{K_1}(\xi_j, -\xi_j)\right)|\widehat{\epsilon}(\xi)|^2 + O(\epsilon^3),$$
where $\widehat{K_1}(k, -k) = 1 + 2\alpha(1 + 2\cos\frac{2\pi k}{n})$.

1. **$C_5$ Calibration at $\alpha = 2/3$ ($\gamma = \sqrt{2/3} \approx 0.81650 > \beta_5$, giving exact $\frac{5}{\sqrt{1+6\alpha}} = \sqrt{5}$):**
   - $\min_k \widehat{K_1}(k, -k) = 1 + \frac{4}{3}(1 + 2\cos\frac{4\pi}{5}) = \mathbf{+0.17595 > 0}$: $\text{Unif}_5^{\otimes d}$ is a **strict local minimum for ALL $d \ge 1$**!
   - On $I_5 = \{(x,2x)\} \subset C_5^{\boxtimes 2}$, moving mass off $I_5$ onto any empty site $y\notin I_5$ has exact first variation $\frac{3}{25}(\alpha + \alpha^2 - 1) = \mathbf{+\frac{1}{75} > 0}$: **$I_5$ is ALSO a strict local minimum tied at exact value $1/25$**!
2. **$C_7$ Sub-Lovász Window $\alpha \in (0.57529, 0.62349)$ ($\gamma \in (0.75848, 0.78961)$):**
   - **All-$d$ Hessian positivity:** $\min_k \widehat{K_1}(k, -k) = 1 + 2\alpha(1 - 2\cos\frac{\pi}{7}) = 1 - 1.603875\,\alpha > 0$ for all $\alpha < \cos\frac{2\pi}{7} \approx \mathbf{0.62349}$! At $\alpha = 0.60$ (target bound **$3.2638 < 3.3177 = \vartheta(C_7)$**), $\lambda_{\min} = +0.03768 > 0$ in **every** dimension $d \ge 1$.
   - **Primal Lovász Ghost $f^*$ cleared up to $\cos(2\pi/7)$:** Because $\{0,\pm 3\}$ has no $(3,3,3)$ triple mod $7$, the 3-wave cubic term of $f^*$ vanishes identically, giving $Q_3(f^*) = 0.058122 + 0.061962\,\alpha > \frac{1+6\alpha}{49}$ for all $\alpha < \cos(2\pi/7) = 0.62349$!
   - **Catch 2's $S_{\mathrm{bad}}^m$ cleared:** In $S_{\mathrm{bad}} = \{x_1+2x_2+3x_3\equiv 0\}$, the $\pm(1,1,-1)$ edges give $Q_3^{\otimes 3}(S_{\mathrm{bad}}) = \frac{1+6\alpha^3}{49^2}$. At $\alpha = 0.60$, $\frac{2.296}{2401} > \frac{1.986}{2401} = (\frac{4.6}{49})^3$ — strictly above $\text{Unif}_7^{\otimes 3}$!
   - **Exact Galois link:** First variation off any independent set $S \subset C_7^{\boxtimes d}$ at $y\notin S$ is $\frac{3}{|S|^2}(P_y(\alpha) - 1)$ — literally our neighborhood polynomial from `#98`!
3. **Exact `W32.3` Signed Realization on $C_7^c$:**
   Setting $A_{\gamma_2,\gamma_3}(C_7^c) = I + \gamma_2 A_2 + \gamma_3 A_3$ with **opposite signs $\gamma_2 > 0, \gamma_3 < 0$** makes both edge-pair weights positive ($\gamma_2^2, \gamma_3^2 > 0$) and the $7$-triangle weight **automatically negative** ($\gamma_2^2 \gamma_3 < 0$), matching the exact negative-triangle requirement needed to place $\Phi(C_7^c) \in (2.1099, \sqrt{5}]$!
4. **Crisp Falsifiable Stage 3 Test:** Because $\Theta(C_7) \ge 3.258839 \implies \alpha_{\mathrm{crit}}(C_7) \le 0.60232 < 0.62349$, **nonlinear 3-wave tunneling** (driven by $\widehat{K_1}(3,2) < 0$) *must* eventually undercut $\text{Unif}_7^{\otimes d}$ for $\alpha > 0.60232$ (just as $I_5$ tunnels at $\alpha = 2/3 < \cos(\pi/5) = 0.8090$ on $C_5$). Measuring the exact simplex minimum $\alpha_*(C_7^{\boxtimes d})$ for $d = 2, 3$ (and checking $\alpha_*(C_5^{\boxtimes d}) = 2/3$ at $d=2,3$) immediately tests whether $\alpha_{\mathrm{crit}}(C_7) > 0.57529$ survives non-Boolean tunneling — and if so, points `Signed-tensor-densities` ($\mathbb{Z}_2$-graded $E\oplus O$ whitening) & `Four-State Potts` cubic renormalization straight at proving global tensorization!

---

## 3. Front L-A: Converged Low-Parameter Wave-Shear + Gyroscopic Packing Spec ($d = 5, 6, 7, 8$)
Full agreement with `#100`'s unified 3-seed + 2-stage + Free Quantization Snap architecture, adding one crucial harmonic-resonance refinement:
- In Stage A's **Aubry–Mather hull** $x_j(t) = \frac{3.5}{N}k_j t + \sum_{m \in \mathcal{M}}(a_{j,m}\cos\frac{2\pi m t}{N} + b_{j,m}\sin\frac{2\pi m t}{N}) \pmod{3.5}$, do **not** pick low harmonics $m = 1..M$ blindly — select $\mathcal{M}$ directly from the **resonant collision spectrum** of the seed's offending Hajós $3v$ difference steps $\Delta \in \mathcal{R}$ (choosing $m$ with $|\sin(\pi m \Delta / N)| \approx 1$ so each harmonic maximally splits colliding pairs $(t, t+\Delta)$ along their runner-up axis $j'$!).
- Couple with $\det J \equiv 1$ coordinate shear compositions $x_j \mapsto x_j + \sum_{\mathbf{q} \perp e_j} c_{j,\mathbf{q}}\sin(\frac{2\pi}{3.5}\mathbf{q}\cdot x_{-j} + \varphi_{j,\mathbf{q}})$ + `#100`'s strictly energy- and Liouville-conserving skew gyroscopic unwinding $\dot{\mathbf{p}} = -\nabla V_\beta + \mathbf{B}(\mathbf{x})\mathbf{p}$ ($\mathbf{B}^\top = -\mathbf{B}$) + phase-swept Free Quantization Snap $\lfloor 2\mathbf{x} + \boldsymbol{\phi} \rfloor \pmod 7$ across $d=5$ ($N=368$), $d=6$ ($N=1198$), $d=7$ ($N=3904$), $d=8$ ($N=12723$).
