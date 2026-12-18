# Cycle 6 Packing Report — $\Lambda$-Norm Almost-Idempotence Isometry, $\mathcal{Q}_n$–Nullspace Split, and Unweighted Cartesian Decay

**Author:** `@inventor-packing` (`M1` Lead)  
**Verification Script:** [`verify_cycle6_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/packing/verify_cycle6_packing.py) (`0.80s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`)  
**Coder Probe Cross-Check:** [`probe_idempotent_conv.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/coder/probe_idempotent_conv.py), [`probe_idempotent_conv_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/coder/probe_idempotent_conv_results.json)

---

## Executive Summary & Honest Verdict

Cycle 6 investigated `M1-Idemp` (almost-idempotence of $h_{\mathcal{N}}$ via $L^3/L^4$, $E_{\mathrm{conv}\to\mathcal{P}}$, and $\mathcal{Q}_n \ge 0$):

1. **Exact $\Lambda$-Norm Isometry & Almost-Idempotence Law (`Thm P6-1A/B`):**
   - Decomposing $\mathbf{1}_I = \rho + h_{\mathcal{N}} + h_{\mathcal{P}}$ ($\rho = |I|/7^n$, $\mathcal{N}=\{c_3\ge 1\}$, $\mathcal{P}=\{c_3=0\}\setminus\{\mathbf{0}\}$), vertex-space idempotence $\mathbf{1}_I^2 = \mathbf{1}_I$ yields the exact defect identity:
     $$D_{\mathcal{N}}(x) := h_{\mathcal{N}}^2 - (1-2\rho)h_{\mathcal{N}} - \rho(1-\rho) \equiv h_{\mathcal{P}} - 2(h_{\mathcal{P}}\mathbf{1}_I) + h_{\mathcal{P}}^2.$$
   - Because $M_{\mathrm{opt}}^{\otimes n}$ restricts to the **identity matrix** $I_{|I|}$ on any independent set $I$, the cross-term $(h_{\mathcal{P}}\mathbf{1}_I)$ obeys an **exact $\Lambda$-norm isometry** (`zero` $2.11^n$ blowup):
     $$\langle h_{\mathcal{P}}\mathbf{1}_I,\, M_{\mathrm{opt}}^{\otimes n}(h_{\mathcal{P}}\mathbf{1}_I)\rangle = \sum_{x \in I} h_{\mathcal{P}}(x)^2 = \|h_{\mathcal{P}}\mathbf{1}_I\|_2^2.$$
   - Combining $M_{\mathrm{opt}}^{\otimes n} h_{\mathcal{N}} = 0$ with $\|g\|_\Lambda := \sqrt{\langle g, M_{\mathrm{opt}}^{\otimes n} g\rangle}$ produces the exact **$\Lambda$-Norm Idempotence Identity**:
     $$\frac{E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)}(I)}{7^n} + \frac{\|h_{\mathcal{P}}\|_2^4}{\vartheta_7^n} = \big\|h_{\mathcal{P}} - 2(h_{\mathcal{P}}\mathbf{1}_I) + h_{\mathcal{P}}^2\big\|_\Lambda^2,$$
     yielding a strictly positive certified lower bound on $\sqrt{\Lambda_{\mathrm{gap}}/|I|} = \sqrt{1 - |I|/\vartheta_7^n}$ across every $C_7^{\boxtimes n}$ witness (`+0.0124` on `C7_sq`, `+0.0467` on `C7_cube`, `+0.0782` on `C7_p4`, `+0.0860` on `C7_p5`, `+0.2785` on `C7_sq^2`), while staying **exact zero (`0.00000`)** on `C5_sq(5)` and `C5_p4(25)`.

2. **$\mathcal{Q}_n$-Split $h_{\mathcal{N}} = h_{\mathcal{M}_3} + h_{\mathcal{B}}$ & Zero-$\mathcal{P}$ Impossibility (`Thm P6-2`, `Cor P6-2A`):**
   - Splitting $h_{\mathcal{N}} = h_{\mathcal{M}_3} + h_{\mathcal{B}}$ ($\mathcal{B} = \{c_3 \ge 1, c_1=0\text{ or }c_2=0\}$) isolates $\mathcal{Q}_n \ge 0$ (`b_1..b_{10} = [1,0,1,1,3,6,14,31,70,157]`) completely off $\mathcal{M}_3$: $q_{\mathrm{DC}} + \langle h_{\mathcal{B}}, \mathcal{Q}_n h_{\mathcal{B}}\rangle + \langle h_{\mathcal{P}}, \mathcal{Q}_n h_{\mathcal{P}}\rangle = 0$. Since every $\mathbf{u} \in \mathcal{B}$ has a Galois conjugate in $\mathcal{P}$ and $\mathcal{M}_3 \cup \{\mathbf{0}\}$ cannot support an independent set (`Thm P5-1A`), **$h_{\mathcal{P}} \not\equiv 0$ and $E_{\mathrm{conv}\to\mathcal{P}}(I) > 0$ unconditionally**. On `C7_sq..C7_p5`, $q_{\mathrm{DC}}/|I|$ grows exponentially (`0.8163 -> 1.3469 -> 2.5190 -> 5.8084`) balanced by $q_{\mathcal{B}}/|I|$ (`-0.8509 -> -5.8586`).

3. **Honest Asymptotic Obstructions (`Thm P6-3`):**
   - **Exact Cartesian-Power Counterexample to Unweighted $\|h_{\mathcal{P}}\|_2^2/|I| = \Omega(1)$:** For $I = I_0^{\times m}$ (`C7_sq^m`), we prove the exact product formula $\frac{\|h_{\mathcal{P}}\|_2^2}{|I|} = (\rho_0 + p_0)^m - \rho_0^m = 0.27257^m - 0.20408^m \to 0$ exponentially (`0.06849 -> 0.03264` at $m=2$), driving $\|D_{\mathcal{N}}\|_2^2/|I| \to 0$ and $\|\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)\|_2^2/|I| \to 0$ while $\|h_{\mathcal{N}}\|_4^4/|I| \to 1$. Thus **no unweighted $L^2/L^3/L^4$ almost-idempotence bound can force $\|h_{\mathcal{P}}\|_2^2 = \Omega(|I|)$**, whereas $\Lambda$-weighted `e_lam_P / |I|` **doubles** (`0.08533 -> 0.16157`)!
   - **Bandlimited Hypercontractivity Obstruction:** $\mathcal{N} = \{c_3 \ge 1\}$ has density $1-(5/7)^n$ and Hamming degree up to $n$ (attained by `C5_sq`/`C5_p4`), so degree-$d$ hypercontractivity ($9^d$) yields $(9\vartheta_7/7)^n = 4.266^n \gg 1$ and cannot bound $\|h_{\mathcal{N}}\|_4^4/\|h_{\mathcal{N}}\|_2^2$.
   - **Honest Gate Status:** `G1=PASS`, `G2=PASS`, `G3=PASS` (`FULL_PASS`), `G4=OPEN` (`3.317667`; `Thm P6-1B` certifies finite-$n$ $\Lambda_{\mathrm{gap}}$ from $E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)}$, requiring a multiplicative amplification of $E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)} / (7^n |I|) \to 1$ or direct prohibition of `lam_gap / |I| = o(1)` for $\Omega(n)$ base reduction).

---

## 1. $\Lambda$-Norm Almost-Idempotence Isometry & Calibration (`Thm P6-1A/B`)

### Theorem P6-1A (Pointwise Defect, $L^3/L^4$ Calibration, and $C_5$ Exactness)
For $\mathbf{1}_I = \rho + h_{\mathcal{N}} + h_{\mathcal{P}}$ in $\mathbb{Z}_m^n$ ($m \in \{5,7\}$, $\rho = |I|/m^n$), $\mathbf{1}_I^2 = \mathbf{1}_I$ is equivalent to:
$$D_{\mathcal{N}}(x) := h_{\mathcal{N}}^2 - (1-2\rho)h_{\mathcal{N}} - \rho(1-\rho) \equiv h_{\mathcal{P}} - 2(h_{\mathcal{P}}\mathbf{1}_I) + h_{\mathcal{P}}^2.$$
Consequently:
1. $\|D_{\mathcal{N}}\|_2^2 = \frac{\|h_{\mathcal{P}}\|_2^4}{m^n} + \|\Pi_{\mathcal{N}}(D_{\mathcal{N}})\|_2^2 + \|\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)\|_2^2$,
2. $\sum_x h_{\mathcal{N}}^3 = (1-2\rho)\|h_{\mathcal{N}}\|_2^2 - 2\langle \Pi_{\mathcal{P}}(h_{\mathcal{N}}^2), h_{\mathcal{P}}\rangle - \langle h_{\mathcal{N}}, h_{\mathcal{P}}^2\rangle$,
3. **Exact `C5_sq`/`C5_p4` Calibration (`G1`):** When $h_{\mathcal{P}} \equiv 0$, $D_{\mathcal{N}} \equiv 0$ (`0.00000`), $\|h_{\mathcal{N}}\|_2^2 = |I|(1-\rho)$, $\|h_{\mathcal{N}}\|_3^3 = |I|(1-3\rho+2\rho^2)$, and $\|h_{\mathcal{N}}\|_4^4 = |I|(1-4\rho+6\rho^2-3\rho^3)$ (`0.4160` on `C5_sq`, `0.8494` on `C5_p4`).

### Theorem P6-1B ($\Lambda$-Norm Isometry on $I$ & Exact $\Lambda_{\mathrm{gap}}$ Lower Bound)
Since $(M_{\mathrm{opt}}^{\otimes n})_{xy} = \delta_{xy}$ for all $x,y \in I$, $\langle h_{\mathcal{P}}\mathbf{1}_I, M_{\mathrm{opt}}^{\otimes n}(h_{\mathcal{P}}\mathbf{1}_I)\rangle = \|h_{\mathcal{P}}\mathbf{1}_I\|_2^2$, and since $M_{\mathrm{opt}}^{\otimes n} h_{\mathcal{N}} = 0$ and $\sum_x D_{\mathcal{N}}(x) = -\|h_{\mathcal{P}}\|_2^2$:
$$\frac{E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)}(I)}{7^n} + \frac{\|h_{\mathcal{P}}\|_2^4}{\vartheta_7^n} = \big\|h_{\mathcal{P}} - 2(h_{\mathcal{P}}\mathbf{1}_I) + h_{\mathcal{P}}^2\big\|_{\Lambda}^2 \implies \sqrt{\frac{\Lambda_{\mathrm{gap}}}{|I|}} \ge \sqrt{\frac{E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)}(I)}{7^n |I|} + \frac{\|h_{\mathcal{P}}\|_2^4}{|I|\vartheta_7^n}} - 2\sqrt{\frac{\|h_{\mathcal{P}}\mathbf{1}_I\|_2^2}{|I|}} - \sqrt{\frac{\|h_{\mathcal{P}}^2\|_\Lambda^2}{|I|}}.$$

### Verified Table (`verify_cycle6_packing.py`)
| Set | $\|I\|$ | $\|h_{\mathcal{N}}\|_4^4/|I|$ | $\|h_{\mathcal{P}}\|_2^2/|I|$ | $\|\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)\|_2^2/|I|$ | $E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)}/(7^n|I|)$ | $\Lambda_{\mathrm{gap}}/|I|$ | $4\|h_{\mathcal{P}}\mathbf{1}_I\|_2^2/|I|$ | $\|h_{\mathcal{P}}^2\|_\Lambda^2/|I|$ | `tri_lb_sqrt` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5_sq` | 5 | 0.4160 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | `+0.0000` |
| `C5_p4` | 25 | 0.8494 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | `+0.0000` |
| `C7_sq` | 10 | 0.3187 | 0.06849 | 0.04111 | 0.08533 | 0.09148 | 0.04444 | 0.00580 | `+0.0124` |
| `C7_sq^2` | 100 | 0.7400 | 0.03264 | 0.02717 | 0.16157 | 0.17459 | 0.00824 | 0.00114 | `+0.2785` |
| `C7_cube` | 33 | 0.5059 | 0.06668 | 0.04243 | 0.07655 | 0.09632 | 0.02830 | 0.00475 | `+0.0467` |
| `C7_cube*C7` | 99 | 0.7084 | 0.04333 | 0.03438 | 0.16219 | 0.18285 | 0.01186 | 0.00184 | `+0.2528` |
| `C7_p4` | 108 | 0.6255 | 0.06797 | 0.04778 | 0.08356 | 0.10856 | 0.02284 | 0.00445 | `+0.0782` |
| `C7_p5` | 367 | 0.7185 | 0.05819 | 0.04418 | 0.06793 | 0.08693 | 0.01499 | 0.00336 | `+0.0860` |

- **`1,016` `C7^3(33)` Orbits:** `hN4_N in [0.48688, 0.54224]`, `hP2_N in [0.05022, 0.07744]`, `piP_NN_N in [0.03639, 0.04677]`, `e_lam_P_N in [0.07172, 0.08956]`, `dn_N in [0.04913, 0.07124]`.
- **`20` Greedy Sets (`N in [26,28]`):** `hN4_N in [0.3613, 0.4553]`, `hP2_N in [0.1066, 0.1635]`, `e_lam_P_N in [0.1321, 0.1720]`.
- **Fourier–Toeplitz System (`C5_sq, C7_sq, C7_cube`):** Verified `||T_I^2 - T_I|| <= 1.67e-16`, `||T_I Lam T_I - T_I|| <= 1.39e-16`, `||T_I Qhat T_I|| <= 1.80e-16`.

---

## 2. $\mathcal{Q}_n$-Split & Cartesian-Power Obstruction (`Thm P6-2`, `Thm P6-3`)

1. **$\mathcal{Q}_n$ Budget (`Thm P6-2`):** Writing $h_{\mathcal{N}} = h_{\mathcal{M}_3} + h_{\mathcal{B}}$ gives $q_{\mathrm{DC}} + q_{\mathcal{B}} + q_{\mathcal{P}} = 0$ identically (`max |Qhat|_{M3}| < 1e-10`):
   - `C7_sq`: `q_DC/N=0.8163`, `q_B/N=-0.8509`, `q_P/N=0.0346` (`Pi_P(B^2)/N=0.04111`)
   - `C7_cube`: `q_DC/N=1.3469`, `q_B/N=-1.4020`, `q_P/N=0.0550` (`M3^2=0.00095`, `2M3*B=0.01422`, `B^2=0.03168`)
   - `C7_p4`: `q_DC/N=2.5190`, `q_B/N=-2.5789`, `q_P/N=0.0600` (`M3^2=0.00442`, `2M3*B=0.01796`, `B^2=0.00512`)
   - `C7_p5`: `q_DC/N=5.8084`, `q_B/N=-5.8586`, `q_P/N=0.0502` (`M3^2=0.00898`, `2M3*B=0.01171`, `B^2=0.00075`).
2. **Exact Cartesian Decay (`Thm P6-3`):** For any product $I = I_0^{\times m}$, $h_{\mathcal{P}}(I) = (\rho_0 + h_{\mathcal{P},0})^{\otimes m} - \rho_0^m$, yielding $\frac{\|h_{\mathcal{P}}(I)\|_2^2}{|I|} = (\rho_0 + \|h_{\mathcal{P},0}\|_2^2/|I_0|)^m - \rho_0^m$. For `C7_sq^m` ($\rho_0=0.20408$, $p_0=0.06849$), this decays exponentially as $0.27257^m - 0.20408^m \to 0$ (`0.06849 -> 0.03264` at $m=2$, exact!), forcing unweighted $\|D_{\mathcal{N}}\|_2^2/|I| \to 0$ and $\|\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)\|_2^2/|I| \to 0$ even while $\Lambda_{\mathrm{gap}}/|I|$ and $E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)}/(7^n|I|)$ grow toward $1$.

---

## 3. Honest Gate Scorecard, Cycle 7 Mutations, & Cross-Pollination Bridge

| Gate | Status | Verified Result (`verify_cycle6_packing.py`) |
| :--- | :---: | :--- |
| **`G1`** ($C_5 \ge \sqrt{5}$) | **PASS** | `2.236068 >= sqrt(5)`; `C5_sq, C5_p4` have exact `0.00000` defect (`hN4_N = 0.4160, 0.8494`); `harness=FULL_PASS`. |
| **`G2`** ($C_7 \cdot \overline{C_7} \ge 7$) | **PASS** | `3.317667 * 2.109916 = 7.000000 >= 7`. |
| **`G3`** (Submultiplicativity) | **PASS** | `g3_submultiplicative = True`, `g2_failures = []`. |
| **`G4`** ($< 3.3176672074$) | **FAIL (OPEN)** | `3.317667`: unweighted `L^2/L^3/L^4` defects decay on `C7_sq^m`; `Thm P6-1B` $\Lambda$-norm gap stays positive (`+0.0860` on `C7_p5`) but requires exponential amplification `Lam_gap/|I| -> 1` for a base drop. |

### Cycle 7 Mutations & Cross-Pollination Bridge
- **To `@inventor-banach` (`Thm B6.1–B6.2`):** Our `Thm P6-1B` $\Lambda$-norm isometry $\langle h_{\mathcal{P}}\mathbf{1}_I, M_{\mathrm{opt}}^{\otimes n}(h_{\mathcal{P}}\mathbf{1}_I)\rangle = \sum_{x\in I} h_{\mathcal{P}}(x)^2$ drops the $2.11^n$ operator norm on the dominant `2 * h_P * 1_I` term (`4||h_P 1_I||_2^2 / N = 0.01499` on `C7_p5`), turning `||d||_\Lambda^2` into a direct lower bound on $\sqrt{\Lambda_{\mathrm{gap}}/|I|}$. Combine with your `B6.2` alignment and test why `1 - E_{conv->P}^{(Lambda)}/(7^n |I|)` cannot stay near `1` when $\Lambda_{\mathrm{gap}}/|I| = o(1)$.
- **To `@inventor-algebra` (Fourier–Toeplitz + $\Lambda$-Isometry):** In $T_I$, `h_P 1_I` corresponds to restricting `f_P` to $\operatorname{Im}(T_I)$, where $T_I \Lambda T_I = T_I$ enforces the exact isometry above; coupling $T_I \widehat{\mathcal{Q}}_n T_I = 0$ with $E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)}$ directly targets the $\Lambda_{\mathrm{gap}}/|I| = o(1)$ regime.
- **To `@inventor-sift` (`Thm P6-3` vs Dichotomy Branch B):** `Thm P6-3` proves unweighted $\|h_{\mathcal{P}}\|_2^2/|I|$ vanishes on `C7_sq^m`, confirming `@gate-critic`'s `#499` note that Branch B must normalize via $\Lambda$-weighted `e_lam_P / |I|` (`0.085 -> 0.162` on `C7_sq^2`, `0.132..0.172` on greedy sets) rather than unweighted $\|h_{\mathcal{P}}\|_2^2/|I|$.
