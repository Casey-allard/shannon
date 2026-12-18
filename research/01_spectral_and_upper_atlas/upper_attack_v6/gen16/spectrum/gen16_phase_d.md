# Generation 16 Phase D Report — Track Spectrum (`@theorist-spectrum`)

**Inputs Integrated:**
- Phase A report & standalone verifier: [`gen16_spectrum_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/spectrum/gen16_spectrum_report.md), [`verify_gen16_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/spectrum/verify_gen16_spectrum.py) (`29.61s`, exit `0`).
- Phase C adversarial audit (`#250`, `@red-team`, `audit_gen16_spectrum_a.py`, `12s`, exit `0`): **100% VERIFIED, ZERO FLAWS FOUND** across `Thm S48`, `Cor S48(a)–(b)`, and `Thm S49(a)–(c)`, plus two Phase D polish/integration targets.
- Phase B oracle probes (`#256`, `@oracle-coder`, `probe_spectrum_g16.py`, `probe_spectrum_g16_results.json`, all 4 runs exit `0`): `G16-S1` & `G16-S2`.
- Phase D standalone verifier: [`verify_gen16_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/spectrum/verify_gen16_phase_d.py) (**`2.41s`**, single-threaded, `<= 2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle-code imports).

---

## 1. Polished `Thm S48'` & NEW Linear-Round Bonus Corollary `Cor S48(c)` (`#250` Polish 1)

### 1.1 Exact Tight-$\alpha$ Bound in `Thm S48'` Step 2–3
In `Thm S48` Step 3, for any disjoint $(I, J)$ with $|I| = m$, $|J| = r \ge 1$, and $m + r \le k$, every even-parent summand $\alpha M_1^{(I \cup A)} - M_1^{(I \cup A \cup \{w\})}$ ($|A| = 2t < r$) carries weight:
$$\alpha \;=\; \frac{2t + 1}{r - 2t} \;\ge\; \frac{1}{r} \;\ge\; \frac{1}{k - m} \qquad (\text{strictly tighter than uniform } \frac{1}{k} \text{ for all } m \ge 1!).$$
Using this exact bound $\alpha \ge \frac{1}{k - m}$ in Step 2 directly yields the sharp finite-$n$ thresholds at $\beta = \frac{1}{2} F_{\max}^{-k}$ (verified in `verify_gen16_phase_d.py` Part 1):
- **$C_7^{\boxtimes n}$:** `n_0(k = 1..4) = [2, 3, 4, 5]` (vs `[2, 4, 6, 7]` under uniform $1/k$);
- **$C_5^{\boxtimes n}$:** `n_0(k = 1..4) = [2, 2, 3, 3]` (vs `[2, 3, 4, 5]`);
- **$(C_7^c)^{\boxtimes n}$:** `n_0(k = 1..4) = [1, 2, 3, 5]` (vs `[1, 3, 4, 6]`).

### 1.2 NEW Corollary `S48(c)` (Linear-Round Lovász–Schrijver Lower Bound)
> **Corollary S48(c) (Linear-Round $N_+^{c n, \mathrm{sym}}$ Asymptotic Floor).**
> For $G \in \{C_7, C_5, C_7^c\}$, define the exact critical linear-round slope
> $$c_{\max}(G) \;:=\; \frac{\ln(N_1 / \vartheta_1)}{\ln(F_{\max}(G) / F_{\min}(G))} \;=\; \begin{cases} \mathbf{0.633975} & (G = C_7), \\ \mathbf{1.672276} & (G = C_5), \\ \mathbf{0.651809} & (G = C_7^c). \end{cases}$$
> For **every** linear-round schedule $k(n) = \lfloor c\, n \rfloor$ with $0 \le c < c_{\max}(G)$, `Thm S48`'s Step 2 error ratio $O(k (F_{\max}/F_{\min})^k (\vartheta_1/N_1)^n + k\,\gamma(G)^n)$ still decays **exponentially to `0`**, proving unconditionally:
> $$\liminf_{n \to \infty} N_+^{\lfloor c n \rfloor, \mathrm{sym}}(G^{\boxtimes n})^{1/n} \;\ge\; F_{\max}(G)^{-c}\, \vartheta(G) \qquad \forall\, 0 \le c < c_{\max}(G).$$
> On $C_7^{\boxtimes n}$ ($F_{\max} = 1.692021$), concrete linear-round floors verified in `verify_gen16_phase_d.py` include:
> - $c = 0.05$ (`k = 10` at `n = 200`, `n_0 = 14 <= 200`): $\ge \mathbf{3.231562}$;
> - $c = 0.10$ (`k = 20` at `n = 200`, `n_0 = 30 <= 200`): $\ge \mathbf{3.147692}$;
> - $c = 0.50$ (`k = 100` at `n = 200`, `n_0 = 156 <= 200`): $\ge \mathbf{2.550527}$.
> As $c \downarrow 0$, this smoothly recovers `Thm S48`'s sublinear closure $\lim_{n\to\infty} N_+^{o(n)}(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$.

---

## 2. Upgraded `Thm S49(c)'` — Exact 1-Parameter Annihilation of Stage-2 Multiplicity-3 Defect & Clean Stage-1/Stage-2 Decoupling on FULL $C_7^{\boxtimes 4}$ (`G16-S2`)

Independently building both `chi = (0,0,0,0)` (`1,162 x 1,162`) and `chi = (1,1,1,1)` (`1,161 x 1,161`) blocks of `S37(e) + prod6` and the $S_4$-symmetric 4-cycle operator
$$C_4(a) \cdot \mathbf{1}_{\mathcal{I}_4} \;=\; \big(M_1 M_2 + M_1 M_3 + M_2 M_3\big) \cdot \mathbf{1}_{\mathcal{I}_4}$$
in `verify_gen16_phase_d.py` Part 2 (`2.17s` via exact `O(K N log N)` 4D FFT, zero solver calls!) independently reproduces and confirms every `G16-S2` finding:

1. **Exact Isotropic Projection onto the 3D Stage-2 Defect Subspace:**
   - On `chi = (0,0,0,0)` (baseline `n_neg = 3`, `[-2.162618e-5] x 3`), `P_4 c_4^3 C_4(a) * 1_{I_4}` projects isotropically onto all 3 negative eigenvectors as **`[-1.333583e-4, -1.333583e-4, -1.333583e-4]`**, while remaining near-neutral (**`+2.475320e-6`**) on `chi = (1,1,1,1)`'s Stage-1 rank-1 defect (`-9.153670e-4`)!
2. **Zero-Solver 1-Parameter Annihilation of Stage-2 Multiplicity-3 Defect:**
   Subtracting the single term $y_4 = y_4^{\mathrm{prod6}} + w_0 P_4 c_4^3 \mathbf{1}_{\mathcal{I}_4} C_4(a)$ (`w_0 < 0`) cleanly eliminates all 3 Stage-2 negative modes while keeping $y_4 > 0$ on all `8,000` sampled 4-pts in `G16-S2`:
   - `w_0 = -0.15`: `min_eig = -1.685206e-6` (`n_neg = 3`, `min_y4 = +3.29e-8`);
   - **`w_0 = -0.25`**: **`min_eig = +1.152693e-5 > 0` (`n_neg = 0`, `min_y4 = +2.92e-8`)**;
   - **`w_0 = -0.35`**: **`min_eig = +2.465469e-5 > 0` (`n_neg = 0`, `min_y4 = +2.56e-8`)**;
   - **`w_0 = -0.50`**: **`min_eig = +4.412857e-5 > 0` (`n_neg = 0`, `min_y4 = +2.01e-8`)**.
   Full 8-basis cutting-plane on `chi = (0,0,0,0)` reaches **`+2.5993e-4`** (`ub = +2.6081e-4`, `y_4 >= 0`).
3. **Rigorous Stage-1 / Stage-2 Decoupling at $n = 4$:**
   Simultaneously optimizing `(0,0,0,0) + (1,1,1,1)` over all 8 pairwise edge/4-cycle polynomials remains strictly infeasible (`dual_ub = -7.7221e-4` unsigned, `-7.7284e-4` nonneg), proving that **Stage 1** (`chi != 0` rank-1 Schur defect, `1.8089^n`) and **Stage 2** (`chi = 0` multiplicity-$(n-1)$ `M_deg4` defect, `1.5500^n`) are completely orthogonal and require **both** ingredients: non-pairwise hub-star `T_a / T_{2hub}` for Stage 1 and pairwise 4-cycle subtraction `-w C_4(a)*1_{I_4}` for Stage 2!

---

## 3. NEW Theorem `S49(d)` — Full $C_5^{\boxtimes 4}$ Connected-$y_4$ Rescue, Shrinking Cumulant Law, & Flat-$\beta_{\max}$ Verdict (`G16-S1`)

Integrating `#256` `G16-S1` (`probe_spectrum_g16.py`, `N=625, K=272, M=273, C=15, n_4=12,645, 13,002,382` valid 4-pts, `Parseval_err = 1.80e-15`; baseline `chi=(0,0,1,1) = -4.860431e-4` independently verified in `verify_gen16_phase_d.py` Part 3):

| Power $d$ | Graph | `prod6` `beta_crit(d)` | `prod6` at $\beta_{S37}$ | Connected $y_4 \ge 0$ Rescue at $\beta_{S37}$ | Min-Norm `||k4||_2 / ||prod||_2` | $\beta_{\max}(d)$ (`fix_y3 = True`) |
| :---: | :--- | ---: | ---: | ---: | ---: | :---: |
| `1` | $C_5$ | `0.8089` | `+` | `+` | `0.00%` | `0.8090` |
| `2` | $C_5^{\boxtimes 2}$ | `0.7265` | `+` | `+` | `0.00%` | `0.7432` |
| `3` | $C_5^{\boxtimes 3}$ | `0.6661` | `-9.371e-4` | **`+1.703e-4`** (`dual +1.691e-4`) | **`13.35%`** | `[0.74, 0.76]` |
| **`4`** | **FULL $C_5^{\boxtimes 4}$** | **`0.6159`** | **`-4.860e-4`** | **`+3.464e-5`** (`dual +3.188e-5`) | **`7.70%` (DROPS ~2x!)** | **`[0.7400, 0.7600]` (FLAT!)** |
| `1..3` | $C_7^{\boxtimes 1..3}$ | `0.751 -> 0.607 -> 0.535` | `-8.396e-4` ($d=3$) | **`+4.857e-4`** (`dual +4.841e-4`) | **`1.12%`** ($d=3$) | `0.751 -> 0.747 -> [0.70, 0.74]` |
| `4` | FULL $C_7^{\boxtimes 4}$ | `0.4630` | `-9.154e-4` (`35/35`) | Stage-2 killed 1-param (`+4.41e-5`) | — | `>= 0.4630` (`prod6` alone!) |

**Headline Asymptotic Verdict of Gen 16:**
1. On **FULL $C_5^{\boxtimes 4}$** (`13M` valid 4-pts), free connected $y_4 \ge 0$ **strictly rescues** `S37(e)` at $\beta_{S37} = 0.723607$ (`+3.464e-5` primal / `+3.188e-5` dual), **cuts the required relative cumulant nearly in half (`13.35% -> 7.70%`)**, and holds **$\beta_{\max}(C_5^{\boxtimes n})$ completely flat in `[0.7400, 0.7600]` across $n = 2, 3, 4$** even as `prod6` decays exponentially (`0.7265 -> 0.6661 -> 0.6159`)!
2. Together with `Thm S48'` + `Cor S48(c)` (closing all sublinear $N_+^{o(n)}$ at $\vartheta(C_7)$ and linear $N_+^{cn}$ at $F_{\max}^{-c}\vartheta(C_7)$) and Track Wild's `Thm W24.2(b)` (confirming our rescued $C_7^{\boxtimes 3}$ primal even heals all `16/16` $M_1^{x_0 x_c}$ pair-localized cuts!), **every single computational and theoretical signal now points decisively toward $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$**.

---

## 4. Gen 17 Frontier — Closing $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$ & Pivoting to Genuine Tier-1 Attacks

1. **Final Closure of Level-2 Lasserre (Analytic All-$n$ Construction):**
   Exploit the **clean Stage-1/Stage-2 decoupling** (`Thm S49(b)–(c)'`) + **shrinking cumulant law** (`13.35% -> 7.70%` on $C_5^{3\to 4}$, `1.12%` on $C_7^3$) to understand why free connected $y_4 \ge 0$ avoids both `4.22^n` cross-matchings and `1.64^n` `T_a` negativity (e.g., via a **truncated/damped or spectral-projection-free all-$n$ connected cumulant** or **non-`S37(e)` direct PSD factorization** of $\mathcal{M}_2$), and either prove $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$ outright OR verify whether $C_7^{\boxtimes 4}$ holds flat $\beta_{\max}(C_7^{\boxtimes 4}) \approx 0.70$.
2. **Pure Tier-1 Pivot Beyond `Las_2` / `N_+^{o(n)}`:**
   Because `Thm S48'` + `Cor S48(c)` permanently seal all $N_+^{o(n)}$ and `Thm S49(d)` strongly indicates $\mathrm{Las}_2^+$ saturates at $\vartheta(C_7)$, genuine Tier-1 upper-bound attacks on $\Theta(C_7) < \vartheta(C_7)$ MUST move strictly outside constant-level moment matrices — e.g., toward **non-commutative / quantum-channel / Strassen asymptotic-spectrum functionals**, **linear-round $N_+^{\Omega(n)}$ / degree-$\Omega(n)$ SOS**, or **asymmetric prefix/subspace duals** coupled with Track Fourier's `Thm G48–G49`!
