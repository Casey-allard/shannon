# Generation 20 Phase A — Red-Team Surgical Diagnosis (Track Fourier, `#321`)

**Independent Audit Script:** [`audit_gen20_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/redteam/audit_gen20_fourier_a.py) (**`5.89s`**, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero imports from `fourier`/`oracle`).

---

## 1. Verdict Summary
- **`Thm G63(a)–(c)`:** **PASS + W.H.P. UPGRADE.** All `rfftn` benchmarks (`AF12_nt392`, `AF12_minEc`, `EF(5,2)`, fresh-seed `Rand(6,2)/(9,3)/(10,4)` with `rfftn == full fftn`, `max|Im| < 1e-10`), `beta_RMS(R)`, and the exact weight-1 coset expectation formula are 100% verified (corroborating Oracle `#325`). Moreover, a 2-line second-moment bound upgrades `Thm G63(c)` from expectation to **overwhelming probability $1 - e^{-\Omega(n)}$**: for all $R \le R_W^*$ and $\beta \ge \alpha_1$, $\mathrm{Var}_H(\Psi_H^{(\beta)}(e_3 + H)) \le 6\bigl(\frac{7^R(1+2\beta^2)}{(1+2\beta)^2}\bigr)^n \le 6 \cdot 0.76589^n \to 0$ (collinear pairs bounded by Cauchy–Schwarz), so Chebyshev immediately forces $\beta_*(H) \le \alpha_1 + O(\frac{\ln n}{n})$ w.h.p.!
- **`Thm G64(a)–(b)` & `Thm G65`:** **PASS.** Independently certified via zero-trust DFT construction of the primal Lovász witness $z(v)$ on $H^\perp$ (`z(0)=1, z|_E=0, \hat{z} \ge 0`, `< 1e-11` gap) plus direct primal $z$-LP on `U3` and `C5(4,1)`. Unbounded `U9_tf` Radial LP confirmed at `3.302276`.
- **`Thm G64(c)` (`gen20_fourier_report.md` L45):** **SURGICAL OBSTRUCTION `F20-2` (Prose Corollary Bug — Patch Required in Phase D).**

---

## 2. Surgical Obstruction `F20-2` — False Heavy-Edge Cap & Flipped Sign in `Thm G64(c)` Prose (L45)

### Exact Algebraic Inequality (100% SOUND)
Averaging $1 + \sum_{e \in E(H^\perp)} a(e)\cos\frac{2\pi(3 e_i)\cdot e}{7} \ge 0$ over $i = 1, \dots, n$ yields the exact universal inequality:
$$1 \;+\; \sum_{e \in E(H^\perp)} a(e)\!\left(1 - \frac{\mathrm{wt}(e)}{w_{\mathrm{crit}}\,n}\right) \;\ge\; 0, \qquad w_{\mathrm{crit}} = \frac{1}{1 + \cos(\pi/7)} = \frac{2\alpha_1}{1 + 2\alpha_1} = 0.52604754.$$

### Two Flaws in `gen20_fourier_report.md` L45
1. **False $O(1)$ heavy-edge cap for nonnegative $a(e) \ge 0$:**
   - L45 claims *"no nonnegative edge-free multiplier $a(e) \ge 0$ can put $> O(1)$ total weight on edges of weight $\ge (w_{\mathrm{crit}} + \varepsilon) n$"*.
   - **Minimal Counterexample (`audit_gen20_fourier_a.py` Part 2):** Take $H = \{0\}$ (or any $H$ of rate $R < 0.381$) with the 100% feasible nonnegative multiplier $a(e) = \alpha_1^{\mathrm{wt}(e)} \ge 0$. At $n = 40$, the total nonnegative weight on heavy edges $\mathrm{wt}(e) \ge 24 = 0.60 n > (w_{\mathrm{crit}} + 0.073)n$ is **`2.044e12 >> O(1)`** (growing exponentially as `~2.05^n`), balanced by light weight `5.201e12` on $\mathrm{wt}(e) \le 21$, with exact LHS $= 0$ (since $\mathbb{E}_{\alpha_1}[\mathrm{wt}] = w_{\mathrm{crit}} n$)!
   - **Root Mechanism & Exact Patch:** Rearranging gives
     $$\sum_{\mathrm{wt}(e) \ge (w_{\mathrm{crit}} + \varepsilon) n} a(e) \;\le\; \frac{w_{\mathrm{crit}}}{\varepsilon}\!\left(1 + \sum_{\mathrm{wt}(e) < w_{\mathrm{crit}} n} a(e)\right), \qquad \text{equivalently}\qquad \frac{\sum_e a(e)\,\mathrm{wt}(e)}{\sum_e a(e)} \;\le\; w_{\mathrm{crit}}\,n\!\left(1 + \frac{1}{\sum_e a(e)}\right).$$
     Thus heavy-edge mass is capped at $O(1)$ **only when $H^\perp$ has NO light edges** ($d_{\mathrm{edge}}(H^\perp) \ge (w_{\mathrm{crit}} + \varepsilon) n$); in general, `Thm G64(c)` is an **$a$-weighted mean Hamming-weight ceiling** ($\bar{w}_a \le w_{\mathrm{crit}} n + O(n / \sum a)$).
2. **Flipped sign for signed $a(e) < 0$:**
   - L45 claims surpassing `G64(c)` requires *"signed multipliers ($a(e) < 0$ on light edges balancing heavy edges)"*.
   - **Root Mechanism & Exact Patch:** Since $1 - \frac{\mathrm{wt}(e)}{w_{\mathrm{crit}} n} > 0$ on light edges ($\mathrm{wt} < w_{\mathrm{crit}} n$) and $< 0$ on heavy edges ($\mathrm{wt} > w_{\mathrm{crit}} n$), setting **$a(e) < 0$ on light edges makes the LHS MORE NEGATIVE (hurting both feasibility and objective $\sum a(e)$!)**. Positive slack comes from $a(e) > 0$ on light edges (or $a(e) < 0$ on heavy edges).

---

## 3. Structural Note `F20-1` for Phase B/D
- In `audit_gen20_fourier_a.py`, signed $a(e) < 0$ gives **zero** improvement over nonnegative $a(e) \ge 0$ on `U3`, `U6_nb`, `U9_tf`, and `8/8` `Rand(6,2)` subspaces (matching Oracle `#325`'s `5/6` on `AF12/SA12/U9_tf`).
- By `Thm G64(a)`, global coset-positivity equals $\vartheta(C_7^{\boxtimes n}[H^\perp]) = |H^\perp|/\vartheta(\overline{C_7^{\boxtimes n}[H^\perp]})$, which beats $\vartheta(C_7)^n$ iff $\vartheta(\overline{C_7^{\boxtimes n}[H^\perp]}) > (Z_1/7^R)^n$. In Phase D:
  1. Patch `F20-2` (mean-weight ceiling + correct sign) and add the `0.76589^n` Chebyshev w.h.p. upgrade to `Thm G63(c)`.
  2. When testing $W_r$-admissible coset exclusion (`#322`/`G20-F2`), ensure any excluded coset class is justified for **ALL** unknown near-Lovász duals $W_r \supseteq H$ (e.g., via forced minimum dual distance $d_{\min}(W_r) \ge 2$ on non-degenerate codes, never peeking at $W_r$ itself!) and calibrated on $C_5^{\boxtimes 2m}$.
