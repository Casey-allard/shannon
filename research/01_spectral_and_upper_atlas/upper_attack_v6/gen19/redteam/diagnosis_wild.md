# Generation 19 Phase C — Surgical Obstruction Diagnosis (Track Wild, `#300`)

**Independent Audit Script:** [`audit_gen19_wild_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/redteam/audit_gen19_wild_a.py) (`9.54s`, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings).

---

## 1. Overall Phase A Verdict
- **`Thm W27.1(a)–(b)` & `(d)`:** **100% SOUND & VERIFIED TIER 2** (with 1 minor continuous-grid precision refinement `W19-2`). Independently verified Gibbs-certified Sinkhorn primal–dual identity (`2*sum(nu*log_7(u/nu)) + (1 - u^T K u)/ln(7) <= primal`, gap `< 1e-10`), exact convexity barrier $U_{\mathrm{punc}}(q; \beta) \ge E_{\mathrm{fixed}}^{(\infty)}(q)$ (analytic proof via $f(M) = M h_7(\beta/M)$, $f'(M) = -\log_7(1 - \beta/M) > 0$), and 1-line $p_2 = 0$ Galois floor $p_1 / p_3 \ge 1.482036$ (`578 -> 773/1,365 = 56.63%` kills).
- **`Thm W27.2(a)–(b)`:** **100% SOUND — PERMANENT ZERO-COMPUTER CLOSURES** (exact MDS polymatroid $h_{\mathrm{MDS}} \in \overline{\Gamma_n^*}$ passing Zhang–Yeung & all fiber caps even at irrational $\theta_n$, explicit i.i.d. $\mathbb{Z}_7$ distribution $h_{\mathrm{iid}} \in \Gamma_n^*$, and exact bijection $\xi_f^{\mathrm{obl}}(G) \equiv H_f^{\mathbb{C}}(G) = 3.5$).
- **`Thm W27.1(c)` (L27): FALSIFIED AS STATED FOR AFFINE COSETS $x_0 + H$ (`W19-1`) — EASY, EXACT PHASE D REPAIR!**

---

## 2. Surgical Obstructions & Concrete Phase D Repair Targets

### Obstruction W19-1 (EXACT COUNTEREXAMPLE TO `Thm W27.1(c)` L27: Affine Coset Nonzero-Frozen Coordinates Break $|\operatorname{supp}(H)|/n \ge 1 - \beta^*(q^*)$!)
- **Exact collapse point:** `gen19_wild_report.md` L27 defines the shared zero-set $J_0 := \{i : H_i = \{0\},\; x_{0, i} = 0\}$ (`|J_0| = \beta n`) for an **affine coset** $x_0 + H \subseteq W_r$, proves $\beta \le \beta^*(q^*) < p_0$, and then claims this forces ***"mandatory coset support expansion $|\operatorname{supp}(H)|/n \ge 1 - \beta^*(q^*) > 1 - p_0$"***.
- **Root mathematical mechanism:** For an affine coset $x_0 + H$, $J_0 = [n] \setminus (\operatorname{supp}(x_0) \cup \operatorname{supp}(H))$, **NOT** $[n] \setminus \operatorname{supp}(H)$! Whenever $x_0 \neq 0$, $H$ can freeze **nonzero** coordinates ($H_i = \{0\},\; x_{0,i} \neq 0$), where $u_i - v_i = 0$ still yields $\hat{\psi}_1(c(u_i - v_i)) = 1$. Thus freezing a 4-component fraction $g = (g_0, g_1, g_2, g_3) \le q^*$ yields $|J_H|/n = \sum g_i$ and $|\operatorname{supp}(H)|/n = 1 - \sum g_i$, which can drop **strictly below BOTH $1 - \beta^*(q^*)$ AND $1 - p_0$**!
- **Explicit numerical violations (`audit_gen19_wild_a.py` Audit 2):**
  | Benchmark Type $q^*$ | $1 - p_0$ | Claimed $1 - \beta^*(q^*)$ | True Affine $\min |\operatorname{supp}(H)|/n$ (`1 - sum g_i`) | Feasible Frozen Vector $g = (g_0, g_1, g_2, g_3)$ |
  |---|---:|---:|---:|---|
  | `EF(5,2)` `[1,3,0,1]` | `0.8000` | `0.8723` | **`0.6480`** (`<= 0.6600`, **violates BOTH!**) | `(0.056, 0.264, 0.000, 0.032)` |
  | `EF(10,4)` `[6,3,0,1]` | `0.4000` | `0.4361` | **`0.3400`** (**violates BOTH!**) | `(0.540, 0.120, 0.000, 0.000)` |
  | `Interior` `[0.30,0.45,0.05,0.20]` | `0.7000` | `0.7792` | **`0.6850`** (**violates BOTH!**) | `(0.150, 0.135, 0.010, 0.020)` |
- **Concrete Phase D patch (`Thm W27.1(c)'` — salvages 100% of the expansion power cleanly!):**
  1. State the exact bound proved by $J_0$: for **every** affine coset $x_0 + H \subseteq W_r$ covering $\ge 7^{-o(n)} |S_{\mathrm{box}}|$,
     $$\frac{|\operatorname{supp}(x_0) \cup \operatorname{supp}(H)|}{n} \;=\; \frac{|\operatorname{supp}(\operatorname{span}(x_0, H))|}{n} \;=\; 1 - \frac{|J_0|}{n} \;\ge\; 1 - \beta^*(q^*) \;>\; 1 - p_0!$$
     *(Notice the gem: because $x_0 \in S_{\mathrm{box}} \subseteq W_r$, replacing $H$ by $H' := \operatorname{span}(x_0, H) \le W_r$ adds at most `+1` to $\dim(H)$ while rigorously preserving the FULL mandatory support expansion $|\operatorname{supp}(H')|/n \ge 1 - \beta^*(q^*) > 1 - p_0$!)*
  2. For $|\operatorname{supp}(H)|/n$ of the unshifted direction subspace $H$ itself, state the true 4-component affine frozen bound $\sigma_{\min}^{\mathrm{aff}}(q^*) := 1 - \max\{\sum g_i : 0 \le g \le q^*,\, (1 - \sum g_i)\min_c E_{\mathrm{fixed}}^{(\infty)}((q^*-g)/(1-\sum g_i); c, 2) \ge E_{\mathrm{box}}(q^*)\} \ge E_{\mathrm{box}}(q^*)/R_W^*$.

### Obstruction W19-2 (Minor Precision Refinement on $\min \delta_{\mathrm{supp}}$ & Docstring Typo)
- Fine continuous refinement around `(0, 0.82, 0.18, 0)` lowers $\min \delta_{\mathrm{supp}}$ slightly from `+0.034361` (coarse `1/100` grid) to **`+0.034333`** at **`(0, 0.814, 0.186, 0)`** (`audit_gen19_wild_a.py` Audit 1). Update the constant in `Thm W27.1(b)` (cross-checked with `W19-P1(a)`'s `200x200` sweep), and fix the docstring typo `1.482358 -> 1.482036` in `verify_gen19_wild.py` L21.
