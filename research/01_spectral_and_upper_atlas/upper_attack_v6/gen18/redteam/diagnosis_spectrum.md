# Generation 18 Phase C — Surgical Obstruction Diagnosis (Track Spectrum, `#287`)

**Independent Audit Script:** [`audit_gen18_spectrum_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/redteam/audit_gen18_spectrum_a.py) (`0.22s`, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings).

---

## 1. Overall Phase A Verdict
- **`Thm S52(a)–(c)`:** **CORE SOUND & VERIFIED TIER 2** (with 1 minor wording fix `S-1` in Item 2). Independently verified ALL 4 Degree-3 terms (`r^2*sv == 1.000000` on $C_5, C_7$), Sanov cusps (`1.341624`, `1.395296`), AND direct full-matrix verification of `Thm S52(b)` (`C_5 >= 2.017900`, `C_7 >= 2.664835` all-$n$ `Las_2^+` lower bounds) on $C_5^{1..3}$ and $C_7^{1..2}$ (`min_eig/(P_un*c) > +0.51`).
- **`Thm S53(a)`:** **100% SOUND** (exact 64-corner multilinear positivity of $P_{\mathrm{clean}}(a)$: `+0.387230` on $C_5^{\boxtimes n}$, `+0.001301` on $C_7^{\boxtimes n}$ for all $n \ge 1$).
- **`Thm S53(b)` (High-Weight $C_5^{\boxtimes n}$ Closure for $w(\chi) > 0.4353 n$): FALSIFIED AS STATED BY TWO CRITICAL OBSTRUCTIONS (`S-2` & `S-3`) — REQUIRES PHASE D REPAIR!**
- **`Thm S54(a)–(c)`:** **100% SOUND & VERIFIED TIER 2** (exact rank-3 `M_deg4(E)(0)` top eigenvalue `5.587740`, single-block Gram cumulant `k_4^{v,chi}` decay bases `0.6630^n / 0.7256^n / 0.6000^n` on $C_5$ & `0.4736^n / 0.5183^n / 0.4286^n` on $C_7$, exact `Las_2^+(C_7^2) = 10.008713`).

---

## 2. Surgical Obstructions & Concrete Phase D Repair Targets

### Obstruction S-1 (Minor Wording Fix in `Thm S52(a)` Item 2 — `M_3pt` Operator Norm vs Lower Bound)
- **Exact collapse point:** `gen18_spectrum_report.md` L16 states that the 3-point overlap matrix has *"operator norm $\le O(\beta)$ uniformly in $n$"*.
- **Counterexample (`audit_gen18_spectrum_a.py` Audit 1A):** On $\chi \neq 0$, $\lambda_{\max}(M_{3\mathrm{pt}}(\chi))/(P_{\mathrm{un}} c \beta)$ grows exponentially as $\Theta(\vartheta(G)^n)$ (`C_5^2: +4.477`, `C_5^3: +11.979`, `C_7^2: +13.715`), while $\lambda_{\min}$ stays $-O(1)$ (`-2.78 -> -3.30` on $C_5$, `-3.49` on $C_7$).
- **Root mechanism:** In $c(1 - a(s))$, the $+c$ part contributes a **PSD** rank-2 matrix $M_{3\mathrm{pt}}^{(+)}(\chi) \succeq 0$ of top eigenvalue $\Theta(\beta \vartheta(G)^n)$, whereas $-c a(s)$ has operator norm $\le O(\beta)$.
- **Concrete Phase D patch:** Replace *"operator norm $\le O(\beta)$"* with the exact PSD decomposition $M_{3\mathrm{pt}}(\chi)/(P_{\mathrm{un}} c) = M_{3\mathrm{pt}}^{(+)}(\chi) - M_{3\mathrm{pt}}^{(a)}(\chi)$ with $M_{3\mathrm{pt}}^{(+)} \succeq 0$ and $\|M_{3\mathrm{pt}}^{(a)}\|_{\mathrm{op}} \le O(\beta)$, giving $\lambda_{\min}(M_{3\mathrm{pt}}(\chi)/(P_{\mathrm{un}} c)) \ge -O(\beta)$. **`Thm S52(b)` is completely unaffected and 100% sound.**

### Obstruction S-2 (CRITICAL — Unclipped `y_4^{Pcl+Res0}` in `Thm S53(b)` Goes Exponentially Negative on $C_5^{\boxtimes n}$, Violating `Las_2^+` Nonnegativity!)
- **Minimal counterexample (`audit_gen18_spectrum_a.py` Audit 2A):** Take the explicit valid independent 4-set $S \in \mathcal{I}_4(C_5^{\boxtimes n})$ ($n \ge 3$) with:
  - Coord 0: $(0, 0, 1, 3)$ (where $\mathrm{tab}_5[0,0,1,3] = -1.055728 < 0$);
  - Coords 1–2: $\{(0,0), (1,2), (2,4), (3,1)\} \in \mathcal{I}_4(C_5^{\boxtimes 2})$ ($\mathrm{tab}_5^{\otimes 2} = +0.106431 > 0$);
  - Coords $3..n-1$: $(0, 0, 0, 0)$ (where $\mathrm{tab}_5[0,0,0,0] = 3.042572$ and $r_5 \cdot \mathrm{tab}_5[0,0,0,0] = \mathbf{1.360680 > 1}$!).
  At $\beta = 0.50$, $P_{\mathrm{clean}}(a) = +1.6331$ is fixed, while $\frac{c}{1-\beta} T_a(S)$ diverges exponentially to $-\infty$ as **`-const * 1.360680^n`**:
  $$y_4^{\mathrm{Pcl+Res0}}(S)/(P_{\mathrm{un}} c^3) \;=\; +1.619\,(n=4) \;\to\; +1.472\,(n=12) \;\to\; \mathbf{-0.255}\,(n=20) \;\to\; \mathbf{-39.442}\,(n=30) \;\ll\; 0!$$
- **Root mechanism:** Because $T_a(S)$ takes negative values on valid 4-tuples and grows as $1.360680^n$ on shared coordinates, unclipped $y_4^{\mathrm{Pcl+Res0}}$ violates $y_4 \ge 0$ for any $\beta_n = e^{-o(n)}$. Thus `Thm S53(b)` (even after fixing `S-3`) certifies PSD only for **signed $\mathrm{Las}_2$**, NOT nonnegative **$\mathrm{Las}_2^+$**, unless the clipping perturbation $\Delta_{\mathrm{clip}} = \max(0, -y_4^{\mathrm{Pcl+Res0}})$ is bounded in worst-case block operator norm!
- **Concrete Phase D patch:** Clearly separate (1) **signed $\mathrm{Las}_2$** high-weight closure for unclipped $y_4^{\mathrm{Pcl+Res0}}$ from (2) **nonnegative $\mathrm{Las}_2^+$**, where a worst-case block operator-norm bound on $\Delta_{\mathrm{clip}}$ (or a strictly nonnegative cumulant substitute) is required.

### Obstruction S-3 (CRITICAL — `Thm S53(b)` Omitted the $S_4$-Symmetrization Remainder `1_{I_4} * R_extra`, Whose `c = 1` Mask Norm Is `1.00904 > 1` and Grows on `chi = 1^d`!)
- **Exact collapse point:** Decomposing $P_{\mathrm{clean}}(a)$ in pair-pair coordinates $(u, v) = (r_i, r_j)$ gives
  $$P_{\mathrm{clean}}(a) \;=\; \prod_6(1-a) \;-\; (1-a_0)(1-a_1)\,C_4^{(\mathrm{cross})} \;-\; R_{\mathrm{extra}},$$
  where $R_{\mathrm{extra}} := a_0 a_1 \bigl[a_2 a_3(1-a_4-a_5) + a_4 a_5(1-a_2-a_3)\bigr]$ is required to make $P_{\mathrm{clean}}$ $S_4$-symmetric. `verify_gen18_spectrum.py` ONLY audited `1_{I_4} * C_4^{(cross)}` (`w_C45`, `c=1: 0.8657 < 1`) and **completely omitted `1_{I_4} * R_extra`**!
- **Counterexample (`audit_gen18_spectrum_a.py` Audit 2B):**
  - Across the 6 monomials of $R_{\mathrm{extra}}$ and 16 `E`-masks, the 1D singular values are: **`c = 0: 1.32550`**, **`c = 1: 1.00904 > 1`**, **`c = 2: 0.61480 < 1`**!
  - Direct exact evaluation of $r^{2d} (\mathbf{1}_{\mathcal{I}_4} R_{\mathrm{extra}})$ on $C_5^{\boxtimes d}$ at $\chi = (1,\dots,1)$ shows its negative eigenvalue **GROWS** (not decays!):
    $$\lambda_{\min}\bigl(r^{2d}\,\mathbf{1}_{\mathcal{I}_4} R_{\mathrm{extra}}\bigr)\Big|_{\chi=1^d} \;=\; -0.01004\,(d=2) \;\to\; -0.04277\,(d=3) \;\to\; \mathbf{-0.07914}\,(d=4)!$$
  - Hence the 1D-mask proof of `Thm S53(b)` **fails** on $c = 1$-dominated blocks (including $\chi = (1,\dots,1)$!), invalidating the claimed $w(\chi) > 0.4353\,n$ threshold!
- **Concrete Phase D patch (salvages `1 - e^{-\Omega(n)}` high-weight closure cleanly!):**
  Because **`c = 2` contracts strongly (`0.61480 < 1`)** for EVERY monomial & EVERY `E`-mask of $R_{\mathrm{extra}}$ (alongside `Ta <= 0.5778`, `C_4 <= 0.6336`), replace the single-parameter $w(\chi) > 0.4353\,n$ condition with the exact **two-weight `(w_1, w_2)` contraction region**:
  $$1.3255^{n - w_1 - w_2} \cdot 1.00904^{w_1} \cdot 0.61480^{w_2} \;<\; 1 \quad\Bigl(\text{at typical } (\tfrac{1}{5}, \tfrac{2}{5}, \tfrac{2}{5}):\; \mathbf{0.874^n \to 0}\text{ — STILL closes } 1 - e^{-\Omega(n)}\text{ of ALL } 5^n\text{ blocks!}\Bigr),$$
  and explicitly verify ALL 6 monomials $\times$ 16 masks of $R_{\mathrm{extra}}$ (plus the $C_7^{\boxtimes n}$ companion for Phase B!).
