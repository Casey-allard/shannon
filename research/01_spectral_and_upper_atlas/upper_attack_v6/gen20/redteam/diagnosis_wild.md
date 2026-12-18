# Generation 20 Phase A — Red-Team Surgical Diagnosis (Track Wild, `#323`)

**Independent Audit Script:** [`audit_gen20_wild_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/redteam/audit_gen20_wild_a.py) (**`0.45s`**, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero imports from `wild`/`oracle`).

---

## 1. Verdict Summary
- **`Thm W28.1(a)–(c)`:** **PASS (100% SOUND).** Independently verified cyclotomic cubic $N(\beta) = \beta^3 - 2\beta^2 - \beta + 1$, root–eigenvalue self-duality, exact Galois-norm conservation (`err = 4.4e-16`), Fano-cube identity (`6.7e-16`), `EF(5,2)` & `EF(7,3)` integer orbit sums and all-coset polynomial identities, tri-root projections (`alpha_2: 2,294/5,050`, `alpha_3: 3,205/5,151`; confirmed `min_EGC10 = 0.0` so `E_req` vs `max(0, E_req)` agrees identically on linear codes), and the `4,822 / 5,287` (`91.20%`) overconcentration vs `465 / 15,476` (`3.00%`) `Rand-H` core dichotomy.
- **`Thm W28.2(a)–(b)`:** **PASS (WITH MINOR PRECISION POLISH `W20-1`).** Independently verified exact nonlinear PSCP & $\beta$-polynomial identities (`< 1e-13`) on both `S_10` and an independent non-optimal nonlinear independent set `S_7_alt`, plus all nonlinear `c = 1` kills (`4,474/15,476`, `337/5,050`, `1,367/5,151`, `453` $p_0 = 0$ survivors).
- **`Thm W28.3(a)–(c)`:** **PASS (WITH TINY DOCSTRING TYPOS `W20-2`).** Independently constructed the rank-5 Lovász representation $V \in \mathbb{R}^{5 \times 7}$ and verified $\langle h, v_i \rangle^2 \equiv 1/\vartheta(C_7)$ to `1e-13`, non-Pisot cubic roots `[-11.59179, +1.27413, +3.31767]`, and `C_5` degree-3 Nullstellensatz `G1` failure.

---

## 2. Minor Precision Polishes for Phase D
1. **`W20-1` (`gen20_wild_report.md` L48 — "nonzero" vs "large" Fourier modes):**
   - L48 states that $\mu_I(T_n(q^*)) \ge \mu_I(0)\cdot 7^{n E_{\mathrm{box}}(q^*) - o(n)}$ with $\mu_I(w) \le \mu_I(0)$ *"forces at least $7^{n E_{\mathrm{box}}(q^*) - o(n)}$ distinct **large** Fourier modes in $T_n(q^*)$"*.
   - **Patch:** Replace **"large"** with **"nonzero"**! When $H_{\mathrm{type}}(q^*) > E_{\mathrm{box}}(q^*)$, $\mu_I$ could distribute its mass evenly across all $7^{H_{\mathrm{type}}(q^*) n}$ modes in $T_n(q^*)$, each of exponentially small size $7^{-(H_{\mathrm{type}} - E_{\mathrm{box}})n}\mu_I(0) \ll \mu_I(0)$. Only the **support cardinality** $|\mathrm{supp}(\mu_I) \cap T_n(q^*)| \ge \mu_I(T_n(q^*))/\mu_I(0) \ge 7^{n E_{\mathrm{box}}(q^*) - o(n)}$ is forced unconditionally.
2. **`W20-2` (`verify_gen20_wild.py` docstrings only — report is already exact):**
   - L46 & L452 write `G_M = (1 - TH7^{-n}) I_M + TH7^{-n} J_M` instead of `G_proj = (1 + 1/(TH7^n - 1)) I_M - 1/(TH7^n - 1) J_M` (the code on L458 already uses the exact right eigenvalue `(T - M)/(T - 1)`!).
   - L51 writes `"Degree-2"` instead of `"Degree-3"` (L481 & L502 already state `"degree-3"`).

---

## 3. Strategic Phase B/D Guidance (Integrating Oracle `#327`)
- Oracle `#327` (`W20-P1(b)`) proved that positive primal Krawtchouk resonance concentrates at **bulk** Hamming weights (`w = 5/7` on `EF(7,3)`, `w = 6/8` on `EF(8,4)`), NOT minimum distance `d_U`.
- For Phase D (`#324`), test cleanly whether simultaneous multi-shell coupling of the three $C_7$-exclusive tri-roots ($\beta = 1, \alpha_2, \alpha_3$) + `W27.1(c)'` support expansion shrinks the `3.00%` (`465`-point) `Rand-H` core, OR whether a joint distribution over the three shells (`b=1` interior core + `a2` $p_2=0$ + `a3` $p_1=0$) remains consistent with all single-shell Poisson/Galois bounds — in which case characterize that exact consistency barrier cleanly!
