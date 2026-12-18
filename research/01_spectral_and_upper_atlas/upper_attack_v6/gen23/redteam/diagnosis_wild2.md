# Gen 23 Phase A Surgical Audit — Track Wild2 (`#397`)

**Audit Script:** [`audit_gen23_wild2_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/redteam/audit_gen23_wild2_a.py) (`0.10s`, `1T`, `prlimit --as=2147483648`, `-B -u -W error`, exit `0`, zero warnings, zero imports from `gen23/wild2/`).

## Verdict: **CORE MATHEMATICS PASS (3/3 Theorems Verified — Landmark Tier-2 3-Tensor Collapse!); 1 Tiny Docstring Polish (`W2-23-1`)**

---

## 1. Independent Verification Summary

1. **`Thm W2-12(a)–(c)` (Exact Maximal `G3`-Closed 3-Tensors $\mathcal{E}_{ab}^+(G)$, Geometric-Rank Fiber Peeling, & Universal Collapse of ALL $\zeta^\theta, F_\theta$ to $\ge H_f(C_7) = 3.5$) — 100% AIRTIGHT PASS:**
   - **(a) Exact Maximality:** Confirmed `W_3` (`210` free on $C_7$, `90` on $C_5$) fails `G3` at $n = 2$; any support with triples having `12=N, 13=N, 23=N` fails `G3` at $n = 3$; conversely $\mathcal{E}_{12}^+(G)$ (`112` free on $C_7$, `60` on $C_5$, `224` on $C_7^c$) satisfies exact strong-product closure $\mathcal{E}_{12}^+(G)^n \subseteq \mathcal{E}_{12}^+(G^{\boxtimes n})$ for all $n \ge 1$ (exhaustively checked on $C_5^{\boxtimes 2}, C_7^{\boxtimes 2}$).
   - **(b) 6-Line Geometric-Rank Fiber Peeling (`gr_F(T) >= minrk_F(G)`):** Hand-audited airtight (including adversarial singular-$L$ check on $\mathcal{E}_{12}^+(C_7)$ with rank-4 clique-cover $L$: on $H_0 = \{z_0 + z_1 = 0\}$, $\operatorname{codim}(H_0) = 1 \ge \operatorname{minrk}(C_7[\{0,1\}])$, $\operatorname{rk}(M(z)) \ge \operatorname{minrk}(P_5) = 3$, summing to $\ge 4 = \operatorname{minrk}(C_7)$).
   - **(c) Universal Collapse of $\zeta^\theta, F_\theta$ ($\forall \theta \in \Delta_3$) to $\ge H_f^{\mathbb{F}}(G)$:** Hand-audited every link:
     * 2-simplex integration ($\mathrm{Unif}(\Delta_3)$ marginal CDF $2x - x^2 \le 2x$) $\implies \operatorname{rk}_G(S) \ge \frac{1}{2}\operatorname{sr}(S) \ge \frac{1}{2}\operatorname{gr}(S)$;
     * LP-dual Jensen $\implies \zeta^\theta(S) \ge \operatorname{rk}_G(S)$ (verified on $W$-state: `1.5 < 1.88988`);
     * Kempf–Ness / Derksen–Makam $\implies F_\theta(S) \ge \operatorname{rk}_G(S)$ over $\mathbb{C}$;
     * Gen 1 `spectrum` Thm 1 / Bukh–Cox recursion $\operatorname{minrk}_{\mathbb{F}}(G^{\boxtimes k}) \ge H_f^{\mathbb{F}}(G)^k$ yields $\zeta^\theta(T) \ge F_\theta(T) \ge \widetilde{\operatorname{rk}}_G(T) \ge \widetilde{\operatorname{sr}}(T) \ge \widetilde{\operatorname{gr}}(T) \ge H_f^{\mathbb{F}}(G)$ (`3.5` on $C_7$, `2.5 > sqrt(5)` on $C_5$).

2. **`Thm W2-13(a)–(c)` (Analytic-Rank `G3` Refutation, Extension Collapse, & $\mathcal{W}_3(C_5)$ Border-Rank Divergence) — PASS:**
   - **(a)** Verified `T_r = (I_r \otimes e_1) \oplus (e_1 \otimes I_r)` exact `G3` refutation over $\mathbb{F}_7$ at $r = 8$ (`8.6030 < 11.2099`, raw & normalized).
   - **(b)** Finite-field peeling bound $\operatorname{bias}_{\mathbb{F}_q}(T) \le 2^{|V|} q^{-\operatorname{minrk}_q(G)}$ and $\mathbb{F}_{q^m}$ extension collapse to $\operatorname{gr}_{\overline{\mathbb{F}_q}}(T)$ airtight.
   - **(c)** Independently verified exact algebraic impossibility of exact `sr = 2` in $\mathcal{W}_3(C_5)$ AND closed-form border-`sr = 2` sequence $T_\varepsilon$ (`diag_err = 0`, `max_IS_err = eps`, `||T_eps||_F = sqrt(2)/eps^2`).

3. **`Thm W2-14(a)–(b)` (Active-Mean Non-IS Saturation & Intermediate $U^3$ Rigidity) — PASS:**
   - **(a)** Independently verified Galois-conjugate product witness $q = \delta_0 + \alpha_1 \delta_{\pm 3}$ (`min(q_hat) = 0.00`, asymptotic base `0.8 * 5.493959 / TH7 = 1.324776^d` while $\rho_d \to 1$), permanently sealing active-mean $L^2$ bounds (`2.1099 < 2.8019`).
   - **(b)** Fresh-seed check (`rng = 9923`) independently reproduces $U^3(S_n)/U^3(\text{Rand}) = \text{2.15x, 2.43x, 9.97x}$ across $n = 2, 3, 4$.

---

## 2. Tiny Docstring Polish for Phase D (`W2-23-1`)
- **`verify_gen23_wild2.py` docstring L20:** Says `with Theta(1/eps) norm blowup`, whereas code (L356, L364) and report (L25, L71) have exact `||T_eps||_F = sqrt(2)/eps^2 = Theta(1/eps^2)`. (Also docstring L27 `1.99x -> 2.44x -> 9.97x` vs report L96–98 `2.13x -> 2.45x -> 9.92x`.) Zero mathematical impact.
