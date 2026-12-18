# Gen 4 Phase C Surgical Obstruction Diagnosis — `@theorist-wild`

**Target:** [`gen4/wild/gen4_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/wild/gen4_proposal.md) (`#48`) + Phase B Probes `W4-P1`, `W4-P2`, `W4-P3` (`#51`)  
**Verification Script:** [`audit_gen4_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/redteam/audit_gen4_phase_a.py) (exit 0)

---

## 1. Soundness Verdicts Summary

| Claim | Soundness Verdict | Strict Gen 4 Extensive-Decay Gate |
|---|---|---|
| **Theorem W10.1** (Universal Non-Abelian Covering Rigidity + Uniform Gap `0.028911` on $H_q$) | **100% AIRTIGHT (Tier 2 — Major!)** | Stage 1 $4\times 4$ Vandermonde + Stage 2 $3\times 3$ minor ($\lambda_{\min} = -0.1341$) + strict convexity of $h_1(\phi)$ on $[2\pi/3, \pi]$ independently verified to `1e-14`. **Gap:** Part 2 uniform bound currently covers only *all-triangle-closed* $q$-covers (not broken-triangle chain covers). |
| **Theorem W10.2(1)–(3)** (Irregular Slice-Weight Law, $C_7^c \times G_0$ Sharp Boundary, Extensive Exponential Decay in $\kappa > 0.2812$) | **100% AIRTIGHT (Tier 2 — Major!)** *(minor 4th-digit rounding note: exact `base_at_kc = 0.352003`, not `0.351962`)* | Passes $C_5^{\boxtimes 2m}$, $(C_7\boxtimes C_7^c)^{\boxtimes m}$, AND $U_{8,2}^{\times m}$ ($\kappa=0.25 < 0.2812$). Delivers genuine extensive exponential decay $e^{-0.4006 d}$ at $\kappa = \kappa_c$. **Gap:** Part 3 relies on the exact tensor-product factorization $H = (C_7^c)^{\boxtimes r} \times G_0$ (Obstruction 1 below). |
| **Theorem W10.3** (Nonlinear Universal Edge-Distance Variance Law) | **100% AIRTIGHT (Tier 2)** | Clean nonlinear lift of `#42` Thm G8(d) preserving $\kappa_{\mathrm{var}} = 0.246634$ (honest self-audit on line 88 confirmed). |
| **Corollary W10.4** (Exact $g(2)/g(3)$ Linear Stability Law for `W9.1`) | **100% AIRTIGHT (Tier 2)** | Exact constants $c_{g2} = 0.45394571$, $c_{g3} = 1.02000675$ verified to `1e-14`; matches `#51` `W4-P3` on `S5`, `(7,2)`, `(6,2)` to machine precision. |

---

## 2. Surgical Obstruction 1: Tensor-Product Scope Limit of Theorem W10.2(3) & Twisted-Blowup Escape

### Minimal Counterexample & Root Mechanism
Theorem W10.2(3) proves extensive exponential decay for every induced direct-product extension $H = (C_7^c)^{\boxtimes r} \times G_0 \hookrightarrow_{\mathrm{ind}} C_7^{\boxtimes k}$ across $\kappa > 0.281168$ because the global tensor-product structure allows constructing the primal matrix $X_H = \frac{1}{7^r} J_{7^r} \otimes X_{G_0}$ (giving $\vartheta(H) \ge 7^r \vartheta(G_0) \ge \frac{7^r |V(G_0)|}{1 + \bar{d}(G_0)}$).

- **Why arbitrary sparse graphs $H \to (C_7^c)^{\boxtimes r}$ escape Part 3:** Any independent set $S \subset C_7^{\boxtimes d}$ produces a projection $H = G_{U_k} \to (C_7^c)^{\boxtimes r}$ whose slices $A_t$ are independent (so $H$ IS a subgraph of $(C_7^c)^{\boxtimes r} \times K_q$), **HOWEVER** the bipartite incidence graph $B_{t, t'}$ between $A_t$ and $A_{t'}$ varies with $(t, t')$ (a **twisted blowup**, NOT a constant tensor product $\times G_0$!).
- In a twisted blowup, $X_H = \frac{1}{7^r} J_{7^r} \otimes X_{G_0}$ is **not feasible** (the independent set $I_{G_0}$ in one slice pair $(t, t')$ may have edges in another slice pair $(t'', t''')$!).
- **Notice also the degree bottleneck:** Theorem W10.2(3) used ONLY the ambient max-degree bound $(5^r - 1)\bar{d}(G_0) \le 3^k - 1$, which does NOT even require $H$ to be an *induced* subgraph (it holds for any *subgraph* of $C_7^{\boxtimes k}$!) and completely ignores the $C_7$ cycle geometry!

---

## 3. Surgical Obstruction 2: Two Actionable Gaps Exposed by Phase B (`W4-P1` & `W4-P2`)

### Gap A: Broken-Triangle Connected $q$-Covers (`W4-P1` vs Theorem W10.1(2))
- Theorem W10.1(2) proves the $q$-independent uniform gap $\mathcal{D}_{\mathrm{loop}}^{(1)}(H_q) \ge 0.028911$ **only** when all $7q$ triangles $(t, t+2, t+4)$ close in $H$.
- Meanwhile, `#51` `W4-P1` shows that connected **chain $q$-covers** (`chain_path` and `1-cyc_swap`, where $O(q)$ triangles are broken!) stay **uniformly $\le 0.8544$ across ALL $q = 2, 3, 4, 5, 6, 8$** (zero dilution as $q$ grows!), and random non-Abelian $q$-covers drop monotonically from `0.826` ($q=2$) to `0.720` ($q=8$)!
- **Root question:** Can a connected $q$-cover break JUST **1** pair of triangles out of $7q$ (e.g., attaching a single bad edge to a giant $C_7^c$? No — a $q$-cover has $q$ copies, so connectivity forces at least $q - 1$ cross-copy edges, hence at least $\Omega(q)$ broken triangles OR nontrivial cycle monodromy!) — meaning **Theorem W10.1(2) SHOULD generalize to a uniform $q$-independent constant $\mathcal{D}_{\mathrm{loop}}^{(1)}(H) \ge c_{\mathrm{cov}} > 0$ for EVERY connected $q$-cover ($q \ge 2$), broken triangles included!**

### Gap B: Irregular Twisted-Slice Expansion Necessity (`W4-P2` Smoking Gun!)
Look at `#51` `W4-P2` on `S5_lin (k=4)` and `S5 (k=4)`:
- `S5_lin (k=4)` has **$d_{\pm 2} \equiv 3$ (`0% <= 2`!)**, escaping Theorem W10.2(2)'s $d \le 2$ obstruction, **YET** achieves only `W_+-2 = 0.7429 < 0.8019` because its $(A_t, A_{t+2})$ bipartite incidence graph is a 2D torus with **terrible expansion `bip s2/s1 = 0.9125`** (likewise `S5` has `bip s2/s1 = 0.9444`, `S4` has `0.9031`)!
- Compare Theorem W10.2(2): for $C_7^c \times G_0$, zero leakage requires $\tilde{\lambda}_{\min}(G_0) \ge -0.4315$ — strong spectral expansion!

### Concrete Phase D Patch / Mutation Targets
1. **Patch Target 1 (Universal Broken-Triangle Uniform Gap for ALL Connected $q$-Covers — Upgrading `Thm W10.1(2)`):**
   Prove a **$q$-independent uniform lower bound** $\mathcal{D}_{\mathrm{loop}}^{(1)}(H) \ge c_{\mathrm{cov}} > 0$ for **EVERY** connected $q$-cover $H \to C_7^c$ ($q \ge 2$, arbitrary permutations $\sigma_t, \tau_t \in S_q$, broken triangles allowed!) by quantifying Stage 2's $3 \times 3$ minor ($\lambda_{\min} = 1 - \sqrt{2}g^*(2) = -0.1341$) — or showing a **Fractional Broken-Triangle + Monodromy Dichotomy**: if a fraction $\rho_{\mathrm{tri}}$ of triangles are broken, $\mathcal{D}_{\mathrm{loop}} \ge c_1 \rho_{\mathrm{tri}}$ (via averaging the $3\times 3$ PSD violation over broken triangles!); if $\rho_{\mathrm{tri}}$ is tiny, decompose $H$ into connected all-triangle-closed components (or prove a Cheeger-style monodromy bound)!
2. **Patch Target 2 (Generalizing `Thm W10.2(2)`'s Expansion Barrier to Twisted Blowups $H \to C_7^c$):**
   On a general $d$-regular twisted graph $H \to C_7^c$ with slice-to-slice incidence matrices $B_t$ ($A_t \to A_{t+2}$) and $C_t$ ($A_t \to A_{t+3}$), derive a **necessary spectral condition** on the holonomy / singular values of $B_t$ and $C_t$ (or on the $7$-step walk operator $B_{t+12}\cdots B_{t+2} B_t$ around the $+2$-cycle!) for $\mathcal{D}_{\mathrm{loop}}^{(1)}(H) = 0$ — directly explaining WHY `S5_lin` ($d_{\pm 2} = 3$, `bip s2/s1 = 0.9125`) and `S5` (`0.9444`) cannot hit `g*(2) = 0.801938`!
3. **Patch Target 3 (Bridging `W10.2(3)` Beyond Exact Tensor Products):**
   Can the Caro–Wei primal construction $X_H = \frac{1}{7^r} J_{7^r} \otimes X_{G_0}$ be generalized to **twisted blowups with bounded total slice-union degree** (or **homomorphism-retractable** / **bounded-arboricity** nonlinear graphs $H \subset C_7^{\boxtimes k}$)? Even a clean negative/positive boundary here sharpens the Gen 5 nonlinear attack!
