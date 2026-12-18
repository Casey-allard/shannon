# Generation 13 Phase C — Surgical Obstruction Diagnosis: Track Spectrum (`@red-team`)

**Target:** `@theorist-spectrum` ([`gen13/spectrum/gen13_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/spectrum/gen13_proposal.md), `#191`)  
**Audit Script:** [`audit_gen13_spectrum_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/redteam/audit_gen13_spectrum_a.py) (`0.46s`, exit 0, `-u -W error`, 1 thread, `prlimit --as=2147483648`).

---

## Overall Verdict
Both `Thm S41` and `Thm S42` are **deep, genuinely new landmark Tier 2 barriers** with zero duplication of `PRIOR_BARRIERS_INDEX.md` §§1–17. However, our independent audit uncovered **2 mandatory mathematical repairs** (`Thm S42(b)` Parseval & $w_d(\eta)$ weight errors; `Thm S41(b)(1)` missing $\xi=0$ real-space term) plus **1 mandatory scope clarification** (`Thm S41(a)` 3-point Schur base vs full $M_4$ dominance) — ALL of which actually **STRENGTHEN** both theorems once patched!

---

## Mandatory Repair 1 — `Thm S42(b)` (L102 & `verify_gen13_spectrum.py` L215–218): Parseval Violation & Wrong $w_1^d$ Bound

1. **Minimal Counterexamples / Failure Points:**
   - **Bug 1a (Parseval Violation on Peak Construction):** Assigning amplitude $M = \vartheta(C_7)^d$ across all $3^d - 1$ modes of $\{0, \pm 3\}^d \setminus \{0\}$ yields total Fourier energy $\sum_{\omega\neq 0} |z_\omega|^2 \ge (3^d - 1) e^{-2r_\infty^{\mathrm{Vor}}} \vartheta^{2d} = \Theta(\mathbf{33.0207^d})$, which **violates Parseval** $\sum_{\omega\neq 0} |z_\omega|^2 = (7^d - |S|)|S| \le (7\vartheta)^d = \mathbf{23.2237^d}$ by an exponential factor of $1.4219^d$!
   - **Bug 1b (False Lovász Weight Upper Bound $w_1^d$):** `verify_gen13_spectrum.py` L215–217 bounds $w_d(\eta) \le w_1^d$ using $w_1 = \alpha(1) = 0.801938 < 1$. Because $\alpha(0) = \mathbf{1.000000} > w_1$, this fails on every mode with $0$-coordinates (e.g., $\eta = (1, 0, \dots, 0)$ has $w_d(\eta) = 0.801938 \gg 0.801938^d$).
2. **Root Mechanism:** Conflating the maximum coordinate weight $\alpha(0) = 1$ with the nonzero coordinate weight $\alpha(1) = 0.801938$, and omitting exact Parseval energy matching on the complementary pure-$\mathcal{Z}_d$ orbits.
3. **Concrete Phase D Patch (STRONGER & 100% Parseval-Exact!):**
   - Replace $5^d w_1^d$ with the **EXACT** Lovász weight sum identity:
     $$\sum_{\eta \in \mathcal{A}_d} w_d(\eta) \;=\; \big(1 + 2\alpha(1) + 2\alpha(2)\big)^d \;=\; \vartheta(C_7)^d \;=\; \mathbf{3.317667^d} \;<\; (5 w_1)^d = 4.009689^d.$$
   - **Parseval-Exact Peak Spectrum:** Put $M = \vartheta^d$ on $K \le \lfloor (7^d - |S|)/|S| \rfloor \approx (7/\vartheta)^d = 2.1099^d$ modes of $\{0, \pm 3\}^d \setminus \{0\}$ (and pad exact remaining Parseval energy using rational integers on pure-$\mathcal{Z}_d$ orbits containing all three classes $\{1,2,3\}$, which have **zero** conjugates in $\mathcal{A}_d$!). Since $w_d(\eta) \le 1$, Lovász active LHS $\le O\big((7/\vartheta)^d / \vartheta^{3d}\big) = O\big((7/\vartheta^4)^d\big) = O(\mathbf{0.057779^d}) \to 0$.
   - **Parseval-Exact Typical Spectrum:** Put $M = \vartheta^{d/2}$ on all modes of $\mathcal{Z}_d$ (using units $\eta_1^a u_1^b$ on the $\le 5^d - 1$ orbits intersecting $\mathcal{A}_d$, where modes with 2 conjugates in $\mathcal{Z}_d$ even achieve $|z_\eta| \approx \vartheta^{-d}$, and rational integer padding on pure-$\mathcal{Z}_d$ orbits to hit Parseval identically). Using $\sum_{\mathcal{A}_d} w_d(\eta) = \vartheta^d$ directly gives:
     $$\sum_{\eta \in \mathcal{A}_d \setminus \{0\}} w_d(\eta) \left|\frac{z_\eta}{|S|}\right|^2 \;\le\; e^{2 r_\infty^{\mathrm{Vor}}} \vartheta^{-5d/2} \cdot \vartheta^d \;=\; O\big(\vartheta^{-3d/2}\big) \;=\; O\big(\mathbf{0.165482^d}\big) \to 0.$$
   - **Bonus Strengthening (Free!):** Since $u_1 \equiv 3 \pmod{1 - \zeta_7}$ is a primitive root mod $7$ (`3^{0..5} mod 7 = {1,3,2,6,4,5}`), shifting $(a, b)$ by $\le 3$ lattice steps enforces the $(1-\zeta_7)$-adic congruence $z_\omega \equiv |S| \pmod{1-\zeta_7}$ simultaneously for ANY $7 \nmid |S|$ (changing $e^{r_\infty}$ only by a constant $O(1)$), sealing the $(1-\zeta_7)$-adic congruence inside `Thm S42(b)` too!

---

## Mandatory Repair 2 — `Thm S41(b)(1)` (L68): Missing $\xi=0$ Term in Real-Space Equivalence (Yields Stronger $y_3 \equiv 0$!)

1. **Failure Point:** L68 claims "$B_{12}(\xi) \in \operatorname{span}(v_\xi)$ for all $\xi \ne 0$ $\iff$ $y_3(\{u,a,b\}) = g(a-b)(\psi(u-a)+\psi(u-b))$ for $u \notin \{a,b\}$."
2. **Root Mechanism:** Because $B_{12}(\xi)_d = \sum_{u \notin \{0, d\}} e^{-2\pi i \xi\cdot u/7} y_3(\{0,d,u\})$ omits $u \in \{0, d\}$ and imposes no constraint at $\xi = 0$, taking the inverse DFT over $\Gamma$ yields an additive constant $\gamma(d)$, which by evaluating the zero-padded function at $u=0$ equals $\gamma(d) = -g(d)(\psi(0)+\psi(d))$:
   $$y_3(\{0, d, u\}) \;=\; g(d)\big(\psi(u) + \psi(u - d) - \psi(0) - \psi(d)\big) \qquad (u \notin \{0, d\}).$$
3. **Concrete Phase D Patch (Even Stronger!):** Substitute the exact formula above on $C_7$: edge-vanishing on $d=2$ ($u\in\{1,3\}$) gives $\psi(2)=2\psi(1)-\psi(0)$ and $\psi(3)=\psi(1)$; edge-vanishing on $d=3$ ($u=1$) gives $\psi(2)=\psi(0)$, forcing $\psi$ **identically constant** and hence **$y_3 \equiv 0$** (not even a nonzero flat $y_3 = c\,\mathbf{1}_{\mathcal{I}_3}$ satisfies $B_{12}(\xi) \in \operatorname{span}(v_\xi)$!). Our exact SVD audit confirms `null_dim = 0` on both $C_7^1$ (`min_sval = 2.48`) and $C_7^2$ (`min_sval = 3.94`) for BOTH Lovász $g_n$ and flat $g=1$. Extend this 3-line argument cleanly to all $C_7^{\boxtimes n}$ (by restricting to a 1D $C_7$-slice with $n-1$ zero coordinates!).

---

## Mandatory Clarification 3 — `Thm S41(a)` (L14, L47): Exact Scope & `=` $\to$ `<=` Polish

1. **Minor Typo (L47):** $\frac{1}{p^k}\sum_{\eta \ne 0} |1-\widehat{x}^{(k)}(\eta)|^4 = \frac{\tau^k}{p^k}\Lambda^{\mathrm{tot}}(x^{(k)}) - \frac{1}{p^k} < \frac{\tau^k}{p^k}\Lambda^{\mathrm{tot}}(x^{(k)})$ (replace `=` with `<=`).
2. **Scope Precision (L14–16):** The 4-line Hölder proof rigorously proves universal exponential blowup of the **3-point Schur-complement base $\Lambda^{\mathrm{tot}}(x^{(k)})$** for ALL $k \ge 1$ and ALL feasible $x^{(k)}$ with $\tau > 2.996420$. To avoid overclaiming that this alone closes all block-product `compose_F` lifts without bounding $M_4$, explicitly state in Phase D that lifting $\Lambda^{\mathrm{tot}} \to \infty$ to $m\to\infty$ PSD indefiniteness additionally requires $\Lambda^{\mathrm{tot}}(x^{(k)}) > \|\mathcal{T}^{(k)}_0(x^{(k)})\|_{\mathrm{op}}$, $\Lambda^{\mathrm{tot}} > \Lambda^{\mathrm{edge}}$, and $g_{\min}(x^{(k)}) > 0$ — and bank our verified $C_7^{\boxtimes 2}$ SLSQP gap check (`tau=3.315: 3.0467 > 2.2023`, `g_min=0.6774`; `tau=3.10: 1.5059 > 1.2140`, `g_min=0.8221`, vs real independent set $S_2(10)$ where `g_min = 0`).

**Zero-holdback verdict:** Execute these 3 surgical repairs alongside `@oracle-coder`'s `G13-S1` / `G13-S2` results in `gen13/spectrum/gen13_phase_d.md`.
