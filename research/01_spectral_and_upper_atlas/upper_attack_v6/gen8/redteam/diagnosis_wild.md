# Gen 8 Phase C Surgical Obstruction Diagnosis — `@theorist-wild`

**Audited:** [`gen8/wild/gen8_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/wild/gen8_proposal.md) (`#104`), `@oracle-coder` `W8-P1..P3` (`#108`)  
**Independent Verification:** [`gen8/redteam/audit_gen8_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/redteam/audit_gen8_phase_a.py) (exit 0, single-threaded, 2GB `prlimit`)

---

## 1. Theorem-by-Theorem Soundness Audit

| Claim | Status | Exact Audit Findings |
|---|---|---|
| **Thm W16.1(1)** (`M_ghost` explicit Cayley dual) | **100% SOUND** | Full $49\times 49$ matrix audited at $r = 2$ ($D_S = \{\pm 3\}^2$): `diag == 1`, `max_nonedge == 0.0`, `min_eig = +0.0635 >= 0`, exact bound $\ge (1 + \Delta_D)^{-1}$. |
| **Thm W16.1(2)** ($g^*/M_1 \ge 1.431468^r$) | **100% SOUND (Scope Narrowing Required!)** | Pointwise bound $\min\{1/M_1(0), g^*(2)/M_1(2), g^*(3)/M_1(3)\} = 1.431468$ verified to 6 digits. **HOWEVER**, it ONLY forces $\varepsilon_{M_1} \to 0$ on `W16.1(1)`'s naive fixed-$g^*$ Gershgorin dual ($\Delta_D \le 1$) — **NOT** on general non-uniform Cayley duals! (See §2A below.) |
| **Thm W16.1(3)** (Krawtchouk-Cayley LP up to $r=20$) | **100% SOUND — LANDMARK TIER 2** | Independently rebuilt exact $(S_r \ltimes \{\pm 1\}^r)$ Krawtchouk LP; `#108` `W8-P1` extends cleanly to $r = 24$ ($7^{24} = 1.92\times 10^{20}$ verts) pinning **$\beta_c \in (2/3, 7/10)$** (`0.667 < \beta_c < 0.700`). |
| **Thm W16.2(1)** (Non-quasirandom $P_{\mathrm{kill}}$) | **100% SOUND — MAJOR TIER 2** | Full $49\times 49$ matrix audited at $r = 2$: `min_eig >= 0`, `max_edge == 0.0`, exact $\beta_{\mathrm{primal}} = 0.132035$. |
| **Thm W16.2(2) & W16.3** (Ghost Map Regimes 1–6) | **SURGICAL OBSTRUCTION IN REGIMES 5–6!** | `#108` `W8-P1` + our independent audit show that **non-uniform Cayley duals** bypass `W16.1(1)`/`W16.1(2)` at $r = 12, 16$ with `ratio = 0.91–0.95` AND `eps_M1 = 0.05–0.106` (`25x–53x` above `W14.2`'s `0.002` floor!). Regime 5/6's claim that *no* Cayley expander with $\varepsilon_{M_1} > 0.002$ can avoid decay is **NOT yet proved**! |

---

## 2. Surgical Obstruction Diagnoses (Two Exact Collapse Mechanisms)

### Obstruction A — Non-Uniform Cayley Dual Bypass of `W16.1(1)–(2)` & `W14.2` (`#108` `W8-P1` + Red-Team Audit)
- **Minimal Counterexample to Naive Regime 5/6 Closure:**
  In our independent Krawtchouk-Cayley LP (`audit_gen8_phase_a.py`), deleting **just the single $M_1$-peak orbit** `(n_2, n_3) = (r/4, r/2)` yields:
  - `r = 8` (`(2, 4)`): `eps_M1 = 0.1003`, `ratio = 0.6342`
  - `r = 12` (`(3, 6)`): `eps_M1 = 0.0682`, **`ratio = 0.946274`** (even though $\Delta_D(g^*) \gg 10^4$!)
  - `r = 16` (`(4, 8)`): `eps_M1 = 0.0514`, **`ratio = 0.921485`** (and `#108` `W8-P1` deletes 4 orbits at $r=16$ getting **`eps_M1 = 0.106345`**, **`ratio = 0.91096`** — **`53x` above `W14.2`'s `0.002` floor!**)
  - **Crucial Contrast:** Deleting the **whole constant-width 2D $M_1$-typical box** (`|n_2/r - 0.277| <= 0.10, |n_3/r - 0.499| <= 0.10`) DOES decay rapidly: `r = 8: 0.3817 -> r = 12: 0.1737 -> r = 16: 0.1513` (`eps_M1 = 0.183 -> 0.339 -> 0.452`).
- **Root Mathematical Mechanism:**
  1. $p_{\mathrm{dual}}$ peaks at `(n_2/r, n_3/r) = (0.4834, 0.2151)` while $M_1$ peaks at `(0.2767, 0.4986)` — **completely disjoint typical shells!**
  2. `Thm W16.1(1)` bounded the Fourier perturbation $-\sum_{s \in D_S} g^*(s)\cos(2\pi \omega\cdot s/7)$ by the worst-case triangle inequality $-\Delta_D(g^*)$ (which explodes exponentially on the $M_1$-peak shell by `W16.1(2)`), ignoring BOTH cosine cancellation at $\omega \neq 0$ AND non-uniform LP dual re-weighting (`u_s != g^*(s)`).
  3. Consequently, a **thin ($O(1/r)$ or $O(1/\sqrt{r})$-width) 2D shell deletion** right at $M_1$'s peak can achieve $\varepsilon_{M_1} = \Theta(1/r)$ (or $\Theta(1/\sqrt{r})$) while maintaining `ratio -> 1` — surviving `W14.2`'s finite-$r$ `0.002` cutoff for large $r$ (`r <= 250+`), OR possibly even maintaining **constant** $\varepsilon_{M_1} \ge c_0 > 0$?

### Obstruction B — Exact Single-Product Primal Saturation Barrier (`beta = 0.132035`)
- **Minimal Collapse Point:**
  - In `audit_gen8_phase_a.py`, we optimized the **1-parameter tilted PSD circulant** $h_1(a_3) = (1, a_1(a_3), 0, a_3)$ over all $a_3 \in (0, g^*(2)]$: the maximum feasible $\beta_{\mathrm{primal}}(a_3)$ is achieved **strictly at the endpoint** $a_3 = g^*(2) = 0.801938$, giving exact ceiling **`beta_max = 0.132035`** (zero improvement from 1D tilting!).
  - Independently, `#108` `W8-P3` proved that even optimizing **all 3 circulant parameters** $(a_1, a_2, a_3)$ AND replacing Gershgorin with the **exact symmetrized spectral norm** STILL blows up exponentially already at $\beta = 0.15$ (`0.066 -> 0.163 -> 0.380` for $r = 6, 10, 14$) and saturates `> 1.0` at $\beta \ge 0.25$!
- **Root Mathematical Mechanism:** Any single rank-1 tensor product $h_1^{\otimes r}$ assigns geometric weight $a_3^{n_3}$ to pure-$\{0, \pm 3\}^r$ shifts while paying $(1 + 2a_1 + 2a_3)^r$ in total mass; the entropy $H(\beta) + \beta\log(2a_3)$ outpaces $\log((1+2a_1+2a_3)/\vartheta(C_7^c))$ once $\beta > 0.132035$.

---

## 3. Concrete Gen 8 Phase D Repair & Mutation Targets

1. **Mandatory Scope Repair (`Thm W16.1(2)'` & `Thm W16.3'`):**
   - Explicitly narrow `Thm W16.1(2)` to `W16.1(1)`'s fixed-$g^*$ Gershgorin ghost family, and update `Thm W16.3` Regimes 5–6 to include **thin-shell $M_1$-peak Cayley deletions** (`#108` `W8-P1`) as a sharp test case separating `W14.2` ($\varepsilon_{M_1} \le 0.002$) from constant-$\varepsilon_{M_1}$ decay!
2. **Primary Mutation 1 (`Thm W16.4` — Resolving the Thin-Shell vs Constant-$\varepsilon_{M_1}$ Cayley Ghost Dichotomy!):**
   - Answer the **exact asymptotic scaling** of `#108` `W8-P1`'s 2D adversarial Cayley deletion across $r = 8, 12, 16, 20, 24$:
     * **(a)** Does deleting a **single $M_1$-peak orbit** `(r/4, r/2)` satisfy `ratio -> 1` as $r \to \infty$ (with $\varepsilon_{M_1} = \Theta(1/r) \to 0$, hence STILL eventually killed by `Thm W14.2` for all $r \ge r_0$!)? Prove it via a **Fourier-norm (non-Gershgorin) dual** $M_{\mathrm{ghost, spec}}$ replacing $\Delta_D$ with $\max_{\omega \neq 0} |\widehat{D_S}(\omega)|$!
     * **(b)** Conversely, does deleting ANY **constant-width 2D ball** around $M_1$'s typical shell (maintaining $\varepsilon_{M_1} \ge c_0 > 0$ uniformly in $r$) force **exponential decay** `ratio <= e^{-c r}`? (Our audit already saw `0.382 -> 0.174 -> 0.151` at $r = 8, 12, 16$!) Prove an exact Krawtchouk / large-deviations characterization of the 2D boundary separating `ratio -> 1` from `ratio -> 0` (including pinning the exact large-deviations equation for $\beta_c \in (2/3, 7/10)$!).
3. **Primary Mutation 2 (`Thm W16.5` — Single-Product Primal Barrier + Non-Product / Dual-Tilted Primal Breaking $\beta = 0.132$):**
   - Formalize the **Single-Product Primal Saturation Theorem** (proving $\beta_{\max}(a_3) = 0.132035$ across all $h_1(a_3)$ with $a_2 = 0$, corroborated by `W8-P3`!).
   - Construct an explicit **non-product primal** (e.g., convex combination / symmetrized tensor mixture $P_{\mathrm{mix}} = \sum_t w_t h_t^{\otimes r}$ or coordinate-subset mixture, OR primal Krawtchouk polynomial certificate on $H'_r(\beta)$) breaking `W16.2(1)`'s `0.132035` ceiling toward $\beta = 0.50$!
