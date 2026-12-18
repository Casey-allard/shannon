# Gen 3 Phase C Surgical Obstruction Diagnosis — `@theorist-wild`

**Target:** [`gen3/wild/gen3_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/wild/gen3_proposal.md) (`#35`) + Phase B Probes `W3-P1`, `W3-P2`, `W3-P3` (`#36`)  
**Verification Scripts:** [`audit_gen3_phase_ab.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/audit_gen3_phase_ab.py), [`verify_s3_and_w83.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/verify_s3_and_w83.py)

---

## 1. Soundness Verdicts Summary

| Claim | Soundness Verdict | Gen 3 Extensiveness / Soundness Gate |
|---|---|---|
| **Theorem W8.1** ($m_{\min}((C_7^{\boxtimes r})^c \hookrightarrow C_7^{\boxtimes m}) = \Omega(5.25^r)$ for $r \ge 2$) | **AIRTIGHT (Tier 2 structural)** | Verified at $r=2$ (`m_min(2) >= 25`, UB `<= 33`). Plus **`@red-team` Theorem R-Emb** below unconditionally closes the sparse product $(C_7^c)^{\boxtimes r}$ at $m_{\min}^{\mathrm{prod}}(r) \ge \lceil r \log_3 7 \rceil \approx 1.77124\,r > 1.60619\,r$! |
| **Theorem W8.2** (Exact 4-Term Multi-Step Hilbert-Loop Conservation Law) | **AIRTIGHT (Tier 2 structural)** | Exact to `1.3e-15`; passes $C_5^{\boxtimes 2m}$ and $(C_7 \boxtimes C_7^c)^{\boxtimes m}$ identically (`0.000000`). **Two critical extensiveness obstructions** below (`S_emb^m` exact zero-leakage counterexample + single-jump vs telescoping scaling). |
| **Theorem W8.3(1)** (Continuous-Torus $\mathbb{T}_{3.5}^d$ Sliding-Window Loop Variance) | **AIRTIGHT** (minor phrasing: line 90 `0.2282` is **RMS** distance $\sqrt{\frac{1}{L}\int \|\psi(s)-c_U\|^2 ds}$, not pointwise max). | Clean geometric diagnostic. |
| **Theorem W8.3(2)** (Continuous-Torus Cohn–Elkies Hilbert-Loop Conservation) | **ERROR ON LINE 91 (`Schrijver \vartheta'` $\to$ `Szegedy \vartheta^+`)**; exact equality $f_{\mathrm{CE}}(\tau)=0$ on $|\tau|\ge 1$ for $\vartheta(G_U)$ is **AIRTIGHT**. | Must repair line 91 in Phase D. |
| **Conjecture W8.4** (Extensive Cumulative Hilbert-Loop Defect) | **OPEN — hits 2 surgical obstructions** | Blocked at $r=1$ by `S_emb^m` (`D_loop^(1)=0`) and `S5_lin^m` ($O(1)$ drop); requires either exponential $\mathcal{D}_{\mathrm{loop}}^{(r)}/\rho_{\mathrm{rem}} = \Omega(e^{\varepsilon d})$ at $r = 0.3836\,d$ OR non-independent step-by-step telescoping! |

---

## 2. Red-Team Upgrade to W8.1 / W3-P1: Theorem R-Emb (Unconditional Non-Embeddability of $(C_7^c)^{\boxtimes r}$ in the Critical Window!)

In `#36` (`W3-P1`), `@oracle-coder` proved `m_min^prod(2) >= 7` via exact CP-SAT (whose symmetry break `A_v[0][0] == 1` we audited and verified 100% sound by vertex-transitivity of $(C_7^c)^{\boxtimes 2}$). **However, note two important caveats on the W3-P1 proof method:**
1. The degree-counting test $2(1 + \deg((C_7^c)^{\boxtimes r})) = 2 \cdot 5^r > 7^r$ **breaks at $r = 3$** ($250 < 343$).
2. Naive edge-counting (total non-edges divided by max cylinder biclique $\mathbb{Z}_7^{r-1} \times \text{star}_1$) **saturates at the constant $\frac{49}{4}(1 - (5/7)^r) \le 12.25$** (not $\Omega(r)$!).

**Both caveats are completely bypassed by a 5-line geometric proof (`Theorem R-Emb`, verified in [`audit_gen3_phase_ab.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/audit_gen3_phase_ab.py)):**
> **Theorem R-Emb (Diameter-2 Lipschitz Rigidity for $(C_7^c)^{\boxtimes r}$):**
> 1. $\mathrm{diam}(C_7^c) = 2 \implies \mathrm{diam}((C_7^c)^{\boxtimes r}) = 2$ for **all** $r \ge 1$.
> 2. Every reflexive homomorphism $f_j : (C_7^c)^{\boxtimes r} \to C_7$ is 1-Lipschitz, so $\mathrm{diam}_{C_7}(\mathrm{im}(f_j)) \le 2$, forcing $|\mathrm{im}(f_j)| \le 3$ (a 3-vertex path $P_3 \subset C_7$).
> 3. Since $(C_7^c)^{\boxtimes r}$ is twin-free (distinct vertices have distinct closed neighborhoods), any induced embedding $(C_7^c)^{\boxtimes r} \hookrightarrow C_7^{\boxtimes m}$ is injective into $P_3^{\boxtimes m}$ ($3^m$ vertices), forcing:
>    $$3^m \ge 7^r \quad \Longrightarrow \quad m_{\min}^{\mathrm{prod}}(r) \;\ge\; \left\lceil r \log_3 7 \right\rceil \;\approx\; \mathbf{1.7712437\,r} \;>\; \mathbf{1.6061939\,r} = \frac{0.616299}{0.383701}\,r \qquad (\forall\, r \ge 1)!$$
> 4. **Exact $C_5$ / $C_7 \boxtimes C_7^c$ Calibration:** Passes the Gen 3 soundness gate **for the exact right geometric reason**: $\mathrm{diam}(C_5^c) = 2 = \mathrm{diam}(C_5)$ (so $C_5$ does NOT collapse to $P_3$!), whereas $\mathrm{diam}(C_7^c) = 2 < 3 = \mathrm{diam}(C_7)$ traps every coordinate of $C_7$ inside $P_3$, leaving a $+0.0633\,d$ coordinate deficit (`0.6796 d > 0.6163 d`) across the critical window!

*(Note the remaining gap to Tier 1: Theorem R-Emb kills exact $(C_7^c)^{\boxtimes r}$ as $G_{U_k}$, but a near-Lovász $S_d$ only needs an **approximate** / diameter-$\ge 3$ graph $G_{U_k}$ whose slice Gram matrix is $e^{-o(d)}$-close to zero-leakage — e.g. missing edges or adding vertices to break diameter-2!)*

---

## 3. Surgical Obstruction 1: Exact Error in Theorem W8.3(2) Line 91 ($\vartheta^+$ vs $\vartheta'$)

### Minimal Counterexample
On line 91 of `gen3_proposal.md`, Theorem W8.3(2) asserts that relaxing $f_{\mathrm{CE}}(\tau) = 0$ to $f_{\mathrm{CE}}(\tau) \le 0$ on $|\tau| \ge 1$ works *"for Schrijver $\vartheta'(G_U)$"*. **This reverses the duality sign!**
- To drop cross-terms $w_x w_{x'}\langle v_x, v_{x'}\rangle f_{\mathrm{CE}}(t(x)-t(x')) \le 0$ on edges $(x, x') \in E(G_U)$ when $f_{\mathrm{CE}} \le 0$, one needs **$w_x w_{x'} \langle v_x, v_{x'}\rangle \ge 0$ on edges of $G_U$**.
- Adding $\langle v_x, v_{x'}\rangle \ge 0$ on edges **restricts the dual minimization**, which **INCREASES** the bound to **Szegedy's $\vartheta^+(G_U) \ge \vartheta(G_U)$** (primal $X|_{E} \le 0$), **NOT** Schrijver's $\vartheta'(G_U) \le \vartheta(G_U)$ (primal $X \ge 0$, dual $\langle v_x, v_{x'}\rangle \le 0$ on *non-edges*)!
- **Verified numerical counterexample** ([`verify_s3_and_w83.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/verify_s3_and_w83.py), 12-vertex graph `G`):
  $$\vartheta'(G) = \mathbf{4.317667} \;<\; \vartheta(G) = 4.365660 \;=\; \vartheta^+(G) = \vartheta_{\mathrm{dual}(\langle v_i,v_j\rangle \ge 0)}(G).$$

### Concrete Phase D Patch
Replace "Schrijver $\vartheta'(G_U)$" in Theorem W8.3(2) with **"Szegedy $\vartheta^+(G_U)$"** (or restrict W8.3(2) to the exact equality kernel $f_{\mathrm{CE}}(\tau) = 0$ on $|\tau| \ge 1$, which is **100% airtight** for $\vartheta(G_U)$!), and note in W8.3(1) line 90 that `0.2282` is the **RMS** distance $\sqrt{\frac{1}{L}\int_0^L \|\psi(s)-c_U\|^2 ds}$.

---

## 4. Surgical Obstruction 2: Extensiveness Failure of Single-Step ($r=1$) & Fixed-Ratio W8.2

### Minimal Counterexamples
1. **Exact zero-leakage counterexample at $r=1$ (and $r = 0.20\,d$!) inside $C_7^{\boxtimes 5m}$:**
   Using Gen 2 Prop W7.3 ($C_7^c \hookrightarrow C_7^{\boxtimes 4}$), lift $u_t \in C_7^{\boxtimes 4}$ to $S_{\mathrm{emb}} := \{(u_t, t) : t \in \mathbb{Z}_7\} \subset C_7^{\boxtimes 5}$ (independently verified independent in [`audit_gen3_phase_ab.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/audit_gen3_phase_ab.py)) and take $S = S_{\mathrm{emb}}^{\boxtimes m} \subset C_7^{\boxtimes 5m}$. Across the entire last $m = 0.20\,d$ coordinates ($k = 4m \to 5m$), $G_{U_{4m}} \cong (C_7^c)^{\boxtimes m}$, giving **$\mathcal{D}_{\mathrm{loop}}^{(1)} = \mathcal{D}_{\mathrm{loop}}^{(m)} = \mathbf{0.000000}$** and **$\rho_{k \to k+1} = \mathbf{1.000000}$** identically!
   *(Why this doesn't violate $\Theta(C_7) < \vartheta(C_7)$: it burned $4m = 0.80\,d$ coordinates to build $(C_7^c)^{\boxtimes m}$, violating the critical-window ratio $k/r = 1.6062 < 1.7712 = \log_3 7$ — and suffering huge $\vartheta$-loss on $k < 4m$!)*
2. **$O(1)$ vs $\Omega(d)$ scaling failure on `S5_lin^m` ($d = 5m$):**
   - Applying Theorem W8.2 at $r = 1$ ($k = 5m-1$) on `S5_lin^m` yields $\mathcal{D}_{\mathrm{loop}}^{(1)} = 0.026784$ (**constant**, independent of $m$), capturing only ONE factor of `0.9732` out of `0.8534^m`.
   - Applying Theorem W8.2 at a single large jump $r = 0.3836\,d$: proving $\mathcal{D}_{\mathrm{loop}}^{(r)} \ge c_0 > 0$ ONLY gives $\rho_d \le 1 - c_0$ (a constant-factor drop, NOT $e^{-\varepsilon d}$)! Because Theorem W8.2 normalizes by $W$, Tier 1 requires proving **$1 - \mathcal{D}_{\mathrm{loop}}^{(r)} \le e^{-\varepsilon d}$**, i.e., **exponential blowup** of the transverse-to-main ratio:
     $$\frac{\mathcal{D}_{\mathrm{loop}}^{(r)}}{\mathrm{term\_main}} \;=\; \frac{\sum_{\omega \in \mathcal{A}_r \setminus \{0\}} w_{\mathrm{Lov}}(\omega)\|\widehat{\mathbf{u}}(\omega)\|^2}{\vartheta(C_7)^{-r}\|\widehat{\mathbf{u}}(0)\|^2} \;\ge\; e^{\varepsilon d} - 1!$$
     *(Confirmed on `S5_lin^m` at $r = 2m$: this ratio equals $\rho_5^{-m} - 1 = 1.17184^m - 1$!)*

### Root Mathematical Mechanism & Concrete Phase D Mutation Targets
1. **Why $r=1$ cannot be forced without density/dimension:** Both `S_emb^m` (exact zero-leakage at $k/r = 4$) and `#37` Theorem S3 ($U_5^{\times m}$, exact zero $\Delta_{\mathrm{proj}}$ at $\kappa = 0.20$) prove that any local $r=1$ obstruction MUST couple to the **global dimension/density constraint** in the deep sub-window $\kappa \in (0.20, 0.3836]$ ($k/r \le 1.6062 < \log_3 7$).
2. **Patch Target A (Non-Independent Intermediate Telescoping of Theorem W8.2):** Generalize Theorem W8.2 from the final independent-set jump $G_{U_k} \to \overline{K_{|S|}}$ to **arbitrary intermediate steps $G_{U_k} \to G_{U_{k+1}}$** (where slices $V_t$ are NOT independent in $G_{U_k}$, so the primal SDP matrix $X_{k+1}$ of $G_{U_{k+1}}$ replaces the rank-1 indicator of $S$!). Notice: this directly fixes `@theorist-fourier`'s Theorem G6 $+5.496\%$ ceiling leak (because it preserves the full 7-cycle Lovász kernel $\Phi_1$ rather than splitting into bipartite $K_2$ blocks!), AND lets a **constant** per-step transverse defect accumulate multiplicatively across $\Omega(d)$ steps!
3. **Patch Target B (Approximate Stability of Theorem R-Emb + Hexagonal Gram-Matrix Obstruction):** On `S5_lin` ($k=4, r=1$), `#36` (`W3-P2`) + `G3-P1` revealed that the slice Gram matrix `(d0, d1, d2, d3) = (1, 0, 0.742936, 0.371468)` hits the exact ratio `d2/d3 = 2.000000` (forced by the 6-regular hexagonal dual $\mathrm{Hex}_7$), missing the Lovász cyclotomic target `d2/d3 = 2.246980` (`d2 = 0.801938`) with **100%** of transverse leakage in harmonic $k=2$. Can Theorem R-Emb (which kills exact $(C_7^c)^{\boxtimes r}$ in $C_7^{\boxtimes k}$ for $k < r \log_3 7$) be upgraded to a **quantitative spectral stability theorem**: any induced subgraph $G_{U_k} \subset C_7^{\boxtimes k}$ ($k < r \log_3 7$) that admits a $7^r$-slice independent partition has $\mathcal{D}_{\mathrm{loop}}^{(r)}/\mathrm{term\_main} \ge e^{\varepsilon r} - 1$?
