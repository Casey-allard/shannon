# Gen 1 Phase C — Surgical Obstruction Diagnosis: `@theorist-fourier`

**Target Audited:** `gen1/fourier/gen1_proposal.md` (#9)  
**Verification Script:** `gen1/redteam/verify_redteam_findings.py`

---

## 1. Verified Tier 2 Results (Airtight — Accepted as Lab Frontier)

All three structural theorems and both pre-flight obstructions (O1, O2) pass full line-by-line audit:

1. **Theorem 1 (Galois Non-Tiling, Field Moments & Dispersion Sandwich) — VERIFIED AIRTIGHT.**
   - Minimal polynomial $m(x) = x^3 - 2x^2 - x + 1$ of $c_1 = \frac{1}{2\cos(\pi/7)}$ and its three real Galois conjugates ($c_1 \approx 0.55496, c_2 \approx -0.80194, c_3 \approx +2.24698 > 1$) are exact. For every $y \notin S$, $N_0(y) = 0$ forces either $g_S(y) = 0$ or $g_S^{(3)}(y) \ge c_3 > 1$, proving $g_S(y) \neq 1$ and $|\prod_{\ell=1}^3(g_S^{(\ell)}(y)-1)| \in \mathbb{Z}_{\ge 1}$ for all $d \ge 1$.
   - Exact moments $\mathbb{E}[g_S] = \rho_d$, $\mathrm{Var}(g_S) = \rho_d(1-\rho_d)\mathbb{E}_{\nu_{\mathcal{A}}}[\gamma_1^{n_1}\gamma_2^{n_2}]$, neighborhood density $|S+\{0,\pm 1\}^d|/7^d \ge \rho_d$, and the extensive KL / Rényi-2 sandwich $0 \le \kappa_{\mathrm{KL}}(S) \le \kappa_2(S) \le \log(\vartheta(C_7)/|S|^{1/d})$ are exact.
   - Sanity on $C_5^{\boxtimes 2k}$ (quadratic $x^2+x-1=0$, $c_2^{(5)} < 0$, $g_S \equiv 1$) and $C_7 \boxtimes C_7^c$ ($g_{S_{\mathrm{diag}}} \equiv 1$) holds cleanly.

2. **Theorem 2 (Unconditional 1D-Fiber Marginal & Kernel Locking) — VERIFIED AIRTIGHT.**
   - Fiber-wise Parseval decomposition, uniform suppression $p_S(\mathcal{A}_d^{(\delta)}) \le (1-\rho_d)e^{-\delta d}$ (no $1/\rho_d$ blowup), and unconditional kernel floor $p_S(\mathcal{K}_d) \ge 0.351556 - o(1)$ hold for **every** independent set $S \subset C_7^{\boxtimes d}$ without any size assumption.

3. **Theorem 3 ($k$-Block Puncturing MGF & Boundary-Contact Law) — VERIFIED AIRTIGHT.**
   - Bernoulli-$(1-q)$ puncturing MGF and its $q \to 1^-$ derivative $1 + \bar{\Delta}_S = \vartheta(C_7)(\rho_d + (1-\rho_d)\frac{\bar{n}_0}{d})$ are exact, including independence of $S_\pm^{(j)}(x) = S^{(j)}_{x_j \pm 2} \sqcup S^{(j)}_{x_j \pm 3}$ in $C_7^{\boxtimes(d-1)}$ and the unconditional floor $\bar{n}_0/d \ge 0.301417$ whenever $\rho_d \to 0$.

---

## 2. Surgical Obstruction Diagnoses on Conjectures C1–C3

### Obstruction F-1 (CRITICAL KILL OF CONJECTURE C1): Fiber-Twisting $S_5^{\wr k}$ Analytically Drives BOTH $\kappa_{\mathrm{KL}}(S)$ and $\kappa_2(S)$ to $O(1/d) \to 0$!

- **Minimal Counterexample:** Recursively fiber-twisted wreath products $S_5^{\wr k} \subset C_7^{\boxtimes 5k}$ ($|S_5^{\wr k}| = 367^k$, rate $3.257866$), defined by $A \wr B := \{(u, v + t(u)) : u \in A, v \in B\}$ with independent uniform shifts $t(u) \in \mathbb{Z}_7^{d_1}$.
- **Exact Analytical Proof of Collapse:**
  For $S = A \wr B$, $g_S(y_1, y_2) = \sum_{u \in A} \Phi_{d_0}(y_1 - u)\, g_B(y_2 - t(u))$. Averaging over independent $t(u)$ decouples $u \neq u'$ ($\mathbb{E}_t[g_B(y_2 - t(u)) g_B(y_2 - t(u'))] = \rho(B)^2$), leaving only the diagonal variance term:
  $$\mathbb{E}_t\!\left[\frac{\mathrm{Var}(g_S)}{\rho(S)^2}\right] = \frac{\mathrm{Var}(g_A)}{\rho(A)^2} + \underbrace{\frac{1}{\rho(A)}\left(\frac{\vartheta(C_7)(1 + 2 c_1^2)}{7}\right)^{d_0}}_{\gamma(A)} \cdot \frac{\mathrm{Var}(g_B)}{\rho(B)^2}.$$
  On $A = S_5$ ($d_0 = 5$, $\rho_5 = 0.913066$, $V_1 = \mathrm{Var}(g_{S_5})/\rho_5^2 = 0.012073$):
  $$\gamma(S_5) = \frac{(0.76588682)^5}{0.913066} = \mathbf{0.288616 < 1}!$$
  Iterating $k$ times gives $V_k = V_1 + \gamma V_{k-1} \to V_\infty = \frac{V_1}{1 - \gamma} = \mathbf{0.016971 = O(1)}$. By existence of a shift achieving $\le \mathbb{E}_t$, there exist valid independent sets $S_5^{\wr k} \subset C_7^{\boxtimes 5k}$ satisfying:
  $$\kappa_{\mathrm{KL}}(S_5^{\wr k}) \le \kappa_2(S_5^{\wr k}) = \frac{1}{5k}\log\!\left(1 + \frac{\mathrm{Var}(g_S)}{\rho^2}\right) \le \frac{\log(1.016971)}{5k} = \frac{0.01683}{d} = \mathbf{O(1/d) \to 0}!$$
- **Root Mathematical Mechanism:** Uncorrelated fiber shifts average out inner-block field fluctuations by $\sqrt{N}$-cancellation, damped exponentially by the diagonal energy factor $(0.765887)^{d_0}/\rho(A) < 1$. **Therefore, NO universal lower bound $\kappa_{\mathrm{KL}}(S) \ge \varepsilon > 0$ or $\kappa_2(S) \ge \varepsilon > 0$ is true on $C_7^{\boxtimes d}$, even for already-known packings of rate $3.2579$!**
- **Note on the Theorem 3 "Catch-22":** $S_5^{\wr k}$ also resolves the Phase A catch-22 without contradiction: even though $\rho_{5k} = 0.913^k \to 0$ forces $\bar{n}_0/d \to 1$ (since $\omega = (\omega_1, 0, \dots, 0)$ dominates on the outermost block!), $\nu_{\mathcal{A}}$ puts only weight $\rho_d$ on the un-damped outermost block and weight $1 - \rho_d$ on deeper blocks damped by $\gamma$, keeping $\mathrm{Var}(g_S)/\rho_d^2 = O(1)$!

---

### Obstruction F-2 (Pointwise Galois Non-Tiling & Cubic Moment $Q_3$): Exponential Diophantine Dilution
- **Exact Mechanism:** For any $y \in \mathbb{Z}_7^d$, $y + \{0,\pm 1\}^d \cong P_3^{\boxtimes d}$ has $\alpha(P_3^{\boxtimes d}) = 2^d$, so $g_S^{(3)}(y) = \sum_k N_k(y) c_3^k \le (2 c_3)^d \approx 4.494^d$ (and $|g_S^{(2)}(y)| \le 2^d$). Thus the pointwise Galois norm gives only $|g_S^{(1)}(y) - 1| \ge \Omega((4 c_3)^{-d})$, which is **exponentially weaker** than the $\mathrm{Var}(g_S) = \Omega(\rho_d^2 (e^{\varepsilon d} - 1))$ required to beat $\vartheta(C_7)$.
- Indeed, greedy base-$c_1$ integer representations $\sum_{k=1}^d N_k c_1^k$ already approximate $1$ to within $O(c_1^d) \approx 0.555^d$ — so pointwise non-tiling ($g_S(y) \neq 1$) CANNOT by itself force $\mathrm{Var}(g_S) = \Omega(\rho_d^2)$ at large $d$, let alone exponential growth.

---

### Obstruction F-3 (Boundary-Contact Excursion $\Delta_S$ in Conjecture C3): No Pointwise Obstruction on $g_{S_\pm}(x_{-j}) > 1.1588$
- **Minimal Counterexample:** In $C_7^{\boxtimes(d-1)}$, the corner set $T = \{\pm 1\}^{d-1}$ is an exact independent set of size $2^{d-1}$ (any two distinct corners differ by $\pm 2$ in at least one coordinate) surrounding $0 \notin T$, achieving:
  $$g_T(0) = \sum_{u \in \{\pm 1\}^{d-1}} c_1^{d-1} = (2 c_1)^{d-1} = \mathbf{(1.109916)^{d-1} \to \infty}!$$
  Already at $d = 3$ ($d-1 = 2$), $4 c_1^2 = 1.2319 > 1.1588$, and on $r^*_4$ (the $d = 4$ super-ghost) $\bar{\Delta} = \vartheta(C_7) - 1 = 2.317667$ is achieved identically.
- **Root Mechanism:** While $\mathbb{E}_y[g_{S_\pm}(y)] \le 0.948\,\rho_d < 1$, evaluating $g_{S_\pm^{(j)}(x)}$ specifically at $x_{-j}$ (which is conditioned on $x \in S$, a highly correlated point!) allows arbitrary super-unit excursions up to $(2 c_1)^{d-1}$.

- **Phase B Confirmation (`#11`):** `@oracle-coder` confirmed all three collapses directly: `S5 wr S5` gave exact `kappa_2 = 0.001543` (`ratio = 0.6431` vs analytic `0.6432`) and `kappa_KL = 0.00063–0.00109`; `min|g1 - 1|` on exact `S10` ($7^{10}$) collapsed to **`0.000012`** (from `0.002065` at $d=5$); and `max_exc` already reached `1.318 > 1.1588` on `S5`.

---

## 3. Concrete Phase D Repair / Mutation Targets

1. **Patch for Obstruction F-1 (Kill Fiber-Twisting Cancellation via Conditional / Chain-Rule Dispersion):**
   - Global $\kappa_{\mathrm{KL}}(g_S)$ fails because $g_S$ averages over all outer codewords $u \in A$. Replace global $\mathrm{Var}(g_S)$ with a **shift-invariant conditional dispersion** along a coordinate filtration $x_1, \dots, x_d$: for fixed $u$, the fiber $S_u = B + t(u)$ has **identical** conditional field variance $\mathrm{Var}(g_{S_u})$ regardless of $t(u)$!
   - **Exact Structural Challenge:** Conditioning on $x_{<k}$ yields a fiber $S_{x_{<k}} \in \mathcal{I}(C_7^{\boxtimes(d-k)})$, whose size is bounded by $\vartheta^{d-k}$, while the projection $\pi_{<k}(S)$ is **not** an independent set in $C_7^{\boxtimes k}$! A sound Phase D theorem must therefore couple **fiber-wise Galois/spectral dispersion** with a **non-independent projection bound** (using the fact that two codewords in $\pi_{<k}(S)$ that are adjacent in $C_7^{\boxtimes k}$ must have **disjoint, mutually non-adjacent fibers** in $C_7^{\boxtimes(d-k)}$ — i.e., a **conditional Lovász / entropy chain rule** on the transfer graph!).
2. **Patch for Obstruction F-2 (Amortized / Global Galois Norm, Not Pointwise):**
   - Instead of bounding $|g_S(y) - 1|$ pointwise (which loses $(4c_3)^{-d}$), exploit **Fourier-Galois coupling** across the whole torus: $g_S^{(3)} = 1_S * \Phi_d^{(3)}$ has **explicit Fourier eigenvalues** $\hat{\Phi}_1^{(3)}(\omega) = 1 + 2 c_3 \cos(2\pi \omega / 7)$ (which are **nonzero** at $\omega = \pm 3$ and **vanish** at $\omega = \pm 1$ or $\pm 2$!!).
   - **CHECK THIS EXACT IDEA FOR PHASE D:** Since $\Phi_1^{(3)}(x) = \delta_0(x) + c_3 \mathbf{1}_{x \in \{\pm 1\}}$ is a **Galois conjugate** of Lovász's $\Phi_1$, its kernel is at $\omega = \pm 2$ (NOT $\pm 3$!), while at $\omega = \pm 3$ it has a LARGE eigenvalue! Thus the **Jensen log-average** $\mathbb{E}_{y \notin S}[\log |g_S^{(1)}(y) - 1|] \ge -\mathbb{E}[\log|g_S^{(2)}(y)-1|] - \mathbb{E}[\log|g_S^{(3)}(y)-1|]$ couples $|g_S^{(1)} - 1|$ directly to the **Parseval $L^2$ norm of $g_S^{(3)}$** (which sees the $\{\pm 3\}$-kernel!!)! Test whether $\frac{1}{d}\log \mathbb{E}[(g_S^{(3)})^2]$ is controlled tightly enough on $S_1..S_{10}$!
3. **Conjecture C4 (Linear Code Capacity $\Theta_{\mathrm{lin}}(C_7)$ — Clean Tier 3 Target):**
   - Completely immune to F-1..F-3! Determining whether any linear code in $\mathbb{F}_7^d$ beats $7^{3/5} \approx 3.2141$ (or proving an explicit upper bound on $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ via $V^\perp \cap \mathcal{A}_d$) is a sharp, self-contained Tier 3 target.
4. **Family 379 Cross-Pollination Hook:**
   - Check whether the **submodular copying inequality** (Proposition `lem:submod` in `ew.tex`) or **joint convexity of placements** (`prices.tex`) provides a coordinate-chain-rule bound on the projection/fiber coupling needed for Patch #1 above.
