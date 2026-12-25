# Move 51-C Proof Note — `Open Lemma T4-1` Sprint & Galois Boundary Obstruction

_Campaign:_ `research/08_open_exploration/2026-12-25_move51-open-lemma-t41-s4-pivots-and-m2qc/`  
_Date:_ 2026-12-25 · _Corridor (unchanged — both `<` and `=` remain open):_  
`3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`vt(Cbar_7) = 2.109916264174742`, `u_1 = 0.554958132`).

---

## 1. Clearly Separated **PROVED** Theorems & Exact Certificates

### 1.1 Theorem 1 — `M-T4-1a` Coordinate-Wise Multi-Affine Staircase (Proved in Convocation 12; Verified 30/30 + 0 Monotonicity Violations in `51-C`)
For any vertex-transitive graph $G$ with entrywise-nonnegative optimal Lovász kernel $W_* \succeq 0$ ($W_1 = I + A_G \ge W_*$ entrywise), set $W(t) = (1-t)W_* + t W_1$ (on $C_7$, $s(t) = (1-t)u_1 + t \in [u_1, 1]$), $M_n(\mathbf{t}) = \min_{p \in \Delta} p^\top \bigotimes_i W(t_i)\,p$, and $\gamma_k(t_0) = (t_0^k, 0^{n-k})$. For any $p^* \in \operatorname{Argmin} M_n(\gamma_k(t_0))$, with $\bar{\mu}_{n,k}(s_0) = \sup_{p^* \in \operatorname{Argmin}} \frac{1}{k}\sum_{j=1}^k \mu_j(\gamma_k(s_0); p^*)$:
$$\ln \vartheta(C_7) - \frac{1}{n}\ln \alpha(C_7^{\boxtimes n}) \;\ge\; \frac{1}{n}\sum_{k=1}^n \Bigl[-\ln\!\bigl(1 - (1 - u_1/s_0)\,\bar{\mu}_{n,k}(s_0)\bigr)\Bigr] \;\ge\; \left(1 - \frac{u_1}{s_0}\right)\frac{1}{n}\sum_{k=1}^n \bar{\mu}_{n,k}(s_0).$$
*Status:* **PROVED** (4-line proof, zero `C_1`, zero `G2`, kink-safe). Independently verified at all `30/30` `(n, s_0)` pairs (`n = 2..6`, `s_0 in {0.580, 0.600, 0.620, 0.650, 0.700, 1.000}`) with **0** fixed-`k` monotonicity violations (`Psi_n(s_0^k, u_1^{n-k}) / vt_7^n >= Psi_{n-1}(s_0^k, u_1^{n-1-k}) / vt_7^{n-1}`).

### 1.2 Theorem 2 — Exact Galois Impossibility of $\sum_{a=1}^n c_a u_1^a = 1$ on $C_7$ (All $n$, All Degrees)
On $C_7$, $u_1 = \frac{1}{2\cos(\pi/7)} = 0.554958132087\ldots$ has minimal polynomial $x^3 - 2x^2 - x + 1 = 0$ over $\mathbb{Q}$, with Galois conjugates:
$$u_1 = \frac{1}{2\cos(\pi/7)} = 0.5549581321, \qquad u_2 = \frac{1}{2\cos(3\pi/7)} = \mathbf{2.2469796037 > 1}, \qquad u_3 = \frac{1}{2\cos(5\pi/7)} = -0.8019377358.$$
**Claim.** For **every** $n \ge 1$ and **every** nonzero tuple $(c_1, \dots, c_n) \in \mathbb{Z}_{\ge 0}^n$, $\sum_{a=1}^n c_a u_1^a \ne 1$.

**Proof (2 lines).** Apply the field automorphism $\sigma_2 : \mathbb{Q}(u_1) \to \mathbb{Q}(u_2)$ sending $u_1 \mapsto u_2$. Since every $c_a \in \mathbb{Z}_{\ge 0}$ is fixed by $\sigma_2$ and $\sum_a c_a \ge 1$,
$$\sigma_2\!\left(\sum_{a=1}^n c_a u_1^a\right) = \sum_{a=1}^n c_a u_2^a \ge u_2^1 = 2.2469796037\ldots > 1 = \sigma_2(1). \qquad \square$$

*Contrast with $C_5$:* On $C_5$, $u_1 = \frac{\sqrt{5}-1}{2}$ has Galois conjugate $u_2 = \frac{-\sqrt{5}-1}{2} = -1.618034 < 0$, allowing odd/even cancellation (`167` exact solutions with `a <= 8, deg <= 10`, minimum degree `2`: $u_1 + u_1^2 = 1$, $u_2 + u_2^2 = -1.618 + 2.618 = 1$, $\bar{a}_{\min} = 1.381966$).

*Quantitative note:* On $C_7$, $u_1 + u_1^2 = 0.8629366605$ (deficit $0.1370633395$); the closest degree-$\le 2$ sum to $1$ is $2 u_1 = 1.1099162642$ (err `0.109916`), and the closest degree-$\le 3$ sum is $u_1 + u_1^2 + u_1^3 = 1.0338518493$ (err `0.033852`). Exact $\mathbb{Q}(u_1)$ enumeration (`a <= 8, deg <= 10`) confirmed **0** solutions.

*Scope caveat (no overclaim!):* Theorem 2 rules out **exact** $\mathbf{1}_I \in \ker(A_n)$ (`|I| = vt_7^n`) for all $n$. It does **not** by itself rule out $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ ($\varepsilon_n \to 0$) where $P_x(u_1^n) = 1 + \delta(x)$ has small nonzero $\delta(x) \in \mathbb{Q}(u_1)$ with large conjugate $\sigma_2(\delta(x))$.

### 1.3 Proposition 3 — Exact 1-Step Outside-Invasion Bound
For any binary independent set $I \subseteq C_7^{\boxtimes n}$ of size $M$ and weight vector $\mathbf{s} = (s_0^k, u_1^{n-k})$, let $P_x(\mathbf{s}) := (W_{\mathbf{s}} \mathbf{1}_I)(x)$. Whenever the invaded outside set $V_{\mathrm{inv}} := \{x \notin I : P_x(\mathbf{s}) < 1\}$ is nonempty, setting $q = u_{V_{\mathrm{inv}}}$ and $p_\varepsilon = (1 - \varepsilon) u_I + \varepsilon q$ yields the closed-form quadratic upper bound:
$$M_n(\mathbf{s}) \le a_0 - \frac{(a_0 - b)^2}{a_0 - 2b + c} < \frac{1}{|I|}, \qquad a_0 = \frac{1}{M},\; b = \frac{\mathbb{E}_{x \in V_{\mathrm{inv}}}[P_x]}{M},\; c = q^\top W_{\mathbf{s}} q,$$
(clamped at $\varepsilon^* = 1$ if $a_0 - b \ge a_0 - 2b + c$).

### 1.4 Exact Rational Certificate — `W6_B3` `S87` (`6/6` `m49b` Rows Closed!)
From `WAVE6/W6_B3.md` §2.1 (`D = 623,985,576`, `M = 2,218,112,000`), verified in **exact Python `int` arithmetic** (zero floating point, zero matmul):
- `max |125 * (W_{3/5}^{\otimes 3} n)_i - M| = 0` on all `87` support vertices,
- `min (125 * (W_{3/5}^{\otimes 3} n)_i - M) = 73,344,760 > 0` on all `256` off-support vertices,
- `m_* = 2,218,112 / 77,998,197 = 0.028437990688425785` (`< m_B = 0.028438620865982603`),
- `C_1 = +0.395918`, **`C_1^{opt} = +0.462439`** (`c^* = 1.5565`), **`Phi_3 = +2.033425`** (`cg_res = 2.48e-13`, satisfying exact Cauchy–Schwarz `Phi_3 >= C_1^{opt} >= C_1`!).
- **New `C_7^6@0.60` global minimum update:** Tensor square **`S87 ⊗ S87`** lowers `m_6(0.60)` strictly below Move 50's `0.0008110457` to **`0.0008087193`** (`supp = 7,569`, `kkt = 3.53e-14`)! (At `C_7^5@0.60`, `p_2^* ⊗ S87 = 0.0026520437` stays strictly above Move 50's `I_367`-halo minimum `0.0026467`.)

---

## 2. Empirical Evidence from `51-C` (Staircase, Entanglement, Invasion) & `51-D` (`m_2^{qc}(s)`)

### 2.1 Fluid-to-Code Crossover & `k = 1` `(s_0, u_1^{n-1})` Saturation (`51-C` C2)
1. **Multi-coordinate `(s_0, u_1^{n-1})` entanglement (new finding!):** Contrary to the even/odd `p_2^*` product hypothesis from Move 50 alone, adding extra $u_1$-coordinates strictly lowers `m / m_prod` even for **`k = 1`**:
   - `s_0 = 0.580`: `Psi_norm = 0.98976 (n=1) -> 0.99292 (n=2,3) -> 0.99370 (n=4) -> 0.99377 (n=5,6,7)` (`m/m_prod: 1.00000 -> 0.99682 -> 0.99596`, `bar_mu: 0.1557 -> 0.1381`).
   - `s_0 = 0.620`: `Psi_norm = 0.97495 (n=1) -> 0.98348 (n=2) -> 0.98600 (n=3..7)` (`m/m_prod = 0.98880`).
   - `s_0 = 1.000`: `Psi_norm = 0.90425 (n=1) -> 0.93738 (n=2) -> 0.95473 (n=3..7)` (`m/m_prod = 0.94713`, `bar_mu = 0.0253`).
   - **Key takeaway:** At fixed `k = 1`, `Psi_n(s_0, u_1^{n-1}) / vt_7^n` **saturates strictly below `1`** (`0.99377` at `0.580`, `0.95473` at `1.000`) — giving only an `O(1)` constant-factor gap, NOT an exponential $e^{-c n}$ gap!
2. **Fluid-to-code crossover sits sharply at `s_0 ~ 0.620`:**
   - At `s_0 = 0.580` (`Psi_2^{1/2} = 3.29216 > C23`), the `p_2^*` fluid dominates (`B_half = 0.1009–0.1602`).
   - At `s_0 = 0.620` (`Psi_2^{1/2} = 3.25952`), **`I_367`'s dressed halo (`3.27248`, `mu = 0.0303`) overtakes `p_2^*`**, even `k = 2` entangles (`r = 0.99958`), and `B_half` drops to `0.0412` (`n=5`) / `0.0426` (`n=6`).
   - At `s_0 = 0.650, 0.700, 1.000`, code-dominated `B_half` collapses to `0.0203..0.0240`, `0.0119..0.0158`, and `0.0007..0.0009`.

### 2.2 Outside-Invasion Census (`51-C` C3 — Exact Separation vs $p=1$ `C_5` Controls)
- **All 3 exact `C_5` controls (`I_5`, `p=1 KF_chiral`, `p=1 I_3^{ch}(f)`):** **`frac_invaded = 0.0000`, `dm_rel = 0.00000`** at **every** `(s_0, k)`!
- **All `C_7^{1..8}` codes (`I_3..I_12143`):**
  - At `(1, u_1^{n-1})`: `frac_invaded = [0.0000, 0.0513, 0.1935, 0.1666, 0.1103, 0.2915, 0.3050, 0.3422]`, `dm_rel = [0.000, 0.114, 0.326, 0.333, 0.327, 0.439, 0.371, 0.434]`.
  - At `(0.580^{n//2}, u_1^{n-n//2})`: `frac_invaded = [0.5000, 0.7179, 0.6710, 0.6494, 0.6326, 0.7458, 0.7044, 0.6966]`, `dm_rel = [0.300, 0.451, 0.473, 0.480, 0.491, 0.509, 0.494, 0.503]`.
- **Defect control (`C_5^3 I_10`, `C_5^5 KF_ch×{0,2}`):** `frac_invaded = 0.4348 / 0.4065`, `dm_rel = 0.3820` at `(u_1^n)` — confirming that *finite-$n$* invasion (`frac_invaded > 0`) occurs on **any** sub-optimal set including `C_5^{2k}×{0,2}`!

### 2.3 Binary-Subset `m_2^{qc}(s)` Interpretation (`51-D`, `[EXT-CONIC]` `CLARABEL` `chordal_decomposition_enable=False`)
Because $P_x^2 = P_x$ and $\sum_x P_x = \lambda I$ enforce **binary** indicator projections (NOT fractional simplex weights $p_x \in (0, 1)$), $\min_{\lambda \in [1, N]} E(\lambda; s) / \lambda^2$ is a valid lower bound on $\min_{I \subseteq V} \mathbf{1}_I^\top W_s \mathbf{1}_I / |I|^2$ (binary subsets):
- `C_5^2` calibrates at **`5.000000` exact** for all `s in {0.6180, 0.70, 0.85, 1.00}` (`I_5` is binary and achieves `vt_5^2`).
- `C_7^2`: `psi_qc(u_1) = 11.006916` (`lam* = 49.00`), **`psi_qc(0.580) = 10.768654`** (`lam* = 20.54`, strictly below continuous classical `10.8383` because no binary subset attains the fractional weights of `p_2^*(0.580)`!), `psi_qc(0.600) = 10.653363`, `psi_qc(1.000) = 10.257818` (vs hard-zero `10.259595`, `core_NPA2 = 10.302820`, `S29 = 10.063046`). *(Fixed-$k$ `S29-A1.5` diagnostic only — does NOT lift to all $n$!)*

---

## 3. Exact Remaining Barrier to Proving `Open Lemma T4-1`

To prove $\Theta(C_7) < \vartheta(C_7)$ via `M-T4-1`, it **remains open** to prove that there exist $s_0 \in (u_1, 0.58]$ (or $(u_1, 0.62]$), $\theta_0 \in (0, 1)$, and $c > 0$ such that:
$$\liminf_{n \to \infty} \frac{1}{n}\sum_{k=\lceil \theta_0 n \rceil}^n \bar{\mu}_{n,k}(s_0) \ge c > 0.$$
Specifically, the **three exact barriers** exposed by Move 51 are:
1. **Galois non-uniformity barrier:** Theorem 2 kills exact $\delta(x) \equiv 0$ in $\mathbb{Q}(u_1)$, **but** an asymptotic near-code $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ ($\varepsilon_n \to 0$) only requires $P_x(u_1^n) = 1 + \delta_n(x)$ with $\delta_n \to 0$ on average — proving a uniform lower bound on $\mathbb{E}_{x \notin I_n}[\max(0, 1 - P_x)]$ (not just $\delta_n(x) \ne 0$) requires coupling $\sigma_2(\delta_n)$ (which blows up like $2.247^n$!) to the **bounded** combinatorial degree $c_a(x) \le \binom{n}{a} 2^a$.
2. **Fluid-masking barrier:** For $s_0 \le 0.60$, known codes `I_3..I_12143` are **strictly worse** than the fractional `p_2^*` fluid (`3.29216 > 3.25884`), so finite-$n$ `M-T4-1` measurements at `s_0 = 0.580` measure the `p_2^*` fluid rather than asymptotic code rigidity!
3. **`k = 1` saturation barrier:** Fixing $k = 1$ gives only an $O(1)$ factor (`0.99377` at `0.580`, `0.95473` at `1.000`), so any proof MUST engage a **proportional** number of active coordinates $k \ge \theta_0 n$ simultaneously.
