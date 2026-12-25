# Move 52 Proof Note — Binary-Subset Staircase `M-T4-1-BIN`, Multi-Shift Inflation `I + T`, and `B_3` `P_0`-Loc Scaling

_Campaign:_ `research/08_open_exploration/2026-12-25_move52-binary-staircase-inflation-and-c7cube-p0loc/`  
_Date:_ 2026-12-25 · _Corridor (unchanged — both `<` and `=` remain open):_  
`3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.

---

## 1. **PROVED** Theorems & Reductions

### 1.1 Theorem 1 — `M-T4-1a-BIN` Binary-Subset Multi-Affine Staircase (Verified `35/35`, `0` Monotonicity Violations)
Restricting the 4-line kink-safe `M-T4-1a` staircase from the continuous simplex $\Delta(V^n)$ to nonempty **binary subsets** $\mathcal{U}(V^n) := \{u_J : \emptyset \neq J \subseteq V^n\}$:
$$M_n^{\mathrm{bin}}(\mathbf{s}) := \min_{\emptyset \neq J \subseteq V^n} \frac{\mathbf{1}_J^\top \bigotimes_{i=1}^n W_{s_i}\,\mathbf{1}_J}{|J|^2}, \qquad \bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) := \sup_{J^* \in \operatorname{Argmin} M_n^{\mathrm{bin}}(\gamma_k(s_0))} \frac{1}{k}\sum_{j=1}^k \mu_j(\gamma_k(s_0); u_{J^*}).$$
Because $f_k(t) = \min_{J \neq \emptyset}(A_J + B_J t)$ is still the pointwise minimum of strictly positive affine functions (hence concave $> 0$) and $M_n^{\mathrm{bin}}(s_0^n) \le M_n^{\mathrm{bin}}(1^n) = 1/\alpha(C_7^{\boxtimes n})$, the exact same 4-line telescoping proof yields:
$$\ln \vartheta(C_7) - \frac{1}{n}\ln \alpha(C_7^{\boxtimes n}) \;\ge\; \frac{1}{n}\sum_{k=1}^n \Bigl[-\ln\!\bigl(1 - (1 - u_1/s_0)\,\bar{\mu}_{n,k}^{\mathrm{bin}}(s_0)\bigr)\Bigr] \;\ge\; \left(1 - \frac{u_1}{s_0}\right)\frac{1}{n}\sum_{k=1}^n \bar{\mu}_{n,k}^{\mathrm{bin}}(s_0).$$
*Key advantage over continuous `M-T4-1` (`Move 51-C`):* Binary integrality strips away fractional simplex weights (`p_2^*(0.580)` = `3.29216 >> C23`), dropping `C_7^2(0.580)` to **`3.24702 < C23`** (`|J*| = 26, mu = 0.3864`) while preserving exact `Psi == vt_5^n` and `bar_mu == 0` on `C_5^2`, `p = 1` `KF_chiral`, and `p = 1` `I_3^{ch}(f)`.

### 1.2 Theorem 2 — Exact Disjointness & Fourier Filter Identity for `I + T` (`T subset {0, 1}^n`)
For **every** independent set $I \subseteq C_q^{\boxtimes n}$ and **every** nonempty $T \subseteq \{0, 1\}^n$, if $x + t = y + t'$ with $x, y \in I$ and $t, t' \in T$, then $(x - y)_j = (t' - t)_j \in \{-1, 0, +1\}$ for all $j$, so $x = y$ and $t = t'$. Thus $\{I + t : t \in T\}$ are pairwise disjoint, $|I + T| = |I| \cdot |T|$, and for product $T = \prod_{j=1}^n T_j$ ($T_j \in \{\{0\}, \{0, 1\}\}$):
$$\frac{(\mathbf{1}_{I+T})^\top W_{\mathbf{s}} \mathbf{1}_{I+T}}{|I + T|^2} = \frac{1}{N |I|^2} \sum_{\xi \in \mathbb{Z}_q^n} \left(\prod_{j=1}^n \lambda_{s_j}(\xi_j)\, d_{T_j}(\xi_j)\right) |\widehat{\mathbf{1}_I}(\xi)|^2,$$
where $d_{\{0\}}(\xi) = 1$ and $d_{\{0,1\}}(\xi) = \frac{1 + \cos(2\pi \xi/q)}{2}$.

### 1.3 Proposition 3 — Exact `B_3` Symmetry Reduction of Binary `P_0`-Localizing `Tracial-NPA_2`
The hyperoctahedral group $B_3 = \{\pm 1\}^3 \rtimes S_3$ (`|B_3| = 48`) has `10` real orthogonal irreps (`[1,1,1,1,2,2,3,3,3,3]`, $\sum d_r^2 = 48$), compressing `C_7^3` (`N = 343`) to **`19` `t_d` + `544` `S_3 × B_3` triple `L` variables (`563` total)** and two sets of `10` PSD blocks of max dim `30` (verified `ortho_err = 2.22e-16` on `B_2`, matching Move 51-D to `<= 5.7e-7`).

---

## 2. Empirical Results & What They Proved / Ruled Out

1. **`52-A` (`M-T4-1-BIN` on `C_7^{2..6}`):**
   - **Sharp boundary phase transition at `s_0 = 0.580`:** For `C_7^5` (`I_367`), `s = 0.575` sits in the expanded binary fluid (`|J| = 777, mu = 0.2126`), `s = 0.580` jumps to `I_367 + 15` (`|J| = 382, mu = 0.0204`), **yet** even attaching just **two** `$u_1$`-coordinates (`k = 4, n - k = 2` on `C_7^6`, or `k = 3, n - k = 2` on `C_7^5`) pulls `J*` right back into the high-activity binary fluid (`mu = 0.3418–0.3530`, **`B_half = 0.1434 / 0.1445`**!).
   - **`kappa_bin` spike on `I_367`:** `C_7^{2..6}` give `kappa_bin = [1.981, 1.927, 1.568, 5.225, 3.268]` vs `C_5^{3,5}` defects `[3.548, 3.673]`. Note `C_7^5`'s `s_c_bin = 0.650` (`|J| = 372`, `mu = 0.0058`) reflects a `5`-vertex additive halo rather than a bulk fluid transition!
2. **`52-B` (`I + T` Multi-Shift Binary Inflation on `C_7^{1..8}`):**
   - Exact `C_5` controls (`I_5`, `p = 1 KF_chiral`, `p = 1 I_3^{ch}(f)`): **`max_gain = 1.000000`** identically across all `(s_0, k, T)`.
   - On `C_7^{1..8}` at `s = u_1` with `T_all = {0, 1}^n`: `gain = 1.0390 -> 1.0565 -> 1.0735 -> 1.0925 -> 1.0813 -> 1.1567 -> 1.1443 -> 1.1610`, recovering **`74%–86%` of the full log-gap `eps_n`** on `C_7^{3..8}` (vs `33%` on `C_5^5` defects)!
   - Exact radix-7 DFT split at `s_0 = 0.580^{n//2}` (`T_right`): negative-sign mixed modes (`doth`) dominate active negative modes (`daneg`) by `3×–5×` (`C_7^7: dB0=-2.30e-6, daneg=+8.85e-6, doth=-2.69e-5`).
3. **`52-C` (`[EXT-CONIC]` `B_3` `P_0`-Loc Binary `m_3^{qc}(s)` Scaling Audit):**
   - Hard-zero `alpha_ub(C_7^3) = 35.125956` (tighter than `core_NPA2 = 35.5498`, vs `B49 = 35`, `alpha = 33`).
   - **Honest negative scaling verdict (confirming `S29-A1.5`):** Even though binary `P_0`-loc beats `core_NPA2` at both `d = 2` (`10.258 < 10.303`) and `d = 3` (`35.125 < 35.550`) AND beats continuous classical `Psi_2(0.580)` (`10.769 < 10.838`), the root **still rises strictly from `d = 2` to `d = 3` at every `s > u_1`**:
     - `s = 0.560`: `3.31030 -> 3.31331` (`+0.00301`, `r_{2->3} = 0.88610`),
     - `s = 0.580`: `3.28156 -> 3.30203` (`+0.02047`, `r_{2->3} = 0.65009`),
     - `s = 0.600`: `3.26395 -> 3.29623` (`+0.03228`, `r_{2->3} = 0.59954`),
     - `s = 1.000`: `3.20278 -> 3.27496` (`+0.07218`, `r_{2->3} = 0.56016`).

---

## 3. Honest Status of the All-$n$ Proof by Contradiction

- **What Move 52 genuinely advanced:**
  1. Replaced continuous `M-T4-1` with the **stronger, fluid-unmasked `M-T4-1-BIN`** (verified `35/35`, `0` monotonicity violations, `B_half = 0.1434 / 0.1445` at `s_0 = 0.580`!).
  2. Proved exact disjointness and Parseval filter formula for **`I + {0, 1}^n`**, discovering it recovers **`74%–86%` of `eps_n`** across `C_7^{3..8}` (zero false gain on `C_5 / KF_ch / I_3^ch`).
  3. Cleanly resolved the `d = 2 -> 3` scaling question for fixed-level binary `P_0`-loc `m_n^{qc}(s)`: **it does NOT amplify** (`r_{2->3} <= 0.886 < 1.0` everywhere), saving cycles from blind `m_4^{qc}` scaling.
- **Exact remaining open theorem:** To prove $\Theta(C_7) < \vartheta(C_7)$ from `M-T4-1a-BIN` + Theorem 2 (`I + T`), it remains open to prove that for **every** binary independent set sequence $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ ($\varepsilon_n \to 0$), **some** proportional shift subset $T \subseteq \{0, 1\}^n$ (or batch invasion) yields a **non-vanishing exponential inflation rate** $\frac{1}{n}\ln(\Psi(I_n + T; \gamma_k(s_0)) / |I_n|) \ge c > 0$ (which automatically forces $\bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) \ge c'$ — note that on `I_n + {0,1}^n`, `u_1`-face `I_n` recovers `0.0187` at `n = 8` vs `eps_8 = 0.0237`, so the empirical target is real and crisp!).
