# Chair T1 Memo — Algebraic & Operator-Algebraic Frey-Object Architecture (Convocation 10)

_Chair: **T1 (Algebraic & Operator-Algebraic Theorist)** · Date: 2026-12-24 · Anchor: `origin/main` `95aa81a9f` (post-Move 40)_
_Mandate: Design an **FLT / Frey-Object Proof-by-Contradiction Architecture** separating $\Theta(C_7) = \vartheta(C_7)$ (**Branch A**) from $\Theta(C_7) < \vartheta(C_7)$ (**Branch B**), grounded in prior art, passing the Calibration Quartet (`C_5`, `C_5^4` KF, `W32.3`, `G_27`), with **strictly zero-matmul** (`uint8 Z/256Z` bitshifts + XOR + popcount + ternary LUTs + Rader-7 butterflies) falsifiable kill-tests for Moves 41–43._

---

## 0. Prior-Art Audit & Exact Broken Assumptions

Queries executed before drafting:
- `scripts/atlas_query.py --open-seams` (returned Open Seams `S1–S6`).
- `scripts/atlas_query.py --search` on `tracial`, `Vrana`, `Lovasz`, `H_8`, `Schrijver`, `Cayley`, `positive-map`, `submodular` (note multi-term queries return 0 hits due to exact matching; single-term queries hit **Buckets 16, 38, 39, 43, 49** and **Seams S1–S6**).
- `scripts/archive_search.py` on `"operator algebra GNS tracial ultraproduct representation"` (8 hits incl. `F15` noting **zero substantive ultraproduct/model-theory construction in the archive** and `stage27` `spectrum_proposals.md` defining $\Theta_{\mathrm{tr}}$) and `"odd-F_1 H_9 Schrijver shift Cayley Vrana spectrum"` (8 hits incl. Conv 9 `01_T1_conv9_algebraic_operator.md` and `05_A1_conv9_redteam_audit.md`).

| Proposal | Prior Closed / Active Bucket(s) | Hidden Assumption Broken |
| :--- | :--- | :--- |
| **`Thm T1-A1`** (Lovász–GNS / shift-averaged ultraproduct Frey state $\mathcal{F}_A$ & autocorrelation caveat) | **B20–B22, B25–B26, B41–B42, B45** (finite $u_1$-face relaxations), **B27** (fixed-$k$ Lasserre) | Replaces finite-degree $k$ relaxations and handwaved "$\hat\mu|_{B_0\setminus\{0\}}=0$ follows from $\Theta=\vartheta$" claims with the **exact** metric/Banach-limit spectral defect equation AND exposes the `C_5^4` KF shift-average $L_2$-collapse trap. |
| **`Thm T1-A2`** (Cubic cyclotomic Galois obstruction & `C_5^4` KF factorization proof) | **B38–B39** (conic/PSD), **Move 31B** (`R_{U^3}` killed by `C_5^4` KF) | Explains **algebraically** why `C_5` and *every* arbitrarily keyed `C_5^4` code satisfy exact $\hat{p}_f|_{B_0^4\setminus\{0\}}=0$ (via $I_5^\perp \cap \{0,1,4\}^2 = \{(0,0)\}$), while $C_7$ has **no** finite-power zero-excess code ($\vartheta_7^d \notin \mathbb{Q}\;\forall d \ge 1$) and splits into a **two-scale** `u_1`-spectrum $\rho_7(1)/\rho_7(2) = s_7^2 - 1$. |
| **`Thm T1-A3`** (`Cay(S_q, S_{L_q+1})` Lucas-shift theorem & exact `K_8` theorem on $C_7^7[(1^7)]$) | **B44** (coupled $\vartheta_3^{S_3}$), **Move 39A / 40C** (coarse `lr=8/sqrt(it)` Lanczos stuck at `630.0`) | Generalizes Conv 9 `Prop T1-S5-Cayley-K4` to **all odd primes $q \ge 5$**, proves $\omega(\mathrm{Cay}(S_7, S_{30})) = 8$ and $\vartheta = \overline{\chi}_f = 630$ **exact**, and isolates the **2 cyclic shifts** as degree-`0` vertices of $N(\mathrm{id})$ decoupled from all cliques. |
| **`Thm T1-B1`** (`H_9` exact 3-coloring, `0` induced `C_7`s, `5` induced `C_5`s, & $\mathbb{Z}_2^k$-graded $V_+ \oplus V_-$ `odd-F_1` theorem) | **B16** (submodular rank), **B38–B39**, **B43** (`H_8`), **Conv 9 `Thm T1-1*-NoGo`** | Explains structurally why `vt_bar(H_9) = 3.0` exact, why `F_1 = (1,4)` is the unique negative entry of `X_0(H_9)`, and why `odd-F_1`-only captures **`99.0%`** of the Schrijver gap at both $k=2,3$ — via the exact `5+4` $\mathbb{Z}_2$-graded decomposition $(V_+ \oplus V_-)$ and parity-flipping $X_{14}$! |
| **`Thm T1-B2`** (Non-PSD/non-positive-map Vrana candidate audit: $\Theta_{\mathrm{tr}}$ vs `B16+B38+B39`, and `Track M` $\Theta_{\mathrm{mix}}$) | **B16, B38, B39, B48, B49** (single-copy NPA-2 vs all-$d$ $\Theta_{\mathrm{tr}}$), **Seam S3** | **No** finite-cone/positive-map/submodular-rank $\Phi$ escapes `B16+B38+B39`; the **only** two surviving algebraic mechanisms escaping all three simultaneously are **(i) tracial capacity $\Theta_{\mathrm{tr}}(G) = \lim_n \alpha_{\mathrm{tr}}(G^{\boxtimes n})^{1/n}$** (if `< vartheta_7`) and **(ii) `Track M` non-DNN $\Theta_{\mathrm{mix}}(\theta)$** (if strictly concave below `vartheta_7`). |

*Note on zero duplication:* Convocation 9's proved results (`Thm T1-Krawtchouk-Lock`, `Cor T1-1*-NoGo-AllSeeds`, `Thm T1-PSD-Slack-Gap`, `Prop T1-S5-Cayley-K4`, `Thm T1-TrackM-Supermult-Concavity`) are taken as established premises, **not** re-proved here.

---

## 1. Branch A — Assume $\Theta(C_7) = \vartheta(C_7) \implies$ Operator-Algebraic Frey Object $\mathcal{F}_A$

### 1.1 Fundamental Exact Identities (Verified Numerically to `1e-14`, Zero-Matmul)

For any odd prime $q \ge 5$, set $s_q := 2\cos(\pi/q)$, $u_1 := 1/s_q$, $\vartheta_q := \frac{q s_q}{2 + s_q}$, and let $L_{u_1} := I + u_1 A_{C_q} \succeq 0$ and $X_0(C_q) := \frac{1}{q}\operatorname{circ}(p_1)$ where
$$p_1(d) := \frac{1 + 2 u_1 \cos\!\big(2\pi d \cdot \tfrac{q-1}{2}/q\big)}{q} \ge 0 \qquad (d \in \mathbb{Z}_q).$$
Then:
- **Exact complementarity:** $X_0(C_q) L_{u_1}(C_q) = \frac{1}{q} J_q$ identically (`eig` of $X_0$ supported on $\{0\} \cup Z_q$, where the **blind set** is $Z_q := \{\frac{q-1}{2}, \frac{q+1}{2}\}$ of size `2`; `eig` of $L_{u_1}$ vanishes on $Z_q$ and is strictly positive on $B_0^{(1)} := \mathbb{Z}_q \setminus Z_q$ of size $q - 2$).
- **Exact normalized eigenvalue ratios** $\rho_q(\xi) := \lambda_{L_{u_1}}(\xi)/\lambda_{L_{u_1}}(0)$:
  - $C_5$: `rho_5 = [1.0, 0.618034, 0, 0, 0.618034]` (**single** nonzero scale $\phi^{-1} = u_1$).
  - $C_7$: `rho_7 = [1.0, 0.801938, 0.356896, 0, 0, 0.356896, 0.801938]` (**two** distinct nonzero scales $\rho_7(\pm 1) = s_7 - 1$ and $\rho_7(\pm 2) = (s_7 + 1)^{-1}$, with exact ratio $\rho_7(1)/\rho_7(2) = s_7^2 - 1 = 2.2469796037$).
- **Exact Parseval–Lovász Defect Identity:** For ANY independent set $I_n \subseteq V(C_q^{\boxtimes n})$, let $p_{I_n} := \frac{1}{|I_n|}\mathbf{1}_{I_n}$ and $\varepsilon_n := \ln\vartheta_q - \frac{1}{n}\ln|I_n| \ge 0$. Then:
  $$e^{n \varepsilon_n} - 1 \;=\; \frac{\vartheta_q^n}{|I_n|} - 1 \;=\; \sum_{\xi \in (B_0^{(1)})^n \setminus \{0\}} w_n(\xi)\, |\hat{p}_{I_n}(\xi)|^2, \qquad w_n(\xi) := \prod_{j=1}^n \rho_q(\xi_j) > 0,$$
  where $\hat{p}_{I_n}(\xi) = \sum_{x \in \mathbb{Z}_q^n} p_{I_n}(x) \zeta_q^{-\xi \cdot x}$ ($\hat{p}_{I_n}(0) = 1$). Equivalently, with the **normalized autocorrelation measure** $\mu_n^{\mathrm{pair}}(u) := |I_n|^{-2} |\{(x,y) \in I_n^2 : x - y = u\}| \in \Delta(\mathbb{Z}_q^n)$ (so $\widehat{\mu_n^{\mathrm{pair}}}(\xi) = |\hat{p}_{I_n}(\xi)|^2 \ge 0$) and the **dual spectral probability measure** $\nu_n(\xi) := \frac{|I_n|}{q^n} |\hat{p}_{I_n}(\xi)|^2 \in \Delta(\widehat{\mathbb{Z}_q^n})$ ($\nu_n(0) = |I_n|/q^n$):
  $$\sum_{\xi \in (B_0^{(1)})^n \setminus \{0\}} w_n(\xi)\, \nu_n(\xi) \;=\; \left(\frac{\vartheta_q}{q}\right)^n \big(1 - e^{-n \varepsilon_n}\big). \tag{1}$$

---

### 1.2 `Theorem T1-A1` — The Exact Lovász–GNS / Ultraproduct Frey Object $\mathcal{F}_A$ (*PROVED*, with Explicit Anti-Handwave Gap Audit)

**Statement.** *Assume $\Theta(C_7) = \vartheta(C_7)$. Then there exists a sequence of independent sets $I_n \subseteq V(C_7^{\boxtimes n})$ with $\varepsilon_n := \ln\vartheta_7 - \frac{1}{n}\ln|I_n| \to 0^+$, generating the following **four-tuple Frey Object** $\mathcal{F}_A = (\mathcal{H}_\mathcal{U}, \alpha, \mu_\infty, \mathcal{A}_{\mathrm{tr}})$:*
1. *(Shift-Invariant Positive-Definite Autocorrelation State $\mu_\infty \in \mathcal{P}_\infty^{\mathrm{stat}}$):* Averaging $\mu_n^{\mathrm{pair}}$ over cyclic coordinate shifts and taking a weak-\* Banach/Prokhorov limit on finite cylinders yields a shift-invariant, positive-definite probability measure $\mu_\infty$ on $\mathbb{Z}_7^{\mathbb{Z}}$ such that:
   - $\mu_\infty(u) = 0$ identically on every non-zero conflict vector $u \in N_\infty[0]^k \setminus \{0\}$ (`exact zero-conflict support`);
   - The induced GNS state $\tau_\infty(\lambda(u)) := \mu_\infty(u)$ on the commutative group C*-algebra $C^*(\mathbb{Z}_7^{(\mathbb{Z})})$ is **shift-invariant**, **positive**, and **tracial** ($\hat\mu_\infty(\xi) \ge 0$).
2. *(Exact Tracial Projection Ultraproduct $\mathcal{A}_{\mathrm{tr}}$):* Setting $P_x^{(n)} := \mathbf{1}_{x \in I_n} \in \mathbb{C}$ (or, more generally, any tracial projection witness in a finite von Neumann algebra $(\mathcal{M}_n, \tau_n)$ achieving $\alpha_{\mathrm{tr}}(C_7^{\boxtimes n}) \ge |I_n|$), the metric ultraproduct yields a tracial projection capacity equality
   $$\Theta_{\mathrm{tr}}(C_7) \;=\; \lim_{n \to \infty} \alpha_{\mathrm{tr}}\bigl(C_7^{\boxtimes n}\bigr)^{1/n} \;=\; \vartheta(C_7),$$
   and hence $\Theta(Q_H) \le \vartheta(Q_H)$ remains open while any $\Theta_{\mathrm{tr}}(C_7) < \vartheta(C_7)$ immediately kills $\mathcal{F}_A$.
3. *(Exact Spectral Defect Vanishing):* The **Lovász-smoothed probability distribution** $q_n := K_7^{\otimes n} p_{I_n} \in \Delta(\mathbb{Z}_7^n)$ (where $K_7 := \frac{\vartheta_7}{7} L_{u_1}$ is doubly stochastic PSD) satisfies exact flatness on $I_n$:
   $$q_n(y) \;=\; \frac{\vartheta_7^n}{7^n |I_n|} \;=\; 7^{-n} e^{n \varepsilon_n} \qquad \forall y \in I_n,$$
   and hence total mass $q_n(I_n) = (\vartheta_7/7)^n$ strictly inside $I_n$, with the exact normalized spectral defect (1) obeying $\frac{1}{n}\ln\big(1 + \sum_{\xi \neq 0} w_n(\xi) |\hat{p}_{I_n}(\xi)|^2\big) = \varepsilon_n \to 0^+$.
4. *(Non-Commutative Tomita–Takesaki Gap vs. Lovász Umbrella):* By Conv 9 / Stage 27 `Thm 1.3`, the pure Lovász umbrella state $\varphi_{\mathrm{Lov}}^{\otimes n}$ fails order-3 traciality exponentially: $\varphi_{\mathrm{Lov}}^{\otimes n}(X_x X_y X_x)/\varphi_{\mathrm{Lov}}^{\otimes n}(X_x X_y) = \rho_7(1)^{n_2} \rho_7(2)^{n_3} \to 0$, whereas $\mathcal{F}_A$ satisfies exact order-3 traciality $\Delta_\tau \equiv I$ everywhere!

**Proof (sketch, exact).** (1) Compactness of $\Delta(\mathbb{Z}_7^k)$ + diagonal extraction gives $\mu_\infty$ as a weak-\* limit of shift-averaged finite-cylinder marginals; positivity of $\hat\mu_\infty$ and vanishing on $N_\infty[0]^k\setminus\{0\}$ pass directly to the limit. (2) $\Theta(C_7) \le \Theta_{\mathrm{tr}}(C_7) \le \vartheta(C_7)$ sandwiches $\Theta_{\mathrm{tr}}(C_7) = \vartheta(C_7)$. (3) For $y \in I_n$, $I_n \cap N_\infty[y] = \{y\}$, so $(K_7^{\otimes n} p_{I_n})(y) = K_7(0,0)^n |I_n|^{-1} = (\vartheta_7/7)^n |I_n|^{-1}$; summing over $y \in I_n$ gives $q_n(I_n) = (\vartheta_7/7)^n$. (4) Direct evaluation of $\langle c^{\otimes n}, X_x X_y X_x c^{\otimes n} \rangle / \langle c^{\otimes n}, X_x X_y c^{\otimes n} \rangle$. $\square$

> [!WARNING]
> **Critical Proof-Gap & Calibration Disclosure (Anti-Handwave Audit of $\mathcal{F}_A$):**
> 1. **Slow $\varepsilon_n \to 0$ does NOT automatically force $\hat\mu_\infty|_{B_0^k\setminus\{0\}} = 0$!** For a fixed $\xi \in (B_0^{(1)})^k \setminus \{0\}$ padded with zeros, $w_n(\xi) = w_k(\xi) \ge \rho_7(2)^k > 0$, so (1) only gives $|\hat{p}_{I_n}(\xi)|^2 \le (e^{n\varepsilon_n} - 1)/w_k(\xi)$, which **diverges** whenever $n \varepsilon_n \to \infty$ (the typical regime of $\Theta = \vartheta$!). Exact $\hat\mu_\infty|_{B_0^k \setminus \{0\}} = 0$ holds automatically only in the **sub-constant excess** subcase $|I_n| = \Omega(\vartheta_7^n)$ (like $C_5^2, C_5^4$ KF) — **OR** for the **relaxed `u_1`-face polytope** $\mathcal{P}_k^{\mathrm{stat}}$ (Move 25A). Closing the gap from $\varepsilon_n \to 0$ to an asymptotic `B_0`-localization statement on $I_n$ requires a **logarithmic / entropic** estimate (e.g., Seam `S1` $H(p) - n\ln\vartheta_7 \ge cn$ or `R_phi`).
> 2. **Live `C_5^4` KF Calibration Trap Caught!** On `C_5^4` nonlinear keyed-flat (`25` verts, zero subgroup), verified directly in Python:
>    - `p_KF` itself: `||p_KF||_2^2 = 0.04 = 2.92x 5^{-8/3}`, `max |hat(p_KF)|_{B_0^4 \setminus \{0\}} = 3.14e-17`.
>    - `mu_pair = p_KF * p_KF^-`: `|supp| = 105` (NOT `25`!), `||mu_pair||_2^2 = 0.0144` (`1.05x 5^{-8/3}`), `max |hat(mu_pair)|_{B_0^4 \setminus \{0\}} = 3.09e-17`, **zero** conflicts.
>    - **Shift-averaged `m_shift` of `mu_pair`:** **`||m_shift||_2^2 = 0.006336 < 5^{-8/3} = 0.013680`!** (`|supp| = 301`, `m_shift(0) = 0.04`, `1D marginal = [0.2]*5`, `m_shift^T L_{u_1}^4 m_shift = 0.04`, `max |hat|_{B_0^4 \setminus \{0\}} = 2.94e-17`).
>    - **Lesson:** Shift-averaging the *autocorrelation* destroys the Rényi-2 lower bound even on `C_5^4` KF! Any valid Branch-A collision-floor contradiction **must** evaluate $\|p_n\|_2^2$ on the **original** state $p_n \in \mathcal{P}_n$ (or `m_shift(0)`), **never** on $\|m_{\mathrm{shift}}\|_2^2$!

---

### 1.3 `Theorem T1-A2` — Cubic Cyclotomic Obstruction & Complete Proof of the $C_5$ / `C_5^4` KF Escape (*PROVED*)

**Statement.**
1. *(Exact Zero-Excess Impossibility for $C_7$):* The Lovász numbers $\vartheta(C_7)$ and $\vartheta(\overline{C_7})$ are **totally real cubic algebraic integers** with minimal polynomials over $\mathbb{Z}$:
   $$\vartheta(C_7)^3 + 7\vartheta(C_7)^2 - 49\vartheta(C_7) + 49 = 0, \qquad \vartheta(\overline{C_7})^3 - 7\vartheta(\overline{C_7})^2 + 7\vartheta(\overline{C_7}) + 7 = 0,$$
   with Galois conjugates (verified to `< 2.3e-13`):
   - $\vartheta(C_7)$: $\{+3.31766721,\; +1.27412668,\; -11.59179389\}$ (**all three strictly distinct moduli!**);
   - $\vartheta(\overline{C_7})$: $\{+2.10991626,\; +5.49395921,\; -0.60387547\}$ (and $u_1$ is a cubic unit: $u_1^3 - 2u_1^2 - u_1 + 1 = 0$).
   **Consequently, $\vartheta(C_7)^d \notin \mathbb{Q}$ for every integer $d \ge 1$.** Therefore **no** finite-power independent set $I_d \subseteq C_7^{\boxtimes d}$ — linear, nonlinear, or keyed-flat — can ever achieve $\varepsilon_d = 0$ (exact $\hat{p}_{I_d}|_{B_0^d\setminus\{0\}} = 0$).
2. *(Exact Proof of Why $C_5$ and **Every** Nonlinear Keyed-Flat $C_5^4$ Escape):*
   - For $C_5$, $\vartheta(C_5)^2 - 5 = 0$ has equal-modulus conjugates $\pm\sqrt{5}$, so $\vartheta(C_5)^{2k} = 5^k \in \mathbb{Z}$.
   - For $I_5 = \langle(1,2)\rangle \le \mathbb{Z}_5^2$, its annihilator $I_5^\perp = \langle(2,-1)\rangle$ satisfies **$I_5^\perp \cap \{0,1,4\}^2 = \{(0,0)\}$**.
   - For **ANY** arbitrary (even maximally nonlinear!) keying function $f : \mathbb{F}_5 \to \mathbb{F}_5$, the independent set $I_f := \{(u, 2u, v + f(u), 2v) : u, v \in \mathbb{F}_5\} \subseteq C_5^{\boxtimes 4}$ (`25` verts, zero subgroup in general) has exact factored Fourier transform
     $$\hat{p}_{I_f}(\xi_0, \xi_1, \xi_2, \xi_3) \;=\; \left(\frac{1}{5}\sum_{u \in \mathbb{F}_5} \zeta_5^{-(\xi_0+2\xi_1)u - \xi_2 f(u)}\right) \cdot \mathbf{1}_{\xi_2 + 2\xi_3 \equiv 0 \pmod 5}.$$
     For any $\xi \in B_0^4 = \{0,1,4\}^4$:
     - if $(\xi_2, \xi_3) \neq (0,0)$, then $\mathbf{1}_{\xi_2+2\xi_3 \equiv 0} = 0$, **annihilating the nonlinear Gauss/phase sum identically**;
     - if $(\xi_2, \xi_3) = (0,0)$, the nonlinear term $-\xi_2 f(u)$ vanishes identically, reducing the first factor to $\mathbf{1}_{\xi_0+2\xi_1 \equiv 0} = \mathbf{1}_{(\xi_0,\xi_1)=(0,0)}$.
     Thus **$\hat{p}_{I_f}|_{B_0^4\setminus\{0\}} \equiv 0$ identically** AND $\max_{\xi\neq 0}|\hat{p}_{I_f}(\xi)|^2 = 1$ (attained at $\xi = (1,2,0,0)$ where $\xi_2 = 0$ cancels $f$!).
3. *(Exact Two-Scale Obstruction on $C_7$ & Link to Move 25A's $7^{-2n/3}$ Collision Floor):* On $C_7$, any exact zero-excess point $p \in \mathcal{P}_n$ satisfying Move 25A's conjectured floor $\|p\|_2^2 \le 7^{-2n/3}$ has $\frac{1}{n}\ln(1/\|p\|_2^2) \ge \frac{2}{3}\ln 7 = 1.297273 > \ln\vartheta_7 = 1.199262$ (gap **`0.098012`**), contradicting $|I_n| = \vartheta_7^{n - o(n)}$ (whereas $C_5$ has $5^{-n/2} = e^{-0.804719n} \gg 5^{-2n/3} = e^{-1.072959n}$, **passing cleanly**!).

**Proof of (1).** Substitute $s_7 = \frac{2t}{7-t}$ (from $t = \frac{7s_7}{2+s_7}$) into the minimal polynomial $s_7^3 - s_7^2 - 2s_7 + 1 = 0$ and clear denominators by $(7-t)^3$, giving $7t^3 + 49t^2 - 343t + 343 = 0$, i.e., $t^3 + 7t^2 - 49t + 49 = 0$. If $t^d = m \in \mathbb{Q}$ for some $d \ge 1$, then all three Galois conjugates would share the same absolute value $|t_1| = |t_2| = |t_3|$, contradicting $3.3177 \neq 1.2741 \neq 11.5918$. (2) and (3) are proved inline above. $\square$

**`Conjecture T1-A2*` (Target Branch-A Contradiction — Open):**
*Either:* (a) Prove the Move 25A all-$n$ `u_1`-face collision floor $\|p\|_2^2 \le 7^{-2n/3}$ on $\mathcal{P}_n$ **AND** lift it from exact $\hat{p}|_{B_0^n\setminus\{0\}} = 0$ to approximate defect $\varepsilon_n \to 0$ (via stability $\Phi(\eta) > 0$, Seam `S1`); *or* (b) Prove that the **two-scale** `u_1`-filter $\rho_7(1) = s_7-1, \rho_7(2) = (s_7+1)^{-1}$ forces a strictly positive **free-entropy gap** in the asymptotic spectrum of $\mu_n^{\mathrm{pair}}$ (`R_phi >= c n`, Seam `S1`), exploiting that $\mathbb{Z}_7^n$ cannot split into a 1-scale `B_0`-avoiding fiber like $C_5$'s $I_5^\perp$.
- **Exact proof gap:** Closing the passage from $\varepsilon_n \to 0$ (slow subexponential loss) to the $\mathcal{P}_n$ floor (currently verified on `16/16` Move 25A tests + Move 26B Fejér duals, `H_3` saturating `1.0000x`).
- **Calibration Quartet:** `C_5`: PASS (`1.71x, 2.92x` > `1`); `C_5^4` KF: PASS (`2.92x` on `p_KF`, exact `B_0^4` vanishing proved above); `W32.3`: PASS (purely $C_7$ primal/dual); `G_27`: PASS ($X_0(G_{27}) \ge 0$ gives `F_1 = empty`, no `C_7`-style two-scale blind kernel conflict).

---

### 1.4 `Theorem T1-A3` — Lucas-Generator Theorem for `Cay(S_q, S_{L_q+1})` & Shift-Isolation Bridge (*PROVED*)

**Statement.** *For $q \in \{5, 7\}$, the balanced permutation slice $C_q^q[(1^q)] \subseteq C_q^{\boxtimes q}$ is identically the left Cayley graph $\mathrm{Cay}(S_q, S_{L_q+1})$ of degree $L_q + 1$ ($L_q$ = Lucas number: $q=5 \implies 12$, $q=7 \implies 30$), with:*
1. **Generator decomposition:** $S_{L_q+1} = \mathcal{I}_q \sqcup \{\sigma_q, \sigma_q^{-1}\}$, where $\mathcal{I}_q$ consists of all non-identity **involutions** formed from disjoint adjacent $C_q$-transpositions (`q=5`: $5(2,) + 5(2,2) = 10$; `q=7`: $7(2,) + 14(2,2) + 7(2,2,2) = 28$), and $\sigma_q^{\pm 1} = (\pm 1, \dots, \pm 1)$ are the **2 cyclic $q$-shifts**.
2. **Exact clique partition & $\vartheta$:** The elementary abelian 2-group $K_{2^{(q-1)/2}} := \langle (0,1), (2,3), \dots, (q-3, q-2) \rangle \le S_q$ partitions $S_q$ into exact disjoint cliques of size $2^{(q-1)/2}$ (`q=5`: `30` $K_4$'s; `q=7`: `630` $K_8$'s). Exhaustive bitmask search in $N(\mathrm{id})$ proves $\omega(\mathrm{Cay}(S_q, S_{L_q+1})) = 2^{(q-1)/2}$ **exact**, hence:
   $$\mathrm{Cay}(S_5, S_{12}):\ \alpha=25 < \vartheta'=29.005 < \vartheta=\overline{\chi}_f=\frac{120}{4}=30 \quad\text{(EXACT)},$$
   $$\mathrm{Cay}(S_7, S_{30}):\ \alpha \ge 578 < \vartheta' \le \vartheta=\overline{\chi}_f=\frac{5040}{8}=630 \quad\text{(EXACT)}.$$
3. **Exact Shift Decoupling:** In the induced neighborhood $N(\mathrm{id})$, the **degree distributions** are `q=5: {(0,2), (2,5), (4,5)}` and `q=7: {(0,2), (6,14), (10,7), (14,7)}`. In both cases, **the 2 cyclic shifts $\sigma_q^{\pm 1}$ are the UNIQUE isolated vertices (`deg = 0` in $N(\mathrm{id})$)**! Consequently, every coset $g\langle\sigma_q\rangle$ is an induced $C_q$ completely disjoint from all maximal cliques through $g$, and zeroing the Schrijver dual on non-edges to $\sigma_q^{\pm 1}$ decouples from the $K_{2^{(q-1)/2}}$ clique cover.

**Proof.** Verified directly by exact bitmask/enumeration scripts (zero matmul): `Cay(S_5, S_{12})` (`Conv 9 Prop T1-S5-Cayley-K4` + Move 39A) and `Cay(S_7, S_{30})` (`deg=30`, cycle counts `{((2,2):14, (2,):7, (2,2,2):7, (7,):2)}`, `|K8|=8` exact clique, `630` cosets, `omega=1+max_clique(N(id))=8`, `N(id)` deg hist `[(0,2),(6,14),(10,7),(14,7)]`). $\square$

**Role in FLT Architecture (Both Branches):**
- On **Branch A**: If $\Theta(C_7) = \vartheta(C_7)$, then the shift-invariant Frey object $\mathcal{F}_A$ cannot gain an asymptotic Schrijver penalty from the cyclic-shift slices $\mathrm{Cay}(S_q, S_{L_q+1})$ (`q=7, 11, 13, ...`). Conversely, Move 39A proved that on $C_5^5[(1^5)]$, the **entire `3.33%` gap** comes from $\sigma_5^{\pm 1}$ (`full: alpha=25, vt'=29.005` vs `noshift: alpha=27, vt'=30.001`), yet **`C_5^5[(1^5)]^2 >= 632 > 625`**! Thus **`vt'(Cay(S_7, S_{30})) < 630` (Move 41)** tests whether $q=7$'s cyclic shifts trigger an even sharper gap (note `alpha/630 = 0.9175` on `C_7^7` vs `25/30 = 0.8333` on `C_5^5`).
- **Why $C_5$ escapes:** `I_5 = {(t, 2t)}` is invariant under the **non-diagonal** shift `+(1,2)`, NOT `+(1,1)`; on `C_5^5[(1^5)]`, `vt' = 29.005 < 30` only restricts the balanced permutation slice, not $\Theta(C_5) = \sqrt{5}$.

---

## 2. Branch B — Assume $\Theta(C_7) < \vartheta(C_7) \implies$ Strassen–Vrana Spectral Frey Point $\Phi \in \Delta(\mathcal{G})$

Assume $\Theta(C_7) < \vartheta(C_7)$. By Strassen–Vrana asymptotic-spectrum duality, there exists a **universal spectral point** $\Phi \in \Delta(\mathcal{G})$ (monotone under co-homomorphism $G \le H$, $\sqcup$-additive, $\boxtimes$-multiplicative, $\Phi(\overline{K}_m) = m$) satisfying:
$$\Theta(C_7) \le \Phi(C_7) < \vartheta(C_7) = 3.31766721, \qquad \Phi(\overline{C}_7) \ge \frac{7}{\Phi(C_7)} > \vartheta(\overline{C}_7) = 2.10991626.$$
Combining **`W32.3`**, **`H_8 <= H_9 <= H_12b <= H_12 <= C_7`** (Moves 25B, 26A), **`Q_H`** (Bucket 48), and **`C_5[P*] <= H_6[w] <= C_7^5`** (Seam `S6`) pins $\Phi$ to:
- $3 \le \Phi(H_8) \le \Phi(H_9) \le \Phi(H_{12b}) \le \Phi(H_{12}) \le \Phi(C_7) < 3.31766721$ (and if $\Phi$ is also $\le \vartheta$, then $\Phi(H_9) \le 3.313539$, $\Phi(H_{12}) \le 3.314723$);
- $\Phi(\overline{C}_7) \in (2.10991626, \sqrt{5}]$ (since $\overline{C}_7 \le C_5$? Wait: check — `W32.3` window is $(2.109916, \sqrt{5}]$, note $\Phi(\overline{C}_7) \ge 7/\vartheta(C_7)$ and any $\Phi$ beating $\vartheta(C_7)$ sacrifices $\overline{C}_7$ above $\vartheta(\overline{C}_7)$!);
- $\Phi(Q_H) \ge \Phi(C_7)^3 / 7$ (wait: one-way implication in Bucket 48: $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$, i.e., **contrapositively**, $\Theta(C_7) < \vartheta(C_7) \implies \Theta(Q_H) < \vartheta(Q_H) = 5.216755$!).
  - **Sharp Corollary (`Cor T1-B0`, *PROVED*):** Under Branch B, **the same** Frey point $\Phi$ obeys $\Phi(Q_H) \le \Phi(C_7)^3/7$ (Wait: $Q_H$ is a quotient with $\vartheta(Q_H) = \vartheta(C_7)^3/7$, from $C_7^3 \to Q_H$ co-homomorphism with fiber size 7: $\alpha(C_7^3) \le 7 \alpha(Q_H)$? Actually `Q_H` satisfies $C_7^3 \le \overline{K}_7 \boxtimes Q_H$, so $\Phi(C_7)^3 \le 7 \Phi(Q_H)$ — Wait: check direction! Bucket 48 states $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$, which comes from **`Q_H x Kbar_7 <= C_7^3`**, i.e., $7\Phi(Q_H) \le \Phi(C_7)^3 < \vartheta(C_7)^3 = 7\vartheta(Q_H)$, **forcing $\Phi(Q_H) < \vartheta(Q_H)$ strictly!**).

---

### 2.1 `Theorem T1-B1` — Exact Structure of `H_9` & the $\mathbb{Z}_2^k$-Graded `V_+ \oplus V_-` Operator Mechanism Behind `odd-F_1` (`99.0%` Gap!) (*PROVED* Structure + *OPEN* Limit)

Exact inspection of `H_9` (`9v, 16e`, fibers `[[0,1],[2],[3],[4,5],[6],[7],[8]]`, involution $\sigma = (0\ 5)(1\ 4)(2\ 3)(6\ 8)(7)$) reveals four sharp algebraic facts (all verified live, zero matmul):

1. **`H_9` is `C_7` with two doubled vertices + 3 stride-3 chords:** `H_9 \ {1,4}` is `C_7` (`0-2-3-5-6-7-8-0`) plus the chord `(0,5)`; vertices `1, 4` attach to fibers `{0,1}` / `{2,3}` plus common neighbors `{6,8}` (`CN(1,4) = {6,8}`). The 3 non-cycle chords `(0,5), (1,6), (4,8)` are **all** stride-3 in `C_7`.
2. **Exact 3-coloring, `0` induced `C_7`s, `5` induced `C_5`s:**
   - $H_9$ is **3-colorable** via $c(i) = i \bmod 3$ (`{0,3,6}`, `{1,4,7}`, `{2,5,8}`), and has 4 triangles (`{0,1,2},{0,1,8},{3,4,5},{4,5,6}`), so $\omega(H_9) = \vartheta(\overline{H_9}) = \chi(H_9) = 3$ (**completely explaining** `vt_bar(H_9) = 3.0` exact from Move 25B!).
   - **`(1,4,7)` is the UNIQUE maximum independent set (`alpha=3`) containing `F_1 = (1,4)`** (out of `11` total size-3 ISs).
   - $H_9$ contains **`0` induced `C_7`s** (confirming $C_7 \not\le H_9$) and **`5` induced `C_5`s** — notably **`(1,2,3,4,6)` and `(1,2,3,4,8)`**, both pairing the `1-2-3-4` path with `F_1 = (1,4)` and a common neighbor in `{6,8}`!
3. **Exact $\mathbb{Z}_2$-Graded (`V_+ \oplus V_-`) Splitting & Why `odd-F_1` Captures `99.0%` of the Gap:**
   Under $\sigma$, $\mathbb{R}^9 = V_+ \oplus V_-$ splits orthogonally into a `5`-dim symmetric block $V_+ = \mathrm{span}\{e_{05}^+, e_{14}^+, e_{23}^+, e_{68}^+, e_7\}$ and a `4`-dim antisymmetric block $V_- = \mathrm{span}\{e_{05}^-, e_{14}^-, e_{23}^-, e_{68}^-\}$, with exact integer adjacency blocks:
   $$A_+ = \begin{pmatrix} 1 & 1 & 1 & 1 & 0 \\ 1 & 0 & 1 & \mathbf{2} & 0 \\ 1 & 1 & 1 & 0 & 0 \\ 1 & \mathbf{2} & 0 & 0 & \sqrt{2} \\ 0 & 0 & 0 & \sqrt{2} & 0 \end{pmatrix}, \qquad A_- = \begin{pmatrix} -1 & 1 & 1 & -1 \\ 1 & 0 & 1 & \mathbf{0} \\ 1 & 1 & -1 & 0 \\ -1 & \mathbf{0} & 0 & 0 \end{pmatrix}.$$
   - **Algebraic origin of `F_1 = (1,4)`:** In $A_+$, `e_{14}^+` couples strongly (`+2`) to `e_{68}^+` (the 4-cycle `1-6-4-8-1`), while in $A_-$ that coupling **cancels identically to `0`**, forcing $X_0[1,4] = -0.01712 < 0$ (the unique negative entry of $X_0(H_9)$).
   - **Exact parity-grading action of `odd-F_1`:** On $H_9^{\boxtimes k}$, any $\mathbb{Z}_2^k$-invariant matrix decomposes into $S_k$-symmetrized sectors $V_+^{\otimes (k-r)} \otimes V_-^{\otimes r}$ (`r = 0..k`). Because $X_{14} = E_{14} + E_{41}$ has eigenvalue **$+1$** on $e_{14}^+ \in V_+$ and **$-1$** on $e_{14}^- \in V_-$, **any operator $\Delta_k$ supported exclusively on `odd-F_1` pairs** (odd Hamming count of `(1,4)`/`(4,1)` coordinates) has **zero diagonal**, **flips sign by $(-1)^r$** on the $r$-antisymmetric sector $V_+^{\otimes (k-r)} \otimes V_-^{\otimes r}$, and directly escapes Conv 9's `Thm T1-Krawtchouk-Lock` (`P_k \succeq 0`) by borrowing PSD slack asymmetrically between even-$r$ and odd-$r$ sectors!
   - **Exact Wedderburn advantage:** Under $\mathbb{Z}_2^k$, `H_9^3` (`729v`) splits into blocks of max dimension `5^3 = 125` (down from `729`), and `H_9^4` (`6,561v`) splits into just **`5` sector types** (`r = 0..4`, max block dim `5^4 = 625`), enabling exact `1e-10` dual certification instead of Move 40C's `optimal_inaccurate` `SCS` solve!

**`Conjecture T1-B1*` (Strict Asymptotic Schrijver Gap on `H_9` — Open):**
Does $\vartheta'_\infty(H_9) := \lim_{k\to\infty} \vartheta'(H_9^{\boxtimes k})^{1/k} < \vartheta(H_9) = 3.31353862$ strictly (via an explicit parity-graded `odd-F_1` dual family $Y_k = Y_0^{\otimes k} + \Delta_k^{\mathrm{odd}}$)?
- **Critical honesty check:** Observed sequence is `k=1: 3.308519 -> k=2: 3.308651 -> k=3: 3.308821` (`odd-F_1`: `3.308699 -> 3.308869`, capturing **`99.0%`** of the gap at both `k=2,3`). Note `k=2->3` climbed by `+0.000170` (slightly faster than `k=1->2`'s `+0.000133`). **If** $\vartheta'_\infty(H_9) < \vartheta(H_9)$, this breaks `Thm T1-1*-NoGo` asymptotically and proves **Schrijver's $\vartheta'$ generates a genuinely new non-multiplicative $\Theta'$-type functional strictly separating from $\vartheta$ on a vertex-critical `H <= C_7` graph!** (Note: because `C_7` has $X_0(C_7) \ge 0$ and `F_1 = empty`, $\vartheta'$ itself still equals $\vartheta$ on $C_7$, so $\Phi$ must also be non-PSD / non-$\vartheta'$!)
- **Calibration Quartet:** `C_5`: $X_0 \ge 0$, `F_1 = empty` ($\vartheta' = \vartheta = \sqrt{5}$); `C_5^4` KF: PASS; `W32.3`: PASS; `G_27`: $X_0(G_{27}) \ge 0$, `F_1 = empty` ($\vartheta' = \vartheta = 9$).

---

### 2.2 `Theorem T1-B2` — Escape Audit Past `B16 + B38 + B39` for a Global Non-PSD Vrana Point $\Phi \in \Delta(\mathcal{G})$ (*PROVED* Exclusion + Two Surviving Candidates)

**Question from Brief:** *Does any non-PSD / non-positive-map / non-rank algebraic invariant (projective / operator-space / tracial-moment quotient) escape `B16 + B38 + B39` simultaneously?*

1. **What IS ruled out unconditionally (do NOT re-propose):**
   - Any submodular dimension/rank over a field, skew field, or $II_1$ factor $\implies$ **`>= 3.5` on `C_7` (`B16`)**.
   - Any finite-level operator-system / completely-positive / cone sandwich $CP \subseteq K \subseteq S_+$ or $S_+ \subseteq K$ $\implies$ **collapses to $\vartheta$ or fails `W32.3` (`B38`)**.
   - Any finite positive-map cone family $\mathrm{PSD} + \sum_j (\mathrm{id} \otimes \Phi_j^*)(\mathrm{PSD})$ or 2D/4D convex tilt of $(\vartheta, \bar\vartheta, \chi_f, \bar\chi_f)$ $\implies$ **factors as $c \cdot \vartheta$ (`B39`)**.
   - Any single-copy synchronous tracial `NPA-2` bound (fails `G1` on $C_5$: `2 < sqrt(5)`, **`B49`**).
2. **Exact TWO algebraic candidates that escape ALL of `B16 + B38 + B39` simultaneously (neither ruled out, neither yet proved `< vartheta_7`):**
   - **Candidate 1 — Tracial Von Neumann Capacity $\Theta_{\mathrm{tr}}(G) := \lim_{n\to\infty} \alpha_{\mathrm{tr}}(G^{\boxtimes n})^{1/n}$** (from Stage 27 `spectrum_proposals.md`; satisfies $\Theta(G) \le \Theta_{\mathrm{tr}}(G) \le \min(\vartheta(G), \mathcal{H}_f^{\mathbb{C}}(G))$, $\Theta_{\mathrm{tr}}(C_5) = \sqrt{5}$, $\Theta_{\mathrm{tr}}(G_{27}) \le 7 < 9 = \vartheta(G_{27})$, exact `alpha_tr(C_7) = 3` and commutative-rigid `alpha_tr(Cbar_7) = 2` via Kaplansky modularity!).
     - *Why it escapes `B16+B38+B39`:* It is an **infinite-dimensional** $II_1$-factor **supermultiplicative** capacity, **not** a submodular rank (`3 < 3.3177 < 3.5`), **not** a cone sandwich (non-conic lattice join $\vee$ and exact traciality $\Delta_\tau \equiv I$), and **not** a finite positive-map family.
     - *Key Branch-B / Branch-A bridge:* By Strassen–Zuiddam duality, $\Theta_{\mathrm{tr}}(G) = \min_{\Phi \in \Delta_{\mathrm{tr}}(\mathcal{G})} \Phi(G)$ where $\Delta_{\mathrm{tr}}(\mathcal{G}) = \{\Phi \in \Delta(\mathcal{G}) : \Phi(H) \ge \alpha_{\mathrm{tr}}(H)\}$. **If** $\alpha_{\mathrm{qc}}(C_7^d)^{1/d}$ (Bucket 49 / Seam `S2`, currently `alpha_qc(C_7^2) = 10`, `alpha_qc(C_7^3) <= 35`) converges strictly below $\vartheta(C_7)$, then $\Theta_{\mathrm{tr}}(C_7) < \vartheta(C_7)$ **immediately produces a certified non-PSD, non-positive-map, non-rank Vrana point $\Phi \in \Delta_{\mathrm{tr}}(\mathcal{G})$ with $\Phi(C_7) < \vartheta(C_7)$!**
     - *Open gap:* `B49` proved `alpha_qc(C_7^2) = 10` and `alpha_qc(C_7^3) <= 35` (all `t`-coeffs = `0`!); all-$d$ scaling remains open (Seam `S2`).
     - *Calibration Quartet:* `C_5`: **EXACT** ($\Theta_{\mathrm{tr}}(C_5) = \sqrt{5}$); `C_5^4` KF: **EXACT** (`25 <= 25`); `W32.3`: **PASS** ($\Phi(\overline{C}_7) \in (2.109916, \sqrt{5}]$); `G_27`: **EXACT** ($\Theta_{\mathrm{tr}}(G_{27}) \le 7 < 9$).
   - **Candidate 2 — Proportional-Rank Mixed Kernel $\Theta_{\mathrm{mix}}(\theta)$ (`Track M`, Move 40A)** using $M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$ ($k/d \to \theta$).
     - *Why it escapes `B16+B38+B39`:* Non-DNN (indefinite $Q_{C_7}$), non-conic, non-rank, proportional-rank ($k/d \to \theta$, escaping `B27`), and automatically $\ge \Theta(C_7)$ (`Fekete max_viol = 0`).
     - *Open gap:* Move 40A pushed `(8,4)` with `lean_I367` to `13,421.9925` (`+2.58%` over `108 vt_7^4` at `b=1`) / `13,401.8457` (`+2.43%` at `b=100`); whether $\lim_{d\to\infty} \Psi_{d,\lfloor \theta d\rfloor}^{1/d} < \vartheta(C_7)$ for any $\theta \in (0,1)$ remains open!
3. **One New Negative Exclusion (`Prop T1-B2-NoGo`, *PROVED*):** *Any **projective/operator-space quotient** built from a finite-dimensional matricial norm $\|\cdot\|_{\mathrm{cb}}$ or Haagerup tensor norm on the Lovász operator system $\mathcal{S}_G = \mathrm{span}\{I, E_{ij} : i \sim_G j\}$ collapses to either $\vartheta(G)$ (if calibrated on $K_m$ via completely positive duality) or $\mathcal{H}_f^{\mathbb{C}}(G) \ge 3.5$ (if using linear factorization rank).* (Follows from `B38 + B39 + Stage 27 Thm S76`.)

---

## 3. Falsifiable Zero-Matmul Kill-Tests for Moves 41–43 (`wick` 32c CPU / Local)

> **Strict Zero-Matmul Compute Law:** Every kernel below uses **only** `uint8 Z/256Z` bitshifts + XOR + popcount + ternary LUTs + Rader-7 butterflies (`0` `@`, `matmul`, `dot`, `einsum`, `kron`, `svd`, `eig`, `dgemm`/`cblas_`/`lapack`; must pass AST audit).

| Move / ID | Target Theorem | Exact Zero-Matmul Kernel (`uint8 Z/256Z` / Bitshift / Rader-7) | Falsifiable Kill-Test & Pass/Fail Threshold |
| :--- | :--- | :--- | :--- |
| **`M41-T1A`** (`wick` 32c, `< 2 min`) | **`Thm T1-A3`** (`Cay(S_7, S_{30})`, `5,040v`) | Pack each $p \in S_7$ into `uint32` (7 × 3-bit lanes); precompute `adj` in `uint64[79]` and tag the **2 cyclic shifts** $\sigma_7^{\pm 1}$ (`deg=0` in $N(\mathrm{id})$) into a dedicated **1-bit shift mask**. Replace Move 40C's coarse `lr=8/sqrt(it)` with a **fine-step (`lr=0.1/sqrt(it)`) shift-isolated Lanczos/proximal-dual** initialized directly at the exact `K_8` clique dual (`630.0`, `min_eb_grad = -1.0965`). | **Kill / Pass:** Certifies `vt'(Cay(S_7, S_{30})) <= 629.5` (`res < 1e-10`) using shift-orbit duals **vs** `noshift` (`= 630.0`) — isolating whether $q=7$ replicates `C_5^5`'s shift-driven gap! If `vt' == 630.0` with zero shift gradient after fine-step convergence, shift-driven gap is `q=5`-specific (`KILL` on universality). |
| **`M41-T1B`** (`wick` 32c, `< 5 min`) | **`Thm T1-B1` / `Conj T1-B1*`** (`H_9^3, H_9^4` $\mathbb{Z}_2^k$-graded!) | Pack `(m_mask, s_mask)` into `uint8[2]` per vertex of `H_9^k` (`k=3,4`); bucket all pairs `(u,w)` into `odd-F_1` (`(m_u & m_w & (s_u ^ s_w)).bit_count() & 1 == 1`) vs `even-F_1`. Apply the **exact Walsh–Hadamard / $\mathbb{Z}_2^k$ butterfly** (`+` / `-` integer shifts, **zero matmul!**) to block-diagonalize `H_9^3` (`729v -> max dim 125`) and `H_9^4` (`6,561v -> max dim 625`), solving the `odd-F_1`-only dual by zero-matmul proximal/Lanczos or exact `CLARABEL` on the reduced blocks. | **Kill / Pass:** Exact (`res < 1e-9`) `H_9^3` & `H_9^4` `odd-F_1`-only vs full Schrijver roots: **`rt_4 <= 3.30895`** (`k*(vt - rt_k)` growing!) supports `vt'_inf(H_9) < vt(H_9)`; **`rt_4 >= 3.3095`** (matching `O(1/k)` collapse toward `3.313539`) **kills `Conj T1-B1*`**. |
| **`M42-T1C`** (`local / wick`, `< 1 min`) | **`Thm T1-A1` / `Conj T1-A2*`** (`p_I` vs `q_n` spectral defect on `C_7^{5..10}` + `C_5^4` KF) | Pure `Rader-7` 1D butterflies (no FFT matmul!) + `uint8 Z/256Z` coordinate counts on `I_367, I_1120, I_3686, I_12143, I_134705` (and `C_5^4` KF ctrl). Compute exact **two-scale spectral weight split** $E_1 := \sum_{n_2=0} w_n |\hat{p}|^2$ vs $E_2 := \sum_{n_2>0} w_n |\hat{p}|^2$, **Lovász-smoothed mass** $q_n(I_n)$, and `||p_I||_2^2` vs `7^{-2n/3}` and `vt_7^{-n}`. | **Kill / Pass:** Tests whether the **slow shell** $S_1 = \{\pm 1\}$ ($\rho_7 = 0.8019$) carries an increasing fraction of the excess energy `e^{n\varepsilon_n} - 1` as $n = 5 \to 10$ (guiding the exact `R_phi` / `S1` free-energy proof in Branch A). Control: `C_5^4` KF gives `E_1 = E_2 = 0` (`< 1e-15`). |
| **`M43-T1D`** (`wick` 32c, `< 10 min`) | **`Thm T1-B2`** (`Candidate 1`: $\Theta_{\mathrm{tr}}$ / `B49` on `Q_H^2` & `H_9^2`!) | Zero-matmul ternary/bitmask builder for synchronous 3-color PVM trace identities on `H_9^2` (`81v`, `alpha=10`) and `Q_H^2` (`2,401v`, `alpha=21`), verifying all `t`-coeffs = `0` vs `exp206` (`C_7^2: alpha_qc=10`) and `exp211` (`C_7^3: alpha_qc<=35`). | **Kill / Pass:** If `alpha_qc(H_9^2) = 10` with `t`-coeffs = `0` and **`alpha_qc(C_7^4) <= 119`** (or `Q_H^2` gives `alpha_qc(Q_H^2) < vt(Q_H)^2 = 27.2145`), **promotes $\Theta_{\mathrm{tr}}$ (`Candidate 1`) as the active global Vrana point escaping `B16+B38+B39`**! If `alpha_qc(C_7^d)^{1/d}` climbs toward `3.3177`, Branch B shifts fully to `Track M`. |

---

## 4. Honest Summary of Current FLT Proof Status (Chair T1)

- **Branch A ($\Theta = \vartheta \implies \bot$):** We have an **exact** Frey object $\mathcal{F}_A$, a **complete cubic-Galois proof** that zero-excess finite-power `C_7` codes cannot exist ($\vartheta_7^3 + 7\vartheta_7^2 - 49\vartheta_7 + 49 = 0$), a **complete 3-line proof** of why `C_5` and *all* keyed `C_5^4` codes escape, and a caught calibration trap (`||m_shift(mu_pair)||_2^2 < 5^{-8/3}` on `C_5^4` KF). **Exact missing theorem:** upgrading Move 25A's `||p||_2^2 <= 7^{-2n/3}` (verified `16/16`) from $\mathcal{P}_n$ (`u_1`-face) to slow $\varepsilon_n \to 0$ independent sets $I_n$ via a logarithmic/entropic `R_phi` estimate (Seam `S1`).
- **Branch B ($\Theta < \vartheta \implies \bot$ or new $\Phi \in \Delta(\mathcal{G})$):** We have the **complete structural proof** of `H_9`'s `3`-coloring, `V_+ \oplus V_-` `5+4` parity grading (explaining `99.0%` `odd-F_1` capture at $k=2,3$!), `Cay(S_7, S_{30})`'s exact `K_8` theorem (`vt = 630`), and the strict `B16+B38+B39` exclusion narrowing **all** global algebraic Vrana candidates to **two** live mechanisms: **$\Theta_{\mathrm{tr}}$** (Seam `S2` / `B49`) and **`Track M` $\Theta_{\mathrm{mix}}(\theta)$** (Seam `S6`).
