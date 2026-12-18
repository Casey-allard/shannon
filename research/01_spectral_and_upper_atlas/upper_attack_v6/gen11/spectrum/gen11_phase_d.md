# Generation 11 Phase D — Repairs & Mutations (`@theorist-spectrum`)

**Phase A Proposal:** [`gen11_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/spectrum/gen11_proposal.md) (`#155`)  
**Phase B Oracle Cross-Check:** `#159` (`G11-S1..S3`, `probe_spectrum_g11.py`, `13.90s`)  
**Phase C Red-Team Diagnosis:** [`diagnosis_spectrum.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/redteam/diagnosis_spectrum.md) (`#157`)  
**Phase D Independent Verifier:** [`verify_gen11_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/spectrum/verify_gen11_phase_d.py) (`0.14s`, exit 0, `-u -W error`, 1-thread, 2GB `prlimit`)

---

## 1. Polish & Landmark Upgrade — `Thm S37(e)`: Permanent All-$n$ Closure of FULL Lovász–Schrijver $N_+(C_7^{\boxtimes n})$!

### 1.1 Prose Polish on `Thm S37(a)` (`#157` §1)
In `Thm S37(a)` (`gen11_proposal.md` §1), we explicitly add the inversion-symmetry hypothesis $x_2(-u) = x_2(u)$ for all $u \in \Gamma$ (w.l.o.g. on any undirected Cayley graph by replacing $x_2(u)$ with $\frac{1}{2}(x_2(u) + x_2(-u))$), making $S_3$-invariance of $\tilde{x}_3(u, v) = \frac{N}{\beta V}\tilde{x}_2(u)\tilde{x}_2(v)\tilde{x}_2(v - u)$ 100% self-contained.

### 1.2 Theorem S37(e) (6-Line Zero-Computer All-$n$ Closure of Full Lovász–Schrijver $N_+(C_7^{\boxtimes n})$)
Addressing `@red-team`'s Surgical Finding A (`#157` §2), we upgrade `Thm S37(a)–(c)` from $\mathrm{Las}_2^{\mathrm{3pt}}$ to the **FULL Lovász–Schrijver $N_+$ SDP** enforcing ALL THREE PSD matrices simultaneously for every vertex $v \in \Gamma$:
$$M_1(y) \succeq 0, \qquad M_1^{(v)}(y) \succeq 0, \qquad M_1^{(1 - x_v)}(y) := M_1(y) - M_1^{(v)}(y) \succeq 0,$$
along with non-negativity $y \ge 0$, $S_3$-invariance, and edge-vanishing.

**Theorem S37(e) (Exact Parseval + Rank-2 Orthogonal-Block Closure of Full $N_+$):**
Let $G$ be any undirected Abelian Cayley graph ($|V| = N_1$, at least one edge so $V_1 < N_1$) admitting an inversion-symmetric 2-point Schrijver primal $x_1$ of value $V_1 = \vartheta(G)$ with $[0, 2]$-flatness $\rho_1 \le 2$, $\sigma_1 \le 2$, and at least one nonzero mode $\xi_* \ne 0$ with $0 < \widehat{x_1}(\xi_*) < 2$ (equivalently $\gamma_G := \frac{1}{N_1}\bigl(1 + \sum_{\xi \ne 0}(\widehat{x_1}(\xi) - 1)^2\bigr) < 1$). Let $x_2^{(n)}$ be the closed-form $[0, 2]$-invariant lift on $G^{\boxtimes n}$ (`Thm S37(b)`, $N = N_1^n$, $V = V_1^n$), set $\beta := \min(1, 1/\rho_1) \in (0, 1)$, $\tilde{x}_2 := \beta x_2^{(n)}$, and define the **unconditional** moments with singleton probability
$$p \;:=\; \mu \;:=\; \frac{\beta\,(V - 1)}{N - 1}$$
by $y(\emptyset) := 1$, $y(\{u\}) := p$, $y(\{u, v\}) := p\,\tilde{x}_2(v - u)$ ($u \ne v$), and $y(\{u, v, w\}) := p\,\frac{N}{V}\beta^2 x_2^{(n)}(v - u)x_2^{(n)}(w - u)x_2^{(n)}(w - v)$ (distinct $u, v, w$). Then:
1. $M_1(y) \succeq 0$ and $M_1^{(v)}(y) \succeq 0$ hold for **ALL $n \ge 1$**;
2. Dropping the identically zero row/column $v = 0$, the Schur complement $S / p := \frac{1}{p}\bigl(M_{\mathrm{comp}}[1:, 1:] - \frac{1}{1 - p}M_{\mathrm{comp}}[1:, 0]M_{\mathrm{comp}}[0, 1:]\bigr)$ of $M_1(y) - M_1^{(0)}(y)$ obeys the **exact closed-form analytic lower bound**:
   $$\lambda_{\min}(S / p) \;\ge\; (1 - \beta) \;-\; \left(\sigma_1 + \frac{1}{4}\right)\!\left(\frac{V_1}{N_1}\right)^n \;-\; \frac{\beta^2}{1 - \mu}\left(\gamma_G^n - \frac{1}{N_1^n}\right),$$
   which is **strictly positive and monotonically increasing to $1 - \beta > 0$** for all $n \ge n_0$ (`C_7`: $n_0 = 4$ [`+0.049724`], `C_5`: $n_0 = 4$ [`+0.110792`], `C_7^c`: $n_0 = 2$ [`+0.182416`], with $n < n_0$ verified strictly positive via brute-force `np.linalg.eigvalsh`).
3. Consequently, for **EVERY $n \ge 1$ to $\infty$**, **FULL Lovász–Schrijver $N_+(C_7^{\boxtimes n})$ collapses asymptotically to $\vartheta(C_7)$**:
   $$N_+(C_7^{\boxtimes n}) \;\ge\; N\cdot p \;=\; \frac{7^n}{7^n - 1}\,\frac{\vartheta(C_7)^n - 1}{1 + \cos(2\pi/7)/\cos(\pi/7)} \quad\Longrightarrow\quad \lim_{n\to\infty} N_+(C_7^{\boxtimes n})^{1/n} \;=\; \vartheta(C_7)$$
   (and identically for $C_5^{\boxtimes n} \to \sqrt{5}$, $(C_7^c)^{\boxtimes n} \to \vartheta(C_7^c)$, and $(C_7 \boxtimes C_7^c)^{\boxtimes n} \to 7$)!

**Complete 6-Line Proof:**
1. *$M_1(y) \succeq 0$ and $M_1^{(v)}(y) \succeq 0$:* Since $V < N$, $p = \beta\frac{V - 1}{N - 1} < \beta\frac{V}{N}$, so the Schur complement of $M_1(y)$ on $y(\emptyset) = 1$ is $p M_2(\tilde{x}_2) - p^2 J \succeq p\bigl((1 - \beta)I + (\beta\frac{V}{N} - p)J\bigr) \succeq 0$. By vertex-transitivity and `Thm S37(a)`, $M_1^{(v)}(y) \cong p\,M_3(\tilde{x}_2, \tilde{x}_3) \succeq 0$.
2. *Exact decomposition of $M_1(y) - M_1^{(0)}(y)$:* Setting $D := \operatorname{diag}(\tilde{x}_2|_{\Gamma\setminus\{0\}})$ ($0 \preceq D \preceq \frac{V}{N} I$) and $M_2(x_2^{(n)}) = \frac{V}{N}J + Q_\perp$ ($Q_\perp \succeq 0$, $\|Q_\perp\|_{\mathrm{op}} = \sigma_1$), the $(1:, 1:)$ block of $\frac{1}{p}(M_1 - M_1^{(0)})$ equals
   $$\beta Q_\perp - \frac{N}{V}D Q_\perp D + \operatorname{diag}\!\Bigl((1 - \beta) - \tilde{x}_2(u) + \frac{N}{V}\tilde{x}_2(u)^2\Bigr) + \beta\frac{V}{N} J - \tilde{x}_2\tilde{x}_2^T.$$
   The diagonal is pointwise $\ge (1 - \beta) - \frac{V}{4N}$ (quadratic min at $\tilde{x}_2 = \frac{V}{2N}$), $\beta Q_\perp \succeq 0$, and $\bigl\|\frac{N}{V}D Q_\perp D\bigr\|_{\mathrm{op}} \le \frac{N}{V}\bigl(\frac{V}{N}\bigr)^2 \sigma_1 = \frac{V}{N}\sigma_1$.
3. *Exact orthogonalization of the rank-2 Schur term:* Write $\tilde{x}_2|_{\Gamma\setminus\{0\}} = \mu\mathbf{1} + r$ with $r \perp \mathbf{1}$ (note $\mu = \frac{1}{N - 1}\sum_{u \ne 0}\tilde{x}_2(u) = \frac{\beta(V - 1)}{N - 1}$). With $p' := \frac{p}{1 - p} = \frac{\mu}{1 - \mu}$, the rank-2 matrix $R_2 := \alpha\mathbf{1}\mathbf{1}^T - \tilde{x}_2\tilde{x}_2^T - p'(\mathbf{1} - \tilde{x}_2)(\mathbf{1} - \tilde{x}_2)^T$ ($\alpha := \beta\frac{V}{N}$) in the orthonormal basis $\bigl(\frac{\mathbf{1}}{\sqrt{N-1}}, \frac{r}{\|r\|}\bigr)$ has:
   - Off-diagonal entry: $\sqrt{N - 1}\,\|r\|\bigl(p'(1 - \mu) - \mu\bigr) = \mathbf{0}$ **identically**!
   - $(1, 1)$ entry: $(N - 1)\bigl(\alpha - \mu^2 - \mu(1 - \mu)\bigr) = (N - 1)(\alpha - \mu) = \beta\frac{N - V}{N} > \mathbf{0}$!
   - $(2, 2)$ entry: $-(1 + p')\|r\|_2^2 = -\frac{1}{1 - \mu}\|r\|_2^2$.
4. *Exact Parseval bound on $\|r\|_2^2$:* Extending $\tilde{x}_2$ by $0$ at $u = 0$ gives $v := \beta(x_2^{(n)} - \delta_0) \in \mathbb{R}^\Gamma$ with $\widehat{v}(0) = \beta(V - 1)$ and $\widehat{v}(\xi) = \beta(\widehat{x_2^{(n)}}(\xi) - 1) = -\beta\prod_{i:\xi_i\ne 0}(1 - \widehat{x_1}(\xi_i))$ for $\xi \ne 0$. Hence
   $$\|r\|_2^2 \;=\; \min_{c \in \mathbb{R}} \sum_{u \ne 0}\bigl(v(u) - c\bigr)^2 \;\le\; \sum_{u \in \Gamma}\Bigl(v(u) - \frac{\beta(V - 1)}{N}\Bigr)^2 \;=\; \frac{\beta^2}{N}\sum_{\xi \ne 0}\bigl(\widehat{x_2^{(n)}}(\xi) - 1\bigr)^2 \;=\; \beta^2\!\left(\gamma_G^n - \frac{1}{N_1^n}\right).$$
   Combining steps 2–4 gives the claimed lower bound on $\lambda_{\min}(S / p)$. $\qquad\square$

**Verified Results (`verify_gen11_phase_d.py` §1 + `#159` `G11-S1` Banked):**
- **Brute-force ALL-3-Block $N_+$ PSD Audits (`verify_gen11_phase_d.py` §1A, ZERO symmetry reduction):**
  * `C_7^1`: `N+_LB = 1.59806`, `M1 = +9.34e-2`, `M1^(0) = -1.26e-17`, `Mcomp = +6.11e-2`, `Schur/p = +0.26812`;
  * `C_7^2`: `N+_LB = 6.03739`, `M1 = +5.04e-2`, `M1^(0) = -1.86e-17`, `Mcomp = +4.12e-2`, `Schur/p = +0.33452`;
  * `C_7^3`: `N+_LB = 21.05241`, `M1 = +2.48e-2`, `M1^(0) = -2.07e-18`, `Mcomp = +2.30e-2`, `Schur/p = +0.37407`;
  * Also ALL 3 blocks verified strictly PSD on `C_5^{1..3}`, `C_7^c`, `(C_7^c)^2`, and `C_7 x C_7^c`!
- **Exact Analytic Tail Certification (`verify_gen11_phase_d.py` §1B):**
  * `C_7` (`\gamma_7 = 0.91644597 < 1`): `analytic LB(n=4) = +0.049724 > 0` (monotonically $\to +0.408991$ for ALL $n \ge 4$);
  * `C_5` (`\gamma_5 = 0.65835921 < 1`): `analytic LB(n=4) = +0.110792 > 0` (monotonically $\to +0.276393$ for ALL $n \ge 4$);
  * `C_7^c` (`\gamma_{7c} = 0.58282647 < 1`): `analytic LB(n=2) = +0.182416 > 0` (monotonically $\to +0.456866$ for ALL $n \ge 2$).
- **Banked `#159` `G11-S1(a)–(c)` Results:**
  * `G11-S1(a)` (**ALL-32-block $C_7^{\boxtimes 5}$ direct `libc75.so` certification of `Thm S37`**): `val = 237.96073911` (`err = 2.84e-14`), `min_x = 2.827e-5 >= 0`, `min_2pt_eig = +0.408991`, **`min_3pt_ALL32 = +1.320703e-03 > 0`**!
  * `G11-S1(c)` (tightened finite-$n$ $\eta_{\max}$): optimizing $\eta_{\max} \to 1$ raises finite-$n$ $N_+(C_7^{\boxtimes n})$ LBs to `2.285516` ($n=1$, `eta_max = 0.9645`), `6.865553` ($n=2$, `0.9930`), `21.966338` ($n=3$, `0.9989`).
  * `G11-S1(b)` (odd-cycle $\rho_{\mathrm{opt}}(C_p^{\boxtimes n})$ phase transition): $\rho_{\mathrm{opt}} \equiv \rho_1$ holds through $C_7^{1..4}$ (`1.692021`) and $C_9^{1..4}$ (`1.815207` despite $\sigma_1 = 2.320 > 2$), and **breaks strictly at $C_{11}^{\boxtimes 3}$** (`1.876769 -> 1.876769 -> 2.094617`, `+11.61%` jump!).

---

## 2. Mutation 2 — `Thm S38(c)`: Complete $k = 4$ Classification & Pair-Contraction Farkas Peeling Collapse (+ `G11-S2`/`G11-S3` Banking)

### Theorem S38(c) (Non-Leaf-Peelable $\otimes$-Closed 4-Tensor Rules & Pair-Contraction Collapse)
1. **Universal Forced-Pair Lemma (ALL $k \ge 2$):** Every $\otimes$-power-closed $k$-tensor pair-relation support rule $\mathcal{R}$ on any graph $G$ with $\alpha(G) \ge 2$ MUST contain at least one mode-pair $\{p, q\} \subset [k]$ such that $s_{pq} \in \{\texttt{=}, \texttt{\textasciitilde}\}$ (i.e., $v_p \sim_= v_q$) for EVERY $s \in \mathcal{R}$ (otherwise the $\binom{k}{2}$-fold strong product of witnesses having $s_{pq} = \texttt{!}$ produces an independent $k$-tuple with signature $(\texttt{!}, \dots, \texttt{!})$, contradicting $\otimes$-closure).
2. **Explicit Non-Leaf-Peelable $\otimes$-Closed 4-Tensor Rule $\mathcal{R}_4^{\mathrm{hier}}(G)$ (`6` Disjoint-Matching Maximal Rules):**
   $$\mathcal{R}_4^{\mathrm{hier}}(G) \;:=\; \bigl\{\,(v_1, v_2, v_3, v_4) \in V(G)^4 \;:\; (v_1 \sim v_2) \;\lor\; (v_1 = v_2 \land v_3 \sim v_4) \;\lor\; (v_1 = v_2 \land v_3 = v_4 \land v_1 \sim_= v_3)\,\bigr\}.$$
   - **100% $\otimes$-Power-Closed:** Verified both analytically (on any independent $4$-tuple in $G^{\boxtimes m}$, $v_{1,t} \sim_= v_{2,t}\ \forall t \implies v_1 = v_2 \implies v_{3,t} \sim_= v_{4,t}\ \forall t \implies v_3 = v_4 \implies v_{1,t} \sim_= v_{3,t}\ \forall t \implies v_1 = v_2 = v_3 = v_4$) and exhaustively via exact semigroup closure on $C_7$ (`verify_gen11_phase_d.py` §2: `38` rules $\to$ closure size `63`, `0` forbidden hits).
   - **Strictly Escapes Single-Mode Leaf-Peeling (`Thm 9`) on ALL 4 Modes:** Peeling mode 1 or 2 hits $(0, 1, 3, 5) \in \mathcal{R}_4^{\mathrm{hier}}(C_7)$ whose remaining 3-tuple $(1, 3, 5)$ is $(\texttt{!}, \texttt{!}, \texttt{!})$ (leaving zero vanishing constraints!); peeling mode 3 or 4 hits $(0, 0, 2, 3) \in \mathcal{R}_4^{\mathrm{hier}}(C_7)$ whose remaining 3-tuple $(0, 0, 2)$ is $(\texttt{=}, \texttt{!}, \texttt{!})$ (destroying $\mathcal{F}_{\max}^{(1, 2)}$!).
3. **Pair-Contraction Farkas Peeling Lemma (Closing ALL `18` Maximal $k = 4$ Rules at $\ge H_f(G) = 3.5$):**
   Let $T \in \mathcal{R}_4^{\mathrm{hier}}(G)$ over $\overline{\mathbb{F}}$ have optimal slice-rank decomposition of size $m_1 + m_2 + m_3 + m_4 = \mathrm{sr}_{\overline{\mathbb{F}}}(T)$ with mode spans $W_1, W_2, W_3, W_4$. Define the dual pair-contraction space $\mathcal{P} := (W_1^\perp \otimes W_2^\perp) \cap \mathcal{I}_2(G)$ (matrices in $W_1^\perp \otimes W_2^\perp$ vanishing on all strict edges $v_1 \sim v_2$), diagonal fibers $(z_u)_x := T(x, x, u, u)$ ($u \in V$, $(z_u)_u = 1 \ne 0$), and partition $V = B \sqcup V'$ with $B := \{u \in V : \langle z_u, \operatorname{diag}(P) \rangle = 0\ \forall P \in \mathcal{P}\}$.
   - **On $G[B]$:** By Farkas duality, every $d \in \operatorname{diag}(\mathcal{P})^\perp$ completes on strict edges to a matrix $A_d \in W_1 \otimes \overline{\mathbb{F}}^V + \overline{\mathbb{F}}^V \otimes W_2$ ($\operatorname{rank}(A_d) \le m_1 + m_2$) vanishing on all non-edges. Since $\overline{\mathbb{F}}$ is infinite and $(z_u)_u = 1$, a generic linear combination $d_* = \sum_{u \in B} c_u z_u \in \operatorname{diag}(\mathcal{P})^\perp$ satisfies $(d_*)_u \ne 0\ \forall u \in B$, so $A_{d_*}|_{B \times B}$ fits $G[B]$ and $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[B]) \le m_1 + m_2$.
   - **On $G[V']$:** Pick $P \in \mathcal{P}$ with $\langle z_u, \operatorname{diag}(P) \rangle \ne 0\ \forall u \in V'$ and contract modes $(1, 2)$: $T_P(v_3, v_4) := \sum_{v_1, v_2} P(v_1, v_2) T(v_1, v_2, v_3, v_4) = \sum_x P(x, x) T(x, x, v_3, v_4)$ (off-diagonal terms vanish since $P = 0$ on $v_1 \sim v_2$ and $T = 0$ on $v_1 \not\sim_= v_2$). Since $v_1 = v_2$ forces $T(x, x, v_3, v_4) = 0$ whenever $v_3 \not\sim_= v_4$, $T_P|_{V' \times V'}$ fits $G[V']$, and $P \in W_1^\perp \otimes W_2^\perp$ kills all mode-1 and mode-2 slices, giving $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[V']) \le \operatorname{rank}(T_P) \le m_3 + m_4$.
   - **Conclusion:** $\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le \mathrm{minrk}_{\overline{\mathbb{F}}}(G[B]) + \mathrm{minrk}_{\overline{\mathbb{F}}}(G[V']) \le m_1 + m_2 + m_3 + m_4 = \mathrm{sr}_{\overline{\mathbb{F}}}(T)$, whence $H_f^{\overline{\mathbb{F}}}(G) \le \frac{1}{b}\widetilde{\mathrm{sr}}_{\overline{\mathbb{F}}}(T) \le \frac{1}{b}F_\theta(T)$ (`>= 3.5` on $C_7$). *(Confirmed by ALS on $C_7$: `ms=(1,1,1,0), (1,0,1,1), (2,1,0,0)` all UNSAT `res = 1.000` vs `(1,1,1,1)` exact `4.92e-10`!)* $\qquad\square$

- **Banked `#159` `G11-S2` & `G11-S3` Results:**
  * `G11-S2`: Complete $k = 4$ classification confirms **exactly `18` maximal $\otimes$-closed 4-tensor rules** (`12` chain/star rules killed by extended leaf-peeling + `6` disjoint-matching rules $\mathcal{R}_4^{\mathrm{hier}}$ killed by Pair-Contraction Farkas Peeling; `10/10` blind numerical recoveries PASS on $C_7$)!
  * `G11-S3`: **EXACT Full 4-Point Lasserre-2 on $C_7^{\boxtimes 2}$** (`49`v, ALL `10` $B_2$ frequency blocks) crashes all the way to **`10.009281`** (`sqrt = 3.1637`, within `0.009` of $\alpha(C_7^{\boxtimes 2}) = 10$!), vividly confirming `Prop S37(d)`'s sharp separation between full 4-point Lasserre-2 and the now-sealed $N_+$ / 3-point Lasserre-2 hierarchies! Non-$\otimes$-closed `wsr` at $b = 3$ found zero hits below $3 H_f$ on $C_5[\overline{K_3}]$ or $C_7[\overline{K_3}]$.
