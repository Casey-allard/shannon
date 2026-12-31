# Milestone 2 — `S1` `POSTERIOR.md` ($E_z = \mathbb{E}[A/H-1]$) $\leftrightarrow$ `S1`/`Track M` Bridge & Cross-Axis Obstruction

**Campaign:** Move 104 (`2026-12-31_move104-continuous-trackm-posterior-extraction`) · **Seam:** `S1` (Upper, $\Theta < \vartheta$) $\leftrightarrow$ `S6` (`Track M`)  
**Source Baseline:** `f5274628bb3ddc662f433bac0f0723ef9f8512e7` (`origin/main`)  
**Builds on:** [`POSTERIOR.md`](../../2026-12-27_move99-configuration-entropy/POSTERIOR.md), [`RADIUS.md`](../../2026-12-27_move99-configuration-entropy/RADIUS.md), [`S1_BLIND_AND_DOUBLE_BRIDGE.md`](../../2026-12-31_move103-s1-s3-s4-cross-seam-push/phase1_moves/S1_BLIND_AND_DOUBLE_BRIDGE.md), [`S6_TRACKM_EQUIVALENCE.md`](../../2026-12-31_move102-cross-seam-resolutions/phase1_moves/S6_TRACKM_EQUIVALENCE.md), [`c1-sp-stress-test/README.md`](../../2026-12-18_c1-sp-stress-test/README.md)  
**Standalone Verifier:** [`checks/check_track2_posterior_cross_axis.py`](../checks/check_track2_posterior_cross_axis.py)

---

## 1. Prior-Art Lookup, Broken Assumptions & Implication Challenge

### 1.1 Dual Prior-Art Lookup (`AGENTS.md` Rule 2)
- `scripts/atlas_query.py --open-seams` and `--search "POSTERIOR E_z cross-axis slice disjoint"` / `"B90 B89 B88"`: hit Seam `S1` and closed buckets `B45` ($u_1$-face kills), `B88` (local partner counts vs entropy), `B89` (slope-restricted pair cap), and `B90` (predetermined-order greedy defeated).
- `scripts/archive_search.py` for `"E_z POSTERIOR slice disjoint A/H"` and `"B90 ORDER.md"`: traced Move 99 `POSTERIOR.md` (exact omitted-coordinate identity $E_z(C,\pi) = \mathbb{E}[A/H - 1]$, helper-axis hiding on $o(n)$ axes, and the unexploited cross-axis slice-disjointness / $A^{\otimes(n-1)}$ conditioning question), `RADIUS.md` (exact covering-radius identity and translation-invariant relaxation warning), and `G33.md`.
- **Broken Closed Assumptions:**
  1. Drops `B90`'s predetermined coordinate order and Move 103 M2's 2-point `T_1^{1/2}` / pointwise $w_S \ne 1$ bridge (`S1_BLIND_AND_DOUBLE_BRIDGE.md`) to attack Move 99's exact order-free identity $\inf_{n,C,\pi} E_{z_T}(C,\pi)$ across all $n$ axes simultaneously.
  2. Connects `POSTERIOR.md`'s discrete-code channel discrepancy $E_z(C,\pi)$ algebraically and information-theoretically to `S1`'s continuous global-minimizer entropy excess $(H(p)+\log m_n(s))/n$ and `Track M`'s $\mathcal{CP}$ minorant $L_{1/2}$ of $(M_{d,k})_{\mathrm{sym}}$.

### 1.2 Implication Challenge (`AGENTS.md` Rule 2)
- **Quantifiers & Rates:** For odd $q \ge 5$, $z \in (0,1)$, $b = \frac{2+(q-2)z}{q}$, $p_0 = \frac{(q-2)z}{qb}$, $c = \frac{z}{(1-z)b}$, and $F_q(r) = h_2(r) + r\ln\frac{q-2}{2}$ (nats), `POSTERIOR.md` Eq. (1) gives
  $$\inf_{n \ge 1,\; C \subseteq C_q^{\boxtimes n} \text{ IS},\; \pi \in \Delta(C)} E_z(C,\pi) = \frac{(\rho_q - p_0(z))_+}{c(z)}, \qquad \Theta(C_q) = \frac{q}{2}\exp\!\big[-F_q\big(p_0(z_T) + c(z_T)\inf_{n,C,\pi} E_{z_T}(C,\pi)\big)\big].$$
  At $z = 1/313$ ($p_0 = 5/631 < r_T \approx 0.007926206$), proving $\inf E_{1/313} \ge 0.000205$ yields $F_7(p_0 + c\cdot 0.000205) - F_7(r_T) \approx 3.3306\times 10^{-8} > 0$, certifying $\Theta(C_7) \le 3.317667097 < \vartheta(C_7)$; conversely, exhibiting $(C_n, \pi_n)$ with $E_{z_T} \to 0$ proves $\Theta(C_7) = \vartheta(C_7)$.
- **What Changes:** Because $\inf E_{z_T} > 0 \iff \Theta(C_7) < \vartheta(C_7)$, any claimed lower bound on $E_z$ that fails to distinguish $C_7$ at $z_T$ from $C_5$ at $z_5 \approx 0.01448917$ (where $\inf E_{z_5} = 0$ despite strict positivity on every finite code) or from translation-invariant relaxations is unsound. Our investigation establishes the exact algebraic bridge (`§2`) and proves why cross-axis slice disjointness + union-independence + $B_z^{\otimes(n-1)}$ conditioning alone **cannot** bypass the $C_5$ / Parseval-spike obstruction (`§3`).

---

## 2. Exact Quantitative Bridge: `POSTERIOR.md` ($E_z$) $\leftrightarrow$ `S1` Entropy Excess $\leftrightarrow$ `Track M`

Let $q \ge 5$ be odd and $z \in (0,1)$. For adjacent-pair lists ($K=q$, $L_j = \{r_j, r_j+1\}$), define $(B_z)_{r,x} := z + (1-z)\mathbf{1}_{\{x \in \{r,r+1\}\}}$; for all unordered pairs ($K = \binom{q}{2}$), $(B_z^{\mathrm{all}})_{L,x} := z + (1-z)\mathbf{1}_{\{x \in L\}}$. For any $\pi \in \Delta(\mathbb{Z}_q^n)$, set $f_\pi(L) := (B_z^{\otimes n}\pi)(L) = \sum_x \pi(x) z^{m(x,L)}$ and $W(L) := f_\pi(L)/b^n$.

### 2.1 Exact Channel, KL, and Rate-Entropy Identities (`proved (written proof, independently reviewed)` + `computer-assisted (exact arithmetic)`)
1. **Doubly Stochastic Channel & Divergence Sandwich:** For adjacent pairs ($K=q$), $P_{\mathrm{ch}}(r \mid x) := (B_z)_{r,x}/(qb)$ is doubly stochastic; for all pairs ($K=\binom{q}{2}$), $P_{\mathrm{ch}}$ is column-stochastic with uniform row sum $q/K$. Both induce forward output $P_{\mathrm{fwd}}(L) = f_\pi(L)/(Kb)^n = W(L) P_{\mathrm{unif}}(L)$. Along each axis $i$ given $L_{-i}$, $t(L_i; L_{-i}) = \frac{f_\pi(L_i,L_{-i})}{A_\pi(L_{-i})} = \frac{P_{\mathrm{fwd}}(L_i \mid L_{-i})}{1/K} \in [\frac{z}{b}, \frac{1}{b}]$, giving:
   $$E_z(\pi) = \frac{1}{n}\sum_{i=1}^n \mathbb{E}_{L_{-i}\sim U}\!\left[\chi^2\big(U_K \,\|\, P_{\mathrm{fwd}}(L_i \mid L_{-i})\big)\right] = \frac{1}{n}\sum_{i=1}^n \mathbb{E}_{L_{-i}\sim U}\!\left[\frac{A_\pi(L_{-i})}{H_\pi(L_{-i})} - 1\right],$$
   $$\frac{1}{n}\sum_{i=1}^n \mathbb{E}_{L_{-i}\sim U}\!\left[D_{\mathrm{KL}}\big(U_K \,\|\, P_{\mathrm{fwd}}(L_i \mid L_{-i})\big)\right] \le E_z(\pi), \qquad b\,\mathrm{Var}_{L_i}(t) \le \mathbb{E}_{L_i}\!\left[\frac{(t-1)^2}{t}\right] \le \frac{b}{z}\,\mathrm{Var}_{L_i}(t).$$
   *(The KL bound follows by Jensen's inequality on $\ln$: $\mathbb{E}_{U}[-\ln t] = \mathbb{E}_{U}[\ln(1/t)] \le \ln\mathbb{E}_{U}[1/t] = \ln(1 + \chi^2) \le \chi^2$.)*

2. **Exact Rate-Entropy Identity (Uniform and Non-Uniform $\pi$):** For any nonempty code $C \subseteq C_q^{\boxtimes n}$ and prior $\pi \in \Delta(C)$, let $\tilde{\pi}(x) := \mathbb{E}_{L\sim U}[P(X=x\mid L)]$ be the tilted unconditional marginal and $g = p_0(z) + c(z) E_z(C,\pi)$ (`POSTERIOR.md` Eq. (2); by Chebyshev/FKG association between $m$ and $z^m$, $p_0 \le g \le \frac{q-2}{q}$ lies on the strictly increasing branch of $F_q$). Defining $Q(L,X) := U(L)P(X\mid L)$ and $P_{\mathrm{joint}}(L,X) := \pi(X)P_{\mathrm{ch}}(L\mid X) = P_{\mathrm{fwd}}(L)P(X\mid L)$, the chain rule + Data Processing Inequality under $L_i \mapsto \mathbf{1}_{x_i \notin L_i}$ yield:
   $$\frac{1}{n} D_{\mathrm{KL}}(P_{\mathrm{unif}} \,\|\, P_{\mathrm{fwd}}) = \frac{1}{n}\mathbb{E}_{L\sim U}[-\ln W(C,L)] = D_{\mathrm{KL}}(g \,\|\, p_0) + \frac{1}{n}D_{\mathrm{KL}}(\tilde{\pi} \,\|\, \pi) + \mathrm{br}_{HX},$$
   $$\mathrm{br}_{HX} := \frac{H(\tilde{\pi})}{n} - \ln\frac{q}{2} + F_q(g) - \frac{H(X \mid L)}{n} \ge 0.$$
   For $\pi = \mathrm{unif}_C$, $\frac{1}{n}D_{\mathrm{KL}}(\tilde{\pi}\|\pi) + \mathrm{br}_{HX} = \Delta_{\mathrm{post}}(C,z) := (\frac{\ln|C|}{n} - \ln\frac{q}{2} + F_q(g)) - \frac{H(X\mid L)}{n} \ge 0$. For non-uniform $\pi$, $\mathbb{E}_{\tilde{\pi}}[-\ln\pi(X)] = H(\tilde{\pi}) + D_{\mathrm{KL}}(\tilde{\pi}\|\pi)$ can exceed $\ln|C|$ (verified on $C_7^1$, $z=1/100$, $\pi=(0.8, 0.15, 0.05)$: $\mathrm{br}_E = 0.552847 > \mathrm{br}_C = 0.238379 > \mathrm{br}_{HX} = 0.205681$), while $H(\tilde{\pi}) \le \ln|C|$ preserves $\mathrm{br}_C \ge \mathrm{br}_{HX} \ge 0$ (`POSTERIOR.md` Eq. (3)).

### 2.2 Second-Moment Operator Bridge to `Track M` ($L_{1/2}$ vs $L_{u_1}$) (`proved (written proof, independently reviewed)` + `computer-assisted (exact arithmetic)`)
1. **Exact Adjacent vs All-Pairs Tensor Factorization:** For every $\pi \in \Delta(\mathbb{Z}_q^n)$:
   $$\mathbb{E}_L[W(L)^2] = \pi^\top \big(W_z^{\mathrm{adj}}\big)^{\otimes n} \pi = \sum_{k=0}^n \binom{n}{k} \alpha(z)^{n-k} \beta(z)^k \, \pi^\top \big(J^{\otimes(n-k)} \otimes L_{1/2}^{\otimes k}\big)_{\mathrm{sym}} \pi,$$
   where $L_{1/2} = I + \frac{1}{2}A_{C_q} = B_{1/2}B_{1/2}^\top \in \mathcal{CP}_q$ is the **unique maximal symmetric $\mathcal{CP}$ minorant of `Track M`'s $L_{u_1}$** (`S6_TRACKM_EQUIVALENCE.md` §3), with
   $$\alpha(z) = \frac{4z + (q-4)z^2}{q b^2}, \qquad \beta(z) = \frac{2(1-z)^2}{q b^2}, \qquad \alpha(z) + \frac{2}{q}\beta(z) = 1.$$
   By contrast, for **all unordered pairs** ($K = \binom{q}{2}$), $W_z^{\mathrm{all}} = c_J(z)J + c_I(z)I$ with $c_I(z) = \frac{(q-2)(1-z)^2}{Kb^2}$ ($c_J + c_I/q = 1$) is completely **isotropic on $\mathbf{1}^\perp$**, yet `POSTERIOR.md` Eq. (1) yields the identical asymptotic infimum.
2. **Exact Slice-Marginal Quadratic Form:** For fixed $(i, L_{-i})$, letting $q^{(i, L_{-i})}(a) \propto \sum_{x \in C: x_i=a}\pi(x)z^{m_{-i}(x,L)}$ be the normalized slice marginal on $\mathbb{Z}_q$:
   $$\mathrm{Var}_{L_i}(t) = \beta(z)\, (q^{(i, L_{-i})})^\top \!\left(L_{1/2} - \frac{2}{q} J\right) q^{(i, L_{-i})} = \frac{2(1-z)^2}{q^2 b^2}\sum_{k=1}^{q-1}\!\big(1 + \cos(2\pi k/q)\big)|\hat{\delta}(k)|^2.$$
3. **Why $\mathbb{E}[W^2]$ Blows Up While $E_z$ Can Vanish:** Because $L_{1/2} \in \mathcal{CP}_q$ is PSD and $\mathrm{diag}(L_{1/2}) = \mathbf{1}$, on any code $C$ of rate $\Theta_q$ the $k=n$ term gives $\mathbb{E}_L[W^2] \ge \beta(z)^n \|\pi\|_2^2 \ge (\beta(z)/\Theta_q)^n$. At $C_7$ ($z = 1/313$), $\beta_7/\vartheta_7 = 1.0316816 > 1$; **at $C_5$ ($z = z_5$), $\beta_5/\sqrt{5} = 1.0401652 > 1$**, forcing $\mathbb{E}_L[W^2] \to \infty$ exponentially **even on $C_5$ at $z_5$ where $E_{z_5} \to 0$**! Rare spike queries $L$ inflate $\mathbb{E}[W^2]$ while $E_z$ normalizes by $A(L_{-i})$ and tracks typical queries.
4. **Generalized $G_{27}$ 45-Triangle Check (`proved (written proof, independently reviewed)` + `computer-assisted (exact arithmetic)`):** Partitioning edges by the $45$ triangles $\mathcal{T}$ of $G_{27}$ ($5$ triangles per vertex, $1$ per edge; hit rate $1/9 = 1/\vartheta(G_{27})$) yields $W_z^{\mathcal{T}} = \alpha_{27}(z)J + \beta_{27}(z)L_{1/5}(G_{27})$ (exact `Track M` $\mathcal{CP}_{27}$ matrix $L_{u_1}(G_{27})$). Haemers' bound $\Theta(G_{27}) \le 7$ forces $\rho_{27} \ge 0.040036 > 0$, giving $\inf E_{1/200}(G_{27}) \ge 0.0362056 > 0$ (`6`-IS achieves `7.154652`).

### 2.3 Exact `S1` Continuous Minimizers $\leftrightarrow$ `POSTERIOR.md` $E_z$ Bridge (`proved (written proof, independently reviewed)` + `numerical`)
1. **Parameter & Gap Dictionary ($s \leftrightarrow z$):**
   - `S1` critical endpoint $s = u_1 = \frac{1}{2\cos(\pi/q)}$ ($m_n(u_1) = \vartheta_q^{-n}$) corresponds to `POSTERIOR.md` critical noise $z_T = \frac{2r_T}{(q-2)(1-r_T)}$ ($F_q(p_0(z_T)) = \ln\frac{q}{2\vartheta_q}$):
     - $C_7$: $u_1 \approx 0.55495813 \longleftrightarrow z_T \approx 0.003195813$ ($1/z_T \approx 312.909418$, $r_T \approx 0.007926206$).
     - $C_5$: $u_1 = \frac{\sqrt{5}-1}{2} \approx 0.61803399 \longleftrightarrow z_5 \approx 0.014489170$ ($1/z_5 \approx 69.017065$, $r_{T,5} \approx 0.021271447$).
   - By §2.1 ($\mathrm{br}_{HX} \ge 0$ with $H(\tilde{\pi}) \le \ln|C|$), any code sequence with $|C_n|^{1/n} \to \Theta_q$ obeys $F_q(p_0(z_T) + c(z_T)E_{z_T}) - F_q(r_T) = \ln(\vartheta_q / |C_n|^{1/n}) + \Delta_{\mathrm{post}} + \frac{1}{n}H(X\mid L) \ge \ln(\vartheta_q/\Theta_q) - o(1)$; combining this with `POSTERIOR.md` Eq. (1) (where `RADIUS.md`'s translated-tree codes drive $\Delta_{\mathrm{post}} + \frac{1}{n}H(X\mid L) \to 0$ as $s \downarrow \rho_q$) yields the exact asymptotic equality:
     $$F_q\big(p_0(z_T) + c(z_T)\inf_{n,C,\pi} E_{z_T}(C,\pi)\big) - F_q(r_T) = \ln\frac{\vartheta_q}{\Theta(C_q)} = \lim_{n\to\infty}\int_{u_1}^1 \frac{r_s}{s}\,ds,$$
     where $r_s = \frac{s}{n}(\ln m_n)'(s)$ and $\Delta_n^{\mathrm{S1}}(s;p) = \frac{H(p)+\ln m_n(s)}{n} \le h_2(r_s) + r_s\ln(2s)$ (note that without `POSTERIOR.md` Eq. (1), the one-sided KL identity alone does not control $\Delta_{\mathrm{post}} + H(X\mid L)/n$).
2. **Structural Inversion Between `S1` and `POSTERIOR.md`:** On **any** discrete independent set $C$ with $\pi \in \Delta(C)$, $\pi^\top (I+sA)^{\otimes n}\pi = \|\pi\|_2^2$ identically for all $s$, so $\Delta_n^{\mathrm{S1}}(s; \mathrm{unif}_C) = 0$. Thus `S1`'s entropy excess is positive only when global minimizers $p^* \in \Delta(\mathbb{Z}_q^n)$ spread into $\mathbb{Z}_q^n \setminus C$ near $s = u_1$ (making $E_z(p^*)$ small!), whereas `POSTERIOR.md` restricts $\pi$ to $C$ and pushes smoothing into $L \sim U^{\otimes n}$. Dual-solver (`L-BFGS-B` softmax + `Pairwise-FW` vs `SLSQP`, agreement `< 1e-6`, KKT slack `< 1e-7`) confirms:
   - **$C_5^2$ (`d=2, s >= u_1`):** $\Delta_2^{\mathrm{S1}}(s) = 0.000000$ (`m = 0.2`), while $E_{z_5}(p^*) = 2.520626$.
   - **$C_7^3$ (`d=3`):** At $s = 0.5650$, $p^*$ is diffuse (`m = 0.027717`, $\Delta_3^{\mathrm{S1}} = 0.215238$, $E_{1/313}(p^*) = 0.187204$); at $s = 0.9900$, $p^*$ locks onto the `I_33` basin (`m = 0.030289`, $\Delta_3^{\mathrm{S1}} = 0.020948$, $E_{1/313}(p^*) = 5.634382$).
3. **Comparison Against `RADIUS.md` Uniform Relaxation & Helper-Axis Hiding:**
   - **Translation-invariant relaxation (`RADIUS.md`):** On uniform $\bar{\pi} = 7^{-n}\mathbf{1}$ (verified inside Lovász `TH(C_7^2)` via `CLARABEL`), $W \equiv 1$ and $E_z(\bar{\pi}) = 0$ identically.
   - **Helper-axis hiding (`POSTERIOR.md`):** Uses $d = o(n)$ helper words $\{0,2,4\}^d$ to hide $k = o(d)$ designated axes ($E_z^{(i)} \to 0$ on $o(n)$ axes at near-capacity rate, or $k/d < \frac{\ln(1+2z)}{2\ln 7} \approx 0.001642$ linear fraction at sub-capacity rate $3^{d/(d+k)} < 3 < \Theta_7$).

---

## 3. Cross-Axis Slice Disjointness & Union-Independence: Dual Obstruction Theorem

**Question:** Can the unexploited cross-axis constraint—that at every axis $i$, adjacent slices $C|_{x_i=r}$ and $C|_{x_i=r+1}$ have disjoint supports whose union is an IS in $C_7^{\boxtimes(n-1)}$, while $B_z^{\otimes(n-1)}$ has exponential condition number—yield a dimension-independent lower bound on $E_{1/313}(C,\pi)$ (target $\ge 0.000205$)?

**Verdict (`proved (written proof, independently reviewed)` Obstruction):** **No** mechanism relying solely on cross-axis slice disjointness, union-independence, arbitrary priors $\pi \in \Delta(C)$, and conditioning/Parseval inversion of $B_z^{\otimes(n-1)}$ can separate $C_7$ at $z_T$ from $C_5$ at $z_5$ or establish $\inf E_{1/313} > 0$, by three complementary obstructions:

1. **Exact $C_5$ Calibration Wall (`proved (written proof, independently reviewed)` + `computer-assisted (exact arithmetic)`):**
   At $z = z_5 \approx 0.01448917$ ($p_0(z_5) = \rho_5$), `RADIUS.md`'s translated-tree codes $C_n \subseteq C_5^{\boxtimes n}$ (§"A tree covers every sequence of lists" + `POSTERIOR.md` Eq. (1)) are **genuine $0/1$ independent sets** of rate $\sqrt{5}$ (e.g. `mu = 5^m V_5(2m, \lfloor s \cdot 2m \rfloor)/5^{2m} > 1$ verified explicitly at $s=0.10 \to d=10$, $s=0.05 \to d=20$, $s=0.03 \to d=34$, $s=0.025 \to d=120$) satisfying:
   - exact cross-axis adjacent-slice disjointness at **all $n$ axes**,
   - exact union-independence in $C_5^{\boxtimes(n-1)}$ at **all $n$ axes**,
   - exponential ill-conditioning $\kappa(B_{z_5}^{\otimes(n-1)}) = 3.355011^{n-1} \to \infty$ (matching $C_7$'s $4.544372^{n-1}$),
   - strictly positive finite-$n$ values ($E_{z_5}(C_5^2) = 2.520626$, $E_{z_5}(C_5^4\text{ KF}) = 2.238636$),
   **yet $\inf_n E_{z_5}(C_n, \mathrm{unif}_{C_n}) = 0$**. Any valid $C_7$ lower bound MUST invoke an invariant that fails on $C_5$ at $z_5$.

2. **Convex Relaxations & Exact Adjacent-Slice Disjointness Without Union-IS Drive $E_z \to 0$ (`proved (written proof, independently reviewed)` + `CLARABEL` + exact tensor checks):**
   - Every $\mathbb{Z}_7^n$-translation-invariant convex LP/SDP relaxation (`FRAC`, `CLIQUE`/`\alpha^*`, `TH(C_7^n)`, $L_{u_1}^{\otimes n}w \le \mathbf{1}$, `Lasserre-k`/`NPA-k`) admits the uniform point $\bar{\pi} = 7^{-n}\mathbf{1}$ with $E_z(\bar{\pi}) = 0$ identically (`CLARABEL` verified on $C_7^2$).
   - Imposing **exact non-convex adjacent-slice disjointness at all $n$ axes** without strong-product union-independence admits the explicit Cartesian IS $S_{\mathrm{Cart}, n} = \{x \in \mathbb{Z}_7^n : \sum_{i=1}^n c(x_i) \equiv 0 \pmod 3\}$ ($c = (0,1,0,1,0,1,2)$, $|S_{\mathrm{Cart}, n}| \approx 7^n/3$), on which $E_{1/313}(S_{\mathrm{Cart}, d})$ decays **exponentially to $0$**: `12.6134 -> 0.06466 -> 0.02642 -> 0.004510 -> 0.001227 -> 0.0003008` for $d=1..6$.

3. **Weighted-Parseval vs Typical-Query Conditioning Obstruction (`proved (written proof, independently reviewed)`):**
   In Fourier space, $\hat{f}(k) = (\prod_{j=1}^n \lambda_{k_j}(B_z))\hat{\pi}(k)$, where the singular values of the **normalized** channel $P_{\mathrm{ch}} = B_z/(qb)$, $\sigma_m(P_{\mathrm{ch}}) = \frac{2(1-z)|\cos(\pi m/q)|}{qb}$, drop to $\sigma_3 \approx 0.220052$ on $C_7$ ($0.298062$ on $C_5$).
   - Setting $W_{-i}(L_{-i}) := A(L_{-i})/b^n$, weighting $\mathrm{Var}_{L_i}(t)$ by $W_{-i}(L_{-i})^2$ yields an exact Parseval sum:
     $$\frac{1}{n}\sum_{i=1}^n \mathbb{E}_{L_{-i}}\!\left[W_{-i}(L_{-i})^2 \mathrm{Var}_{L_i}(t)\right] = \frac{1}{n}\sum_{i=1}^n\big(\mathbb{E}_L[W^2] - \mathbb{E}_{L_{-i}}[W_{-i}^2]\big) = \sum_{k \ne 0} \frac{\mathrm{wt}(k)}{n}|\widehat{W}(k)|^2 \in \left[\frac{\mathbb{E}_L[W^2]-1}{n},\; \mathbb{E}_L[W^2]-1\right],$$
     **but** this blows up exponentially ($\ge \frac{1}{n}(1.040^n - 1)$) even on $C_5$ at $z_5$ where $E_{z_5} \to 0$.
   - Conversely, unweighted $E_z$ is governed by typical queries $L_{-i}$, while slice differences $\Delta_{i,r} = \pi|_{x_i=r} - \pi|_{x_i=r+1}$ supported on linear-weight modes $w(k) = \Omega(n)$ (already $>93\%$ of Fourier energy on `I_108` at $d=4$) are attenuated exponentially as $\sigma_3^w$ ($0.2201^w$) by $P_{\mathrm{ch}}^{\otimes(n-1)}$. Moreover, actual independent sets pack $\{0,1\}^d$ tiles **disjointly**, making their $E_{1/313}$ **strictly smaller** than matched-size random Cartesian or uniform subsets (`§4`).

---

## 4. Exact Code Benchmarks & Calibration Quartet (`checks/check_track2_posterior_cross_axis.py`)

Verified under `OMP_NUM_THREADS=1 ... CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`:

| Benchmark / Control | $q, d, M$ | $z$ | Exact `E_z` (`Fraction` / tensor) | `Var_t` | `KL(U||P_fwd)/d` | `E[W^2]` | Null `Cart` / `Unif` `E_z` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C_5^2` diagonal** | $5, 2, 5$ | $1/69$ | `2.51994558` (`exact`) | `0.216381` | `0.182761` | `1.216381` | `—` |
| **`C_5^4` KF** | $5, 4, 25$ | $1/69$ | `2.23802385` (`[3.067, 3.067, 1.409, 1.409]`) | `0.331617` | `0.154061` | `1.464719` | `min_pi = 2.237919` |
| **`C_7^1` `I_3`** | $7, 1, 3$ | $1/313$ | `12.61341108` (`exact`) | `0.162989` | `0.512287` | `1.162989` | `—` |
| **`C_7^2` `I_10`** | $7, 2, 10$ | $1/313$ | `8.00750776` (`exact`) | `0.238680` | `0.276015` | `1.215828` | `12.0245` / `17.2799` |
| **`C_7^3` `I_33`** | $7, 3, 33$ | $1/313$ | `6.62868659` (`[6.556, 6.950, 6.381]`) | `0.354993` | `0.207993` | `1.282321` | `11.8282` / `13.1341` |
| **`C_7^4` `I_108`** | $7, 4, 108$ | $1/313$ | `6.00450074` (`[5.984, 5.854, 6.089, 6.092]`) | `0.474994` | `0.176329` | `1.361999` | `9.9221` / `10.4331` |
| **`C_7^5` `I_367`** | $7, 5, 367$ | $1/313$ | `5.11335723` (`[5.119, 5.114, 5.120, 5.119, 5.095]`) | `0.517942` | `0.140277` | `1.393964` | `8.4228` / `8.4799` |
| **`G_27` 6-IS** | $27, 1, 6$ | $1/200$ | `7.154652` (`exact`, $\inf E \ge 0.036206$) | `—` | `—` | `—` | `45` triangles $\mathcal{T}$ |

- **Calibration Quartet Status:** `calibration_suite.run_selftest()` passes; `W32.3` respected (packing reduction, not in $\Delta(\mathcal{G})$); `C_5` at $z_5$ drives $\inf E_{z_5} = 0$ via `RADIUS.md` trees; `G_27` 45-triangle generalization recovers $L_{1/5}(G_{27}) \in \mathcal{CP}_{27}$ and $\inf E_{1/200} \ge 0.036206 > 0$; and actual independent sets `I_10..I_367` consistently have strictly lower $E_{1/313}$ than matched-size random Cartesian or uniform subsets.
- **First Missing Implication (`open`):** Either construct a sequence $(C_n, \pi_n)$ approaching $E_{z_T} \to 0$ (settling $\Theta(C_7) = \vartheta(C_7)$), or find a genuinely $C_7$-specific multi-axis obstruction (separating $C_7$ at $z_T$ from $C_5$ at $z_5$, e.g. non-integer $\vartheta_7^n$ / $1 - u_1 - 2u_1^2 + u_1^3 = 0$) bounding $H(X\mid L)/n$ away from $F_7(p_0) - F_7(r_T)$ or bounding typical-query smoothed differences from below.
