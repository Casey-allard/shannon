# Move 108 Track B — Direct All-$n$ Contradiction on Actual $\{0,1\}$-Valued Independent Sets $f_n = \mathbf{1}_{I_n}$

**Campaign:** Move 108 (`2026-12-31_move108-direct-end-to-end-theta-c7`) · **Architecture 2:** Direct All-$n$ Contradiction on Actual $\{0,1\}$-Valued $f_n = \mathbf{1}_{I_n} : \mathbb{Z}_7^n \to \{0,1\}$ (ZERO Moment / SDP Relaxations)
**Corridor (UNCHANGED):** $3.258858884021 < \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$.
**Standalone Verifier:** [`checks/check_trackB_actual_set.py`](../checks/check_trackB_actual_set.py) $\to$ [`data/trackB_actual_set.json`](../data/trackB_actual_set.json) (`PASS`, `python3 -B -W error`, zero warnings).
**Cross-Family Duels:** 2 rounds of independent cross-family constructive-invention & adversarial proof audits (`gemini-4-neon-high` $\times$ `claude-opus-5-5-high`) in isolated `mktemp -d` directories (zero raw transcripts in Git).

---

## 0. Prior-Art Lookup, Closed Assumptions Broken, & Executive Verdict

### 0.1 Prior-Art Diagnostic (`atlas_query.py` & `archive_search.py`)
- **`atlas_query.py --open-seams` & `--search`:** Audited Seam `S1` (global-minimizer entropy floor on $[s_1, s_2] \subset (u_1, 1)$), Seam `S6` (`Track M`), and closed Buckets `B17–18` (codim-1 & multi-mode Bohr without inverse theorem), `B35` (Kelley–Meka diagonal-spike dominance & constant-$r(z)$ collapse), `B45` ($u_1$-face kills), `B88–B90` (partner counts, slope-restricted pair cap, predetermined-order greedy), and `B131`.
- **`archive_search.py` (`idempotent`, `Stepanov`, `log-Sobolev`, `FibreResampling`):**
  - `2026-12-18_pan-math-synthesis/wave1/LEDGER.md` (`F18-C2`): Cohen–Host idempotent-measure / spectral synthesis trivializes on finite $\mathbb{Z}_7^n$ (every subset of $\widehat{\mathbb{Z}_7^n}$ occurs as $\operatorname{supp}(\hat{\mu})$ of an idempotent).
  - `stage15/seminar/pos2_ub_global.md` (`Wall 28`): Boolean KKL/Friedgut influence, additive energy $E(\sigma,\sigma)/E(S,S)$, $\mathcal{Z}_n$-band share, hypercontractivity, log-Sobolev, and $\mathbb{F}_7^d$-torsion Ruzsa/PFR/Gowers-$U^3$ all collapse against $p=(0.70,0.10,0.10,0.10)+\{\pm 3\}^n$ and $\sigma_{\mathrm{flat}}$.
  - `stage30` (`BEAT1_T30_2_VOID_W_ENGINE.md` Props 1–3, `S30_2_INTEGRALITY_SLOPE_BL.md`): Fractional $F^p=F$ collapses to $3.5^n$/$\vartheta^n$; $\Sigma(x) \in \{0, 2^n\}$ is the alternating box inverse; R30-1 gives $\frac{1}{n}\ln\alpha_n = \ln\vartheta_7 - \int_{u_1}^1 \Lambda_n(s)\frac{ds}{s}$.
  - `move104` (`TRACK2_POSTERIOR_CROSS_AXIS.md`): Cross-axis slice disjointness + union-IS + $\kappa(B_z^{\otimes(n-1)})$ fails on growing-$n$ `C_5` `RADIUS` translated trees where $E_{z_5} \to 0$.
  - `stage38` (`D6` `Thm CS38-D6-3`): $T_{2n} = \{\pm 2 e_j\}_{j=1}^n$ gives $r_1 c_*^2 = \sqrt{g_7} = 1.356896 > 1$ (vs $\phi^{-1} = 0.618034 < 1$ on $C_5$).

### 0.2 Honest Executive Verdict (`Θ(C_7) < ϑ(C_7)` Remains Open)
No mechanism tested in Track B closes $\Theta(C_7) < \vartheta(C_7)$ end-to-end yet. However, two rounds of cross-family proof duels and exact verification yielded **genuine all-$n$ actual-set theorems** that break Lovász's 2-point fake $\mu^*$ and vanish identically on $C_5^{2m}$ / `C_5` `RADIUS` trees, while **rigorously refuting** five appealing but flawed shortcuts:

| Result | Rigor Status | Headline Finding |
|---|---|---|
| **Cube-Face Adjacent-Slice Packing** (`v_a^{(1/2)} + v_{a+1}^{(1/2)} \le 1`, $\mathbb{E}_{\mu_S}[n_0/n] \le 6/7$) | **`proved (written proof, independently reviewed)`** + **`computer-assisted (exact arithmetic)`** | Pointwise binary-cube packing forces $\mathbb{E}_{\mu_S}[n_0/n] \le 6/7 = 0.857143$ on every actual $I_n \subseteq \mathbb{Z}_7^n$ — **strictly refuting** Lovász's 2-point fake $\mu^*$ ($2\vartheta_7/7 = 0.947905$) by $+0.09076$ per coordinate, while tight at $4/5$ on $C_5^{2m}$ and `C_5` `RADIUS` trees! |
| **Exact $C_7$ Spectral-vs-Corner Conservation Law** ($\vartheta_7 \eta + \sum_{r\ge 2}((2u_1)^r-2u_1)\bar{q}(r) \ge 0.0978347$) | **`proved (written proof, independently reviewed)`** + **`computer-assisted (exact arithmetic)`** | Exact all-$n$ dichotomy for **every** $I_n \subseteq C_7^{\boxtimes n}$: either macroscopic $W_{u_1}$-hole/spectral deficit $\eta \ge 0.029489$, OR macroscopic $r \ge 2$ multi-coordinate corner clustering $\sum_{r\ge 2}((2u_1)^r-2u_1)\bar{q}(r) \ge 0.097835$. Vanishes identically to **$0$** on $C_5^{2m}$ and `C_5` `RADIUS` trees! |
| **Universal $W_u^{\otimes n}$ Cosine Concentration & $\nu_{u_1}$ 2D LP Bounds** | **`proved (written proof, independently reviewed)`** | $\mu_f(|\frac{1}{n}\sum_j \cos\frac{2\pi k_j}{7}| \ge t) \le 2 e^{-t^2 n/4}$; $\mathbb{E}_{\nu_{u_1}}[n_0/n] \ge 0.301417$ and $\mathbb{E}_{\nu_{u_1}}[n_2/n] \le 0.526050$, eliminating pure $A_n^{\mathrm{thin}}$ under $\nu_{u_1}$. |
| **Theorem (B2-A) + $g(u_1)=\vartheta_7$ + $r \ge 2$ Threshold $s_* \approx 0.57318$** | **`proved (written proof, independently reviewed)`** | Exact $I_{\mathrm{sep}} = (u_1(C_7), u_1(C_5))$ KKT LP matches $\vartheta_7$ at $u_1$ and forces $r \ge 2$ clustering locally on $[u_1, 0.57318)$; **HOWEVER, asymptotic hole forcing is `refuted`** by explicit $d=2$ ($s > 0.5652$) and $d=5$ ($s \ge u_1$) split-corner hypercube independent sets! (Opus's `Lemma K` closes $\Phi_{1,2}$ but fails slice $\pm 3$: `0.6728 < 1`.) |
| **Theorem (B2-B) Sharpened Fekete-Immunized Marginal Entropy & Unweighted HN Filtration** | **`proved (written proof, independently reviewed)`** | $\vartheta_7^d \notin \mathbb{Q}$ ($\vartheta^3+7\vartheta^2-49\vartheta+49=0$) gives $H(X_A) \ge \ln(\alpha_n/\alpha_{n-d}) + (1 - \alpha_d\alpha_{n-d}/\alpha_n)\ln 2$ for every $n$ (and extends to S1 minimizers); unweighted HN peeling forces top block $m \to \infty$. **HOWEVER, fixed-$\eta$ HN peeling is `refuted`** (`Lemma F`: $m < 1 + \ln\vartheta_7/\eta$) and gain is capped at $\ln 2 = O(1)$. |
| **2-Point Fake Theorem B (`g*` & `(1-t)g* + t \delta_0`) + $C_5^{2m}$ $\psi_s$ Barrier** | **`proved (written proof, independently reviewed)`** | Explicit 2-point fake `g*` (and mixed `(1-t)g* + t \delta_0`, $t=0.17$) satisfies ALL 2-point constraints, orbit bounds ($g \le 2/3, 1/3$), and Cube-Face Packing; exact $C_5^{2m}$ $\psi_s(x) = (s+s^2)^{k(x)} \ge 1$ refutes generic $L^p$/log-Sobolev hole-vs-plateau arguments. |

---

## 1. Mandatory 5-Line End-to-End Proof Skeletons

### Skeleton (B1) — Actual $\{0,1\}$ Self-Convolution + Cube-Face / Conservation Dichotomy
1. Assume $\Theta(C_7) = \vartheta_7$, giving actual $\{0,1\}$-valued independent sets $f_n = \mathbf{1}_{I_n} : \mathbb{Z}_7^n \to \{0,1\}$ with $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ ($\varepsilon_n \to 0$).
2. From $f_n \in \{0,1\}$ and independence, derive the exact all-$n$ $W_u^{\otimes n}$ identity $\sum_k \Lambda_u(k)\mu_f(k) = 1$, Cube-Face Adjacent-Slice Packing $\mathbb{E}_{\mu_S}[n_0/n] \le 6/7$, and the Spectral-vs-Corner Conservation Law $\vartheta_7 \eta + \sum_{r\ge 2}((2u_1)^r - 2u_1)\bar{q}(r) \ge 0.0978347$.
3. Apply $\{0,1\}$ self-convolution $\hat{f}_n * \hat{f}_n = 7^n \hat{f}_n$ (and non-product $\ge 3$-point correlation / $r$-coordinate $L_\infty$-blocking bounds) directly to $f_n$ (never relaxing $f_n$ to a fractional pseudo-moment!).
4. Prove that neither macroscopic $\eta$-deficit nor $r \ge 2$ corner clustering can be sustained globally across all $n$ coordinates at rate $\vartheta_7^{n-o(n)}$ without forcing $\frac{1}{7^n}\sum_{k \in A_n}\Lambda_{u_1}(k)|\hat{f}_n(k)|^2$ or S1 entropy excess above threshold — **currently open at Step `(B1-U1)` / Global Corner Double-Counting**.
5. **Calibration Failure Gate:** Must fail cleanly on `C_5^4` KF and growing-$n$ `C_5` `RADIUS` trees (where Cube-Face Packing is exact at $4/5$ and the Conservation Law constant vanishes identically: $\vartheta_5 - 1 - 2u_1(C_5) = 0$).

### Skeleton (B2) — Direct All-$n$ Actual-Set Attack on `S1` ($I_{\mathrm{sep}}$) / `POSTERIOR.md` $E_{1/313}$
1. Assume $\Theta(C_7) = \vartheta_7$; by `S1` (`R30-1`) / `POSTERIOR.md` Eq. (1), for any interval $[s_1, s_2] \subset I_{\mathrm{sep}} = (u_1(C_7), u_1(C_5))$, global minimizers $p_n \in \arg\min m_n(s)$ satisfy $\Delta_n(s)/n = (H(p_n) + \ln m_n(s))/n \to 0$ (and $\delta_n(s) \to 0$ a.e.), while `RADIUS` codes drive $E_{z_T}(C_n, \mathrm{unif}) \to 0$.
2. Strip prefix tree structure via exact unweighted Harder–Narasimhan filtration of $A \mapsto H(X_A)$ ($X \sim \mathrm{Unif}(I_n)$), forcing top block size $m = |G_k| \to \infty$ with averaged semistability and sharpened Theorem (B2-B) $O(1)$ marginal surplus on every fixed-$d$ block.
3. Combine Theorem (B2-A) ($s + s^2 < 1$ on $I_{\mathrm{sep}}$, $g(u_1) = \vartheta_7$) with the Conservation Law ($\eta \ge 0.029489$ or extensive $r \ge 2$ corner clustering) on actual $I_n$ / $p_n$.
4. Derive $\Delta_n(s)/n \ge c > 0$ uniformly on $[s_1, s_2] \subset I_{\mathrm{sep}}$ (or $E_{1/313} \ge 0.000205$ beyond the $\mathrm{PD}(\alpha)$ freezing floor $1.5 \times 10^{-4}$) — **currently open at Step `(B2-U1)`**.
5. **Calibration Failure Gate:** Fails cleanly on BOTH `C_5^4` KF AND growing-$n$ `C_5` `RADIUS` trees because $I_{\mathrm{sep}} = (0.554958, 0.618034)$ lies strictly below $u_1(C_5)$, $\gamma_2(C_5) = 0$, and $C_5$'s Conservation Law floor is $0$.

---

## 2. Target (B1): Exact $\{0,1\}$ Spectral-Geometric Theorems & 2-Point Obstructions

### 2.1 Diagnosis of Naive Concentration Traps (`proved (written proof, independently reviewed)`)
Let $f_n = \mathbf{1}_{I_n} : \mathbb{Z}_7^n \to \{0,1\}$ with $M = |I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ and $\mu_f(k) := |\hat{f}_n(k)|^2 / (7^n M)$. For $W_u = \mathbf{1}_{\{0\}} + u\mathbf{1}_{\{\pm 1\}}$, $\lambda_k(u) = 1 + 2u\cos(2\pi k/7)$, $\Lambda_u(k) = \prod_j \lambda_{k_j}(u)$, independence gives $\sum_k \Lambda_u(k)\mu_f(k) = 1$ identically $\forall u \in \mathbb{R}$.
1. **Subexponential Saturation Trap:** At $u = u_1$, $\sum_{k \in A_n}\Lambda_{u_1}(k)\mu_f(k) = 1 - M/\vartheta_7^n = 1 - e^{-\varepsilon_n n}$. Whenever $\varepsilon_n n \to \infty$ (e.g. $C_{n-b} \times \{0,2\}^b$ with $b = \sqrt{n}$), this RHS tends to $1$, not $0$. Proving a constant lower bound $\ge c > 0$ only gives $M \le (1-c)\vartheta_7^n$, leaving $\Theta(C_7)$ unchanged.
2. **$C_5$ vs. $C_7$ $\lambda_2$-Dichotomy & Cosine Concentration:** On $C_5$, $\lambda_1(u_1(C_5)) = 1.38197 > 1$ forces $E_A/M \le 1.382^{-n}$ for **every** independent set (verified: `C5_tree5` has $E_A/M = 0.003056$); on $C_7$, $\lambda_2(u_1(C_7)) = 0.75302 < 1$ leaves the Lovász-neutral shell $A_n^{\mathrm{thin}}(\delta) \subset \{n_2/n \ge 0.737 - O(\delta)\}$ unchecked. Using $u = \pm t/4 \in [-1/2, u_1]$ ($0 < t \le 1$) and $\ln(1+y) \ge y - y^2$ ($|y| \le 1/2$) gives the universal sub-Gaussian bound:
   $$\mu_f\!\left(\left\{k \in \mathbb{Z}_7^n : \left|\frac{1}{n}\sum_{j=1}^n \cos\frac{2\pi k_j}{7}\right| \ge t\right\}\right) \le 2 e^{-t^2 n / 4}.$$
3. **Exact `C_5` `RADIUS` Tree Spectrum & Non-IS $\mathbb{Z}_7$ Counterexample:**
   - Inductively, `C_5` translated trees $C^{(L)} = \bigcup_{c \in C^{(L-1)}} \{c\} \times (I_2 + t(c))$ satisfy $E_A(f^{(L)}) = 0$ and $(\hat{f}_Z * \hat{f}_Z)|_A = 0$ identically for *every* shift map $t(\cdot)$, while random shifts push heavy-Fourier rank to $O(1)$, Wiener norm $\|\hat{f}\|_1 / 5^{2L} \ge 5^{n/4-O(1)}$, and doubling $|C^{(L)}+C^{(L)}| = \Theta(|C^{(L)}|^2)$.
   - On $\mathbb{Z}_7^{3m}$, the non-independent subgroup $H = \{x_1 + 2x_2 + 3x_3 \equiv 0 \pmod 7\}^m$ ($|H|=49^m$) has $H^\perp \subset \{0\} \cup \mathcal{Z}_{3m}$ (verified: `H_3d_A_energy = 0.0`), refuting any naive claim that $3+3 = -1 \in A_1(C_7)$ forbids $(\hat{f}_Z * \hat{f}_Z)|_{A_n} = 0$ without invoking independence.
4. **Eliminating Subexponential Loss via $W_s$-Tilted Physical Dual $\psi_s$:** For fixed $s \in I_{\mathrm{sep}} = (u_1(C_7), u_1(C_5))$, $\psi_s := W_s^{\otimes n} * f_n \ge 0$ satisfies $\psi_s = 1$ on $I_n$, $\mathbb{E}[\psi_s] = e^{n(\gamma(s)-\varepsilon_n)} \to +\infty$ (immune to $\varepsilon_n \to 0$!), $\sum_x f_n(x)\psi_s(x)^r = |I_n|$ ($\forall r \ge 0$), and $\mathbb{E}[\psi_s^2] = (|I_n|/7^n)\sum_k \Lambda_s(k)^2\mu_f(k)$.

### 2.2 New `[PROVED]` All-$n$ Theorems Breaking Lovász $\mu^*$ & Separating $C_7$ from $C_5$

**Theorem 1 (Cube-Face Adjacent-Slice Packing & Spectral Projection — `proved (written proof, independently reviewed)` + `computer-assisted`):**
For every actual $\{0,1\}$ independent set $I_n \subseteq \mathbb{Z}_7^n$, every $u \in \mathbb{Z}_7^{n-1}$, $j \in [n]$, and adjacent slice pair $(a, a+1)$, map each $w \in ((I_n^{(a)} \cup I_n^{(a+1)}) \cap B_\infty(u,1)) - u \subseteq \{-1,0,1\}^{n-1}$ to the subcube $Q(w) := \{z \in \{-\frac{1}{2},+\frac{1}{2}\}^{n-1} : z_i = \frac{1}{2}w_i \text{ if } w_i \neq 0\}$ of size $2^{n-1-\|w\|_0}$. Non-adjacency forces $Q(w) \cap Q(w') = \emptyset$, yielding pointwise:
$$v_a^{(1/2)}(u) + v_{a+1}^{(1/2)}(u) \le 1 \quad \forall a \in \mathbb{Z}_7 \implies \sum_{a \in \{\pm 2, \pm 3\}} v_{a_0+a}^{(1/2)}(u) \le 2, \qquad \sum_{a \in \mathbb{Z}_7} v_a^{(1/2)}(u) \le 3.$$
Averaging over $(x, j)$ with $\mu_S(k) := \Lambda_{1/2}(k)\mu_f(k)$ ($\lambda_k(1/2) = 2\cos^2(\pi k/7) > 0$) yields:
$$\mathbb{E}_{k \sim \mu_S}\!\left[\frac{n_0(k)}{n}\right] \le \frac{6}{7} = 0.857143.$$
- **Separation vs. Lovász 2-Point Fake $\mu^*$:** On $\mu^* = \mu_1^{\otimes n}$, $\mu_S^*(0) = 2\vartheta_7/7 = 0.947905 > 6/7$ (refuted by $+0.09076$ per coordinate!).
- **Tightness on $C_5$:** The identical proof gives $\mathbb{E}_{\mu_S}[n_0/n] \le 4/5 = 0.800000$, attained with exact equality on `C5_2` and `C5_tree5` (`0.800000`).
- **$\nu_{u_1}$ 2D LP Bounds (`proved (written proof, independently reviewed)`):** From $\psi_{u_1}(x \pm 2e_j) \ge 0$ and $\psi_{u_1}(x \pm 3e_j) \ge 0$, $\mathbb{E}_{\nu_{u_1}}[n_0/n] \ge 0.301417$ and $\mathbb{E}_{\nu_{u_1}}[n_2/n] \le \frac{1}{1+\cos(\pi/7)} = 0.526050$ (verified across `I_3..I_367`).

**Theorem 2 (Exact $C_7$ Spectral-vs-Corner Conservation Law — `proved (written proof, independently reviewed)` + `computer-assisted`):**
For any $I_n \subseteq C_7^{\boxtimes n}$, let $N_{a,r}(x,j)$ count $y \in I_n^{(a_0+a)}$ with $\|y_{-j} - x_{-j}\|_\infty \le 1$ and $d_H(y_{-j}, x_{-j}) = r$, set $\bar{q}(r) := \mathbb{E}_{x,j}[\sum_{a \in \{\pm 2,\pm 3\}} N_{a,r}(x,j) 2^{-r}]$, and $\eta := \mathbb{E}_{\nu_{u_1}}[1 - n_0(k)/n]$. Combining $F(1/2) = \sum_{r\ge 0}\bar{q}(r) \le 2$ (Theorem 1) with $F(u_1) = \vartheta_7(1-\eta) - 1$:
$$\vartheta_7\,\eta + \sum_{r=2}^{n-1}\big((2u_1)^r - 2u_1\big)\,\bar{q}(r) \;=\; \big(\vartheta_7 - 1 - 4u_1\big) + 2u_1\big(2 - F(1/2)\big) + (2u_1 - 1)\bar{q}(0) \;\ge\; \mathbf{0.09783468}.$$
- **Exact $C_5$ Calibration:** On $C_5$, $\vartheta_5 - 1 - 2u_1(C_5) = 0$ identically (`C5_2`: `0.0 = 0.0`; `C5` `RADIUS` tree blocks have $\eta=0, \bar{q}(r\ge 2)=0$).
- **Verified Values on `C_7^{1..5}`:** `conservation_lhs = 0.317667 (I_3), 0.274776 (I_10), 0.355368 (I_33), 0.447020 (I_108), 0.491965 (I_367)`, with $\bar{q}$ shifting steadily into $r \ge 2$ (`I_367`: $\bar{q} = [0.024, 0.298, 0.784, 0.414, 0.127]$).

### 2.3 Exact 2-Point & $C_5^{2m}$ Plateau Obstructions (`refuted / obstruction`)
1. **2-Point Fake Theorem B (`proved (written proof, independently reviewed)`):** Let $\nu_1(0) = \vartheta_7/7$, $\nu_1(\pm 3) = \frac{1-\vartheta_7/7}{2}$, and $g^*(d) = \prod_{j=1}^n \hat{\nu}_1(d_j)$ ($c_1 = [1, 0, 0.80194, 0.35689]$). Then $g^*$ satisfies ALL 2-point conditions ($\sum g^* = \vartheta_7^n$, $\hat{g}^* \ge 0$, $\mu^*(k) \le \mu^*(0)$). While $g^*$ violates Theorem 1 (`0.947905 > 6/7`) and orbit bounds ($g_I(d) \le 2/3$ on $\{0,\pm 2\}^n\setminus 0$, $g_I(d) \le 1/3$ on $\{0,\pm 3\}^n\setminus 0$), the mixture $(1-t)g^* + t\delta_0$ ($t = 0.17$) satisfies ALL of them (including Theorem 1, Theorem 2 via $\eta = t(1 - 1/\vartheta_7) \ge 0.0295$, and orbit bounds) at rate $\vartheta_7$!
2. **Product 3-Point Failure (`proved (written proof, independently reviewed)`):** No product 3-point tensor $h = \prod h_1$ can lift $g^*$ (`2.318 < 2.661` at $c=2$), **but** $C_5$'s fake fails identically (`1.236 < 1.382`) while non-product lattice codes $I_5^m$ achieve $\sqrt{5}^n$.
3. **Closed-Form $C_5^{2m}$ $\psi_s$ Barrier (`proved (written proof, independently reviewed)`):** On $I_5^m \subset \mathbb{Z}_5^{2m}$ at $s = 0.65 > u_1(C_5)$, $\psi_s(x) = (s+s^2)^{k(x)}$ where $k(x) \sim \mathrm{Bin}(m, 4/5)$ and $s+s^2 = 1.0725 > 1$, so $\psi_s \ge 1$ everywhere (no holes!), $\mathbb{E}[\psi_s] = e^{0.0282 n} \to +\infty$, and $\psi_s = 1$ on $I_5^m$. Thus generic $L^p$/log-Sobolev/Stepanov hole-vs-plateau inequalities on $\psi_s$ fail unless they exploit $s \in I_{\mathrm{sep}}$ ($s+s^2 < 1$) or $C_7$-specific multi-coordinate structure.

---

## 3. Target (B2): Audit of $I_{\mathrm{sep}}$ S1 KKT, HN Peeling, & `POSTERIOR.md` $E_{1/313}$

### 3.1 `I_sep` S1 KKT (`Theorem B2-A`): Exact Identities vs. Explicit Split-Corner Refutations
1. **`proved` Algebra & $g(u_1) = \vartheta_7$:** Under $\Delta_n(s)/n \to 0$ on $[s_1, s_2] \subset I_{\mathrm{sep}} = (0.554958, 0.618034)$, $\delta_n(s) \to 0$ on $(1-o(1))$ of $[s_1, s_2]$. Local slice KKT forces $v_{\pm 2} \ge \frac{1-s}{s} - o(1) > s$ (since $s + s^2 < 1$) and $\sum_{a \in \{\pm 2, \pm 3\}} v_{a_0+a} \ge \frac{2(2-s)}{1+s-s^2} - o(1) > 2$, with $1 + \frac{2(2-s)}{1+s-s^2} = \vartheta_7$ identically at $s = u_1$. Moreover, on $[u_1, s_*)$ ($s_* \approx 0.57318$, root of $2s^3 - 2s^2 - 3s + 2 = 0$), Theorem 1's $F(1/2) \le 2$ forbids zero holes at $(x,j)$ using only $r \in \{0, 1\}$ neighbors (ruling out both single neighbors and Case B: two-sided $v_{\pm 2} = 2s$ forces $v_{\pm 3} = 0$ and $\Phi_{\pm 3} = 2s^2 < 1$ on all of $I_{\mathrm{sep}}$).
2. **`refuted` Hole-Forcing by Explicit Split-Corner Independent Sets:**
   - *Opus `Lemma K` (`n=3` knight configuration):* Valid IS, closes slices $\pm 1, \pm 2$, **but fails slice $\pm 3$** ($\Phi_3 = 2s^2 = 0.6728 < 1$ at $s=0.58$).
   - *Gemini $d=2$ asymmetric-corner IS (`n=3`, $J_{+2}=\{(-1,0),(1,-1)\}, J_{+3}=\{(1,1)\}, J_{-3}=\{(-1,-1)\}, J_{-2}=\{(1,0),(-1,1)\}$):* Valid IS, closes **all 7 slices** ($\Phi_a \ge 1.0630 > 1$) for $s \in (0.5652, 0.6180]$.
   - *Gemini $d=5$ split-corner hypercube (`n=6`, $J_{\pm 2}=\{-1\}\times\{\pm 1\}^4$, $J_{+3}=\{(1,1)\}\times\{\pm 1\}^3$, $J_{-3}=\{(1,-1)\}\times\{\pm 1\}^3$):* Valid IS, closes **all 7 slices** ($\Phi_a \ge 1.02235 > 1$) even at $s = u_1(C_7)$!
   - *Lesson:* `Lemma H0/H1` also shows `C_7` holes at $n \le 4, s=0.58$ are forced by $\alpha_n < \vartheta_7^n$ ($\mathbb{E}[\psi_{0.58}] < 1$), whereas $C_5^{2m}$ was tested above $u_1(C_5)$ where complementary slackness forces $\psi_s \ge 1$.

### 3.2 `Theorem B2-B`, Unweighted HN Peeling, & `POSTERIOR.md` $E_{1/313}$
1. **`proved` Sharpened Theorem (B2-B) & S1-Minimizer Extension:** Because $\vartheta_7^3 + 7\vartheta_7^2 - 49\vartheta_7 + 49 = 0$ has distinct conjugate moduli (`1.2741, 3.3177, 11.5918`), $\vartheta_7^d \notin \mathbb{Q}$ ($\gamma_d > 0$) for all $d \ge 1$. For **every** $n$ and every $A \subset [n]$ of size $d$ on a maximum $I_n$ (and on $(1-o(1))$ of $d$-subsets of any S1 minimizer $p$ with $\delta_n(s) \to 0$):
   $$H(X_A) \ge \ln\!\left(\frac{\alpha_n}{\alpha_{n-d}}\right) + \left(1 - \frac{\alpha_d \alpha_{n-d}}{\alpha_n}\right)\ln 2.$$
   At $I_{367}$ ($d=5$), this bounds $H(X_A) \ge 1.304, 2.479, 3.673, 4.888$ for $k=1..4$ (observed `1.945, 3.883, 5.542, 5.886`), whereas on `C_5^4` KF and `C5_tree5`, $g(A)/|A| = 0.0$ at $k=2$.
2. **`refuted` Fixed-$\eta$ HN Peeling (`Lemma F`) & Obstructions to Extensive Lifting:**
   - **Lemma F:** Any fiber law $Y$ on $C_7^{\boxtimes m}$ with $H(Y_A) \ge |A|(\ln\vartheta_7 + \eta)$ on $|A|=m-1$ obeys $(m-1)(\ln\vartheta_7+\eta) \le m\ln\vartheta_7 \implies m < 1 + \frac{\ln\vartheta_7}{\eta} \approx 1 + \frac{1.199}{\eta}$. Thus fixed-$\eta$ HN peeling cannot yield $m \to \infty$! Only **unweighted HN filtration** works: it forces top block size $m = |G_k| \to \infty$ with averaged semistability $H(X_A \mid X_{F_{k-1}}) \ge |A|(\ln\vartheta_7 - \varepsilon_n)$ and $O(1)$ Theorem (B2-B) gaps $c_d > 0$.
   - **Additional Verified Caps:** Theorem (B2-B) is capped at $\ln 2 = O(1)$ (absorbed by intra-block mutual information in multi-scale $D_n \to \infty$ codes); integer-supermultiplicative $a_d = \lfloor \vartheta_7^d / 2 \rfloor$ shows irrationality alone cannot force a gap; $V = C_7^r \times I_{d-r}$ caps higher-clique entropy lifting at $O(\gamma_d) \to 0$; Rosenfeld/Hales ($\alpha^* = 3.5$) caps generic graph-fiber walls; continuous-cube Brunn–Minkowski / log-Sobolev (`~0.055n` vs `~0.70n` surface area) has $10\times$ slack.
   - **`POSTERIOR.md` $E_{1/313}$:** Exact `Fraction` check confirms $f(r_T) - f(5/631) = 1.308 \times 10^{-5} \ll 0.000205$, and a subcritical `PD(\alpha)` tree cascade yields $\sim 3(1-\alpha) \approx 1.5 \times 10^{-4} < 0.000205$; thus beating $0.000205$ requires lower-bounding $H(C \mid C+E)/n > 0$ directly.

---

## 4. Cross-Pollination With Track C & Exact Surviving Next Frontier

1. **Track C Structural Bridge (`M_max = \alpha_n`, HOC Degree, & `C_7^3 \boxtimes C_5^2` Gluing):**
   - Track C proved that any near-$\vartheta_7$ seed of rate $R > 3.258859$ has residual HOC degree $\bar{d} \sim (3R/7)^n > 1.39665^n$ after free expurgation ($d_H \le 0.265 n$), and that $C_7^3 \boxtimes C_5^2$ beats $33 \times 5 = 165$ (`>= 166`).
   - Track B's **Cube-Face Packing** (`F(1/2) = 1.798 < 2` on `I_33`) and **Conservation Law** (`qbar = [0.303, 0.838, 0.657]`) explain both: `C_7^d` leaves $2 - F(1/2)$ cube-face slack that `C_5^2`'s 5-fold shift stitches at $d=3$, while Track B's Conservation Law forces high-$r$ ($r \ge 2$) multi-coordinate blocking that manifests in Track C as super-exponentially growing HOC neighborhoods.
2. **Exact First Unproved Frontier (`conjecture`):**
   - **Global Double-Counting of the Conservation Law Tax (`0.09783468`):** Every pair $(x,y) \in I_n^2$ contributing to $\bar{q}(r)$ ($r \ge 2$) has one coordinate $j$ at distance $\in \{2,3\}$ and $r$ coordinates $i \neq j$ at distance $1$ (blocking $L_\infty$ packing across all $r$ coordinates simultaneously). Can an actual independent set $I_n$ of rate $\vartheta_7^{1-o(1)}$ globally pack enough $r \ge 2$ corner clusters across all $n$ axes to pay $\sum_{r \ge 2}((2u_1)^r - 2u_1)\bar{q}(r) \ge 0.097835$ without paying an $\Omega(n)$ entropy/packing deficit (connected to Track C's HOC degree), OR if it shifts the tax onto $\eta = \mathbb{E}_{\nu_{u_1}}[1 - n_0/n] \ge 0.029489$, does that extensive spectral/hole deficit force $\Delta_n(s)/n \ge c > 0$ on $I_{\mathrm{sep}}$ (closing `(B2-U1)`)?
   - **Non-Product $\ge 3$-Point $\{0,1\}$-Realizability of `(1-t)g* + t \delta_0`:** Determine whether any actual $\{0,1\}$ code sequence (equivalently non-product 3-point distribution satisfying `I_n` symmetries) can realize `(1-t)g* + t \delta_0` ($t \ge 0.17$) asymptotically while passing $C_5^{2m}$ and `C_5` `RADIUS` trees.

---

## 5. Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-31_move108-direct-end-to-end-theta-c7/checks/check_trackB_actual_set.py
```
