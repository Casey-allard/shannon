# Convocation 10 — Chair T4 Memo: Cross-Domain FLT / Frey-Object Architectures Beyond the 51 Closed Buckets

**Chair:** T4 (Cross-Domain Blackboard Provocateur)  
**Date:** 2026-12-24 · **Anchor:** `95aa81a9f` (post-Move 40)  
**Mandate:** Propose genuinely NEW, falsifiable, strictly zero-matmul FLT/Frey-object proof-by-contradiction architectures (Branches A & B) spanning ergodic theory, higher-order additive combinatorics, topology/balanced-ternary parity/tropical max-plus geometry, and non-finite/asymptotic Vrana spectral points — zero repackaging of closed buckets, zero hand-waving, exact calibration on `(C_5, C_5^4 KF, W32.3/H_8..H_12, G_27)`.

---

## 0. Prior-Art Audit & Exact Broken Assumptions (Mandatory Gate)

Dual recall was executed across `scripts/atlas_query.py` (`--open-seams` and targeted primitive searches) and read-only SQLite FTS5 queries against `memory/ARCHIVE_INDEX.sqlite` (`chunks_fts`; note: concurrent `archive_search.py` invocations stalled on the 445 MB iCloud SQLite file, so read-only URI `mode=ro` `chunks_fts` queries were run directly). Key prior hits confirmed **and explicitly bypassed**:

| Prior Hit / Closed Bucket | What Died | Exact Assumption Broken Here |
| :--- | :--- | :--- |
| **`F19-C2`** (`pan-math-synthesis/wave1/LEDGER.md`) | Stationary zero-error sources whose *every* $n$-block is an independent set collapse to $\alpha(G)$ (`|L_1| \le 3`). | **T4-1** puts zero-error conflict avoidance on the **2-copy difference joining** $D_\infty = X - Y$ of cyclic-shift-averaged $I_n$ (so `supp(mu_1) = Z_7`, NOT `|L_1| <= 3`). |
| **`B51`** (`IDel_k^joint`, `Thm 24-1`) | Fixed-$k$ multi-marginal Sherali-Adams realizability seals unconditionally for $k \le 7$. | **T4-1** enforces global subadditivity $h(\mu_\infty, T) \ge \ln\vartheta_7$ AND exact Cauchy–Schwarz/convexity coupling on $\|\mu_n\|_2^2$ across *all* $n$ (not fixed-$k$ marginals). |
| **`B45`** (`R_full, R_J, R_2` kills) | Finite hitting-plane crystals refute single-copy linear $u_1$-face relaxations while keeping $H - L_n > 0$. | **T4-1** reduces Branch A directly to the **shift-invariant** Rényi-2 ceiling $\|\mu_n\|_2^2 \le 7^{-2n/3}$ on $\mathcal{P}_n^{\mathrm{stat}}$ (and its $\Lambda_n$-relaxation). |
| **`B11`, `Conj C6-B2`, `Move 31B` (`R_{U^3}`)** | Total-degree CLP forces $D=10$; single-constant $L^\infty \ge c_0$ Roth/Bogolyubov and global $R_{U^3}$ (`0.104`) are killed by nonlinear keyed-flat `C_5^4` KF. | **T4-2** replaces global `U^2/U^3` with **keying-invariant** multiplicative-derivative slice invariants `M_{U^2}(I;\tau)`, `Q_slice(I;\tau)`, and fiber energy `E_fib(I,k)` — verified `= 1.0000` on `C_5^4` KF under quadratic, cubic, *and* random keying $\phi$. |
| **`stage14` $\chi(\mathrm{Ind}(G)) = 0$ & `cycle1` VR** | Raw independence-complex Euler characteristic vanishes identically on $C_5, C_7, \overline{C_7}$; VR persistent homology failed to beat $\vartheta$. | **T4-3A** uses the **signed balanced-ternary escape hypergraph** $E(x,y) = \{j : |x_j - y_j|_{\mathrm{cyc}} \ge 2\}$ and cyclic orientation 2-cochain $w_j(x,y,z)$ linked to Move 39C's `C100/C101/C111` cones. |
| **`Thm P4-W3.4`** (tropical diagonal-fit rank) | Over Boolean, $\mathbb{R}_+$, and Tropical $\mathbb{T}$ semirings, diagonal-fit rank collapses to $\bar{\chi}(G)$. | **T4-3B** applies **max-plus Karp cycle mean & Bellman–Ford potential duality** to fiber-switching automata (generalizing Move 40B's `M_0`), NOT matrix diagonal-fit rank. |
| **`B16`, `B38`, `B39`** | Submodular/Haemers rank $\ge 3.5$; any $CP \subseteq K \subseteq S_+$ or $S_+ \subseteq K$ fails; any finite positive-map cone factors as $c \cdot \vartheta$. | **T4-4** targets strictly **non-finite / asymptotic / incomparable** objects (`\Theta_{qc}^{\mathrm{NPA}\text{-}\omega}`, mixed-cone parity audit, `W32.3` complement-sacrifice pinning, and `B46` `p < 0.1238` check). |
| **Trap killed inline (`sign-rank`, `skew-minrk`)** | Strict sign-rank of $I_m$ is $\le 3$ for all $m$ (circle embedding in $\mathbb{R}^3$); skew-symmetric $\mathbb{F}_p$ rank needs nonzero diagonal to be $\boxtimes$-multiplicative, collapsing to `B16`. | **Explicitly rejected** here — do NOT put in Moves 41–43! |

**Verified exact ground-truth constants used below:**  
$\vartheta_7 = 3.3176672074$, $\ln\vartheta_7 = 1.1992618876$, $\vartheta(\overline{C_7}) = 7/\vartheta_7 = 1 + 2u_1 = 2.1099162642$ ($u_1 = \frac{1}{2\cos(\pi/7)} = 0.5549581321$), $7^{-2/3} = 0.2732758833$, $\frac{2}{3}\ln 7 = 1.2972734327$ (gap $+0.0980115451$ above $\ln\vartheta_7$). For $C_7$, $\widehat{M}(\xi) = 1 + \cos(2\pi\xi/7)/\cos(\pi/7)$ vanishes iff $\xi = \pm 3$, so $B_0 = \{0, \pm 1, \pm 2\}$ and $r_{\pm 1} = 0.801938$, $r_{\pm 2} = 0.356896$ (for $C_5$: $B_0 = \{0, \pm 1\}$, $r_{\pm 1} = 0.618034$; for $G_{27} = \mathrm{SRG}(27,10,1,5)$: $M_{\mathrm{dual}} = I + A/5$ has eigenvalues $3^1, 1.2^{20}, 0^6$, so $r_1 = 0.4$).

---

## 1. Proposal T4-1 (Ergodic Theory / Symbolic Dynamics — Branch A)
### The Tilted-Handle Shift-Invariant Frey Process $\mu_\infty \in \mathcal{M}_T(\mathbb{Z}_7^{\mathbb{Z}})$ & Zero-Loss Shift-Invariant Rényi-2 Reduction

**Breaks:** `F19-C2`, `B51` (`IDel_k^joint`), and `B45` (`R_full, R_J, R_2`).  
**Honest caveat addressed upfront:** A naive claim "$\Theta(C_7) = \vartheta_7 \implies \hat{p}_n|_{B_0^n\setminus\{0\}} = 0$" is **false** as written because deleting $1/2$ of codewords with $x_1 = 0$ changes $\frac{1}{n}\ln|I_n|$ by only $(\ln 2)/n \to 0$ while creating $O(1)$ coordinate-1 Fourier bias. The two lemmas below fix this rigorously.

### Theorem T4-1a (Existence of $\mu_\infty$ via Tilted-Handle Bessel Inequality)
Let $G = C_q$ ($q \in \{5,7\}$) with Lovász orthonormal representation $\{u_a\}_{a\in\mathbb{Z}_q}$ of $\overline{G}$ and handle $h_0 = e_0$, $\langle e_0, u_a\rangle^2 = 1/\vartheta_q$, $\langle e_\xi, u_a\rangle = \sqrt{\widehat{M}(\xi)/(q\widehat{M}(0))}\,\omega^{\xi a}$ for $\xi \in B_0 \setminus \{0\}$. Set $r_\xi := \prod_{j=1}^k \frac{\widehat{M}(\xi_j)}{\widehat{M}(0)} \in (0, 1)$ for $\xi \in B_0^k \setminus \{0\}$.

1. **Tilted-handle type bound:** Perturbing $h(\delta) = (e_0^{\otimes k} + \delta e_\xi)/\sqrt{1+\delta^2}$ gives, for any independent set $I \subseteq G^{\boxtimes km}$ and any $k$-block empirical type $P \in \Delta(\mathbb{Z}_q^k)$:
   $$\ln\langle h(\delta)^{\otimes m}, u_x\rangle^2 = -mk\ln\vartheta_q + 2m\delta\sqrt{r_\xi}\operatorname{Re}\widehat{P}(\xi) - m\delta^2\!\big(1 - r_\xi + 2r_\xi\mathbb{E}_P[\cos^2(\tfrac{2\pi\langle\xi,a\rangle}{q})]\big) + O(m\delta^3).$$
   Since $1 - r_\xi > 0$ strictly (for $C_7$: $1 - r_{\pm 1} = 0.198062$, $1 - r_{\pm 2} = 0.643104$; for $C_5$: $1 - r_{\pm 1} = 0.381966$; for $G_{27}$: $1 - r_1 = 0.600$), Bessel's inequality $\sum_{x\in I \cap T_P^m} \langle h(\delta)^{\otimes m}, u_x\rangle^2 \le 1$ optimized over $\delta$ (and phase of $e_\xi$) yields:
   $$\frac{1}{m}\ln|I \cap T_P^m| \le k\ln\vartheta_q - c(k,\xi)\,|\widehat{P}(\xi)|^2, \qquad c(k,\xi) > 0.$$
2. **Branch A existence:** If $|I_n| = \vartheta_7^{n(1-\varepsilon_n)}$ with $\varepsilon_n \to 0$, define the cyclic-shift-averaged law $\mu_n := \frac{1}{n|I_n|}\sum_{j=0}^{n-1}\sum_{x\in I_n}\delta_{T^j x}$ on $\mathbb{Z}_7^{\mathbb{Z}}$ (periodic extension). Pigeonholing over the $(m+1)^{7^k}$ length-$k$ types in each offset coset $r \in \{0,\dots,k-1\}$ ($m = \lfloor(n-r)/k\rfloor$, remainder fiber $\le \alpha(C_7^{k}) = 3^k$) gives:
   $$\mathbb{P}_{x\sim I_n}\!\Big(\max_{\xi \in B_0^k \setminus \{0\}} |\widehat{P}_{x,r}^{(k)}(\xi)| \ge \delta\Big) \le (m+1)^{7^k} 3^k \vartheta_7^{O(k)} \exp\!\big(m(k\varepsilon_n - c_{k,\delta})\big) \xrightarrow{n\to\infty} 0.$$
   Hence every weak-* limit $\mu_\infty \in \mathcal{M}_T(\mathbb{Z}_7^{\mathbb{Z}})$ satisfies **simultaneously**:
   - **(i)** Shift-invariance $T_*\mu_\infty = \mu_\infty$ and exact $u_1$-face vanishing $\mu_k \in \mathcal{P}_k^{\mathrm{stat}}$ ($\widehat{\mu_k}|_{B_0^k\setminus\{0\}} = 0$) for **every** $k \ge 1$.
   - **(ii)** Exact Kolmogorov–Sinai entropy floor $h(\mu_\infty, T) = \inf_{k\ge 1}\frac{1}{k}H(\mu_k) \ge \ln\vartheta_7$ (by subadditivity averaged over all $k$ shift cosets).
   - **(iii)** **2-copy difference joining $D_\infty = X - Y$:** $\mu_\infty \times \mu_\infty$ satisfies the exact Lovász–collision identity on every $k$-cylinder ($q_k := \mu_k * (-\mu_k)$):
     $$\|\mu_k\|_2^2 + \sum_{u \in [-1,1]^k \setminus \{0\}} u_1^{\|u\|_0}\, q_k(u) = \vartheta_7^{-k} \qquad \forall \mu_k \in \mathcal{P}_k^{\mathrm{stat}}.$$

### Theorem T4-1b (Zero-Loss Shift-Invariant Rényi-2 Reduction)
Define the **Lovász Fourier excess** $\Lambda_n(p) := \sum_{\xi \in B_0^n\setminus\{0\}} \hat{w}(\xi)|\hat{p}(\xi)|^2$ ($\hat{w}(\xi) = \prod_j \widehat{M}(\xi_j)/\widehat{M}(0)$). For ANY $I_n \subseteq \mathbb{Z}_7^n$, let $\mu_n = \frac{1}{n}\sum_{j=0}^{n-1} T^j_*(\mathbf{1}_{I_n}/|I_n|)$. Then:
1. $\mu_n \in \Delta^{\mathrm{stat}}(\mathbb{Z}_7^n)$ (strictly cyclic-shift-invariant).
2. $|\mathrm{supp}(\mu_n)| = \big|\bigcup_{j=0}^{n-1} T^j(I_n)\big| \le n|I_n|$, so by **Cauchy–Schwarz**:
   $$\|\mu_n\|_2^2 \ge \frac{1}{n|I_n|} = \vartheta_7^{-n(1 + o(1))} \gg 7^{-2n/3}.$$
3. By **convexity** of $\Lambda_n$ and shift-invariance of $(B_0^n, \hat{w})$:
   $$\Lambda_n(\mu_n) \le \Lambda_n(\mathbf{1}_{I_n}/|I_n|) = \frac{\vartheta_7^n}{|I_n|} - 1 = e^{n\varepsilon_n} - 1.$$

**Consequence (Branch A Contradiction Theorem):** Proving $\|\mu\|_2^2 \le 7^{-2n/3}$ (or even $\limsup_n \frac{1}{n}\ln\|\mu_n\|_2^2 < -\ln\vartheta_7$) on the **strictly smaller** cyclic-shift-invariant polytope $\mathcal{P}_n^{\mathrm{stat}}$ with $\Lambda_n(\mu_n) \le e^{o(n)} - 1$ kills $\Theta(C_7) = \vartheta(C_7)$ outright!

**Calibration Quartet Proof:**
- **`C_5` (`I_5`):** $\frac{1}{2}(I_5 + T I_5)$ puts $100\%$ of its $\vartheta_5^{-2} = 1/5$ budget into $q_2(0) = 1/5$, giving `1.71x` **above** $5^{-4/3}$ (`2.92x` at $n=4$, Move 25A) — **NOT contradicted**.
- **`C_5^4` KF:** Every cyclic phase shift of $(u, 2u, v+u^2, 2v)$ lies in $\mathcal{P}_4$ (checked mode-by-mode: $(u,2u)$ has annihilator $\{(2s,-s)\}\cap B_0^2=\{0\}$; $(v+u^2,2v)$ cancels $(0,\pm 1)$ and $(\pm 1, 0)$ via $v$-sum; cross-pairs are independent uniform), so $\mu_4 \in \mathcal{P}_4^{\mathrm{stat}}$ with $q_4(0) = 1/25 = \vartheta_5^{-4}$ (`2.92x` above $5^{-8/3}$), **surviving completely intact**.
- **`G_27`:** $1 - r_1 = 0.6 > 0$, exact `minrk_{F_2} = 7` linear code gives $\Theta(G_{27}) = 7 < 9$, so no Branch A Frey sequence exists.
- **Open gap (brutal honesty):** Move 25A proved `H_3` hits `1.0000x` (`7^{-2}`) at $n=3$ with $h_3 = 0$; we still lack an analytic proof of $\|\mu\|_2^2 \le 7^{-2n/3}$ for general $n$ (and $\Lambda_n > 0$ could strictly lift $\max\|\mu\|_2^2$ above $\mathcal{P}_n^{\mathrm{stat}}$!).

### Zero-Matmul Kill-Test (Move 41)
- **Test:** Compute $\max \|\mu\|_2^2$ over **(a)** the **full** (non-`C_4`-restricted!) shift-invariant polytope $\mathcal{P}_4^{\mathrm{stat}}$ ($2,401$v) and $\mathcal{P}_5^{\mathrm{stat}}$ ($16,807$v), and **(b)** the $\Lambda_n$-relaxed body $\{\mu \in \Delta^{\mathrm{stat}} : \Lambda_n(\mu) \le e^{\varepsilon n} - 1\}$ ($\varepsilon \in \{0, 0.005, 0.01789\}$) using cyclic-shift orbit LUTs (`uint8 Z/256Z`) + **Rader-7 butterflies** (Frank-Wolfe / Dykstra PGA, strictly zero matmul).
- **Kill Criterion:** Any $\mu \in \mathcal{P}_4^{\mathrm{stat}}$ or $\mathcal{P}_5^{\mathrm{stat}}$ with $\|\mu\|_2^2 > 7^{-2n/3}$ **immediately kills** the exact stationary `7^{-2n/3}` theorem (look also at whether $\max\|\mu\|_2^2^{1/n}$ rises toward $\vartheta_7^{-1}$ as $\varepsilon \to 0.01789$).

---

## 2. Proposal T4-2 (Higher-Order Additive Combinatorics — Branch A)
### Keying-Invariant Multiplicative-Derivative Slices (`M_{U^2}`, `Q_slice`) & Fiber $U^2$/$U^3$ Level-Lowering

**Breaks:** `B11` (CLP/Tao total-degree polynomial slice rank), `Conj C6-B2` (single-constant $L^\infty$ Roth/Bogolyubov), and `Move 31B`'s `R_{U^3}` kill.

### New Empirical Observation from Move 31B Data (Re-normalized Correctly)
Re-normalizing Move 31B's exact table by the random-subset baseline $\delta = M/q^d$ (`\|\mathbf{1}_I\|_{U^2}^4 / \delta^4 = (E/M^3)/\delta` and `\|\mathbf{1}_I\|_{U^3}^8 / \delta^8 = R_{U^3}/\delta^4`):

| Set | `delta` | `(U^2 / delta^4)^{1/d}` | `(U^3 / delta^8)^{1/d}` | Excess vs random `U^2 = 1` |
| :--- | :---: | :---: | :---: | :---: |
| `C_5^2 I_5` | `0.2000` | `2.236` (`sqrt(5)`) | `25.000` | `5.00x` |
| `C_5^4 KF` | `0.0400` | `1.732` (`sqrt(3)`) | `14.197` | `9.00x` |
| `C_7^6 I_1109` *(subopt)* | `0.0094` | `1.275` | `6.091` | `4.29x` |
| `C_7^8 I_12119` | `0.0021` | **`1.382`** | `6.947` | **`13.34x`** |
| `C_7^9 I_39652` | `0.0010` | **`1.423`** | **`7.413`** | **`23.99x`** |

**Honest mathematical catch:** Even though global `(U^2/\delta^4)^{1/d}` climbs sharply on `I_12119 -> I_39652`, an $r$-level *arbitrarily* keyed product $C_5^{2r}$ (`I_5` keyed by a random cryptographic function $\phi : \mathbb{Z}_5^{2(r-1)} \to \mathbb{Z}_5^2$) only maintains $(E/M^3)/\delta \ge 5$, so its global $1/d$-root $5^{1/(2r)} \to 1$!

### Keying-Invariant Mathematical Objects (Escaping Arbitrary Keying $\phi$)
For any $I \subseteq \mathbb{Z}_q^n$, define the **multiplicative derivative slice** $I_h := I \cap (I - h)$ ($h \in \mathbb{Z}_q^n \setminus \{0\}$) and coordinate **fiber** $I_S(a) := \{x_S : (x_S, a) \in I\}$ ($S \subset [n]$):
1. **Fiber additive energy:** $E_{\mathrm{fib}}(I, k) := \max_{|S|=k}\mathbb{E}_{a\sim\mu_{S^c}}\!\big[E(I_S(a))/|I_S(a)|^3\big]$ (and identically $U^3_{\mathrm{fib}}(I, k)$).
2. **Slice $U^2$-energy (exact `U^3` component, since $\|\mathbf{1}_I\|_{U^3}^8 = \mathbb{E}_h \|\mathbf{1}_{I_h}\|_{U^2}^4$):**
   $$\mathcal{M}_{U^2}(I; \tau) := \max_{h \neq 0:\; |I_h| \ge |I|^\tau} \frac{E(I_h)}{|I_h|^3}, \qquad Q_{\mathrm{slice}}(I; \tau) := \max_{h \neq 0:\; |I_h| \ge |I|^\tau} \max_{\xi \in \mathbb{Z}_q^n \setminus \{0\}} |\widehat{p_{I_h}}(\xi)|^2.$$
   *(Edge case verified directly: include $|I_h| = |I|$ so pure linear codes with $h \in \mathrm{Stab}(I)$ score `1.0000`!)*

### Exact Calibration Verification (Computed Directly in Python, Zero Matmul)

| Set | `M` | `E / M^3` | `glob \|phat\|^2` | `M_{U^2}(tau=1/2)` (`\|I_h\|`) | `Q_slice(tau=1/2)` | `E_fib(last 2)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `C_5^4` linear ($\phi=0$) | `25` | `1.0000` | `1.0000` | `1.0000` *(Stab `25`)* | `1.0000` | `1.0000` |
| **`C_5^4` KF ($\phi=u^2$)** | `25` | `0.3600` *(dies)* | `1.0000` | **`1.0000` (`5`)** | **`1.0000`** | **`1.0000`** |
| **`C_5^4` KF ($\phi=u^3$)** | `25` | `0.4880` | `1.0000` | **`1.0000` (`5`)** | **`1.0000`** | **`1.0000`** |
| **`C_5^4` KF (random $\phi$)** | `25` | `0.5200` | `1.0000` | **`1.0000` (`5`)** | **`1.0000`** | **`1.0000`** |
| `C_7^2 I_10` *(exact)* | `10` | `0.4540` | `0.5063` | **`0.5200` (`5`, `h=(3,1)`)** | **`0.8193`** | — |

### Target Ribet-Style Level-Lowering Theorem (Conjecture T4-2)
Since $\mathrm{char}(\mathbb{F}_7) = 7 > 3$, the **Green–Tao–Ziegler / Tao–Ziegler $U^3(\mathbb{F}_7^n)$ inverse theorem** applies cleanly with zero characteristic-2 polynomial-phase pathology!  
- **Conjecture T4-2 (Quadratic/Coset Fiber Descent):** Any Branch A sequence $I_n \subseteq \mathbb{Z}_7^n$ with $|I_n| = \vartheta_7^{n(1-o(1))}$ and $(I_n - I_n) \cap ([-1,1]^n\setminus\{0\}) = \emptyset$ has a **dense** slice or fiber $J \subseteq \mathbb{Z}_7^k$ (`|J| >= \vartheta_7^{k(1-o(1))}`) satisfying $\mathcal{M}_{U^2} \to 1$ / $Q_{\mathrm{slice}} \to 1$. By $U^3$-inverse + Bogolyubov–Ruzsa descent on $J$, $I_n$ inherits a finite-dimensional coset/quadratic fiber achieving local rate $\vartheta_7$, **contradicting $\alpha(C_7^k) < \vartheta_7^k$** (e.g., `k=2: 10 < 11.007`, `k=3: 33 < 36.517`, `k=5: 367 < 401.9`).
- **Why `C_5^4` KF does NOT die:** Descent extracts a coset of $I_5$ in $C_5^2$, where **$\alpha(C_5^2) = 5 = \vartheta_5^2$** — **zero contradiction!** (And `G_27`'s linear `minrk_{F_2}=7` optimal code likewise scores `1.0000`, calibrating no false kills.)
- **Open gap:** Proving the inverse step from `|I_n| = \vartheta_7^{n(1-o(1))}` (without assuming `U^3` is already large!) to a dense $I_h$ with `|I_h|^{1/k} = \vartheta_7` is the exact hard mathematical theorem still missing.

### Zero-Matmul Kill-Test (Moves 41–42)
- **Test:** Compute `M_{U^2}(I; tau)`, `Q_slice(I; tau)` ($\tau \in \{0.25, 0.5, 0.75\}$), and `E_fib(I, k)` ($k=2,3,4$) on `I_367, I_1120, I_3686, I_12143, I_134705` (plus `I_1109` control, `C_5^4` KF, and random maximal independent sets of $C_7^d$) using pure `uint8 Z/256Z` shift-intersection histograms + `Rader-7` DFTs (0 matmul).
- **Kill Criterion:** If `M_{U^2}(I_n; 0.5)` and `Q_slice(I_n; 0.5)` decay steadily to the random-set baseline across `I_367 -> I_1120 -> I_3686 -> I_12143 -> I_134705` (unlike `C_5^4` KF staying pinned at `1.0000`), then empirical support for T4-2's slice-descent hypothesis is falsified (forcing descent to use a strictly non-affine/higher-order $U^s$ or $u_1$-face mechanism).

---

## 3. Proposal T4-3 (Topology / Balanced-Ternary Parity & Tropical Max-Plus — Bridge)

### T4-3A — Balanced-Ternary `Z/256Z × Z/3Z` Escape Hypergraph & Signed 2-Cochain Torsion
**Breaks:** `stage14` $\chi(\mathrm{Ind}(G))=0$, `cycle1` VR persistent homology, `B16` (haemers/diagonal-fit rank).  
*(Explicitly does NOT propose skew-symmetric `minrk` — checked and rejected because $\boxtimes$-multiplicativity forces a nonzero diagonal, collapsing to `B16`!)*

- **Exact object:** For $x, y, z \in I \subseteq \mathbb{Z}_7^n$, define purely via bitwise LUTs (`~CLOSE7(x^y)`):
  1. The **escape set** $E(x,y) := \{j \in [n] : |x_j - y_j|_{\mathrm{cyc}} \ge 2\} \neq \emptyset$ (a complete-graph edge coloring by nonempty subsets of $[n]$).
  2. The **balanced-ternary sign** $s_j(x,y) \in \{-1, 0, +1\}$ ($0 \mapsto 0$, $\{1,2,3\}\mapsto +1$, $\{-1,-2,-3\}\mapsto -1$) and **cyclic orientation 2-cochain** $w_j(x,y,z) \in \{-1, 0, +1\}$ (nonzero iff $(x_j,y_j,z_j)$ are 3 distinct points on $\mathbb{Z}_q$, encoding wrap-around orientation and satisfying $(\delta w_j)(x,y,z,t) = 0$).
- **Sharp structural contrast `C_5` vs `C_7`:** Because $\alpha(C_5) = 2$, **no** single coordinate $j$ can ever map a triangle $(x,y,z) \in I^3$ to a 3-point independent set! On $C_7$ ($\alpha(C_7)=3$), single-coordinate 3-point independent sets (`{0,2,4}`, `{0,2,5}`, etc.) carry nonzero cyclic torsion $w_j = \pm 1$ — directly structuring Move 39C's `C100/C101/C111` Radon cones (where `C100 < 0.0011` and `C101/C111` dominate all 5 record sets `I_367..I_134705`!).
- **Honest gap:** `w_j` and the $\mathbb{F}_2$-boundary rank of the escape complex $\mathcal{E}(I)$ (edges labeled by $|E(x,y)|\bmod 2$ and $\sum_j s_j(x,y)\bmod 3$) do **not** yet form a standalone $\boxtimes$-submultiplicative upper bound; they serve as a sharp **structural discriminator** for Branch A (`F_A`).
- **Zero-Matmul Kill-Test (Move 42):** Compute the joint `(C100/C101/C111, |E|\bmod 2, \sum s_j \bmod 3, w_j\text{-winding})` census across `I_367..I_134705`, `I_1109`, `C_5^4` KF, and random maximal independent sets in pure `uint8 Z/256Z × Z/3Z` LUTs. **Kill criterion:** If record sets match random maximal independent sets on `w_j`-winding and `F_2`-escape-parity rank, retire T4-3A as a Frey-object signature.

### T4-3B — Tropical Max-Plus Karp Cycle Mean & Bellman–Ford Dual Potentials on Fiber Automata
**Breaks:** `Thm P4-W3.4` (tropical *diagonal-fit* rank $= \bar{\chi}$) and `B38`/`B39` (operates in the $(\max, +)$ semiring on **periodic switching codes**, zero PSD cones!).

- **Exact object:** Generalizing Move 40B's `M_0` (where SFT counting Perron root `15.3685` was properly separated from the exact Karp cycle mean **`2.000000`**), for any quotient/fiber-switching digraph $M = (V_M, E_M, w)$ with log-fiber weight $w(e) = \ln|F_e|$:
  $$\mu_{\max}(M) := \max_{\text{cycle } \gamma} \frac{1}{|\gamma|}\sum_{e\in\gamma} w(e) = \min_{\pi : V_M \to \mathbb{R}} \max_{(u\to v)\in E_M} \big(w(u\to v) + \pi(u) - \pi(v)\big).$$
- **Exact zero-matmul duality:** Every upper bound $\mu_{\max}(M) \le \lambda$ carries an **exact rational/float Bellman–Ford potential certificate** $\pi \in \mathbb{R}^{|V_M|}$ verified purely by addition and comparison (`w(u->v) + pi[u] - pi[v] <= lambda` on all edges — zero matmul!).
- **Calibration:** On $C_5^2$ (`I_5`), single-state fiber mean $= \ln 5 / 2 = \ln\sqrt{5}$. On `Q_H` `M_0` (Move 40B), Karp mean $= 2.000000$ (best 7-walk total weight `14`, lifting to `98` in `C_7^4`).
- **Zero-Matmul Kill-Test (Move 42):** Construct the **multi-coset** $M_1$ / `Q_H^2` and `C_7^3`-fiber switching automata (`uint8` adjacency bitmasks) and run exact Karp DP + Bellman–Ford dual potential certification. **Test:** Does any multi-coset fiber automaton push $\exp(\mu_{\max})$ strictly above `2.000000` (and past $\vartheta_7^{k}/7$)? If Bellman–Ford certifies $\mu_{\max}(M_1) \le \text{baseline}$ across all expanded fiber states, periodic fiber-switching codes on `Q_H` are sharply sealed at that memory depth.

---

## 4. Proposal T4-4 (Self-Contained Branch B Wildcard)
### Escaping `B16 + B38 + B39` Simultaneously via Asymptotic Tracial Limits & The `W32.3` Complement-Sacrifice Barrier

**Exact Escape Checklist (All Three Walls):**
1. **`B16` (submodular dimension rank $\ge 3.5$):** Requires subspace-dimension submodularity.
2. **`B38` (PSD sandwich kill):** Requires $CP_n \subseteq K_n \subseteq S_+^n$ or $S_+^n \subseteq K_n$.
3. **`B39` (universal positive-map factorization):** Requires a **finite** family $\{\Phi_j\}$ giving $\mathcal{PSD} + \sum_j (\mathrm{id}\otimes\Phi_j^*)(\mathcal{PSD})$.

### Theorem T4-4a (`W32.3` Complement-Sacrifice Rigidity for ANY Branch B Frey Point)
By Strassen–Vrana duality, $\Theta(C_7) < \vartheta(C_7)$ forces a point $\Phi \in \Delta(\mathcal{G}, \le)$ obeying **all** of:
- $\Phi(C_7) \in [3.258840066, 3.317667207)$ and **strict complement sacrifice** $\Phi(\overline{C_7}) \in [7/\Phi(C_7), \sqrt{5}] \subseteq (2.109916264, 2.236067978]$ (`W32.3`, since $\overline{C_7} \le C_5$);
- $\Phi(H_8) \le \Phi(H_9) \le \Phi(H_{12b}) \le \Phi(H_{12}) \le \Phi(C_7)$ (Note: `H_9` only pins $\Phi(C_7) \ge 3$ until higher-power $\alpha(H_9^k)^{1/k}$ exceeds $3.258841$, while tightening the $\vartheta$-pinch to gap `0.004129`);
- $\Phi(Q_H) \le \Phi(C_7)^3 / 7 < \vartheta(Q_H)$ (from the one-way embedding $7\cdot Q_H \le C_7^{\boxtimes 3}$);
- $\Phi(C_5) = \sqrt{5}$, $\Phi(G_{27}) \le 7 < 9 = \vartheta(G_{27})$ (and exact `vt'(C_7) = vt(C_7)`, `vt'(Cbar_7) = vt(Cbar_7)`, `vt'(C_7 \boxtimes Cbar_7) = 7.0`, verified directly here!).

### Concrete Non-Finite / Incomparable Candidates

1. **T4-4b — Infinite-Level Synchronous Tracial Functional $\Theta_{qc}^{\mathrm{NPA}\text{-}\omega}(G) := \lim_{k\to\infty}\lim_{n\to\infty} \alpha_{qc}^{(k)}(G^{\boxtimes n})^{1/n}$ (`S2 × S3`):**
   - **Escapes `B16`:** $\alpha_{qc}(C_7^2) = 10$ (`3.162 < 3.5`), operator-algebraic trace, non-submodular.
   - **Escapes `B39`:** Infinite hierarchy $k \to \infty$ of tracial moment matrices — breaks `B39`'s finite-family hypothesis!
   - **Exact `B38` / `W32.3` Kill-Test (Move 42–43):** We have **not** yet tested $\alpha_{qc}$ on **$\overline{C_7}$, $\overline{C_7}^{\boxtimes 2}$, or $H_9^{\boxtimes 2}$**! Because `W32.3` forces $\Phi(\overline{C_7}) > 2.109916$, computing the synchronous 3-color tracial NPA-2 value of $\overline{C_7}^{\boxtimes 2}$ (49v) and $\overline{C_7}^{\boxtimes 3}$ (343v) immediately tests whether $\Theta_{qc}$ violates Complement Duality (killing it as a Branch B spectral point) or lands inside `(2.109916, sqrt(5)]`!

2. **T4-4c — Honest Audit of the Mixed-Cone Parity Candidate $\mathcal{K}_{\mathrm{parity}}$ & Exact `X_0(C_7)` Sector Split:**
   - Verified directly in Python: on $C_7$ under the involution $\sigma(x) = -x \bmod 7$, Lovász's optimal primal $X_0(C_7)$ has rank $3$ with **even eigenvalues `{0.473952, 0.263024}`** and **odd eigenvalue `{0.263024}`** (while `X_0(Cbar_7)` has negative entry `-0.07928` at $|d|=3$, replaced by nonnegative `X_Sch(Cbar_7)` with `X(+-1) = u_1/7 = 0.07928`).
   - **Trap caught cleanly:** Simply *relaxing* PSD on the $\sigma$-odd sector to $\ge 0$ makes $\phi(G) \ge \vartheta'(G)$ (**larger**, NOT smaller!). To beat $\vartheta(C_7)$ from above while staying incomparable to $S_+$ (`B38`), $\mathcal{K}_{\mathrm{parity}}$ must **simultaneously** (i) intersect with a Boolean-valid cut that kills $X_0^{\otimes k}(C_7)$ (e.g., `RLT-3 + off_0 = 0`, Move 31A, or `odd-F_1` + synchronous `t=0` from `B49`) AND (ii) drop PSD on the $\sigma$-odd complement sector to free headroom for $\Phi(\overline{C_7}) > 2.109916$.

3. **T4-4d — Low-Cost `B46` Gap Check (`G_p` for $0 < p < 0.1238182$):**
   - `B46` only sealed `G_p(C_7) >= vartheta_7` for `p >= 0.1238182`. Testing the tiny open interval `p in (0, 0.1238182)` against `(C_5, Cbar_7, W32.3, H_9, G_27)` is a fast side check; if `G_p(C_7) < vt_7` occurs anywhere, immediately audit `W32.3` (`G_p(C_7) G_p(Cbar_7) >= 7`) and `G_p(C_5) >= sqrt(5)`.

---

## 5. Proposal T4-5 (Cross-Domain Synthesis Provocation — `S1 × S3 × S4`)
### The Universal Cyclic-Shift / `odd-F_1` Schrijver Gap Hypothesis (`C_5^5[(1^5)]` $\leftrightarrow$ `H_9^k` $\leftrightarrow$ `C_7^7[(1^7)]`)

Three independent Move 39–40 facts point at a **single** cross-domain phenomenon:
1. **`C_5^5[(1^5)]` (`Move 39A`):** **100%** of the `3.33%` Schrijver gap (`29.005` vs `30.000`) comes strictly from the **2 cyclic shifts** (`±1 mod 5`), and `alpha(C_5^5^2) >= 632 > 625`.
2. **`H_9^{2,3}` (`Moves 39B, 40C`):** **99.0%** of the Schrijver gap (`3.308699` at `k=2`, `3.308869` at `k=3`) comes strictly from the **`odd-F_1`** involution sector.
3. **`C_7^7[(1^7)]` (`Move 40C`):** Remains **untested** with a fine-step dual (`clique_init` had `min_eb_grad = -1.0965`, but coarse `lr = 8/sqrt(it)` overshot and froze at `ub = 630.0, nz_eb = 0/254`).

**Move 41 Zero-Matmul Kill-Test:** Re-run all-orbit `C_7^7[(1^7)]` (`5,040v`, `full deg=30` **and** `noshift deg=28` control) using **fine-step exact shift-orbit PDHG/Lanczos** (strictly zero-matmul, sparse adjacency list + `uint8` permutation tables).  
- **Positive outcome:** Certifying `vt'(C_7^7[(1^7)]) < 630` strictly on `full` while `= 630` on `noshift` proves the **cyclic-shift Schrijver gap is universal to odd $q \ge 5$** and yields an explicit shift-driven `vt'` witness inside $C_7^{\boxtimes 7}$.  
- **Negative outcome:** Certifying `vt'(C_7^7[(1^7)]) = 630` exactly cleanly separates $C_5$ from $C_7$ at the Cayley-shift level!

---

## 6. Consolidated Zero-Matmul Moves 41–43 Action Board

Every script below obeys the **strict zero-matmul AST law** (`uint8 Z/256Z` bitshifts + XOR + popcount + ternary LUTs + `Rader-7` butterflies + sparse adjacency iterations + Karp max-plus DP; **NO** `@`, `matmul`, `dot`, `einsum`, `kron`, `svd`, `eigh`, `cblas`, `lapack`; `0` AST violations; `wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`).

| Priority | Proposal | Branch | Zero-Matmul Algorithm | Exact Kill / Pass Criterion |
| :---: | :--- | :---: | :--- | :--- |
| **1** | **T4-5** | `S3 × S4` | Fine-step shift-orbit dual on `C_7^7[(1^7)]` (`full` vs `noshift`, `5,040v`) | `vt'(full) < 630` vs `vt'(noshift) = 630` (or both `= 630` exact) |
| **2** | **T4-1** | **A** (`S1`) | `Rader-7` FW/PGA max `\|\|mu\|\|_2^2` on full `P_4^stat`, `P_5^stat` & `Lambda_n`-relaxed (`eps > 0`) | Any `\|\|mu\|\|_2^2 > 7^{-2n/3}` kills exact stationary `7^{-2n/3}` theorem |
| **3** | **T4-2** | **A** (`S1`) | `uint8` shift-intersection `I_h` histograms + `Rader-7` DFTs: `M_{U^2}`, `Q_slice`, `E_fib` on `I_367..I_134705` vs `I_1109` & `C_5^4` KF | Decay to random baseline across `I_367 -> I_134705` falsifies slice-descent hypothesis |
| **4** | **T4-3B** | **Bridge** (`S4`) | Exact Karp max-plus DP + Bellman–Ford dual potential `pi` on `Q_H` multi-coset `M_1` & `C_7^3` fiber automata | Certified `mu_max <= 2.0` vs breakthrough `> 2.0` (zero matmul, exact rational/float check) |
| **5** | **T4-3A** | **A** (`S1`) | `uint8 Z/256Z × Z/3Z` LUT census: `(C100/C101/C111, \|E\| mod 2, sum s_j mod 3, w_j)` + `F_2` escape rank | Separation of record sets vs `I_1109` & random maximal IS |
| **6** | **T4-4b/d** | **B** (`S2 × S3`) | Tracial `NPA-2` on `Cbar_7^{2,3}` & `H_9^2` (`W32.3` check) + `B46` `G_p` (`p < 0.1238`) calibration sweep | `alpha_qc(Cbar_7)` vs `(2.109916, sqrt(5)]` tests `B38` escape directly |

*Note:* T4-4b's tracial `NPA-2` check must be formulated with a zero-matmul first-order solver (or flagged explicitly if external SDP verification is authorized). All other 5 tests are natively zero-matmul (`Rader-7`, `uint8` bitwise LUTs, Karp DP, sparse Lanczos/PDHG).
