# Generation 18 Phase C — Surgical Obstruction Diagnosis (Track Fourier, `#281`)

**Independent Audit Script:** [`audit_gen18_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/redteam/audit_gen18_fourier_a.py) (`1.8s`, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings).

---

## 1. Overall Phase A Verdict — **ALL 3 THEOREMS (`G53`, `G54`, `G55`) SOUND & VERIFIED TIER 2 (NO BARRIER DUPLICATION)**

1. **`Thm G53(a)–(b)` — LANDMARK TIER 2 (100% Airtight, Zero-Computer Kill of Branch (ii)):**
   - The 4-line Fourier-inversion + Jensen-on-$|z|^{2k}$ + $B_n$-orbit invariance proof of $\mathcal{B}_{2k}(S_+; c) \ge \mathbb{E}_{T(p)}[\hat{\psi}_1(c\sum u_i)]$ is **100% rigorous** for every nonempty $S_+ \subseteq T(p)$, every $k \ge 1$, and every $c \in \{1, 3\}$ (even at finite $n$).
   - Independently verified: `EF(5,2)` `[1,1,3]` unbalanced `0.0000x` flips to balanced `13.5736x` ($m=4$) and `12.7913x` ($m=6$); `0/250` violations across adversarial/aligned/random subsets of $T(2,1,3)$ ($c \in \{1,3\}$); `(0.75, 0.05, 0.20)` at $k = 8$ beats diagonal by `+0.06535` and random birthday by `+0.02531`; dense `50x50` wedge (`793/793` grid points; corroborated on `100x100` `3,193/3,193` by `G18-F1`): **`0` survivors**, `min Delta_k = +0.000026`.
2. **`Thm G54(a)–(c)` — VERIFIED TIER 2 (2 Minor Proof-Exposition Patches Needed in Phase D):**
   - Independently re-certified from scratch across **ALL faces** (`range(m)`, zero symmetry shortcut) with conservative `prune_tol = -1e-10` and exact analytical corner constant $C_{\mathrm{quad}} = 6 + 4\varepsilon(m-1) + \varepsilon^2(m-1)^2$:
     * $S_5 = \{0,\pm 1,\pm 2\}$, $q = 1.415$: `370,792` boxes (`rem = 0`, corner margin `2.38x`) $\implies E_4(S) \le |S|^{2.826855}$, $|S+S| \ge |S|^{1.173145}$.
     * $S_4 = \{\pm 1,\pm 2\}$, $q = 1.438$: `17,654` boxes (`rem = 0`, corner margin `2.26x`) $\implies E_4(S) \le |S|^{2.781641}$, $|S+S| \ge |S|^{1.218359}$.
   - Independently verified: support floor $2.60619\,d - o(n)$, exact saturation kill `1.00396^n` at $d = 0.06404\,n$, extremal witness $((1,1,1) + U_3)^{\oplus m} \cap \mathcal{A}_{3m}$ hitting ratio `1.000000` identically ($k=1,2,3$), and $G_5 = K_1 \vee P_4$ ($\alpha(G_5) = \bar{\chi}(G_5) = 2$).
3. **`Thm G55(a)–(b)` — VERIFIED TIER 2:**
   - The 2-line dual Poisson proof of $\Psi_U^{(2)}(x_0 + U) \ge -\cos(\pi/7) + (1+\cos(\pi/7)) 7^k / Z_2^n > -0.900969$ (using $a_2 > 0$ and the bijection $v = 3w$ on $U^\perp$) is **100% airtight**.
   - Independently verified by brute-force coset enumeration on $U_3$ and exact quotient convolution + dual Parseval (`< 1e-13`) on $U_3, U_{6,\mathrm{nb}}, U_{9,\mathrm{tf}}$, typical $k=n/3$ RMS `0.838655 < 1`, and $C_5^{\boxtimes 2m}$ calibration gate ($\alpha_2(C_5) < -1.618 < 0$).

---

## 2. Surgical Obstructions & Concrete Phase D Repair / Mutation Targets

### Obstruction F-1 (Exposition Gap in `Thm G54(a)` Tensorization & `G54(c)` Graph Definition)
- **Exact collapse point:** `gen18_fourier_report.md` L35 cites *"Hölder's inequality on $\mathbb{F}_7$ ... and Minkowski induction on $n$"* for tensorizing $T_4(f) \le \|f\|_{\ell^q(S)}^4$, and L48 leaves the edge relation of $G_5$ implicit.
- **Root mathematical mechanism:** Inducting in the Fourier domain encounters **complex-valued** partial transforms $\widehat{F(\cdot, a)}(\xi')$, whereas the B&B certificate only holds for **nonnegative** $f \in \mathbb{R}_{\ge 0}^S$. Meanwhile, omitting the edge definition of $G_5$ risks confusion with its complement (edges `diff in {+-3}`, which has $\alpha = 3 \neq 2$).
- **Concrete Phase D patch:**
  1. Replace *"Minkowski induction"* in `Thm G54(a)` with the **exact 2-line physical-domain nonnegative-$h(a)$ induction** (which generalizes identically to **all $2k \ge 4$**, including `G18-F2`'s new $2k = 6$ bounds!):
     - Split $x = (x', a) \in S^{n-1} \times S$; for fixed $(a_1,\dots,a_k,b_1,\dots,b_k)$ with $\sum a_i = \sum b_j$, $2k$-fold Hölder on $\mathbb{F}_7^{n-1}$ gives $\frac{1}{7^{n-1}}\sum_{\xi'} \prod \widehat{F(\cdot,a_i)}(\xi') \prod \overline{\widehat{F(\cdot,b_j)}(\xi')} \le \prod h(a_i)\prod h(b_j)$ where $h(a) := T_{2k}^{(n-1)}(F(\cdot, a))^{1/(2k)} \ge 0$ is **purely nonnegative**!
     - Applying the 1D nonnegative certificate $T_{2k}^{(1)}(h) \le \|h\|_{\ell^q(S)}^{2k}$ and induction directly gives $T_{2k}^{(n)}(F) \le (\sum_a \|F(\cdot,a)\|_{\ell^q(S^{n-1})}^q)^{2k/q} = \|F\|_{\ell^q(S^n)}^{2k}$.
  2. In `Thm G54(c)`, state explicitly that $G_5$ has vertex set $\{0,\pm 1,\pm 2\}$ and **edges `diff in {+-1, +-2}`** (non-edges `diff in {+-3}`), i.e. $G_5 = K_1 \vee P_4$ covered by cliques $\{0,1,2\}$ and $\{0,5,6\}$.

### Obstruction F-2 (Hard $T(p)$-Only Young–Beckner Ceiling Across `99.1%` of the Wedge)
- **Minimal quantitative obstruction:**
  - Uncoupled $S_4$ Young–Beckner (`Thm G54(a)`) hits an asymptotic ceiling $\theta_{2k}^* \to 2k - \log_4 7$, missing `p_0 = 0` by `4.23%` (`max R_need(p_0=0) = 0.2618` vs `R_W* / log_4 7 = 0.2734`).
  - **What about type-weighted Young–Beckner on $T(p)$?** Because $W(x) = \prod_j w_{x_j}$ is constant on $T(p)$, any 1D weighted certificate $T_{2k}(f) \le (\sum_a w_a f(a)^q)^{2k/q}$ tensorizes identically by the same $h(a)$ proof. However, since the full type class $T(p)$ has $|T(p)| = 7^{H_7(p)n}$ and $E_{2k}(T(p)) \ge |T(p)|^{2k}/7^n$, **NO** $T(p)$-only Young–Beckner bound (for ANY $k \ge 1$ and ANY type weights!) can beat $\frac{1}{n}\log_7 E_{2k}(S_+) \le 2k R_S - R_S / H_7(p)$, which kills `Thm G53(b)` **if and only if** $R_{\mathrm{need}}(p) / H_7(p) > R_W^*$.
  - Our diagnostic sweep (`audit_gen18_fourier_a.py`) evaluates $(R_{\mathrm{need}}(p)/H_7(p))/R_W^*$ across the `50x50` wedge (`793` points):
    * **SURPRISE BREAKTHROUGH CORNER:** Type-weighted $T(p)$ Young–Beckner **DOES break through the `4.3%` gap** at the extreme $p_0 = 0, p_2 \ge 0.91$ boundary (`max ratio = 1.2272 > 1` at `p = (0.00, 0.02, 0.98)` — killing `7/793` wedge points unconditionally!).
    * **HARD INTERIOR CEILING:** Across the remaining **`786/793` (`99.1%`)** of the wedge (down to ratio **`0.2233`** at `p = (0.96, 0.02, 0.02)`), **NO** $T(p)$-only additive-energy ceiling can close Branch (i) without coupling $S_+$ to $W_r$!
- **Concrete Phase B/D targets:**
  1. **Bank the upgraded `Thm G54(a)'`:** Add `G18-F2`'s certified ALL-FACES $2k = 6$ bounds (`S4: 4.669261 / 1.330739`, `S5: 4.858300 / 1.141700`) with the airtight 2-line physical-domain $h(a)$ proof AND test/certify **type-weighted $T(p)$ Young–Beckner** to harvest the unconditional kill on the extreme $p_0 = 0, p_2 \to 1$ boundary (first genuine unconditional Branch (i) wedge kill!).
  2. **Do NOT over-invest in pure $T(p)$-only $E_{2k}$ ceilings for the interior wedge** (`99.1%` barrier proven above). Instead, attack Branch (i) in the interior by coupling the BSG/PFR-extracted subspace $H \le W_r$ directly to:
     - **Active-set density / approximate saturation on $H$** (pushing `Thm G54(b)`'s exact $5^d$ kill down to $|(x_0 + H)\cap T(p)| \ge 7^{\gamma d}$ using $|\mathrm{supp}(H)| \ge 2.60619\,d$ + edge-freeness of $W_r$), AND/OR
     - **$\sigma_2$-coset conservation (`Thm G55` + `G18-F2` `max|nz|^{1/12} = 0.9752`)**, quantifying how an active-free subspace $H \le W_r$ forces $\Psi_H^{(2)}$ mass cancellations incompatible with $R_S \ge R_{\mathrm{need}}(p)$.
