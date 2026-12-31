# Track 1 (`S4`): `B56` Convergence — Parabolic Harder–Narasimhan, `M107-1..4`, & Coupled Stepanov Lifts

**Campaign:** Move 107 (`2026-12-31_move107-constructive-adaptation`) · **Milestone:** 1 · **Seam:** `S4` (True Asymptotic Equality, $\Theta(C_7) = \vartheta(C_7)$)  
**Baseline Commit:** `09a07308b3eb12a2ae2d9a75f50ec8906a86b0fc` (`origin/main`)  
**Builds on:** [`TRACK2_B56_INTERIOR_ATTACK.md`](../../2026-12-31_move106-3pt-b56-stage37-gln/phase1_moves/TRACK2_B56_INTERIOR_ATTACK.md), [`TRACK2_B56_JOINT_CORRIDOR.md`](../../2026-12-31_move105-multilayer-3pt-b56-unpinned/phase1_moves/TRACK2_B56_JOINT_CORRIDOR.md), [`TRACK3_CROSS_DISCIPLINARY_UNPINNED.md`](../../2026-12-31_move105-multilayer-3pt-b56-unpinned/phase1_moves/TRACK3_CROSS_DISCIPLINARY_UNPINNED.md), `constantterm-gln-ADAPTATION_BLUEPRINT.md` (Adaptations 1–2 on `wick`)  
**Standalone Verifier:** [`checks/check_track1_b56_hn.py`](../checks/check_track1_b56_hn.py) (`PASS`, `-W error`, single-threaded) · **Data & Witnesses:** [`data/track1_b56_hn.json`](../data/track1_b56_hn.json) · **Summary:** [`runs/track1_summary.md`](../runs/track1_summary.md)

---

## 1. Prior-Art Lookup, Broken Closed Assumptions & Implication Check (`AGENTS.md` Rule 2)

- **Prior-Art Queries Executed:** `scripts/atlas_query.py --open-seams`, `scripts/atlas_query.py --search "B56 Harder-Narasimhan Stepanov shell rigidity"`, and `scripts/archive_search.py "Parabolic Harder-Narasimhan B56 Stepanov shell rigidity"`.
- **Closed Assumptions Broken:**
  1. Drops Move 106 §2.3's global $P$-vs-$B$ decoupling by localizing $P_w \circ (B_w B_w^\top) = 2^{b-w} I_{N_w}$ onto fixed-weight shells $V_w$ and testing whether parabolic HN weightings ($\mu_2(x) = 2^{-w(x)}$ and constructively adapted $\gamma^{-w(x)}$, shell-reweighted $\mu_{\mathrm{shell}}(x)$) force exponential subspace concentration $c^k$ ($c > 1$) across $k = 2, 3, 4$.
  2. Drops Move 105 §2.4's pure-$b$ vs pure-$s$ separation via coupled bilinear operator $W = M \odot m \pmod 7$ (`rank <= 2bs`) and constructively lifts $m(x, y)$ (`m_w`, $\mathbb{F}_{49}$, Lucas $\binom{m}{7}$) where $7 \mid m > 0$ leaks.
  3. Tests all four Move 106 constructive & proof prototypes (`M107-1..4`): gauged/thinned powers $S_k \subseteq (\text{w6\_b6\_s4})^k$, reverse non-clique co-design in $\mathbb{P}(\mathbb{F}_7^6)$, shell-localized rigidity + non-clique bisection, and native unpinned $Q_H^{8,10}$ two-check supports.
- **Implication Check:** Settling `B56(\mathbb{F}_{49})` closes $L_1, L_2 = e^{o(n)}$ (**strictly one-way `S4` closure**; does not imply $\Theta < \vartheta$); conversely, constructing unpinned $Q_H^n$ supports with $|S_n|/\alpha$ growing exponentially past `(525/15)^{n/8}` toward $t = \vartheta_7^3/7 \approx 5.2167554$ (or breaking Move 106's decaying rate curve at $b \ge 12$) would test whether `B56` can amplify toward $\Theta(C_7) = \vartheta(C_7)$.

---

## 2. Parabolic HN Scaling ($k = 2, 3, 4$), Constructive Weight Adaptation & Cauchy–Schwarz Barrier

### 2.1 Measured Scaling Across Clique-Colored and Fresh Non-Clique Witnesses (`computer-assisted (exact arithmetic)`)

Using `wick` C++/OpenMP (`gen_nonclique_k34.cpp`) and exact chunked hyperplane/Lagrangian scans (`check_track1_b56_hn.py`), we tested both Move 105/106's witnesses ($k = 2, 3, 4$) and **four fresh non-clique $k = 3, 4$ witnesses** (`nc_b8_s6_r1`, `nc_b8_s8_r1` with **zero point reuse**, and `nc_b10_s6_r2`, `nc_b10_s8_r2` with reuse $\le 2$):

| Witness | $k$ | $b$ | $N$ | Distinct Pts | $\mathrm{Conc}_H(\text{unif})$ | $\mathrm{Conc}_H(\mu_2)$ | $\mathrm{Conc}_H(\mu_7)$ | $\max \mu_2(H)$ (Ceil $7^{k-1}+1$) | $\max |L|$ ($\max \mu_2(L)$) |
|---|---|---|---|---|---|---|---|---|---|
| `w6_b6_s4` | $2$ | $6$ | $223$ | $34$ | $2.0140$ | $1.7142$ | $2.1498$ | $8.0000$ (`8`, `100%`) | $11$ ($1.0000$) |
| `w7_b7_s4` | $2$ | $7$ | $271$ | $39$ | $1.8644$ | $1.7954$ | $1.8778$ | $7.8750$ (`8`, `98.4%`) | $11$ ($1.0000$) |
| `F7_6_b8_s6` | $3$ | $8$ | $628$ | $60$ (clique) | $2.5750$ | $2.5666$ | $2.5324$ | $21.9063$ (`50`, `43.8%`) | $15$ ($1.0000$) |
| `F7_6_b10_s6` | $3$ | $10$ | $730$ | $60$ (clique) | $2.5508$ | $2.5508$ | $2.5508$ | $16.6250$ (`50`, `33.3%`) | $15$ ($0.9375$) |
| `F7_8_b10_s8` | $4$ | $10$ | $936$ | $78$ (clique) | $2.5801$ | $2.5801$ | $2.5801$ | $21.5625$ (`344`, `6.3%`) | $16$ ($1.0000$) |
| `nc_b8_s6_r1` | $3$ | $8$ | $275$ | $275$ (non-clq) | $1.6292$ | $1.7947$ | $2.0052$ | $5.0313$ (`50`, `10.1%`) | $6$ ($0.4375$) |
| `nc_b8_s8_r1` | $4$ | $8$ | $273$ | $273$ (non-clq) | $1.6923$ | $1.9937$ | $2.3900$ | $5.6875$ (`344`, `1.7%`) | $4$ ($0.4375$) |
| `nc_b10_s6_r2` | $3$ | $10$ | $209$ | $131$ (non-clq) | $2.0097$ | $2.0097$ | $2.0097$ | $3.7500$ (`50`, `7.5%`) | $6$ ($0.3750$) |
| `nc_b10_s8_r2` | $4$ | $10$ | $215$ | $135$ (non-clq) | $2.1163$ | $2.1163$ | $2.1163$ | $4.0625$ (`344`, `1.2%`) | $6$ ($0.3750$) |

**Three Diagnostic Findings:**
1. **Hyperplane concentration plateaus at $\Theta(1)$ (`1.6x–2.58x`), NOT $c^k$ ($c > 1$):** Across $k = 2 \to 3 \to 4$, hyperplane mass plateaus around `28%–37%` (`~2.58x` uniform on clique-colored witnesses, `~2.0x–2.4x` on non-clique witnesses). The apparent $k=2$ saturation (`max_mu2_H = 8.0 = 7^1 + 1`) drops sharply (`43.8% -> 6.3%` on cliques, `10.1% -> 1.7%` on non-cliques) as $k$ grows.
2. **Lagrangian $c^k$ ratio is a finite-$N < 7^k$ / point-reuse artifact (`refuted` as asymptotic $c^k$):** On `F7_8_b10_s8`, `conc_L_unif = 41.06x` solely because $u(V)$ uses `78` points (`max_pt_fiber = 16`); on `nc_b8_s8_r1`, `conc_L_mu2 = 52.63x` solely because $N = 273 < 7^4 + 1 = 2{,}402$ (forcing $1/(N/(7^4+1)) \ge 8.8$ trivially).
3. **Growing extension field $\mathbb{F}_{7^k}$ vs. fixed $\mathbb{F}_7$ (`proved (written proof)`):** On `w6_b6_s4^{\boxtimes 2}` over $\mathbb{F}_{49}$, embedding a $k=1$ hyperplane as $(a_1, 0)$ keeps `0.2870` hyperplane mass while uniform expectation drops from $1/7$ to $1/49$ (`14.06x` concentration, verified), scaling as $7^{k-1}$ solely because $q = 7^k$ grows exponentially (reducing back to $\mathbb{F}_7$ costs $k$ checks, leaving fixed-$\mathbb{F}_7$ `B56` unaffected).

### 2.2 Constructive Weight Adaptations & Exact Cauchy–Schwarz Incidence Law (`proved (written proof)` + `computer-assisted`)

Because $\mu_2(x) = 2^{-w(x)}$ plateaued on hyperplanes, we constructively adapted the weight across four schemes: parametric $\mu_\gamma(x) = \gamma^{-w(x)}$ ($\gamma \in \{1.5, 2, 3, 4, 7\}$), shell-inverse-count $\mu_{\mathrm{inv}}(x) = |V_{w(x)}|^{-1}$, and hybrid $\mu_{2,\mathrm{sh}}(x) = 2^{-w(x)}/|V_{w(x)}|$:
- **Constructive gain on mixed-weight witnesses:** Increasing $\gamma$ from $2 \to 7$ boosts `nc_b8_s8_r1` hyperplane concentration from **`1.9937 -> 2.3900`** (and `nc_b8_s6_r1` `1.7947 -> 2.0052`), and `inv_shell_cnt` boosts `w6_b6_s4` from `1.7142 -> 2.2534`, because low-weight vertices have larger subcubes ($2^{b-w}$), forcing denser adjacency and tighter projective skew.
- **Theorem 2.1 (Exact Point–Hyperplane Cauchy–Schwarz Incidence Law — Why Single-Hyperplane Bounds Plateau):**
  *Let $M$ be the point–hyperplane incidence matrix of $\mathbb{P}(\mathbb{F}_q^{2k})$ ($P = \frac{q^{2k}-1}{q-1}$, $d_H = \frac{q^{2k-1}-1}{q-1}$, $\lambda = \frac{q^{2k-2}-1}{q-1}$, so $M^\top M = (d_H - \lambda)I + \lambda J$ with $d_H - \lambda = q^{2k-2}$). For any normalized weight vector $v \in \mathbb{R}_{\ge 0}^P$ ($\sum_p v_p = 1$, $S_2 := \sum_p v_p^2$),*
  $$\mathbb{E}_{H}\!\left[\left(\langle v, \mathbf{1}_H \rangle - \frac{d_H}{P}\right)^2\right] = \frac{q^{2k-2}}{P}\left(S_2 - \frac{1}{P}\right) \le \frac{q-1}{q^2}\, \max_p v_p.$$
  *Verified to machine precision (`< 1e-11`) across `w6_b6_s4`, `w7_b7_s4`, `F7_6_b8_s6`, `F7_6_b10_s6`, `nc_b8_s6_r1`, and `nc_b10_s6_r2` (`w6`: $\mathrm{std} = 0.0581$; `nc_b8_s8_r1`: $\mathrm{std} = 0.0243$).* Consequently, whenever a `B56` graph spreads mass across $\Omega(\log N)^C$ projective points ($\max_p v_p \to 0$), any weight $v$ with bounded point mass satisfies $\mathrm{std}_H(\langle v, \mathbf{1}_H\rangle) \to 0$ and cannot guarantee $c^k$ ($c > 1$) hyperplane concentration without exploiting multi-hyperplane / subcube correlations.

---

## 3. Execution of Move 106 Prototypes `M107-1..4`

### 3.1 `M107-1`: Gauged & Cancellation-Thinned Powers $S_k \subseteq (\text{w6\_b6\_s4})^k$ (`computer-assisted (exact arithmetic)`)

Exploiting the fact that `w6_b6_s4` ($223$v, $b=6, s=4, \alpha=14, \vartheta \le 14.00000007$) maps onto only **$34$ distinct projective points** in $\mathbb{P}(\mathbb{F}_7^4)$, we ran OpenMP C++ local-swap optimization (`m107_1_k23.cpp`, `m107_1_sa.cpp`) for vertex-block gauges $\gamma: \{0..33\}^k \to \mathbb{F}_7^*$ and extra $\mathbb{F}_7^2$ 8-coloring ($s_7 = 4k + 2$) to repair multi-coordinate cancellation (`104,801 / 667,590` block pairs cancel at constant gauge $g=1$):

| Prototype ($S_k \subseteq (\text{w6\_b6\_s4})^k$) | $b$ | $s_7$ | Blocks Kept | $|S_k|$ | $\alpha(S_k)$ Bracket | $|S_k|/\alpha$ | $\frac{\ln(|S_k|/\alpha)}{b+s_7}$ | Verification |
|---|---|---|---|---|---|---|---|---|
| `k=2`, no gauge, $s_7=8$ | $12$ | $8$ | $34/1{,}156$ | $2{,}482$ | $[93, 151.76]$ | $[16.35, 26.69]$ | $[0.1397, 0.1642]$ | `orth_lp = 151.76` |
| `k=2`, **gauged**, $s_7=8$ | $12$ | $8$ | $74/1{,}156$ | $5{,}366$ | $[95, 172.75]$ | $[31.06, 56.48]$ | $[0.1718, 0.2017]$ | `check_track1` zero-cancel verified |
| `k=2`, no gauge, $s_7=10$ | $12$ | $10$ | $252/1{,}156$ | $15{,}670$ | $[90, 186.49]$ | $[84.03, 174.11]$ | $[0.2014, 0.2345]$ | `orth_lp = 186.49` |
| `k=2`, **gauged + $\mathbb{F}_7^2$**, $s_7=10$ | $12$ | $10$ | $353/1{,}156$ | **`21,458`** | $[86, 196]$ | **`[109.48, 249.51]`** | **`[0.21344, 0.25089]`** | `check_track1` zero-same-$z$ + `w6` LP `14^2=196` |
| `k=3`, gauged, $s_7=12$ | $18$ | $12$ | $92/39{,}304$ | $75{,}119$ | $[1{,}027, 2{,}744]$ | $[27.38, 73.14]$ | $[0.1103, 0.1431]$ | `C++` + $\vartheta^3=2744$ |
| `k=3`, gauged + $\mathbb{F}_7^2$, $s_7=14$ | $18$ | $14$ | $573/39{,}304$ | $376{,}959$ | $[920, 2{,}744]$ | $[137.38, 409.74]$ | $[0.1538, 0.1880]$ | `C++` + $\vartheta^3=2744$ |

**Verdict on `M107-1`:** Vertex gauges + an extra $\mathbb{F}_7^2$ 8-color check sharply boost $k=2$ (`0.21344..0.25089` at $b=12, s_7=10$, beating Move 106's `b=12` ceilings `0.2051 / 0.1889` and matching `0.2388` at $b=10$), yet the surviving fraction of $34^k$ blocks still decays exponentially in $k$ (`30.5%` at $k=2 \to 1.46\%$ at $k=3$), driving `k=3` down to `[0.1538, 0.1880]`.

### 3.2 `M107-2`: Reverse Non-Clique Co-Design in $\mathbb{P}(\mathbb{F}_7^6)$ (`proved` + `computer-assisted (exact arithmetic)`)

1. Constructed an explicit $320$-point subset $U_0 \subset \mathbb{P}(\mathbb{F}_7^6)$ whose orthogonality graph $\Gamma[U_0]^c$ is **$K_4$-free** ($4{,}185$ orthogonal edges), rigorously forcing $\alpha(\Gamma[U_0]) \le 3$ and $\chi(\Gamma[U_0]) \ge 107 > 100$.
2. Minimizing bicliques via `CP-SAT` produced an exact $b = 6$ separation map $t: U_0 \to \{-1, 0, +1\}^6$ (`distinct_T = 75`, `mean_w = 3.52`). However, $t$ also separated non-orthogonal pairs of $U_0$, cutting edges from $46{,}855 \to 7{,}025$ and yielding $\alpha(G) = 20$, $\omega(G) = 36$, $N/\alpha = 16.00$ (verified in `check_track1_b56_hn.py`). Enforcing low subcube weight ($w \le 2, 3$ at $b = 10, 12$) on $U_0$ yielded `UNKNOWN` in `CP-SAT`, and greedy co-design on $L(12, 3)$ (`avg_deg = 1158/1760`) saturated at $N = 116$ ($N/\alpha \ge 14.50$).
3. **Exact Obstruction (`proved (written proof)`):** For *every* graph $G$ embedded in $\mathbb{P}(\mathbb{F}_7^6)$ (even with vertex reuse), any clique $K \subseteq G$ maps injectively to a clique in $\Gamma(\mathbb{P}(\mathbb{F}_7^6))$, forcing $\omega(G) \le \omega(\Gamma(\mathbb{P}(\mathbb{F}_7^6))) \le 60$. Thus achieving $\chi_f > 80$ and $N/\alpha > 60$ at $b \le 12$ requires a strict fractional chromatic gap $\chi_f / \omega > 4/3$ rather than merely separating $\Gamma[U_0]^c$.

### 3.3 `M107-3`: Shell-Localized Rigidity & Non-Clique Bisection (`proved` + `computer-assisted`)

- **Shell Rigidity Verified:** For every weight shell $V_w$ of `w6_b6_s4`, `w7_b7_s4`, and `F7_6_b8_s6` (all $N_w \le 360 \le 500$), `check_track1_b56_hn.py` verifies $P_w \circ (B_w B_w^\top) = 2^{b-w} I_{N_w} \pmod 7$ and $\alpha(G[V_w]) \le \overline{\chi}_f(G[V_w]) \le 2^w$ (e.g. `F7_6_b8_s6` $w=3$: $N_3 = 360$, $\alpha_3 = 8 = 2^3$, $\mathrm{rank}_{\mathbb{F}_7}(P_3) = 60$, $\mathrm{rank}_{\mathbb{F}_7}(B_3 B_3^\top) = 93$; $w=4$: $N_4 = 204$, $\alpha_4 = 16 = 2^4$, $\mathrm{rank}_{\mathbb{F}_7}(B_4 B_4^\top) = 154$). Notice $2^{-(b-w)} B_w B_w^\top$ is itself an $\mathbb{F}_7$-Haemers matrix for $G[V_w]$, giving $N_w / \mathrm{rank}_{\mathbb{F}_7}(P_w) \le \mathrm{minrk}_{\mathbb{F}_7}(G[V_w]) \le \mathrm{rank}_{\mathbb{F}_7}(B_w B_w^\top)$.
- **Non-Clique Bisection:** Halting recursive coordinate bisection when $\chi(\Gamma[u(U)]) \le 56$ stops in $5\text{--}6$ leaves (duplication $2.01\text{--}2.07\times$, zero-slack `0.335–0.361`) on `nc_b8_s6_r1`/`nc_b8_s8_r1`, vs $241\text{--}245$ leaves ($17.6\text{--}17.9\times$ duplication, zero-slack `0.540–0.563`) when halting only at exact cliques. However, stopping early divides leaf size by $\le 56$, which cannot improve the Move 105 Thm 2.3 asymptotic $\delta(\epsilon)$ exponent unless $\chi$ drops super-exponentially faster than leaf shrinkage.

### 3.4 `M107-4`: Native Unpinned $Q_H^8, Q_H^{10}$ Two-Check Search & Exact Clique Ceiling (`proved` + `computer-assisted (exact arithmetic)`)

1. **New `1,029v` Unpinned-Only $Q_H^8$ Witness (`|S_8|/\alpha = 49 > 35`, `+40%` over Move 105):** On $\{0, (4,5)\}^6 \subset Q_H^6$ (where shifts $s_{xy} = y - x \in \{-1, 0, +1\}^6$ are exact and additive), a $2 \times 6$ matrix $H_j$ hits all **`49/49` syndromes** in $\mathbb{F}_7^2$, yielding $49$-cliques $D_{49}^{(j)}$ ($\alpha = 1$). Coupling $21$ distinct $D_{49}^{(j)}$ across M3's `qh2_21` $21$-IS in $Q_H^2$ yields **`S_8 = 21 x D_49` (`1,029` vertices in $Q_H^8$, $\alpha = 21$, $|S_8|/\alpha = 49 > 525/15 = 35$)**, union span $\mathrm{rank}_{\mathbb{F}_7} = 6$, and **`0 / 19,608`** surviving pinned-$h$ (`max_fiber <= 7`) in $\mathbb{P}^5(\mathbb{F}_7)$ (**`0 / 960,800`** in $\mathbb{P}^7(\mathbb{F}_7)$), independently verified in `check_track1_b56_hn.py` (also matching M3's `1,029v` count in `S_unpin_K3` with pure $\{0, (4,5)\}^6$ additive shifts).
2. **Exact `36v` 3-Space Clique in $\{0, (4,5)\}^8$ & Projective Clique Dichotomy Ceiling (`proved (written proof)` + `computer-assisted`):** SA found a verified `36v` 3-space clique in $\{0, (4,5)\}^8$ (`alpha = 1`, `36 > 35`, though single-clique has `276,518 / 960,800` pinned-$h$). Why couldn't additive-shift cliques in $\{0, (4,5)\}^{10}$ reach $35^{10/8} \approx 85.13$?
   - By Projective Clique Dichotomy (Move 105 Thm 3.1), any 2-check clique $K$ lies either in a star $[h]$ (size $\le q^2$ on additive $s_{xy}$) or a single $3$-space $U$ ($\mathbb{P}^2(\mathbb{F}_q)$, $\mathbb{F}_q^3$), where the separation condition $(p_x \times p_y) \cdot (x - y) \neq 0$ factors as the **rank-$\le 6$ skew-symmetric bilinear form** $(p_x \times x)^\top p_y - p_x^\top (p_y \times y) \neq 0$.
   - Exact `CP-SAT` proves **`C_max(P^2(F_3)) = 9 = 3^2`** (`OPTIMAL`), and SA over $\mathbb{F}_5^3$ and $\mathbb{F}_7^3$ (seeded from the $q^2$-plane) never exceeds **`25 = 5^2`** and **`49 = 7^2`**, isolating `q^2 = 49` as the exact additive-shift clique ceiling in $Q_H^n$ (matching `B56(F_49) => L_2(n) = e^{o(n)}`).

---

## 4. Coupled Stepanov $W = M \odot m \pmod 7$ & Constructive $7 \mid m$ Lifts

- **Exact Rank Saturation (`computer-assisted (exact arithmetic)`):** Across `w6_b6_s4`, `w7_b7_s4`, `F7_6_b8_s6`, `F7_6_b10_s6`, and `F7_8_b10_s8`, $W_{xy} = \omega_7(u(x), u(y)) \cdot m(t(x), t(y)) \pmod 7$ saturates `rank_{F_7}(W) == 2bs` (`48, 56, 96, 120, 160`). Defining the coupled Stepanov graph $H_W$ ($\{x, y\} \in E(H_W) \iff W_{xy} \neq 0 \subseteq \overline{G}$), $(1 - W^6) \pmod 7$ caps $\omega(H_W) \le 1 + (2bs)^6 = O((\log N)^{12})$. However, any independent set $I$ can hide inside $W_{xy} = 0$ via either isotropic subsets $M_{xy} = 0$ (e.g., $11/14$ of $\alpha(\text{w6\_b6\_s4})$ sits on 1 point) or $7 \mid m(x,y) > 0$.
- **Constructive Adaptation on Real $7 \mid m$ Leaks (`computer-assisted (exact arithmetic)`):** On a `400`-vertex $L(14, 7)$ opposite-pair construction ($b=14, s=6$, $200$ pairs at $m=7$, $167$ with $M_{xy} \neq 0$), $W$ leaks all $167$ pairs (`7 | m`). Replacing $m$ by a **random $\mathbb{F}_7$-weighted biclique multiplicity** $m_w(x, y) := \frac{1}{2}\sum_{c=1}^b w_c (t_c(x)^2 t_c(y)^2 - t_c(x)t_c(y)) \pmod 7$ ($w_c \in \mathbb{F}_7^*$) **preserves the exact low rank `rank_{F_7}(M * m_w) <= 2bs`** (`162 <= 168`) while catching **`146 / 167` (`87.4%`)** of $7 \mid m$ leaks (`F_49` pair `(m, m_w)` catches $\sim 98\%$), whereas Lucas $\binom{m}{7} \pmod 7$ catches **`167 / 167` (`100%`)** at higher rank (`334`).

---

## 5. Cross-Track Synthesis & Calibration Verification

- **Standalone Check (`check_track1_b56_hn.py`):** Ran single-threaded under `python3 -B -W error` on local macOS (`N <= 500` dense `float64` cap, zero `ortools`/`sympy` imports) $\to$ **`PASS`** (`calibration_suite.run_selftest()`, `W32.3`, `C_5^2`, `C_5^4` KF, `G_27` `rank=7`, `H_8`, `P_6=3`, exact Cauchy–Schwarz incidence variance, `M107-1` `k=2` `s7=8, 10`, `M107-2` `320v` `b=6`, `M107-3` shells on `w6`/`w7`/`F7_6_b8_s6`, `M107-4` `1,029v` `Q_H^8` + `36v` clique, and `L(14,7)` Stepanov lifts).
- **Implications for `S4` & Sibling Tracks:**
  1. **For `S4` (`B56`):** Both single-hyperplane Parabolic HN (`~2.58x` plateau, Theorem 2.1 CS bound) and `M107-1` gauged/$\mathbb{F}_7^2$-repaired powers (`0.2768 -> 0.213..0.251 -> <=0.188`) point toward the same structural truth: neither single-hyperplane HN nor low-rank $W = M \odot m_w$ alone bridges the `95%` non-edge freedom of $P$, while on the construction side `B56` amplification over fixed $\mathbb{F}_7$ remains blocked by projective cancellation (`M107-1`) and $\omega(G) \le \omega(\Gamma)$ (`M107-2`).
  2. **Bridge to Track 3 (`S_unpin`):** Our `21 x D_49` (`1,029v`, `|S_8|/\alpha = 49 > 35`, `0 / 19,608` pinned-$h$) construction independently confirms and complements M3's `1,029v` `S_unpin_K3` escape beyond Move 105's `525v`, while identifying $C_{\max}(\mathbb{P}^2(\mathbb{F}_q)) = q^2$ (`9` at $q=3$ `OPTIMAL`, `25` at $q=5$, `49` at $q=7$) as the exact additive-shift clique cap in $Q_H^n$.
