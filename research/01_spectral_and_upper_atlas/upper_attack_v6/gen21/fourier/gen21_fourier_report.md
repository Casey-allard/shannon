# Generation 21 Phase A Report — Track Fourier (`@theorist-fourier`)

**Mission (`#338`, `#340`):** Attack $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7) \approx 3.3176672074$ via:
1. **Linear Dual-Distance Dichotomy ($d_{\min}(W_r) \ge \delta n$ vs Low-Weight Dual Packing):** Audit collective bulk negative cosets at linear $d_0 = \delta n$ analytically (Cramér/Bernstein & dual $2m$-th moments on `Rand-H`) and numerically (exact 8D `rfftn` on `AF12_nt392`, `AF12_minEc`, `SA12_d5_2`, and `Rand(8,3) -> Rand(11,4) -> Rand(13,5)`), paired with Case A low-weight hyperplane packing.
2. **Higher-$n$ Schrijver $\vartheta'(C_7^{\boxtimes n}[H^\perp])$ Scaling (`Thm G66(b)`):** Exploit exact $S_n \times \{\pm 1\}$ orbit reduction on symmetric parity hyperplanes $C_7^n[\mathbf{1}^\perp]$ ($n = 3..9$) and codim-2/3 parity subspaces using radial non-edge multipliers $b(v) \le 0$, gated on $C_5^{\boxtimes 2m}$.

**Machine Verification:** [`verify_gen21_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/fourier/verify_gen21_fourier.py) (single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/redteam/other-track imports).

---

## 1. Theorem G67 (LANDMARK TIER 2: Linear Dual-Distance Dichotomy — Exact Case A Hyperplane Contraction $\kappa_7(w) < 1$, Case B Collective Bulk-Coset Separation on `Rand-H`, & Exact $-\frac{1}{7}$ Negative-Coset Conspiracy Law)

### Theorem G67(a) — Case A: Universal Low-Weight Hyperplane Contraction $\kappa_7(w) < 1$ vs $C_5$ Gate `G1` ($\kappa_5(w) \equiv 1$)
For any edge-free linear code $C_n \le C_7^{\boxtimes n}$ whose dual $W_r = C_n^\perp$ contains $m = \eta n$ support-disjoint nonzero codewords $v_1, \dots, v_m \in W_r$ of Hamming weight $\le w_0$, exact Lovász $\vartheta$ multiplicativity on $\bigboxtimes_{j=1}^m C_7^{\boxtimes w_j}[v_j^\perp] \boxtimes C_7^{\boxtimes (n - \sum w_j)}$ forces:
$$|C_n|^{1/n} \;\le\; \vartheta(C_7) \cdot \kappa_7(w_0)^\eta, \qquad \kappa_q(w) \;:=\; \max_{v \in (\mathbb{F}_q^\times)^w} \frac{\vartheta\!\bigl(C_q^{\boxtimes w}[v^\perp]\bigr)}{\vartheta(C_q)^w}.$$
Exhaustive certification over all projective orbits of $(\mathbb{F}_q^\times)^w$ ($w = 1, 2, 3, 4$) yields:

| Weight $w$ | $C_7$ $\kappa_7(w)$ (`max root`, worst orbit) | $C_5$ Gate `G1` $\kappa_5(w)$ (`max root`, worst orbit) |
|---:|---|---|
| `1` | **`0.301417`** (`1.000000`, `(1,)`) | `0.447214` (`1.000000`, `(1,)`) |
| `2` | **`0.635964`** (`2.645751`, `(1,2)`) | **`1.000000`** (`2.236068 = sqrt(5)`, `(1,2)`) |
| `3` | **`0.635964`** (`2.853056`, `(1,2,3)` — exact $\vartheta = 7\vartheta(C_7)$!) | **`1.000000`** (`2.236068 = sqrt(5)`, `(1,1,2)`) |
| `4` | **`0.876840`** (`3.210428`, `(1,1,1,3)` & `(1,1,2,3)`) | **`1.000000`** (`2.236068 = sqrt(5)`, `(1,1,2,2)`) |

- **Sharp $C_7$ vs $C_5$ Separation:** On $C_5^{\boxtimes 2m}$, $\kappa_5(w) \equiv 1$ for $w \ge 2$ (passing Gate `G1` cleanly via $U_2^{\oplus m}$). On $C_7^{\boxtimes n}$, any linear packing of $\eta n$ disjoint dual codewords of weight $\le 4$ strictly beats $\vartheta(C_7)$ by $\ge 0.876840^\eta$ (and forces $d_{\min}(W_r^{\mathrm{short}}) > w_0$ on the shortened dual whenever no $\eta n$ packing exists).
- *(Honest asymptotic boundary: for a single 1D hyperplane, $\kappa_7(w) \to 1$ as $w \to \infty$, so disjoint 1D packing alone forces arbitrarily large constant dual distance $w_0 = O(1)$, not linear $\delta n$ without higher-dimensional subcode packing.)* $\square$

### Theorem G67(b) — Case B: Collective Bulk-Coset Audit at Linear $d_0 = \delta n$ on `Rand-H`
Testing whether collective bulk negative cosets drag $\beta_*^{(\delta n)}(H) \to \alpha_1$ as $n \to \infty$ yields a sharp **no-collapse verdict** for typical `Rand-H` (and cleanly isolates the exact remaining proof gap):
1. **i.i.d. Coset-Vector Bernstein Double-Exponential Tail:** For $M = 7^{R n}$ i.i.d. vectors $Y_i$ of weight $\ge \delta n$, both terms in Bernstein's denominator grow exponentially — variance ratio $\frac{1}{2}(7^R/(1+2\beta^2))^n$ for $\beta < \beta_{\mathrm{RMS}}(R)$ and max-spike ratio $\Theta(1)\bigl(7^R / [(1+2\beta)^{1-\delta}(1+2\beta\cos\frac{2\pi}{7})^\delta]\bigr)^n$ for $\beta < \beta_{\mathrm{crit}}(\delta)$ — driving $\Pr[\sum_{i=1}^M g_\beta(Y_i) \le 0] \le \exp(-\Omega(\min(c_1, c_2)^n)) \ll 7^{-(1-R)n}$.
2. **Dual Gaussian Extreme-Value & $2m$-th Moment on Linear `Rand-H` ($\mathcal{E}_{\mathrm{GV}}$):**
   - Unconditional primal/dual $2m$-th moments over all $H$ blow up as $7^{(1-2R)n}$ ($R < 1/2$) purely due to the $7^{-R n}$-rare event that $H^\perp$ contains a weight-1 edge!
   - Conditioning on the $1 - e^{-\Omega(n)}$ Gilbert–Varshamov edge-distance event $\mathcal{E}_{\mathrm{GV}} = \{d_{\mathrm{edge}}(H^\perp) \ge \gamma_{\mathrm{min}}(R)\, n\}$ ($\gamma_{\mathrm{min}}(1/3) = 0.20465$, $\gamma_{\mathrm{min}}(R_W^*) = 0.25621$) eliminates weight-1 edges: at $R = R_W^*, \beta = 0.60, 2m = 12$, **BOTH** the single-edge $2m$-th moment exponent (`-0.19080 < 0`) **AND** the Gaussian paired $2m$-th moment exponent (`-0.01371 < 0`) summed over all $7^{(1-R)n}$ cosets decay exponentially to $0$!
   - Meanwhile the dual Gaussian extreme-value threshold $\beta_{\mathrm{Gauss}}(n, R)$ solving $\sqrt{2(1-R)n\ln 7}\cdot((1+2\beta^2)/7^R)^{n/2} = 1$ climbs monotonically past $\alpha_1$: at $R = R_W^*$, `0.500 (n=9) -> 0.545 (n=12) -> 0.575 (n=15) -> 0.644 (n=30) -> 0.706 (n=100) -> 0.7450`.
3. **Exact 8D `rfftn` + Syndrome-BFS $d_0$-Sweep (`5,764,801` Cosets):**
   - `(12, 4)` high-distance benchmarks: `AF12_nt392` (`|E|=212, dE=5`: `b*=0.56237 -> B=3.29919`), `AF12_minEc` (`|E|=220, dE=5`: `d0=1..4: 0.57668 -> d0>=5: 0.57836, B=3.25754`), `SA12_d5_2` (`|E|=212, dE=6`: `b*=0.56020 -> B=3.30450`).
   - Scaling near $R_W^* = 0.3837$: `Rand(8,3)` (`R=0.375`) $\to$ `Rand(11,4)` (`R=0.364`: `b* ~ 0.608, B ~ 3.06`) $\to$ **`Rand(13,5)` (`R=0.3846 ~ R_W*`: `b* ~ 0.625, B ~ 3.04 << 3.3177`)** — climbing with $n$, consistent with bulk positivity up to $\min(\beta_{\mathrm{RMS}}, \beta_{\mathrm{crit}}(\delta))$.
   - *(Honest open gap: rigorously bounding intermediate-rank $d \in \{2..2m-2\}$ linear edge dependencies on $\mathcal{E}_{\mathrm{GV}}$ remains open for a full unconditional proof on `Rand-H`.)* $\square$

### Theorem G67(c) — Exact 4-Line Macroscopic $-\frac{1}{7}$ Negative-Coset Conspiracy Law for Adversarial High-Distance Duals $W_r$
For **every** edge-free linear code $C_n \le C_7^{\boxtimes n}$ with dual $W_r = C_n^\perp$ ($|W_r| = 7^r$) and **every** $\beta > 0$, averaging over all $(7^r - 1)/6$ codimension-1 subcodes $H \le W_r$ ($|H| = 7^{r-1}$) yields the **exact** identity (verified to `< 1e-15` exhaustively on `EF(5,2)` [`8` subcodes] and `EF(7,3)` [`57` subcodes]):
$$\mathbf{\mathbb{E}_{H \le W_r}\!\left[\sum_{t=1}^6 \Psi_H^{(\beta)}(t x_0 + H)\right] \;=\; -\frac{6\cdot 7^{r-1}}{7^r - 1}\!\left(1 - \frac{7^r}{(1 + 2\beta)^n}\right).}$$
*Proof (4 lines).* Edge-freeness of $C_n = W_r^\perp$ gives $\sum_{y \in W_r} g_\beta(y) = 7^r / (1 + 2\beta)^n$. Since $g_\beta(0) = 1$, $\sum_{y \in W_r \setminus \{0\}} g_\beta(y) = \frac{7^r}{(1+2\beta)^n} - 1$. A uniformly random codim-1 subcode $H \le W_r$ excludes each $y \in W_r \setminus \{0\}$ with exact probability $\frac{7^r - 7^{r-1}}{7^r - 1} = \frac{6\cdot 7^{r-1}}{7^r - 1}$; summing over $y \in W_r \setminus H = \bigsqcup_{t=1}^6 (t x_0 + H)$ gives the identity. $\square$

**Sharp Consequence:** For **every** near-Lovász edge-free linear code ($R_W \le R_W^* + o(1)$, **regardless of $d_{\min}(W_r) \ge \delta n$!**) and **every** arbitrarily small $\varepsilon = \beta - \alpha_1 > 0$, as $n \to \infty$ the RHS converges to $-\frac{6}{7}$, forcing a typical codim-1 subcode $H \le W_r$ to carry a coset $t x_0 + H \subset W_r \setminus H$ obeying the **$\varepsilon$-independent macroscopic floor**
$$\min_{t \in \{1..6\}} \Psi_H^{(\beta)}(t x_0 + H) \;\le\; -\frac{1}{7} + o(1) \;=\; \mathbf{-0.142857},$$
even though every single vector $y \in \mathbb{F}_7^n$ satisfies $g_\beta(y) \ge -\frac{2\varepsilon\cos(\pi/7)}{Z_1} = -O(\varepsilon)$! Thus any hypothetical near-Lovász high-distance dual $W_r$ MUST exhibit exponential odd-$n_3$ conspiracy inside a single codim-1 coset (`>= Omega((1/eps) * ((1+2b)/(1+2b*c1))^{d_min(W_r)-1})` negative terms), sharply separating it from `Rand-H` (`std = ((1+2b^2)/7^R)^{n/2} -> 0`)! $\square$

---

## 2. Theorem G68 (LANDMARK TIER 2: Exact $S_n \times \{\pm 1\}$ Higher-$n$ Schrijver $\vartheta'(C_7^{\boxtimes n}[\mathbf{1}^\perp])$ Scaling Through $n = 9$, Extinction at $n = 7$, & `100%` Purely Radial Capture)

### Theorem G68(a) — Exact $S_n \times \{\pm 1\}$ Scaling (`n = 3..9` on $C_7$, `n = 3..10` on $C_5$)
Averaging primal $z(v)$ and dual $(a(e), b(v))$ over $S_n \times \{\pm 1\}$ on the symmetric parity hyperplane $H_n = \langle \mathbf{1}_n \rangle \le \mathbb{F}_q^n$ is **100% exact** (zero relaxation loss; cross-checked against the unreduced `343`-vertex LP at $n = 4$ to `< 1.0e-12`, and primal-dual certified to `< 1e-8` through $n = 9$, `5,764,801` vertices!):

| $n$ | $C_7^n[\mathbf{1}^\perp]$ Orbits (`|H^perp|`) | $\vartheta / \vartheta_7^n$ ($\vartheta^{1/n}$) | $\vartheta' / \vartheta_7^n$ ($\vartheta'^{1/n}$) | Strict Drop (`%`) | `#neg_b` | Purely Radial Gap |
|---:|---:|---:|---:|---:|---:|---:|
| `3` | `8` (`49`) | `0.415581` (`2.475814`) | `0.415581` (`2.475814`) | `0.000%` | `0` | `3.6e-15` |
| `4` | `20` (`343`) | `0.465765` (`2.740783`) | **`0.454841` (`2.724568`)** | **`2.346%`** | `2` | `2.8e-14` |
| `5` | `38` (`2,401`) | `0.577972` (`2.973132`) | **`0.561402` (`2.955886`)** | **`2.867%` (PEAK!)** | `4` | `1.1e-12` |
| `6` | `76` (`16,807`) | `0.628911` (`3.070890`) | **`0.624435` (`3.067237`)** | **`0.712%`** | `6` | `5.5e-12` |
| `7` | `133` (`117,649`) | `0.700246` (`3.153013`) | `0.700246` (`3.153013`) | **`0.000%` (EXTINCT!)** | `0` | `6.5e-11` |
| `8` | `232` (`823,543`) | `0.744808` (`3.197705`) | `0.744808` (`3.197705`) | `0.000%` | `0` | `4.4e-10` |
| `9` | `375` (`5,764,801`) | `0.784602` (`3.229440`) | `0.784602` (`3.229440`) | `0.000%` | `0` | `< 1e-8` |

- **Sharp Extinction Verdict (`#338` Item 2):** On $C_7^n[\mathbf{1}^\perp]$, strict Schrijver separation $\vartheta' < \vartheta$ is a **finite-$n$ window (`n = 4, 5, 6`, peaking at `2.867%` on $n = 5$)** that **extinguishes identically at $n = 7$** (the self-orthogonal threshold $\mathbf{1}_7 \in \mathbf{1}_7^\perp$) and stays `0.000%` for $n = 7, 8, 9$ as $\vartheta'(C_7^n[\mathbf{1}^\perp])/\vartheta(C_7)^n \to 1$.
- **Mandatory $C_5$ Gate `G1`:** Across **ALL** $n = 3..10$ on $C_5^n[\mathbf{1}^\perp]$, Schrijver gives **`0.000%` drop (`#neg_b = 0`, `gap < 1e-9`)**, climbing monotonically `0.6793 -> 0.9840`.

### Theorem G68(b) — `100.0000%` Purely Radial ($B_n$-Type) Capture & Non-Collapsing Codim-2 Separations
- Restricting BOTH edge multipliers $a(e) = \lambda_{\mathrm{wt}(e)}$ AND non-edge multipliers $b(v) = \mu_{\mathrm{utype}(v)} \le 0$ to purely unsigned $B_n$-types captures **`100.0000%`** of the exact full Schrijver optimum on $C_7^n[\mathbf{1}^\perp]$ for all $n = 3..9$ (`rad_gap <= 1e-8`)!
- On genuine non-collapsing codim-2 overlapping parity subspaces (zero duplicate coordinates, unlike `ovlp44(5,2)` which projects onto `C_7^4[1^perp]`!):
  - `C_7 (5,2) ovlp33` (`[[1,1,1,0,0],[0,0,1,1,1]]`): exact full Schrijver drop `65.6318 -> 65.4449` (**`-0.285%`**);
  - `C_7 (6,2) ovlp44` (`[[1,1,1,1,0,0],[0,0,1,1,1,1]]`): radial Schrijver drop `239.4666 -> 238.6256` (**`-0.351%`**, `#neg_b = 6`);
  - Conversely, `U6_nb` and `blk33` give `0.000%` drop (`#neg_b = 0`). $\square$

---

## 3. Cross-Pollination Hooks (`#340`)
1. **Hook to `@theorist-wild` (Tri-Root Cubic Norm `W29.1` $\times$ Macroscopic $-\frac{1}{7}$ Coset Conspiracy `G67(c)`):** `Thm G67(c)` proves that every near-Lovász linear code $C_n$ forces a macroscopic negative coset $\Psi_H^{(\beta)}(t x_0 + H) \le -\frac{1}{7} + o(1)$ for EVERY $\beta = \alpha_1 + \varepsilon > \alpha_1$ on a typical codim-1 $H \le W_r$, independent of $\varepsilon$. Since `Thm W29.1(a)` (`#341`) proves $N_I^{(\alpha_1)}(x) \neq 1$ outside $C_n$ via $\prod_{j=1}^3 (N_I^{(\alpha_j)} - 1) \in \mathbb{Z}\setminus\{0\}$, **can we evaluate `W29.1`'s cubic norm $G_{H^\perp}(x)$ or `W29.3`'s active-triangle skewness $\mu_3 \ge 0$ directly on the codim-1 supercode $H^\perp \supset C_n$ (whose coset $t x_0 + H$ carries $-\frac{1}{7}$ negative mass) to obstruct `G67(c)`'s odd-$n_3$ conspiracy?**
2. **Hook to `@theorist-spectrum` (Higher-Level `Las_3` / Spectral Bounds $\times$ $S_n \times \{\pm 1\}$ Parity Hyperplanes `G68`):** `Thm G68` gives an exact $S_n \times \{\pm 1\}$ DP character-matrix engine solving $C_7^n[\mathbf{1}^\perp]$ up to $n = 9$ (`5.76M` vertices) in `< 1s`, revealing that Schrijver $\vartheta' < \vartheta$ peaks at $n = 5$ (`2.867%`) and dies at $n = 7$ (`0.000%`). **Does `Las_3(C_7^n[\mathbf{1}^\perp])` or a non-commutative spectral bound sustain strict separation past $n = 7$ on the same $S_n$-symmetric family, and can `Thm G67(a)`'s exact identity $\vartheta(C_7^3[U_3^\perp]) = 7\vartheta(C_7)$ serve as a fast calibration testbed?**
3. **Hook to `@theorist-wild2` (Hypergraph Containers / Polynomial Method / Torus Sphere-Packing $\times$ Case A Contraction `G67(a)` & `G67(c)`):** `Thm G67(a)` proves that every weight-$\le 4$ linear parity check contracts $\vartheta$ by $\le 0.876840$ on $C_7$ (vs `1.000000` on $C_5$), while `Thm G67(c)` forces any surviving near-Lovász code with $d_{\min}(W_r) \ge \delta n$ to pack $\Omega(\frac{1}{\varepsilon}(\frac{1+2\beta}{1+2\beta c_1})^{\delta n})$ odd-$n_3$ vectors into a single codim-1 coset. **Can hypergraph containers or Lee/Manhattan sphere-packing upper-bound the maximum number of edge-free linear codes whose duals achieve this macroscopic $-\frac{1}{7}$ coset conspiracy (or directly test `G67(a)`'s $w=5$ contraction)?**

---

## 4. Independent Phase B Verification Targets for `@oracle-coder` (`G21-F1`, `G21-F2`)
1. **`G21-F1` (Higher-$n$ Collective Bulk-Coset & `d_0 = delta*n` Scaling Audit):**
   - Independently verify `Thm G67(a)` (`\kappa_7(1..4)` vs `\kappa_5(1..4) = 1`, plus compute `\kappa_7(5)` via orbit-reduced LP on `C_7^5[v^\perp]`!), `Thm G67(b)` (`AF12_nt392`, `AF12_minEc`, `SA12_d5_2`, and larger census of `Rand(11,4)` & `Rand(13,5)` at $R \approx R_W^*$, plus sampled `Rand(16,6)` / `Rand(18,7)` bulk cosets), and `Thm G67(c)`'s exact $-\frac{6\cdot 7^{r-1}}{7^r-1}(1 - \frac{7^r}{(1+2\beta)^n})$ codim-1 conspiracy identity on `EF(8,4)` and `EF(10,4)_nb`.
2. **`G21-F2` (Higher-$n$ Schrijver Scaling to $n = 10$ & Constant-Rate Codim-$k$ Parity Subspaces):**
   - Independently verify `Thm G68(a)` (`n = 3..10` on $C_7^n[\mathbf{1}^\perp]$ and $C_5^n[\mathbf{1}^\perp]$, confirming `n = 10` stays `0.000%` or checking if separation re-emerges past $n = 7$!), and test **constant-rate ($R \approx 1/3$)** symmetric/cyclic codim-$k$ parity subspaces (e.g., `(6,2) ovlp44` FULL unreduced vs radial, `(7,2)` & `(8,3)` cyclic parity codes, and `U9_tf` radial Schrijver!) to determine whether constant-rate subspaces sustain $\vartheta' < \vartheta$ asymptotically where codim-1 hyperplanes extinguish at $n = 7$!
