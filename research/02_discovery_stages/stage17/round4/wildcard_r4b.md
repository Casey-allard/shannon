# Stage 17 Round 4B Targeted Mutation Dossier — MIND 4 (`wild-card-synthesizer`)
**Target:** Response to [`round4/redteam_r4.md`](file:///home/callard/shannon/research/02_discovery_stages/stage17/round4/redteam_r4.md) Assignment #3  
**CPU Verification Probes (`<7s`, `PYTHONDONTWRITEBYTECODE=1`, zero `.pyc`):**  
- [`probes/wildcard_r4b_probe.py`](file:///home/callard/shannon/research/02_discovery_stages/stage17/probes/wildcard_r4b_probe.py) (Exact 36-vertex enumeration of symmetric $\mathcal{D}_{\mathrm{opt}}(C_7^3)$, all 27 mixed Galois channels + all 56 mixed chiral-cubic master identities, exact $\bar\chi_f(H_{40})$ LP)  
- [`probes/wildcard_r4b_probe2.py`](file:///home/callard/shannon/research/02_discovery_stages/stage17/probes/wildcard_r4b_probe2.py) (Unsigned vs signed phase-optimization anatomy of the `P((0,0,3))=0` diffuse centroid; verified Stage 18 LB threshold table)

---

## Part (i): Complete Audit of the `P((3,0,0)) = 0` Surviving Face of Symmetric $\mathcal{D}_{\mathrm{opt}}(C_7^3)$ (All 27 Mixed Galois Channels + All 56 Mixed Chiral-Cubic Identities)

### 1. Exact Vertex-by-Vertex Annihilation (`0 / 36` Extreme Vertices Survive!)
On $\mathcal{Z}_{\mathrm{Lov}}(C_7^3)$, the 10 signed-permutation symmetry orbits satisfy 4 Level-1 shift equations ($h = 0, 1, 2, 3$) of **exact rank $3$** (since $L^{(1)}$ annihilates all of $Z_3$, giving linear dependence $(1, 6u_1, 12u_1^2, 8u_1^3)$). Exhaustive $\binom{10}{3} = 120$ basis enumeration (`wildcard_r4b_probe.py`) recovers **all 36 exact extreme vertices** of symmetric $\mathcal{D}_{\mathrm{opt}}(C_7^3)$ (`12` with $P((0,0,3)) > 0$, `24` with $P((0,0,3)) = 0$).

Evaluating **all 27 mixed Galois channels** $\mathbf{r} \in \{1, 2, 3\}^3$ (10 unique sorted triples, including `(1,2,2)`, `(1,2,3)`, `(1,3,3)`, `(2,2,2)`, `(2,2,3)`, `(2,3,3)`, `(3,3,3)`) AND **all 56 mixed chiral-Galois cubic master identities** (upgrading Mind 2's Thm R3.3 via our Factorization Thm 4.1 to all 6 angles $\theta_j \in \{\pm\frac{\pi}{7}, \pm\frac{3\pi}{7}, \pm\frac{5\pi}{7}\}$, sanity-checked to `3.16e-17` on $C_7^2$):
- **EVERY SINGLE ONE of the 36 extreme vertices is killed phase-free (`0 / 36` survive!):**
  - Across all 12 vertices with $P((0,0,3)) > 0$: killed by `(1,1,2)` / `(1,1,3)` / `(1,2,3)` ($\le \cos(\pi/7) = 0.90097$ on `V05`, down to `0.00000` on `V04, V08–V11`).
  - Across **all 24 vertices on the $P((0,0,3)) = 0$ face**: **100% killed phase-free**, with global maximum survival at `V18` (supported on `(0,1,3), (1,2,3), (2,2,3)`):
    $$\max_{v \in \mathrm{Ext}(\mathcal{D}_{\mathrm{opt}}^{\mathrm{sym}}(C_7^3))} \min\big(\mathrm{all27}(v),\, \mathrm{ch56}(v)\big) \;=\; \mathbf{0.86534 \;<\; 1} \quad \big(\text{V18: }(2,2,2)=0.86534,\; \text{ch56}(+1,+1,+1)=0.89036\big).$$

### 2. Exact Phase-Free Unsigned Barrier on the Diffuse Interior of the `P((0,0,3)) = 0` Face
Because $|a(\xi)| = \sqrt{P(\xi)}$ is **strictly concave** in $P$, taking the centroid $P_{\mathrm{cent}}$ of the 24-vertex $P((0,0,3)) = 0$ face (positive mass on all 9 remaining orbits) inflates the unsigned $\ell^1$ convolution norm via Jensen's inequality (`wildcard_r4b_probe2.py`):

| Channel on $P_{\mathrm{cent}}$ ($P(0,0,3)=0$) | Exact $\Delta^{(\mathbf{r})}$ | Ratio at $\xi = 0$ | Min Unsigned Ratio ($\xi \neq 0$) | Worst Active Mode $\xi$ |
|---|---:|---:|---:|---|
| **`(1, 1, 2)` (1-impurity)** | `-0.6160` | `1.00000` | **`1.00505`** | `(1, 0, 3)` |
| **`(1, 1, 3)` (1-impurity)** | `-4.4940` | `1.00000` | **`1.00505`** | `(0, 1, 3)` |
| `(1, 2, 2)` (2-impurity) | `-0.8525` | `1.27620` | `1.89549` | `(1, 1, 3)` |
| `(1, 2, 3)` (2-impurity) | `-2.3418` | `2.14721` | `2.56445` | `(0, 2, 3)` |
| `(1, 3, 3)` (2-impurity) | `+11.2078` | `1.37945` | `2.20714` | `(0, 2, 3)` |
| `(2, 2, 2)` (3-impurity) | `-0.9434` | `1.57999` | `2.55110` | `(1, 3, 1)` |
| `(2, 2, 3)` / `(2, 3, 3)` / `(3, 3, 3)` | `-1.52 / +3.69 / -43.65` | `3.69..4.81` | `3.446..9.115` | — |
| **Best of ALL 56 mixed chiral-cubic** | — | — | **`1.94821`** | `('+1','+1','+1')` |

**Two Crisp Structural Findings:**
1. **1-Impurity Optimality & Exact Unsigned Ceiling:** Adding a 2nd impurity `(2,2,1)` / `(3,2,1)` strictly *loosens* the unsigned bound (`1.005 -> 1.895 -> 2.564`) because opening a second coordinate out of $w_1^{(1)}$ expands the positive convolution support faster than $|\Delta|$ grows! Thus 1-impurity channels `(1,...,1,2)` and `(1,...,1,3)` are **strictly sharpest** (`1.00505` — missing a complete phase-free kill of all of symmetric $\mathcal{D}_{\mathrm{opt}}(C_7^3)$ by **only $0.50\%$**!), proving rigorously that **no purely unsigned (phase-free) bound from the 27 mixed Galois channels or 56 chiral-cubic master identities alone closes symmetric $\mathcal{D}_{\mathrm{opt}}(C_7^3)$!**
2. **Signed Phase & Nonnegativity Still Shatter $P_{\mathrm{cent}}$:** Freezing $|a(\xi)| = \sqrt{P_{\mathrm{cent}}(\xi)}$ and optimizing all `106` free Hermitian phases (`5` L-BFGS-B restarts in `wildcard_r4b_probe2.py`) fails catastrophically:
   - **`total_loss = 28.6681`**: `WC2_m3 / (2^d M) = 0.5795` (`rel = 76.13%`, **`+2` chiral band-gap leak = `32.97%`**!),
   - **Signed `G-LSCE/M`:** `(1,1,2) = 0.7332`, `(1,1,3) = 0.4715`, **`(2,2,2) = 26.8839`**,
   - **Strongly violates physical nonnegativity $f \ge 0$:** `min(f) = -0.4622`, `max(f) = 1.2556`.

**Unified UB Structural Takeaway (Combining Thm RT4.1 + Thm RT4.2 + Part (i)):**
- Purely **unsigned** magnitude bounds stall at `1.00505` on diffuse $P_{\mathrm{cent}}$ (above).
- Purely **signed continuous** $2^d M$-normalized box-unimodularity (`E2_torus, E3_lov`) washes out past $d = 10$ on signed Projected-Bernoulli (Thm RT4.1).
- Therefore, **any viable Stage 18 UB attack on `Sub-Theorem C1'` MUST combine physical nonnegativity $f \ge 0$ (Mind 2 Thm R3.2) + Level-1 exact non-adjacency $\langle f, T_v f \rangle = 0$ + signed chiral-Galois constraints** (both killing signed Projected-Bernoulli AND eliminating `min(f) = -0.462` on $P_{\mathrm{cent}}$!).

---

## Part (ii): Sharpest Stage 18 Multi-Hole & Imperfect-Pocket LB Specification for `WC3 v2 ≡ M3`

### 1. Why the `0`-Dominating-Fiber Audit of `SmallPowers.lean` (`33, 108, 367`) Is NOT a Barrier
Round 4's audit showed that `c7Pow3Trie (33)`, `c7Pow4Trie (108)`, and `polakSchrijver367Trie (367)` all have `0` dominating fibers — **yet at $d = 3$, `c7Pow3Trie (33)` having `0` dominating fibers did NOT prevent $\alpha((C_7^2 \setminus N[0^2]) \boxtimes C_7) = 30$ from existing**, producing an *asymmetric* $33$-packing (`30 + 3`) and certifying our 34-state primitive trellis **`rho = 3.21446795 > 33^{1/3}`**! The `0`-dominating-fiber property is simply an artifact of symmetric Korobov/Baumert uniform spread; finding dominating-fiber or multi-hole packings requires **direct asymmetric hole-punched optimization** inside $(C_7^{d-m} \setminus N[S_0]) \boxtimes C_7^m$ (using RTX 4090 `XOR+POPCOUNT mod Z/256Z` + CP-SAT).

### 2. Verified Stage 18 Exact Threshold Table (`wildcard_r4b_probe2.py`, every root verified to `< 1e-9`)
Solving $\frac{k}{\lambda^{d-m}} + \frac{N}{\lambda^d} = 1 \iff \lambda^d - k\lambda^m - N = 0$ for primitive ($\gcd(d-m, d)=1$) and multi-hole residual trellises:

| Stage 18 Target | Graph $(C_7^{d-m} \setminus N[S_0]) \boxtimes C_7^m$ | Vertex Count | Holes $k$ | Required $N$ (Equiv $N + k\alpha_m$) | Exact Certified $\rho$ | Milestone Beaten |
|---|---|---:|---:|---:|---:|---|
| **DONE (R3 Certified)** | $(C_7^2 \setminus N[0^2]) \boxtimes C_7$ | `280` | `1` | **`30` (`33`, OPT)** | **`3.21446795`** | Beats $\sqrt{10}$ & $33^{1/3}$ |
| **Tier 1A (`d=4`, prim)** | $(C_7^3 \setminus N[0^3]) \boxtimes C_7$ | `2,212` | `1` | **`>= 105`** (`108`) | **`3.22539041`** | Beats $108^{1/4} = 3.223710$ |
| **Tier 1B (`d=4`, prim)** | $(C_7^3 \setminus N[S_0]) \boxtimes C_7$ | `~2,050` | `2` | **`>= 102`** (`108`) | **`3.22709374`** | Beats $108^{1/4} = 3.223710$ |
| **Tier 1C (`d=4`)** | $H_{40} \boxtimes C_7^2$ | `1,960` | `1` | **`>= 98`** (`108`) | **`3.22678072`** | Beats $108^{1/4} = 3.223710$ |
| **Tier 2A (`d=5`, prim — TOP!)** | **$H_{40} \boxtimes C_7^3$** | **`13,720`** | **`1`** | **`>= 333`** (**`366 < 367`!**) | **`3.25895286`** | **BEATS `Wave26 = 3.2588401`!** |
| **Tier 2B (`d=5`, prim — TOP!)** | **$(C_7^3 \setminus N[0^3]) \boxtimes C_7^2$** | **`15,484`** | **`1`** | **`>= 357`** (`367`) | **`3.25896752`** | **BEATS `Wave26 = 3.2588401`!** |
| **Tier 2C (`d=5`, prim)** | $(C_7^4 \setminus N[S_0]) \boxtimes C_7$ | `~15,100` | `3` | **`>= 358`** (`367`) | **`3.25924559`** | **BEATS `Wave26 = 3.2588401`!** |
| **Tier 2D (`d=6`, $C_5$-pockets)** | $(C_7^5 \setminus N[S_{359}]) \boxtimes C_7$ | `~100–300` | `359` | **`>= 28`** (`1,105`) | **`3.25891600`** | **BEATS `Wave26`** (e.g. $4$ $C_5$-pockets!) |
| **Tier 2E (`d=6`, $22$-pocket)** | $(C_7^5 \setminus N[S_{345}]) \boxtimes C_7$ | `~400–800` | `345` | **`>= 74`** (`1,109`) | **`3.25911761`** | **BEATS `Wave26`** |

### 3. Sharpest Concrete Stage 18 Execution Recipe & Kill-Switches
1. **Priority Strike 1 (Tier 2A: $H_{40} \boxtimes C_7^3$, `13,720` verts — SMALLEST $d=5$ world-record target!):**
   - Only `13,720` vertices (smaller than $C_7^5$'s `16,807`!), runs natively on our existing RTX 4090 bit-sliced `XOR+POPCOUNT mod Z/256Z` kernel (`14.15 TOPS`) with ZERO changes except masking out the $9 \times 343$ forbidden cylinder $N[(0,0)] \times C_7^3$!
   - **Why Tier 2A is uniquely lethal:** It does **NOT** even need an optimal $367$-packing — hitting just **$N = 333$** (equivalent to $333 + 33 = 366 < 367$!) immediately yields a primitive `(2, 5)` root-pinned trellis with **`rho = 3.25895286 > Wave26 = 3.2588400662`**, certifiable in ~25 lines of Lean 4!
2. **Priority Strike 2 (Tier 2B: $(C_7^3 \setminus N[0^3]) \boxtimes C_7^2$, `15,484` verts + Tier 1A/1C $d=4$ Gate):**
   - First run a 5-minute GPU + CP-SAT gate on Tier 1A (`2,212` verts, target `105`) and Tier 1C (`1,960` verts, target `98`).
   - Then strike Tier 2B (`15,484` verts, target `357` $\implies$ `3.25896752`) and Tier 2D ($C_5$-pocket deletion on Stage 16's non-`baseR5` `forge5` $367$-crystals, target `28` on $m=8$ deleted points!).
3. **Priority Strike 3 (Tier 3 — Escaping Dominating Fibers Completely via `Thm R3.1` $\mathcal{I}(\overline{H} \boxtimes C_7 \boxtimes H)$):**
   - Our exact LP (`wildcard_r4b_probe.py`) proves the hole-punched graph $H_{40} = C_7^2 \setminus N[(0,0)]$ (`|V|=40, alpha=9`) has **exact $\bar\chi_f(H_{40}) = 10.000000$**, hence imperfection ratio:
     $$\frac{\bar\chi_f(H_{40})}{\alpha(H_{40})} \;=\; \frac{10}{9} \;=\; \mathbf{1.111111 \;>\; 1.086280} \quad (\text{clearing Mind 3's exact Wave26 floor!}).$$
   - If Tier 1/2 triggers the **No-Dominating-Fiber Kill-Switch** (`N_{3,1} <= 104` & `N_{2,2} <= 97` at $d=4$, OR `N_{2,3} <= 332` & `N_{3,2} <= 356` at $d=5$), immediately pivot to Mind 3's **fully non-resetting multi-port catalytic product** $\mathcal{I}(\overline{H} \boxtimes C_7 \boxtimes H)$ using $H \in \{H_{40}, K_1 \vee H_{40}, C_5^{\boxtimes 2}, C_7^{\boxtimes 2}\}$!
