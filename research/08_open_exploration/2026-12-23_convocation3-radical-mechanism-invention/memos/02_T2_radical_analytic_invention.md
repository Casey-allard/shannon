# Convocation 3 — Chair T2 Memo: Move 6a Bulk-Phase Transition, Radical Analytic Inventions, & Critique of Chair T1

**Date:** 2026-12-23 · **Chair:** T2 (Theoretical Mathematician — Analytic & Entropic)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Cycle24A local `3.2588407547489267`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`proved (Lean)`).  
**Excluded (zero pitches below):** `exp206`/`exp211`, `SD-KKT` on `[0.65, 0.95]`, `Class #1..all-s` `pr`, local-clique/`sum(M)` polytope LP, `R_5`-anchored `(\Sigma_7, \sep)`, small-`n` `P_6/P_7` Track W.  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.

---

## (a) First-Principles Diagnosis of Move 6a's `[u_1, 0.65]` Bulk-Phase Anomaly

Move 6a ([`move6a-s1-sd-kkt-offface`](../../2026-12-23_move6a-s1-sd-kkt-offface/README.md)) found a razor-sharp regime switch on exact tensor powers $W_s^{\otimes n} = (I + s A(C_7))^{\otimes n}$:
- `s = 0.5550 (u_1)`: `Lam_2 = 0.25115 (supp=24)`, `Lam_3 = 0.25475 (supp=49)`, **`Lam_3 / Lam_2 = 1.0143`**.
- `s = 0.6000`: `Lam_2 = 0.14990 (supp=20)`, **`Lam_3 = 0.15069 (supp=69 > 2*33!)`**, **`Lam_3 / Lam_2 = 1.0052`**.
- `s = 0.6500`: `Lam_2 = 0.11698 (supp=16)`, `Lam_3 = 0.07342 (supp=55)`, **`Lam_3 / Lam_2 = 0.6276`**.
- `s = 0.7000`: `Lam_2 = 0.05488 (supp=13, 9+K_4)`, `Lam_3 = 0.02183 (supp=37, 31+5v)`, **`Lam_3 / Lam_2 = 0.3978`**.

### Exact Free-Energy Crossing Analysis (`proved (written)` + scalar check)
1. **Why surgery (`9 + K_4`) loses at `s <= 0.65` and takes over at `s = 0.70`:** The exact surgery energy $m_2^{\mathrm{surg}}(s) = 1/(9 + 4/(1+s)^2)$ equals `0.094675` at `s=0.60` (losing to bulk `0.093257`), `0.095518` at `s=0.65` (losing to bulk `0.095243`), and matches the exact global optimum `0.096301` at `s=0.70`. On $C_7^{\boxtimes 3}$ at `s=0.60`, `supp_3 = 69 > 2 * 33` confirms the minimizer is a **genuinely delocalized bulk liquid** — **not** an `O(1)`-cluster perturbation of `I_33` — and its edge density (`0.15069`) matches $C_7^{\boxtimes 2}$ (`0.14990`) to **0.5%**.
2. **Exact linear crossing prediction for $s_c(n)$:** At $s = u_1^+$, the bulk free-energy slope is $\frac{d}{ds}\big(\frac{1}{n}\ln m_n(s)\big)\big|_{u_1^+} = \Lambda_n(u_1^+)/u_1 \approx 0.255/0.555 = 0.459$. Comparing against the rate gap $\delta_n = \ln(\vartheta_7 / \alpha_n^{1/n})$ predicts a first-order crossing at $s_c(n) \approx u_1 + \delta_n / (\Lambda(u_1^+)/u_1)$:
   - **`n = 2`** ($\delta_2 = 0.047969$): predicts **`0.6610`** (observed: **`0.65–0.70`**).
   - **`n = 3`** ($\delta_3 = 0.033759$): predicts **`0.6285`** (observed: **`0.60–0.65`**).
   - **`n -> \infty` at `C23` LB** ($\delta_\infty = 0.017890$): predicts **`0.5939`**.
3. **Critical logical equivalence (does $s_c(n) > u_1 + c$ or $s_c(n) \to u_1^+$?):**
   - **By R30-1** ($\delta_n = \int_{u_1}^1 \Lambda_n(s)\frac{ds}{s}$), **the statement "$\exists\,c > 0$ such that $s_c(n) \ge u_1 + c$ for all $n$ with bulk $\Lambda_n \ge \Lambda_0 > 0$" is *literally equivalent* to $\Theta(C_7) < \vartheta(C_7)$!**
   - Conversely, if $\Theta(C_7) = \vartheta(C_7)$, then $\delta_n \to 0$ forces $s_c(n) \to u_1^+$ (matching `C_5^{\boxtimes 2m}`, where $s_c = u_1(C_5)$ identically!). Note also that on $C_7^{\boxtimes n}$, a **finite-density gas** of disjoint `K_4`/dimer defects inside a near-code shifts $\frac{1}{n}\ln m_n^{\mathrm{gas}}(s)$ by $O(1)$ per unit density (not $O(1/n)$ like a single `O(1)` surgery!), so a first-order bulk-to-crystal transition at $s_c \approx 0.594$ is **thermodynamically consistent** with $\Theta(C_7) = 3.258841 < \vartheta(C_7)$ — **without** proving it!

---

## (b) Two Radically Fresh Analytic / Probabilistic / Statistical-Physics Mechanisms

*(Prior-art hygiene: dual lookups also explicitly rejected **Hubbard–Stratonovich Gaussian spin glass** [`stage28 Thm 3A.1`, `stage38 Thm D7-2`], **low-fugacity KP/Dob/FP/Shearer** [`Bucket 34`], **continuous Cohn–Elkies `CE_k`** [`Thm P25.2a`, `Bucket 40`], and **Ihara/Bartholdi zeta** [`cycle30`]. Neither candidate below overlaps any closed bucket or banned route.)*

---

### Mechanism 1 (`T2-C3-1`, Seam `S3/S1` / Upper `<`) — Packing-Frustrated $L_p$-Kantorovich / Voronoi Cell-Imbalance Functional on $\mathbb{T}_{3.5}^n$ (`Repair C3.2` of `Open Lemma S29-Cubical-OT`)
- **Status:** `conjecture` (explicitly unrun open repair from [`STAGE29_ADVERSARIAL_REPAIR.md`](../../../research/05_exact_theta_stages/stage29_grand_discovery/phase3_audit/STAGE29_ADVERSARIAL_REPAIR.md) §2.4).
- **Exact mathematical definition:**
  By the half-grid torus equivalence (`MATHEMATICAL_ATLAS.md` Domain I), every independent set $C \subseteq C_7^{\boxtimes n}$ of size $M$ defines a disjoint unit-cube packing $\{c + [-\frac{1}{2}, \frac{1}{2}]^n\}_{c \in C}$ on the continuous $L_\infty$-torus $\mathbb{T}_{3.5}^n = (\mathbb{R}/3.5\mathbb{Z})^n$ (mean Voronoi volume $v = 3.5^n / M$). Partition $\mathbb{T}_{3.5}^n = \bigsqcup_{c\in C} V_c$ into its exact $L_\infty$-Voronoi cells, and let $U_C := \mathbb{T}_{3.5}^n \setminus \bigsqcup_{c\in C}(c + [-\frac{1}{2}, \frac{1}{2}]^n)$ be the packing void (exact volume $3.5^n - M$). Define the **two scale-free packing-frustration invariants**:
  $$I_V(C) \;:=\; \frac{1}{M}\sum_{c\in C}\Big(\frac{\operatorname{vol}(V_c)}{v} - 1\Big)^2, \qquad \mathcal{E}_p(C) \;:=\; \frac{\mathcal{Q}_p(C)}{\mathcal{Z}_p(v)} \;=\; \frac{\frac{1}{3.5^n}\int_{\mathbb{T}_{3.5}^n}\operatorname{dist}_\infty(y, C)^p\,dy}{\frac{n}{p+n}(v^{1/n}/2)^p}.$$
  *(Why `Stage 29`'s original `S29-Cubical-OT` had the wrong sign: the Zador floor $\mathcal{Z}_p(v)^{1/p} \sim v^{1/n}/2$ decreases with packing rate $R$, while the covering ceiling $(0.75)^p$ is flat in $R$. `Repair C3.2` flips to the **correct upper-bound direction** by pitting the packing-frustrated **excess** $I_V(C)$ and $\mathcal{E}_p(C)$ — which vanish identically on exact cube tilings $C_6$ and $I_5$ (`0.0000` vs `C_7^2(10)`'s **`I_V = 0.2041`** and **`3.89×` higher $\mathcal{E}_{32}$** despite **smaller** Voronoi volume `1.1068 < 1.1180`!) — against the exact **piercing-constrained Kantorovich dual**:*
  $$\mathcal{K}_p(M, n) \;:=\; \inf_{\substack{\phi \in L^\infty(\mathbb{T}_{3.5}^n),\; \lambda \ge 0}} \left\{ \lambda + \frac{1}{M}\int_{\mathbb{T}_{3.5}^n}\big(\phi(y) - \lambda\big)_+\,dy \right\} \quad \text{coupled to } \operatorname{dist}_\infty(y, C) > \tfrac{1}{2}\text{ on } U_C,$$
  testing directly whether **odd-$3.5$ torus frustration** keeps $I_V(C)^{1/n}$ or $\mathcal{E}_p(C)^{1/n}$ bounded strictly above `1` across $C_7^{\boxtimes n}$ (`n = 2..5`)!
- **Closed Bucket(s) & Hidden Assumption(s) Broken (one sentence):**
  Breaks **Bucket 01** (unsigned nonnegative piercing $\bar\chi_f = 3.5$), **Bucket 33** (continuous rearrangement bounds Riesz/Steiner/Barthe), and **Bucket 40** (2-point continuous Cohn–Elkies `CE_k`, which Poisson-sums to Delsarte $\ge \vartheta$) by measuring the **global $L_\infty$-Voronoi cell-volume imbalance** and **$p$-moment void concentration** across the entire non-tiling odd torus $\mathbb{T}_{3.5}^n$.
- **Dual Prior-Art Citations:**
  - `atlas_query.py --search "torus"` $\to$ Buckets 33, 40 (no Voronoi imbalance dual).
  - `archive_search.py "Sinkhorn OR Schrodinger bridge OR Kantorovich OR Wasserstein OR Ollivier-Ricci" --all` $\to$ 8 hits including `stage21` (`Phi_EOT` killed by `C_19^2, C_25^2`) and **`STAGE29_ADVERSARIAL_REPAIR.md` §2.4 (`Repair C3.2` — explicitly unrun!)**.
  - `archive_search.py "Ehrhart OR Prekopa-Leindler OR Minkowski sum torus OR Blichfeldt OR Rogers" --all` $\to$ 8 hits (`discovery_v5 M3` box-Blichfeldt only; zero Voronoi imbalance scaling!).
- **Calibration Quartet Check:**
  - **`C_5` & keyed-flat `C_5^4`:** Exact **zero-frustration control** — $I_5 \subset \mathbb{T}_{2.5}^2$ gives `I_V = 0.0000` (`E_32 = 647.0`, minimum possible!). **Must also verify `C_5^4` keyed-flat (`M=25`)** — if keyed-flat `C_5^4` breaks `I_V = 0` with huge imbalance, any naive `I_V > 0` bound would falsely kill `C_5`!
  - **`W32.3` / `P_6 = 3` / `H_8 = 3.301694` / `G_27`:** Direct torus-packing diagnostic on $C_7^{\boxtimes n}$ (and `G_27` generalizes via Hamming-1 Voronoi cells: $\Theta(G_{27}) \le 7 < 9$).
- **Exact `< 60 s` Local Falsifier (`N <= 343`, `< 20 MB` RAM):**
  Compute exact half-grid $L_\infty$-Voronoi volumes (`{0, 0.5, ..., 3.0}^n`, exact integer voxel counts — zero approximation!) and $\mathcal{E}_{p}(C)$ ($p = 8, 16, 32$) on: **`I_5(5)`**, **`C_5^4` keyed-flat (`25`)** (`625` voxels), **`C_7^2(10)`** (`2,401` voxels), **`C_7^3(33)`** (`orb 0`, `orb 103`, **`orb 928` [`deg1=0`]**, `117,649`? No, half-grid is `7^n` voxels! At $n=3$, $7^3 = 343$? Wait: $\{0, 0.5, \dots, 3.0\}$ has **$7$** points per axis, so the discrete voxel grid is **$7^n$** — `n=2: 49`, `n=3: 343`, `n=4: 2,401`, `n=5: 16,807`! Every `C_7^2..C_7^5` runs in **< 10 s** and `< 5 MB` RAM on the exact $7^n$ half-grid? Wait: verify $L_\infty$-Voronoi needs midpoints at $\frac{1}{4}\mathbb{Z}$ (`14^n` for `n<=3` = `2,744` voxels) or exact MC/quasi-MC sampling with `50,000` points at `n=4,5`!).
  - **Decisive fork:**
    - If **`C_5^4` keyed-flat** already has `I_V` comparable to `C_7^4(108)`, OR if `I_V(C_7^n)` / `log(E_32(C_7^n))/n` decays steadily from $n=2 \to 3 \to 4 \to 5$, **permanently close `Open Lemma S29-Cubical-OT` (`Repair C3.2`)**!
    - If `I_V(C_7^n)` stays strictly bounded away from $0$ (and strictly above `C_5^4` keyed-flat) while `log(E_p)/n` grows across $n = 2..5$, escalate to derive the explicit **packing-frustrated `L_p`-Kantorovich dual certificate**!

---

### Mechanism 2 (`T2-C3-2`, Seam `S4/S1` — Radical Stat-Phys / Close-Packing Rigidity) — Jammed `deg1 = 0` Extremal Phase (`orb 928`) & Reversed Close-Packing Polynomial $W_n(w)$ Multi-Tier Defect Thermodynamics
- **Status:** `conjecture` (unexplored extreme discovered directly in Move 6a's 1,016-orbit audit + `Stage 37` `27+3+3` satellite-band Vector C).
- **Exact mathematical definition:**
  Move 6a's exhaustive audit of all `1,016` `Aut(C_7^3)`-orbits of optimal `I_33` codes uncovered an extreme **1-swap-jammed phase**: `1,014 / 1,016` orbits have `deg1 > 0` (`med = 5.0, max = 9`, admitting neutral monomer flips that killed Pirogov–Sinai in Bucket 34!), whereas **`orb 928`** (and one sibling) has **`deg1 = 0` and `deg2 = 128`** (absolute max!).
  Couple this extremal class directly to the **exact reversed close-packing polynomial** (Vieta exact on $Z_n(z) = \sum_{k=0}^{\alpha_n} i_k z^k = \prod_{j=1}^{\alpha_n}(1 + z/r_j)$):
  $$W_n(w) \;:=\; w^{\alpha_n} Z_n(1/w) \;=\; \sum_{d=0}^{\alpha_n} i_{\alpha_n - d}\, w^d \;=\; i_{\alpha_n}\prod_{j=1}^{\alpha_n}(1 + r_j w), \qquad \frac{i_{\alpha_n - 1}}{i_{\alpha_n}} = \sum_{j=1}^{\alpha_n} r_j \ge \alpha_n.$$
  Specifically, measure the **exact ground-state defect-gas partition hierarchy** at $d = 0, 1, 2$ defects:
  1. **1-swap neutrality vs. jamming:** Partition $\mathcal{I}_{\max}(C_7^{\boxtimes n})$ by exact `deg1(I)` into fluid (`deg1 > 0`, neutral-flip connected) vs. **jammed/frozen** (`deg1 = 0`, every exterior vertex is doubly-pinned by $I$!).
  2. **2-defect supermultiplicative entropy (`deg2` vs. `27 + 3 + 3` satellite band):** On `I_33`, `Stage 37` (`P2_2_WILSON_LOOP_WHOLECUBE_AND_LEEYANG.md` §4.3) proved $Z_3(z)$ splits into **`27` gas roots + `3` + `3` high-fugacity satellite roots** ($|z| \sim 10^1..4633$). Test whether `deg1 = 0` jammed codes (`orb 928`) anchor a **distinct low-temperature / zero-neutral-flip thermodynamic phase** — both in **exact `W_{u_1}` energy** (`m_3(s)` vs `deg1 = 5` orbits!) and as **seeds for higher-$d$ (`d=4, 5, 6`) non-periodic jammed packings** (where `deg1 = 0` removes the exact neutral-flip instability that destroyed Pirogov–Sinai in Bucket 34!).
- **Closed Bucket(s) & Hidden Assumption(s) Broken (one sentence):**
  Breaks **Bucket 34**'s **low-fugacity / uniqueness** and **neutral-flip** assumptions (`KP/Dob/FP/Shearer` need $\lambda < 3^{-d}$, blind to `27+3+3` satellites; Pirogov–Sinai died on `5^d - 3^d` neutral flips, which **vanish** on `deg1 = 0` jammed cores!) and **Bucket 28** (uses reversed $W_n(w)$ defect-gas coefficients $i_{\alpha_n - d}/i_{\alpha_n}$ and `deg1 = 0` rigidity rather than real-rooted lower bounds on $Z_n$).
- **Dual Prior-Art Citations:**
  - `atlas_query.py --search "cluster"` $\to$ Buckets 28, 34 (explicitly names *"zero-temperature or non-perturbative method not relying on finite-order Mayer coefficients or uniqueness"* as the escape condition!).
  - `archive_search.py "close-packing OR monomer-dimer OR W_n(w) OR satellite band" --all` $\to$ 8 hits (`Stage 37 P2_2` Vector C & `Stage 38 D7` — flagged as open!).
  - `archive_search.py "928 AND deg1 OR I_33 deg1" --all` $\to$ only Move 6a (`0` prior analysis of `orb 928` as a jammed `deg1=0` thermodynamic/Pirogov–Sinai class!).
- **Calibration Quartet Check:**
  - **`C_5` & keyed-flat `C_5^4`:** Exact **zero-satellite control** — `C_5^{\boxtimes 2}` (`M=5`) has `deg1 = 0` (every exterior vertex has 2 neighbors in $I_5$!) and **zero** satellite roots (`Z_2(z) = 1 + 25z + ...`), whereas `C_7^3` splits `27 + 3 + 3`! Compare `orb 928`'s exact `m_3(s)` / `R_lin_avg` / `I_V` directly against `I_5(5)` and keyed-flat `C_5^4(25)`!
  - **`W32.3` / `P_6 = 3` / `H_8 = 3.301694` / `G_27`:** Check `deg1` and `1`-swap connectivity on `G_27` ($\alpha = 6 < 9$) and `Q_H^2` ($\alpha = 21$).
- **Exact `< 60 s` Local Falsifier (`N <= 343`, `< 15 MB` RAM):**
  1. **Characterize both `deg1 = 0` `I_33` orbits** (`orb 928` + the 2nd orbit from Move 6a!) vs. `orb 0`, `orb 103`, and `max-deg1 = 9`: exact `Aut`-stabilizer size, `H_8`/`Q_H` overlap, `m_3(s)` at `s = u_1, 0.60, 0.65, 0.70, 0.90`, `R_lin_avg`, `I_V`, and **whether `orb 928` is a `0`-defect ground state** of the 1-swap graph (isolated component!).
  2. **High-$d$ jammed-core test (`I_108`, `I_367`, `< 30 s`):** Check the `deg1` count and `2`-swap graph connectivity of `I_108` (`d=4`) and `I_367` (`d=5`) (plus `I_5^2` / `C_5^4` keyed-flat!). If `deg1 = 0` exists in `d=4, 5` (forming a disconnected frozen cluster!), test whether **a `deg1 = 0` core in `d=3` (`orb 928`)** admits **strictly better** `d=6` (`3+3`) cavity/doubling packing than `orb 0` / `orb 103` — OR if `deg1 = 0` disappears / stays isolated with worse packing, close cleanly! *(Honest epistemic note: `T2-C3-2` is a diagnostic phase-structure & lower-bound rigidity engine, NOT yet a proved upper bound on $\Theta(C_7)$.)*

---

## (c) Ruthless Technical Critique of Chair T1's Proposals (`T1-C3-U` and `T1-C3-L`)

### Critique 1 — `T1-C3-U` ($\mathbb{Z}_{\ge 0}[u_1]$ Non-Saturation `h_I(x) != 1` & 3-Conjugate Dichotomy)

**Core theorem verified (`proved (written)`), asymptotic upper bound KILLED by 3 exact analytic traps:**

1. **The algebraic theorem itself IS 100% TRUE (`proved (written)` + verified to `k = 10`):**
   - $A_{k+1} = -C_k,\; B_{k+1} = A_k + C_k,\; C_{k+1} = B_k + 2C_k$ matches $u_1^k$ to machine precision for all `k = 0..10` (`k=3: (-1,1,2)`, `k=4: (-2,1,5)`, `k=5: (-5,3,11)`, `k=8: (-56,31,126)`).
   - $A_k \le -1$, $B_k \ge \frac{1}{2}|A_k|$, $C_k \ge 2|A_k|$ for all $k \ge 3$ is exact. Thus $\ell_1(x) \le 0 < 1 = \ell_1(1)$ proves **$h_I(x) \neq 1$ identically for ALL $n \ge 1, I \subseteq C_7^{\boxtimes n}, x \notin I$** (while $C_5$ has $A_2 = +1$, $h_{I_5} \equiv 1$).
   - $\delta_{\le 2} = \min_{c_1, c_2 \ge 0} |c_1 u_1 + c_2 u_1^2 - 1| = 1 - 3u_1^2 = 0.076064415$ attained at $(c_1, c_2) = (0, 3)$ is exact.
   - Roots $1/(2\cos(k\pi/7))$ for $k = 1, 3, 5$ are indeed $u_1 = 0.554958$, $u_2 = 2.246980$, $u_3 = -0.801938$ (residuals $\le 2.2\times 10^{-16}$).

2. **Trap 1 — `S_{\le 2}(I)` vanishes *doubly exponentially* as $n \to \infty$ (`CRITICAL`):**
   For any independent set $I \subseteq C_7^{\boxtimes n}$ of rate $\approx 3.25884$, the total number of codewords in $\bigcup_{k=3}^n S_k(x)$ has expectation
   $$\sum_{k=3}^n \binom{n}{k} 2^k \frac{|I|}{7^n} \;\approx\; \left(\frac{3 \cdot 3.25884}{7}\right)^n \;=\; \mathbf{1.396646^n \to \infty}.$$
   Therefore $\Pr\big(x \in S_{\le 2}(I)\big) \approx \exp(-1.3966^n) \to 0$ doubly exponentially! Chair T1's variance floor $\delta_{\le 2}^2 |S_{\le 2}(I)| / 7^n$ collapses to **zero doubly exponentially** unless an independent theorem forces macroscopic $|S_{\le 2}|$ (which is absurd for high-rate packings!).

3. **Trap 2 — Exact geometric-series Liouville collapse (`Thm S42`, `proved (written)`):**
   Because $(1 - u_1)(1 - u_1^2) = 1 - u_1 - u_1^2 + u_1^3 = u_1^2$ identically:
   $$\sum_{m=1}^{\infty} u_1^{2m} \;=\; \frac{u_1^2}{1 - u_1^2} \;=\; 1 - u_1 \implies h_I(x) = u_1 + u_1^2 + \sum_{m=2}^{M} u_1^{2m} = 1 - 1.445042 \cdot 0.307979^{M+1}!$$
   At $M = 12$, $|h_I(x) - 1| = 3.241\times 10^{-7}$ using **only `c_k in {0, 1}`**! Thus `S_{\ge 3}(I)` can approach `1` to accuracy $O(u_1^n) = O(0.555^n)$ with zero violation of `ell_1 <= 0`, `ell_2 >= 0.5|ell_1|`, `ell_3 >= 2|ell_1|`!

4. **Trap 3 — Bucket 50 / `W_{u_2}` conjugate blow-up:**
   Any attempt to upgrade `h_I(x) - 1 \neq 0` to a quantitative gap via $|N_{\mathbb{Q}(u_1)/\mathbb{Q}}(h_I(x) - 1)| \ge 1$ collapses identically into **Bucket 50** (`0.240461^d`), because $u_2 = 2.246980 > 2$ makes $h_2(x) = (W_{u_2}^{\otimes n} \mathbf{1}_I)(x) \ge \sum c_k u_2^k$ blow up exponentially!

**Verdict on `T1-C3-U`:** **Beautiful exact theorem, NOT a viable asymptotic upper bound.** Run **only** Part 1's `< 5 s` exact $(\ell_1, \ell_2, \ell_3)$ census on `I_3..I_367` if desired as a cheap diagnostic (expect `|S_{\le 2}|/|I^c|` and `min |h_I - 1|` to collapse rapidly with $n$); do **not** expect Part 2's disjunctive LP to beat $\vartheta$ past $n=2, 3$.

---

### Critique 2 — `T1-C3-L` (Growing-Alphabet Bidirectional Twisted-Shear Doubling on $(\mathbb{R}/3.5\mathbb{Z})^{2n}$)

**Verdict: `GENUINELY UNOBSTRUCTED, WORTH THE < 30 s LOCAL TEST — WITH 2 SHARP CAVEATS`.**

1. **Gap-`1.0` arithmetic catch (T1 overstated shift safety):** For period-3 shifts $\delta \in \{0, \pm 1/6\}$, $\max|s_n(v_1) - s_n(v_2)| = 1/3 = 0.3333$. This preserves gap-`1.5` coordinates (`1.5 - 1/3 = 1.1667 >= 1.0`), **but turns gap-`1.0` coordinates into `0.6667 < 1.0` (CONFLICT)** unless the paired coordinate in the other $n$-block already has gap $\ge 1.0$! So `s_n` and `\Phi_n` must be jointly constrained on every gap-`1.0` $\times$ gap-`1.0` pair.
2. **Half-grid rounding caveat (`M_torus(d) = alpha(C_7^d)`):** By Domain I, **every** valid continuous packing of size $M$ in $(\mathbb{R}/3.5\mathbb{Z})^{2n}$ rounds to a discrete independent set of size $M$ in $C_7^{\boxtimes 2n}$. Therefore, period-3 shifts $\pm 1/6$ **cannot** unlock a higher maximum size than discrete half-grid shifts — they can only act as a **continuous symmetry-breaking search / parity-breaking parameterization** escaping `Stage 36 Thm T36-2.4`'s period-2 zero-cavity trap!
3. **Recursion caveat (not just an arbitrary $|C_n|$-lookup table):** `T1-C3-L` genuinely escapes `Stage 20 D2.1`, `Stage 36 T36-2.4`, `psiC Thm C`, and `Stage 38 D3`, **and** passes the `C_5` control (`<= 25`). However, without an explicit **recursive rule** mapping `(s_n, \Phi_n) \mapsto (s_{2n}, \Phi_{2n})`, optimizing over $|C_n| \approx 3.26^n$ arbitrary shifts is just high-dimensional code search in $2n$ dimensions. **Keep the `< 30 s` `n=2->4` (`I_10`) and `n=3->6` (`I_33`) probe tight:** promote **only** if $\gamma_n$ stays strong *and* a constructive recursive rule survives!

---

## Summary Table for Chairs T3 & T4

| Mechanism | Seam | Closed Wall(s) Broken | Verdict / Status | `< 60 s` Decisive Local Test |
|---|---|---|---|---|
| **`T2-C3-1`** | `S3/S1` (Upper `<`) | Buckets 01, 33, 40 (`Repair C3.2` of `S29-Cubical-OT` — global Voronoi imbalance `I_V` & void $\mathcal{E}_p$) | `conjecture` | Exact half-grid `I_V` & $\mathcal{E}_{8,16,32}$ on `I_5`, **`C_5^4` keyed-flat**, `C_7^{2..5}` (incl. `orb 928`) |
| **`T2-C3-2`** | `S4/S1` (Stat-Phys) | Buckets 28, 34 (zero-neutral-flip `deg1=0` jammed phase + `W_n(w)` `27+3+3` satellite band) | `conjecture` (diagnostic / rigidity) | Characterize both `deg1=0` `I_33` orbits (`orb 928`) vs `deg1=5,9` + `deg1` check on `I_108, I_367, C_5^4` |
| **`T1-C3-U`** | `S3` (Upper `<`) | `h_I(x) != 1` exact (`C_5`-breaking!), escapes `G37/S43` | **Core thm `proved`; UB killed by 3 traps** (`S_{\le 2} \sim e^{-1.397^n}`, geometric-series Liouville `0.308^M`, Bucket 50) | Optional `< 5 s` Part 1 census only; expect rapid collapse |
| **`T1-C3-L`** | `S4` (Lower / `=`) | `NonPerronBarrier`, `D2.1`, `T36-2.4` (period-2), `psiC`, `D3` | **Alive (2 caveats: gap-`1.0` conflicts & rounding equivalence)** | `C_5 <= 25`; `I_10 (n=2->4)` & `I_33 (n=3->6)` period-3 vs half-grid $\gamma_n$ |
