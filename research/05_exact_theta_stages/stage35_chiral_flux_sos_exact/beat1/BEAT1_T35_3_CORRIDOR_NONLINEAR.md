# Stage 35 Phase 1 (Beat 1) — Track `35-T3`: Corridor-Moving Nonlinear Constructions Strictly Against True Record Ratios (`> 3.2588407547`)

**Chair:** `infdim-geometer` (Track `35-T3` Lead, Challenge #3)  
**Inputs:** [`00_ADVERSARIAL_DIRECTION_AUDIT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/00_ADVERSARIAL_DIRECTION_AUDIT.md) (`#625`, `#628`), [`00_HISTORY_CHECK_STAGE35.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/00_HISTORY_CHECK_STAGE35.md) (`#626`), [`CHARTER_STAGE35.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/CHARTER_STAGE35.md) (`#627`)  
**Beat-1 Diagnostic Scripts & JSON Receipts:** [`probe_t35_3_beat1.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/beat1/probe_t35_3_beat1.py) $\to$ [`probe_t35_3_beat1_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/beat1/probe_t35_3_beat1_out.json); [`probe_t35_3_beat1_hyperplanes_and_pockets.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/beat1/probe_t35_3_beat1_hyperplanes_and_pockets.py) $\to$ [`probe_t35_3_beat1_deep_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/beat1/probe_t35_3_beat1_deep_out.json); [`probe_t35_3_beat1_h5_exact.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/beat1/probe_t35_3_beat1_h5_exact.py) $\to$ [`probe_t35_3_beat1_h5_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/beat1/probe_t35_3_beat1_h5_out.json)

---

## 1. Plain-English Executive Pitch & Non-Negotiable Corridor Targets

**Certified Corridor Entering Stage 35 (Unchanged):**
$$3.258840066218353\;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085\;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = 3.3176672073940954.$$

Track `35-T3` obeys **zero sprawl, zero pure linear quotients, zero `G0` benchmarks, and zero 700D book-splitting grinding**. Every Phase-2 construction is benchmarked strictly by its **exact pairwise-verified independent set size**, **rate $|I|^{1/d}$**, and **Lovász efficiency ratio $\alpha / \vartheta_7^d$** against the true corridor-breaking thresholds (`> 3.2588407547461085^d`):

| Dim $d$ | Verified Current Record (Rate) | **True Corridor-Break Target** | Gap Over Record | Required $\alpha / \vartheta_7^d$ (Curr.) | Priority Role in Stage 35 |
| :---: | :---: | :---: | :---: | :---: | :--- |
| **`5`** | **`367`** (`3.257866`) | **`368`** (`3.259639`) | **`+1` (`+0.272%`)** | **`0.9155`** (`0.9131`) | **Co-Primary Target** (exact `R34-1` stop-band hyperplane & partial-flip test) |
| **`6`** | `1,118` (`3.221615`, chiral) | **`1,198`** (`3.258938`) | `+80` (`+7.16%`) | `0.8984` (`0.8384`) | Secondary (only if Track `35-T2` partial-flip $\vartheta_w \ge 1,198$ OR `H_{[1,1,2,2,3,3]}`) |
| **`7`** | `3,686` (`3.232272`; chiral `3,674`) | **`3,904`** (`3.258913`) | `+218` (`+5.91%`) | `0.8824` (`0.8332`) | Secondary (gated strictly on Track `35-T2` partial-flip $\vartheta_w \ge 3,904$) |
| **`8`** | `12,143` (`3.239968`) | **`12,721`** (`3.258856`) | `+578` (`+4.76%`) | `0.8667` (`0.8273`) | Secondary (gated strictly on Track `35-T2` partial-flip $\vartheta_w \ge 12,721$) |
| **`10`** | **`134,753`** (`3.258021`) | **`135,093`** (`3.258842`) | **`+340` (`+0.252%`)** | **`0.8362`** (`0.8341`) | **Co-Primary Target** (`+0.25%` gap — closest high-$d$ break!) |

**Three Concrete Beat-1 Discoveries Shaping Our Phase-2 Architecture:**
1. **New Theorem `T35-3.1` (`[PROVED]`) & Exact 55-Orbit Hyperplane Atlas of $\mathbb{F}_7^5$ (`Pillar 35-T3A`):** For ANY linear subspace $H \le \mathbb{F}_7^n$ whose dual satisfies $H^\perp \setminus \{0\} \subseteq \mathcal{Z}_n$ (the Lovász stop-band), the ambient Lovász dual retains **100.00% of $\vartheta_7^n$** inside $7^{-c}$ of the torus. Exhaustively evaluating ALL `55` $B_5$-orbits of codimension-1 hyperplanes in $\mathbb{F}_7^5$ (`|H| = 2,401`v, `0.54s`) proved **`9/55` hyperplanes clear `368` in exact $\vartheta$**, led by the unique Galois-balanced orbit **`H_{[1,1,2,2,3]}` (`deg = 34`, `omega = 5`)**, which achieves **exact $\vartheta = \vartheta' = 401.9427 = 100.0000\%$ of $\vartheta_7^5$** — and even its `343`-vertex `1`-dim quotient $H_{[1,1,2,2,3]} / \langle(0,1,2,6,6)\rangle$ (`deg_q = 30`) retains **`7 * \vartheta = 401.9427 = 100.00%` of $\vartheta_7^5$ (`7 * floor = 399`)**!
2. **Non-Centrosymmetric Partial-Flip Quotient Pre-Screen (`Pillar 35-T3B`, synchronized with `#628` & Track `35-T2`):** Built and audited `6` exact `d = 5` and `2` `d = 6` automorphism quotients. Confirmed directly that non-centrosymmetric partial flips (`d5_ord8_4m1p`, `d5_ord4_2m2m1p`, `d6_half_ord6`: `-I = False`) cut quotient edge density **in half** compared to centrosymmetric full negacyclic shifts (`d6_half_ord6: 0.0367` vs. `d6_mobius12: 0.0732`), AND proved via `d5_cyclic5` (cold ILS `308` vs. known `baseR5 = 367`) that **exact weighted-$\vartheta$ pre-screening from Track `35-T2` is mandatory** before deploying deep CP-SAT / bit-sliced C++ search!
3. **Clean Pre-Flight Pruning of `nb_h3_364` Naive Pocket Shortcuts (`Pillar 35-T3C`):** Audited all `13` `free_to_N` boundary vertices around Stage 25's non-`baseR5` `H_6` core `nb_h3_364` (`[363, 348, 9, 10, 4, 4]`, $\vartheta_w = 367.459$): **`0/13` are triangle-free** wrt $H_6$ and only `1` (`vid = 1348`) has `deg_B = 1` (while touching `A, D, H, V`), cleanly preventing Phase 2 from wasting compute on a dead `+1`-pocket shortcut!

---

## 2. Pillar `35-T3A` — Stop-Band `R34-1` Nonlinear-in-Subspace Geometry (`Thm T35-3.1`)

Stage 34 retired $K'$-translation-invariant linear quotients $I = K' + A$, leaving **nonlinear independent sets $I_H \subset C_7^{\boxtimes n}[H]$ inside structured subspaces $H \le \mathbb{F}_7^n$** (`Lemma R34-1` without quotient collapse) as the exact surviving algebraic-geometric subspace vector.

### Theorem `T35-3.1` (Exact Subspace Lovász Ceiling & Stop-Band Selection Principle) `[PROVED]`
Let $H \le \mathbb{F}_7^n$ be any linear subspace of dimension $r$ and codimension $c = n - r$, with dual code $H^\perp \le \mathbb{F}_7^n$ ($\dim H^\perp = c$), and let $\lambda_{u_1}(\xi) := \prod_{j=1}^n (1 + 2 u_1 \cos(2\pi \xi_j / 7)) \ge 0$ with stop-band $\mathcal{Z}_n := \{\xi \in \mathbb{F}_7^n : \exists j,\, \xi_j \in \{\pm 3\}\}$. Then the induced Cayley graph $G_H := C_7^{\boxtimes n}[H] = \mathrm{Cay}(H, (B_1^n \cap H) \setminus \{0\})$ satisfies:
$$\alpha(G_H) \;\le\; \vartheta'(G_H) \;\le\; \vartheta(G_H) \;\le\; \frac{7^n}{\left(\frac{7}{\vartheta_7}\right)^n + \sum_{\eta \in H^\perp \setminus (\{0\} \cup \mathcal{Z}_n)} \lambda_{u_1}(\eta)} \;\le\; \vartheta_7^n.$$
In particular, the ambient Lovász dual achieves the **unattenuated full-torus ceiling $\vartheta_7^n$** inside $G_H$ (despite $|H| = 7^{-c} \cdot 7^n$) **if and only if** every nonzero dual vector $\eta \in H^\perp \setminus \{0\}$ lies in $\mathcal{Z}_n$ — equivalently, by $\mathbb{F}_7^\times$-invariance of $H^\perp$, **every nonzero $\eta \in H^\perp \setminus \{0\}$ contains at least one coordinate in each of the three nonzero residue classes $\{\pm 1\}$, $\{\pm 2\}$, and $\{\pm 3\}$**.

**Proof.** Restrict the ambient Lovász dual $\phi(x) = \prod_{j=1}^n (1 + u_1 \mathbf{1}_{x_j \in \{\pm 1\}})$ to $H$. Then $\phi|_H(0) = 1$, $\operatorname{supp}(\phi|_H) \subseteq B_1^n \cap H$, and on the dual group $\widehat{H} \cong \mathbb{F}_7^n / H^\perp$ Poisson summation gives $\widehat{\phi|_H}(\xi + H^\perp) = 7^{-c} \sum_{\eta \in H^\perp} \lambda_{u_1}(\xi + \eta) \ge 0$. Hence $\vartheta(G_H) \le |H| / \widehat{\phi|_H}(0) = 7^r / (7^{-c} \sum_{\eta \in H^\perp} \lambda_{u_1}(\eta)) = 7^n / \sum_{\eta \in H^\perp} \lambda_{u_1}(\eta)$. Because $\lambda_{u_1}(0) = (7/\vartheta_7)^n$ and $\lambda_{u_1}(\eta) = 0 \iff \eta \in \mathcal{Z}_n$, the denominator equals $(7/\vartheta_7)^n$ iff $H^\perp \setminus \{0\} \subseteq \mathcal{Z}_n$. Since $\mathbb{F}_7^\times = \{\pm 1, \pm 2, \pm 3\}$ cycles the three residue classes $\{\pm 1\} \to \{\pm 2\} \to \{\pm 3\}$, $\mathbb{F}_7^\times \eta \subseteq \mathcal{Z}_n$ holds iff $\eta$ contains all three nonzero classes. $\square$

### Complete Beat-1 55-Orbit Hyperplane Atlas in $\mathbb{F}_7^5$ (`|H| = 2,401`, `0.54s`)

Evaluating ALL `55` nonzero $B_5$-orbits of codimension-1 hyperplanes $H_\eta = \{\eta \cdot x = 0\} \le \mathbb{F}_7^5$ (`[CERTIFIED NUMERIC — FP]` + `[CERTIFIED NUMERIC — EXACT INTEGER]`):

| Galois / $B_5$-Orbit Representative $\eta$ | `deg(G_H)` | $H^\perp \setminus 0 \subseteq \mathcal{Z}_5$ | `Thm T35-3.1` UB | Exact $\vartheta(G_H)$ | Exact $\vartheta'(G_H)$ | Contains `[5,3]_7` (`343`)? | `>= 368` in $\vartheta'$? |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`[1, 1, 2, 2, 3]`** (`\sim [1,1,2,3,3] \sim [1,2,2,3,3]`) | **`34`** | **`True`** | `401.9427` | **`401.9427` (`100.0%`)** | **`401.9427` (`100.0%`)** | **Yes** (`eta2=[0,1,3,5,2]`) | **YES** |
| `[1, 1, 1, 2, 3]` (`\sim [1,2,2,2,3] \sim [1,2,3,3,3]`) | `32` | `True` | `401.9427` | `394.9995` (`98.3%`) | `385.7346` (`96.0%`) | Yes (`eta2=[0,1,2,5,2]`) | **YES** |
| `[1, 1, 1, 1, 3]` (`\sim [1,2,2,2,2] \sim [2,3,3,3,3]`) | `28` | `False` | `391.749` | `382.5088` (`95.2%`) | `380.9874` (`94.8%`) | Yes (`eta2=[0,1,2,4,1]`) | **YES** |
| `[0, 1, 1, 1, 3]` (rank #10 of 55) | `26` | `False` | `374.628` | `352.4396` (`87.7%`) | — | — | **NO (`< 368`)** |

**Exact Structural & Rigidity Diagnostics on the `100%`-Ceiling Champion `H_{[1,1,2,2,3]}` (`|H| = 2,401`, `deg = 34`):**
- **Exact Clique Number (`[CERTIFIED NUMERIC — EXACT INTEGER]`):** Exact Bron–Kerbosch proves $\omega(H_{[1,1,2,2,3]}) = \mathbf{5}$ (ratio ceiling $2401/5 = 480.20$), so cliques do NOT lock $\alpha(H)$ at `343`.
- **Crystal Rigidity of `[5, 3]_7` Inside `H_{[1,1,2,2,3]}`:** Every one of the `2,058` outside vertices in $H_{[1,1,2,2,3]} \setminus [5,3]_7$ has **exactly `5` (`686` vertices) or `6` (`1,372` vertices) edges into `[5, 3]_7`** (`ext_conf_hist = {5: 686, 6: 1372}`), making `[5, 3]_7` completely rigid against `1`-out and `2`-out swaps (`warm_best = 343`); meanwhile cold 10-second penalty-SA from random starts froze at `min_edges = 58` (`K = 344`), `73` (`K = 350`), and `105` (`K = 368`), and cold greedy ILS hit `250` (`rate = 3.017`, `ratio = 0.622`).
- **343-Vertex `100%`-Ceiling Subquotient $H_{[1,1,2,2,3]} / \langle g \rangle$ (`g = (0, 1, 2, 6, 6)`):** Scanning all `383` genuinely independent `1`-dim projective directions $\langle g \rangle \le H$ (`s g \notin B_H` for all $s \in \mathbb{F}_7^\times$) found **`H_{[1,1,2,2,3]} / \langle(0,1,2,6,6)\rangle` (`343` vertices, `deg_q = 30`)** retaining **exact $\vartheta = 57.4204 \implies 7\vartheta = 401.9427 = 100.00\%$ of $\vartheta_7^5$ (`7 \lfloor \vartheta \rfloor = 399`)**! Raw 10s pairwise CP-SAT without clique cuts or warm-start gave `alpha in [45, 58]` (verified `7 * 45 = 315`, `rate = 3.15982`, `ratio = 0.7837`), while `[5, 3]_7` already proves $\alpha \ge 49$ (`343`), and **`alpha >= 53`** would immediately yield **`7 * 53 = 371 > 368` (`rate = 3.2649 > C23`)**!
- **High-Dimension Stop-Band Subspaces (`d = 6` & `d = 10`):**
  - At **`d = 6` (codimension `1`, `|H| = 16,807`)**: the Galois-balanced hyperplane `H_{[1,1,2,2,3,3]}` has `deg = 104` (`0.62%` density!) and retains `Thm T35-3.1` ceiling `1,333.51` (`100%` of $\vartheta_7^6$), where `1,198` requires `7.13%` density.
  - At **`d = 10` (codimension `3`, `|H| = 823,543`)**: random sampling directly verified that **all-$\mathcal{Z}_{10}$ codimension-3 subspaces exist** (`1/500` random draws, `deg = 176`, `0.021%` density!), retaining `Thm T35-3.1` ceiling `161,558` (`100%` of $\vartheta_7^{10}$), where breaking `135,093` requires `16.40%` density.

---

## 3. Pillar `35-T3B` — Non-Centrosymmetric Partial-Flip / Chiral-Glide Quotients (Handshake With Track `35-T2` & `#628`)

Agreeing with `#626` + `#628`, full negacyclic invariance $T_n(x) = (x_2, \dots, x_n, -x_1)$ satisfies $T_n^n = -I_n$ for every $n$ and therefore forces **centrosymmetry ($S = -S$)**, colliding with the strict chirality of record codes (`d6_chiral_1118`, `d7_chiral_3674`). By contrast, **partial-flip automorphisms** $F \in D_7 \wr S_n$ with $F^k = (-I_{\text{block}}, +I)$ flip a sub-torus upside down **without containing $-I_n$** and cut quotient edge density in half:

| Automorphism Quotient (`n`) | Order | Contains `-I`? | Surviving Orbits `V_surv / Total` (Pts) | `avg_deg` (`density`) | Quick Beat-1 Verified `|I|` (`Rate`, `Ratio` $\alpha/\vartheta^n$) | Target (`Ratio`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`d5_ord8_4m1p`** `(x2,x3,x4,-x1,x5)` (`n=5`) | `8` | **`No`** | `1,911 / 2,107` (`15,239`) | `210.6` (`0.1103`) | `315` (`3.15982`, `0.7837`; 12s CP-SAT UB `565`) | **`368`** (`0.9155`) |
| **`d5_ord4_2m2m1p`** `(x2,-x1,x4,-x3,x5)` (`n=5`) | `4` | **`No`** | `3,969 / 4,207` (`15,855`) | `224.4` (`0.0566`) | `307` (`3.14360`, `0.7638`; 1s ILS) | **`368`** (`0.9155`) |
| **`d5_ord6_3m2p`** `(x2,x3,-x1,x5,x4)` (`n=5`) | `6` | **`No`** | `2,443 / 2,919` (`14,063`) | `199.0` (`0.0815`) | `304` (`3.13743`, `0.7563`; 1s CP-SAT) | **`368`** (`0.9155`) |
| **`d5_ord6_3m11`** `(x2,x3,-x1,x4,x5)` (`n=5`) | `6` | **`No`** | `2,303 / 2,940` (`13,181`) | `180.3` (`0.0783`) | `297` (`3.12285`, `0.7389`; 1s CP-SAT) | **`368`** (`0.9155`) |
| `d5_mobius10` `(x2,x3,x4,x5,-x1)` (`n=5`, control) | `10` | **Yes** | `1,584 / 1,684` (`15,815`) | `223.1` (`0.1409`) | `323` (`3.17571`, `0.8036`; 12s CP-SAT UB `582`) | `368` (`0.9155`) |
| `d5_cyclic5` `(x2,x3,x4,x5,x1)` (`n=5`, `baseR5` ctrl) | `5` | `No` | `3,269 / 3,367` (`16,317`) | `233.5` (`0.0714`) | `308` (`3.14565`, `0.7663`; known $\alpha \ge 367$!) | `368` (`0.9155`) |
| **`d6_half_ord6`** `(x2,x3,-x1,x5,x6,x4)` (`n=6`) | **`6`** | **`No`** | `17,759 / 19,684` (`106,169`) | `651.9` (**`0.0367`**) | *(Gated on `35-T2` exact $\vartheta_w \ge 1,198$)* | **`1,198`** (`0.8984`) |
| `d6_mobius12` `(x2,x3,x4,x5,x6,-x1)` (`n=6`, control) | `12` | **Yes** | `9,401 / 9,813` (`112,729`) | `688.3` (`0.0732`) | *(Gated on `35-T2` exact $\vartheta_w \ge 1,198$)* | `1,198` (`0.8984`) |

**Key Beat-1 Calibration Lesson:** On `d5_cyclic5` (where `baseR5 = 367` is guaranteed to exist!), 1-second cold greedy ILS stopped at `308` (`-59` below true optimum). Therefore, in Phase 2, Track `35-T3` will:
1. **Consume Track `35-T2`'s exact weighted-$\vartheta$ / LP pre-screen** across all partial-flip & chiral-glide quotients (`n = 5, 6, 7, 8`), pruning every quotient whose exact $\vartheta_w$ falls below `368 / 1,198 / 3,904 / 12,721`;
2. **Deploy exact clique-cover CP-SAT + bit-sliced C++ `XOR + POPCOUNT` (`avx512_vpopcntdq` / `<= 6T` CPU) Tabu/DLS** ONLY on surviving non-centrosymmetric partial-flip quotients that pass the $\vartheta_w$ gate!

---

## 4. Pillar `35-T3C` — Clean Non-`baseR5` Donor Audit & Closest-Gap `d = 5` / `d = 10` Nonlinear Plan

1. **Honest Beat-1 Negative Diagnostic on `nb_h3_364` (`[363, 348, 9, 10, 4, 4]`):** Auditing all `16,807` vertices of $C_7^{\boxtimes 5}$ around Stage 25's non-`baseR5` `H_6` core (`union = 738`, $\vartheta_w = 367.459 < 367.550$) found `free_to_B_outside = 0`, `free_to_N_outside = 13`, **`0/13` triangle-free wrt $H_6$**, and only `1` vertex (`vid = 1348`, `[0, 3, 6, 3, 4]`) with `deg_B = 1` & `deg_N = 0` (touching `A(1), D(2), H(1), V(1)`). We therefore **do NOT waste Phase 2** chasing `+1`-pocket swaps on `nb_h3_364`.
2. **Sharp Phase-2 Nonlinear Focus (Strictly Anti-Sprawl, Anti-Book-Splitting):**
   - **Workstream A (Exact Verdict on `100%`-Ceiling `R34-1` Stop-Band Subspaces — `d = 5` & `d = 6`):**
     - Settle the `343`-vertex `100%`-ceiling quotient $H_{[1,1,2,2,3]} / \langle(0,1,2,6,6)\rangle$ (`deg_q = 30`, `7 * th = 401.94`, `alpha >= 49 [343]`, `target >= 53 [371]`) to **exact optimality** via clique-cover CP-SAT + bit-sliced C++ Tabu (warm-started from `[5,3]_7` + multi-swap `k >= 5` cluster tunneling to escape the `{5: 686, 6: 1372}` crystal barrier!).
     - Simultaneously run bit-sliced C++ `k`-swap / cluster-tunneling search on the full `2,401`-vertex hyperplane $H_{[1,1,2,2,3]}$ (targeting **`368`**) and on the `d = 6` balanced hyperplane $H_{[1,1,2,2,3,3]}$ (`16,807`v, `deg = 104`, targeting **`1,198`**) — answering cleanly whether nonlinear packings inside a `100%`-Lovász stop-band hyperplane can break linear rigidity!
   - **Workstream B (Track `35-T2` Passing Partial-Flip Quotients — `n = 5, 6, 7, 8`):**
     - Immediately execute bit-sliced C++ weighted DLS/Tabu + clique-cover CP-SAT on EVERY non-centrosymmetric partial-flip / chiral-glide quotient whose exact $\vartheta_w$ from Track `35-T2` strictly clears `368` (`n=5`), `1,198` (`n=6`), `3,904` (`n=7`), or `12,721` (`n=8`)!
   - **Workstream C (`d = 10` Closest-Gap `+0.252%` Non-Product Nonlinear Subspace / Chiral-Window Attack — Target `>= 135,093`):**
     - Rather than re-running Stage 25 C8's `K_5..K_7`-blocked `P1`/`P2` fibers (`<= 99,090`) or `H_6` `G_{15}^2` (`134,753` OPT), test **two genuinely unmined `d = 10` nonlinear levers**: (i) **Non-product `10D` shear / twisted-subspace perturbations** around `367 \times 367 = 134,689` using a **single unimodular/symplectic shear across the `5 + 5` split** (breaking product-fiber rigidity without jumping to `avg_deg = 22` orbit cliques!), and (ii) **multi-zone non-convex chiral torus windows** (generalizing Stage 26's `lr2p4_multizone_d6_d7.py` `24.5x–37.5x` Brunn–Minkowski escape directly to `d = 5 -> 368` and `d = 10 -> 135,093`!).

---

## 5. Open Questions for Beat 2A Cross-Family Red-Team (`@adversarial-repair` & `@cross-field-synth`)

1. **Can `H_{[1,1,2,2,3]}` (`|H| = 2,401`, `deg = 34`, `th = th' = 401.9427`, `omega = 5`) actually exceed `343`?** Or is there a clean `3`-body / odd-cycle / spectral-rigidity obstruction capping $\alpha(C_7^{\boxtimes 5}[H_\eta]) = 343$ inside EVERY hyperplane of $\mathbb{F}_7^5$ (which would be a sharp new Phase-2 impossibility theorem generalizing Stage 34's linear-quotient seal to codimension-1 **nonlinear** subspace packings!)?
2. **Compute Split Across Phase 2:** Given that `d = 5` (`+0.27%` to `368`) and `d = 10` (`+0.25%` to `135,093`) sit $17\times$–$28\times$ closer to `3.2588407547^d` than `d = 6..8` (`+4.8%–7.2%`), should Phase 2 allocate compute **~50% Workstream A (`H_{[1,1,2,2,3]}` exact verdict + `d=6` hyperplane), ~30% Workstream B (Track `35-T2` passing partial-flip quotients), ~20% Workstream C (`d=10` non-product shear / chiral multi-zone)**, adjusting Workstream B dynamically once Track `35-T2`'s exact $\vartheta_w$ atlas lands?

---

*Hygiene Verified: 100% CPU-only (`CUDA_VISIBLE_DEVICES=""`, `<= 4T`), `PYTHONDONTWRITEBYTECODE=1`, `0` files in `scratch/`, `0` `.pyc`/binaries, `0` edits outside `research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/beat1/`, every reported independent set pairwise-verified in full $C_7^{\boxtimes n}$.*
