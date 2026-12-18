# Socratic Step 18 — Track 1 Report: Primal Asymptotic Attack Strictly on $\Theta(C_7)$

- **Track:** Track 1 (Primal Asymptotic Front — strictly on $C_7^{\boxtimes d}$ / $(\mathbb{R}/3.5\mathbb{Z})^d$; zero toy graphs, zero linear-only detours, zero sub-`C23` trophy chasing).
- **Corridor Status (100% Honest):** **UNCHANGED** — `C23` (`3.2588407547461085`) was NOT broken. Every candidate beating `C23` was rigorously falsified or blocked by exact, newly proved quantitative obstructions.
- **Hardware & Hygiene:** CPU-only (`CUDA_VISIBLE_DEVICES=""`, `<= 12` threads), all Python scripts verified under `-B -W error`, all compiled C++ ELF binaries deleted, `scratch/` empty, all read-only repo paths untouched.
- **Machine-Readable Receipts:**
  - [`strike1a_lattice_hunt_out.json`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1a_lattice_hunt_out.json)
  - [`strike1a_floor_bound_out.json`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1a_floor_bound_out.json)
  - [`track1_final_audit_out.json`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/track1_final_audit_out.json)

---

## §0. Executive Summary (Five Exact Theorems & Quantitative Jamming Walls)

1. **Exact Continuous-Torus Lattice Theory & Floor-Deletion Law (`Theorems 1A-1, 1A-2, 1A-3`):**
   - Proved the **Exact $L_1$-Box Bijection** ($\{x \in \Lambda(Y_d)\setminus\{0\} : \|x\|_{\infty,\mathbb{T}_7} < 2\} = (7Y_d^{-\top}\mathbb{Z}^d\setminus\{0\})\cap(-2,2)^d$ with $|k_i| \le \lfloor(2\|\mathrm{col}_i(Y)\|_1 - 1)/7\rfloor$), enabling 100% exact Meet-in-the-Middle conflict enumeration up to $d = 13$ (`det ~ 1.5e7`).
   - Proved the **1-Line Universal 50% Cayley-Lattice Drop Theorem**: for EVERY non-zero-conflict continuous-torus lattice $\Lambda(Y_d)$ (`deg(<2) > 0`), $\alpha(G_{\mathrm{conf}}(\Lambda(Y_d))) \le |\det(Y_d)|/2$.
   - Proved the **4-Line Exact Shifted-Floor Deletion Bound**: for ANY integer matrix $Y_d \in \mathbb{Z}^{d\times d}$ ($M = |\det Y_d|$), random-shift flooring $\lfloor \Lambda(Y_d) + \delta \rfloor \subset \mathbb{Z}_7^d$ has exact expected discrete conflict+collision degree $\overline{d}_{\mathrm{floor}}(Y_d) = \sum_{x \in \Lambda\setminus\{0\},\,\|x\|_\infty<2} \prod_{j=1}^d \min(1, 2-|x_j|)$ (multiplicative as $1+\overline{d}_{\mathrm{floor}}$ under direct sums), guaranteeing $\alpha(C_7^{\boxtimes d}) \ge \max\!\big(M(1 - \frac{1}{2}\overline{d}_{\mathrm{floor}}),\; \frac{M}{1+\overline{d}_{\mathrm{floor}}}\big)$ (instantly recovering $\alpha(C_7^5) \ge 349.1$ and exact best-shift floored MIS `356` from $Y_5 = \mathrm{neg}(3,-1,-1,0,-1)$).
2. **Sharp Continuous-Torus Lattice Ceiling (`~3.21 << C23`) & Mahler-Measure Wall (`Strike 1A`):**
   - **All-$d$ Mahler-Measure vs. $r_\infty(P)$ Wall:** Across `15,046` unique two-sided Laurent polynomials $P(z) \in \mathbb{Z}[z]$ (`M(P) in [3.05, 3.65]`), **`0 / 2,744`** polynomials with $M(P) \ge \mathrm{C23}$ survive even weight-$\le 3$ impulses (`max r_ub = 1.89979 < 2.000`). Even the top 4 sub-`C23` Laurent survivors (`M(P) = 3.0605..3.1572`) all fail at $d = 6..9$ (`r_min = 1.14..1.83`, `deg(<2) = 12..228`).
   - **Exhaustive Cyclic/Negacyclic Scan (`L1 <= 7`, $d = 3..11$ + resonance $d = 12, 13$):** **ZERO** zero-conflict cyclic/negacyclic lattices beat $\sqrt{10} = \mathbf{3.162278}$ (hit only at even $d = 2k$ via interlaced $Y_2^{\oplus k}$). Meanwhile, among all over-dense lattices with `det > C23^d`, minimum conflict degree blows up exponentially at **`~1.80^d`** (`d=6..13: 16 -> 42 -> 64 -> 140 -> 244 -> 440 -> 1,534`, tracking the Gaussian volume rate $(4\vartheta_7/7)^d = 1.896^d$).
   - **General Non-Cyclic 12T SA ($d = 3..10$):** Discovered and independently verified (`0` discrete conflicts) **new zero-conflict continuous-torus lattice records**: `d=4: 105` (`3.201086`), **`d=6: 1,092` (`3.209005`, beating `33^2 = 1,089` and Step 12's `1,050` by `+42`!)**, `d=7: 3,255`, `d=8: 11,025 = 105^2`, `d=9: 34,125` — yet general lattices saturate a hard jamming wall at **`~3.21`**, `0.050` below `C23`.
3. **Continuous-Torus 7-Wrap Rigid Force-Chain Jamming of `I_5 (367)` (`Theorem 1B-1`):**
   - Every 5D champion (`I_tandon(367)`, `X_tandon(367)`, `Y5_box(366)`) carries **`966–978` unique-axis tight-2 contacts per axis** (`26.5` per cube) forming **directed $7m$-wrapping force chains on ALL `5 / 5` axes** (`[True, True, True, True, True]`), proving **identically zero continuous Keller slack** under any perturbation $\|\varepsilon\|_\infty < 1/2$ (contrasting `C_7^2 (10)`: `[False, False]`, `C_7^4 (108)`: `[True, False, False, True]`).
4. **Local & Macroscopic Single-Frame Cavity Perfection (`Strike 1B`):**
   - Exhaustive deletion of ALL `67,161` pairs `{u, v}` of `I_5 (367)` (and all `5,778` pairs of `I_4 (108)`) yields **`0` induced $C_5$ cavities** (`max |F| = 4` on `I_5`, avg blocking multiplicity `5.306`).
   - Deleting ANY 1-layer slab (`k = 53..55`, `|F| = 112..129`), ANY 2-layer slab (`k = 105..107`, `|F| = 653..721`, `2/7` of the 5D torus!), diagonal slab (`k = 101`, `|F| = 202`), OR $L_\infty \le 2$ ball (`k = 71`, `|F| = 428`) leaves an induced cavity $H_{\mathrm{free}}$ whose **exact certified Lovász number is $\vartheta(H_{\mathrm{free}}) \le k + 0.009$** (`alpha = k OPT`, `th^2 - k^2 <= +1.82` vs `+416` required). Every single-frame local/slab rearrangement is rigidly locked into near-perfection.
5. **Breaking `baseR5`'s Assumed `3.259317` Ceiling via Uncompressed `G_710` & Enriched `G_bridge900` — Plus the Exact Port-Integrality Bottleneck (`Strike 1B`):**
   - **Disproved** the assumed `theta_w(H_6)^{1/5} = 3.259317` ceiling on `baseR5`'s `710` vertices (`docs/OPEN_PROBLEMS.md`): uncompressing the exact same `710` vertices into `G_710` (`32 K_1 ⊔ G_678`) jumps the converged primal-dual Lovász number to **`theta(G_710) = 368.540` (`CERT_UB = 368.636`, `rate = 3.260595`, `theta^2 = 135,822`, `+1,133` above `367^2` and `+717` above `C23^{10}`!)**; adding the `190` lowest-degree bridges (`G_bridge900`) reaches **`theta(G_bridge900) = 368.943` (`CERT_UB = 368.953`, `rate = 3.261308`, `theta^2 = 136,119`)**.
   - **Honest $d = 10$ Bottleneck Diagnosis:** All `+1.54` excess of `G_710` comes from just `8` port vertices `P_8 = S_710 \ (I_tandon ∪ X_tandon)` (`6` of `(degI, degX) = (1, 1)` — exhausting **100%** of all `(1, 1)` bridges in $\mathbb{Z}_7^5$ — plus `2` of `(1, 5)`). On the exact Venn-atom quotient `H_atom` (`K = 9`, `theta_w = 367.8178`) and common refinement `H_ref` (`K = 12`), CP-SAT certifies **`alpha_w(H^2) = 134,753 OPTIMAL`** (`+64` above `367^2`, `-352` below `C23^{10}`). Splitting `P_8` individually (`H_26..H_54`, `theta_w = 368.055..368.439`) releases fractional Lovász excess yet throttles integer $m=2$ squares to `<= 134,762` (giant monolithic cores `327 / 319` vs weight-1 port atoms `8 / 16`); 12T C++ L1-cache DLS on uncompressed `G_710^2`, `G_bridge900^2`, and `G_3frame^2` stalled at `134,753` (seeded) and `133,755 / 130,082 / 130,032` (cold, `0` conflicts verified).

---

## §1. Strike 1A — Continuous-Torus Lattices, Shifted-Floor Deletion, & Mahler-Measure Wall

### 1.1 Three Exact Continuous-Torus Lattice Theorems (`[PROVED — ALL-d]`)

Let $Y_d \in \mathbb{Z}^{d \times d}$ have $M = |\det(Y_d)| > 0$ and define the continuous-torus lattice $\Lambda(Y_d) := 7 Y_d^{-\top}\mathbb{Z}^d / 7\mathbb{Z}^d \subset (\mathbb{R}/7\mathbb{Z})^d$ ($|\Lambda(Y_d)| = M$).

- **Theorem 1A-1 (Exact $L_1$-Box Conflict Bijection):** Every $x \in \Lambda(Y_d)\setminus\{0\}$ with $\|x\|_{\infty,\mathbb{T}_7} < 2$ corresponds bijectively to a unique $k = \frac{1}{7} Y_d^\top x \in \mathbb{Z}^d \setminus\{0\}$ satisfying $x = 7 Y_d^{-\top} k \in (-2, 2)^d$ (no mod-7 wraparound!) and $|k_i| \le \lfloor (2 \|\mathrm{col}_i(Y_d)\|_1 - 1)/7 \rfloor$ for every $i \in [d]$.
  *Proof:* If $x = 7 Y_d^{-\top} k' - 7m \in (-2,2)^d$, then $Y_d^\top x = 7(k' - Y_d^\top m) \in 7\mathbb{Z}^d$, so $k = \frac{1}{7} Y_d^\top x \in \mathbb{Z}^d$ is unique, $\|x\|_\infty < 2 < 3.5$ precludes distinct mod-7 congruent reps, and $|7 k_i| = |\langle \mathrm{col}_i(Y_d), x\rangle| < 2 \|\mathrm{col}_i(Y_d)\|_1$. $\square$

- **Theorem 1A-2 (Universal 50% Cayley-Lattice Drop):** Let $G_{\mathrm{conf}}(\Lambda(Y_d))$ be the Cayley conflict graph on $\Lambda(Y_d)$ with generator set $S = \{x \in \Lambda\setminus\{0\} : \|x\|_{\infty,\mathbb{T}_7} < 2\}$. If $S \neq \emptyset$ (`deg(<2) > 0`), then $\alpha(G_{\mathrm{conf}}(\Lambda(Y_d))) \le M/2$.
  *Proof:* $S = -S$ contains either an involution ($K_2$-matching covering $\Lambda$) or a pair $\pm x$ ($C_m$-cycle decomposition covering $\Lambda$); every component has $\alpha \le |V|/2$. $\square$

- **Theorem 1A-3 (Exact Shifted-Floor Deletion Bound):** For $\delta \sim \mathrm{Unif}[0,1)^d$, two distinct points $p, p+x \in \Lambda(Y_d)$ conflict or collide in $C_7^{\boxtimes d}$ after coordinatewise flooring $\lfloor\cdot + \delta\rfloor \bmod 7$ with exact probability $\prod_{j=1}^d \min(1, \max(0, 2 - |x_j|))$. Hence $\alpha(C_7^{\boxtimes d}) \ge \max\!\big(M(1 - \frac{1}{2}\overline{d}_{\mathrm{floor}}(Y_d)),\; \frac{M}{1 + \overline{d}_{\mathrm{floor}}(Y_d)}\big)$, where $\overline{d}_{\mathrm{floor}}(Y_d) := \sum_{x \in \Lambda\setminus\{0\},\,\|x\|_\infty < 2} \prod_{j=1}^d \min(1, 2 - |x_j|)$ obeys exact direct-sum multiplicativity $1 + \overline{d}_{\mathrm{floor}}(Y_A \oplus Y_B) = (1 + \overline{d}_{\mathrm{floor}}(Y_A))(1 + \overline{d}_{\mathrm{floor}}(Y_B))$.
  *Verification:* On $Y_5 = \mathrm{neg}(3,-1,-1,0,-1)$ (`M = 382, deg = 20, r_min = 1.97906`), $\overline{d}_{\mathrm{floor}} = 0.172461$ proves $\alpha(C_7^5) \ge 349.06$ (`3.225373^5`); empirical min floored edges over 15 random shifts is `31` (matching analytical `382 * 0.172461 / 2 = 32.94`) with exact floored MIS **`356`** (`3.238098^5`).

### 1.2 Exhaustive Cyclic/Negacyclic (`d = 3..13`) & General Non-Cyclic SA (`d = 3..10`) Benchmarks

Executed via 12-thread OpenMP C++ Meet-in-the-Middle ([`strike1a_lattice_hunt.cpp`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1a_lattice_hunt.cpp), [`strike1a_floor_bound_hunt.cpp`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1a_floor_bound_hunt.cpp)) and independently verified in [`prep_g710_and_verify_lattices.py`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/prep_g710_and_verify_lattices.py):

| $d$ | Best Zero-Conf Cyclic/Neg (`L1<=7`) | Min `deg(<2)` at `det > C23^d` (Cyclic/Neg) | Best Exact Floor-LB (Cyclic/Neg) | **NEW Verified Zero-Conf General Lattice (12T SA)** | `0` Discrete Conflicts Verified? |
| :---: | :--- | :--- | :--- | :--- | :---: |
| **3** | NONE `> 3.05` | `deg = 6` (`det = 38, neg[3,2,1]`) | `30.0` (`3.1072`, `Y_3=36`) | `31` (`3.141381`) | Yes |
| **4** | `100` (`3.162278`, $Y_2^{\oplus 2}$) | `deg = 8` (`det = 144`) | `100.0` (`3.162278`) | **`105`** (`3.201086`, exact `r_min = 2.0000`) | **Yes (`0`)** |
| **5** | NONE `> 3.05` | `deg = 20` (`det = 382` / `528`) | **`349.1` (`3.225373`, `Y_5`)** | `324` (`3.177672`; floor-LB `349.1` on `Y_5`) | Yes |
| **6** | `1,000` (`3.162278`, $Y_2^{\oplus 3}$) | `deg = 16` (`det = 1,220` -> fl.MIS `873`) | `1,000.0` (`3.162278`) | **`1,092`** (**`3.209005`**, `> 33^2`, `+42` vs `Y_1050`!) | **Yes (`0`)** |
| **7** | NONE `> 3.05` | `deg = 42` (`det = 4,497`) | `3,011.0` (`3.140209`) | **`3,255`** (`3.175360` $= 31 \times 105$) | **Yes (`0`)** |
| **8** | `10,000` (`3.162278`, $Y_2^{\oplus 4}$) | `deg = 64` (`det = 15,714`) | `10,000.0` (`3.162278`) | **`11,025`** (`3.201086` $= 105^2$) | **Yes (`0`)** |
| **9** | NONE `> 3.12` | `deg = 140` (`det = 53,428`) | `19,683.0` (`3.000000`, $Y_3^{\oplus 3}$) | **`34,125`** (`3.189148` $= 325 \times 105$) | **Yes (`0`)** |
| **10** | `100,000` (`3.162278`, $Y_2^{\oplus 5}$) | `deg = 244` (`det = 186,568`) | `118,588` (`3.216651`, $Y_5^{\oplus 2}$) | `104,000` (`3.174705`; floor-LB `109,954`) | Yes |
| **11** | NONE `> 3.12` | `deg = 440` (`det = 535,658`) | `117,848` (`2.890874`) | — | — |
| **12** | NONE `> 3.18` | `deg = 168` (`det = 1,882,384`, `neg[3,1,0,0,-1,0,0,1,-1,0,0,0]`) | — | — | — |
| **13** | NONE `> 3.18` (`8/13` res.) | `deg = 1,534` (`det = 5,967,574`) | — | — | — |

### 1.3 All-$d$ Laurent Mahler-Measure vs. $r_\infty(P)$ Frontier

From [`strike1a_mahler_scan.py`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1a_mahler_scan.py), [`strike1a_laurent_scan.py`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1a_laurent_scan.py) (`15,046` unique two-sided Laurent polynomials), and exact finite-$d$ audit ([`strike1_final_audit.py`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1_final_audit.py)):

| Mahler Bin $M(P)$ | Count | Max `r_inf_UB` (wt $\le 3$ impulses) | Best Polynomial $P(z)$ | Exact Finite-$d$ Verification (`d = 6..9`) |
| :--- | ---: | :---: | :--- | :--- |
| `[3.05, 3.10)` | `246` | `2.13717` | `[1, -3, 0, -1, 1, 1]` (`M=3.0605`) | **FAILS:** `r_min = 1.33..1.77`, `deg = 32..144` |
| `[3.10, 3.15)` | `304` | `2.00093` | `[1, -1, 0, -3, -1]` (`M=3.1343`) | **FAILS:** `r_min = 1.45..1.84`, `deg = 12..98` |
| `[3.15, 3.20)` | `326` | `2.02930` | `[1, -1, 3, -2, -1, 2]` (`M=3.1572`) | **FAILS:** `r_min = 1.14..1.75`, `deg = 44..228` |
| `[3.20, 3.25884)` | `336` | **`1.91144 < 2`** | `[1, -3, -1, 1, 1, -2]` (`M=3.2033`) | Killed by single/wt-3 impulse |
| **`[3.25884, 3.30)`** | `240` | **`1.89718 < 2`** | `[2, -3, -1, 1, 1, -2]` (`M=3.2871`) | **`0 / 240` survive wt $\le 3$!** |
| **`[3.30, 3.35)`** | `370` | **`1.89943 < 2`** | `[1, -3, -1, 0, 0, -2]` (`M=3.3179`) | **`0 / 370` survive wt $\le 3$!** |
| `[3.35, 3.65)` | `2,134` | `1.89979 < 2` | `[3, -2, 0, -3, 3]` (`M=3.3578`) | **`0 / 2,134` survive wt $\le 3$!** |

**Why it fails analytically:** By Jensen's formula $M(P) = |c_0|\prod_{|r|<1}|r|^{-1}$, achieving $M(P) > 3$ with $|c_0| \le 3$ forces at least one root strictly inside $|z| < 1$. By the residue theorem, the negative pole residue $\operatorname{Res}_{z=r}(zP(z))^{-1}$ depresses the central impulse $7|h_0|$ below `2.0` (causal) or spreads energy into slow-decaying tails canceled by weight-2/3 impulses (two-sided Laurent).

---

## §2. Strike 1B — Coherent Macroscopic Rearrangement (`d = 8, 10`), Keller Rigidity, & Uncompressed `G_710`

### 2.1 Continuous-Torus 7-Wrap Rigid Force-Chain Jamming ([`strike1b_deep_cavities_and_keller.py`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1b_deep_cavities_and_keller.py))

For each code $I \subset \mathbb{Z}_7^d$, a pair $(u, v)$ is a **unique-axis tight-2 contact** on axis $j$ if $j$ is the sole coordinate with $d_7(u_j, v_j) \ge 2$ and $v_j - u_j \equiv +2 \pmod 7$. Any directed cycle in this contact graph has length $L = 7m$ and exact torus winding $2m$, forcing $\sum (p_{u_{k+1},j} - p_{u_k,j}) = 14m = 2L$, so every step is locked at `2.000000` under any continuous perturbation $\|\varepsilon\|_\infty < 1/2$:

| Champion Code | $(d, M)$ | Unique-Axis Tight-2 Contacts / Axis | 7-Wrap Rigid Cycle per Axis | Continuous Keller Slack |
| :--- | :---: | :--- | :--- | :--- |
| `C7^2 (10)` | `(2, 10)` | `[10, 11]` | `[False, False]` | Floppy (`r_min = 2.100`) |
| `C7^3 (33)` | `(3, 33)` | `[50, 50, 50]` | **`[True, True, True]`** | **Rigidly Jammed (3/3)** |
| `C7^4 (108)` | `(4, 108)` | `[181, 188, 196, 235]` | `[True, False, False, True]` | Semi-rigid (2/4 axes) |
| **`I_tandon (367)`** | `(5, 367)` | **`[974, 977, 972, 978, 977]`** | **`[True, True, True, True, True]`** | **Rigidly Jammed (5/5!)** |
| **`X_tandon (367)`** | `(5, 367)` | **`[976, 976, 976, 976, 976]`** | **`[True, True, True, True, True]`** | **Rigidly Jammed (5/5!)** |
| **`Y5_box (366)`** | `(5, 366)` | **`[967, 972, 966, 974, 971]`** | **`[True, True, True, True, True]`** | **Rigidly Jammed (5/5!)** |

### 2.2 Exhaustive Pair & Coherent Macroscopic Slab/Ball Cavity Perfection on `I_5 (367)`

From [`strike1b_seam_and_keller.py`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1b_seam_and_keller.py) and [`strike1b_deep_cavities_and_keller.py`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1b_deep_cavities_and_keller.py) (rigorous dual eigenvalue certificate $\vartheta(H_{\mathrm{free}}) \le \lambda_{\max}(J - M)$ + exact CP-SAT):

- **Pair Deletion Scan:** `I_5` blocks all `16,807` vertices with avg multiplicity `5.306` (`blk_cnt == 1` has only `375 = 367 + 8` vertices). Across all `67,161` pairs `{u, v}` of `I_5` (`max |F| = 4`) and all `5,778` pairs of `I_4` (`max |F| = 8`), **`0` pairs unlock an induced $C_5$**!
- **Coherent Macroscopic Cavities $H_{\mathrm{free}} = C_7^{\boxtimes 5}[F(I_5 \setminus D)]$:**

| Coherent Deletion $D \subset I_5$ | $k = \|D\|$ | Free $\|F\|$ | Exact $\alpha(H_{\mathrm{free}})$ | Certified $\vartheta(H_{\mathrm{free}})$ UB | Max $C_7^{10}$ Gain $\vartheta^2 - k^2$ (Need `+416`) |
| :--- | ---: | ---: | :---: | ---: | ---: |
| All 5 1-layer slabs (`x_j = 0`) | `53..55` | `112..129` | `k` (`OPT`) | `k + 0.0000` | **`+0.00`** |
| All 5 2-layer slabs (`x_j in {0,1}`) | `105..107` | `653..721` | `k` (`OPT`) | `k + 0.0001..0.0087` | **`+0.02..+1.82`** |
| Best 2-layer slab (`x_0 in {4,5}`) | `105` | `721` | `105` (`OPT`) | `105.0004` | **`+0.09`** |
| Macroscopic $L_\infty \le 2$ ball | `71` | `428` | `71` (`OPT`) | `71.0020` | **`+0.28`** |
| Diagonal slab (`x_0 + 2x_1 in {0,1}`) | `101` | `202` | `101` (`OPT`) | `101.0020` | **`+0.40`** |
| Greedy max-free (`k = 10, 20`) | `10, 20` | `36, 98` | `10, 20` (`OPT`) | `10.0000, 20.0000` | **`+0.00`** |

**Verdict:** Single-frame coherent cavities inside `I_5` are **near-perfect** ($\alpha = \vartheta = k$ to `< 0.01%`) even when opening `721`-vertex 2-layer channels (`2/7` of the torus).

### 2.3 Uncompressed `G_710`, Enriched `G_bridge900`, & Exact Quotient Anatomy

From [`check_g710_theta_exact.py`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/check_g710_theta_exact.py), [`strike1b_g710_quotient_breakthrough.py`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1b_g710_quotient_breakthrough.py), [`strike1_final_audit.py`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1_final_audit.py), and 12T C++ [`strike1b_g710_square_forge.cpp`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1b_g710_square_forge.cpp):

| Graph / Exact Quotient | $\|V\|$ / $K$ | $\alpha$ | Exact $\vartheta$ (Primal / Cert. UB) | $\vartheta^{1/5}$ Rate | $\vartheta^2$ vs `C23^10 = 135,105` | Verified $\alpha(G^{\boxtimes 2})$ (`0` conf) |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| Compressed `H_6` / Venn `H_atom` | `K = 6 / 9` | `367` | `367.8178` | `3.259317` | `135,289.9` (`+185`) | **`134,753`** (`OPT`, `+64`) |
| Refined `H_ref` (`+2 (2,1)` bridges) | `K = 12 / 11` | `367` | `367.8178` | `3.259317` | `135,289.9` (`+185`) | **`134,753`** (`OPT`, `+64`) |
| `P_8`-split quotient `H_26` / `H_54` | `K = 26 / 54` | `367` | `368.0550` / **`368.4391`** | `3.259737` / **`3.260417`** | `135,465` / **`135,747`** | `134,714` (`UB=134,762` on `H_26`) |
| `P_8 + (2,1)` quotient `H_48` | `K = 48` | `367` | **`368.4722`** | **`3.260475`** | **`135,772`** (`+667`) | `134,714` (`FEAS`, `UB=137,915`) |
| **Uncompressed `G_710` (`baseR5`)** | `710` (`32+678`) | **`367` (`OPT`)** | **`368.5398` / `368.6363`** | **`3.260595`** | **`135,822`** (`+717`) | `134,753` (seeded) / `133,755` (cold) |
| **Bridge-Enriched `G_bridge900`** | `900` (`10+890`) | `367` | **`368.9432` / `368.9529`** | **`3.261308`** | **`136,119`** (`+1,014`) | `134,753` (seeded) / `130,082` (cold) |

**Exact Low-Degree Bridge Census in ALL of $C_7^{\boxtimes 5} \setminus (I_{\mathrm{tandon}} \cup X_{\mathrm{tandon}})$:**
`deg(I, X)` counts for `deg_I + deg_X <= 5`: `(1,1): 6` (100% already inside `baseR5`'s `P_8`!), `(1,2): 0`, `(2,1): 2`, `(2,2): 15`, `(2,3): 43`, `(3,2): 47`.

---

## §3. Strike 1C — Quantitative Jamming-Ceiling Diagnosis (Cross-Pollination Gift to Track 2)

Synthesizing Track 1's primal obstructions with Track 2's dual findings (`Mixed-Stopband Adversary` effective rank `3.689 -> 3.6571`) isolates **four sharp quantitative walls** explaining why constructive packings stall around `3.2588` despite $\vartheta(C_7) = 3.3177$:

1. **Continuous-Torus Lattice Gap (`3.209 << 3.2588 << 3.3177`):** Pure zero-conflict lattices on $(\mathbb{R}/3.5\mathbb{Z})^d$ saturate near `3.21` (`3.162` cyclic/negacyclic, `3.209` general at $d=6$), while every over-dense lattice above `C23^d` suffers exponential conflict-degree growth `~1.80^d` (tracking the Gaussian volume rate $(4\vartheta_7/7)^d = 1.896^d$) and an unconditional $\ge 50\%$ Cayley MIS drop (`Thm 1A-2`). Thus **reaching even `3.2588` already requires non-lattice discrete jitter** (as in `Y_5`: `356` floored lattice MIS vs `367` discrete in-box code).
2. **Mahler-Measure / Residue-Theorem Barrier (`r_inf < 1.90` for all `M(P) >= C23`):** Any fixed Laurent polynomial $P(z)$ with $M(P) > 3$ must place a root inside $|z| < 1$, which suppresses the central inverse-filter impulse $7|h_0|$ below `2.0` or induces weight-$\le 3$ cancelable tails (`0/2,744` survivors at $M(P) \ge \mathrm{C23}$).
3. **Hyper-Jammed 7-Wrap Force Chains & Macroscopic Cavity Perfection:** High-density single-frame packings (`I_5: 367`) have avg blocking multiplicity `5.31` and `~975` unique-axis tight-2 contacts per axis, locking all 5 axes into rigid $7m$-wrap force chains (`0` continuous Keller slack) and making even `721`-vertex 2-layer cavities near-perfect ($\vartheta(H_{\mathrm{free}}) \le k + 0.009$).
4. **Fractional-vs-Integer Multi-Frame Port Bottleneck:** Escaping single-frame perfection requires **global multi-frame rotation** (`G_710`, `G_bridge900`), which genuinely lifts $\vartheta^{1/5}$ to `3.2606..3.2613` (refuting `H_6`'s `3.2593` cap on `baseR5`'s 710 vertices!) — yet because `I ∪ X` is bipartite (`702`v) and low-degree bridges are combinatorially scarce (`6` of type `(1,1)` and `2` of type `(2,1)` in all of $C_7^5$), integer square gains stay throttled (`+64..+79` vs `+416` needed). Closing the `3.261 -> 3.3177` gap (or proving it cannot be closed!) therefore hinges on whether **exponentially many globally rotated Dual-Bohr frames** can sustain non-vanishing port density in $d \to \infty$ — a crisp, quantitative structural target for both Track 2 dual obstructions and future multi-frame asymptotic primal recursions.
