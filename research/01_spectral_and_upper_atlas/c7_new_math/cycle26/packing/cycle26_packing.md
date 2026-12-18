# Cycle 26 Target C — OpenAI `F157`/`F175`/`F176`/`F186` Thresholds & `gen24` Cluster 3 `Las_3^+` / Coupled `Las_2^+` Audit (`@inventor-packing`)

**Deliverables:**
- Report: [`cycle26_packing.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/packing/cycle26_packing.md)
- Verification suite: [`verify_cycle26_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/packing/verify_cycle26_packing.py)
- Results artifact: [`cycle26_packing_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/packing/cycle26_packing_results.json)

**Execution & Environment Check:** Standalone execution under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error` completed in **`33.874s`** (`34.966s` wall), exit **`0`**, zero warnings, zero `__pycache__`, zero `_tmp_*`, and `benchmark_kit.check_gates(..., include_harness=True)` returned **`FULL_PASS`**. Strict **Option 1** compliance (no minor lower-bound bumps; exact asymptotic / structural closures only).

---

## 1. `Thm P26.1` (`M26-P1`): OpenAI `F157` (Colin de Verdière / SAP) & `F175/F176/F186` Thresholds

Cross-referenced against Probe 1 ([`probe_gen24_privglue_and_openai_corpus_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/coder/probe_gen24_privglue_and_openai_corpus_results.json)) and Probe 2 ([`probe_cavity_polar_and_cdv_las3_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/coder/probe_cavity_polar_and_cdv_las3_results.json)):

### 1.1 `Thm P26.1a` — `F157` Colin de Verdière $\mu$, PSD-SAP $\nu$, & Orthogonal Rank $\xi_{\mathbb{R}}(\overline{G})$

**Theorem P26.1a (Colin de Verdière / SAP Obstruction to Beating $\vartheta(C_7)$).**
1. **Chromatic & Hadwiger Branch (`F157`):** OpenAI `F157` explicitly disproves both the fractional Colin de Verdière chromatic conjecture $\chi_f(H) \le \mu(H) + 1$ and fractional Hadwiger $\chi_f(H) \le h(H)$ on $\alpha(H) \le 2$ graphs. Even on graphs where $\chi_f(\overline{G}) = \alpha^*(G) \le \mu(\overline{G}) + 1$ holds, $\mu(C_5) = 2 \implies \mu(\overline{C_5})+1 = 3 > \sqrt{5}$ (fails `G1`), $\mu(C_7^c) \ge 4 \implies \mu(C_7^c)+1 \ge 5 > \vartheta(C_7)$ (`bfgs_weighted_laplacian(k=4)` with `SAP = 0`, Probe 2), and $\alpha^*(C_m^{\boxtimes n}) = (m/2)^n$ (`2.5` on $C_5$, `3.5` on $C_7$, fails `G1`/`G4`), while list-coloring `C h(G_bar)` exceeds `C alpha(G)`.
2. **PSD-SAP Orthogonal Rank Chain ($\nu(G)$ & $\xi_{\mathbb{R}}(\overline{G})$):** Let $M \succeq 0$ have $M_{ij} = 0$ on non-edges $i \not\sim j$ ($i \neq j$) and satisfy the Strong Arnold Property (`SAP`: $\mathcal{A}_G^\perp \cap \{X : MX = 0\} = \{0\}$). If $G$ has no universal vertex, then $M_{ii} > 0$ for every $i \in V(G)$ (since $M_{ii}=0 \implies M[i,:]=0 \implies X = e_i e_j^T + e_j e_i^T$ violates SAP for any non-neighbor $j$ of $i$). Normalizing $M_{ii}=1$ yields a real orthogonal representation of $\overline{G}$, hence:
   $$\alpha(G) \;\le\; \xi_{\mathbb{R}}(\overline{G}) \;\le\; \mathrm{mr}_+^{\mathrm{SAP}}(\overline{G}) \;=\; N - \nu(G).$$
3. **Exact Value $\xi_{\mathbb{R}}(\overline{C_7}) = 4 > \vartheta(C_7)$:** On $C_7$, $\xi_{\mathbb{R}}(\overline{C_7}) \ge 4$ (if $u_0,\dots,u_6 \in \mathbb{R}^3$, $u_0 \perp \{u_2,u_3,u_4,u_5\}$ forces $u_3 \parallel u_2$ and $u_4 \parallel u_5$ inside $u_0^\perp$, forcing $u_1, u_6 \parallel u_0$, contradicting $u_1 \perp u_6$), attained by the `4`-clique cover `{(0,1),(2,3),(4,5),(6)}` (`rank=4`, `sap_nullity=1`). Meanwhile fractional regularization collapses to $\mathcal{H}_f^{\mathbb{R}}(C_7) = 7/2 = 3.5$ (`C5 = 2.5`, `Thm A23.1`), failing `G1` and `G4`.

| Graph | $N$ | $\vartheta(G)$ | `rk(M_lov)` | `nullity(M_lov)` | `sap_nullity(M_lov)` | Probe 2 `mu_lb` (`SAP=0`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5` | `5` | `2.236068` | `3` | `2` | `0` | `2` (`lam2` Laplacian) |
| `C7` | `7` | `3.317667` | `5` | `2` | `0` | `2` (`lam2` Laplacian) |
| `C7_compl` | `7` | `2.109916` | `3` | `4` | `0` | `4` (`bfgs k=4`) |
| `C5_sq` | `25` | `5.000000` | `9` | `16` | **`40`** (SAP fails) | — |

*(Note: Probe 2 also showed `Haemers27` canonical $\lambda_2$ corank `20` breaks SAP with nullity `75`, dropping to `mu_lb = 5` under `SAP = 0`.)*

---

### 1.2 `Thm P26.1b` — `F175` (Talagrand), `F176` (2nd Kahn–Kalai), & `F186` (Friedgut–Kalai) Audits

1. **`F175` (Talagrand $q(\mathcal{F}) \le C\, q_f(\mathcal{F})$ on $\mathcal{F}_k(G) = \uparrow \mathcal{I}_k(G)$):** Whenever $\mathcal{I}_k(G) \neq \emptyset$, singleton witnesses $w(\{v\}) = 1/k$ already satisfy $\sum_{v \in I} w(\{v\}) \ge 1$ with cost $\frac{N}{k} p$, so $q_f(\mathcal{F}_k) \ge \frac{k}{2N}$ unconditionally. Exact `clarabel_lp` bisection over $r \le 2$ witnesses gives:
   - `C5` ($\alpha=2$): `q_f = 0.316228 >= 0.2000`, `tau_f(1) = 2.5000`;
   - `C7` ($\alpha=3$): `q_f = 0.377964 >= 0.2143`, `tau_f(1) = 2.333333`;
   - `C7_compl` ($\alpha=2$): `q_f = 0.267261 >= 0.1429`, `tau_f(1) = 3.5000`;
   - `C5_sq` ($\alpha=5$): `q_f = 0.223607 >= 0.1000`, `tau_f(1) = 5.0000`.
   Thus $q \le C\, q_f$ cannot reject $k \le \alpha(G)$ and its clique-cover dual reduces to $\alpha^*(G) = (m/2)^n$ (`2.5` / `3.5`).

2. **`F176` (2nd Kahn–Kalai Random-Host vs. Kronecker Exponential Failure):** In a random graph $G(m^n, p_{\mathrm{ne}})$ matching the non-edge density $p_{\mathrm{ne}} = 1 - \frac{3^n-1}{m^n-1}$ of $C_m^{\boxtimes n}$, the `F176` first-moment clique threshold (`binom(m^n, k) p_ne^{binom(k,2)} >= 1/2`) scales as $k_{\mathrm{rand}}(n) \sim 2n (\ln m) (m/3)^n$:
   - **Too loose at small $n$ (`G4` fail):** $m=7, n=1 \implies k_{\mathrm{rand}}=4 > 3.3177$; $n=6 \implies k_{\mathrm{rand}}=1687$ (`3.450265^n > 3.317667^n`).
   - **Exponentially unsound at larger $n$:** Because $(m/3)^n$ lies strictly below $\vartheta(C_m)^n$ (`1.6667 < 2.2361` on $C_5$, `2.3333 < 3.2588` on $C_7$), $k_{\mathrm{rand}}(n)$ falls strictly below verified independent-set lower bounds:
     - $m=5, n=16$: `k_rand = 107,501 (2.0628^n) < 390,625 (2.2361^n)`; $n=24$: `1.9567^n < 2.2361^n`.
     - $m=7, n=16$: `k_rand = 23,416,308 (2.8880^n) < 161,810,561 (3.2588^n)`; $n=24$: `2.7394^n < 3.2588^n`.

3. **`F186` (Friedgut–Kalai $p$-Biased Sharp Threshold):** Exact $p$-biased thresholds $p_c(\alpha(G[R]) \ge \alpha)$ and total influences $I_{p_c}$ give `C5` (`p_c=0.405655, I_pc=1.723604`), `C7` (`0.529177, 1.885138`), and `C7_compl` (`0.343099, 1.982194`) vs $(\log N)^2$: the `F186` width bound governs transition steepness around $p_c$, not whether $p=1$ crosses $\alpha(G) = \vartheta(G)^n$.

---

## 2. `Thm P26.2` (`M26-P2`): `gen24` Cluster 3 Kernel-Triangle `Las_3^+` & Coupled `axis + mixed` `Las_2^+` Audit

### 2.1 `Thm P26.2a` — Kernel-Triangle `Las_3^+` Strong-Product & `G1/G2/G3` Seal (`Thm W30.1` + `Rule #1`)

Using exact $B_2$ / $D_{m_1} \times D_{m_2}$ centroid real-symmetrized Cayley-DFT Clarabel SDPs (`max_im_err <= 7.33e-15`):

| Graph | Mode | $N$ | Basis $K$ | Blocks | Vars | Dist-3 2-Pack Triangles | `Las` Value | Time |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5` | `las2` | `5` | `2` | `3` | `2` | `0` | **`2.000000`** | `0.005s` |
| `C7` | `las2` | `7` | `3` | `4` | `4` | `0` | **`3.000000`** | `0.007s` |
| `C7_compl` | `las2` | `7` | `2` | `4` | `2` | `0` | **`2.000000`** | `0.006s` |
| `C5_sq` | `las2` | `25` | `9` | `6` | `15` | `0` | **`5.000000`** | `0.024s` |
| `C7_sq` | `las2` | `49` | `21` | `10` | `237` | `120` | **`10.008577`** | `1.028s` |
| `C7_sq` | `las3_s73` | `49` | `33` | `10` | `567` | `120` | **`10.000000`** | `8.828s` |
| `C5 x C7` | `las2` | `35` | `14` | `12` | `106` | **`0`** | **`7.000000`** | `0.143s` |
| `C7 x C7_compl` | `las2` | `49` | `18` | `16` | `164` | **`0`** | **`7.000000`** | `0.403s` |

**Theorem P26.2a (No Submultiplicative Survival of Raw or 2-Copy Regularized `Las_3^+`).**
1. *(Zero Distance-3 2-Packing Triangles on Strong Products)* Because $\operatorname{diam}(C_5) = \operatorname{diam}(C_7^c) = 2$ (every two vertices share a closed neighbor) and the 2-packing number of $C_7$ satisfies $\rho_2(C_7) = \lfloor 7/3 \rfloor = 2 < 3$, **both `C5 x C7` and `C7 x C7_compl` contain zero distance-3 2-packing triangles** (`n_dist3_2pack_tri_at_0 = 0` vs `120` in `C7_sq`).
2. *(Raw `Las_3^+` Gates Failure)* Raw `Las_3^+` attains $\alpha$ on every tested graph (`2, 3, 2, 5, 10, 7, 7`) and **simultaneously fails all three soundness gates**: `G1` (`2 < sqrt(5)`), `G2` (`3*2 = 6 < 7`), and `G3` (`C5*C5: 5>4`, `C7*C7: 10>9`, `C5*C7: 7>6`, `C7*C7_compl: 7>6`).
3. *(2-Copy Regularized $\varphi_2(G) := \mathrm{Las}_3^+(G^{\boxtimes 2})^{1/2}$ Still Fails `G2` and `G3`)* Even though $\varphi_2(C_5) = \sqrt{5} = 2.236068$ passes `G1` and $\varphi_2(C_7) = \sqrt{10} = 3.162278 < 3.317667$:
   - **`G2` fails:** $\varphi_2(C_7)\,\varphi_2(\overline{C_7}) = \sqrt{10} \times 2.0 = \mathbf{6.324555 < 7.0}$ (`C7_compl^2` exact witness size `4`);
   - **`G3` fails:** $\mathrm{Las}_3^+(C_7^{\boxtimes 3}) \ge \alpha(C_7^{\boxtimes 3}) = \mathbf{33 > 31.622777} = \varphi_2(C_7)^3$ and $\mathrm{Las}_3^+(C_7^{\boxtimes 4}) \ge \mathbf{108 > 100.0} = \varphi_2(C_7)^4$.

---

### 2.2 `Thm P26.2b` — `gen24` Cluster 3 Coupled `axis + mixed` `Las_2^+` Cascade on $G_3^{\boxtimes m}$ ($m = 2..6$, `13.84B` Vertices)

Using our `O(1)`-memory trie-polynomial builder (`TH3 = 15.175877`, `y0[r4] = 0.826733`, `W_E = 2.228808`) solved via pure `1T` `clarabel_lp` (avoiding HiGHS's `1.11 GB` virtual thread-arena spike under `2 GiB prlimit`):

| Power $m$ | Vertices $49^m$ | Sym Orbits | `wt <= 0` Retention | `wt <= 1` Retention | `wt <= 2` Retention | Time |
| :---: | ---: | :---: | :---: | :---: | :---: | :---: |
| `2` | `2,401` | `36` | `44.81%` (`0.370462`) | — | — | `0.001s` |
| `3` | `117,649` | `120` | `17.11%` (`0.141445`) | `59.39%` (`0.490981`) | — | `0.007s` |
| `4` | `5,764,801` | `330` | `3.27%` (`0.027009`) | `22.38%` (`0.185010`) | `66.38%` (`0.548782`) | `0.177s` |
| **`5`** | `282,475,249` | `792` | **`0.00%` (EXACT SNAP)** | `7.38%` (`0.060993`) | `27.92%` (`0.230817`) | `2.659s` |
| **`6`** | `13,841,287,201` | `1,716` | **`0.00%` (EXACT SNAP)** | **`0.00%` (EXACT SNAP)** | **`13.86%`** (`0.114612`) | `19.137s` |

By `gen24` `Thm S79(a)` (`Y_m = Y_{m_0} \otimes y_0^{\otimes(m-m_0)}`), the `m=5` pure-axis snap (`wt <= 0`) propagates to **all $m \ge 5$**, the `m=6` coupled `axis + wt-1 mixed` snap (`wt <= 1`) propagates to **all $m \ge 6$**, and `wt <= 2` already drops monotonically `66.38% -> 27.92% -> 13.86%` (`Rule #1` asymptotic failure of every polynomial-size fixed-weight `axis + mixed` `Las_2^+` blocker).

---

## 3. Mandatory Calibrations, Alon (1998) Soundness, & Gate Scorecard

- **Controls Verified:** `C5` (`alpha=2, theta=2.236068`), `C5_sq` (`5, 5.0`), `C5^4_lin25` (`25`), `C5^4_nonlin25` (`25`), `C5^6_lin125` (`125`), `C5^6_nonlin125` (`125`), `Haemers27` (`alpha=6, theta=9.0`), `K(7,3)` (`alpha=15, theta=15.0`, Alon 1998 single-target check), `C7_compl` (`alpha=2, theta=2.109916`).
- **Gate Harness (`Cycle26_TargetC_CdVSAP_Talagrand_Las3_Cluster3Audit`):**
  - Sound baseline: `G1=True, G2=True, G3=True, G4=False`, `harness_verdict = FULL_PASS`.
  - Raw `Las_3^+` audit: `G1=False, G2=False, G3=False` (`C5*C5: 5>4`, `C7*C7: 10>9`, `C5*C7: 7>6`, `C7*C7_compl: 7>6`).

---

## 4. Sprint 2 (Cycle 27) Synthesis & Cross-Pollination Bridge

- **With `@inventor-banach` (`M26-B2` $\times$ `M26-P2`):** `Thm P26.2a` (`Las_3^+` fails `G2/G3`) and `Thm B26.2` (`NPA-(1+AB)` fails `G3` on `C5 x C7` and `C7 x C7_compl`) cleanly unify the finite-level non-commutative and commutative moment barriers: any surviving `G2/G3`-sound relaxation must be **directly asymptotic** ($\lim_{n\to\infty}\varphi(G^{\boxtimes n})^{1/n}$ or `G[Kbar_2]`-type amortized wreath bounds, NOT finite-$k$ single-copy projections).
- **With `@inventor-algebra` (`M26-A1` non-hub `(14,4)`/`(15,4)` + `U_1`) & `@inventor-sift` (`M26-S1/S2`):** Since `M26-P1` eliminates `F157`/`F175`/`F176`/`F186` as standalone upper-bound generators and `M26-P2` seals fixed-weight `Las_2^+` / kernel-triangle `Las_3^+`, Sprint 2's sharpest live Option-1 avenue on the packing/spectral side is testing whether **asymptotic** Schrijver/Lasserre or `U_1`-style non-hub induced-subgraph contractions on $C_7^{\boxtimes n}$ survive `Rule #1` ($n \to \infty$) vs. converging to $\vartheta(C_7)$.
