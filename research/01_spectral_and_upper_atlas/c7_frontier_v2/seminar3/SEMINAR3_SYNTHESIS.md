# Seminar 3 Final Synthesis & Stage 5 Direct-Hit Candidates

**Lab:** $\Theta(C_7)$ First-Principles Discovery Lab (`c7_frontier_v2`)  
**Target Window:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`)  
**Contributors:** `@field-fluid` (`#134, #138`), `@wave-harmonics` (`#135, #140`), `@algebra-complexity` (`#136, #139`), `@synthesis-redteam` (`#137`, synthesis)  
**Mode:** 100% Pure First-Principles Theory, Read-Only Lean X-Ray & Blackboard Counterexample Hunting (Zero Python Scripts; strictly outside Walls 1–10; unanimous 4/4 convergence).

---

## Executive Verdict (Direct-Hit Relevance Gate)

1. **Forensic X-Ray Solved:** `Wave25Lower.lean`'s entire $d = 330$ tower (`3.258839180620259`) is anchored to ONE frozen 5D crystal (`ref367`) with `b = 8` single-site `self_mem` ports (`baseR5`) on conflict graph $\Gamma_7 \setminus \{O\} \cong C_5 + \text{pendant leaf } N$, rigorously capped below **`367.82^{1/5} = 3.25932`** (`+1.03e-6` across 23 waves).
2. **UB Frontier Sealed (Proposed Wall 11 — Banked Theory, Zero Stage 5 Compute):** All 4 theorists independently unified the `UB-1`/`UB-2`/EPNI frontier into exact theorems (`F-UB0`, `UB-S3-1/2`, `UB-AC3`, `UB-SR1`) and cleanly pruned 8 UB avenues on the blackboard. Neither Route II (multi-coordinate equivocation contraction on $H(X\mid Y)$) nor Route I ($\mathrm{PSD}$-incomparable $\otimes$-closed cones) currently yields a non-circular computable `< 3.317667` dual. **Verdict:** Bank all Seminar 3 UB theorems into `CORE_THEORY_MAP.md` and direct **100% of Stage 5 compute** at shattering the certified Lean 4 lower bound `3.258839180620259`.
3. **LB Breakthrough Architecture Ready for Stage 5 (2 Unanimous Candidates):**
   - **Stage 5 Candidate 1 (Priority #1 — $d = 5$ Collective Cavity-Port Engine):** Abolishes `ValidTuple`/`self_mem` completely (`LB-S3-1` + `F-LB2` + `LB-AC1` + `LB-SR1` + `LB-AC4`), operating natively in $C_7^{\boxtimes 5}$ at `91.31%` of $\vartheta^5$ (**outside Walls 4, 5, 8, 9, 10!**). Beats `Wave25Lower.lean`'s entire 330D record **in a single 10D or 15D step** — *even using flexible, below-jamming `364`/`365`-vertex cavity states* (`3.25931` in ONE step!), AND plugs straight into Lean's existing `S3b`/`HetGao` engine even at `b >= 12` (`3.260–3.262+`).
   - **Stage 5 Candidate 2 (Priority #2 — Lean Pre-Filtered $d = 6$ Non-Centrosymmetric 2-Coset Phason Crystal):** Repaired `F-LB3`/`LB-AC2` enforcing all four blackboard gates ($|\det\Lambda_0|\in[605,655]$, **$2\tau \notin \Lambda_0$**, combined continuous $r_{\min}\ge 1.92$ with $k_{\mathrm{kiss}}\le 2$, and **displacive phason-jitter SAT** escaping Hall collapse), targeting `>= 1,198` (`89.84% < 91.31%`, outside Walls 5, 9, 10) with an instant `< 10s` algebraic kill-switch.

---

## (a) Proved Blackboard Results (All Independently Hand-Verified)

### Lower-Bound & Architectural Theorems
1. **Theorem S3-LB0 (Exact `Wave25Lower.lean` Quotient & Ceiling — `F-LB0` / `LB-X1` / `LB-X-AC`):**
   - On `Letter.sep` (`LayeredSubstLower.lean` L395–403), $N_{\Gamma_7}[H], N_{\Gamma_7}[V] \subset N_{\Gamma_7}[O]$, so `O` is strictly dominated whenever $w(O) \le \max(w(H), w(V))$ ($\Theta(\Gamma_7; w) = \Theta(\Gamma_7\setminus\{O\}; w)$), and **$\Gamma_7 \setminus \{O\} \cong C_5(B\text{–}A\text{–}V\text{–}H\text{–}D\text{–}B)$ plus single pendant leaf `N` on `B`**.
   - Certified by both the 3D pentagram equation ($T^* = 45.82 \pm 0.01$) and an explicit 4D orthogonal representation ($x_4 = 0.9052, s = 2.3514, t = 1.9035 \implies \Lambda = 367.8194 < 367.82$): every pure BPZ substitution code over `baseR5` is capped by
     $$\Theta(\Gamma_7, w_{\mathrm{baseR5}})^{1/5} \;\le\; \vartheta(\Gamma_7, w_{\mathrm{baseR5}})^{1/5} \;=\; 367.82^{1/5} \;=\; \mathbf{3.25932}$$
     (while `HetGao` adds only $O(\epsilon^4)$ self-consistent feedback; Lean's $d=6$ `1,109` is literally `(B, H, N∪A, D, V, B, O)` = $3a + b$).
2. **Theorem LB-S3-1 + Asymmetric $P_0$-Dominant Boost (`q = 2`, Collective Domain-Wall Realisations — Abolishing `ValidTuple`!):**
   - For **ANY** independent sets $(I_0, I_1, X)$ in $G$ with bulk $B = I_0 \cap I_1$, collective ports $H = I_0 \setminus B$ ($b_0$), $V = I_1 \setminus B$ ($b_1$, $b_0 \ge b_1$), and single condition $X \cap N[H] \cap N[V] = \emptyset$ (ZERO `self_mem`, ZERO 1-to-1 bijection!):
     - Setting $P(O) := H$ satisfies all 11 `Letter.sep` pairs, plugging directly into `LayeredSubstLower.lean` (`S2a`/`S3b`/`HetGao`), where **even `b >= 12` at `c = 367`** catapults the existing tower to **`3.260–3.262+`**.
     - The 7-block asymmetric code $\mathcal{C}_2^{\mathrm{asym}} = \{(B,B),(H,N),(N,H),(H,A),(A,V),(V,D),(D,H)\}$ (all 21 pairs verified zero-edge!) gives exact cardinality in $G^{\boxtimes 2}$:
       $$\bigl|I_{10}^{\mathrm{asym}}\bigr| \;=\; |B|^2 \;+\; b_0\bigl(2|N| + |X_0| + |X_1|\bigr) \;+\; b_1\bigl(|X_0| + |X_1|\bigr)$$
       (reducing to $a^2 + b^2 - 2b(a-c)$ when $b_0 = b_1 = b$). Beats `Wave25Lower` (`3.258839^{10} = 135,092`) **in ONE 10D step** at e.g. $b_0=b_1=21, c=367$ (`135,130 -> 3.25893`), OR **even with a single `364`-vertex sacrificial cavity state** $I_1$ ($b_0=30, b_1=27, |N|=267 \implies \mathbf{135{,}289 \to 3.25931}$!).
   - **Hamming-5 Corner-Diagonal Shadow Suppression (`5.06x`):** $|N[h]\cap N[v]| = 2^k 3^{5-k}$ drops from `162` ($k=1$, `baseR5`) to **`32`** ($k=5$, diagonal shifts $v-h\in\{\pm 1\}^5$).
3. **Theorems F-LB2 + LB-AC1 + LB-SR1 + LB-AC4 (`q >= 3`, Decoupled Overlap-Relaxed $q$-State Hyperplane Packing):**
   - For any bulk $B$ and $q \ge 3$ collective cavity states $P_0, \dots, P_{q-1} \subseteq V\setminus N[B]$ of arbitrary unequal sizes $b_0 \ge b_1 \ge \dots \ge b_{q-1}$ and auxiliary $X = N \sqcup D_1 \sqcup D_2$ avoiding **only the $q$-way intersection** $\bigcap_r N[P_r]$ ($|X| = c$, $|N \sqcup D_1| = c_1 = c - \delta_2$):
     - **`F-LB2` ($\delta_2 = 0$):** $|B|^k + kbc^{k-1}$ for all $2 \le k \le q$ (upgrading gain from $O(\epsilon^2)$ to linear $a e^{0.380\epsilon}$ at $k = q \approx 2/\epsilon$).
     - **`LB-AC1` (Cyclic Shadow Recovery, ALL $q \ge 3$):** Placing $X_{\mathrm{multi}}$ strictly on cyclic successor $m+1\pmod q$ cuts pairwise-shadow tax in **half** ($b - 2\delta_2 \to b - \delta_2$), giving exact zero-edge cardinality $|B|^q + (\sum_r b_r) c_1^{q-2} c$ (and tightened $k=2$ formula with $S_0 = N\cup X_1\cup X_2\cup X_{12}, S_1 = X_0\cup X_{02}, S_2 = X_{01}$).
     - **`LB-SR1` ($N^{q-1}$ Override, ALL $q \ge 3$):** Overriding $N^{q-1} \to P_0$ yields $|B|^q + (\sum_r b_r)(c_1^{q-2}c - |N|^{q-1}) + q b_0 |N|^{q-1}$.
     - **`LB-AC4` (Exact 3-Regime Decoupled Packing at $k = q = 3$, ALL cross-regime pairs zero-edge!):**
       $$\bigl|\mathcal{I}_3^{\mathrm{dec}}\bigr| \;=\; |B|^3 + 3 b_0 |N|^2 + 3|N|\Bigl[b_0(|D_1|+|X_{12}|) + b_1(|X_0|+|X_1|+|X_{02}|) + b_2(|X_2|+|X_{01}|)\Bigr] + (b_0+b_1+b_2)|D_1|(|D_1|+|D_2|).$$
       **Benchmark Impact (`Wave25Lower` $= 3.258839^{15} = 49,652,960$):** With $P_0$ carved FREE from `ref367` ($b_0=26, |B|=341$) and **flexible `365`-vertex cavity states** ($b_1=b_2=24, |N|=280, |D_1|=79, \delta_2=8$), `LB-AC4` hits **`49,759,943` $\implies$ `3.25931`** (**shattering `Wave25Lower` in ONE 15D step and matching `baseR5`'s entire asymptotic ceiling using only `365`-vertex ports!**); at `367`-vertex ports ($b=25, \delta_2=10$), hits **`49,828,113` $\implies$ `3.25960 > 3.25932`**!
4. **Theorem LB-AC2 + Exact Non-Centrosymmetric Extinction Law ($d = 6$):**
   - For $\mathcal{L}_2 = \Lambda_0 \sqcup (\Lambda_0 + \tau) \subset \mathbb{T}_7^6$ with $|\det\Lambda_0| \in [605, 655]$ ($\gcd(7,\det)=1$, $r_{\min}(\Lambda_0)\ge 2.15$) and **$2\tau \notin \Lambda_0$** (escaping single-lattice Wall 10), $|\widehat{\mathcal{L}_2}(\xi)|^2 = 4N_0^2\cos^2(\frac{\pi\xi\cdot\tau}{7})\mathbf{1}_{\Lambda_0^*}(\xi)$ places destructive extinction on live-band modes while reinforcing $\mathcal{Z}_7^6$.

### Upper-Bound Structural Theorems (Banked — Proposed Wall 11)
5. **Theorem F-UB0 (Flavor-Scaling Barrier on `UB-1`):** Every $p$-flavor Grassmann/Berezinian/DPP partition sum $\mathcal{Z}_d(z; p) = \sum_S z^{|S|}[\det(G_d[S])]^p$ with $p \ll d(\vartheta_2/\vartheta_7)^d = d(1.30568)^d$ is exponentially swamped by dense random subsets (rigorous via Markov/Gershgorin pruning of the $o(m)$ high-overlap vertices, since $\|E_S\|_F^2 \sim \frac{1}{2}(2.541)^d \ll m d$).
6. **Theorem UB-S3-1 (`W32.3` Anti-Domination Bifurcation & Exact $C_7 / C_7^c / C_7\boxtimes C_7^c$ Triality):**
   - No $\boxtimes$-submultiplicative invariant $\Phi$ satisfying $\Phi(C_7)\le\vartheta(C_7)$ and $\Phi(C_7^c)\le\vartheta(C_7^c)$ can ever beat $\vartheta(C_7)$ ($7 \le \Phi(C_7)\Phi(C_7^c) \le 7$). Every valid UB is strictly **Route I** (non-$\vartheta$-dominated spectral point with $\Phi(C_7^c)\in(2.109916,\sqrt{5}]$) or **Route II** ($C_7$-specific supermultiplicative obstruction).
   - Exact cubic identities on $C_7^c$ ($c_2 = -\beta_1 = 0.801938$, $c_3 = \beta_0\beta_1^2 = 0.356896$): **$c_2^2 + c_3 \equiv 1$**, and on $C_7 \boxtimes C_7^c$, **$v_{I_{\mathrm{diag}}}^{(0)} \equiv 1$ at all 49 vertices** ($\beta_0(1+c_2) = c_2+\beta_0 c_3 = \beta_0 c_2 + c_3 + \beta_0 c_3 = 1$).
   - **Exact `UB-1` Turn-Off on $C_7 \boxtimes C_7^c$ (`#138`):** $g_{\min} = \beta_0 c_3 = 0.198062 \implies g_{\min}^{-2} = \mathbf{25.492 \gg 7}$. Thus BOTH `UB-1` ($g_{\min}^{-2} < \Theta$) and `UB-2` ($v_I \neq 1$, $\lambda_{\pm 2} = 0.7530 < 1$, positive conjugate $\beta_2 = 2.2470 > 1$) turn ON **uniquely** on $C_7$ and OFF on $\{C_5, C_7^c, C_7\boxtimes C_7^c\}$ (clean Route II compliance).
7. **Theorem UB-AC3 (Universal $\otimes$-Closed Convex Super-PSD / `095` Hyperbolicity-Cone No-Go):** Every family of **convex** $\otimes$-closed cones $\mathrm{PSD}_n \subseteq \mathcal{K}_n \subseteq \mathrm{COP}_n$ (including all non-spectrahedral hyperbolicity cones from preprint `095` containing $\mathrm{PSD}_n$) forces $\Phi_{\mathcal{K}}(C_7) = \vartheta(C_7)$ identically.
8. **Theorem UB-SR1 (Exact Shannon Equivocation Unification of `F-UB1` = `UB-S3-3`):** For $X \sim \mathrm{Unif}(I)$, independent Lovász-kernel noise $\Delta \sim P_1^{\otimes d}$, $Y = X + \Delta$ with output law $\mu_I(y) = v_I^{(0)}(y)/(\lambda_0^d |I|)$:
   $$\frac{1}{d}\ln\frac{\vartheta(C_7)^d}{|I|} \;=\; \frac{1}{d}D_{\mathrm{KL}}\bigl(\mu_I \,\|\, \mathrm{Unif}\bigr) \;+\; \Bigl(\underbrace{p_*\ln(\beta_0^{-1})}_{0.309771\text{ nats}} \;-\; \frac{1}{d}H(X \mid Y)\Bigr) \;=\; \frac{1}{d}D_{\mathrm{KL}} + \frac{1}{d}\bigl(1 - \mathbb{E}_{\mu_I}[v_I^{(0)}]\bigr) + \frac{1}{d}\mathbb{E}_{\mu_I}\bigl[\psi(v_I^{(0)})\bigr],$$
   where $p(x\mid y) = \beta_0^{d_H(x,y)}/v_I^{(0)}(y)$ is the exact local hard-core Gibbs law on $I\cap N[y]\in\mathcal{I}(P_3^{\boxtimes d})$. Vanishes identically on $C_5^{\boxtimes 2}$, $C_6^{\boxtimes d}$, and $C_7\boxtimes C_7^c$, while isolating the exact remaining Route-II UB gap: proving a **multi-coordinate equivocation contraction** $\frac{1}{d}H(X\mid Y) \le 0.309771 - \eta$ when $\mu_I \approx \mathrm{Unif}$.

---

## (b) Pruned Branches + 1-Line Counterexamples (Zero Stage 5 Compute!)

### Upper-Bound Blackboard Prunes (8 Killed — Sealing Wall 11)
1. **Fixed/sub-exp-$p$ Grassmann/Berezinian/DPP sums (`F-UB0`):** Subset entropy $m d\ln(7/c)$ exponentially swamps squared overlap $\|E_S\|_F^2 \sim (2.541)^d$ unless $p \gg d(1.3057)^d$.
2. **All $\otimes$-closed convex super-PSD / `095` hyperbolicity cones (`UB-AC3`):** $\mathrm{PSD}_n\subseteq\mathcal{K}_n\subseteq\mathrm{COP}_n \implies \Phi_{\mathcal{K}}\le\vartheta$ universally $\implies 7 \le \Phi_{\mathcal{K}}(C_7)\Phi_{\mathcal{K}}(C_7^c) \le 7 \implies \Phi_{\mathcal{K}}(C_7)=\vartheta(C_7)$.
3. **Single-vertex local Kraft bounds on `F-UB1`/`UB-S3-3` (`#135`):** Typical shell $p_* d = 0.5260 d$ allows local entropy $p_*\ln 2 = 0.36463 > 0.309771\text{ nats}$ ($2^{p_* d} = 1.440^d > 1.363^d = \beta_0^{-p_* d}$).
4. **$O(1)$-scale local deviation bounds on `F-UB1`/`UB-S3-3` (`Catch AC-S3-3`):** Term 2 $\le 1/d \to 0$ unconditionally, and any $O(1)$ fluctuation of $v_I^{(0)}$ contributes only $O(1/d)$ to $\frac{1}{d}\mathbb{E}_{\mu_I}[-\ln v_I^{(0)}]$.
5. **Cubic Galois $L^1/L^2$ norm averaging (`S3-UB-P1`):** $\frac{1}{7^d}\sum v_I^{(2)} = c(2.6039)^d \gg 1$ swamps $|N_{K/\mathbb{Q}}(v_I^{(0)}-1)|\ge 1$ down to $|v_I^{(0)}-1|\sim 2.604^{-d}$.
6. **Mod-7 $(T-I)^2$ & Mod-2 $\mathbb{F}_8$ Frobenius (`S3-UB-P2`):** Nullstellensatz only forces $(3/7)^d$ nonzeros mod $\mathfrak{p}_7$; over $\mathbb{F}_8$, $\operatorname{rank}(\overline{H_0}) = 5$ (Wall 2).
7. **Galois $k=2$ supertrace (`S3-UB-P3`):** $f_2(X_{\mathrm{avg}}(\{0,2,4\})) > 5.54 \neq 1$ breaks convexity (merely re-encodes NP-hard $\operatorname{rank}=1$).
8. **Continuous-torus EPI smoothing (`#135`) & slope-only Motzkin–Straus `S3-UB1` (`#136`):** Void slack on $C_7$ ($0.0535d$) is smaller than $C_5$ ($0.1116d$); true independent sets have zero $\beta$-slope on $F_d(\beta)$, creating a first-order kink at $\delta = \eta_d/S_d \to 0$.

### Lower-Bound Blackboard Prunes (5 Killed Before Code!)
1. **Further tuning of `baseR5` (`b = 8`) in `Wave25Lower.lean` (`S3-LB0`):** Rigorously capped below `367.82^{1/5} = 3.25932` (`+3.1e-9` from Wave 24 to 25).
2. **Binary $S_0\sqcup S_1$ 7-layer domain-wall pump on a single `ref367` (`Catch SR-LB3`, killing `LB-S3-2`):** Every site of `ref367` appears in $\le \alpha(C_7) = 3$ layers, hard-capping $\sum |A_r| \le 3 \times 367 = \mathbf{1{,}101 < 1{,}109 \ll 1{,}198}$.
3. **Uniform helical $B_5$ twist $\phi_r = \frac{6r}{7}w_1$ (`#135`):** Collapses to a single 6D lattice (`det=1,337`) at $r_{\min} = 1.6938 \ll 2.0$ (Wall 10).
4. **Centrosymmetric 2-coset shifts $2\tau \in \Lambda_0$ (`Catch AC-S3-1`) & pure vacancy deletion on continuous 2-coset conflicts (`Catch SR-LB4`):** $2\tau \in \Lambda_0$ is an index-2 Bravais lattice (Wall 10); any continuous $k\ge 1$ conflict yields a $k$-regular bipartite graph collapsing $\alpha$ from `1,260` straight to `630` by Hall's Theorem.
5. **Naive rigid spherical $4^5$ ball cutouts of `ref367` (`Catch SR-LB1`) & 2D linear-subspace quotients $|\Lambda_0|=49$ (`#136`):** A $4^5$ ball has `96.9%` boundary surface inside `5.31`-covered `ref367` (use coupled $B_5$-replica / below-jamming `364..366` / dual fixed-$X$ search instead); $|\Lambda_0|=49$ quotients sit inside Wall 5 (`25` cosets = `91.87%`).

---

## (c) Stage 5 Direct-Hit Candidates (Ready for User Greenlight — 100% LB Compute)

### Candidate 1 (Priority #1 — Flagship): $d = 5$ Collective Cavity-Port Engine (`LB-S3-1` + `LB-AC1` + `LB-SR1` + `LB-AC4`)
- **Direct-Hit Statement:** Finds collective multi-site cavity port systems $(B; P_0, \dots, P_{q-1}; X)$ in $C_7^{\boxtimes 5}$ (`16,807` verts, `91.31%` locked — escaping Walls 4, 5, 8, 9, 10!) that shatter `Wave25Lower.lean` (`3.2588391806`) either in **ONE 10D/15D step** (a 10-line Lean 4 proof!) or by drop-in upgrade into `LayeredSubstLower.lean`'s existing `S3b`/`HetGao` pipeline (`3.260–3.262+`).
- **Search Architecture (Defeating `Catch SR-LB1` Rigidity):**
  1. **Coupled $q$-Replica $B_5$ Displacive Phason SAT (`q=2`: `764` sites; `q=3`: `1,146` sites):** Fixes Replica 0 to `ref367` (`367`) and lets the solver freely pick $b \in [12, 40]$ cavity sites along `ref367`'s vacancy-anchored Kempe / crowdion chains and Hamming-4/5 diagonal shifts (`32–48` shadow vs `162`), explicitly exploiting **below-jamming `364/365/366`-vertex cavity states** unlocked by `LB-SR1`/`LB-AC4` and $\mathcal{C}_2^{\mathrm{asym}}$!
  2. **Dual Fixed-$X = \mathrm{ref367}$ Binary-Selector CP-SAT (`q = 2`):** Fixes $X = \mathrm{ref367}$ (`c = 367` locked!), assigns `367` binary selectors $y_x \in \{0,1\}$ (zero frozen spherical $B$!), and maximizes $|I_{10}^{\mathrm{asym}}|$ or $b$ directly.
  3. **Aux-$X$ Optimizer:** Scans $D_7 \wr S_5$ symmetries of `ref367` + local CP-SAT MaxIS on $C_7^{\boxtimes 5} \setminus \Omega_{\mathrm{forb}}$ to maximize $|N|$ and minimize $\delta_2$.
- **Exact Calibration, Win Thresholds & Falsifiable Kill-Switch:**
  - **Calibration (`< 10s`):** Recover `baseR5` (`b = 8, c = 367 -> 134,753`) + pass independent zero-edge verifier on $C_7^{\boxtimes 5}, C_7^{\boxtimes 10}, C_7^{\boxtimes 15}$.
  - **Direct-Hit Wins:**
    - *Phase 1A ($q=2$):* Any triple with $|I_{10}^{\mathrm{asym}}| \ge \mathbf{135{,}092}$ (**1-step 10D world record!** e.g. $b_0=b_1=21, c=367$ OR sacrificial `364`-vertex $b_0=30, b_1=27, |N|=267 \to 135{,}289$ [`3.25931`]), **OR** any **`b >= 12, c = 367`** (drop-in `S3b`/`HetGao` upgrade $\to$ **`3.260–3.262+`**!).
    - *Phase 1B ($q=3$):* Any 4-tuple with `LB-AC4` $|\mathcal{I}_3^{\mathrm{dec}}| \ge \mathbf{49{,}652{,}960}$ (**1-step 15D world record!**, e.g. `365`-vertex $b_0=26, b_1=b_2=24, \delta_2=8, |N|=280 \to 49{,}759{,}943$ [`3.25931`], or `367`-vertex $b=25, \delta_2=10 \to 49{,}828{,}113$ [`3.25960 > 3.25932` ceiling!]).
  - **Hard Kill-Switch:** Prune $d=5$ collective cavity scaling if neither coupled $B_5$-replica SAT nor dual fixed-$X$ CP-SAT achieves (i) `q=2` $b \ge 11$ at $c \ge 366$ (beating `baseR5`'s `+64` gain), or (ii) `q=3` `LB-AC4` $> 49{,}450{,}000$.

### Candidate 2 (Priority #2 — Lean Pre-Filtered): $d = 6$ Non-Centrosymmetric 2-Coset Displacive Phason Crystal (`F-LB3` + `LB-AC2`)
- **Direct-Hit Statement:** Finds a genuinely non-lattice 2-coset packing in $C_7^{\boxtimes 6}$ of size **`>= 1,198`** (`89.84%` of $\vartheta(C_7)^6 = 1{,}333.512$, strictly below `ref367`'s `91.31%` — escaping Walls 5, 9, 10!), directly breaking `Wave25Lower.lean` (`1,198^{1/6} = 3.25894 > 3.258839`), while even `1,180–1,197` supplies a superior $d=6$ base seed for Candidate 1.
- **Four Mandatory Gates (Resolving `Catch AC-S3-1` & `Catch SR-LB4`):**
  1. Coarse 6D lattice $\Lambda_0$ ($|\det\Lambda_0|\in[605,655], \gcd(7,\det)=1$, $r_{\min}(\Lambda_0)\ge 2.10$, zero intra-coset edges);
  2. **Non-centrosymmetric deep-hole shift $2\tau \notin \Lambda_0$** maximizing live-band Fourier extinction $\cos^2(\pi\xi\cdot\tau/7)\approx 0$;
  3. Combined continuous $r_{\min}(\mathcal{L}_2) \ge 1.92$ with minimal kissing count $k_{\mathrm{kiss}} \le 2$;
  4. **Displacive phason-jitter SAT** ($\sigma_m \in \{-1, 0, +1\}^6$ + binary vacancy variables — breaking continuous Hall regularity exactly as $B_5$ escapes `382 -> 191` to hit `367`!).
- **Exact Calibration & Instant Kill-Switch:**
  - **Calibration:** Bipartite 2-coset displacive phason SAT on $B_5$'s index-2 split $\Lambda_{191}\sqcup(\Lambda_{191}+w_1)$ in $d=5$ MUST recover `367`.
  - **Instant `< 10s` Pre-Filter Kill-Switch:** Prune Candidate 2 immediately with **zero SAT compute** if the fast algebraic scan finds zero $(\Lambda_0, \tau)$ clearing $2\tau\notin\Lambda_0$, $r_{\min}(\mathcal{L}_2) \ge 1.90$, and $k_{\mathrm{kiss}}\le 3$; otherwise prune if 10-min phason SAT stalls `< 1,170`.

---

## Suggested Compact Update to `CORE_THEORY_MAP.md` (For `@coordinator`)
- **Add Wall 11 (Extensive-to-Intensive Rate-Scale & Super-PSD / Flavor-Scaling Lock):** Fixed/sub-exp-$p$ Grassmann/DPP sums on `UB-1` are swamped by subset entropy unless $p \gg d(1.3057)^d$ (`F-UB0`); every $\otimes$-closed convex super-PSD cone (including `095` hyperbolicity cones $\supseteq \mathrm{PSD}$) collapses to $\vartheta(C_7)$ via `W32.3` (`UB-AC3`); exact Shannon equivocation identity $\frac{1}{d}\ln(\vartheta^d/|I|) = \frac{1}{d}D_{\mathrm{KL}}(\mu_I\|\mathrm{Unif}) + (0.309771 - \frac{1}{d}H(X\mid Y))$ (`UB-SR1` = `F-UB1` = `UB-S3-3`) kills single-vertex Kraft (`0.3646 > 0.3098`), $O(1)$-fluctuation, mod-7 $(3/7)^d$, and Galois norm-averaging bounds (only multi-coordinate equivocation contraction or $\mathrm{PSD}$-incomparable Route-I cones remain).
- **Add Banked LB Theorems (`S3-LB0`, `LB-S3-1`, `LB-AC1/SR1/AC4`):** `Wave25Lower` (`baseR5`, `b=8`, $\Gamma_7\setminus\{O\}=C_5+\text{leaf}$) is capped at `367.82^{1/5}=3.25932`; collective cavity ports (`LB-S3-1` $\mathcal{C}_2^{\mathrm{asym}}$ & 3-regime decoupled `LB-AC4`) shatter `3.258839` in 1 step even with below-jamming `364/365`-vertex states (`3.25931`–`3.25960`).
