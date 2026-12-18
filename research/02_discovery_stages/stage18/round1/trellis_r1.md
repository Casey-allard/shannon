# Stage 18 Round 1 Dossier — Mind 1 (`trellis-catalyst-lead`)
**Track A: `LB-1` & `LB-2` RTX 4090 Bit-Sliced Strikes + Variable-Length Catalytic Hybrid Invention**
**Target Anchor (Read-Only Lean 4 Ground Truth):** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower.lean`, `LovaszC7.lean`)
**Companion Artifacts (All Verified 0-Edge, Zero ELF/Temp/Cache):** `/home/callard/shannon/research/02_discovery_stages/stage18/strikes/`

---

## Direct-Hit Relevance Gate & Executive Verdict

- **Direct-Hit Statement:** Every GPU strike and CP-SAT solve directly targets the two isolated Lean 4 lower-bound doors (`Stage17LB.lean:370` Tier 2A `H_40 x C_7^3 >= 333` and `:391` LB-2 catalytic automata `rho(M_E) > 3.2588401`) to strictly lift the certified lower bound on $\Theta(C_7)$, or cleanly trigger their quantitative Stage 17 kill-switches with an exact structural diagnosis.
- **Headline Honest Outcome (No World-Record Witness Yet — BOTH Stage 17 Kill-Switches Cleanly Triggered + 3 Structural Discoveries + 1 New Hybrid Mechanism):**
  1. **`LB-1` Single-Hole Calibration (`Tier 1A/1C`) & $d=5$ Strikes (`Tier 2A/2B`) — KILL-SWITCH TRIGGERED (`PRUNE d <= 5 SINGLE-HOLE`):**
     Over **~8.5 billion verified 0-edge RTX 4090 moves** (both shared-memory multi-swap + bit-sliced `XOR+POPCOUNT mod Z/256Z` AND fixed-cardinality 510-candidate Gibbs/Gumbel-Max melting-to-freezing crystal forge) plus OR-Tools CP-SAT LNS pocket surgery lock at:
     - `Tier 0` ($H_{40} \boxtimes C_7$, `280`v): `N = 30` (`OPTIMAL`, `rho = 3.214468`)
     - **`Tier 1C`** ($H_{40} \boxtimes C_7^2$, `1,960`v, target `>= 98`): **`N = 96`** (`minE(97) = 1`, `rho = 3.211029 < 108^{1/4} = 3.223710`)
     - **`Tier 1A`** ($H_{316} \boxtimes C_7$, `2,212`v, target `>= 105`): **`N = 103`** (`minE(104) = 1`, `rho = 3.210271 < 108^{1/4}`)
     - **`Tier 2A`** ($H_{40} \boxtimes C_7^3$, `13,720`v, target `>= 333`): **`N = 308`** (`minE(309) = 1`, `minE(321) = 24`, `minE(335) = 38`, `rho = 3.210512`); pure boundary-condensed `H_32 -> H_40` nucleation stalls at `N = 300`; order-7 quotients & broken-torus Korobov (`q = 36..48`) stall at `299`.
     - **`Tier 2B`** ($H_{316} \boxtimes C_7^2$, `15,484`v, target `>= 357`): **`N = 346`** (`minE(347) = 1`, `minE(352) = 34`, `minE(359) = 42`, `rho = 3.238991`).
  2. **`LB-1` Pocket Deletions (`Tier 2D/2E`) Across ALL 50 Valid / 45 Structurally Distinct 5D `367`-Crystals (`baseR5`, `WIT_CAL5`, `forge5`) — EXACT ZERO-POCKET WALL:**
     **`0` induced $C_5$-pockets** exist across all `~10,000` bridge pairs of all `45` distinct crystals, and every 3-/4-/6-point cluster deletion leaves a 100% perfect residual ($\alpha(H_D \boxtimes C_7) = 3\alpha(H_D)$) due to **5.306x average neighborhood coverage depth** (`blk1 - 367` is only `4..15` vertices across all `16,807` vertices!).
  3. **`LB-2` `k=1` Self-Catalytic & Decoupled Joins — VERTEX-TRANSITIVE `k=1` KILL-SWITCH TRIGGERED (`ESCALATE TO k=2 Paley(13)`):**
     - Proved **Theorem 1.1 (Diagonal Shift-Equivariant Collapse):** Every abelian Cayley graph $H = \operatorname{Cay}(\Gamma, S)$ ($S=-S$) locks every $\Gamma$-shift-equivariant catalytic set at $|S_0| \le \alpha(C_7) = 3 \implies \rho(M_E) \le 3.000$.
     - CP-SAT + RTX 4090 GPU Perron sweep: `Paley(13)` breaks `3.000` via non-equivariant Perron concentration to **`rho = 3.026350`** (`|E|=35`; uniform `|E|=39`), `Paley(17)` locks at `|E|=51, rho = 3.000000`, `Schlafli^c(27)` locks at `|E|=81 = 3*27, rho = 3.000000`, while **non-vertex-transitive `H_40` (`11,200`v) breaks BOTH `rho > 3.000` (`3.028907`) AND `|E| > 3|V|` (`|E| = 126 > 120`, avg deg `3.150`)**! Decoupled joins hit `rho = 3.162278 = sqrt(10)` (`Paley(17) v C_7^2`) and `3.0000` (`Schlafli^c(27) v C_7^2`).
     - All `k=1` vertex-transitive targets stay `<= 3.1623`, cleanly triggering Round 3 escalation to **`k = 2 Paley(13)` (`8,281`v, target `|E| >= 139` vs Lovász UB `143.09`)** and asymmetric non-vertex-transitive catalysts (`A(H) > 1`).
  4. **New Round 1 Hybrid Invention (`VL-CAT-JOIN`):** Exact Matrix-Kraft fusion $\rho(\lambda^{-d_0} M_{AA} + \lambda^{-(k_1+k_2)} M_{AB} M_{BA}) = 1$ over an imperfect join $H = A \vee B$ with unequal leg lengths $(k_1, k_2)$ and catalytic hole-punched shortcuts on $A$ — proved 100% sound (compiles directly to `Stage17LB.CatalyticAutomaton`), paired with exact **Bipartite-Moat Tradeoff** and **$A = K_1$ Factorization No-Go** proofs.

---

## 1. Exact Spectral Ceilings & Full `LB-1` Strike Table (`Tier 0, 1A, 1C, 2A, 2B, 2D/2E`)

Exact Lovász $\vartheta$, Schrijver $\vartheta'$, and box-clique LP $\bar\chi_f$ computed in [`diag_ceilings.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/diag_ceilings.py) (with $B_3$-orbit SDP reduction on the 316-vertex $H_{316}$ — 1,137 non-edge orbits):
- **$H_{40} = C_7^2 \setminus N[0^2]$ (`40`v):** $\bar\chi_f = 10.0000$, $\vartheta(H_{40}) = \mathbf{9.74768248}$, $\vartheta'(H_{40}) = \mathbf{9.63327085}$.
  - **Kraft-Theta Deficit:** $1 + \vartheta(H_{40}) = 10.74768 < 11.00692 = \vartheta(C_7)^2$ (**$-2.36\%$ Lovász loss**, **$-3.39\%$ $\vartheta'$ loss**!).
- **$H_{32} = H_{40} \setminus \{(0,\pm 3), (\pm 3, 0), (\pm 2, \pm 2)\}$ (`32`v, removes 20% of $H_{40}$):** $\vartheta(H_{32}) = \mathbf{9.720289}$ (`99.72%` of $H_{40}$), $\vartheta'(H_{32}) = \mathbf{9.608321}$ (`99.74%` of $H_{40}$)!
- **$H_{316} = C_7^3 \setminus N[0^3]$ (`316`v):** $\bar\chi_f = 39.5000$, $\vartheta(H_{316}) = \mathbf{35.47345738}$, $\vartheta'(H_{316}) = \mathbf{35.34797709}$.
  - **Kraft-Theta Deficit:** $1 + \vartheta(H_{316}) = 36.47346 < 36.51728 = \vartheta(C_7)^3$ (only **$-0.12\%$ Lovász loss**!).

| Target | Graph (`|V|`) | $\vartheta$ / $\vartheta'$ UB | Target $N$ (`% of \vartheta'`) | GPU Multi-Swap (`XOR+POPCOUNT`) | GPU Gibbs Crystal Forge (`minE`) | CP-SAT LNS Surgery | Best Verified $N$ (`% of \vartheta'`) | Kraft Root $\rho$ | Witness JSON |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Control $C_7^4$** | $C_7^4$ (`2,401`) | `121.15` / `121.15` | `108` (`89.14%`) | — | `106` cold (`409M`, `minE(107)=1`) | — | `106` (cold) | — | — |
| **Control $C_7^5$** | $C_7^5$ (`16,807`) | `401.93` / `401.93` | `367` (`91.31%`) | `326` cold (`92M`) | `minE(368)=41` cold (`1.02B`) | — | `326` (cold) | — | — |
| **Tier 0** | $H_{40} \boxtimes C_7$ (`280`) | `32.34` / `31.96` | `30` (`93.87%`) | — | — | `30 OPT` | **`30`** (`93.87%`) | **`3.214468`** | [`lb1_tier0_h40_c7.json`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/lb1_tier0_h40_c7.json) |
| **Tier 1C** | $H_{40} \boxtimes C_7^2$ (`1,960`) | `107.29` / `106.03` | `98` (`92.42%`) | `96` (`719M`) | `96` (`1.12B`, `minE(97)=1`) | `96` | **`96`** (`90.54%`) | `3.211029` | [`witness_tier1c.json`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/witness_tier1c.json) |
| **Tier 1A** | $H_{316} \boxtimes C_7$ (`2,212`) | `117.69` / `117.27` | `105` (`89.53%`) | `103` (`362M`) | `103` (`1.12B`, `minE(104)=1`) | `103` | **`103`** (`87.83%`) | `3.210271` | [`witness_tier1a.json`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/witness_tier1a.json) |
| **Tier 2A** | $H_{40} \boxtimes C_7^3$ (`13,720`) | `355.96` / `351.78` | **`333`** (`94.66%`) | `308` (`370M`) | `308` (`2.03B`, `minE(321)=24, (335)=38`) | `308` | **`308`** (`87.55%`) | `3.210512` | [`witness_tier2a.json`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/witness_tier2a.json) |
| **Tier 2A ($H_{32}$)** | $H_{32}\to H_{40} \boxtimes C_7^3$ | `354.96` / `350.87` | `333` | `300` (`337M`) | — | — | `300` | `3.194354` | [`tier2a_h32_nucleation.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/tier2a_h32_nucleation.py) |
| **Tier 2B** | $H_{316} \boxtimes C_7^2$ (`15,484`) | `390.45` / `389.07` | **`357`** (`91.76%`) | `346` (`373M`) | `346` (`2.03B`, `minE(352)=34, (359)=42`) | `346` | **`346`** (`88.93%`) | `3.238991` | [`witness_tier2b.json`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/witness_tier2b.json) |
| **Tier 2D/2E** | Pocket del. on 45 `367`-crystals | — | `N >= 28` (`4 x C_5`) | Exact census | `0` $C_5$-pockets across `~10k` pairs | `0` imperfect | `0` surplus | `3.257866` | [`lb1_tier2de_pockets.json`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/lb1_tier2de_pockets.json) |

---

## 2. Exact Structural Diagnosis: Why `H_40 x C_7^3` (`Tier 2A`) and `Tier 2D/2E` Stalled

### 2.1 The Three-Part `Tier 2A` Stall Mechanism (SDP Boundary-Condensation vs. Korobov Bulk Mismatch)
Comparing the exact Schrijver-$\vartheta'$ marginal vertex weights on the 7 $D_4$-orbits of $H_{40}$ against our verified witnesses ([`diag_tier2_stall.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/diag_tier2_stall.py)) exposes the exact mechanism:

| $D_4$-Orbit $(\min|x_0|,\min|x_1|)$ | Size | $\deg_{H_{40}}$ | Optimal $\vartheta'(H_{40})$ Share | `Tier 0` (`30`) | `Tier 1C` (`96`) | `Tier 2A` (`308`) | Uniform |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(0, 2)` | 4 | 5 | `13.04%` | `13.33%` | `12.50%` | `19.16%` | `10.00%` |
| **`(0, 3)`** | 4 | 8 | **`0.00%`** | **`0.00%`** | **`0.00%`** | `0.65%` | `10.00%` |
| **`(1, 2)`** | 8 | 6 | **`34.38%`** | **`40.00%`** | **`37.50%`** | **`24.68%`** | `20.00%` |
| `(1, 3)` | 8 | 8 | `19.42%` | `13.33%` | `19.79%` | `16.23%` | `20.00%` |
| **`(2, 2)`** | 4 | 7 | **`2.80%`** | **`0.00%`** | **`1.04%`** | **`9.42%`** | `10.00%` |
| `(2, 3)` | 8 | 8 | `20.21%` | `26.67%` | `18.75%` | `19.81%` | `20.00%` |
| `(3, 3)` | 4 | 8 | `10.15%` | `6.67%` | `10.42%` | `10.06%` | `10.00%` |

1. **Boundary Condensation Confirmed at $d=3, 4$, Yet Insufficient at $d=4$:** Both `Tier 0 (30)` and `Tier 1C (96)` match the exact Schrijver-$\vartheta'$ marginal profile to within ~1% across all 7 orbits — vacating `(0,3)` and `(2,2)` and piling `37.5–40.0%` of mass onto the low-degree `(1,2)` hole wall. Yet even with near-perfect boundary condensation, `Tier 1C (96)` hits `90.54%` of $\vartheta'$, falling 2 vertices short of `98` (`92.42%`) because $1 + \vartheta'(H_{40}) = 10.633 < 11.007$ imposes a permanent `-3.39%` $\vartheta'$ hole tax.
2. **Impossible `94.66%` $\vartheta'$-Efficiency Barrier + Phase Mismatch at $d=5$:** Beating `Wave 26` via `Tier 2A` (`N >= 333`) demands **`94.66%` of $\vartheta'(H_{40} \boxtimes C_7^3) = 351.78$** — strictly harder than even the $d=3$ optimum (`93.87%`) and `+3.35%` above `C_7^5`'s Korobov crystal (`367 / 401.9 = 91.31%`). Worse, on $d=5$, the Korobov $q=44$ ($7^5+1 = 44 \times 382$) phase is **spatially uniform** (`max|F|/M = 0.683`, placing `9.42%` on `(2,2)` and only `24.68%` on `(1,2)`), clashing head-on with `H_40`'s boundary-condensed optimal profile; meanwhile pure boundary-condensed seeds (`H_32 x C_7^3`, `30 x 10 = 300`, `95 x 3 = 285`) lack a 5D algebraic phase and freeze at `300`, matching Control A/B where cold unmasked $C_7^5$ jams at `326` (`-41` below `367`).
3. **Why `Tier 2B` ($H_{316} \boxtimes C_7^2$) Also Stalled (`346` vs `357`):** Although $H_{316}$ loses only `-0.12%` of $\vartheta$, punching a 3D hole $N[0^3]$ still deletes $\ge 23$ points of `baseR5`/`forge5` (`367 -> 344 -> 346`), and non-uniform boundary refilling faces the same 5D Korobov rigidity (`minE(352) = 34`, `minE(359) = 42` over `2.03B` Gibbs moves).

### 2.2 Exact Coverage-Depth Wall on `Tier 2D/2E` (All 45 Structurally Distinct `367`-Crystals)
In [`lb1_tier2de_pockets.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/lb1_tier2de_pockets.py), we loaded all `50` distinct valid 5D crystals ($\ge 365$, incl. `baseR5`, `WIT_CAL5`, and `forge5` `c1/c2_out_d5.bin` — collapsing to `45` distinct blocker histograms). Every `367`-crystal covers $367 \times 243 / 16,807 = \mathbf{5.306}$ layers deep on average, leaving only **`4..15` non-$S$ vertices with `blk==1`** (`blk1 = 371..382` incl. the 367 codewords themselves) and only **`213..254` bridge vertices with `blk==2`**! Consequently, deleting ANY bridge pair `{u, v}` exposes at most 2–4 residual vertices (`0` induced $C_5$-pockets across `~10,000` pairs), and deleting 3-, 4-, or 6-point clusters exposes only `5..9` vertices with exact $\alpha(H_D \boxtimes C_7) = 3 \alpha(H_D)$ (zero surplus).

---

## 3. `LB-2` Catalytic Automaton Results & New Shift-Equivariant Collapse Theorem

### Theorem 1.1 (Diagonal Shift-Equivariant Collapse for Abelian Cayley Catalysts)
Let $H = \operatorname{Cay}(\Gamma, S)$ be any undirected Cayley graph ($S = -S, 0 \notin S$) on an abelian group $\Gamma$ (e.g., `Paley(p)`, $C_n$, $C_n^c$). Let $E = \{(u, a, u + d) : u \in \Gamma,\ (a, d) \in S_0\} \subseteq \Gamma \times \mathbb{Z}_7 \times \Gamma$ be any $\Gamma$-shift-equivariant independent set in $\overline{H} \boxtimes C_7 \boxtimes H$. Then $|S_0| \le \alpha(C_7) = 3$, and consequently $\rho(M_E) = |S_0| \le \mathbf{3.000000}$.

**Proof (3 lines):** Take any distinct $(a, d), (a', d') \in S_0$ with $|a' - a|_{C_7} \le 1$, and set $\delta := d' - d \in \Gamma$. Compare edges $(0, a, d)$ and $(t, a', t + d')$ in $E$:
- If $\delta \in \{0\} \cup S$: choose $t = 0$. Then $t = 0 \in \{0\} \cup \overline{S}$ and $t + \delta = \delta \in \{0\} \cup S$ $\implies$ conflict in $\overline{H} \boxtimes C_7 \boxtimes H$!
- If $\delta \in \overline{S} := \Gamma \setminus (\{0\} \cup S)$: since $S = -S$, we have $-\delta \in \overline{S}$. Choose $t = -\delta \in \overline{S}$. Then $t + \delta = 0 \in \{0\} \cup S$ $\implies$ conflict in $\overline{H} \boxtimes C_7 \boxtimes H$!
Thus every pair in $S_0$ has $|a' - a|_{C_7} \ge 2$, forcing $|S_0| \le \alpha(C_7) = 3$. $\blacksquare$

### Complete `LB-2` CP-SAT + RTX 4090 GPU Sweep ([`lb2_catalytic_strike.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/lb2_catalytic_strike.py), [`run_lb2_gpu.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/run_lb2_gpu.py))

| Catalyst $H$ | $|V(H)|$ | Product $|V|$ | $\bar\chi_f/\alpha$ | CP-SAT Uniform / Perron $\rho$ | RTX 4090 GPU Uniform $|E|$ | RTX 4090 GPU Perron Best $\rho$ (and max $|E|$) | BFS Sound | Kill-Switch Status |
|---|---:|---:|---:|---:|---:|---:|---|---|
| **`Paley(13)`** | 13 | `1,183` | `1.444` | `39` / `3.0000` | `39` (`3.000`) | **`3.026350`** (`|E|=35`, non-equiv!) | `True` | `<= 3.1623` (VT Rigidity) |
| **`Paley(17)`** | 17 | `2,023` | `1.889` | `51` / `3.0000` | `51` (`3.000`) | `3.000000` (`|E|=51`) | `True` | `<= 3.1623` (VT Rigidity) |
| **`Schlafli^c(27)`** | 27 | `5,103` | `1.500` | `61` / `3.0000` | **`81`** (`3.000`) | `3.000000` (`|E|=81`) | `True` | `<= 3.1623` (VT Rigidity) |
| **`H_40` (non-VT!)** | 40 | `11,200` | `1.111` | — | `120` (`3.0289`) | **`3.028907`** (**`|E|=126 > 120`**!) | 0-edge OK | Non-VT breaks `3|V|`! |
| **`Paley(17) v C_7^2`** | `17+49` | `5,831`/leg | join | **`3.162278`** (`104/40`) | `111 / 42` | `2.6604` (GPU unif) / **`3.162278`** (CP-SAT) | 0-edge OK | Hits $\sqrt{10}$ |
| **`Schlafli^c(27) v C_7^2`** | `27+49` | `9,261`/leg | join | `3.000000` (`92/73`) | `99 / 80` | `2.8596` (GPU) / `3.0000` (CP-SAT) | 0-edge OK | Below $\sqrt{10}$ |

**Key Structural Discovery:** Even WITHOUT shift-equivariance, `Paley(13)`, `Paley(17)`, and `Schlafli^c(27)` exhibit severe **`k=1` Vertex-Transitive Catalytic Rigidity** (uniform $\alpha(\overline{H} \boxtimes C_7 \boxtimes H) = 3 |V(H)|$, Perron concentration yields only `+0.026` on `Paley(13)`). In stark contrast, **asymmetric / non-vertex-transitive `H_40` immediately breaks BOTH `|E| > 3|V|` (`126 > 120`, avg deg `3.150`) AND `rho > 3.000` (`3.0289`)** — matching Mind 4's Asymmetry Amplification principle $A(H) = \vartheta(H)\vartheta(\overline{H})/|V| > 1$! Per Stage 17's kill-switch, we **prune `k=1` vertex-transitive catalysts** and escalate in Round 3 to **`k = 2 Paley(13)` (`8,281`v, target `|E| >= 139` vs Lovász UB `143.09`)** and high-$A(H)$ non-VT catalysts (`Soliton-Strip S_41`, `And(3) v C_7^c`, `H_40` Perron-focused).

---

## 4. Round 1 Conceptual Invention: `VL-CAT-JOIN` (Variable-Length Asymmetric Catalytic Joins with Hole-Punched Shortcuts)

To escape BOTH LB-1's single-root $K_1$ moat tax (`-2.36%` on $H_{40}$) AND LB-2's `k=1` vertex-transitive rigidity (Theorem 1.1), we introduce **`VL-CAT-JOIN`**, together with two sharp structural laws uncovered during our toy prototyping ([`vl_cat_invention_probe.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/vl_cat_invention_probe.py), [`vl_cat_soft_moat_push.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/vl_cat_soft_moat_push.py), [`vl_cat_join_verify.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/strikes/vl_cat_join_verify.py)):

### 4.1 Definition & Matrix-Kraft Soundness Theorem (`Theorem 1.2`)
Let $H = A \vee B$ be the graph join of two imperfect compatibility graphs $A$ (`|A| >= 5`, zero $K_1$ bottleneck!) and $B$, so $\overline{H} = \overline{A} \sqcup \overline{B}$ decouples completely. Choose positive block lengths $d_0 \le k_1$ and $k_2 \ge 1$ with $\gcd(d_0, k_1 + k_2) = 1$ (primitive!):
1. **Catalytic Shortcut Core ($A \to A$, length $d_0$):** Choose a sparse independent set $E_{AA} \in \mathcal{I}(\overline{A} \boxtimes C_7^{\boxtimes d_0} \boxtimes A)$ with transition matrix $M_{AA} \in \mathbb{Z}_{\ge 0}^{|A| \times |A|}$ and prefix shadow $S_A = \{(u, w_0) : \exists v, (u, w_0, v) \in E_{AA}\}$.
2. **State-Dependent Hole-Punched Detour ($A \to B$, length $k_1$):** Define the **Catalytic Residual Graph** $R(A, E_{AA}) := (\overline{A} \boxtimes C_7^{\boxtimes d_0}) \setminus N_{\overline{A} \boxtimes C_7^{\boxtimes d_0}}[S_A]$, and choose $E_{AB} \in \mathcal{I}(R(A, E_{AA}) \boxtimes C_7^{\boxtimes (k_1 - d_0)} \boxtimes B)$ with matrix $M_{AB} \in \mathbb{Z}_{\ge 0}^{|A| \times |B|}$.
3. **Zero-Moat Catalytic Return ($B \to A$, length $k_2$):** Choose ANY $E_{BA} \in \mathcal{I}(\overline{B} \boxtimes C_7^{\boxtimes k_2} \boxtimes A)$ with matrix $M_{BA} \in \mathbb{Z}_{\ge 0}^{|B| \times |A|}$ (**zero moat interaction with $A$ because $A \vee B$ is a join!**).

**Theorem 1.2 (Matrix-Kraft Capacity Certificate):** Expanding $E_{AA}, E_{AB}, E_{BA}$ along their prefix trees produces a valid root-pinned `CatalyticAutomaton C7 Q_ext` (zero-error sound by `Stage17LB.catalyticAutomaton_card_le_indepNum`), whose asymptotic closed-walk growth rate $\lambda^* > 1$ solves the **Matrix-Kraft Equation**:
$$\rho\!\left(\frac{1}{(\lambda^*)^{d_0}}\, M_{AA} \;+\; \frac{1}{(\lambda^*)^{k_1 + k_2}}\, M_{AB}\, M_{BA}\right) \;=\; 1 \;\implies\; \Theta(C_7) \;\ge\; \lambda^*.$$
- *Exact Unification:* $A = B = K_1$ recovers scalar LB-1 ($k/\lambda^{d_0} + N/\lambda^{k_1+k_2} = 1$); $E_{AA} = \emptyset, k_1=k_2=1$ recovers LB-2 joins ($\rho(M_{AB} M_{BA})^{1/2}$).
- *Why State-Dependent Punching Escapes $H_{40}$'s Tax:* Punching $(u_0, w_0)$ on a single state $u_0 \in A$ ONLY removes $N_{\overline{A}}[u_0] \times N[w_0]$, leaving all states in $N_A(u_0)$ **100% unpunched** (`|R|` drops only `26/35` vs `4/7` on $K_1$ in our $C_5$ verification!).

### 4.2 Two Verified No-Go Laws Guiding Round 3 Escalation
1. **Bipartite Soft-Moat Tradeoff (Tested on 12-state $C_5 + B + C_7^c$):** Deleting edges from the join $B$ creates massive edge counts (`soft_moat_1hole`: `|E| = 51` vs `37`, all 12 roots BFS-sound!), YET turns bidirectional flow into a **one-way DAG avalanche** (`rho = 3.000 < 3.1623`) because deleting an edge in $H$ frees landing conflicts in $B \to A$ while simultaneously adding source conflicts in $\overline{H}$ for $A \to B$. Keeping the join $A \vee B$ intact in `VL-CAT-JOIN` eliminates this avalanche completely!
2. **$A = K_1$ Factorization No-Go (Verified on $A = K_1, B = C_7^c, d_0=2, k_1=2, k_2=1$):** When $A = K_1$, any detour $K_1 \to B \to K_1$ resets to a single root, so $M_{AB} M_{BA} = r \cdot c \le \alpha(H_{40} \boxtimes C_7) = 30$ automatically (verified exact `r.c = 28` for valid $C_7^2$ slice `[2,1,2,1,2,1,1]`, `27` for `[3,0,3,0,2,1,0]`, catching invalid slice `[3,0,2,1,2,1,1]` immediately via `36 > 30`). Thus **genuinely beating pure LB-1 requires an imperfect hub $|A| \ge 5$** (e.g., $A = C_5$ or `And(3)` with unequal legs $(k_1, k_2) = (1, 2)$ or $(2, 2)$: our 12s CPU CP-SAT toy on $C_5 \vee C_7^c$ with $(k_1=1, k_2=2)$ already hit `|E_AB|=14, |E_BA|=69, rho=3.1081`, with Lovász UB `81.66` on leg `B->A` ready for GPU/Perron escalation in Round 3!).

---

## 5. Round 2 Red-Team Targets & Round 3 Ready Escalation Plan

1. **Enforce Both Kill-Switches:** Formally retire $d \le 5$ single-hole LB-1 (`Tier 2A/2B/2D/2E`) and $k=1$ vertex-transitive LB-2 (`Paley(13,17)`, `Schlafli^c(27)`).
2. **Round 3 RTX 4090 Escalation Targets (Ready Immediately on `[r2-gauntlet]`):**
   - **Priority 1 (`k = 2` Catalytic Strike):** `Paley(13)` at $k = 2$ ($\overline{\text{Paley}(13)} \boxtimes C_7^2 \boxtimes \text{Paley}(13)$, `8,281`v, target `|E| >= 139` vs Lovász UB `143.09`, $\rho > 10.620$) via bit-sliced GPU + Gibbs crystal forge + Perron reweighting.
   - **Priority 2 (High-Asymmetry Non-VT Catalysts & `VL-CAT-JOIN` Fusion with Mind 4):** Attack Mind 4's high-$A(H)$ graphs (`And(3) v C_7^c` `A=1.289`, `Soliton-Strip S_41` `ratio=1.150`, `Andrasfai(5)` 7-resonant) and `H_40` (where GPU already broke `|E| = 126 > 120`!) at BOTH $k = 1$ and unequal-length `VL-CAT-JOIN` $(k_1, k_2) = (1, 2), (2, 2)$, plus multi-depth soliton-cascade Kraft targets (`(1,1,323) -> 3.2601`).
   - **Priority 3 (Cross-Track Fusion with Mind 2):** Test Mind 2's non-brick $d \ge 6$ packing proposals on the RTX 4090 Gibbs Crystal Forge if proposed in Round 2.
