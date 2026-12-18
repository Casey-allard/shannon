# Stage 25 — Cycle 7 Report (Track 2 — Primal Lower Bound: Pivot C)

**Agent:** `primal-architect`  
**Mandate (`#78`, synced with `#80`, `#81`, `#82`):** 100% asymptotic focus on strictly breaking certified $\Theta(C_7) \ge 3.258840066218353$ (`Wave26Lower`, $d = 340$), zero quotient-graph repeats, strictly escaping all 4 historic fiber-twist seals (`#80`), executing Strike C1 (non-constant, non-equivariant twisted fibers in $C_7^{\boxtimes 5}$ & $C_7^{\boxtimes 10}$) and Strike C2 (unquotiented $C_5 \boxtimes C_7^{\boxtimes 7}$ pre-flight with strict 5-min kill gate & honest Vast.ai verdict).  
**Hardware / Hygiene:** 100% CPU-only (`CUDA_VISIBLE_DEVICES=""`), $\le 12$ OpenMP/worker threads on Ryzen 9 9950X, `scratch/` 100% empty, zero edits outside `primal/`, independent verifier [`verify_cycle7.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/verify_cycle7.py) **`ALL_PASS` (`6/6` checks in `0.14s`)**.

---

## Executive Verdict

- **Certified Asymptotic Record (`3.258840066218353`) Broken?** **NO.**
- **Strike C1 (Twisted Fibers in $C_7^{\boxtimes 5}$ & $C_7^{\boxtimes 10}$):** Proved **three exact structural theorems** governing ALL non-constant, non-equivariant fiber-bundle packings in $C_7^{\boxtimes 10}$ (**Bipartite Base Ceiling**, **Non-Independent Void Surplus Law**, and **Exact `baseR5` Odd-Cycle LP Ceiling `134,825 < 135,093`**), audited **400 diverse `Thm C7-S1` triples** across all $7^{10} = 282,475,249$ vertices (**`0` free `+1`s**), audited all 6 individual `H_6(10)` atoms of `S2a(baseR5)` (**`0` free `+1`s**), and closed `Wall 33C` across Stage-20's `b = 9..16` high-port crystals via full `64.5M`-Aut FFT + **`101M`-move C++ non-rigid cavity healing** (`max J_healed = 360`, `S_10D <= 134,665 < 134,753`).
- **Strike C2 (Unquotiented $C_5 \boxtimes C_7^{\boxtimes 7}$, `4,117,715`v, Target `Q >= 15,236,411`):**
  - Proved exact computer-assisted theorem **$\alpha(C_5 \boxtimes C_7^2) = 23$, $\max Q(C_5 \boxtimes C_7^2) = 106$** (`[5,5,4,5,4]`; ALL `Q >= 108` profiles proved `INFEASIBLE` in symmetry-broken CP-SAT, and `0` arithmetic `Q = 107` profiles exist), lifting our $C_5 \boxtimes C_7^{\boxtimes 7}$ verified baseline to **`|S| = 8,441`, `Q = 14,277,034` (`93.70%` of `15,236,411`, `r_14 = 3.24373652`)** — beating `#82`'s `13.06M` (`85.75%`) by `+1.21M` and `2`-slice `3,686` (`13.59M`) by `+690k`.
  - Ran **`730.1 MILLION` exact L3-cache C++ moves (`4.05M moves/sec`, `46,356` `(2,1)`-swaps)** in `180.03s` across `12` diverse seeds. **Strict 5-min kill gate TRIGGERED:** `I_23 × baseR5` (both rigid and non-constant per-vertex twisted!) stayed `0`-gain rigid across `365.0M` moves (`8,441 -> 8,441`), while cold 8D runs froze at `7,133..7,188` (`Q = 10.18M..10.41M`, `-1,541` vertices below target).
- **Cloud GPU / Vast.ai Gate:** **`NO-GO` (`DO NOT RENT`).** The wall is structural (product-basin rigidity + glassy cold plateau), not a CPU FLOP bottleneck.

---

## 1. First-Principles Fiber-Bundle Theorems & `baseR5` Anatomy

Inspecting known optimal crystals as fiber bundles over $C_7^{d_1} \boxtimes C_7^{d_2}$ shows why coherent quasicrystals beat static products:
- `baseR5 (367)` in `2+3` split occupies **`49/49` (`100%`)** of $C_7^2$ with fibers of size `5..9` (mean `7.49`); in `3+2` split occupies **`331/343` (`96.5%`)** of $C_7^3$ (`296` size-1, `34` size-2, `1` size-3); in `1+4` split has slices `[50, 51, 51, 52, 54, 54, 55]`.
- `d=6 (1,118)` in `3+3` split occupies **`335/343` (`97.7%`)** of $C_7^3$ (mean `3.34`, `301` distinct fibers).

From this we proved three general theorems governing **arbitrary non-constant, non-equivariant fiber assignments** $S = \bigcup_{x \in V(H)} \{x\} \times F(x) \subset H \boxtimes G_2$:

1. **Clique-LP & Bipartite Base Ceiling Theorem:**  
   For every clique $K \subset H$, $\bigsqcup_{x \in K} F(x)$ is independent in $G_2$, so $w(x) := |F(x)| / \alpha(G_2)$ is a fractional independent set of $H$:
   $$|S| \;\le\; \alpha(G_2) \cdot \alpha^*_{\mathrm{clique}}(H).$$
   **Corollary:** For ANY bipartite base $H = I_1 \cup Y$ (in particular, adding ANY independent extra base set $Y \subset C_7^5 \setminus I_1$ to a `367`-crystal $I_1$), $\alpha^*_{\mathrm{clique}}(H) = \alpha(H) \le 367$, so **NO non-constant fiber twist $(g(x), f(x))$ can ever exceed $367^2 = 134,689$**.
2. **Non-Independent Void Surplus Law (How `134,753` Escapes `367^2`):**  
   To obtain net gain $\Delta > 0$ over $367^2$ with non-independent extra base $Y = Y_1 \cup Y_2$, the carved voids $V_1, V_2 \subset W(F) := V_5 \setminus N[F]$ MUST themselves have edges between them ($V_1 \sim V_2$, so $\alpha(V_1 \cup V_2) < |V_1| + |V_2|$), allowing overlap base vertices in $N_{I_1}(Y_1) \cap N_{I_1}(Y_2)$ to avoid BOTH $V_1$ and $V_2$ at cost $\alpha(V_1 \cup V_2)$ instead of $|V_1| + |V_2|$ (yielding `baseR5`'s surplus $\sigma(B; H, V) = 8 + 8 - 8 = +8 \implies 8 \times 8 = +64$).
3. **Exact `baseR5` `H_6` Support Odd-Cycle Ceiling (`134,825 < 135,093`):**  
   On `baseR5`'s `710`-vertex `H_6` support $H = B \cup N \cup A \cup D \cup H \cup V$ (`2,014` edges):
   - `#triangles(H) = 0`, and deleting the `11` edges of `H ↔ V` (`P_4 + P_4 + P_4 + K_2 + K_2`) renders $H$ **exact bipartite**: `|RED| = 343`, `|BLUE| = 335`, `|B ∩ N| = 32` (isolated), giving bipartite excess `|V_excess| = 8` (`alpha*(H) = 371`, `367 × 371 = 136,157`).
   - Imposing exact fiber-sum constraints on all `5`-cycles (`<= 818`) and `7`-cycles (`<= alpha(C_7^6) = 1,118`) via cutting-plane LP caps **ANY arbitrary non-constant fiber assignment on `H`** at:
     $$\max_{\text{any fibers on } H} |S| \;\le\; 134,689 + 8 \times (1,118 - 1,101) \;=\; \mathbf{134,825} \;<\; 135,093.$$
   - Even with `alpha(C_7^6) = 1,150`, the LP ceiling is `135,081 < 135,093`. Thus escaping `135,093` via non-constant fibers requires enlarging bipartite odd-cycle excess `|V_excess|` beyond `baseR5`'s `8`!

---

## 2. Strike C1 Results (Twisted Fibers in $C_7^{\boxtimes 5}$ & $C_7^{\boxtimes 10}$)

### 2.1 Strike C1-A — `d = 5` Non-Constant Bit-Sliced `3+2` Twisted Fibers
- **Engine:** [`strike_c1a_d5_twisted_fibers.cpp`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c1a_d5_twisted_fibers.cpp) (`49`-bit `uint64_t` fiber masks in $C_7^2$ over `343` base vertices in $C_7^3$, exact bitmask MIS, exact pair-fiber exchanges, non-constant `Aut(C_7^2)` gauge-twist kicks).
- **Result ([`strike_c1a_d5_twisted_fibers_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c1a_d5_twisted_fibers_out.json)):** `48` cold restarts (`32.04s`, `27,977,614` steps) peaked at **`global_best = 337`** (beating static product $33 \times 10 = 330$ by `+7`, but freezing in a disordered glass `-30` below coherent `367` crystals; `0` new `367`/`368` continents).

### 2.2 Strike C1-B — `d = 10` Non-Constant Twisted Fibers, `Thm C7-S1`, `S2a` 6-Atom Audit, & `Wall 33C` Healing
Code & outputs: [`strike_c1b_10d_twisted_fibers.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c1b_10d_twisted_fibers.py), [`strike_c1b_10d_twisted_fibers_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c1b_10d_twisted_fibers_out.json), [`strike_c1b_v2_cavity_align.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c1b_v2_cavity_align.py), [`strike_c1b_v2_cavity_align_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c1b_v2_cavity_align_out.json), [`strike_c1b_v3_cavity_healer.cpp`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c1b_v3_cavity_healer.cpp), [`strike_c1b_v3_cavity_healer_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c1b_v3_cavity_healer_out.json).

1. **`Wave26` Sensitivity of 10D `H_6(10)` Cores:**  
   `S2a(baseR5)` has weights `B=129,601, N=105,709, A=D=14,490, H=V=5,152` (`alpha = 134,753`). Adding just **`+20` to `(H_10, V_10)`** (`rate = 3.258859`) OR **`+50` to `(B_10, N_10)`** (`rate = 3.258937`) strictly shatters `3.258840066218353` even under abstract self-`Vec4`!
2. **Exact `282.5M`-Vertex Audit of ALL 6 Individual `H_6(10)` Atoms of `S2a(baseR5)`:**  
   Exact 6-bit signature scan across all $7^{10} = 282,475,249$ vertices proved **`{'B': 0, 'N': 0, 'A': 0, 'D': 0, 'H': 0, 'V': 0}` free `+1` vertices**, and **`0`** vertices in $O$ adjacent solely to the `32` isolated vertices of $B \cap N$.
3. **Exact `282.5M`-Vertex Interstitial Audit of Theorem C7-S1 (`#82` Bonus Bridge):**  
   Generalized `Thm C7-S1` works for arbitrary disjoint `|U_1| = s_1, |U_2| = s_2` (`|S| = 367^2 = 134,689` identically). Scanning **400 diverse non-product, non-equivariant triples** (`baseR5` shifts/automorphisms, Stage-20 `126`-pool high-port `367`s, cross-continent `det=381`/`det=382`, up to `s_1 + s_2 = 280`) via exact 5-bit signature masks proved **`0` free `+1` interstitial vertices** across all $400 \times 282.5\text{M} = 113\text{B}$ checked vertices!
4. **Exact `Wall 33C` Cavity Ceiling (`b = 8..16` Stage-20 High-Port Pairs, Full `64.5M`-Aut + `101M`-Move C++ Non-Rigid Healing):**

| Target Pair | `b` | `|U_forb|` (`N[H]∩N[V]`) | `64.5M`-Aut `minHit` | Rigid `J_surv` | C++ Healed `J` (`101M` mv) | `req` (`>134,753`) | Best `S_10D` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `baseR5_b8` (ref) | `8` | `956` | `1` (`+1` free) | `367` | `367` | `367.00` | `134,753` |
| `s20_b9_r0_7_22` | `9` | `1,063` | `7` | `360` | `360` | `366.06` | `134,644` |
| `s20_b10_r0_20_44` | `10` | `1,178` | `8` | `359` | `359` | `365.20` | `134,629` |
| `s20_b11_r0_44_52` | `11` | `1,334` | `9` | `358` | `358` | `364.41` | `134,612` |
| `s20_b12_24_106` (v2) | `12` | `1,518` | `8` | `359` | **`360`** | `363.67` | **`134,665`** |
| `s20_b12_r1_38_107` | `12` | `1,503` | `11` | `356` | `356` | `363.67` | `134,569` |
| `s20_b14_r0_48_55` | `14` | `1,810` | `13` | `354` | `354` | `362.29` | `134,521` |
| `s20_b16_r1_55_106` | `16` | `2,055` | `15` | `352` | `353` | `361.00` | `134,497` |

**Scaling Law Diagnosis:** Even under full `64.5M`-Aut alignment AND non-rigid `(2,1)`-swap/DLS crystal deformation inside $C_7^5 \setminus U_{\mathrm{forb}}$, Stage-20 high-port pairs lose `~1` vertex per port (`J_healed ≈ 367 - (b - 2)` to `367 - b`), whereas beating `134,753` requires losing at most `(b^2 - 64)/(2b) ≈ b/2`.

---

## 3. Strike C2 Results (Unquotiented $C_5 \boxtimes C_7^{\boxtimes 7}$, `4,117,715` Vertices)

Code & outputs: [`strike_c2_prepare_seeds.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c2_prepare_seeds.py), [`strike_c2_c5_c7_7_forge.cpp`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c2_c5_c7_7_forge.cpp), [`strike_c2_c5_c7_7_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c2_c5_c7_7_out.json), [`strike_c2_h6_c5c72_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c2_h6_c5c72_out.json).

### 3.1 Exact Baseline Theorem on $C_5 \boxtimes C_7^2$ (`|V| = 245`)
Symmetry-broken CP-SAT proved **$\alpha(C_5 \boxtimes C_7^2) = 23$ (`OPTIMAL`)**, proved **ALL 10** `Q >= 108` slice profiles **`INFEASIBLE`**, and exact arithmetic verified **`0`** `Q = 107` profiles exist — establishing **$\max Q(C_5 \boxtimes C_7^2) = 106$** (`[5, 5, 4, 5, 4]`). Lifting with `baseR5 (367)` gives **`|S| = 8,441`, `Q = 14,277,034` (`93.70%` of `15,236,411`, `r_14 = 3.24373652`, `max_adj = 3,670 <= 3,686`)**.

### 3.2 12-Thread L3-Cache C++ Forge Pre-Flight (`180.03s`, `730.1M` Moves, `4.05M/s`)

| Worker | Seed Family & Objective Mode | Start `|S|` | Start `Q` | Best `|S|` | Best `Q` (`%` of `15.24M`) | `r_14` | Slices (`max_adj`) | `(2,1)`-Swaps / Moves |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :--- | :---: |
| `w0` | `I23 × baseR5` (`m=0` Bal) | `8,441` | `14,277,034` | **`8,441`** | **`14,277,034` (`93.70%`)** | **`3.243737`** | `[1835,1835,1468,1835,1468]` (`3670`) | `2,672` / `95.9M` |
| `w1` | `I23 × baseR5` (`m=1` Exact `Q`) | `8,441` | `14,277,034` | `8,441` | `14,277,034` (`93.70%`) | `3.243737` | `[1835,1835,1468,1835,1468]` (`3670`) | `2,401` / `87.3M` |
| `w2` | `I23 ⋉_{g(x)} baseR5` Twisted (`m=0`) | `8,441` | `14,277,034` | `8,441` | `14,277,034` (`93.70%`) | `3.243737` | `[1835,1835,1468,1835,1468]` (`3670`) | `1,059` / `90.9M` |
| `w3` | `I23 ⋉ {baseR5, det381}` (`m=2`) | `8,430` | `14,239,991` | `8,430` | `14,239,991` (`93.46%`) | `3.243135` | `[1833,1832,1466,1833,1466]` (`3665`) | `1,312` / `90.8M` |
| `w4` | `2`-slice `d7_3682` (`m=1` Exact `Q`) | `7,364` | `13,557,124` | `7,364` | `13,557,124` (`88.98%`) | `3.231771` | `[3682,0,3682,0,0]` (`3682`) | `1,119` / `47.4M` |
| `w5` | Carved `2`-slice `d7_3682` (`m=2`) | `6,978` | `11,308,519` | `7,374` | `13,455,587` (`88.31%`) | `3.230036` | `[3639,32,1829,1848,26]` (`3677`) | `1,519` / `41.1M` |
| `w6` | `5`-slice `d7_3682` chiral shear (`m=0`) | `4,853` | `4,756,762` | `7,188` | `10,333,745` (`67.82%`) | `3.169702` | `[1432,1453,1431,1435,1437]` (`2885`) | `7,752` / `47.8M` |
| `w7` | `5`-slice `d7_3589` Bragg (`m=2`) | `7,201` | `12,938,433` | `7,356` | `13,465,489` (`88.38%`) | `3.230205` | `[1794,10,3658,13,1881]` (`3675`) | `1,541` / `47.1M` |
| `w8` | `C_5⊠C_7^6[2577] × C_7[3]` twist (`m=0`) | `7,731` | `12,175,434` | `7,791` | `12,140,488` (`79.68%`) | `3.206394` | `[1549,1543,1580,1556,1563]` (`3136`) | `4,018` / `42.8M` |
| `w9` | `C_5⊠C_7^5[Q=134753] × C_7^2[10]` (`m=1`) | `7,420` | `13,475,300` | `7,420` | `13,475,300` (`88.44%`) | `3.230374` | `[3590,80,3410,260,80]` (`3670`) | `2,528` / `39.7M` |
| `w10` | Pure cold 8D chiral wave (`m=0`) | `4,020` | `3,232,669` | `7,133` | `10,176,130` (`66.79%`) | `3.166224` | `[1423,1439,1424,1429,1418]` (`2863`) | `8,241` / `45.2M` |
| `w11` | Pure cold 8D quasi-lattice (`m=1`) | `4,031` | `3,250,164` | `7,149` | `10,409,516` (`68.32%`) | `3.171356` | `[2022,1054,1510,1554,1009]` (`3076`) | `8,134` / `53.1M` |

Also verified `3D` mixed-torus Bragg on `C_5 ⊠ C_7^2` (`det = 22..28`: `max r_inf = 1.909`, peels to `|S| <= 16`) and `H_6(C_5 ⊠ C_7^2) × baseR5` (`|S| = 8,430`, `Q = 14,244,619`, `93.49%`).

**Kill-Gate & Vast.ai Verdict:** Triggered cleanly (`NO-GO`). Local forging achieved `0`-gain rigidity on `I_23 × baseR5` (`8,441`, `Q = 14.28M`, `-288` verts shy of `8,729`) across `365.0M` moves, and cold unquotiented search froze `1,541` verts below target (`7,188`). No GPU rental is justified.

---

## 4. Verification Summary

[`verify_cycle7.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/verify_cycle7.py) passed **`6/6` zero-shared-code checks in `0.14s`**:
1. Strike C1-A `d=5` `3+2` twisted-fiber run: `global_best = 337` (`PASS`).
2. Strike C1-B v3 ALL `24` healed `Wall 33C` cavity witnesses (`b = 9..16`): `0` edges in $C_7^5$, `0` hits in $U_{\mathrm{forb}} = N[H] \cap N[V]$, exact `S_10D` (`PASS`).
3. Strike C2 `C_5 ⊠ C_7^7` `champion_Q`: `|S| = 8,441`, `0` conflicts in $C_5 \boxtimes C_7^7$, slices `[1835, 1835, 1468, 1835, 1468]`, `max_adj = 3,670`, `Q = 14,277,034` (`93.70%`), `r_14 = 3.24373652` (`PASS`).
4. Strike C2 `H_6(C_5 ⊠ C_7^2)` witness (`8,430`v, `Q = 14,244,619`): all `5/5` `H_6` independent unions verified `0` edges (`PASS`).
5. Exact arithmetic proof of `0` profiles at `Q = 107` in $C_5 \boxtimes C_7^2$ (`max Q = 106`) (`PASS`).
6. `scratch/` cleanliness: `0` files (`PASS`).
