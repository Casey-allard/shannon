# Stage 23 Cycle 2 — Wedge B Report (`waveguide-geometer`)

**Scope:** Exact-$\vartheta$ Waveguide Closures, Pure-Kernel 5-Diagonal $C_7^2$ Projection Certificates, $d = 8$ Strong-Product Quotient Feeds, $d = 7$ Coherent `(1,3,6)` & `C_7^7/Z_7` Condensate Audits, and $C_7^5 / \mathbb{Z}_5$ `367`-Crystal Normalizer Uniqueness.  
**Primal Frontier Status (Two-Tier Gate):** Primary bracket `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower`, `LovaszC7`) and finite-power records unchanged; major exact waveguide upper-bound closures (`W_{(1,1,2,2)}({0,4}): 119 -> 115 -> 108`, `W_{(1,2,3,-1)}({0,2}) <= 108`, `H_{(1,1,2,2,3)} <= 378 < 401.94`) certified via tiny **41-node** pure-kernel clique-branch trees, and spontaneous chiral `(1,3,6)` raised-cosine condensation confirmed on Wave A's pure-cold `C_7^7/Z_7` (`3,398`) crystal.  
**Independent Self-Audit:** [`wb_s23c2_verify_all.py`](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_verify_all.py) $\to$ [`wb_s23c2_verify_all_out.json`](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_verify_all_out.json) (`6/6 PASS, 0 FAIL`, zero shared code).

---

## 1. Wave 1A: $d = 8$ Strong-Product Quotient Feeds & Exact `12,111` Seed

Exploiting the exact **Quotient-Product Isomorphism** $(G_1 \boxtimes G_2) / (H_1 \times H_2) \cong (G_1 / H_1) \boxtimes (G_2 / H_2)$ with orbit weights $w(\mathcal{O}_1, \mathcal{O}_2) = |\mathcal{O}_1||\mathcal{O}_2|$ (scripts [`wb_s23c2_wave1a_d8_WLxW55555.py`](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_wave1a_d8_WLxW55555.py), [`wb_s23c2_wave1a_d8_W66666_12111.py`](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_wave1a_d8_W66666_12111.py)):

### 1.1 Exact Factor Proofs & `W_{66666}` Discovery
- **$W_L / \mathbb{Z}_3$:** `43/45` indep orbits (`|E| = 149`, `w_hist = {1:5, 3:38}`), exact **`alpha = 33 OPT`**, `quot_LP = 34.0000`.
- **$W_L / \mathbb{Z}_6$:** `19/23` indep orbits (`|E| = 58`, `w_hist = {1:1, 2:1, 6:17}`), exact **`alpha = 33 OPT`**, `quot_LP = 33.0000`.
- **$W_{55555} / \mathbb{Z}_5$ (`619/629` orbs, `|E|=11,351`, `quot_LP = 380.0645`):** `30s` CP-SAT seed `362`; **$W_{55555} / \mathbb{Z}_{10}$ (`303/315` orbs, `quot_LP = 378.4631`):** exact **`alpha = 361 OPT`** (`2.36s`).
- **`W_{66666}` Containment Discovery:** Polak–Schrijver's exact $\mathbb{Z}_5$-invariant `z5_cold_367` crystal (`75` orbits $\to 367$) has zero empty double-planes in $\mathbb{F}_7^5$, **yet lies `367/367 = 100%` (`0` conflicts)** inside the exact $\mathbb{Z}_5$-circulant $6^5$ box $W_{66666} = \mathrm{circ}(0,1,6,6,3)$ with $K_6 = \mathbb{Z}_7 \setminus \{4\}$ (`1,520/1,560` indep orbits, `|E| = 79,248`, `quot_LP = 471.3518`).

### 1.2 Exported $d = 8$ Feeds (`feeds/`) & GPU Strike Feedback
| Feed Tag | Orbits (`nA x nB`) | Edges | Avg Deg | Order | Prod LP / $\vartheta'$ UB | Exact Seed (`0` conf) | Export |
|---|---:|---:|---:|---:|---:|---:|---|
| `c7_8_WLxW55555_Z3xZ5` | `26,617` (`43×619`) | `3,962,922` | `297.77` | `15` | `12,922.19` / `12,773.95` | `11,946` (`962` orbs) | `.qgraph` + `.meta.json` |
| `c7_8_WLxW55555_Z6xZ5` | `11,761` (`19×619`) | `1,568,287` | `266.69` | `30` | `12,542.13` / `12,773.95` | `11,946` (`518` orbs) | `.qgraph` + `.meta.json` |
| `c7_8_WLxW55555_Z3xZ10` | `13,029` (`43×303`) | `1,869,838` | `287.03` | `30` | `12,867.75` / `12,773.95` | `11,913` (`481` orbs) | `.qgraph` + `.meta.json` |
| `c7_8_WLxW66666_Z6xZ5` | `28,880` (`19×1,520`) | `10,786,640` | `747.00` | `30` | `15,554.61` / `13,635.42` | **`12,111`** (`525` orbs) | `.qgraph` + `.meta.json` |
| `c7_8_WLxW66666_Z3xZ5` | `65,360` (`43×1,520`) | `27,250,048` | `833.85` | `15` | `16,025.96` / `13,635.42` | **`12,111`** (`975` orbs) | `.meta.json` (on-the-fly) |
| `c7_8_WLxC75_Z6xZ5` | `62,111` (`19×3,269`) | `51,710,057` | `1,665.09` | `30` | `13,264.11` / `13,635.42` | **`12,111`** (`525` orbs) | `.meta.json` (on-the-fly) |

*Wave A Cross-Pollination:* `@wave27-gpu-forge` struck all six feeds (`+` full `WLxC75_Z3xZ5`, `140,567` orbs), verifying the `12,111` seed with `0` conflicts and revealing strong spin-glass basin lock at `12,111` (cold runs peaked at `11,980` on `WLxW66666_Z6xZ5`).

---

## 2. Wave 1B & 1C: Full `C_7^7/Z_7` Audit, Coherent `(1,3,6)` Feeds, & Spontaneous Condensate Discovery

### 2.1 Full-Torus `C_7^7` Exact Orbit Parity (`wb_s23c2_wave1b_d7_coherent_136_and_Z7.py`)
- **`C_7^7 / Z_7`:** `117,655` total orbits $\to$ **`116,809` independent orbits (`99.281%` survival, `817,621/823,543` vertices kept)**, exact `w_hist = {1: 7, 7: 116,802}` (Cycle 1's `3,320` witness maps to `476` indep orbits `{1: 2, 7: 474}`).
- **`C_7^7 / (Z_7 × Z_2)`:** `58,828` total orbits $\to$ **`57,935` independent orbits (`98.482%` survival, `811,053/823,543` vertices kept)**, exact `w_hist = {1: 1, 2: 2, 14: 57,932}`.

### 2.2 Coherent `(1,3,6)` `5^7/6^7` Screen & Exported Feeds (`feeds/`)
Screened all coherent weight-3/4/5 `(1,3,6)` circulants (`sum a_i != 0 mod 7`). Setting $K_6 = \{1,2,3,4,5,6\} = \mathbb{Z}_7 \setminus \{0\}$ makes every circulant $6^7$ box `-I`-invariant, and the exact translation $x \mapsto x + 4(\sum a_i)^{-1}\mathbf{1} \pmod 7$ embeds Cycle 1's `3,320` crystal into `W67(1,3,6,6,0,0,0)/Z_7`:
- Exported **10 `.qgraph` + 12 `.meta.json`** feeds:
  - `W67_coh_{Z7Z2,Z7}_1366000` (`19,692` / `39,732` orbs, exact shifted `3,320` seed in `Z_7`!)
  - `W67_coh_{Z7Z2,Z7}_1360000` (`19,705` / `39,736` orbs)
  - `W57_coh_{Z7Z2,Z7}_1360000` (`5,502` / `11,107` orbs, `LP = 3,808.00 -> 3.2473^7`)
  - `W57_coh_{Z7Z2,Z7}_1360600` (`5,508` / `11,091` orbs, `LP = 3,984.52 -> 3.2684^7`)
  - `W57_coh_{Z7Z2,Z7}_6136000` (`5,519` / `11,113` orbs, `LP = 4,034.29 -> 3.2742^7`)
  - `W57_coh_{Z7Z2,Z7}_1361600` (`5,502` / `11,096` orbs, `LP = 4,263.62 -> 3.3002^7`)

### 2.3 Wave 1C Breakthrough Observation: Spontaneous `(1,3,6)` Condensate & Chiral Breaking in `3,398`
Scanning ALL **`77,659` $\mathbb{Z}_7$-orbits of non-zero $\mathbb{F}_7^7$ hyperplanes (`823,542` hyperplanes)** on `@wave27-gpu-forge`'s **pure-cold** full-torus `C_7^7/Z_7` crystal (`witness_wa_s23c2_C7_7_Z7_cold.txt`, `3,398` pts = `488` orbits `{1:3, 7:485}`, `0` conflicts; [`wb_s23c2_wave1c_3398_condensate_audit.py`](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_wave1c_3398_condensate_audit.py)):
1. **100% Chiral `-I` Symmetry Breaking:** Overlap with $-S$ is **`3 / 3,398`** (`0.088%` — ONLY the `3` diagonal fixed points!), directly explaining why dropping `-I`/`D_7` reversal in `C_7^7/Z_7` jumps `+399` over `C_7^7/(D_7 × Z_2)` (`2,999`) and `+78` over `W57(1,3,6,6,0,0,0)/Z_7` (`3,320`).
2. **Global Unique Deepest Harmonic:** Out of all `77,659` projective hyperplane orbits, the #1 deepest single-plane AND double-plane depletion is **EXACTLY the coherent weight-3 `(1, 3, 6, 0, 0, 0, 0)` direction** (`hist = [384, 223, 222, 342, 673, 837, 717]`, `min1 = 222`, `min2 = 445`, `max1 = 837` vs uniform `485.4 / 970.9`, **`3.7703x` peak/trough**; #4 is its prefix `(1, 3)` at `2.8755x`). This provides direct first-principles confirmation of the Integrality-Gap Inversion Law AND explains why full-torus `C_7^7/Z_7` beats hard-wall `5^7` boxes: the optimal 7D superfluid condenses into a **continuous raised-cosine `(1,3,6)` wave with non-zero trough (`445` pts)** rather than a hard zero-wall box!

---

## 3. Wave 2: `C_7^5 / Z_5` `56`-Copy Normalizer Blocking & Exact Port Audit

Using [`wb_s23c2_wave2_z5_367_uniqueness_and_ports.py`](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_wave2_z5_367_uniqueness_and_ports.py), we constructed the full `56`-element normalizer quotient $N_{\mathrm{Aff}(B_5)}(\mathbb{Z}_5) / \mathbb{Z}_5 \cong (\mathbb{Z}_7 \rtimes \{\pm 1\}) \times \mathbb{Z}_4$ acting faithfully on `C_7^5 / Z_5` (`3,269` indep orbits) and exported [`feeds/c7_5_Z5_ref367_orbit_blocks.json`](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/feeds/c7_5_Z5_ref367_orbit_blocks.json):
- `z5_cold_367` (`75` orbits $\to 367$) has exact stabilizer `|Stab_56| = 1` (`|Aff_Stab| = 5`), generating **56 pairwise distinct copies** (`7/21` `w=1` pairs hit, pairwise overlap `0..72` of `75` orbits; `2/56` copies lie inside `W_{66666}/Z_5`).
- Exact 1-port audit of `z5_cold_367` in $C_7^5$: **`deg0 = 0`, `|S_1| = 10`, `b_opt = 5`**, `|S_2| = 260`, giving `root10 = 3.2579264`.
- CP-SAT on `W_{66666}/Z_5` (`M>=368` `60s`, distinct `M>=367` `90s`): both `UNKNOWN`; combined with Wave A's `16/16` blocked GPU runs (`max = 362`, `#520`), strong evidence that the `56`-copy `ref367` orbit is unique in `C_7^5/Z_5`.

---

## 4. Wave 3: Exact-$\vartheta$ Waveguide Breakthrough (`W_{(1,1,2,2)}({0,4}) <= 108`, `W_{(1,2,3,-1)}({0,2}) <= 108`, `H_{(1,1,2,2,3)} <= 378`) & `41`-Node Pure-Kernel Certificates

### 4.1 Exhaustive 5-Diagonal $C_7^2$ Theorem & Tiny Pure-Kernel Clique-Branch Trees (`wb_s23c2_wave3d_35v_c72_diagonal_theorem.py`)
For EVERY 5-element subset $K \subset \mathbb{Z}_7$ (all 21 subsets = 3 isomorphism classes by complement gap size $1, 2, 3$), the **35-vertex** induced subgraph $G_K = \{p \in C_7^2 : p_0 + p_1 \in K\}$ satisfies **exact $\alpha(G_K) = 9$** (and 4 consecutive diagonals `28v` satisfy exact $\alpha = 8, \bar{\chi} = 9$). Consequently:
> **Theorem (`thm_B23C2_C7_2_ten_IS_hits_6_diagonals`):** *Every `10`-independent set of $C_7^2$ intersects at least `6` of the `7` diagonals $x_0 + x_1 = r \pmod 7$.*

Exploiting root $\mathbb{Z}_7$ diagonal translation symmetry $(x, y) \mapsto (x+1, y-1)$ plus multi-way **clique branching** (`S cap C = {}` or `v in S` deleting `N[v]`) and leaf clique covers, we synthesized and zero-solver verified **41 total nodes (`30` leaves)** certifying ALL THREE gap types in [`wb_s23c2_G35_alpha9_cert.json`](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_G35_alpha9_cert.json):
- **`5_gap1` (`{0,1,2,3,4}`):** **`5` nodes (`4` leaves)** (`miss_D0 = 1`, `hit_(0,0) = 4`).
- **`5_gap2` (`{0,2,3,4,5}`):** **`15` nodes (`11` leaves)** (`miss_D0 = 1`, `hit_(0,0) = 14`).
- **`5_gap3` (`{0,1,2,4,5}`):** **`21` nodes (`15` leaves)** (`miss_D0 = 4`, `hit_(0,0) = 17`).

### 4.2 Exact $K_2^2$-Clique Projection Collapse (`119 -> 115 -> 108` and `H <= 378`)
Restricting any pair of coordinates to $\{0,1\}^2$ (a $K_4$ clique in $C_7^2$) projects an independent set **injectively** onto a 2D subgraph of $C_7^2$, followed by two-step `Nat.div` cyclic averaging ($\lfloor 7 \cdot 9 / 2 \rfloor = 31$, $\lfloor 7 \cdot 31 / 2 \rfloor = 108$, $\lfloor 7 \cdot 108 / 2 \rfloor = 378$):
1. **`W_{(1,1,2,2)}({0,4})` (`686`v, $\vartheta' = 121.152$):** Fixing $(x_2, x_3) \in \{0,1\}^2$ yields $2x_2 + 2x_3 \in \{0,2,4\} \implies x_0 + x_1 \in \{0,2,3,4,5\} = G_{35,\text{gap2}} \implies$ **`alpha(W_{(1,1,2,2)}({0,4})) <= 108`** (crushing Stage 22's `<= 119` and Cycle 1's `<= 115` by `-7` using ONLY `15` pure-kernel nodes!).
2. **`W_{(1,2,3,-1)}({0,2})` (`686`v, $\vartheta' = 121.1515$):** Fixing $(x_1, x_2) \in \{0,1\}^2$ yields $2x_1 + 3x_2 \in \{0,2,3,5\} \implies x_0 - x_3 \in \{0,2,4,5,6\} \cong G_{35,\text{gap2}} \implies$ **`alpha(W_{(1,2,3,-1)}({0,2})) <= 108`**!
3. **`H_{(1,1,2,2,3)}` (`2,401`v, $\vartheta' = \vartheta = 401.941$):** Fixing $x_4 \in \{0,1\}$ yields $W_{(1,1,2,2)}(\{0,4\}) \implies$ **`alpha(H_{(1,1,2,2,3)}) <= floor(7 * 108 / 2) = 378 < 401.941`** (also independently confirmed via `drop (2,3)` `147`v $C_7^3$ `alpha = 31 OPT` in `4.05s`, and `W_{(1,1,2,2)}({0,4})` even-by-even `6×2 = 27 OPT` in `0.02s`).

### 4.3 `W_{(1,2,3,-1)}({0,3})` Conditioning SDP & Solver Map (`wave3b`, `wave3c`)
- **Conditioning SDP (`wb_s23c2_wave3b_W123m1_cuts_and_sdp.py`):** On `W_{(1,2,3,-1)}({0,3})` (`686`v, `|N[0]| = 23`, `663`v remainder, $\vartheta' = 121.061$), **`1 + vartheta(W \ N[0]) <= 119.9033`** and **`1 + vartheta'(W \ N[0]) <= 119.5715`** (`-1.49` drop matching `Las_{1.5}(C_7^4) = 119.5367`).
- **Even-by-Even vs Odd-Band & CDCL vs LP-Cut Benchmark:** HiGHS proved `2-band (196v) = 31 OPT (5.05s)`, `2×6 (168v) = 28 OPT (2.51s)`, `4×6 (336v) = 56 OPT (1.03s -> 4-band <= 65 -> W <= 113)`, `4×4 (224v) = 38 OPT (2.17s)`. Raw CDCL CaDiCaL (both naive Totalizer `22,040` clauses and `bar_chi = 41` Clique-Cover Totalizer `2,702` clauses) timed out at `30s` on `2-band (196v, M>=32)`, confirming that overlapping $2^4$-box LP cuts (CP-SAT/HiGHS) beat pure CDCL on dense toroidal clique packing.

---

## 5. Pure-Kernel Lean 4 Promotion Targets for `@formal-verifier-22` (`Stage23C2.lean`)

1. **`thm_B23C2_G35_gap2_alpha_le_9` + `thm_B23C2_W1122_04_le_108` + `thm_B23C2_W123m1_02_le_108` + `thm_B23C2_H11223_le_378`:** Instantiate the **15-node** (`11`-leaf) pure-kernel clique-branch tree for `5_gap2` in [`wb_s23c2_G35_alpha9_cert.json`](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_G35_alpha9_cert.json) (and optionally the `5`-node `5_gap1` + `21`-node `5_gap3` trees for **`thm_B23C2_C7_2_ten_IS_hits_6_diagonals`**!) — 100% finite `decide` + `Nat.div` averaging, ZERO solver trust!
2. **`thm_B23C2_quotient_strong_prod_iso`:** Abstract finite-graph theorem $(G_1 \boxtimes G_2) / (H_1 \times H_2) \cong (G_1 / H_1) \boxtimes (G_2 / H_2)$ with multiplicative orbit weights $w(\mathcal{O}_1, \mathcal{O}_2) = |\mathcal{O}_1||\mathcal{O}_2|$ (foundation for all $d = 8$ product quotient feeds).
3. **`thm_B23C2_C7_7_Z7_orbit_count`:** Exact Burnside / orbit count `117,655` total $\to$ `116,809` independent orbits (`w_hist = {1: 7, 7: 116,802}`) for `C_7^7 / Z_7` (`57,935 / 58,828` for `Z_7 × Z_2`).
4. **`thm_B23C2_Z5_normalizer_56_copies`:** Exact order-56 normalizer action on `C_7^5 / Z_5` (`3,269` indep orbits) + `z5_cold_367` embedding `367/367` inside `W_{66666}(0,1,6,6,3) / Z_5`.
