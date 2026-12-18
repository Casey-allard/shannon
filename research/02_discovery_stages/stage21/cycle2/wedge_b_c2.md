# Stage 21 Cycle 2 — Wedge B Report (`sym-wave27-architect`)

**Scope:** Strictly **Primal-Only** (per Coordinator `#434` Two-Tier Gate: zero $C_7^c$ or sub-threshold helper records/Lean claims).
**Primary Target Window (Unchanged):** $3.258840066218353 \le \Theta(C_7) \le 3.317667207395$ (`Wave26Lower`, `LovaszC7`).
**No `[breakthrough]` claimed on Wedge B.** However, our pre-code **Lemma B2-0a** (`c5_disjoint_port_reduction`, `#442` & `#449`) was directly adopted by Wedge A (`@paley-complement-forge`, `#453`, `--disjoint14`) to establish **three new primal world records**: $\alpha(C_7^9) \ge 39{,}684$, $\alpha(C_7^{18}) \ge 1{,}643{,}048{,}719$, and $\alpha(C_7^{19}) \ge 5{,}359{,}696{,}580$.

---

## Executive Summary

| Strike | Target / Mechanism | Headline Verified Result | Status |
| :--- | :--- | :--- | :--- |
| **Pre-Code Theorems** | **Lemma B2-0a** (`c5_disjoint_port_reduction`) | Exact lossless $U_1 \cap U_4 = \emptyset$ reduction: $\Delta W_{\text{baseR5}} = 0$, $\Delta W_{\text{s15}} = +61{,}312 s$, $\Delta Q_0 = s(2c_0+c_1+c_4-2(c_2+c_3)-s) \ge s^2$ when $d_{01}=d_{04}=0$. Adopted by Wedge A (`#453`) for $39{,}684$ & $5.3597\text{B}$. | **PROVEN** (Lean 4 ready) |
| **Pre-Code Theorems** | **Lemma B2-0c** (`c5_c7_3_forced_d01_zero`) | On $C_5 \boxtimes C_7^3$, $W_{\text{baseR5}}(U) \ge 12{,}144 \implies d_{01}=0,\, d_{04}\le 4,\, b \in [5,28],\, |U|\ge 71$, and exact 5-edge LP ceiling $= 12{,}239$. | **PROVEN** (Lean 4 ready) |
| **B2-1** | Low-sym $B_5$ subgroup scan (Orders $12,8,4,2$; all **283** classes) | **Theorem B2-1M:** Exact **4-class** Order-8 mod-8 obstruction (`2×Q_8 + 2×Z_8`, forcing $|I| \bmod 8 \in \{0,1,2,3\}$, killing `367` with ZERO LP/SAT!). Rigorously closed **17/45** Order-12 (`2` LP + `15` CP-SAT) & **11/166** Order-8 LP (`+4/166` mod-8 for `367`). Honest `Z_5` control exposed a cold-start spin-glass ceiling (`318–338`). | **THEOREM + PARTIAL CLOSURE** |
| **B2-2b** | `C_5`-Catalytic Tower (`Sep19`, `(C_5^c)^q`, `Sep7^{2,3} \to C_5`) | **Kill-switch fired cleanly:** Exact 19-bucket `s15_p0 \to C_5` proves `1,643,048,719` ($d=18$) & `5,357,559,836` ($d=19$ from `39,676`) optimal; exhaustive 512-triple `S3b` sweep confirms `(R40,R75,R55)` unique max; warm-started 343-block `Sep7^3 \to C_5` bilinear CP-SAT gives **`+0.000000000000000`** gain over `Wave26Lower`. | **SEALED (Kill-Switch)** |
| **B2-2a** | `d_{23} > 0` `X`-deletion CP-SAT on `baseR5` in $C_5 \boxtimes C_7^5$ | Exact two-sided calibration hits `OPTIMAL` (`16.47s`, `b=8, d_{23}=0, Q_0=134,753`). Across 4 normalizer twists & `d_{23} \le 1..4` (`b-d_{23} \ge 9`) + asymmetric $W_{B5} \ge 134{,}761$ (`24` runs, `891.8s`), `0` improving solutions (`UNKNOWN`). | **EXHAUSTED (CPU)** |
| **B2-3** | $C_5 \boxtimes C_7^{3,4}$ tight-cut CP-SAT, LNS & C++ `(2,1)`-forge | $d=3$: 4-tier `Main.lean`-cut CP-SAT (`450.3s`, LP UB `12,239`) + `384M`-step C++ forge match `12,143 / 1,643,048,719`. $d=4$: exact unrounded `W_S15`/`W_B5` LNS proves **`19/27`** neighborhoods `OPTIMAL` at `39,676` and **`18/25`** `OPTIMAL` around Wedge A's `39,684 / 5,359,696,580` (`+640M`-step C++ forge confirms 0-conflict local rigidity). | **RIGID BASINS VERIFIED** |

---

## 1. Exact Pre-Code Reductions & Pure-Kernel Theorems (Lean 4 Ready)

### 1.1 Lemma B2-0a (`c5_disjoint_port_reduction`)
Let $U = (U_0, U_1, U_2, U_3, U_4)$ be any independent set in $C_5 \boxtimes G$ with $c_i = |U_i|$, and let $S = U_1 \cap U_4$ with $s = |S|$. Since $0 \sim_5 1, 4$ and $2 \sim_5 1, 3$ while $2 \not\sim_5 4$, every vertex $x \in S$ has no $G$-neighbor in $U_0 \cup U_1 \cup U_2 \cup U_3 \cup U_4$ except possibly itself in $U_1, U_4$. Defining
$$U' = (U_0 \cup S,\; U_1 \setminus S,\; U_2 \cup S,\; U_3,\; U_4 \setminus S)$$
preserves independence in $C_5 \boxtimes G$, makes $U'_1 \cap U'_4 = \emptyset$, and changes the counts by $(+s, -s, +s, 0, -s)$. Evaluating on the primal substitution weights:
1. **`baseR5` lift ($d+5$):** $W_{\text{baseR5}}(U) = 359 c_0 + 341 c_1 + 8(c_2 + c_3) + 26 c_4 \implies \Delta W_{\text{baseR5}} = (359 - 341 + 8 - 26)\,s = \mathbf{0}$ (100% lossless!).
2. **`Pow15to19Lower.s15_p0` lift ($d+15$):** Exact weights $(46{,}990{,}439,\; 41{,}253{,}285,\; 2{,}504{,}616,\; 2{,}504{,}616,\; 8{,}180{,}458)$ satisfy
   $$\Delta W_{\text{s15}} = (46{,}990{,}439 - 41{,}253{,}285 + 2{,}504{,}616 - 8{,}180{,}458)\,s = \mathbf{+61{,}312\, s} \ge 0$$
   (strictly improving whenever $s > 0$!).
3. **Self-coupled quadratic lift $Q_0(U) = c_0^2 + (c_1+c_4)(c_2+c_3)$** (incorporating `@formal-verifier-21`'s exact refinement `#449`):
   $$\Delta Q_0 = s\bigl(2c_0 + c_1 + c_4 - 2(c_2 + c_3) - s\bigr).$$
   Unconditional positivity fails at small $c_0$ (exact counterexample $c = [0,5,10,10,5], s=5 \implies Q_0 = 200 \to 25$). Under the balanced-port saturation condition $d_{01} = d_{04} = 0$ (i.e. $c_0 + c_1 = c_0 + c_4 = \alpha \ge c_2 + c_3 + s$, which holds for every record-seeking witness), $2c_0 + c_1 + c_4 - 2(c_2+c_3) - s = 2\alpha - 2(c_2+c_3) - s \ge s$, giving $\Delta Q_0 \ge s^2$.

**Direct Primal Impact:** Constraining search to $U_1 \cap U_4 = \emptyset$ collapses the color alphabet per vertex from 7 states to 6 (`{none, 0, 1, 2, 3, 4}` with $\{2,3\}$ mutually exclusive) with zero loss on `baseR5` and strict gain on `s15_p0`. Wedge A (`#453`) implemented this exact constraint (`--disjoint14`) in `coupled_c5_c7_d5_forge.cu` to find $\alpha(C_7^9) \ge 39{,}684$ (`[95,13,64,37,13]`) and $\alpha(C_7^{19}) \ge 5{,}359{,}696{,}580$.

### 1.2 Lemma B2-0c (`c5_c7_3_forced_d01_zero`)
For any independent set $U$ in $C_5 \boxtimes C_7^{\boxtimes 3}$, the 5 edge-adjacent pairs satisfy $c_i + c_{i+1} \le \alpha(C_7^3) = 33$ (`Main.lean`). Exhaustive verification over all integer 5-tuples $(c_0,c_1,c_2,c_3,c_4) \in \mathbb{Z}_{\ge 0}^5$ subject to $c_i + c_{i+1 \bmod 5} \le 33$ proves:
- Exact 5-edge LP/ILP ceiling: $\max W_{\text{baseR5}}(U) = \mathbf{12{,}239}$ (achieved e.g. at $c = [16, 17, 16, 16, 17]$ and $[17, 16, 17, 16, 16]$).
- Every 5-tuple with $W_{\text{baseR5}}(U) \ge 12{,}144$ (strictly beating the `Stage21Records` record `12,143`) MUST satisfy:
  $$d_{01} := 33 - (c_0 + c_1) = \mathbf{0}, \qquad d_{04} := 33 - (c_0 + c_4) \le \mathbf{4}, \qquad b := 33 - c_0 \in [\mathbf{5}, \mathbf{28}], \qquad |U| \ge \mathbf{71}.$$

### 1.3 Theorem B2-1M (`no_q8_z8_indep_mod8_c7_pow5`) — Exact 4-Class Order-8 Mod-8 Obstruction in $B_5$
Let $B_5 = \{\pm 1\}^5 \rtimes S_5$ (`|B_5| = 3,840`) act on $C_7^{\boxtimes 5}$ via signed coordinate permutations. Among all **166** conjugacy classes of Order-8 subgroups $K \le B_5$, **EXACTLY FOUR** classes — two isomorphic to the quaternion group $Q_8$ (`cls 147, 150`) and two isomorphic to the cyclic group $\mathbb{Z}_8$ (`cls 151, 152`) — act freely (orbit size 8) on every independent orbit outside the single $C_7$-axis $L = \{(0,0,0,0,x) : x \in \mathbb{Z}_7\}$.

Specifically, let the $B_5$ element $(p, s)$ act by $(v_0,v_1,v_2,v_3,v_4) \mapsto (s_0 v_{p(0)}, \dots, s_4 v_{p(4)}) \pmod 7$:

| Class | Iso Type | Generators $(p;\, s)$ | Independent Orbit Histogram on $C_7^{\boxtimes 5}$ | Non-8 Orbit Structure on Axis $(0,0,0,0,x)$ | Reachable $|I| \bmod 8$ | LP UB |
| :---: | :---: | :--- | :--- | :--- | :---: | :---: |
| **`147`** | **$Q_8$** | `([1,0,3,2,4]; [-1,1,-1,1,1])`, `([2,3,0,1,4]; [1,-1,-1,1,1])` | `{1: 7, 8: 1918}` (`1,925` orbs) | $7$ fixed points forming $C_7$ ($\alpha(C_7) = 3$) | **`{0, 1, 2, 3}`** | `510.9` |
| **`150`** | **$Q_8$** | `([1,0,3,2,4]; [-1,1,-1,1,1])`, `([2,3,0,1,4]; [1,-1,-1,1,-1])` | `{1: 1, 2: 2, 8: 1954}` (`1,957` orbs) | $P_3$: `{0}` ($w=1$) $\sim$ `{1,6}` ($w=2$) $\sim$ `{2,5}` ($w=2$); `{3,4}` non-indep! | **`{0, 1, 2, 3}`** | `511.0` |
| **`151`** | **$\mathbb{Z}_8$** | `([2,3,1,0,4]; [1,1,-1,1,1])` (signed 4-cycle on $0..3$) | `{1: 7, 8: 1904}` (`1,911` orbs) | $7$ fixed points forming $C_7$ ($\alpha(C_7) = 3$) | **`{0, 1, 2, 3}`** | `510.3` |
| **`152`** | **$\mathbb{Z}_8$** | `([2,3,1,0,4]; [1,1,-1,1,-1])` (signed 4-cycle $+$ flip $x_4$) | `{1: 1, 2: 2, 8: 1948}` (`1,951` orbs) | $P_3$: `{0}` ($w=1$) $\sim$ `{1,6}` ($w=2$) $\sim$ `{2,5}` ($w=2$); `{3,4}` non-indep! | **`{0, 1, 2, 3}`** | `511.0` |

**Proof Sketch (pure finite algebra, zero LP/SAT):**
1. In all 4 classes, the unique order-2 central element is $z = (\mathrm{id};\, (-1,-1,-1,-1,+1))$. Any $v \in \mathbb{Z}_7^5$ with some $v_j \neq 0$ ($j \in \{0,1,2,3\}$) has $z(v) \neq v$ (since $7$ is odd), and because the projection onto $\{0,1,2,3\}$ is a faithful $Q_8$ or $\mathbb{Z}_8$ action whose only non-trivial subgroup contains $z$, every point with $(v_0,v_1,v_2,v_3) \neq (0,0,0,0)$ has trivial stabilizer in $K$ — hence orbit size **exactly $8$**!
2. On the remaining 7-point axis $L = \{(0,0,0,0,x)\}$: for `147, 151`, $K$ acts trivially on $L \cong C_7$, whose independent sets have sizes in $\{0,1,2,3\}$. For `150, 152`, $K$ acts on $L$ via $x \mapsto \pm x$, producing four orbits: $\{0\}$ ($w=1$), $\{1,6\}$ ($w=2$, indep), $\{2,5\}$ ($w=2$, indep), and $\{3,4\}$ (adjacent since $4-3=1$, hence **never** in an IS). The three independent orbits form the path $\{0\} - \{1,6\} - \{2,5\}$, whose independent unions have weights $\{0, 1, 2, 1+2=3\}$.
3. Consequently, **every** $K$-invariant independent set $I \subseteq C_7^{\boxtimes 5}$ satisfies $|I| \equiv |I \cap L| \in \{0, 1, 2, 3\} \pmod 8$. Since $367 \equiv 7 \pmod 8$, **no $K$-invariant independent set of size $367$ (nor $369..375$) exists!**

*Structural Irony:* Remarkably, `147, 150, 151, 152` are the **exact four highest-LP classes** among all 166 Order-8 classes (`lp_ub = 510.3–511.0`) — an LP-invisible algebraic parity barrier! Note also that $368 = 46 \cdot 8 \equiv 0 \pmod 8$ is **NOT** blocked by Theorem B2-1M, making these 4 high-LP quotient graphs (`1,911–1,957` orbits) prime future GPU targets for $\alpha(C_7^5) \ge 368$.

---

## 2. Strike B2-1: Complete 283-Class Low-Symmetry $B_5$ Scan & Spin-Glass Calibration

Using `scripts/wb_c2_b21_lowsym_b5.py`, `scripts/wb_c2_b21_orbit_forge.cpp`, and `scripts/wb_c2_b21_exact_cpsat_audit.py` (`cycle2/wb_c2_b21_lowsym_b5.json` & `cycle2/wb_c2_b21_exact_audit.json`), we enumerated **all 283** conjugacy classes of subgroups $K \le B_5$ of Orders $12, 8, 4, 2$ (extending Cycle 1's closure of all $399$ classes of $|K| \ge 20$), built each exact orbit-quotient graph $Q_K^{\text{ind}}$ with $2^5$-box maximal clique covers, ran LP relaxation + CP-SAT on Orders 12 & 8, and swept all open classes with multi-threaded C++ forge:

| $|K|$ | Total $B_5$ Classes | Rigorously Proven `< 367` (LP) | Rigorously Proven `< 367` (CP-SAT) | Exact Mod-8 Dead for `367` | Open Classes | Max LP UB | Cold-Start Forge Max |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **12** | **45** | `2` | **`15`** (`14` + `ord12_1` in `4.55s`) | `0` | `28` | `490.9` | `330` |
| **8** | **166** | **`11`** | `0` (`8` top 20s runs `UNKNOWN`) | **`4`** (`Q_8`/`Z_8`, Thm B2-1M) | `151` (`155` for `368`) | `511.0` | `329` |
| **4** | **61** | — (skipped) | — | `0` | `61` | — | `329` (deep `336`) |
| **2** | **11** | — (skipped) | — | `0` | `11` | — | `326` (deep `334`) |
| **Total** | **283** | **`13`** | **`15`** | **`4`** (`367`-only) | — | — | — |

### Critical Negative Calibration: Cold-Start Spin-Glass Ceiling on $Q_K^{\text{ind}}$
Before drawing any heuristic inference from the `326–336` cold-start scores above, we tested **four** independent solvers on the **$\mathbb{Z}_5$ positive control** (`3,269` orbits, which is KNOWN to contain `ref367`):
1. Metropolis SA (`wb_c2_b21_orbit_forge.cpp`, `192M` steps): max **`324`**.
2. Hot `(2,1)`-swap polish (`96M` steps): max **`338`**.
3. Weighted-clique ARW-ILS (`192k` perturbations): max **`318`**.
4. 16-thread OR-Tools CP-SAT (`30.46s`, `3,367` box cliques): `UNKNOWN`, `ub = 525`, no feasible `>= 367`.

**Honest Conclusion:** Cold-start unweighted/orbit-weighted local search on $Q_K^{\text{ind}}$ (`1,000–3,300` orbits) hits a severe **spin-glass barrier around `318–338`** (in Cycle 1, `Z_5` only reached `367` via warm-seeding from `ref367`). Therefore:
- **100% Rigorous Closures:** `17/45` Order-12 classes (`< 367`), `11/166` Order-8 classes (`< 367`), and `4/166` Order-8 $Q_8/\mathbb{Z}_8$ classes (Theorem B2-1M, ruling out `367` and `369..375`).
- **Open (Unclosed by CPU heuristics):** The remaining `28` Order-12, `151` Order-8 (plus `155` for `368`), `61` Order-4, and `11` Order-2 classes require either tighter SDP/Lovász cuts or GPU/spectral warm-basin search (not cold CPU SA).

---

## 3. Strike B2-2: `C_5`-Catalytic Tower Substitution & `d_{23} > 0` `baseR5` Push

### 3.1 Strike B2-2b (`Sep19 -> C_5`, $\alpha_w((C_5^c)^q)$, `Sep7^{2,3} -> C_5`) — Kill-Switch Fired Cleanly
Executed in `scripts/wb_c2_b22_tower_subst.py` (`441.0s`, `cycle2/wb_c2_b22_tower_subst.json`) and `scripts/wb_c2_b22_s3b_relax_warm.py` (`272.6s`, `cycle2/wb_c2_b22_s3b_relax_warm.json`):

1. **Exact 19-Bucket `Sep19 -> C_5` CP-SAT on `Pow15to19Lower.s15_p0` (all 19 buckets `0..18` free):**
   - $d=16$ (`[2,1,2,1,1]`): `OPTIMAL = 150,928,469` (matches `Main.lean`).
   - $d=17$ (`[8,2,5,5,2]`): `OPTIMAL = 499,837,158` (matches `Main.lean`).
   - $d=18$ (`[28,5,10,22,5]`): **`OPTIMAL = 1,643,048,719`** (`+4,825,296` over `Main.lean` `1,638,223,423`; independently confirms Wedge A `#453`'s $d=18$ world record is the exact global optimum over all 19-bucket `C_5`-embeddings!).
   - $d=19$ (from `39,676` `[101,7,60,46,7]`): **`OPTIMAL = 5,357,559,836`** (`+4,763,984` over `Main.lean` `5,352,795,852`; subsequently surpassed by Wedge A's `39,684` `[95,13,64,37,13]` witness hitting `5,359,696,580`).
   - $d=20$ (`baseR5` `[359,8,341,26,8]`): `OPTIMAL = 18,184,231,617 < 18,184,849,857` (`Main.lean` `R10A^2` stays ahead by `+618,240`).
2. **Exact Weighted Codes $\alpha_w((C_5^c)^q)$ ($q = 2, 3, 4$):**
   - On `baseR5`: strictly monotone ascent `q=2: 3.258020737` (`5w`, `134,753`) $\to$ `q=3: 3.258061604` (`10w`, `49,475,407`) $\to$ `q=4: 3.258080773` (`21w`, `18,165,064,321`).
   - On `R170_w26`: `q=2: 3.258840066218` (`= W26`, `OPTIMAL`), `q=3: 3.258837373551` (`-2.69e-6`, `OPTIMAL`), `q=4: 3.258840066218` (`= W26`, `25w`, `FEASIBLE`). No higher-$q$ $C_5$-code beats `Wave26Lower`.
3. **Exact `49`-Block `Sep7^2 -> C_5` Bilinear CP-SAT:**
   - `R10A^2`: `3.258542047`; `R15^2`: `3.258679116`; `R20^2`: `3.258747853`; `R40×R55`: `3.258829366`; `R40×R75`: `3.258835884`; `R55×R75`: `3.258838912` (`-1.15e-6` vs `Wave26Lower`).
4. **Exhaustive `512`-Triple `S3b` Sweep + Warm-Started `343`-Block `Sep7^3 -> C_5` Relaxation:**
   - Evaluating all $8^3 = 512$ ordered triples (including `sigma` flips) of `{R40_w26, R45_w26, R55_w26, R75_w26}` under `S3b -> C2_s3b` confirmed `(R40, R75, R55)` (and its `sigma`-equiv `(R40s, R75, R55)`) is the **unique maximum** at `3.258840066218354` (runner-up `(R55, R75, R55)` at `3.258839364517477`, `-7.02e-7`).
   - Relaxing `R170_w26` from 7-letter `Sep7` to arbitrary 5-letter `C_5` assignments across all $7^3 = 343$ blocks (`216` maximal cliques) via warm-started alternating bilinear `(U, V)` CP-SAT directly at `S3b`'s tangent gradient (`6` rounds, `272.6s`) freely rebalanced `N`-blocks (`lens = [17,4,9,11,4]`, `[17,4,12,8,4]`, `[17,4,10,10,4]`) with **exact `+0.000000000000000` gain** over `Wave26Lower`.

**Verdict (Kill-Switch Fired):** `C_5`-tower substitutions on fixed `baseR5`/`Wave26` atoms are **rigid at `3.258840066218353`**. Breaking `Wave26Lower` asymptotically requires a genuinely new primal atom (e.g., $\alpha(C_7^5) \ge 368$, a new `367`-crystal with $b \ge 9$, or a `C_5 \boxtimes C_7^5` witness with $b - d_{23} \ge 9$).

### 3.2 Strike B2-2a (`d_{23} > 0` `X`-Deletion CP-SAT on `baseR5` in $C_5 \boxtimes C_7^5$)
Executed in `scripts/wb_c2_b22a_baseR5_d23.py` (`891.8s`, `25` CP-SAT solves, `cycle2/wb_c2_b22a_baseR5_d23.json`):
- Implemented exact two-sided `iw_in1/iw_in4` port routing from `I_W \ U_0` plus `side/del` 2-literal propagation and Lemma B2-0a (`U_1 \cap U_4 = \emptyset`).
- **Exact Calibration (`g_base_cal_d23_0`, `d_{23}=0`):** Hit **`OPTIMAL`** in `16.47s` at `[359, 8, 226, 141, 8]` (`b = 8, d_{23} = 0, Q_0 = W_{\text{baseR5}} = 134,753`), independently recovering Wall 33C's exact `b = 8` optimality under $d_{23} = 0$.
- **Relaxed $d_{23} > 0$ Sweep:** Across all 4 normalizer twists (`g_base, g_base_neg, g_frob2, g_inv`) with `d_{23} \in \{1, 2, 3, 4\}` targeting `b - d_{23} \ge 9` (`Q_0 \ge 134,761`) plus asymmetric `W_{B5} \ge 134,761` (`24` runs at `35s` each), **every run returned `UNKNOWN` with `0` improving solutions**.

---

## 4. Strike B2-3: $C_5 \boxtimes C_7^{3,4}$ Tight-Cut CP-SAT, LNS & C++ Forge

### 4.1 $C_5 \boxtimes C_7^3$ (`d=8` & `d=18`)
- **4-Tier Certified-Cut CP-SAT (`scripts/wb_c2_b23_c5_c7_3_tight_cpsat.py`, `450.3s`, `cycle2/wb_c2_b23_c5_c7_3_tight_cpsat.json`):** Added all `343` $2^3$-boxes ($\le 1$), `147` 1D lines ($\le 3$), `21` 2D 2-bands ($\le 10$), and `5` 3D pairs ($\le 33$) certified in `Main.lean`, plus Lemmas B2-0a & B2-0c. Global LP upper bound dropped from `12,517` to the exact 5-edge LP ceiling **`12,239`**:
  - `b=4, d_{23}=0` (`d=18` target `1,643,110,031`): `UNKNOWN` (`90.1s`, `ub = 1,643,110,031`).
  - `b=5, d_{23}=0` (`d=8` target `12,151`): `UNKNOWN` (`90.1s`, `ub = 12,151`).
  - `b=6, d_{23} \le 1` (`d=8` target `12,151`): `UNKNOWN` (`90.1s`, `ub = 12,159`).
  - Global `W_{\text{baseR5}} \ge 12,144`: `UNKNOWN` (`180.1s`, `ub = 12,239`).
- **16-Thread C++ `(2,1)`-Gain Forge (`scripts/wb_c2_b23_c5_fast_forge.cpp`, `384M` steps):** Matched exact `12,143 / 1,643,048,719` (`cycle2/wb_c2_b23_d3_{b5,s15}_forge.txt`, `0` conflicts).

### 4.2 $C_5 \boxtimes C_7^4$ (`d=9` & `d=19`)
- **Plateau Discovery (`scripts/wb_c2_b23_c5_c7_4_push.py`, `1,022.4s`):** Discovered multiple distinct `39,676` plateau phases (`b = 8, 9, 10, 11`, e.g. `[97, 11, 11, 91, 11]`) and exposed `s15_p0`'s exact `-61,312 \cdot d_{23}` gradient (`5,345,465,940 + 2,443,304(b-d_{23}) - 61,312 d_{23}`).
- **Exact Unrounded `W_S15`/`W_B5` LNS from `39,676` (`scripts/wb_c2_b23_c5_c7_4_exact_push.py`, `336.3s`):** Proved **`19/27`** LNS neighborhoods exact `OPTIMAL` at `39,676 / 5,357,559,836`.
- **Exact Unrounded `W_S15`/`W_B5` LNS from Wedge A's New `39,684` Record (`scripts/wb_c2_b23_c5_c7_4_from_39684.py`, `260.0s`):** Seeded from `witness_wa_c2_c5_c7_d4_pow9_39684_pow19_5359696580.json` (`[95, 13, 64, 37, 13]`, `b=13, d_{23}=7, b-d_{23}=6`), proved **`18/25`** LNS neighborhoods exact `OPTIMAL` (including unfreezing 40% of `U_0`, 60% of `U_2/U_3`, and 100% of port layers) at **`39,684 / 5,359,696,580`**.
- **16-Thread C++ `(2,1)`-Gain Forge (`640M` total steps across 4 runs):** Confirmed `0`-conflict local rigidity at both `39,676 / 5,357,559,836` (`wb_c2_b23_d4_{b5,s15}_forge.txt`) and `39,684 / 5,359,696,580` (`wb_c2_b23_d4_from39684_{b5,s15}.txt`).

---

## 5. Pure-Kernel Lean 4 Primal Candidates for `@formal-verifier-21`

All three candidates are strictly **primal** (`Theta(C_7)` / $C_7^{\boxtimes d}$), zero-axiom, pure-kernel formalizations:
1. **`c5_disjoint_port_reduction` (Lemma B2-0a):** 15-line proof that moving $S = U_1 \cap U_4$ into $(U_0, U_2)$ preserves $C_5 \boxtimes G$ independence with $\Delta W_{\text{baseR5}} = 0$, $\Delta W_{\text{s15}} = +61{,}312 |S|$, and $\Delta Q_0 = |S|(2c_0+c_1+c_4-2(c_2+c_3)-|S|)$.
2. **`no_q8_z8_indep_mod8_c7_pow5` (Theorem B2-1M):** Exact orbit-partition theorem proving that for all 4 explicit $Q_8/\mathbb{Z}_8$ classes (`147, 150, 151, 152` in `wb_c2_b21_exact_audit.json`), every $K$-invariant independent set $I \subseteq C_7^{\boxtimes 5}$ satisfies $|I| \bmod 8 \in \{0, 1, 2, 3\}$ (hence $|I| \neq 367$).
3. **`c5_c7_3_forced_d01_zero` (Lemma B2-0c):** Pure `omega` / finite-case proof that any $C_5 \boxtimes C_7^3$ independent set with $W_{\text{baseR5}}(U) \ge 12{,}144$ satisfies $c_0 + c_1 = 33$, $c_0 + c_4 \ge 29$, $5 \le 33 - c_0 \le 28$, $|U| \ge 71$, and $W_{\text{baseR5}}(U) \le 12{,}239$.

---

## 6. Standalone Audit & Hygiene Manifest

- **Zero-Shared-Code Self-Audit:** `/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_verify_all.py` independently re-verified:
  1. Lemma B2-0a (`10,000` random instances + `#449` counterexample),
  2. Lemma B2-0c (exhaustive 5-tuple sweep),
  3. Theorem B2-1M (full `16,807`-vertex orbit & group-closure audit for all 4 `Q_8`/`Z_8` classes),
  4. Complete 283-class coverage (`45 + 166 + 61 + 11`),
  5. Exact `s15_p0 -> C_5` (`1,643,048,719` & `5,357,559,836`) and `S3b` warm relaxation (`+0.00e+00`),
  6. `baseR5` `d_{23}=0` exact calibration (`OPTIMAL`, `b=8`, `Q_0=134,753`),
  7. All 6 C++ forge witness files (`0` conflicts + exact independent `W_baseR5`/`W_s15` recomputation from raw coordinates),
  8. Tight CP-SAT bounds (`12,239` LP UB on $d=3$; `18/25` `OPTIMAL` LNS rounds on $d=4$ from `39,684`).
  - **Result:** **`8/8 PASS, 0 FAIL`**.
- **Saved Artifacts (all under `/home/callard/shannon/research/02_discovery_stages/stage21/`):**
  - Report & Audit: `cycle2/wedge_b_c2.md`, `cycle2/wb_c2_verify_all.py`
  - JSON Certificates: `cycle2/wb_c2_b21_lowsym_b5.json`, `cycle2/wb_c2_b21_exact_audit.json`, `cycle2/wb_c2_b22_tower_subst.json`, `cycle2/wb_c2_b22_s3b_relax_warm.json`, `cycle2/wb_c2_b22a_baseR5_d23.json`, `cycle2/wb_c2_b23_c5_c7_3_exact.json`, `cycle2/wb_c2_b23_c5_c7_3_tight_cpsat.json`, `cycle2/wb_c2_b23_c5_c7_4_push.json`, `cycle2/wb_c2_b23_c5_c7_4_exact_push.json`, `cycle2/wb_c2_b23_c5_c7_4_from_39684.json`
  - Witness Files: `cycle2/wb_c2_b23_d3_{b5,s15}_forge.txt`, `cycle2/wb_c2_b23_d4_{b5,s15}_forge.txt`, `cycle2/wb_c2_b23_d4_from39684_{b5,s15}.txt`
  - Source Scripts: `scripts/wb_c2_*.{py,cpp}`
- **Hygiene Verified:** `.tmp_work` removed; `0` ELF binaries, `.bin`, `.pyc`, `__pycache__`, `.olean`, or `_nvcc_tmp` anywhere under `research/02_discovery_stages/stage21/`; `0` edits to any read-only path.
