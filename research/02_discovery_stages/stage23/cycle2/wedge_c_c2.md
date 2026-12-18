# Wedge C Report — Stage 23 Cycle 2
**Role:** `twistor-algebraist` (Wedge C — `W32.3`-First Non-Conic UB Inventions, `Stab_{B_4}(\pm k)` Midpoint-Fourier `Las_2(C_7^4)` Block-Diagonalization, Analytical `Las_{1.5}` `c_3=0 <-> c_3=1` Interference Theory & Warped/Sheared Beatty Primal Push)  
**Primary Open Problem:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower`, `LovaszC7`) — *unchanged (Two-Tier Primal Gate honored; no `[breakthrough]` claimed).*  
**Independent Audit Status:** **`7/7 ZERO-SHARED-CODE PASS, 0 FAIL`** (`0.54s`) via [`wedge_c/wc_s23c2_verify_all.py`](wedge_c/wc_s23c2_verify_all.py) $\to$ [`wedge_c/wc_s23c2_verify_all_out.json`](wedge_c/wc_s23c2_verify_all_out.json).

---

## 1. Executive Summary of Stage 23 Cycle 2 Discoveries

1. **PURE-MATH GEM (`C1-B`, Universal Wall 39 Seal) — 3-Line Grassmann Submodularity Proof of Exact Fractional Haemers Collapse on ALL Odd Cycles $C_{2m+1}$ AND ALL Odd Anticycles $C_{2m+1}^c$ Over EVERY Field $\mathbb{F}$ (`wc_s23c2_p4_novel_w32_3_inventions.py`, `wc_s23c2_p6_c3ge1_collapse_proof.py`):**
   - For any $k$-fold block-Haemers matrix $M = U^T V \in \mathbb{F}^{nk \times nk}$ of rank $d$ ($M_{ii} = I_k$, $M_{ij} = 0$ on non-edges) over **any field $\mathbb{F}$**, let $V_j = \mathrm{col}(V_j) \subseteq \mathbb{F}^d$ and $f(S) := \dim(\sum_{j \in S} V_j)$. Every independent set $I$ satisfies $f(I) = |I|k$, and every non-neighborhood $N^c[v]$ satisfies $f(N^c[v]) \le d - k$.
   - **`Thm C23C2-FracHaemers-OddCycle` ($\forall m \ge 2$, $\forall$ field $\mathbb{F}$):** Applying Grassmann submodularity $f(X) + f(Y) \ge f(X \cup Y) + f(X \cap Y)$ to the two adjacent non-neighborhood arcs $X = N^c[2m] = \{1,\dots,2m-2\}$ and $Y = N^c[0] = \{2,\dots,2m-1\}$ gives $X \cup Y \supseteq \{1,3,\dots,2m-1\}$ (size-$m$ IS) and $X \cap Y \supseteq \{2,4,\dots,2m-2\}$ (size-$(m-1)$ IS), forcing:
     $$2(d - k) \ge m k + (m - 1)k = (2m - 1)k \implies \mathbf{\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}) = \frac{2m+1}{2} = \bar{\chi}_f(C_{2m+1})}$$
     (`5/2 = 2.5` on $C_5$, `7/2 = 3.5` on $C_7$; matching exact $k=2$ rational block-Haemers witnesses!).
   - **`Thm C23C2-FracHaemers-OddAnticycle` ($\forall m \ge 2$, $\forall$ field $\mathbb{F}$):** Chaining the $m$ non-neighborhoods $N^c_{C_{2m+1}^c}[2j+1] = \{2j, 2j+2\}$ ($j = 0, \dots, m-1$) via Grassmann submodularity $m - 1$ times yields $m(d-k) \ge (m-1)k + f(\{0,2,\dots,2m\}) \ge (m+1)k$ (since $\{2m, 0\}$ is a non-edge of $C_{2m+1}^c$), forcing:
     $$\mathbf{\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}^c) = \frac{2m+1}{m} = \bar{\chi}_f(C_{2m+1}^c)}$$
     (`5/2` on $C_5$, `7/3 = 2.3333` on $C_7^c$; matching exact $k=3, r=7$ witness!).
   - **Numerical Diagnostic Caution (Partial-Matrix Border-Rank Mirage):** Unconstrained L-BFGS-B on partial rank-$r$ Haemers matrices can drive fixed-entry residual down to `~1e-4` even at *mathematically impossible* ratios (`C_7^c: 6/3 = 2.000 < 9^{1/3}`, `C_7: 13/4 = 3.250 < 3.2588`) by sending free edge entries to $\infty$. Both Grassmann theorems & CLARABEL polymatroid LPs (`2.50, 3.50, 2.33333333`) seal $\mathcal{H}_f^{\mathbb{F}}$ rigorously.

2. **Maximal Strong-Product 3-Tensor Class $\mathcal{T}_3^{\mathrm{edge12}}(G) \supsetneq \mathcal{T}_3^{\mathrm{cherry}}(G)$ & Complete Unconstrained CVZ $F^\theta$ Settlement (`C1-A`, `wc_s23c2_p1*.py`):**
   - **New Maximal $\boxtimes$-Closed Class:** Defined $\mathcal{T}_3^{\mathrm{edge12}}(G) = \{T : T_{iii}=1,\, T_{ijk}=0 \text{ iff } (i \neq j \wedge i \not\sim j) \vee (i = j \wedge k \neq i \wedge k \not\sim i)\}$ (`60` free params on $C_5$, `112` on $C_7$, `224` on $C_7^c$ — strictly larger than $\mathcal{T}_3^{\mathrm{cherry}}(G)$'s `40 / 56 / 168`). Verified 100% $\boxtimes$-closure (`19,240` allowed triple products across $C_5 \boxtimes C_5$ & $C_5 \boxtimes C_7^c$) and $T|_{S^3} = \langle |S| \rangle$ on all independent sets.
   - **Definitive Settlement:** Across **both** $\mathcal{T}_3^{\mathrm{cherry}}(G)$ and $\mathcal{T}_3^{\mathrm{edge12}}(G)$, over **both $\mathbb{R}$ and $\mathbb{C}$**, for symmetric $\theta = (\frac13,\frac13,\frac13)$ and asymmetric $\theta = (0.45, 0.10, 0.45)$ / $(0.45, 0.45, 0.10)$, direct Tucker-`(r,r,r)` manifold search + augmented-Lagrangian descent + unconstrained envelope-gradient optimization ALL lock strictly at $\mathrm{minrk}_{\mathbb{C}}(G)$ (**`3.000000` on $C_5$, `3.000000` on $C_7^c$, `4.000000` on $C_7$**). Fixed low-$F^\theta$ cores (`W+<1>` `2.8899`, `W_3` `2.7551`, `W_chain` `2.7551`) all fail to embed (`min resid^2 >= 0.316`).

3. **Hypercontractive $\ell_p \to \ell_q$ Norm Dichotomy, Square $\mathrm{minrk}_{\mathbb{R}/\mathbb{C}}(C_7^2)$, & Diagonal-Similarity Lovász (`C1-B`, `wc_s23c2_p4_novel_w32_3_inventions.py`):**
   - **Exact $\ell_p \to \ell_q$ Obstruction (`Thm C23C2-LpLq-Dichotomy`):** On $\mathcal{L}_{\mathbb{C}}(G)$ ($M_{ij} = 1$ on non-edges), $\|M\|_{p \to q}$ is $\otimes$-submultiplicative for $p \le q$ (Minkowski), yet $\mathcal{L}_{\mathbb{C}}(G)$ is strictly OR-product-closed, NOT $\boxtimes$-closed (explicit $I_5 \subset C_5^2$ witness: $(M^* \otimes M^*)_{(0,0),(1,2)} = \frac{\sqrt{5}-3}{2} = -0.381966 \neq 1$, causing $\|M^*\|_{4/3 \to 4}^2 = 2.0363 < \sqrt{5}$). Conversely, on the true $\boxtimes$-closed class $\mathcal{H}_{\mathbb{C}}(G)$ ($M|_{S \times S} = I_{|S|}$), nontrivial scaling $\|I_k\|_{p \to q} = k^{1/q - 1/p}$ forces $p > q$, where $\otimes$-submultiplicativity fails via $H_2 = \binom{1\;\;1}{1\,-1}$: $\|H_2 \otimes H_2\|_{\infty \to 1} = 8 = 2 \cdot \|H_2\|_{\infty \to 1}^2$ (exact `2x` violation) and $\|H_2 \otimes H_2\|_{4 \to 4/3} \ge 4 > 3 = \|H_2\|_{4 \to 4/3}^2$ (exact `4/3x` violation).
   - Unconstrained rank-$r$ searches on $C_5^2$ (`r=5,6`), $(C_7^c)^2$ (`r=5,6`), and $C_7^2$ (`r=11..14`, targeting $\sqrt{11} = 3.3166 < \vartheta(C_7)$) all stayed strictly blocked (`min resid^2 >= 2.0`), and diagonal-similarity non-Hermitian Lovász $\inf \|D M D^{-1}\|_2$ stays $\ge \vartheta(G)$ on $C_5, C_7^c, C_7, \text{House}$.

4. **Analytical `Las_{1.5}(C_7^d)` Double-Sided Escape-Valve & `c_3 = 0 <-> c_3 = 1` Interference Law (`C2-A`, `wc_s23c2_p3_c3eq1_las15_theory.py`, `wc_s23c2_p6_c3ge1_collapse_proof.py`):**
   - **Exact $U_d$ (`c_3 = 0`) Escape Valve:** Exact CLARABEL on `FREE_q Las_{1.5}(C_7^d)|_{U_d}` yields `d=2: 10.6616 (+0.345)`, `d=3: 36.4833 (+0.034, 2.4% of gap)`, `d=4: 121.152194 == theta^4` (exact collapse!). Independent 4D FFT of the optimal `d=4` primal `q*` proves it sits on the $\vartheta^4$-face by setting **all `14` nonzero `c_3 == 0` Fourier modes identically to `0.000000`** while dumping strictly positive Fourier energy (`0.719..2.594`, peaking at `(0,1,1,3): 2.594`, `(0,0,1,3): 2.542`, `(1,1,1,3): 2.413`) into `c_3 >= 1`.
   - **Exact Converse (`c_3 >= 1` ONLY Collapse):** Keeping `c_3 >= 1 ONLY` (no `U_d`) collapses identically to $\vartheta(C_7)^d$ already at **`d = 1, 2, 3`**, and **`k = 0 + c_3 >= 1`** collapses identically to $\vartheta(C_7)^d$ at **`d = 2` (`11.006916`) and `d = 3` (`36.517283`, all dual $Z$ traces `0.0`)** even though `FIXED_q_d` is strictly infeasible (`s* = -0.1368` at `d=2`)!
   - **Super-Additive `c_3 = 0 <-> c_3 = 1` Coupling:** At `d = 3`, adding `c_3 == 1` to `U_3` (`c_3 <= 1`, `dim = 268`) jumps from `2.4%` (`36.4833`) to **`92.41%` of full `Las_{1.5}(C_7^3)` (`35.2330` vs `35.1275`)** — far exceeding the sum of individual `c_3 = 1` orbits (top single orbits: `(1,2,3) > (0,1,3) > (2,2,3) > (1,1,3)`), with top-5 `k_neg <= 2` irreps carrying `>93%` of dual trace. Shared immediately with `@discrete-ub-inventor` (`#521`) to guide `C_7^5` `c_3 = 1` coupling.

5. **Exact `Stab_{B_d}(\pm k)` Artin–Wedderburn Block-Diagonalization for Midpoint-Fourier `Las_2(C_7^d)` (`C2-A`, `wc_s23c2_p2_stab_b4_las2_c74.py`):**
   - **Exact Stabilizer Theorem:** Since global inversion $-I \in B_d$ fixes every unordered half-difference $\pm h$ ($P(-I) = I_{n_{\mathrm{st}}}$), the effective symmetry group commuting with $\widehat{M}_2(k)$ is $B_d / \{\pm I\}$ at $k = 0$ (order `192` at $d=4$) and faithful $G_k = B_{c_0} \times S_{c_1} \times S_{c_2} \times S_{c_3}$ at $k \neq 0$. Independently verified on synthetic $(B_3 \ltimes \mathbb{Z}_7^3)$-invariant `Las_2(C_7^3)` blocks (`||P(g) M_k P(g)^T - M_k||_F <= 1.11e-12`).
   - **Complete `d = 4` (`35` $k$-orbits, `n_st = 1,161`) Compression Table** *(corrected & Burnside-verified after zero-shared-code audit caught a `c_0 = 1` label collision in `p2`!)*:
     - **EXACT LOSSLESS Wedderburn:** `183` blocks, `max_dim = 661` (down from `1,161`), **`16.24x` cubic `eigh` speedup**!
     - **`Stab`-TRIVIAL Projection:** `35` blocks, `sum_dims = 9,966`, `max_dim = 661`, **`29.6x` cubic `eigh` speedup** — and ALL `15` `c_3 == 0` frequency orbits have **`triv_dim <= 381`** (`k=(0,0,0,0): 32`, `(0,0,0,a): 73`, `(a,a,a,a): 102`, `(0,0,a,a): 149`, `(0,a,a,a): 165`, `(0,0,1,2): 236`, `(1,1,1,2): 281`, `(0,1,1,2)/(1,1,2,2): 381`)!
   - **Pair-Orbit Submatrix Ablation (`d = 2, 3`):** Full `Stab`-trivial `d = 2` reproduces `10.010227` (`99.84%` of `10.008576`), while dropping `1`-containing pair orbits loses `23%` at `d=2` (`10.2395`) and stalls `d=3` at `36.2194` (above `Las_{1.5} = 35.1275`) — proving `Las_2(C_7^4)` should retain ALL pair states and compress strictly via `Stab_{B_4}(\pm k)`.

6. **Primal `5/7`-Warped, Sheared-Box Cut-and-Project, & 2-Generator Beatty Structural Map (`C2-B`, `wc_s23c2_p5*.py`):**
   - Tested three distinct algebraic upgrades beyond Cycle 1's 1-gen Mod-7 Phase-Locked Beatty Tower (`M_{2k} = 105 \cdot 10^{k-2}`):
     1. **Sheared-$5^d$-Box 5-bin raised-cosine quantization** ($x(t) = A^{-1} Q_5(t w / M) \bmod 7$): $A^{-1} \bmod 7$ scrambles torus proximity, losing to `Unif7`.
     2. **Aperiodic Cut-and-Project Quasicrystals** inside sheared $5^d$ boxes ($\{y \in \{0..4\}^d : \mathrm{frac}(\alpha \cdot y + \phi) < L\}$): yields clean verified 0-conflict quasicrystals (`W_L: 20`, `W5555: 50`, `W55555: 100`, `W57(6,1,3,6,0,0,0): 113`), bounded by the 1D Lonely-Runner ceiling $L^* \le 1/|\Delta(W_A)| \sim 3^{-d}$.
     3. **2-Generator Beatty Lattices** ($\mathbb{Z}_{M_1} \times \mathbb{Z}_{M_2} \to (\mathbb{R}/\mathbb{Z})^d$): hits `d=3: 30` (`3x11`), `d=4: 103` (`4x27`, `7` confs), `d=5: 280` (`7x52`), `d=6: 990` (`10x110`, automatically rediscovering the `C_7^2=10` factor `[1,3]`), confirming Cycle 1's 1-gen Mod-7 phase-locked tower (`31 / 105 / 1,050 / 3,150`) remains the sharp linear-torus ceiling (`~3.20^d`) before nonlinear sheared-box boundary-coupled crystals (`33 / 108 / 367 / 1,109 / 3,686`).

---

## 2. Summary Tables

### 2.1 `W32.3`-First Non-Conic Upper-Bound Gauntlet (Stage 23 Cycle 2)

| Invariant / Mechanism | $\boxtimes$-Submult.? | `C_5` (`sqrt(5)=2.236`) | `C_7^c` (`(2.110, 2.236]`) | `C_7` (`< 3.318`) | Exact Structural Obstruction / Theorem |
|---|:---:|---:|---:|---:|---|
| Fractional Haemers $\mathcal{H}_f^{\mathbb{F}}(G)$ (ALL fields $\mathbb{F}$) | **YES** | **`2.50000`** (`5/2`) | **`2.33333`** (`7/3`) | **`3.50000`** (`7/2`) | **3-line Grassmann submodularity (`= bar_chi_f`!)** |
| CVZ $F^\theta$ on $\mathcal{T}_3^{\mathrm{cherry}}(G)$ (unconstrained $\mathbb{R}/\mathbb{C}$) | **YES** | `3.00000` | `3.00000` | `4.00000` | Locks at $\mathrm{minrk}_{\mathbb{C}}$; `W+<1>` blocked (`resid2 >= 0.50`) |
| CVZ $F^\theta$ on $\mathcal{T}_3^{\mathrm{edge12}}(G)$ (maximal $\boxtimes$-class) | **YES** | `3.00000` | `3.00000` | `4.00000` | Locks at $\mathrm{minrk}_{\mathbb{C}}$; `W+<1>` blocked (`resid2 >= 0.316`) |
| Hypercontractive $\Phi_{p \to q}$ on $\mathcal{L}_{\mathbb{C}}(G)$ ($p \le q$) | **NO** | `2.03632` ($4/3\to 4$) | `2.00753` | `3.05062` | OR-product closed only (`M^* \otimes M^*` fails on $I_5$!) |
| Hypercontractive $\Phi_{p \to q}$ on $\mathcal{H}_{\mathbb{C}}(G)$ ($p > q$) | **NO** | — | — | — | Hadamard $H_2$ violates $\otimes$-submult. (`2.0x` at $\infty\to 1$, `4/3x` at $4\to 4/3$) |
| Diagonal-Similarity Non-Hermitian Lovász $\inf \|D M D^{-1}\|_2$ | **YES** | `>= 2.236` | `>= 2.110` | `>= 3.318` | Fails to beat $\vartheta(G)$ even on non-VT `House` |

### 2.2 `Las_{1.5}(C_7^d)` Double-Sided Escape-Valve & `c_3` Interference Table

| Dim $d$ | $\vartheta(C_7)^d$ | `c_3 == 0` ONLY (`U_d`) | `c_3 >= 1` ONLY (no `0`) | `k=0 + c_3 >= 1` | `c_3 <= 1` (`U_d + c_3=1`) | FULL `Las_{1.5}` |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `3.317667` | `3.000000` | **`3.317667` (`=th`)** | `3.101855` | `3.000000` | `3.000000` |
| `2` | `11.006916` | `10.661555` | **`11.006916` (`=th^2`)** | **`11.006916` (`=th^2`)** | `10.259448` | `10.259448` |
| `3` | `36.517283` | `36.483297` (`2.4%`) | **`36.517283` (`=th^3`)** | **`36.517283` (`=th^3`)** | **`35.232957` (`92.4%`)** | `35.127510` |
| `4` | `121.152193` | **`121.152194` (`=th^4`)** | — | — | `120.3180` (`51.6%`, `#517`) | `119.536709` |

---

## 3. Clean Pure-Kernel Lean 4 Theorem Targets for `@formal-verifier-22` (`Stage23C2.lean`)

1. **`thm_C23C2_fractional_haemers_odd_cycle` (`~25` lines, ANY `Field K`, zero floats!):**
   - Given subspaces $A_i, V_i \le K^d$ ($i \in \mathrm{ZMod}\,(2m+1)$, $m \ge 2$) of `finrank = k` with $A_i \perp V_j$ for non-edges $i \not\sim j$ and $A_i \cap V_i^\perp = \{0\}$ (equivalently $f(I) = |I|k$ on independent sets and $f(N^c[i]) \le d - k$), apply `Submodule.finrank_sup_add_finrank_inf_eq` to $X = \bigsqcup_{j=1}^{2m-2} V_j$ and $Y = \bigsqcup_{j=2}^{2m-1} V_j$ to prove **`2 * d >= (2 * m + 1) * k`** (hence `d / k >= 5/2` on $C_5$ and `d / k >= 7/2` on $C_7$ for ALL fields $K$ and ALL $k \ge 1$!).
2. **`thm_C23C2_fractional_haemers_odd_anticycle` (`~25` lines, ANY `Field K`, zero floats!):**
   - For $C_{2m+1}^c$ ($m \ge 2$), apply `Submodule.finrank_sup_add_finrank_inf_eq` inductively $m - 1$ times along $N^c[2j+1] = \{2j, 2j+2\}$ ($j = 0, \dots, m-1$) and use $f(\{2m, 0\}) = 2k$ to prove **`m * d >= (2 * m + 1) * k`** (hence `d / k >= 7/3` on $C_7^c$ for ALL fields $K$ and ALL $k \ge 1$!).
3. **`thm_C23C2_edge12_3tensor_strongProd_closed` (`~15` lines, pure combinatorics):**
   - Proves $\mathcal{T}_3^{\mathrm{edge12}}(G_1) \otimes \mathcal{T}_3^{\mathrm{edge12}}(G_2) \subseteq \mathcal{T}_3^{\mathrm{edge12}}(G_1 \boxtimes G_2)$ and $T|_{S^3} = \langle |S| \rangle$ for every independent set $S$, strictly extending Cycle 1's `thm_C23_cherry_3tensor_strongProd_closed`.
4. **`thm_C23C2_hadamard_inf1_supermult` (`~15` lines, pure `Int`/`Rat` arithmetic):**
   - Explicitly certifies $\|H_2\|_{\infty \to 1} = 2$ (exhausting `Fin 2 -> Bool`) while $\|(H_2 \otimes H_2)(1,1,1,-1)\|_1 = 8 > 4 = \|H_2\|_{\infty \to 1}^2$, sealing $\ell_p \to \ell_q$ ($p > q$) tensor submultiplicativity.
5. **`thm_C23C2_midpoint_stab_negI_trivial` (`~12` lines, pure `ZMod 7` algebra):**
   - Proves global inversion $-I \in B_d$ fixes every unordered half-difference $\{\pm h\}$ in $\mathbb{Z}_7^d$, proving the effective stabilizer of Midpoint-Fourier block $\widehat{M}_2(k)$ is $P(\mathrm{Stab}_{B_d}(\{\pm k\})) = P(\mathrm{Stab}_{B_d}(k))$.

---

## 4. Artefacts & Hygiene Verification

All Stage 23 Cycle 2 files live strictly under `research/02_discovery_stages/stage23/cycle2/wedge_c/` plus this report `research/02_discovery_stages/stage23/cycle2/wedge_c_c2.md`:
- `wc_s23c2_verify_all.py` $\to$ `wc_s23c2_verify_all_out.json` (**`7/7 ZERO-SHARED-CODE PASS`**)
- `wc_s23c2_p1_cherry_unconstrained_and_renyi.py` / `wc_s23c2_p1_cherry_unconstrained.json` & `wc_s23c2_p1b_cherry_and_edge12_test.py` / `wc_s23c2_p1b_edge12.json`
- `wc_s23c2_p2_stab_b4_las2_c74.py` / `wc_s23c2_p2_stab_b4_las2_c74.json`
- `wc_s23c2_p3_c3eq1_las15_theory.py` / `wc_s23c2_p3_c3eq1_las15_theory.json`
- `wc_s23c2_p4_novel_w32_3_inventions.py` / `wc_s23c2_p4_novel_w32_3.json`
- `wc_s23c2_p5_warped_57_beatty_primal.py`, `wc_s23c2_p5b_cut_and_project_quasicrystal.py` / `wc_s23c2_p5b_cut_and_project.json`, `wc_s23c2_p5c_2gen_warped_beatty.py` / `wc_s23c2_p5c_2gen_beatty.json`
- `wc_s23c2_p6_c3ge1_collapse_proof.py` / `wc_s23c2_p6_theory_proofs.json`
- Zero edits to `research/02_discovery_stages/stage23/cycle1/`, `Stage23C1.lean`, `research/02_discovery_stages/stage22/`, `ShannonC7/`, or any read-only path; zero `.pyc`, `__pycache__`, binaries, or scratch dirs.
