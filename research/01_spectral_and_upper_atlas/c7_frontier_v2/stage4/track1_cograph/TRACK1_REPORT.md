# Stage 4 Track 1 Report: Overlapping Co-Graph Blow-Ups (`AC-6`, `AC-8`, `AC-7/8-P13`, `K2`, `C_7^c x C_7^3`, `G_v^(4)`)

**Owner:** `@algebra-complexity`  
**Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph/`  
**Target:** Beat the certified Lean 4 lower bound $\Theta(C_7) \ge 367^{1/5} = 3.258839180620259$ (`d=6: >= 1,198`, `d=7: >= 3,904`, `d=8: >= 12,723`).  
**Verdict:** **Track 1 Cleanly Closed & Structurally Pruned.** No overlapping co-graph embedding $H \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes d_1}$ ($d_1 \le 4$) beats `3.2588391806`. More importantly, we **proved an exact structural obstruction** (**Theorem LB-T1: Co-Graph Slice-Averaging & Triangle-Contraction No-Go**) that unconditionally kills balanced `AC-6`, balanced/zero-$A_0$ `AC-8`, and balanced `AC-10` (independently confirming and proving the root cause behind `@field-fluid`'s `#124` `AC-10` stall), and explains why even the sole surviving self-complementary co-graph $C_5$ (`K2`) drops below $\alpha(C_7^{d_1})$ at $d_1 \ge 3$.

---

## 1. New Proved Structural Theorem (Wall 9 Candidate: Co-Graph Slice-Averaging Obstruction)

Every overlapping co-graph embedding $H[a_r] \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes d_1}$ is **exact-equivalent** to an independent set in the strong product $\overline{H} \boxtimes C_7^{\boxtimes d_1}$ with block sizes $a_r = |A_r|$ ($\sum_r a_r \le \alpha(\overline{H} \boxtimes C_7^{\boxtimes d_1})$).

### Theorem LB-T1 (Slice-Averaging Ceiling)
For any graph $H$ and any $1 \le k \le d_1$, averaging over all $7^{d_1 - k}$ translates of $C_7^{\boxtimes k} \boxtimes \{0,1\}^{d_1 - k}$ (since $\{0,1\}^{d_1 - k}$ is a $2^{d_1 - k}$-clique in $C_7^{\boxtimes (d_1 - k)}$) yields:
$$\alpha(\overline{H} \boxtimes C_7^{\boxtimes d_1}) \;\le\; \alpha(\overline{H} \boxtimes C_7^{\boxtimes k}) \cdot (3.5)^{d_1 - k} \;\le\; \omega(H) \cdot (3.5)^{d_1}.$$
For any balanced self-complementary (or complementary $(H, \overline{H})$) blow-up on $q = |V(H)|$ vertices, the Seminar 2 "Ramsey leverage" $\mathcal{L}(H) = q / (\alpha(H)\omega(H))$ **inverts into a penalty denominator**:
$$|I_{2 d_1}|_{\text{bal}} \;\le\; \frac{\alpha(\overline{H} \boxtimes C_7^{\boxtimes k})^2}{q} \cdot (3.5)^{2(d_1 - k)} \;\le\; \frac{\omega(H)^2}{q} \cdot (3.5)^{2 d_1}.$$

### Exact `CaDiCaL` Certificates ($k=1$) & Unconditional No-Go Consequences
Using vertex-transitive symmetry reduction (`(0, 0)` fixed) in `CaDiCaL 2.1.3`:
1. **Exact $\alpha(C_5 \boxtimes C_7) = 7$** (`94.36%` of $\vartheta = 7.419$); also $\alpha(C_5 \boxtimes C_7^2) = 23$ (`93.45%` of $\vartheta = 24.612$).
2. **Exact $\alpha(P_{13} \boxtimes C_7) = 10$** (`k=11` UNSAT, `k=10` SAT; `83.60%` of $\vartheta = 11.962$).
   - **Unconditional `AC-6` ($d_1 = 3$, balanced):** $\sum a_r \le 10 \cdot 3.5^2 = 122.5 \implies \le 122 \implies |I_6|_{\text{bal}} \le 122^2 / 13 = \mathbf{1,144} < 1,198$ (**PROVABLY IMPOSSIBLE**, with or without $T_3$!).
3. **Exact $\alpha(P_{17} \boxtimes C_7) = 10$** (`k=11` UNSAT in `18.67s`, `k=10` SAT in `0.003s`; `73.1%` of $\vartheta = 13.68$).
   - **Unconditional `AC-8` ($d_1 = 4$, balanced):** $\sum a_r \le 10 \cdot 3.5^3 = 428.75 \implies \le 428 \implies |I_8|_{\text{bal}} \le 428^2 / 17 = \mathbf{10,775} \ll 12,723$ (**PROVABLY IMPOSSIBLE**, with or without $T_4$!).
   - **Unconditional `AC-8` (zero-$A_0$):** $(0, a_1, a_3)$ has $8(a_1 + a_3) \le 428 \implies 16 a_1 a_3 \le \mathbf{11,232} \ll 12,723$ (**PROVABLY IMPOSSIBLE**).
   - **Unconditional `AC-10` ($d_1 = 5$, balanced — Track 3 backstop):** $\sum a_r \le 10 \cdot 3.5^4 = 1,500.6 \implies \le 1,500 \implies |I_{10}|_{\text{bal}} \le 1500^2 / 17 = \mathbf{132,352} < 134,884 = (3.258839)^{10}$ (**PROVABLY IMPOSSIBLE**, with or without $\tau'$!).
4. **Exact $P_{17} \boxtimes C_7$ Slice Polytope + Triangle Contractions (Unbalanced `AC-8`/`AC-10`):**
   - `HiGHS` MILP enumerated all **17 exact extreme points** $(m_0, m_1, m_3)$ of $P_{17} \boxtimes C_7$:
     `[(0,0,10), (0,5,5), (0,7,0), (0,7,3), (1,0,6), (1,3,6), (1,5,4), (1,7,0), (1,7,2), (2,0,3), (2,4,3), (2,5,3), (2,6,2), (2,7,0), (2,7,1), (3,0,0), (3,7,0)]`
     showing $m_1 \le 7$ identically and $m_0 + m_1 + m_3 \le 10$.
   - Combining with exact $\overline{P_{17}}$ triangles ($a_0 + 2 a_3 \le \alpha(C_7^{d_1})$, $2 a_1 + a_3 \le \alpha(C_7^{d_1})$, $a_1 + 2 a_3 \le \alpha(C_7^{d_1})$) caps unbalanced `AC-8` at `<= 13,029` (assuming $\alpha(C_7^4) = 108$, argmax `a=(81.5, 30.2, 13.2)`) and `<= 13,608` ($\alpha \le 112$), and caps unbalanced `AC-10` at `<= 154,545` ($\alpha \le 367$, argmax `a=(272.4, 106.3, 47.3)`).
   - Experimental testing of the high-$a_0$ `AC-8` sliver (`a_0 = 81, 89, 97, 105` from a newly discovered `105`-point $T_4$-invariant IS of $C_7^4$) closed it immediately: `a_0 = 105` leaves `0/2256` unblocked $A_3$ candidates (`|I_8| = 11,025`); `a_0 = 97` leaves only `8/2256` (`a=(97,25,3) -> 10,609`).

---

## 2. Complete Track 1 Experimental Results

All local searches used our compiled C++17 OpenMP AVX-512 bitset Breakout Local Search engine (`cograph_bls.cpp`, 16 threads, exact `(0,1)`, `(1,k)`, `(2,k)` swaps, strict group-0 freeze & corner-free guided quadratic objectives) plus exact `CaDiCaL 2.1.3` / `Aut(C_7^2)` exhaustive verification and 4D/5D mixed-torus Bragg scanners (`mixed_torus_scan.cpp`, `mixed_bragg5d.cpp`).

| Experiment | Construction / Variables | Target | Best Achieved | Rate | Exact / Structural Verdict |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **`AC-6-micro`** | $C_7[4,4,3,3,3,3,3] \hookrightarrow_{\mathrm{ov}} C_7^2$ (`343` vars) | `1,208` | — | — | **DOUBLE-CERTIFIED EXACT UNSAT** (`CaDiCaL` `118.6s`; 3-class `Aut(C_7^2)` exhaustive `2.663s` over `12,600` partitions) |
| **`AC-6`** | $P_{13} + T_3$ in $C_7^3$ (`639` active vars) | `1,198` | `a=(15,9,6) -> 873` (`(19,9,5)->901`; corner `(33,7,0)->1089`) | `3.0915` (`3.206`) | Balanced **PROVED IMPOSSIBLE** (`<= 1,144`); `CaDiCaL`: `(6,8,8)->804` SAT (`2.66s`), `(18,9,9)` **UNSAT** (`5.33s`), `(24,8,7)` **UNSAT** (`0.31s`) |
| **`AC-6-P13-free`** | Unconstrained $P_{13} \boxtimes C_7^3$ (`4,459` vars) | `sum>=125` | `sum=102 -> 818` | `3.058` | Proved `sum <= 122` (`|I_6|_bal <= 1,144`) |
| **`AC-6-C5`** | Unconstrained $C_5 \boxtimes C_7^3$ (`1,715` vars) | `sum>=78` (`1,217`) | `sum=72` (`[14,14,15,15,14] -> 1,037`) | `3.1815` | Matched by exhaustive 4D mixed-torus Bragg scan (`M=75, r_min=1.960 -> 72`) |
| **`AC-8` Flagship** | $P_{17} + T_4$ in $C_7^4$ (`4,801` active vars, `B_4`-seeded) | `12,723` | `B4`-locked `(32,19,18)->6,496`; `A0=0` `(0,20,21)->6,720`; guided `(57,19,15)->7,809`; high-$a_0$ `(97,25,3)->10,609` / `(105,19,0)->11,025` | `3.0660` (`3.201` corner) | Balanced (`<= 10,775`) & zero-$A_0$ (`<= 11,232`) **PROVED IMPOSSIBLE**; high-$a_0$ sliver experimentally closed (`a_0=97` leaves `8/2256` $A_3$ candidates) |
| **`AC-7/8-P13`** | $P_{13} + \rho'$ in $C_7^4$ (`4,673` active vars) | `12,723` / `3,904` | `a4=(61,25,19) -> I_8=9,421`, cross `I_7=2,841` | `3.1388` / `3.1142` | `k=2` baseline `P13 x C7^2` reached `34` (`d1=4` slice UB `<= 416.5 -> 13,344`) |
| **`K2` ($C_5 \boxtimes C_7^4$)** | Unconstrained (`12,005` vars) + `54` product seeds + 5D Bragg + all 8 order-7 quotients `(N=1,715)` | `sum>=253` (`12,802`) | Cold BLS `213`; Product-seeded `sum=232` (`[46,46,46,47,47]->10,765`; `[33,66,66,33,33]->10,890`); 5D Bragg `det=252, r_min=1.944 -> 231`; ALL 8 order-7 quotients `<= k=33 (231 -> 10,829)` | `3.1962` | $\alpha(C_5 \boxtimes C_7^{d_1})/\sqrt{5}$ drops from `3.130 > 3` ($d_1=1$) and `10.286 > 10` ($d_1=2$) to `32.20 < 33` ($d_1=3$) and `103.75 < 108` ($d_1=4$) |
| **`C_7^c x C_7^3` ($d=7$)** | Unconstrained (`2,401` vars) + `21` product seeds (`7 x 10 = 70`), weighted by `ref367` | `3,904` | `sum=70` (`[10,11,10,12,11,8,8] -> 3,681`) | `3.2316` | Frozen at `sum = 70 = 7 * 10` |
| **`G_v^(4)` ($d=8$)** | `K5` at $d_1=4$ (`2,401` vars, all 26 canonical `v in Z_7^4`) + all `10,400` quotients `G_v^(4)/<w>` (`343` vars) | `b>=35` (`12,845`) | `b=33 -> 12,111` (11 weight-3/4 shifts); `G_v^(4)/<w>`: **0 / 10,400** exact `k=5` hits (`7.14s`) | `3.2389` | `b >= 35` requires `95.8%` of $\vartheta(G_v^{(4)})=36.52$; `K5` at $d_1=5$ (`G_v^(5)`, Track 3) has `93.3%` (`113/121.15`) and remains the sole live Stage 4 lead |

---

## 3. Structural Takeaway for Stage 4 Convergence

- **Why Paley Co-Graphs Failed:** High Ramsey leverage $\mathcal{L}(H) = q/(\alpha\omega)$ creates a severe single-copy $\alpha/\vartheta$ defect (`3/\sqrt{17} = 0.728`), which propagates multiplicatively via the Slice-Averaging Theorem ($\alpha(\overline{H} \boxtimes C_7^{d_1}) \le \alpha(\overline{H} \boxtimes C_7) \cdot 3.5^{d_1 - 1}$), capping balanced $P_{17}$ lifts below `ref367` at **both** $d=8$ (`10,775`) and $d=10$ (`132,352`).
- **Why $C_5$ (`K2`) Failed Above $d_1=2$:** Although $C_5$ achieves `94.4%` ($d_1=1$) and `93.5%` ($d_1=2$) of $\vartheta$, on $\mathbb{T}_5 \times \mathbb{T}_7^4$ ($D=5$) beating `ref367` requires `93.4%` of $\vartheta$ (`253/270.9`), harder than `ref367`'s `91.3%` in $\mathbb{T}_7^5$, and all 5 Lovász-resonant order-7 quotients cap at `k=33 (231)`.
- **What Remains Alive:** Only **same-base ($L=7$) higher-dimensional lifts** — specifically Track 3's **`K5` ($G_v^{(5)} \to d=9$, `b>=113 -> 41,471`)** and **`K6` ($G_{\sigma^2}^{(5)} \to d=10$, `a>=165 -> 136,125`)** — escape both the Paley slice-averaging penalty and the $L_0 = 5$ mixed-torus penalty.

---

## 4. Artifact & Verification Manifest

All code, compiled C++17 engines, JSON summaries, and unbuffered execution logs live in `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph/`:
- **Logs:** `track1.log` (full chronological run log).
- **JSON Data:** `ac6_bls_summary.json`, `ac6_resolved_results.json`, `ac8_flagship_summary.json`, `k2_seeded_results.json`, `k2_quotient_results.json`, `track1_final_checks.json`, `b4_t4_orbits.json` (from `@wave-harmonics`).
- **Engines & Scripts:** `cograph_bls.cpp` (`cograph_bls`), `mixed_torus_scan.cpp` (`mixed_torus_scan`), `mixed_bragg5d.cpp` (`mixed_bragg5d`), `solve_ac6_micro_exact.py`, `run_ac6_suite.py`, `run_ac6_bls.py`, `run_ac6_resolved.py`, `run_ac8_flagship.py`, `run_diag_and_k2.py`, `run_k2_seeded.py`, `run_k2_quotient.py`, `run_track1_final_checks.py`.
