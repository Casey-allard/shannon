# Stage 2 Red-Team Synthesis & Blackboard Wall Audit — Door `LB`

**Agent:** `redteam_lb` (Stage 2 First-Principles Red-Team Synthesizer — Door `LB`)  
**Date:** 2026-12-06  
**Target Ground Truth (Lean 4):** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower.lean`, `LovaszC7.lean`); finite beat thresholds `d=6 >= 1,198` (vs `1,109`), `d=7 >= 3,904` (vs `3,686`), `d=8 >= 12,721` (vs `12,127`).  
**Inputs Audited:** `lb_nonabelian_twisted`, `lb_quasicrystal_torus`, `lb_codesign_ports`, `lb_algebraic_combinatorics`, `recon_walls_lean`, `recon_gpu_and_cores`, `recon_spiralcore_physics`, `DEAD_ENDS_REGISTRY.md`, and live codebase checks (`ShannonC7/{Wave26Lower,TandonLower,ContinuousTorusAndCatalytic,Pow6Lower}.lean`, `c7_gpu_e8_master.cu`, `verify_w26_exact.py`, `cand_thresholds.log`, 5D crystal files).

---

## 1. Executive Verdict: What Survived, What Was Killed, What Was Repaired

| Proposal / Ansatz | Stage 2 Audit Verdict | Exact Blackboard / Computational Finding |
|---|---|---|
| **`lb_nonabelian_twisted` Ansatz I** ($\mathcal{W}_{7,1}$ at $d=8$) | **KILLED (Disguised Wall 5 Twin)** | Over $\mathbb{F}_7$, $\lambda^7-1=(\lambda-1)^7 \implies \mathcal{H}_\epsilon=\mathrm{im}(I-A)$ for all 64 even-parity $\epsilon$. Every $(t,\epsilon)$ is $\mathrm{Aut}(C_7^7)$-conjugate to $P_\pi$ (Wall 5 fixed-point orbifold: 7 fixed points, 2,765 self-conflicts). Greedy $\Gamma_{0,\mathbf{1}}$ hits `828` (random) / `900` (Hoffman-neg) vs `1,818` needed. |
| **`lb_nonabelian_twisted` Ansatz II-A/II-B** ($d=6,7$ alternating dihedral + chirp + `slice_balance`) | **SURVIVES (Fused into Rank #2)** | Prop. 1 ($S_z \cap S_{z+1} = \emptyset$, $\frac{1}{7}\sum|S_z \cup S_{z+1}| \ge 342.29$) is exact. Naive greedy on chirp alone gets `~719`; must run inside SMEM superfluid tabu (`k<=8` blockers) with `slice_balance` curriculum, fused with `±3` `Cl(0,6)` bitplanes. |
| **`lb_quasicrystal_torus` `TCAP_6`** (`\|V_qc\| <= 25,000` Bragg window) | **KILLED (Wall 14 Window Collapse)** | Tested 1-wave `[3,1,1,0,0,0]`, 3-wave, and 6-wave Hoffman-neg windows at `\|V\|=25,000`: avg induced deg `109.8..127.6`, greedy MIS `664..720 << 1,109`. Cropping `79%` of $\mathbb{Z}_7^6$ is futile when `117,649` fits in `14.4 KB` SMEM. |
| **`lb_quasicrystal_torus` `KQC_{d,K}`** (`circ7m 2` = $\mathbb{Z}_{14}^d$, $\frac{7}{p}\mathcal{L}_p$) | **CONDITIONAL (Gated Rank #3B)** | Blackboard Lemmas 1–3 (`4+2` $\le 1,188.75 < 1,198$, irrational Fubini, `343`-subspace) verified. **Exact catch:** in `circ7m 2`, $\Delta b_i=1$ switches safe $\Delta u_i$ to $\{0,\pm 2\}$ (`4/7` conflicts vs `3/7` for $\Delta b_i=0$), amplifying cross-sheet Fubini conflicts by $(4/3)^w$ (`3.16x` at $d=7, w=4$). Keep only behind a `<60s` CPU $\vartheta \ge 1,202$ gate. |
| **`lb_algebraic_combinatorics` Family 1** (`Cl(0,6)` $(3+3,3+4,4+4)$ templates) | **CONDITIONAL (Gated Rank #3A)** | Clique budgets (`33/8=4.125`, `108/8=13.50`, `108/16=6.750`) and SMEM sizes (`3.83 KB` at $d=6,7$; `21.8 KB` at $d=8$) verified. **Exact catch:** random/Fano-coherent $M=64, 128$ templates give `~30%` compatibility; 50k-step SA homomorphisms on $C_7^3 \to \Gamma(\mathcal{B})$ plateau at `692–843 << 1,198` because $N[F]$ covers `31.5%` of $\mathbb{Z}_7^3$. Gate with `<60s` CPU LP/CP-SAT on $\mathcal{B}$. |
| **`lb_algebraic_combinatorics` Family 2** ($\pm 3$ Hoffman-neg `Cl(0,6)` bitplanes) | **SURVIVES (Fused into Rank #2)** | Verified in `c7_gpu_e8_master.cu` (L126–158): `e8_harmonic_potential` uses **only 1st harmonic** (`c_cos7, c_sin7`), omitting $\pm 3$ completely, while `harmonic_nucleate_init_kernel` lacks quadratic $x^T B_r x$ chirality. Directly upgrades the `14.15 TOPS` `XOR+POPCOUNT` cuts. |
| **`lb_codesign_ports` `Vec16` Monoid** (`Eq. 62–63`) | **REPAIRED (Rank #1A CPU Strike)** | **Caught algebraic error:** `Vec16` is **NOT associative or commutative** (`88/256` non-comm pairs, `1,108/4,096` non-assoc triples; `s2a_w` itself is non-assoc on `H, V`). **Repair:** It remains **exact for fixed parenthesized `s2aProd` trees** (`J_d -> J0` injection), computable in `<10s` on CPU. |
| **`lb_codesign_ports` $X$-First $F=0$ Outside `H_705`** | **REPAIRED (Rank #1B GPU+CP-SAT Strike)** | **Caught self-contradictory heuristic + shadow paradox:** L52 wrote *"minimize $\|N[H]\cup N[V]\|$ ... dropping $\|N[h]\cap N[v]\| \to 0$"* — dropping intersection **maximizes** union (`3,907–4,020`), crashing `greedy_B` to **`225–228`** (`<< 357`). Even maximizing intersection (`854`, Hamming-1 `162/pair` on `C367_B`/`WIT_CAL5`/`phiB_H3`, `\|U_B\|=13,425`) gives generic `polish_B = 283–288`. **Repair:** Co-design $(I_0, I_1)$ from crystal pairs (`B = \|I_0 \cap I_1\| \ge 346..357$) with high-overlap $(H,V)$ (`\|N[H]\cap N[V]\|` large) and optimize $X \subset \mathbb{Z}_7^5 \setminus (N[H]\cap N[V])$ (`F=0` hard mask, $D \gg A$). |

---

## 2. Detailed Blackboard Wall Audit (All 4 Position Papers)

### 2.1 Audit of `lb_nonabelian_twisted` (Wreath-Cocycle $\mathcal{W}_{7,1}$ & Chirped 7-Slices)

1. **Exact Proof Killing Ansatz I ($\mathcal{W}_{7,1}$ at $d = 8$, Section 3.3):**
   - Consider $A = \mathrm{diag}(\epsilon) P_\pi \in \mathrm{GL}_7(\mathbb{F}_7)$ with $\pi = (0\,1\,2\,3\,4\,5\,6)$ and $\prod_{i=0}^6 \epsilon_i = +1$.
   - Over $\mathbb{F}_7$, $\lambda^7 - 1 \equiv (\lambda - 1)^7 \pmod 7$, so $\sum_{r=0}^6 A^r = (A - I)^6$.
   - Direct GF(7) verification across **all 64** parity-even $\epsilon \in \{\pm 1\}^7$ confirms $\mathrm{rank}(I - A) = 6$ and $\mathrm{rank}(\sum_{r=0}^6 A^r) = 1$, whence $\mathcal{H}_\epsilon = \ker(\sum_{r=0}^6 A^r) = \mathrm{im}(I - A)$ **identically**.
   - Therefore, every $t \in \mathcal{H}_\epsilon$ satisfies $t = (I - A)u_0$ for some $u_0 \in \mathbb{Z}_7^7$, so $h_{t,\epsilon}(u) = A(u - u_0) + u_0$ fixes the entire 7-element line $u_0 + \ker(I - A)$ and is translation-conjugate to $A$.
   - Moreover, setting $\eta_0 = 1, \eta_{i+1} = \eta_i \epsilon_i$ defines $D = \mathrm{diag}(\eta) \in \{\pm 1\}^7$ satisfying $D A D^{-1} = P_\pi$ for all 64 even-parity $\epsilon$.
   - **Conclusion:** All $49,152$ operators $(t, \epsilon)$ collapse to **one** $\mathrm{Aut}(C_7^{\boxtimes 7})$-orbit $P_\pi$, a **Wall 5 fixed-point orbifold** ($7$ fixed points, $\mathrm{Tr}((I+A_{C_7})^7) = 2,765$ vertices with $u \in N[P_\pi(u)]$ excluded from $B_0$). In $\Gamma_{0,\mathbf{1}}$, closed neighborhoods triple (`<= 6,561`), and random greedy / $P_\pi$-invariant Hoffman-negative greedy yield **`828` / `900`** ($7 \times 900 = 6,300 \ll 12,721$, target $|B_0| \ge 1,818$). **Prune Ansatz I completely.**
2. **Audit of Ansatz II-A / II-B ($d = 6, 7$):**
   - Proposition 1 ($S_z \cap S_{z+1} = \emptyset$, $S_z \cup S_{z+1} \in \mathcal{I}(C_7^{\boxtimes(d-1)})$, requiring $\frac{1}{7}\sum_z |S_z \cup S_{z+1}| \ge 342.29$ at $d=6$) is exact and cleanly explains why `Pow6Lower` (`367 x 3 + 8 = 1,109`) freezes 3 slices while starving the remaining 4.
   - Because $\gcd(7, 2^5 \cdot 5!) = 1$, non-uniform alternating permutations $(\pi_0, \pi_1) \in S_{d-1}$, quadratic shifts $t_z = a_0 + a_1 z + a_2 z^2$, and `slice_balance` ($|S_z| \in [155, 200]$) genuinely break constant-shift kernel-coset alignment (`Wall 13 R4`) and `Wall 5`. However, `slice_balance` is only a *curriculum* inside superfluid tabu (`edges > 0` transitions with $k \le 8$ blocker destruction), not a standalone greedy heuristic.

---

### 2.2 Audit of `lb_quasicrystal_torus` (`KQC_{d,K}` on `circ7m 2` & `TCAP_d`)

1. **Verified Blackboard Lemmas:**
   - `continuous_torus7_packing_le_indepNum` and `circ7m_pow_indepNum_eq` (`ContinuousTorusAndCatalytic.lean`) are exact.
   - `4+2` fibration ceiling: $108 \times \vartheta(C_7)^2 = 108 \times 11.00690 = \mathbf{1,188.75 < 1,198}$ (strictly impossible). `3+3` gives $33 \times \vartheta^3 = 1,205.07$ (`99.4%` saturation required). Linear $\mathbb{F}_7^6$ subspaces (`343`) hit `3*343 = 1,029 < 1,198` (`LinearPrimeCayley.lean`).
2. **Exact `circ7m 2` ($\mathbb{Z}_{14}^d$) Parity-Switch Audit:**
   - Verified `circ7m 2` adjacency: distinct $x, y \in \mathbb{Z}_{14}$ are adjacent iff $\min((x-y)\bmod 14, (y-x)\bmod 14) \le 3$.
   - Under $x \equiv 7b + 8u \pmod{14}$:
     - $\Delta b = 0 \implies \Delta u \in \{0, \pm 1, \pm 3\}$ safe (**3** closed-nbr conflicts out of 7: $\Delta u \in \{0, \pm 2\}$? Wait: $\{0\}$ is safe only if another axis differs; in closed-nbr count along 1 axis, $\Delta x \in \{0, \pm 2\}$ gives **3/7** conflicts, $\{1,3,4,6\}$ are strictly safe).
     - $\Delta b = 1 \implies \Delta u \in \{0, \pm 2\}$ safe (**4** closed-nbr conflicts out of 7: $\Delta u \in \{\pm 1, \pm 3\}$!).
   - **Wall Regression Check:** Opposite parity ($\Delta b_i = 1$) **raises** per-coordinate conflict density from $3/7$ to $4/7$. Between parity sheets at Hamming distance $w = |\Delta b|_H$, random Fubini cross-sheet collision probability increases by $(4/3)^w$ (e.g., $3.16\times$ worse at $d=7, w=4$ for `[7,3,4]` simplex codes!). Meanwhile, continuous `torus7Dist >= 2` adds the $(4/7)^d / (3/7)^d$ box-slack penalty ($5.62\times$ at $d=6$) and $1.91\times$ $\operatorname{sinc}^2$ damping (`Wall 14`).
3. **Exact `TCAP_6` (`|V_qc| <= 25,000`) Audit:**
   - Tested `|V_qc| = 25,000` in $\mathbb{Z}_7^6$ under 1-wave `[3,1,1,0,0,0]`, 3-wave `[3,1,1,1,0,0]`, and 6-wave Hoffman-negative Bragg filters:
     - 1-wave: `avg_deg = 127.61`, greedy = `703`.
     - 3-wave: `avg_deg = 119.71`, greedy = `664`.
     - 6-wave: `avg_deg = 109.79`, greedy = `720` (`score_desc`) / `693` (random).
   - **Verdict:** Hard-cropping to `25,000` vertices loses `~40%` of capacity and fails to beat even `1,109`. Prune `TCAP_6`; gate `KQC_{6,K}` behind a `<60s` CPU $\vartheta \ge 1,202$ pre-flight check before any GPU compute.

---

### 2.3 Audit of `lb_algebraic_combinatorics` (`Cl(0,6)` Balanced Fibrations & $\pm 3$ Quadratic Phase)

1. **Exact Check of Family 1 (`Cl(0,6)` $(3+3, 3+4, 4+4)$ Template Bank):**
   - **Budgets:** $d=6$ $(3+3)$: $343$ fibers, needs avg $3.493$ vs $33/8 = 4.125$ (`84.7%`); $d=7$ $(3+4)$: $343$ fibers, needs $11.38$ vs $108/8 = 13.50$ (`84.3%`); $d=8$ $(4+4)$: $2,401$ fibers, needs $5.298$ vs $108/16 = 6.750$ (`78.5%`).
   - **SMEM Fit (RTX 4090 `48 KB` default SMEM / `72 MB` L2):**
     - $d=6,7$ ($N_1=343, W_{64,1}=6$): `phi[343] + X_plane[64][6] + Compat[64]` $= 343 + 3,072 + 512 = 3,927\text{ B}$ (`3.83 KB` per block, easily SMEM-resident across multiple blocks/SM).
     - $d=8$ ($N_1=2,401, W_{64,1}=38$): `2,401 + 19,456 + 512 = 22,369 B` (`21.84 KB` per block; fits `<= 2` blocks/SM = `256` active blocks across 128 SMs, NOT `2,048` concurrent resident blocks; `Adj[2401][38]` = `730 KB` must sit in L2).
   - **Blackboard Compatibility Obstruction:** Any clique $\mathcal{C} \subseteq \Gamma(\mathcal{B})$ obeys $\sum_{a \in \mathcal{C}} |F_a| \le \alpha(C_7^{\boxtimes d_2})$, and $2^{d_1}$-cube double-counting caps $\sum |F_{\phi(x)}| \le (7/2)^{d_1}\alpha(C_7^{\boxtimes d_2})$ (`1,414` at $d=6$). Worse, on a real `33`-crystal partitioned into $(5,4,\dots,4)$ with $M=64, 128$ `Cl(0,6)` signed-perm + Fano shifts, average compatibility degree is only `30–31%` (`19.9/64`, `38.4/128`), and 50k-step homomorphism SA on $C_7^3 \to \Gamma(\mathcal{B})$ stalls at **`692` (random) / `843` (Fano-coherent) `<< 1,198`**, because $26$ neighbors in $C_7^3$ cover $\sim 99\%$ of $\mathbb{Z}_7^3$ unless templates share a tight algebraic clique covering!
   - **Gate:** Keep behind `<60s` CPU LP/CP-SAT optimization of $\mathcal{B}$ (Kill-Switch 1: prune immediately if exact LP upper bound on $C_7^3 \to \Gamma(\mathcal{B}) < 1,198$).
2. **Exact Check of Family 2 (Discrete $\pm 3$ Hoffman-Negative `Cl(0,6)` Quadratic Phase):**
   - Confirmed directly in `c7_gpu_e8_master.cu`:
     - `e8_harmonic_potential<D>` (L126–158) embeds only the 1st harmonic (`c_cos7, c_sin7`, $\lambda_1 = +2.247$), with **zero $\pm 3$ energy** ($\lambda_3 = -0.80194$) in the 64 `E_8`/Icosian `ternary_xpop_e8_matmul_kernel` cut planes!
     - `harmonic_nucleate_init_kernel` (L425–516) uses linear Hoffman-negative waves `s_k1..3` without quadratic $x^T B_r x$ chirality.
   - Note: greedy ordering on $\Psi$ alone gives `719` (`[78, 128, 79, 129, 83, 105, 117]`) — flatly confirming it prevents 3-slab freeze (`max_slice = 129`), and must serve as the **64-plane `XOR+POPCOUNT` cut & nucleation engine** inside `c7_gpu_e8_master.cu` superfluid tabu (`k<=8` blocker moves).

---

### 2.4 Audit of `lb_codesign_ports` ($X$-First Outside `H_705` & `Vec16` Monoid)

1. **Exact Check of the 10D Identity (`Section 3.1`):**
   - By `TandonLower.lean` L1246 (`w_s2aProd`), `s2aProd(sigma(R), R).w .B` $= B^2 + 2HA + 2VD$, whereas **`s2aProd(R, R).w .B`** $= B^2 + 2HD + 2VA$ (L41 had a minor swap attributing $2HD+2VA$ to `s2aProd(sigma(R), R)`).
   - For `s2aProd(R, R)`, $|I_0(R')| = B' + H' = M^2 + H^2 - (2M - c)H + cV + (H - V)(D - A)$ is **exact** ($M = B+H, c = N+A+D$). When $H = V = b$ (Corollary 1), both `s2aProd(R, R)` and `s2aProd(sigma(R), R)` yield $B^2 + 2bc$ and $H' = V' = 2bN$, so Corollary 1 ($H = V$) and Corollary 2 ($D \gg A, b \ge 9$) hold cleanly.
2. **Exact Check of `Vec16` Monoid Associativity-Commutativity (`Eq. 62–63`):**
   - Exhaustive check over all $256$ pairs and $4,096$ triples proves `Eq. 62–63` is **NEITHER commutative (`88/256` pairs fail) NOR associative (`1,108/4,096` triples fail)**, matching `s2a_w` itself (`s2a_w((w0,w1),w2) != s2a_w(w0,(w1,w2))`).
   - **Repair:** Do **not** treat `Vec16` as an associative-commutative histogram monoid for arbitrary re-association; evaluate `Vec16` strictly along **fixed parenthesized `s2aProd` binary trees** (which IS exact!). Running this on `J20_w26 .. J45_p_w26` takes `<10s` on CPU.
3. **Exact Quantitative Audit of $X$-First $F \equiv 0$ & The Shadow-Covering Paradox (`Section 3.2`):**
   - Direct tests on all 5 real 367-crystals (`ref367`, `C367_B`, `WIT_CAL5`, `phiB_H3`, `phiB_S1`) at $(b=10, c=367, A=10, D=65)$ expose two critical flaws in the raw $X$-first recipe:
     1. **Fatal Sign Error in L52:** Selecting $(H, V)$ to drop $|N[h] \cap N[v]|$ to $\le 48$ or $0$ ($d_H \ge 4$) **maximizes** $|N[H] \cup N[V]| = |N[H]| + |N[V]| - |N[H] \cap N[V]|$ (`3,846–4,020` vertices blocked), shrinking $|U_B|$ to `12,787–12,961` and collapsing `greedy_B` to **`225–228`** (vs. `357` required!).
     2. **Crystal-Hole Coherence Paradox:** Even after reversing L52 to **maximize** $|N[H] \cap N[V]|$ inside $U_H \times U_V$ (reaching `842–854` overlap via Hamming-1 `162`-overlap pairs present in `C367_B`, `WIT_CAL5`, `phiB_H3`, `phiB_S1`, leaving `|U_B| = 13,285–13,444`), unstructured 1-2 swap polishing inside $U_B$ still plateaus at **`283–288`** (`\approx 367 \cdot |U_B|/16807 = 293`). By contrast, `baseR5` hits $B=359$ in $|U_B|=14,123$ because $B \cup H = I_0$ and $B \cup V = I_1$ are **coherent `367`-crystals** whose $N[H], N[V]$ fall into $B$'s holes! Also note $|U_V|$ is only `20–23` vertices when $c=367, A=10$, tightly pinning $V$ near $A$.
   - **Constructive Repair:** Invert from **coherent $(I_0, I_1)$ crystal pairs** ($B = |I_0 \cap I_1| \in [346, 358]$ guaranteed, with Hamming-1/2 aligned ports $(H, V)$ maximizing $|N[H] \cap N[V]|$ from `C367_B`/`WIT_CAL5`/`phiB_H3`/`D4`/`F4` LADA orbit splits), and maximize $X \subset U_X = \mathbb{Z}_7^5 \setminus (N[H] \cap N[V])$ (`F=0` hard mask, $D \gg A$) via GPU `XOR+POPCOUNT` + CP-SAT!

---

## 3. Cross-Field Fusion & Ranked Stage 3 Execution Plan (RTX 4090 + Ryzen 9 9950X)

Hardware budget: **1x RTX 4090 (`24 GB`, `sm_89`, `72 MB` L2)** + **Ryzen 9 9950X (`16C/32T`)**. Zero `/tmp`, zero GPU contention (run GPU strikes sequentially, 1 host thread per GPU job).

### Rank #1 (Highest Expected ROI): Co-Designed 5D Cores Outside `H_705` + Fixed-Bracket `Vec16`
- **Track 1A (`< 10s`, CPU 1 thread): Fixed-Bracket `Vec16` `J_d -> J0` Injection Strike.**
  Evaluate exact non-associative `Vec16` over `Wave26Lower` `J20_w26..J45_p_w26` into `J0_N, J0_A, J0_D` of `hetGao`.
  - *Kill-Switch 1A:* Prune immediately if `F`-loss leaves `|J0| <= 367^k` or best exact integer `S3b/C2` rate `<= 3.258840066218353`.
- **Track 1B (`15–30 min`, RTX 4090 + 9950X CP-SAT): Repaired Crystal-Pair $(B,H,V)$ + Hard `F=0` $X$-Optimization Outside `H_705`.**
  Seed `joint_asym_bpz.cu` (bit-sliced `XOR+POPCOUNT mod Z/256Z`, `NV=16807`, `WORDS=263` in L2/SMEM) from high-overlap $(I_0, I_1)$ crystal pairs (`C367_B`, `WIT_CAL5`, `phiB_H3`, `phiB_S1`, `shaped367_v2_2`, plus `D4`/`F4` LADA `4+4`/`6+12` split-orbits) with $B \in [346, 358]$, $b \in [9, 22]$, Hamming-1/2 $(H,V)$ alignment (`max |N[H] & N[V]|`), and hard `F=0` mask on $X \subset \mathbb{Z}_7^5 \setminus (N[H]\cap N[V])$ optimizing `eval_bpz_rate_dev` ($D \gg A$). Run exact 9950X CP-SAT on $U_X$ for the top 100 `(B, H, V)` masks.
  - *Kill-Switch 1B:* Prune if after `10^{10}` RTX 4090 moves + top-100 CP-SAT solves, zero triples achieve `B + b >= 365` AND `eval_bpz_tower_rate > 3.258840066218353` (with `B^2 + 2bc > 134,753`).

### Rank #2 (Best Direct $d = 6, 7$ Finite-Power Strike): Fused $\pm 3$ `Cl(0,6)` + Balanced 7-Slice Non-Abelian Chirp
- **Track 2 (`30–60 min`, RTX 4090 sequential after Track 1B): Upgraded `c7_gpu_e8_master.cu` + `c7_d6_1109_gpu.cu`.**
  Fuse `lb_algebraic_combinatorics` Family 2 + `lb_nonabelian_twisted` Ansatz II-A/II-B:
  1. Replace 1st-harmonic `h_pos, h_neg` in `c7_gpu_e8_master.cu` with **64 $(\pm 3)$-Hoffman-negative + `Cl(0,6)` quadratic-bivector bitplanes** (`cos(2pi/7 * 3(k_r . x + x^T B_r x))`), keeping `ternary_xpop_e8_matmul_kernel` (`__popcll` mod `Z/256Z`) at `13–14 TOPS`.
  2. Nucleate balanced 7-slice basins ($|S_z| \in [155, 200]$ at $d=6$, $[520, 610]$ at $d=7$) via alternating dihedral twists $(\pi_0, \pi_1)$, quadratic shifts $a_0 + a_1 z + a_2 z^2$, and `slice_balance` (turned OFF before superfluid tabu).
  3. At $d=6$ (`117,649`), run inside `s_bits[1839]` (`14.4 KB` SMEM) with `k <= 8` blocker ruin-and-refill (removing `c7_d6_1109_gpu.cu`'s `sh_maxb <= 3` ceiling) + 64-way `XOR+POPCOUNT` basin fusion; if $d=6$ shows non-slab ascent, continue to $d=7$ (`N=823,543`, `(6,1)` and `(5,2)` fibers).
  - *Kill-Switch 2 ($d=6$):* Prune balanced $\pm 3$ `Cl(0,6)` if `5e8`-move pilot (`1,024` diverse seeds) yields zero non-slab (`max_slice <= 220`) basins `> 1,109`, or if `10^{10}` full-SMEM GPU moves plateau `<= 1,130` (`>= 1,198` target).
  - *Kill-Switch 2 ($d=7$):* Prune if `5e9` GPU moves plateau `<= 3,686`.

### Rank #3 (CPU-Gated Pre-Flight Only — Zero GPU Until CPU Gate Clears)
- **Track 3A (`<= 60s`, 9950X 16 threads): `Cl(0,6)` $(3+3)$ Template Bank $\Gamma(\mathcal{B})$ LP/CP-SAT Gate.**
  Optimize $\mathcal{B}$ ($M=64..256$) for clique compatibility and solve exact homomorphism LP on $C_7^3 \to \Gamma(\mathcal{B})$. **Prune immediately** if LP upper bound $< 1,198$. Promote to SMEM GPU (`3.83 KB`/block) *only* if LP clears `>= 1,198`.
- **Track 3B (`<= 60s`, 9950X 16 threads): `KQC_{6,K}` Glide-Shift + $\vartheta$ Gate.**
  Optimize glide shifts $\{\delta_\alpha\}$ on rational `circ7m 2` / $\frac{7}{p}\mathcal{L}_p$ parent lattices and compute exact Lovász $\vartheta(C_7^6[V])$. **Prune immediately** if $\vartheta < 1,202$ or greedy pruning stalls `< 1,130`.

### Independent Exact Verification Gate (Mandatory Before Lean 4)
Any candidate beating `3.258840066218353`, `1,109` ($d=6$), `3,686` ($d=7$), or `12,127` ($d=8$) MUST pass standalone zero-float CPU pairwise integer verification (`verify_stage5_witness.py` / `verify_w26_exact.py` + `{-1,0,1}^d` scan) before any `ShannonC7/*.lean` formalization.
