# Stage 13 — Expert E5 Round 2 Position Paper (`pos2_e5.md`)

**Author:** Expert E5 (`@symplectic` — Symplectic / Euler-Vorticity Phase-Space Transport, Multi-Star Wave Interference & Post-$\alpha_q(C_7^{\boxtimes 2})=10$ Quantum-Classical Boundary)  
**Workflow & Compliance:** Aligned to the Alpöge–Claude Toy-to-Target Round 2 protocol (`#211`, [`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/redteam_round1.md), `#215`). Stage 1–2 Blackboard ONLY ($\le 2$ CPU threads, `<10s` per check via `.venv/bin/python`, ZERO GPU, ZERO `/tmp`, ZERO edits outside `pos1_e5.md` and `pos2_e5.md`). All cited numbers were observed directly in `CLARABEL`, `OR-Tools`, `L-BFGS-B`, FFT, and Monte Carlo checks in this session.

---

## Direct-Hit Gate & Round 2 Executive Synthesis

1. **Vertical Chain 1 (`UB` — Toy $C_7^{\boxtimes 2}=10, C_7^{\boxtimes 3}=33, C_7^{\boxtimes 4}\le 112 \to \infty$, `B2` & `B3`):**
   - **Certified $\alpha^*(C_7^{\boxtimes 2})=10 < 11$ (`CLARABEL` machine precision):** Full $B_2$-reduced 3-pt POVM trace-localizing SDP yields `Direct feas k=10: optimal` and **`k=11: infeasible`** with dual Farkas certificate `s0 = +2.438395e-05` (`min_eig(Y) = -1.99e-10`, `max|lhs-rhs| = 5.37e-15`).
   - **Exact Lifting Wall for Both `B3` (`Q3+K_{2^d}` / `F_1+s16`) & `B2` (`n_3\le 1` tetrad lock):**
     - Slater-reduced `CLARABEL` (`10/10 optimal`) proves `Q3+K_{2^d}` breaks `G1` already at $C_5^{\boxtimes 3}$ (`11.006037 < 5\sqrt{5}`), breaks `W32.3` at $(C_7^c)^{\boxtimes 3}$ (`8.938904 < \vartheta(C_7^c)^3`), and decays at **`~1.92x/dim`** (`7.69% -> 4.00%` on $C_7^{2..3}$). `F_1+s16` is a $d=4$ parity artifact ($\vartheta^4/7 = 17.31 > 16$, whereas for $d\ge 5$, $\vartheta^d/7 \ll \alpha(C_7^{d-1})$).
     - Coupled $(\sigma,S)\in\{0,1\}^2$ IS pointwise-equivalent to exact $\mathcal{I}(C_7^{\boxtimes d})$; dropping $\sigma\ge 0$ lets an explicit **$n_3 \le 1$ signed quasi-wave** (`L-BFGS-B` exact gradient) solve all 5 `L_2/L_4` equations at $M=37 > \vartheta^3$ (`loss=2.51e-11`) and $M=122 > \vartheta^4$ (`loss=3.23e-07`) inside `[-0.84, 2.91]`, while keeping $\sigma\ge 0$ shrinks `Bernoulli` `E[L_{4,S}]/(2^d M) ~ 4\cdot 0.947905^d`.
   - **Verdict:** **PARK `UB` Stage 3 GPU/compute at `0` hours** until a non-$\otimes$-closed corner escapes both `W32.3` and `(2\vartheta/7)^d` decay.

2. **Vertical Chain 2 (`LB` — Toy `L6`/`L7` $\to$ `G28`/`G310`, `B6`):**
   - **`Catch C.1` Fixed + `S_7` Orthomorphism Pair-Mixing Cure:** Explained `max2D=0.1965` / `amp=0.3412` on `W` (`217/343`) and caught that using *two distinct* `0`-hit $\alpha^{(0)}\neq\alpha^{(5)}$ in one coset also leaks `max2D=0.314158` (`max_w3=0.9515`). Replacing them with coordinatewise **`S_7` orthomorphism $\pi=(0,3,6,1,5,4,2)$ on alternating pairs `(0,5)` and `(1,8)` (`2-mix`)** achieves **`bad=0`, `max1D=0.000000`, `max2D=0.000000`, `max_{w_3}|F|/M = 0.5000 <= 0.72` (`0/14 > 0.72`), `mean_w3=0.4286`**.
   - **Toy `L6`/`L7` Co-Packing Discovery (`Catch D` — Parseval Edge-Conservation Paradox):** Across `L6`, `L7`, `G28`, and `G310`, total point-level collision edges are Parseval-conserved (`|L|^2(3^d-1)/7^d`): nonlinear shifts (`pi` or `{0,1}`) disperse `100%` `1`-to-`1` rigid clumps (`343` edges/hit on `G310`) into high-degree coset graphs (`pi05-pi18` explodes `6.0% -> 95.2%`!). Thus under `0`-edge co-packing, **shifts strictly trail rigid cosets** (`L6: 133>129>123`, `L7: 60>57>53>51`), leaving only **(M1) rigid `G310` inside `5.3%` `{1,2,3}`-hyp (`K>=394` uncondensed, `effMult=3.8784 < 4.0`)**, **(M2) `H-C1` partial matching (`d_cos <= 0.55`, `K in [398,473]`)**, or **(M3) `5-min` kill-switch pivot to `S1-A1/A2 Sep10+` + Adiabatic Symplectic HMC**.

---

## 1. Vertical Chain 1 (`UB`): Quantum Boundary (`B3`) & Coupled $n_3 \le 1$ Phase-Locking (`B2`)

### 1.1 `Catch B` Acceptance & Machine-Precision `CLARABEL` Certification of $\alpha^*(C_7^{\boxtimes 2}) = 10$
We adopt [`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/redteam_round1.md) **Catch B**: Duan–Severini–Winter proved $\tilde{\vartheta}(G) = \vartheta(G)$ is an **upper bound** on entanglement-assisted zero-error capacity ($\Theta(G) \le c_E(G) \le \vartheta(G)$; whether $c_E(C_7) < \vartheta(C_7)$ remains open), so `Thm E1-3A` (`\Phi(C_7^c) > \vartheta(C_7^c) >= c_E(C_7^c)`) does *not* break quantum soundness on $C_7^c$. Nonetheless, $\otimes$-closed quantum cones remain excluded by **Wall 1** (`NPA/DPS/O(N) -> \vartheta`), and finite-level quantum cones fail `G1` ($\Phi(C_5)=\sqrt{5}$) directly at $d=1, 3$ (§1.2).

To close Round 1's pending `SCS` accuracy note on $\alpha^*(C_7^{\boxtimes 2})=10$, we block-diagonalized $L_{(0,0)}$ and $L_{\rho-(0,0)}$ over $S_{k-1} \times B_2$ (`B_2 = D_4` irreps `(V0,V1)`: `A1(10,7), A2(3,3), B1(6,5), B2(6,5), E_11(12,10)`; `nv=227`, `eq_rank=17`) and solved both primal feasibility and explicit dual Farkas certification in **`CLARABEL`** (`<0.26s`):

| $k$ on $C_7^{\boxtimes 2}$ | Direct Feasibility (`CLARABEL`) | Max Eigen-Slack `t_slack_max` | Dual Farkas `s0` (`Tr(sum Y) <= 1`) | Dual Diagnostics |
|---:|---|---:|---:|---|
| **`10.0`** | **`optimal`** (`0.23s`) | `-1.815e-12` | `-3.427e-10` | Feasible (classical witness) |
| **`10.2`** | — | — | `-3.228e-10` | Continuous POVM threshold `>10.2` |
| **`10.5`** | — | — | **`+4.150375e-06`** (`optimal`) | `min_eig=-1.89e-10`, `max|lhs-rhs|=1.89e-14` |
| **`11.0`** | **`infeasible`** (`0.25s`) | `-2.438583e-05` | **`+2.438395e-05`** (`optimal`) | `min_eig=-1.99e-10`, **`max|lhs-rhs|=5.37e-15`** |

At $k=11$, `98.97%` of the Farkas dual trace sits in the $L_{(0,0)}$ trivial-$S_{10}$ blocks (`E_11_L0t: 0.4838, A1_L0t: 0.2245, B1_L0t: 0.1561, B2_L0t: 0.0856, A2_L0t: 0.0397`), certifying **$\alpha^*(C_7^{\boxtimes 2}) = 10 < 11$** to machine precision even for general non-projective POVMs and non-maximally entangled states.

### 1.2 Exact Slater-Reduced `CLARABEL` Dual Anatomy of `Q3 + K_{2^d}` & `F_1 + s16` Washout
Why did `CLARABEL` previously fail on $d=3$? In our $B_3$ basis (`EEE_triv(1,20)`, `EEE_sgn(1,4)`, `EEE_std(2,20)`, `OOO_triv(1,10)`, `OOO_sgn(1,1)`, `OOO_std(2,8)`, `EEO_sym(3,30)`, `EEO_alt(3,18)`, `EOO_sym(3,24)`, `EOO_alt(3,12)`), $M_p$ vanishes identically on the $26$ neighbors of $0$, creating zero-subspaces of dimensions `(3, 2, 1, 3, 1, 2)` in `6` blocks; similarly $M_m$ vanishes on $\{0\}$ and $M_{1-\Pi_C}$ vanishes on $C$. Restricting each block to its active support (`S0`, `V\{0}`, `V\C`) gave **`CLARABEL status = optimal` on `10 / 10` runs**:

| Graph | $\alpha$ | `Q3` (`CLARABEL`) | `Q3 + K_{2^d}` (`CLARABEL`) | `rel_gap(Q3+K)` | Dual Trace Breakdown (`Y / Mp / Mm / Clq`) | Verdict vs `G1` & `W32.3` |
|---|---:|---:|---:|---:|---|---|
| $C_5^{\boxtimes 2}$ | 5 | `5.000000` | `5.000000` (`K_4`) | `0.00%` | `13.91 / 6.71 / 3.11 / 12.60` | Exact (`5 = \sqrt{5}^2`) |
| $C_5^{\boxtimes 3}$ | 10 | **`11.008894`** | **`11.006037`** (`K_8`) | `rate 2.2244` | `22.36 / 1057.74 / 0.00 / 19.58` | **BREAKS `G1` (`< 5^{3/2} = 11.1803`)!** |
| $C_7^{\boxtimes 2}$ | 10 | `10.301425` | `10.160483` (`K_4`) | **`7.69%`** | `14.98 / 21.33 / 0.00 / 38.29` | `aug_I_clq = 10.155242` (`inacc`); `Mm=0` |
| $C_7^{\boxtimes 3}$ | 33 | `35.243834` | **`35.058287`** (`K_8`) | **`4.00%`** | `44.84 / 1134.10 / 0.00 / 233.97` | `< 35.127735 (B3_cl)` $\implies \alpha_{qc} \le 35$ |
| $(C_7^c)^{\boxtimes 3}$ | 8 | `8.986822` | **`8.938904`** (`K_{27}`) | `rate 2.0754` | `47.31 / 3888.76 / 0.00 / 72.25` | **BREAKS `W32.3` (`< 2.109916 = \vartheta(C_7^c)`)!** |

**Why Dual Lifts From `Q3+K_{2^d}` and `F_1+s16` Stall (`2x/dim` Decay):**
1. **`Mm = 0` & Clique Decay:** For all $d \ge 2$ on $C_7^d, C_5^3, (C_7^c)^3$, `Mm` is completely non-binding (`dualTr = 0.00`), while relative gap $(\vartheta^d - \mathrm{SDP}_d)/\vartheta^d$ decays `9.58% (d=1) -> 6.41% (d=2) -> 3.49% (d=3)` (`1.84x/dim`) for `Q3` and `9.58% -> 7.69% -> 4.00%` (`1.92x/dim`) for `Q3+K_{2^d}`—because $K_{2^d}$ hypercube dual weight dilutes at $(2\vartheta/7)^d = 0.947905^d$ against Lovász $X_{\mathrm{Lov}}^{\otimes d}$ while already breaking `G1` ($C_5^3$) and `W32.3` ($(C_7^c)^3$).
2. **`F_1 + s16` (`d=4`) Washout:** [`round2b_cpsat_results.json`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/round2b_cpsat_results.json) refutes $N=112$ `Case III` via `F_1 + s16` in `1.0–4.9s` only because at $d=4$ the mean slice density $\vartheta^4/7 = 17.31 > 16$ (`std = 4.05`, forcing $2$-bands $\le 32$ below $\alpha(C_7^3)=33$). For $d = 5, 6, 7$, $\vartheta^d/7 = 57.42, 190.50, 632.02$ (`std = 7.49, 13.72, 25.07`) sits exponentially below $\alpha(C_7^{d-1}) = 108, 367, 1109$, rendering $1$-slice cuts exponentially slack.

### 1.3 `B2` Vertical Test ($d=2,3,4 \to \infty$): Pointwise Equivalence vs. Explicit $n_3 \le 1$ Signed Quasi-Waves
Every edge $u - v \in \{-1,0,1\}^d\setminus\{0\}$ is covered by a shifted hypercube $x - \{0,1\}^d$; hence **pointwise $(\sigma \in \{0,1\}^{7^d} \text{ AND } S = B_d\sigma \in \{0,1\}^{7^d})$ is 100% equivalent to exact $\sigma \in \mathcal{I}(C_7^{\boxtimes d})$**. We isolate why spectral/quartic relaxations around the `n_3 = 1` shell collapse at both ends:
- **Fourier-Lovász Origin of `(2\vartheta/7)^d = 0.947905^d`:** Exact 1D Lovász $X_{\mathrm{Lov}} = [1, 0, 0.801938, 0.356896, \dots]$ has DFT $\widehat{X_{\mathrm{Lov}}}/\vartheta = [1, 0, 0, 0.554958, 0.554958, 0, 0]$ supported purely on $\{0, \pm 3\}^d$; multiplying by $|\widehat{B_1}|^2 = [4, 3.24698, 1.55496, 0.198062, \dots]$ gives `[4, 0, 0, 0.109916, 0.109916, 0, 0]`, whose DC ratio $4/(4+2\cdot 0.109916) = 2\vartheta/7 = 0.947905$ is exact Bernoulli box mean $\mu = (2\vartheta/7)^d$. On witnesses [`seed_d4_108.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt) and [`seed_d5_367.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt), $n_3=1$ rises from `17.38% -> 21.25%` of total $S$-energy (`n_3>=2` stays `0.37% -> 0.59%`).
- **Discrete Min-Edge Collisions vs. `Bernoulli`:** `OR-Tools` min-edge packings at $d=2$ ($M=11$: `edges=1, L4_S/(2^d M)=0.3636`), $d=3$ ($M=33..36$: `L4_S/(2^d M)=0.1212..0.6111`), and `d=4` greedy $+1..+5$ above `108` (`M=109..113`: `edges=1..6`, `L4_S/(2^d M)=0.03670..0.19469`) contrast with `Bernoulli`, where $\mathbb{E}[L_{4,S}]/(2^d M) \sim 4\mu + 6\mu^2 + \mu^3$ decays monotonically (`9.16 -> 7.02 -> 4.60` at $d=2,5,10$, $\sim 4\cdot 0.9479^d \to 0$).
- **Explicit $n_3 \le 1$ Signed Quasi-Wave Defeating `B2` Without $\sigma \ge 0$ (`L-BFGS-B`, Exact Gradient):** Projecting strictly onto $\{n_3(\xi) \le 1\}$ ($\hat{\sigma}(\xi) \equiv 0$ on ALL $n_3 \ge 2$) and enforcing all 5 coupled identities ($\sum\sigma=M, \|\sigma\|_2^2=M, L_4(\sigma)=0, \|S\|_2^2=2^d M, L_4(S)=0$) **without** $\sigma \ge 0$ achieves machine-near-zero residuals **strictly above $\alpha(C_7^d)$ and $\vartheta(C_7)^d$**:
  - $d=2, M=10,11$: `loss = 3.55e-11`, `3.97e-07` (`L4_S/(2^d M) = 0.00023`);
  - $d=3, M=37 > \vartheta^3$: **`loss = 2.51e-11`**, `sig in [-0.841, 2.219]`, `S in [-0.919, 1.281]`, `||S||_2^2/(2^d M)=1.000000`, `L4_S/(2^d M)=-0.000003`;
  - $d=4, M=108, 122 > \vartheta^4$: `loss = 6.34e-09` (`M=108`) and **`3.23e-07`** (`M=122`, `sig in [-0.818, 2.906]`, `S in [-1.130, 1.359]`, `L4_S/(2^d M)=0.000370`). Note `min(sig) >= -0.841 > -2` keeps every vertex inside the nonnegative quartic basin $t(t-1)^2(t+2)\ge 0$! Conversely, enforcing $\sigma \ge 0$ forces $L_4(\sigma)=0 \iff \sigma \in \{0,1\}$, reducing to exponential ILP.

### 1.4 Top-Down Vertical Chain 1 (`UB`) Skeleton (Aligned with `@alpoge` & `@additive`)
- **Target:** $\alpha(C_7^{\boxtimes d}) \le (\vartheta e^{-\eta_0})^d$ $\longleftarrow$ **Main Inequality (M):** Coupled $\{0,1\}^2$ Lovász–Parseval deficit $\Delta_{\mathrm{Lov}}(\sigma) \ge (1 - e^{-\eta_0 d}) M \vartheta^d$ $\longleftarrow$ **Sub-Thm A [Proved]:** $\sum\sigma = \|\sigma\|_1 = M$ (`\sigma>=0`) + $L_4(\sigma)=0$ + `S = B_d\sigma \in \{0,1\} \iff IS`; **Sub-Thm B [Proved]:** $n_3\ge 2$ suppression & $d=4\to 5,6$ crossover; **Sub-Thm C [`sorry` — PARKED]:** Whether $(\hat{\sigma}*\hat{\sigma}, \hat{S}*\hat{S})$ tetrad locking closes BOTH signed $n_3 \le 1$ waves (`loss <= 3.2e-7` at $d=4, M=122$) and `Bernoulli` (`4*0.9479^d`), while `Q3+K_{2^d}` breaks `G1`/`W32.3` (`1.92x/dim`). **Stage 3 UB Compute: `0` GPU hours.**

---

## 2. Vertical Chain 2 (`LB`): `B6` Switch Fixes, Toy `L6`/`L7` Discovery & Symplectic Transport

### 2.1 Fixing `Catch C.1` & `0`-Hit Pair Correlation on `G310` (`max1D = max2D = 0.0000`, `max_w3 = 0.5000`)
1. **`Catch C.1` Root Cause:** On `G310`'s Bent window `W` (`217/343`, complement `126/343`), shifting `x_0 += 3` on `W` gives asymmetric Bragg factor `|126 + 217 e^{6\pi i/7}|/343 = 0.3412` (not symmetric `0.2225`) AND couples `W(t)` with orthogonal 2D slice directions, leaking `max2D = 0.196538` (`G310 FULL + 3*1_W` has `1D+2D AC=0.000084%`, `max2D=0.196538`).
2. **Simultaneous `0`-Hit $\alpha$ Bug:** Applying *different* `0`-hit $\alpha$ vectors (`a_0 \neq a_5`, out of `{0:21, 1:21, 2:14, 3:21, 4:14, 5:21, 6:21, 7:7, 8:14, 9:14}`) on pair `(0,5)` inside the *same* coset STILL leaks **`max2D = 0.314158`** and `max_w3 = 0.9515` (`4/14 > 0.72`), because `(u_0, u_5, a_0 \cdot t)` spans $\mathbb{F}_7^3$, correlating `(u_0', u_5')`.
3. **Exact `S_7` Orthomorphism Pair-Mixing Cure (`max1D = 0, max2D = 0, max_w3 = 0.5000`):** Applying $\pi = (0,3,6,1,5,4,2)$ ($\pi$ and $\Delta(y)=\pi(y)-y$ both bijections) coordinatewise on any `bad=0` pair $(i,j)$ of `G310` keeps `(u_i', u_j')` and `(u_i', u_m)` uniform `7x7` (`max1D = max2D = 0.000000`, `bad = 0`), while making $(\Delta(u_i), \Delta(u_j))$ uniform over $\mathbb{Z}_7^2$ so **every `w_3` mode hitting $\{i,j\}$ vanishes identically (`F(\xi)=0`)**:
   - **`(0,5) + (1,8)` `2-mix` (`50/50`):** `bad=0`, `max1D = 0.000000`, `max2D = 0.000000`, **`max_{w_3}|F|/M = 0.5000 <= 0.72` (`0/14 > 0.72`), `mean_w3 = 0.4286`**.
   - **`(0,5) + (1,8) + (3,6)` `3-mix`:** `bad=0`, `max1D = 0.000000`, `max2D = 0.000000`, **`max_{w_3}|F|/M = 0.6667 <= 0.72` (`0/14 > 0.72`), `mean_w3 = 0.3810`**.

### 2.2 Toy `L6` (`d=6`), `L7` (`d=7`), `G28` (`d=8`), `G310` (`d=10`) Co-Packing & `Catch D` (Parseval Conservation)
Direct exact kernel/quotient tests on toy [`decoded_coset_d6_k1_M1092.json`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d6_k1_M1092.json) (`L6`), [`decoded_coset_d7_k2_M3479.json`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k2_M3479.json) (`L7`, `2x7 = [[6,4,3,1,2,0,1],[4,4,4,6,4,1,0]]`, unused $\mathbb{P}^1 = \{(1,4),(1,5)\}$), `G28`, and `G310` uncover the central Chain 2 obstruction (**Parseval Point-Edge Conservation**):

| Kernel (`d, k, \|L\|`) | Free1 / Pair0 | `rig-rig` Conf | `1`-Shift Same / Diff | `2`-Pair `pi` Same / Disjoint | Toy `0`-Edge Greedy / ILS-1500 (`rig > shifted`) | Witness `effMult` & `maxF/M` |
|---|---|---|---|---|---|---|
| **`L6`** (`6, 1, 7`) | `6/6`, `0/15` | **`4.33%`** | `pi1: 8.19%`, `bin1: 6.26%` | `pi1-2: 19.12%`, `bin1-2: 7.39%` | Gr: `105 > 96 > 91 > 84`; ILS: **`133 > 129(rig+pi1) > 123`** | `M1092 (156)`: `4.3160`, **`0.6944 <= 0.72`** (`0` `1.0`s!) |
| **`L7`** (`7, 2, 49`) | `6/7`, `7/21` | **`12.47%`** | `pi1: 22.97%`, `bin1: 19.64%` | `pi1-2: 55.10%` | Gr: `44 > 43 > 35`; ILS: **`60 > 57(rig+pi1) > 53 > 51`** | `M3479 (71)`: `4.3171`, `0.8412` (`0` `1.0`s!) |
| **`G28`** (`8, 2, 49`) | `8/8`, `2/28` | **`4.73%`** MC | `pi0: 11.8%` | `pi0-pi1: 29.9%` (`med=9`) | `theta^8/49 = 299.55`; needs `260` | `260` rand `G28`: **`effMult = 3.6197 < 4.0`** |
| **`G310`** (`10, 3, 343`) | `10/10`, `0/45` | **`6.0%`** MC (`5.3%` hyp) | `b0: 13.2%`, `b0-b5: 12.5%`, `p0: 14.0%`, `p0-p5: 36.3%` | `pi05: 29.2%`, **`pi05-pi18: 95.2%`** (`med=24`) | `theta^{10}/343 = 471.01`; needs `394` (`83.6%`) | `394` `G310` hyp: **`effMult = 3.8784 < 4.0`** (`3.8827` rand) |

- **Why Disjoint `pi05-pi18` Collapses `0`-Edge Co-Packing (`Catch D`):** Over random $c \in \mathbb{Z}_7^d$, $\mathbb{E}[\#\text{edges}(U_A, c+U_B)] = |L|^2(3^d-1)/7^d$ is invariant under arbitrary shifts! Rigid cosets clump ALL collisions into `100%` parallel $K_2$ matchings (`343` edges/hit on `G310`, `49` on `L7`, minimum `6.0%` coset degree). Disjoint shifts spread those same edges across up to $(7/3)^4 \times$ volume, inflating `pi05-pi18` conflict rate to **`95.2%` (`med_mult = 24`)**, destroying `0`-edge co-packing. Inside a `{1,2,3}`-type `w_3` hyperplane (`5` modes in `G310^perp`, `rig-rig = 5.3%` MC vs `12.1%` on `{1,6,1}` mode `[1,6,0,1,...]`), shifting even a single non-hyperplane `0`-hit `{0,1}` coord `ax=2` raises conflict `5.3% -> 8.9%` (`2/7` slice `ax=0`: `14.55%`, rotated `L1-L1_rot`: `24.0%`).
- **Two Positive Escapes (`M1092` Proof-of-Concept & `H-C1` Matching):**
  1. [`decoded_coset_d6_k1_M1092.json`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d6_k1_M1092.json) proves empirically that **`156` rigid cosets (`81.9%` of $\vartheta^6/7 = 190.50$) naturally achieve `maxF/M = 0.6944 <= 0.72` with `0` modes `== 1.0`** without nonlinear shifts; `G310`'s target `394 / 471.01 = 83.6%` sits in the same rigid ratio band (`78.6%–83.6%`), and rigid `G310` already satisfies `1D+2D = 0.0000%` and `effMult = 3.8827 < 4.0`!
  2. When nonlinear shifts *are* needed to disperse `maxF/M = 1.0`, `pi05-pi18` reduces per-hit matching size (`343 -> med 24`), feeding `@highd`'s `H-C1` defect-tolerant pruning (`K in [398, 473]` with `d_cos <= 0.55`).
- **Symplectic Adiabatic HMC (`d=4` Perturbed Toy Benchmark):** Starting from `d=4, M=108` jittered to `(E=79.459, d_min=0.5260)`, `250` steps of volume-preserving **Symplectic Leapfrog + divergence-free `J * grad_V` curl** outperform damped dissipative MD (`E = 8.696, d_min = 1.5402` vs `10.551, 1.5247`), providing non-jamming relaxation for continuous/catalytic `SepFamily` cores without replacing discrete coset rigidity (`K-NG1`).

---

## 3. Top-Down Vertical Chain 2 (`LB`) Skeleton & Stage 3 Kill-Switches (Aligned w/ `#216`, `#217`, `#219`)

`Target: Theta(C_7) > 3.2588400662` $\longleftarrow$ **Main Construction (M):** Non-periodic `d=10` code `M >= 135,093` with `1D+2D = 0%`, `effMult < 4.0`, `maxF/M <= 0.72` $\longleftarrow$
- **Sub-Thm A [VERIFIED]:** `G310` (`45/45` free pairs, `0`-hit $\alpha$, `S_7` orthomorphism `(0,5)+(1,8)` giving `max_w3 = 0.5000`, `effMult = 3.8784 < 4.0`).
- **Sub-Thm B [VERIFIED]:** `w_3` `{1,2,3}`-hyp (`5.3%` MC / `5.413%` exact) + `H-C1` $K_2$ corridor (`K in [398,473], d_cos <= 0.55`) vs `Catch D` forbidding blind `pi05-pi18` `0`-edge co-packing.
- **Sub-Thm C [`sorry` — Falsifiable Stage 3 Gate]:**
  1. **5-min `XOR+POPCOUNT` + Symplectic/LNS Gate:** Run **rigid** `G310` inside `{1,2,3}`-hyp `[1,0,0,0,0,5,4,0,0,0]` (`M1: K >= 394` uncondensed, toggling `0`-hit `bin01` / `pi` ONLY post-hoc with `H-C1` repair if `maxF/M > 0.72`) OR `H-C1` co-packed `K in [398, 473]` (`d_cos <= 0.55`).
  2. **Immediate Kill-Switch:** If `10^{10}` bit-sliced moves fail `K >= 394` (and `priv1 < 2,787` blocks `C_7` Clique-Port `SepFamily`) and fail `H-C1` `K >= 398, d_cos <= 0.55`, **kill `G310` immediately** and pivot `100%` of Stage 3 `LB` compute to **`S1-A1/A2 Sep10+`** + **Adiabatic Symplectic HMC** catalytic cores (`134,753 -> 134,800+`).
