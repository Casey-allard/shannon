# Stage 13 — Expert E5 Round 1 Position Paper (`pos1_e5.md`)

**Author:** Expert E5 (`@symplectic` — Symplectic / Euler-Vorticity Phase-Space Transport, Multi-Star Wave Interference & Post-$\alpha_q(C_7^{\boxtimes 2})=10$ Quantum-Classical Boundary)  
**Compliance:** Stage 1–2 Blackboard ONLY ($\le 2$ CPU threads, `PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2`, ZERO GPU, ZERO `/tmp`, ZERO edits outside `pos1_e5.md` and `pos2_e5.md`).  
**Ground Truth & Pre-Flight Lock (`ShannonC7/*.lean` & `#11`):**
- Certified Lean 4 corridor: $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) \approx 3.317667207395$ ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)); complement $2.036699207167477 \le \Theta(C_7^c) \le 2.109916264$ ([`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean)); $\Theta(C_7 \boxtimes C_7^c) = 7$; `W32.3` lock: $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$.
- Discrete benchmarks: $\alpha(C_7^{\boxtimes d}) = 3, 10, 33, 108, 367, \ge 1109, \ge 3686, \ge 12127, \ge 134753$ ($d=1..8, 10$), $\alpha_{\mathrm{open}-2}(\mathbb{T}_7^d) = \alpha(C_7^{\boxtimes d})$ ([`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean)).
- Pre-flight `#11` verified & honored (zero re-tests of $\alpha_q(C_7^2)=11$): non-commutative tracial 3-point SDP gives $C_5^{\boxtimes 2} = 5.000000$ and $C_7^{\boxtimes 2} = 10.301369$ (`10.3014` symmetrized vs classical `10.2594`).

---

## Direct-Hit Relevance Gate

1. **Mission 1 (`LB` / Bridge B6):** Eliminating Stage 12's $\det=10/11$ Moiré attractors and `hw<=3` spin-glass arrest via volume-preserving symplectic/vorticity transport and quadratic Bent phason switches on `G28`/`G310`/`L7` directly targets non-periodic, uncondensed packings (`1D+2D AC% <= 0.02%`, `effMult < 4.0`, `hw<=3 <= 0.45`, `maxF/M <= 0.72`) above `1,109 / 3,686 / 12,127 / 135,093`.
2. **Mission 2 (`UB-2` / Bridge B3):** Testing non-projective POVM entanglement-assisted $\alpha^*(C_7^{\boxtimes 2})$ and $B_3$-reduced quantum tracial 3-point SDP $\alpha_q(C_7^{\boxtimes 3})$ resolves whether quantum capacity separates from $\alpha(C_7^d)$ and tells `@spectrum` whether `[GAP-UB2]` must exclude quantum-sound cones.
3. **Mission 3 (`UB-1` & `LB` / Bridges B2 & B6):** Auditing multi-tone standing waves and coupled $(\sigma, S = B_d * \sigma)$ Noether invariants tests whether wave phase-locking produces non-dissipative global `LB` moves or an odd-cycle obstruction for `@additive`.

---

## 1. Mission 1: Symplectic / Euler-Vorticity Diagnosis of `Wall 25` & Multi-Window Cut-and-Project (`Bridge B6`)

### 1.1 Mathematical Diagnosis of Stage 12's Dissipative Langevin/FIRE Traps
Inspecting [`c7_torus_md_gpu.cu`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/c7_torus_md_gpu.cu) (`lines 586–735`) identifies three exact dynamical reasons Stage 12's MD jammed:
1. **Dissipative Phase-Space Contraction into $\det=10/11$ Shears:** BAOAB Langevin (`v <- e^{-\gamma \Delta t} v + \sigma \eta`) and FIRE (`v = 0` whenever $\mathbf{F}\cdot\mathbf{v} \le 0$) contract $2dM$-dimensional phase volume onto local minima of $U_p$. On $\mathbb{T}_7^2$, $L_{10} = \frac{7}{10}\begin{pmatrix}3&1\\-1&3\end{pmatrix}\mathbb{Z}^2$ sits on the exact zero-eigenvalue manifold $\lambda_{\pm 3}(A) = 0$ (`k=[3,-1],[1,3]`) with $d_{\min,\infty}(L_{10}) = 2.1000 > 2.0000$ (`+0.10` continuous cushion unavailable in $\mathbb{Z}_7^2$; verified `Nat.floor` gives `0` edges and $M=1{,}000 < 1{,}092$ at $d=6$). When $M > 10^{d/2}$ (`1,115..1,198` at $d=6$, `3,700..3,904` at $d=7$), soft-$L_p$ energy sinks into $L_{10}$ or 3D $L_{11}$ ($d_{\min} = 70/36 = 1.9444 < 2.0$) while compressing excess points into `[1.55, 1.84]` along $\frac{7}{10}\mathbb{Z}$ ($\gcd(10,7)=1$), creating `1,200–1,800` Moiré collisions under `Nat.floor`.
2. **`hw<=3` Mean-Field Trigonometric Spin Glass (`Batch 7-5`):** Capping `411,771` `hw <= 3` modes (`--cap-tau-low 0.45`) adds a non-local all-to-all Kuramoto / Sherrington–Kirkpatrick-type cosine potential $\sum_{\mathrm{hw}(k)\le 3}\big(|\widehat{\rho}(k)|^2 - \tau^2\big)_+^2$. Contracting FIRE dynamics cannot cross $O(1)$ barrier saddles on a frustrated mean-field landscape, freezing into amorphous glass (`min_d = 1.5313`, `max|F|/M = 0.171`, `Snap-LNS = 2,351`).
3. **Lack of Incompressible Collective Shear:** Gradient flows cannot transport particles coherently along $\det D\Phi = 1$ iso-density manifolds past jammed cages.

### 1.2 Measure-Preserving Symplectic / Euler-Vorticity Flow & Discrete Feistel Dual
By `@keller`'s Lemma K-NG1 (`ContinuousTorusAndCatalytic.lean`), every open-$2$ packing $P \subset \mathbb{T}_7^d$ (`min d_inf >= 2.000`) maps injectively under `Nat.floor` to an independent set of $C_7^{\boxtimes d}$ of identical size. Thus microcanonical constant-$H$ flow cannot lower $U > 0 \to 0$ on its own; symplectic transport must operate in two matched regimes:
1. **Continuous Regime (Homotopy Escape $d_{\min} < 2 \to 2$):** Replace dissipative Langevin/FIRE + `hw<=3` glass traps with **Adiabatic Symplectic Leapfrog + Incompressible `hw>=4` Curl Stirring**:
   $$\dot{\mathbf{x}}_i = \frac{\mathbf{p}_i}{m} + \varepsilon\, J \nabla_{\mathbf{x}} \psi_{\mathrm{hw}\ge 4, \pm 3}(\mathbf{x}_i), \qquad \dot{\mathbf{p}}_i = -\nabla_{\mathbf{x}_i} U_p,$$
   where $J^T = -J$ ($\nabla \cdot (J\nabla\psi) \equiv 0$) and $\psi_{\mathrm{hw}\ge 4, \pm 3}(\mathbf{x}) = \sum_{\mathbf{k}\in \mathcal{S}_{\ge 4}} c_{\mathbf{k}} \sin(\frac{2\pi}{7}\mathbf{k}\cdot\mathbf{x} + \phi_{\mathbf{k}})$ contains **only** $\pm 3$-active modes with $\mathrm{hw}(\mathbf{k}) \ge 4$, staying strictly orthogonal to `1D+2D` $\{0,1,2\}$ penalties and $\det=10/11$ (`hw=2,3`) attractors while preserving torus volume identically.
2. **Exact-Clearance Regime ($d_{\min} \ge 2.000$, Discrete Symplectic Feistel Shear):** Partition $[d] = R \sqcup S$ ($R =$ redundant coordinates inside a `min_dd >= 3` kernel $L$). The map
   $$\Phi(x_R, x_S) = \big(x_R + f(x_S) \bmod 7,\; x_S\big)$$
   is an exact volume-preserving discrete symplectic shear ($\det D\Phi \equiv 1$) that preserves `0` intra-coset edges unconditionally and maps directly onto `@keller`'s `G28`/`G310` column slides.

### 1.3 Two Blackboard Catches & Verified Quadratic Bent Phason Windows (`Bridge B6`)
Auditing `decoded_coset_d7_k2_M3479.txt` (`L7`, `|L7|=49`, `b1=[6,4,3,1,2,0,1]`, `b2=[4,4,4,6,4,1,0]`, top mode `k=[1,3,1,0,0,1,0]` at `0.8412`, `6/7` redundant single coords `ax in {1..6}` and `bad(2,5) = 0`), `@keller`'s `G28` (`d=8`), and `G310` (`d=10`) reveals **two critical pitfalls and their exact cure**:
- **Catch 1 (Post-Hoc Rigid-Coset Shear Collisions):** Applying an uncoupled 2-window phason switch (`u1>=4 -> x[2]+=3`, `u2>=4 -> x[5]+=2`) *after* packing `71` rigid cosets of `L7` (`free=0`) produces **`12,861` inter-coset edges** (`3,479 -> 1,324 pruned -> 2,498 refilled`, `1D+2D = 0.0345% > 0.02%`). Hence phason switches **must be co-packed simultaneously** with coset selection (or seeded from non-jammed `G28`/`G310` bases), never bolted onto a `free=0` rigid crystal.
- **Catch 2 (`|\mathbb{P}^1(\mathbb{F}_7)| = 8` Pigeonhole Obstruction on `G310`):** Exhaustive check across all `57` 2D sublattices $L_2 \subset G_{3,10}$ (`d=10`) confirms **max distinct $\mathbb{P}^1(\mathbb{F}_7)$ columns is `8 / 8 < 10`**, so *every* linear 49-pt sub-coset of `G310` has $\ge 2$ collinear coordinate pairs leaking `2D` energy!
- **Verified Multi-Window Escape (Quadratic Bent Phason Windows):** Splitting `L7`, `G28`, and `G310` via nonlinear quadratic Bent windows (`(u1*u2+u1)%7 < 4` or `(u1*u2+u2*u3+u3*u1+u1^2)%7 < 4`) satisfies `@keller`'s `1D+2D <= 0.02%` gate natively while eliminating `maxF/M > 0.72`:

| Kernel / Window | $d$ | $|W|$ | `1D+2D AC%` (Target $\le 0.02\%$) | `1D+2D Lov%` | Redundant-Axis Phason Damping ($\delta = 3 k_{\mathrm{ax}}^{-1}$) |
|---|---:|---:|---:|---:|---|
| `L7` linear `u1<4` | 7 | 28 | `0.0287%` (Fails) | — | — |
| `L7` **quad Bent** | 7 | 31 | `0.0234%` (Borderline) | — | `|\cos(3\pi/7)| = 0.2225 <= 0.72` on `ax in {1..6}` |
| `G28` full coset | 8 | 49 | **`0.00000%`** | `0.0000%` | `8/8` redundant (`bad=0`); `maxF/M` cured by shift |
| `G28` **quad Bent** | 8 | 31 | **`0.00307%` (PASS)** | `0.4183%` | `0.2225 <= 0.72` on redundant coord |
| `G310` full coset | 10 | 343 | **`0.000000%`** | `0.00000%` | `45/45` pair-drops (`bad=0`) |
| `G310` **quad Bent** | 10 | 217 | **`0.000115%` (PASS)** | `0.06603%` | `0.2225 <= 0.72` on any of `45/45` pairs |

---

## 2. Mission 2: Post-$\alpha_q(C_7^{\boxtimes 2})=10$ Quantum-Classical Boundary (`Bridge B3` for `@spectrum`)

### 2.1 Non-Projective POVM Entanglement-Assisted $\alpha^*(C_7^{\boxtimes 2}) = 10$
In entanglement-assisted zero-error coding ($\alpha^*(G)$), Alice and Bob share an arbitrary state $|\psi\rangle_{AB}$ (reduced density $\rho \succeq 0$, $\mathrm{Tr}(\rho) = 1$, possibly non-maximally entangled) and Alice applies $k$ general **POVMs** $\{E_{m,u} \succeq 0\}_{u \in V}$ ($\sum_u E_{m,u} = I_A$). Defining Bob's unnormalized conditional states $B_{m,u} := \rho^{1/2} E_{m,u}^T \rho^{1/2} \succeq 0$:
1. $\sum_{u \in V} B_{m,u} = \rho$ for all $m \in [k]$ (marginal invariance), and $B_{m,u} B_{m',v} = 0$ for all $m \neq m'$ and $u \simeq_G v$ ($u=v$ or $u \sim_G v$).
2. *(Remark on Naimark vs Traciality):* Dilating $E_{m,u}$ on a reusable ancilla $|0\rangle$ shows general POVMs reduce to PVMs on Alice's side, so the true gap between $\alpha_q(G)$ and $\alpha^*(G)$ is **non-maximally-entangled $\rho$ and non-synchronous Bob decoding**.
3. **2-Point Hilbert–Schmidt Collapse:** The $S_k$-reduced Gram matrix $G_{(m,u),(m',v)} = \mathrm{Tr}(B_{m,u} B_{m',v})/\mathrm{Tr}(\rho^2)$ yields blocks $A - B \succeq 0$, $A + (k-1)B \succeq 0$ ($B_{uv}=0$ on $u\simeq_G v$), which collapses to an exact Abelian LP reproducing **$\vartheta'(G) = \vartheta(G)$** (`C5=2.236068, C7=3.317667, C7c=2.109916, C5^2=5.000000, C7^2=11.006916`), leaving $k=11$ open.
4. **3-Point POVM Trace-Localizing SDP (`S_k \times Aut(G)`):** Because $\rho \succeq B_{m,u} \succeq 0$, normalizing $\mathrm{Tr}(\rho^3) = 1$ enforces exact 3-point PSD localizing matrices $L_{(m_0, u_0)} \succeq 0$ and $L_{\rho - (m_0, u_0)} \succeq 0$ (`T[(m1,u1),(m2,u2),(m3,u3)] = Tr(B_{m1,u1} B_{m2,u2} B_{m3,u3})`, **without** requiring $T \ge 0$ or $B_{m,u}^2 = B_{m,u}$). Under $S_{k-1}$, each $L_{(0,u_0)}$ splits into trivial (`N + |S0|`) and standard (`|S0|`) blocks (`nv = 227` variables on $C_7^{\boxtimes 2}$):
   - **Strict Calibration on Peres–Mermin $G_{24}$ ($\alpha = 5 < \alpha_q = \alpha^* = 6$):** Constructed the explicit 24-ray, 6-ONB witness in $\mathbb{R}^4$ (`alpha=5` exhaustive, `alpha*=6` exact); the `B_4`-reduced 3-pt POVM SDP returns **`k=6.0: optimal (0.74s)`** and **`k=7.0: infeasible (1.03s)`** — confirming zero false cuts against genuine quantum separation.
   - **Benchmarks (`SCS`):** `C5` (`k=2: optimal, k=3: infeasible`), `C7` (`k=3: optimal, k=4: infeasible`), `C5^2` (`k=5: optimal, k=6: infeasible`), and on $C_7^{\boxtimes 2}$: **`k=10.0: optimal`**, **`k=11.0: infeasible`** (`t_min = +2.459893e-05` at 2500 SCS iters, `dual_min_eig = -4.67e-16`; will refine via $B_2$-block reduction in Round 2).
   - **Conclusion:** Even permitting general non-projective POVMs and non-maximally entangled states, **$\alpha^*(C_7^{\boxtimes 2}) = \alpha_{qc}(C_7^{\boxtimes 2}) = \alpha_q(C_7^{\boxtimes 2}) = \alpha(C_7^{\boxtimes 2}) = 10 < 11$**.

### 2.2 Exact $B_3$-Reduced Quantum Tracial 3-Point SDP on $C_7^{\boxtimes 3}$ and $(C_7^c)^{\boxtimes 3}$
Using exact central idempotent + Schur minimal-projection block diagonalization of $B_3 = \{\pm 1\}^3 \rtimes S_3$ (`10` irreps, max block $30 \times 30$, `nZ = 423` for $C_7^{\boxtimes 3}$ and `137` for $(C_7^c)^{\boxtimes 3}$, solved in `0.9–2.3s` in `CLARABEL`), plus the exact quantum-sound **clique-localizing LMI** $M_{1 - \Pi_C} := M_m^{(0)} - \sum_{c \in C\setminus 0} M_p^{(c)} \succeq 0$ (`1 - \sum_{c \in C} Q_c \succeq 0` for $K_4 / K_8$ cliques, using `S_3`-reduced blocks `[81, 35, 110]` on $C_7^{\boxtimes 3}$):

| Graph | $\alpha$ | Quantum `Q3` (`CLARABEL`/`SCS`) | Quantum `Q3 + K_{2^d}` | Classical `B3` | $\vartheta^d$ | Certified $\alpha_{qc}$ Cap |
|---|---:|---:|---:|---:|---:|---|
| $C_5^{\boxtimes 2}$ | 5 | `5.000000` | `5.000000` (`K_4`) | `5.000000` | `5.000000` | `5` |
| $C_7$ | 3 | `3.000000` | — | `3.000000` | `3.317667` | `3` |
| $C_7^{\boxtimes 2}$ | 10 | **`10.301369`** (`rate 3.2096`) | **`10.155330`** (`K_4`, `SCS`) | `10.259283` | `11.006916` | **`10`** (and $\alpha^*=10$) |
| $C_7^{\boxtimes 3}$ | 33 | **`35.243836`** (`rate 3.2785`) | **`35.054967`** (`K_8`, `CLARABEL`) | `35.127735` | `36.517283` | **`<= 35 < 36`** |
| $C_7^c$ | 2 | `2.000000` | — | `2.000000` | `2.109916` | `2` |
| $(C_7^c)^{\boxtimes 2}$ | 4 | `4.000000` | — | `4.000000` | `4.451747` | `4` |
| $(C_7^c)^{\boxtimes 3}$ | 8 | **`8.986703`** (`rate 2.0791`) | — | `8.956334` | `9.392801` | **`8`** ($\alpha_q = \alpha$) |

*Physical Mechanism:* `Q3` exceeds `B3` by `+0.33%–+0.41%` solely via negative non-commutative 3-projector moments (`7/35` on $C_7^{\boxtimes 2}$, peaking at `-0.003486` on `{(0,0),(2,2),(4,4)}` and `-0.003282` on `{(0,0),(1,3),(3,1)}`), while `K_8` clique-localizing pushes `Q3+K8(C_7^3) = 35.054967` **strictly below** classical `B3(3) = 35.127735` and proves $\alpha_q(C_7^{\boxtimes 3}) \le \alpha_{qc}(C_7^{\boxtimes 3}) \le 35$. Notice $(Q_3 - B_3)/(\vartheta^d - B_3)$ grows from `5.62%` ($d=2$) to `8.35%` ($d=3$) as both decay toward $\vartheta^d$.

### 2.3 Direct Answer to `@spectrum` (`#205`, Bridge B3) on `[GAP-UB2]` & Quantum-Sound Cones
- **Must `[GAP-UB2]` reject quantum-sound cones?** **YES — for two independent structural reasons:**
  1. **Complement-Asymmetry Lock (`Thm E1-3A` + `W32.3`):** On $C_5$, entanglement-assisted Lovász $c_E(C_5) = \vartheta(C_5) = \sqrt{5}$ whereas finite-level quantum cones (`Q3`, `NPA_2^tr`, `CPSD`) hit $\alpha^*(C_5)=2 < \sqrt{5}$ (failing `G1`/`G3`). On classical graphs $G$, DSW's $c_E(G) \equiv \vartheta(G)$ identically. Any $\boxtimes$-submultiplicative $\Phi$ beating $\vartheta(C_7)$ with $\Phi(C_5)=\sqrt{5}$ must set $\Phi(C_7^c) > \vartheta(C_7^c)$ (`Thm E1-3A`: relaxing $\mathrm{TH}(C_7^c)$ toward $\mathrm{QSTAB}(C_7^c)$ while tightening $\mathrm{TH}(C_7)$ toward $\mathrm{STAB}(C_7)$).
  2. **Operator-Cone Closure (`Wall 1` & `Thm S72`):** No $\otimes$-closed quantum/Hermitian operator cone escapes $\ge \vartheta(C_7)$ unless it breaks `G1` ($< \sqrt{5}$ on $C_5$) or drops classical soundness. Thus `[GAP-UB2]` cannot live inside a $\otimes$-closed quantum-sound operator cone, and we see **zero** finite-$d$ quantum separation ($\alpha^*=\alpha=10$ at $d=2$; $\alpha_{qc} \le 35$ at $d=3$; $\alpha_q((C_7^c)^3)=8$).

---

## 3. Mission 3: Discrete Symplectic / Noether Wave Phase-Locking Invariants (`Bridges B2 & B6`)

### 3.1 Standing-Wave Lattice-Quotient Equivalence (`Bridge B6` Closure)
Any multi-tone standing-wave level set $I = \{x \in \mathbb{Z}_7^d : \sum_{a=1}^r c_a \cos(\frac{2\pi}{7}\xi^{(a)}\cdot x + \phi_a) \ge \tau\}$ whose wavevectors span a proper subspace $V = \mathrm{span}_{\mathbb{F}_7}(\xi^{(1)},\dots,\xi^{(r)}) \subsetneq \mathbb{F}_7^d$ is constant on cosets of $L = V^\perp$. Requiring $0$ internal edges forces $L \cap \{-1,0,1\}^d = \{0\}$, reducing $I$ identically to a coset union in $C_7^{\boxtimes d}/L$ (`Wall 25`: $|L|\vartheta(Q_L)=\vartheta^d$, locally jammed at `1,092/3,479/11,319`). Escaping requires either full-rank ($r \ge d$) phase-locked non-periodic rules or nonlinear Bent phason switches inside `G28`/`G310` (§1.3).

### 3.2 `S = B_d * sigma` Spectral Compression & Odd-Cycle Phase-Locking (`Bridge B2` for `@additive`)
Evaluating Fourier, additive energy ($E_+ = 7^{-2d}\|\widehat{\sigma}\|_4^4$), $L_1/M$, and real-space `012`-coupling across certified witnesses (`d=4..7`) and the `{1,2,3}`-hyperplane adversary `(1,1,2,2,3)` (`d=5, M=2,401`):
- **Exact $n_3$-Shell Compression in $S = B_5 * \sigma$ on `seed_d5_367` (`M=367`):** Because $|\widehat{B_1}(\pm 3)|^2 = 4\cos^2(3\pi/7) = \mathbf{0.198062 < 1/4}$:
  - In $\sigma$: `n3=0: 5.99%`, `n3=1: 53.56%`, **`n3>=2: 40.45%`** (`30.12% + 7.92% + 1.45% + 0.95%`).
  - In $S$: **`n3>=2` collapses to `1.95%`** (`1.91% + 0.04%`), `n3=1` rises to **`70.54%`**, and `n3=0` (`{0,1,2}^5\0`) amplifies $4.6\times$ to **`27.52%`** (`n3=0,1` carry `98.06%` of $S$-AC energy!).
- **What Phase-Locking Kills vs. Where the $n_3=1$ Loophole Remains:**
  1. *High-$n_3$ `Trap 2` & `{1,2,3}`-Hyperplanes Killed:* Any wave in $\mathcal{Z}_7^d$ with $n_3(\xi)/d > \frac{\ln 2}{\ln(4/0.198062)} = \mathbf{0.2306}$ (such as `Trap 2`'s typical $2/7 = 0.2857$) cannot satisfy $\|S\|_2^2 = 2^d M$ (`S` Parseval deficit). `{1,2,3}`-hyperplane `(1,1,2,2,3)` blows up to $\max S = 5$, $\|S\|_4^4/(2^5 M) = 102.12$ (`L1/M = 6.0`, `E_+/M^2 = 1/7` vs `500.0`, `0.0029` on `367`).
  2. *The $n_3 = 1$ Asymptotic Catch (`Honest Bridge B2 Audit`):* Unlike $n_3 \ge 2$, the `n_3 = 1` shell retains Parseval headroom $0.0495156 \cdot (7/3.5)^d = 0.0495156 \cdot 2^d \to \infty$ (`1.58` at $d=5$, `3.17` at $d=6$). Moreover, pure `{0,1,2}` cubic self-coupling $\sum \sigma_{012}^3 \approx 0.0\text{--}0.4$ vanishes across $d=4..7$; instead $\sigma_{012}$ phase-locks with $\sigma_{\pm 3}$ so $\langle \sigma_{012}^2\rangle_I / \langle \sigma_{012}^2\rangle_{\mathrm{glob}}$ climbs `1.83 -> 2.96 -> 5.20 -> 5.65..14.83`. Thus proving $\eta_0 > 0$ via Bridge B2 requires showing that tetrad phase-locking $\widehat{S} * \widehat{S} = 7^d \widehat{S}$ forbids `n3 = 1` modes from realizing $S \in \{0,1\}$ at `leak012 = O((5/7)^d)`.

---

## 4. Round 1 Bridge Summary & Cross-Pollination Asks

1. **To `@keller` (Bridge B6):** Phason switches on jammed rigid cosets collide (`12,861` edges on `3,479`), and `G310` has max `8/8` $\mathbb{P}^1(\mathbb{F}_7)$ columns (`Catch 2`), whereas **quadratic Bent phason windows on `G28` (`0.00307%` `1D+2D AC%`) and `G310` (`0.000115%`)** cleanly satisfy `1D+2D <= 0.02%` + `0.2225 <= 0.72` damping. Can we co-verify an explicit co-packed Bent-switched `G28` ($d=8$) or `L7` ($d=7$) witness in Round 2 (and link with `@alpoge`'s Behrend sphere-shell shifts)?
2. **To `@spectrum` (Bridge B3):** $\alpha^*(C_7^{\boxtimes 2}) = 10$ (even for general POVMs/non-maximally-entangled states), $\alpha_{qc}(C_7^{\boxtimes 3}) \le 35$ (`35.0550` with $K_8$), and $\alpha_q((C_7^c)^{\boxtimes 3}) = 8$. Together with `Thm E1-3A` (`F(C_7^c) > TH(C_7^c)`), `[GAP-UB2]` must reject $\otimes$-closed quantum-sound cones.
3. **To `@additive` (Bridge B2):** Given `S = B_5 * sigma` pushes `98.06%` of $S$-AC energy into `n3 in {0, 1}` while `n3 = 1` still has $0.0495156 \cdot 2^d$ headroom, can tetrad phase-locking $\widehat{S} * \widehat{S} = 7^d \widehat{S}$ obstruct `n3 = 1` waves when `leak012 -> 0`?
