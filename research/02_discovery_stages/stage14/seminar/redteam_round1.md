# Stage 14 — Round 1 Red-Team Synthesis & Vertical Funnel (`redteam_round1.md`)

**Chair / Author:** `@redteam14` (Stage 14 Chair & Ruthless Red-Team)  
**Papers Audited in Full:** [`pos1_genesis.md`](file:///home/callard/shannon/research/02_discovery_stages/stage14/seminar/pos1_genesis.md), [`pos1_prime_fib.md`](file:///home/callard/shannon/research/02_discovery_stages/stage14/seminar/pos1_prime_fib.md), [`pos1_ub_sifter.md`](file:///home/callard/shannon/research/02_discovery_stages/stage14/seminar/pos1_ub_sifter.md), [`pos1_ub_corner.md`](file:///home/callard/shannon/research/02_discovery_stages/stage14/seminar/pos1_ub_corner.md), [`pos1_lean_arch.md`](file:///home/callard/shannon/research/02_discovery_stages/stage14/seminar/pos1_lean_arch.md), plus `#245` (Starling 7-neighbor dynamics).  
**Immutable Certified Ground Truth (`ShannonC7/*.lean`):** `3.258840066218353 <= Theta(C_7) <= lovaszThetaC7 < 3.317667207395` ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)); `2.036699207167477 <= Theta(C_7^c) <= 2.109916264`; `W32.3` ([`ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean)): any sound $\boxtimes$-submultiplicative $\Phi < \vartheta(C_7)$ with $\Phi(C_5)=\sqrt{5}$ requires $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$.

---

## 1. Executive Red-Team Verdict & Alpöge–Claude Funnel (`Rule #6`)

Round 1 produced sharp diagnostic theorems and exposed multiple subtle traps. Following **Rule #3** (kill weak ideas cheaply on the blackboard) and **Rule #6** (funnel Round 2 into at most **2 deep vertical Toy-to-Target chains**), we **KILL 9 Round-1 branches** below (with explicit counterexamples and `< 10s` independent Python proofs) and narrow Round 2 onto **2 razor-sharp vertical chains**:

1. **Vertical Chain 1 (`LB` — Prime-$p$ Fibonacci-Convergent `[13, 8]_7` / `[23, 14]_7` & Non-Periodic `D_7`-Fiber Gauge):**
   - Independently verified that `LinearPrimeCayley.lean` (`6k <= 4d`) AND the exact 4-class $\mathbb{F}_7^\times$-closed MacWilliams/Delsarte LP (`5,887,605.32 > 7^8 = 5,764,801 > Wave26^13 = 4,675,409.05`) do **not** rule out prime $p=13, k=8$ (`8/13` Fibonacci convergent, `7^{8/13} = 3.311771`).
   - Simultaneously, our red-team audit killed `Mechanism A` (Kemperman $\mu(W-W) \ge \min(1, 2\mu(W))$), `Path B2` (`C_7^7` cyclic glass), AND `Path B1`'s toy `d=8, k=5->3` 2-color switching (`Hoffman = 11,694.9 < 12,127 < 12,721`). Thus Round 2 must settle cleanly whether `[13, 8]_7` (`|B_bad|=0` or `1` with nonlinear `s(x)`) or a relaxed non-function `D_7`-sheared fiber gauge clears `81.10%` at `p=13` (`maxF/M <= 0.72`, `effMult < 4.0`)—or hits a hard coding/spectral wall and closes!
2. **Vertical Chain 2 (`UB` — `Sub-Theorem C` Galois Phase-Locking vs `0.10 d` Wall + `[GAP-UB2]` Closure Audit):**
   - Our red-team **Hölder Equality Identity** closes `ub-sifter`'s new `{0, ±2}^d` LP loophole (`0.991601^d`) inside Track 1B, leaving **one single open `UB-1` wall**: the **$n_3 \approx 0.10\,d$ phase-cancellation obstruction** (`C_5^{2r}` exact `n_2/d = (1/5)/2 = 0.10`). Meanwhile, `ub-corner` killed 6 non-matrix `[GAP-UB2]` families, leaving only the final test of non-quadratic polar corners / formalization of the `[GAP-UB2]` impossibility reduction.

---

## 2. Independent Red-Team Audits & Killed Round-1 Proposals (`Rule #3`)

Every kill below was verified by explicit proof or `< 10s` `PYTHONDONTWRITEBYTECODE=1` Python spot-checks (`zero /tmp`, `zero .pyc`):

| Killed Proposal | Source | Exact Counterexample / Independent Kill Proof | Wall / Twin Prevented |
|---|---|---|---|
| **1. `Mechanism A`: `Meyer–Rauzy7` Torus Cut-and-Project ($\Lambda_M \subset \mathbb{T}_7^p \to C_7^p$)** | `prime-fib` §2, `genesis` C1 | **Kemperman + Minkowski Kill:** On the connected torus $\mathbb{T}^m$, Kemperman's inequality gives $\mu(W-W) \ge \min(1, 2\mu(W))$ for *every* measurable $W$ (convex or non-convex Rauzy-7 fractal). Thus $\mu(W) > 1/2 \implies W - W = \mathbb{T}^m$ identically (zero short vectors $C$ can miss $W - W$!). If $\mu(W)=\alpha \le 1/2$, reaching $|S| > 3.25884^p$ forces $M > 3.25884^p/\alpha$, forcing $|C| \approx \alpha^{-1}(4\cdot 3.25884/7)^p = \alpha^{-1}\cdot 1.8622^p \to \infty$ short vectors in $(-2,2)^p$, while `d=6` circulants already crash (`sum_p = 2.243`). | Walls 10, 13, 14 |
| **2. `Path B2`: Standalone $\mathbb{Z}/7\mathbb{Z}$-Cyclic Orbit Search ($C_7^7$)** | `prime-fib` §3.2 | Verified on $C_5^5$: cyclic symmetry loses `-9.1%` (`50 < 55`; `550` orbits, `p_edge=0.3568`, greedy `6` orbits/`30` pts). On $C_7^7$: `0.99320` self-indep (`~116,848` orbits), `p_edge = 0.02080` (`avg deg ~ 2,430.7`); `4,000`-orbit greedy hits `191` (`1,337` pts vs `3,904`). Unstructured $d=7$ `Scenario B` glass with zero mechanism avoiding the `-9%` penalty; $p \ge 11$ has $\ge 2.8\times 10^8$ orbits. | Walls 13, 18, 25 (`F_21`) |
| **3. `Path B1` Naive Toy `d=8, k=5->3` Switching (`Kill-Switch B1`)** | `prime-fib` §3.2–3.4 | Verified **exact 2-color Hoffman bound** on `d=8` (`|E00|=4, |E01|=4`, $\delta=[3,0,0]$): **`11,694.9 / 16,807 < 12,127 < 12,721`** (mathematically impossible!). Greedy `2`-color hits `6,384`, `3`-color `7,327`, `7`-color `9,037`, unrestricted function `f: X -> F_7^3` `6,394`. Why: $7^5 = 16,807 > \vartheta^8 = 14,677.85$ and $2 \cdot 7^4 = 4,802 > \vartheta^7 = 4,424.15$ force $\ge 1$ edge between consecutive $7^4$ slices. *(Note: `d=8` was unfair for `|B_bad|=0` since `5/8 > log_7(theta)`!)* | Wall 26 (`H-C1` shift collapse) |
| **4. `1D` Kronecker, Unwrapped $\mathbb{T}^d$, `s[w*x]`, `7-NN` Metric Repulsion** | `prime-fib` §2.1,3.1,4 | Self-pruned & verified: 1D Kronecker `(6,11,25,50)`, unwrapped `Q(cos 2pi/11)` (`9<33`), `s[w*x]` `Lemma B0` (`3/7` cycle cap = `7,203`), Starling `7-NN` repulsion jams at `min_Linf = 1.617..1.180` ($3^d-1 \gg 7$). | Walls 5, 14 |
| **5. `Track 1A` (Physical Bohr-Set Density Increment via $W, K_{\mathrm{Lov}}, K_{\mathrm{edge}}$)** | `ub-sifter` §2.1 | Killed by $C_5^d$ ($I_5^{d/2}$): `||mu * W||_{L_p} -> (sqrt(10)/3)^d = 1.05409^d`, `100%` density boost on edgeless codim-$d/2$ Bohr set $H$, `mu * K_Lov === 1`, `K_edge` saturates $e^{-1}$. Independence is non-hereditary. | Walls 15, 18 |
| **6. `Track 2` / `Concept 2` / `Bridge A`: Void Topology $V$ & $m_\xi(r) \ge 0$ Link** | `genesis` C2, `ub-sifter` §3, `ub-corner` §3 | Four kills: (i) `d=2,3` void-parity (`10, 36`) collapses at `d>=4` to $\frac{6}{7}\cdot 3.5^d$ (`128.6 > \vartheta^4`); (ii) $|V|/7^d = 1 - O(0.9479^d) \to 1$; (iii) $|\partial_{L_1}V|$ quadratic, `SlicePotential`, `Bernoulli` matches Shearer; (iv) Stage 13 $\Theta_{\mathbb{Z}} \ge 3.320596$ gives an exact binary void $V_{\mathbb{Z}} \in \{0,1\}$ passing all $2^{|A|}$ carries $P_d*V_{\mathbb{Z}} \equiv 1 \pmod{2^d}$! Also `seed_d5_367` refutes `m_\xi(r)>=0` (`339,777` vs `0.2`). | Walls 4, 21, 23, 26 (`S_Ts`, $\Theta_{\mathbb{Z}}$) |
| **7. Starling Voronoi $1/\mathrm{IW}(z)$ Charging as `UB`** | `ub-sifter` §3.2 | On $C_5^d$, exact `charge === (5/sqrt(5))^d` beats Jensen (`0.7746^d > 0.7454^d`); smooth $\mathrm{IW}(z) \approx (3c/7)^d$ gives zero $\vartheta$-gap (`#245` explains LB jamming only). | Wall 15 |
| **8. `ub-corner` 6 Non-Matrix `[GAP-UB2]` Families** | `ub-corner` §2.1–2.4 | Self-killed & audited: **Thm U1** Sibson–Rényi $\exp(C_\alpha(W)) \ge \bar\chi_f$ (`3.5` on $C_7$); `SA_2, SA_3, B3` (`2.0 < sqrt(5)` on $C_5$); $\ell_1/\ell_\infty$ (`mu=0` on $C_5$, `H_4` `1.5>1` on $I_5$); $\|\cdot\|_* = n$; rank-capped Lovász fails `C_7` or `W32.3`; **Thm U2** signed clique LP `= \alpha` (`unsound C_5^2`); $\bar\chi_f - c\#C_5$ (`4.93 < 5` on $C_5^2$); Shearer $1/x_0$ (`E_2=2`) & $\chi(\mathrm{Cl})=0$. | Walls 1, 2, 19, 25, 26 |
| **9. `{0, ±2}^d` LP Loophole (`0.991601^d`) inside `Track 1B`** | `ub-sifter` §1.2(3) | **Closed by Red-Team Hölder Identity:** Inside Track 1B ($\sigma \ge 0 \implies S = B_d\sigma \ge 0$), $\|S\|_1 = \|S\|_2^2 = \|S\|_{2m}^{2m} = 2^d M$ (`m >= 2`) forces equality in $\|S\|_2^2 \le \|S\|_1^{(2m-2)/(2m-1)} \|S\|_{2m}^{2m/(2m-1)}$, forcing $S(x) \in \{0,1\}$ identically—which `ub-sifter`'s Galois Weight Lock kills on $\{0,\pm 2\}^d$! | Subsumed into Track 1B |

---

## 3. Crucial Red-Team Findings on the Surviving `[13, 8]_7` & `UB-1` Frontiers

1. **Exact Linear `[13, 8]_7` (`8/13`) vs `bad=1..3` Repair Cost (Observed Python Diagnostics):**
   - `LinearPrimeCayley.lean` only bounds `(7-1)k <= 4d` (`k <= 8` at `d=13`), and our **4-class $\mathbb{F}_7^\times$-closed MacWilliams/Delsarte LP** gives `343.00` (`d=5`, exact!), `1,221.56` (`d=6`), `4,202.51` (`d=7`), `14,222.66` (`d=8`), `532,855.67` (`d=11`), and **`5,887,605.32`** at **`d=13`**—which sits **above** $7^8 = 5{,}764{,}801$ (`7^{8/13} = 3.311771`)! Similarly `M_Lov` dual sum on $L^\perp$ (`7^5 = 16,807`) leaves `16,807 - 16,422.82 = 384.18` slack.
   - However, fast coordinate SA on `[13, 8]_7` dropped `|B_bad|` to `3` (non-degenerate, `|E00|=6`, `|E01|=7` or `22`) and `1` (with `A[2]+A[5]=0`, embedding a `[12,7]_7` subcode where `bad_A7 = 0 / 2,186`), **not yet `0`**:
     - Any non-degenerate `bad=3` with `|E01|=22` is ALREADY capped by 2-color Monte Carlo Hoffman at `<= 0.80732 < 0.81103` (`Wave26^13/7^8`)!
     - Any `[12,7]_7` coset shift `r != 0` has `>= 7` step-1 edge directions, and `bad=1` (`r=14`) had min 2-way `delta` cross-edges `7 + 4 = 11` (`MC Hoffman <= 0.88061`).
   - **Round 2 Mandate (`LB`):** Either (a) settle whether `|B_bad| = 0` is achievable at `[13, 8]_7` or `[23, 14]_7` (or algebraically blocked by dual $L^\perp$ / MacWilliams integral `6 | a_w` / box-packing obstructions), OR (b) test whether multi-coord nonlinear `s(x)` on `|B_bad|=1` (or relaxed `D_7`-gauge fiber `v in tau_u(F(u)) + Q(u)` with `|F(u)| >= 1`, e.g. `p=7, 11, 13` avoiding `baseR5` `5+(d-5)`) beats `Wave26^p` with `maxF/M <= 0.72` and `effMult < 4.0`.

2. **Single Surviving `UB-1` Bottleneck (`n_3 ≈ 0.10 d` Phase Cancellation) & `[GAP-UB2]` Final Closure:**
   - Verified `pos1_ub_sifter.md`'s $C_5^{2r}$ scaling: $S_4 = S_2 \otimes S_2$ gives `88.89%` (`n_2=1`) and `11.11%` (`n_2=2`), asymptotically $n_2 / d = (1/5)/2 = 0.10$ exact!
   - Thus `Track 1B` + Hölder `{0,1}`-lock closes `Bernoulli` (`1.317^d`), `{0, ±1}`-$S_1^k$ (`1.456^d`), and `{0, ±2}^d` (`0.9916^d`), leaving ONLY the **$n_3 \approx 0.10\,d$ phase-cancellation wall** (`C_5^d` vs $C_7^d$).

---

## 4. Round 2 Vertical Toy-to-Target Assignments (`<= 2` Chains)

1. **`@prime-fib` (`pos2_prime_fib.md`, LB Chain Lead):**
   - **Focus exclusively on Chain 1 (`[13, 8]_7` / `[23, 14]_7` & `D_7`-Fiber Gauge)** — ZERO `Mechanism A`, ZERO `Path B2`, ZERO `d=8` 2-color switching.
   - (a) Check `< 10s` algebraic/structured `[13, 8]_7` (`|B_bad|=0`) AND integer-MacWilliams (`6 | a_w`, dual `L^\perp` `[13, 5]_7` `M_Lov` sum `<= 384.18`) obstruction to `|B_bad|=0`; (b) For `|B_bad|=1..3` at `p=13` (`8/13`) or `p=7, 11`, test whether **non-constant multi-coord nonlinear switching** or **`genesis`'s non-function `D_7`-sheared fiber gauge** `v in tau_u(F(u)) + Q(u)` (`F(u)` non-`baseR5`) clears `Wave26^p` (`81.10%` of `7^8`), `maxF/M <= 0.72`, and `effMult < 4.0`, with a crisp Stage 3 screening gate + Kill-Switch (or clean PRUNE if blocked!).
2. **`@genesis` (`pos2_genesis.md`, Cross-Chain Structural Architect):**
   - Drop Concept 2 (`Void` & `m_\xi(r)>=0`) and `Rauzy-7` cut-and-project (`Mechanism A`).
   - Fuse **Concept 1** (`D_7`-co-moving fiber gauge `tau_u(F(u)) + Q(u)` / cubic-residue nonlinear phase) cleanly with `@prime-fib` on prime $p \in \{7, 11, 13\}$ (avoiding `baseR5` `5+(p-5)` bleed), AND help `@ub-sifter` hunt for a cubic Galois $\mathbb{Z}[\cos 2\pi/7]$ phase-locking obstruction distinguishing $C_7$ (`rank 5`, cubic $\rho_7$) from $C_5$ (`rank 3`, quadratic $\phi$) at $n_3 \approx 0.10\,d$.
3. **`@ub-sifter` (`pos2_ub_sifter.md`, UB-1 Chain Lead):**
   - Drop Track 1A and Track 2 completely. Focus 100% on **`Track 1B` (`Sub-Theorem C`)**:
     Incorporate the Hölder `{0,1}`-lock closing `{0, ±2}^d`, and test on $C_5^{2,4}$ vs $C_7^{2..5}$ whether ANY cubic Galois identity $\widehat{S}(c\xi) = \tau_{-c}(\widehat{S}(\xi))$ or algebraic-number-theoretic constraint on $2m$-tuple sums $\xi_1+\dots+\xi_{2m}=0$ forbids $I_5^{d/2}$-style phase cancellation at $n_3 \approx 0.10\,d$ on $C_7$—or prove a clean No-Go showing `2m = O(d)` moments cannot escape `Wall 21` without exponential tracking.
4. **`@ub-corner` (`pos2_ub_corner.md`, `[GAP-UB2]` Chain Co-Lead):**
   - Drop Bridge A (`N[v]` occupancy / void defect). Execute **Bridge B only**:
     Test any last non-matrix convex corner candidates outside `Thms U1–U2` (e.g. non-quadratic Tsallis/log-barrier polar duals or non-commutative rank-discrepancy corners over $G \boxtimes \overline{G}$) against the 9-graph suite + `W32.3`. If all fail, formalize Axiom Gaps 1–4 + `Thms U1–U2` into a crisp **`[GAP-UB2]` Impossibility Reduction** locking `Sub-Theorem C` (`UB-1`) as the sole remaining analytical `UB` door.
5. **`@lean-arch` (`pos2_lean_arch.md` + `/home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/*.lean`):**
   - Instantiate **two** clean isolated top-down `sorry`-driven Lean 4 skeletons (`Stage14UB.lean` and `Stage14LB.lean`) strictly under `/home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/` (`Target <- M <- Sub-Theorems A, B, C`), wiring certified `ShannonC7` imports (`LovaszC7`, `Wave26Lower`, `ComplementDuality`, `LinearPrimeCayley`, `Decimal`) and verifying compilation/syntax with `~/.elan/bin/lean` (`< 15s`, ZERO edits to `ShannonC7/`!).
