# Stage 15 Synthesis & Execution Plan — Non-$O(d)$-Moment `UB-1`, Class-6 `[GAP-UB2]`, Nonlinear `LB`, & Asymptotic Limits (`Wall 28` + Lean 4 Skeletons)

**Chair / Execution Architect:** `@driver15`  
**Specialists Integrated:** `@ub-global`, `@ub-class6`, `@lb-nonlin`, `@lb-asymp`, `@lean-formal`  
**Seminar & Prototype Artifacts:**
- Round 1 & Red-Team: [`pos1_ub_global.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos1_ub_global.md), [`pos1_ub_class6.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos1_ub_class6.md), [`pos1_lb_nonlin.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos1_lb_nonlin.md), [`pos1_lb_asymp.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos1_lb_asymp.md), [`pos1_lean_formal.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos1_lean_formal.md), [`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/redteam_round1.md)
- Round 2 Convergence: [`pos2_ub_global.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos2_ub_global.md), [`pos2_ub_class6.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos2_ub_class6.md), [`pos2_lb_nonlin.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos2_lb_nonlin.md), [`pos2_lb_asymp.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos2_lb_asymp.md), [`pos2_lean_formal.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos2_lean_formal.md)
- Kernel-Verified Lean 4 Skeletons: [`Stage15UB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15UB.lean) (`1,209` lines), [`Stage15LB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15LB.lean) (`730` lines)

**Certified Read-Only Ground Truth (`git status -s` Clean Across All Read-Only Paths):**
- `3.258840066218353 <= Theta(C_7) <= lovaszThetaC7 = 7*cos(pi/7)/(1+cos(pi/7)) < 3.317667207395` ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean))
- Complement: `2.036699207167477 <= Theta(C_7^c) <= 2.109916264` ([`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean)); `Theta(C_7 ⊠ C_7^c) = 7` ([`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean)); `W32.3` ([`ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean))

---

## Executive Verdict

Across two adversarial rounds (`<= 15s` CPU verification probes, exact `int64` / CP-SAT / FFT audits, `gen9`/`gen11` anti-duplication checks, and kernel-checked Lean 4 skeletons), **all 4 Stage 15 frontiers converged cleanly with ZERO surviving Stage 3 GPU/CPU search runs warranted**:

1. **Mathematical Closure (`Candidate Wall 28` = `Walls 28A–28D`):**
   - **`ub-global` (`Wall 28A`):** Exact pointwise deconvolution $B_d^{-1} S \ge 0$ (`\Lambda_1(S)=0`), exponential MGF (`\mathcal{M}_{\mathrm{exp}}=1`), and $\mathbb{F}_7^d$-torsion cleanly eliminate `S_3^{\otimes(d/3)}`, `Theta_Z`, `Bernoulli`, and `Wall 3` $\mathbb{Z}_{7^d}$—yet **every** hypercontractive ($T_\rho$), Log-Sobolev ($C_{\mathrm{LS}}(K_7)$), cross-KL, Wiener/BH, Boolean KKL/additive-energy, entropic Ruzsa/PFR, Gowers-$U^3$, and 7-line operator collapses against $\{\sigma_{\mathrm{flat}}, \mathrm{Bernoulli}, S_3^{\otimes(d/3)}, p=(0.70,0.10,0.10,0.10)+\{\pm 3\}^d\}$.
   - **`ub-class6` (`Wall 28B`):** **Theorem A1** (`vertex_transitive_nussbaum_collapse`) and **Theorem B3** (`cstar_gns_projection_le_lovaszTheta`) formally seal all monotone Nussbaum cone operators and all $C^*$/free-probability projection norms, while explicit 12-graph + tensor suite checks kill $(p,q)$-means, clique-$\ell_p$ duals, Kubo–Ando means, `ReLU(M_lov)`, hyperbolic $(2,3,7)$ reps, interactive protocols, Stanley–Reisner/Tropical-Plücker/Gondran–Minoux ideals, and Gibbs/entropy-minimax corners.
   - **`lb-nonlin` (`Wall 28C`):** $\mathbb{Z}_{49}$/`GR(49,r)` Gray-map codes (`L1`), full-domain and partial-domain/punctured phase codes $(u, Au+Q(u))$ and non-singleton `FiberPhaseCode` (`L2`), and `PSL(2,7)`/`SL(2,7)`/cubic-residue gluings (`L3`) collapse across $d=6..18$ via exact group non-isomorphism + Gray Parseval conservation (`441`), **Theorem L2-A** ($Q_2(4\delta)-Q_2(3\delta)=0$), derivative rigidity (`effMult = 4.31..4.56 > 4.0`), and `Catch D` cross-fiber Parseval blowup.
   - **`lb-asymp` (`Wall 28D`):** Continuous $\mathbb{T}_7^d$ Klartag/CJMS ($\le O(d\ln d)1.75^d$), discrete Lovász-umbrella rounding/nibble ($\le O(d)2.3333^d$, **Thm A1-1** & **Thm A1-2**), catalytic $C_7\boxtimes C_7^c$ bounds (**A2**: $3^d \alpha(G\boxtimes (C_7^c)^d)\le 7^d\alpha(G)$), random/1RSB thresholds (`7/4`, `7/3`, frozen glass `d=4..7`), and `d\in [7,23]` linear-dual searches (`Gate ASYMP-1` Part B vetoed: `96/96` cyclic & `5/5` constacyclic `[18,11]_7`, `31` AG/GRS `[18,11]_7`, `F343` GRS `[23,14]_7`, `W26^{18}/7^{11}=0.8691 > 6/7`) all close cleanly.
2. **Lean 4 Skeletons (`0` `ShannonC7/` Edits):** Both [`Stage15UB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15UB.lean) (`3.747 s`) and [`Stage15LB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15LB.lean) (`8.756 s`) compile with `exit 0`, isolating exact single-statement `sorry` gates (`C1'`, `C2'`, `C_nonlin`, `C_asymp`).
3. **Stage 3 Run-List:** **`0` heavy compute runs scheduled (`ALL Stage 3 Compute REMAINS PARKED`).** $\Theta(C_7) = \vartheta(C_7)$ remains completely barrier-consistent across **Walls 1–28**.

---

## (a) Exact Mathematical Formulations Across All 4 Frontiers (`Walls 27 -> 28`)

### Frontier 1: Non-$O(d)$-Moment `Sub-Theorem C1'` (`ub-global` -> `Wall 28A`)

#### Exact Operators & Adversary Separations
For $n \in \{5, 7\}$, $Q = \{0,1\}^d \subset \mathbb{F}_n^d$, box convolution $(B_d \sigma)(x) = \sum_{q \in Q} \sigma(x-q) = S(x)$, $\alpha = M/n^d$, $\delta = 2^d \alpha$, $\tilde{\sigma} = \alpha^{-1}\sigma$, $\tilde{S} = \delta^{-1}S$:
- **Exact Global Inverse (`0 sorry` in `Stage15UB.lean`):**
  $$(B_d^{-1} S)(x) = 2^{-d} \sum_{k \in \{0,\dots,n-1\}^d} (-1)^{\sum_{i=1}^d k_i} S(x - k), \qquad \|B_1^{-1}\|_{1\to 1} = \frac{n}{2} = \begin{cases} 2.5 & (n=5), \\ 3.5 & (n=7). \end{cases}$$
- **Non-$O(d)$-Moment Separators & What They Kill:**
  1. **Pointwise $\sigma \ge 0$ (`\Lambda_1(S) = 0`, $\|\widehat{\sigma}\|_\infty \le M$):** $\Lambda_1(S) := \frac{\|B_d^{-1} S\|_1}{2^{-d}\|S\|_1} - 1 = 0$ iff $B_d^{-1} S \ge 0$. **Kills** $S_3^{\otimes(d/3)}$ (`S_3 = 1_{x+2y+3z != 0}`, `M_3 = 36.75`, `Lambda_1 = 2.0000` at $d=3$, `1.44225^d - 1` asymp, `invBoxMap 3 s3Box (0,2,0) = -3/4`, `||\hat{\sigma}||_\infty / M = 4/3`) and $\Theta_{\mathbb{Z}}$ (`Lambda_1 = 6.5294, 23.4138`, `||\hat{\sigma}||_\infty / M = 3.3271, 15.1501` at $d=3,4$ via `C_5^4 = 29`).
  2. **Exponential Box-MGF & Entropy Gap:** $\mathcal{M}_{\mathrm{exp}}(S, t) := \frac{\mathbb{E}[e^{t S}]}{1 + \delta(e^t - 1)} = 1$ at $t = 2d\ln(n/(2c))$ (`t = 0.5350..0.8926` verified at $d=4,5$) and $H(U+Z)-H(U) = d\ln 2$ **kill** `Bernoulli((vartheta/7)^d)` (`MGF_exp = 1.1313` at $d=5$ / `1.1098` ratio at $\vartheta$, blowing up as $\exp(1.055^d)/1.055^d \to \infty$; `H(U+Z)-H(U) = 0.6057 d`).
  3. **$\mathbb{F}_7^d$ 7-Torsion vs `Wall 3` $\mathbb{Z}_{7^d}$:** $Q=\{0,1\}^d \subset \mathbb{F}_7^d$ satisfies $|Q-Q|=3^d$, $d_R(Z,Z)/d = \frac{1}{2}\ln 2 = 0.34657$, and $6Q = \mathbb{F}_7^d$, cleanly separating $\{0,1\}^d \subset \mathbb{F}_7^d$ from `Wall 3`'s prefix $Q' = \{0..2^d-1\} \subset \mathbb{Z}_{7^d}$ ($d_R(Z',Z')/d \to 0$).

#### Why ALL Non-$O(d)$-Moment Family 1 & Family 2 Relaxations Collapsed (`Wall 28A`)
- **Family 1a (Hypercontractivity $T_\rho$, $K_7$ Log-Sobolev, Cross-KL, Wiener/BH):** Exact $K_n$ constants $C_{\mathrm{LS}}(K_7) = \frac{7\ln 6}{5} = 2.508463$ ($2.310491$ on $K_5$), $\rho_{\max}(7, 1.5, 2) = 0.64992$ ($0.67157$ on $K_5$). On $C_7^{1..5}$, $D_{\mathrm{KL}}(T_{0.65}\tilde{S}\,\|\,1)/d$ decays `0.0452 -> 0.00167` (`< C_5^4`'s `0.01463`), $D_{\mathrm{KL}}(\mu\,\|\,T_\rho\nu)/d$ (`0.7596` at $\rho=0.5$) matches $C_5^{2,4}$ (`0.7744`), and $\mathbb{E}[f_{\mathrm{Lov}}\mid S=0] \to 1$ (`0.6137 -> 0.9675`). Against $p = (0.70, 0.10, 0.10, 0.10)$ (`n_3/d=0.10`, $w = 0.30\,d \gg w_{\mathrm{crit}} = 0.02675\,d$), hypercontractivity holds with slack for **all** $p \in (1,2)$ (`0.81461 <= 1.03631` at $p=1.5$).
- **Family 1b (Round 2 Real-Space Non-Convex $(\sigma\in\{0,1\}, S\in\{0,1\}, \Delta_{\mathrm{Lov}}=0)$):** Boolean KKL/Friedgut ratio `KKL_sig` (`1.4069 -> 0.9124` on $C_7^{1..5}$) matches `Bern5` (`0.9208`); $\mathbb{F}_7^d$ additive energy $E(S,S)/\mathrm{DC}_S = 1.001574$ matches `Bern5` (`1.001520`) while $E(\sigma,\sigma)/M^2$ (`49.553` on $C_7^5$) is bracketed by `Bern5` (`10.951`) and $I_5^{d/2}$ (`M`); and $\mathcal{Z}_7^d$ share (`Z_sig%: 84.15% -> 94.01%`, `Z_S%: 33.33% -> 72.48%`) approaches `100%` (`1 - O(0.9479^d)`). Distributing the remaining $(2.109916^d - 1.599018^d)$ of $\tilde{\sigma}$-AC energy into $\{\pm 3\}^d$ (`3.153119^d` total modes, $\Delta_{\mathrm{Lov}}=0$) gives $\bar{w}_\sigma/d \approx 0.857$, asymptotic `KKL_sig = 0.87123 <= 1`, and $p=1.5 \to 2$ values `1.23472, 1.00811 <= 1.64504 = (7/\vartheta)^{2/3}`.
- **Family 2 ($\mathbb{F}_7^d$-Torsion Ruzsa/PFR, 1D EPI, Gowers $U^3$, 7-Line Projections):** `Bernoulli` matches $H(U+kZ)$ ($k=1..6$) up to $O(0.9479^d)$; Ruzsa triangle saturates at $3.5^d$; 1D $\mathbb{F}_7$ Mrs. Gerber hits `1.90254 < ln 7` (`6`-step `1.93052`); $C_7^5$ has extensive doubling $d_R(U,U)/d = 0.49214$ (blocking PFR); $GL(d,\mathbb{F}_7)$-invariant $U^3(S)$, $\mathcal{T}_7(S)$ equate $S_3$ to $C_7^1 \times \mathbb{F}_7^2$ (`1.291e-4`, `0.12245`); $\max \sum_{k=0}^6 S(x+k\mathbf{1}) = 7$ saturates on $C_7^{2..5}$; and $U^3(\sigma) \in \mathrm{Las}_4$ decays `0.4074 -> 0.0019`.
- **Single Isolated Open Analytical Question (`Sub-Theorem C1'`):** Only an inequality using **both** pointwise $(\sigma \ge 0, S \in \{0,1\})$ **and** an exponential-order structural coupling separating $p=(0.70,0.10,0.10,0.10)+\{\pm 3\}^d$ from $C_5^d$ remains open (`0` Stage 3 compute).

---

### Frontier 2: Class-6 `[GAP-UB2]` Corners & Exotic Extensions (`ub-class6` -> `Wall 28B`)

All Candidate A, Candidate B, and Round-2 Exotic Corners E1–E2 failed the certified 12-graph + tensor suite (`K_1, K_2, E_2, C_5, C_7, C_7^c, C_7 \boxtimes C_7^c, W(3,3), S_{27}, C_5^2, C_5^3, C_7^2`) + `W32.3`:

| Branch | Exact Formulation & Tested Mechanisms | Exact Collapse / Counterexample | Seal / Disposition |
|---|---|---|---|
| **6A-0 (Thm A1)** | Any $\mathrm{Aut}(G)$-equivariant, deg-1 homog., coordinatewise order-preserving $T_G: \mathbb{R}_{\ge 0}^V \to \mathbb{R}_{\ge 0}^V$ | **$r(T_G) = (T_G(\mathbf{1}_V))_{v_0}$** on all vertex-transitive $G$ (`Stage15UB.lean` `0 sorry`) | **PROVED (`Wall 28B`)** |
| **6A-1..4** | 1-hop & 2-hop `(p,q)`-power-means (`Dist2PM`); Clique-$\ell_p$ $\sqrt{\bar\chi_f \alpha}$; Birkhoff/Kubo–Ando $X\#Y$; Signed `ReLU(M_lov)` / `Abs`; Asymmetric PF | 1-hop breaks $E_2$ (`c < 2^q-1`); `Dist2PM` fails $W(3,3)$ (`6.2187 < 7`) & $C_7^2$ (`8.4490 < 10`); $\sqrt{\bar\chi_f \alpha}$ breaks submult on $C_5^2$ (`5.5902 > 5`), $C_7^2$ (`11.068 > 10.5`); Kubo–Ando averages to circulants (Class 1/5); `ReLU(M_lov)` hits `4.5 > 3` on $S_{27}$ & `c=-0.45` fails $C_5^2$ (`4.8899 < 5`, `> 2.207^2`); Kingman log-convexity | **KILLED (`Wall 28B`)** |
| **6B-1..2** | Classical deterministic/LV protocols on $D_G$; Hyperbolic `(2,3,7)` reps ($\mathcal{H}$, $\mathbb{H}^d$, $dS^2$ at $\tanh^2 r = \cos(2\pi/7)$) | 1-leaf rectangles are cliques ($\ge \bar\chi_f = 3.5$, Class 3); unitary -> Class 1; $\mathbb{H}^d \ge 1$; $dS^2$ produces Lovász's Galois conjugate `G_hyp` (`[-11.59179, 0^4, 9.29590^2]`), losing Lorentz signature under $\otimes$ -> Class 1 | **KILLED (`Wall 28B`)** |
| **6B-3 (Thm B3)** | Universal $C^*$-algebra / $II_1$-factor projections ($P_u P_v = 0$ on $E$); free projections; Coxeter $W_{\overline{G}}$; Brown radius | **$\|\sum_v P_v\|_{\mathcal{A}} \le \vartheta(G)$** via GNS (`Stage15UB.lean` `0 sorry`) -> blocked by `W32.3`; Kesten–McKay `< k` on $E_k$; Coxeter `2 > 1` on $K_2$; Brown `1.634 < 2` ($C_5$) | **PROVED / KILLED (`Wall 28B`)** |
| **Exotic E1** | Stanley–Reisner/Boolean ideals; Tropical Barvinok; Kapranov $\mathrm{trop}(\mathrm{Gr})$; Tropical Gondran–Minoux (`GM`) | SR/NS fail $C_5^2$/$E_2$/$\sqrt{5}$ irrationality; Barvinok $\ge \bar\chi \ge 3.5$; Kapranov lifts to `minrk >= 3.5`; principal `GM === alpha(G)` (`id`, `(u v)` on edges); general `GM in Z` (`1,1,2,3,5,3`) fails $\sqrt{5}$ | **KILLED (`Wall 28B`)** |
| **Exotic E2** | Gibbs/Log-Sum-Exp $\inf_M \sup_p \exp(\beta(p^T M p - 1) + H(p))$; Dual entropy $(p^T W p)^{\gamma-1} e^{\gamma H(p)}$; Bilinear $\sup_{p,q\ge 0} p^T B q$ | $c \to -\infty$ collapses to $\alpha(G)$; bounded $M$ fails $K_2 = 1$ ($\forall \beta, \gamma > 0$) via $H'(0^+) = +\infty$ (`1.21306..1.00034 > 1`); $\gamma < 0$ gives $E_2 = 1 < 2$; bilinear collapses to $\alpha$ or `ConicSubmultCollapse` | **KILLED (`Wall 28B`)** |

---

### Frontier 3: Nonlinear Algebraic Codes `L1–L3` (`lb-nonlin` -> `Wall 28C`)

All three nonlinear families (`L1–L3`) and both Round-2 non-polynomial/multi-fiber extensions collapsed across $d=6..18$:

- **Family L1 ($\mathbb{Z}_{49}$ / $\mathrm{GR}(49,r)$ Gray Maps):**
  - **Thm L1-A (`0 sorry` in `Stage15LB.lean`):** $\mathbb{Z}_{49}$ has a unique order-7 subgroup ($7\mathbb{Z}_{49}$, card `7`) vs `8` in $\mathbb{F}_7^2$ (`49` elements), and **every** bijection $\Phi : \mathbb{Z}_{49} \to \mathbb{F}_7^2$ obeys exact Parseval conservation $\sum_{x,\delta} \mathbf{1}_{\Phi(x+\delta)-\Phi(x)\in\{0,\pm 1\}^2} = 441$ (mean `9/49 = 0.183673`, `max univ_safe = 38/48 < 40/48`; $7$-safe slope maps drop `univ_safe` to `26–34/48`, yielding `<= 25/150` at $d=6$, `<= 1/25` at $d=8$).
  - **Thm L1-B/C:** Every $\mathbb{Z}_{49}$-submodule has size $7^k \notin (\text{Wave26}^d, \vartheta^d)$ for all even $d \le 16$ (entering at $d=18, 7^{11}$ where $\mathbb{E}[|B_{\mathrm{bad}}|] = 235.22$); $d=6$ Kerdock cosets saturate at `11 * 49 = 539 << 1,109` (`effMult = 4.46..4.54`); $\mathrm{GR}(49,2)$ ($X^2 + 34X + 31 \equiv 0 \pmod{49}$) yields `3/40` (`d=6`) and `0/40` (`d=8`).
- **Family L2 (`PhaseCode` $(u, Au + Q(u))$ & `FiberPhaseCode`):**
  - **Thm L2-A (`0 sorry` in `Stage15LB.lean`):** For ANY even map $Q(-u) = Q(u)$ on full $U = \mathbb{F}_7^m$ (all homogeneous quadratics $Q_2$), setting $u_1 = 3\delta, u_2 = 4\delta = -u_1$ forces $Q(4\delta) - Q(3\delta) = 0$, leaving $A\delta$ completely unrepaired (`|B_bad(A)| = 0` forced!).
  - **Thm L2-B/C/D:** Any $\deg Q \ge 2$ shears $\ge 2/3$ of $\{0,\pm 1\}^m$, locking Parseval degree at $(3^m-1)(3/7)^r$ (`d=6: MIS <= 450`, `d=7: <= 1,397`, `d=8: <= 3,612`, `effMult = 4.45..4.56`); `Catch D` kills $r \ge m$ NL cosets (`0/2` at $d=8$); `Gate LB-1` `idx4` & `idx26` both split as `[10,6]_7 + [3,2]_7` (`idx4` exact 343-state CP-SAT `<= 34/49` single, `<= 36/49` multi-fiber `< 40/49`; cubic pair `(P_1, P_2)` & `Q(u_0, u_4)` jump collisions `49 -> 1,211`).
  - **Round 2 Closures:** Partial-domain punctured non-polynomial `s(u)` on non-block bases (`min|E(s)| = 8..28`, `zero_cos = 0`) locks greedy at `695` (`d=6`, `K=3` CP-SAT `1,029`), `2,032` (`d=7`), `6,014` (`d=8`, `K=2` FFT Hoffman `12,914`) with `effMult = 4.31..4.46 > 4.0`. Non-singleton `FiberPhaseCode` (`<= 3.5^m \alpha(C_7^r)`) hits `Catch D` cross-fiber blowup (`715` at `d=6`, `2,079` at `d=7`, `6,182` at `d=8`, `effMult = 4.36..4.48 > 4.0`).
- **Family L3 (`PSL(2,7)` / `SL(2,7)` / Cubic-Residue / Fano `PG(2,2)`):** `SL(2,7) \subset C_7^4` (`mean_deg = 10.83, MIS = 61 < 108`), `SL(2,7)^2 \subset C_7^8` (`mean_deg = 139.03`, Caro–Wei `806.2`), `PSL(2,7) \to C_7^6` (`MIS <= 100/168`), cocycles, $2x^3\bmod 7$, and Fano trilinear forms match white-noise degree (`15.85..17.85` at `d=6`, `44.29..48.48` at `d=7`, `effMult = 4.47..4.51`).

---

### Frontier 4: Asymptotic $d \to \infty$ LB & $\Theta(C_7) = \vartheta(C_7)$ (`lb-asymp` -> `Wall 28D`)

- **A1 (Continuous $\mathbb{T}_7^d$ & Lovász-Umbrella Rounding / Nibble):**
  - Open-2 cube packing in $\mathbb{T}_7^d$ pays difference-body volume $4^d$, capping Minkowski–Hlawka and Klartag/CJMS $\Delta = \Theta(d\ln d)2^{-d}$ at $\Theta(d\ln d)(7/4)^d = \Theta(d\ln d)\cdot 1.75^d$ (vs `Wave26` $3.25884^d$).
  - Discrete Gaussian rounding (`1.5275^d`), 1D `G_3D` (`1.7479^d`), 1-stage alteration / KMS / `G_5D`, and multi-stage Frankl–Rödl nibble / random greedy all cap at $O(d)(7/3)^d = O(d)\cdot 2.3333^d$; potential/min-overlap greedy locks onto `{0,2,4}^d` (`3.0000^d`).
  - **Thm A1-1 (`K_{2^d}` Bulk-Cov No-Go):** Stationarity on $K_{2^d}$ forces bulk clique edges ($h \approx d/2$) to obey $\bar{C}(h) \ge -2 e^{-0.36 d}$.
  - **Thm A1-2 (Corridor Degree-Cancellation):** Any corridor $X$ ($|X|=c^d$) with typical edge weight $\beta = h_{\mathrm{typ}}/d$ obeys $\alpha_{\mathrm{nibble}}(G_X) \le O(d)\big(\vartheta / (2\cos\frac{\pi}{7})^\beta\big)^d$ (`2.2405^d` at $\beta=2/3$, `2.4715^d` at $\beta=1/2$, requiring $\beta \le 0.030382$).
- **A2 (Catalytic $C_7 \boxtimes C_7^c$ Ceiling & `hetGao` Freezing):**
  - **Exact Catalytic Ceiling (`0 sorry` in `Stage15LB.lean`):** 7-fold cyclic triangle double-counting proves $3^d \alpha(G \boxtimes (C_7^c)^d) \le 7^d \alpha(G)$, capping `C_7 ⊠ C_7^c` extraction at $7^d/3^d$ ($\alpha(C_7^d) \ge 3^d$; $o(d)$ catalysts give $\le e^{o(d)}$), while $\Theta(G\boxtimes H) \ge \Theta(G)\Theta(H)$ runs against lower bounds.
  - **`d=4..7` Cavity Freezing & `hetGao` Tree (`d=5 -> 340`):** Certified seeds show `mean_k_out = 3.768, 5.402, 6.928, 9.828` and `k==1` fractions `0.262%, 0.043%, 0.532%, 0.154%`; `hetGao` tree freezes bulk `k==1` as $\le (374/16807)^{d/5} \approx 0.467^d$ while `NonPerronBarrier` forces $\sum_{\mathcal{A}_d} P(\xi)\Phi(\xi) \sim 1.018^d$.
- **A3 (1RSB / Cavity Lock & Linear-Dual Window Closure):**
  - Random $3^d$-Bethe, Kikuchi, random linear, and random quadratic thresholds all lock at `7/3 = 2.3333^d` (factor $K_{2^d}$ Bethe at `7/4 = 1.75^d`), with collisions scaling as $(3c/7)^d \in [1.3966^d, 1.4219^d]$.
  - **Exact Poisson Dual-Slice Equation:** For any linear $L \le \mathbb{F}_7^d$ ($|L|=c^d$), $\sum_{\xi \in L^\perp \setminus \{0\}} \Phi(\xi) = (\vartheta/c)^d(1 + E_{\mathrm{Lov}}(L)) - 1$ ($\Phi_1 = [1, 0.801938, 0.356896, 0]$).
  - **Closure of `Gate ASYMP-1` (`d=7..23` Linear-Dual Windows):**
    - `d in {7..12, 14..17, 19..22}`: ZERO integers $k$ have $7^{k/d} \in (\text{Wave26}, \vartheta)$.
    - `(13, 8)`: Closed by `Gate LB-1` (`11.8B` GPU), `gen11`, and `x^{13}-\lambda` (`[1,12]`).
    - `(18, 11)` (`budget = 0.199257`, `E_bad = 235.22`): Exhausted across **96/96 cyclic** (`min = 0.618445`), **5/5 constacyclic** (no dim-11 factors), **31 AG/GRS** (`Klein49`, `Herm49`, `Ell49`, `F343`, `F49_GRS` best `0.981105`, `4.92x` over budget), plus `gen9` `78k`-row SA (`0.550608`, `177` high-wt bad pairs, greedy `|B_bad|` descent doubles `E_Lov` `0.293 -> 0.605`), `gen11` $\mathbb{Z}_9$ (`0/344`) & $\mathbb{Z}_3$ SA (`0.640731`), and `W26^{18}/7^{11} = 0.869073 > 6/7` (`no bad>=1 switching`).
    - `(23, 14)` (`budget = 0.40529`, `E_bad = 1,166.48`): `x^{23}-\lambda` (`[1,22]`) impossible; `F343` GRS `5.76M`-vector slice gives `1.2288..1.4582` (`3.0x–3.6x` over budget).

---

### Summary Table: Candidate Wall 28 (`28A–28D` — Post-Stage-15 Registry Extension)

| Candidate Sub-Wall | Scope Permanently Closed | Key Witnesses / Exact Proofs |
|---|---|---|
| **Wall 28A (`ub-global`)** | Non-$O(d)$-moment hypercontractive ($T_\rho$), $K_7$ Log-Sobolev, cross-KL, Wiener/BH, Boolean KKL/Friedgut, $\mathbb{F}_7^d$ additive energy, dual $\mathcal{Z}_7^d$ ratio, $\mathbb{F}_7^d$ entropic Ruzsa/PFR/1D EPI, Gowers $U^3$, & 7-line projections | $\Lambda_1(S)=0$ & $\mathcal{M}_{\mathrm{exp}}=1$ kill $S_3, \Theta_{\mathbb{Z}}, \mathrm{Bernoulli}$, yet $\{\sigma_{\mathrm{flat}}, \mathrm{Bernoulli}, S_3, p=(0.7,0.1,0.1,0.1)+\{\pm 3\}^d\}$ (`3.1531^d` modes, `0.8146<=1.0363`, `KKL=0.8712`, $\Delta_{\mathrm{Lov}}=0$) defeat every tested operator |
| **Wall 28B (`ub-class6`)** | Monotone vertex-transitive Nussbaum PF (`Thm A1`), $(p,q)$-means, clique-$\ell_p$, Kubo–Ando, ReLU/Abs, Kingman PF, interactive protocols, $(2,3,7)$ hyperbolic reps, universal $C^*$/free-prob (`Thm B3`), SR/Kapranov/GM ideals (`E1`), Gibbs/entropy minimax (`E2`) | **Thm A1** (`Stage15UB.lean`), **Thm B3** (`Stage15UB.lean`), `Dist2PM` fails $W(3,3)$ (`6.2187<7`) & $C_7^2$ (`8.449<10`), `ReLU` hits `4.5>3` on $S_{27}$, `G_hyp` `[-11.59,0^4,9.30^2]`, principal `GM===alpha`, Gibbs $K_2>1$ via $H'(0^+)=+\infty$ |
| **Wall 28C (`lb-nonlin`)** | `L1`: $\mathbb{Z}_{49}$/`GR(49,r)` Gray codes; `L2`: full/partial-domain $(u, Au+Q(u))$, punctured `s(u)`, & non-singleton `FiberPhaseCode`; `L3`: `PSL(2,7)`/`SL(2,7)`/cubic-residue/Fano `PG(2,2)` | **Thm L1-A** (`441=49*9`, `max univ_safe=38/48`, `7^k` misses $d\le 16$), **Thm L2-A** (`Q_2(4\delta)-Q_2(3\delta)=0`), derivative rigidity & `Catch D` (`effMult = 4.31..4.56 > 4.0`), `idx4` CP-SAT `<= 36/49`, `SL(2,7)` `mean_deg = 10.83` (`MIS=61`) |
| **Wall 28D (`lb-asymp`)** | Continuous $\mathbb{T}_7^d$ Klartag/CJMS; Lovász-umbrella rounding/nibble; $C_7\boxtimes C_7^c$ catalytic bounds; random/Bethe/Kikuchi/1RSB ensembles; `[18,11]_7` & `[23,14]_7` cyclic/constacyclic/AG/GRS dual-slice screens | Klartag `O(d ln d) 1.75^d`; **Thm A1-1/2** (`<= O(d) 2.4715^d`); `3^d alpha(G ⊠ C_7^{c d}) <= 7^d alpha(G)`; `96/96` cyclic `[18,11]_7 >= 0.6184`, `31` AG/GRS `>= 0.9811`, `F343` `[23,14]_7 >= 1.2288`, `W26^{18}/7^{11}=0.8691 > 6/7` |

---

## (b) Lean 4 Top-Down Skeleton Verification (`Stage15UB.lean` & `Stage15LB.lean`)

Verified directly via `cd /home/callard/shannon && time ~/.elan/bin/lake env ~/.elan/bin/lean ...` with `git status -s` confirming **zero modifications** to `ShannonC7/`, `research/02_discovery_stages/stage10..14/`, `CORE_THEORY_MAP.md`, `DEAD_ENDS_REGISTRY.md`, and `HANDOFF.md`:

| Isolated File | Kernel Compile | `sorry` Count & Exact Locations | Zero-`sorry` Infrastructure Proven |
|---|---|---|---|
| [`Stage15UB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15UB.lean) (`1,209` lines) | **Pass (`3.747 s`, exit `0`)** | **2** (`L1145` `subthm_C1_prime_global_positivity`, `L1189` `subthm_C2_prime_class6_exists`) | `invBoxMap`, `invBoxMap_boxMap`, `boxMap_invBoxMap`, `invBoxMap1_l1_kernel_norm` (`7/2`), `invBoxMap_nonneg_iff_l1DeconvNorm_eq`, **Hölder `{0,1}`-Lock** (`isGlobalPositivity_iff_indepSet`), `s3_separates_momentRelaxation_from_globalPositivity` (`M_3=147/4`, `invBoxMap 3 s3Box (0,2,0) = -3/4 < 0`), full **5-Class** `[GAP-UB2]` separations (`Class 1–5`), **Thm A1** (`vertex_transitive_nussbaum_collapse`, `toValidUB2Functional`, `nonlinearity_witness_not_matrix`), **Thm B3** (`cstar_gns_projection_le_lovaszTheta`, `opProj_sum_inner_le_lovaszTheta`), `main_lemma_M_UB1_of_globalPositivity`, `target_UB_of_globalPositivity`, `target_UB_of_class6`, `target_UB_of_nussbaum` |
| [`Stage15LB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15LB.lean) (`730` lines) | **Pass (`8.756 s`, exit `0`)** | **2** (`L700` `subthm_C_nonlin_witness`, `L716` `subthm_C_asymp_limit`) | `subthm_A_lb_certified_bridges` (`Wave26Lower`, `Torus7Packing`, `circ7m`, `LinearPrimeCayley.c7_compl_linear_strict_gap`), **Mechanism A2** (`catalytic_c7_compl_ceiling`), `FiberPhaseCode`, `PhaseCode`, `GrayZ49Code`, `LinearZ49GrayCode` soundness, **Thm L2-A** (`quadratic_full_domain_no_go`, `quadForm_even`), **Thm L1-A** (`zmod49_order7_subgroup_card = 7`, `zmod7_prod_order7_card = 49`, `z49_gray_parseval_sum = 441`), `AsymptoticPackingFamily` (`lt_shannonCapacity_of_limsup_gt`), `AsymptoticTorus7Family` (`lt_shannonCapacity_of_torus_limsup_gt`), `target_LB_of_nonlin_beats_Wave26`, `target_LB_of_asymp_beats_Wave26` |

---

## (c) Directly Executable Stage 3 Run-List & Pre-Registered Kill-Switches

### Active Stage 3 Heavy GPU/CPU Search Queue: **EMPTY (`0` Runs — Compute Parked at `0` Hours)**

Following **Rule #2 (Direct-Hit Gate)**, **Rule #3 (Kill flawed ideas cheaply on the blackboard)**, and **Rule #8 (Anti-Duplication)**, **ZERO** heavy GPU/CPU search scripts are scheduled for Stage 3 execution:
- Every Stage 15 computational hypothesis (`Gate ASYMP-1` Part A `d=4..7` cavity/$\mathcal{A}_d$ diagnostics and Part B non-cyclic AG/GRS `[18,11]_7` & `[23,14]_7` screens, `L1–L3` partial-domain punctured and `FiberPhaseCode` tests, and `ub-global`/`ub-class6` suite stress-tests) was resolved definitively in `<15s` CPU during Rounds 1–2 (`Wall 28A–28D`).
- Generic `[18,11]_7` / `[23,14]_7` blind GPU dual searches and `d=20` site-level scans were explicitly **PRUNED** (`Rule #2` + `Rule #8` against `gen9`/`gen11`/`Gate LB-1` + `W26^{18}/7^{11} = 0.8691 > 6/7`).

### Mandatory Verification Command Before Final Archival / GitHub Push (`< 15s` CPU)
1. **Lean 4 & Read-Only Integrity Check (`Stage 3 CI Gate`):**
   - **Command:** `cd /home/callard/shannon && ~/.elan/bin/lake env ~/.elan/bin/lean research/02_discovery_stages/stage15/lean_proto/Stage15UB.lean && ~/.elan/bin/lake env ~/.elan/bin/lean research/02_discovery_stages/stage15/lean_proto/Stage15LB.lean && git status -s ShannonC7/ research/02_discovery_stages/stage10/ research/02_discovery_stages/stage11/ research/02_discovery_stages/stage12/ research/02_discovery_stages/stage13/ research/02_discovery_stages/stage14/ research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md DEAD_ENDS_REGISTRY.md HANDOFF.md`
   - **Runtime Cap:** `<= 15s` CPU.
   - **Pass / Kill-Switch:** Both files exit `0` with only the `4` isolated `sorry` warnings (`UB.lean:1145,1189`; `LB.lean:700,716`) and empty `git status -s` across all read-only paths.

### Pre-Registered Re-Opening Gates (Only If Future Analytical Theory Escapes `Walls 1–28`)
Any future Stage 16 compute authorization MUST first survive paper red-teaming on one of the four isolated Lean 4 `sorry` doors (`\Theta(C_7) = \vartheta(C_7)` remains barrier-consistent):
1. **`Sub-Theorem C1'` (`Stage15UB.lean:1145`):** An explicit non-$O(d)$-moment inequality strictly coupling $\sigma \ge 0$, $S = B_d \sigma \in \{0,1\}$, and $\Delta_{\mathrm{Lov}} \ge 0$ that simultaneously passes $C_5^{2,4}$ and refutes the $p=(0.70,0.10,0.10,0.10)+\{\pm 3\}^d$ (`3.1531^d` modes) spectrum at $M = \vartheta(C_7)^d$.
2. **`Sub-Theorem C2'` (`Stage15UB.lean:1189`):** An explicit non-monotone, non-$C^*$, non-matrix graph functional escaping Classes 1–5 + Wall 28B (`Thm A1`, `Thm B3`, `E1–E2`), hitting $\Phi(C_5) = \sqrt{5}$, $\Phi(C_7) < 3.317667$, and `W32.3` across all 12 benchmark + tensor graphs.
3. **`Sub-Theorem C_nonlin` (`Stage15LB.lean:700`):** An explicit non-`baseR5`, non-polynomial-quotient algebraic packing breaking `maxF/M <= 0.72` and `effMult < 4.0` simultaneously above $\text{Wave26}^d$.
4. **`Sub-Theorem C_asymp` (`Stage15LB.lean:716`):** An explicit deterministic growing-$d$ family placing $\sum_{\xi \in L_d^\perp \setminus \{0\}} \Phi(\xi) = (\vartheta/c)^d - 1$ inside $(5/7)^d$ (`c > 3.25884`, escaping `Gate LB-1`, `gen9`/`gen11`, and `Wall 28D`), or an asymptotic non-algebraic `Torus7Packing` / `AsymptoticPackingFamily` bypassing **Thm A1-1/2** (`beta <= 0.030382`).
