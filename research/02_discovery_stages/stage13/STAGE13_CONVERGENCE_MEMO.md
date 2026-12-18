# Stage 13 Convergence Memo — $\Theta(C_7)$ Interdisciplinary Blackboard Seminar

**Synthesizer / Author:** `@synthesizer` (Stage 13 Socratic Red-Team Synthesizer & Hidden-Isomorphism Broker)  
**Faculty Integrated:** `@spectrum` (`E1`), `@additive` (`E2`), `@highd` (`E3`), `@keller` (`E4`), `@symplectic` (`E5`), `@alpoge` (`E6`)  
**Session Artifacts:** [`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/redteam_round1.md), [`pos1_e1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/pos1_e1.md)–[`pos1_e6_alpoge.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/pos1_e6_alpoge.md), [`pos2_e1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/pos2_e1.md)–[`pos2_e6_alpoge.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/pos2_e6_alpoge.md)  
**Certified Ground Truth (`ShannonC7/*.lean` Unmodified):**  
- $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) \approx 3.317667207395$ ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean))  
- Complement: $2.036699207167477 \le \Theta(C_7^c) \le 2.109916264$ ([`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean)); $\Theta(C_7 \boxtimes C_7^c) = 7$; `W32.3`: $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$.  
- Discrete benchmarks: $\alpha(C_7^{\boxtimes d}) = 3, 10, 33, 108, 367, \ge 1109, \ge 3686, \ge 12127, \ge 134753, \ge 18184849857$ ($d=1..8, 10, 20$).

---

## Executive Verdict & Stage 3 Compute Posture

Following `#211`'s **Alpöge–Claude Toy-to-Target Workflow**, Stage 13 Round 2 fused all six disciplines into **two vertical Toy-to-Target chains** (`UB` and `LB`). Every quantitative centerpiece below was independently sanity-checked on CPU (`< 5s`, `<= 2` threads, `PYTHONDONTWRITEBYTECODE=1`):

1. **Vertical Chain 1 (`UB-1` + `UB-2`): `PARKED (0 Stage 3 Compute Hours)`**
   - Stage 13 proved that pure 2-adic divisibility without $\sigma \ge 0$ exceeds $\vartheta(C_7)$ ($\Theta_{\mathbb{Z}}(C_7) \ge 29^{1/4}+1 = 3.320596 > \vartheta(C_7)$), certified $\alpha^*(C_7^{\boxtimes 2}) = 10$ and $\alpha_q(C_7^{\boxtimes 3}) \le 35$, proved finite quantum cones `Q3+K8` fail `G1` already on $C_5^{\boxtimes 3}$ (`11.0060 < 11.1803`) and `W32.3` on $(C_7^c)^{\boxtimes 3}$, and pinned the exact $d = 4 \to 5, 6$ crossover (`max_{n_3 >= 1} |\widehat{B_d}|^2/2^d`: `0.7922 -> 1.5845 -> 1.1169` + `{0,\pm 1}`-sparse `n_3 <= 2` absorption `0.544707^d < 1`) blocking `UB-1` against `Bernoulli` (`0.9479^d`).
   - **Recommendation:** Execute **zero** `UB-1`/`UB-2` Stage 3 compute unless the single open `sorry` (`Sub-Theorem C (UB)`) is solved analytically on paper; $\Theta(C_7) = \vartheta(C_7)$ remains completely barrier-consistent.

2. **Vertical Chain 2 (`LB`): `ONE Tightly Gated 5-Min Screening Candidate (G310, d=10)` — Or Pause**
   - Toy `d=6, 7` CP-SAT and ILS audits proved that under `0`-edge co-packing, **rigid cosets beat shifted cosets every time** (`L7`: `71` rigid vs `0` shifted chosen; `L7 <= 0.72`: `68` rigid vs `0` shifted), because Parseval point-edge conservation inflates coset conflict rate (`6.0% -> 12.5%..95.2%`).
   - Only **`G310` ($d=10, k=3$, `343` pts/coset, `45/45` free pairs)** remains untested past `Wall 25` (`Stage 12` tested $d=6..8$ only), sitting at `394 / 471.01 = 83.65%` of $\vartheta(Q_{G310})$ (comparable to uncondensed `d6_k1` `M1092` at `81.89%`, `maxF/M = 0.6944`) with verified `effMult = 3.8784 < 4.0` and `100%` `w_3`-covering `(0,5)+(1,8)` `S_7`-orthomorphisms (`max_w3 = 0.5000`, `88.9%` isolated-$K_2$ matchings).
   - **Red-Team Guard Against Wall 24 Regression:** Several Round 2 position papers (`pos2_e4.md`, `pos2_e5.md`, `pos2_e6_alpoge.md`) proposed pivoting back to `S1-A1/A2 Sep10+` if `G310` triggers its kill-switch. **We explicitly veto that fallback:** `S1-A1`, `S1-A2` (`Sep18`, `Subst 816p`, FW-CP-SAT), and `S1-B*` (`J_{20..45}`) were already executed and sealed at `3.258840066218353` in [`STAGE11_STAGE3_REPORT.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/STAGE11_STAGE3_REPORT.md) (**Wall 24**). Thus, if `G310` fails its fast Stage 3 gate, **Stage 3 `LB` compute stops cleanly.**

---

## (a) Newly Proved Pre-Stage-3 Theorems & Verified Quantitative Discoveries

### A.1 `UB-1` Additive, 2-Adic & Fourier-Tetrad Results
1. **Theorem (`pos1_e2.md` Thms 3.1–3.2, Independently Verified): $\Theta_{\mathbb{Z}}(C_7) \ge 29^{1/4} + 1 \approx 3.3205958 > \vartheta(C_7)$.**
   - *1D Affine Tensor Lift:* Defining $(Au)(0..4)=u(0..4)$, $(Au)(5)=u(0)$, $(Au)(6)=-u(0)$, and $e_6=\mathbf{1}_{\{6\}}$ satisfies $B_1^{(7)}(Au) = \iota_0(B_1^{(5)} u)$ on $\{0..4\}$ and $0$ on $\{5,6\}$ (for $B_1(g)(x)=g(x)+g(x+1)$), $\sum Au = \sum u$, and $B_1^{(7)}(e_6) = \mathbf{1}_{\{5,6\}}$, giving $\alpha_{\mathbb{Z}}(C_7^{\boxtimes d}) \ge \sum_{k=0}^d \binom{d}{k}\alpha_{\mathbb{Z}}(C_5^{\boxtimes k}) \implies \Theta_{\mathbb{Z}}(C_7) \ge \Theta_{\mathbb{Z}}(C_5)+1$.
   - *Explicit Witness:* $D_4 \times \mathbb{Z}_2$ CP-SAT (`66` orbits, verified `OPTIMAL obj: 29.0` in `<3s`) constructs $\sigma \in \{-2..2\}^{\mathbb{Z}_5^4}$ with $B_4^{(5)}\sigma \in \{0,1\}^{625}$, $\sum \sigma = \mathbf{29}$, and $\|P_4*S\|_1 = 7{,}344 = 15.83\times (16 M)$, unconditionally refuting pure 2-adic divisibility without $L_1$-positivity (`Trap #8`).
2. **Theorem (`pos1_e2.md` Thm 3.3): 2-Adic Marginal Carry Equivalence.**  
   $P_d * S \equiv 0 \pmod{2^d} \iff \forall A \subseteq [d], \forall y \in \mathbb{Z}_7^{A^c},\ 2^{|A|} \mid \sum_{x_A} S(x_A, y)$, refuting $S_{\mathrm{Ts}}$ at $|A|=2$ (`4 \nmid 42`) and via $\|B_d^{-1} S_{\mathrm{Ts}}\|_1 / (2^d 7^d) \sim 1.1235^d$ (`393x` at $d=5$), while `Bernoulli` satisfies both $P_d*S \equiv 0 \pmod{2^d}$ and $\|P_d*S\|_1 = 2^d M$ identically.
3. **Exact $\{0,1\}^2$ Quartic Equivalence & Sign Lock (`pos1_e2.md`, `redteam_round1.md`, `pos2_e2.md`, `pos2_e5.md`):**  
   From $t^4 - 3t^2 + 2t = t(t-1)^2(t+2) \ge 0$ ($\forall t \ge -2$), requiring $\sum \sigma = \|\sigma\|_1 = M$ (forcing $\sigma \ge 0$, hence $S=B_d\sigma \ge 0$) plus $\|\sigma\|_4^4 - 3\|\sigma\|_2^2 + 2M = 0 = \|S\|_4^4 - 3\|S\|_2^2 + 2\cdot 2^d M$ is algebraically equivalent to exact $\mathcal{I}(C_7^{\boxtimes d})$ and separates all 6 adversaries (`p*`, `Bernoulli`, `Trap 2`, `Hoffman`, `S_Ts`, `Galois {1,2,3}`). Dropping $\sigma \ge 0$ collapses immediately (`2.86e-18` at $d=3, M=34$; `2.17e-17` at $d=4, M=112$) and admits explicit $n_3 \le 1$ signed quasi-waves at $M=37 > \vartheta^3$ (`loss=2.51e-11`, $\sigma \in [-0.841, 2.219]$) and $M=122 > \vartheta^4$ (`loss=3.23e-07`, $\sigma \in [-0.818, 2.906]$).
4. **The $d=4 \to 5, 6$ $n_3 = 1$ Crossover & `{0,\pm 1}`-Sparse Absorption (`pos2_e6_alpoge.md`, `pos2_e2.md`, Verified):**  
   Since $|\widehat{B_1}(\pm 3)|^2 = 0.198062 < 1/4$, for $d \le 4$ every vector satisfies $\max_{n_3 \ge 1} |\widehat{B_d}|^2/2^d = 0.0495156 \cdot 2^d \le 0.7922 < 1$, forcing $n_3=0$ energy. At $d=5$, $(0^{d-1}, \pm 3)$ crosses `1.5845 > 1`, and at $d=6$, $(\pm 1^{d-1}, \pm 3)$ crosses `1.1169 > 1` ($0.198062 \cdot 1.62349^{d-1}$). Moreover, `{0,\pm 1}`-sparse transverse $n_3=1$ modes ($p_0=0.8, p_{\pm 1}=0.1$) confine $S_1^2$ to $n_3 \le 2$ (`0` new $\pm 3$ coords) with $2|\widehat{B_1}|^{-2}$ geometric mean **`0.544707 < 1`** (well below $n_3/d < 0.230629$), while `Bernoulli` per-box defect vanishes as $4(1+\frac{2d}{5})(0.67707)^d$ (`(2\vartheta/7)^d = 0.947905^d`).

### A.2 `UB-2` Asymptotic Spectrum & Quantum-Classical Boundary Results
1. **Certified $\alpha^*(C_7^{\boxtimes 2}) = 10 < 11$ (`pos2_e1.md`, `pos2_e5.md`):**  
   Even for general non-projective POVMs and non-maximally entangled shared states, the $B_2 \times S_{k-1}$-reduced 3-point trace-localizing SDP (`CLARABEL`) certifies `k=10: optimal` (`t_slack_max = -1.815e-12`) and **`k=11: infeasible`** with explicit Farkas dual (`s0 = +2.438395e-05`, `min_eig(Y) = -1.99e-10`, `max|lhs-rhs| = 5.37e-15`; `98.95%–98.97%` dual trace in `L_{(0,0)}` trivial-$S_{10}$ blocks; calibrated on Peres–Mermin $G_{24}$ at $k=6$ opt / $k=7$ infeas).
2. **3-Power Quantum SDP & Finite-Level `C_5^3` / `W32.3` Unsoundness (`pos1_e5.md`, `pos2_e1.md`, `pos2_e5.md`):**  
   - Slater-reduced $B_3$-symmetric `CLARABEL` proves `Q3(C_7^3) = 35.243834`, **`Q3+K8(C_7^3) = 35.054967..35.058287 < 35.127735 = B3_cl(3)`** $\implies \alpha_q(C_7^{\boxtimes 3}) \le \alpha_{qc}(C_7^{\boxtimes 3}) \le 35 < 36$, and `Q3((C_7^c)^3) = 8.986822 < 9` $\implies \alpha_q((C_7^c)^{\boxtimes 3}) = 8$ (verified $\alpha((C_7^c)^3)=8$ via CP-SAT).
   - **Lifting Refutation:** `Q3+K_{2^d}` breaks classical `G1` soundness at $C_5^{\boxtimes 3}$ (**`11.005445..11.006037 < 5^{3/2} = 11.180340`**), breaks `W32.3` at $(C_7^c)^{\boxtimes 3}$ (`8.938904 < \vartheta(C_7^c)^3`), fails `Q3+K4(C_7^2)^{5/2} = 328.652 < 367`, and decays `1.92x–2.92x/dim` via $K_{2^d}$ `(0,0)` slack $1 - 0.947905^d$. Similarly, `d=4 F_1+s16` (`111.638`) breaks at $d=5$ (`112^{5/4} = 364.353 < 367`; `seed_d5_367` `max_1slice = 56 > 54`).
3. **Six Pre-Stage-3 Non-Matrix / Non-Hilbertian No-Go Theorems (`pos1_e1.md` Thms E1-1A..3B):**  
   - *E1-1A:* Explicit 10-block finite distributions in $\Gamma_4^*$ with strict $H_0(U_1, U_2 \mid Y_1, Y_2) = 0$ and $\mathbb{F}_2^2$-linear index codes realize $\bar\chi_f = (2.5, 3.5, 7/3)$.
   - *E1-1B:* $\mathbb{F}_2^3$ parity `{0,1}->U, {2,3}->V, {4,5}->W, {6}->U+V+W` collapses Stage 12 Thm 1B on $C_7$ to $\Phi_{\mathrm{PM}}(C_7) = 3$.
   - *E1-2A/B/C:* Universal Fubini volume collapse ($\ge \bar\chi_f$) for measurable $\ell_\infty^d$ packings; exact 3D 2-vector counterexample $x_1 = 2^{-1/p}(1,1,0), x_2 = (2+2^p)^{-1/p}(1,-1,2)$ (`1.076409^d` at $p=4$, `1.029877^d` at $p=1.5$) and Orlicz $\Phi(t)=t^2/\log(e+1/t)$ (`1.169608^d`) uniquely locking $\ell_2$; CAT(0)/$\{0,1\}$ blindness.
   - *E1-3A/B:* Any $\mathrm{STAB} \subseteq \mathcal{F} \subseteq \mathrm{TH}$ breaks `W32.3` (`ComplementDuality.lean`)—clarifying per Catch B that $\Phi(C_7^c) > \vartheta(C_7^c) \ge c_E(C_7^c)$ remains quantum-sound on $C_7^c$ since DSW $\tilde{\vartheta}=\vartheta \ge c_E$ is an upper bound; symplectic subspaces/Siegel–Yao balls collapse to $\ge 3.5$.

### A.3 High-$d$ Phase Diagram, Keller Substrates (`G28`/`G310`), and `C_7` Clique-Port Theorem
1. **Non-Tree $m$-OGP Refutation & `Scenario B` Algorithmic Glass (`pos1_e3.md` Thms E3-1A/B):** Real-space $m$-OGP has $\Sigma_m(q; c) > 0$ for all $q \in [0,1]$ below $\Theta(C_7)$ (preserving $\mathcal{Z}_d$ via $k_0$-fiber clique shifts), and quadratic Gram `c_stat^quad = vartheta`, while exact $7^6$-FFT across $d=6$ basins (`1109, 1092, 1078, 1032`) establishes an intermediate overlap gap $q \in (0.03, 0.35)$ (`Scenario B` glass at $c_{\mathrm{alg}} \approx 3.259$).
2. **`h = o(d/\ln d)` Equivalence & `0.030382 d` Window (`pos1_e3.md` Thm E3-2A):** Ensembles with all edges at $h \le H = o(d/\ln d)$ have $\Delta(G_X) \le e^{o(d)}$ and gain $0$ exponential rate over Turán; bulk random nibble/LLL requires $h_{\mathrm{typ}}/d \le \ln(\vartheta/3.25884)/\ln(1.801938) = 0.030382$.
3. **Keller / Torus No-Go Lemmas & `C_7` Clique-Port Theorem (`pos1_e4.md`, `pos2_e4.md`):**
   - `K-NG1..K-NG3`: Sub-unit shifts $\delta \in [0,1)^d$ resolve $0$ conflicts (`Nat.floor`), $B\in\{4,5\}$ binary shifts give $\vartheta(H_{10})=3.176722 < 3.25884$, $R_{\mathrm{cov},\infty}(L_{10}^k)=1.40 < 2.0$, and `circ7m 2` half-shifts on `G28` triple conflict rate (`5.90% -> 18.90%`).
   - *`C_7` Clique-Port Theorem:* Since $N[p] \cong K_{3^d}$ is a clique in $C_7^{\boxtimes d}$, every `sep7`/`PortCore` gadget obeys $h, v \le b$ (`h+v <= 2b`, vs `9b` in $C_7^c$). For `393` `G310`-cosets ($a_{10} = 134{,}799$), `C2` ($d=20$) needs $b \ge 8{,}897$ (`6.60%`), 3-factor `prodXupg1` ($d=30$) needs $b \ge 6{,}567$ (`4.87%`), and $d=200$ needs $b \ge 2{,}787$ (`2.07%`), while `h+v <= b` fails below `a`!
4. **Verified `G310` Substrate, `w_3` 4-Hitting Cure & `H-C1` Matching Corridor (`pos1_e4.md`, `pos2_e3.md`, `pos2_e4.md`, `pos2_e5.md`, `pos2_e6_alpoge.md`, Independently Verified):**
   - `G310` ($d=10, k=3, |L_3|=343$, `823,543` cosets, `7.045%` deg; `5.413%` inside `w_3` `{1,2,3}`-slice `[1,0,0,0,0,5,4,0,0,0]`) has `45/45` free pairs (`bad=0`), `21, 21, 21, 14` exact `0`-hit $\alpha^{(i)} \in \mathbb{P}^2(\mathbb{F}_7)$ on `{0, 1, 5, 8}`, and `14` projective `w_3` modes whose minimum hitting set is `4` (`(0,1,5,8)`).
   - Alternating $S_7$-orthomorphism $\pi=(0,3,6,1,5,4,2)$ on `(0,5)` and `(1,8)` (`2-mix`) yields **`bad=0`, `max1D = max2D = 0.0000`, `max_{w_3}|F|/M = 0.5000 <= 0.72`, `mean_w3 = 0.4286`**, and **`88.9%` (`pi_0 vs pi_1`, `vc_med=63/343`) / `90.0%` (`bin_0 vs bin_1`) isolated-$K_2$ matchings**, giving exact `H-C1` feasibility in **`K in [398, 473]` cosets (`d_v <= 0.10..0.20`, `d_cos <= 0.55`)** below the `473–491` Lovász cap.
   - **Toy `d=6, 7` Co-Packing Paradox:** Exact CP-SAT & ILS on `L6` (`1,092`, natively `maxF/M = 0.6944 <= 0.72`) and `L7` (`3,479`/`3,430`) prove `0`-edge shifted cosets never beat uncondensed rigid cosets (`71` and `70` optimal with **`0` shifted variants chosen**; `pi05-pi18` inflates `6.0% -> 95.2%` MC conflict rate by Parseval point-edge conservation).

---

## (b) Newly Sealed Dead Ends & Candidate `Wall 26` (`CORE_THEORY_MAP` / `DEAD_ENDS_REGISTRY` Recommendations)

*(Note: Read-only files `CORE_THEORY_MAP.md` and `DEAD_ENDS_REGISTRY.md` were NOT modified.)* Stage 13 seals the following branches cleanly:
1. **`UB-2` & Quantum Closures:** Strict $P_e=0$ Matúš/CI inequalities in $\Gamma_4^*$, `Thm 1B` parity on $C_7$, measurable $\ell_\infty^d$ Fubini packings, $\ell_p$ ($p\neq 2$) duality-map & Orlicz tensor handles, CAT(0)/metric-cotype on $\{0,1\}$, classical Fine polytopes $\mathrm{STAB}\subseteq\mathcal{F}\subseteq\mathrm{TH}$, symplectic subspaces & Siegel–Yao balls, POVM $\alpha^*(C_7^2)=10$, and lifted finite quantum/LP blocks (`Q3+K_{2^d}` breaks $C_5^3$ & $C_7^c$ and decays `1.92x–2.92x/dim`; `d=4 F_1+s16` breaks at $d\ge 5$).
2. **`UB-1` Closures:** `Q`-agnostic discrete EPI/sumsets (`3.5^d`), 1D $\mathbb{Z}_7$ MGL (`1.9025 < ln 7`), pure 2-adic $\Theta_{\mathbb{Z}}(C_7) \ge 3.320596 > \vartheta(C_7)$, growing-$L(d)$ finite-torus Weil/glued-lattice contractions (`No-Go A1-1..A1-4`, $L \ge 0.0772 d$ beaten by $S_{\mathrm{Ts}}$), unsigned $L_4$ (`A_nosign` $d=3,4$ collapses to `1.2e-18`), and $n_3 \le 1$ signed quasi-waves (`M=122 > \vartheta^4` at `loss=3.23e-7`).
3. **High-$d$ & `LB` Closures:** Unconditional real-space $m$-OGP, $h = o(d/\ln d)$ nibble/LLL rate boosts, sub-unit/half-integer `circ7m 2` Mackey slides (`18.90%`), $L_{10}^k$ extensions (`R_cov=1.40`), naive Behrend $R_2$ (`85.7%` 1D AC), syndrome sphere-shells (`113 < 129`), `k=2` `G28` univariate shifts (`514%` 2D AC), Bent+shift (`max2D=0.1965`) & multi-`alpha` (`max2D=0.3142`), post-hoc rigid shifts (`12,861–46,067` edges), `0`-edge shifted variants inside toy `d=6,7` LNS (`0` shifted chosen), and `Wall 24` fallback `S1-A1/A2`.

---

## (c) Top-Down Vertical Skeletons & Stage 3 Decision

### Chain 1 (`UB` — `PARKED`, `0` Stage 3 Compute Hours)
```text
Target (T_UB):  exists eta_0 > 0, forall d >= 1, alpha(C_7^{⊠d}) <= (vartheta(C_7) e^{-eta_0})^d
      ▲
      │  (ComplementDuality.lean + Parseval-Lovasz Deficit / Submultiplicativity)
Main Inequality (M):
  Either Delta_Lov(sigma) >= (1 - e^{-eta_0 d}) M vartheta^d for all exact (sigma, S=B_d sigma) in {0,1}^2,
  OR there exists a non-matrix, non-conic, non-rank, non-polymatroidal [GAP-UB2] corner passing W32.3.
      ▲
      ├── Sub-Theorem A [PROVED]: UB-2 finite/single-letter & 2-adic positivity necessity
      │     (Thms E1-1A..3B; alpha*(C_7^2)=10; Q3+K8 unsound on C_5^3; Theta_Z(C_7) >= 3.3206 > vartheta;
      │      sigma >= 0 + L_4 + 2-Adic Marginal Carry kills all 6 adversaries at d=5, A_nosign fails d=3,4).
      │
      ├── Sub-Theorem B [PROVED]: d<=4 toy cutoff & n_3=1 crossover
      │     (Q3+K_{2^d} decays 1.92x-2.92x/dim; d=4 F_1+s16 breaks d>=5; max_{n3>=1}|B_d|^2/2^d <= 0.7922
      │      for d<=4 vs 1.5845 (d=5) and 1.1169 (d=6); {0,+-1}-sparse n_3<=2 wave has 0.544707^d < 1).
      │
      └── Sub-Theorem C [SINGLE LOAD-BEARING `sorry` — OPEN ON PAPER]:
            Prove an explicit tractable non-quadratic eta_0 > 0 bound coupling sigma >= 0, P_d*S = 0 mod 2^d,
            and tetrad phase-locking (hat_sigma * hat_sigma, hat_S * hat_S) that closes {0,+-1}-sparse n_3<=2
            (0.5447^d) AND Bernoulli (0.9479^d) at prime d >= 7 without collapsing to ILP (or construct [GAP-UB2]).
```
**`UB` Stage 3 Plan:** **NONE (`0` compute hours).** Wait for an analytical proof idea attacking `Sub-Theorem C`.

---

### Chain 2 (`LB` — Single Tightly Gated Stage 3 Candidate `G310` `d=10`, Or Pause)
```text
Target (T_LB):  Theta(C_7) > 3.258840066218353  (certified zero-float against Wave26Lower.lean)
      ▲
      │  (Fekete power bound from d=10 alpha >= 135,093, OR SepFamily d=20..200 from a>=134,799 + b ports)
Main Construction (M):
  Co-packed union X = \bigsqcup_{a=1}^K (c_a + G310 + delta^{(a)}) inside Z_7^{10} / w_3-hyperplane [1,0,0,0,0,5,4,0,0,0]
  satisfying 1D+2D AC <= 0.02% (effMult < 4.0) and maxF/M <= 0.72, achieving ONE of:
    (M1) 0-edge K >= 394 rigid/lightly-switched cosets (M >= 135,142 > 135,092.26), OR
    (M2) H-C1 K in [398, 473] cosets using (0,5)+(1,8) pi / 0-hit bin01 with d_cos <= 0.55 (d_v <= 0.10), OR
    (M3) 0-edge K = 393 (134,799) + q >= 4 SepFamily (b >= 2,787 at d=200 / b >= 8,897 at C2, with h+v > b).
      ▲
      ├── Sub-Theorem A [PROVED / VERIFIED]: G310 substrate, 4-hitting anti-condensation, & clique-port cap
      │     G310 has 45/45 free pairs, 0-hit alphas on {0,1,5,8}, 14/14 w_3 coverage via (0,5)+(1,8) pi_ortho
      │     (max1D=max2D=0.0000, max_w3=0.5000 <= 0.72), effMult = 3.8784 < 4.0 (hyp), and C_7 clique cap h,v <= b.
      │
      ├── Sub-Theorem B [PROVED / VERIFIED]: H-C1 matching corridor & toy Parseval constraints
      │     Alternating pi_0 vs pi_1 collisions are 88.9% isolated K_2 matchings (vc_med=63/343); Caro-Wei / K_2
      │     pruning clears >= 135,093 for K in [398, 473] at d_v <= 0.10..0.20 below Lovasz cap K <= 473..491;
      │     toy d=6,7 CP-SAT proves 0-edge shifts never beat uncondensed rigid cosets.
      │
      └── Sub-Theorem C [SINGLE LOAD-BEARING `sorry` — EMPIRICAL EXISTENCE GATE]:
            Existence of a co-packed G310 coset family realizing (M1), (M2), or (M3) above Wave26.
```

**Exact Wall Escape (`Walls 1–25`):** Stage 12 (`Wall 25`) tested multi-cosets only for $d=6,7,8$ (`k=1,2,3`), never $d=10, k=3$ `G310` (`45/45` free pairs, `min_dd >= 3`). Rigid `G310` at `394` cosets needs `83.65%` of $\vartheta(Q_{G310})=471.01$ (mirroring `M1092`'s uncondensed `81.89%`, `maxF/M=0.6944`), natively satisfies `effMult = 3.88 < 4.0`, and can suppress `maxF/M` via `(0,5)+(1,8)` `pi_ortho` (`max_w3=0.5000`) + `H-C1` `K_2` matching pruning (`K in [398, 473]`).

**Falsifiable Stage 3 Compute Plan & Hard Kill-Switches (`DO NOT EXECUTE WITHOUT USER GO-AHEAD`):**
1. **Gate 1 (`<= 5 min`, RTX 4090 bit-sliced `(pos, neg)` `XOR + POPCOUNT` mod $\mathbb{Z}/256\mathbb{Z}$ + CPU CP-SAT LNS):** Search **rigid `G310`** on the full `823,543`-coset quotient (`7.045%` deg) and the `352,947`-coset `{1,2,3}`-slice `[1,0,0,0,0,5,4,0,0,0]` (`5.413%` deg).
   - *Kill-Switch 1A:* If rigid `G310` stalls `< 394` cosets (`0`-edge) AND `< 393` with `priv1 >= 2,787`, immediately prune `(M1)` and `(M3)`.
2. **Gate 2 (`<= 10^{10}` moves, ONLY if Gate 1 warrants or user approves `H-C1` strike):** Run co-packed `G310` with selective `P05`/`P18` `pi` / `0`-hit `bin01` anti-condensation + `H-C1` vertex-level `K_2` pruning (plus Adiabatic Symplectic HMC only as local escape if near `393+`).
   - *Kill-Switch 2:* If `< 398` cosets or `d_cos > 0.55` (`maxF/M > 0.72` or `effMult >= 4.0`), **PRUNE `G310` COMPLETELY and STOP Stage 3 `LB` compute** (no regression to `Wall 24` `S1-A1/A2`).
3. **Lean 4 Prototype Loop:** Only if Gate 1/2 exports a zero-float `>= 135,093` witness (or `d=20..30` `SepFamily` witness beating `Wave26`), instantiate an isolated Stage 13 Lean 4 verification file keeping `ShannonC7/` strictly read-only until zero `sorry`s.

*(Stage 13 Blackboard Seminar complete — halted cleanly prior to any Stage 3 compute.)*
