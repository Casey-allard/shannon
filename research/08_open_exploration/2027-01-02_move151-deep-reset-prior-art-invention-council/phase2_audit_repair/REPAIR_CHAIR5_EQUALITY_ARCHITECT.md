# Move 151 · Phase 2B · Chair 5 (`equality-architect`) — Constructive Repair & Build-or-Bury Decisions (`H2`, `H4`, `H7`, & Retired Items)

**Author:** Chair 5 (`equality-architect`) · **Date:** 2027-01-02 · **Base:** HEAD `f78da16d7` (post-Move 150)  
**Inputs Audited:** `phase2_audit_repair/AUDIT_A_ADVERSARIAL_KILL_AND_REPAIR_OPUS55.md` (`#25`), `phase1_inventions/CHAIR3_ALGEBRAIC_TOPOLOGICAL.md` (`P3.2-C`), `phase1_inventions/CHAIR4_STATPHYS_QUANTUM_INFO.md` (`P4.1-B`), `phase1_inventions/CHAIR5_EQUALITY_ARCHITECT.md` (`P5.1–P5.3`), and Board `#25, #28, #29`.  
**Corridor (UNCHANGED):** $3.258840066218353\;\text{[Lean 4]} < 3.258858884021\;\text{[Ocean]} < \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$. Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.  
**Verification Hygiene:** All local sanity checks in this repair ran single-threaded (`CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 ... python3 -B -W error`, zero warnings, dense `float64` $N \le 81 \ll 500$, `highspy` `threads=1`, `clarabel` power/SDP cones, exact `fractions.Fraction`).  
**Epistemic Tags:** `proved` · `computer-assisted (exact)` · `numerical` · `conjecture` · `refuted`.

---

## Executive Disposition Summary

| Hybrid / Source | Verdict | Headline Repair / Reason for Burial | Decisive Phase 3 Spec |
|---|---|---|---|
| **`H2`** (`P3.2-C` $\oplus$ `P5.1-T1`, Rank `#2`) | **`REPAIRED`** | **(1)** `Thm BD-Fin` (`proved`, 6 lines): unconditionally removes Opus 5.5's finite-derivative caveat for ALL finite graphs. **(2)** Explicit closed-form $\mathbb{Q}(u_1)$ 42-vertex core $K_{42} := C_7^{\boxtimes 2} \setminus \{(t,t)\}$ obliterates `r7_tight_fill` L711's field barrier. **(3)** **New `Thm R12-Sym` (`proved`)**: although `(★x)` fails massively on $K_{42}$ (`+43.8 s^2`), $\Phi_s(K_{42}^{\boxtimes 2}) = \Phi_s(K_{42})^2$ STILL holds identically by orbit-matrix invertibility! Retargets `KT-H2` specifically to **asymmetric, orbit-rank-deficient, non-proportional cores** or **inadmissible cores** ($Z_G = \emptyset$), with mandatory `G_27` negative control ($D_{\mathrm{Haemers}}(G_{27}) = 9\ln(7/9) = -2.2618 < 0$). | **`KT-H2`** (3-stage `clarabel`/`highspy`/`fractions` test: exact `K_42` certification + asymmetric core/inadmissibility sieve + Farkas derivation LP with `G_27` negative & `C_5` positive controls) |
| **`H4`** (`P4.1-B` lower $\oplus$ `P5.1-T2`, Rank `#4`, co-led w/ Chair 4) | **`REPAIRED`** | Accepts Opus 5.5 `L5` (`367.549380 = C23^5`, NOT Ocean!): corrected Ocean-breaking thresholds are **`367.559604`** (`P*`, margin `0.028954`) and **`335.559604`** (`P_R`, margin `0.030758`). Exhibits **new exact `k = 3` witness** on $C_5[M,1,1,1,M]^{\boxtimes 3}$ of exact polynomial weight $(M+1)^3 + 2M$, strictly beating $k = 2$ for **all $M \ge 4$** (`M=4: 5.1045 > 5.0990`, `M=5: 6.0912 > 6.0828`) via asymmetric `(4 <-> 0)` switching guarded by `{1, 3}`! | **`KT-H4`** (exact `highspy` `k = 1..4` + C99 `k = 5, 6` on $C_5[M,1,1,1,M]^{\boxtimes k}$, $M=2..5$, then switched-heavy-letter lift to $P_R$ vs `335.559604`) |
| **`H7`** (`P5.3-A`, optional Rank `#7`) | **`BURIED`** | Explicit linear, quadratic, and cubic nonlinear `MELODY` encoders built & tested at $m=2, k=3$ (`2,401` states): all hit random Weil-equidistributed conflict degree (`36.0–41.9` vs random `41.56`) and collapse to $C_7^9$ rate `2.84–2.86 << 3.214`. Suppressing the generic $5.55^m$ (physical) / $4.73^m$ (board) conflict degree down to $e^{o(m)}$ has no explicit algebraic construction independent of already knowing a $\vartheta_7$-rate code. | None (parked; do not allocate Phase 3 compute) |
| **`P5.2` & `P5.3-B`** | **`BURIED / RETIRED`** | Accepts Opus 5.5 `L4` (`(C1)–(C2)` over own projection is universal to all packings, constraining nothing) and `P5.3-B` kill (`r_d/d < r_{\mathrm{Ocean}}` requires $d \ge 90$; Moser–Tardos dependency degree $\ge 3^n$). Residual finite searches belong strictly to `Q2` vs `1,198 / 12,722 / 135,101`. | None |

---

## 1. Lead Repair of `H2` (`P3.2-C` $\oplus$ `P5.1-T1`) — Non-Proportional Gadget-Pair Fritz Boundary Vergleichsstellensatz Derivation (`REPAIRED`)

### 1.1 Unconditional Removal of Opus 5.5's Finite-Derivative Caveat (`Theorem BD-Fin`)

Opus 5.5 (`AUDIT_A` §1, `P5.1`) flagged that `r7_tight_fill.md` §15 (`Thm BD`) assumed finiteness of the one-sided derivative $D(G) = \left.\frac{d^+}{dt}\right|_{t=0} F_t(G)$. We now **prove finiteness unconditionally for every nonempty finite graph $G$**:

> **Theorem BD-Fin (Unconditional Finiteness of Vrana Boundary $\vartheta$-Derivations — `[proved]`):**  
> Let $F_1 \in \Delta(\mathcal{G})$ be any asymptotic spectral point and let $F_t(G) := \max_{P \in \Delta(V(G))} \vartheta(G, P)^{1-t} F_1(G, P)^t$ ($t \in [0, 1]$) be Vrana's spectral path (`Vrana 2021`, `Thm 34-T2.1`). Then for **every** nonempty finite graph $G$:
> 1. The right derivative $D(G) := \left.\frac{d^+}{dt}\right|_{t=0} F_t(G)$ exists and is **strictly finite**, satisfying
>    $$-\vartheta(G)\ln\vartheta(G) \;\le\; D(G) \;\le\; \vartheta(G)\ln\!\frac{|V(G)|}{\vartheta(G)}.$$
> 2. $D$ is **$\sqcup$-additive** ($D(G \sqcup H) = D(G) + D(H)$), **$\boxtimes$-Leibniz** ($D(G \boxtimes H) = \vartheta(H) D(G) + \vartheta(G) D(H)$), **$\vartheta$-tight monotone** ($G \le H,\ \vartheta(G) = \vartheta(H) \implies D(G) \le D(H)$), with $D(K_1) = 0$.
> 3. On every **vertex-transitive** graph $G$, $D(G) = \vartheta(G)\ln\!\big(F_1(G)/\vartheta(G)\big)$. In particular, if $\Theta(C_7) < \vartheta(C_7)$, choosing $F_1 \in \Delta(\mathcal{G})$ with $F_1(C_7) = \Theta(C_7) < \vartheta(C_7)$ yields a finite monotone $\vartheta$-derivation with $D(C_7) = \vartheta(C_7)\ln(\Theta(C_7)/\vartheta(C_7)) < 0$.

*Proof (6 lines, zero gaps):*
1. For any nonempty finite graph $G$ and rational type $P \in \Delta(V(G))$, the type-class subgraph $G^{\boxtimes n}[T_n(P)]$ is nonempty and satisfies $K_1 \le G^{\boxtimes n}[T_n(P)] \le \overline{K_{|T_n(P)|}} \le \overline{K_{|V(G)|^n}}$ (any bijection into an edgeless graph is a cohomomorphism). Since every spectral point $f \in \Delta(\mathcal{G})$ is monotone with $f(K_1) = 1$ and $f(\overline{K_N}) = N$, taking $n$-th roots and continuity in $P$ gives $1 \le \vartheta(G, P) \le |V(G)|$ and $1 \le F_1(G, P) \le |V(G)|$ for all $P \in \Delta(V(G))$.
2. Define $h(t) := \ln F_t(G) = \sup_{P \in \Delta(V(G))} g_P(t)$, where $g_P(t) := (1-t)\ln\vartheta(G, P) + t\ln F_1(G, P)$ is affine in $t$ with slope $g_P'(t) = \ln F_1(G, P) - \ln\vartheta(G, P) \in [-\ln|V(G)|,\, +\ln|V(G)|]$.
3. The pointwise supremum of affine functions with uniformly bounded slopes is **convex and $\ln|V(G)|$-Lipschitz** on $[0, 1]$, so its right derivative $h'(0^+)$ exists and is finite.
4. Picking $P^* \in \operatorname{argmax}_P \vartheta(G, P)$ gives $h(t) \ge (1-t)\ln\vartheta(G) + t\cdot 0 \implies h'(0^+) \ge -\ln\vartheta(G)$; using $\ln\vartheta(G,P) \le \ln\vartheta(G)$ and $\ln F_1(G,P) \le \ln|V(G)|$ gives $h(t) \le \ln\vartheta(G) + t\ln(|V(G)|/\vartheta(G)) \implies h'(0^+) \le \ln(|V(G)|/\vartheta(G))$. By the chain rule, $D(G) = F_0(G) h'(0^+) = \vartheta(G) h'(0^+)$ obeys (1).
5. Because $F_t \in \Delta(\mathcal{G})$ for all $t \in [0, 1]$ and all right derivatives at $t = 0$ are finite, differentiating $F_t(G \sqcup H) = F_t(G) + F_t(H)$, $F_t(G \boxtimes H) = F_t(G) F_t(H)$, and $F_t(G) \le F_t(H)$ (when $F_0(G) = F_0(H)$) at $t = 0^+$ yields (2).
6. For vertex-transitive $G$, both $\ln\vartheta(G, P)$ and $\ln F_1(G, P)$ are $\mathrm{Aut}(G)$-invariant and concave in $P$ (`Vrana 2021`, Prop. 3.2), so their convex combination $g_P(t)$ is maximized at $P = P_{\mathrm{unif}}$ for all $t \in [0, 1]$, yielding $F_t(G) = \vartheta(G)^{1-t} F_1(G)^t$ and (3). $\square$

**Consequence (`proved`):** The Farkas Corollary of `Thm BD` is now **completely unconditional**: any finite system of **exactly verified** $\vartheta$-tight cohomomorphisms $\{A_r \le B_r\}$ whose linearized Leibniz constraints $D(A_r) \le D(B_r)$ ($D(K_1) = 0$) admit an exact rational Farkas certificate forcing $D(C_7) \ge 0$ **proves $\Theta(C_7) = \vartheta(C_7)$ outright**!

---

### 1.2 Exact Closed-Form 42-Vertex Core $K_{42}$ & New Obstruction Theorem `R12-Sym` (Saving Phase 3 from a Major False-Positive Trap!)

In `r7_tight_fill.md` L711 (cited by Opus 5.5), the 42-vertex $\vartheta$-core of $C_7^{\boxtimes 2}$ was deemed *"beyond quick tools"* because `r6_shared.md` L224 used an asymmetric random seed. In this repair session we discovered an **explicit, exact-$\mathbb{Q}(u_1)$ symmetric 42-vertex $\vartheta$-core** AND proved a **new structural theorem (`Thm R12-Sym`)** that fundamentally sharpens `H2`!

> **Proposition H2.1 (Explicit $\mathbb{Q}(u_1)$ 42-Vertex Minimal $\vartheta$-Core $K_{42} := C_7^{\boxtimes 2} \setminus \Delta_7$ — `[proved]` + `[computer-assisted (exact)]`):**  
> Delete the 7-vertex diagonal $\Delta_7 := \{(t, t) : t \in \mathbb{Z}_7\}$ from $C_7^{\boxtimes 2}$, forming the 42-vertex induced subgraph $K_{42} := C_7^{\boxtimes 2} \setminus \Delta_7$. Its automorphism group $\mathrm{Aut}(K_{42}) = \mathbb{Z}_7 \rtimes (\mathbb{Z}_2 \times \mathbb{Z}_2)$ (order 28) partitions $V(K_{42})$ into **3 orbits** of 14 vertices each, indexed by circular distance $d = |x - y|_7 \in \{1, 2, 3\}$.
> 1. **Exact $\mathbb{Q}(u_1)$ Primal Point (`computer-assisted (exact)`, `Fraction` verified in $\mathbb{Q}[u]/(u^3-2u^2-u+1)$):** Define the 3-orbit vector $x^*(u)$ by
>    $$p_1(u) = \frac{9 - 6u + u^2}{14}, \qquad p_2(u) = \frac{15 - 31u + 11u^2}{14}, \qquad p_3(u) = \frac{25 - 47u + 16u^2}{14}.$$
>    Then $(I_7 + u_1 A_{C_7})^{\otimes 2} x^*(u_1) = \mathbf{1}_{49}$ **identically on all 49 vertices of $C_7^{\boxtimes 2}$** (exact rational residual `[0, 0, 0]` on all 4 rows!), with $14(p_1 + p_2 + p_3) = 49 - 84u_1 + 28u_1^2 = \left(\frac{7}{1+2u_1}\right)^2 = \vartheta_7^2$ **identically**.
> 2. **SDP Realizability, Minimality, & Clique-Cover Drop (`numerical` `clarabel` + `computer-assisted (exact)` `highspy`):** `TH(K_42) = 11.00691568` (`diff = -2.0e-8` vs $\vartheta_7^2 = 11.00691570$), exact $\bar\chi_f(K_{42}) = 12.000000 < 12.25$, and single-vertex lower bounds on $F_{K_{42}}$ stay strictly positive (`[0.4093, 0.4521]`, `[0.0098, 0.1411]`, `[0.1845, 0.3779]` on $d=1,2,3$), confirming no 8th vertex can be deleted without dropping $\vartheta$.
> 3. **Admissibility & Massive Non-Proportionality (`computer-assisted (exact)`):** At $\sigma_2: u_1 \mapsto u_2 = (2\cos\frac{3\pi}{7})^{-1} \approx 2.246980$,
>    $$p(u_1) = (0.427016,\ 0.084576,\ 0.274616), \qquad p(u_2) = (0.040503,\ 0.062980,\ 0.012474) > 0,$$
>    so $K_{42}$ is $\sigma_2$-admissible with a **$16.4\times$ ratio swing** in $u_d^* := \ln(p_d(u_2)/p_d(u_1)) = (-2.35545,\ -0.29483,\ -3.09173)$, and exact closed-form Galois affinity $\Phi_s(K_{42}) = 14\sum_{d=1}^3 p_d(u_1)^{1-s} p_d(u_2)^s < \Phi_s(C_7)^2$ (`10.494327 < 10.59348` at $s = 0.02$).
> 4. **Massive Failure of `Thm R12` Condition `(★x)` (`numerical` `clarabel`):** At the exact Galois saddle $a^*(s) = e^{s u^*}$,
>    - $s = 0.02$: $\vartheta(K_{42}, a^*) = 10.511882$ vs $h_{F_{K_{42}}}(a^*) = 10.494355$ (**`GAP = +0.01753`, `GAP/s^2 = 43.82`**);
>    - $s = 0.05$: $\vartheta(K_{42}, a^*) = 9.854358$ vs $h_{F_{K_{42}}}(a^*) = 9.774796$ (**`GAP = +0.07956`, `GAP/s^2 = 31.82`**);
>    - $s = 0.10$: $\vartheta(K_{42}, a^*) = 8.925000$ vs $h_{F_{K_{42}}}(a^*) = 8.695584$ (**`GAP = +0.22942`, `GAP/s^2 = 22.94`**).

**NOW COMES THE CRUCIAL CATCH THAT REPAIRS `H2` (BOTH `P3.2-C` AND `P5.1-T1` MISSED THIS!):**  
In Phase 1 (`P5.1` & `P3.2-C`), we proposed testing `(★x)` on $K_{42}$ as a witness that $\Phi_s(K_{42} \boxtimes K_{42}) > \Phi_s(K_{42})^2$! **THAT INFERENCE IS FALSE!** Even though `(★x)` fails by `+43.8 s^2` on $K_{42}$, **`Phi_s` IS STILL IDENTICALLY MULTIPLICATIVE ON $K_{42} \boxtimes K_{42}$**:

> **Theorem R12-Sym (Orbit-Invertible Multiplicativity of Galois Affinity — `[proved]`):**  
> Let $G, H$ be induced $\vartheta$-tight subgraphs of $C_7^{\boxtimes a}, C_7^{\boxtimes b}$ (or any vertex-transitive $\vartheta$-tight hosts with optimal duals $K_1, K_2$). Let $K_G := K_1|_{V(G)}$, $K_H := K_2|_{V(H)}$ be their principal submatrix Lovász duals, and let $M_G(u_1), M_G(u_2)$ and $M_H(u_1), M_H(u_2)$ be their $\mathrm{Aut}(G)$- and $\mathrm{Aut}(H)$-orbit-collapsed matrices at $u_1$ and $u_2 = \sigma_2(u_1)$. **If all four orbit matrices $M_G(u_1), M_G(u_2), M_H(u_1), M_H(u_2)$ are invertible**, then for **every** $s \in [0, 1]$:
> $$\Phi_s(G \boxtimes H) \;=\; \Phi_s(G)\,\Phi_s(H)$$
> **even if condition `(★x)` of `Theorem R12` fails strictly on $G$ and $H$!**

*Proof (7 lines, complete):*
1. Since $\vartheta(G) K_G - J_{|G|} \succeq 0$ (principal submatrix of $\vartheta_7^a K_1 - J_{7^a} \succeq 0$), for any $Y = \begin{pmatrix} 1 & x^\top \\ x & W \end{pmatrix} \in \mathrm{TH}(G)$ with $x \in F_G$ ($\mathbf{1}^\top x = \vartheta(G)$), we have $W \succeq x x^\top$, $\langle K_G, W \rangle = \mathbf{1}^\top x = \vartheta(G)$, and $\langle \vartheta(G) K_G - J_{|G|}, W \rangle = \vartheta(G)^2 - \mathbf{1}^\top W \mathbf{1} \ge 0$ while $\mathbf{1}^\top W \mathbf{1} \ge (\mathbf{1}^\top x)^2 = \vartheta(G)^2$. Thus $\langle \vartheta(G) K_G - J_{|G|}, x x^\top \rangle = 0$, forcing $K_G x = \mathbf{1}$ for **every** $x \in F_G$.
2. Applying the identical argument to $K_G \otimes K_H$ on $G \boxtimes H$ forces $(K_G \otimes K_H) X = \mathbf{1}$ for every $X \in F_{G \boxtimes H}$. Since $A_{G \boxtimes H} = \mathrm{aff}(F_{G \boxtimes H})$ obeys the same $\mathbb{Q}(u_1)$-linear equations, Galois conjugation gives $(K_G^{\sigma_2} \otimes K_H^{\sigma_2}) Z = \mathbf{1}$ for every $Z \in Z_{G \boxtimes H} = A_{G \boxtimes H}^{\sigma_2} \cap \mathbb{R}_{\ge 0}^{|G||H|}$.
3. For any $(X, Z) \in F_{G \boxtimes H} \times Z_{G \boxtimes H}$, let $(\bar{X}, \bar{Z})$ be its average over $\mathrm{Aut}(G) \times \mathrm{Aut}(H)$. By joint concavity and symmetry invariance of $(X, Z) \mapsto \sum X_{uv}^{1-s} Z_{uv}^s$, we have $\sum X_{uv}^{1-s} Z_{uv}^s \le \sum \bar{X}_{uv}^{1-s} \bar{Z}_{uv}^s$.
4. The orbit averages $(\bar{X}, \bar{Z})$ solve $(M_G(u_1) \otimes M_H(u_1)) \bar{X} = \mathbf{1}$ and $(M_G(u_2) \otimes M_H(u_2)) \bar{Z} = \mathbf{1}$. Since the tensor product of invertible matrices is invertible, $\bar{X} = x_G^* \otimes x_H^*$ and $\bar{Z} = z_G^* \otimes z_H^*$ are **unique**.
5. Therefore $\Phi_s(G \boxtimes H) \le \sum (x_{G,u}^* x_{H,v}^*)^{1-s}(z_{G,u}^* z_{H,v}^*)^s = \Phi_s(G)\Phi_s(H) \le \Phi_s(G \boxtimes H)$. $\square$

**Application to $K_{42}$ (`computer-assisted (exact)`):** We computed $\det M_{K_{42}}(u_1) = 2.064846 \neq 0$ and $\det M_{K_{42}}(u_2) = 1158.788342 \neq 0$. Therefore **`Phi_s(K_{42} \boxtimes K_{42}) == Phi_s(K_{42})^2` identically for all $s \in [0, 1]$**!

---

### 1.3 Sharp Repaired Target of `H2` & Mandatory `G_27` Negative Control

`Theorem R12-Sym` plus our 1-vertex deletion check on $G_{48} := C_7^{\boxtimes 2} \setminus \{(0,0)\}$ (where $\operatorname{rank} M_{48}(u_1) = 6 < 9$ IS rank-deficient, **yet** `Phi_s(G_48) = Phi_s(C_7)^2` because a Galois-proportional ray $z = c x$ still survives!) yields the **exact two-condition sieve** for any genuine `R12`-breaking gadget $G$:

1. **Candidate Class A — Asymmetric Non-Proportional Orbit-Rank-Deficient Cores $G \subset C_7^{\boxtimes 2}$ (42–46 vertices, trivial or small $\mathrm{Aut}(G)$):** Delete an **asymmetric** subset $D \subset \mathbb{Z}_7^2$ ($|D| \in \{4, 5, 6, 7\}$, e.g., $D = \{(0,0),(1,1),(2,2),(3,3),(4,4),(5,5)\}$ with 6 diagonal vertices deleted, or 6 diagonal + 1 off-diagonal vertex!) such that:
   - $\vartheta(G) = \vartheta_7^2$ (exact SDP check),
   - **Non-Galois-proportional:** $\Phi_s(G) < \Phi_s(C_7)^2$ (checked directly by Clarabel power-cone program on $M_G(u_1) x = \mathbf{1}, M_G(u_2) z = \mathbf{1}$!), AND
   - **Orbit-rank-deficient:** $\operatorname{rank}(M_G^{\mathrm{Aut}}(u_1)) < \#\text{orbits}(G)$ (so `Thm R12-Sym` does NOT pin $\bar{X}$ to $x^* \otimes x^*$ — note on $K_{42}$ itself, the full $42 \times 42$ matrix $K_{K_{42}}(u_1)$ has rank **`25 < 42`**, so breaking its 28-element symmetry immediately unlocks a `17`-dimensional nullspace!).
2. **Candidate Class B — Directly $\sigma_2$-Inadmissible $\vartheta$-Cores ($Z_G = \emptyset$, Escape #1 of `r7_tight_fill.md` L650):** Any induced $\vartheta$-tight subgraph $G \subset C_7^{\boxtimes 2}$ or $G \subset Q_H$ (`49v`, $\vartheta = \vartheta_7^3/7$) or $G \subset G_{\mathrm{deg22}}$ (`49v`, `MELODY`) whose conjugate linear system $\{z \ge 0 : K_G(u_2) z = \mathbf{1}\}$ is **LP-infeasible** in `highspy` (exact Farkas certificate of infeasibility!). *Wait:* if even ONE such inadmissible $\vartheta$-core $G$ exists, it breaks $D_{\mathrm{Gal}}$ on **ONE copy** (no product $G \boxtimes H$ needed!).
3. **Candidate Class C — Non-Linearly-Disjoint Complex-Extension Gadgets (Escape #3):** Induced supergraphs/subgraphs $G$ whose $\vartheta(G)$ satisfies an algebraic equation over $\mathbb{Q}(u_1)$ with negative $\sigma_2$-discriminant (checked via minimal polynomial of $\vartheta(G)$ over $\mathbb{Q}(u_1)$).

**MANDATORY `G_27` NEGATIVE CONTROL (`proved` + `computer-assisted (exact)`):**
- On Haemers $G_{27}$ (`calibration_suite.py`, $\alpha = 6$, $\mathrm{minrk}_{\mathbb{F}_2} = \mathrm{minrk}_{\mathbb{R}} = 7 < 9 = \vartheta(G_{27})$), choosing $F_1 = \mathcal{H}_f^{\mathbb{F}_2} \in \Delta(\mathcal{G})$ in **`Thm BD-Fin`** produces an explicit, exact, finite monotone $\vartheta$-derivation $D_{\mathrm{Haemers}}$ satisfying:
  $$D_{\mathrm{Haemers}}(G_{27}) \;=\; 9\ln\!\frac{7}{9} \;=\; -2.26183072 \;<\; 0, \qquad D_{\mathrm{Haemers}}(C_7) \;=\; \vartheta_7\ln\!\frac{3.5}{\vartheta_7} \;=\; +0.17746350 \;>\; 0.$$
- **Non-Negotiable Soundness Gate for `H2`:** Any Farkas derivation LP built from candidate $\vartheta$-tight cohomomorphisms MUST pass **BOTH**:
  - *(Negative control)* Including `G_27` and its $\vartheta$-tight subgraphs/products MUST remain **strictly feasible with $D(G_{27}) < 0$** (if $D(G_{27}) \ge 0$ is ever forced, the relation set contains an invalid cohomomorphism or non-$\vartheta$-tight relation!).
  - *(Positive control)* On $C_5$, the single tight relation $5\cdot K_1 \le C_5^{\boxtimes 2}$ yields $0 = 5 D(K_1) \le 2\sqrt{5}\,D(C_5) \implies D(C_5) \ge 0$ immediately!

---

### 1.4 Standalone Phase 3 Kill-Test Spec (`KT-H2` — `clarabel` + `highspy` + `fractions`, ~30–120s)

All runs single-threaded (`threads=1`, `-B -W error`, dense `float64` $N \le 500$):
1. **Stage 1 (Exact `K_42` Verification & `Thm R12-Sym` Benchmark, `< 5s`):** Independently re-verify $K_{42} = C_7^{\boxtimes 2} \setminus \Delta_7$ in exact `Fraction` arithmetic over $\mathbb{Q}[u]/(u^3-2u^2-u+1)$ (`row3 = [1,0,0]`, `14*sum = vt7^2`), exact `clarabel` `TH(K_42) = vt7^2`, `highspy` $\bar\chi_f(K_{42}) = 12$, exact $\det M(u_1) \neq 0, \det M(u_2) \neq 0$, and exact rational block-circulant ($6 \times 6$ Fourier blocks!) PSD verification of $Y^* \in \mathrm{TH}(K_{42})$.
2. **Stage 2 (Class A & Class B Gadget Sieve on $C_7^{\boxtimes 2}$, `Q_H`, and `MELODY` deg-22, ~20–60s):**
   - Generate asymmetric $\vartheta$-tight deletions $G = C_7^{\boxtimes 2} \setminus D$ ($|D| \in \{4, 5, 6, 7\}$, e.g., $D = \Delta_7 \setminus \{(0,0)\}$ (`43v`), $\Delta_7 \setminus \{(0,0),(1,1)\}$ (`44v`), plus random/structured asymmetric 6–7-vertex deletions checked for $\vartheta(G) = \vartheta_7^2$ via `clarabel`) AND 1..7-vertex $\vartheta$-tight deletions of `Q_H` (`49v`, $\vartheta = \vartheta_7^3/7$) and `MELODY` (`49v`).
   - **Class B (0.01s per graph via `highspy`):** Test LP feasibility of $\{z \ge 0 : K_G(u_2) z = \mathbf{1}\}$. Any infeasible witness is an **EXACT $\sigma_2$-inadmissible $\vartheta$-core** (rational Farkas dual certificate!) — immediately breaking $D_{\mathrm{Gal}}$ on ONE copy!
   - **Class A (`clarabel` power cone, `approx=False`):** For every asymmetric $\vartheta$-core with $\operatorname{rank} M_G^{\mathrm{Aut}}(u_1) < \#\text{orbits}$, compute $\Phi_s(G)$ (checking non-proportionality $\Phi_s(G) < \Phi_s(C_7)^2$) AND compute the **orbit-collapsed product program** $\Phi_s(G \boxtimes G)$ (keeping $\#\text{orbits}^2 \le 400 \le 500$!) to test for **genuine strict supermultiplicativity $\Phi_s(G \boxtimes G) > \Phi_s(G)^2 + 10^{-5}$**!
3. **Stage 3 (Farkas Derivation LP + Mandatory `G_27` / `C_5` Controls, ~20–40s):**
   - If Stage 2 discovers a Class B inadmissible core OR a Class A strictly supermultiplicative pair $(G_1, G_2)$, search via `highspy` for exact $\vartheta$-tight cohomomorphisms linking $\{K_1, C_7, C_7^{\boxtimes 2}, G_1, G_2, G_1 \boxtimes G_2\}$, verify every relation's exact cohomomorphism & $\vartheta$-tightness independently, and solve the exact rational Farkas LP testing whether $D(C_7) \ge 0$ is forced — **simultaneously running the `G_27` negative control (`D(G_27) < 0` MUST stay feasible) and `C_5` positive control (`D(C_5) \ge 0` MUST be forced)**!
- **Decisive Falsifier:** If NO tested asymmetric core of $C_7^{\boxtimes 2}$ / `Q_H` / `MELODY` is $\sigma_2$-inadmissible AND every orbit-rank-deficient non-proportional core satisfies $\Phi_s(G \boxtimes G) = \Phi_s(G)^2$ to `< 1e-6` (or no non-trivial tight cohomomorphisms exist into $G_1 \boxtimes G_2$), then `H2` gives concrete quantitative evidence closing the last finite `R12` door (proving Branch A must be strictly infinite).

---

## 2. Co-Lead Repair of `H4` (`P4.1-B` Lower $\oplus$ `P5.1-T2`) — Weighted-Pentagon Lower Prong on $P^*/P_R$ with Corrected Ocean Thresholds (`REPAIRED`)

### 2.1 Zero-Excuse Correction of Opus 5.5 Lemma `L5`

Opus 5.5 caught a critical threshold error shared by both `P4.1` and `P5.1` (`AUDIT_A` §3 `L5`): **`367.54938007 = C23^5`, NOT `Ocean^5`!** We acknowledge this error plainly and adopt the exact verified Ocean thresholds (`computer-assisted (exact)`):

| Graph | Embedding into $C_7^{\boxtimes 5}$ (`Thm D2`) | Certified $\vartheta_w$ | Old `C23^5` Threshold | **Corrected `Ocean^5` Threshold** | Live Margin Below $\vartheta_w$ | Max Implied $\Theta(C_7)$ Rate |
|---|---|---:|---:|---:|---:|---:|
| **$P^* = C_5[359, 19, 8, 8, 348]$** | $P^* \le H_6[w] \le C_7^{\boxtimes 5}$ | `367.58855779` | `367.54938007` | **`367.55960377`** | **`0.02895402`** (`7.88e-5`) | `3.25891022` |
| **$P_R = C_5[327, 316, 8, 8, 19]$** | $P_R \le R[w] \le G_{678} = G_{710} - 32K_1$ | `335.590362` (`+32 = 367.590362`) | `335.54938007` | **`335.55960377`** | **`0.03075823`** (`9.17e-5`) | **`3.25891342`** |

**Scope & Rigor Corrections Adopted from Opus 5.5:**
1. The upper prong of `P4.1-B` (`TH`-face variance SDP) is retired per Opus 5.5 `L7` (an inequality holding on the entire `TH` face cannot yield a gap below $\vartheta_w$). `H4` is strictly the **lower-bound / constructive weighted-pentagon prong** (with failure/stalling below $\vartheta_w$ at $k > M$ serving as sharp empirical fuel for non-conic Branch-B studies of Marton's 1993 problem).
2. Our Phase 1 `P5.1` trade-off $\delta(\eta) < \frac{8}{25}\frac{\Delta v(\eta)}{1+\Delta v(\eta)} t^2$ is tagged strictly `proved` **only to $O(t^2)$ (infinitesimal tilt)**; at macroscopic $t = \Theta(1)$ (the $P^*/P_R$ regime), all claims are governed by **direct exact independent-set weight sums** $w(S_k)^{1/k}$ with **zero uncharged thinning or padding overhead** (every witness $S_k \in \mathcal{I}(P_R^{\boxtimes k})$ transfers directly via supermultiplicativity and `Thm D2`!).

---

### 2.2 New Live Small-$M$ Phase-Transition Discovery: Exact $k = 3$ Beat Witness for ALL $M \ge 4$

To execute Opus 5.5's exact diagnostic gate (*"does the rate on $C_5[M, 1, 1, 1, M]^{\boxtimes k}$ climb past $(M^2+2M+2)^{1/2}$ as $k$ crosses $M$?"*), we ran exact `highspy` `kOptimal` MILPs (`0` conflicts verified) at $k = 1, 2, 3$ for $M \in \{2, 3, 4, 5\}$ (`computer-assisted (exact)`):

| $M$ | $\vartheta_w(C_5[M,1,1,1,M])$ | $\vartheta_w - (M+1)$ | $k = 1$ (`OPT`) | $k = 2$ (`OPT`) | **$k = 3$ (`OPT`)** | Beats $k = 2$? | $k = 3$ Heavy Marginals $(p_0, p_4)$ |
|---:|---:|---:|---:|---:|---:|---|---|
| `2` | `3.196558` | `0.196558` | `3.000000` | `3.162278` | `3.141381` | No (odd dip) | `(0.301, 0.323)` |
| `3` | `4.187159` | `0.187159` | `4.000000` | `4.123106` | `4.121285` | Almost (`-0.0018`) | `(0.343, 0.371)` |
| **`4`** | `5.182906` | `0.182906` | `5.000000` | `5.099020` | **`5.104469`** | **YES (`+0.00545`!)** | `(0.341, 0.431)` |
| **`5`** | `6.180479` | `0.180479` | `6.000000` | `6.082763` | **`6.091199`** | **YES (`+0.00844`!)** | `(0.170, 0.642)` |

> **Proposition H4.1 (Exact Switched-Heavy-Letter $k = 3$ Family Beating $k = 2$ for ALL $M \ge 4$ — `[proved]` + `[computer-assisted (exact)]`):**  
> The explicit 10-word independent set $S_3 \subset C_5^{\boxtimes 3}$ given by
> $$S_3 = \bigl\{(4,4,4),\ (0,1,0),\ (4,0,2),\ (2,0,4),\ (3,2,0),\ (2,0,1),\ (0,3,1),\ (4,2,3),\ (1,3,4),\ (2,3,2)\bigr\}$$
> is conflict-free in $C_5^{\boxtimes 3}$ (verified `0` conflicts) and achieves exact polynomial weight on $C_5[M, 1, 1, 1, M]^{\boxtimes 3}$:
> $$w(S_3) \;=\; M^3 + 3 M^2 + 5 M + 1 \;=\; (M + 1)^3 + 2M.$$
> Consequently, for **every** $M \ge 4$ (including $P^*$'s $M \approx 359$ and $P_R$'s $M \approx 327$!),
> $$w(S_3)^{1/3} \;=\; M + 1 + \frac{2}{3 M} + O(M^{-2}) \;>\; M + 1 + \frac{1}{2 M} + O(M^{-2}) \;=\; (M^2 + 2M + 2)^{1/2} \;=\; \alpha_w\bigl(C_5[M,1,1,1,M]^{\boxtimes 2}\bigr)^{1/2}!$$

**Exact Structural Mechanism Extracted From $S_3$ (Blueprint for General $k$ & $P_R$):**
- In the trivial $(M+1)^3$ packing (`{(4,4,4), (2,4,4), (4,2,4), (4,4,2), ...}`), every heavy word uses ONLY vertex `4` separated by `2`.
- $S_3$ breaks the single-heavy-letter cage by **flipping heavy coordinates from `4` to `0` guarded by the asymmetric separator `1` (`1 ≁ 4`)** — specifically `(0, 1, 0)` (weight $M^2$) separates from `(4, 4, 4)` via coordinate 2 (`1 ≁ 4`) and from `(4, 0, 2), (2, 0, 4)` via `2 ≁ 0`!
- That single heavy-letter flip unlocks **`+2M` extra weight-$M$ words** (`5` instead of `3`) using BOTH asymmetric edges `1 ≁ 4` and `3 ≁ 0` simultaneously!
- **Crucial Scaling Question for `KT-H4`:** At $k = 1, 2, 3$, the excess coefficient of $M^{k-2}$ climbs `0 -> 1/2 -> 2/3` (`c_k / k`). To reach $\vartheta_w(C_5[M,1,1,1,M]) = M + 1 + (3 - 2\sqrt{2})$ (a **constant** `+0.17157`, NOT $O(1/M)$!), the switched-heavy-letter family at $k \sim M$ MUST sustain exponential growth in the number of mutually compatible switched heavy backbones $\{0, 4\}^k$ guarded by sparse $\{1, 2, 3\}$ separators so that the rate crosses over into the balanced $p_0 \approx p_4 \approx 1/2$ phase!

---

### 2.3 Standalone Phase 3 Kill-Test Spec (`KT-H4` — Co-Aligned with Chair 4, `highspy` + `clang -O3`, ~60–180s)

All runs single-threaded (`threads=1`, `-B -W error`):
1. **Stage 1 (Exact $k = 4$ & $k = 5, 6$ Small-$M$ Phase-Transition Sweep on $C_5[M,1,1,1,M]^{\boxtimes k}$, $M \in \{2, 3, 4, 5\}$):**
   - At $k = 4$ (`625` vertices): solve **exact `kOptimal`** via `highspy` (warm-started from $I_5 \times I_5$ and $S_3$-lifts, exploiting coordinate-permutation + $(0 \leftrightarrow 4, 1 \leftrightarrow 3)$ flip symmetry to kill the 5s timeout we saw earlier!). Record exact $\alpha_w^{1/4}$, excess $\alpha_w^{1/4} - (M+1)$, and empirical $(p_0, p_4, p_{123})$.
   - At $k = 5$ (`3,125` vertices) and $k = 6$ (`15,625` vertices, specifically where **$k > M$** for $M = 2, 3, 4, 5$!): run fast single-threaded C99 weighted BLS + `highspy` cavity MILP (warm-started from switched-heavy-letter seeds generalizing $S_3$!).
   - **Pass / Kill Criterion:** Measure the gap ratio $\eta(M, k) := \frac{\alpha_w^{1/k} - (M+1)}{\vartheta_w - (M+1)} \in [0, 1]$ as $k$ crosses $M$:
     - *Pass (Climb):* $\eta(M, k)$ climbs monotonically past $k = 2, 3$ toward `1` as $k$ crosses $M$, with balanced heavy marginals $p_0, p_4 \to 1/2$ and a transferable switched-heavy-letter rule!
     - *Kill / Dual Pivot:* If even for $M = 2$ (where $k = 4, 5, 6 \ge 2M$ is already **deep** in the $k \gg M$ regime!) exact $\alpha_w(C_5[2,1,1,1,2]^{\boxtimes k})^{1/k}$ stalls well below $\vartheta_w = 3.196558$ (e.g., stuck below `3.17`), that is a crisp quantitative falsification of the $P^*/P_R$ Ocean-breaking route (feeding directly into Branch-B Marton gap research!).
2. **Stage 2 (Direct $P_R = C_5[327, 316, 8, 8, 19]$ Switched-Heavy-Letter Lift Test vs. Corrected `335.559604`):**
   - Lift the winning switched-heavy-letter structure extracted from Stage 1 onto $P_R^{\boxtimes k}$ (`k = 4, 5, 6, 8`, single-threaded C99 weighted BLS + exact conflict verification, explicitly pricing 100% of weights inside exact `int128` / `Python int` sums). Compare directly against `Move 141`'s `335.169887` (`+32 = 367.169887`) and the **corrected Ocean threshold `335.559604`** (`+32 = 367.559604`)!

---

## 3. Build-or-Bury Decision on `H7` (`P5.3-A` — Non-Expanding `RESET.md` Encoder): **`BURIED`**

Opus 5.5 (`AUDIT_A` §1, `P5.3`) and Coordinator (`#29`) gave a clear binary standard for `H7`: either write down a **100% explicit, concrete family of non-expanding hierarchical `RESET.md` encoders** $f_m : (\mathbb{F}_7^3)^m \to \mathbb{F}_7^{k_m}$ that survives basic `m = 2, 3, 4` calibration, **or honestly bury `H7`**.

### 3.1 Quantitative Proof of the $5.55^m$ Conflict-Suppression Wall & Explicit `m = 2` Test

1. **Exact Asymptotic Degree Scaling (`proved`):** In `RESET.md` L24–33, reaching $\Theta(C_7) = \vartheta_7$ requires suffix ratio $k_m/m \to \rho = 3\log 7/\log \vartheta_7 - 3 \approx 1.8677695$.
   - On the full physical input space $(\mathbb{F}_7^3)^m$, each input word has $3^{3m} = 27^m$ closed confusable neighbors; on the `MELODY` deg-22 board $(\mathbb{F}_7^2)^m$, each board has $23^m$ closed confusable neighbors.
   - Under any map whose outputs equidistribute across $\mathbb{F}_7^{k_m}$ on confusable differences (including generic low-degree polynomials over $\mathbb{F}_7$ by Weil/Deligne character-sum bounds — the exact nonlinear analogue of `Thm D8-6` in `D8_THETA_LIN_SUBSET_SUM.md` L136–156!), the expected conflict degree in $\Gamma_{f_m}$ blows up exponentially:
     $$\overline{d}_{\mathrm{phys}}(m) \;=\; 27^m (3/7)^{\rho m} \;=\; \mathbf{5.5536^m}, \qquad \overline{d}_{\mathrm{board}}(m) \;=\; 23^m (3/7)^{\rho m} \;=\; \mathbf{4.7308^m}.$$
   - Driving $\chi(\Gamma_{f_m})$ down to $e^{o(m)}$ therefore demands an **exponential $5.55^m$-fold (or $4.73^m$-fold) destructive cancellation of conflict edges**.
2. **Direct Single-Threaded Test of Explicit Linear & Nonlinear `MELODY` Encoders at $m = 2, k = 3$ (`2,401` Board States, `computer-assisted (exact)` graph construction + greedy IS):**
   At $m = 2, k = 3$ (`3m + k = 9`, random expected board conflict degree $(23^2 - 1)(3/7)^3 = \mathbf{41.56}$; beating Ocean requires full-fiber board $\alpha(\Gamma_F) \ge 847/2401$ = density `0.3528`):
   - **Linear (`F_lin`):** `(a1+2a2, b1+3b2, a1+b1+a2+4b2) mod 7` $\to$ `|E| = 43,218`, `avg_deg = 36.00`, `max_deg = 36`, greedy $\alpha = 258/2401$ (`dens = 0.1075`), full-fiber $C_7^9$ size `12,642` (**rate `2.8560`**).
   - **Nonlinear Quadratic Chiral (`F_nl_quad`):** `(a1+2b2+a2*b1, b1+3a2+a1*a2, a2+2b1+b1*b2) mod 7` $\to$ `|E| = 50,295`, **`avg_deg = 41.90`** (worse than random `41.56`!), `max_deg = 74`, greedy $\alpha = 244/2401$ (`dens = 0.1016`), rate **`2.8383`**.
   - **Nonlinear Cubic Chiral (`F_nl_cubic`):** `(a1+2a2+a1^2*b2, b1+3b2+b1*a2^2, a1+3b1+2a2+b2+a1*b2) mod 7` $\to$ `|E| = 47,784`, `avg_deg = 39.80`, `max_deg = 59`, greedy $\alpha = 246/2401$ (`dens = 0.1025`), rate **`2.8409`**.
3. **Why Hierarchical Scheduling Alone Does Not Supply an Encoder:** While a dyadic/triadic cut-width schedule ($s_0 = 1$ local check per board + $w_\ell \sim c\cdot(3/2)^\ell$ inter-cluster checks at level $\ell$ converging to $1 + \sum w_\ell/2^\ell = \rho$) formally violates `B165` expansion and `B106` fixed pathwidth while keeping every cluster's total incident checks $> \rho|U|$, **we have NO explicit algebraic rule for those $w_\ell$ checks that suppresses the $4.73^m$ Weil-pseudorandom conflict degree** (beyond `RESET.md`'s non-constructive translation-cover converse, which already presupposes a $\vartheta_7$-rate code).
4. **Honest Verdict:** **`H7` is BURIED.** Do not spend Phase 3 compute on `H7`.

---

## 4. Clean Retirement Ledger (`P5.2` & `P5.3-B` — `BURIED / RETIRED`)

We accept Opus 5.5's kills of `P5.2` and `P5.3-B` completely, with zero excuses:
1. **`P5.2` (Multiscale Greenfeld–Tao "Sudoku-Phase" Plotkin Doubling) — `BURIED`:** As Opus 5.5 proved (`AUDIT_A` `L4`), `(C1)–(C2)` over a packing's own projection $U = \pi_1(\mathcal{P})$ is identically the definition of an independent set in $\mathbb{T}_{3.5}^{2d}$; without an explicit constructive fiber-assignment rule carrying a provable $\gamma_k$ lower bound, the template constrains nothing, and constant $\gamma_*$ only gives a finite boost (`Lemma T36-2.2a`). Any concrete finite search at $d = 6, 8, 10$ against `1,198 / 12,722 / 135,101` belongs cleanly inside `Q2`, not as an asymptotic tower claim.
2. **`P5.3-B` (`DEEPEST_HOLE` $u_1$-Tilted Iterative Absorption / Moser–Tardos) — `BURIED`:** As Opus 5.5 proved (`AUDIT_A` §2 `P5.3`), any finite covering-radius witness IS already a code whose rate is read directly from $|I|$, beating Ocean via $r_d/d < 0.011140$ requires $d \ge 90$ (unverifiable finitely), and Moser–Tardos requires dependency degree $D \ll 1/p$ whereas the box-covering dependency degree is $\ge 3^n$ with no stated law achieving per-hole failure probability $\le 3^{-n}$.

---

## 5. Final Prioritized Phase 3 Handoff (Branch-A Survivors Only)

1. **Priority 1 (Rank `#2` overall) — `KT-H2` (`H2`: Non-Proportional Asymmetric / Inadmissible Gadget-Pair Fritz Derivation Door):**
   - Execute Stages 1–3 of §1.4 (`clarabel` + `highspy` + `fractions`), anchored by `Thm BD-Fin` (unconditional finiteness), `Prop H2.1` ($K_{42} = C_7^{\boxtimes 2} \setminus \Delta_7$ in $\mathbb{Q}(u_1)$), `Thm R12-Sym` (ruling out orbit-invertible cores like $K_{42}^{\boxtimes 2}$ despite `(★x)` failure!), and the mandatory `G_27` negative control ($D_{\mathrm{Haemers}}(G_{27}) = -2.2618 < 0$).
2. **Priority 2 (Rank `#4` overall) — `KT-H4` (`H4`: Weighted-Pentagon Lower Prong on $C_5[M,1,1,1,M]^{\boxtimes k}$ & $P_R$):**
   - Execute Stages 1–2 of §2.3 (`highspy` + C99), building on `Prop H4.1`'s verified `k = 3` switched-heavy-letter beat (`(M+1)^3 + 2M`, beating $k = 2$ for ALL $M \ge 4$) and testing exact `k = 4..6` across $M = 2..5$ before porting to $P_R$ against the **corrected Ocean threshold `335.559604`** (`+32 = 367.559604`).
