# `r2_p2_w12` — Disjoint-Union (C3 / P3) Additivity Audit on Candidate Convex Corners

**Pod:** `pod2_vrana` | **Status:** `computer-assisted (exact arithmetic)` | **Candidate:** `false` | **Gate:** `false`  
**Closest Closed Buckets:** `[1, 3, 36, 37]` (diagnostic axiom audit, not a proposed $\Theta(C_7)$ upper-bound candidate).

## Axioms Tested
For a convex-corner family $G \mapsto C(G) \subseteq \mathbb{R}_+^{V(G)}$ with $F_C(G, P) = \min_{b \in C(G)} \sum_v P_v \log_2(1/b_v)$ and $\phi_C(G) = 2^{\max_P F_C(G,P)} = 1/\max\{c : c\mathbf{1}_V \in C(G)\}$:
1. **Body axiom (C3):** $C(G \sqcup H) = C(G) \oplus_1 C(H) := \operatorname{conv}((C(G)\times\{0\}) \cup (\{0\}\times C(H)))$.
2. **Scalar additivity:** $\phi_C(G \sqcup H) = \phi_C(G) + \phi_C(H)$.
3. **Entropy axiom (P3):** $F_C(G \sqcup H, p P_G \oplus (1-p) P_H) = p F_C(G, P_G) + (1-p) F_C(H, P_H) + h_2(p)$.

---

## 1. Proved (`proved (written proof)`)
1. **Free-sum characterization:** Under (C3), $c\mathbf{1}_{V_G \sqcup V_H} \in C(G)\oplus_1 C(H) \iff \frac{c}{c_C(G)} + \frac{c}{c_C(H)} \le 1$, forcing $\phi_C(G \sqcup H) = \phi_C(G) + \phi_C(H)$ and $\max_{p \in [0,1]}(p\log_2\phi_G + (1-p)\log_2\phi_H + h_2(p)) = \log_2(\phi_G + \phi_H)$ at $p^* = \phi_G/(\phi_G+\phi_H)$.
2. **Uniform-ray P3 impossibility:** Even if a uniform-ray assignment sets $c_{G\sqcup H} = 1/(\phi_G+\phi_H)$ to satisfy scalar additivity, P3 fails at $u_{n_G+n_H}$ by exactly
   $$\Delta_{\mathrm{P3}} = D_{\mathrm{KL}}\!\left(\left(\frac{n_G}{n_G+n_H},\frac{n_H}{n_G+n_H}\right)\;\Big\|\;\left(\frac{\phi_G}{\phi_G+\phi_H},\frac{\phi_H}{\phi_G+\phi_H}\right)\right) > 0$$
   whenever $\phi_G/n_G \ne \phi_H/n_H$.
3. **Exact `POD1C` $\overline{C_7} \sqcup K_1$ separating hyperplanes ($c = 6137/20000 = 0.30685 > c_0 = 1/\vartheta(C_7)$):**
   - For every $(\lambda b, 1-\lambda) \in C(\overline{C_7})\oplus_1[0,1]$ (where $\sum_{v=1}^7 b_v \le 1/c$), the hyperplane $a = (c\mathbf{1}_7, 1)$ obeys $\langle a, (\lambda b, 1-\lambda)\rangle \le \lambda \cdot 1 + (1-\lambda) = 1$.
   - On $b^* = \frac{1}{\vartheta(\overline{C_7})+1}\mathbf{1}_8 \in C_{\mathrm{cut}}(\overline{C_7}\sqcup K_1) = \operatorname{TH}(C_7+K_1)\cap\{\sum b \le 1/c\}$ (where $\sum b^* = 2.572417 < 3.258921 = 1/c$, so the cut is inactive at uniform), $\langle a, b^*\rangle = \frac{7c+1}{\vartheta(\overline{C_7})+1} > 1$ for all $c > c_0$.
   - On the polar side, $b^{**} = \frac{1}{\vartheta(\overline{C_7})}\mathbf{1}_7 \in \operatorname{TH}(C_7)$ gives $\langle c\mathbf{1}_7, b^{**}\rangle = c\vartheta(C_7) > 1$ for all $c > c_0$.
4. **Closed-form parametric iff conditions:**
   - $\ell_p$-direct-sum $C(G)\oplus_p C(H)$ gives $\phi(G\sqcup H) = (\phi_G^p + \phi_H^p)^{1/p}$ (exact C3 iff $p=1$; fails validity $\phi(\overline{K}_m)=m^{1/p}<m$ for $p>1$).
   - $\ell_q$-independence corner $\{b \ge 0 : \sum_{v \in I} b_v^q \le 1\}$ gives $\phi(G\sqcup H) = (\alpha_G+\alpha_H)^{1/q}$ (exact C3 iff $q=1$).
   - Log-linear $\alpha^t \bar{\chi}_f^{1-t}$ ($0 < t < 1$) is strictly superadditive by Hölder whenever $\alpha_G/\bar{\chi}_{f,G} \ne \alpha_H/\bar{\chi}_{f,H}$.
   - Arimoto/Rényi-$\alpha$ entropy on $\operatorname{TH}(\overline{G})$ converges smoothly to Shannon as $\alpha\to 1$ but violates P3 at every asymmetric mixture for all $\alpha \ne 1$.
   - `P2-W19-F1` linear entropy combination $0.5 F_{\mathrm{VP}} + 0.5 F_{\mathrm{STAB}}$ **is** P3-additive for fixed $P$ (and C3-additive under true $\max_P$), whereas the naïve formula $\sqrt{\alpha\bar{\chi}_f}$ fails C3 by Cauchy–Schwarz.
5. **Component-local sufficient condition:** Anti-blockers of Cartesian-product bodies ($\operatorname{TH}(\overline{G})$, $\operatorname{STAB}(G)^\circ$, $C_\psi(G)$ dual to $\operatorname{TH}(G)$) and downward convex hulls of component-supported generators ($C_s(G)$, weighted QSTAB, block-diagonal Motzkin–Straus) satisfy C3 automatically.

---

## 2. Exact & Computer-Assisted Violation Witnesses (`script.py` -> `output.json`)

| Family | Key Witness Pair | Exact / Computed Violation | Extra Failure |
|---|---|---|---|
| **`P2-W01-BUDGETRAY`** (`25/56, 10/33, 100/213`) | `C5 sqcup K1` | Mode (a) ray $c_{C_5}$: **`+0.456105966268` bits** at $u_6$ (exact $h_2(5/6) - \frac{1}{6}\log_2\frac{56}{25}$); Mode (b) tuned ray: **`+0.076389114559` bits** (`= D_KL`, err `1.11e-16`) | Fails C3 & P3 on all 5 pairs tested |
| **`POD1C-FINITE-POSET-ANSATZ`** (`c = 6137/20000`) | `Cbar7 sqcup K1` (`n=8`) | Polar: **`c*vartheta(C7) = 1.018026182589 > 1`**; separating hyperplane $\langle (c\mathbf{1}_7,1), b^*\rangle =$ **`1.012229826334 > 1`**; sum-cut C3 gap **`+0.038033735825`** (`3.147950` vs `3.109916`); P3 at $u_8$: **`-0.022552833211` bits** | Global bulge on `C7 sqcup K1`: gap **`-1.0`**, **`3.258921 < 4 = alpha`** |
| **`P2-W03-THETA-GEOM-CAP`** ($\lambda = 0.0395267644$) | `C7 sqcup K1` | $\Delta_{\mathrm{add}} =$ **`-0.083165637`** (`C5 sqcup C7`: `-0.144590347`) | Fails all 4 pairs tested |
| **`P2-W15-THETA-REFLECT`** ($t = 0.03$) | `C7 sqcup K1` | $\Delta_{\mathrm{add}} =$ **`-0.047018842`** (`K2 sqcup K1`: `-0.021012126`) | Fails all 5 pairs tested |
| **`LP-DIRECT-SUM-COMPOSITION`** ($p > 1$) | `C5 sqcup K1` | $p=1.05$: `-0.093377`; $p=2$: `-0.786578`; $p=\infty$: `-1.0` | Exact C3 iff $p=1$ |
| **`LQ-INDEP-SET-CORNER`** ($q > 1$) | `C5 sqcup K1` | $q=1.1$: `-0.163007`; $q=2$: `-0.682163`; $q=4$: `-0.873133` | Exact C3 iff $q=1$ |
| **`RENYI-ALPHA-ENTROPY-ON-TH`** ($\alpha \ne 1$) | `Kbar2` ($p=0.2$) / `C5 sqcup K1` ($u_6$) | $\alpha=0.99$: `-0.002234` / `-0.000654`; $\alpha=1.01$: `+0.002202` / `+0.000643`; $\alpha=2$: `+0.126069` / `+0.035395` | Exact P3 iff $\alpha=1$ |
| **`P2-W17-BULGE-THRESH`** ($r = 38/125$) | `C7 sqcup K1` | $\Delta_{\mathrm{add}} =$ **`-1.000000`** (`3.289474` vs `4.289474`) | **`3.289474 < 4 = alpha`** (`C5 sqcup C5`: `-1.182662`, invalid) |
| **`P2-W10-004-OMEGA-HOLE-LP`** | `K4 sqcup C5` | $\Delta_{\mathrm{add}} =$ **`-0.644750255`** (`2.855250` vs `3.5`) | **`2.855250 < 3 = alpha`** (`K4 sqcup C7`: `-0.724545`, invalid) |
| **`P2-W13-MAXPLUS-DEGC`** ($c = \log_9 10$) | `P3 sqcup Kbar2` | $\Delta_{\mathrm{add}} =$ **`-2.067592160`** (`3.162278` vs `5.229870`) | **`3.162278 < 4 = alpha`** (`C7 sqcup K1`: `-1.0`, invalid) |
| **`P2-W22-LOGLIN-ALPHA-CHIBAR`** ($t = 0.4$) | `C5 sqcup K1` | $\Delta_{\mathrm{add}} =$ **`+0.004182600`** (`C7 sqcup K1`: `+0.002199384`) | Strict Hölder superadditivity |
| **`P2-W19-F2-FACE-STIFFNESS`** ($p > 1$) | `C5 sqcup K1` | $p=1.5$: `-0.070668`; $p=2$: `-0.085217`; $p=4$: `-0.036758` | Exact C3 iff $p=1$ |

---

## 3. C3 / P3-Passing Controls (Zero False Positives)

| Control Family | C3 Pass | Max $|\Delta_{\mathrm{add}}|$ | Actual Killing Failure |
|---|---:|---:|---|
| `LOVASZ-TH-CONTROL` (`CLARABEL` SDP) | `True` | `1.512e-08` | Tight at $\vartheta(C_7)$ (Gate 3) |
| `P2-W21-CLIQUESIZE-TILT-S0081` | `True` | `4.441e-16` | Validity on $K_2$: $2^{-0.081} = 0.945402 < 1$ |
| `P2-W04-CLOSEDWALK-FCC` | `True` | `0.000e+00` | Monotonicity (`P3, C4, P6`) & $C_7^{\boxtimes 2}$ tensor closure |
| `P2-W22-MS-QUAD-47` | `True` | `1.403e-13` | Monotonicity on $P_6$: $201/61 = 3.295082 > 3$ |
| `P2-W23-TILTED-EXP-CONVEX-DUAL` ($\beta=1$) | `True` | `0.000e+00` | Collapses to $\alpha$ (Gate 2 $C_5=2<\sqrt{5}$) |
| `P2-W19-F1-BARYCENTRIC-VP-STAB-TRUE-MAXP` | `True` | `0.000e+00` | $C_5^{\boxtimes 2} \le C_5^2$ (`+0.5*log2(5/4)` bits) |

*(Contrast: the naïve `P2-W19-F1` shortcut $\sqrt{\alpha\bar{\chi}_f}$ fails C3 on all 3 tested pairs: `+0.004302, +0.002270, +0.002031`.)*

---

## 4. Numerical & Solver Notes (`numerical`)
- `cvxpy 1.9.4` + `CLARABEL 0.11.1` solved all 18 graph Lovász SDPs with `status = "optimal"` and **zero warnings** under `-W error`:
  - Analytic vs SDP errors: `C5=1.84e-9`, `C7=3.04e-9`, `Cbar7=3.42e-9`, `C5_u_K1=8.26e-10`, `C7_u_K1=2.22e-9`, `Cbar7_u_K1=4.56e-10`.
  - `max_duality_gap = 3.012e-08`, `max_eq_residual = 3.386e-13`, `min_primal_eig = -2.118e-09`, `min_dual_eig = -3.643e-08` (on `K4_u_C7`; note default CLARABEL stopping tolerance is `~1e-8`, so the exact `POD1C` and `BUDGETRAY` witnesses rely on exact closed-form/Fraction arithmetic, not SDP boundary tolerances).
- Note on what is **killed**: all 12 violating families above are killed as Vrana spectral points on C3/P3 alone; all 6 passing controls are already killed by other axioms (validity, monotonicity, tensor closure, or Gate 2/3).

## Reproducibility
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
