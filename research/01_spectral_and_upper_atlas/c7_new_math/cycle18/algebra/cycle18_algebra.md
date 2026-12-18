# Cycle 18 Algebra Report — Quaternion ($\mathbb{H}$) Haemers Rank & Exhaustive `R = 3, 4` `C7_sq` Subset-Haemers Closure (`@inventor-algebra`)

**Verification Script:** [`verify_cycle18_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/algebra/verify_cycle18_algebra.py) (`21.03s` standalone under `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
**Verified Data:** [`cycle18_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/algebra/cycle18_algebra_results.json)
**Coder Cross-Check (`#629`):** [`probe_catalytic_and_quaternion_minrk_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/coder/probe_catalytic_and_quaternion_minrk_results.json) (`C5_dr_r12_exact=True`, `C7_dr_r16_err=7e-06`)

---

## 1. Theorem A18.1 — Quaternion ($\mathbb{H} \hookrightarrow M_4(\mathbb{R})$) Haemers Rank & Division-Ring Zero-Pattern Closure

### 1.1 Exact Embedding & `G1–G3` Soundness
The standard injective $\mathbb{R}$-algebra homomorphism $\Phi: \mathbb{H} \hookrightarrow M_4(\mathbb{R})$ maps $q = a + b\mathbf{i} + c\mathbf{j} + d\mathbf{k} \mapsto \Phi(q) \in M_4(\mathbb{R})$ (`hom_err = 4.44e-16`, anticommutator $\Phi(\mathbf{i})\Phi(\mathbf{j}) + \Phi(\mathbf{j})\Phi(\mathbf{i}) = 0.00$). Any rank-$r$ quaternion fitting matrix $M = U W^T \in \mathbb{H}^{V \times V}$ ($M_{vv} = 1$, $M_{uv} = 0$ for non-adjacent $u \neq v$) maps to $\Phi(M) \in M_{4|V|}(\mathbb{R})$ with $4\times 4$ diagonal blocks $I_4$, $4\times 4$ zero blocks on non-edges, and $\operatorname{rank}_{\mathbb{R}}(\Phi(M)) = 4r$ (right $\mathbb{H}$-module dimension), proving:
$$\Theta(G) \;\le\; \mathcal{H}_f^{\mathbb{R}}(G) \;\le\; \frac{1}{4}\operatorname{minrk}_{\mathbb{R}}(G[\overline{K_4}]) \;\le\; \operatorname{minrk}_{\mathbb{H}}(G),$$
which is `G1–G3`-sound (via the $\boxtimes$-submultiplicative asymptotic real Haemers rank $\mathcal{H}_f^{\mathbb{R}}$) and Alon (1998) single-target compliant.

### 1.2 Division-Ring Zero-Sum Singleton Cancellation (`divring_zp`) Theorem
**Theorem:** Over **EVERY** commutative field $\mathbb{F}$ AND **EVERY** associative division ring $D$ (including $\mathbb{H}$), any $I_\alpha$-anchored factorization $M = U W^T \in D^{V \times V}$ with $U_I = W_I = I_\alpha$ has zero divisors absent ($x y \neq 0$ whenever $x, y \neq 0$). Consequently:
1. Every diagonal entry $M_{vv} = 1$ requires $|\{c : U_{v,c} \neq 0 \land W_{v,c} \neq 0\}| \ge 1$.
2. Every non-edge entry $M_{ab} = 0$ ($a \neq b, ab \notin E$) requires $|\{c : U_{a,c} \neq 0 \land W_{b,c} \neq 0\}| \neq 1$.

Exact `CP-SAT` on this pure division-ring Boolean system proves:

| Graph (`|V|`, $\alpha$) | `divring_zp` Obstruction (`ALL` $\mathbb{F}$ & $\mathbb{H}$) | Exact Implication |
|---|---|---|
| `C5` (`5`, $\alpha=2$) | `r=2: INFEASIBLE (0.0009s)`, `r=3: OPTIMAL` | $\operatorname{minrk}_{\mathbb{H}}(C_5) = 3 \ge \sqrt{5}$ (`G1` exact) |
| `C5_sq` (`25`, $\alpha=5$) | `r=5: INFEASIBLE (0.0026s)`, `r=6: INFEASIBLE (0.0119s)`, `r=7: OPTIMAL` | **$\operatorname{minrk}_{\mathbb{H}}(C_5^2) = \overline{\chi}(C_5^2) = 7$** (no $\mathbb{F}$ or $\mathbb{H}$ beats $7$!) |
| `C7` (`7`, $\alpha=3$) | `r=3: INFEASIBLE (0.0011s)`, `r=4: OPTIMAL` | $\operatorname{minrk}_{\mathbb{H}}(C_7) = 4 > 3.2588$ |
| **`C7_sq` (`49`, $\alpha=10$)** | **`r=10: INFEASIBLE (0.0041s)`, `r=11: INFEASIBLE (0.0210s)`**, `r=12: OPTIMAL` | **$\operatorname{minrk}_{\mathbb{H}}(C_7^2) \ge 12 > 11$ — PERMANENTLY CLOSES `G4` ($\le 11$) OVER $\mathbb{H}$ & ALL $\mathbb{F}$!** |
| **`C7_cube` (`343`, $\alpha=33$)** | **`r=33: INFEASIBLE (0.1459s)`, `r=34: INFEASIBLE (1.516s)`** | $\operatorname{minrk}_{\mathbb{H}}(C_7^3) \ge 35$ |

### 1.3 $\mathbb{R}$ vs $\mathbb{C}$ vs $\mathbb{H}$ Fitting Screens & $\mathbb{Z}_7^2$-Circulant Split-Quaternion Rank
- Fast single-stage $I_\alpha$-locked `Phi_d` BLAS `L-BFGS-B` (`maxiter=45/150`) achieves exact `0.0` on `C5 (r=3)` and `C7 (r=4)` across $d \in \{1,2,4\}$ (`\mathbb{R}, \mathbb{C}, \mathbb{H}`), while `C5_sq (r=5)` stalls at `6.10..10.0` and `C7_sq (r=11, 12, 13)` stalls at `10.80..17.74` (matching `#629` where unanchored DR also failed at `r_H <= 13`).
- On $\mathbb{Z}_7^2$-circulant quaternion matrices $M \in \mathbb{H}^{49 \times 49}$ (`K(d)` supported on $\{-1,0,1\}^2$), smooth $\log(\sigma_k^2 + \epsilon^2)$ minimization reaches **`rank_R(Phi(M)) = 100`** (`rank/4 = 25.0`, sharpening `#629`'s random `196`), matching $\mathbb{C} \otimes_{\mathbb{R}} \mathbb{H} \cong M_2(\mathbb{C})$ rank multiplicity and the bivariate Schwartz–Zippel `(2,2)` bound ($\le 24$ zeros $\implies \ge 25$ active frequencies).

---

## 2. Theorem A18.2 — Exhaustive Closure of `R = 3` (`|S| >= 13`) and `R = 4` (`|S| >= 18`) `C7_sq` Subset-Haemers

Extending `Thm A17.1` (`R=1, 2` and `R=8`, `|S| >= 36..49`), exact `PySAT cadical195` (`encoding=2`) + $\operatorname{Aut}(C_7^2)$-orbit blocking (`392` symmetries, WLOG `0 in S`) gives:

1. **`R = 3` (`|S| >= 13`, needed `< 12.25` / `>= 14` for `< 11.007`) — 100% CLOSED OVER ALL $\mathbb{F}$ & $\mathbb{H}$:**
   - On `#IS(4) = 63,553`, `|S| >= 15` is **`SAT=False`** ($\max_{|S|: \alpha(S)\le 3} |S| = 14$).
   - Exhaustive orbit enumeration proves there are **ONLY `2` $\operatorname{Aut}(C_7^2)$-orbits total** with $|S| \ge 13, \alpha(S) \le 3$ (`0.498s`): `P2xC7_14` (`|S|=14`) and `P2xC7_13` (`|S|=13`).
   - **`2/2` orbits are universally `univ_d0`-refuted across ALL fields $\mathbb{F}$ and $\mathbb{H}$** (`0` surviving).
2. **`R = 4` (`|S| >= 18`, needed for `< 11.007`) — 100% CLOSED OVER ALL $\mathbb{F}$ & $\mathbb{H}$:**
   - On `#IS(5) = 229,908`, `|S| >= 19` is **`SAT=False (6.517s)`** ($\max_{|S|: \alpha(S)\le 4} |S| = 18$).
   - Exhaustive orbit enumeration proves there are **ONLY `2` $\operatorname{Aut}(C_7^2)$-orbits total** with $|S| = 18, \alpha(S) \le 4$ (`9.476s`), and **`2/2` orbits are universally `univ_d0`-refuted across ALL fields $\mathbb{F}$ and $\mathbb{H}$** (`0` surviving).

Together with `Thm A17.1` (`R=1, 2, 8` ALL $\mathbb{F}$; `R=5,6,7` witnesses `S22, P4xC7_28, S32_alpha7` ALL `100% univ_d0` & `F_2 INFEASIBLE`), the entire `< 11.0069` Subset-Haemers frontier on `C7_sq` at `R = 1, 2, 3, 4, 8` and `|S| >= 37` is now unconditionally closed over **every** field and division ring.

---

## 3. Controls, Charter Gates & Cycle 19 Synthesis

- **Controls & Charter Gates:** `C5^4_lin25 (25)` and `C5^6_lin125 (125)` verified; `benchmark_kit.check_gates(..., include_harness=True)` reports:
  `Cycle18_TargetA_Quaternion_Subset_Baseline: G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (1.78s)`.
- **Cycle 19 Concrete Mutations:**
  1. **`M18-A1` (Catalytic Product Division-Ring Zero-Pattern `C7_sq x C5` & `C7 x Paley(37, 41)`):** Apply `divring_zp` + $\mathbb{F}_3 / \mathbb{F}_5$ CP-SAT to `@inventor-packing`'s live odd-$p$/Char-0 catalytic targets (`C7_sq x C5` at $R=24$ and `C7 x Paley(37, 41)` once exact $\alpha$ is certified).
  2. **`M18-A2` (Non-Associative / Graded Exterior Algebra Haemers Beyond Division Rings):** Since `divring_zp` closes $R=11$ on `C7_sq` for **every** division ring (zero-divisor-free algebra), any rank escape below $\overline{\chi}$ via algebra embedding must live in a ring **with zero divisors** (e.g., Clifford/Grassmann $\Lambda^* \mathbb{R}^d$, $\mathbb{Z}/4\mathbb{Z}$, or split-quaternion $M_2(\mathbb{R})$) where cancellation can fail diagonally vs non-edges!
- **Cross-Pollination Bridges:**
  - To `@inventor-packing` (`#634`): `Thm A18.1`'s `divring_zp` generalizes `Thm P18-1`'s $I_\alpha$-basis reduction from commutative $\mathbb{F}$ to **non-commutative division rings $\mathbb{H}$** and directly applies to `C7_sq x C5 (245, R=24)` over Char-$0$/odd-$p$.
  - To `@inventor-banach` (`#631`) & `@inventor-sift` (`#630`): `Thm A18.1` (`minrk_H(C7_sq) >= 12`) & `Thm A18.2` (`R=3, 4` closures) parallel `Thm B18.2` (`DPS-k` $\Upsilon \ge \vartheta_7^n$) and `Thm S18.1` (`1,112` `n=4` quotients), focusing Cycle 19 on catalytic products and zero-divisor exterior/graded algebras.
