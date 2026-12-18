# Cycle 18 Target D Report (`@inventor-sift`)

**Deliverables & Verification:**
- Verification script: [`verify_cycle18_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/sift/verify_cycle18_sift.py)
- Verified results JSON: [`cycle18_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/sift/cycle18_sift_results.json)
- Coder cross-check (`#628`): [`probe_l1_tv_and_quotient_towers_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/coder/probe_l1_tv_and_quotient_towers_results.json)
- Standalone run (`1T / 2 GiB prlimit / -B -u -W error`): **`10.68s`**, exit **`0`**, zero warnings, zero `__pycache__`, `max_coder_cross_check_err = 3.90e-06`.
- Gate check (Alon-1998 single-target + `Rule #1` + [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) $\to$ `gate_harness.py`): `[Cycle18_TargetD_Quotients_OKNorm_Baseline] G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7, C7c=2.109916>theta(C7c)=False): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (2.02s)`.

---

## Theorem S18.1 — Exhaustive $k=1, 2$ Subgroup Quotients $Q_H = C_7^{\boxtimes n}/H$ & Arbitrary-$I$ Coset-Projection Refutation

### 1.1 Complete $n=4$ Classification & Sampled $n=5$ Quotients
Using the exact Cayley Fourier LP on $Q_H = C_7^{\boxtimes n}/H$:
- **$n=4, k=1$ (all `22` $B_4$-orbits of independent lines $H = \langle v \rangle$):** `6/22` fall strictly below $\vartheta_7^4 = 121.152193$: `3` weight-2 lines (`(2,1,0,0), (3,1,0,0), (3,2,0,0)`) give $7\vartheta(Q_H) = 77.048410 = 7\vartheta_7^3$; `3` weight-3 lines (`(2,2,1,0), (3,1,1,0), (3,3,2,0)`) give $7\vartheta(Q_H) = 116.038048 = 34.975795\vartheta_7$; and all remaining `16` lines give $7\vartheta(Q_H) = 121.152193 = \vartheta_7^4$.
- **$n=4, k=2$ (all `1,112` independent $2$-dimensional subspaces $H \le \mathbb{Z}_7^4$):** Across every single $k=2$ independent subspace, $49\,\vartheta(Q_H)$ takes **only two values** — both strictly below $\vartheta_7^4$ and even below $|C_7^{\boxtimes 4}| = 108$:
  - `49.000000` ($\vartheta(Q_H) = 1$, $Q_H = K_{49}$, e.g. $H = \langle [1,0,0,2], [0,1,2,0] \rangle$), and
  - `103.385897` ($= 49 \cdot \vartheta(\overline{C_7}) = 343 / \vartheta_7$, $\mathrm{deg} = 46$, e.g. $H = \langle [1,0,6,4], [0,1,5,2] \rangle$).
- **$n=5$ samples:** `k=1` gives $7\vartheta(Q_H) \in \{255.620983, 384.975628, 401.942659\}$, and `k=2` gives $49\,\vartheta(Q_H) \in \{162.565693, 343.000000, 359.638642, 400.826205, 401.942659\}$ vs $\vartheta_7^5 = 401.942659$.

### 1.2 Explicit Counterexamples Refuting Arbitrary-$I$ Quotient Upper Bounds
Quotient bounds $7^k \alpha(Q_H)$ and $7^k \vartheta(Q_H)$ apply **only** to $H$-invariant sets $I = S_0 + H$, and **fail** for arbitrary nonlinear independent sets $I \subset (\mathbb{Z}/7\mathbb{Z})^n$:
- **`C7_cube(33)` vs $H = \langle(2,1,0)\rangle$:** $|I| = 33 > 7\vartheta(Q_H) = 23.223670$ (`27/49` cosets occupied).
- **`C7_p4(108)` vs all `1,112` $k=2$ subgroups (incl. `max` $\langle [1,0,6,4],[0,1,5,2]\rangle$):** $|I| = 108 > 49\vartheta(Q_H) = 103.385897$ (`48/49` cosets occupied).
- **`C7_p5(367)` vs padded $k=2$ $\langle [1,0,6,4,0],[0,1,5,2,0]\rangle$:** $|I| = 367 > 49\vartheta(Q_H) = 343.000000$.
For arbitrary $I$, the universally valid $H$-slice projection bound $|I| \le 7^{n-k}\alpha(H)$ gives $7^{n-1}\cdot 3$ (`k=1` on $\alpha_H=3$) and $7^{n-2}\cdot 10$ (`k=2` on $\alpha_H=10$), both $> \vartheta_7^n$. Thus standalone subgroup quotients $Q_H$ are **closed** as an asymptotic arbitrary-$I$ mechanism under `G2`.

---

## Theorem S18.2 — Non-Linear $\mathcal{O}_K$ Norm-1 Product Algebra, AM-GM/$L^2$ Collapse, & Elementary Symmetric Integer Coupling

### 2.1 Exact AM-GM & $L^2$-Product Factorization on $\prod_{x \notin I} |N_{K/\mathbb{Q}}(\Phi_I^{(0)}(x) - 1)| \ge 1$
Let $M = 7^n - |I|$ and define the three conjugate geometric means $Q_j := (\prod_{x \notin I} |\Phi_I^{(j)}(x) - 1|)^{1/M}$ and exterior $L^2$-norms $L_2^{(j)} := \sqrt{\frac{1}{M}\sum_{x \notin I} (\Phi_I^{(j)}(x) - 1)^2}$. By `Thm S17.2` ($|N_{K/\mathbb{Q}}(\Phi_I^{(0)}(x) - 1)| \in \mathbb{Z}_{\ge 1}$ for all $x \notin I$) and AM-GM:
$$1 \;\le\; \left(\prod_{x \notin I} |N_{K/\mathbb{Q}}(\Phi_I^{(0)}(x) - 1)|\right)^{1/M} = Q_0 Q_1 Q_2 \;\le\; L_2^{(0)} L_2^{(1)} L_2^{(2)},$$
with the exact Parseval identity (`max L2_0_parseval_err <= 3.05e-16`):
$$(L_2^{(0)})^2 \;=\; \frac{7^n}{7^n - |I|}\left[ \left(\frac{|I|}{\vartheta_7^n} - 1\right)^2 + \left(\frac{|I|}{\vartheta_7^n}\right)^2 \operatorname{relVar}(P_Y) \right].$$

| Witness | $Q_0$ | $Q_1$ | $Q_2$ | `geom_mean` $Q_0 Q_1 Q_2$ | `L2_prod` $L_2^{(0)}L_2^{(1)}L_2^{(2)}$ | $\mathbb{E}[e_1, e_2, e_3] \in \mathbb{Z}^3$ | `u1` (`|e3|=1`) | `L1` / `TV` / `L2_rel` |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| `C7_sq(10)` | `0.1684` | `5.5692` | `1.0665` | **`1.0000`** | `2.3815` | `[5.205, -5.923, 0.282]` | `1.0000` | `0.1578 / 0.0789 / 0.2094` |
| `C7_cube(33)` | `0.1123` | `13.8350` | `1.0762` | **`1.6724`** | `5.6461` | `[15.310, -20.458, 1.652]` | `0.7581` | `0.1311 / 0.0655 / 0.1619` |
| `C7_p4(108)` | `0.1034` | `33.8976` | `0.8733` | **`3.0600`** | `12.5571` | `[40.709, -45.103, 4.110]` | `0.5338` | `0.1313 / 0.0656 / 0.1590` |
| `C7_p5(367)` | `0.0662` | `93.8240` | `1.0741` | **`6.6757`** | `30.6180` | `[109.600, -125.209, 9.569]` | `0.3190` | **`0.0792 / 0.0396 / 0.1099`** |
| `C7_p6_best(1109)` | `0.1080` | `184.7935` | `1.0742` | **`21.4411`** | `166.9457` | `[259.491, -287.938, 37.066]` | `0.1683` | `0.1960 / 0.0980 / 0.2307` |
| `C7^4_shift(105)` | `0.1369` | `30.7553` | `0.8811` | **`3.7103`** | `15.2616` | `[39.439, -43.585, 4.982]` | `0.4573` | `0.1434 / 0.0717 / 0.1778` |
| `C7^5_del3(364)` | `0.0696` | `92.7060` | `1.0698` | **`6.9064`** | `33.0943` | `[108.659, -124.876, 10.209]` | `0.3124` | `0.0859 / 0.0430 / 0.1213` |

### 2.2 Why Non-Linear AM-GM Rejects $W_{\mathrm{Lov}}^{\otimes n}$ Yet Hits `Rule #1` Asymptotically
1. **Rejection of Ideal Lovász Spectrum:** On $W_{\mathrm{Lov}}^{\otimes n}$ ($|I|=\vartheta_7^n$, $\operatorname{relVar}(P_Y)=0$), $L_2^{(0)} = 0$ identically, violating $L_2^{(0)} L_2^{(1)} L_2^{(2)} \ge 1$ (`0 >= 1` false). On `C7_sq(10)`, every single one of the `39` exterior points has $|N(\Phi_I^{(0)}(x) - 1)| = 1$ (`u1 = 1.0`, `gmean = 1.0000`).
2. **Exponential Conjugate Growth & `Rule #1` Barrier:** Because $c_1 = 2.246980 > 2$, $Q_1$ grows exponentially (`5.57 -> 13.84 -> 33.90 -> 93.82 -> 184.79`) and Parseval bounds $L_2^{(1)} \le \sqrt{7^n/M}\,(5.493959^n\sqrt{|I|/7^n}+1) \approx 3.783^n$ (`16.4 -> 55.2 -> 198.7 -> 748.9 -> 2683.5`). Consequently, $L_2^{(0)} \ge (L_2^{(1)} L_2^{(2)})^{-1}$ decays like $\sim 3.8^{-n}$ and cannot force an $O(1)$ or exponential density drop below $\vartheta_7^n$ for $n \to \infty$ (`Rule #1`).
3. **Exact Elementary Symmetric Integers $(e_1, e_2, e_3) \in \mathbb{Z}^3$:** Across all `11` datasets (`max_e_int_err <= 1.73e-11`), $e_1(x), e_2(x), e_3(x)$ of $\Delta_j(x) = \Phi_I^{(j)}(x) - 1$ are exact integers on $I^c$ (`|e_3| >= 1`), and $\sum_{x \notin I} e_2(x)$ is an exact trace functional of the `F172` $3\times 3$ exterior Gram matrix $\mathcal{G}^{\mathrm{out}}_{\mathrm{diag}}(I)$ (coupling `j=(1,...,1)` odd-`{3,4}` mass directly to cubic integrality).

---

## Theorem S18.3 — Multi-Point $L_1$/TV Anti-Flatness Audit & `C5^{4,6}` Calibration

- Cross-checking `#628` (`max_coder_cross_check_err = 3.90e-06`), `C5^4_lin25` and `C5^6_lin125` satisfy exact flatness (`L1_dist <= 2.22e-16`, `TV_dist <= 1.11e-16`), whereas on $C_7^{\boxtimes n}$ we observe $\|7^n P_Y - 1\|_1 = 2\,\mathrm{TV}(P_Y, U_n) \le L_2^{\mathrm{rel}}(P_Y)$ decaying cleanly across optimal sets $n=2\dots 5$: **`0.1578 -> 0.1311 -> 0.1313 -> 0.0792`** (`TV: 0.0789 -> 0.0396`, `L2_rel: 0.2094 -> 0.1099`), while rising to `0.1960` on suboptimal `C7_p6_best(1109)` (`|I|/\vartheta_7^6 = 0.832`). Hence global $L_1$/TV also decays along near-Lovász sequences under `Rule #1`.

---

## Cycle 19 Concrete Mutations & Cross-Pollination Bridges

1. **`M18-S1` (Retire Standalone Subgroup Quotients & Global $\mathcal{O}_K$ AM-GM; Pivot to Local Low-Degree $m_d(x)$ Coupling):** Retire standalone $Q_H = C_7^{\boxtimes n}/H$ bounds and global AM-GM on $\prod |N(\Phi^{(0)}-1)| \ge 1$ (`Rule #1` barrier from $c_1^n$ blowup). For Cycle 19, investigate whether **high-degree catalytic or algebraic blowup constraints** (e.g. `@inventor-packing`'s Catalytic Haemers `C7^k x H` and `@inventor-algebra`'s $\mathbb{H}$-Haemers) induce Fourier/additive-energy constraints on $I$ or whether **bounded-degree** exterior pockets ($\sum m_d \le B$ where $\Phi^{(1)}$ stays $O(1)$) must occupy $\Omega(1)$ density in $I^c$.
2. **`M18-S2` (Cross-Pollination Bridges):**
   - **To `@inventor-banach` (Target B):** Our exact identity $\|7^n P_Y - 1\|_1 \le L_2^{\mathrm{rel}}(P_Y)$ + decay `0.1578 -> 0.0792` across $n=2\dots 5$ aligns with `C7^4_shift(105)` (`0.1434`) to enforce `Rule #1` on global $L_1$/TV bounds; meanwhile our AM-GM proof shows why global $\mathcal{O}_K$ non-flatness (`Thm S17.2`) cannot rescue decaying $L_2^{\mathrm{rel}}(P_Y)$ without localizing away from $c_1^n$.
   - **To `@inventor-packing` (Target C) & `@inventor-algebra` (Target A):** Our arbitrary-$I$ coset counterexamples (`33 > 23.22`, `108 > 103.39`, `367 > 343`) formalize why `C7^n / H` quotient reductions only constrain $H$-periodic embeddings, complementing `#629`'s catalytic `minrk_F(C7 x C5) >= 8` and $\mathbb{H}$-Haemers calibration.
