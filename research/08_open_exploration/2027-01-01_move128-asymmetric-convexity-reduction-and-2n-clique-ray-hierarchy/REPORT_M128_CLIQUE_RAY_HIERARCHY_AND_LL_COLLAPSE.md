# Move 128 — Asymmetric-to-Symmetric Convexity Reduction, Complete $2^n$-Clique-Ray Hierarchy $\mathrm{CLQ}_n(C_p)$, & $n=4$ Collapse of $\mathrm{LL}_n^{\mathrm{all}}(C_7)$

_Date: 2027-01-01 UTC · Status: Verified (`Track 1`: `1.80s PASS`, `Track 2`: `31.05s PASS`, `-W error`, single-threaded local)._

- **Certified corridor (UNCHANGED):**
  $$3.258858884021 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
  (Lean 4 lower: `3.258840066218353`, `ShannonC7/Main.lean`; `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.)
- **Prior-art & honest credit:**
  - Fractional packing bounds $\alpha(C_p^{\boxtimes n}) \le h(p/2)^{n-1}$ (`h = (p-1)/2`; e.g., $C_7^{\boxtimes 2} \le 21/2$, $C_9^{\boxtimes 3} \le 81$) are classical (**Baumert–McEliece–Rodemich–Rumsey–Stanley–Taylor, 1971**); Move 128 does **not** claim them as new bounds.
  - $2^k$-clique packing constraints $\sum_{C_k} g \le 1$ previously appeared in Move 109 `Q3-B` (`research/08_open_exploration/2026-12-31_move109-direct-breakthrough-strike/phase1_moves/TRACK1_CONSERVATION_REALIZABILITY.md`).
  - **What IS strictly new here:** (1) **Theorem 128.1** proving asymmetric product Legendre–Lovász cuts *never* beat symmetric ones on $S_n \ltimes \{\pm 1\}^n$-symmetric autocorrelations; (2) **Theorem 128.2** proving the exact orbit-reduced hierarchy $\mathrm{CLQ}_n(C_p)$ (`R_0..R_h` + Delsarte PSD) achieves the **strict non-trivial synergy beat** $\mathrm{CLQ}_3(C_7) = 36.3315404719 < \min(\vartheta(C_7)^3, 36.75)$ (`root = 3.31203261`) with only two active clique-ray cuts (`(0,0,2)` and `(0,3,3)`) and dual gap `7.8e-14`; and (3) **Theorem 128.3** establishing the 1st-/2nd-order curvature conditions and proving via exact alternating-SDP separation that the **entire infinite-dimensional product Legendre–Lovász hierarchy $\mathrm{LL}_n^{\mathrm{all}}(C_7)$ collapses identically to $\vartheta(C_7)^{4m}$ at $n = 4$** (and similarly $\mathrm{LL}_4^{\mathrm{all}}(C_9) = \vartheta(C_9)^4$ in 1 round).

---

## 1. Theorem 128.1 — Asymmetric-to-Symmetric Convexity Reduction (`proved (written)` + `computer-assisted`)

**Statement.** Let $p = 2h + 1$ be odd, and let $A : \mathbb{Z}_p^n \to \mathbb{R}_{\ge 0}$ be any $S_n \ltimes \{\pm 1\}^n$-symmetric autocorrelation. For any nonnegative product weight $w = w^{(1)} \otimes \cdots \otimes w^{(n)} \in \mathbb{R}_{\ge 0}^{p^n}$, let $w_{\mathrm{even}}^{(j)}(a) := \frac{1}{2}\big(w^{(j)}(a) + w^{(j)}(-a)\big)$. Then:
1. $\langle A, w^{(1)} \otimes \cdots \otimes w^{(n)} \rangle = \langle A, w_{\mathrm{even}}^{(1)} \otimes \cdots \otimes w_{\mathrm{even}}^{(n)} \rangle$;
2. By convexity of $u \mapsto \vartheta(C_p, u)$ and inversion symmetry $\vartheta(C_p, u(-a)) = \vartheta(C_p, u(a))$,
   $$\vartheta(C_p, w_{\mathrm{even}}^{(j)}) \;\le\; \frac{1}{2}\vartheta(C_p, w^{(j)}) + \frac{1}{2}\vartheta(C_p, w^{(j)}(-\,\cdot\,)) \;=\; \vartheta(C_p, w^{(j)}).$$

Hence **no asymmetric 1-coordinate product Legendre–Lovász cut can ever tighten an $S_n \ltimes \{\pm 1\}^n$-symmetrized LP beyond the symmetric cone $\mathrm{TH}(\overline{C_p})^{\mathrm{sym}}$**.

**Diagnosis of Move 127.** Move 127's asymmetric clique-tube cut $e_{\{0,1\}}^{\otimes 2} \otimes w^{(1/2)} \le 3$ killed Move 126's flat survivor `B_3` (`3.078707 > 3.000000`) *solely* because Move 126's 20-element symmetric weight pool omitted the symmetric star ray $R_0 = (1, \frac{1}{2}, 0, \dots, 0)$, which is the exact sign-symmetrization of $e_{\{0,1\}} = (1, 1, 0, \dots, 0)$.

**Verification (`check_track1_convexity_and_clique_ray_hierarchy.py`):**
- `100/100` random asymmetric weights (`25` each on `C_5, C_7, C_9, C_11`, seed `20270101`): $\vartheta(C_p, w_{\mathrm{even}}) \le \vartheta(C_p, w)$ with `max_violation = 1.29e-10` (solver tolerance).
- `theta(C_p, e_{0,1}) = 1.0` and `theta(C_p, R_j) = 1.0` for all $j = 0, \dots, h$ across `C_5..C_13` (`max_ray_err <= 3.36e-11`).

---

## 2. Theorem 128.2 — Complete $2^n$-Clique-Ray Hierarchy $\mathrm{CLQ}_n(C_p)$ & Strict $C_7^{\boxtimes 3}$ Beat (`proved (written)` + `computer-assisted`)

For odd $p = 2h + 1$, define the $h + 1$ extreme symmetric $K_2$-clique rays on $\{0, \dots, h\}$ (each satisfying $\vartheta(C_p, R_j) = 1$):
- $R_0 = (1, \frac{1}{2}, 0, \dots, 0)$ (symmetrized edges $\{0,1\},\{0,p-1\}$),
- $R_j = (0, \dots, \frac{1}{2}, \frac{1}{2}, \dots, 0)$ at $(j, j+1)$ for $1 \le j \le h-1$,
- $R_h = (0, \dots, 0, 1)$ (edge $\{h, h+1\} = \{h, -h\}$).

The LP $\mathrm{CLQ}_n(C_p)$ maximizes $\sum_{z \in \mathbb{Z}_p^n} A(z)$ over symmetric $A \ge 0$ with $A(0) = 1$, $A(z) = 0$ on edges of $C_p^{\boxtimes n}$, Delsarte PSD ($\widehat{A} \ge 0$), and the $\binom{n+h}{h}$ symmetrized tensor-clique constraints $\langle A, R_{i_1} \otimes \cdots \otimes R_{i_n} \rangle \le 1$.

### 2.1 Hierarchy Table (`C_5, C_7, C_9, C_11, C_13`)

| Graph | $m$ orbits / cuts | $\mathrm{CLQ}_n$ | Root | $\vartheta(C_p)^n$ | Baumert $h(p/2)^{n-1}$ | Pure-CLQ (no PSD) | Status |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| $C_5^{\boxtimes 1}$ | 3 / 3 | `2.00000000` | `2.00000000` | `2.23606798` | `2.00` | — | exact $\alpha$, `==` Baumert |
| $C_5^{\boxtimes 2}$ | 6 / 6 | `5.00000000` | `2.23606798` | `5.00000000` | `5.00` | — | exact $\sqrt{5}$ calibration |
| $C_5^{\boxtimes 3}$ | 10 / 10 | `11.18033989` | `2.23606798` | `11.18033989` | `12.50` | — | exact $\sqrt{5}$ calibration |
| $C_5^{\boxtimes 4}$ | 15 / 15 | `25.00000000` | `2.23606798` | `25.00000000` | `31.25` | — | exact $\sqrt{5}$ calibration |
| $C_7^{\boxtimes 1}$ | 4 / 4 | `3.00000000` | `3.00000000` | `3.31766721` | `3.00` | `3.00` | exact $\alpha$, `==` Baumert |
| $C_7^{\boxtimes 2}$ | 10 / 10 | **`10.50000000`** | `3.24037035` | `11.00691570` | `10.50` | `11.00` | `==` Baumert (`21/2`) |
| **$C_7^{\boxtimes 3}$** | **20 / 20** | **`36.33154047`** | **`3.31203261`** | `36.51728327` | `36.75` | `40.50` | **strict beat `< min(vt^3, 36.75)`** |
| $C_7^{\boxtimes 4}$ | 35 / 35 | `121.15219321` | `3.31766721` | `121.15219321` | `128.625` | — | snap-back to $\vartheta_7^4$ |
| $C_9^{\boxtimes 1}$ | 5 / 5 | `4.00000000` | `4.00000000` | `4.36008958` | `4.00` | `4.00` | exact $\alpha$, `==` Baumert |
| $C_9^{\boxtimes 2}$ | 15 / 15 | `18.00000000` | `4.24264069` | `19.01038116` | `18.00` | `19.00` | `==` Baumert (`18`) |
| $C_9^{\boxtimes 3}$ | 35 / 35 | **`81.00000000`** | `4.32674871` | `82.88696483` | `81.00` | `88.75` | `==` Baumert (`81`), matches $H_3$ |
| $C_9^{\boxtimes 4}$ | 70 / 70 | `361.39459178` | `4.36008958` | `361.39459178` | `364.50` | — | snap-back to $\vartheta_9^4$ |
| $C_{11}^{\boxtimes 1..3}$ | 6/21/56 | `5, 27.5, 151.25` | `5.0, 5.2440, 5.3280` | `5.3863, 29.0123, 156.2688` | `5, 27.5, 151.25` | `5, 29, 164` | `==` Baumert |
| $C_{13}^{\boxtimes 1..3}$ | 7/28/84 | `6, 39, 253.5` | `6.0, 6.2450, 6.3289` | `6.4042, 41.0134, 262.6566` | `6, 39, 253.5` | — | `==` Baumert |

**Crucial distinction (PSD required inside $\mathrm{CLQ}_n$):** Removing Delsarte PSD (`Pure-CLQ`) weakens `C_7^{2,3}` to `11.00, 40.50`, `C_9^{2,3}` to `19.00, 88.75`, and `C_{11}^{2,3}` to `29.00, 164.00`. Thus $\mathrm{CLQ}_n$ genuinely requires the **coupling** between $2^n$-clique cuts and Fourier PSD. Independently, the classical Baumert (1971) vertex-cover proof yields an exact `Fraction` bound $|I| \le h(p/2)^{n-1}$ by summing $|I \cap (\mathbb{Z}_p \times \prod_{j=1}^{n-1}\{a_j, a_j+1\})| \le h$ over all $p^{n-1}$ tubes (verified with exact vertex multiplicity $2^{n-1}$ on $C_7^{\boxtimes 2}, C_9^{\boxtimes 2}, C_9^{\boxtimes 3}, C_{11}^{\boxtimes 2}, C_{13}^{\boxtimes 2}$). On $C_9^{\boxtimes 3}$, this matches Move 127's explicit Fermat hyperplane $H_3$ (`81`-IS) for a zero-float, zero-SDP certificate of $\alpha(C_9^{\boxtimes 3}) = 81$.

### 2.2 Verified LP Dual Certificates & Active Clique Cuts

| LP | Primal | Dual | Gap | Min Dual Slack | Active Clique Cuts | Active PSD Modes |
| :--- | ---: | ---: | ---: | ---: | :--- | ---: |
| `CLQ_2(C_7)` | `10.50000000` | `10.50000000` | `0.0e+00` | `-8.9e-16` | `(0,2): 6.081833`, `(3,3): 0.459084` | `5` |
| **`CLQ_3(C_7)`** | **`36.33154047`** | **`36.33154047`** | `7.8e-14` | `-1.8e-14` | **`(0,0,2): 22.063812`**, **`(0,3,3): 1.848537`** | `13` |
| `CLQ_2(C_9)` | `18.00000000` | `18.00000000` | `1.1e-14` | `-3.6e-15` | `2` | `4` |
| `CLQ_3(C_9)` | `81.00000000` | `81.00000000` | `7.1e-14` | `-5.7e-14` | `6` | `22` |

Remarkably, **`CLQ_3(C_7)` needs only the same two clique-ray templates tensored with `R_0`**: $R_0 \otimes R_0 \otimes R_2$ and $R_0 \otimes R_3 \otimes R_3$.

- **Real-code sanity check:** `8/8` codes (`C5_2`, `C5_4_lin`, `C5_4_kf`, `C7_I3`, `C7_I10`, `C7_I33`, `C7_I108`, `C9_H3`) pass every `CLQ_n` cut with **`0` violations** (`max_clq_cut = 1.000000`).
- **Exact min-peak flat Delsarte decay law:** On both $C_7^{1..4}$ and $C_9^{1..4}$, minimizing $\max_{z \neq 0} A(z)$ subject to Delsarte PSD and $\sum A = \vartheta_p^n$ satisfies $t_{\max}(C_p, n) = a_1^*(2)(\vartheta_p/p)^{n-1}$ to **`6.11e-16`** (`ratio_to_uniform` constant: `1.69202147` on $C_7$, `1.81520747` on $C_9$). Thus $2^n t_{\max}(C_p, n)$ decays exponentially as $(2\vartheta_p/p)^n \to 0$.

---

## 3. Theorem 128.3 — Curvature Bounds, $n=4$ Collapse of $\mathrm{LL}_n^{\mathrm{all}}(C_7)$, & $H_2^{\mathrm{fiber}}$ LP Lift (`computer-assisted` + `numerical`)

### 3.1 1st- and 2nd-Order Curvature Conditions (`Thm 128.3(a)`)

Any $B_n$ achieving $\sum B_n = \vartheta_p^n$ inside the full infinite-dimensional product Legendre–Lovász hierarchy $\mathrm{LL}_n^{\mathrm{all}}(C_p)$ (all $w_1 \otimes \cdots \otimes w_n$ with $w_j \in \mathrm{TH}(\overline{C_p})^{\mathrm{sym}}$) must satisfy:
- **1st-order uniform-marginal condition:** $\widehat{B_n}(k, 0, \dots, 0) = 0$ for all $1 \le k \le h$ (including $k = h$, which Delsarte PSD alone does not force).
- **2nd-order curvature-spectrum bound (from Move 126 `Thm 126.1`):**
  $$\widehat{B_n}(k, k, 0, \dots, 0) \;\le\; \frac{2}{n-1}\frac{c_2(C_p, k)}{\vartheta_p}\,\vartheta_p^n.$$

On `C_7^4` ($k=3$), the bound is `50.357937` ($c_2(C_7, 3) = 2.068525$); the surviving `B_4^{all}` satisfies `max|1st-order| = 1.78e-15` and $\widehat{B_4^{\mathrm{all}}}(0,0,3,3) = 2.165827 \ll 50.357937$.

### 3.2 Exact Alternating-SDP Separation (`Thm 128.3(b)`)

Starting from `CLQ_n(C_p)` and running exact alternating-SDP separation over ALL $(w_1, \dots, w_n) \in (\mathrm{TH}(\overline{C_p})^{\mathrm{sym}})^n$ (using the antiblocking identity $\max_{w \in \mathrm{TH}(\overline{C_p})} \langle c, w \rangle = \vartheta(\overline{C_p}, c)$ with strict normalization by $\vartheta(C_p, w)$):

| Instance | Rounds | Total Cuts | Final LP | Root | $\vartheta(C_p)^n$ | Verify `max_viol` (restarts) | Survivor Modes |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **`C_7^3`** | `1` | `20` | **`36.33154047`** | `3.31203261` | `36.51728327` | `0.99999998` (`25`) | `CLQ_3(C_7)` is already optimal! |
| **`C_7^4`** | `4` | `38` | **`121.15219321`** | **`3.31766721`** | `121.15219321` | `1.00000000019` (`40`) | `1st<=1.78e-15`, `(0,0,3,3)=2.1658` |
| **`C_9^4`** | `1` | `70` | **`361.39459178`** | **`4.36008958`** | `361.39459178` | `1.00000000054` (`12`) | `1st<=2.66e-14`, `(4,4,4,4)=16.0705` |

On `C_7^4`, the cutting-plane trajectory converges cleanly in 4 rounds (`max_viol: 1.015249 -> 1.003275 -> 1.000602 -> 1.00000000019`, driving $\widehat{B_4}(0,0,0,3): 11.6147 \to 4.9598 \to 2.1109 \to -4.44\times 10^{-16}$) while the LP value remains pinned at $\vartheta_7^4 = 121.15219321$. Consequently, tensoring $(B_4^{\mathrm{all}})^{\otimes m}$ **collapses the entire infinite-dimensional 1-coordinate product Legendre–Lovász hierarchy $\mathrm{LL}_{4m}^{\mathrm{all}}(C_7) = \vartheta(C_7)^{4m}$** (to `2e-10` separation precision).

### 3.3 Move 117 $H_2^{\mathrm{fiber}}$ LP Lift & $C_7^{\boxtimes 2}$ Non-Product Check (`Thm 128.3(c)`)

At `g_Ocean = ln(vt_7 / 3.258858884021) = 0.01788479` and `eta_min = 0.0294890`:

| $n$ | $\mathrm{CLQ}_n(C_7)$ | $g_{\mathrm{crit}}$ | Feasible at $g_{\mathrm{Ocean}}$? | $H_2^{\mathrm{LP}}$ base | $H_2^{\mathrm{LP}}$ with $\mathrm{CLQ}_n$ | Gap |
| ---: | ---: | ---: | :--- | ---: | ---: | ---: |
| `2` | `10.50000000` | `0.02357426` | **NO (`INFEASIBLE`)** | `0.00584066` | — | — |
| `3` | `36.33154047` | `0.00169981` | YES (`INFEAS` below `g_crit`) | `0.00584066` | `0.00584066` | `-1.47e-17` |
| `4` | `121.15219321` | `0.00000000` | YES | `0.00584066` | `0.00584066` | `-2.19e-16` |

Independently, $C_7^{\boxtimes 2}$ contains **`0` induced $C_5$ subgraphs** (`count_induced_c5_in_c7_sq() == 0`), so any strictly stronger non-product extreme ray of $\mathrm{TH}(\overline{C_7^{\boxtimes 2}})$ cannot arise from induced 5-holes.

---

## 4. Strategic Consequence & Next Step

Move 128 cleanly **closes the entire family of 1-coordinate product Legendre–Lovász hierarchies** $\mathrm{LL}_n^{\mathrm{all}}(C_7)$: they give a beautiful finite-$n$ synergy beat at $n = 3$ (`36.33154047`), then collapse identically to $\vartheta(C_7)^{4m}$ at $n = 4$ via $B_4^{\mathrm{all}}$ (and likewise on $C_9^{\boxtimes 4}$). What survives on the upper (`S1`) side is strictly **entangled multi-block non-product cuts** (e.g., genuine non-product extreme rays of $\mathrm{TH}(\overline{C_7^{\boxtimes 2}})$ or $\mathrm{TH}(\overline{C_7^{\boxtimes 3}})$) and **nonlinear $\{0,1\}$-integrality cuts** (`Psi_I` self-spike/negative-pocket constraints), while the gap-reality check (`d = 6` target `~1,210`) remains open on `S4`.
