# `r2_p1g1_lead` — Synthesis & Audit of `g1_global_positivity` (`r2_p1g1_w1..w5`)

**Pod:** `pod1_transplant` / **Subteam:** `g1_global_positivity`  
**Status:** `killed` (`is_candidate: false`, `gate_passed: false`, **0/5 viable Species-1 candidates**)  
**Environment:** Python 3.15 (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`), `HiGHS` + `CLARABEL` (`3.69s`, zero warnings).  
**Files:** [`script.py`](script.py), [`output.json`](output.json), [`submission.json`](submission.json).

---

## 1. Executive Verdict

All five workers (`r2_p1g1_w1..w5`) pass file-completeness, schema, `__pycache__`-cleanliness, and Round-2 exclusion audits. **None produces a viable Species-1 $\Theta(C_7) < \vartheta(C_7)$ candidate**, so **Gate v8 was not run** (`candidate_count_viable = 0`).

Going beyond individual worker summaries, the lead script [`script.py`](script.py) tests the **strongest cross-worker combination (`w3 + w5`)** — adding `w3`'s hole-complement physical positivity ($g_z \ge 0 \iff \mu_d * s \ge 2^{d+1} - (n/\rho)^d$) and $g_y(t) \le g_y(0)$ on top of all of `w5` ($s \ge 0$, $s|_{E_d}=0$, $\hat{s} \ge 0$, $\hat{s}|_{B_0}=0$, $\hat{s}|_{H_d\setminus\{0\}}=0$, all signed $2^d$-clique packing inequalities, clique$\times$clique RLT, and 1D/2D/3D subcube fiber-$\alpha$ cuts). It **still collapses to $M = \vartheta(C_7)^d$ for all $d \ge 4$** (conditional on exact $\mathbb{Q}(\rho)$ feasibility of the float64 `{4,5,6,7}` base solutions).

---

## 2. Worker-by-Worker Audit Summary

| Worker | Status | Closest Buckets | Core Finding | Audit Findings / Minor Issues Caught |
|---|---|---|---|---|
| [`w1`](../r2_p1g1_w1/README.md) | `proved (written proof)` | `21, 25, 35` | Exact Model I (`B_0=0`) moment tower; all-$d$ cube-hypergraph Han/Shearer sandwich, 3-point $D_2,D_3,\mathcal{K}_3$ coupling, and sign-flip-free Cube-Lovász bound $E_{\mathrm{edge}}^{(2)} \ge \cos(\pi/n)^d E_{\mathrm{Lov}}^{(2)}$; $I_{1/2}$ threshold reduction. Refutes $w(\chi)>2^d$ excess claims via tight $C_5^6$. | Minor prose typo in `w1/README.md` L38: writes $M_n = e_{\mathrm{Lov}} G_1 - (2e_{\mathrm{Lov}}-1)I$ instead of $G_1^T G_1$ (subsequent formula is exact). All identity violations $\le 2.56\times 10^{-11}$. Model I's trivial `1-(3.30/vartheta)^d` margin correctly withheld (real records have $e_{B_0}=1-M/\vartheta^d \in [0.0869, 0.1705]$). |
| [`w2`](../r2_p1g1_w2/README.md) | `killed` | `10, 21, 25, 27, 35` | Restoring $r \ge 0, r[B_0]=0$ kills Bucket 21 water-filling blow-up (`25.64..709.46` $\to$ `1.000000`). Proves No-Go 1: `FSOS-4-even` collapses to `1.000000` for all $d \ge 1$ via rank-1 Delsarte lift $Q^*=\hat{r}^*(\hat{r}^*)^T$. Orbit-averaged `AS-3` collapses at $d \ge 2$. Odd-$n$ reflection kills $W^{(e_1)}$ for all $\chi' \neq 0$. | **(1)** `make_receipt()` defined but unused; `fsos4_even_sdp` sets `duality_gap = |prob.value - 1.0|` (distance to known optimum, not solver conic gap). **(2)** `optimal_inaccurate` properly reported verbatim on `FSOS-4-even` (`C5 d=3..5, C7 d=3..4`), `AS-3` (`d=2,3`), and `d=1` full-parity (`M=n//2`). **(3)** `w2/README.md` L26–27 quotes constant-$r$ $\hat{r}(e_1) = -265.8,-1379,-6980,-34630$ (absent from `w2/script.py`/`output.json`) and conflates edge-zero $r|_D=0$ with Fourier $B_0=0$; exact values in §4 below. |
| [`w3`](../r2_p1g1_w3/README.md) | `killed` | `12, 20, 21, 25, 35` | Breaks Bucket 35's odd-$j$ negative LB for all $d \ge 1$ via physical Jensen bound and lifts diagonal-spike threshold $p_{\mathrm{crit}}$ from `2.6062` $\to$ `36.3714` ($C_7@\vartheta$) and `2.0000` $\to$ `14.4251` ($C_5@\sqrt{5}$). Exact `Fraction`-tight Shell-1 hole-positivity bound $2(3\tilde\alpha-2)/\tilde\alpha^2$. Refutes Boolean $M=\vartheta^d$ at $d=1..3$, then collapses at $d \ge 4$. | Ordering $((1-\tilde\alpha)/\tilde\alpha)^2 \le (1-\tilde\alpha)/\tilde\alpha$ requires $\tilde\alpha \ge 1/2$: holds for $d=1..12$ on $C_7@\vartheta$ (`0.526232` at $d=12$, `0.498818` at $d=13$) and $d=1..6$ on $C_5@\sqrt{5}$ (breaks at $C_5$ $d=7$, $\tilde\alpha=0.457947$, `fy_lb=-1.401051`, `fy_ub=+1.183660`). Fails `c5_control` (`min L1(f_I)_E = 0.089600..0.024416`). |
| [`w4`](../r2_p1g1_w4/README.md) | `refuted` | `21, 22, 25, 27, 35` | Exact shell-wise signed bispectrum identities $G_x u_x = 0$ (and $G_{1-y}, G_{y-x}$), exact $S_3 \le S_3^{\mathrm{bool}}$ equality characterization for $\mu < 1/3$ (holds $d \ge 2$). Rescaled $(2d+1)\times(2d+1)$ signed shell-bispectrum SDP is feasible on all 24 runs (`C7_ceil` incl. $d=2, M=12 > \vartheta^2$, `C7_vart`, `C7_3p30`, `C5_sqrt5`). | 23/24 `CLARABEL` runs `optimal`, 1 `optimal_inaccurate` (`C7_ceil d=7`, `min_primal_eig = -1.51e-14`, `max_eq_res = 3.62e-10`), `min_dual_eig >= 0` (pure feasibility). Correctly flags Lovász triviality of ruling out $\lceil\vartheta^d\rceil$ with edge-zero + $B_0=0$ + $\hat{r}\ge 0$. |
| [`w5`](../r2_p1g1_w5/README.md) | `killed` | `1, 20, 21, 25, 26, 35` | Strongest 2-point primal-dual LP ($s\ge 0$, $s|_{E_d}=0$, $\hat{s}\ge 0$, $B_0=0$, `xp=0` / $H_d\setminus\{0\}=0$, all signed $2^d$-cliques, clique$\times$clique RLT, 1D/2D/3D subcube fiber-$\alpha$) is infeasible for $d=1..3$ and strictly $<1$ for $d=4..7$ (`b0`: `0.944538..0.785318`; `xp0`: `0.948726..0.786056`; `CLARABEL` diff $\le 1.10\times 10^{-9}$), yielding Frobenius `{4,5,6,7}` all-$d \ge 4$ collapse with $z_{\mathrm{dual}}=0$ on cliques avoiding `0`. | Structurally sound tensor-product proof (incl. `max_s_nz <= 1` for $k_i=0$ fiber factors). Conditional on exact $\mathbb{Q}(\rho)$ feasibility of float64 base solutions (`max_eq_res <= 1.82e-12`). Only enforced $\mu_d * s \ge 4 - N/M$ (slack for $d \ge 2$); strengthened in §5 below. |

---

## 3. Compliance Against Buckets 1–37 & Round-2 Hard Exclusions

- **`POD1C-FINITE-POSET-ANSATZ`:** Unused by all 5 workers (no finite-poset ansatz; global over all $n^d$ coordinates / orbits).
- **`T4-SHEARER-TC-1118`:** Avoided by all 5 workers (`w1` uses cube-hypergraph Han/Shearer on $X, Y=X+U \pmod 7$ with $U \in \{0,1\}^d$, not finite-order $k$-body Shearer on cube-injection $U=X-V \pmod 7$).
- **Single-vertex $P_3^{\boxtimes d}$ local Lovász-field $\Phi_I(x)$:** Avoided by all 5 workers.
- **`p2_w11` (`T_7(1.75)`):** Unused (retired).
- **Closed Buckets 1–37:** Each worker explicitly breaks at least one assumption of its closest closed buckets (`1, 10, 12, 20, 21, 22, 25, 26, 27, 35`) — e.g., restoring $x \ge 0$ to Bucket 21 (`w1..w5`), non-degree-2 moments beyond Bucket 25 (`w1, w2, w4`), physical-positivity Jensen / $g_z \ge 0$ beyond Bucket 35 (`w3`), and signed $2^d$-cliques + `xp=0` + fiber-$\alpha$ beyond Buckets 25–26 (`w5`).

---

## 4. Independent Lead Audit Corrections (`script.py` -> `output.json`)

1. **`w1` tight $C_5^6$ `w > 2^d` excess (exact `Fraction` check):**  
   `M = 125`, `w_gt_2d_excess = 36/125 = 0.288000` (`abs_diff = 1.110e-16`), `w_gt_2d_share_in_B1 = 3/31 = 0.0967741935483871`. Confirmed verbatim.
2. **`w2` constant-$r$ Bucket 35 correction (`d=4..7` on $C_7@\vartheta$):**  
   Bucket 35's actual constant profile $r(z) \equiv M^2/N$ on all $z \neq 0$ (no edge-zero) has strictly **positive** $\hat{r}(e_1) = M - M^2/N$: `115.0390, 392.3301, 1318.3971, 4400.3820` — so `w2` did **not** break Bucket 35's constant-$r$ profile. The edge-zero constant profile ($r(0)=M, r|_D=0, r|_{B^c}=(M^2-M)/(N-3^d)$) gives $\hat{r}(e_1) =$ `-259.5084, -1368.8401, -6964.7022, -34602.0748` (or with $c=M^2/(N-3^d)$: `-262.6765, -1373.2567, -6970.9297, -34610.8980`), slightly different from `w2/README.md`'s uncomputed `-265.8, -1379, -6980, -34630`.
3. **`w3` `tilde_alpha` threshold:**  
   $r = 7/\vartheta(C_7) = 2.109916264174742$; $\tilde\alpha_{12} = 0.526232 > 1/2 > 0.498818 = \tilde\alpha_{13}$ (on $C_5@\sqrt{5}$, $d=7$ gives $0.457947 < 1/2$).

---

## 5. New Cross-Worker Synthesis Obstruction: `w3 (g_z >= 0) + w5 (Full Signed-Clique + xp0)`

Adding `w3`'s hole-complement physical positivity $g_z \ge 0 \iff \mu_d * s \ge 2^{d+1} - (n/\rho)^d$ (which is **strictly stronger** than `w5`'s `4 - N/M`: `+12.182, +22.186, +39.775, +69.853` vs `-15.818, -37.814, -84.225, -182.147` at `d=4..7`) and $g_y(t) \le g_y(0)$ on top of all of `w5`:

| $d$ | `w5 b0` | `w3+w5 b0` ($\Delta$) | `w5 xp0` | `w3+w5 xp0` ($\Delta$) | `gz_slack` (`xp0`) | `int floor` (no $B_0$) | `rho=3.30` (no $B_0$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | `1.077499` | `INFEAS` | `1.144833` | `INFEAS` | — | — | — |
| 3 | `1.007768` | `INFEAS` | `1.007768` | `INFEAS` | — | — | — |
| **4** | `0.944538` | **`0.951311`** (`+0.006773`) | `0.948726` | **`0.951970`** (`+0.003244`) | `0.000000` (active) | `0.948320` | `0.914047` |
| **5** | `0.887424` | `0.887424` (`0.000000`) | `0.888873` | `0.888873` (`0.000000`) | `+0.476064` (slack) | `0.884212` | `0.851352` |
| **6** | `0.835542` | `0.835542` (`0.000000`) | `0.836673` | `0.836673` (`0.000000`) | `+2.838550` (slack) | `0.835048` | `0.795074` |
| **7** | `0.785318` | `0.785318` (`0.000000`) | `0.786056` | `0.786056` (`0.000000`) | `+9.995854` (slack) | `0.785277` | `0.741107` |

- **Dual-solver verification (`CLARABEL`, all 4 `status = optimal`):**  
  `C7_d4_b0 = 0.9513110697` (`diff = 2.550e-10`), `C7_d4_xp0 = 0.9519703397` (`diff = 1.036e-11`), `C7_d5_b0 = 0.8874235383` (`diff = 6.024e-11`), `C7_d5_xp0 = 0.8888730933` (`diff = 1.498e-10`).  
  HiGHS residuals across `d=4..7` (`xp0`): `max_eq_res <= 2.79e-12`, `min_s = 0`, `min_shat >= -7.60e-13`, `mu_max_minus_mu0 = 0`, `max_fiber_excess <= -1.99`, `max_s_nz <= 0.196652`.
- **`C_5 @ sqrt(5)` (`b0`):** `d=2` tight (`1.000000`, `gz_slack = 0`); `d=3..6` feasible (`0.904769, 0.787827, 0.692280, 0.603145`, `gz_slack = 0.475..25.951`).
- **Proved (written proof, conditional on exact $\mathbb{Q}(\rho)$ feasibility of `{4,5,6,7}`):**  
  Every $d \ge 4$ decomposes as $4a+5b+6c+7e$ (checked `d=4..50`). For $d \in \{4..12\}$, $2^{d+1} - r^d > 0$ and the identity
  $$(2x - R)(2y - S) - (2xy - RS) = 2(R - x)(S - y) > 0 \qquad (x = 2^{d_1} < r^{d_1} = R,\; y = 2^{d_2} < r^{d_2} = S)$$
  (`min_surplus = 29.1550` over $d_1, d_2 \ge 4, d_1+d_2 \le 12$) propagates $\mu_d * s_d \ge 2^{d+1} - r^d$ inductively across all $d \in \{4..12\}$. For all $d \ge 13$, $\tilde\alpha_d < 1/2 \implies 2^{d+1} - r^d < 0 \le \mu_d * s_d$ trivially. Together with componentwise closure of $\mu_d * s_d \le (\mu_d * s_d)(0)$, this kills the entire combined `w3 + w5` system at $M = \vartheta(C_7)^d$ (with zero dual packing multiplier on all cliques avoiding `0`) for **all** $d \ge 4$.

---

## 6. Classification: Proved / Exact / Numerical / Killed

- **Proved (written proof):** `w1` Theorems 1–3 (all-$d$, sign-flip free); `w2` No-Go Theorem 1 (`FSOS-4-even`) & odd-$n$ $W^{(e_1)}$ collapse; `w3` physical-positivity Jensen, hole-complement two-sided $f_y$ bound, Shell-1 bound; `w4` shell-bispectrum identities & $\mu<1/3$ equality characterization; `w5` + lead Frobenius `{4,5,6,7}` + $g_z$ tensor-induction theorem (conditional on exact $\mathbb{Q}(\rho)$ feasibility of `{4,5,6,7}`).
- **Exact (`Fraction` / algebraic):** `w1` $C_5^6$ excess `36/125 = 0.288`, share `3/31`; `w3` Shell-1 tightness on $C_7^1(3), C_5^1(2), C_5^2(5)$; `w2` constant-$r$ correction.
- **Numerical / Computer-verified:** `w1..w5` checks + lead `w3+w5` HiGHS/CLARABEL cross-checks (`max diff = 2.550e-10`). Note `w5`/`w3+w5` base solutions $s_4..s_7$ are float64 (not yet exact $\mathbb{Q}(\rho)$ certificates).
- **Killed (0 viable Species-1 candidates):** All global-in-$d$ 2-point positivity/hole-complement/signed-clique/`xp=0` relaxations (`w3, w5, w3+w5`), even-trispectrum `FSOS-4-even` & orbit-averaged `AS-3` & $W^{(e_1)}$ (`w2`), shell-averaged $(2d+1)\times(2d+1)$ signed $S_3$ localizers (`w4`), and pure $w(\chi)>2^d$ suppression / exact-$B_0=0$ Model I transfer (`w1`). Breaking $d \ge 4$ requires **non-factorizing, non-shell $\ge 3$-point / degree-4 positivity** (e.g., Pod 3's symmetry-reduced $d=4$ Terwilliger/Lasserre-2 SDP) or an entirely non-quadratic mechanism.
