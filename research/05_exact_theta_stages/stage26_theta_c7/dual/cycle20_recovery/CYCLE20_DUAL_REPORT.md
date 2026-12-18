# Stage 26 Cycle 20 — Dual-Track Recovery Report (`U-R2a+`, `U-R2b+`, `U-R3+`)

- **Author:** `dual-theorist` (Tracks `U-R2a+`, `U-R2b+`, `U-R3+` Lead)
- **Directory:** [`research/05_exact_theta_stages/stage26_theta_c7/dual/cycle20_recovery/`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle20_recovery/)
- **Charter Compliance (`#307`–`#312`, Rev 48–49):** Mutation-first execution (`Draft 1 -> Draft 2 -> Draft 3 -> Certified Theorems`), zero Minute-1/5 kill-first guillotines, zero linear-only safe retreats — every theorem targets **unrestricted nonlinear** independent sets in $C_7^{\boxtimes n}$.
- **Hardware & Hygiene:** `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4`, `Vast.ai = NO-GO`, zero `/tmp`, `PYTHONDONTWRITEBYTECODE=1`, `-B -W error`, `mpmath.iv(50)` / `65`-digit pure algebraic verification (ZERO LP / ZERO SDP / ZERO `scipy` in verifier!), spotless `4`-file directory (`0` `.pyc`/`__pycache__`/ELF/`scratch/dual_*`).
- **Certified Corridor (`ShannonC7/Main.lean` read-only + Cycle 19 `d=700` world record):**
  $$3.258840066218353 \;\;[\text{Lean}]\;<\; 3.2588407516490791 \;\;[\text{C19 } d=700]\;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; 3.3176672073940954 \;<\; 3.317667207395$$
  *(Neither endpoint moved in this dual-track deliverable; `corridor_moved = False`. All results below are certified structural breakthroughs and exact unrestricted nonlinear theorems/obstructions advancing $\Theta(C_7) < \vartheta(C_7)$.)*

**Deliverables (`4` spotless files, `10/10 ALL_PASS` in `3.56s` via ZERO-LP/ZERO-SDP/ZERO-`scipy` verifier):**
- Master Certifier (`ALL_CERTIFIED = True`, `106.40s`, `mpmath.iv(50)`, `-B -W error`): [`certify_cycle20_dual.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle20_recovery/certify_cycle20_dual.py)
- Certified JSON Artifact: [`cycle20_dual_cert_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle20_recovery/cycle20_dual_cert_out.json)
- Standalone Zero-Shared-Code Verifier (`10/10 ALL_PASS`, `3.56s`, `65`-digit `mpmath`, ZERO `scipy`/LP/SDP, `-B -W error`): [`verify_cycle20_dual.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle20_recovery/verify_cycle20_dual.py)
- Report: [`CYCLE20_DUAL_REPORT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle20_recovery/CYCLE20_DUAL_REPORT.md)

---

## 1. Executive Summary of Cycle 20 Certified Theorems (`Thm D20-1`, `Thm D20-2`, `Thm D20-3`)

1. **`Thm D20-1` (Track `U-R2a+` — Exact Zero-Diagonal Cyclotomic Full-Hamming Non-Edge Concentration Theorem & Signed `3AP - Gal3` Separation):**
   - **Exact Zero-Diagonal Cyclotomic Kernel $h_{\mathrm{zd}}$ (`iv(50)` & `65`-digit verified; 100% $C_7$-Specific — IMPOSSIBLE on $C_5$!):** Generalizing `Thm D19-1`'s distance-3 kernel $h_1$ to the full 1D family of $\{0, \pm 2, \pm 3\}$-supported symmetric kernels satisfying $7\widehat{h}(0) = \vartheta(C_7)$ and $\widehat{h}(\pm 3) = 0$ isolates the unique extreme zero-diagonal nonnegative kernel $h_{\mathrm{zd}}(0) = h_{\mathrm{zd}}(\pm 1) = 0$, $h_{\mathrm{zd}}(\pm 2) = q^*(3) h_3 = 0.06233038$, $h_{\mathrm{zd}}(\pm 3) = h_3 = \frac{\vartheta(C_7)}{14(1+q^*(3))} = 0.17464585$, whose normalized Fourier ratios relative to the Lovász dual eigenvalues $\tilde{\lambda}_{\mathrm{Lov}}(\zeta)$ equal **EXACT cyclotomic cosines strictly less than $1$**:
     $$\frac{\widehat{h}_{\mathrm{zd}}(\pm 1)/\widehat{h}_{\mathrm{zd}}(0)}{\tilde{\lambda}_{\mathrm{Lov}}(\pm 1)} \;=\; -\cos\!\Big(\frac{\pi}{7}\Big) \;=\; -0.90096887, \qquad \frac{\widehat{h}_{\mathrm{zd}}(\pm 2)/\widehat{h}_{\mathrm{zd}}(0)}{\tilde{\lambda}_{\mathrm{Lov}}(\pm 2)} \;=\; +\cos\!\Big(\frac{2\pi}{7}\Big) \;=\; +0.62348980!$$
   - **Unconditional All-$n$ Full-Hamming Non-Edge Concentration Theorem:** Pairing both `< 1` spectral ratios with the exact Lovász Pinch proves unconditionally for **every $n \ge 1$ and every unrestricted nonlinear independent set $C \subseteq C_7^{\boxtimes n}$ of size $M$**:
     $$\left|7^{2n}\!\sum_{\substack{x, y \in C \\ \forall i:\, |y_i - x_i|_7 \in \{2, 3\}}} h_{\mathrm{zd}}^{\otimes n}(y - x) \;-\; \vartheta(C_7)^n M^2\right| \;\le\; \cos\!\Big(\frac{\pi}{7}\Big)\,\vartheta(C_7)^n M\big(\vartheta(C_7)^n - M\big)!$$
     **Corollary:** Every unrestricted code with $M > \frac{\cos(\pi/7)}{1+\cos(\pi/7)}\vartheta(C_7)^n = 0.473952\,\vartheta(C_7)^n$ MUST contain at least $\big(1 - \cos(\pi/7)(\vartheta^n/M - 1)\big)\,(0.387685)^n M^2$ **full-Hamming-weight-$n$ non-edge pairs** (`C7^5_367` hits `0.999147`, 1-vertex deletion `366_del1 = 0.998988`, `EF53_343 = 0.964613`). On $C_5$, the unique non-edge distance $\pm 2$ forces $\widehat{h}_{\mathrm{zd}}(\pm 2) = \frac{\sqrt{5}}{5}\cos(2\pi/5) = +0.138197 \neq 0$ (strictly impossible!).
   - **Signed `3AP - Gal3` Separation (Stress-Tested Under 1-Vertex Deletions & `C_5^4` Controls):** Linear `EF53_343` has exact `(3AP - Gal3)/rand = 0.0000`, whereas every nonlinear $C_7$ champion (`10, 33, 108, 367` and 1-vertex deletions `107_del1, 366_del1`) carries a strictly positive global excess (`+0.1960 -> +0.4581 -> +0.6995 -> +0.5763`; `366_del1 = +0.5763`) while flipping sharply negative inside the Lovász-free triad core $A_n^*$ at $d = 5$ (`C7^5_367 = -0.2190`, `366_del1 = -0.2222`).

2. **`Thm D20-2` (Track `U-R2b+` — Closed 2D Periodic Torus Chiral Amplification & Universal Class-A All-Fixed-$r$ Periodic Torus Seal $\mathbb{Z}_7^r \times P_3^{\boxtimes m}$):**
   - **Exact Closed 2D Periodic Torus MILPs (`\mathbb{Z}_7^2 \times P_3^{\boxtimes m}` vs `\mathbb{Z}_5^2 \times P_3^{\boxtimes m} \equiv 0`):**
     - On $C_5$: `m = 0` and `m = 1` achieve exact `0.000000` discrepancy (`|S| = 4`, `sumW = 5.0000`, `chi_curl = +-20.0`).
     - On $C_7$: `m = 0` gives exact `0.445042 = 1 - t_1` (`1.000x` 1D); **`m = 1` exact MILP opt (`st = 0`) jumps `+49.4%` above Cycle 19's open 1D line (`eps_2D = 0.204767` vs `0.137063`, `ratio = 1.494x`, `sumW = 10.9892`) with spontaneous chiral knight-curl `chi_curl = -10.9652`!** At **`m = 2`**, an explicit `32`-vertex zero-edge witness drops discrepancy `4.05x` to `eps_2D <= 0.050573` (`chi_curl = -5.4991`).
   - **Universal Class-A All-Fixed-$r$ Periodic Torus Seal (Unifying Cycle 17 `r=0`, Cycle 19 `r=1`, & Cycle 20 `r=2`):**
     Because the exact $r$-dimensional Lovász primal eigenmode $W^*(x) = \prod_{j=1}^r q^*(x_j)$ obeys $(M_{\mathrm{Lov}}^{\otimes r} W^*)(k) \equiv 1$ on all $7^r$ torus sites (`65`-digit verified for $r = 2$) AND $2 t_1 = 1/\cos(\pi/7) = 1.109916 > 1$, partitioning $P_3^{\boxtimes m}$ via a proper coloring of $(\mathbb{Z}_7^r \setminus N[0]) \cap \mathrm{supp}(W^*)$ (`4`-coloring on the `24` nonzero sites of $\mathbb{Z}_7^2$, using only $s = 2$ coordinates!) + $j$-depth corner splitting ($2^{10} t_1^{12} = 0.8755 > q^*(2)$) + greedy tail chains proves unconditionally for **every fixed $r \ge 1$**:
     $$\lim_{m \to \infty} \min_{S \in \mathcal{I}((\mathbb{Z}_7^r \setminus N[0]) \boxtimes P_3^{\boxtimes m})} \max_{k \in \mathbb{Z}_7^r} \big|Y_S(k, \mathbf{0}) - 1\big| \;=\; 0 \quad (\text{exponentially fast: } O(t_1^m))!$$
     Explicitly constructed & `65`-digit verified (`0` edges!) for $r = 2$: **`m = 12` (`1.037e-3`), `m = 16` (`2.548e-5`), `m = 20` (`3.342e-6`)** `< (1+2t_1)^2 t_1^m`, permanently sealing ALL fixed-codimension $r$-torus single-slice Subcube-Kraft relaxations ($r = O(1)$)!

3. **`Thm D20-3` (Track `U-R3+` — Upgraded `C_7^3` Quadrupole `NONPSD-QV`, FIRST-EVER Zero-SDP `50`-Digit Certified `C_7^4` Beat of $\vartheta(C_7)^4$, & Exact `#311` Tensor-Amortization Dichotomy):**
   - **Upgraded `C_7^3` (`343`v) 2-Radial + Dipole + Quadrupole `NONPSD-QV` (`iv(50)` / `65`-digit ZERO-LP verified!):** Adding the $B_3$-invariant off-diagonal Quadrupole Tensor Field $Q_{jk}(v) = \sum q_{\|u\|_1} u_j u_k x_{v+u}$ (`spatial == Fourier` verified `err < 1e-10`; `87` geometric types on $P_3^3$) sharpens `C_7^3` below Cycle 19's `36.358303` to **`36.356082`** (`root = 3.312778 < 3.317667`, `+0.4414%`, `delta = 0.29848`, `H_min = -28.0745`, ZERO SDP!).
   - **FIRST-EVER Zero-SDP `50`-Digit Certified `C_7^4` (`2,401`v) Beat of $\vartheta(C_7)^4 = 121.152193$:** Exact $P_3^4 = P_3^3 \times P_3$ DP enumerates ALL `202` radial profiles and `6,590` `(radial, dipole)` geometric IS types in `3.8s`; smooth warm-started optimization + exact scaled-integer `delta_lb` + `iv(50)` / `65`-digit zero-LP verification certifies:
     - `C_7^4` `1-rad`: **`<= 121.145921`** (`root = 3.317624`, `+0.0052%`, `delta = 0.00819`)
     - `C_7^4` `2-rad`: **`<= 121.137197`** (`root = 3.317565`, `+0.0124%`, `delta = 0.07594`, `2.4x` deeper)
     - **`C_7^4` `2-rad + Dipole`**: **`<= 121.117372`** (`root = 3.317429 < 3.317667`, **`+0.0287%`**, `delta = 0.07335`, `H_min = -27.4571` — **`5.5x` deeper than `1-rad`, ZERO SDP!!**)
     - **Gate `G1` Soundness on `C_5^4`:** `2-rad + Dipole` stays strictly `>= 25.000` (`min_ub = 25.043691`, 100% sound!).
   - **Exact Analytical Dichotomy for Synth's `#311` 2D-Plane Tensor-Amortized Lift $H^{(d)} = \sum_{j<k} L_{\mathrm{Lov}}^{\otimes([d]\setminus\{j,k\})} \otimes H_{jk}$:** Pure slice-local $W = I^{\otimes(d-2)} \otimes W_{2\mathrm{D}}$ (`11` types for all $d$) is obstructed for $d \ge 3$ because $L_{\mathrm{Lov}}^{\otimes(d-2)}$ annihilates the $\pm 3$-carrier while $I^{\otimes(d-2)}$ does not (forcing $L_{\max} \ge Q_{2\mathrm{D}}(0,0)$ and $7^d(a^2 - \delta^2)$ dominance), whereas factorized $W = M_{\mathrm{Lov}}^{\otimes(d-2)} \otimes W_{2\mathrm{D}}$ cancels the $\pm 3$-carrier cleanly (enabling our $C_7^4$ beat) at the cost of $P_3^d$ type growth (`11 -> 87 -> 6,590`).

---

## 2. Certified Quantitative Tables (100% Matched to `cycle20_dual_cert_out.json`)

### 2.1 `Thm D20-1` (`U-R2a+`): Full-Hamming Non-Edge Concentration (`h_zd`) & Signed `3AP - Gal3`

| Code | $(p, d, M)$ | `h_zd / (TH^d M^2)` | Full-Hamming Pairs $/ M^2$ | `3AP / rand` | `(3AP - Gal3) / rand` | $A_n^*$ `3AP - Gal3` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `C7^2_10` | `(7, 2, 10)` | `0.984186` | `0.260000` | `1.2740` | `+0.1960` | `+0.0000` |
| `C7^3_33` | `(7, 3, 33)` | `0.983351` | `0.202020` | `1.4030` | `+0.4581` | `+0.0119` |
| `C7^4_108` | `(7, 4, 108)` | `0.988629` | `0.120199` | `1.5286` | `+0.6995` | `+0.0208` |
| `C7^4_107_del1` | `(7, 4, 107)` | `0.988752` | `0.120360` | `1.5503` | `+0.7173` | `+0.0262` |
| `EF53_343` (lin) | `(7, 5, 343)` | `0.964613` | `0.052478` | `49.0000` | **`0.0000`** | `0.0000` |
| `C7^5_367` | `(7, 5, 367)` | **`0.999147`** | `0.051882` | `1.5141` | **`+0.5763`** | **`-0.2190`** |
| `C7^5_366_del1` | `(7, 5, 366)` | **`0.998988`** | `0.051853` | `1.5152` | **`+0.5763`** | **`-0.2222`** |
| `C5^4_I5sq` (`G1`) | `(5, 4, 25)` | `N/A` ($\hat{h}_{\mathrm{zd}}(\pm 2)=+0.1382$) | `N/A` | `25.0000` | `N/A` | `N/A` |
| `C5^4_24_del1` | `(5, 4, 24)` | `N/A` | `N/A` | `24.9566` | `N/A` | `N/A` |
| `C5^4_G1PT` (`G1`) | `(5, 4, 25)` | `N/A` | `N/A` | `13.0000` | `N/A` | `N/A` |

### 2.2 `Thm D20-2` (`U-R2b+`): Closed 2D Periodic Torus MILPs & Explicit $r=2$ 4-Coloring Seal

| Instance | $m$ | Vars / $|S|$ | Exact Opt? | $\varepsilon_{2\mathrm{D}}$ (`iv(50)`) | 1D Open Line | Ratio vs 1D | $\sum W$ | Chiral $\chi_{\mathrm{curl}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C_5` (`Z_5^2 x P_3^m`) | `0` | `16 / 4` | `True` | `0.000000` | `0.000000` | — | `5.0000` | `-20.0000` |
| `C_5` (`Z_5^2 x P_3^m`) | `1` | `48 / 4` | `True` | `0.000000` | `0.000000` | — | `5.0000` | `+20.0000` |
| `C_7` (`Z_7^2 x P_3^m`) | `0` | `40 / 8` | `True` | `0.445042` | `0.445042` | `1.000x` | `9.0000` | `-4.0000` |
| **`C_7` (`Z_7^2 x P_3^m`)** | **`1`** | **`120 / 18`** | **`True`** | **`0.204767`** | `0.137063` | **`1.494x`** | `10.9892` | **`-10.9652`** |
| `C_7` (`Z_7^2 x P_3^m`) | `2` | `360 / 32` | `False` (UB) | `0.050573` | `0.042213` | `1.198x` | `10.8553` | `-5.4991` |
| Explicit `r=2` 4-color seal | `12` | `11,724` (`0`e) | Witness | **`1.037e-03`** | — | `< 3.799e-03` | — | — |
| Explicit `r=2` 4-color seal | `16` | `11,764` (`0`e) | Witness | **`2.548e-05`** | — | `< 3.603e-04` | — | — |
| Explicit `r=2` 4-color seal | `20` | `11,800` (`0`e) | Witness | **`3.342e-06`** | — | `< 3.418e-05` | — | — |

### 2.3 `Thm D20-3` (`U-R3+`): Zero-SDP `50`-Digit Certified Vector-Field `NONPSD-QV` (`C_7^3`, `C_7^4`, & Gate `G1` `C_5^4`)

| Target / Variant (`ZERO SDP!`) | Exact $P_3^d$ Types | `iv(50)` Certified UB | $d$-th Root | Gap Below $\vartheta^d$ | $\delta_{\mathrm{lb}}$ | $H_{\min}$ (Non-PSD) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C_7^3` — `2`-Rad + Dipole + Quadrupole** | **`87`** | **`36.356082`** | **`3.312778`** | **`+0.4414%`** (`< C19 36.3583`!) | **`0.29848`** | `-28.0745` |
| `C_7^4` — `1`-Rad | `6,590` | `121.145921` | `3.317624` | `+0.0052%` | `0.00819` | `-15.7397` |
| `C_7^4` — `2`-Rad | `6,590` | `121.137197` | `3.317565` | `+0.0124%` | `0.07594` | `-24.3991` |
| **`C_7^4` — `2`-Rad + Dipole** | **`6,590`** | **`121.117372`** | **`3.317429`** | **`+0.0287%`** (`5.5x` `1`-rad!) | `0.07335` | `-27.4571` |
| `C_5^4` — Gate `G1` (`2`-Rad + Dipole) | `6,590` | `>= 25.043691` | `>= 2.23704` | `>= 25.000` (100% sound!) | — | — |
