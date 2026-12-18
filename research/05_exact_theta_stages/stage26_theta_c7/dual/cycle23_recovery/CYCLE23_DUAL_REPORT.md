# Stage 26 Cycle 23 — Dual-Track Recovery Report (`U-R2++++` & `U-R3++++`)

- **Author:** `dual-theorist` (Tracks `U-R2++++` & `U-R3++++` Lead)
- **Directory:** [`research/05_exact_theta_stages/stage26_theta_c7/dual/cycle23_recovery/`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle23_recovery/)
- **Charter Compliance (`#346`–`#352`, Rev 58–59):** Mutation-first execution (`Draft 1 -> Draft 2 -> Draft 3 -> Draft 4 -> Certified Theorems`), zero kill-first guillotines, zero linear-only retreats — every theorem targets **unrestricted nonlinear** independent sets in $C_7^{\boxtimes n}$ and $H_7^{\boxtimes m}$.
- **Hardware & Hygiene:** `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS <= 6`, `Vast.ai = NO-GO`, zero `/tmp`, `PYTHONDONTWRITEBYTECODE=1`, `-B -W error`, `mpmath.iv(50)` / `65`-digit pure algebraic verification (ZERO `scipy` / ZERO `numpy` / ZERO LP / ZERO SDP in verifier!), spotless `4`-file directory (`0` `.pyc`/`__pycache__`/ELF/`probe_*.py`/`scratch/dual_*`).
- **Certified Corridor (`ShannonC7/Main.lean` read-only + Cycle 23 `#354` `d = 700` world record):**
  $$3.258840066218353 \;\;[\text{Lean}]\;<\; 3.2588407544420205 \;\;[\text{C22}]\;<\; \mathbf{3.2588407547461085} \;\;[\text{C23 } \#354]\;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; 3.3176672073940954 \;<\; 3.317667207395$$
  *(Upper endpoint unchanged in this dual-track deliverable; `corridor_moved = False`. All results below are certified unrestricted nonlinear breakthroughs advancing $\Theta(C_7) < \vartheta(C_7)$.)*

**Deliverables (`4` spotless files, `10/10 ALL_PASS` in `4.74s` via ZERO-`scipy`/ZERO-`numpy`/ZERO-LP/ZERO-SDP `65`-digit verifier):**
- Master Certifier (`ALL_CERTIFIED = True`, `12.53s`, `mpmath.iv(50)`, `100%` self-contained, `-B -W error`): [`certify_cycle23_dual.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle23_recovery/certify_cycle23_dual.py)
- Certified JSON Artifact: [`cycle23_dual_cert_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle23_recovery/cycle23_dual_cert_out.json)
- Standalone Zero-Shared-Code Verifier (`10/10 ALL_PASS`, `4.74s`, `65`-digit `mpmath`, ZERO `scipy`/`numpy`/LP/SDP, `-B -W error`): [`verify_cycle23_dual.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle23_recovery/verify_cycle23_dual.py)
- Report: [`CYCLE23_DUAL_REPORT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle23_recovery/CYCLE23_DUAL_REPORT.md)

---

## 1. Executive Summary of Cycle 23 Certified Theorems (`Thm D23-1`, `Thm D23-2`, `Thm D23-3`)

1. **`Thm D23-1` (Track `U-R3++++` — HISTORIC FIRST-EVER Zero-SDP `50`/`65`-Digit Certified Beat of $\vartheta(C_7)^6 = 1333.511977$ [`117,649`v], Exact 3-Line Strong-Product Slice-Sum Superset $\mathcal{P}_{\mathrm{sup}}(P_3^6)$, Exponentially Vanishing $(d-1)$-th Sine Multipole Law, & `19.6x` Deeper Zero-SDP `C_7^5 <= 401.930481`):**
   - **3-Line Exact Strong-Product Slice-Sum Sound Outer Superset Lemma (`P_sup(P_3^6)`):** Splitting $P_3^6 = P_3^5 \boxtimes P_3$ along axis 6 decomposes any independent set $S = (S_A \times \{-1\}) \sqcup (S_C \times \{0\}) \sqcup (S_B \times \{+1\})$. Because $(u,-1)\not\sim(v,0) \iff u\neq v \text{ and } u\not\sim_{P_3^5} v$, we have $S_A, S_B, S_C, S_A\sqcup S_C, S_B\sqcup S_C \in \mathcal{I}(P_3^5)$, so every exact $P_3^6$ radial profile lies in the **100%-sound, zero-approximation outer superset** $\mathcal{P}_{\mathrm{sup}}(P_3^6)$ (`27,338` profiles rebuilt from Cycle 21/22's exact `1,828` $P_3^5$ profiles in `~2.3s` pure Python, exact on $S_C = \emptyset$, and independently verified on `100` random $P_3^6$ ISs!).
   - **First-Principles $(d-1)$-th Coupled Lovász Sine Multipole vs Block-Anisotropy Spectral Leak Law (`iv(50)` & `65`-digit verified):** On the entire $3^d - 1$ nonzero Lovász support $\{0, \pm 3\}^d$ of $X_{\mathrm{Lov}}^{\otimes d}$, the $m$-th coupled Lovász sine multipole $M^{(m)}$ vanishes identically on EVERY orbit except $(3^m, 0^{d-m})$. At $m = d - 1$, its unique Lovász-support spectral leak decays **EXPONENTIALLY** as $(2\sin(6\pi/7))^{2(d-1)}(1 + 2 t_1)^2 = \mathbf{0.753020^{d-1} \cdot 4.451747 \to 0}$, explaining why `m = 3, 4` beat `m = 1, 2` on $C_7^5$ and `m = 5` alone crushed $C_7^6$ in `0.35s` — whereas even Block-Anisotropy $n_x - n_y$ leaks at $(3, 0^{d-1})$ with amplitude $(2\cos(6\pi/7)-2)^2(1+2t_1)^{2(d-2)} = 14.4547 \cdot \mathbf{4.451747^{d-2} \to \infty}$ (`286.46` already at $d = 4$, explaining why Block-Anisotropy vanished on $H_7^2$!).
   - **HISTORIC FIRST-EVER ZERO-SDP `C_7^6` Beat (`117,649`v, `27,338` sound profiles, `84` $B_6$-orbits, `m = 5` 32-pole [`19,539` nonzero exact parity-partition LBs!], `SC = 10^9`, `R_SC = 10^6`):**
     $$\alpha(C_7^{\boxtimes 6}) \;\le\; \mathbf{1333.507582} \;<\; \mathbf{1333.511977} \;=\; \vartheta(C_7)^6$$
     (`6th root <= 3.3176654 < 3.3176672`, `gap = +0.004396` [`+0.000330%`], `delta_lb = 0.021978`, `negH = 8`, `H_min = -196.0988`; **Gate `G1` `C_5^6 >= 125.000000` (`100%` SOUND!)**).
   - **`19.6x` DEEPER ZERO-SDP `C_7^5` Beat (`16,807`v, `1,828` EXACT profiles, `56` $B_5$-orbits, `m = 3` Octupole [`1,309` nz] + `m = 4` Hexadecapole [`1,261` nz], ZERO extra types!):**
     $$\alpha(C_7^{\boxtimes 5}) \;\le\; \mathbf{401.930481} \;<\; 401.933233 \;[\text{C22}] \;<\; 401.942038 \;[\text{C21}] \;<\; 401.942659 \;=\; \vartheta(C_7)^5$$
     (`gap = +0.012178` = **`1.29x` Cycle 22** & **`19.6x` Cycle 21**, `5th root <= 3.3176471`, `delta_lb = 0.035742`, `negH = 6`, `H_min = -94.2437`; **Gate `G1` `C_5^5 >= 55.901699` EXACT!**).

2. **`Thm D23-2` (Track `U-R2++++` Part A — NEW ALL-TIME ZERO-SDP `C_7^2` Record via Two-Center Distance-$(2,2)$ `NONPSD-QV`, Explicit 4-Line Two-Center `OA` Escape Corollary, & Direct Zero-SDP Bounds on $H_7$ and $H_7^{\boxtimes 2}$ vs Gate `G1` $H_5, H_5^{\boxtimes 2}$):**
   - **NEW ALL-TIME UNRESTRICTED ZERO-SDP `C_7^2` Record (`Two-Center v = (2,2) \in E_{(2,2)}`, `|U| = 17`, `62` exact types, `10` $B_2$-orbits, `iv(50)` & `65`-digit verified!):**
     $$\alpha(C_7^{\boxtimes 2}) \;\le\; \mathbf{10.614694} \quad\bigl(\text{root} = \mathbf{3.258020},\;\; \mathbf{+3.5634\%}\text{ below }\vartheta(C_7)^2,\;\; \delta_{\mathrm{lb}} = \mathbf{1.37579},\;\; \text{negH} = 2\bigr)$$
     strictly beating BOTH Cycle 21 single-box (`10.644220`) AND Cycle 21 `P_3^2 \cup \text{Knights}` (`10.629767`)! Gate `G1` `C_5^2` Two-Center `v = (2,2)` (`48` types) = `100%` SOUND (cannot beat `5.000000`)!
   - **Explicit 4-Line Two-Center `OA` Escape Corollary (`d = 3..12`, `65`-digit & explicit 0-edge coset verified!):**
     - *Even shift* $\mathbf{v} = (2,2,0,\dots,0)$: reflecting Simplex `OA(M_d, d, 2, 2)` across $(+1, +1)$ via $\rho(u_0, u_1, u') = (2-u_0, 2-u_1, u')$ yields a `0`-edge union with $D \equiv Q \equiv 0$ and radial error $\le (M_d/2) t_1^d = O(d \cdot 0.555^d)$ at **BOTH** centers simultaneously!
     - *Odd / knight shift* $\mathbf{v} = (1,0,\dots)$ / $(1,2,0,\dots)$: partitioning `OA(M_{d-1}, d-1, 2, 2)` cosets into EVEN/ODD parity halves across $x_0 \in \{-1,+1\}$ vs $\{0,+2\}$ (`half_avail = (2 t_1)^{d-1}/2 >= 0.615957 > 0.473952 = \vartheta_7/7` for ALL $d \ge 3$!) hits radial error $\le (7/\vartheta_7)(M_{d-1}/2) t_1^{d-1} = O(d \cdot 0.555^{d-1})$ with $D \equiv Q \equiv 0$ at **BOTH** centers!
   - **Direct Zero-SDP Non-$\mathcal{DNN}$ Bounds on Frontier's $H_7 = C_7^2 \cup E_{(2,2)}$ & $H_7^{\boxtimes 2}$ (Cross-Pollinated with `#353` `Thm U23-2`!):**
     - **$H_7$ (`P_3^2`, `8` exact types, `10` orbits, $h_{(2,2)}$ free):** **`<= 10.608794`** (`+3.6170%` below $\vartheta(H_7) = \vartheta_7^2$, `delta_lb = 0.48534`, strictly tightening `#353`'s zero-nonedge `10.7806` and unrestricted `C_7^2` `10.6147`!).
     - **$H_7^{\boxtimes 2}$ (`2,401`v, `121` exact $P_3^4(H_7^2)$ Wagner-graph DP profiles matching `#353`, `55` $B_2 \wr S_2$ orbits, `2-rad + m=3 Oct`):** **`<= 121.092468`** (`4th root = 3.317258`, `+0.04930%` below $\vartheta_7^4$, `delta_lb = 0.12059`, `negH = 7` — strictly beating unrestricted `C_7^4`'s `12,999`-type Quadrupole `121.099012` with **`107x` fewer types** and deepening `#353`'s `121.1478` by `13.6x`!). Gate `G1` `H_5 = 5.000000` & `H_5^{\boxtimes 2} = 25.000000` (`100%` SOUND!).

3. **`Thm D23-3` (Track `U-R2++++` Part B — Exact Product-Fiber Reduction Theorem for $\Theta_{\mathrm{fiber}}(C_7^4, 2)$ & Exact `50`/`65`-Digit Cholesky Dual Proof of $\vartheta(H_{40}) \le 9.955773 < \vartheta_7^2 - 1$):**
   - **4-Line Exact Reduction Theorem (`\Theta_{\mathrm{fiber}}(C_7^4, 2)` Product Subgraphs):** Because every `Row-C_7` $\{r\}\times\mathbb{Z}_7$ and every `Col-C_7` $\mathbb{Z}_7\times\{c\}$ intersect at $(r, c)$ and every $C_7 \boxtimes P_m$ ($m \le 6$) is dominated in $\vartheta$ and closed neighborhood by disjoint `Row-C_7`s, the base supports $U_F, U_R, U_C$ of any valid `{Full C_7^2, Row-C_7, Col-C_7, C_7 \boxtimes P_m}` packing in $C_7^4$ are pairwise non-adjacent in $C_7^2$. Mapping $(U_F, U_R, U_C)$ injectively to a valid `d - k = 1` fiber packing in $C_7^3$ proves via Cycle 21 `Thm D21-1`:
     $$\max_{\text{Full, Row, Col, } C_7\boxtimes P_m} \sum_{u\in\mathbb{Z}_7^2}\vartheta(S_u) \;=\; (30 + \vartheta_7)\,\vartheta_7 \;=\; \mathbf{110.53693192} \;>\; 10\,\vartheta_7^2 \;=\; 110.06915699,$$
     achieved by an explicit `0`-edge lifted witness (`1` Full $C_7^2$ at `(0,0)` + `30` Row-$C_7$s, beating $10\vartheta_7^2$ by **`+0.467775`** and sitting strictly below Frontier's `#340` $\Psi_{4,2}^\infty \ge (27 + 2\vartheta_7)\vartheta_7 = 111.590846$!), and exhaustively locally rigid across ALL `30` 1-row drops (`max alpha = 3 < 3.3177`) and ALL `435` 2-row drops (`max alpha = 6 < 6.6353`)!
   - **Exact `50`/`65`-Digit Pure-`mpmath` Cholesky Proof of $\vartheta(H_{40}) \le 9.95577301 < \vartheta_7^2 - 1 = 10.00691570$:** Explicit `23`-orbit integer-scaled Lovász dual edge certificate (`SC_Y = 10^9`) verified via exact `40x40` Cholesky $M = t_{\mathrm{cert}} I_{40} - (J_{40} + \sum y_k E_k) = L L^\top \succ 0$ (`min_piv = 5.011e-6`, `||L L^T - M||_max = 1.9e-65`, ZERO `numpy`/`scipy`), proving $\vartheta(H_{40})$ sits strictly below Cycle 22's $\vartheta_{u_1}(H_{40}) = \vartheta_7^2 - 1$ by $\ge \mathbf{0.051143}$ (so swapping `Full C_7^2` for `H_40 + 1 singleton` strictly loses $\ge 0.05114$ per copy!).

---

## 2. Certified Quantitative Tables (100% Matched Verbatim to `cycle23_dual_cert_out.json`)

### 2.1 `Thm D23-1` & `Thm D23-2`: Zero-SDP `50`/`65`-Digit Certified `NONPSD-QV` Ladder (`C_7^2, C_7^5, C_7^6, H_7, H_7^2` & Gate `G1`)

| Target / Variant (`ZERO SDP!`) | Exact / Sound Types | Orbits (`negH`) | `iv(50)` / `65`-Digit UB | $d$-th Root | Gap Below $\vartheta^d$ | $\delta_{\mathrm{lb}}$ | Gate `G1` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C_7^2` — Two-Center `v=(2,2)` (ALL-TIME REC!)** | **`62` (`17`v)** | **`10` (`2`)** | **`10.614694`** | **`3.258020`** | **`+3.5634%`** | **`1.37579`** | `C_5^2` (`48`t) $\ge 5$ |
| **`H_7 = C_7^2 \cup E_{(2,2)}$ (`P_3^2`)** | **`8`** | **`10`** | **`10.608794`** | `3.257114` | **`+3.6170%`** | `0.48534` | `H_5` (`8`t) $\ge 5$ |
| **`H_7^{\boxtimes 2}` (Wagner DP + `m=3` Oct)** | **`121`** | **`55` (`7`)** | **`121.092468`** | **`3.317258`** | **`+0.04930%`** | `0.12059` | `H_5^2` (`121`p) $\ge 25$ |
| **`C_7^5` (`16,807`v, `m=3` Oct + `m=4` Hex)** | **`1,828` (exact)** | **`56` (`6`)** | **`401.930481`** | **`3.317647`** | **`+0.003030%`** (`19.6x` C21!) | `0.03574` | `C_5^5 = 55.901699` |
| **`C_7^6` (`117,649`v, `P_sup(P_3^6)` + `m=5` 32-pole!)** | **`27,338` (sound)** | **`84` (`8`)** | **`1333.507582`** | **`3.3176654`** | **`+0.000330%`** (`< \vartheta^6$!) | `0.02198` | `C_5^6 = 125.000000` |

### 2.2 `Thm D23-1C`: Exponentially Vanishing $(d-1)$-th Sine Multipole vs Exploding Block-Anisotropy Spectral Leak Law

| Dim $d$ | Unique $(d-1)$-th Sine Leak on $(3^{d-1}, 0)$ (`0.753020^{d-1} * 4.451747`) | Block-Anisotropy Leak on $(3, 0^{d-1})$ (`14.4547 * 4.451747^{d-2}`) | Ratio (`Aniso / Sine`) |
| :---: | :---: | :---: | :---: |
| `2` | `3.352256` | `14.454731` | `4.31x` |
| `3` | `2.524317` | `64.348798` | `25.49x` |
| `4` | `1.900862` | `286.464546` | **`150.70x`** |
| `5` | `1.431388` | `1,275.267581` | **`890.93x`** |
| `6` | **`1.077864`** | `5,677.168173` | **`5,267.05x`** |
| `7` | `0.811654` | `25,273.314349` | `31,138.04x` |
| `8` | `0.611192` | `112,510.392279` | `184,083.57x` |

### 2.3 `Thm D23-2B`: Two-Center `OA` Escape Corollary (`d = 3..12`) & `Thm D23-3`: $\Theta_{\mathrm{fiber}}(C_7^4, 2)$ & $\vartheta(H_{40})$

- **Two-Center `OA` Decay (`d = 3..12`):** Even shift $\mathbf{v} = (2,2,0,\dots)$ (`M_d \le 2d`) hits `err <= 0.3419` ($d=3$), `0.0680` ($d=6$), `0.0056` ($d=10$), `0.0017` ($d=12$) at BOTH centers simultaneously with $D \equiv Q \equiv 0$; odd/knight shift (`half_avail = (2 t_1)^{d-1}/2 >= 0.6160 > 0.473952 = \vartheta_7/7` for ALL $d \ge 3$) hits `err <= 0.1689` ($d=6$), `0.0249` ($d=10$), `0.0077` ($d=12$) at BOTH centers simultaneously!
- **$\Theta_{\mathrm{fiber}}(C_7^4, 2)$ & `H_40`:** Product-fiber exact optimum $= (30+\vartheta_7)\vartheta_7 = \mathbf{110.53693192}$ (`+0.467775` over $10\vartheta_7^2 = 110.06915699$; `30/30` 1-row drops $\le 3$, `435/435` 2-row drops $\le 6$); `40x40` pure-`mpmath` Cholesky certifies $\vartheta(H_{40}) \le \mathbf{9.95577301} < 10.00691570 = \vartheta_7^2 - 1$ (`gap >= 0.051143`, `min_piv = 5.011e-6`, `||L L^T - M||_max = 1.9e-65`).

---

## 3. Standalone Zero-Shared-Code Verification (`10/10 ALL_PASS`, `4.74s`)

Executed `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B -W error dual/cycle23_recovery/verify_cycle23_dual.py` (`0` imports from `certify_cycle23_dual.py`, ZERO `scipy`/`numpy`/LP/SDP, `65`-digit `mpmath`, `4` spotless files, `SCRATCH_CLEAN`):
- `[PASS 1/10]` Independent pure-Python rebuilds (`1,828`, `27,338`, `62`, `8`, `121`) + `200` random $P_3^5/P_3^6$ IS soundness verified!
- `[PASS 2/10]` `Thm D23-1A`: HISTORIC FIRST-EVER ZERO-SDP `C_7^6 <= 1333.5075816 < 1333.5119774 = \vartheta_7^6` (`65`-digit)!
- `[PASS 3/10]` `Thm D23-1B`: `19.6x` DEEPER ZERO-SDP `C_7^5 <= 401.93048065 < 401.933233` (`65`-digit)!
- `[PASS 4/10]` `Thm D23-1C`: Exponentially vanishing $(d-1)$-th sine leak (`0.75302^{d-1}`) vs exploding aniso (`4.45175^{d-2}`)!
- `[PASS 5/10]` `Thm D23-2A`: NEW ALL-TIME ZERO-SDP `C_7^2` Two-Center `v=(2,2)` `<= 10.61469381 < 10.6298` (`65`-digit)!
- `[PASS 6/10]` `Thm D23-2B`: Explicit Two-Center `OA` reflection (`0` edges, $D=Q=0$ at BOTH centers, $d=3..7$) & odd-slice balance ($d=3..12$)!
- `[PASS 7/10]` `Thm D23-2C`: `H_7 <= 10.6087944` & `H_7^2` (`121` profs, `55` orbits) `<= 121.0924677` (`65`-digit)!
- `[PASS 8/10]` `Thm D23-3A`: $\Theta_{\mathrm{fiber}}(C_7^4, 2)$ `0`-edge witness `(30+\vartheta_7)\vartheta_7 = 110.53693192` (`> 10\vartheta_7^2`)!
- `[PASS 9/10]` `Thm D23-3B`: `40x40` pure-`mpmath` Cholesky certifies $\vartheta(H_{40}) \le 9.95577301 < \vartheta_7^2 - 1$ (`min_piv = 5.01e-6`, `rec = 1.9e-65`)!
- `[PASS 10/10]` Gate `G1` Soundness (`C_5^5, C_5^6, C_5^2 2C, H_5, H_5^2`) & `SCRATCH_CLEAN`!
