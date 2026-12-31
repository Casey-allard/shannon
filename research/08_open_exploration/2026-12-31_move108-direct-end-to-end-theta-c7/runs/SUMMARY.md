# Move 108 Consolidated Summary — Direct End-to-End $\Theta(C_7)$ Proof Architectures

- **Baseline SHA:** `fb3a6ec2e0fb2708c90a4832f788c0b9d4bbc530` (`origin/main`)
- **Corridor Status:** Unchanged (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`; Lean 4: `3.258840066218353`; `d=700` `C23`: `3.2588407547461085`).
- **Environment:**
  - **Local macOS:** Single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`), dense `float64` `N <= 500`, zero `ortools` or `sympy` imports in `checks/*.py`.
  - **Remote `wick`:** 32 CPUs (`CUDA_VISIBLE_DEVICES=""`), C++ ILS and OR-Tools CP-SAT for Track C witness discovery (`scratch/trackC` wiped clean).
  - **Cross-Family Duels:** Multi-round `agy` (`gemini-4-neon` $\times$ `claude-opus-5-5`) executed in isolated `mktemp -d` directories; zero raw transcripts committed to Git.

## 1. Track A (`S3`) — `check_trackA_spectrum.py` (`PASS`, `data/trackA_spectrum.json`, `runs/trackA_summary.md`)

- **Strict 16-Check A3 Calibration Gauntlet:** Evaluates `K_1=1`, `C_5=sqrt(5)`, `P_6=3` (`P_6 =_{co} K_3_bar` verified), `G_27 in [6,7]`, `C_7_bar in (2.1099162642, sqrt(5)]` (`W32.3`), `H_8 <= 3.3016943425` (`H_8 <=_{co} C_7` verified), `C_7 < 3.3176672074`, exact $\sqcup$-additivity, and exact $\boxtimes$-submultiplicativity. Both Lovász $\vartheta$ (`G_27 = 9.00000009`, `C_7_bar = 2.10991627`, `C_7 = 3.31766721`) and $\bar\chi_f$ (`C_5 = 2.5`, `G_27 = 9.0`, `C_7 = 3.5`) fail; **zero** tested finite-$N$ candidates outside $\{\vartheta, H_f^{\mathbb{F}}, \bar\chi_f\}$ pass all 16 checks.
- **Proved Theorems & Structural Collapses:**
  - **Opus Theorem A (`proved`):** $\sup_k \Theta(C_5^{\boxtimes k}\boxtimes G_{27})5^{-k/2} \le 7 \iff \exists\,\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_5)=\sqrt{5}, \Phi(G_{27}) \le 7$.
  - **Complement Coupling (`proved`):** Any passing $\Phi$ satisfies $\Phi(\overline{G_{27}}) \ge 27/7 \approx 3.85714286 > 3 = \vartheta(\overline{G_{27}})$, $\Phi(\overline{C_7}) > 2.1099162642$, and (via Track C's $\alpha(C_7^3 \boxtimes C_5^2) \ge 166$) $\Phi(C_7) \ge 3.21400115$ (and $\ge 3.20716584$ from $\alpha(C_7^2 \boxtimes C_5) = 23$), making $\Phi$ strictly incomparable with $\vartheta$.
  - **$H_\approx(G) \ge R_{\mathrm{submod}}(G)$ (`= H_f^{\mathbb{C}}` on $C_5, C_7, \overline{C_7}$) & `Lemma R`/`Lemma T` (`proved` + `numerical`):** Kaplansky modularity in $P_k R^\omega P_k$ collapses trace-approximate matrix fits to $\ge R_{\mathrm{submod}}(G)$ (`= H_f^{\mathbb{C}}(G)` on $C_5, C_7, \overline{C_7}$; alt-proj violations below $H_f^{\mathbb{C}}$: `C5 d=2 r=4: 0.08914591`, `C5 d=4 r=9: 0.07859536`, `C7 d=2 r=6: 0.18867722`, `C7bar d=3 r=6: 0.08758923`).
  - **Pointwise `CAT(0)` (`proved` + `numerical`):** Collapses to $\mathcal{DNN}$ Schrijver $\vartheta'(G) = \vartheta(G)$ (`G_27 = 9.00000007`, `C_7 = 3.31766721`).
  - **3-Tensor & Krein–Schur Refutations (`proved` + `numerical`):** Static $\Phi_1$ violates $\alpha$ on `Sch \boxtimes G_27` (`21.0 < 27`), coherent $\Phi_1^{\mathrm{coh}}$ collapses to $\vartheta$ on `C_7` (`3.31766721`), asymmetric 3-tensor op-norm breaks submultiplicativity on `C_5^2` (`2.0824716^2 = 4.33668796 < 5`), $G_{27}^{\boxtimes k}$ Krein inertia obeys $(p_k, q_k) = ((7^k+5^k)/2, (7^k-5^k)/2)$ (`sigma_k = 5^k < 6^k`), and non-uniform subcube fibers on $C_5^{\boxtimes k}$ drive $\lambda_{\max}(V_- V_-^\top) \ge 2(\sqrt{5}/2)^r = \Omega(1.103^k) \to \infty$ (`r=1..8: 2.23606798..4.8828125`).
  - **Track B Cross-Pollination Check (`proved` + `computer-assisted`):** Track B's 2-point fake `(1-t)g* + t \delta_0` (`t=0.17`) already satisfies Cube-Face Packing (`0.83533251 <= 6/7`) and the Conservation $\eta$-marginal (`eta = 0.11875918`, `theta_7 * eta = 0.39400343 >= 0.09783468`) at rate $\vartheta_7$; $C_5$'s Conservation constant vanishes (`0.0`); $n=1$ binary Cube-Face (`<= 3`) breaks $\boxtimes$-submultiplicativity on $C_7^2$ (`10 > 9`, fractional relaxation hits Wall 3 `3.5`); and $G_{27}$'s $5K_2$ neighborhood leaves $G_{27}$ on Wall 1 (`9`), linking Track B's $r \ge 2$ corner term to Track A's higher-order tensor escape ($\Delta(\mathcal{T}_4)\setminus Q$).
- **Sharpest Open Crack:** Decide $\alpha(C_5^{\boxtimes 2} \boxtimes G_{27}^{\boxtimes 2}) \le 245$ (floor `180`, $H_f = 306.25$, $\vartheta = 405$).

## 2. Track B (`S1 <-> S6`) — `check_trackB_actual_set.py` (`PASS`, `data/trackB_actual_set.json`, `runs/trackB_summary.md`)

- **Proved All-$n$ Theorems on Actual $\{0,1\}$ $f_n = \mathbf{1}_{I_n}$:**
  - **Cube-Face Adjacent-Slice Packing:** $\mathbb{E}_{\mu_S}[n_0/n] \le 6/7 = 0.857143$, beating Lovász's 2-point fake $\mu^*$ (`0.947905`) by `+0.090762` per coordinate while tight at `4/5` on `C5_2` and `C5_tree5`.
  - **Exact $C_7$ Spectral-vs-Corner Conservation Law:** $\vartheta_7 \eta + \sum_{r \ge 2}((2u_1)^r - 2u_1)\bar{q}(r) \ge 0.09783468$ (verified `0.317667, 0.274776, 0.355368, 0.447020, 0.491965` on `I_3..I_367`), vanishing identically to `0.0` on $C_5^{2m}$ (`C5_2: 0.0`) and `C_5` `RADIUS` tree blocks.
  - **Cosine Concentration & $\nu_{u_1}$ 2D LP Bounds:** $\mu_f(|\frac{1}{n}\sum_j \cos\frac{2\pi k_j}{7}| \ge t) \le 2 e^{-t^2 n/4}$; $\mathbb{E}_{\nu_{u_1}}[n_0/n] \ge 0.301417$, $\mathbb{E}_{\nu_{u_1}}[n_2/n] \le 0.526050$.
  - **Sharpened `B2-B` & Unweighted HN Filtration:** $\vartheta_7^3+7\vartheta_7^2-49\vartheta_7+49=0$ ($\vartheta_7^d \notin \mathbb{Q}$) gives $H(X_A) \ge \ln(\alpha_n/\alpha_{n-d}) + (1 - \alpha_d\alpha_{n-d}/\alpha_n)\ln 2$ (`I_367` `k=1..4` lower bounds `1.30444..4.88796` vs. observed `1.94514..5.88649`; `C5_4_KF` `k=2` `g(2)=0.0`), and unweighted HN peeling forces top block size $m \to \infty$.
- **Diagnosed & Refuted Shortcuts:** `(1-t)g* + t \delta_0` ($t=0.17$), $C_5^{2m}$ $\psi_{0.65} = (s+s^2)^{k(x)} \ge 1$, `B2-A` asymptotic hole forcing via $d=2, 5$ split-corner hypercubes (and `Lemma K` slice $\pm 3$: `0.6728 < 1`), fixed-$\eta$ HN peeling (`Lemma F`), and `POSTERIOR.md` $E_{1/313}$ KL/$\mathrm{PD}(\alpha)$ floors (`1.308e-5`, `1.5e-4 < 0.000205`).
- **Surviving Frontier:** Global double-counting of the `0.09783468` Conservation Law tax into `S1` $I_{\mathrm{sep}}$ excess (`\eta >= 0.029489` vs. extensive $r \ge 2$ corner clustering) and $\ge 3$-point $\{0,1\}$-realizability of `(1-t)g* + t \delta_0`.

## 3. Track C (`S4`) — `check_trackC_constructions.py` (`PASS`, `data/trackC_constructions.json`, `runs/trackC_summary.md`)

- **Proved Theorems & Structural Ceilings:**
  - **C1:** $M_{\max}(\mathbb{T}_{3.5}^n) \equiv \alpha(C_7^{\boxtimes n}) \equiv \alpha(C_{14}^{(<4)\boxtimes n})$ $\forall n \ge 1$; triangular torus shears preserve cardinality; quasi-uniform linear maps $\le 7/3$ (or $7/2$); overlap-1 de Bruijn $\rho(T_A) \le \alpha(C_7) = 3.0$ (`{0,2,4}^2` attains `3.0 < 3.258859`); Cross-Block Binary Parity Obstruction (`CLARABEL` `vt_mackey_12pt = 3.0`, `vt_z14_8pt = 3.00000004`).
  - **C2:** Growing blocks $k_n \to \infty$ break `B52`, yet Motzkin–Straus caps every random mask $g \ge 0$ at $\alpha(C_7^{\boxtimes n})$ (`CLARABEL` `DNN` `C_7^{1,2}` gives `3.31766709`, `11.00691312`; `extract.py` on `R33-1` gives `21`); expurgated HOC seeds of rate $R > T$ retain $\bar{d}(S_n) \approx (3R/7)^n > 1.39665^n$, collapsing Turán/LLL/Shearer–AKS to `7/3` and Move 96 §5 masks ($s \le 0.6058$) to `2.540958`.
  - **C3:** Proves $r$-role complementary gluing (`Lemma C3.1`), the Exact $C_5^{\boxtimes k}$-Collapse Trichotomy (`Theorem C3.2`, $k=2$ fixed point $\Theta(C_7) \ge (\alpha(C_7^{\boxtimes d} \boxtimes C_5^{\boxtimes 2})/5)^{1/d}$), and Fekete–Bilinear Equivalence (`Theorem C3.3`, $(\eta_1\eta_2)^{1/(n_1+n_2)} > T/\vartheta_7 = 0.98227419$).
- **Verified `0`-Conflict Witnesses (`wick` + `check_trackC_constructions.py`):**
  - `C_7^2 x C_5 = 23` (`OPTIMAL`, $\eta = 0.93446$, rate `3.207166`), glued to **`106`** in $C_7^{\boxtimes 4}$.
  - `C_7^2 x C_5^2 >= 51` (`> 50`, rate `3.193744`), glued to **`521`** in $C_7^{\boxtimes 4} \boxtimes C_5^{\boxtimes 2}$.
  - `C_7^3 x C_5^2 >= 166` (`> 165`, rate `3.214001 > 33^{1/3}`), glued to **`5,517`** in $C_7^{\boxtimes 6} \boxtimes C_5^{\boxtimes 2}$.
  - `C_7^3 x C_5 >= 70` (`FEASIBLE`, exported; unexported `wick` warm CP-SAT bound `71`, rate `3.166585`).
- **Priority Targets to Beat `3.258858884021`:** $\alpha(C_7^{\boxtimes 4} \boxtimes C_5) \ge 253$, $\alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \ge 54$ (`k=2` fixed point $\to 3.286335$), or $\alpha(C_7^{\boxtimes 3} \boxtimes C_5) \ge 78$.
