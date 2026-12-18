# Cycle 29 Target D (`@inventor-sift`) — Cubic-Field Minkowski Lattices, $\mathbb{F}_7$-Linear Bounds, Continuous Fejér–Lovász Kernel & Multi-Round KMS Ceilings (`Sprint 1 of 2`)

**Mission:** Execute Cycle 29 (`Sprint 1 of 2: Cycles 29–30`, Option 1) Subgoals `M29-S1` and `M29-S2` under [CYCLE29_PLAN.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/CYCLE29_PLAN.md):
1. **`M29-S1`:** Analyze $\mathbb{Z}[2\cos(2\pi/7)]$ Minkowski lattices and $\mathbb{F}_7[t]/(t^3)$ modules in $(\mathbb{Z}/7\mathbb{Z})^{3m}$, $\mathbb{F}_7$-linear code rate bounds vs $\log_7(\vartheta_7) = 0.616299$, and the continuous-vs-discrete cube-packing (`3.5^n` vs `3.317667^n`) Keller–Perron defect.
2. **`M29-S2`:** Quantify multi-round correlated Lovász-umbrella / KMS rounding ($t = 1, 2, 4, 8, 16$) across `C5`, `C7`, `C5_sq`, `C7_sq`, `C7_cube`, and `C7_p4`, plus Rödl-nibble / LLL / codegree ceilings vs `3.258839` and `3.317667`.

**Verification Artifact:** [verify_cycle29_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/sift/verify_cycle29_sift.py) | **JSON Data:** [cycle29_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/sift/cycle29_sift_results.json)  
**Standalone Run:** `8.405s`, exit `0`, zero warnings (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error`), `gate_harness.py`: `FULL_PASS` (`6.835s`), Probe 2 cross-check `max_err = 2.07e-07` ([probe_highfugacity_contours_and_cubic_lattices_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/coder/probe_highfugacity_contours_and_cubic_lattices_results.json)).

---

## Gate `G1–G4` Scorecard & Option-1 Status

| Gate | Verdict | Verified Evidence (Cycle 29) |
| :--- | :--- | :--- |
| **`G1` ($C_5^{2m}$ non-violation)** | **PASS** | `C5^{4,6}_{lin,nonlin}` verified; continuous $\mathbb{T}_5$ Fejér–Lovász kernel satisfies $\sup_{\xi \ge 1} \hat{w}_{\mathrm{cont}}(\xi) = 1.280790 < 2.236068 = \vartheta(C_5)$; multi-round KMS gives `C5=2.0`, `C5_sq` `2.0000..2.0062` (`max=5`). |
| **`G2` (Complement lock & calibration)** | **PASS** | `Haemers27=6`, `K(7,3)=15`, `C7_compl_p4=17`; Lovász baseline `C7_compl=2.109916`, `C7 * C7_compl = 7.000000`. |
| **`G3` (Submultiplicativity)** | **PASS** | Continuous Fejér–Lovász kernel $w_{\mathrm{cont}}$ tensorizes exactly across $\mathbb{T}_7^n$ (`q=1..20 -> 3.31766721`); discrete linear/submodule codes satisfy submultiplicativity. |
| **`G4` (Strict `< 3.317667` or asymptotic `-> 3.317667`)** | **FAIL** | Minkowski ideals $\le 2.9162$, $R_7$-modules $\le 2.9478$, $\mathbb{F}_7$-linear codes $\le 3.2141$ (`0.6000 < 0.6163`), Rödl/LLL $= 2.3333$, $t$-round KMS $\approx 3.000..3.006$; continuous $\mathbb{T}_7$ Fejér–Lovász locks $\vartheta_{\mathrm{cont}}(\mathbb{T}_7) = \vartheta(C_7) = 3.31766721$. |

---

## 1. Theorem S29.1 (`M29-S1`): Cubic-Field Minkowski Lattices, $\mathbb{F}_7$-Linear Bounds & Continuous Fejér–Lovász Keller–Perron Defect

### 1.1 Cubic Field $\mathbb{Z}[2\cos(2\pi/7)]$ Minkowski Lattices & $R_7$-Submodules
Let $\eta = 2\cos(2\pi/7)$ with minimal polynomial $x^3 + x^2 - 2x - 1 = 0$ and real conjugates `[1.246980, -0.445042, -1.801938]`. Modulo $7$, $x^3 + x^2 - 2x - 1 \equiv (x - 2)^3 \pmod 7$, so $(7) = \mathfrak{p}^3$ is **totally ramified** with $\mathfrak{p} = (\eta - 2)$ and $\mathcal{O}_K / 7\mathcal{O}_K \cong R_7 := \mathbb{F}_7[t]/(t^3)$:
- **Continuous Minkowski Ideal Cube Packings ($\det V_{\mathrm{mink}} = -7$):**
  * $\mathcal{O}_K$: `covol = 7`, `min_Linf = 1.0`, cube density `0.142857`, effective base `1.829653`.
  * $\mathfrak{p}^1$: `covol = 49`, `min_Linf = 3.048917`, cube density `0.578417`, effective base `2.916185 < 3.0`.
  * $\mathfrak{p}^2$: `covol = 343`, `min_Linf = 5.158834`, cube density `0.400277`, effective base `2.579417 < 3.0`.
- **Discrete $R_7$-Submodules in $(\mathbb{Z}/7\mathbb{Z})^{3m}$:**
  * $m=1$ ($n=3$): $(t^2) = \mathrm{span}_{\mathbb{F}_7}(4, 3, 1)$ is valid (`dim=1`, `7^{1/3} = 1.912931`), while `dim=2` (`49 > 33`) is impossible.
  * $m=2$ ($n=6$): `170 / 343` free rank-1 dim-3 $R_7$-submodules are valid (`343`, `7^{3/6} = 2.645751`), while `dim >= 4` (`2401 > 1333.5`) is impossible.
  * $m=3$ ($n=9$): maximal integer dimension $\lfloor 9 \log_7(\vartheta_7) \rfloor = 5$ gives ceiling `7^{5/9} = 2.947806 < 3.0`.

### 1.2 $\mathbb{F}_7$-Linear Code Bounds vs $\log_7(\vartheta_7) = 0.616299$
For any $\mathbb{F}_7$-linear independent set $L \le \mathbb{F}_7^n$ of dimension $k$ with systematic generator $G = [I_k \mid P]$:
1. **Systematic Projection & Random GV Ceiling:** Since differences of $\{0, 1\}^k$ lie in $\{0, \pm 1\}^k$, $\{u P : u \in \{0, 1\}^k\}$ forms an independent set of size $2^k$ in $C_7^{\boxtimes (n-k)}$, forcing $2^k \le \vartheta_7^{n-k} \implies k/n \le \frac{\ln \vartheta_7}{\ln(2\vartheta_7)} = 0.633722$. Meanwhile, random systematic $P$ avoiding $(3^k-1)/2$ projective lines of $\{0, \pm 1\}^k \setminus \{0\}$ gives exact Gilbert–Varshamov rate $1 - \log_7 3 = 0.435425$ (`base = 7/3 = 2.333333`).
2. **Exact Dual Poisson-Summation Dichotomy:** By Poisson summation on $L$, $|L|$ approaches $\vartheta_7^n$ iff $L^\perp$ simultaneously has $\xi \notin \{0, \pm 1, \pm 2\}^n$ ($\forall \xi \in L^\perp \setminus \{0\}$), i.e., $L^\perp$ is an $\mathbb{F}_7$-linear independent set in $\overline{C_7}^{\boxtimes n}$ approaching $\vartheta(\overline{C_7})^n = 2.109916^n$.
3. **Exact Finite-$n$ CP-SAT Witnesses:** `(2,1)_7 -> 2.645751`, `(3,1)_7 -> 1.912931`, `(4,2)_7 -> 2.645751`, `(5,3)_7 -> 343` (`3.214096`, `k/n = 0.6000 < 0.616299`, `dual_in_012 = 6/48`), `(6,3)_7 -> 2.645751`, `(7,4)_7 -> 2401` (`3.040277`, `k/n = 0.5714`), while `(8,5)_7` (`16807 > 14677.85`) is impossible.

### 1.3 Continuous Fejér–Lovász Kernel & Keller–Perron Defect (`3.5^n` vs `3.317667^n`)
**Theorem S29.1 (Continuous Torus Collapse):** On the continuous torus $\mathbb{T}_m = \mathbb{R}/m\mathbb{Z}$ ($m \in \{5, 7\}$) with open confusion interval $(-2, 2)$, let $\Lambda(x) = (1 - |x|)_+$ and $c_1 = -\frac{m}{2(1 + \cos(\pi/m))}$. The explicit Fejér–Lovász dual kernel
$$w_{\mathrm{cont}}(x) = c_1 \big(\Lambda(x - 1) + \Lambda(x + 1)\big)$$
is supported strictly inside $(-2, 2)$, satisfies $\hat{w}_{\mathrm{cont}}(0) + m = \vartheta(C_m)$, and obeys:
- $\mathbb{T}_5$: $\sup_{\xi \ge 1} \hat{w}_{\mathrm{cont}}(\xi) = 1.280790 < 2.236068 = \vartheta(C_5)$;
- $\mathbb{T}_7$: $\sup_{\xi \ge 1} \hat{w}_{\mathrm{cont}}(\xi) = 1.739529 < 3.317667 = \vartheta(C_7)$.
Exact circulant Lovász LPs across $q$-refinements $C_{7q}^{(< 2q)}$ (`q = 1, 2, 3, 5, 10, 20`, up to $N = 140$) all match $\vartheta = 3.31766721$ (`keller_perron_defect = 0.182333`), and half-integer 2D torus $C_{14}^{(<4)\boxtimes 2}$ still has exact $\alpha = 10$. Thus the `3.5 - 3.317667 = 0.182333` Keller–Perron defect is an **odd-periodicity obstruction ($2 \nmid 7$) already present in the continuous torus $\mathbb{T}_7$**, not an integer-grid quantization defect.

---

## 2. Theorem S29.2 (`M29-S2`): Multi-Round Correlated KMS Rounding & Rödl-Nibble / LLL Ceiling

Deterministic $t$-round correlated rounding ($t = 1, 2, 4, 8, 16$) using centered Lovász-umbrella tensor embeddings $W_x^{(n)} = (u_x^{\otimes n} - r_n c^{\otimes n}) / \sqrt{1 - r_n^2}$ (`r_n^2 = (\vartheta_7/7)^n = 2.109916^{-n}`) produces:

| Graph | $N$ | $D = 3^n$ | $t=1$ `mean_root` | $t=8$ `mean_root` | $t=16$ `mean_root` | $t=16$ `max_size` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `C5` | `5` | `3` | `2.0000` | `2.0000` | `2.0000` | `2` |
| `C7` | `7` | `3` | `3.0000` | `3.0000` | `3.0000` | `3` |
| `C5_sq` | `25` | `9` | `2.0000` | `2.0000` | `2.0062` | `5` |
| `C7_sq` | `49` | `9` | `3.0000` | `3.0000` | `3.0042` | `10` |
| `C7_cube` | `343` | `27` | `3.0000` | `3.0000` | `3.0030` | `28` |
| `C7_p4` | `2401` | `81` | `3.0000` | `3.0012` | `3.0055` | `84` |

**Theorem S29.2 (Multi-Round Correlation Decay & Local-Nibble Barrier):**
1. On every edge $x \sim y$ of $C_7^{\boxtimes n}$, $\langle W_x^{(n)}, W_y^{(n)} \rangle = -\epsilon_n = -r_n^2/(1 - r_n^2) \sim -2.109916^{-n} \to 0$, while non-edge overlaps factorize ($\langle u_0, u_2 \rangle = 0.801938$, $\langle u_0, u_3 \rangle = 0.356896$), causing $t$-round Gaussian rounding (`t <= 16`) to lock onto product non-edge clusters at `3.000..3.006`, failing to reach `3.1623` (`C7_sq`), `3.2588` (`Wave25`), or `3.3177`.
2. Every edge of weight $w$ in $C_7^{\boxtimes n}$ has exact codegree $|N(0) \cap N(e)| = 2^w 3^{n-w} - 2$ (verified on $n=2$: `w=1 -> 4`, `w=2 -> 2`), meaning single-coordinate neighbors share `2/3` of their neighborhoods and $K_{2^n}$ cliques appear locally. Because degree $\Delta = 3^n - 1$ is exponential, even Shearer/Rödl-nibble $\frac{n \ln 3}{3^n} 7^n$ and LLL remain strictly trapped at exponential base $7/3 = 2.333333$.

---

## 3. Calibrations, `Rule #1`, & `gate_harness.py` Audit

- **Rule #1 Compliance:** `true` (Option-1 asymptotic lattice / continuous-torus / multi-round barrier audit; zero minor finite-$n$ lower-bound bumps above `3.258839180620259`).
- **Alon (1998) Single-Target Soundness:** `true`.
- **Verified Sizes:** `C5=2`, `C5_sq=5`, `C5^4_lin25=25`, `C5^4_nonlin25=25`, `C5^6_lin125=125`, `C5^6_nonlin125=125`, `C7=3`, `C7_compl=2`, `C7_sq=10`, `Haemers27=6`, `K(7,3)=15`, `C7_compl_p4=17`.
- **`gate_harness.py` (`Lovasz_baseline_S29`, `6.835s`):** `FULL_PASS` (`C5=2.236068`, `C7=3.317667`, `C7_compl=2.109916`, `C5_sq=5.000000`, `C7_sq=11.006916`, `K2=1.0`, `Gilbert32=5.333333`, `Haemers27=9.000000`, `Schlafli27=3.000000`, `g3_submultiplicative=true`, `g2_compl_lock=true`).

---

## 4. Cycle 30 Handoff (`Sprint 2 of 2`)

- **To `@gate-critic` & Cycle 30 Peers:** `M29-S1` and `M29-S2` close naive cubic-field Minkowski ideals (`<= 2.9162`), $R_7$-modules (`<= 2.9478`), random linear GV / Rödl-nibble / LLL (`2.3333`), multi-round KMS (`3.000..3.006`), and continuous $\mathbb{T}_7$ discretization (`\vartheta_{\mathrm{cont}} = \vartheta_7` via Fejér–Lovász). **Surviving Cycle 30 lower-bound frontier:** if $\Theta(C_7) \to \vartheta_7$, constructions MUST break single-letter / memoryless / nilpotent module symmetry via either (i) higher-dimensional **non-ramified / cross-block shifted nonlinear codes** (extending `(5,3)_7 = 343` / `367` / `Wave25` gluing asymptotically via expander/graph-product outer constraints on $L^\perp \le \overline{C_7}^n$), or (ii) testing whether any explicit linear/nonlinear code family can asymptotically surpass `3.258839` toward `3.317667`.
