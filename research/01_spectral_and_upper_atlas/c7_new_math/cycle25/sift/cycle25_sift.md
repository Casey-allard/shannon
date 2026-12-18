# Cycle 25 Target D (`M25-S1` & `M25-S2`): Supersaturation $e_{\min}(C_7^{\boxtimes n}, k)$ vs `Rule #1` & Integrality-Polynomial Fourier Collapse

- **Script & Data:** [verify_cycle25_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/sift/verify_cycle25_sift.py) -> [cycle25_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/sift/cycle25_sift_results.json)
- **Standalone Execution (`1T / 2 GiB prlimit / -B -u -W error`):** `24.741s` (`25.925s` real), exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `max_coder_cross_check_err = 4.951e-7` vs `@lab-coder` Probe 2 ([probe_deg6_sos_and_supersaturation_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/coder/probe_deg6_sos_and_supersaturation_results.json)), `gate_harness.py = FULL_PASS` (`2.789s`).
- **Active Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`G4` remains `FAIL`; no false bound claimed).

---

## 1. Theorem S25.1 (`M25-S1`): Exact Supersaturation $e_{\min}(C_7^{\boxtimes n}, k)$, Caro–Wei Dichotomy, & `Rule #1` Edge-Weight Obstruction

### 1.1 Exact & Certified Supersaturation Bounds (`n = 1, 2, 3`)
- **$n = 1$ ($\alpha = 3$, exact $2^7$ enum):** `e_min(C_7, k) = 2k - 7` for `k = 4..7` (`k=4: 1, k=5: 3, k=6: 5, k=7: 7`).
- **$n = 2$ ($\alpha = 10$, exact CP-SAT with valid $K_4$ & $C_7$ cuts, $\le 0.1\text{s}$/call):**

| `k` | `11` (`= floor(theta_7^2)`) | `12` | `13` | `14` | `15` | `16` |
|---|---|---|---|---|---|---|
| Exact `e_min(C_7^{\boxtimes 2}, k)` (`OPTIMAL`) | **`1`** | **`2`** | **`4`** | **`5`** | **`6`** | **`8`** |

- **$n = 3$ ($\alpha = 33$, warm-started CP-SAT with valid $K_8$ & $C_7^{\boxtimes 2}$ cuts, $\le 2.1\text{s}$/call):**
  - Certified `OPTIMAL`: `k=34 -> 1`, `k=35 -> 2`, **`k=36 (= floor(theta_7^3)) -> 3`**.
  - Certified bounds: `k=37 -> [4, 5]`, `k=38 -> [5, 7]`, `k=39 -> [6, 9]`, `k=40 -> [7, 11]`.
  - Exact $Z_3$-residual CP-SAT bounds: `k=36 -> [0.042652, 0.093982]`, `k=37 -> [0.023736, 0.097735]`.

### 1.2 Caro–Wei Equivalence & `Rule #1` Closing of Unweighted Supersaturation
1. **Unweighted Supersaturation Dichotomy:** By Caro–Wei ($\alpha(G[S]) \ge |S| / (1 + 2|E(S)|/|S|)$), for $k_n = \lfloor \vartheta_7^n \rfloor$:
   $$\frac{e_{\min}(C_7^{\boxtimes n}, k_n)}{k_n} \ge \frac{1}{2}\left(\frac{k_n}{\alpha(C_7^{\boxtimes n})} - 1\right).$$
   Thus proving exponential edge density $e_{\min}/k_n \ge (1+\delta)^n$ is equivalent to already proving $\Theta(C_7) \le \vartheta_7/(1+\delta)$, whereas any sub-exponential average degree $2|E(S_n)|/|S_n| = 2^{o(n)}$ implies $\Theta(C_7) = \vartheta_7$.
2. **`Rule #1` Edge-Weight Loophole (`G4` FAIL):** A uniform random subset $S \subset \mathbb{Z}_7^n$ of size $k_n = \lfloor \vartheta_7^n \rfloor$ has expected average degree $\frac{3\vartheta_7}{7} = 1.421857^n < c_{\mathrm{lov}}^{-n} = 1.801938^n$ ($c_{\mathrm{lov}} = 0.554958$). Hence unweighted edge counts $\le \frac{1}{2}(1.4219)^n k_n$ multiplied by worst-case $d=n$ Lovász edge weight $2 c_{\mathrm{lov}}^n$ decay exponentially as $(1.421857 \cdot 0.554958)^n = 0.789071^n \to 0$!
3. **Explicit Near-IS Extensions & Shift Overlaps (`n = 3..6`):**

| Witness Base (`|I|`) | `k = floor(theta_7^n)` | Outside `c_I = 1` pts | `tot_edges` | `edges / k` | `edge_pen` | `P_res` | `min_s overlap / |I|^2` |
|---|---|---|---|---|---|---|---|
| `C7_cube(33)` | `36` (`+3`) | `4` | `6` | `0.1667` | `0.079816` | `0.093981` | `0.9566` (`n=2: 0.9595`) |
| `C7_p4(108)` | `121` (`+13`) | `4` | `38` | `0.3140` | `0.117185` | `0.118441` | `0.9550` |
| `C7_p5(367)` | `401` (`+34`) | `8` | `116` | `0.2893` | `0.086710` | `0.089056` | `0.9702` |
| `C7_p6(1109)` | `1333` (`+224`) | `620` | `1369` | `1.0270` | `0.252574` | `0.252958` | `—` |

By contrast, thresholded `{3,4}^n` waves (`k=floor(theta_7^n)`) escalate `edges/k` from `0.0` (`n=1`) to `1.070` (`n=6`, `P_res = 0.993562`), and across all $s \neq 0$, shifted overlaps stay $\ge 0.9550 |I|^2$.

---

## 2. Theorem S25.2 (`M25-S2`): Integrality-Polynomial Fourier Constraints on $c_I(z) \in \mathbb{Z}_{\ge 0}$ & Exact $n \ge 2$ Nullspace Collapse

### 2.1 Exact Algebraic Identities, `c_I(z) <= 2^n`, & Moments (`C5^{1,2,4,6}`, `C7^{1..6}`, `Haemers27`, `K(7,3)`)
Since $z + \{-1,0,1\}^n \cong P_3^{\boxtimes n}$ has $\alpha(P_3^{\boxtimes n}) = 2^n$, EVERY independent set $I$ satisfies $c_I(z) \in \{0, 1, \dots, 2^n\}$ and $\mathbf{1}_I c_I = \mathbf{1}_I$, forcing $(1-\mathbf{1}_I) Q(c_I) = Q(c_I)$ for every polynomial vanishing at $1$ (`R_3 = P_3 = c(c-1)(c-2)` identically). Exact cubic Fourier Parseval `E[c_I^3]` holds to `< 2.3e-13` across all `15` cycle packings:

| Witness (`N`, `|I|`) | `E[c_I]` | `P_2 = E[c(c-1)]` | `P_3 = R_3` | `P_4` | `S_2 = E[(c-1)(c-2)]` | `max_c` (`<= 2^n`) |
|---|---|---|---|---|---|---|
| `C5^4_lin25` (`625, 25`) | `3.2400` | `8.3200` | `15.3600` | `15.3600` | `3.8400` | `4` (`<= 16`) |
| `C5^4_nonlin25` (`625, 25`) | `3.2400` | `8.0320` | `13.6320` | `11.9040` | `3.5520` | `4` (`<= 16`) |
| `C5^6_lin125` (`15625, 125`) | `5.8320` | `33.4720` | `181.2480` | `869.3760` | `23.8080` | `8` (`<= 64`) |
| `C5^6_nonlin125` (`15625, 125`) | `5.8320` | `31.5046` | `152.8896` | `639.6672` | `21.8406` | `8` (`<= 64`) |
| `C7_sq(10)` (`49, 10`) | `1.8367` | `1.9592` | `0.8571` | `0.0000` | `0.2857` | `3` (`<= 4`) |
| `C7_cube(33)` (`343, 33`) | `2.5977` | `4.9213` | `6.2099` | `4.4781` | `1.7259` | `5` (`<= 8`) |
| `C7^4_shift105` (`2401, 105`) | `3.5423` | `10.7405` | `27.7434` | `59.6152` | `5.6560` | `7` (`<= 16`) |
| `C7_p4(108)` (`2401, 108`) | `3.6435` | `11.1920` | `28.2907` | `56.7464` | `5.9050` | `7` (`<= 16`) |
| `C7_p5(367)` (`16807, 367`) | `5.3062` | `25.4736` | `108.5737` | `403.4576` | `16.8612` | `11` (`<= 32`) |
| `C7_p6(1109)` (`117649, 1109`) | `6.8718` | `48.9397` | `367.6807` | `2905.2077` | `37.1961` | `21` (`<= 64`) |
| `C7_sq^3(1000)` (`117649, 1000`) | `6.1964` | `48.4990` | `478.0443` | `5647.9202` | `38.1062` | `27` (`<= 64`) |
| `Haemers27` (`27, 6`) / `K(7,3)` (`35, 15`) | `2.4444 / 2.1429` | `5.5556 / 3.4286` | `13.3333 / 3.4286` | `26.6667 / 0.0000` | `—` | `5 / 3` |

Notice `C5^6_nonlin125` achieves strictly smaller `P_2, P_3, P_4` than `C5^6_lin125` (`G1` falsifies naive `P_k` cuts), and `E[c_I^r]` is exactly multiplicative across `C7_sq^{1,2,3}` (`Rule #1`).

### 2.2 Exact Nullspace Collapse Theorem (`n = 1` vs `n >= 2`)
Solving the exact Quadratic Integrality-Polynomial Fourier LP (`1_I^2 = 1_I`, `1_I c_I = 1_I`, Lovász `Z_n`, and `(c_I - a)(c_I - a - 1) >= 0` $\forall a \in \mathbb{Z}_{\ge 0}$) yields:
- **$n = 1$ ONLY:** `C5 -> 2.000000` (`= alpha(C5) < sqrt(5)`), `C7 -> 3.129966` (`< theta_7 = 3.317667`).
- **ALL $n \ge 2$:** The mixed nullspace frequency $\xi = (0, \dots, 0, 3) \in \mathcal{N}_n \setminus \{0\}$ has $Z_n(\xi) = 0$, $D_n(\xi) = -0.801938 \cdot 3^{n-1} < 0$, and $D_n(\xi)^2 = 0.643104 \cdot 9^{n-1} \to \infty$, collapsing the LP bound **identically to $\vartheta_7^n$ (`3.3176672074^n`) and $\vartheta_5^n$ (`2.2360679775^n`)** for all $n \ge 2$ (`n=2..6: 3.317667`). Moreover, an integer Bernoulli cover $C \in \{\lfloor \mu_c \rfloor, \lceil \mu_c \rceil\}$ satisfies all higher-degree integrality polynomials with $\mathrm{Var}(C) \le 1/4$ at zero Lovász cost in $\mathcal{N}_n$.

---

## 3. Charter Scorecard (`G1–G4`) & Next Frontier

- **`G1`: PASS** — `C5` $n=1$ LP hits exact `2.000`; `C5^{4,6}_nonlin` attains lower `P_2, P_3, P_4` than `lin`.
- **`G2`: PASS** — `Haemers27` / `K(7,3)` cover polynomials & Lovász complement lock `>= 7` verified.
- **`G3`: PASS** — Raw moments `E[c_I^r]` are strictly multiplicative on `C7_sq^{1,2,3}`; LP is valid for all $n \ge 1$.
- **`G4`: FAIL** — Random degree `1.4219^n < c_lov^{-n} = 1.8019^n` closes unweighted supersaturation under `Rule #1`, and `(0,...,0,3) \in \mathcal{N}_n` collapses $n \ge 2$ integrality LPs to $\vartheta_7$.
- **Pivot to Cycle 26 (Archive Unlock):** Stop finite-$n$ lower-bound tweaks; focus strictly on exact asymptotic $\Theta(C_7)$ mechanisms from `PRIOR_WORK_ARCHIVE_INDEX.md` (`gen24` / `sprint5`).
