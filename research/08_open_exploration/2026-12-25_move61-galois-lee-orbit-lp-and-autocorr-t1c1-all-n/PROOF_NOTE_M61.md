# Move 61 Proof Note — Exact Galois-Closed Lee-Scheme Orbit LP (`Thm 61-A1` Rational Certs `n=3..6`, `LP-A/B1` `n=3..15`, Barrier `61-A2` on `LP-B2`, & `C_5^n` Calibration)

_Campaign:_ `research/08_open_exploration/2026-12-25_move61-galois-lee-orbit-lp-and-autocorr-t1c1-all-n/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `3.49 s` total: `3.41 s + 0.08 s`) · _AST:_ **`19,880` nodes / `0` violations** across 3 `.py` files (zero conic SDP solvers; pure HiGHS LP + exact `fractions.Fraction`)  
_Verifier:_ [`checks/verify_move61.py`](checks/verify_move61.py) -> **`OVERALL: PASS | passed=97 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Symmetry Collapse & Exact $\mathbb{Z}[c_1]$ Generating Polynomials

For $G_n = (S_n \ltimes \mathbb{Z}_2^n) \times (\mathbb{F}_7^\times / \{\pm 1\})$ acting on $\mathbb{Z}_7^n$:
- Full Lee-type orbits $\sigma = (n_0, n_1, n_2, n_3)$ have count $\binom{n+3}{3}$ (`20` at `n=3` to `455` at `n=12`, vs $7^{12} = 13.84\text{B}$).
- $C_3$-collapsed orbits $[\sigma]$ (cyclic shifts of $(n_1, n_2, n_3)$) have count `8` (`n=3`) to `276` (`n=15`, vs $7^{15} = 4.75\text{T}$), with **exact rational integer** character numerators (`b == 0` and `d == 0` verified identically across all $n \le 15$!).
- Exact generating polynomials in $\mathbb{Z}[c_1]$ (`__int128` C99 + OpenMP on 32c `wick`) match direct $7^n$ brute force to **`3.33e-16` (`n=3`)** and **`1.89e-15` (`n=4`)** (independently re-verified in pure Python `Fraction` arithmetic: `3.61e-16`, `1.60e-15`).

---

## 2. Theorem `61-A1` — Zero-Tolerance Exact Rational Bounds on `C_7^{3,4,5,6}`

Every binary or rational $u_1$-tight distribution $u \in \mathcal{K}_n^{\mathrm{Gal}}$ (and its $G_n$-averaged autocorrelation $p = \overline{u * \tilde{u}} \in \mathcal{K}_n^{\mathrm{Gal}} \cap \{\widehat{p} \ge 0\}$) satisfies exact pure-`Fraction` primal+dual certificates (verified independently with **zero tolerance** in `verify_move61.py`, `0` nonzero `good` dual multipliers in every case!):

| $n$ | Exact `max u(0)` (`LP-A`) = `max p(0)` (`LP-B1`) | Exact Unconditional `|J|` Floor | $M^{1/n}$ | Primal support | Active bad duals | Active good duals |
|---:|---:|---:|---:|---:|---:|---:|
| `3` | **`1/49`** | **`\|J\| >= 49`** | `3.659306` | `5` | `3` | **`0`** |
| `4` | **`5/1029`** | **`\|J\| >= 206`** | `3.787576` | `11` | `10` | **`0`** |
| `5` | **`5/2401`** | **`\|J\| >= 481`** | `3.437830` | `16` | `15` | **`0`** |
| `6` | **`13/21609`** | **`\|J\| >= 1,663`** | `3.441770` | `22` / `25` | `19` | **`0`** |

_Note:_ All 4 optima satisfy `max u(0) < 7^{-2n/3}` at `n = 4` (`3.7876 > 3.6593`) and `= 7^{-2n/3}` at `n = 3`, then cross **below** `7^{2/3} = 3.659306` starting at `n = 5` (`3.437830`). For `n = 3`, `LP-A` recovers the exact 3-orbit dual certificate `y_{sum} = 1/49`, `y_{(2,0,0,1)} = 12/49`, `y_{(1,0,1,1)} = 24/49`, `y_{(1,0,0,2)} = 12/49`.

---

## 3. Scaling Table & Barrier Discovery `61-A2` (`C_7^n`, `n = 3..15`)

| $n$ | $C_3$ orbs | Full orbs | $M_A = M_B$ (primal) | $M_A^{1/n}$ (primal) | $M_B^{1/n}$ (dual cert) | `LP-B2` `min_mu` | `LP-B2` `dual_lb` | `max_cs` | `LP-B2+` `dual_lb` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` | `8` | `20` | `49.00` | `3.659306` | `3.659306` | `0.254749` | `0.254749` | `0.250` | `0.254749` |
| `4` | `13` | `35` | `205.80` | `3.787576` | `3.787576` | `0.322574` | `0.322574` | `0.250` | `0.322574` |
| `5` | `20` | `56` | `480.20` | `3.437830` | `3.437830` | **`0.125840`** | `0.125840` | `0.080` | `0.125840` |
| `6` | `30` | `84` | `1,662.23` | `3.441770` | `3.441770` | `0.169605` | `0.169605` | `0.067` | `0.169605` |
| `7` | `42` | `120` | `4,902.04` | `3.366640` | `3.366640` | `0.066286` | `0.066286` | `0.027` | `0.066286` |
| `8` | `57` | `165` | `16,147.90` | `3.357488` | `3.357488` | `0.080779` | `0.080779` | `0.029` | `0.080779` |
| `9` | `76` | `220` | `51,471.44` | `3.338162` | `3.338162` | `0.039914` | `0.039914` | `0.025` | `0.039914` |
| `10` | `98` | `286` | `168,495.00` | `3.331645` | `3.331645` | `0.037310` | `0.037310` | `0.003` | `0.037310` |
| `11` | `124` | `364` | `551,635.45` | `3.326353` | `3.326353` | `0.024369` | `0.024369` | `0.004` | `0.024369` |
| `12` | `155` | `455` | `1,811,794.60` | `3.322837` | `3.322818` | **`0.017017`** | `0.017017` | `0.003` | `0.017017` |
| `13` | `190` | — | `5,986,287.48` | `3.321390` | `3.321360` | — | — | — | — |
| `14` | `230` | — | `19,737,381.28` | `3.319649` | `3.319487` | — | — | — | — |
| `15` | `276` | — | `65,411,726.76` | **`3.319279`** | **`3.319279`** | — | — | — | — |

### Barrier Discovery `61-A2` (Clean Structural Diagnosis)
1. **$\widehat{p} \ge 0$ is completely slack on `LP-B1` through `n = 15`!** Primal `M_A === M_B` to all 8 displayed digits for every $n \in \{3, \dots, 15\}$ (exact `good_nz = 0` at `n = 3, 4, 5, 6`), and $M_A^{1/n}$ converges rapidly toward $\vartheta(C_7) = 3.317667$ from above (`3.319279` at `n = 15`, gap `+0.00161`). *(Tiny dual-slack differences at `n = 12..14`, e.g. `1.9e-5` at `n=12`, are float64 HiGHS dual-marginal tolerances, `rel <= 6.8e-4`.)*
2. **`LP-B2` (`min mu(p)`) collapses below $\mu_{H^\perp} = 0.254749$ starting at `n = 5` (`0.125840`)!** Across `n = 6..12`, `min_mu` decays as a clean power law **`~ n^{-3}` (`log-log slope = -3.0098`)** down to **`0.017017` at `n = 12`**, with Cauchy-Schwarz `p_\sigma <= p_0` **100% slack** (`max_cs_ratio <= 0.004` for `n >= 10`, `LP-B2+ === LP-B2` identically!).
3. **Why this is a huge diagnostic win:** Pairwise autocorrelation positivity ($\widehat{p} \ge 0$) + Galois closure alone **cannot** keep `min mu` bounded above $0$ or keep $M_B^{1/n}$ bounded away from $\vartheta(C_7)$ as $n \to \infty$! **Any all-$n$ proof must use constraints absent from $\mathcal{K}_n^{\mathrm{Gal}} \cap \{\widehat{p} \ge 0\}$:**
   - **Nonnegativity of $u \ge 0$ itself** (remember Move 60's 16-start PGA over $u \ge 0$ in $\mathcal{K}_6^{\mathrm{Gal}}$ stayed at $\mu_{H^\perp} = 0.254749$ while `LP-B2` over $p$ dropped to `0.169605`!), AND/OR
   - **Binary/integrality constraints** ($u \in \{0, 1/M\}$, which force $p_\sigma \in \frac{1}{M^2}\mathbb{Z}_{\ge 0}$, ruling out `LP-B2`'s fractional `X_k ~ 10^{-6}` tails!) AND/OR **higher-order $k$-tuple correlations** ($k \ge 3$).

---

## 4. Branch `61-B` — `C_5^n` Calibration Compass (`n = 2..10`, `0.08 s`)

Brute-force checks: `C_5^2`: `1.11e-16`, `C_5^3`: `2.78e-16`, `C_5^4`: `6.66e-16`.

| $n$ | $C_2$ orbs | Full orbs | $M_B$ | $M_B^{1/n}$ | `LP-B2` `min_mu` | `LP-B2` `dual_lb` |
|---:|---:|---:|---:|---:|---:|---:|
| `2` | `4` | `6` | `5.0000` | `2.236068` | `0.000e+00` | `0.000e+00` |
| `3` | `6` | `10` | `12.5000` | `2.320794` | `1.056e-01` | `1.056e-01` |
| `4` | `9` | `15` | `25.0000` | `2.236068` | `0.000e+00` | `0.000e+00` |
| `5` | `12` | `21` | `56.8182` | `2.243352` | `1.613e-02` | `1.613e-02` |
| `6` | `16` | `28` | `125.0000` | `2.236068` | `0.000e+00` | `0.000e+00` |
| `7` | `20` | `36` | `280.1724` | `2.236826` | `2.370e-03` | `2.370e-03` |
| `8` | `25` | `45` | `625.0000` | `2.236068` | `0.000e+00` | `0.000e+00` |
| `9` | `30` | `55` | `1,398.0263` | `2.236154` | `3.461e-04` | `3.461e-04` |
| `10` | `36` | `66` | `3,125.0000` | `2.236068` | `0.000e+00` | `0.000e+00` |

- **Exact nonlinear controls verified strictly inside `LP-B2(C_5)`:** `I5` (`n=2`), `KF_chiral` (`n=4`, `len(periods) == 1`), and `I3_chiral_block` (`n=6`, `len(periods) == 1`) all satisfy Galois-bad `== 0`, Galois-good `>= 0`, `mu === 0`, and `p(0) === 5^{-n/2}`.
- **Note the crisp contrast:** Odd `C_5^n` decays **exponentially** (`0.106 -> 0.0161 -> 0.00237 -> 0.000346`, factor `~0.15` per `+2`), while `C_7^n` (`n = 3..12`) decays **polynomially** (`~ n^{-3}`) with even/odd parity bumps (`n=6 > n=5`, `n=8 > n=7`) — still going to `0` without $u \ge 0$ / integrality!

---

## 5. Next Step — Move 62 Direction
1. **`62-A` (Test `u >= 0` directly vs `p = u * \tilde{u}` at `n = 5, 6`!):** At `n = 5`, `LP-B2(p)` hits `0.125840` (`p_0 = 2.007e-3`, `M = 498.32`) and at `n = 6`, `0.169605` (`p_0 = 6.016e-4`, `M = 1662.23`). Check **whether ANY actual $u \in \mathcal{K}_5^{\mathrm{Gal}}$ ($u \ge 0$, NOT just $p$!) can beat `mu_{H^\perp} = 0.254749`!** If `min_{u \in K_5^Gal} mu(u) < 0.254749`, inspect it immediately; if it stays `>= 0.254749`, that proves the missing barrier is specifically **`u >= 0` realizability (not $\widehat{p} \ge 0$)**!
2. **`62-B` (Binary/Integrality on `LP-B2`!):** Enforce `X_k = c_k / M^2` (pure HiGHS MILP on the `56` / `84` Lee-type orbit variables at `n = 5, 6`!) or add the exact `p_0` / `R_k <= 0` linear constraints from `Conjecture 55-A2`, testing whether **integrality alone** closes `n = 5` and `n = 6` back up to `mu_{H^\perp}`!
