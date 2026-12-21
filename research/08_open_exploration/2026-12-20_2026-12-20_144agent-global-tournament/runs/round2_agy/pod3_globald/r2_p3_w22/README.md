# `r2_p3_w22` — Exact 100+-Digit `Decimal` Interval Verifier for `p3_w23` Donsker–Varadhan Bounds

Standalone Python stdlib (`decimal`, `fractions`, `math`, `json`) directed-rounding interval-arithmetic verifier eliminating `p3_w23`'s float64-only gap at `d = 4..7` (and extending certification to `d = 2..12`, `C_5 @ sqrt(5)`, and 13 exact integer-`M` full-band cases).

**Status:** `computer-assisted (exact arithmetic)`  
**Is candidate / Gate v8:** `is_candidate: false`, `gate_passed: false` (verification tool, NOT a new Species 1/2 $\Theta(C_7)$ obstruction).

---

## 1. Exact Arithmetic Architecture (`script.py`)

Zero external libraries (`numpy`/`scipy` not imported). Working precision `WORK_PREC = 140`, reporting `105` significant digits with certified interval widths $\le 4.4\times 10^{-134}$ (**134–135 rigorously certified exact decimal digits** across every entry in `output.json`).

- **Sound primitives:** `Iv(lo, hi)` uses `decimal.Context(prec=140, rounding=ROUND_FLOOR)` and `ROUND_CEILING` strictly over `{+, -, *, /, sqrt}`, plus context-free `copy_negate()` and exact `CTX_LO`/`CTX_HI.scaleb()`.
- **No unproved `Decimal.exp()` / `Decimal.ln()` in certification:** `iv_exp` halves to $u \le 1/16$ and adds the exact geometric Lagrange tail bound $u^{N+1}/((N+1)!(1 - u/(N+2))) < 10^{-136}$ before squaring; `iv_ln` uses exact decimal/binary scaling, 3 sound square roots, and $2\operatorname{artanh}(y)$ with exact tail bound $< 10^{-136}$ (precomputed `LN2_IV` width `1.388e-136`, `LN10_IV` width `4.992e-136`). `Decimal.exp()`/`Decimal.ln()` are used ONLY inside the Newton proposal generator (`solve_lambda_high_prec`) and cross-checks.
- **Exact algebraic eigenvalues:** $\rho = 2\cos(\pi/7)$ is bracketed by Intermediate Value Theorem sign change on $p(x) = x^3 - x^2 - 2x + 1$ in $[1.8, 1.9]$ (width `2.000e-136`, verified overlapping independent Machin $\pi$ + Taylor $2\cos(\pi/7)$), giving $\vartheta(C_7) = \frac{7\rho}{2+\rho}$ to width `5.431e-136`. Every $e_r(\chi)$ is computed in exact integer $\mathbb{Z}[\rho]$ arithmetic ($\rho^3 = \rho^2 + 2\rho - 1$), verifying $\sum_{r=0}^d \rho^{d-r} e_r(\chi) = (0,0,0)$ exactly on every orbit type in $B_{\ge 1}$ (and the $\mathbb{Z}[\sqrt{5}]$ analog for $C_5$).

---

## 2. Direct Audit of `p3_w23`'s Published Float64 Certificates (`d = 4..7`)

Each IEEE-754 float64 entry of `p3_w23/output.json`'s `lambda_raw` was converted **exactly** via `Fraction(x)` (zero conversion error) and rigorously evaluated over all $|B_{\ge 1}| = 7^d - 5^d$ coordinates:

| $d$ | `p3_w23` reported (float64) | Certified `dv_lo` (first 24 chars) | Interval width | Exact digits | `reported - cert_mid` | Overclaim above `hi` | Underclaim below `lo` | `pd_gap_ub` (`p3` $\lambda$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | `0.047543459525326348` | `0.0475434595253251171585…` | `3.677e-135` | 135 | `+1.230956e-15` | `1.230956e-15` | `0` | `4.948e-10` |
| 5 | `0.040711662433766449` | `0.0407116624337670703584…` | `5.861e-135` | 135 | `-6.213599e-16` | `0` | `6.214e-16` | `7.300e-13` |
| 6 | `0.032092665183592217` | `0.0320926651835933465562…` | `5.457e-135` | 135 | `-1.129352e-15` | `0` | `1.129e-15` | `2.303e-10` |
| 7 | `0.023946708077009049` | `0.0239467080770086295286…` | `6.550e-135` | 135 | `+4.194918e-16` | `4.194918e-16` | `0` | `1.826e-14` |

*(Finding: float64 `log-sum-exp` in `p3_w23` slightly overclaimed at `d=4` by `1.23e-15` and `d=7` by `4.19e-16`, and slightly underclaimed at `d=5,6`. Every value matches within `1.3e-15`.)*

---

## 3. Exact 100+-Digit Certified Optimal Bounds (`C_7 @ vartheta`, $B_{\ge 1}$)

Refined exact terminating 110-digit `Decimal` multipliers (`lambda_raw_exact_dec` in `output.json`) certify:

| $d$ | Certified `dv_lo` (first 24 chars) | Width | Digits | $D_d^*/(3/7)^d$ | `pd_gap_ub` | `mom_res_ub` | `max q*/cap` UB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | `0.0356374938314735022536…` | `1.563e-135` | 135 | `0.194026` | `8.744e-112` | `1.685e-111` | `0.19878241` |
| 3 | `0.0482192265881981728438…` | `3.849e-135` | 135 | `0.612563` | `5.882e-112` | `1.634e-111` | `0.07469982` |
| **4** | **`0.0475434595253251265221…`** | `4.099e-135` | **135** | **`1.409282`** | `2.104e-111` | `2.849e-111` | `0.02981249` |
| **5** | **`0.0407116624337670703585…`** | `6.401e-135` | **135** | **`2.815806`** | `4.854e-112` | `1.739e-111` | `0.01282151` |
| **6** | **`0.0320926651835933554567…`** | `6.096e-135` | **135** | **`5.179245`** | `6.801e-111` | `5.497e-111` | `0.00604292` |
| **7** | **`0.0239467080770086295286…`** | `7.258e-135` | **135** | **`9.017441`** | `3.331e-110` | `1.571e-110` | `0.00317974` |
| 8 | `0.0171836875959581474670…` | `8.204e-135` | 135 | `15.098390` | `1.313e-112` | `8.128e-111` | `0.00190424` |
| 9 | `0.0119760390599275537613…` | `8.998e-135` | 135 | `24.552983` | `3.937e-110` | `2.641e-110` | `0.00132111` |
| 10 | `0.0081597429142040189677…` | `9.549e-135` | 135 | `39.034114` | `3.466e-110` | `1.009e-110` | `0.00107555` |
| 12 | `0.0035991318783804497416…` | `1.037e-134` | 134 | `93.738756` | `1.643e-109` | `4.483e-110` | `0.00114825` |

Full 105-digit enclosures and exact 110-digit `lambda_raw_exact_dec` vectors are stored in `output.json`.

---

## 4. Separation of Evidence

- **Proved (algebraic / analytical):**
  - Exact $\mathbb{Z}[\rho]$ minimal polynomial of $2\cos(2\pi k/7)$, sum of 7th roots of unity, and exact vanishing $\sum_{r=0}^d \rho^{d-r} e_r(\chi) = (0,0,0)$ on all $B_{\ge 1}$ orbit types (`d = 2..12`).
  - Exact $\mathbb{Q}(\rho)$ irrationality of $\vartheta(C_7)^d$ for $d \in \{2,3,4,5,6,7,8,9,10,12\}$, with rigorous floors `[11, 36, 121, 401, 1333, 4424, 14677, 48696, 161557, 1778254]`.
  - Exact 0-conflict independence of the staged `d=4 M=108` witness (`1,728` covered cells, `673` uncovered, `0` conflicts).
- **Computer-assisted (exact arithmetic — directed-rounding intervals):**
  - All `p3_w23` `lambda_raw` audits (`d=4..7`, 135 digits), all `C_7 @ vartheta` $B_{\ge 1}$ bounds (`d=2..12`, 134–135 digits), all `C_5 @ sqrt(5)` $B_{\ge 1}$ controls (`d=4..7`: `0.015421319…`, `0.012018850…`, `0.008649760…`, `0.005916471…`, 135 digits), and all 13 exact integer-`M` full-band bounds on $\mathbb{Z}_q^d \setminus \{0\}$ with **zero irrational-size assumption** (including `C7_d4_M108: 0.18460133365371188419…`, `C7_d5_M367: 0.13935831376120071910…`, `C7_d6_M1109: 0.06769516333127908758…`, `C7_d6_M1118: 0.06956391635177890760…`, `C7_d7_M3670: 0.04564293109472938305…`, `C7_d7_M3686: 0.04631799980681676414…`, `C7_d8_M12143: 0.03056951099560660157…`, and `floor(vartheta^d)` = `121, 401, 1333, 4424`).
- **Numerical (proposal only, NOT used for certification):**
  - Newton iteration in `solve_lambda_high_prec` uses `Decimal.exp()`/`Decimal.ln()` solely to propose the terminating 110-digit `Decimal` multipliers subsequently certified by `certify_dv()`. On the two tight `C_5` integer-`M` boundary cases (`C5_d2_M5_tight`, `C5_d4_M25_tight`), the Newton proposal stopped at `pd_gap_ub ~ 2e-25` (while the certified dual bound itself remains exact to 135 digits, width $\le 2.9\times 10^{-135}$).
- **Not proved / why not a Gate v8 candidate:**
  - `C_5 @ sqrt(5)` is certified strictly positive (`0.015421..0.005916`), failing Gate v8's `c5_control <= 1e-9`.
  - $B_{\ge 1}$ assumes $M = \vartheta(C_7)^d$ (irrational); integer-`M` bounds live on the full band $\mathbb{Z}_7^d \setminus \{0\}$.
  - `q*` stays well below the pointwise Fourier cap (`0.0298..0.0032`); this is a necessary condition, not a proof that $\Theta(C_7) < \vartheta(C_7)$.

---

## 5. Reproduction

```bash
DIR="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w22"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$DIR/script.py" > "$DIR/output.json"
```

Runtime: `129.38 s` on Python 3.15.0 (stdlib only, zero warnings). All 31/31 saved intervals (`4` `p3_w23` float64 `lambda_raw` audits, `10` `C_7 @ vartheta` $B_{\ge 1}$ bounds `d=2..12`, `4` `C_5 @ sqrt(5)` controls `d=4..7`, and `13` integer-`M` full-band bounds) independently pass strict 160-digit containment `dv_lo_exact <= dv <= dv_hi_exact` (with formatted widths `< 1e-100`).
