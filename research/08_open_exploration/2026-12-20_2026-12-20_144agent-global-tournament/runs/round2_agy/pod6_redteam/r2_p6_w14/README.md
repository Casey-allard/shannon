# `r2_p6_w14` — Independent Species-1 Integer-`M` & `C_5`-Null Checker

**Pod:** `pod6_redteam`  
**Status:** `computer-assisted (exact arithmetic)` (audit protocol; `is_candidate: false`, `gate_passed: false`)  
**Python:** `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (Python 3.15, `CUDA_VISIBLE_DEVICES=""`)

## Scope

Independent Species-1 audit checker verifying:
- **(a)** Strict integer `M` (`int`, not `bool`/`float`, `1 <= M <= 7^d`) and exact proof that $\vartheta(C_7)^d$ is **never** rational/integer for any $d \ge 1$.
- **(b)** `C_5 @ sqrt(5)` null separation $\le 10^{-9}$ via exact `Fraction` comparison at $d=4,5,6,7$, plus dual-verified tight $C_5^{\boxtimes d}$ codes ($d=2,4,6$).
- **(c)** Exact `Fraction` beat of $(3/7)^d (1 + 10^{-9})$ at $d=5,6,7$, plus advisory $d=4$ and decay-slope warning against disguised $c(3/7)^d$ scaling.
- **(d)** Dual-method zero-conflict verification of staged record codes and consistency enforcement against $M(4)\ge 108, M(5)\ge 367, M(6)\ge 1118, M(7)\ge 3686, M(8)\ge 12143$ (explicitly catching stale `d=6 M=1109` and `d=7 M=3670` traps).

## Run

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
# Or audit an arbitrary Species-1 output JSON:
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --check-json <payload.json>
```

## Results Separated by Rigor Tier

### Proved (written proof backed by exact arithmetic)
- **All-$d$ degree-3 irrationality of $\vartheta(C_7)^d$:** Let $\rho = 2\cos(\pi/7)$ with minimal polynomial $p(x) = x^3 - x^2 - 2x + 1$. By Rational Root Theorem, $p(-1)=1, p(1)=-1$, so $p$ is irreducible over $\mathbb{Q}$. Its Galois group is $C_3$ (no proper intermediate subfields), with $\sigma(\rho) = \rho^2 - \rho - 1$ and $\sigma^2(\rho) = 2 - \rho^2$ (both verified symbolically to satisfy $p=0$). In $\mathbb{Z}[\rho]$, $\vartheta(C_7) = -1 + 6\rho - 2\rho^2$ and $\vartheta(\overline{C_7}) = 5 + 2\rho - 2\rho^2$ (verified $\vartheta\cdot\vartheta_{\text{comp}} = 7$). Exact 128-bit rational bisection enclosures establish $|v_2| > |v_0| > |v_1| > 0$:
  - $v_0 = \vartheta(C_7) \approx 3.3176672073940954$
  - $v_1 \approx 1.2741266790854493$
  - $v_2 \approx -11.591793886479545$
  Hence $|v_2^d| > |v_0^d| > |v_1^d|$ for **all** $d \ge 1$, so the three Galois conjugates of $\vartheta(C_7)^d$ are strictly distinct and $[\mathbb{Q}(\vartheta(C_7)^d):\mathbb{Q}] = 3$. In particular, $|I| = \vartheta(C_7)^d$ is **never** an integer for any $d \ge 1$.
- **Contrast with $C_5$:** $\vartheta(C_5)^d = (\sqrt{5})^d$ **is** an integer for even $d$ ($d=2\to 5, d=4\to 25, d=6\to 125, d=8\to 625$) and degree-2 irrational for odd $d$.

### Exact (`computer-assisted (exact arithmetic)`)
- **Exact `d=1..8` $\mathbb{Z}[\rho]$ representations, minimal polynomials, floors, and ceilings of $\vartheta(C_7)^d$:**
  - `d=1`: `[-1, 6, -2]`, floor `3`, ceil `4`, poly `x^3 + 7x^2 - 49x + 49`
  - `d=2`: `[21, -56, 28]`, floor `11`, ceil `12`, poly `x^3 - 147x^2 + 1715x - 2401`
  - `d=3`: `[-245, 686, -294]`, floor `36`, ceil `37`, poly `x^3 + 1519x^2 - 60025x + 117649`
  - `d=4`: `[2793, -7840, 3528]`, floor `121`, ceil `122`, poly `x^3 - 18179x^2 + 2235331x - 5764801`
  - `d=5`: `[-32585, 91238, -40474]`, floor `401`, ceil `402`, poly `x^3 + 208887x^2 - 84824929x + 282475249`
  - `d=6`: `[376957, -1056440, 470596]`, floor `1333`, ceil `1334`, poly `x^3 - 2427411x^2 + 3245582963x - 13841287201`
  - `d=7`: `[-4372221, 12249902, -5450270]`, floor `4424`, ceil `4425`, poly `x^3 + 28118111x^2 - 124571584809x + 678223072849`
  - `d=8`: `[50673105, -141985536, 63194320]`, floor `14677`, ceil `14678`, poly `x^3 - 326005379x^2 + 4787108044803x - 33232930569601`
- **Exact $(3/7)^d$ local-decay baselines:**
  - `d=4`: `81/2401` (`0.03373594335693461`, advisory)
  - `d=5`: `243/16807` (`0.014458261438686261`, required beat `> 0.014458261453144524`)
  - `d=6`: `729/117649` (`0.006196397759436969`, required beat `> 0.006196397765633367`)
  - `d=7`: `2187/823543` (`0.002655599039758701`, required beat `> 0.0026555990424143`)
- **Tight $C_5^{\boxtimes d}$ controls (dual-verified, 0 conflicts, 0 cube collisions):**
  - `d=2`: `M=5`, `ratio=1.0`, `null_margin=0.0` (20 cube points checked)
  - `d=4`: `M=25`, `ratio=1.0`, `null_margin=0.0` (400 cube points checked)
  - `d=6`: `M=125`, `ratio=1.0`, `null_margin=0.0` (8,000 cube points checked)
- **All 7 staged $C_7^{\boxtimes d}$ witnesses (dual-verified: pairwise cyclic $L_\infty$ distance AND shifted $\{0,1\}^d$ cube disjointness; 0 conflicts, 0 collisions on every witness):**
  - `d=4, M=108` (current record): rate `3.2237097954706257`, `M/vartheta^4 = 0.8914407336976099`, gap to `floor=121` is `13` (1,728 cube points)
  - `d=5, M=367` (current record): rate `3.257865966783516`, `M/vartheta^5 = 0.9130655635523256`, gap to `floor=401` is `34` (11,744 cube points)
  - `d=6, M=1109` (stale benchmark): rate `3.217278013254208`, gap to `floor=1333` is `224` (70,976 cube points)
  - `d=6, M=1118` (current record): rate `3.2216149645731527`, `M/vartheta^6 = 0.8383876702868689`, gap to `floor=1333` is `215` (71,552 cube points)
  - `d=7, M=3670` (stale benchmark): rate `3.2302639388852024`, gap to `floor=4424` is `754` (469,760 cube points)
  - `d=7, M=3686` (current record): rate `3.2322720320894334`, `M/vartheta^7 = 0.8331545874755543`, gap to `floor=4424` is `738` (471,808 cube points)
  - `d=8, M=12143` (current record): rate `3.2399682127669966`, `M/vartheta^8 = 0.8273007803091933`, gap to `floor=14677` is `2534` (3,108,608 cube points)
- **Adversarial self-test suite:** `23/23` PASS (covers valid payload, irrational float `M`, `bool` `M`, out-of-range `M`, `assumes_irrational_integer_size=true`, `is_certified_all_coords=false`, `C_5` leak `1.1e-9`, exact boundary `1e-9`, negative `C_5` warning, missing `d7`/`NaN`, exact `(3/7)^d` equalities at `d=5,7` and sub-margin at `d=6`, stale `d=6 (1117)` / `d=7 (3685)` / below-`d=8 (12142)` / below-`d=4 (107)` / below-`d=5 (366)`, exact-record pass, rate below `d=8` record, rate below Lean LB `3.258840066218353`, and disguised `1.01*(3/7)^d` decay-slope warning).

### Numerical / Heuristic
- None beyond standard IEEE-754 decimal printouts alongside exact `Fraction` / $\mathbb{Z}[\rho]$ values in `output.json`.

### Killed / Gaps Identified in Gate v8 (`verify_candidate.py`)
1. Gate v8 trusts the self-declared boolean `assumes_irrational_integer_size: false` without validating any `integer_M_values` field (type or `[1, 7^d]` bounds).
2. Gate v8 checks one-sided `c5_control <= 1e-9`, so large negative `C_5 @ sqrt(5)` controls pass silently with no two-sided warning.
3. Gate v8 does not enforce consistency with verified record codes `M(4)>=108, M(5)>=367, M(6)>=1118 (not 1109), M(7)>=3686 (not 3670), M(8)>=12143`.
4. Gate v8 converts float margins via `Fraction(str(float(x)))` rather than accepting exact rational strings or exact IEEE-754 `Fraction(x)`.
5. Gate v8 checks finite beats of `(3/7)^d` at `d=5,6,7` with no decay-slope diagnostic catching $c\cdot(3/7)^d$ asymptotic decay.
