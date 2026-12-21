# `p3_w21` — Species 1 Candidate Package: Bohr-Bias + Flat-Spectrum Dichotomy

**Verdict:** **FAILS the `(3/7)^d` Species-1 gate at `d=5, 6, 7`** (`gate_result.json`: `passed: false`, `gate_version: "2026-12-20-v6"`, runtime `1.253s <= 60s`).  
**Status:** `killed` (exact global-in-$d$ quantitative closure of the Delsarte/Fourier Bohr-bias + flat-spectrum dichotomy; retains all metadata/runtime checks as a verified kill record).  
**Closest obstruction buckets:** Buckets **12, 17, 18, 21** (`MASTER_OBSTRUCTION_MAP_2026-12-20.md`).

---

## 1. Exact Certified All-$7^d$-Coordinate Result (Proved + LP-Verified)

For every independent set $I \subseteq \mathbb{Z}_7^d$ of size $M = |I|$, define the $D_{14}^d \rtimes S_d$ orbit-averaged power spectrum $z_n = M \cdot \mathrm{avg}_{\chi \in \text{orbit } n} |\hat{x}(\chi)|^2$ over all $\binom{d+3}{3}$ spectral orbit types ($120$ orbits at $d=7$, covering all $7^d$ coordinates). The exact Krawtchouk/Delsarte LP enforces Parseval ($\sum_n \mathrm{mult}(n) z_n = 7^d$), all exact edge-zero equalities, and nonnegativity on all non-edges.

Coupling the two branches of the Bohr-bias vs flat-spectrum dichotomy at threshold $\gamma \in (0, 1)$ in **Lovász-gap units** $\mathrm{gap}(I) = 1 - M/\vartheta(C_7)^d$:
- **Flat branch:** $\max_{\chi \ne 0} |\hat{x}(\chi)| \le \gamma$.
- **Bohr branch:** $\exists \chi^* \ne 0$ with $|\hat{x}(\chi^*)| \ge \gamma$.

**Exact kill:** The tensor-product Lovász optimum $z_\chi^{\mathrm{Lov}} = \vartheta(C_7)^d e_{\mathrm{Lov}}^{\#\{j : \chi_j \in \{3,4\}\}} \mathbf{1}_{\chi \in \{0,3,4\}^d}$ (where $e_{\mathrm{Lov}} = \frac{1}{2\cos(\pi/7)} \approx 0.554958$) simultaneously satisfies:
1. $M = \vartheta(C_7)^d$ (`gap = 0.0`, exact);
2. all exact Delsarte LP constraints (`max_eq_err < 1e-9`, `max_ub_viol < 1e-9`);
3. zero mass on the active spectrum $B_{\ge 1}$; and
4. $\max_{\chi \ne 0} |\hat{x}(\chi)|^2 = e_{\mathrm{Lov}} = 0.554958$ ($\sqrt{e_{\mathrm{Lov}}} = 0.744955$).

Therefore, the certified all-$7^d$-coordinate dichotomy lower bound is **identically `0.0`** for all $d \ge 1$ and all $\gamma \in (0, \sqrt{e_{\mathrm{Lov}}}]$.

Moreover, the exact flat-spectrum critical threshold where the Delsarte LP first drops below $\vartheta(C_7)^d$ matches the closed form
$$\gamma_{\mathrm{crit}}(d)^2 = e_{\mathrm{Lov}} \cdot \vartheta(C_7)^{-(d-1)} \approx 1.841166 \cdot (0.301417)^d$$
to machine precision (`<= 1.11e-16`) across all $d = 1 \dots 7$ (`evaluate.py` + `script.py`).

### Certified All-$7^d$ Bounds vs `(3/7)^d` Baseline

| $d$ | Baseline `(3/7)^d` | Dichotomy Gap (all $7^d$) | $\gamma_{\mathrm{crit}}(d)^2$ (LP = closed form) | Active $b=2$ Bohr Gap ($\gamma=0.50$) | Active $b=2$ Ceiling ($\gamma=1.00$) | Integrality Floor | Bucket-12 `exp101` $L^4$ CS Excess* |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | `0.033736` | **`0.000000`** | `0.015197` (`err=1.73e-17`) | `0.004040` | `0.015965` | `0.001256` | `0.033930` (`1.0058x`) |
| 5 | `0.014458` | **`0.000000`** | `0.004581` (`err=1.21e-17`) | `0.001446` | `0.005757` | `0.002345` | `0.014538` (`1.0055x`) |
| 6 | `0.006196` | **`0.000000`** | `0.001381` (`err=2.39e-18`) | `0.000516` | `0.002062` | `0.000384` | `0.006217` (`1.0034x`) |
| 7 | `0.002656` | **`0.000000`** | `0.000416` (`err=3.25e-19`) | `0.000184` | `0.000737` | `0.000034` | `0.002660` (`1.0018x`) |

*Note on unit discipline & Bucket 12:*
- **Do NOT compare amplitude $\gamma_{\mathrm{crit}}(d) \sim 0.549014^d$ to `(3/7)^d`:** that mixes $L^\infty$ amplitude units with variance / Lovász-gap units. In proper squared/gap units, $\gamma_{\mathrm{crit}}(d)^2 \sim 0.301417^d < 0.428571^d$.
- **Bucket 12 (`exp101`) $L^4$ Cauchy–Schwarz excess** is $(1 - \vartheta^{-d})^2 \frac{7^d(3^d-1)}{(7^d-3^d)(7^d-1)} \sim (3/7)^d(1 + (3/7)^d)$: it is strictly a difference-set collision bound (NOT a Lovász-gap bound on $\Theta(C_7)$) and has the **exact same** asymptotic exponent `(3/7)^d`.
- **Single-harmonic doubling** $\chi \in B_0 \mapsto 2\chi \in B_{\ge 1}$ scales as $(\tilde{\mu}_1 \rho^2)^d \approx 0.18014^d$ (`1.05e-3, 1.90e-4, 3.42e-5, 6.16e-6` at $d=4..7$), well below `(3/7)^d`.

---

## 2. Calibration Controls ($C_5$)

Exact full-FFT checks (`script.py` -> `diagnostics.json`):
- $C_5^{\boxtimes 2}$ ($M=5$): active mass `8.46e-32` (`0` exact), `max|xhat_{B_0}| = 1.0`.
- Nonlinear keyed-flat $C_5^{\boxtimes 4}$ ($M=25$): active mass `9.03e-30` (`0` exact), `max|xhat_{B_0}| = 1.0`.

---

## 3. Empirical Measurements on Staged Record Codes (NOT Certified All-$7^d$ Bounds)

All 5 staged record codes were verified strictly zero-conflict via exact FFT convolution ($\max(\mathbf{1}_{\{0,1\}}^d * \mathbf{1}_I) = 1.0$ within `1e-9`) and exact Lovász identity match (`< 1e-7`). These numbers are **empirical witness measurements only** and must **never** be submitted as certified bounds over all $7^d$-coordinate independent sets:

| Witness | $d$ | $M$ | `1 - M/th^d` | `hP2/rho` | `e_lam_P/M` | Top $B_0$ mode (`|xhat|`, 3-coset) | Top active mode (`|xhat|`, $\tilde{\mu}$) | $E_{\text{add}}/E_{\text{rand}}$ |
|---|---:|---:|---:|---:|---:|---|---|---:|
| `d4_108` | 4 | 108 | `0.108559` | `0.069236` | `0.082662` | `[3,6,6,1]` (`0.68241`, `87.04%`) | `[2,2,5,5]` (`0.42815`, `0.01622`) | `3.21x` |
| `d5_367` | 5 | 367 | `0.086934` | `0.059262` | `0.067865` | `[1,1,0,1,4]` (`0.68104`, `86.38%`) | `[2,5,2,5,5]` (`0.48957`, `0.00579`) | `4.92x` |
| `d6_1109` | 6 | 1109 | `0.168361` | `0.043937` | `0.141640` | `[0,0,0,0,3,0]` (`0.45368`, `70.51%`) | `[2,5,2,5,0,5]` (`0.52745`, `0.00579`) | `2.44x` |
| `d7_3670` | 7 | 3670 | `0.170462` | `0.017417` | `0.162468` | `[0,0,0,0,1,3,0]` (`0.71126`, `89.97%`) | `[2,5,2,5,0,0,5]` (`0.50828`, `0.00579`) | `12.20x` |
| `d7_3686` | 7 | 3686 | `0.166845` | `0.020369` | `0.156263` | `[0,0,0,0,0,1,3]` (`0.69248`, `89.28%`) | `[2,5,2,5,2,0,0]` (`0.53265`, `0.00579`) | `7.45x` |

Notice why the naive Bohr+Lovász coupling fails on actual extremal codes too: every staged witness's peak Fourier mode lies in the exact Lovász nullspace $B_0$ ($\tilde{\mu} = 0$), while its peak active mode is pure $b=2$ ($\tilde{\mu}_2 = 0.356896 < 3/7 = 0.428571$, so $\tilde{\mu}_2^5 = 0.00579$ yields negligible Lovász penalty).

---

## 4. Reproducing Artifacts

```bash
DIR="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w21"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error "$DIR/evaluate.py" > "$DIR/output.json"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error "$DIR/script.py"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py \
  --manifest "$DIR/manifest.json" --json-out "$DIR/gate_result.json"
```

Files in this directory: `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`, `script.py`, `diagnostics.json`, `submission.json`, `README.md`.
