# `r2_p3_w23` — $C_5@\sqrt{5}$ Null-Subtraction Diagnostic for Gibbs KL

**Verdict:** **`refuted`** (`is_candidate: false`, `gate_passed: false`).  
No tested degree-2 or degree-3 Gibbs KL constraint produces a genuine capacity-driven $C_7$-minus-$C_5$ gap or passes Gate v8 null separation (`c5_control <= 1e-9` on tight $C_5@\sqrt{5}$) without tautological self-subtraction.

---

## 1. Exact Integer-$M$ Comparison ($d = 4 \dots 10$, `numerical` — max primal-dual gap `7.242e-09`, max scaled eq residual `4.308e-09`)

High-precision 80-digit `Decimal` integer sizes:
- $C_7$ floor $M = \lfloor \vartheta(C_7)^d \rfloor$: `[121, 401, 1333, 4424, 14677, 48696, 161557]`
- $C_5$ floor $M = \lfloor \sqrt{5}^d \rfloor$: `[25, 55, 125, 279, 625, 1397, 3125]`
- $C_5$ ceil $M = \lceil \sqrt{5}^d \rceil$: `[25, 56, 125, 280, 625, 1398, 3125]` (**Lovász-infeasible** for odd $d = 5, 7, 9$, since $\mathbb{E}_q[\hat{K}_{\mathrm{Lov}}^{\otimes d}] < 0$ violates $\hat{K}_{\mathrm{Lov}}^{\otimes d} \ge 0$ everywhere)

| $d$ | $M_7$ | $M_{5,\mathrm{fl}}$ | $C_7$ full | $C_5$ full | $C_{5,\mathrm{ce}}$ | $C_7@\vartheta$ $B_{\ge 1}$ | $C_5@\sqrt{5}$ $B_{\ge 1}$ | $C_6@3$ $B_{\ge 1}$ | $\Delta_{r_{1\mathrm{D}}} C_7$ | $\Delta_{r_{1\mathrm{D}}} C_6$ | $(3/7)^d$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 121 | 25 | 0.339174 | 0.152622 | 0.152622 | 0.047543 | 0.015421 | 0.544677 | 0.000000 | 0.050554 | 0.033736 |
| 5 | 401 | 55 | 0.234288 | 0.082924 | INFEAS. | 0.040712 | 0.012019 | 0.472452 | 0.000000 | 0.042424 | 0.014458 |
| 6 | 1333 | 125 | 0.171663 | 0.056365 | 0.056365 | 0.032093 | 0.008650 | 0.402254 | 0.000080 | 0.033166 | 0.006196 |
| 7 | 4424 | 279 | 0.123168 | 0.033567 | INFEAS. | 0.023947 | 0.005916 | 0.337980 | 0.000180 | 0.024891 | 0.002656 |
| 8 | 14677 | 625 | 0.086771 | 0.020845 | 0.020845 | 0.017184 | 0.003908 | 0.281410 | 0.000167 | 0.018259 | 0.001138 |
| 9 | 48696 | 1397 | 0.061500 | 0.012557 | INFEAS. | 0.011976 | 0.002517 | 0.232926 | 0.000126 | 0.013330 | 0.000488 |
| 10 | 161557 | 3125 | 0.043258 | 0.007654 | 0.007654 | 0.008160 | 0.001589 | 0.192102 | 0.000082 | 0.010198 | 0.000209 |

---

## 2. Why Every Tested Variant Fails (Three Independent Proofs / Kills)

### Kill A — Gate v8 `c5_null_separation` (`<= 1e-9` on tight $C_5@\sqrt{5}$)
| Gibbs KL Functional | $\max_{d=4..7} C_5@\sqrt{5}$ | Ratio to `1e-9` | Gate v8 Null |
|:---|---:|---:|:---:|
| Full-band $e_1\dots e_d$ | `1.526224e-01` | `1.53e+08x` | **FAIL** |
| $B_{\ge 1}$-conditional $e_1\dots e_d$ | `1.542132e-02` | `1.54e+07x` | **FAIL** |
| Full-band + $r_{1\mathrm{D}} \ge 0$ | `1.526224e-01` | `1.53e+08x` | **FAIL** |
| $B_0$-subtracted full-band (`full - B0_null`) | `1.542132e-02` | `1.54e+07x` | **FAIL** |
| Vertex-conditioned shift $\lvert D(M-1)-D(M)\rvert$ | `3.044204e-02` | `3.04e+07x` | **FAIL** |
| $\Delta_{r_{1\mathrm{D}}}$ (`+r_1D>=0` minus base) | `3.215206e-13` | `3.22e-04x` | PASS, **but fails `>(3/7)^d` for all $d=4..10$** |

*(Subtracting $D(C_5@\sqrt{5})$ directly to force `c5_control = 0` is tautological self-subtraction, not a valid functional.)*

### Kill B — Packing-Density Confound ($\eta = 2\rho/q$), Proven by Achievable Perfect $C_6@3$
$B_{\ge 1}$ Gibbs KL is strictly monotone in cube-packing density $\eta = 2\rho/q$:
- $C_5@\sqrt{5}$ ($\eta = 0.894427$): `0.015421 -> 0.001589` ($d=4..10$)
- $C_7@\vartheta$ ($\eta = 0.947905$): `0.047543 -> 0.008160` ($d=4..10$)
- $C_9@\vartheta$ ($\eta = 0.968909$): `0.074105, 0.066192, 0.054518` ($d=4..6$)
- **$C_6@3$ ($\eta = 1.000000$, achievable by $\{0,2,4\}^d$ for all $d$):** `0.544677 -> 0.192102` (**11.46x to 23.54x higher** than $C_7@\vartheta$!)

Full $D_{2q}^d \rtimes S_d$ Delsarte non-edge orbit checks (`C_5` $d=4..8$; `C_6, C_7` $d=4..7$) reveal a genuine violation on the 1D distance-3 orbit `(d-1,0,0,1)` for $C_7$ starting at $d=6$ (`-4.7624` at $d=6$, `-22.1297` at $d=7$, down to `-460.9857` at $d=10$; `0` violations on $C_5$). However:
1. Enforcing $r_{1\mathrm{D}} \ge 0$ raises $C_7$ floor KL by only `+0.000080, +0.000180, +0.000167, +0.000126, +0.000082` nats across $d=6..10$ (still `0.013x..0.393x` of $(3/7)^d$).
2. On achievable perfect **$C_6@3$**, the same orbit is **more** negative (`-10.35` to `-2412.42`) and raises KL by `+0.050554` to `+0.010198` nats (**105.4x to 412.0x larger** than $C_7$!).

### Kill C — Degree-3 Exact Identities & Triangle Envelopes Are Exponentially Slack
1. **Exact $T_{K_3}$ identity** verified on real codes (`C5_sq_M5`: `rel_err = 6.16e-29`; `C7_d4_M108`: `rel_err = 1.63e-14`):
   $$T_{K_3} = M(N - M\hat{K}(0))^2 - M \sum_{\chi \ne 0} \hat{K}(\chi)^2 |\hat{x}(\chi)|^2.$$
2. **Full-lattice FFT triangle envelopes on degree-2 Gibbs minimizer $q^*$** (all strictly $> 1$ and growing exponentially with $d$):
   - `C7_d4_M121_full`: `T3=7.564x`, `Txyy=105.06x`, `Tyyy=9.00x`, `TK3=414.09x`
   - `C7_d5_M401_full`: `T3=15.371x`, `Txyy=436.28x`, `Tyyy=27.66x`, `TK3=467.49x`
   - `C7_d6_M1333_full`: `T3=29.664x`, `Txyy=1616.25x`, `Tyyy=73.67x`, `TK3=1370.70x`
   - `C5_d5_M55_full`: `T3=6.886x`, `Txyy=927.93x`, `Tyyy=88.17x`, `TK3=185.85x`
3. **Vertex-conditioned ($0 \in I$, $M' = M-1$) shifts:** Strictly negative on both graphs (`-0.028836 -> -0.000058` on $C_7$, `-0.030442 -> -0.000049` on $C_5$); difference `dC7 - dC5` oscillates in sign (`+0.001606, -0.000401, +0.000430, -0.000470, +0.000018, -0.000079, -0.000009`), tracking only $\{\vartheta(C_7)^d\}$ vs $\{\sqrt{5}^d\}$.
4. **Pointwise Fourier cap** stays slack across all $d=4..10$ (`0.02982 -> 0.00108` base; `0.02982 -> 0.00111` with $r_{1\mathrm{D}} \ge 0$).

---

## 3. Staged Record Codes (Exact Integer $M$, Full-Band $e_1\dots e_d$ vs $C_5$ Floor)

| Record | $d$ | $M_{C_7}$ | $C_7$ full | $C_5$ floor | Raw diff | $C_7$ $B_0$ mass |
|:---|---:|---:|---:|---:|---:|---:|
| `d4_108` | 4 | 108 | 0.184601 | 0.152622 | 0.031979 | 0.07483 |
| `d5_367` | 5 | 367 | 0.139358 | 0.082924 | 0.056435 | 0.05056 |
| `d6_1109` | 6 | 1109 | 0.067695 | 0.056365 | 0.011330 | 0.05806 |
| `d6_1118` | 6 | 1118 | 0.069564 | 0.056365 | 0.013199 | 0.05674 |
| `d7_3670` | 7 | 3670 | 0.045643 | 0.033567 | 0.012076 | 0.04444 |
| `d7_3686` | 7 | 3686 | 0.046318 | 0.033567 | 0.012751 | 0.04394 |
| `d8_12143` | 8 | 12143 | 0.030570 | 0.020845 | 0.009725 | 0.03383 |

*(Note: raw diff mixes $B_0$-support mass and $\eta$-density; not a Gate v8-valid separation.)*

---

## 4. Files & Reproduction

- `script.py` — complete first-principles diagnostic (23.2 s on Python 3.15, zero warnings under `-W error`)
- `output.json` — full structured JSON output (`d=4..10` tables, `lambda_raw` dual vectors, Delsarte orbit checks, degree-3 FFT envelopes, `T_{K_3}` identity checks, staged records, Gate v8 null verdicts)
- `submission.json` — tournament submission (`status: "refuted"`, `is_candidate: false`, `gate_passed: false`)

```bash
DIR="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w23"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$DIR/script.py" > "$DIR/output.json"
```
