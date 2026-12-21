# `r2_p3_w24` — Integer-$M$ Optimal-Face `B_0`-Free/$K_{\mathrm{Lov}}$ + $e_r$ + Physical $x \ge 0$ Gibbs Audit

**Pod:** `pod3_globald`  
**Status:** `numerical` (`is_candidate: false`, `gate_passed: false`)  
**Explicit exclusions:** Does **not** use `T4-SHEARER-TC-1118` (finite-order $k$-body Shearer on $U = X - V \pmod 7$) or single-vertex $P_3^{\boxtimes d}$ local Lovász fields $\Phi_I(x)$.

---

## 1. Assignment & Verdict

We tested adding physical-space nonnegative density constraints and entropy-cap couplings to the integer-$M$ Gibbs dual (replacing the irrational $|I| = \vartheta(C_7)^d$ assumption with exact full-band $\Omega = \mathbb{Z}_q^d \setminus \{0\}$ constraints `e_1..e_d`, which algebraically imply the exact Lovász identity $\mathbb{E}_q[\hat{K}_d] = \bar{K}(d, M) = \frac{q^d/M - (q/\vartheta)^d}{q^d/M - 1}$):

- **Verdict:** **Negative as a Gate-v8 Species-1 $\Theta(C_7)$ obstruction (`is_candidate: false`).**
  1. `Full(e_r + a>=0)` and its non-Lovász excess `exc = D_KL(e_r + a>=0) - D_KL^Lov` fail Gate v8 `species1.c5_null_separation` (`<= 1e-9` on tight `C_5 @ sqrt(5)`): on `C_5 @ sqrt(5)^d` ($d=4..7$), `Full = 0.152622, 0.092649, 0.056365, 0.034297` and `exc = 0.015421, 0.012019, 0.008650, 0.005916`.
  2. The pure physical-nonnegativity increment $\delta_a := D_{\mathrm{KL}}(e_r + a\ge 0) - D_{\mathrm{KL}}(e_r)$ vanishes on `C_5 @ sqrt(5)^d` at $d=4..14$, **but** on `C_7 @ floor(vartheta^d)` it is `0.0` at $d=4, 5$ and strictly below `(3/7)^d` at $d=6, 7$ (`0.000080 = 0.0130x`, `0.000180 = 0.0679x`). Moreover, `C_5 @ sqrt(5)^d` hits the **same sign flip at $d=15$** (`min_a = -2.06e-6` on orbit `(13,0,2)`), so $a \ge 0$ activation is not a qualitative $C_7$-vs-$C_5$ separation.
  3. Every other tested physical-space 2-point constraint / entropy-cap coupling (`2^d`-clique packing $y_0 \le 1$, $y$-autocorrelation cap $a_y \le 2^d M$, pointwise Fourier cap $q(\chi) \le 1/(q^d/M - 1)$, physical cap $p_0(v) \le 1$, subcube-$\alpha$ cuts $k=1,2,3$) is strictly slack at $d=4..7$.

---

## 2. Main Exact/Numerical Table — `C_7 @ floor(vartheta^d)` ($d=4..7$, Full Band $\mathbb{Z}_7^d \setminus \{0\}$)

Dual certificates verified directly over **all $7^d - 1$ nonzero coordinates** (no orbit compression; max abs error `<= 3.55e-15` through $d=7$, `823,543` points; `w`-Parseval identity error `<= 1.82e-12`).

| $d$ | $M$ | $D_{\mathrm{KL}}^{\mathrm{Lov}}$ | `e_r` only | `e_r + a>=0` | `exc` vs Lov | $\delta_a$ (vs `(3/7)^d`) | `min_a` @ orbit | `act` | `B_0` | `q/cap` | `p0_max` | `min_cl` | `sub(1,2,3)` | `ay_slack` | `Phys_r` | `jgap` | `dir_err` |
|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 4 | 121 | 0.291516 | 0.339174 | 0.339174 | 0.047658 | 0.000000 (0.0000x) | `+0.018926` `[3,0,0,1]` | 0 | 0.00263 | 0.0298 | 0.1553 | `+0.00081` | `(1.347, 3.538, 18.317)` | `+2.524` | 0.015633 | 0.000307 | `1.78e-15` |
| 5 | 401 | 0.193539 | 0.234288 | 0.234288 | 0.040749 | 0.000000 (0.0000x) | `+0.002987` `[4,0,0,1]` | 0 | 0.00395 | 0.0128 | 0.0945 | `+0.04933` | `(1.195, 2.320, 9.547)` | `+5.427` | 0.007603 | 0.000325 | `0.00e+00` |
| 6 | 1333 | 0.139544 | 0.171663 | 0.171744 | 0.032200 | 0.000080 (0.0130x) | `-0.003614` `[5,0,0,1]` | 1 | 0.00090 | 0.0063 | 0.0615 | `+0.09021` | `(1.123, 1.727, 5.333)` | `+11.522` | 0.003663 | 0.000286 | `1.78e-15` |
| 7 | 4424 | 0.099216 | 0.123168 | 0.123348 | 0.024132 | 0.000180 (0.0679x) | `-0.005029` `[6,0,0,1]` | 1 | 0.00012 | 0.0034 | 0.0404 | `+0.13129` | `(1.081, 1.417, 3.247)` | `+24.592` | 0.001675 | 0.000236 | `3.55e-15` |

- **At `floor(3.30^d)`:** `delta_a = 0.0` for $d=4,5,6$ (`min_a = +0.026333, +0.008134, +0.001524`); $d=7$ ($M=4261$) barely activates (`min_a = -0.000671`, `delta_a = 0.000003 = 0.0012x`).
- **At record sizes ($M=108, 367, 1118, 3686$):** `min_a > 0` (`+0.032477, +0.012136, +0.005494, +0.002044`), so `delta_a = 0.0` for all $d=4..7$.
- **High-$d$ scaling (`C_7 @ vartheta^d`, $B_{\ge 1}$):** `delta_a` peaks near $d=10$ (`0.000296 = 1.4181x (3/7)^10`, `n_act = 3`), reaching `0.000266 = 6.9153x (3/7)^12` at $d=12$ (`n_act = 5`).
- **Self-complementary `C_5 @ sqrt(5)^d` control:** `exc = Phys_r` identically at $d=4..7$ (`0.015421, 0.012019, 0.008650, 0.005916`), `min_a > 0` through $d=14$ (`+1.73e-6`), **flips negative at $d=15$** (`min_a = -2.06e-6` on `[13,0,2]`, `delta_a = 8.91e-10`), reaching `n_neg = 3` at $d=18$.

---

## 3. Empirical Physical $p_0 = a(v)/M$ Audit on Staged Record Codes

All 7 codes pass exact zero-conflict verification (`max_edge_err <= 7.43e-17`):

| Code | $d$ | $M$ | `max_p0_ne` | `frac_zero_ne` | `DKL_q` | `DKL_r` | `Hb/unif` | `Phi(p0)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_d4_keyed_flat_M25` | 4 | 25 | 1.0000 | 0.8088 | 1.9169 | 1.7797 | 0.5087 | 0.36000 |
| `C7_d4_M108` | 4 | 108 | 0.5741 | 0.4647 | 1.9138 | 1.1177 | 0.7027 | 0.20405 |
| `C7_d5_M367` | 5 | 367 | 0.5640 | 0.4643 | 2.3429 | 1.3370 | 0.7088 | 0.13428 |
| `C7_d6_M1109` | 6 | 1109 | 0.2940 | 0.1271 | 1.3676 | 0.5936 | 0.8935 | 0.02739 |
| `C7_d6_M1118` | 6 | 1118 | 0.3479 | 0.2836 | 1.4900 | 0.9666 | 0.8261 | 0.03965 |
| `C7_d7_M3670` | 7 | 3670 | 0.6003 | 0.6408 | 3.4400 | 1.9793 | 0.6865 | 0.06099 |
| `C7_d7_M3686` | 7 | 3686 | 0.4965 | 0.2184 | 2.7435 | 1.2607 | 0.8005 | 0.03737 |

---

## 4. Separation of Evidence

- **Proved (algebraic):** $K_d = (I + e_{\mathrm{Lov}} A_{C_q})^{\otimes d} = \sum_{r=0}^d e_{\mathrm{Lov}}^r E_r$ and $w(\chi) = 2^d \sum_{r=0}^d e_r(\chi)$, so both $\hat{K}_d = \bar{K}$ and $w$-Parseval variance are redundant with `e_1..e_d`.
- **Numerical (dual-certified over all $7^d$ coords, float64 `exp`/`log`, gap $\le 7.54\times 10^{-9}$, direct err $\le 3.55\times 10^{-15}$):** All tables above.
- **Refuted / Not a Gate-v8 Candidate:** Coupling physical $x \ge 0$ via 2-point autocorrelation nonnegativity, $2^d$-cliques, $a_y \le 2^d M$, Fourier/physical caps, subcube-$\alpha$, or mirror `Phys_r` entropy fails to produce a Gate-v8 Species-1 $\Theta(C_7)$ obstruction at $d=4..7$ (aligns with Buckets 21, 25, 26, 35).

## 5. Reproduction

```bash
DIR="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w24"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$DIR/script.py" > "$DIR/output.json"
```
