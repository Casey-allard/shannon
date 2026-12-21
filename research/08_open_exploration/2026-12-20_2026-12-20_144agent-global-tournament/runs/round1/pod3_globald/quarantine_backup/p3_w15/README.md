# p3_w15 — Global `B_0`-Leakage + Signed Convolution-Square Dual

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest closed buckets:** 22 (primary), 21, 20.  
**Artifacts:** [script.py](script.py), [output.json](output.json), [submission.json](submission.json).

## 1. What Was Proved (Exact Identities & Bounds)

1. **Exact odd-cycle affine identity & Lovász `B_0\{0}` ceiling for `y`:**  
   For every odd cycle $C_q$ and $k \in \mathbb{Z}_q$, with $w(k) = 4\cos^2(\pi k/q)$ and $\hat{K}_{\mathrm{Lov}}(k) = 1 + 2a_{\mathrm{lov}}\cos(2\pi k/q)$ ($a_{\mathrm{lov}} = -\frac{1}{2\cos(2\pi\lfloor q/2\rfloor/q)}$):
   $$w(k) = \left(2 - \frac{1}{a_{\mathrm{lov}}}\right) + \frac{1}{a_{\mathrm{lov}}}\hat{K}_{\mathrm{Lov}}(k)$$
   (verified to `<= 8.88e-16` on $C_5, C_7, C_9, C_{11}$). On $C_7$, $w(k)/q(k) \in \{4.0000, 4.0489, 4.3569\}$ on $B_0 = \{0,\pm 1,\pm 2\}$, which together with exact Lovász slackness $\sum_{B_0\setminus\{0\}} q(\chi)|\hat{x}(\chi)|^2 = M(\vartheta^d - M)$ forces:
   $$\frac{1}{N}\sum_{\chi \in B_0\setminus\{0\}} |\hat{y}(\chi)|^2 \le (2.064962)^d M\left(1 - \frac{M}{\vartheta^d}\right)$$
   (versus $(1.894427)^d < 2^d$ on $C_5$).

2. **Exact closed-form zero-phase convolution-square bases (breaking Bucket 22's `(5/7)^d` baseline):**
   For a random-phase flat spectrum on $B_{\ge 1}$ at $M = \vartheta^d$:
   - `x_1^2`: 1D base $Z_{B_0,x}/49 = 5/7 = 0.714286$; $\|\Pi_{B_0\setminus\{0\}}(f_1^2)\|_2 / M \sim \sqrt{2}(5/49)^{d/2} = \sqrt{2}(0.319438)^d < (3/7)^d$; $\|\Pi_{B_0\setminus\{0\}}(f_1^2)\|_1 / M \sim \sqrt{2/\pi}(5/7)^{d/2} = \sqrt{2/\pi}(0.845154)^d$.
   - `y_1^2`: 1D base $Z_{B_0}/196 = 165.227128/196 = 0.842996 > 5/7$; $\|\Pi_{B_0\setminus\{0\}}(u_1^2)\|_2 / (2^d M) \sim \sqrt{2}(Z_{B_0}/1372)^{d/2} = \sqrt{2}(0.347027)^d < (3/7)^d$; $\|\Pi_{B_0\setminus\{0\}}(u_1^2)\|_1 / (2^d M) \sim \sqrt{2/\pi}(Z_{B_0}/196)^{d/2} = \sqrt{2/\pi}(0.918148)^d$ (attenuated at small $d$ by inclusion–exclusion).

3. **Exact DOF counting for flat-amplitude phase cancellation on `B_0\{0}`:**  
   A real vector with $\hat{x}(0) = \vartheta^d$, $\hat{x}|_{B_0\setminus\{0\}} = 0$, and constant amplitude $|\hat{x}(\chi)| = \sqrt{M(N-M)/(7^d-5^d)}$ on $B_{\ge 1}$ has $(7^d - 5^d)/2$ free conjugate-pair phase variables vs $k(5^d - 1)$ real equations:
   - `x_1^2` only ($k=1$): underdetermined for all $d \ge 4$ (`888` vs `624`, ratio `1.42x -> 2.19x -> 3.26x -> 4.77x -> ∞`).
   - `x_1^2, y_1^2` jointly ($k=2$): underdetermined for all $d \ge 5$ (`6,841` vs `6,248`, ratio `1.09x -> 1.63x -> 2.39x -> ∞`).
   - `x_1^2, y_1^2, x_1 y_1` jointly ($k=3$): underdetermined for all $d \ge 6$ (`51,012` vs `46,872`, ratio `1.09x -> 1.59x -> ∞`).

## 2. Numerical Results (`output.json`)

### Staged `C_7^{\boxtimes d}` Record Codes (`5/5` independence-verified) & `C_5` Controls (`3/3`)

| Code | $M$ | $x$ $B_0\setminus\{0\}$ share (supp vs `(5/7)^d`) | $g_{11}$ share (`zp`/act) | $\|g_{11}\|^2/\mathrm{zp}$ (`B0\0`, `B>=1`) | $u_{11}$ share (`zp`/act) | $\cos(\text{same},\text{diff})$ (`x`, `y`) | `y` $B_0\setminus\{0\}$ Lovász fill |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C5_d2_M5` | 5 | `0.0000` | `0.0000` | `0.00, 3.00` | `0.0000` | — | `0.000` |
| `C5_d4_nl_M25` | 25 | `0.0000` | `0.0000` | `0.00, 23.69` | `0.0000` | `-1.000, -1.000` | `0.000` |
| `C7_d4_108` | 108 | `0.07250` (`3.59x`) | `0.08335` (`2.60x`) | `6.45, 19.60` | `0.13256` (`1.60x`) | `+0.718, -0.309` | `0.837` |
| `C7_d5_367` | 367 | `0.06058` (`3.07x`) | `0.06434` (`2.38x`) | `15.92, 41.87` | `0.11221` (`1.43x`) | `+0.871, -0.379` | `0.816` |
| `C7_d6_1109` | 1109 | `0.04435` (`2.99x`) | `0.04422` (`2.78x`) | `33.91, 102.86` | `0.12520` (`1.33x`) | `+0.899, -0.306` | `0.729` |
| `C7_d7_3670` | 3670 | `0.01749` (`5.42x`) | `0.01779` (`3.51x`) | `60.84, 224.02` | `0.10771` (`0.96x`) | `+0.687, -0.742` | `0.645` |
| `C7_d7_3686` | 3686 | `0.02046` (`4.64x`) | `0.02056` (`3.71x`) | `56.99, 224.41` | `0.11560` (`1.04x`) | `+0.752, -0.433` | `0.653` |

**Key diagnostic:** The `2.38–3.71x` drop in $g_{11}$'s $B_0\setminus\{0\}$ **share** relative to `zp` is **not** phase cancellation on $B_0\setminus\{0\}$. On `C7_d7_3686`, $|g_{11}|^2/\mathrm{zp}$ is `56.99` on $B_0\setminus\{0\}$ and `224.41` on $B_{\ge 1}$ (because $g_{00}=0.015, g_{01}=0.212 \ll g_{11}=68.24$, so $g_{11}\approx\hat{x}$ on $B_0\setminus\{0\}$ with alignment `0.9526` matching $1-2\mu_x=0.9910$). For `y`, $u_{00}=94{,}871$ dwarfs $u_{11}=2{,}912$ by `32.6x`, and $u_{11}$ approaches incoherent `zp` (`|u11|^2/zp = 1.07, 1.12` at $d=7$).

### Exact $L^1$–$L^\infty$ Signed Dual on Random-Phase Flat Spectra (`C_7`, $\rho = \vartheta$)

- `d=1`: `Dual_x = 0.41974` (`CS_x = 0.26435`), `Dual_y = 0.04157` (vs `(3/7)^1 = 0.42857`).
- `d=2`: `Dual_x = 0.69520` (`CS_x = 0.22724`), `Dual_y = 0.09553` (vs `(3/7)^2 = 0.18367`).
- `d=3`: **`Dual_x = 1.30947 > 1`** (`CS_x = 0.20173`), `Dual_y = 0.13772` (vs `(3/7)^3 = 0.07872`) — proves no random-phase flat spectrum satisfies $x \in [0, 1]^N$.

## 3. What Was Killed

Any **pure $B_0\setminus\{0\}$ signed convolution-square dual** (using `x_1^2`, `y_1^2`, and/or `x_1 y_1` without physical-space positivity $x \ge 0$ and $y \le 1$) is **killed**:
- **`d=4`, `x_1^2` only** (`888` phases vs `624` real eqs, `1.42x`): L-BFGS-B drives `||pi_x||_2/M = 1.635e-10` (`||pi_x||_1/M = 6.242e-09`, loss `2.673e-20`, `b1_amp_rel_err = 2.85e-16`, `b0_zero_rel_err = 0.0`), with `x in [-0.4780, 0.5731]`.
- **`d=5`, `x_1^2 + y_1^2` jointly** (`6,841` phases vs `6,248` real eqs, `1.09x`): drives `||pi_x||_2/M = 1.513e-06` (`||pi_x||_1/M = 1.546e-04`) and `||pi_y||_2/(2^d M) = 1.198e-05` (`||pi_y||_1/(2^d M) = 1.234e-03`, loss `1.458e-10`, `b1_amp_rel_err = 3.24e-16`, `b0_zero_rel_err = 0.0`), all far below `(3/7)^5 = 0.01446`, with `x in [-0.4436, 0.4716]`.

Both witnesses violate $x \ge 0$, confirming that physical-space positivity $x \ge 0$ (coupled to $y \le 1$) is strictly essential. No auto-rejected bucket family was used.

## 4. Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

Runs in `17.18s` on CPU with zero warnings.
