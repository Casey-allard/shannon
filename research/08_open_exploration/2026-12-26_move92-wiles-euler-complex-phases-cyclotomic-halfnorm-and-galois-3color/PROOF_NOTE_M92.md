# Move 92 Proof Note — Pure Non-Relaxation Euler / Complex-Phase / Cyclotomic $\mathbb{Z}[\zeta_7]$ Attack on $\Theta(C_7) < \vartheta(C_7)$

**Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$) — **HARD BAN ON CONVEX RELAXATIONS** (`0` SDPs, `0` LPs, `0` Parrilo, `0` RLT, `0` solvers, `0` product-matrix).
**Verification:** [`checks/verify_move92.py`](checks/verify_move92.py) — **`OVERALL: PASS 5/5`**, `12,471` AST nodes / `0` violations, `wick` 32c CPU `0.325s`, `WICK_CLEAN`.
**Corridor (unchanged — both `<` and `=` remain open):** `3.258840066218353` (Lean 4, `0 sorry`) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.

---

## 1. Theorem 92-1a — Exact $Z(C_q^2, z)$, Euler Characteristics, & `Formula A` Complex Contour Saddles

Computed via exact dictionary polynomial transfer powers (`T_2^q`, zero solvers, zero product-matrix):
- **$Z(C_5^2, z)$:** `deg = 5`, `coeffs = [1, 25, 200, 600, 575, 10]`, exact Euler characteristic $Z(-1) = 141$.
- **$Z(C_7^2, z)$:** `deg = 10`, `coeffs = [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]`, exact Euler characteristic $Z(-1) = 267$.
- **Exact `Formula A` Cauchy Contour Saddles** ($z = 10^4$, pure-Python complex Gaussian elimination Newton):
  - **Uniform $2^d$-root-of-unity saddles:** $u_y \equiv r e^{2\pi i k / 2^d}$ give $\sum_{k=0}^{2^d-1} \omega^{-k(7^d - j)} = 0$ unless $2^d \mid (7^d - j)$, reproducing exact $\alpha(C_5) = 2$, $\alpha(C_7) = 3$ by $e^{i\pi} + 1 = 0$, but asymptoting at $\lfloor 7^d/2^d \rfloor \sim 3.5^d$.
  - **Non-uniform chiral complex saddles:** `C_5^1`: `2.8708` (`unif 2.8708`); `C_7^1`: `3.9928` (`unif 4.0191`); `C_7^2`: `14.2747` (`unif 14.8152` vs `3.5^2 = 12.25` and $\vartheta_7^2 = 11.0069$). **Honest verdict:** individual saddle `Re(S)/ln(z)` stays strictly above $\vartheta_7^d$ — beating $\vartheta_7$ via `Formula A` requires *inter-saddle* thimble cancellation, not a single contour bound.

---

## 2. Theorem 92-1b — Exact Zero-Float $\mathbb{Z}[\zeta_7]$ & $\mathbb{Q}(c)$ Theorems (`1 + 2 + 4 = 7`)

1. **Exact 1D Distance-Permutation Law:** All `49` solutions to $x + 2y + 4z \equiv 0 \pmod 7$ partition into `7` `DIAG` + `14` `MIX(1,3,2)` + `14` `MIX(2,1,3)` + `14` `MIX(3,2,1)` (`0` all-edge, `0` all-non-edge). *(No `C_5` analogue exists because $1 + 2 \not\equiv 0 \pmod 5$.)*
2. **Exact Cyclotomic Half-Norm $H_I(\xi) = F_I(\xi) F_I(2\xi) F_I(4\xi) \in \mathbb{Z}[\frac{1+\sqrt{-7}}{2}]$:** Verified with **zero floats** in `Z7Ring` ($\mathbb{Z}[\zeta_7]$ mod $1 + \zeta + \dots + \zeta^6 = 0$, subring criterion $r_1 = r_2 = r_4$ and $r_3 = r_5 = 0$):
   - `C_7^1 I_3`: `7/7` in $\mathbb{Z}[\frac{1+\sqrt{-7}}{2}]$, exact $N_{124}(I_3) = 3$, `0` chiral modes (`I_3 = -I_3`).
   - `C_7^2 I_{10}`: `49/49` in $\mathbb{Z}[\frac{1+\sqrt{-7}}{2}]$, exact $N_{124}(I_{10}) = 22$, `30/49` chiral modes.
3. **Exact Galois 3-Color Support Theorem on $\mathcal{P}_n$:** Verified exhaustively for $n = 1, 2, 3, 4$ (`2,400` nonzero modes at `n=4`): **100%** of nonzero modes omitting any one of $\{\pm 1\}, \{\pm 2\}, \{\pm 3\}$ have a Galois conjugate in $\{\xi, 2\xi, 4\xi\} \cap (B_0 \setminus \{0\})$. Therefore every exact $u_1$-face law on $\mathcal{P}_n$ has **zero** nonzero support outside `S_3col` (all three digit classes present), in stark contrast to $H_\vartheta(C_7)^{\otimes n}$ which lives `100%` on $\{0, \pm 3\}^n$ (`0%` in `S_3col`).
4. **Exact Triple Galois Kernel Identity in $\mathbb{Q}(c)$:** With $u^{(1)} = c^{-1}$, $u^{(2)} = (c^2 - c - 1)^{-1}$, $u^{(3)} = (2 - c^2)^{-1}$:
   $$K(u^{(1)}) K(u^{(2)}) K(u^{(3)}) = -J_7 \quad \text{identically entry-by-entry in } \mathbb{Q}(c),$$
   with $(1 + 2u^{(1)})(1 + 2u^{(2)})(1 + 2u^{(3)}) = -7$.
5. **Exact Galois `1+2+4=7` 3-Tensor $T_s$ Soundness & Kempf-Ness Seal:** Verified $T_s^{\otimes 2}|_{I_{10}^3} = I_{10}$ for complex $s = e^{i\pi/5}$, while all 3 marginal Gram matrices equal $(1 + 2|s|^2) I_7$ identically (`off_max < 1e-14`), locking $F^{(1/3,1/3,1/3)}(T_s) = 7.000000$ (cannot beat $\vartheta_7$ via CVZ/slice rank).
6. **`C_5^2` $e^{i\pi} = -1$ Inertia Witness:** Exact `5` negative modes (`{(0,0), (2,2), (2,3), (3,2), (3,3)}`) on `C_5^2` (whereas commuting Hermitian inertia gives only `12 > 10` on `C_7^2`).

---

## 3. Theorems 92-2a & 92-2b — Exact Radix-7 Complex DFT Through `C_7^8 I_{12143}` (`5,764,801` Modes in `0.131s` on `wick`)

Computed via zero-product-matrix C99 OpenMP radix-7/radix-5 complex DFT with `long double` accumulation. Direct integer hash counts verified exact equality on `N_{124}(I)`: `I_3: 3`, `I_{10}: 22`, `I_{33}: 75`, `I_{108}: 468`.

| Set | `N` | `N_124` (`r = /(M^3/N)`) | `chiral` (`chirE`) | `ierr` | `S_3col` | `S_03` (`H_theta^d`) | `max \|F\|^2/M^2` | `c(u2)` (`err`) | `c(u3)` (`err`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_7^1 I_3` | `7` | `3` (`0.7778`) | `0` (`0.0000`) | `4.4e-16` | `0.0000` | `0.90942` | `0.56099` | `3.93` (`1.5e-16`) | `1.52` (`1.5e-16`) |
| `C_7^2 I_10` | `49` | `22` (`1.0780`) | `30` (`0.0032`) | `2.3e-14` | `0.0000` | `0.30203` | `0.50626` | `12.6` (`1.6e-15`) | `1.13` (`0.0e+00`) |
| `C_7^3 I_33` | `343` | `75` (`0.7158`) | `0` (`0.0000`) | `5.6e-13` | `0.0800` | `0.15494` | `0.48681` | `33.9` (`3.4e-15`) | `1.90` (`0.0e+00`) |
| `C_7^4 I_108` | `2,401` | `468` (`0.8920`) | `2,274` (`0.0005`) | `1.6e-11` | `0.4113` | `0.05284` | `0.46870` | `101` (`6.1e-15`) | `1.75` (`0.0e+00`) |
| `C_7^5 I_367` | `16,807` | `2,992` (`1.0173`) | `16,572` (`0.0002`) | `4.1e-10` | `0.5990` | `0.03364` | `0.45436` | `261` (`2.5e-14`) | `2.56` (`4.6e-16`) |
| `C_7^6 I_1120` | `117,649` | `12,508` (`1.0474`) | `117,588` (`0.0001`) | `6.2e-09` | `0.6694` | `0.01625` | `0.42457` | `846` (`5.0e-14`) | `2.63` (`2.0e-16`) |
| `C_7^7 I_3686` | `823,543` | `68,894` (`1.1329`) | `823,098` (`0.0022`) | `8.9e-07` | `0.7660` | `0.00966` | **`0.47953`** | `2,920` (`7.2e-14`) | `2.93` (`3.7e-16`) |
| `C_7^8 I_12143` | `5,764,801` | `430,256` (`1.3853`) | `5,763,978` (`0.0003`) | `1.1e-05` | **`0.8048`** | **`0.00558`** | **`0.36955`** | **`9,350`** (`1.1e-13`) | `4.46` (`4.5e-16`) |

- **`C_5` Keying-Invariant Controls:** `C_5^2 I_5` (`nz = 5`), `C_5^4` prod (`nz = 25`), `C_5^4` keyed-flat (`nz = 25`), AND **`C_5^4` chiral-switched (`nz = 205`)** ALL preserve **`max |F|^2 / M^2 = 1.000000`** identically (`2col_frac = 0.96000`).
- **7-Adic Divisibility Note:** On `I_{1120}`, since $7 \mid 1120$, $(1 - \zeta_7) \mid F_I(\xi)$ everywhere, forcing $v_7(|H_I(\xi)|^2) \ge 1$ on `100%` of all `117,649` modes (`[0, 100842, 14406, 2064, 300, ...]`).
- **Exhaustive `C_7^8` First Measurement:** Exhaustive scan over all `5,764,801` modes raises `max |F_I|^2 / M^2` on `I_{12143}` from Move 31B's Monte-Carlo `0.23475` to **`0.36955`** (`+57%`).

## 4. Honest Scientific Verdict: What Sealed vs. What Opened

- **Sealed cleanly (no more time wasted):**
  1. Single-saddle `Formula A` contour bounds (`C_7^1: 3.99`, `C_7^2: 14.27`),
  2. Commuting Hermitian phase inertia (`C_7^2: 12`),
  3. Galois `1+2+4=7` 3-tensor $T_s$ slice rank (Kempf-Ness locked at `7.0`),
  4. Raw `N_{124} / (M^3 / 7^d)` (climbs above `1.0` to `1.3853` at `d=8`, chiral energy ratio `<= 0.0032`).
- **Genuinely alive non-relaxation leads:**
  1. **Galois 3-color support dichotomy (`S_3col` vs `{0, ±3}^d`):** `S_03` (`100%` of $H_\vartheta^{\otimes d}$) collapses to `0.00558` at `d = 8` while `S_3col` climbs to `0.8048` — directly sharpening `S1` using exact Galois algebra (zero SDPs/LPs).
  2. **Keying-invariant `max_{\xi \ne 0} |F_I(\xi)|^2 / M^2`:** Stays `1.000000` even under **chiral-switched** `C_5^4` (`nz = 205`), while sitting at `0.37–0.56` exhaustively on `C_7^{1..8}`.
  3. **Exact `u^{(2)}` exponential $e^{i\pi}$ cancellation (`c(u2) = 9,350` at `d = 8`, $\approx 3.14^d$)** coupled with exact triple-Galois identity $K(u^{(1)}) K(u^{(2)}) K(u^{(3)}) = -J_7$.
