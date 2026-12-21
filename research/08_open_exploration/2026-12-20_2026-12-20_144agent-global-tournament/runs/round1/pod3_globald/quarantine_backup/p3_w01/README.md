# p3_w01 — Chang / Bogolyubov–Ruzsa Full-Rank `B_>=1` Energy

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`).  
**Closest closed buckets:** **12, 17, 18, 21**. Neither **Bucket 17** nor **Bucket 18** is broken, and no certified (non-tautological, all-$7^d$-coordinate) margin beats $(3/7)^d$ at $d = 5, 6, 7$.

## Files
- [script.py](script.py) — self-contained runner (verifies all 5 staged `stage22` witness files, $C_5$ controls, exact $\mathbb{Z}_7/\mathbb{Z}_5$ Chang MGF bounds, Bogolyubov–Ruzsa tail energy, Bohr-coset concentration, `CLARABEL` Bohr-bias SDPs on $C_7^{\boxtimes 2}$ / $C_5^{\boxtimes 2}$, induced Bohr-box $\vartheta$ at $d=4$, and flat-spectrum feasibility on $S_{\mathrm{hi}}$ and $b=1$).
- [output.json](output.json) — complete numerical output (`exit code 0`, `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`, single-threaded BLAS/Rayon, `78.02s`).
- [submission.json](submission.json) — structured tournament record.

## What Is Proved / Verified Exactly (Numerical to `~1e-15`)
1. **Staged `stage22` record verification** (zero conflicts via exact integer autocorrelation on $\{0,1,6\}^d$, Parseval ratio `= 1.0`, `h`-Parseval relative error $\le 1.4\times 10^{-15}$, Lovász $g$-weighted $B_0$ identity absolute error $\le 1.6\times 10^{-15}$):
   - All 5 staged records (`M108_d4`, `M367_d5`, `M1109_d6`, `M3670_d7`, `M3686_d7`) are valid independent sets with **full $\mathbb{F}_7$-rank $d/d$** of $b=1$ modes at $|f(\chi)| \ge 0.25$.
   - Cross-check vs `pod3_globald/canonical_stats.json`: `M3686_d7` matches identically (`diff = 0.0`); the other 4 `stage22` witness files have identical $M$ and rank $d/d$ but are distinct witness realizations (notably `M1109_d6` has `max|f| = 0.5274` vs `0.6792` and `M3670_d7` has `max|f| = 0.7113` vs `0.7406`).
2. **Exact $\mathbb{Z}_7$ and $\mathbb{Z}_5$ Chang MGF constant**:
   - $\Lambda_q(t) = \max_\theta \log \frac{1}{q}\sum_{k=0}^{q-1} e^{t\cos(2\pi k/q+\theta)} = \log\left(I_0(t) + 2\sum_{m\ge 1} I_{qm}(t)\right)$ (verified against Bessel series to `< 1e-12`).
   - Numerically verified $c_7 = \sup_{t>0} \Lambda_7(t)/t^2 = 0.24999998 \le 1/4$ (and $c_5 = 0.24999998 \le 1/4$), giving the Rudelson/Chang bound $\sum_{j=1}^r |f(\chi_j)|^2 \le \log(1/\mu)$ for any $\mathbb{F}_7$-independent set $\Lambda$.
3. **Verified Bohr-bias drop (`exp111` mechanism) via `CLARABEL` SDP**:
   - On $C_7^{\boxtimes 2}$, enforcing bias $\ge \gamma$ on $r=2$ independent $b=1$ modes drops $\vartheta_{\text{bias}}^{1/2}$ from `3.317667` to `3.165498` ($\gamma=0.50$) / `3.073258` ($\gamma=0.65$) for `[(3,0),(0,3)]`, and to `3.199081` / `3.044582` for `[(3,1),(1,3)]`.
   - On `M108_d4`, the tilted full-rank $b=1$ Bohr box $B(\Lambda_{b=1}, 1/7)$ has size $81$, captures `59.26%` of the code (`17.57x` random enrichment), and has exact $\vartheta = 79.000000$ (`2.9813/dim`, `0.6521 * vartheta(C_7)^4`). (Note: the coordinate-aligned control $B(\{3e_j\}, 1/7) = \{0,2,5\}^4$ is an edgeless independent set of size $81$, so $\vartheta = 81.0$.)
   - On $C_5^{\boxtimes 2}$ control, the annihilator mode `(2,4)` keeps $\vartheta_{\text{bias}}^{1/2} = 2.236068$ even at $\gamma = 1.00$, while non-annihilator axis mode `(2,0)` drops to `2.135956` at $\gamma=0.65$.

## Staged Records vs `C_5` Controls (Numerical Diagnostics)

| Code | $d$ | $M$ | $b=1$ share of NP $L^2$ | $\max\|f\|$ | Rank $b=1$ ($\ge 0.25$) | Basis $L^2$ / Chang UB | NP $L^4$ (rand) | BR tail ($0.25$) | $\gamma_{\text{BR}}$ | $r_{\text{BR}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `M108_d4` | 4 | 108 | 0.6372 | 0.6824 | 4/4 | 1.779 / 3.102 | 3.536 (0.375) | 0.171 | 0.1500 | 137.1 |
| `M367_d5` | 5 | 367 | 0.5327 | 0.6810 | 5/5 | 2.198 / 3.824 | 5.150 (0.239) | 0.322 | 0.1045 | 349.3 |
| `M1109_d6` | 6 | 1109 | 0.3866 | 0.5274 | 6/6 | 1.158 / 4.664 | 1.905 (0.188) | 0.706 | 0.0687 | 988.5 |
| `M3670_d7` | 7 | 3670 | 0.1967 | 0.7113 | 7/7 | 3.181 / 5.413 | 12.687 (0.121) | **1.703** | 0.0472 | 2428.2 |
| `M3686_d7` | 7 | 3686 | 0.2419 | 0.6925 | 7/7 | 2.319 / 5.409 | 7.349 (0.120) | **1.549** | 0.0473 | 2415.7 |
| `C5_d1_M2` | 1 | 2 | 0.8727 | 0.8090 | 1/1 | 0.655 / 0.916 | 0.875 (0.900) | 0.000 | 0.4472 | 4.6 |
| `C5_d2_M5` | 2 | 5 | 1.0000 | 1.0000 | 1/2 | 1.000 / 1.609 | 4.000 (1.280) | 0.000 | 0.3162 | 16.1 |
| `C5_d4_M25_keyed_flat` | 4 | 25 | 0.4667 | 1.0000 | 3/4 | 1.400 / 3.219 | 8.000 (1.843) | 0.000 | 0.1414 | 160.9 |

## Why This Route Is Killed (Buckets 12, 17, 18, 21)
1. **Chang's lemma is slack and non-binding:** On all 5 staged records, the greedy max-amplitude $b=1$ basis satisfies $\sum_{j=1}^d |f_j|^2 \le 0.59 \log(1/\mu)$ (not tight). At the Bogolyubov–Ruzsa threshold $\gamma_{\text{BR}} = \sqrt{\mu/2}$, Chang's dimension bound blows up exponentially (`r_BR = 117.6, 311.3, 789.4, 1944.5 >> d` for $d=4..7$ at $\rho = \vartheta(C_7)$).
2. **Bogolyubov–Ruzsa tail breaks even on real record codes at $d=7$:** $\sum_{\chi \notin \operatorname{Spec}_{0.25}} |f(\chi)|^4$ climbs `0.171 -> 0.322 -> 0.706 -> 1.703 / 1.549`, exceeding the $2I-2I$ Bohr-extraction threshold `1.0` at $d=7$.
3. **Explicit flat-spectrum escape survives `B_0=0`, `I`-Parseval, and `h`-Parseval:** Although uniform $B_{\ge 1}$ has mean weight $w(\chi)$ slightly below $\mathrm{req}_d = ((14/\vartheta)^d - 4^d)/((7/\vartheta)^d - 1)$ at finite $d$ (ratio `1.38 -> 1.56` for $d=4..7$, tending to $1^+$ as $d\to\infty$), both $S_{\mathrm{hi}} = \{\chi \in B_{\ge 1} : w(\chi) \ge \mathrm{req}_d\}$ and the **`b=1` shell alone** satisfy $\overline{w} > \mathrm{req}_d$ for all $d \ge 4$:
   - $d=4$: $|S_{\mathrm{hi}}|=648$ (`36.5%`), $\overline{w}=5.34 > 3.25$, flat amp `0.17041`; $b=1$ has $\overline{w}=3.99$, flat amp `0.13718`.
   - $d=5$: $|S_{\mathrm{hi}}|=2,970$ (`21.7%`), $\overline{w}=17.67 > 7.69$, flat amp `0.11723`; $b=1$ has $\overline{w}=10.85$, flat amp `0.08081`.
   - $d=6$: $|S_{\mathrm{hi}}|=21,756$ (`21.3%`), $\overline{w}=43.82 > 17.77$, flat amp `0.06332` (`< gamma_BR = 0.07528`!); $b=1$ has $\overline{w}=29.53$, flat amp `0.04823`.
   - $d=7$: $|S_{\mathrm{hi}}|=121,310$ (`16.3%`), $\overline{w}=125.90 > 40.20$, flat amp `0.03907` (`< gamma_BR = 0.05183`!); $b=1$ has $\overline{w}=80.34$, flat amp `0.02909`.
   Because these flat spectra have zero modes above `0.25` (and fall below $\gamma_{\text{BR}}$ by $d=6$), `exp111`'s Bohr-bias SDP receives $\gamma=0$ and produces zero drop — **Bucket 18 remains completely unbroken**.
4. **No certified margin beats $(3/7)^d$:**
   - Cauchy–Schwarz on `h`-Parseval gives only $\sum_{B_{\ge 1}} |f|^4 \ge 0.00120, 0.00075, 0.00044, 0.00024$ at $d=4..7$, strictly **below** $(3/7)^d = 0.03374, 0.01446, 0.00620, 0.00266$.
   - Trivial additive quadruples ($a=c,b=d$ and $a=d,b=c$) yield $1 + \sum_{\chi\neq 0} |f|^4 \ge 2(7/\rho^2)^d - 7^d/\rho^{3d} = 0.3258, 0.2078, 0.1323, 0.0841$, which holds for **every** $M$-subset of $\mathbb{Z}_7^d$ (including non-independent sets) and gives a negative non-DC lower bound (`-0.674 .. -0.916`) — not a valid independent-set margin (Bucket 12).

## Honest Species 1 Distinction
- **Empirical measurements on the 5 staged records** are huge (`l4_np = 1.91..12.69`, `bohr1_enr = 17.6x..146.2x`, `rank = d/d`).
- **Certified all-$7^d$-coordinate bounds** from Chang + Bogolyubov–Ruzsa + `exp111` Bohr-bias are either **vacuous** (`gamma=0` on flat `S_hi` / `b=1` spectra) or **below $(3/7)^d$** (`h`-Parseval CS = `0.00075..0.00024` at $d=5..7$). We therefore do **not** claim a Species 1 candidate.
