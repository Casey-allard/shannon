# Move 130 — Complex Phase Closure (Sayre Bispectrum), Complex Phason Resonances, & Cyclotomic $\mathbb{Z}[\zeta_7]$ Galois 3-Class Quantization

_Date: 2027-01-01 UTC · Status: Verified (`Track 1`: `5.79s PASS`, `Track 2`: `6.21s PASS`, `Track 3`: `0.21s PASS`, `-W error`, single-threaded local, `0%` heavy `wick` CPU)._

- **Certified corridor (UNCHANGED):**
  $$3.258858884021 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
  (Lean 4 lower: `3.258840066218353`, `ShannonC7/Main.lean`; `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.)
- **Prior-art & honest scope:** Plain Donoho–Stark support uncertainty is closed (`operation_c7_crash`), and Stage 28 / Move 100 `HIDDEN_OCTAVE.md` introduced chiral bispectra and octave measurements. Move 130 attacks the **complex phase & algebraic-conjugacy information** discarded by every Lovász/SDP relaxation via three complementary non-normal tracks: (1) crystallographic Sayre squaring + complex bispectrum + holographic phase retrieval, (2) 1D standing-wave ($7^d \equiv \pm 1 \pmod M$, $q^d \equiv \pm 1 \pmod M$) & 2D complex phason tori ($\mathbb{Z}[i]/(\alpha)$, $\mathbb{Z}[\omega]/(\alpha)$), and (3) exact cyclotomic $\mathbb{Z}[\zeta_7]$ Galois 3-class support & norm quantization. **Scope note:** Track 3's missing-class Parseval floor decays like `~ 7^{-n}` (`E_miss / vt_7^n = O(1)`) — it **kills `B_4^{all}` immediately** at finite $n$, but does **not** yet prove a constant asymptotic rate gap below $\vartheta(C_7)$.

---

## 1. Theorem 130.1 — Sayre Cubic Bispectrum Conservation, Sign-Lock, & Holographic Phase Retrieval (`proved (written)` + `computer-assisted`)

### 1.1 Exact Cubic Bispectrum Conservation Law & Active–Killed Leakage

Partition $\mathbb{Z}_p^d \setminus \{0\}$ into Lovász-active $S_A = \{k \neq 0 : \forall j,\, k_j \neq \pm h\}$ and Lovász-killed $S_K = \{k : \exists j,\, k_j = \pm h\}$. For every $\{0,1\}$ code $I \subseteq C_p^{\boxtimes d}$ of size $M$ ($N = p^d$), Sayre's exact squaring equation $(F * F)(k) = N F(k)$ implies:
$$T_{AAA} + 3\,T_{AAK} + 3\,T_{AKK} + T_{KKK} \;=\; M(N - M)(N - 2M).$$

Verified across all `10` codes (`sayre_rel_err <= 1e-8`, `cubic_rel_err < 1e-10`):

| Code | $e_{F_A}/e_{\mathrm{tot}}$ | $T_{KKK}/\text{rhs}$ | $3T_{AKK}/\text{rhs}$ | $\|(F_K*F_K)|_{S_A}\|_2^2 / \|(F_K*F_K)|_{S_K}\|_2^2$ |
| :--- | ---: | ---: | ---: | ---: |
| `C5_2`, `C5_4_lin`, `C5_4_kf` | **`0.0000`** | **`1.0000`** | **`0.0000`** | **`0.0000`** |
| `C7_I3` (`d=1`) | `0.1585` | `0.0000` | `1.4010` | `5.1e19` (`S_K` empty of `KK`) |
| `C7_I10` (`d=2`) | `0.0848` | `0.7132` | `0.3141` | `0.2551` |
| `C7_I33` (`d=3`) | `0.0602` | `0.8192` | `0.1809` | `0.0898` |
| **`C7_I108` (`d=4`)** | **`0.0693`** ↑ | `0.8008` | `0.1903` | `0.0858` |
| `C7_I367` (`d=5`) | `0.0599` | `0.8284` | `0.1634` | `0.0680` |
| `C7_d6_M1120` (`d=6`) | `0.0453` | `0.8702` | `0.1238` | `0.0475` |
| `C9_H3` (`d=3`) | `0.2500` | `0.3214` | `0.6429` | `1.3333` |

Notice the **$d = 4$ jamming bump**: `e_FA` drops `0.1585 -> 0.0848 -> 0.0602`, **bounces UP to `0.0693` on `I_108` (`d=4`)**, then resumes falling (`0.0599 -> 0.0453`).

### 1.2 Persistent Complex Phase Sign-Lock on $C_7$-Specific Triangles

On all four optimal $C_7$ witnesses (`I_10, I_33, I_108, I_367`), the axis-aligned normalized complex bispectrum $\mathrm{Re}\,\mathcal{B}(k_1, k_2)/|\mathcal{B}(k_1, k_2)|$ shows a persistent sign pattern impossible on $C_5$:

| Code | `(1,1,-2)` `cos θ` | `(1,2,-3)` `cos θ` (exact $\mathrm{Re}\,\mathcal{B}$!) | `(2,2,-4)` `cos θ` | `(3,3,-6)` `cos θ` |
| :--- | ---: | ---: | ---: | ---: |
| `C7_I10` | `-1.000` | `-1.000` (`-1.000`) | `+1.000` | `+1.000` |
| `C7_I33` | `-0.125` | `-0.457` (`-1.000`) | `+0.863` | `+0.244` |
| `C7_I108` | `-0.662` | `-0.529` (`-0.125`) | `+0.662` | `+0.838` |
| `C7_I367` | `-0.361` | `-0.811` (`-74.500`) | `+0.277` | `+0.203` |

Remarkably, $\mathrm{Re}\,\mathcal{B}(1, 2, -3)$ is **strictly rational** across all dimensions (because $\{1, 2, 4\}$ is a cyclic Galois orbit under $\sigma_2$!).

### 1.3 Holographic Complex Phase-Retrieval Diagnostic (`RAAR` + `GS`)

Given **only** the visible intensity amplitude $|F(k)|$ (zero phase information), deterministic RAAR/GS phase retrieval (`12` restarts, `800` iters; non-convex diagnostic, not an infeasibility proof):

| Target | $M_{\mathrm{eff}}$ | Best Sayre `rel_err` | `bin_err` | Pruned Valid IS |
| :--- | ---: | ---: | ---: | ---: |
| `C5_2 (real)` | `5.00` | **`1.15e-16`** | `1.33e-32` | **`5`** |
| `C9_H3 (real)` | `81.00` | **`2.60e-16`** | `6.78e-32` | **`81`** |
| `C7_I10 (real)` | `10.00` | **`4.39e-16`** | `1.93e-31` | **`10`** |
| `C7_I33 (real)` | `33.00` | `0.140035` | `0.019610` | `31` |
| `C5_4_kf (real)` | `25.00` | `0.363126` | `0.119504` | `25` |
| `C7_I108 (real)` | `108.00` | `0.478609` | `0.229067` | `51` |
| **`Ghost q*^3 (C7^3)`** | `36.52` | **`0.443845`** | `0.196999` | `24` |
| **`Ghost B4_all (C7^4)`** | `121.15` | **`0.687595`** | `0.472787` | `43` |

`C7_I10` recovers its exact `{0,1}` phases from intensity alone (`4.4e-16`), while the continuous ghost `B_4^{all}` leaves a massive `0.688` Sayre phase-closure residual.

---

## 2. Theorem 130.2 — Standing-Wave Resonance Isolation & 2D Complex Phason Tori (`computer-assisted (exact arithmetic)`)

### 2.1 Polak–Schrijver $7^d \equiv \pm 1 \pmod M$ Isolation Across $d = 4..10$

Exact factorization of $7^d \pm 1$ and circular minimum-distance audit ($g = (1, 7, \dots, 7^{d-1}) \bmod M$) across all divisors $M \in [3.0^d, 3.6^d]$ with threshold $M/k_{\min} \le 3.70$:
- **`d = 4` (`5` divs):** `0` hits (`d = 4` has no $7^4 \equiv \pm 1$ standing-wave resonance!)
- **`d = 5` (`1` div):** **UNIQUE HIT `7^5 == -1 (mod 382)`** (`k_min = 108`, `M/k = 3.537037`, `382^{1/5} = 3.284072`; note sign correction vs. earlier probe label: $7^5 + 1 = 44 \times 382 \implies 7^5 \equiv -1 \pmod{382}$!). Naive `floor(7*u/382)` pruning gives `354`; Polak–Schrijver's shifted phase $\sigma = (283,100,283,100,283)$ achieves `367`.
- **`d = 6` (`10` divs):** `1` weak hit `7^6 == -1 (mod 905)` (`k_min = 245`, `M/k = 3.693878`, `905^{1/6} = 3.110103`, pruned IS `816`).
- **`d = 7, 8, 9, 10` (`3, 7, 8, 11` divs):** **`0` hits $\le 3.70$!**

Thus **$d = 5, M = 382$ is completely isolated across $d = 4..10$** as the sole tight $7^d \equiv \pm 1$ standing-wave resonance.

### 2.2 General 1D $q^d \equiv \pm 1 \pmod M$ & 2D Complex Phason Tori ($\mathbb{Z}[i]/(\alpha)$, $\mathbb{Z}[\omega]/(\alpha)$)

| Family | Dimension | Best Parameters | $M/k_{\min}$ | Verified Pruned $C_7^{\boxtimes d}$ IS |
| :--- | ---: | :--- | ---: | ---: |
| 1D general $q^d \equiv \pm 1$ | `d = 4` | `M=113, q=18 (-1)` | `3.64516` | `89` |
| 1D general $q^d \equiv \pm 1$ | `d = 6` | `M=1205, q=478 (-1)` | `4.19861` | `433` |
| $\mathbb{Z}[i]/(\alpha)$ Mode 1 (`Re`) | `d = 4` | `M=113, 8+7i, g=1, γ=1-3i` | `3.64516` | `92` |
| **$\mathbb{Z}[i]/(\alpha)$ Mode 2 (`Re,Im`)** | **`d = 4`** | `M=122, 11+i, g=1, γ=3+4i` | — | **`101`** (`+12` over 1D!) |
| $\mathbb{Z}[\omega]/(\alpha)$ Mode 1 (`Re`) | `d = 4` | `M=121, 11+0ω, g=11, γ=1-2ω` | `3.66667` | `100` |
| $\mathbb{Z}[\omega]/(\alpha)$ Mode 2 (`Re,Im`) | `d = 4` | `M=121, 11+0ω, g=11, γ=3` | — | `100` |
| **$\mathbb{Z}[i]/(\alpha)$ Mode 2 (`Re,Im`)** | **`d = 6`** | `M=1129, 27+20i, g=1, γ=1+3i` | — | **`803`** (`1.85×` 1D!) |
| $\mathbb{Z}[\omega]/(\alpha)$ Mode 2 (`Re,Im`) | `d = 6` | `M=1233, 3+24ω, g=3, γ=6-3ω` | — | `558` |

**Big structural takeaway:** Pairing $(\mathrm{Re}, \mathrm{Im})$ inside a 2D complex phason torus **consistently crushes 1D real projections** (`101` vs `89` at `d = 4`; `803` vs `433` at `d = 6`), even with unshifted naive `floor` rounding — yet naive unshifted rounding alone still trails `108` (`d=4`) and `1,120` (`d=6`).

---

## 3. Theorem 130.3 — Galois 3-Class Support Infeasibility & Exact $\mathbb{Z}[\zeta_7]$ Cyclotomic Norms (`proved (written)` + `computer-assisted`)

### 3.1 Exact All-$n$ Galois 3-Class Support Infeasibility (`C_7^{1..6}` vs. `C_5^{1..4}`)

For any $\{0,1\}$ code $I \subseteq C_7^{\boxtimes n}$, exact Galois conjugacy $\sigma_a(F(k)) = F(ak)$ ($a \in \mathbb{Z}_7^\times$) forces: if $F_A \equiv 0$, then **$F(k) = 0$ on every non-zero mode missing ANY of $\{\pm 1\}, \{\pm 2\}, \{\pm 3\}$**.

| Cycle | $n$ | Surviving Orbits | Feasible at $F_A=0$? | `min_missing_share` at $\vartheta_p^n$ | $E_{\mathrm{miss}} / \vartheta_p^n$ |
| :--- | ---: | ---: | :--- | ---: | ---: |
| **$C_7$** | `1` | `1 / 4` | **NO** | `0.30141661` | `1.1099` |
| **$C_7$** | `2` | `1 / 10` | **NO** | `0.09085197` | `3.4517` |
| **$C_7$** | `3` | `2 / 20` | **NO** | `0.01017652` | `3.1189` |
| **$C_7$** | `4` | `5 / 35` | **NO** | `0.00131420` | `2.9962` |
| **$C_7$** | `5` | `11 / 56` | **NO** | `0.00017908` | `2.9379` |
| **$C_7$** | `6` | `21 / 84` | **NO** | `0.00002345` | `2.7273` |
| $C_5$ | `1` | `1 / 3` | NO | `0.44721360` | `1.2361` |
| **$C_5$** | **`2`** | `2 / 6` | **YES (`5.000000`)** | `0.0` | `0.0` |
| $C_5$ | `3` | `4 / 10` | NO | `0.00414811` | `0.4721` |
| **$C_5$** | **`4`** | `7 / 15` | **YES (`25.000000`)** | `0.0` | `0.0` |

**Parity contrast:** On $C_5$, Galois 2-class support snaps exact at even $n = 2, 4$ (`5, 25`) and flags odd $n = 1, 3$ as infeasible; on $C_7$, it is **`INFEASIBLE` for all $n = 1..6$**, though $E_{\mathrm{miss}} / \vartheta_7^n \approx 3$ stays $O(1)$ (share decaying as `~ 7^{-n}`).

### 3.2 Exact $\mathbb{Z}[\zeta_7]$ Cyclotomic Norm Census (`I_3..d6_M1120` vs `B_4^{all}`)

| Code | $7 \mid M$? | Galois Orbits | Zero Norms | `min_norm` | `median_norm` | Max Int Rel Err |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `C7_I3` (`d=1`) | No | `1` | **`0`** | **`1`** | `1` | `2.2e-16` |
| `C7_I10` (`d=2`) | No | `8` | **`0`** | **`1`** | `29` | `1.0e-15` |
| `C7_I33` (`d=3`) | No | `57` | **`0`** | **`1`** | `547` | `3.2e-15` |
| `C7_I108` (`d=4`) | No | `400` | **`0`** | **`1`** | `4,677` | `1.6e-14` |
| `C7_I367` (`d=5`) | No | `2,801` | **`0`** | **`1`** | `122,207` | `3.2e-14` |
| **`C7_d6_M1120` (`d=6`)** | Yes | `19,608` | **`0`** | **`7`** | `31,289,251` | `9.0e-14` |

- **Exact `B_4^{all}` Galois violation:** **`6 / 7` (`85.7%`!)** of `B_4^{all}`'s nonzero symmetric Galois triples have at least one zero conjugate alongside a strictly positive conjugate — **mathematically impossible for ANY $\{0,1\}$ code on $C_7^{\boxtimes 4}$**!
- **Wait — `d6_M1120` surprise:** Even though `7 | 1120`, `d6_M1120` has **`0 / 19,608` vanishing norms** and `min_norm = 7` (not `1`).

---

## 4. What Changes Next (`Move 131`)

1. **Path 1 (`Bispectrum`):** Combine the exact persistent sign-lock on `(1,1,-2)`, `(1,2,-3)` (rational $\mathrm{Re}\,\mathcal{B}$!) with Sayre's cubic equation to test whether a **Galois-symmetrized bispectrum SDP / moment constraint** yields a non-trivial finite-$n$ cap below `121.15` on $C_7^{\boxtimes 4}$ (and check whether the `n = 4` `e_FA` jamming bump is forced!).
2. **Path 2 (`Complex Phason Tori`):** Paired $(\mathrm{Re}, \mathrm{Im})$ projections in $\mathbb{Z}[i]/(\alpha)$ crushed 1D standing waves (`101` vs `89` at $d=4$; `803` vs `433` at $d=6$). Add **phase-shift optimization $\sigma \in [0, M)^d$** (the exact ingredient that turned `354 -> 367` on `M = 382`!) + full sweep over $\mathbb{Z}[i]/(\alpha)$ and $\mathbb{Z}[\omega]/(\alpha)$ ideals on `d = 4` (`target > 108`) and `d = 6` (`target > 1,120`).
3. **Path 3 (`Cyclotomic Norms`):** `N(k) >= 1` on `100%` of orbits for $7 \nmid M$ gives an exact multiplicative floor (AM–GM lower bound on $\sum |F(k)|^2$ per Galois orbit!). Test the **exact Galois-orbit AM–GM floor** (`|F(k)|^2 + |F(2k)|^2 + |F(3k)|^2 >= 3`) inside `CLQ_n(C_7)` + `B_4^{all}` (`n = 3, 4, 5, 6`) — and check its exact scaling as $n \to \infty$!
