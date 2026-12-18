# Cycle 31 Report — Parallel Option 1 & Option 2 Novel-Theory Audit for $\Theta(C_7)$

**Status:** All 3 experimental scripts executed cleanly (`exit 0`, deterministic, `OPENBLAS_NUM_THREADS=1`).  
**Certified Bounds (Unchanged):** `3.258839180620259 <= Theta(C_7) <= 3.317667207394096`.  
**Outcome:** All three newly invented mechanisms encountered **clean, sharp mathematical obstructions** recorded below for next-cycle invention.

---

## 1. Option 1 Findings ([`option1_global_obstruction.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle31/option1_global_obstruction.py))

### 1.1 $K_2^r$-Slab + Cliques + BQP-Triangle + PSD LP ($k = 2..8$)
- **$C_5$ Sanity Gate:** Exact `1.000000 * sqrt(5)^k` across $k = 2, 3, 4, 5$ (`5.0, 11.180340, 25.0, 55.901699`).
- **$C_7^{\boxtimes k}$ Sub-Fiber Only vs Full $K_2^r$-Slabs ($\alpha_5 = 367$ vs $378$):**
  - Sub-fiber only collapses to $\vartheta(C_7)^k$ (`1.000000`) at $k = 4..8$.
  - Adding exact $K_2^r$-slab caps $(a + \{0,1\}^r) \times \mathbb{Z}_7^{k-r} \le \alpha_{k-r}$ forces the bound down to $\frac{7}{2}\alpha_{k-1}$ for $k = 2..6$:
    - $k=2$: `10.5000` (`0.953946`), $k=3$: `35.0000` (`0.958450`), $k=4$: `115.5000` (`0.953346`), $k=5$: `378.0000` (`0.940433`), $k=6$: `1284.5000` (`0.963246` with `alpha_5=367`, `1323.0000` with `378`).
  - **At $k = 7$ and $k = 8$, the $K_2^r$-slab LP collapses back to `1.000000 * vartheta(C_7)^k` (`4424.1490` and `14677.8539`)**, because $\frac{49}{4} \cdot 367 = 4495.75 > 4424.15$.
- **Galois-Conjugacy Obstruction on $Z_4^*$ ($k=4$):** `9/11` active Fourier shells of $Z_4^*$ have zero Galois conjugates ($\hat{z}(2\omega) = 0$ or $\hat{z}(3\omega) = 0$ while $\hat{z}(\omega) > 0$), e.g. `w=(3,0,0,1)` has `zh = 6.2090` while `2w=(3,1,0,0)` and `3w=(3,0,1,0)` are `0.0000`. Thus $Z_4^*$ violates the $\mathbb{Z}[\zeta_7]$ Galois identity of $\{0,1\}$-sets, though generic $k \to \infty$ shells with $n_1,n_2,n_3 \ge 1$ remain closed under $\times 2, \times 3$.

### 1.2 128-State Target Graph $(\mathcal{K}_7, \nu)$
- Verified `29` zero-deficit states ($\Delta(S)=0$, sizes `{0:1, 2:7, 4:14, 6:7}`) and exact equality $\sum_v \nu(C_7[S(v)]) = |I_k|$ with $\sum_v \Delta(S(v)) = 0$ on $I_2..I_5$.
- Fiber counts $|I_k \cap (\mathbb{Z}_7 \times \{v\})|$ thin sharply (`k=2: [0,4,3,0]`, `k=3: [20,25,4,0]`, `k=4: [235,108,0,0]`, `k=5: [2038,359,4,0]`).

### 1.3 $(C_7^c)^{\boxtimes k}$ Dual Microscope & Shear Gate
- Verified exact unit-convolution packing $\mathbf{1}_{I_2} * \mathbf{1}_{\{0,2,4\}^2} = \mathbf{1}_\Omega$ (`36/49`, `13` holes), where $\prod_{w=1}^3 |1+\zeta_7^{2w}+\zeta_7^{4w}| = 1.00000000$.
- $(C_7^c)^{\boxtimes k}$ $K_3$-slab + clique + PSD LP collapses to $\vartheta(C_7^c)^k$ (`1.000000`) at $k=4$ (`19.8180`) and $k=6$ (`88.2249`).
- Verified non-linear $C_5^{\boxtimes 4}$ triangular shear (`size = 25`, additive energy `E = 8125.0` vs linear `625.0`).

---

## 2. Option 2 Directed Expanders & $L$-Lifts ([`option2_directed_expanders.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle31/option2_directed_expanders.py))

- **Jensen / Circular-Law Ceiling on Random $d$-Regular $A_k = 3I_k + M_k$ ($k=120$):**
  - Across all 6 balanced/unbalanced $d \in \{2,3,4\}$ ensembles, mean Fuglede–Kadison rate stays at `2.9736..2.9967` (max `3.0156`), with `upper_min_inf <= 2.09` (`exc_UB <= 3.007`). By Jensen's formula, any matrix ensemble whose spectrum lies predominantly in $\{|z| \le \sqrt{d} < 3\}$ satisfies $\int \log|3+z|\,d\mu(z) = \log 3$.
- **Permutation $L$-Lifts of `A_5` (`det=382`, rate `3.28407`, `min_inf=1.97906`) & `A_4` (`det=105`, rate `3.20109`, `min_inf=2.00000`):**
  - Random $L$-lifts of `A_5` decay monotonically in FK rate: `L=2: 3.31378 -> L=3: 3.19545 -> L=4: 3.14171 -> L=8: 3.08447 -> L=20: 3.02030`, and `best_exc_UB <= 2.774`.
  - Signed 2-lifts of `A_4` (`k=8`) and `A_5` (`k=10`) give `best_exc_UB = 3.066` and `2.484`.
- **Exact $k \to \infty$ Decay of `A_5`'s Symbol `negacyclic(3, 1, -1, -1, 0, ...)`:**
  - `FK_rate`: `k=5: 3.28407 -> k=6: 3.00750 -> k=7: 3.05683 -> k=15: 3.00297 -> k=50: 3.00000` because `3 + z - z^2 - z^3` has no zeros in $|z| \le 1$ (Mahler measure `|p(0)| = 3`).

---

## 3. Option 2 Domain-Wall Crystals at $k=5,6,7$ ([`option2_domain_wall_crystals.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle31/option2_domain_wall_crystals.py))

- **`I_5 (367)` vs Pure 4-Domain `P382` Formula:**
  - The rigid 4-quadrant `P382` rule (`cosets 20, 39, 27, 2` across $x_1 \le 3, x_3 \le 3$) yields `382` points, overlaps `228/367` (`62.1%`) of `I_5`, and has `37` internal edges (`MIS = 356`). The remaining `139` points of `I_5` sit at L1 distance `1` (`121` pts) or `2` (`18` pts) from the 4-domain formula.
- **$k=6$ and $k=7$ Lattice + Wall-Jump Scaling Diagnostic:**
  - **$k=6$ (`N=1255`, `Psi=0.6980`, `RSF_LB=817.0`):** Pure shifted flooring MIS reaches `915` (`rate=3.11580`, `edges=422`, `ratio/vartheta^6 = 0.68616`), and neither 1-wall nor 2-wall rigid hyperplane jumps improve on `915`.
  - **$k=7$ (`N=4180`, `Psi=0.7083`, `RSF_LB=2699.7`):** Pure shifted flooring MIS reaches `2816` (`rate=3.11032`, `edges=1470`, `ratio/vartheta^7 = 0.63651`).

---

## 4. Next-Cycle Implications
1. **Option 1:** All finite-subspace $K_2^r$-slab + clique + BQP + PSD hierarchies collapse at $k=7$ (for $C_7$) and $k=4$ (for $C_7^c$); any strict $< \vartheta(C_7)$ proof must enforce global $\{0,1\}$ / $\mathbb{Z}[\zeta_7]$ Galois or $\Omega(k)$-point constraints directly.
2. **Option 2:** Periodic/lifted lattices with leading diagonal `3` suffer Jensen's `log 3` ceiling as $k \to \infty$, and rigid 2-wall flooring of near-miss lattices falls to `3.11` by $k=6,7$. Explaining how `I_5 (367)` achieves `0.9131 * vartheta^5` (via local `139`-point L1-dist-`1..2` relaxation, or non-lattice recursive/continuous constructions) or constructing an infinite Toeplitz symbol with roots inside $|z| < 1$ requires a genuinely new mechanism.
