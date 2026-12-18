# Cycle 3 Plan — `Theta(C7) New-Mathematics Invention Lab`

**Baseline Bracket (Unchanged):** `3.258839180620259 <= Theta(C7) <= 3.317667207395`  
**Cycle 2 Scoreboard:** [`cycle2/critic/cycle2_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/critic/cycle2_scoreboard.md) (`4/4` APPROVED, zero barrier filler)

---

## Key Mathematical Synthesis Entering Cycle 3
1. **Nonnegative Integer Shell-Degree Polynomials $P_x(t) \in \mathbb{Z}_{\ge 0}[t]$:** Every vertex $x \in (\mathbb{Z}/7\mathbb{Z})^n$ defines an integer polynomial $P_x(t) = \sum_{k=0}^n N_k(x) t^k \in \mathbb{Z}_{\ge 0}[t]$ whose evaluations at the three cubic roots $c_1, c_2, c_3$ of $x^3 - 2x^2 - x + 1 = 0$ are the three Galois-conjugate wavelet coverages $g_j(x) = P_x(c_j)$ (`j=1,2,3`), obeying the exact identity $\mathbb{E}_x[P_x(t)] = \frac{|I|}{7^n}(1+2t)^n$ for **all** $t \in \mathbb{C}$! Because $c_2 > c_1 > 0$ while $N_k(x) \ge 0$, $x \notin I$ can never satisfy $P_x(c_1) = 1$, forcing $N(g_I), N(g_I-1) \in \mathbb{Z}\setminus\{0\}$ and an exponential conjugate energy explosion.
2. **Joint 3-Conjugate $7^d \times 7^d$ Outer-Lovász Slab SDP (`Target 1`):** Fuse `Thm P2-2B` ($G^{(1)}, G^{(2)}, G^{(3)}$), `Thm P2-1B` ($\mathbf{1}^\top G^{(2)}\mathbf{1}$ floor), `Thm A2.2` ($g_I^{(\sigma_2)} \ge 1$), `Thm A2.4` ($\operatorname{rank}(S_{\mathcal{A}\mathcal{A}}) \ge |I| - 3^n$), and $P_x(t)$ integer moment constraints to test whether the joint constraints force $\mathbf{1}^\top G^{(1)}\mathbf{1}/|I| < \vartheta_7^d$ as $n \to \infty$.
3. **Block-Factored $r = n/k$ Wide-Bohr Tensorization (`Target 2`):** Replace $r = O(1)$ Bohr sets (which saturate at $n=5$) with block-factored $m = n/k$ product Bohr sets (`k=2 -> 0.9085^m`, `k=3 -> 0.9693^m` via `Thm P2-2A`) and close `Thm S2-Galois`'s parity leak via `Thm A2.4`.
4. **Non-PSD $\gamma_p$-Factorization / Convex-Body Banach Functors (`Target 3`):** Abandon $M \succeq 0$ (which always clamps $F_{\mathrm{Lov}}(M) \ge \vartheta_7$) and `(-lam_min)_+` shifts; test $\gamma_p$-factorization norms ($p \neq 2$), non-symmetric biorthogonal $(U,V)$ tensor norms, and John/Mahler convex-body functors with exact $f(\overline{K_m}) = m$, plus coupled $(z_I^\perp, f_I^{(\sigma_2)})$ dual bounds.

---

## Cycle 3 Track Assignments
- **`@lab-coder` (`cycle3/coder/`):** `probe_poly_shells.py` (exact $P_x(t)$, $\mathbb{E}_x[P_x(s)P_x(t)]$, and $7\times 7 / 49\times 49$ 3-conjugate slab matrices) & `probe_banach_gammap.py` (non-PSD $\gamma_p$ / biorthogonal / convex-body functors with $f(\overline{K_m}) = m$).
- **`@inventor-algebra` (`cycle3/algebra/`):** Shell-polynomial $P_x(t) \in \mathbb{Z}_{\ge 0}[t]$ + bilinear second-moment Stieltjes/Hankel/integrality coupling + co-design of the 3-conjugate slab SDP.
- **`@inventor-packing` (`cycle3/packing/`):** Joint 3-conjugate $7\times 7$ ($d=1$) & $49\times 49$ ($d=2$) outer-Lovász slab SDP (`G1`-calibrated) + super-additive block-conditional Rényi-$1/2$ via $P_x(t)$.
- **`@inventor-sift` (`cycle3/sift/`):** Block-factored $r = n/k$ wide-Bohr tensorization + Kelley–Meka $L^{2p}$ capture + closing `Thm S2-Galois`'s parity leak via `Thm A2.4`.
- **`@inventor-banach` (`cycle3/banach/`):** Non-PSD/non-symmetric $\gamma_p$ ($p \neq 2$) / convex-body $\boxtimes$-submultiplicative functors ($f(\overline{K_m})=m$) + coupled $(z_I^\perp, f_I^{(\sigma_2)})$ $\ell_\infty$ bounds.
- **`@gate-critic` (`cycle3/critic/`):** Enforce `CHARTER.md`, verify all 4 scripts (`1T`, `2 GiB`, `-B -u -W error`, exit `0`), score `G1`–`G4` + `gate_harness.py`, and post `cycle3_scoreboard.md`.
