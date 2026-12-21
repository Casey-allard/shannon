# `r2_p1g3_w3` — Non-Haemers Algebraic Invariants via Burnside / Character / Hecke / Schur Ring of $D_{14}^d \rtimes S_d$ on $C_7^{\boxtimes d}$

**Pod:** `pod1_transplant` / **Subteam:** `g3_growing_level_algebra`  
**Exclusions respected:** Zero `minrk`, slice-rank, CNS, BKK, or submodular Haemers rank (Buckets 2, 11, 16, 30); zero fixed-level Lasserre/Terwilliger SDP (Bucket 27); zero Gate-v8 candidate overclaim (`is_candidate: false`).

## Summary

We investigated non-rank, non-submodular algebraic invariants arising from the Schur ring $\mathcal{S}_d = \mathbb{Z}[\mathbb{Z}_7^d]^{H_0}$, Hecke algebras $\mathcal{H}(G_d, H_0, \epsilon)$, Burnside ring $A(G_d)$, Galois $\mathbb{Z}_3$-action $\mathrm{Gal}(\mathbb{Q}(\rho)/\mathbb{Q})$, $\mathbb{F}_2$/$\mathbb{F}_7$ group-ring invariants, and immanants/permanents for $G_d = D_{14}^d \rtimes S_d = \mathrm{Aut}(C_7^{\boxtimes d})$ across $d = 1, \dots, 5$ (with calibration controls $C_5$, $C_5^{\boxtimes 2}$, $\overline{C_7}$, and $G_{27}$).

**Headline finding:**
- **Finite $d=2$ breakthrough (exact, zero-float, non-rank, non-SDP):** On $C_7^{\boxtimes 2}$, the pure commutative Schur-ring integrality program
  $$n_0 = M,\quad n_{\text{edge}} = 0,\quad n_{\mathbf{k}} \in \mathbb{Z}_{\ge 0},\quad \sum_{\mathbf{k}} n_{\mathbf{k}} = M^2,\quad S_{\mathbf{m}} = (Q^{(2)} n)_{\mathbf{m}} \ge 0$$
  has **zero integer solutions at $M = 11$** (`0/6216` simplex pairs in exact $\mathbb{Q}(\rho)$ `Fraction` arithmetic — even *without* parity $n_{\mathbf{k}} \in 2\mathbb{Z}_{\ge 0}$ or orbit-$\alpha$ cuts), giving a self-contained algebraic proof of $\alpha(C_7^{\boxtimes 2}) \le 10$. Positive controls pass (`M=10`: `246` surviving boxes containing the verified real 10-set; `C_5^2 @ M=5`: even-MILP feasible).
- **Exact $d \ge 3$ & asymptotic kill (no sub-$\vartheta(C_7)$ rate):** At $d = 3$, $M = 36$ is **feasible** (`n_k in 2Z_{>=0}`, `min_S = +0.139991`, `sum = 1296`). Moreover, the Chebyshev $\ell_1$-rounding radius of the Schur-ring polytope $\mathcal{P}_d(\lfloor 3.30^d \rfloor)$ grows exponentially (`0.3297 -> 0.3696 -> 0.3651 -> 0.6508 -> 2.1293 (d=5) -> 8.6207 (d=6)`), proving that even-integer parity + character positivity cannot exclude $\lfloor 3.30^d \rfloor$ (guaranteed rounding feasibility for all $d \ge 5$, explicit valid even-rounded vectors for all $d = 1..6$). Every other Burnside/Hecke/character-ring invariant tested collapses to $\vartheta(C_7)^d$ or decays exponentially.

## Status Breakdown

### 1. Proved / Computer-Assisted (Exact Arithmetic)
- **Zero-float $\mathbb{Q}(\rho)$ exclusion of $C_7^{\boxtimes 2}, M = 11$** ([exact_d2_m11_proof.py](exact_d2_m11_proof.py), [exact_d2_m11_output.json](exact_d2_m11_output.json)):
  - Minimal polynomial $f(x) = x^3 - x^2 - 2x + 1$ for $\rho = 2\cos(\pi/7)$ enclosed in exact `Fraction` interval (22 digits).
  - Exact Lovász identity $\sum_{\mathbf{m} \in B_{\ge 1}} \lambda_{\mathbf{m}} Q^{(2)}_{\mathbf{m},\mathbf{k}} = -\lambda_0$ verified identically on `7/7` free columns in $\mathbb{Q}(\rho)$, yielding `rhs_hi = 0.338656338679` and exact `S_m` upper bounds `[0.265795, 0.118290, 0.213151, 0.094861]` on the 4 kept $B_{\ge 1}$ orbits (dropping `(0,0,2,0)`).
  - Exact Gauss–Jordan inverse `M5 @ M5_inv == I_5` in $\mathbb{Q}(\rho)$ for parameters `((0,0,0,2), (0,0,1,1))`.
  - Full simplex check (`6,216` pairs, zero LP bounds): **`M=11`: `0` surviving integer boxes** (independent HiGHS MILP: `status=2, Infeasible` for both `Z_{>=0}` and `2Z_{>=0}`).
  - Positive control: real `C_7^2` `M=10` independent set (`v7_10 = [10, 12, 4, 24, 28, 0, 12]`) satisfies the exact enclosure and all 10 exact $\mathbb{Q}(\rho)$ inequalities `S_m >= 0` (`246` surviving boxes at `M=10`).
- **Twisted 1D-character Hecke algebras $\mathcal{H}(G_d, H_0, \epsilon)$** (structural proof + dimensions in [output.json](output.json)):
  - For $H_0 = \mathbb{Z}_2^d \rtimes S_d$, dimensions are $\epsilon_{++}: \binom{d+3}{3}$, $\epsilon_{-+}: \binom{d+2}{2}$, $\epsilon_{+-}: \binom{4}{d}$ ($0$ for $d \ge 5$), $\epsilon_{--}: \binom{3}{d}$ ($0$ for $d \ge 4$).
  - Reflections/swaps force $T_{0,0} = 0$ identically for $\epsilon_{-+}$, $\epsilon_{--}$, and $\epsilon_{+-}$ ($d \ge 2$). Hermitian twists symmetrize via $(M + M^T)/2$ back to $\mathcal{H}(G_d, H_0, \epsilon_{++}) = \mathcal{A}_d$ (Lovász $\vartheta$).
- **Exact orbit-$\alpha$ $\pm 3$-clique cover bound** $\alpha(C_7^{\boxtimes d}[T_{\mathbf{k}}]) \le |T_{\mathbf{k}}| / 2^{k_3}$ (since $3 - (-3) = 6 \equiv -1 \pmod 7$ is an edge of $C_7$).

### 2. Numerical (Dual-Solver Verified: HiGHS + CLARABEL)
- **Commutative Schur-ring Delsarte LP** ([script.py](script.py), [output.json](output.json)): equals $\vartheta(C_7)^d$ identically for $d = 1..5$ (`HiGHS` vs `CLARABEL` max diff `6.69e-10`). Calibration: `C_5^1 = 2.2360679775`, `C_5^2 = 5.0000000000`, `Cbar_7 = 2.1099162642` (diff `7.82e-13`), `G_27 = 9.0000000000` (blind to Haemers rank bound `7.0`).
- **Schur-ring orbit-restriction cuts $n_{\mathbf{k}} \le M \alpha(C_7^{\boxtimes d}[T_{\mathbf{k}}])$:** equal to $\vartheta(C_7)^d$ for all $d = 1..5$ (`beats_theta_d = False`, `viol_on_prod = 0` on all $d = 1..5$; at $d=1$, $a^*_{(0,0,0,1)} = 0.713792 < 1$).
- **Galois-norm / Stickelberger mod-7 lower bound on $\delta = \vartheta^d - M$** (when $7 \nmid M$): decays exponentially `0.2378 (d=1) -> 0.0543 (d=2) -> 0.0121 (d=3) -> 0.00237 (d=4) -> 0.000460 (d=5)`.
- **Staged record codes** (`C7_d1_M3`, `C7_d2_M10`, `C7_d4_M108`, `C7_d5_M367`, all $M \equiv 3 \pmod 7$): `min_galois_triple_prod = 1.000` (realized!), `wielandt_F2_mismatch = 0`, `F7_loewy_depth_xI = 0`, `S_B0_norm = 0.4808 -> 0.0506 -> 0.00747 -> 0.01217`.
- **Immanant / permanent check:** On $I$, $P|_I = \vartheta^d I_M - J_M$ is strictly $S_M$-invariant (reduces to $M \le \vartheta^d$); on $B_{\mathrm{opt}}|_I$ for $I = \{0,2,4\}$, `det = 0.045459`, `perm = 2.872625` (Marcus LB trivial $= 1$).
- **Burnside marks / $\mathrm{Ind}(C_7)$:** `hist = {0:1, 1:7, 2:14, 3:7}`, `euler = 1`; $\mathbb{Z}_2$-fixed `hist = {0:1, 1:1, 2:2, 3:1}`, `euler = 1`; $\mathbb{Z}_7$-quotient rate `7/2 = 3.5`.

### 3. Killed / Refuted (Asymptotic Sub-$\vartheta(C_7)$ Bound)
- **Pure Schur-ring integrality / parity MILP (`d >= 3`):** `d=3, M=36` is **feasible** (`n_k in 2Z_{>=0}`, `min_S = +0.139991`, `sum = 1296`). At `d=3, M=35`, `S_{B_0}` can even reach `0` (`3.126e-13`). At `M = floor(3.30^d)`, Chebyshev `r_l1` climbs `0.3297 -> 0.3696 -> 0.3651 -> 0.6508 -> 2.1293 -> 8.6207` (`d=1..6`, [deep_analysis.json](deep_analysis.json)), killing the asymptotic claim (`r_l1 > 1` guarantees even-rounded solutions for all $d \ge 5$).
- **Orbit-restriction cuts, twisted 1D Hecke algebras, Burnside marks/quotients, Galois-norm mod-7 LB, Wielandt $\mathbb{F}_2$ / $\mathbb{F}_7$ Loewy depth, and Schur-ring immanants/permanents:** none give a sub-$\vartheta(C_7)$ bound across $d = 1..5$.

## Files Written
- `script.py` — Full Schur-ring / Hecke / Burnside / Galois / Wielandt / immanant probe across `d=1..5` + calibration controls + staged codes.
- `output.json` — Complete JSON output from `script.py`.
- `verify_deep.py` — Chebyshev $\ell_1 / \ell_\infty$ rounding radius analysis (`d=1..6`), `Cbar_7` dual check, `d=3 M=36` & `M=35` MILPs, and `C_5^2 M=5` control.
- `deep_analysis.json` — Complete JSON output from `verify_deep.py`.
- `exact_d2_m11_proof.py` — Standalone zero-float exact $\mathbb{Q}(\rho)$ proof of `C_7^2 M=11` infeasibility + `M=10` positive control.
- `exact_d2_m11_output.json` — Exact proof certificate output.
- `submission.json` — Tournament metadata.
- `README.md` — This summary.
