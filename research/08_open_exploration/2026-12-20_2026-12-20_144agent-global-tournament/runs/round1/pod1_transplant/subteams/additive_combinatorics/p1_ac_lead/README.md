# `p1_ac_lead` — Pod 1 `additive_combinatorics` Subteam Synthesis

- **Pod / Subteam:** `pod1_transplant` / `additive_combinatorics`
- **Workers Synthesized:** [`p1_ac_w1`](../p1_ac_w1/README.md) (Kelley–Meka / Bloom–Sisask spectral positivity & sifting), [`p1_ac_w2`](../p1_ac_w2/README.md) (Behrend spherical shells, quadratic-Bohr, Gowers $U^3/U^4$), [`p1_ac_w3`](../p1_ac_w3/README.md) (Schoen–Shkredov higher-order $E_k$ & Lovász Shell-1 bump)
- **Status:** `killed` (`is_candidate: false`, `gate_passed: false`)
- **Lead Verification:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py` (`1.071s` → [`output.json`](output.json))

## Verdict & Why No Candidate Was Submitted to `verify_candidate.py`
All three workers genuinely broke closed assumptions in Buckets 9, 12, 17, and 18, yet **none** produces a valid, non-vacuous Species 1 (certified all-$7^d$-coordinate bound beating $(3/7)^d$ at $d=5,6,7$ and calibrated against $C_5$) or Species 2 ($\phi(C_7) < \vartheta(C_7)$) breakthrough. We intentionally did **not** submit vacuous arithmetic shortcuts to `verify_candidate.py` — specifically excluding:
- $\|f_I\|_p \ge \beta_D^{1/p} > (3/7)^d$ (merely the $1/p$-th root of Bucket 12; holds for $\{0\}$ and fails $C_5$),
- $\Theta(d(3/7)^d)$ non-diagonal $E_k$ excess (still decays exponentially to $0$, requires $B_0 = 0$, and holds on tight $C_5^d$), and
- $\gamma(C_7) - 1 = 0.692021$ Shell-1 bump (requires exact $M = \vartheta(C_7)^d$ / $B_0 = 0$, holds on tight $C_5^d$ with $\gamma(C_5) - 1 = 0.381966 > 0$, and leaves fractional $P_d(\vartheta)$ unconstrained).

## 1. Bucket 1–28 Duplication & Auto-Rejected Family Check
None of the three workers falls inside any of the 5 auto-rejected families (fixed-level Lasserre/Terwilliger SDP, $\ell_2$/Hilbert norm, field/submodular Haemers rank, degree-2 RLT/Shor LP, scalar 3-tensor functor):
- **`p1_ac_w1`** (closest Buckets **12, 17, 18**): breaks Bucket 12 via all-$p$ (even+odd) Kelley–Meka spectral positivity $\mathbb{E}[f_I^p] \ge 0$, $k$-fold sifting, and cube-packed $g_J = \mu_J * \mu_{-J}$; breaks Bucket 17 via multi-character Bohr sets $W(\Gamma_r, w=1)$ ($r = 1\dots d$). Killed by odd-$j$ diagonal-spike dominance, KKT floor collapse on $M_2(J)$, `C5^6_nonlin125` calibration reversal, and KM codimension collapse.
- **`p1_ac_w2`** (closest Buckets **12, 18**): breaks Bucket 12 via Gowers $U^3/U^4$ and inverse-$U^3$ derivatives; breaks Bucket 18 via quadratic-Bohr phases $x^T Q x + \ell^T x$ and integer/modular Behrend spherical shells. Killed as upper bounds by random Gauss-sum baselines, Behrend shell concentration matching random, and faster-than-$(3/7)^d$ $U^3/U^4$ decay.
- **`p1_ac_w3`** (closest Buckets **9, 12, 20, 21, 25**): breaks Buckets 9 & 12 via exact all-$d$ Lovász Shell-1 bump and higher-order $E_k(A)$ ($k \ge 3$) + $E_k(S)$ cube-packing core; still blocked by Buckets 20, 21, 25 on fractional $P_d(\vartheta)$ (constant $r \equiv M^2/N$ feasible).

## 2. Independent Verification & Schema Audit (`script.py` → `output.json`)
All three worker `submission.json` files match `SUBMISSION_TEMPLATE.json` with zero missing/extra keys, valid status values, existing listed files, and valid Bucket IDs (`1..28`). Re-loading all staged records (`d4_108`, `d5_367`, `d6_1109`, `d7_3670`, `d7_3686`), canonical `C7^1..3` (including Lean-verified `C7^3 (33)`), and `C5` controls (including nonlinear keyed-flat `C5^4, C5^6`) gave exact $2^d$-clique independence (`max_y == 1`) and machine-precision cross-worker agreement:
- `M2_I` vs `w1`: max diff `1.78e-15`
- `G2/M^3` vs `w2` and `w3`: max diff `0.0`
- `M2_J` vs `w1`: max diff `6.94e-18`
- `S1_q/mu` vs `w3`: max diff `0.0`
- `w3` `autocorr_ek_sweep` `min_max_s` vs exact $\tilde{\gamma}_d$: max diff `1.09e-14` (`C7`, $d=1..8$) and `4.44e-16` (`C5`, $d=1..4$).

### Three Audit Corrections / Refinements Found by Lead Verification
1. **`p1_ac_w1` JSON naming clarification:** `cube_J.b0_share_J` (`0.6250–0.7238` on `C7` $d=4..7$, `1.0000` on all `C5` optimal codes) equals the repository's **`B_{\ge 1}` active-support** variance share ($\ge 1$ coordinate in $\{\pm\lfloor n/2\rfloor\}$; max diff `< 1e-12`), **not** the vanishing low-frequency subspace `B_0`. True `B_0` leakage share of $J$ is `0.2762–0.3750` on `C7` $d=4..7$ and `0.0000` on `C5`.
2. **`p1_ac_w2` `d7_3686` perturbation count:** `d7_3670` on `(4,5)` has 10 conflict-free pairs (`{366:2, 367:8}` = `3,668` pts) + **`2`** off-fiber vertices (`1, 1`). However, `d7_3686` on `(5,6)` has 10 conflict-free dominant pairs (`{347:2, 359:7, 367:1}` = `3,574` pts) + **`112`** off-fiber vertices across 11 pairs (`{8:9, 20:2}`), giving net **`+16`** over `3,670` (not "16 perturbed vertices"). Quadratic shell fraction `3,626/3,686 = 98.37%` and bias `0.770377` are exact.
3. **`p1_ac_w3` `d=3` witness gap closed:** `w3` only constructed `d3_30` ($M=30$); lead verified the exact Shell-1 identity on Lean-verified `d3_33` (`S1_q = 1.589296`, `KL_r_hw1/M = 0.932717`, `id_err = 8.88e-16`, `G2/M^3 = 0.247461`). Also noted: `w2`'s `G3/M^4` (`d=6,7`) and `G4/M^5` (`d=5,6,7`) are stratified importance-sampling estimates (`relSE 1.6–10.5%`), whereas `d=4` (`G2,G3,G4`), `d=5` (`G2,G3`), and all `C5` controls are exact integers.

## 3. What Is Proved (Written Proofs + Exact Checks)
1. **Kelley–Meka Diagonal-Spike Dominance (`p1_ac_w1`, verified by lead):** Subtracting $g_I(0)^p/N$ cancels all even-$j$ diagonal terms but leaves odd-$j$ deficits scaling as $1/\alpha = (7/\vartheta)^d = 2.109916^d > 2$ per step in $p$ (`2*alpha = 0.947905 -> 0.010744` across $d=1..7$, `p_diag = 2.6062 < p_km = 1 + log2(1/beta_D) = 5.9075..9.5574`). At $p=2$, $(1+\beta_D) - 1/(N\alpha^2) \in [0.649750, 0.960579] < 1$; at $p=3$, the exact diagonal-subtracted lower bound `1 - 1/N - 3(1-alpha)/M + 3*beta_D - (1/alpha - 1)^3/N` drops strictly negative for all $d \ge 3$ (`-0.5725` at $d=3$, `-1.6994` at $d=4$, `-3.0094` at $d=5$, `-4.6244` at $d=6$, `-6.6994` at $d=7`, `-357.06` at $d=20$).
2. **Tightened Cube-Packed `M2(J)` KKT Floor (`p1_ac_w1` + lead `B_0 = 0` check):** Adding the exact vanishing-subspace constraint `B_0 = 0` (`k_3 >= 1`) to `w1`'s KKT minimization only multiplies the floor by `2.533x` ($d=2$) down to `1.480x` ($d=7$) and `1.253x` ($d=10$):

   | $d$ | $(3/7)^d$ | `M2(J)` KKT (all $\chi\ne 0$) | `M2(J)` KKT (`B_0=0`) | `B_0=0`/all | `(3/7)^d` / `B_0=0` |
   |---:|---:|---:|---:|---:|---:|
   | 4 | `3.374e-2` | `3.298e-5` | `6.235e-5` | `1.890x` | `541.1x` |
   | 5 | `1.446e-2` | `9.345e-6` | `1.612e-5` | `1.725x` | `897.1x` |
   | 6 | `6.196e-3` | `2.455e-6` | `3.878e-6` | `1.580x` | `1597.7x` |
   | 7 | `2.656e-3` | `6.044e-7` | `8.947e-7` | `1.480x` | `2968.1x` |
   | 10 | `2.090e-4` | `7.100e-9` | `8.894e-9` | `1.253x` | `23503.5x` |

3. **Exact Lovász Shell-1 Autocorrelation Bump (`p1_ac_w3`, verified by lead including `d3_33`):** For every odd $C_n$ ($n \ge 5$) and independent set of size $M = \vartheta(C_n)^d$ ($B_0 = 0$), $\mathbb{E}_q[r_{A-A}(2,w')]/(M^2/n^d) = \gamma(C_n) := \frac{1-u_1}{u_1}\frac{n}{\vartheta(C_n)}$, giving $\gamma(C_7) = 1.6920214716300956$ (`k/d > 3.7000`) and $\gamma(C_5) = 1.3819660112501055$ (`k/d > 4.9750`). Verified exact on `C5^2`, `C5^4_lin`, `C5^4_nl`, `C5^6_nl` (`id_err <= 8.88e-16`), and with exact $B_0$-leakage identity on `C7` $d=1..7$ (`id_err <= 2.00e-15`).
4. **Fractional $P_d(\vartheta)$ Constant-$r$ Collapse (`p1_ac_w3`, verified by lead):** On fractional $P_d(\vartheta)$, constant $r(z) \equiv M^2/N$ obeys $\sum r = M^2$, $r(0) = (\vartheta^2/7)^d \le \vartheta^d$, $B_0 = 0$, $\hat{r} \ge 0$, and $\mu_B \cdot r = (4\vartheta/7)^d M < 2^d M$ (`4*vartheta/7 = 1.895810 < 2`), locking pure autocorrelation $E_k/L^p$ bounds at `1.000000` for all $d \ge 1$.
5. **Cube-Packing $E_k(S)$ $B$-Core & 4-AP Step Reduction (`p1_ac_w3` & `p1_ac_w2`, verified by lead):** $E_k(S) \ge |S|^k(1+2^{1-k})^d$ beats random $\mathbb{Z}_n^d$ for $k \ge 37$ on $C_7$ **and** $k \ge 15$ on tight $C_5$. Step-$s \in \{-2,0,2\}^d \setminus \{0\}$ 4-AP avoidance is strictly implied by independence alone since $3 \cdot \{0,2,5\} \equiv \{0,6,1\} \pmod 7$.

## 4. What Is Only Numerical (Cross-Verified Key Numbers)
- **`C5^6_nonlin125` reversal (`w1`):** `C5^6_nonlin125` (`M2_I = 15.2000`, `M2_J = 0.019157`, `Bge1_J = 1.0000`) is strictly more peaked than `d6_1109` (`M2_I = 1.9054`, `M2_J = 0.000630`, `Bge1_J = 0.6250`).
- **Staged $C_7$ `d=4..7` `S1_q` and `B_0` shift (lead exact):** `d4_108: 1.591110`, `d5_367: 1.599687`, `d6_1109: 1.617007`, `d7_3670: 1.759629`, `d7_3686: 1.733842` (with `KL_r_hw1/M` in `[0.9087, 0.9391]`, explaining the dip below and rise above `1.692021` via `B_0` leakage).
- **Non-diagonal $E_k$ LP excess (`w3`):** `Theta(d*(3/7)^d)` (`E3_exc/(d*(3/7)^d)` drifts `1.0665 -> 0.9976` for $d=4..8$), still decaying exponentially to $0$.
- **Quadratic-Bohr signal on product-lifted records (`w2` + lead exact):** `d6_1109` (`x_4^2 + 4x_4 mod 7` bias `0.697101`, `coord4_hist = [43,167,195,96,267,21,320]`); `d7_3670` (`2x_4 x_5 + 6x_4 + 3x_5 mod 7` bias `0.789067`, `3668/3670 = 99.95%` in 3 shells); `d7_3686` (`2x_5 x_6 + 6x_5 + 2x_6 mod 7` bias `0.770377`, `3626/3686 = 98.37%` in 3 shells). Useful construction forensics, not an upper-bound obstruction.
- **What Remains Live Beyond This Subteam:** Only an approach that couples physical positivity $x \ge 0$ with $2^d$-clique packing $y = \mathbf{1}_{\{0,1\}^d} * x \le 1$ (e.g., Target (a) optimal-face Booleanity $\Phi_d < 1$ via non-degree-2 / $\ge$ 3-point moments, or Target (b) asymmetric Vrana dual corner) avoids every kill recorded here.
