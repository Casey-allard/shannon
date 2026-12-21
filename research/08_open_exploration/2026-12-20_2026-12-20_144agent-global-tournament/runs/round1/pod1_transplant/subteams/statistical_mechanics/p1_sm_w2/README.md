# `p1_sm_w2` — Global Pirogov–Sinai Contour / Peierls Defect-Energy Audit on $\mathbb{Z}_7^d$

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`).  
**Files:** [script.py](script.py), [output.json](output.json), [submission.json](submission.json).  
**Runtime:** `58.70s` under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`, exit `0`, zero warnings.

## Summary

We formulated a global all-$d$-coordinate Pirogov–Sinai / Peierls defect-energy framework on $\mathbb{Z}_7^d$ (comparing dense packings against $r$-consecutive-coset Bohr ground states, $r=3$ on $\mathbb{Z}_7^d$ and $r=2$ on $\mathbb{Z}_5^d$, and against disordered-flat random greedy-MIS nulls), explicitly breaking **Bucket 19** ($2^d$-cube hole counting decaying as $(2\vartheta/7)^d = 0.947905^d \to 0$) and **Bucket 27** ($O(1)$-vertex conditioning surviving at $1 - (k-1)(3/7)^d$).

The global Pirogov–Sinai / Peierls upper-bound route for $\Theta(C_7) < \vartheta(C_7)$ is **killed** by three exact obstructions, while empirical measurements on the staged records confirm strong Bohr ordering relative to random greedy-MIS nulls (reconnecting directly to **Bucket 18**).

## What Is Proved / Verified Exactly

1. **Neutral-Flip Peierls Instability (breaks naive Pirogov–Sinai around $I_0 = \{0,2,4\}^d$):**
   - For every $v \in \mathbb{Z}_7^d$, $|N[v] \cap I_0| = 2^{m_2(v)}$ where $m_2(v) = |\{j : v_j \in \{1,3\}\}|$ (exhaustively verified for $C_5$ and $C_7$, $d = 1..4$).
   - Vertices in $\{0,2,4,5,6\}^d \setminus \{0,2,4\}^d$ ($m_2 = 0$) are **zero-energy ($\Delta E = 0$) single-vertex flips** of relative Boltzmann weight $\lambda^{1-1} = 1$. Their count is $N_0(d) = 5^d - 3^d = ((5/3)^d - 1)|I_0|$ (`0.667×` at $d=1$ to `34.722×` at $d=7$), so the single-site Kotecký–Preiss activity sum diverges exponentially at **every** fugacity $\lambda \in (0,\infty)$.
   - The same instability holds on $C_5^d$ ($I_0 = \{0,2\}^d$): $N_0(d) = 4^d - 2^d = (2^d - 1)|I_0|$ (`1.0×` at $d=1$ to `31.0×` at $d=5$).
2. **Sanov Hamming-Ball Critical Defect Threshold $\delta_c$:**
   - The ambient volume base of the defect ball around an $r$-coset box, $V(\delta) = q \exp(-D_{\mathrm{KL}}(\delta \,\|\, (q-r)/q))$, crosses:
     - $\Theta_{\text{LB}} = 3.2588408$ at $\delta_c = 0.015126$,
     - $\vartheta(C_7) = 3.3176672$ at $\delta_c = 0.019251$,
     - $3.5$ at $\delta_c = 0.032901$,
     - $\sqrt{5} = 2.2360680$ on $C_5$ at $\delta_c = 0.021271$.
   - Every staged record sits **6.3×–15.3× above** $\delta_c(\vartheta)$ (and both $C_5^4$ controls sit **11.8×–14.1× above** $\delta_c(\sqrt{5})$), yielding trivial volume bounds `4.498–5.991 >> 3.318`.
3. **Exact Lovász Tensor-Power Pseudo-Moment $M_d^* = \vartheta^d (X_1^*)^{\otimes d}$ & Pigeonhole Tautology Audit:**
   - `CLARABEL` confirms $X_1^*(C_7)$ is Fourier-supported exclusively on $\{0, 3, 4\}$ (`max_supp_err = 2.48e-9`) with nonzero weight $r = 1/(2\cos(\pi/7)) = 0.554958132087$, giving exact $M_d^*$ 3-coset variance $2|\widehat{1_{\{0,1,2\}}}(1)|^2 r^{\mathrm{wt}(\chi)}$ (`0.114365` at $\mathrm{wt}=1$, std `0.338179`) on $\{0,3,4\}^d \setminus \{0\}$ and exact `0.0` outside $\{0,3,4\}^d$.
   - The exact pigeonhole box-defect floor $1 - 3^d/|I| \ge 1 - (3/\vartheta)^d$ (`0.3314, 0.3954, 0.4533, 0.5057` at $d=4..7$) strictly exceeds $(3/7)^d$, **but is a non-separating tautology** satisfied identically by disordered-flat sets and $M_d^*$ (we deliberately did **not** submit it to `verify_candidate.py`).
   - High-fugacity ordered-vs-disordered density comparison: $(3/7)^d = 0.428571^d \gg 3^{-d} = 0.333333^d$, showing why a pure low-density disordered gas loses to the 3-coset ordered phase while the gap to $\vartheta(C_7)^d$ (`0.473952^d`) is occupied by proliferating low-energy sliding/neutral contours.

## Empirical Measurements (Numerical Only — NOT Certified All-$7^d$ Bounds)

All codes passed exact Lee-$L_\infty$ independence and uniqueness verification (`indep_verified: true`).

| Code | $d$ | $M$ | $\delta = \bar{k}/d$ | $V(\delta)$ | Core $p_0(k=0)$ | $p_0 / (r/q)^d$ | $L_\infty \le 2$ Giant | `b=0` share | $\{0,3,4\}^d$ share | Shift ov / $I_0$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_lin_4d` | 4 | 25 | 0.3000 | 4.1606 | 0.16000 | 6.25× | 1.0000 | 0.0000 | 0.0000 | 1/16 (4.0%) |
| `C5_keyed_flat_4d` | 4 | 25 | 0.2500 | 3.8839 | 0.24000 | 9.38× | 1.0000 | 0.0000 | 0.0000 | 1/16 (4.0%) |
| `C5_rand_mis_4d` | 4 | 18 | 0.2500 | 3.8839 | 0.38889 | 15.19× | 1.0000 | 0.0497 | 0.1050 | 3/16 (16.7%) |
| `C7_d1_3` | 1 | 3 | 0.0000 | 3.0000 | 1.00000 | 2.33× | 0.0000 | 0.1585 | 0.8415 | 3/3 (100%) |
| `C7_d2_10` | 2 | 10 | 0.1000 | 4.2736 | 0.80000 | 4.36× | 1.0000 | 0.0848 | 0.1231 | 4/9 (40.0%) |
| `C7_d3_33` | 3 | 33 | 0.1717 | 4.9859 | 0.54546 | 6.93× | 1.0000 | 0.0738 | 0.0712 | 6/27 (18.2%) |
| `C7_gs_d4_81` | 4 | 81 | 0.0000 | 3.0000 | 1.00000 | 29.64× | 0.0000 | 0.0403 | 0.6730 | 81/81 (100%) |
| `C7_slab_d4_99` | 4 | 99 | 0.1288 | 4.5710 | 0.54546 | 16.17× | 1.0000 | 0.0452 | 0.1093 | 18/81 (18.2%) |
| `C7_d4_108` | 4 | 108 | 0.1319 | 4.6027 | 0.59259 | 17.57× | 1.0000 | 0.0725 | 0.0078 | 7/81 (6.5%) |
| `C7_d5_367` | 5 | 367 | 0.1264 | 4.5473 | 0.47411 | 32.79× | 1.0000 | 0.0606 | 0.0124 | 12/243 (3.3%) |
| `C7_d6_1109` | 6 | 1109 | 0.2952 | 5.9908 | 0.12444 | 20.08× | 1.0000 | 0.0444 | 0.0145 | 28/729 (2.5%) |
| `C7_d7_3670` | 7 | 3670 | 0.1216 | 4.4983 | 0.38828 | 146.21× | 1.0000 | 0.0175 | 0.0057 | 48/2187 (1.3%) |
| `C7_d7_3686` | 7 | 3686 | 0.2108 | 5.3352 | 0.22328 | 84.08× | 1.0000 | 0.0205 | 0.0052 | 48/2187 (1.3%) |
| `C7_rand_mis_d4` | 4 | 79 | 0.3703 | 6.4509 | 0.16456 | 4.88× | 1.0000 | 0.1292 | 0.0343 | 9/81 (11.4%) |
| `C7_rand_mis_d5` | 5 | 242 | 0.4380 | 6.7535 | 0.06198 | 4.29× | 1.0000 | 0.1120 | 0.0175 | 16/243 (6.6%) |
| `C7_rand_mis_d6` | 6 | 706 | 0.4795 | 6.8816 | 0.01558 | 2.51× | 1.0000 | 0.0896 | 0.0063 | 16/729 (2.3%) |

Key empirical takeaways:
- **Sharp Bohr-vs-canonical-ground-state split:** In raw coordinates (exact FFT over all $7^d$ shifts), staged records have almost **zero** overlap with $I_0 + t$ (`1.3%–6.5%`, even below random greedy-MIS at $d=4,5$). In $\mathrm{GL}_d(\mathbb{F}_7)$-aligned Bohr coordinates, staged records beat random greedy-MIS sharply in defect energy (`0.122–0.295` vs `0.370–0.480`), KL divergence (`0.329–0.844` vs `0.036–0.170` bits), and core fraction (`17.6×–146.2×` vs `2.5×–4.9×` above $(3/7)^d$).
- **Near-Bernoulli excitation factorization:** `core_over_bern_ratio` $= p_0 / (1-\delta)^d$ lies in `[0.932, 1.171]` across all 5 staged records.
- **Universal defect-contour percolation:** Under tile-touching adjacency ($L_\infty \le 2$), $D = \{k(x) \ge 1\}$ forms **one single giant contour (`100.0%`)** on every non-pure-ground-state code tested (`C7_d2_10` through `C7_d7_3686`, all random nulls, and both `C5^4` controls). Under $L_1 \le 2$, the giant contour fractures (`giant_frac = 0.002–0.045` on $d=4..7$).
- **Dual-support mismatch vs. $M_d^*$:** Real staged records place `98.5%–99.5%` of their non-DC Parseval energy **outside** the Lovász dual support $\{0,3,4\}^d$, while reproducing the known `b=0` Parseval drop (`7.25% -> 1.75%–2.05%`).

## What Was Killed

- **Global Pirogov–Sinai / Peierls contour upper bound on $\mathbb{Z}_7^d$:** Killed by exponential zero-energy neutral flips ($5^d - 3^d$), defect rates `6.3×–15.3×` above $\delta_c(\vartheta) = 0.019251$, universal `100%` $L_\infty \le 2$ contour percolation, and inability to rule out flat-spectrum codes (Bucket 18) or $M_d^*$ without a non-trivial inverse theorem.
