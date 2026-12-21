# p3_w08 — Nonlinear Rényi-$\alpha$ ($\alpha \ne 2$) Separation & Bohr Bias on $P_d(\vartheta - \varepsilon)$

- **Pod:** `pod3_globald`
- **Status:** `killed` (no surviving certified all-$7^d$-coordinate Species 1 margin beating $(3/7)^d$ asymptotically; `is_candidate: false`, `gate_passed: false`)
- **Closest Closed Buckets:** Buckets **17** (codim-1 Bohr $\vartheta_{\text{bias}}$), **20** ($\ell_\infty$ `max x_0` saturation), **21** (pure $g$-Parseval water-filling), **25** (degree-2 RLT-2 wall).

## What Was Tested

For $G_d = C_7^{\boxtimes d}$ on $\mathbb{Z}_7^d$, $y = \mathbf{1}_{\{0,1\}^d} * x$, and $\alpha \in \{0.5, 1.5, 2, 3, 4, \infty\}$, we evaluated:
- Normalized Rényi-$\alpha$ Booleanity functionals $\Phi_d^{(\alpha)}(x) = \|x\|_\alpha^\alpha / \|x\|_1$, $\Psi_d^{(\alpha)}(x) = \|y\|_\alpha^\alpha / \|y\|_1$, Rényi excess entropies $\Delta H_\alpha(x), \Delta H_\alpha(y) \ge 0$, and the clique-overlap ratio $R_\alpha(x) = 2^d \|x\|_\alpha^\alpha / \|y\|_\alpha^\alpha$ (proved $\le 1$ for $\alpha > 1$, $\ge 1$ for $0 < \alpha < 1$, equality iff $\operatorname{supp}(x)$ is an independent set).
- Exact $H_0 = \mathbb{Z}_2^d \rtimes S_d$ (`35, 56, 84, 120` orbit vars for $d=4..7$) and $H_1 = \mathbb{Z}_2^{d-1} \rtimes S_{d-1}$ (`140, 245, 392, 588` vars) symmetry reductions covering **all $7^d$ coordinates and all $7^d$ cliques exactly** via generating-function orbit matrices (Plancherel-verified to `<1e-10` relative error).
- Bucket 20 ($\ell_\infty = \max x_0$) jointly with simultaneous $d$-mode and single-mode `b=1` Bohr bias on $P_d(\rho)$ for $\rho \in \{\vartheta, 3.30, 3.28, 3.26\}$ and $d = 1..7$.
- Bucket 21 pure $L^2$ $g$-Parseval water-filling vs. Rényi-$\alpha$ ($\alpha \in \{3, 4, \infty\}$) Hausdorff–Young + $g$-Parseval water-filling, and the exact budget share consumed by a `b=1` Bohr mode.
- Exact verification and Fourier/Rényi profiling of `C5_d2_M5`, `C5_d4_nonlinear_keyed_flat_M25`, and all 5 staged `C_7` record codes (`M = 108, 367, 1109, 3670, 3686`).
- Non-symmetric Frank–Wolfe local extrema on full $P_2(\vartheta)$ and $P_3(\vartheta)$ for $\alpha \in \{0.5, 1.5, 2, 3, 4\}$.

## What Is Proved / Exact (Computer-Assisted or Written Proof)

1. **All 7 codes verified exact (`max_clique_sum = 1`, `lovasz_lhs_over_rhs <= 1`):** every independent set achieves $\Phi_d^{(\alpha)} = \Psi_d^{(\alpha)} = R_\alpha = 1$ for all $\alpha \in \{0.5, 1.5, 2, 3, 4\}$ and $x_\infty = y_\infty = 1$.
2. **`C_5^4` nonlinear keyed-flat Bohr check (`c5_nonlinear_keyed_flat_4d`):** `max_b1_bias = 1.0` (`b=1` share `46.67%`, `b=2`: `40.00%`, `b=3`: `13.33%`), while all axis `b=1` modes vanish (`0.0`). Reason: the quadratic shift $u \mapsto u^2 \pmod 5$ acts only on block 2, leaving block 1 on the $\mathbb{F}_5$ line $\{(u, 2u)\}$, so modes `(k, 2k, 0, 0)` ($k=1..4$) retain $|\hat{x}|/M = 1.0$.
3. **Bucket 20 ($\ell_\infty$) stays saturated even with Bohr bias:**
   - Unbiased: `max_x0 = 1.000000` on $P_d(\vartheta)$ for all $d = 3..7$, and on $P_d(\rho)$ ($\rho \in \{3.30, 3.28, 3.26\}$) for all $d = 2..7$. Explicit smooth `x_0 = 1` witnesses verified (`y_linf = 1.0`, `lov_check <= 0.97`, `sum_err_rel <= 5e-13`).
   - With simultaneous $d$-mode Bohr bias $\gamma = 0.30$ (`H_0`): `max_x0 = 1.000000` at $\rho = 3.30$ ($d=5..7$), $\rho = 3.28$ ($d=3..7$), $\rho = 3.26$ ($d=2..7$).
   - With single-mode `b=1` Bohr bias (`H_1`): `max_x0 = 1.000000` at $(\rho=3.30, \gamma=0.65)$ for $d=5..7$, at $(\rho=3.26, \gamma=0.65)$ for $d=3..7$, and at $(\rho=3.26, \gamma=0.75)$ for $d=6,7$ — strictly stronger bias than all 5 staged record codes (`max_b1_bias` in `[0.4537, 0.7113]`).
4. **Exact 1-D Bohr-bias ceiling on $P_d(\vartheta)$ (and finite-$d^*$ collapse on $\rho < \vartheta$):**
   - For $\rho = \vartheta$, `max_gamma_single_b1 = u_1 = 1/(2 cos(pi/7)) = 0.5549581321` for all $d \ge 4$ (2-line proof from 1-D marginal nonnegativity $1 - 2\gamma\cos(\pi/7) \ge 0$ with $\hat{m}(1)=\hat{m}(2)=0$).
   - For any $\rho < \vartheta$, the 1-D Lovász slack grows as $(7/\vartheta)((\vartheta/\rho)^d - 1)$ and `max_gamma_single_b1` reaches `1.0` at or before single-slice saturation $d^* = \log(\vartheta)/\log(\vartheta/\rho)$: `d* = 224.6` ($\rho=3.30$), `105.0` ($\rho=3.28$), `68.4` ($\rho=3.26$), `67.0` ($\rho=3.25884$). Thus `1 - max_gamma_single_b1` is **not** an asymptotic Species 1 margin and is rejected as a Bucket 17 codim-1 duplicate.
5. **Bucket 21 & Rényi-$\alpha$ Hausdorff–Young water-filling killed (with and without Bohr bias):**
   - Pure $L^2$ $g$-Parseval water-filling matches Bucket 21 at $d=3$ (`8.385668` vs `8.3857`) and diverges: `25.64 (d=4), 77.50 (d=5), 244.57 (d=6), 709.46 (d=7)`.
   - Rényi-$\alpha$ Hausdorff–Young water-filling ($\alpha \in \{3, 4, \infty\}$) is strictly worse at every $d=1..7$: at $d=4$ (`694.72, 19841.64, 30.36`); at $d=7$ (`541840.97, 4.31e8, 839.78`).
   - A single `b=1` pair $\pm 3e_1$ at $\gamma = 0.70$ consumes a vanishing share of $B_d$: `88.29% (d=1) -> 20.34% (d=4) -> 10.68% (d=7)`, scaling as $O((2\vartheta/7)^d) = O(0.9479^d) \to 0$.

## What Is Only Numerical (Local Extrema, Not Global Bounds)

- Non-symmetric Frank–Wolfe points on $P_2(\vartheta)$ and $P_3(\vartheta)$ (lower bounds on $\max \Phi_d^{(\alpha)}$ for $\alpha > 1$, upper bounds on $\min \Phi_d^{(0.5)}$):
  - `d=2`: $\alpha=0.5$ `(Phi=1.6617, Psi=1.0539, R=1.5767)`, $\alpha=1.5$ `(0.6249, 0.9522, 0.6563)`, $\alpha=2.0$ `(0.4328, 0.9089, 0.4761)`, $\alpha=3.0$ `(0.1886, 0.8329, 0.2264)`, $\alpha=4.0$ `(0.0944, 0.7688, 0.1228)`.
  - `d=3`: $\alpha=0.5$ `(Phi=1.9768, Psi=1.0806, R=1.8294)`, $\alpha=1.5$ `(0.5767, 0.9305, 0.6197)`, $\alpha=2.0$ `(0.3498, 0.8744, 0.4001)`, $\alpha=3.0$ `(0.1675, 0.7867, 0.2129)`, $\alpha=4.0$ `(0.0968, 0.7228, 0.1339)`.
  - Notably, $\Phi_d^{(4)}$ rises slightly from `0.0944 (d=2)` to `0.0968 (d=3)` as $x_\infty$ jumps `0.6916 -> 0.8072`, warning that high-$\alpha$ vertex norms track sparse spikes.
- `C_7` staged record code Fourier diagnostics (`max_b1_bias`, `b_parseval_fracs`, `fourier_renyi_per_dim`). Note `max_b1_bias` stays high (`0.454–0.711`) while `b=1` Parseval share drops `63.72% (d=4) -> 24.19% (d=7, M=3686)` and `19.67% (d=7, M=3670)`.

## What Was Killed

- **Joint Bohr-bias + $\ell_\infty$ (`max x_0 < 1`):** killed for $d=6,7$ at $\rho=3.26, \gamma=0.75$ (and $d=5..7$ at $\rho=3.30, \gamma=0.65$).
- **Rényi-$\alpha$ Hausdorff–Young + $g$-Parseval water-filling ($\alpha \in \{3, 4, \infty\}$), with or without Bohr bias:** killed (exponentially worse than Bucket 21; Bohr mode uses only $O(0.9479^d)$ of $B_d$).
- **Single-mode Bohr-bias margin `1 - max_gamma_single_b1` on $P_d(\vartheta - \varepsilon)$:** explicitly rejected as a Species 1 candidate because it collapses to `0` at finite $d^* = \log(\vartheta)/\log(\vartheta/\rho)$ (Bucket 17 codim-1 restriction), even though it numerically beats $(3/7)^d$ at $d=5,6,7$.

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w08/script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w08/probe_renyi_extra.py
```

Outputs: `output.json` (`88.4s`, exit 0, zero warnings), `extra_diagnostics.json` (`<2s`, exit 0, zero warnings).
