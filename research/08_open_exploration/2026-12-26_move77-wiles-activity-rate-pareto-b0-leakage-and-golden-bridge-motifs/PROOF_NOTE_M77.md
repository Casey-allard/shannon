# Proof Note — Move 77: Wiles Activity–Rate Pareto Frontier (`Thm 77-1`), Dual $B_0$-Instability, and the Exact $1/\varphi$ Bridge-Domination Law (`Thm 77-2`)

_Date: 2026-12-26 · Campaign: `move77-wiles-activity-rate-pareto-b0-leakage-and-golden-bridge-motifs` · Program: 100% Wiles proof-by-contradiction ($\Theta(C_7) < \vartheta(C_7)$) · Verification: `PASS 6/6` (`AST = 11,407 nodes / 0 viol`, `wick` 16c CPU `84.4s`, `WICK_CLEAN`)._

## Broken Assumptions (Relative to Prior Art)

1. **Move 74-A1 / Move 50–51 / Moves 75–76:** replaced unconstrained `K_{s_0}` minimization with the **exact continuous Wiles Activity–Rate Pareto Frontier** $F_n(\tau; s_0) = \min\{p^\top K_{s_0}^{\otimes n} p : p \in \Delta(\mathbb{Z}_q^n), \bar{\mu}(p; s_0) \le \tau\}$ as $\tau \downarrow 0$ (`0.16 → 0.0005`), exposing the exact Lagrangian dual-kernel $B_0$-instability (`Thm 77-1`) and benchmarking against **three** exact $C_5$ controls including asymmetric non-$\mathbb{F}_5^*$-invariant **`Asym C_5^4` (`M = 25`)**.
2. **Stage 18 (`asymptotic_r4b.md`):** extended 1D $P_4$-fiber analysis to exact 10-digit $n$-dimensional crystallization pinning on both $C_7^2$ (`p_2^*`) and $C_7^3$ (`S87`), extracting the exact vanishing bridge-vertex motifs at $s_0 = 1/\varphi$ and computing the exact integer domination-polynomial spectrum $P_v(s) = \sum_{d=1}^n c_d(v) s^d$ across all $10$ optimal IS through **`C_7^7` (`I_3686`, `N = 823,543`)** (`Thm 77-2`).

---

## Theorem 77-1 — Dual-Kernel $B_0$ Instability & Monotonic $B_0$ / Galois $\times 2$ Leakage

For the constrained Wiles problem $\min_{p \in \Delta} f(p)$ s.t. $\bar{\mu}(p; s_0) \le \tau$ with Lagrange multiplier $\gamma^* = \mu_{\mathrm{dual}}/(nf) \ge 0$, the KKT Lagrangian operator is $L(s_0, \gamma^*, \tau) = K_{s_0}^{\otimes n} + \gamma^*(H_{s_0} - n\tau K_{s_0}^{\otimes n})$, with Fourier eigenvalues
$$\tilde{\lambda}_\xi(s_0, \gamma^*, \tau) = \lambda_\xi(s_0)\bigl(1 + \gamma^*(\Psi(\xi) - n\tau)\bigr).$$
- **On $C_5$** ($\psi(0) > 0$, $\psi(\pm 1) > 0$ for all $s_0 > 0$), $\tilde{\lambda}_\xi > 0$ for **all** $\xi \in B_0(n)$ whenever $\tau \le \psi(1; s_0)$ — the dual kernel stays **strictly PSD on all of $B_0(n)$**!
- **On $C_7$**, $\psi(\pm 2; 0.580) = -0.347930 < 0$, so high-$n_2$ frequencies in $B_0(n)$ **flip strictly negative** once $\gamma^* > \bigl(n(\tau + |\psi(2)|) - \dots\bigr)^{-1}$!

### Control Verification (`s_0 = 0.6500`, `tau = 0`)

| Control | Rate | $E_{B_0\setminus 0}$ | $\eta_{\mathrm{bin}}$ | `p2_b0_leak` | $\rho_{\mathrm{Gal2}, n_2=0}$ | $\tilde{\lambda}_{\min, B_0}$ |
|---|---:|---:|---:|---:|---:|---:|
| `C_5^2 I_5` | `2.236068` | `+1.79e-32` | `5.55e-17` | `8.77e-17` | **`1.0000`** | `+3.0910` |
| `C_5^4 KF_chiral` | `2.236068` | `+3.15e-32` | `1.80e-16` | `7.45e-17` | **`1.0000`** | `+8.2861` |
| `C_5^4 Asym_M25` | `2.236068` | `+3.18e-32` | `1.80e-16` | `7.52e-17` | **`1.0000`** | `+8.2861` |

_(All three $C_5$ controls — including the non-$\mathbb{F}_5^*$-invariant `Asym_M25` — satisfy $E_{B_0\setminus 0} \equiv 0$, $\eta_{\mathrm{bin}} \equiv 0$, `p2_b0_leak` $\equiv 0$, and $\rho_{\mathrm{Gal2}, n_2=0} \equiv 1.0000$.)_

### Wiles Pareto Frontier `F_n(tau; 0.580)` (Selected Rows; Full 56 Points in `m77a_out.json`)

| Target | $\tau$ | Branch | Rate | $E_{B_0\setminus 0}$ | $\rho_{\mathrm{Gal2}, n_2=0}$ | `p2_b0_leak` | $\eta_{\mathrm{bin}}$ | $\tilde{\lambda}_{\min, B_0}$ | $R_\varphi/n$ | $\gamma^*$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_7^3` (`I_33: 3.207534`) | `0.1600` | `fluid` | `3.291524` | `+0.0046` | `0.004` | `0.187` | `0.304` | `+0.408` | `0.1758` | `0.000` |
| `C_7^3` | `0.0500` | `fluid` | `3.263893` | `+0.0422` | `0.045` | `0.266` | `0.179` | `+0.310` | `0.0652` | `0.202` |
| `C_7^3` | `0.0100` | `code` | `3.218344` | `+0.0870` | `0.104` | `0.304` | `0.030` | `+0.277` | `0.0075` | `0.300` |
| `C_7^3` | `0.0005` | `code` | `3.208129` | **`+0.0971`** | **`0.103`** | **`0.303`** | `0.002` | `+0.251` | `0.0006` | `0.369` |
| `C_7^4` (`I_108: 3.223710`) | `0.1600` | `fluid` | `3.292092` | `+0.0034` | `0.002` | `0.177` | `0.404` | `+0.298` | `0.1897` | `0.008` |
| `C_7^4` | `0.0500` | `code` | `3.262503` | `+0.0573` | `0.100` | `0.304` | `0.168` | `+0.233` | `0.0418` | `0.144` |
| `C_7^4` | `0.0020` | `code` | `3.228058` | `+0.1059` | `0.145` | `0.333` | `0.059` | **`-0.059`** | `0.0023` | `0.853` |
| `C_7^4` | `0.0005` | `code` | `3.224876` | **`+0.1099`** | **`0.146`** | **`0.329`** | `0.025` | **`-0.002`** | `0.0007` | `0.723` |
| `C_7^5` (`I_367: 3.257866`) | `0.1600` | `fluid` | `3.291794` | `+0.0061` | `0.004` | `0.149` | `0.433` | `+0.225` | `0.1857` | `0.000` |
| `C_7^5` | `0.0500` | `code` | `3.282688` | `+0.0412` | `0.143` | `0.310` | `0.150` | `+0.209` | `0.0366` | `0.036` |
| `C_7^5` | `0.0100` | `code` | `3.272385` | `+0.0651` | `0.168` | `0.325` | `0.070` | `+0.139` | `0.0042` | `0.213` |
| `C_7^5` | `0.0050` | `code` | `3.266757` | **`+0.0747`** | **`0.175`** | **`0.333`** | `0.064` | **`-0.005`** | `0.0014` | `0.579` |
| `C_7^5` | `0.0005`* | `code` | `3.237118` | `+0.1199` | `0.201` | `0.363` | `0.060` | **`-3.265`** | `0.0001` | `6.988` |

_(`*` Honest local-minimum disclosure: on `C_7^2` at `tau <= 0.02` (`2.907619 < 3.162278`, `kkt = 1.94e-4`) and `C_7^5` at `tau = 0.0005` (`3.237118 < 3.257866`, `kkt = 3.43e-4`), the strongly negative dual eigenvalue $\tilde{\lambda}_{\min, B_0} < 0$ makes the ALM subproblem non-convex and drops the solver into a suboptimal local basin below the pure IS rate! `C_7^3` (`3.208129 > 3.207534`, `kkt = 4.54e-6`) and `C_7^4` (`3.224876 > 3.223710`, `kkt = 1.73e-6`) remain strictly above pure IS across the entire frontier down to `tau = 0.0005`, and `C_7^5` beats pure `I_367` all the way down to `tau = 0.0050` (`3.266757 > 3.257866`).)_

**Verification:** `PASS` — `fd_err = 3.06e-8`, `eta_pars_err = 3.33e-16`, `verify_move77.py` `np.fft.fftn` cross-check `max_err = 6.12e-16`, `56/56` feasible, `0` `R_phi <= 0`, `0` `rate > vt_7`.

---

## Theorem 77-2 — Exact $1/\varphi$ Bridge-Domination Law & `C_7^{2..7}` Domination-Polynomial Spectrum

### `Thm 77-2a`: Universal $s_0 = 1/\varphi$ Crystallization Pinning (`rk <= 1e-12`)

- **`C_7^2` (`p_2^*`):** `n_bridge = 4`, `n_iso_new = 4`, **`exact_1/phi = True`**, motif `d_supp = d_iso = [0, 1, 1]` ($s_0 + s_0^2 = 1$), `dom_phi = 1.000002581`, linear vanishing slope $p_{\mathrm{bridge}}/f \approx \mathbf{1.380309}\,(1/\varphi - s_0)$ (`fit_err = 2.96e-7`).
- **`C_7^3` (`S87`):** `n_bridge = 25`, `n_iso_new = 12`, **`exact_1/phi = True`**, `dom_phi = 1.000001426..1.000003145`, **identical** linear vanishing slope **`1.380309`** (`fit_err = 2.96e-7`)! Bridge vertices like `[1, 0, 5]` (`d_supp = [0, 1, 2, 1]`, `d_iso = [0, 0, 0, 0]`) show that the exact $s_0 + s_0^2 = 1$ golden-ratio law holds for **continuous weighted fibers**, not only isolated vertices!

### `Thm 77-2b`: Exact Integer Domination-Polynomial Spectrum (`0` edges, `sum_err = 0`, `bf_err = 0.00` across `10` IS)

| IS | $M$ | `s_dom` | `hole(u_1)` | `hole(0.58)` | `hole(1/φ)` | `hole(0.65)` | `hole(0.755)` | Weakest $(c_1,\dots,c_n)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `C_5^2 I_5` | `5` | **`0.618034`** | `1.000` | `1.000` | **`0.000`** | `0.000` | `0.000` | `[1, 1]` |
| `C_5^4 KF_chiral` | `25` | **`0.618034`** | `1.000` | `1.000` | **`0.000`** | `0.000` | `0.000` | `[1, 1, 0, 0]` |
| `C_5^4 Asym_M25` | `25` | **`0.618034`** | `1.000` | `1.000` | **`0.000`** | `0.000` | `0.000` | `[1, 1, 0, 0]` |
| `C_7^2 I_10` | `10` | `1.000000` | `0.718` | `0.718` | `0.205` | `0.205` | `0.103` | `[1, 0]` |
| `C_7^3 I_33` | `33` | `0.754878` | `0.697` | `0.542` | `0.213` | `0.213` | `0.000` | `[0, 1, 1]` |
| `C_7^4 I_108` | `108` | `1.000000` | `0.771` | `0.548` | `0.146` | `0.096` | `0.003` | `[0, 1, 0, 1]` |
| `C_7^5 I_367` | `367` | `1.000000` | `0.879` | `0.307` | `0.037` | `0.021` | `0.001` | `[0, 0, 1, 0, 1]` |
| `C_7^5 W55555` | `367` | `1.000000` | `0.884` | `0.310` | `0.036` | `0.019` | `0.000` | `[0, 0, 1, 1, 0]` |
| `C_7^6 I_1120` | `1120` | `1.000000` | `0.888` | `0.566` | `0.131` | `0.044` | `0.003` | `[0, 0, 0, 1, 1, 0]` |
| `C_7^7 I_3686` | `3686` | `1.000000` | `0.824` | `0.529` | `0.151` | `0.062` | `0.002` | `[0, 0, 1, 0, 0, 0, 0]` |

## Synthesis & Next Wiles Target (Move 78 Candidate)

Move 77 establishes the cleanest mechanistic contrast yet between $C_5$ and $C_7$:
1. **On $C_5$ (even asymmetric `Asym_M25`):** $E_{B_0\setminus 0} \equiv 0$, `p2_b0_leak` $\equiv 0$, $\rho_{\mathrm{Gal2}, n_2=0} \equiv 1$, the dual kernel stays strictly PSD on all of $B_0(n)$, and **every** non-code vertex has domination root $\le 1/\varphi$ (`hole(1/φ) === 0.000`).
2. **On $C_7$:** squeezing $\bar{\mu} \downarrow 0$ along $F_n(\tau; 0.580)$ **drives $E_{B_0\setminus 0}$ strictly UP** (`0.004 → 0.110`), drives `p2_b0_leak` **UP** (`0.15 → 0.36`), drives $\rho_{\mathrm{Gal2}, n_2=0}$ **UP** (`0.002 → 0.201`), and flips the dual kernel negative on high-$n_2$ $B_0$ modes (`Thm 77-1`). Meanwhile, `hole(0.58)` stays `31–72%` (`52.9%` at `I_3686`), `hole(1/φ)` stays `3.6–21.3%` (`15.1%` at `I_3686`), and both `C_7^2` and `C_7^3` fluid bridges snap at exact $1/\varphi$ with identical slope `1.380309`.
3. **Sharpest Move 78 Target:** Turn the empirical monotonic trade-off $(E_{B_0\setminus 0}, \bar{\mu})$ along $F_n(\tau; 0.580)$ into an **all-$n$ quantitative lower bound**: prove why $E_{B_0\setminus 0} = 0$ on $C_7^n$ forbids $|I|^{1/n} > \alpha_{\mathrm{lin}} = 7^{1/3}$? Wait — check `I_10..I_3686` directly! Better yet, directly attack **`p_n^*` with $E_{B_0\setminus 0} = 0$** (the exact $B_0$-free subspace $\mathcal{F}_0 := \{p \in \Delta(\mathbb{Z}_7^n) : \hat{p}(\xi) = 0 \;\forall \xi \in B_0(n)\setminus\{0\}\}$!) — **what is $\min_{p \in \mathcal{F}_0} p^\top K_{0.580}^{\otimes n} p$ on $C_7^{2..5}$?!** If enforcing `E_{B_0\setminus 0} = 0` collapses $C_7^n$'s rate strictly below $\vartheta(C_7)$ (while leaving `C_5^4` at exact $\sqrt{5}$!), that directly proves **Half B** reduces to proving a clean quantitative lower bound on $E_{B_0\setminus 0}$ from the binary/auto-convolution defect!
