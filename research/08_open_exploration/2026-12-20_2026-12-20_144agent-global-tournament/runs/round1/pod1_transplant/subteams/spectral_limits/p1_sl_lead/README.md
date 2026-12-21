# `p1_sl_lead` — Pod 1 `spectral_limits` Subteam Synthesis & Audit

- **Pod:** `pod1_transplant` / **Subteam:** `spectral_limits`
- **Workers synthesized:** `p1_sl_w1`, `p1_sl_w2`, `p1_sl_w3` (all 3 `submission.json` files pass `SUBMISSION_TEMPLATE.json` schema with valid status vocabulary and existing declared files; none emits `manifest.json`)
- **Status:** `computer-assisted (exact arithmetic)` (`is_candidate: false`, `gate_passed: false`)
- **Viable candidates for `checks/verify_candidate.py`:** **0** (`verify_candidate.py` not invoked; no failing/placeholder candidate manifest fabricated)
- **Reproduce:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py` (< 1 s, exit 0, zero warnings)
- **Outputs:** [`script.py`](script.py), [`output.json`](output.json), [`submission.json`](submission.json), `README.md`

## 1. Closed-Bucket Attestation (Buckets 1–28)

- **Closest buckets:** `[1, 3, 4, 7, 9, 10, 12, 13, 15, 16, 19, 20]`.
- Workers explicitly broke linear assumptions of Bucket 1 (linear Brascamp–Lieb), Bucket 3 (linear 2-Laplacian/PSD), Bucket 4 (linear $\ell_p$ projections / $\|A\|_{p\to q}$), and Bucket 9 (pure Fourier Parseval) without proposing any surviving closed-bucket duplicate.
- Every concrete construction tested across `p1_sl_w1..w3` (13 total) is **killed** (Section 4 below).

## 2. Independent Cross-Check of `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §4

All exact curvature figures were recomputed independently from `math.cos(math.pi / 7.0)` in [`script.py`](script.py) and match both `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §4 and `p1_sl_w1` (max abs diff vs `p1_sl_w1`: `5.55e-17`):

| Quantity | Exact float64 | Map §4 rounded | Status |
|---|---:|---:|:---|
| $\vartheta(C_7)$ | `3.317667207394096` | `3.3176672073940954` | Match (1 ULP float64) |
| $\vartheta(\overline{C_7}) = 1 + \sec(\pi/7)$ | `2.1099162641747427` | `2.109916` | Match |
| $j_\vartheta(C_7) = \log_2 \vartheta(C_7) - \log_2 3$ | `+0.14520667721773162` | `+0.145207` | Match ($\kappa = 0.628100$) |
| $\bar j_\vartheta(\overline{C_7}) = \log_2 \vartheta(\overline{C_7}) - 1$ | `+0.07718574411871693` | `+0.077186` | Match ($\kappa = 0.371900$) |
| $j_\vartheta + \bar j_\vartheta = \log_2(7/6)$ | `0.22239242133644802` | `0.222392` | Exact |
| $\phi(C_7)=3.29 \implies \phi(\overline{C_7}) \ge$ | `2.127659574468085` | `2.12766` | Excess `+0.017743` (`+0.01774`) |
| $\phi(C_7)=3.25884 \implies \phi(\overline{C_7}) \ge$ | `2.1480035840974088` | `2.14800` | Excess `+0.038087` (`+0.03809`) |
| $\phi(C_7)=3.25884 \implies j(C_7)$ | `+0.11939602077138889` | `+0.119396` | Match (Lean LB: `+0.119396050`, $d=700$: `+0.119396355`) |
| $\phi(C_7)=3.25884 \implies \bar j_{\min}(\overline{C_7})$ | `+0.10299640056505921` | `>= +0.102996` | **Forced lower bound** (map §4 line 89 already states `>=`) |
| $\bar j_{\max}$ if $\phi(C_5)=\sqrt{5}$ | `+0.1609640474436813` | `<= +0.160964` | Match |
| $\bar j_{\max}$ unconditional ($\bar\chi_f = 7/3$) | `+0.22239242133644802` | `<= +0.222392` | Match |
| $h(1/7)$ / $H''(1/7)$ | `0.5916727785823273` / `-11.7820095005932` | — | Exact |

- **`p1_sl_w1` second-derivative sum check:** `d2F(C_7) + d2F(Cbar_7) = -7.735998 + (-4.048708) = -11.784706` vs exact `H''(1/7) = -11.782010` (relative FD error `2.29e-4`); `c_log` sum `0.523806 + 0.476451 = 1.000257`.
- **Map §4 audit note:** `p1_sl_w1` remarked that `jbar >= +0.102996` is a forced lower bound confirming an earlier `theory_audit.md` fix; current `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §4 line 89 **already** reflects that correction.

## 3. What Is Proved vs Only Numerical (Audit Findings)

- **Proved (`computer-assisted (exact arithmetic)`):**
  1. **Vrana co-homomorphism poset (`p1_sl_w1`, independently re-verified across all 42 pairs):** Exact Hasse covers `K_2 < Cbar_7 < C_5 < P_6 < C_7`, `C_7 < C_9`, `C_7 < Pet`, with `C_9` and `Pet` incomparable and zero equivalence pairs; `K_2 < Pbar_6 < Cbar_7`.
  2. **10-row exact rational proof of $\mathcal{H}_f^{\mathbb{F}}(\overline{C_7}) = 7/3$ (Bucket 16 upgrade, independently re-verified over `fractions.Fraction`):** Combining 3 `A21.2(u, v)` rows (`(0,2),(0,5),(3,5)` — valid for *every* distinct `u != v` in $k$-block Haemers rank over any field, skew field, or $\mathrm{II}_1$ factor since $r(\cap)+r(\cup) \le (r(V)-2k+s)+(r(V)-s)=2r(V)-2k$), 3 submodularity rows, and 4 monotonicity rows gives $-6\,r(V) + 8 \le -6 \implies r(V) \ge 7/3$, matching $\bar\chi_f(\overline{C_7}) = 7/3$. *(Audit flag: `p1_sl_w1/output.json` `invariants.Cbar_7.H_f_note` still says A21.2 alone gives `2.0` and attributes `>=7/3` to Bucket 16/`chi_bar_f`, lagging behind its own verified 10-row certificate in `haemers_polymatroid_LP.Cbar_7`.)*
  3. **Exact $\bar\chi_f$ closed forms on $P_\lambda$ (`p1_sl_w1`):** verified complement-splitting defect at $\lambda = 1/7$ equals $\log_2(7/6)$ exactly.
  4. **Exact continuous-torus analytic bounds (`p1_sl_w2`, independently re-verified):** Riesz $K_0$ per-dim ratio `0.5887258791045132` at $\vartheta(C_7)$; Barthe reverse-Young constants match to `1.36e-7` (solely from `w2` rounding `p=2/3` to 6 decimals) with Brunn–Minkowski limit `2`; Cube-Zador vs Talagrand $T_2$ / Otto–Villani gap is `4435.60x` at $\vartheta(C_7)$ (`7.485428e-6` vs `0.033202356`), `2461.12x` at $d=700$ lower (`3.258841`), and `500.25x` at $C_5$ (`sqrt(5)`). *(Audit note: Otto–Villani directly bounds $\mathbb{E}[d_2(x,S_1)^2]/d \le W_2^2/d \le \frac{L^2}{2\pi^2}\ln(L/M^{1/d})$ without Jensen, matching `cube_zador_rho2_per_dim`; `w2` README line 14 wrote $\mathbb{E}[d_2]^2/d$.)*
  5. **Exact $p$-Hoffman, Lumer–Bauer duality, and graphon collapse (`p1_sl_w3`, independently re-verified):** All 7 $p$-Hoffman witness checks match to `0.0`; Lumer–Bauer conjugate duality $r_{1.5} = r_{3.0}$ matches to `4.44e-16`; dense graphon $\rho_d=(3^d-1)/(7^d-1)$ and $t(K_3)$ formulas match to `0.0`.
- **Numerical only:** `p1_sl_w1` $\lambda \to 0^+$ $\frac{1}{2}\lambda\log_2(1/\lambda)$ fits (`c_log = 0.5238 / 0.4765`, `a_6*/sqrt(lam) -> 1/sqrt(6), sqrt(6)`), Petz–Rényi umbrella values (matching Bucket 26 `S_2 -> 4.3318, 2.8346`), and `p1_sl_w2` Monte Carlo `E[d_2]/tau_T2` estimates across staged records `M=108, 367, 1109, 3670, 3686`. *(Note: `w3/script.py` ran in `85.87s`, above the 60s candidate gate timeout, though it is a non-candidate diagnostic sweep.)*
- **Calibration scope:** `C_5` is tested in all three workers; `c5_nonlinear_keyed_flat_4d` is tested in `w2` (`E/M^3: 1.000 -> 0.360`, `|C-C|/N: 0.040 -> 0.168`); `W32.3` and Haemers `G_27` were not evaluated because no candidate multiplicative functional survived (and `G_27`/`W32.3` are outside continuous odd-cycle torus packings in `w2`).

## 4. Complete Kill Ledger (13 Tested Constructions — 0 Survivors)

| Worker | Construction | Exact Failure / Kill Mechanism |
|---|---|---|
| `p1_sl_w1` | Curve 1: Vrana log-convex mixture $(1-t)F_\vartheta + t F_{\bar\chi_f}$ | $t \ge 0$ stays $\ge \vartheta(C_7)$; $t < 0$ fails Gate 2 ($C_5 < \sqrt{5}$) and $C_7 \cdot \overline{C_7} < 7$ |
| `p1_sl_w1` | Curve 2: Differential asymmetric extrapolation | Killed by Vrana Prop. 4.2 complement splitting at $\lambda=0.05$ (`D = -5.24e-5 < 0` at `t_7=-0.05`) |
| `p1_sl_w1` | Curve 3: Elementwise $p$-mean corner interpolation | Fails Gate 2, $C_5^{\boxtimes 2}$ $I_5$-mass (`1.0436`–`1.0500` at `t=0.2`), and $C_7 \boxtimes \overline{C_7}$ diagonal mass |
| `p1_sl_w1` | Curve 4: Non-Shannon Rényi-$\alpha$ on $\mathrm{TH}(\overline{G})$ | Leaves uniform values at $\vartheta$ and violates Vrana `(P3)` on $\overline{K_2}$ for all $\alpha \ne 1$ |
| `p1_sl_w1` | Curve 5: Linear-in-$h(\lambda)$ matched-curvature ansatz | Differs from $F_\vartheta$ by up to `0.012752` bits (misses $\frac{1}{2}\lambda\log_2(1/\lambda)$ singularity) |
| `p1_sl_w1` | Curve 6: Crossed $(t, s)$ anti-blocking homotopy | Low-power $I_m$ masses stay $\le 1$, but no all-power `(C2)`-compatible family exists |
| `p1_sl_w2` | #1: Torus Riesz rearrangement (`K_0`, heat `G_0.5`) | Wrong inequality direction; per-dim ratio decays as `0.588726^d` (`K_0`) / `0.9886–0.9917^d` (heat) |
| `p1_sl_w2` | #2: 1D Steiner symmetrization | Caps at `M <= 3 * 3.5^{d-1}` (rate `3.5`, Bucket 1/7) |
| `p1_sl_w2` | #3: Barthe reverse-Young / lifted Prékopa–Leindler | Limits to Brunn–Minkowski `M <= 3.5^d` on `[0, L)^d` and `C_rev = 1` on $\mathbb{T}_L^d$ |
| `p1_sl_w2` | #4: Talagrand $T_2$ / Herbst + Cube-Zador | `4435.60x` too weak at $\vartheta(C_7)$; empirical `tau_T2 in [0.0020, 0.0050]` on staged `d=4..7` |
| `p1_sl_w3` | #1: Nonlinear graph $p$-Laplacian Hoffman $\Phi_p^{\mathrm{Hof}}$ | All $p \ne 2$ fail Gate 1; $p < 2$ fails Gate 3; $p > 2$ fails Gate 2 (`alpha(C_5^2)=5 > C_5^2`) and drops below Lean LB `3.258840` at $p=6$ (`3.248285`) |
| `p1_sl_w3` | #2: Lumer–Bauer $\ell_p$ numerical radius $r_p(B)$ | Real symmetric floor $r_p(B) \ge \lambda_{\max}(B)$; skew raises $r_p$; $r_p^+$ collapses to $\alpha(G)$ |
| `p1_sl_w3` | #3: Dense graphon-entropy & Kahn–Zhao / mean-field | $\rho_d = (3^d-1)/(7^d-1) \to 0$; Kahn–Zhao $\to 3.5$ (Bucket 7); mean-field $\to \alpha(G)$ |

## 5. Surviving Open Targets (Diagnostic Constraints for Round 2)

1. **Target (b) Asymmetric Vrana Curvature Window:** Any valid beating spectral point must satisfy $j(C_7) < 0.145207$ ($\kappa < 0.628100$), $\bar j(\overline{C_7}) > 0.077186$ ($\kappa > 0.371900$; forced $\ge 0.102996$ at $\Theta_{\mathrm{low}} = 3.25884$), $D(P_\lambda) \ge 0$ for all $\lambda$, and all-power Kronecker closure $C(G) \otimes C(H) \subseteq C(G \boxtimes H)$.
2. **Exact $\frac{1}{2}\lambda\log_2(1/\lambda)$ Singularity Anchor:** Any candidate curve on $P_\lambda$ must respect the exact `a_6* ~ lam^{1/2}/sqrt(6)` ($C_7$) vs `sqrt(6)*lam^{1/2}` ($\overline{C_7}$) Marton-splitting asymptote rather than a linear-in-$h(\lambda)$ ansatz.
3. **Continuous-Torus Requirement:** Any $\mathbb{T}_{3.5}^d$ bound beating $\vartheta(C_7)$ must combine *signed* cancellation with non-Gaussian, non-2-point packing rigidity.
