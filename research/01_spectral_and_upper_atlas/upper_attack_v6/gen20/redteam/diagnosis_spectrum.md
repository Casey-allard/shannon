# Generation 20 Phase A — Red-Team Surgical Diagnosis (Track Spectrum, `#329`)

**Independent Audit Script:** [`audit_gen20_spectrum_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/redteam/audit_gen20_spectrum_a.py) (**`16.99s`**, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero imports from `spectrum`/`oracle`).

---

## 1. Verdict Summary
- **`Thm S62` (LANDMARK TIER 2 — Exact $\delta = 0.000000$ Zero-Clipping `Las_2^+(C_7^{\boxtimes n})` High-Weight Closure):** **100% PASS (ZERO SOUNDNESS BUGS!).**
  - Independently verified all 64 multilinear corners of `P_{clean, m}` (`min(y_4^prod) = +0.020024`, `min(P_clean) = +0.001301 > 0`, `C_dom^* = 22.029111`).
  - **Critical Unmasked Baseline Check:** Directly computed the exact Schur complement of unmasked `P_clean(a) + (c/(1-beta))*(1-a_u)(1-a_v)*T_a` across ALL 9 non-zero $\chi$-orbits of $C_7^{\boxtimes 2}$, confirming `min_eig / (P_un * c) = +0.443750` ($\beta = 0.20$) and **`+0.520923`** ($\beta = 0.001$, converging cleanly to $1 - a_{\max} = 0.521106$ as $\beta \to 0$ with ZERO hidden uncounted residual!).
  - Independently solved 20-orbit $D_1^{(7)}$ and 40-orbit joint $(H_1, D_H)$ via exact $2p \times 2p$ real-block complex LMIs + strict shifts, and independently audited **ALL `778 / 778` true complex SVD remainder terms** (`<= 0.971073 < 1.000000`, exact Cramér/Sanov rate **`eta_hw = 0.010231`**).
  - **Direct FULL $C_7^{\boxtimes 3}$ Stress Test of `y_4^{exact, 7}`:**
    * $\beta = 0.200$: `min_y4_norm = +0.125684` (`0` clipped!), `eig(2,3,3) = +2.003e-4 > 0`, `eig(3,3,3) = +1.996e-4 > 0`.
    * $\beta = 1/3 = 0.333$ (literally $\beta_n = 1/n$ at $n = 3$!): `min_y4_norm = +0.177619` (`0` clipped!), `eig(2,3,3) = +3.406e-4 > 0`, `eig(3,3,3) = +4.331e-4 > 0`.
    * $\beta = 0.500$: `min_y4_norm = +0.255263` (`0` clipped!), while finite-$n=3$ `C_dom^* * beta^3/(1-beta)` pushes `(2,3,3)/(3,3,3)` to `-4.47e-4 / -2.27e-4` (expected because `Thm S62` uses $\beta_n = 1/n \to 0$, NOT fixed $\beta = 0.50$ at $n = 3$).
- **`Thm S63` (New Pure-Analytic Zero-Clipping All-$n$ `Las_2^+` Records):** **100% PASS.** Verified 64-corner positivity on BOTH $C_5$ (`min(P_clean) = +0.387230 > 0`) and $C_7$ (`+0.001301 > 0`), and independently reproduced true-complex ALL-$c$ records **`2.132858`** (`95.384%` of $\sqrt{5}$) and **`2.701014`** (`81.413%` of $\vartheta(C_7)$).
- **`Thm S64` (Low-Weight $y_2$-Coupling & Multi-Rank Schur Surplus):** **100% PASS.** Verified clean `Aut(C_p^{\boxtimes 2})`-reduced SDP methodology and exact `chi=(0,1)` multi-rank Schur diagnosis explaining `S19-2`.

---

## 2. Notes for Phase D (`#330`)
1. **`S20-1` (Calibration for `G20-S2`):** Because `Thm S62` operates in the $\beta_n = 1/n \to 0$ regime, finite-$d$ high-weight PSD checks on $C_7^{\boxtimes 3}$ (`n=3`) pass cleanly at $\beta \le 1/3$ (`+3.41e-4, +4.33e-4`) while larger fixed $\beta \in \{0.50, 0.70, 0.85\}$ incur finite-$n$ `C_dom^* * beta^3/(1-beta)` amplification even though zero-clipping holds for ALL $\beta \in (0, 1)$. Make sure Phase D clearly distinguishes zero-clipping (all $\beta \in (0, 1)$) from high-weight PSD ($\beta_n = 1/n$).
2. **`S20-2` (All-$n$ $C_5$ vs $C_7$ Scope):** As noted in `#331`, `Thm S58(a)'` + $\alpha(C_5^{\boxtimes 2}) = 5$ ALREADY proves $\mathrm{Las}_2^+(C_5^{\boxtimes 2m}) = 5^m$ (hence $\lim_{n\to\infty}\mathrm{Las}_2^+(C_5^{\boxtimes n})^{1/n} = \sqrt{5}$ unconditionally, since $\mathrm{Las}_2^+(C_5^{\boxtimes (2m+1)}) \ge 2 \cdot 5^m \implies (2\cdot 5^m)^{1/(2m+1)} \to \sqrt{5}$!!). Focus Phase D low-weight closure squarely on **$C_7^{\boxtimes n}$**!
