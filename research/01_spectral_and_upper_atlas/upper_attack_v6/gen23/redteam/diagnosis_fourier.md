# Gen 23 Phase A Surgical Audit — Track Fourier (`#400`)

**Audit Script:** [`audit_gen23_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/redteam/audit_gen23_fourier_a.py) (`6.82s`, `1T`, `prlimit --as=2147483648`, `-B -u -W error`, exit `0`, zero warnings, zero imports from `gen23/fourier/`).

## Verdict: **CORE MATHEMATICS PASS (3/3 Theorems Verified); 1 Tiny Exponent Polish (`F23-1`) for Phase D**

---

## 1. Independent Verification Summary

1. **`Thm G73(a)–(c)` (Exact Saturation Law, Subspace-Partition Union Bound $R_{\mathrm{UB}}(H_0)$, & Exact $(12, 3)$ Primal Witness) — 100% AIRTIGHT PASS:**
   - **(a)** Exact primal-dual saturation iff condition (`H \cap \mathcal{A}_w = \{0\}` + measure $\mu \in \Delta(\mathcal{Z}(H))$ canceling all edges) and covering-radius contraction ($|\mathcal{Z}(H)| = 0 \implies \vartheta < \vartheta_7^w$) hand-audited airtight.
   - **(b)** 3-line Cauchy–Schwarz vertex-partition subadditivity $\vartheta(G[\bigsqcup V_t]) \le \sum_t \vartheta(G[V_t])$ and block-coupled ceiling $R_{\mathrm{UB}}(H_0)$ (`v_3: 0.255801`, `v_4: 0.233114`, `H62_AF: 0.319751`, `H72_maxAF: 0.285102`, `C_5 G1: 0.500000`) independently verified; 1-line dim-4 union bounds `H154_hub123 <= 0.728216` & `H144_star <= 0.728216` exact.
   - **(c)** Independently reconstructed and zero-FFT verified the explicit `113`-orbit nonnegative primal Lovász measure on $\mathcal{Z}(H_{12,3}^{\mathrm{hub123}})$ (`|E| = 1,616`, `bad_z = 0 / 113`, `max|orb+1| = 4.09e-14`, `rel_sum = 2.51e-15`), unconditionally certifying $\vartheta(C_7^{\boxtimes 12}[(H_{12,3}^{\mathrm{hub123}})^\perp]) = \vartheta_7^{12}$ exact $\implies w_{\mathrm{sat}}(3) \le 12$ ($w_0^{(3)} \le 11$).

2. **`Thm G74(a)–(b)` (PFR Branch-3 $\beta_{\max}(U)$ Collapse & `(10, 4)` Heavy-Edge Census) — PASS (1 tiny exponent polish `F23-1`):**
   - Random-subspace Branch-3 constants (`|E_U| ~ 1.421857^n = 7^{0.180874 n}`, `tau_* = 0.526048`), Parseval window-halving `(0, 0.151308]` at $\beta_{\mathrm{RMS}} = \sqrt{\alpha_1} = 0.744955$, and `(10, 4)` `HeavyEdge(w>=6)` $\beta_{\max}$ elevation (`0.6354 -> 0.6497`) all verified (`verify_gen23_fourier.py` exit `0`).

3. **`Thm G75(a)–(b)` (Negative-Edge 3-Point Kernel $\tilde{\phi}_3$ & Branch-3 $U^3$ Rigidity) — PASS:**
   - Independently verified LP optimality of the closed-form 3-triple distribution on $C_7$ (`max_edge = 0.5 - alpha_1 = -0.05495813 < 0`) vs Gate `G1` $C_5$ impossibility (`+cos(2pi/5) = +0.30901699 > 0`), plus linear subspace $U^3 / |U|^4 \equiv 1.000000$.

---

## 2. Tiny Exponent Polish for Phase D (`F23-1`)
- **`gen23_fourier_report.md` L76 (`Thm G74(a)`):** The displayed bound `(7^{-\delta} \max(1, \beta_{\max}^{-1}) \vartheta_7)^n` drops the exponent `\tau` from L74's exact Jensen bound `(7^{-\delta} \max(1, \beta_{\max}^{-\tau}) \vartheta_7)^n`. When $\beta_{\max} \in (7^{-\delta/\tau}, 7^{-\delta})$ (e.g., $\delta = 0.14, \tau = 0.60, \beta_{\max} = \sqrt{\alpha_1} = 0.7450$), the true factor is $7^{-\delta}\beta_{\max}^{-\tau} = 0.9087 < 1$ (contracting), whereas $7^{-\delta}\beta_{\max}^{-1} = 1.0222 > 1$ (non-contracting!). Replace `\max(1, \beta_{\max}^{-1})` with `\max(1, \beta_{\max}^{-\tau})` in Phase D.
