# Move 110 Track 2 Summary (`S1 <-> S6`: Split-Lagrangian Action & Causal-Wake Dynamics)

- **Status:** `PASS` (`check_track2_action_wake.py` exited `0` under single-threaded `python3 -B -W error`, `N <= 500` dense `float64` cap, zero `sympy`/`ortools`/`multiprocessing`).
- **Baseline:** `d16425dde618712af3f6388b72d2a04a9b607520` · **Corridor (UNCHANGED):** $3.258858884021 < \Theta(C_7) \le 3.3176672073940954$.
- **Artifacts:**
  - Mathematical analysis & 5-line proof skeletons: [`phase1_moves/TRACK2_ACTION_CAUSAL_WAKE.md`](../phase1_moves/TRACK2_ACTION_CAUSAL_WAKE.md)
  - Standalone verifier: [`checks/check_track2_action_wake.py`](../checks/check_track2_action_wake.py)
  - Machine-readable certificate: [`data/track2_action_wake.json`](../data/track2_action_wake.json)

## Key Verified Outcomes

1. **Proved All-$n$ Theorems (`proved (written proof, independently reviewed)`):**
   - **KKT Support PSD & Support-Run Exclusion (`T2A-KKT-PSD`):** For every local minimizer $p_n(s)$ of $p^\top K_s^{\otimes n} p$, $(K_s^{\otimes n})_{S\times S} \succeq 0$, $\sigma(Q) \subset [0,1]$, $T_{\mathrm{Dir}}(p;s) = (1-\cos\frac{2\pi}{7})\mu(s)$, and coordinate lines forbid $m$-runs for $s > \frac{1}{2\cos(\pi/(m+1))}$ (verified on $C_7^{1,2,3}$, `kkt_stat_err <= 8.7e-16`, `gibbs_err <= 6.7e-15`).
   - **Split-Wake Capacity Conservation Law & Galois Non-Tiling (`T2B-SPLIT-WAKE-GALOIS`):** $\ln\vartheta_k - \frac{1}{n}\ln|I_n| = V_{\mathrm{wake}} + \Delta_{\mathrm{dec}}$ with $V_{\mathrm{wake}} = \ln k - \frac{1}{n}H(Y) \ge 0$ and $\Delta_{\mathrm{dec}} = c_k - \frac{1}{n}H(X\mid Y) \ge 0$ on the $u_1$-wake channel $Y = X + N \pmod k$. Vanishes identically (`0.0`) on $C_5^2$, $C_5^4$ KF, Paley $P_{13}^2$, and $P_{17}^2$ (and $O(1/d)$ on `C5_tree5/7/9`), while for $C_7$, $\psi^{(7)}(z) \neq 1$ for every $z \notin I_n$ with $|\psi^{(7)}(z) - 1| \ge \frac{1}{4}(u_1/4)^n \approx 0.25 \cdot 7.208^{-n}$ (`I_367`: $\Delta_{\mathrm{dec}} = 0.016901$ out of `0.018190`, `92.9%` of the gap).
2. **Exact Arithmetic Discoveries (`computer-assisted (exact arithmetic)`):**
   - Exhaustive search proves $A_3(6) = 2$ and **$A_3(8) = 2 < 3$** for linear three-class codes in $\mathbb{F}_7^n$ (equivalent to $\Theta_{\mathrm{lin}}(\overline{C_7})$), while $\rho_3 < 1-\log_7\vartheta_7 = 0.38370132$ remains open.
   - `C_7^2` 3-point Schrijver SDP rejects non-symmetrized `f♯` (`infeasible`) but passes $S_2$-symmetrized `f♯` (`optimal`, `9.4983 <= 10.260782`).
3. **Rigorous Refutations (`refuted`):**
   - 2-point $T - V$, Virial, Le Chatelier curvature, and Legendre–Fenchel reduce to the Gibbs identity and vanish on `f♯`.
   - Robust Gap `RG(eps_0, c)` and `PSD-RG_s` are unconditionally refuted for $\varepsilon_0 > \ln(\vartheta_7\Lambda(s))$ via the **Empirical Compression Lemma**.
   - Forward $C_7 \hookrightarrow C_8$ splash, quadratic $L^2$/Walsh wake energies, and symmetric $W_s^{(8)}$ wake (Schur-equivalent to reparametrized $C_7$ flow $s' = \frac{6s-s^2}{7-2s^2}$) fail `C_5 -> C_6` and hit `f♯` + Barrier `B11` + Wake No-Go ($s \le u_1$).
   - Opus's $C_9^{\boxtimes 3}$ witness ($\psi^{(9)}(0) = 3u_9^2 + u_9^3 = 1$) refutes `"all odd k >= 7"` in Theorem B, and exact check confirms $\alpha(P_{17}) = 3$ (not $4$).
4. **Exact Remaining Open Frontier (`conjecture`):**
   - Proving a uniform rate-level equivocation deficit $\Delta_{\mathrm{dec}} \ge c > 0$ (or `L*(s)` on $[u_1, s_2]$ via 1st-order exterior KKT covering $(K_s^{\otimes n} p)(z) \ge m_n(s)$ for $z \notin S$), both exact-equivalent to $\Theta(C_7) < \vartheta(C_7)$.
