# Move 113 Track 3 Run Summary (`S4` Lower — Plotkin / Blokh–Zyablov Shear-Doubling)

- **Verifier:** [`checks/check_track3_plotkin_bz_shear.py`](../checks/check_track3_plotkin_bz_shear.py) (`PASS` under `-W error`, single-threaded macOS, dense `float64` `N <= 500`, zero `multiprocessing`/`sympy`/`ortools`)
- **Data JSON:** [`data/track3_plotkin_bz_shear.json`](../data/track3_plotkin_bz_shear.json) (`allow_nan=False`)
- **Full Report:** [`phase1_moves/TRACK3_PLOTKIN_BZ_SHEAR_S4.md`](../phase1_moves/TRACK3_PLOTKIN_BZ_SHEAR_S4.md)
- **Corridor Status:** Unchanged (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`)

## Verified Claims

| Claim | Rigor | Verified | Key Verified Evidence |
|---|---|---:|---|
| `M113.T3.1` | `proved (written proof, independently reviewed)` | `true` | Universal Snapping $\pi_\delta(x)_i = \lfloor 2(x_i+\delta_i)\rfloor \bmod 7$; Maximal-Base Keller Invariance (`0` voids on $I_{10}, I_{33}, I_{108}, S_\phi$; `0` gain on all $s=1..5$ $S \times S$ drops on $I_{10}\times I_{10}$ and `25` single-drop sheared Keller trials) |
| `M113.T3.2` | `proved (written proof, independently reviewed)` | `true` | Perfect-Graph Collapse (`|P| <= alpha_{d0} * alpha*(G[U]) <= alpha_{d0}^2` for perfect $G[U]$, incl. all `48` shifted 2-level $I_{10} \sqcup (I_{10}+s)$ with $\alpha^*_{\mathrm{LP}} = \alpha = 10$); chromatic, $L_\infty$-box, and void-fraction decay (`+8.00% -> +1.84% -> +0.0475%`) bottlenecks |
| `M113.T3.3` | `computer-assisted (exact arithmetic)` | `true` | Super-multiplicative witnesses $> |A|^2$ + exact `Fraction` torus $d_{3.5,\infty} \ge 1$ & $\pi_0$ rounding: $d=4$ (`108, 106, Lambda_105=105 > 100`), $d=6$ (`g3xg3=1090, d6_1109=1109 > 1089`), $d=8$ (`g3xg5=12119 > 11664`), $d=10$ (`g5xg5=134753 > 134689`); zero-slack rigidity (`0/108`, `0/1109`) |
| `M113.T3.4` | `proved (written proof, independently reviewed)` | `true` | Doubling rate formula $R_\infty = M_0^{1/d_0}\exp(\sum \frac{\ln\gamma_k}{2^{k+1}d_0})$, $C_5^{\boxtimes 2}$ $L_{\mathrm{corr}}=2^k d_0 \to \infty$ towers (`51 -> 521` rate `3.193744`; `166 -> 5517` rate `3.214001`), diagonal $(C_7, \overline{C_7})$ tautology (`alpha(C_7^2 x bar(C_7)) = 21`), Ocean $\gamma_*$ thresholds |
| `M113.T3.5` | `numerical` | `true` | `1029`-pt $d=6$ linear Plotkin plateau; `C_7^3 x C_5` SA (`71`); `C_7^4 x C_5` (`230`); `C_7^3 x bar(C_7)` SA (`66`) |

## A3 Calibration Gauntlet
All §5.1 calibration controls passed (`selftest`, `K_1 = 1`, `K_m_bar = m` for `m=1..6`, `C_5^2 = 5`, `C5_4_KF = 25`, `C5_tree5/7/9` `50/250/1250`, `d=20` tree `mu = 32505856/9765625`, `P_6 = 3`, `H_8 <= 3.30169438`, `G_27` `alpha=6`, `rk=7`, `vt=9`, `W32.3`, `P_13/P_17`, `C_9^{\boxtimes 3}` `I_64` + $\psi^{(9)}(0)=1$, `C_7^{1..6}` `3,10,33,108,367,1109`).
