# Move 112 Track 1 Run Summary (`Open Lemma T2` & Fixed-$\delta$ Stability `G-a`)

- **Status:** `PASS` (`data/track1_open_lemma_t2_ga.json`, `allow_nan=False`, single-threaded `python3 -B -W error`)
- **Report:** [`../phase1_moves/TRACK1_OPEN_LEMMA_T2_GA.md`](../phase1_moves/TRACK1_OPEN_LEMMA_T2_GA.md)
- **Verifier:** [`../checks/check_track1_open_lemma_t2_ga.py`](../checks/check_track1_open_lemma_t2_ga.py)
- **Baseline Commit:** `40693fd44f7a832b426c8334ca342daae3004b3b`
- **Corridor (UNCHANGED):** `3.258858884021` (`Move 101` Interpolated Ocean) `< Theta(C_7) <= 3.3176672073940954` (`vartheta(C_7)`).

## Claims & Rigor Summary

| ID | Rigor | Key Verified Numbers |
|---|---|---|
| `M112.T1.1` | `proved (written proof, independently reviewed)` | On $[1, s_2]$, $m_n(s) = 1/\alpha(C_7^{\boxtimes n})$ identically ($L^*(s) = \Theta(C_7)$); $\Phi_s(p^*) - E_{\mathrm{ext}}(p^*) = \Delta_{\mathrm{dec}}(I_n)$ identically (`diff_err <= 2.36e-16` across `I_3..I_367`). |
| `M112.T1.2` | `proved (written proof, independently reviewed)` | Coordinate-wise Kronecker products preserve dual feasibility in $\mathcal{K}_{7^n}^{(r)}(s)$ for all $r \ge 0, s \ge 0$: $\mathcal{K}_{7^{m+n}}^{(r)}(s) \ge \mathcal{K}_{7^m}^{(r)}(s)\,\mathcal{K}_{7^n}^{(r)}(s)$. |
| `M112.T1.3` | `computer-assisted (exact arithmetic)` | `C_7^3 s=29/50 >= 35.5586343235`; seeded $m_2(0.60)^{-1/2} = 3.27460648 > \text{Ocean}$; $\mathcal{K}_7^{(1)}(1)=3.0 \to \mathcal{K}_{49}^{(1)}(1)=10.26908621$ (`= Schrijver 3-pt 10.26908622`); $\mathcal{K}_7^{(1)}(0.58)=3.29211215 \to \mathcal{K}_{49}^{(1)}(0.58)=10.87493018$; $\mathcal{K}_7^{(2)}(0.58)=3.2841564$; CLARABEL `max_res <= 1.54e-10`; DNN collapse to $\vartheta_7^d$. |
| `M112.T1.4` | `proved (written proof, independently reviewed)` | `Thm P1.3` eliminates $r > r_0(\delta) = O(\ln(1/\delta))$ (`52.20` at $\delta=0.01$); 9-ring choking turns vacuous at $n \ge 8$ ($n \ge 23$ for `Shallow Trap A`); $s$-tilting on $s \ge 1$ cannot eliminate $(n-1)$. |
| `M112.T1.5` | `computer-assisted (exact arithmetic)` | `{0,2,4}^{(1-\lambda)n} \times I_{10}^m$ gives $\kappa(I_{10}) = 0.526803$ (`2.25x` steeper than `I_367`'s `0.233780`); `I_{10}^{\boxtimes 2}` keeps $\varepsilon = 0.10, \sum r\bar{q}=1.30$ invariant; `I_3..I_367` $\varepsilon: 0 \to 0.3527$, $D_{\mathrm{cov}}: 0.0340 \to 0.0013$. |

## Calibration & Tool Notes

- **Full §3.2 Calibration Gauntlet:** `PASS` (`selftest`, `K_1..K_6_bar`, `P_6 = 3.0`, `H_8 = 3.30169438`, `W32.3`, `G_27` `rk=7, vt=9`, `C_5^2` `circ K_{25}^{(1)} = 5.0`, `C5_4_KF`, `C5_tree5/7/9` $O(1/d)$, `d=20` tree `mu = 3.3286`, Paley `P_13^2, P_17^2`, `C_9^{\boxtimes 3}` `729v` `psi(0) = 1.0`, `I_3..I_367`).
- **`agy` Council Log:** `claude-opus-5-5-high` completed Rounds 1 & 2 (`1m18s`, `1m16s`); `gemini-4-neon-high` and `gemini-4-neon-medium` timed out (`180s–240s`), so Round 2 ran `gemini-4-neon-low` (`40s`) $\times$ `claude-opus-5-5-high` in an isolated `mktemp -d` directory subsequently deleted.
