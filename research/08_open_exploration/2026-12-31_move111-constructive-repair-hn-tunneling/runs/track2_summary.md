# Move 111 Track 2 Run Summary (`S1 <-> S6`)

- **Verifier:** `research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/checks/check_track2_split_wake_jsbox.py`
- **Certificate:** `research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/data/track2_split_wake_jsbox.json` (`status: PASS`, `allow_nan=False`, single-threaded `-B -W error`, `N <= 500` dense cap)
- **Detail Report:** `research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/phase1_moves/TRACK2_SPLIT_WAKE_JSBOX_EXTERIOR_KKT.md`
- **Council:** 2-round cross-family `agy` debate (`gemini-4-neon-high` x `claude-opus-5-5-high` in `mktemp -d`, deleted after completion, zero raw transcripts in Git).

## Key Verified Outcomes

1. **`M111.T2.1` (`proved (written proof, independently reviewed)`) — Theorem 0 & Primal `J_s^box` Obstructions:**
   - Proved `-J_s^box(n) = 1/m_n(s)` identically (`f* = p*/m_n(s) in [0,1]^V` automatic at every KKT point).
   - Closed-form 2-direction formula reproduces scalar threshold `s_crit(I_367) = 0.574323` (`-J = 392.4740` at `s=0.56`; `dJ = 0` at `s >= 0.58`), `C_5^2` spurious uniform gain inside `I_sep` (`5.358368` at `s=0.58`), and decaying hole ratios `1.04513 -> 1.03981 -> 1.01325` (`I_33 -> I_108 -> I_367` at `s=0.58`).
   - Proved three obstructions blocking primal exponential gains `-J_s^box(n) >= e^{cn}|I_n|`: Support-Expansion, `W_s >= vt_7^{-n}` TI-Smoothing No-Go, and `O(u_1^n)` Galois weakness.
2. **`M111.T2.2` (`computer-assisted (exact arithmetic)`) — `C_7^3` `s=29/50` Rational Witness & Calibration:**
   - Exact `Fraction` certificate on `79`-vertex KKT support (`max_line_run = 4`, `lambda_min(K_S) = 0.017271`, `4` isolated vertices with `f*=1`) gives `m_3(0.58) <= 0.028122564857` => `1/m_3(0.58) >= 35.5586343235`, strictly refuting Move 110's local `35.5509`.
   - Circulant DNN LP collapses to `vt_7^d` (`3.317667, 11.006916, 36.517283`); Paley `P_13^2, P_17^2` satisfy exact `g_s* = s + ((p-1)/4)s^2 > 1`; `C_9^{\boxtimes 3}` (`729v`) satisfies `psi^{(9)}(0) = 1.0` and Split-Wake Conservation.
3. **`M111.T2.3` (`refuted`) — Direct $\mathbb{Z}_7^{\mathbb{N}}$ Baire Lift & Fixed-$b$ Point-Fiber Closure:**
   - `regular.tex` lift fails on $\mathbb{Z}_7^{\mathbb{N}}$ via empty interior, `mu`-nullity, Kakutani singularity (1D Hellinger affinity `0.647891 < 1`), and non-closed `E_infty`.
   - Fixed-`b` point-fiber closure fails via `7^b(vt_7/7)^n -> 0` singleton collapse (`97.6%` singletons on `I_367`) and `C5_4_KF` `leak(2) = 4/5 * c_5 = 0.212806`.
4. **`M111.T2.4` (`proved (written proof, independently reviewed)`) — Repair A (Edge-Box Fibers):**
   - Verified exact DTC equality (strictly tighter than Opus's Shearer slack) and Han monotonicity. Edge-box fibers `M_B(U)` cut `I_367` net leakage `3.3x` (`0.2885 -> 0.0872`), yet fail asymptotically via the Clique-vs.-Neighborhood Diameter Dichotomy (`0.074426` on `I_5^{box m}` + `(2vt_7/7)^n` dilution for `diam<=1`; `{0,2,3}` non-IS on `I_5` for `diam>=2`).
5. **`M111.T2.5` (`proved (written proof, independently reviewed)`) — Repair B (`s`-Tilting & Spectral Floor):**
   - Verified `sgap_n(s) + E_ext(p*) = Phi_s(p*) + D_cov(p*)` (`<= 4.44e-16`) and `sgap_n(s) >= D_cov(p*) + (1/n)ln R_s(p*)` across `d=1,2,3`, eliminating `f_sharp` while proving `n=1` `Delta_dec(p_1*) = -0.319847 < 0` and algebraic separation `sigma_2(u_1) = s_2 = 2.246980 > 1`.
6. **`M111.T2.6` (`conjecture`) — Surviving Open Lemma (`Open Lemma T2`):**
   - Proving uniform `E_ext(p_n*) <= Phi_s(p_n*) + D_cov(p_n*) - eps(s)` (or `m_n(s) >= vt_7^{-n} e^{eps n}`) on `(u_1(C_7), s_2]` via multi-point `C_7^{\boxtimes n}` geometry remains open and implies `Theta(C_7) <= L*(s) < vartheta(C_7)`.
