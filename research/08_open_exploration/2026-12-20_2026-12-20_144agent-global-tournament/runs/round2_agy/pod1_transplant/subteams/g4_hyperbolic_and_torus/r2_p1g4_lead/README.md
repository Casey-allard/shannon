# `r2_p1g4_lead` — Subteam Synthesis: `g4_hyperbolic_and_torus`

**Pod:** `pod1_transplant` · **Subteam:** `g4_hyperbolic_and_torus` · **Workers:** `r2_p1g4_w1..w5`  
**Headline Status:** `proved (written proof)` (barrier/lock theorem closing `p2_w12`'s conjecture for all $k \ge 1$); **0 viable Gate v8 candidates** (`is_candidate: false`, `gate_passed: false` — no route here beats $\vartheta(C_7)$).  
**Closest Closed Buckets:** `[1, 3, 6, 10, 12, 20, 21, 27, 33, 37]`

---

## Executive Verdict: Proof vs Counterexample

1. **`p2_w12` Odd-Cycle Hyperbolic Power-Sum Conjecture (`Bucket 33`, `w1`–`w3`) — PROVED, NOT A COUNTEREXAMPLE, AND KILLED AS A $\Theta(C_7)$ ENGINE:**
   - **Proved for all $k \ge 1$ (`r2_p1g4_w1`, independently line-by-line audited by `r2_p1g4_lead`):** For every $u \in [-1,\infty)^{2k+1}$ with $\sum_{i=1}^{2k+1} u_i^{2m-1}=0$ ($1 \le m \le k$), $\max_i u_i \le \sec(\pi/(2k+1))$, with equality **iff** $u_j = \cos(2\pi j/(2k+1))/\cos(\pi/(2k+1))$ up to permutation. Zero gaps found across Steps 1–5 (Newton identities, Rolle weak interlacing, $c > 0$, strict separation of critical points, multiplicity-aware Chebyshev comparison in Cases A & B including $k=1$, and equality characterization). Corollary locks every (even non-Hermitian / non-diagonalizable) matrix fitting $C_{2k+1}$ with real nonnegative spectrum at $\lambda_{\max}(M) \le 1 + \sec(\pi/(2k+1)) = \vartheta(\overline{C_{2k+1}})$.
   - **Counterexample search (`r2_p1g4_w2`, `numerical`):** **0** counterexamples found across $k=3..9$ (SLSQP, DE, Nelder–Mead, TRF; 80-digit `Decimal` KKT confirms Lovász is a strict local maximizer with $\mu_{-1}=\tfrac12\sec(\pi/n)>0$ and $H_{\max} \le -0.027850$; exhaustive $k=3$ scan of all `106` reduced KKT patterns returns `[2,0,2,2,1]` uniquely for $s > 1.001$; $k=20, p=3$ near-miss stalls at `cheb_err = 1.213e-6`). Note: `w2` wrote in parallel that the all-$k$ proof remained open; `w1` resolves it.
   - **Why it gives NO $\Theta(C_7) < \vartheta(C_7)$ bound (`r2_p1g4_w3`, `killed`):** Even with `w1`'s theorem proved unconditionally, it has **zero margin** on $C_{2k+1}$ ($\Lambda_{\mathrm{RS}} = \vartheta(\overline{C_{2k+1}})$, $\psi_{\mathrm{RS}} = \vartheta(C_{2k+1})$), collapses to $\phi_{\mathrm{odd}} = 1$ ($\Lambda_{\mathrm{odd}} = |V|$) on every triangle-containing graph (`C_7^2`, `C_9^2`, `C_7 x Cbar_7`, `Cbar_7 sqcup K_1`, `C_5^2`), fails for fixed odd girth $7$ as soon as $n \ge 8$ ($u_{\max}^{\mathrm{odd}}(n,3) = \Theta(n^{1/5})$, e.g. `n=8: 1.112612 > 1.109916`, `n=1144: 1.999535`), and full $\psi_{\mathrm{RS}}$ / dual $\beta_{\mathrm{RS}}$ fail Gate-1 validity on `Cbar_7 sqcup K_1` ($\le 8/\vartheta(C_7) = 2.411333 < 3$) and `P_3` ($\le 1.5 < 2$).

2. **Continuous-Torus $(\mathbb{R}/3.5\mathbb{Z})^d$ Rigidity & Signed Cohn–Elkies (`w4`, `w5`) — EXACT LOCKS PROVED, OFF-GRID SLACK REAL BUT ASYMPTOTICALLY $\ge \vartheta(C_7)$:**
   - **Proved exact locks (`w4` + `w5`):**
     - **T1 (Cardinality lock, `w5`):** $\alpha_{\mathrm{cont}}(T_{3.5}^d) = \alpha(C_7^{\boxtimes d})$ for all $d \ge 1$ via injective floor-snap $u_\alpha(x) = \lfloor 2x + \alpha \rfloor \bmod 7$.
     - **T2 (Discrete-embedding floor, `w4` + `w5`):** Every Bochner-positive continuous $\mathrm{CE}_2$ bound on $T_{3.5}^d$ satisfies $\mathrm{CE}_{\mathrm{cont}}(T_{3.5}^d) \ge \vartheta'(C_7^{\boxtimes d}) = \vartheta(C_7)^d$ (attained at $d=1$ by the shared $K=5$ alias-split optimum, $c_1/c_0 = 2\cos(\pi/7)-1 = 0.801938$, $t_2 = c_5/(c_2+c_5) = 0.10757434232607611$, matching $c_{2,\mathrm{tot}}/\vartheta(C_7)$ to `4.16e-17`; strictly looser at $d=2$: `11.013948` at $K=8$ vs $\vartheta(C_7)^2 = 11.006916$). Every fixed-$k$ continuous $\mathrm{CE}_k$ satisfies $\mathrm{CE}_k(T_{3.5}^d) \ge \vartheta_k(C_7^{\boxtimes d}) \ge (1 - O(k(3/7)^d))\vartheta(C_7)^d$ (merges into **Bucket 27**). Half-cube Parseval-shifted signed $\mathrm{CE}_2$ reduces algebraically to $\mathrm{CE}_2$.
     - **T3 (First-order linear rigidity, `w5`):** SCCs of the unique-coordinate $+2 \pmod 7$ contact graph shift rigidly; directed $+2$ cycles of length `7` (`w=2`) or `14` (`w=4`) certify zero local cube expansion ($\Delta=0$) and zero period compression ($\eta=0$) at $d=4,5,6$.
     - **T4 (Unit-cube alias collapse, `w5`):** $\sum_{m\in\mathbb{Z}}\operatorname{sinc}^2(2(r+7m)/7) = \cos^2(\pi r/7)$, identifying Bucket-21's $w(r) = 4\cos^2(\pi r/7)$ as the alias-collapsed continuous unit-cube occupancy projection.
   - **Exact off-grid slack & signed-energy separation (`w5`, `computer-assisted (exact arithmetic)`):** Unlike near-rigid `d5_367` (`SCCs [1,1,1,2,1]`, `1/367` off-grid), `d4_108` (`[1,108,1,108]`) and **all three $d=6$ records** admit `100%` off-grid single-axis DAG shifts with `0` violations across all pairs (`d6_1109`: `958` SCCs on axis 4, `d6_1118_c1`: `1013` on axis 0, `d6_1118_c2`: `1006` on axis 0). Signed pair energies (`E_K5_prod`: `0 -> -0.027954 / -0.000194 / -0.030632 / -0.016694 / -0.012436`) and Brillouin-zone Parseval share drop strictly below on-grid twins (and Nyquist `k=7` drops from `1.0` to `0.6479–0.9946`), but give only configuration-specific bounds (never beating the on-grid twin's `E_K5_prod = 0`).
   - **Killed continuous-torus routes (`w4`, `w5`):** Signed 2-point `CE2` variants (Parseval shift, $u_\alpha$-smoothed, $L^\infty$-capped, nonnegative-support Turán); fixed-level continuous `CE3` (breaks Bucket 33 at finite $d=1..3$: `3.000000`, `10.260455` [`3.203194/dim`], `35.127508` [`3.275034/dim`], `C_5^3 = 10.914643` [`2.218213/dim`], then locked to $\ge \vartheta(C_7)$ asymptotically by discrete embedding + Bucket 27); low-frequency $u_{0.5}$ non-Gaussian bispectrum barriers (`C_5^4: 0.8832` vs `C_7^4: 0.8691`); naive simultaneous multi-axis condensation-DAG shifting at $d=6$ (`9` violations on `d6_1118_c1`, `13` on `d6_1118_c2`).

---

## Worker Synthesis & Lead Audit Table

| Worker | Status | Core Result | Lead Verification / Audit Note |
|---|---|---|---|
| [`r2_p1g4_w1`](../r2_p1g4_w1/README.md) | `proved (written proof)` | Proves `p2_w12` odd-cycle power-sum conjecture for all $k \ge 1$ + non-Hermitian matrix corollary | **Verified complete** line by line; `lead/script.py` re-verified exact `Fraction` identities for `k=1..10`, fuzz `k=1..7` (max excess `-1.90e-4`), and non-Hermitian/Jordan checks |
| [`r2_p1g4_w2`](../r2_p1g4_w2/README.md) | `numerical` | `0` counterexamples `k=3..9`; 80-d KKT strict local max; `106` `k=3` patterns; cont. Cheb excess diverges (`3.7106x` at `k=100`); `k=20, p=3` stalls `1.213e-6` | Re-verified `s_cont(k)` excess & `output.json`; note `w2` ran in parallel with `w1`'s closing proof |
| [`r2_p1g4_w3`](../r2_p1g4_w3/README.md) | `killed` | `phi_odd=1` on triangle graphs; `u_max(n,3)=Theta(n^{1/5})`; `psi_RS(Cbar_7 sqcup K_1)<=2.411333<3`; `P_3` `psi_RS,beta_RS<=1.5<2` | Re-verified `M_p3`, `B_p3`, `8/vartheta(C_7)`, and `n=1144` residuals (`<1e-10`). **Clarification:** `paw` `gain=0.100650` is above `1^T M 1` PSD (`2.894412`), *not* above `max(omega, Lambda_PSD)=3.0` (`best_m_rs=2.995063<3.0`). |
| [`r2_p1g4_w4`](../r2_p1g4_w4/README.md) | `killed` | Signed `CE2` $\ge\vartheta(C_7)$; `CE3_Full` `3.000, 10.260455, 35.127508` (`C_5^3=10.914643`) $\to$ Bucket 27 floor; `u_{0.5}` bispectra $\to 1$ on both `C_5, C_7` | Re-verified `K=5` `T_{3.5}` optimum (matches `w5` to `1.53e-16`). **Audit notes:** (1) `make_clarabel_receipt` defaults `duality_gap=0.0` when `extra_stats` lacks `'gap'`; rely on `57/57 optimal`, `min_dual_eig>=7.86e-11`, block-diag diffs `<=1.42e-14`, and `CLARABEL`-vs-`SCS` diffs (`2.93e-8, 8.81e-8, 1.42e-6`); (2) `CE3_Full` differs from Bucket 27 (`exp129`) by `+0.001172` (`C_7^2`) and `-0.000373` (`C_7^3`) without affecting the asymptotic floor. |
| [`r2_p1g4_w5`](../r2_p1g4_w5/README.md) | `computer-assisted (exact arithmetic)` | Proves `T1–T4`; exact `d=4,5,6` off-grid packings (`1118/1118` on `d6_1118_c1,c2`); `d=2` CE `11.013948` (`K=8`); signed energies drop on off-grid twins | Re-verified `T1–T4` proofs, `K=5` `t_2`, `d=2` CE `> vartheta(C_7)^2`, and `T4` `sinc^2` alias sum (`M=10000`, diff `<1e-5`). |

---

## Status Separation

- **Proved (`proved (written proof)`):** `w1` odd-cycle hyperbolic power-sum theorem & equality + non-Hermitian matrix corollary (all $k \ge 1$); `w2` continuous Chebyshev upper bound & KKT alternation reduction; `w3` exact $C_{2k+1}$ collapse, $k=1$ collapse, $\Theta(n^{1/5})$ growth for $k=3$, `Cbar_7 sqcup K_1` and `P_3` validity kills; `w4`/`w5` `T1` ($\alpha_{\mathrm{cont}}=\alpha$), `T2` ($\mathrm{CE}_k(T_{3.5}^d)\ge\vartheta_k(C_7^{\boxtimes d})$), Half-Cube Parseval equivalence, `T3` linear rigidity, `T4` unit-cube `sinc^2` alias collapse.
- **Exact / Computer-Assisted (`computer-assisted (exact arithmetic)`):** `lead` & `w1` `Fraction` identities (`k=1..10`); `w2` 80-digit KKT local-maxima certification (`k=3..9`); `w3` `n=1144` witness check; `w5` scaled-integer + `Fraction`-spot-checked off-grid `d=4,5,6` packings and jamming cycles.
- **Numerical (`numerical`):** `w2` multi-start/DE/NM/TRF searches (`0` counterexamples `k=3..9`, `106` `k=3` patterns, `k=20 p=3` stall); `w3` `16` `CLARABEL` SDP anchors; `w4` `57` `CLARABEL` `CE2`/`CE3` solves + `u_{0.5}` bispectra; `w5` `d=2` CE cutting-plane LPs + signed-energy shifts.
- **Killed (`killed`):** `p2_w12` odd-power-sum engine as a $\Theta(C_7)$ upper bound (`phi_odd`, `Lambda_odd`, `psi_RS`, `beta_RS`); signed continuous-torus 2-point `CE2` variants; fixed-level continuous-torus `CE3` (asymptotic); $u_{0.5}$ bispectrum barriers; naive simultaneous multi-axis condensation-DAG shifting at $d=6$.
- **Gate v8 Decision:** **Not run** — 0/5 workers produced a viable Gate v8 candidate (`is_candidate: false` on all five).

---

## Reproducing Lead Audit

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod1_transplant/subteams/g4_hyperbolic_and_torus/r2_p1g4_lead/script.py
```

Outputs: [`output.json`](output.json), [`submission.json`](submission.json).
