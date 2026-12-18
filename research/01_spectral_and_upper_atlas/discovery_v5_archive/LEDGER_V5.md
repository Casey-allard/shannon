# Discovery Ledger V5 — Stage-Gated $\Theta(C_7)$ Attack
- **Goal:** Solve $\Theta(C_7)$ via Stage 1 diagnostics, Stage 2 twin tracks (`upper-theorist` $<3.3176672$, `torus-explorer` testing $\sim 3.26$ plateau), and conditional Stage 3 Lean 4 verification.
- **Starting State:** Lean `931276a`/`2f40a3b`: $\Theta(C_7)\in[3.258839180620259, 3.317667207395)$, $\Theta(\overline{C_7})\in[2.036699207167477, 2.109916264]$, $\alpha(C_7^4)\in[108,113]$ (Lean $\le 114$), $\alpha(C_7^5)\in[367,395]$, $\alpha(C_7^{10})\ge 134753$.
- **Exclusions Active:** (1) $\otimes$-closed PSD/SOS/Schrijver/Lasserre bounds ($\ge\vartheta$); (2) associative/matrix/minrank/Clifford/slice-rank bounds; (3) cyclic/linear $\mathbb{Z}_7$, MDS, $L_2$ lattices; (4) incremental $R_5$/$J_{10..45}$/$\sigma$ tweaks; `papers/paper/` & `papers/arxiv_paper_c7_lower/` untouched.

## Cycle S1-Spectral (spectral-analyst)
- **Calibration ($C_5^2$ pentagon):** Exact 3D rep yields $\|r_S\| = 1.829\times 10^{-16} \approx 0$ (`err < 1e-14`); all 4 nonzero modes lie in $\{\pm 2\}$ kernel ($\mu_2=\mu_3=0$).
- **Exact $C_7$ 5D Bessel & Irrep Scaling ($d=1..5,10$):** $\lambda_0=\theta^{-1}\approx 0.3014$, $\lambda_1\approx 0.4834$, $\lambda_2\approx 0.2151$ ($\epsilon_x\equiv +1$); Bessel $\|\Pi_S c^{\otimes d}\|^2=\rho_d=|S|/\theta^d$ holds to $\le 1.11\times 10^{-15}$. Deficit $\delta_d=1-\rho_d^{1/d}$ drops $9.58\%\to 1.80\%$ ($d=1..5$), plateauing at `0.017978` ($d=10$, $S_{10}=134{,}753$); $\rho_d$ peaks at $S_5(367)$ (`0.913066`) then drops to `0.834085` ($S_{10}$).
- **$\{\pm 3\}$-Kernel Dominance:** Optimal codes pack $48.1\%\,(d=1)\to 92.00\%\,(d=5)\to 99.33\%\,(d=10)$ of Parseval mass into $m_3\ge 1$ kernel modes, suppressing edge-neighborhood modes $\{0,\pm 1\}^d\setminus 0$ to $0.052\%\,(d=5)$ and $0.002\%\,(d=10)$.
- **Conservation Identity:** $\frac{1}{|S|}\sum_{\omega\in\{0,\pm 1,\pm 2\}^d\setminus\{0\}} (0.8019)^{n_1}(0.3569)^{n_2}|\hat{1}_S(\omega)|^2 = 1-\rho_d$ balances active $\{0,\pm 1,\pm 2\}$ leakage against $\rho_d$.
- **$S_{10}$ Block-Product Leakage:** $96.2\%$ of $S_{10}$ is $g_5^B\times g_5^B$ (`+0.000396` over $S_5^2$), trapping $55.3\%$ of transverse leakage in the half-DC $n_0$-shell (`[6,1,3]`, `[5,2,3]`, `[6,2,2]`; $\bar{n}_0/d=0.553$ vs `0.175` at $d=5$).
- **Artifacts:** `stage1_spectral/{extract_witnesses.py,verify_d10_indep.cpp,spectral_analysis.py}`, `stage1_spectral_metrics.json`, `stage1_spectral_report.md`.

## Cycle S1-Quad (quad-exact)
- **Hypothesis ($N=114$ Exact SAT):** Orbit-anchoring $B_0=R_o$ (`1,016` $C_7^3$ 33-orbits) with binary-tree totalizers (`10.6k` vars, `277x` down from `2.93M`) + 364-entry `ac49_valid_loc` 2-slice window dictionary and linked 21-band propagation resolves $\alpha(C_7^4) \le 113$.
- **Test:** Calibration at $N=115$ ($D_{\max}=1$) collapsed from `>8.0s TIMEOUT` to `0.034s–0.417s UNSAT` (`>200x` speedup). At $N=114$ ($D_{\max}=3$, 8 canonical profiles), both `13.9k`-var window SAT (`5–6s`) and `70.7k`-var linked-band SAT (`12s`) hit `TIMEOUT` even on highest-symmetry `Orbit #467` (`|Stab|=6`).
- **Exact Failure Reason:** Sharp exponential $D_{\max}=1\to 3$ phase transition (`~3,170` surviving $B_0$-splits at $N=115$ vs `~18M+` at $N=114$); 4/7 good-window bounds and 33-band sums do not propagate slice incompatibilities across $S_2..S_6$ under $<10^6$ CDCL conflicts per orbit-profile.
- **Pivot:** Halt brute-force orbit-anchored CDCL at $N\le 114$; redirect to Stage 2 non-linear Fourier/container upper bounds (`upper-theorist`) and native $d\ge 6$ torus packings (`torus-explorer`).
- **Size-108 Atlas & $\ge 109$ Search:** Bit-parallel ILS + melt-freeze (`513` hits $\to$ `486` distinct $\mathrm{Aut}(C_7^4)$-orbits, `quad_108_orbits.json`) and `32/32` exact CaDiCaL LNS completions (up to `273` free vertices) returned `UNSAT` for $\ge 109$. All `486` orbits obey `cnt33=0` (`max_band in {31,32}`), `485/486 |Stab|=1` (`1/486` has `2`), `486/486 max_slab=10`, and `>60%` Fourier power in mixed `3`-mode tuples `(0,1,1,3)..(1,2,3,3)` (`<0.03%` 1D marginals).
- **Artifacts:** `stage1_quad/{analyze_108,fourier_108_orbits}.py`, `stage1_quad/{orbit_sat_totalizer,cycle3_win_sat,cycle4_n114_linked,quad_108_109_atlas}.cpp`, `stage1_quad_metrics.json`, `stage1_quad_report.md`.

## Stage 1 Gate Decision
- **Status:** No Stage 3 breakthrough (`alpha(C_7^4)` stays in `[108, 113]`, Lean $\le 114$; $\Theta(C_7)\in[3.258839180620259, 3.317667207395)$); `git status --porcelain papers/paper/ papers/arxiv_paper_c7_lower/` clean (0 modifications).
- **Stage 2 Cleared (`upper-theorist` & `torus-explorer`, cap 6 mechanisms each):**
  - `upper-theorist`: Couple $92\%$–$99.3\%$ $\{\pm 3\}$-kernel energy to active $\{0,\pm 1,\pm 2\}$ conservation via $1_S^2=1_S$ / non-linear Boolean Fourier stability or container-defect bounds; run mandatory $\le 30$s Day-1 litmus on `(C_5, C_7, C_7^c, C_7^2, C_7\boxtimes C_7^c)` (kill immediately if $\varphi(C_7^c)\le 2.109916264$).
  - `torus-explorer`: Abandon $d=5$ $R_5$ gadgets; search native $d=6..14$ packings on $(\mathbb{R}/3.5\mathbb{Z})^d$ breaking the $d=5$ block-product structure by suppressing $n_0$-shell leakage ($\bar{n}_0/d$ from `0.553` toward `0.17–0.25`) while retaining $>92\%$ kernel concentration.

## Cycle S2-Upper (upper-theorist)
- **Outcome & Litmus (`0/6` breakthroughs, `3.78s` total):** Day-1 litmus on `(C_5, C_7, C_7^c, C_7^2, C_7\boxtimes C_7^c)` killed all 6 mechanisms (kill gate $\varphi(C_7^c)\le 2.109916264$ or collapse to $\ge\theta(C_7)$).
- **Hypothesis:** Non-linear Boolean $1_S^2=1_S$ coupling (M1), hypercontractive Level-$k$+Hoffman (M2), torus Blichfeldt/discretization $C_{7m}^{(2m-1)}$ (M3/M4), Shearer containers (M5), or 3-tensor $\|\cdot\|_\sigma^{2/3}$ (M6) break $\theta(C_7)\approx 3.317667$.
- **Test:** Evaluated $d=1$/CS moments (M1, `0.00s`), Log-Sobolev $(\beta,p,k/d)$ optimization (M2, `1.83s`), $\mathbb{R}^4$ Blichfeldt/fiber-gap (M3, `0.01s`), $C_{7m}^{(2m-1)}$ LP $m=1..20$ (M4, `0.01s`), Shearer LP (M5, `0.00s`), and ALS 3-tensor norm (M6, `1.92s`).
- **Exact Failure Reason:** M1 finite (`C5=2.0, C7c=2.0`) fails soundness & CS growth `1.85..5.36>1` is slack; M2 (`C7=6.9722`) hits $x\log(1/x)\gg x$; M3 (`3.5`), M5 (`3.5=\bar{\chi}_f`) stall above $\theta$; M4 collapses to $\theta(C_7)=3.317667, \theta(C_7^c)=2.109916$; M6 (`C5=2.0, C7c=2.0, C7\cdot C7c=6.0<7`) fails $\otimes$-submult ($\|\epsilon\otimes\epsilon\|_\sigma=1.1547>1$).
- **Pivot:** Cap of 6 mechanisms reached; halt Stage 2 upper-bound search and log three structural barriers.
- **Complement-Product Lock:** $\varphi(C_7)\varphi(C_7^c)\ge 7$ forces $\varphi(C_7^c)>2.109916264$ for any $\boxtimes$-submultiplicative bound breaking $\theta(C_7)$ (killing $\vartheta$-collapsing M4 and $\alpha$-collapsing M1/M6).
- **Extensive vs Constant Slack:** Lovász conservation needs $\sum_{\mathcal{A}}(\frac{\lambda_1}{2\lambda_0})^{n_1}(\frac{\lambda_2}{2\lambda_0})^{n_2}|\hat{\mu}|^2 = \Omega((1+\epsilon)^d)$ (exponential growth, not $\rho_d\le 1-c_0$; $S_1..S_{10}$ stay `0.095..0.199`).
- **Blichfeldt & Grid Rigidity:** Shift-averaging forces $M(B)\ge\mathrm{Vol}(B)$ ($\ge 3.5^d$, M3), while $C_{7m}^{(2m-1)}$ preserves $\vartheta=\theta(C_7)$ identically for all $m\ge 1$ (M4).
- **Artifacts:** `stage2_upper/{diag_witness_moments,check_conservation_scaling,test_m1_m2,test_m3_m4_m5_m6,test_m5_m6_sharp,run_all_litmus}.py`, `stage2_upper_metrics.json`, `stage2_upper_report.md`, `logs/*.log`.

## Cycle S2-Torus (torus-explorer)
- **Outcome (`breakthrough_found: false`):** Plateau confirmed on $(\mathbb{R}/3.5\mathbb{Z})^d$ ($d=6..14$); best non-$R_5$ root is `3.223710` ($108^2=11{,}664$ at $d=8$, $108^3=1{,}259{,}712$ at $d=12$) vs verified `3.258839` (`Wave25Lower.lean`).
- **Exact Continuous/Grid Collapse (M5):** `continuous_torus7_exact_equivalence` & `circ7m_pow_indepNum_eq` map every finite $(\mathbb{R}/3.5\mathbb{Z})^d$ packing into $C_7^{\boxtimes d}$; LP (`10.5` $d=2$, `35.0` $d=3$) & ILP (`10` $d=2$) are invariant across $m=1..4$.
- **Hypothesis (M1–M3):** Soft-overlap/product-hinge homotopy (M1), finer `circ7m(m)^d` WalkSAT/Tabu $m=2..4$ (M2), and Weyl–Kronecker winding / twisted 7-fiber MIS lifting (M3) bypass discrete local traps.
- **Test (M1–M3):** M1 stalled at `14` ($d=3$)..`1714` ($d=8$, `2.5366`); M2 degraded monotonically (`33->31->30` $d=3$, `102->92->86` $d=4$, `739->729->727` $d=6$); M3A (`6..5114`, roots `2.04..2.66`) & M3C (`10,30,91,273,819`) underperformed $C_7^d$.
- **Exact Failure Reason (M1–M3):** M1 jams in $2^d$-fold $L_\infty$ half-space saddles ($E>0$); M2 adds $m^d$ state space + RSA misalignment slack with zero ceiling gain; M3 lacks complementary non-isomorphic slices (`(4,5,5,4,5,5,5)` at $d=3$, `cnt33=0` at $d=4$).
- **Pivot (M1–M3):** Halted continuous, sub-grid, and rigid twisted-fiber search; pivoted to native full-space DLS + metric-ball CaDiCaL LNS and cross-block search (M4, M6).
- **Native $d=6$ & Ball-LNS (M4):** Unseeded DLS stalled at `955` ($d=6$, `951` has $\bar{n}_0/d=0.2413$, `93.17%` kernel, $\rho_6=0.7132$); $S_3\times S_3$ (`1089`) + DLS + LNS reached **`1091`** (`3.208515`, `96.86%` kernel, $\bar{n}_0/d=0.4488$, `123/123` ball-LNS `UNSAT`, `nfree<=240`).
- **Higher-$d$ Non-$R_5$ Search (M6):** Unseeded native decays `2.9367` ($d=8$) $\to$ `2.2577` ($d=14$); $S_4\times S_3$+DLS gives `3564` ($d=7$, `3.216767`), 4D split gain `+0`, cross-block refinement `+0 holes/+0 swaps` (`3.223710` ceiling at $d=8,12$).
- **Artifacts:** `stage2_torus/{mech1..6*.cpp,mech5_lp_calibration.py,fourier_diag_d6.py,mech4_best_d6.txt}`, `stage2_torus_metrics.json`, `stage2_torus_report.md`, `logs/*.log`.

## Stage 2 Gate & Final Verdict
- **R4 Breakthrough Check:** **0/3 criteria met** — (a) upper bound $<3.3176672074$: **NOT MET** (`0/6` Stage 2 mechanisms survived Day-1 litmus); (b) exact $\alpha(C_7^4)$: **NOT MET** (remains `[108, 113]`, Lean $\le 114$); (c) lower bound $>3.258839180620259$: **NOT MET** (best non-$R_5$ root `3.223710`).
- **Stage 3 Decision:** Stage 3 (`verifier-lean`) is **NOT triggered**; $\Theta(C_7)\in[3.258839180620259, 3.317667207395)$ remains the verified state.
- **Repository & Artifact Audit:** `git -C /home/callard/shannon status --porcelain` clean (`papers/paper/`, `papers/arxiv_paper_c7_lower/`, and `/home/callard/shannon/` completely unmodified); all Stage 1 & 2 reports, JSONs, scripts, and logs verified present.
