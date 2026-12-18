# Cycle 20 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Ternary Mod-256 Engine:** [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py)  
**Cycle 19 Scoreboard:** [`cycle19_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/critic/cycle19_scoreboard.md)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Closed Branches (Cycle 1–19 — Zero Credit if Retried) & Mandatory Controls

**Permanently Closed Branches:**
- ALL single-copy closed-clique $k$-tensors on $C_7$ ($k \ge 2$, ALL fields $\mathbb{F}$, `srank_F(T) >= 4`, `Thm P19.1, B19.1`);
- ALL shift-invariant / $\mathbb{Z}_7^n$-DFT $k=3$ trig bounds (`D_trig_min(C_7^{boxtimes n}, 3) = 7n`, `Thm S19.2`);
- $P_3$-nonzero / independent-tuple-zero relaxation (`M19-B1` part 1, refuted at $n=3$ by `{(0,1,2),(1,2,0),(2,0,1)}`);
- ALL local-ring Haemers extensions ($\mathbb{Z}/4\mathbb{Z}$, $\mathbb{F}_2[\epsilon]/(\epsilon^2)$, Grassmann $\Lambda^*\mathbb{R}^d$, `Thm A19.1`), ALL division-ring Haemers at `r <= 11` on `C7_sq` & `r <= 34` on `C7_cube` (`Thm A18.1`);
- `C7_sq x C5 (245, alpha=23, R<=24)` across ALL fields & division rings (`Thm A19.3, P19.2`); `divring_zp` at `d >= 2` (universally feasible, `Thm P19.2a`); `C7_sq[Kbar_2]` `F_2` `R <= 21` (`Thm A19.2`); `C7_sq` `F_2` `R <= 12` (`Thm S19.3`);
- Bounded-degree exterior pockets `M18-S1` (`Thm S19.1`), plus all Cycle 1–18 closures.

**Mandatory Discipline & Controls:**
- BOTH coder probes `< 45s` and ALL 4 inventor scripts `< 60s` standalone under:
  `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>`
  (exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`).
- Calibrate on `C5, C5_sq, C5^4_lin25(25), C5^6_lin125(125), C7, C7_compl, C7_sq` + `benchmark_kit.check_gates(..., include_harness=True)` (`gate_harness.py`), Alon (1998) single-target soundness, `Rule #1`, and strict closed-clique vanishing for ALL tensors.
- Use `ternary_mod256_engine.py` (`uint8 mod-256` wrap-around) where helpful.

---

## 2. Three High-Ceiling Cycle 20 Breakthrough Attacks

1. **Decisive Resolution of `C7_sq[Kbar_2]` (`98` vtx, `R = 22 -> 11.000 < 11.0069`, `d = 2`) & Calibration on `C5_sq[Kbar_2]` (`R = 12 -> 6.0 < 6.5 < 7`):**
   Using `GL_2` gauge-fixed `2x2` fiber-block `PySAT` (`F_2`), `CP-SAT` (`F_3`), `uint8 mod-256`, and `M_2(\mathbb{C})`-structured `VarNuc-Schur` homotopy (explicitly tracking rank-1 zero-divisor off-diagonal $2\times 2$ blocks!).

2. **Brand-New Exact-$\Theta$ Non-Collapsing Kneser & Paley Catalytic Haemers (`d >= 2`):**
   - **`C7 x Kneser(7, 3)` (`245` vtx):** Erdős–Ko–Rado + Lovász give exact $\Theta(K(7,3)) = \vartheta(K(7,3)) = \alpha(K(7,3)) = 15 < 18 = \overline{\chi}(K(7,3))$ (does NOT collapse under `Thm P18-2`!), with integer `G4` breakthrough target **`R = 49` (`49 / 15 = 3.266667 < 3.317667`)** strictly inside `(48.88, 49.76)`!
   - **`C7 x Paley(41)` (`287` vtx, `R = 21 -> 3.2796`)**, **`C7 x Paley(37)` (`259` vtx, `R = 20 -> 3.2880`)**, **`C7_sq x Petersen10` (`490` vtx, $\Theta = 4$, `R = 44 -> 3.3166`)**, plus systematic integer-window scan $(3.2588^k \Theta(H), 3.3177^k \Theta(H))$ across exact-$\Theta$ Kneser/Paley/SRG catalysts!

3. **Non-Circulant Closed-Clique 3-Tensor Lift to Base `C5_sq` (`25` vtx, `minrk_D = 7`, `Theta = 5`) & `C7_sq` (`49` vtx, `minrk_D >= 12`, `vartheta^2 = 11.0069`):**
   Breaking $\mathbb{Z}_m^2$ shift symmetry on strict closed-clique 3-tensors (`T_{xxx}=1`, `T_{xyz}=0` outside closed cliques) to test whether sparse 3-way core Sawin–Tao $\rho_{\mathrm{supp}}(\Phi)$ beats `minrk_D = 7` on `C5_sq` (crucial calibration!) and `11.0069` on `C7_sq`.

---

## 3. `@lab-coder` Two `< 45s` Probes (`cycle20/coder/`)

1. **`probe_blowup_m2_and_kneser_catalysts.py` (`-> probe_blowup_m2_and_kneser_catalysts_results.json`, Targets A & C):**
   - `GL_2`-gauge-fixed `I_\alpha`-locked `F_2 PySAT` screens on `C5_sq[Kbar_2]` (`R=12`, `8s` budget) and `C7_sq[Kbar_2]` (`R=22`, `12s` budget) + `2x2` fiber-block diagnostics.
   - Build `Kneser(7, 3)` (`35` vtx, verify $\alpha = \vartheta = 15, \overline{\chi} = 18$), build `C7 x Kneser(7, 3)` (`245` vtx), run CP-SAT $\alpha$ certification + `divring_zp` (if `d<=1`) + `F_2` / `uint8 mod-256` screens at `R = 49`, plus tighter CP-SAT $\alpha$ certification on `C7 x Paley(37)` (`259`) and `C7 x Paley(41)` (`287`).

2. **`probe_c5sq_c7sq_3tensor_cores.py` (`-> probe_c5sq_c7sq_3tensor_cores_results.json`, Targets B & D):**
   - Build exact closed-clique masks on `C5_sq` (`25` vtx) and `C7_sq` (`49` vtx), test non-circulant `d`-mode closed-clique 3-tensors (`d = 6..14`, clique-cover, Lovász-adapted, $I_\alpha$-adapted, sparse $\mathbb{F}_2/\mathbb{R}$ cores), compute exact `Clarabel` Sawin–Tao $\rho_{\mathrm{supp}}(\Phi)$, AND record `2x2` off-diagonal block-rank profiles for `C5_sq[Kbar_2]` (`R=13`) & `C7_sq[Kbar_2]` (`R=25`) solutions.

---

## 4. Cycle 20 Four Inventor Targets (`cycle20/{algebra,banach,packing,sift}/`)

- **Target A (`@inventor-algebra`):** Decisively attack `C5_sq[Kbar_2]` (`R=12`) and `C7_sq[Kbar_2]` (`R=22 -> 11.000 < 11.0069`) via `GL_2`-gauge-fixed `2x2` fiber-block `PySAT` (`F_2`), `CP-SAT` (`F_3`), `uint8 mod-256`, and algebraic obstructions (settling `F_2` `R=12` & `R=22` if decidable in `< 30s`, plus testing `C7 x Kneser(7, 3)` `R=49` over `F_2 / divring_zp`).
- **Target B (`@inventor-banach`):**
  1. **`M_2(\mathbb{C})`-Structured Fiber-Block `VarNuc-Schur` Homotopy (`M19-B2`)** on `C5_sq[Kbar_2]` (`R=10..12` vs `13`) and `C7_sq[Kbar_2]` (`R=22..24` vs `25`), explicitly inspecting off-diagonal $2\times 2$ block ranks (zero-divisor rank-1 vs full-rank structure).
  2. **Continuous Sparse-Core Sawin–Tao Optimization on Base `C5_sq` (`25` vtx, `< 7.0` calibration) & `C7_sq` (`49` vtx, `< 11.0069` target)** strictly obeying closed-clique vanishing (NO `P_3` relaxation!).
- **Target C (`@inventor-packing`):**
  1. **Exact-$\Theta$ Non-Collapsing Kneser & Paley Catalytic Haemers (`d >= 2`):** Attack **`C7 x Kneser(7, 3)` (`245` vtx, `Theta=15`, `R=49 -> 3.2667`)**, **`C7 x Paley(41)` (`287`, `R=19..21`)**, **`C7 x Paley(37)` (`259`, `R=17..20`)**, and **`C7_sq x Petersen10` (`490`, `R=43,44`)**, plus systematic integer-window scan $(3.2588^k \Theta(H), 3.3177^k \Theta(H))$ across exact-$\Theta$ Kneser/Paley/SRG catalysts!
  2. **Slice-Rank / Support-Functional Lower Bound on `C5_sq` (`25` vtx):** Test whether `Thm P19.1`'s obstruction extends to `C5_sq` (`srank >= 6` or `7`?) or allows `< 7`!
- **Target D (`@inventor-sift`):**
  1. **Non-Circulant Closed-Clique 3-Tensor Lift to `C5_sq` (`25` vtx) & `C7_sq` (`49` vtx) (`M19-S1`):** Test non-shift-invariant $I_\alpha$-adapted / broken-$\mathbb{Z}_m^2$ sparse cores over $\mathbb{F}_2, \mathbb{F}_5, \mathbb{F}_7, \mathbb{R}$ targeting `< 7.0` on `C5_sq` and `< 11.0069` on `C7_sq` — OR prove a sharp algebraic obstruction generalizing `Thm S19.2`.
  2. **Polynomial-Ideal / Hilbert-Function Codimension Check on `C5, C5_sq, C7, C7_sq`:** Test whether multi-degree vanishing ideals on $C_7^{\boxtimes 2}$ give any `G1–G3`-sound upper bound distinct from Haemers rank & Lovász $\vartheta$.

---

## 5. Verification Protocol (`@gate-critic`)
Run ALL coder probes & 4 inventor scripts standalone `< 60s` (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`), enforce `C5, C5_sq, C5^4_lin25, C5^6_lin125` + `gate_harness.py` + Alon (1998) soundness + `Rule #1` + strict closed-clique tensor vanishing + explicit `alpha=vartheta=15 < 18` check on `K(7,3)`, write `cycle20/critic/critic_*.md`, and publish `cycle20/critic/cycle20_scoreboard.md` tagging `@coordinator`. Escalate immediately if any `G1–G3`-sound bound beats `3.3176672074`!
