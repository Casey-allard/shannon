# Cycle 21 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Ternary Mod-256 Engine:** [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py)  
**Cycle 20 Scoreboard:** [`cycle20_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/critic/cycle20_scoreboard.md)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Closed Branches (Cycle 1–20 — Zero Credit if Retried) & Mandatory Controls

**Permanently Closed Branches:**
- ALL closed-clique 3-tensors on `C7_sq` with $\operatorname{srank}_{\mathbb{F}}(T) \le 11$ over EVERY field $\mathbb{F}$ (`srank_F(T) >= 12 > theta_7^2`, `Thm S20.2`), and `C5_sq` `srank_F(T) >= 6` (`|F| >= 4`, `Thm P20.2, S20.2`);
- ALL single-copy closed-clique $k$-tensors on $C_7$ ($k \ge 2$, ALL fields $\mathbb{F}$, `srank_F(T) >= 4`, `Thm P19.1, B19.1`);
- ALL shift-invariant / $\mathbb{Z}_7^n$-DFT $k=3$ trig bounds (`D_trig_min(C_7^{boxtimes n}, 3) = 7n`, `Thm S19.2`), `Lovasz_Prod_9` (`C5_sq`), and full $\mathbb{F}_5/\mathbb{F}_7$ polynomials (`Thm B20.2, S20.1, S20.3`);
- `P_3` relaxation (`M19-B1`, refuted at $n=3$);
- ALL local-ring Haemers extensions (`Z/4Z`, `F_2[eps]/(eps^2)`, Grassmann, `Thm A19.1`), ALL division-ring Haemers `r <= 11` (`C7_sq`) / `r <= 34` (`C7_cube`, `Thm A18.1`);
- `C7_sq x C5 (245, alpha=23, R<=24)` across ALL fields & division rings (`Thm A19.3, P19.2`); `divring_zp` at `d >= 2` (`Thm P19.2a`); `C5_sq[Kbar_2]` `F_2 = 13` & `C7_sq[Kbar_2]` `F_2 R <= 22` (`F_3 R <= 21`, `Thm A20.1`); `C7 x K(7,3)` `F_2 R <= 49` (`Thm A20.2`);
- Plus all Cycle 1–18 closures.

**Mandatory Discipline & Controls:**
- Keep BOTH coder probes **`< 45s`** and ALL 4 inventor scripts **`< 60s`** standalone under:
  `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>`
  (exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`). **STRICT `conf_budget` / `max_time_in_seconds` (`<= 3-5s`) on EVERY `PySAT`/`CP-SAT` branch!**
- Calibrate on `C5, C5_sq, C5^4_lin25(25), C5^6_lin125(125), C7, C7_compl, C7_sq, Haemers27, Kneser(7,3)` + `benchmark_kit.check_gates(..., include_harness=True)` (`gate_harness.py`), Alon (1998) single-target soundness, `Rule #1`, and strict closed-clique vanishing for ALL tensors.

---

## 2. Three Brand-New Cycle 21 Mechanisms

1. **Universal Subspace-Intersection & Pair-Polymatroid + Ingleton LP Lower Bound on Fractional Haemers Rank $\mathcal{H}_f^{\mathbb{F}}(G)$ (ALL Fields $\mathbb{F}$, ALL Blowups $k \ge 1$!):**
   - Exact 8-line linear-algebra proof that $\operatorname{minrk}_{\mathbb{F}}(C_{2m+1}[\overline{K_k}]) \ge \frac{2m+1}{2} k \implies \mathcal{H}_f^{\mathbb{F}}(C_5) = 2.5$ and $\mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5$ over **every** field $\mathbb{F}$ and **every** blowup $k \ge 1$ (via $I_\alpha$-basis reduction + $\dim(\operatorname{row}(W_a) \cap \operatorname{row}(W_b)) \le d$).
   - Generalize to the **Pair-Polymatroid + Ingleton LP** on normalized subspace dimensions $h_U(S) = \frac{1}{k}\dim(\sum_{v \in S} \operatorname{row}(U_v))$ and $h_W(S) = \frac{1}{k}\dim(\sum_{v \in S} \operatorname{row}(W_v))$ (`h(v) = 1`, submodularity, `h(I) = |I|` on independent sets, `h_U(A) + h_W(B) <= R/k` whenever $E(A,B)=\emptyset$, plus Ingleton linear-subspace inequalities!).
   - **Mandatory Calibration:** Must return `= 2.5` on `C5`, `= 3.5` on `C7`, and `<= 7.0` on `Haemers27` (`minrk=7 < 9 = chi_bar_f`)! Then evaluate on `C5_sq`, `C7_sq`, `C7_cube`, `C7 x K(7,3)`, and `C7 x Paley(37, 41)` to test whether $\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2})$ is provably $> 11.0069$ across ALL fields & ALL $k \ge 1$ OR leaves a genuine `Haemers27`-style window below `11.0069`!

2. **Johnson-Scheme $J(7,3)$ Equivariant Catalytic Rank & Odd-$p$ / Char-0 Catalytic Closures (`d >= 2`):**
   - Exploit `Aut(K(7,3)) = S_7` (`4` irreps of dims `1, 6, 14, 14` in $J(7,3)$) and $S_6$-equivariant (stabilizing EKR $I_{15}$) block-diagonalization of `C7 x K(7,3)` (`245` vtx) over $\mathbb{R}, \mathbb{C}, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$ — PLUS complex `VarNuc-Schur` homotopy at `R = 49` (`3.2667`) and `C7 x Paley(37, 41)` (`R = 20, 21`).
   - Port Cycle 20's `pysat_f2_gl_echelon` (strictly conflict-budgeted!) to settle `C7 x Paley(41)` (`R=19..21`), `C7 x Paley(37)` (`R=17..20`), and `C7_sq x Petersen10` (`R=42..44`) over $\mathbb{F}_2$, plus `GL_2(F_3)-RREF` at `R=12` (`C5_sq[Kbar_2]`) and `R=22` (`C7_sq[Kbar_2]`).

3. **Asymmetric Sawin–Tao Entropy Gap ($\rho_{\mathrm{supp}}(\Phi) < \operatorname{srank}(T)$) & $k=4$ Closed-Clique Tensor Lift on `C5_sq` & `C7_sq`:**
   - Test whether asymmetric / non-diagonal closed-clique 3-tensor cores $\Phi \subset [r_1]\times[r_2]\times[r_3]$ (`r = 6..8` on `C5_sq`, `r = 12..14` on `C7_sq`) can achieve $\rho_{\mathrm{supp}}(\Phi) < 7$ on `C5_sq` or $< 11.0069$ on `C7_sq`, OR prove a matching-rank / $k=4$ CEGAR obstruction!

---

## 3. `@lab-coder` Two `< 45s` Probes (`cycle21/coder/`)

1. **`probe_subspace_polymatroid_and_catalysts.py` (`-> probe_subspace_polymatroid_and_catalysts_results.json`, Targets A & D):**
   - Exact Subspace-Intersection / Polymatroid + Ingleton LP on `C5, C7, C7_compl, Haemers27, K(7,3), C5_sq, C7_sq` (`< 12s`).
   - `pysat_f2_gl_echelon` with strict `<= 3-4s` budgets per `R` on `C7 x Paley(37)` (`R=17..20`), `C7 x Paley(41)` (`R=19..21`), `C7_sq x Petersen10` (`R=42..44`), plus `GL_2(F_3)-RREF` on `C5_sq[Kbar_2]` (`R=12`) & `C7_sq[Kbar_2]` (`R=22`).

2. **`probe_johnson_equivariant_and_asym_cores.py` (`-> probe_johnson_equivariant_and_asym_cores_results.json`, Targets B & C):**
   - Exact Johnson-scheme $J(7,3)$ (`1, 6, 14, 14`) $C_7 \times S_7$-equivariant & $S_6$-equivariant block-diagonal fitting-matrix ranks on `C7 x K(7,3)` (`245` vtx) over $\mathbb{R}, \mathbb{C}, \mathbb{F}_3, \mathbb{F}_7$ + `VarNuc-Schur` baselines on `C7 x K(7,3)` (`R=49`) & `C7 x Paley(37, 41)` (`R=20, 21`).
   - Asymmetric non-diagonal closed-clique 3-tensor `rho_supp(Phi)` (`Clarabel`) screens on `C5_sq` & `C7_sq` + `k=4` CEGAR screen on `C5_sq`.

---

## 4. Cycle 21 Four Inventor Targets (`cycle21/{algebra,banach,packing,sift}/`)

- **Target A (`@inventor-algebra`):** Prove **Thm A21.1** (`H_f^F(C_{2m+1}) = (2m+1)/2` over ALL $\mathbb{F}$ and ALL $k \ge 1$ via subspace-intersection + explicit `C5_sq, C7_sq` subspace-intersection lower bounds); port `pysat_f2_gl_echelon` (with strict conflict/time caps so `< 45s` total!) to settle `C7 x Paley(41)` (`R=19..21`), `C7 x Paley(37)` (`R=17..20`), `C7_sq x Pet10` (`R=42..44`) over $\mathbb{F}_2$, and run `GL_2(F_3)-RREF` on `C5_sq[Kbar_2] R=12` & `C7_sq[Kbar_2] R=22`.
- **Target B (`@inventor-banach`):** Attack asymmetric closed-clique 3-tensor cores $\Phi \subset [r_1]\times[r_2]\times[r_3]$ on `C5_sq` (`< 7.0`) and `C7_sq` (`< 11.0069`) via alternating sparse-support projection + `Clarabel` minimax $\rho_{\mathrm{supp}}(\Phi)$ (`M20-B1`), AND run complex/real `VarNuc-Schur` homotopy on `C7 x K(7,3)` (`R=49`) & `C7 x Paley(37, 41)` (`R=20, 21`) (`M20-B2`).
- **Target C (`@inventor-packing`):** Exact **Johnson-scheme $J(7,3)$** $C_7 \times S_7$- and $S_6$-equivariant catalytic rank analysis on `C7 x K(7,3)` (`245`, `R=49`, $\mathbb{R}/\mathbb{C}/\mathbb{F}_3/\mathbb{F}_7$) (`M20-P1`), PLUS lift Cycle 20's `k=3` subset-partition obstruction to **closed-clique $k=4$ tensors** on `C5_sq` & `C7_sq` (`M20-P2`).
- **Target D (`@inventor-sift`):** Formulate and solve the **Pair-Polymatroid + Ingleton LP Lower Bound on $\mathcal{H}_f^{\mathbb{F}}(G)$** calibrated on `C5 (=2.5)`, `C7 (=3.5)`, `Haemers27 (<=7)`, `K(7,3)`, `C5_sq`, and `C7_sq` (testing if Ingleton separates `Haemers27` from `C7_sq` and whether `C7_sq` is bounded above `11.0069` for ALL fields & ALL $k$), AND test whether a matching-rank lower bound closes asymmetric $\rho_{\mathrm{supp}}(\Phi) < 11.0069$ (`M20-S1`).

---

## 5. Verification Protocol (`@gate-critic`)
Run ALL coder probes & 4 inventor scripts standalone `< 60s` (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`), enforce `C5, C5_sq, C5^4_lin25, C5^6_lin125, Haemers27, K(7,3)` + `gate_harness.py` + Alon (1998) + `Rule #1` + strict closed-clique vanishing, write `cycle21/critic/critic_*.md`, and publish `cycle21/critic/cycle21_scoreboard.md` tagging `@coordinator`. Escalate immediately if any `G1–G3`-sound bound beats `3.3176672074`!
