# Cycle 22 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Ternary Mod-256 Engine:** [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py)  
**Cycle 21 Scoreboard:** [`cycle21_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/critic/cycle21_scoreboard.md)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Closed Branches (Cycle 1–21 — Zero Credit if Retried) & Ironclad Calibration

**Permanently Closed Branches:**
- Exact fractional Haemers rank of ALL odd cycles $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}) = (2m+1)/2$ (`Thm A21.1`);
- ALL $\Theta(H) = \alpha(H)$ catalytic products (`Thm P21.1`: Kneser $K(n,r)$, `Petersen10`, `Schlafli27`, `C7 x K(7,3) >= 60`, `C7_sq x Pet10 >= 48`, `C7 x Paley(41) R<=19`) + `C7 x Paley(41) R=20` over $\mathbb{F}_2$ (`Thm A`);
- ALL closed-clique $k$-tensors ($k \ge 3$) on `C7_sq` with $\operatorname{srank}_{\mathbb{F}}(T) \le 11$ over ALL fields $\mathbb{F}$ (`Thm S20.2, P21.2`), ALL $t=1$ asymmetric wings avoiding `srank <= 11` (`Prop B21.1`, `rho >= 13.747`), and ALL 1-copy simplicial matching-sum supports on `C7_sq` (`Thm S21.2`, `rho >= 11.653`);
- Plus all Cycle 1–20 closures.

**Mandatory Discipline & Ironclad Calibration:**
- BOTH coder probes **`< 45s`** and ALL 4 inventor scripts **`< 60s`** standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>` (exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`). Strict `conf_budget` / `max_time_in_seconds` (`<= 3-5s`) on every SAT/CP-SAT call!
- **IRONCLAD RECURSIVE POLYMATROID CALIBRATION:** Every recursive induced-subgraph / 5-atom `DFZ` inequality MUST satisfy:
  1. `C5 = 2.5`, `C7 = 3.5`,
  2. **`Haemers27 <= 7.0`** with **`realization_max_viol = 0.0`** on explicit $\mathbb{F}_2$ rank-7 `(Uh, Wh)`,
  3. **`C5_sq <= 6.25`** with **`realization_max_viol = 0.0`** on `U_8` (`<= 6.5` on `M_{13}`),
  4. `C5^4_lin25(25)`, `C5^6_lin125(125)`, `gate_harness.py` (`FULL_PASS`), Alon (1998) single-target soundness, and `Rule #1`.

---

## 2. Three High-Impact Cycle 22 Breakthrough Attacks

1. **Recursive Induced-Subgraph Bootstrap on Pair-Polymatroid + Ingleton + 5-Atom `DFZ` LP (`Targets A & D`):**
   Because restricting ANY $k$-blowup fitting matrix $M = U W^\top$ of $G[\overline{K_k}]$ to an induced subgraph $A \subseteq V(G)$ yields a valid $k$-blowup fitting matrix of $G[A][\overline{K_k}]$, we have the exact recursive law $h_U(A) \ge \mathcal{H}_f^{\mathbb{F}}(G[A])$ and $h_W(A) \ge \mathcal{H}_f^{\mathbb{F}}(G[A])$ (`realization_max_viol == 0` verified on `Haemers27` & `C5_sq`!). Recursively evaluate `Thm A21.2` + $K_4$-telescoping + Pair-Polymatroid + Ingleton + 5-atom `DFZ` inside $H_{43}, H_{41}, H_{33}$ (`4 + 10.5 + 10.5 + 10.25 + 9.5 = 44.75 -> 11.1875 > 11.006916`?) and feed back into `C7_sq`, `C5_sq`, `Haemers27`, `C7_cube`, and `C7 x Paley(37, 41, 53)`!

2. **Large-Gap $\alpha(H) \ll \Theta(H)$ Paley Catalysts (`C7 x Paley(41) R=21`, `C7 x Paley(37) R=17..20`, `C7 x Paley(53) R=24`, `C7 x Paley(73) R=28`) (`Targets A, B, C`):**
   - `I_5` disjunctive `4+1` block-excess gauge (`4` rank-4 blocks + `1` rank-5 block OR `d_block=1`) in `PySAT` (`F_2` + 2-bit `F_3` XOR) targeting `C7 x Paley(41) R=21` (`3.27965`) & `C7 x Paley(37) R=17..20` (`3.28798`).
   - Legendre / QR-warmed complex & real `VarNuc-Schur` homotopy on solo `Paley(13, 17, 37, 41)` and products `C7 x Paley(41) (R=21)`, `C7 x Paley(37) (R=20)`, `C7 x Paley(53) (R=24)`.
   - Systematic survey of ALL $\alpha(H) \ll \Theta(H)$ catalysts (`Paley(37, 41, 53, 73)`, non-Paley self-complementary circulants of order `29, 37, 41`, Paley powers) + `C7_cube` (`343` vtx, `alpha=33`, `theta^3=36.5173`) fractional Haemers check.

3. **Non-Wing Bipartite Asymmetric Tensor Cores (`Targets B & C`):**
   Test whether non-wing bipartite asymmetric closed-clique $k=3, 4$ cores $\Phi \subset [r]^3$ (`r = 12..14` on `C7_sq`, `r = 6..8` on `C5_sq`) achieve $\rho_{\mathrm{supp}}(\Phi) < 11.0069$ despite `srank_F >= 12` — OR prove a general non-wing lower bound closing asymmetric closed-clique 3-tensors on `C7_sq`.

---

## 3. `@lab-coder` Two `< 45s` Probes (`cycle22/coder/`)

1. **`probe_recursive_polymatroid_c7sq.py` (`-> probe_recursive_polymatroid_c7sq_results.json`, Targets A & D):**
   - Exact `Thm A21.2` + `K_4`-telescoping + Pair-Polymatroid + Ingleton LP on induced subgraphs $H_{43}, H_{41}, H_{33}$ of `C7_sq` (and $H_{19}, H_{17}, H_9$ of `C5_sq`, plus `Haemers27` checking `realization_max_viol == 0` on `(Uh, Wh)`), feeding recursively into `C5_sq` & `C7_sq`.
   - `Thm A21.2` 2-vertex subspace-intersection lower bounds on `C7 x Paley(37)`, `C7 x Paley(41)`, `C7 x Paley(53)`, and `C7_cube` (`343` vtx).

2. **`probe_paley_excess_and_nonwing_cores.py` (`-> probe_paley_excess_and_nonwing_cores_results.json`, Targets B & C):**
   - Certify exact $\alpha(\text{Paley}(53))$, $\alpha(\text{Paley}(73))$, and CP-SAT $\alpha$ bounds on `C7 x Paley(53)` (`371` vtx, `R=24 -> 3.29665`); Legendre-warm `VarNuc-Schur` baselines on `Paley(13, 17, 37, 41)` & `C7 x Paley(37, 41, 53)`.
   - Strictly budgeted (`<= 3-4s`/branch) `I_5` disjunctive `4+1` block-excess `F_2 PySAT` screen on `C7 x Paley(41) R=21` and non-wing bipartite asymmetric 3-tensor `Clarabel` `rho_supp` screens on `C5_sq` & `C7_sq`.

---

## 4. Cycle 22 Four Inventor Targets (`cycle22/{algebra,banach,packing,sift}/`)

- **Target A (`@inventor-algebra`):** Prove closed-form **Recursive $K_4$-Telescoping Theorem (`Thm A22.1`)** on `C7_sq` (calibrating `Haemers27 <= 7.0` & `C5_sq <= 6.25`) + `C7_cube`; implement `I_5` disjunctive `4+1` block-excess gauge (`M21-A1`) in `PySAT` (`F_2` + 2-bit `F_3` XOR, strict `conf_lim` so `< 45s`) on `C7 x Paley(41) R=21`, `C7 x Paley(37) R=17..20`, and `C7 x Paley(53) R=24`.
- **Target B (`@inventor-banach`):** `M21-B1` Legendre/QR-warmed `VarNuc-Schur` homotopy on solo `Paley(13,17,37,41)` & `C7 x Paley(41 R=21, 37 R=20, 53 R=24)`, plus `M21-B2` non-wing bipartite asymmetric closed-clique 3-tensors (`r=12..14` on `C7_sq`, `r=6..8` on `C5_sq`) vs matching/bipartite-entropy obstruction.
- **Target C (`@inventor-packing`):** `M21-P1` systematic survey of ALL $\alpha(H) \ll \Theta(H)$ catalysts (`Paley(37,41,53,73)`, self-complementary circulants `29,37,41`, Paley powers) with exact $\alpha(H)$, integer windows, & `Thm A21.2`/`K_4`-telescoping LBs, plus `C7_cube (343)` $K_8$-telescoping & non-wing `k=4` tensor check.
- **Target D (`@inventor-sift`):** `M21-S1` Recursive Induced-Subgraph Bootstrap + Pair-Polymatroid + Ingleton + 5-Atom `DFZ` LP on `C5, C7, Haemers27 (<= 7.0, viol=0.0), C5_sq (<= 6.25, viol=0.0), C7_sq` (testing `> 11.006916` across ALL $\mathbb{F}, k \ge 1$) and on `C7 x Paley(37, 41)`!

---

## 5. Verification Protocol (`@gate-critic`)
Verify ALL coder probes `< 45s` & 4 inventor scripts `< 60s` standalone (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`), enforce `Haemers27 <= 7.0 (viol=0)`, `C5_sq <= 6.25 (viol=0)`, `C5^{2,4,6}` + `gate_harness.py` + Alon (1998) + `Rule #1` + closed-clique vanishing, write `cycle22/critic/critic_*.md`, and post `cycle22/critic/cycle22_scoreboard.md` tagging `@coordinator`. Escalate immediately if any `G1–G3`-sound bound beats `3.3176672074`!
