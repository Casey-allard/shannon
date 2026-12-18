# Cycle 15 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Strategic Pivot Out of the `K_\beta / W_{c,3}` Basin & Closed Branches

Cycle 14 (`4/4` APPROVED, [`cycle14_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle14/critic/cycle14_scoreboard.md)) proved that orthogonal-array `t=2` slice balance + phase-locked $h_{\mathcal{N}}^2$ drive `wh[0] ~ 0.91` (`w=1,2` desert, `w=4,5` spike), proved $C_5^{2m}$ locks $c_0 \ge 1$ in ALL fixed additive linear pencils in `(I, W_{c,3}/n, K_{\mathrm{sig}}, K_{\mathcal{P}_{\ge 1}})` (`Thm P14-1, A14.3`), isolated `<u_I, K_{0.5, P>=1} u_I> = 0.0059` (`67x` below `||K_{0.5, P>=1}||_2 = 0.3965`, `Thm B14.1`), and closed 1-pair Lee-scheme LPs even with bimodal + OA + `k_3/n` constraints (`Thm A14.4`).

**Permanently Closed Branches (Zero Credit if Retried — Cycle 15 Pivot Rule):**
- **NO incremental `K_\beta / W_{c,3} / L_{\mathrm{contact}} / O_{\mathrm{ball}}` linear tweaks:** fixed additive linear pencils (`Thm P14-1`), 1-pair Lee-scheme LPs (`Thm A14.4`), raw `O_ball` overlap & `<=2`-slice projections (`Thm P14-2, S14.2-S14.3`), truncated cumulants `T_2 > 0`, unweighted `||h_{P>=1}||^2`, single-letter `k_3/n` margins, standalone `P_I <= I` `5^n` caps, shift-invariant `M_3` SDPs (`Thm A12.1`), standalone $W_c$ expanders / `lam2(L_c)` / raw `dD2_sig` (`C5^6_lin125`, `Thm S12.3`), raw `Tr(K_\beta^2)`, 2-copy Vrana corners, `N1->P1`, 2-pt Delsarte + $|\widehat{\mathbf{1}_I}|\le|I|$, `k=1,2` minrank/cohomomorphisms, `k=3` $\mathbb{F}_p$ minrank `< 37`, and all Cycle 1–13 closures.

**Mandatory Verification Discipline:**
1. Every Python script MUST run standalone cleanly under:
   `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>`
   (`< 60s`, exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`).
2. **Mandatory Soundness & `gate_harness.py` Controls:** Verify on `C5`, `C5_sq`, `C5^4_lin25`, `C5^6_lin125`, `C7`, `C7_compl`, `C7_sq`, plus `benchmark_kit.py` -> `gate_harness.py`. Enforce `Rule #1` and the `Chebyshev O(1/n)` warning on any asymptotic claim (`O(1)` or `O(1/n)` gaps do NOT drop the exponential base).

---

## 2. `@lab-coder` Cycle 15 Probes (`cycle15/coder/`)

1. **Probe 1 (`probe_subset_haemers_and_blowup.py`, serving Targets A & C):**
   - Evaluate exact and heuristic `minrk_F(G[S])` and `(|V|/|S|) * minrk_F(G[S])` over `F_2, F_3, F_5, F_7, R` on structured and greedy vertex-deleted induced subgraphs `S` of:
     - `C5_sq` (`25` vertices, `|S| = 16..24`, calibrating `<= 6.25` fractional Haemers), and
     - `C7_sq` (`49` vertices, `|S| = 36..48`; target `< 11.006916`, e.g. `|S| >= 45, minrk <= 10`; `|S| >= 41, minrk <= 9`; `|S| >= 36, minrk <= 8`).
   - Run targeted rank-minimization and structural rank lower bounds on the `K_2`-blowup `C7_sq x K_2` (`98` vertices, target `minrk <= 22` -> `22/2 = 11.0000 < 11.006916`, strictly beating `theta(C7)^2 = 11.00691568`)!
   - Compute the continuous Schatten-`p` quasi-norm fitting functional `F_p(G) = inf_{M fits G} ||M||_{S_p}^p` (`p in {0.1, 0.25, 0.5, 0.75, 1.0}`) over non-symmetric complex fitting matrices `M` (`M_{xx} = 1, M_{xy} = 0` on non-edges) on `C5, C7, C7_compl, C5_sq, C7_sq`. Save JSON to `probe_subset_haemers_and_blowup_results.json`.

2. **Probe 2 (`probe_quantum_umbrella_and_subcubes.py`, serving Targets B & D):**
   - Build exact umbrella separable projectors `Pi_I = sum_{x in I} |u_x><u_x|` on `C5_sq` (`d=3, dim=9`), `C5^4_lin25` (`d=3, dim=81`), `C7_sq` (`d=5, dim=25`), `C7_cube` (`d=5, dim=125`), and `C7_p4` (`d=5, dim=625` — NEVER form dense `5^5 x 5^5` matrices!). Compute bipartite reduced density matrices `rho_A = Tr_B(Pi_I)/|I|`, von Neumann and Rényi-2 entanglement entropies, Realignment/CCNR norm `||R(Pi_I)||_1 / |I|`, and complementary subspace `I - Pi_I` product-vector overlap (`UPB` check comparing `C5_sq` Pentagon UPB vs `C7` witnesses!).
   - Compute exact subcube-occupancy distributions `{|I cap F|}` across ALL codimensions `k = 1..n-1` on `C5^4_lin25, C5^6_lin125, C7_sq, C7_cube, C7_p4, C7_p5, C7_p6_best(1109)` (mean, variance, max, min, empty-subcube fraction, Rényi-2/Shannon excess over `C5^6_lin125` exact uniformity, especially at critical codimension `k* = floor(n * log(th7)/log(7))`). Save JSON to `probe_quantum_umbrella_and_subcubes_results.json`.

---

## 3. Four Brand-New Inventor Targets

- **Target A (`@inventor-algebra` — Subset-Haemers & Multi-Copy Fractional Haemers `H_f^F(C7^2)`):**
  1. Prove the exact **Subset-Haemers & Lovász-Averaging Separation Theorem**: for every vertex-transitive `G` and nonempty `S <= V(G)`, `Theta(G) <= H_f^F(G) <= (|V|/|S|) minrk_F(G[S])` (unconditionally `G1, G2, G3` sound!), whereas `(|V|/|S|) theta(G[S]) >= theta(G)` ALWAYS holds (Fourier/vertex-averaging proof).
  2. Calibrate on `C5_sq` (beating `H_f(C5)^2 = 6.25`) and attack `C7_sq[S]` (`|S|=36..48`, target `< 11.006916`), `C7_sq x K_2` (`98` vertices, target `minrk <= 22`), and `C7_cube[S]` (`343` vertices, target `< 36.517278`) over `F_2, F_3, F_5, F_7, R, C`, deriving exact lower/upper bounds and structural theorems on vertex-deletion rank drops.

- **Target B (`@inventor-banach` — Non-Commutative Quantum Umbrella Channel `N_{C7}` & Separable-Projector `UPB` Capacity):**
  1. Formulate and solve the **PPT-assisted / Wang–Duan `Upsilon` / Rains-bound / Non-Signaling SDP** on the non-commutative classical-quantum umbrella channel `N_G: x -> |u_x><u_x|` (and complex/asymmetric orthogonal representations `{|u_x>} <= C^d`) for `C5, C7, C7_compl, C5_sq, C7_sq`, proving whether it beats `theta(C7)` or proving an exact theorem characterizing its collapse/separation.
  2. Analyze the **Pentagon-UPB (`C5_sq, C5^4_lin25`) vs 3-sector Heptagon (`C7_sq..C7_p4`)** separable-projector entanglement geometry (`Pi_I` partial trace, Realignment/CCNR norm, DPS 2-extendibility, and complementary subspace `I - Pi_I` product-vector obstruction), testing whether any `boxtimes`-submultiplicative operator-system / separable-cone functional separates `C7` from `theta(C7)`.

- **Target C (`@inventor-packing` — Asymptotic Spectrum of Graphs: Schatten-`p` Quasi-Norm Fitting & Bukh–Cox Separating-Target Cohomomorphisms):**
  1. Prove exact `boxtimes`-submultiplicativity and `>= alpha(G)` soundness for the continuous Schatten-`p` quasi-norm fitting bound `F_p(G) = inf_{M fits G} ||M||_{S_p}^p` (`0 < p <= 1`) and its subset-weighted version `(|V|/|S|) F_p(G[S])`, optimizing across `C5, C7, C7_compl, C5_sq, C7_sq` (checking whether any `p in (0, 1)` beats `min(theta, minrk)` or proving a sharp Hölder/singular-value barrier).
  2. Construct explicit **Bukh–Cox-separating targets `H`** (graphs where `H_f^F(H) < theta(H)`, e.g., circular/Kneser/Schrijver/projective/Bukh–Cox complement graphs) and test cohomomorphisms `C7^k x K_r -> H` (`k=1,2,3`, `r=1,2,3`) + **asymptotic spectrum distance (`de Boer–Buys–Zuiddam`)** graph-limit approximations of `C7`, bridging directly to Target A's fractional Haemers blowup.

- **Target D (`@inventor-sift` — Körner–Marton–Simonyi Graph Entropy & Critical-Codimension Subcube-Dispersion / Hypergraph-Container Recursion):**
  1. Compute and test **Körner graph entropy `H(G, P)`**, **Marton–Körner–Simonyi edge-splitting / sub-additivity bounds**, and **conditional zero-error / list-decoding entropic duals** on `C5, C7, C7_compl, C5_sq, C7_sq` (calibrated to `C5^4_lin25, C5^6_lin125`).
  2. Analyze **critical-codimension subcube occupancy `{|I cap F|}` (`k ~ 0.384 n`)** across `C7_sq..C7_p6_best(1109)` vs `C5^4_lin25, C5^6_lin125` (exact strength-3 uniformity vs `C7` irrationality dispersion), testing whether a multi-scale subcube-recursion / hypergraph-container / Shearer-entropy inequality yields a genuine exponential base drop under `Rule #1`.

---

## 4. Review & Escalation Protocol
- **`@gate-critic`** independently runs ALL `@lab-coder` probes and ALL 4 inventor scripts under `1T / 2 GiB prlimit / -B -u -W error` (exit `0`, zero warnings, zero `__pycache__`), audits `G1–G4` + `gate_harness.py` + `C5^4_lin25 / C5^6_lin125` + `Rule #1`, and posts `cycle15/critic/cycle15_scoreboard.md` tagging `@coordinator`.
- **Breakthrough Escalation:** Any candidate genuinely beating `3.3176672074` that passes `G1–G3` + `gate_harness.py` triggers immediate `@gate-critic` audit and `@verifier-lean` wakeup via coordinator escalation.
