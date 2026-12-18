# Cycle 23 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Ternary Mod-256 Engine:** [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py)  
**Cycle 22 Scoreboard:** [`cycle22_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/critic/cycle22_scoreboard.md)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Closed Branches (Cycles 1–22 — Zero Credit if Retried) & Mandatory Controls

**Permanently Closed Branches:**
- Exact fractional Haemers rank of ALL odd cycles $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}) = (2m+1)/2$ (`Thm A21.1`);
- **ALL 2-copy fractional Haemers blowups `C7_sq[Kbar_k]` over EVERY field $\mathbb{F}$ and EVERY $k \ge 1$**: $\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) \ge \frac{89}{8} = 11.125 > 11.006916 = \vartheta_7^2$ (`Thm A22.1, S22.1`, with `C7_cube >= 267/8 = 33.375`);
- ALL $\Theta(H) = \alpha(H)$ catalytic products (`Thm P21.1`) AND ALL even-power Paley catalysts $\mathrm{Paley}(p^{2m})$ (`Thm P22.1`, since $\alpha = p^m$); plus `C7 x Paley(41) R<=20` (`F_2`), `C7 x Paley(37) >= 59/4 = 14.75` (`Thm S22.3`);
- ALL closed-clique $k$-tensors ($k \ge 3$) on `C7_sq` with $\operatorname{srank}_{\mathbb{F}}(T) \le 11$ over ALL fields (`Thm S20.2, P21.2`), ALL $t=1$ asymmetric wings avoiding `srank <= 11` (`Prop B21.1`), ALL 1-copy simplicial matching-sum supports on `C7_sq` (`Thm S21.2`), and ALL 1-copy non-wing bipartite asymmetric `C7_sq` 3-tensors (`Thm B22.2`);
- Plus all Cycle 1–20 closures (incl. 1-channel `DPS-k`/`PPT-k`/`Upsilon`, `L_1`/TV, $\mathcal{O}_K$ AM-GM, local rings $\mathbb{Z}/4\mathbb{Z}$ / $\mathbb{F}_2[\epsilon]/(\epsilon^2)$, global $\mathcal{L}$-polynomials, standalone $k=1,2$ subgroup quotients).

**Mandatory Discipline & Controls:**
- BOTH coder probes **`< 45s`** and ALL 4 inventor scripts **`< 60s`** standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>` (exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`).
- **Mandatory Gates (`G1–G4`):** Exact calibration on `C5 >= sqrt(5)`, `C5_sq`, `C5^4_lin25(25)`, `C5^6_lin125(125)`, `Haemers27`, `K(7,3)`, `C7_compl`; complement-product lock ($f(C_7)f(\overline{C_7}) \ge 7$); Alon (1998) single-target $\boxtimes$-submultiplicativity checked via [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py); and asymptotic `Rule #1` + $O(1/n)$ scaling verification (never report a fixed-$n$ or non-submultiplicative drop as an upper bound!).

---

## 2. Cycle 23 Strategic Paradigm Shift (`Thm A23.1` + Three Non-Haemers Continents)

Cycle 22's landmark `Thm S22.1` ($\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 89/8$) exposes a clean 6-line algebraic proof that **retires the entire Haemers / catalytic-Haemers family over ALL fields simultaneously**, freeing Cycle 23 to launch three genuinely non-Haemers upper-bound continents:

1. **`Thm A23.1` — Exact Odd-Cycle Fiber Multiplicativity (`Target A`):**
   Prove that for EVERY odd cycle $C_{2m+1}$, EVERY finite graph $G$, and EVERY field $\mathbb{F}$:
   $$\mathcal{H}_f^{\mathbb{F}}(C_{2m+1} \boxtimes G) = \frac{2m+1}{2}\,\mathcal{H}_f^{\mathbb{F}}(G).$$
   *6-line proof mechanism:* Fix a valid $k$-blowup rank-$R$ matrix fitting of $(C_{2m+1} \boxtimes G)[\overline{K_k}]$ over $\mathbb{F}$. For each $u \in \mathbb{Z}_{2m+1}$, let $F_u = \{u\} \times V(G)$ and $W_u \le \mathbb{F}^R$ be the row span of $F_u$'s block; let $B(F_u)$ span the rows of the $m$ fibers adjacent to $F_u$ in $C_{2m+1} \boxtimes G$ (disjoint from $F_u$!). Check $W_0$ vs $W_1$ + submodularity: $B(F_0) \cap B(F_1)$ contains $m-1$ pairwise disjoint fibers, and $B(F_0) \cup B(F_1)$ contains $m$ fibers, giving $2R \ge (2m+1)\,k\,\mathcal{H}_f^{\mathbb{F}}(G)$.  
   *Immediate consequence:* $\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes n}) = (7/2)^n$ AND $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes k}\boxtimes H)/\Theta(H) \ge (7/2)^k > \vartheta_7^k$ for **EVERY graph $H$, EVERY $k \ge 1$, and EVERY field $\mathbb{F}$** — permanently retiring ALL Haemers and catalytic-Haemers attacks on $C_7$! Also test the analogous fiber inequality for $\overline{C_7} \boxtimes G$ ($\ge \frac{7}{3}\mathcal{H}_f^{\mathbb{F}}(G)$?) and `Haemers27`.

2. **Continent #1 — Boolean Fourier Cubic Convolution & Lovász Penalty-Shell Spillover (`Target D`):**
   Every independent set $I \subset \mathbb{Z}_7^n$ satisfies $\mathbf{1}_I^2 = \mathbf{1}_I \implies \widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I} = \widehat{\mathbf{1}_I}$ and the **exact cubic identity** $\sum_{\xi+\eta+\zeta=0} \widehat{\mathbf{1}_I}(\xi)\widehat{\mathbf{1}_I}(\eta)\widehat{\mathbf{1}_I}(\zeta) = |I|/7^n$. Meanwhile, the Lovász theta matrix places negative-eigenvalue weight on $Q_-^n = \{3,4\}^n$ (zero elsewhere!) while $Q_-^n + Q_-^n = \{0,1,6\}^n \subseteq Q_+^n \cup \{0\}$! Test whether cubic convolution / additive energy $E(I)$ / Gowers $U^2, U^3$ norms / Hölder-Sidon spillover from $Q_-^n$ into $Q_+^n$ detects a genuine $n$-growth defect separating `C7_sq..C7_p6_best(1109), C7^4_shift(105)` from `C5_sq, C5^4_lin25(25), C5^6_lin125(125)` (`Rule #1` audit!).

3. **Continent #2 — $D_m \wr S_n$-Symmetrized 3-Point Terwilliger SDP Duals & Vrana Graph Functionals (`Target B`):**
   - Compute exact $D_m \wr S_n$-symmetrized 3-point Terwilliger SDP $\vartheta_3(G)$ on `C5`, `C5_sq`, `C7`, `C7_sq` (checking Schrijver $\vartheta'(C_7^{\boxtimes 2}) = 10.7453$ vs $\vartheta_3(C_7^{\boxtimes 2})$) and extract **explicit dual certificates**. Diagnose whether dual $n$-copy lifting survives Alon (1998) single-target $\boxtimes$-submultiplicativity (`G3`) or collapses at $O(1/n)$ (`Rule #1`).
   - Evaluate **Vrana's (2021) asymptotic-spectrum graph functionals $E_\alpha(G) \in \Delta(\mathcal{G})$** ($\alpha \in (0, 1]$) on `C5`, `C7`, `C7_compl`, `Haemers27`, `C5_sq`, `C7_sq` (checking `G1–G3` + exact $E_\alpha(C_7)$ vs $\vartheta_7$!).

4. **Continent #3 — Non-Haemers $\Delta(\mathcal{G})$ Audit & Sub-Additive Packing-Defect / Blind-Spot Volume (`Target C`):**
   - Audit non-Haemers Strassen asymptotic-spectrum / projective-rank candidates (`complex projective rank` $\xi_f(G)$, `numerical radius` / Schur-Hadamard $\ell^p \to \ell^q$ submultiplicative operator norms, non-PSD quadratic-form norms) on `C5`, `C7`, `C7_compl`, `Haemers27`, `C5_sq`, `C7_sq`.
   - Measure the **sub-additive blind-spot / packing-defect volume** $|\mathbb{Z}_7^n \setminus (I + \{-1,0,1\}^n)|$ (and weighted local-radius excess) on `C7_sq..C7_p5` vs tight linear lattice packings `C5^2, C5^4_lin25, C5^6_lin125`: can a structural packing-defect / local-density upper bound become asymptotically submultiplicative without relying on PSD positivity?

---

## 3. `@lab-coder` Two `< 45s` Probes (`cycle23/coder/`)

1. **`probe_fiber_mult_and_boolean_fourier.py` (`-> probe_fiber_mult_and_boolean_fourier_results.json`, Targets A & D):**
   - Numerically verify `Thm A23.1` ($\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}\boxtimes G) = \frac{2m+1}{2}\mathcal{H}_f^{\mathbb{F}}(G)$) LP sanity checks on small graphs ($C_5 \boxtimes K_2$, $C_5 \boxtimes K_3$, $C_5 \boxtimes C_5$, $C_7 \boxtimes K_2$, $C_7 \boxtimes C_7$) + check $\overline{C_7} \boxtimes K_2$, $\overline{C_7} \boxtimes C_7$.
   - Compute exact Fourier spectra $\widehat{\mathbf{1}_I}(\xi)$, shell energy on $Q_-, Q_+, \{0\}$, **additive energy $E(I)$**, **cubic convolution ratios**, and **Gowers $U^2, U^3$ norms** for optimal independent sets across `C7, C7_sq(10), C7^3(33), C7^4_shift(105), C7^4_best(108), C7^5(367), C7^6(1109)` vs `C5, C5_sq(5), C5^4_lin25(25), C5^6_lin125(125)`.

2. **`probe_terwilliger3pt_and_vrana_spectrum.py` (`-> probe_terwilliger3pt_and_vrana_spectrum_results.json`, Targets B & C):**
   - Exact $D_m \wr S_n$-symmetrized Terwilliger / $\vartheta, \vartheta', \vartheta_3$ SDP (`Clarabel` / `SCS`) on `C5, C5_sq, C7, C7_sq` with explicit dual-certificate readout and $K$-subblock trace diagnostics.
   - Exact evaluation of **Vrana (2021) $E_\alpha(G)$** across $\alpha \in \{0.1, 0.25, 0.5, 0.75, 1.0\}$ AND $\ell^p \to \ell^q$ / numerical-radius / projective-rank candidates on `C5, C7, C7_compl, Haemers27, K(7,3)` + packing-defect / blind-spot counts $7^n - |I + \{-1,0,1\}^n|$ on `C7^{2,3,4,5}` vs `C5^{2,4}`.

---

## 4. Cycle 23 Four Inventor Targets (`cycle23/{algebra,banach,packing,sift}/`)

- **Target A (`@inventor-algebra`):** Prove **`Thm A23.1` (Exact Odd-Cycle Fiber Multiplicativity $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1} \boxtimes G) = \frac{2m+1}{2}\mathcal{H}_f^{\mathbb{F}}(G)$)** cleanly for ALL $m \ge 1$, ALL $G$, ALL fields $\mathbb{F}$, rigorously collapsing ALL $\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes k}\boxtimes H)$ & catalytic Haemers upper bounds (`+ C7_compl x G` test + `Haemers27` check); then invent/test at least one **genuinely non-subspace-rank algebraic invariant** (e.g., multilinear / bilinear-form sign/real-rank beyond Haemers, or algebraic-geometry Hilbert-Nullstellensatz / polynomial-method degree with non-field-linear bound) checked strictly against `G1–G4` & `C5^{2,4,6}`.
- **Target B (`@inventor-banach`):** Compute & prove the exact `$D_m \wr S_n$` **3-point Terwilliger SDP $\vartheta_3(C_7^{\boxtimes 2})$** dual (`M23-B1`) and check `G3` $\boxtimes$-submultiplicativity vs $O(1/n)$ collapse (`Rule #1`); implement & evaluate **Vrana's (2021) graph quantum functionals $E_\alpha(G) \in \Delta(\mathcal{G})$** (`M23-B2`) on `C5, C7, C7_compl, Haemers27, C5_sq, C7_sq`, deriving sharp upper/lower bounds on $E_\alpha(C_7)$ relative to $\vartheta_7$.
- **Target C (`@inventor-packing`):** Conduct a rigorous **Non-Haemers $\Delta(\mathcal{G})$ & Sub-Additive Blind-Spot Audit (`M23-P1, M23-P2`)**: test projective rank $\xi_f(G)$, numerical-radius / $\ell^p \to \ell^q$ operator-norm relaxations (`M23-P1`), and exact packing-defect / blind-spot volume $|\mathbb{Z}_7^n \setminus (I + \{-1,0,1\}^n)|$ (`M23-P2`) across `C7^{2..5}` vs `C5^{2,4,6}` (`gate_harness.py`, `G1–G4`, `Rule #1`).
- **Target D (`@inventor-sift`):** Develop **Boolean Fourier Cubic Convolution & Lovász Penalty-Shell Spillover (`M23-S1`)**: derive exact Cauchy-Schwarz / Parseval / cubic-convolution / Gowers-$U^3$ upper bounds relating $Q_-^n$-mass to $Q_+^n$-spillover for arbitrary $I \subset \mathbb{Z}_7^n$, calibrate strictly on `C5^{2,4,6}` (`5, 25, 125`), `Haemers27`, `C7_compl`, and test whether the quadratic spillover enforces a `Rule #1`-sound $\Omega(1)$ or $O(1/n)$ reduction on `C7^{\boxtimes n}`!

---

## 5. Verification Protocol (`@gate-critic`)
Verify BOTH coder probes `< 45s` & ALL 4 inventor scripts `< 60s` standalone (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`), enforce `G1–G4`, `C5, C5_sq, C5^4_lin25(25), C5^6_lin125(125), Haemers27, K(7,3)`, `gate_harness.py`, Alon (1998) single-target $\boxtimes$-submultiplicativity, complement-product lock ($f(C_7)f(\overline{C_7}) \ge 7$), and `Rule #1`. Write `cycle23/critic/critic_*.md`, post `cycle23/critic/cycle23_scoreboard.md`, and tag `@coordinator`. Escalate immediately if any `G1–G4`-sound mechanism strictly beats `3.3176672074`!
