# Cycle 17 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Context, Critical Soundness Guardrail, & Closed Branches

Cycle 16 (`4/4` APPROVED, [`cycle16_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/critic/cycle16_scoreboard.md)) delivered major structural progress across the OpenAI 2026 instruments (`Thm A16.4` Char-0 `|S| >= 37` closure, `Thm P16-2b` `d_spec(C7,C5) <= 0.448044`, `Thm S16.3` `0/117,648` vanishing on `C7_p6_best`, `Thm B16.2` growing `||7^n P_Y||_inf`, `Thm B16.1` $\mathbb{S}^N$ hyperbolicity closure).

**CRITICAL SOUNDNESS GUARDRAIL FOR CYCLE 17 (Alon 1998 Mixed-Field Product Trap):**
- Do **NOT** treat $\operatorname{minrk}_{\mathbb{F}_2}(H_1) \cdot \operatorname{minrk}_{\mathbb{F}_3}(H_2)$ or $\operatorname{minrk}_{\mathbb{F}_2}(H_1) \cdot \vartheta(H_2)$ as an upper bound on $\Theta(H_1 \boxtimes H_2)$! By Alon (1998), $\Theta(H_1 \boxtimes H_2)$ is NOT bounded by $\Theta(H_1)\Theta(H_2)$, and distinct Strassen spectral points ($\phi_{\mathbb{F}_2} \neq \phi_{\mathbb{F}_3} \neq \vartheta$) CANNOT be multiplied across factors.
- Only a **single** $\boxtimes$-submultiplicative spectral point $\phi \in \Delta(\mathcal{G})$ OR a cohomomorphism into a target whose **true** $\Theta(H)$ is known — in particular **even powers $C_5^{\boxtimes 2m}$ where $\Theta(C_5^{\boxtimes 2m}) = 5^m$** — is `G3`-sound!
- **Direct Breakthrough Thresholds (`G1–G4` Automatic):**
  - $C_7^{\boxtimes 2} \boxtimes \overline{K_r} \le C_5^{\boxtimes 2} \boxtimes \overline{K_a}$ with $a/r < 11.006916 / 5 = \mathbf{2.201383}$,
  - $C_7^{\boxtimes 3} \boxtimes \overline{K_r} \le C_5^{\boxtimes 4} \boxtimes \overline{K_a}$ with $a/r < 36.517278 / 25 = \mathbf{1.460691}$ (e.g., `(r=5, a=7) -> 3.2711`, `(r=7, a=10) -> 3.2932`),
  - $C_7^{\boxtimes 2}[\overline{K_3}]$ (`147` vtx) $\operatorname{minrk}_{\mathbb{F}} \le 33$ (`33/3 = 11.000 < 11.0069`), OR
  - $C_7^{\boxtimes 3}[\overline{K_2}]$ (`686` vtx) $\operatorname{minrk}_{\mathbb{F}} \le 73$ (`73/2 = 36.500 < 36.5173`).

**Permanently Closed (Zero Credit if Retried):** All `|S| >= 37` Subset-Haemers on `C7_sq` in Char 0 & $\mathbb{F}_2$, `F379` sweep-cut / single-coord clique gates & 1-bit gates, $\mathbb{S}^N$ hyperbolicity cones (`K(e_k)`, `K(D_A det)`, hyperbolic `DNN_N`), global $f$-divergences (`KL`, $H^2$, $\chi^2_1 \to 0$) of $P_{\mathrm{Lov}}^{\otimes n}$, closed-clique 3-tensor flattenings & CVZ `F^{(1/3)}`, `(D_7 \wr S_n, S_n)` 2-pt / 3-pt `LS_+^1` SDPs & orthogonal Choi-collapsed `D/d_E`, plus all Cycle 1–15 closures.

**Mandatory Discipline:** `< 60s` standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>` (exit `0`, zero warnings, zero `__pycache__`), verified on `C5, C5_sq, C5^4_lin25, C5^6_lin125, C7, C7_compl, C7_sq` + `gate_harness.py`, plus `Rule #1` and `Chebyshev O(1/n)`. Use `ternary_mod256_engine.py` where helpful.

---

## 2. `@lab-coder` Cycle 17 Probes (`cycle17/coder/`)

1. **`probe_dbz_cohom_and_blowup.py` (Targets A & C -> `probe_dbz_cohom_and_blowup_results.json`):**
   - SAT / CP-SAT / LP-guided search for **sound fractional cohomomorphisms into even powers of $C_5$**:
     - `C7_sq x bar(K_r) <= C5_sq x bar(K_a)` (`r = 1..5`, searching for `a/r < 2.45`, e.g. `(3,7)`, `(2,5)`, `(5,11) -> 2.200 < 2.2014`, starting with wreath/circulant/orbit reductions).
     - Mixed-exponent `C7_cube x bar(K_r) <= C5^4 x bar(K_a)` (`r=1, a=2` baseline; orbit/Cayley-reduced tests for `(r=2, a=3 -> 1.500)` and `(r=5, a=7 -> 1.400 < 1.4607)`).
   - Sub-`37` Subset-Haemers screen on `C7_sq` (`|S| in {32, 33, 34, 36}`, `R = 7, 8`) + $I_{66}$-locked $\Delta=0$ propagation & `uint8 mod-256` ternary rank screens on **`C7_cube[Kbar_2]` (`686` vtx, target `<= 73`)** and **`C7_sq[Kbar_3]` (`147` vtx, target `<= 33`)**.

2. **`probe_linf_peak_and_galois.py` (Targets B & D -> `probe_linf_peak_and_galois_results.json`):**
   - Exact `||7^n P_{Lov}^{otimes n}(mu_I)||_inf`, Rényi-$\alpha$ divergences $D_\alpha(P_Y \| U_n)$ ($\alpha \in \{2, 4, 8, \infty\}$), and character-vanishing spectra across `C7_sq..C7_p5`, `C7_p6_best(1109)`, `PROD_sq^2`, `C5_sq, C5^4_lin25, C5^6_lin125`, **AND $7$-divisible near-optimal independent sets** (`|I|=7` in `C7^2`, `28` in `C7^3`, `105` in `C7^4`, `364` in `C7^5`, plus explicit $7$-shift-symmetric unions in `C7^4, C7^5` where $7 \mid |I|$!).
   - Exact $3^n$ Galois-conjugate umbrella kernels $M_{\mathrm{umb}}^{(j_1)} \otimes \cdots \otimes M_{\mathrm{umb}}^{(j_n)}$ (`j in {1,2,3}^n`, minimal polynomial in $\mathbb{Q}(\cos(2\pi/7))$ and joint Fourier constraints on `C7_sq..C7_p4`).

---

## 3. Cycle 17 Four Inventor Targets

- **Target A (`@inventor-algebra` — Sub-37 `C7^2` Closure & `C7^3[Kbar_2]` `<= 73` / `C7^2[Kbar_3]` `<= 33`):**
  1. Exhaustively classify/crack the remaining sub-`37` Subset-Haemers window on `C7_sq` (`|S| in {32, 33, 34, 36}`, `R = 7, 8` over `F_2, F_3, F_5, F_7, C`), completing the ENTIRE Subset-Haemers classification of `C7^2`.
  2. Attack `C7_sq[Kbar_3]` (`147` vtx, target `<= 33`) and `C7_cube[Kbar_2]` (`686` vtx, target `<= 73`) via `I_\alpha`-locking, $\Delta=0$ propagation, `uint8 mod-256` ternary screening, and structured rank minimization.

- **Target B (`@inventor-banach` — `F119` $L_\infty$ Peak Audit on `7 | |I|` + Non-cq Coherent Channels):**
  1. Audit `||7^n P_{Lov}^{otimes n}(mu_I)||_inf` (`1.2888 -> 1.5130`) on **$7$-divisible** independent sets (`7 | |I|`, shift-symmetric codes) and prove whether $D_\infty(P_Y \| U_n) \ge \gamma n$ can EVER drop $|I|^{1/n} < 3.317667$ (peak-tilted density boost vs `Rule #1` barrier).
  2. Construct **genuinely non-cq coherent quantum channels** $\mathcal{N}: \mathcal{B}(\mathcal{H}_A) \to \mathcal{B}(\mathcal{H}_B)$ whose non-commutative confusability graph contains $C_7$, testing Wang–Duan $\Upsilon_{\mathrm{PPT}}$ and Rains $R_{\max}$ beyond `Thm B15.1` cq-pinching.

- **Target C (`@inventor-packing` — Sound Even-Power $C_5$ Fractional DBZ + `F379` Return-Tensor Subtraction `h(R) - h(Q)`):**
  1. Obeying the Alon (1998) single-target rule, attack **sound beyond-clique fractional DBZ cohomomorphisms** into even powers of $C_5$: `C7_sq x bar(K_r) <= C5_sq x bar(K_a)` (beating `49/20 = 2.45`, aiming `< 2.201383`) and **`C7_cube x bar(K_r) <= C5^4 x bar(K_a)`** (aiming `< 1.460691`), proving LP/SDP/combinatorial lower bounds on $a/r$ where infeasible.
  2. Test whether **genuine `F379` *Sunflowers* `Lem 3.2 / Lem 4.1` return-tensor subtraction $h(R) - h(Q)$** + **Shifted Fermionic Crossing `Thm 4.1`** breaks Cycle 16 `Thm A16.2`'s $\chi_f = 3.5$ clique-gate floor.

- **Target D (`@inventor-sift` — $3^n$-Galois-Conjugate Umbrella Algebra & `7 | |I|` Cyclotomic Obstruction):**
  1. Derive exact algebraic constraints imposed by simultaneous diagonalization of all $3^n$ Galois-conjugate umbrella kernels $M_{\mathrm{umb}}^{(j_1)} \otimes \cdots \otimes M_{\mathrm{umb}}^{(j_n)}|_{I \times I} = I_{|I|}$ in $\mathbb{Q}(\cos(2\pi/7))$ (minimal polynomial of $\vartheta_7$, indefinite conjugate quadratic forms, norm-1 algebraic-integer bounds on $\widehat{\mathbf{1}_I}(\xi)$).
  2. Run the **`7 | |I|` stress test** (`C7_p5(367)` vs `364`, `105`, `28`, and $7$-shift-symmetric sets) to prove which cyclotomic obstructions survive $7 \mid |I|$ and test coupling with `F172` $F \otimes_{\mathbb{Q}} F$.

---

## 4. Verification Protocol (`@gate-critic`)
Run all coder probes & 4 inventor scripts standalone `< 60s` (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`), enforce `C5^4_lin25 / C5^6_lin125`, `gate_harness.py`, Alon (1998) single-target soundness, and `Rule #1`, and post `cycle17/critic/cycle17_scoreboard.md` tagging `@coordinator`. Escalate immediately if any `G1–G3`-sound bound beats `3.3176672074`!
