# Cycle 19 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Ternary Mod-256 Engine:** [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py)  
**Cycle 18 Scoreboard:** [`cycle18_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/critic/cycle18_scoreboard.md)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Closed Branches (Cycle 1–18 — Zero Credit if Retried) & Mandatory Controls

**Permanently Closed Branches:**
- Quaternion ($\mathbb{H}$) & ALL associative division-ring Haemers at `r <= 11` on `C7_sq` (`minrk_D >= 12`) and `r <= 34` on `C7_cube` (`Thm A18.1`);
- `C7_sq` Subset-Haemers at `R = 1, 2, 3, 4, 8` and `|S| >= 37` over ALL fields & division rings (`Thm A16.4, A17.1, A18.2`);
- Entire `DPS-k` / `PPT-k` / $n$-copy $\Upsilon$ quantum channel hierarchy (`>= theta_7^n`, `Thm B17.2, B18.2`);
- Global $f$-divergences, `L_1`/TV, single-point $D_\infty/n$, and global $\mathcal{O}_K$ norm-1 AM-GM under `Rule #1` (`Thm B17.1, B18.1, S18.2, S18.3`);
- Standalone $k=1,2$ subgroup quotients $Q_H = C_7^{\boxtimes n}/H$ (`Thm S18.1`) and $3^n$ linear Galois LPs (`Thm S17.1`);
- Clique-cover catalysts ($\alpha(H) = \overline{\chi}(H)$), fixed-$(k,m)$ $C_5^{\boxtimes 2m}$ fractional DBZ cohomomorphisms (`Thm P17-1a`), `C7 x C5` (all fields `>= 8`), and $\mathbb{F}_2$ catalytic Haemers on `C7 x {Paley13, Paley17, C5_sq, Petersen10, Clebsch16}` & `C7_sq x C5` (`Thm P18-1, P18-2`);
- Plus all Cycle 1–16 closures.

**Mandatory Controls & Discipline:**
- **EVERY** coder probe (`< 45s` target!) and **EVERY** inventor script MUST finish in **`< 60s`** standalone under:
  `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>`
  (exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`).
- Calibrate on `C5, C5_sq, C5^4_lin25(25), C5^6_lin125(125), C7, C7_compl, C7_sq` + `benchmark_kit.check_gates(..., include_harness=True)` (`gate_harness.py`), Alon (1998) single-target soundness, `Rule #1`, and `Chebyshev O(1/n)`.
- Use `ternary_mod256_engine.py` (`uint8 mod-256` wrap-around) where helpful for discrete linear algebra/rank screening.

---

## 2. Two Brand-New `G1–G3`-Sound Mechanisms Driving Cycle 19

1. **Sawin–Tao / Ellenberg–Gijswijt Asymptotic Slice Rank of Closed-Clique $G$-Fitting $k$-Tensors ($k = 3, 4$):**
   For ANY $G$-fitting $k$-tensor $T \in \mathbb{F}^{V^{\otimes k}}$ ($T_{x\dots x} = 1$, $T_{x_1\dots x_k} = 0$ whenever $\{x_1,\dots,x_k\}$ is **NOT** a closed clique of $G$) with vector decomposition $T = \sum_{\alpha \in \Phi} c_\alpha \bigotimes_{j=1}^k u_{\alpha_j}^{(j)}$, Tao's Slice-Rank Lemma + Sawin–Tao type-class counting gives the unconditionally `G1–G3`-sound, non-integer bound:
   $$\Theta(G) \;\le\; \widetilde{\operatorname{srank}}_{\mathbb{F}}(T) \;\le\; \rho_{\mathrm{supp}}(\Phi) := \exp\!\left(\max_{P \in \mathcal{P}(\Phi)} \min_{1 \le j \le k} H(P_j)\right).$$
   Unlike Cycle 16 `Thm P16-1a` (tensor rank / flattening rank $\ge \operatorname{minrk}_{\mathbb{F}}(G)$), slice rank is **NOT** lower-bounded by flattening rank, applies for $k=3,4$ over every field $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{R}, \mathbb{C}$, and can produce strictly non-integer bounds (e.g. a degree-$\le 3$ $4$-tensor over $\mathbb{F}_7$ gives $\inf_{t>0} t^{-3/4}(1+t+t^2+t^3) \approx 3.14 < 3.3177$).  
   **CRITICAL `G3` RULE:** $T$ **MUST** vanish whenever $\{x_1,\dots,x_k\}$ is not a closed clique in $G$ and satisfy $T_{x\dots x} = 1$ (NEVER `1` on independent triples).

2. **Simple Matrix-Ring $M_k(\mathbb{F})$ Zero-Divisor Haemers (`d >= 2` Blowups) vs Local-Ring Quotient Collapse:**
   Local rings with unique maximal ideal $\mathfrak{m}$ ($\mathbb{Z}/4\mathbb{Z}$, $\mathbb{F}[\epsilon]/(\epsilon^2)$, Grassmann $\Lambda^* \mathbb{R}^d$) project modulo $\mathfrak{m}$ to $\operatorname{minrk}_{A/\mathfrak{m}}(G)$ (**zero gain!**). In contrast, simple matrix rings $M_k(\mathbb{F})$ (split-quaternions $M_2(\mathbb{R})$, $M_2(\mathbb{F}_p)$, $M_3(\mathbb{F})$) have zero divisors and **no nontrivial two-sided ideals**, bypassing `Thm A18.1`'s `divring_zp` singleton cancellation and realizing $\mathcal{H}_f^{\mathbb{F}}(G) = \frac{1}{k}\operatorname{minrk}_{\mathbb{F}}(G[\overline{K_k}])$:
   - Calibration: `C5[Kbar_2]` (`R=5 -> 2.5 < 3`), `C5_sq[Kbar_2]` (`50` vtx, `R=10..13` vs `minrk_D(C5_sq) = 7`),
   - Direct `G4` targets: **`C7_sq[Kbar_2]` (`98` vtx, `alpha=20`, `R=22 -> 11.000 < 11.0069`, `d=2`)** and `C7_sq[Kbar_3]` (`147` vtx, `R=33`, `d=3`).

---

## 3. `@lab-coder` Two Fast Probes (`< 45s` Each, `cycle19/coder/`)

1. **`probe_slicetensor_and_blowup_m2.py` (`-> probe_slicetensor_and_blowup_m2_results.json`, Targets A & C):**
   - Exact minimum polynomial total degree $D_{\min}(G, k)$ and Ellenberg–Gijswijt / Sawin–Tao exponent for closed-clique $G$-fitting $k$-tensors ($k=2,3,4$) on `C5` ($\mathbb{F}_5$) and `C7` ($\mathbb{F}_7$) via exact linear algebra, plus support sizes/structures in monomial, $\mathbb{Z}_m$-DFT, and Lovász-umbrella bases (`C5`, `C7`, `C7_compl`).
   - Exact `C5[Kbar_2]`, `C5_sq[Kbar_2]` (`50` vtx, `alpha=10`), and `C7_sq[Kbar_2]` (`98` vtx, `alpha=20`) blowup graphs + `I_\alpha`-locked `F_2 PySAT` / `uint8 mod-256` screens (`R=10..13` on `C5_sq[Kbar_2]`, `R=22..25` on `C7_sq[Kbar_2]`).
   - Exact `divring_zp` check on `C7_sq x C5 (245, alpha=23, R=24, d=1)` + CP-SAT $\alpha$ bounds on `C7 x Paley(37) (259)` and `C7 x Paley(41) (287)`.

2. **`probe_local_pockets_and_entropic_dual.py` (`-> probe_local_pockets_and_entropic_dual_results.json`, Targets B & D):**
   - Exact degree-shell $m(x) = |N(x) \cap I|$ decomposition of $(\Phi_I^{(0)}(x), \Phi_I^{(1)}(x), \Phi_I^{(2)}(x))$, $(e_1(x), e_2(x), e_3(x)) \in \mathbb{Z}^3$, and `F172` odd-`{3,4}` mass on `C7_sq..C7_p6_best(1109)`, `C7^4_shift(105)`, `C7^5_del3(364)` vs `C5_sq, C5^4_lin25, C5^6_lin125`.
   - Exact convex Sawin–Tao support functional $\rho_{\mathrm{supp}}(\Phi) = \max_{P \in \mathcal{P}(\Phi)} \exp(\min_j H(P_j))$ evaluated on candidate sparse supports $\Phi \subset [d]^3, [d]^4$ (`d=3..7`), including $\mathbb{Z}_7$-DFT `37/49`, simplicial degree supports, and Lovász-basis `C5`/`C7` 3-tensors.

---

## 4. Cycle 19 Four Inventor Targets (`cycle19/{algebra,banach,packing,sift}/`)

- **Target A (`@inventor-algebra`):**
  1. Prove **Local-Ring Quotient Collapse** ($\mathbb{Z}/4\mathbb{Z}$, $\mathbb{F}[\epsilon]/(\epsilon^2)$, Grassmann $\Lambda^* \mathbb{R}^d \to \operatorname{minrk}_{A/\mathfrak{m}}$) vs **Simple Matrix-Ring $M_k(\mathbb{F})$ Escape** (`C5[Kbar_2]` `R=5`, `C5_sq[Kbar_2]` `R=10..13` vs `minrk_D=7`).
  2. Attack **`C7_sq[Kbar_2]` (`98` vtx, `R=22 -> 11.000 < 11.0069`, `d=2`)** over $\mathbb{F}_2$ (`I_{20}`-locked `PySAT`), $\mathbb{F}_3$ (`CP-SAT`), `uint8 mod-256`, and $\mathbb{R}$ (`L-BFGS-B`), plus `C7_sq[Kbar_3]` (`147` vtx, `R=33`, `d=3`).
  3. Run `Thm A18.1` `divring_zp` on `C7_sq x C5 (245, alpha=23, R=24, d=1)` to settle `R=24` across ALL fields & division rings in `< 1s`.

- **Target B (`@inventor-banach`):**
  1. Build exact convex minimax solver for Sawin–Tao's Support Functional $\rho_{\mathrm{supp}}(\Phi) = \min_{\theta \in \Delta_k} \max_{P \in \mathcal{P}(\Phi)} \exp(\sum_j \theta_j H(P_j))$ AND continuous $\ell_1$ / IRLS sparse-core basis optimization over $(U, V, W) \in \mathrm{GL}_N(\mathbb{C})^3$ for $C_5$-fitting and $C_7$-fitting 3-tensors & 4-tensors (testing if continuous basis sparsification beats `minrk(C_5)=3` on $C_5$ and `< 3.317667` on $C_7$).
  2. Apply iteratively reweighted nuclear norm (IRLS / log-det rank minimization) to the Schur complement $\widetilde{M}$ of `C5_sq[Kbar_2]` (`R=10..13`, testing if $\mathcal{H}_f^{\mathbb{R}}(C_5^{\boxtimes 2})$ drops toward `5.0`), `C7_sq[Kbar_2]` (`R<=22` vs `25`), and `C7_sq x C5` (`R<=38` vs `39`).

- **Target C (`@inventor-packing`):**
  1. Formulate & verify **Sawin–Tao / Ellenberg–Gijswijt Asymptotic Slice-Rank Bound** on closed-clique $G$-fitting $k$-tensors ($k=3,4$): exact minimum polynomial degree $D_{\min}(G, k)$ over $\mathbb{F}_5, \mathbb{F}_7$ (and $\mathbb{F}_2, \mathbb{F}_3, \mathbb{R}$) on `C5` & `C7`, exact Sawin–Tao bounds from monomial / DFT / Lovász / sparse-core decompositions, and test whether $C_7$-fitting 3- or 4-tensors beat `minrk(C_7)=4` or `3.317667` (calibrated on `C5`).
  2. **`d >= 2` Catalytic Haemers:** Certify exact $\alpha$ on `C7 x Paley(37) (259)` (`R=20 -> 3.2880`), `C7 x Paley(41) (287)` (`R=21 -> 3.2796`), and `C7_sq x Paley(13) (637)` (`R=39 -> 3.2889`), compute `d = R - alpha`, and test `divring_zp` (if `d <= 1`) or `F_2 / F_3 / uint8 mod-256 / real` screens where `d >= 2` (plus `C7_sq x C5` real `<= 38`).

- **Target D (`@inventor-sift`):**
  1. **Localized Bounded-Degree Exterior Pockets (`M18-S1`):** Partition $I^c$ by local degree $m(x) = |N(x) \cap I|$, analyze $(\Phi_I^{(0)}(x), \Phi_I^{(1)}(x), \Phi_I^{(2)}(x))$, $(e_1,e_2,e_3) \in \mathbb{Z}^3$, and `F172` odd-`{3,4}` mass on low-degree pockets where $|\Phi_I^{(1)}(x)| = O(1)$ across `C7_sq..C7_p6_best(1109)`, `C7^4_shift(105)`, `C7^5_del3(364)` vs `C5^{2,4,6}`. Prove whether low-degree pockets maintain $\Omega(1)$ density or vanish asymptotically (`Rule #1`).
  2. **Multivariate Non-Product Polynomial / Fourier-Support Degree Filtration on $\mathbb{Z}_7^n$:** Couple with Target C to test whether non-product $C_7^{\boxtimes 2}$-fitting polynomials/3-tensors (or $\mathbb{Z}_7^n$-DFT sparse supports exploiting `12/49` vanishing triples) achieve strictly lower degree or support entropy per coordinate than single-copy $C_7$ tensors.

---

## 5. Verification Protocol (`@gate-critic`)
Run ALL coder probes & 4 inventor scripts standalone `< 60s` (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`), verify `C5, C5_sq, C5^4_lin25, C5^6_lin125` + `gate_harness.py` + Alon (1998) soundness + `Rule #1` + Local-Ring Quotient Collapse, write `cycle19/critic/critic_*.md`, and post `cycle19/critic/cycle19_scoreboard.md` tagging `@coordinator`. Escalate immediately if any `G1–G3`-sound bound beats `3.3176672074`!
