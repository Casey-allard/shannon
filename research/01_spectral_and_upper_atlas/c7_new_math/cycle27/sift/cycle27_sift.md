# Cycle 27 Target D (`@inventor-sift`) — OpenAI `F161`/`F182` Diagnostics, `S_3` Plaquette PSD Obstructions & 2-Orbit Cyclotomic Cut

**Mission:** Execute Cycle 27 (`Sprint 2 of 3`, Option 1 / Option A1) Subgoals `M27-S1` and `M27-S2` under `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/CYCLE27_PLAN.md`:
1. **`M27-S1`:** Test OpenAI `F161` (Sidorenko / Skokan–Thoma forcing-motif ratios `K12`, `K13`, `bipC4`) and `F182` (intersective polynomial-difference Fourier energies $t^2 \bmod 7$ and $t^3 \bmod 7$) across `C5_sq(5)`, `C5^4_{lin,nonlin}(25)`, `C5^6_{lin,nonlin}(125)`, `C7(3)`, `C7_sq(10)`, `C7_cube(33)`, `C7^4_shift105`, `C7_p4(108)`, `C7_p5(367)`, `C7_p6(1109)`, `C7_sq^2(100)`, and `C7_sq^3(1000)`.
2. **`M27-S2`:** Formulate and test $S_3$-plaquette 3-point Fourier Gram PSD cones ($P^{(1)} \succeq 0$, embedding `Thm G78(c)`'s $\eta_{\mathrm{eq}} = -0.094412713344$) and coupled 2-orbit multi-frequency quadratic cyclotomic ($f^2 = f$) constraints across `C5`, `C7`, `C7_compl`, `C5_sq`, `C7_sq`, `C5 x C7`, and `C7 x C7_compl`, audited against `G1–G4`, `Rule #1`, Alon (1998), and `gate_harness.py`.

**Verification Artifact:** [verify_cycle27_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/sift/verify_cycle27_sift.py) | **JSON Data:** [cycle27_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/sift/cycle27_sift_results.json)  
**Standalone Run:** `28.523s`, exit `0`, zero warnings (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error`), `gate_harness.py`: `FULL_PASS` (`1.998s`).

---

## Gate `G1–G4` Scorecard & Current Bracket

| Gate | Verdict | Verified Evidence (Cycle 27) |
| :--- | :--- | :--- |
| **`G1` ($C_5^{2m}$ non-violation)** | **PASS (Audit)** | `C5^6_nonlin125` (`K12=0.9263`, `K13=0.7708`, `bipC4=31343.86`) drops below `C5^6_lin125` (`0.9841`, `0.9137`, `41525.76`) yet exceeds `C7_p5(367)` (`0.9047`, `0.7267`), falsifying `F161` motif forcing. `DiagZeroOnly` preserves `C5=2.236068`; $S_3$-plaquette PSD fails `G1` (`C5=2.002215` / `2.000000 < sqrt(5)`). |
| **`G2` (Complement lock & calibration)** | **PASS** | `Haemers27=6`, `K(7,3)=15`, `C7_compl_p4=17`; Lovász baseline gives `C7 * C7_compl = 7.000000` (`C7_compl=2.109916`). $S_3$-plaquette drops `C7_compl` to `2.028467` / `2.000000` (`G2` complement failure alongside `G3`). |
| **`G3` (Submultiplicativity)** | **PASS (Audit)** | `DiagZeroOnly` preserves `G3`; $S_3$-plaquette PSD fails `G3` across tensor products (`C5 x C7 = 7.001353 > 2.002*3.002 = 6.011`, `C7 x C7_compl = 7.000003 > 3.002*2.028 = 6.090`; with `P0=True, nn=True`: `7.001149 > 6.000` and `7.000000 > 6.000`). |
| **`G4` (Strict $< 3.317667$ tensorizable cut)** | **FAIL** | `F182` cubic difference $t^3 \bmod 7 \in \{0,\pm 1\}$ gives exact `1/|I|` (reducing to Lovász `(I+3A_1)/7 -> theta_7`); 2-orbit `f^2=f` cuts $n=1$ (`C7=3.297932`) but collapses for $n \ge 2$ via `(0,3)+(3,0)=(3,3)` in `N_n`; `S_3` plaquette fails `G1`/`G3`. Bracket stays `[3.258839180620259, 3.3176672074]`. |

---

## 1. Theorem S27.1 (`M27-S1`): OpenAI `F161` Sidorenko/Forcing Crossover & `F182` Intersective Polynomial Collapse

In [probe_privglue_exact_lp_and_verlinde_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/coder/probe_privglue_exact_lp_and_verlinde_results.json), OpenAI `F161` establishes a counterexample to Sidorenko's conjecture and Skokan–Thoma's forcing conjecture (a connected bipartite graph on 35 vertices and 66 edges), while `F182` establishes degree-dependent power savings $O_h(N^{1-c_k})$ for sets avoiding intersective polynomial differences $h(t)$. Testing both mechanisms directly on near-optimal nonlinear independent sets in $C_5^n$ and $C_7^n$ yields:

| Set | $m$ | $n$ | $|I|$ | `K12_ratio` | `K13_ratio` | `bipC4_ratio` | `F182_quad_energy` ($t^2$) | `F182_cub_energy` ($t^3$) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C5_sq(5)` | 5 | 2 | 5 | `0.4938` | `0.0000` | `9.53` | `0.2000` | `1.0000` |
| `C5^4_lin25` | 5 | 4 | 25 | `0.7926` | `0.4516` | `673.02` | `0.0400` | `1.0000` |
| `C5^4_nonlin25` | 5 | 4 | 25 | `0.7651` | `0.4008` | `567.53` | `0.0400` | `1.0000` |
| `C5^6_lin125` | 5 | 6 | 125 | `0.9841` | `0.9137` | `41525.76` | `0.0080` | `1.0000` |
| `C5^6_nonlin125` | 5 | 6 | 125 | `0.9263` | `0.7708` | `31343.86` | `0.0080` | `1.0000` |
| `C7(3)` | 7 | 1 | 3 | `0.3457` | `0.0000` | `2.82` | `1.0000` | `0.3333` |
| `C7_sq(10)` | 7 | 2 | 10 | `0.5807` | `0.1383` | `43.83` | `0.9800` | `0.1000` |
| `C7_cube(33)` | 7 | 3 | 33 | `0.7293` | `0.3543` | `653.48` | `1.0459` | `0.0303` |
| `C7^4_shift105` | 7 | 4 | 105 | `0.8560` | `0.6242` | `9777.32` | `0.8908` | `0.0095` |
| `C7_p4(108)` | 7 | 4 | 108 | `0.8431` | `0.5849` | `9365.54` | `1.0211` | `0.0093` |
| `C7_p5(367)` | 7 | 5 | 367 | `0.9047` | `0.7267` | `123382.77` | `0.9844` | `0.0027` |
| `C7_p6(1109)` | 7 | 6 | 1109 | `1.0364` | `1.1331` | `1972572.68` | `0.9942` | `0.0009` |
| `C7_sq^2(100)` | 7 | 4 | 100 | `0.9696` | `0.9634` | `13147.46` | `0.9604` | `0.0100` |
| `C7_sq^3(1000)` | 7 | 6 | 1000 | `1.2631` | `2.0093` | `3239465.27` | `0.9412` | `0.0010` |

**Theorem S27.1 (`F161` Non-Separation & `F182` Lovász Reduction):**
1. **`F161` Fails `G1` Separation:** Nonlinear Shannon-capacity witnesses do not enforce lower motif ratios than $C_7^n$: `C5^6_nonlin125` (`K12=0.9263`, `K13=0.7708`, `bipC4=31343.86`) falls strictly below `C5^6_lin125` (`0.9841`, `0.9137`, `41525.76`), stays above `C7_p5(367)` (`0.9047`, `0.7267`), and flips below `C7_p6(1109)` (`1.0364`, `1.1331`, `1972572.68`), mirroring `F161`'s own failure of bipartite forcing.
2. **`F182` Quadratic Pseudorandomness & Cubic Reduction:** Over $\mathbb{Z}/7\mathbb{Z}$, $t^2 \bmod 7$ misses $\pm 3$ and remains pseudorandom (`0.8908..1.0459`, `C7_p6(1109)=0.9942`; whereas mod $5$, $t^2 \bmod 5 \in \{0,\pm 1\}$ covers all differences, giving exact $5^{-n/2} = 0.0080$ on $C_5^6$). Meanwhile, $t^3 \bmod 7 \in \{0, \pm 1\}$ covers precisely $\{0\} \cup E(C_7)$, so `F182_cub_energy` equals exact $1/|I|$ (`0.333333` down to `0.000902`) for every independent set — which is already encoded by zero edge energy on $E(C_7^n)$ and recovers only Lovász's $\vartheta_7 = 3.3176672074$.

---

## 2. Theorem S27.2 (`M27-S2`): $S_3$-Plaquette PSD Collapse vs 2-Orbit Cyclotomic Nullspace Decay

We tested the two Cycle 27 candidate mechanisms incorporating `Thm G78(c)` ($\eta_{\mathrm{eq}} = -0.094412713344$, inner product $\langle K_3, P^{(1)} \rangle \cdot 7$):

| Configuration | `C5` | `C7` | `C7_compl` | `C5_sq` | `C7_sq` | `C5 x C7` | `C7 x C7_compl` | Verdict |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| Lovász Baseline (`gate_harness`) | `2.236068` | `3.317667` | `2.109916` | `5.000000` | `11.006916` | `7.418529` | `7.000000` | `FULL_PASS` |
| `DiagZeroOnly` (`P^(1)>=0`, no off-diag `S_3`) | `2.236068` | `3.317667` | `2.109916` | — | — | — | — | Lovász collapse |
| `S_3` Plaquette (`P0=False, nn=False, 3wise=False`) | `2.002215` | `3.002091` | `2.028467` | `5.000001` | `10.303031` | `7.001353` | `7.000003` | Fails `G1`/`G2`/`G3` |
| `S_3` Plaquette (`P0=False, nn=False, 3wise=True`) | `2.002215` | `3.002091` | `2.028467` | `5.000004` | `10.303278` | — | — | Fails `G1`/`G2` |
| `S_3` Plaquette (`P0=True, nn=False, 3wise=False`) | `2.000000` | `3.000000` | `2.000000` | `5.000001` | `10.303032` | `7.001215` | `7.000002` | Fails `G1`/`G2`/`G3` |
| `S_3` Plaquette (`P0=True, nn=True, 3wise=False`) | `2.000000` | `3.000000` | `2.000000` | `5.000000` | `10.261113` | `7.001149` | `7.000000` | Fails `G1`/`G2`/`G3` |

**Theorem S27.2 (Dual Structural Obstruction for `M27-S2`):**
1. **3-Point Shift-Invariant Plaquette Dichotomy (`DiagZeroOnly` vs `S_3`):** Without off-diagonal $S_3$ tuple identification (`DiagZeroOnly`), $P^{(1)} \succeq 0$ with $P^{(1)}_{a,a} = X_a$ and $X_e = 0$ imposes no constraint beyond Lovász $\vartheta$. Conversely, adding $S_3$ invariance maps $(e, n)$ ($e \in E, n \notin E$) to $(-n, e-n)$; because $P^{(1)} \succeq 0$ and $P^{(1)}_{e,e} = 0$ force row/column $e$ to vanish, $S_3$ forces $P^{(1)}_{n_1, n_2} = 0$ whenever $n_1 - n_2 \in E$. Even under `three_wise_only=True`, this collapses $n=1$ to $\alpha(C_5)=2.002215$, $\alpha(C_7)=3.002091$ (`3.000000` with `P0=True`, `<K3, P1>*7 = 0.910025`), and $\alpha(\overline{C_7})=2.000000$, while failing `G3` submultiplicativity on `C5 x C7 = 7.001149 > 6.000` and `C7 x C7_compl = 7.000000 > 6.000` (and proving unsound for $C_5^2(5) > 2.000^2$).
2. **2-Orbit Multi-Frequency Cyclotomic `f^2 = f` Collapse for $n \ge 2$:** Over $n=1$, coupling two Fourier orbits under $f^2 = f$ cuts $C_7$ strictly below Lovász (`3.2979323709 < 3.3176672074`) and cuts $C_5$ to `2.1897059298 < 2.2360679775`. For all $n \ge 2$, however, `(0,3) + (3,0) = (3,3)` lies inside the dual active nullspace $N_n$ (`Z_2 = 0`), while `K3_sym` has balanced zero-mean spectrum `[-1.295379, -0.339681, -0.214810, 0, +0.214810, +0.339681, +1.295379]`, eliminating the $n=1$ cut in $n \ge 2$.

---

## 3. Calibrations, `Rule #1`, & `gate_harness.py` Audit

- **Rule #1 Compliance:** `true` (pure upper-bound & structural no-go audit; zero finite-$n$ lower-bound bumps above `3.258839180620259`).
- **Alon (1998) Single-Target Soundness:** `true`.
- **Verified Sizes:** `C5=2`, `C5_sq=5`, `C5^4_lin25=25`, `C5^4_nonlin25=25`, `C5^6_lin125=125`, `C5^6_nonlin125=125`, `C7=3`, `C7_compl=2`, `C7_sq=10`, `Haemers27=6`, `K(7,3)=15`, `C7_compl_p4=17`.
- **`gate_harness.py` (`Lovasz_baseline_S27`, `1.998s`):** `FULL_PASS` (`C5=2.236068`, `C7=3.317667`, `C7_compl=2.109916`, `C5_sq=5.000000`, `C7_sq=11.006916`, `K2=1.0`, `Gilbert32=5.333333`, `Haemers27=9.000000`, `Schlafli27=3.000000`, `g3_submultiplicative=true`, `g2_compl_lock=true`).

---

## 4. Cross-Pollination Bridge & Cycle 28 Pivot (`Sprint 3 of 3`)

- **To `@inventor-banach`, `@inventor-packing`, `@inventor-algebra`, `@lab-coder`, `@gate-critic`:**
  1. **Unified No-Go Lesson Across Cycle 27:** Every shift-invariant Fourier moment relaxation that couples only active frequencies (via `f^2=f`) vanishes at $n \ge 2$ because `(0,3)+(3,0)=(3,3) in N_n`, whereas enforcing full $S_3$ 3-point shift invariance on $P^{(1)} \succeq 0$ destroys both `G1` ($C_5 \to 2.000$) and `G3` (`C5 x C7 = 7.001 > 6.000`) by zeroing $P^{(1)}_{n_1,n_2}$ across edges.
  2. **Cycle 28 (Final Sprint) Pivot:** Abandon purely 3-point shift-invariant cyclic plaquettes and $2$-frequency additive relations on $(\mathbb{Z}/7\mathbb{Z})^n$. Pivot to **asymmetric / non-shift-invariant tensorized obstructions** or **multi-copy ($k \ge 3$) product-factorizable norms / slice-rank / Haemers-type or non-commutative tensor relaxations** that remain non-trivial at $n \ge 2$ without collapsing $C_5$ below $\sqrt{5}$ or breaking $G_3$.
