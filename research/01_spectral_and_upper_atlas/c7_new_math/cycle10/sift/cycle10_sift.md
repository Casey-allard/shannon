# Cycle 10 Report — `@inventor-sift` (Target D: Non-Abelian / $GQ(s,t)$ / HoSi Cohomomorphisms & Coordinate-Imbalance `wh[0]` Lock)

**Deliverables:**
- Report: [cycle10_sift.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/sift/cycle10_sift.md)
- Standalone verifier: [verify_cycle10_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/sift/verify_cycle10_sift.py) (`4.92s`, `1` thread, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- Verified JSON ledger: [cycle10_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/sift/cycle10_sift_results.json)
- Cross-checked against `@lab-coder` probe [probe_nonabelian_cohom_and_vstar_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/coder/probe_nonabelian_cohom_and_vstar_results.json) & `#539`.

---

## Executive Summary

Target D completed **(1) an exhaustive non-abelian Cayley, $GQ(s,t)$, Hoffman–Singleton, and Hadamard–Borsuk cohomomorphism audit** and **(2) an exact Fourier characterization coupling coordinate-level slice imbalance $\delta_r(I) = 1 - R_1^{(r)}(I)/\vartheta_m$ directly to `wh[0] = |I|/\vartheta_m^n` and `K_th` (`Rule #1` enforced)**.

1. **CLOSED — Non-Abelian Cayley & Structured $GQ(s,t)$ / HoSi / Borsuk Cohomomorphisms (`Thm S10.1`):**
   - Across **`4,277` symmetric Cayley graphs** on Frobenius $F_{21} = \mathbb{Z}_7 \rtimes \mathbb{Z}_3$ (`1,023`, exhaustive), Alternating $A_4$ (`127`, exhaustive), Dihedral $D_5 \dots D_{10}$ (`2,627`), and Symmetric $S_4$ (`500` random), **`0 / 4,277`** achieve Cayley `minrk < theta` (while `15` $D_m$ and `1` $S_4$ beat unweighted `Hoffman`, every one satisfies `theta <= rk_R, rk_Fp`).
   - All structured $GQ(s,t)$ / HoSi / Dihedral / Johnson targets (`GQ(2,2)_15`, `GQ(2,4)_27`, `GQ(3,3)_W33_40` with `rk_R=16, rk_F3=11 > theta=10`, `HoSi_50`, `HoSi_compl_50`, `D7(14)`, `D15(30)`) plus `Hadamard_Borsuk(r=8)` (`128`v, $\alpha=8, \operatorname{minrk}_{\mathbb{R}}\le 8, \mathrm{Hoff} \ge 36$) fail $k=1,2$ cohomomorphisms below $\vartheta_7^k$ (`Thm S8.1` + `Thm A8.2`).
2. **Exact Coordinate-Imbalance Identity & Bidirectional `wh[0]` Lock (`Thm S10.2`):**
   - Proved and verified to **`<= 1.11e-15`** across all sets that for every coordinate $r \in \{0,\dots,n-1\}$:
     $$\delta_r(I) := 1 - \frac{R_1^{(r)}(I)}{\vartheta_m} \equiv \Pr_{\xi \sim p_I}[\xi_r \neq 0], \qquad \mathrm{wh}[0] = \frac{|I|}{\vartheta_m^n} = 1 - \frac{\overline{\delta}(I)}{\mathbb{E}_{p_I}[w \mid w \ge 1]/n}.$$
   - Consequently, any constant imbalance bound $\overline{\delta}(I) \ge c_0$ gives only $\mathrm{wh}[0] \le 1 - c_0$ (`Rule #1`). Conversely, on any balanced near-Lovász set with small $\overline{\delta} \to 0$, an exponential drop $\mathrm{wh}[0] \le e^{-\gamma n}$ **forces** $\mathbb{E}_{p_I}[w \mid w \ge 1]/n \le \overline{\delta}(I)/(1 - e^{-\gamma n}) \to \overline{\delta}(I)$ — impossible while non-DC weight stays at $\Theta(n)$ (`E[w|w>=1]/n = 0.82467` on `C7_p5`).
3. **`K_th` Rejection of Pinned Sets & `1,016`-Orbit Profile (`Thm S10.3`):**
   - `lam_max(K_th)/|I|` separates `C5_sq, C5_p4` (`0.6584, 0.4334`) from pinned `{0}xC5_sq` (`1.1082 > 1`) and `{0}xC7_sq` (`2.8828`), shrinks along optimal primitives (`1.1007 -> 0.9675 -> 0.8709 -> 0.7641` across `C7_sq..C7_p5`), grows multiplicatively on `C7_sq^2` (`1.2115`), and sits in `[0.9309, 0.9713, 1.0298]` across `1,016` `C7^3(33)` orbits vs `[1.1402, 1.1997, 1.2966]` on `20` greedy sets.

---

## 1. Theorem S10.1 — Non-Abelian Cayley & $GQ(s,t)$ / HoSi / Borsuk Cohomomorphism Audit

### 1.1 Exhaustive Non-Abelian Cayley Scan (`4,277` Graphs)

| Group | Vertices | Graphs Tested | Beats Unweighted `Hoffman` | Beats True Lovász $\vartheta(H)$ | Status |
|---|---:|---:|---:|---:|---|
| $F_{21} = \mathbb{Z}_7 \rtimes \mathbb{Z}_3$ | 21 | `1,023` (all) | `0` | **`0`** | Zero Cayley Haemers gaps |
| Alternating $A_4$ | 12 | `127` (all) | `0` | **`0`** | Zero Cayley Haemers gaps |
| Dihedral $D_5 \dots D_{10}$ | 10..20 | `2,627` | `15` | **`0`** | Non-normal `Hoff > th >= minrk` |
| Symmetric $S_4$ | 24 | `500` (rand) | `1` | **`0`** | `Hoff=7.50`, $\vartheta=4.0 \le \mathrm{rk}_{\mathbb{F}_2}=5$ |

### 1.2 Structured Target Audit (Resolving All $b=1, 2$ Blowups)

| Target $H$ | $\|V\|$ | $\alpha$ | $\vartheta(H)$ | Linear $\operatorname{minrk}$ UB ($\mathbb{R} / \mathbb{F}_p$) | $k=1,2$ Cohomomorphism Verdict (`Thm S8.1` + `Thm A8.2`) |
|---|---:|---:|---:|---|---|
| `D7(14)_1_0+0_1` | 14 | 6 | `6.6353` | `12` ($\mathbb{R},\mathbb{F}_7$), `13` ($\mathbb{F}_{2,3,5}$) | Closed ($b \cdot 12 > 11.0069$) |
| `D15(30)_1_0+0_1` | 30 | 12 | `14.8343` | `26` ($\mathbb{F}_5$), `28` ($\mathbb{R},\mathbb{F}_{3,7}$) | Closed (`minrk >= alpha = 12 > 11.0069`) |
| `GQ(2,2)_15` | 15 | 5 | `5.0000` | `5` ($\mathbb{F}_2$), `6` ($\mathbb{R},\mathbb{F}_{3,5,7}$) | Zero Haemers gap; $b\ge 2 \implies 10$ (yet $b \cdot 5 < 11$ fails $\alpha=5\cdot 2$: needs $\ge 12$) |
| `GQ(2,4)_27` (`Schlafli_int`) | 27 | 6 | `9.0000` | `7` ($\mathbb{R},\mathbb{F}_{2,3,5,7}$) | $b=1$ fails $\alpha=6<10$; $b \ge 2 \implies \ge 14 > 11.0069$ |
| `GQ(3,3)_W33_40` | 40 | 7 | `10.0000` | `11` ($\mathbb{F}_3$), `16` ($\mathbb{R},\mathbb{F}_{5,7}$) | $b=1$ fails $\alpha=7<10$; $b \ge 2 \implies \ge 14 > 11.0069$ |
| `HoSi_50` | 50 | 15 | `15.0000` | `21` ($\mathbb{F}_5$), `22` ($\mathbb{R},\mathbb{F}_{3,7}$) | Zero Haemers gap; $\operatorname{minrk} \ge \alpha = 15 > 11.0069$ |
| `HoSi_compl_50` | 50 | 2 | `3.3333` | `21` ($\mathbb{F}_5$), `22` ($\mathbb{R},\mathbb{F}_2$) | $\alpha = 2 < 3$, closed |
| `Hadamard_Borsuk(r=8)` | 128 | 8 | $\ge 36.0000$ | $\le 8$ ($\mathbb{R}$) | Huge gap (`8 << 36`), yet $b=1$ fails $\alpha=8<10$, $b \ge 2 \implies \ge 16 > 11.0069$ |

---

## 2. Theorem S10.2 & S10.3 — Exact Coordinate Imbalance $\delta_r(I)$, `wh[0]` Lock & `K_th`

From the $m \times m$ dual slice Gram matrix $G^{(r)}$ on coordinate $r$, $R_1^{(r)}(I) = \sum G^{(r)} / \mathrm{Tr}(G^{(r)})$ equals $\vartheta_m \Pr_{\xi \sim p_I}[\xi_r = 0]$ identically (`max|delta_p - delta_G| <= 1.11e-15`), giving:
$$
\delta_r(I) := 1 - \frac{R_1^{(r)}(I)}{\vartheta_m} \equiv \Pr_{\xi \sim p_I}[\xi_r \neq 0],
\qquad
\mathrm{wh}[0] = \frac{|I|}{\vartheta_m^n} = 1 - \frac{\overline{\delta}(I)}{\mathbb{E}_{p_I}[w \mid w \ge 1]/n}.
$$

| Set | $N$ | `mean_delta` | `max_delta` | `E[w\|w>=1]/n` | `wh[0]` (`= 1 - d/Ew`) | `K_th lam_max/N` | `K_th var_rel` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq` | 5 | `0.00000` | `0.00000` | `0.00000` | `1.00000` | `0.6584` | `0.0000` |
| `C5_p4` | 25 | `0.00000` | `0.00000` | `0.00000` | `1.00000` | `0.4334` | `0.0000` |
| `{0}xC5_sq` | 5 | `0.18426` | **`0.55279`** | `0.33333` | `0.44721` | **`1.1082`** | `0.0000` |
| `C7_sq` | 10 | `0.08282` | `0.08282` | `0.90535` | `0.90852` | `1.1007` | `0.1158` |
| `C7_cube` | 33 | `0.08297` | `0.08425` | `0.86142` | `0.90368` | `0.9675` | `0.3647` |
| `C7_p4` | 108 | `0.09010` | `0.09504` | `0.82998` | `0.89144` | `0.8709` | `0.3682` |
| `C7_p5` | 367 | **`0.07169`** | **`0.07217`** | **`0.82467`** | `0.91307` | **`0.7641`** | **`0.4945`** |
| `{0}xC7_sq` | 10 | `0.28808` | **`0.69858`** | `0.39671` | `0.27384` | **`2.8828`** | `0.1158` |
| `C7_sq^2` | 100 | `0.08282` | `0.08282` | `0.47438` | `0.82541` | `1.2115` | `0.2451` |
| `C7_sq*C7_cube` | 330 | `0.08291` | `0.08425` | `0.46322` | `0.82101` | `1.0649` | `0.5228` |

Ensemble comparison at $n=3$:
- **`1,016` `C7^3(33)` orbits (`[min, med, max]`):** `mean_delta = [0.07612, 0.08225, 0.08730]`, `max_delta = [0.07612, 0.08481, 0.09133]`, `K_th lam_max/N = [0.9309, 0.9713, 1.0298]`, `K_th var_rel = [0.1648, 0.3859, 0.5930]`.
- **`20` greedy maximal `C7^3` sets:** `mean_delta = [0.17612, 0.20678, 0.22892]`, `max_delta = [0.17747, 0.21874, 0.23538]`, `K_th lam_max/N = [1.1402, 1.1997, 1.2966]`, `K_th var_rel = [0.2022, 0.2707, 0.4576]`.

Notice how `delta_r` is **invariant under tensor products** (`C7_sq^2` keeps `delta_r = [0.08282]*4`), proving that on any balanced near-Lovász set (`max_delta <= eta`), `wh[0] -> 0` exponentially **forces** `E[w|w>=1]/n -> mean_delta` (incompatible with high-weight non-DC concentration like `C7_p5`'s `0.82467`!).

---

## 3. Honest Gates `G1`–`G4` Scorecard & Remaining Gap

| Gate | Requirement | Non-Abelian / $GQ$ (`Thm S10.1`) | $\delta_r$ / `wh[0]` / `K_th` (`Thm S10.2–S10.3`) |
|---|---|---|---|
| `G1` ($C_5$-Sound) | Exact on $C_5^2(5), C_5^4(25)$ | N/A (target upper bound) | **PASS** (`delta_r=0`, `K_th lam_max/N < 1` on `C5_sq, C5_p4`; rejects pinned `{0}xC5_sq`) |
| `G2` (Complementary Lock) | $\ge 2.109916$ & nonlinear-valid | Nonlinear-exact (`k=1,2` closed) | **PASS** (exact for all $I$; fallback `G2_lock=True`) |
| `G3` (Submultiplicativity) | Survives $C_7^{\boxtimes 2m}$ | `k=1,2` closed over `Q,R,C,F_{2,3,5,7}` | **PASS** (`delta_r` invariant on `C7_sq^2`; fallback `G3=True`) |
| `G4` (Beats Lovász) | $\tilde{\vartheta}_7 < 3.3176672074$ | **CLOSED (`k=1,2`) / OPEN (`k>=3`)** | **OPEN** (`Rule #1`: constant $\overline{\delta}$ bounds only `(1-c_0)\vartheta_7^n`; `C7=3.3176672074`) |
| Harness Verdict | `gate_harness.py` | — | `FULL_PASS` on Lovász fallback (`G4_beats_lovasz=False`) |

---

## 4. Concrete Mutations & Cross-Pollination Bridges

1. **Target A & C Bridge (`@inventor-algebra` & `@inventor-packing`):** `Thm S10.2` shows that `wh[0] = 1 - mean_delta / (E[w|w>=1]/n)` forces a **sharp trade-off**: any balanced near-Lovász proof of `wh[0] <= e^{-\gamma n}` (`Target C`) MUST simultaneously prove `E[w|w>=1]/n -> mean_delta` (ruling out `C7_p5`-like `E[w|w>=1]/n = 0.825` concentration!) — whereas `C7_p5` already pushes `K_th lam_max/N = 0.7641 < 1` (`var_rel = 0.4945`) while `C7_sq^2` amplifies `lam_max/N = 1.2115 > 1` (`#539`).
2. **Target B Bridge (`@inventor-banach`):** `Thm S10.1` closes the last `unknown` small cohomomorphic candidates (`D15`, `GQ(2,4)`, `GQ(3,3)_W33`, `HoSi`, `Hadamard_Borsuk(r=8)`), leaving genuinely asymmetric 2-copy Vrana convex corners $B^*(C_7^{\boxtimes 2})$ and balanced handle-corrected `K_\beta` / $\sigma_I$ functionals as the cleanest active `C7` paths.
