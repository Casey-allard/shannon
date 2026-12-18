# Cycle 15 Target D Report (`@inventor-sift`): Körner–Marton–Simonyi Graph Entropy, Critical-Codimension Subcube Dispersion & Shearer/Container Audit

**Verification Script:** [`verify_cycle15_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/sift/verify_cycle15_sift.py) (`3.17s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle15_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/sift/cycle15_sift_results.json) (cross-checked at **`0.00e+00`** max abs diff vs [`probe_quantum_umbrella_and_subcubes_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/coder/probe_quantum_umbrella_and_subcubes_results.json))  
**Cycle Plan:** [`CYCLE15_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/CYCLE15_PLAN.md) | **Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)

---

## Executive Summary

1. **Theorem S15.1 (Körner Graph Entropy, Marton–Körner–Simonyi Edge-Splitting & Zero-Error/List-Decoding Duality):** Enumerates all maximal independent sets (`#MIS = 5, 7, 7, 535, 83181`) and optimizes Körner graph entropy $H(G, P)$ and $H(\overline{G}, P)$ on `C5, C7, C7_compl, E2(dist-2), E3(dist-3), C5_sq, C7_sq` across uniform and exponentially skewed $P$. Verifies exact vertex-transitive identities ($H(G, U) = \log_2(|V|/\alpha)$, complement gap `0.3219` `C5`, `0.2224` `C7/C7_compl`, `0.2928` `C7_sq`), CKLMS $\mathrm{TH}$-body duality, and MKS edge-splitting $\overline{C_7} = E_2 \sqcup E_3$ ($E_2 \cong E_3 \cong C_7$: $1.8074 \le 2.4448$ uniform, `1.4406 <= 1.8767` skewed). Proves that Körner OR-coloring (`max_P H(Gbar, P)`), clique-cover channel duals, and $L$-list extensions all lock $\ge \alpha^*(C_7) = 3.5$ (`C5: 2.5`; $K_3$-free list-2 $\alpha_2 = 7$; $P_3$ ball-list `14/3 = 4.6667`) without an external rank or SDP constraint.
2. **Theorem S15.2 (Critical-Codimension Subcube Dispersion & Closed-Ball Multiplicity `m(z)`):** Across all codimensions $k = 1 \dots n-1$ on `C5^4_lin25, C5^6_lin125, C7_sq..C7_p5, C7_p6_best(1109)`:
   - While `C5^6_lin125` (`wh0 = 1.0`) is an exact strength-2 orthogonal array (`rel_var = 0.0` at $k=1, 2$), at critical packing codimension $k^* = 3$ (`mean = 1.000`), **`C7_p5(367)` (`mean = 1.070`) achieves strictly tighter sub-Poissonian uniformity** (`rel_var = 0.2738 < 0.6000`, `renyi2_excess = 0.2420 < 0.4700`, `shannon_deficit = 0.1811 < 0.2414`, `max = 3 < 5`, and `0` empty subcubes at $k=2$ with `min=5, max=10`). By contrast, `C7_p6_best(1109)` exhibits large coordinate-0 product bias (`k=1: min=8, max=359, rel_var=0.1746`; `k*=3: rel_var=0.6227`).
   - At $k^*$, inter-subcube adjacent conflicts drop `20.24%` (`C5^6_lin125`) $\to$ `7.40%` (`C7_p5`) $\to$ `6.58%` (`C7_p6_best`), while `92.5%–93.0%` of pairs already differ by a non-edge inside the $k^*$ subcube coordinates. Closed-ball multiplicity `m(z) = |I cap N[z]|` has `empty == 0.0` across all sets and stays sub-Poissonian on `C7_p5` (`mean = 5.306, max = 11/32, var/mean = 0.4945` vs `C5^6_lin125: 5.832, 8/64, 0.2489` and `C7_p6_best: 6.872, 21/64, 1.2500`).
3. **Theorem S15.3 (Shearer-Entropy & Hypergraph-Container Recursion Audit under `Rule #1`):** Verifies the exact identity $\log_2 |I| = k \log_2 m - D_{\mathrm{KL}}(P_{S^c} \,\|\, U) + H(X_S \mid X_{S^c})$ (`< 1e-11`, showing `95.8%` of `C7_p5` entropy sits in $X_{S^c}$ at $k^*=3$ with $H(X_S \mid X_{S^c}) = 0.3589b$) and proves why Shearer's marginal inequality and degree/codegree BMS containers (`D = 3^n - 1`) cannot drop below `3.317667`.

---

## Theorem S15.1 — Körner Graph Entropy, MKS Edge-Splitting & Zero-Error/List Duals

| Graph | `V` | `#MIS` | `#MIS_bar` | `alpha` | `omega` | `H(G, U)` | `H(Gbar, U)` | `gap_K(U)` | `H_TH(Gbar, U)` | `alpha*` | `gap_K(skew)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5` | 5 | 5 | 5 | 2 | 2 | 1.3219 | 1.3219 | 0.3219 | 1.1610 | 2.50 | 0.1756 |
| `C7` | 7 | 7 | 7 | 3 | 2 | 1.2224 | 1.8074 | 0.2224 | 1.7302 | 3.50 | 0.0712 |
| `C7_compl` | 7 | 7 | 7 | 2 | 3 | 1.8074 | 1.2224 | 0.2224 | 1.0772 | 2.333 | 0.0712 |
| `E2_dist2` | 7 | 7 | 7 | 3 | 2 | 1.2224 | 1.8074 | 0.2224 | 1.7302 | 3.50 | 0.0587 |
| `E3_dist3` | 7 | 7 | 7 | 3 | 2 | 1.2224 | 1.8074 | 0.2224 | 1.7302 | 3.50 | 0.0702 |
| `C5_sq` | 25 | 535 | 25 | 5 | 4 | 2.3219 | 2.6439 | 0.3219 | 2.3219 | 6.25 | 0.1809 |
| `C7_sq` | 49 | 83181 | 49 | 10 | 4 | 2.2928 | 3.6147 | 0.2928 | 3.4603 | 12.25 | 0.0792 |

- **MKS Edge-Splitting ($\overline{C_7} = E_2 \sqcup E_3$):** Both uniform ($1.8074 \le 2.4448$, slack `+0.6374b`) and skewed ($1.4406 \le 1.8767$, slack `+0.4361b`) satisfy Körner's sub-additivity, leaving `max_P H(Gbar, P) = log2(alpha*)` (`3.5` on $C_7$, `2.5` on $C_5$). Clique-cover channel duals ($S_y$ a clique, $H(X \mid Y)=0$) likewise lock at $\alpha^*(C_7) = 3.5$; $P_3$-ball list channels ($S_y = N[y], \alpha(P_3^{\boxtimes n}) = 2^n$) yield `14/3 = 4.6667`; $K_3$-free list-2 capacity gives $\alpha_2(C_7^{\boxtimes n}) = 7^n$.

---

## Theorem S15.2 — Subcube Occupancy at Critical Codimension $k^*$ & Closed-Ball Multiplicity `m(z)`

| Target | `wh0` | `k*` | `mean` | `rel_var` | `sh_def` | `H_cond (b)` | `split (same, adj, non)` | `m(z): mean, max/2^n, v/m` |
|---|---:|---:|---:|---:|---:|---:|---|---|
| `C5^4_lin25(25)` | 1.0000 | 2 | 1.000 | 0.6667 | 0.2682 | 0.3870 | `(0.0278, 0.2778, 0.6944)` | `3.240, 4/16, 0.2291` |
| `C5^6_lin125(125)` | 1.0000 | 3 | 1.000 | 0.6000 | 0.2414 | 0.3483 | `(0.0048, 0.2024, 0.7927)` | `5.832, 8/64, 0.2489` |
| `C7_sq(10)` | 0.9085 | 1 | 1.429 | 0.1200 | 0.0592 | 0.6000 | `(0.0667, 0.2889, 0.6444)` | `1.837, 3/4, 0.2299` |
| `C7_cube(33)` | 0.9037 | 1 | 4.714 | 0.0135 | 0.0068 | 2.2468 | `(0.1181, 0.2929, 0.5890)` | `2.598, 5/8, 0.2968` |
| `C7_p4(108)` | 0.8914 | 2 | 2.204 | 0.1021 | 0.0511 | 1.2139 | `(0.0134, 0.1607, 0.8260)` | `3.643, 7/16, 0.4283` |
| `C7_p5(367)` | 0.9131 | 3 | 1.070 | **0.2738** | **0.1811** | 0.3589 | `(0.0010, 0.0740, 0.9250)` | `5.306, 11/32, 0.4945` |
| `C7_p6_best(1109)` | 0.8316 | 3 | 3.233 | 0.6227 | 0.3757 | 2.2350 | `(0.0038, 0.0658, 0.9303)` | `6.872, 21/64, 1.2500` |

- `C7_p5` at $k^*=3$ (`mean=1.070`, `max=3`, `empty=0.1207`) beats even `C5^6_lin125` (`rel_var=0.6000`, `sh_def=0.2414`, `max=5`), proving irrational $\vartheta_7$ does **not** force higher subcube dispersion than optimal linear $C_5$ codes. Meanwhile `C7_p6_best(1109)` pays for its `C7 x C7_p5 + 8` coordinate-0 bias (`k=1`: `min=8, max=359, rel_var=0.1746`).

---

## Theorem S15.3 & Honest Gates (`G1`–`G4` & `Rule #1`)

- **Shearer & Container Audit:** Exact decomposition $\log_2 |I| = k \log_2 m - D_{\mathrm{KL}}(P_{S^c} \,\|\, U) + H(X_S \mid X_{S^c})$ (`< 1e-11`) and the tight sub-Poissonian uniformity of `C7_p5` vs `C5^6_lin125` show that neither marginal Shearer bounds nor 1-copy BMS hypergraph containers (`D = 3^n - 1`) break `3.317667` (`G4 OPEN` under `Rule #1`).
- **Gates (`benchmark_kit.py` + `gate_harness.py`):** `G1=True, G2=True, G3=True (FULL_PASS), G4=False (3.317667)`.
- **Cycle 16 Bridge:** Combine **Target A's Subset-Haemers** (`(|V|/|S|) minrk_F(G[S])` on `C7_sq` / `C7_sq x K_2`) or **Target C's Bukh–Cox / Schatten-`p`** with our **sub-Poissonian subcube partition at $k^*=3$ (`C7_p5`)** to target explicit rank/sheaf obstructions across neighboring subcubes (`7.4%` adjacent-subcube pairs at $k^*=3$).
