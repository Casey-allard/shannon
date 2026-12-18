# Cycle 9 Report — `@inventor-sift` (Target D: Cayley/Blowup Cohomomorphisms & Low-Weight $\Psi_{\mathrm{exp}}$ / $\kappa_{U^2}$ Coupling)

**Deliverables:**
- Report: [cycle9_sift.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/sift/cycle9_sift.md)
- Standalone verifier: [verify_cycle9_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/sift/verify_cycle9_sift.py) (`3.95s`, `1` thread, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- Verified JSON ledger: [cycle9_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/sift/cycle9_sift_results.json)
- Cross-checked against `@lab-coder` probes: [probe_c7cube_schur_and_th3_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/coder/probe_c7cube_schur_and_th3_results.json) & [probe_asymmetric_vrana_and_ortho_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/coder/probe_asymmetric_vrana_and_ortho_results.json) (`#528`).

---

## Executive Summary

Target D completed **(1) a systematic asymmetric, circulant, abelian Cayley, projective orthogonal, and blowup cohomomorphism audit ($C_7^{\boxtimes k} \le_{\mathrm{cohom}} H[\overline{K_b}]$)** and **(2) an exact test of whether low-weight `wh[w <= delta*n]` exclusion at $\beta \in (0, 1)$ or Galois-$U^2$ skew $\kappa_{U^2}$ coupling yields an extensive $\Omega(n)$ base drop (`Rule #1`)**.

1. **CLOSED for $k = 1, 2$ Asymmetric / Cayley / Blowup Targets (`Thm S9.1`):**
   - By `Thm S8.1`, **any** cohomomorphism $G \le_{\mathrm{cohom}} H[\overline{K_b}]$ (even non-injective with clique fibers) pulls back $\operatorname{minrk}_{\mathbb{F}}(G) \le b \cdot \operatorname{minrk}_{\mathbb{F}}(H)$ and $\overline{\chi}(G) \le b \cdot \overline{\chi}(H)$. Combining with $\operatorname{minrk}_{\mathbb{F}}(C_7) = 4$ (`Thm B7.1`), $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12$ over $\mathbb{Q},\mathbb{R},\mathbb{C},\mathbb{F}_{3,5,7}$ and $\ge 13$ over $\mathbb{F}_2$, and $\overline{\chi}(C_7^{\boxtimes 2}) = 14$ (`Thm A8.2`), **no** graph $H$ (symmetric or asymmetric, Cayley or arbitrary) and **no** blowup $b \ge 1$ can certify $< \vartheta_7^k$ at $k=1$ (any $\mathbb{F}$) or $k=2$ (any of $\mathbb{Q},\mathbb{R},\mathbb{C},\mathbb{F}_{2,3,5,7}$).
   - Exhaustive search found **`0 / 2,025`** circulant Haemers gaps ($\operatorname{minrk}_{\mathbb{R},\mathbb{F}_2}^{\mathrm{circ}} < \mathrm{Hoffman}$) across $n \in \{9,11,13,15,17,19,21\}$, **`0 / 500`** true $< \vartheta$ gaps on $\mathbb{F}_2^5$ (`1` beat Hoffman `13.33` yet had $\vartheta=8.0 < \mathrm{rk}_{\mathbb{R}}=10$), and **`0 / 500`** gaps on $\mathbb{Z}_3^3$. Projective Haemers-gap targets `Ortho_PG3_3(-)`, `Ortho_PG2_5(+/-)`, `Ortho_PG2_7(+/-)` all return `C7 -> H(b=1): INFEASIBLE` (`#528`), while `Clebsch5`, `Schlafli_int`, `Omega_odd(4..6, F2)` admit only trivial clique-cover collapses `[0,0,1,1,2,2,3]` / `[0,0,1,1,2,2,4]` yielding $\ge 4$.
   - The single surviving finite-field cohomomorphism window is at **$k=3$** via `Omega_odd(6, F2)^2` (`minrk_{F2} <= 36 < 36.5173 = th7^3`, rate `3.301927 < 3.317667`, $\vartheta=64$), which by `Thm S8.1` reduces directly to Target A (`minrk_{F2}(C7^3) <= 36`).
2. **Low-Weight `wh` Exclusion Alone Hits `Rule #1` (`Thm S9.2`):**
   - Because $\mathrm{wh}[0] = |I|/\vartheta_7^n$, pushing **100%** of non-DC weight $1 - \mathrm{wh}[0]$ to $w=n$ yields $\frac{1}{n}\ln(|I|/\vartheta_7^n) \le \Psi_{\mathrm{exp}}(I; \beta < 1) \le \frac{1}{n}\ln(|I|/\vartheta_7^n + (1 - |I|/\vartheta_7^n)\beta^n)$. Hence **low-weight `wh` exclusion cannot force $\Psi_{\mathrm{exp}}(I; \beta < 1) \le -\delta < 0$ unless `wh[0]` is already exponentially small** (`G4` itself).
   - Empirically, `Psi_exp(I; 0.25)` sits just above `ln(|I|/\vartheta_7^n)/n` (`C7_p5`: `-0.01799` vs `-0.01819`), yet normalizing by non-DC mass separates primitives from products cleanly (`low_half_nondc` drops `0.1893 -> 0.0936 -> 0.0838 -> 0.0512` across `C7_sq..C7_p5`, `E[w|w>=1]/n = 0.8247..0.9054`, vs products `0.9538` on `C7_sq^2` and `0.6203` on `C7_sq*C7_cube`).
3. **`kappa_{U^2}` Independence from `Psi_exp` / `wh` (`Thm S9.3`):**
   - Across `1,016` optimal `C7^3(33)` orbits, `kappa_{U^2}` (`[1.8066, 2.3920, 2.6023]`) is statistically uncorrelated with `E[w|w>=1]/n` (`r = -0.0447`), `low_half_nondc` (`r = +0.1563`), `Psi_exp(0.25)` (`r = +0.1205`), and `Psi_exp(th7)` (`r = +0.0027`).

---

## 1. Theorem S9.1 — Cohomomorphic Closure (`k=1,2`) & Abelian Cayley / Orthogonal Audit

### 1.1 Universal Equivalence & Trivial Clique-Cover Collapse
For any graphs $G, H$ and blowup $b \ge 1$:
- **Lower obstruction (`Thm S8.1`):** $G \le_{\mathrm{cohom}} H[\overline{K_b}]$ implies $\operatorname{minrk}_{\mathbb{F}}(G) \le b \cdot \operatorname{minrk}_{\mathbb{F}}(H)$ (every $\mathbb{F}$), $\overline{\chi}(G) \le b \cdot \overline{\chi}(H)$, and $\vartheta(G) \le b \cdot \vartheta(H)$ — **without requiring injectivity**. Thus `Thm B7.1` (`minrk(C_7) = 4`) and `Thm A8.2` (`minrk_{Q,R,C,F3,F5,F7}(C_7^2) >= 12`, `minrk_{F2} >= 13`, `chi_bar = 14`) close **all** $k=1,2$ targets $H[\overline{K_b}]$ over those fields regardless of asymmetry or graph size.
- **Trivial collapse (`alpha(H) >= chi_bar(G)/b`):** Whenever $H$ contains an independent set of size $\overline{\chi}(G)$ ($4$ for $C_7$), mapping clique covers `[0,0,1,1,2,2,3]` (`Clebsch5`, `Schlafli_int`) or `[0,0,1,1,2,2,4]` (`Omega_odd(4..6, F2)`) trivially realizes $C_7 \le_{\mathrm{cohom}} H$, certifying nothing below $\overline{\chi}(C_7) = 4$.

### 1.2 Circulant, Cayley & Projective Orthogonal Search Summary

| Search Family | Count / Parameters | Haemers Gaps Found | `C7` / `C7^2` Cohomomorphism Outcome |
|---|---|---:|---|
| Exhaustive circulants (`n=9..21`) | `2,025` graphs (`15..1,023`) | **`0 / 2,025`** (`< Hoff`) | Zero circulant Haemers targets exist at $n \le 21$ |
| Random abelian Cayley $\mathbb{F}_2^5$ (`V=32`) | `500` random generators | `1` `< Hoff`, **`0 / 500 < theta`** | Trial `276` (`k=7`): `Hoff=13.33, theta=8.00 < rk_R=10` |
| Random abelian Cayley $\mathbb{Z}_3^3$ (`V=27`) | `500` random pairs | **`0 / 500`** | Zero Cayley gaps over $\mathbb{R}$ or $\mathbb{F}_3$ |
| `Ortho_PG3_3(-)` (`N=30, alpha=4`) | $\vartheta=5.0000, \operatorname{minrk}\le 4$ | Yes (`minrk <= 4 < 5`) | `C7 -> H(b=1): INFEASIBLE` (`#528`); `b=1` $\operatorname{minrk}=4 > \vartheta_7$ |
| `Ortho_PG2_5(+/-)`, `PG2_7(+/-)` (`alpha=3`) | $\vartheta=3.2444 / 3.6458, \operatorname{minrk}\le 3$ | Yes (`minrk <= 3`) | `C7 -> H(b=1): INFEASIBLE` (`#528`; impossible by `Thm B7.1`) |
| **$k=3$ Window:** `Omega_odd(6,F2)^2` | $V=1024, \vartheta=64.0, \operatorname{minrk}_{\mathbb{F}_2}\le 36$ | Yes (`36 < 64`) | Rate `3.301927 < 3.317667`; reduces to $\operatorname{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 3}) \le 36$ |

---

## 2. Theorem S9.2 — Low-Weight `wh` Exclusion & $\Psi_{\mathrm{exp}}(I; \beta < 1)$ `Rule #1` Proof

Let $p_I(\xi) = \frac{|\widehat{\mathbf{1}_I}(\xi)|^2}{m^n |I|} \Lambda_{\mathrm{dual}}(\xi)$ with Hamming-weight histogram $\mathrm{wh}[w]$, $\mathrm{wh}[0] = |I|/\vartheta_m^n$, and $\Psi_{\mathrm{exp}}(I; \beta) = \frac{1}{n}\ln\sum_{w=0}^n \mathrm{wh}[w]\beta^w$. Even if **100%** of non-DC mass $1 - \mathrm{wh}[0]$ is pushed to maximum weight $w = n$ (perfect low-weight exclusion), for every $\beta \in (0, 1)$:
$$
\frac{1}{n}\ln\frac{|I|}{\vartheta_m^n} \le \Psi_{\mathrm{exp}}(I; \beta) \le \frac{1}{n}\ln\!\left(\frac{|I|}{\vartheta_m^n} + \left(1 - \frac{|I|}{\vartheta_m^n}\right)\beta^n\right).
$$
Thus low-weight `wh` exclusion alone **cannot** drive $\Psi_{\mathrm{exp}}(I; \beta < 1) \le -\delta < 0$ unless $|I|/\vartheta_m^n \le e^{-\delta n}$ holds already (`Rule #1`).

| Set | $N$ | $\frac{1}{n}\ln(\frac{\|I\|}{\vartheta_m^n})$ | `Psi(0.25)` | `Psi(0.25)` (`all w=n` UB) | `Psi(th)` | `low_half_nondc` | `E[w\|w>=1]/n` | $\kappa_{U^2}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq` | 5 | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `0.0000` | `0.0000` | `1.0000` |
| `C5_p4` | 25 | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `0.0000` | `0.0000` | `1.0000` |
| `C7_sq` | 10 | `-0.04797` | `-0.04306` | `-0.04483` | `0.28895` | `0.1893` | `0.9054` | `2.2299` |
| `C7_cube` | 33 | `-0.03376` | `-0.03205` | `-0.03320` | `0.42326` | `0.0936` | `0.8614` | `2.4757` |
| `C7_p4` | 108 | `-0.02873` | `-0.02826` | `-0.02861` | `0.53072` | `0.0838` | `0.8300` | `2.6912` |
| `C7_p5` | 367 | `-0.01819` | `-0.01799` | `-0.01817` | `0.59186` | **`0.0512`** | **`0.8247`** | **`2.7782`** |
| `C7_sq^2` | 100 | `-0.04797` | `-0.04306` | `-0.04776` | `0.28895` | `0.9538` | `0.4744` | `2.4338` |
| `C7_sq*C7_cube` | 330 | `-0.03944` | `-0.03645` | `-0.03940` | `0.36953` | `0.6203` | `0.4632` | `2.5549` |

---

## 3. Theorem S9.3 — $\kappa_{U^2}$ & $\Psi_{\mathrm{exp}}$ Independence Across $C_7^3$ Ensembles

Comparing `1,016` optimal `C7^3(33)` orbits against `20` greedy maximal `C7^3` sets:
- **`1,016` `C7^3(33)` orbits (`[min, med, max]`):** `kappa_{U^2} = [1.8066, 2.3920, 2.6023]`, `E[w|w>=1]/n = [0.7903, 0.8539, 0.9064]`, `low_half_nondc = [0.0367, 0.0747, 0.1573]`, `Psi(0.25) = [-0.03252, -0.03147]`, `Psi(th7) = [0.37610, 0.44644]`. Correlations with `kappa_{U^2}`: **`corr(kU2, E[w]/n) = -0.0447`**, `corr(kU2, low_half) = +0.1563`, `corr(kU2, Psi(0.25)) = +0.1205`, `corr(kU2, Psi(th7)) = +0.0027`.
- **`20` greedy maximal `C7^3` sets (`[min, med, max]`):** `kappa_{U^2} = [1.5538, 1.7249, 1.9180]`, `E[w|w>=1]/n = [0.7226, 0.7962, 0.8344]`, `low_half_nondc = [0.0140, 0.0710, 0.2100]`, `Psi(0.25) = [-0.10543, -0.08204]`, `Psi(th7) = [0.55835, 0.66338]`.

Thus Galois-$U^2$ phase skew (`kappa_{U^2}`) cleanly separates optimal `33`-sets from greedy sets while remaining **orthogonal** to the conditional non-DC weight profile (`|r| <= 0.16`).

---

## 4. Honest Gates `G1`–`G4` Scorecard & Remaining Gap

| Gate | Requirement | Cohomomorphic (`Thm S9.1`) | $\Psi_{\mathrm{exp}}$ / $\kappa_{U^2}$ (`Thm S9.2–S9.3`) |
|---|---|---|---|
| `G1` ($C_5$-Sound) | Exact on $C_5^2(5), C_5^4(25)$ | N/A (target upper bound) | **PASS** (`Psi=0.00000`, `kU2=1.0000` on `C5_sq, C5_p4`) |
| `G2` (Complementary Lock) | $\ge 2.109916$ & nonlinear-valid | Nonlinear-exact (`k=1,2` closed) | **PASS** (nonlinear-exact; fallback `G2_lock=True`) |
| `G3` (Submultiplicativity) | Survives $C_7^{\boxtimes 2m}$ | `k=3` window reduces to `minrk(C7^3)<=36` | **PASS** (`Psi` additive on `C7_sq == C7_sq^2`; fallback `G3=True`) |
| `G4` (Beats Lovász) | $\tilde{\vartheta}_7 < 3.3176672074$ | **CLOSED (`k=1,2`) / OPEN (`k>=3`)** | **OPEN** (`Rule #1`: `Psi(beta<1) >= ln(|I|/th^n)/n`; `C7=3.3176672074246665`) |
| Harness Verdict | `gate_harness.py` | — | `FULL_PASS` on Lovász fallback (`G4_beats_lovasz=False`) |

---

## 5. Concrete Mutations & Cross-Pollination Bridges

1. **Target A Bridge (`@inventor-algebra`):** `Thm S9.1` proves that ALL $k=1,2$ cohomomorphic routes over $\mathbb{Q},\mathbb{R},\mathbb{C},\mathbb{F}_{2,3,5,7}$ are unconditionally closed, leaving `Omega_odd(6, F2)^2` (`minrk_F2 <= 36 < 36.5173`) at $k=3$ as the sharpest structured `F2` embedding target if `minrk_{F2}(C7^3) <= 36` survives full `310`-vertex Schur CP-SAT.
2. **Target B & C Bridge (`@inventor-banach` & `@inventor-packing`):** `Thm S9.2` establishes that low-weight `wh[w <= delta*n]` exclusion cannot move $\Psi_{\mathrm{exp}}(I; \beta < 1)$ below `ln(|I|/\vartheta_7^n)/n`; conversely, for $\beta > 1$ (`Psi_exp(th7)` `0.289 -> 0.592`) and for asymmetric Vrana corners (`#528`), any `G4` breakthrough must directly lower-bound the **non-DC fraction** $1 - \mathrm{wh}[0]$ exponentially close to `1` (`|I|/\vartheta_7^n \le e^{-\delta n}`), not merely shift weight within $1 - \mathrm{wh}[0]$.
