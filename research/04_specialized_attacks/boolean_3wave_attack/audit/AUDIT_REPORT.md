# Step 4: Independent Zero-Shared-Code Red-Team Audit Report

**Overall Verdict:** **PASS**
**Script:** [`verify_boolean_3wave.py`](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/audit/verify_boolean_3wave.py) $\to$ [`audit_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/audit/audit_out.json)

---

## 1. Subagent 1 (`coupled_3wave/`) Independent Verification

**Section Verdict:** **PASS**

### 1.1 Independent FFT & Direct $O(N^2)$ $K_3 - 1$ Recomputation (`expA1_out.json`)

| Witness | $M$ | $\max(S)$ | Real $S^2 - B*\sigma^2$ Err | FFT $K_3 - 1$ $L^2$ | Direct $O(N^2)$ $K_3 - 1$ $L^2$ | Max Diff vs `expA1` | Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| `C_5^2 (5)` | 5 | 1 | `4.44e-17` | `1.73e-15` | `1.40e-15` | `2.74e-48` | **PASS** |
| `C_7^3 (33)` | 33 | 1 | `2.80e-16` | `3.66e-14` | `6.42e-14` | `2.78e-17` | **PASS** |
| `C_7^5 (367)` | 367 | 1 | `4.70e-16` | `2.61e-12` | `—` | `0.00e+00` | **PASS** |
| `C_7^7 multi-fiber chiral (3430)` | 3430 | 1 | `4.67e-16` | `1.50e-10` | `—` | `2.22e-16` | **PASS** |
| `H_4 = (1,2,3,1)^perp` | 343 | **3** | — | `1372.0000` ($L^\infty$) | **`1372.0000`** ($L^\infty$) | `0.00e+00` | **PASS** |

### 1.2 `expA2_out.json` Consistency Spot-Checks
- **Flat density ($d=2..7$):** PASS (exact Parseval relative errors matched to $< 10^{-12}$, $R_d/q_0 = 0$).
- **Stage 15 $S_3, S_3^{\otimes 2}$:** PASS ($R_d/q_0 = 0$, $\min(\sigma) < 0$, $\max(S) = 1$, $K_3 - 1$ viol $> 70$).
- **Test 2A (`C_5^2, C_7^2..4`):** PASS (DOF $= n^d - (n-2)^d$ exact; signed solutions $< 10^{-6}$ for $C_7^3, C_7^4$).
- **Test 2B-(i) (`C_5^2` calibration & `C_7^2..4`):** PASS (`C_5^2` loss $= 5.39 \times 10^{-18} < 10^{-12}$; `C_7^{2..4}` infeasible $> 0.02$).
- **Test 2B-(ii) (`R_d/q_0` & $\eta_{\mathrm{eff}}$):** PASS (all $\eta_{\mathrm{eff}} = (1 + R_d/q_0)^{1/d} - 1$ exact to $< 10^{-12}$).

---

## 2. Subagent 2 (`analytic_theory/`) Independent Verification

**Section Verdict:** **PASS**

### 2.1 Route B1 (Dual Shell Concentration & Mod-7 Fusion)
- **`b_1(k)` exact values:** max diff `1.11e-16` (**PASS**).
- **Mod-7 $5/7$ fusion table (`T_7`, `P_7`):** exact match = `True`, `P_7` max diff = `0.00e+00`, stop-band destruction fraction = `0.714285714286` ($= 5/7$).
- **Saddle-point bound $\mathbb{E}_{\mu_S}[n_3/d] \le 0.23010359$:** independent exact root-find gives `0.230103585239` (4D SLSQP: `0.230103585239`, diff vs `routeB1_out.json` = `6.86e-14` — **PASS**).

### 2.2 Route B2 (Independent From-Scratch Linear Delsarte/MacWilliams LPs via HiGHS)

| Field / $d$ | Folded Orbits | $\|\tilde{U}\tilde{U}^T - I\|_\infty$ | Primal Opt | Certified Dual UB | Max Dual Rel Viol | Rel Diff vs `routeB2` | Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| $\mathbb{F}_5^\times$, $d=4$ | 9 | `1.67e-15` | `25.000000` (exact `25.0`) | `25.000000` | `2.60e-15` | `1.42e-16` | **PASS** |
| $\mathbb{F}_5^\times$, $d=6$ | 16 | `3.33e-15` | `125.000000` (exact `125.0`) | `125.000000` | `2.69e-15` | `1.93e-15` | **PASS** |
| $\mathbb{F}_7^\times$, $d=5$ | 20 | `3.00e-15` | `343.000000` | `343.000000` | `1.20e-14` | `6.63e-16` | **PASS** |
| $\mathbb{F}_7^\times$, $d=7$ | 42 | `4.11e-15` | `4202.508391` | `4202.508391` | `3.32e-13` | `8.66e-16` | **PASS** |
| $\mathbb{F}_7^\times$, $d=10$ | 98 | `5.33e-15` | `159880.204463` | `159880.204464` | `5.48e-12` | `1.10e-13` | **PASS** |
| $\mathbb{F}_7^\times$, $d=13$ | 190 | `7.55e-15` | `5887605.322827` | `5887605.323725` | `1.52e-10` | `4.03e-14` | **PASS** |
| $\mathbb{F}_7^\times$, $d=18$ | 448 | `1.10e-14` | `2370889573.946061` | `2370889605.075860` | `1.31e-08` | `1.34e-12` | **PASS** |

- **Minor Report Typo Flagged:** REPORT_ANALYTIC_THEORY.md line 96 prints log_7(theta(C_7)) = 0.61629909, whereas exact value (and routeB2_out.json) is 0.61629870 (4e-7 typo in report prose). (JSON `routeB2_out.json` is exact to `0.00e+00`).

### 2.3 Route B3 (Exact Boolean 3-Wave Identity & Adversary Consistency)
- **Identity $W_{3\mathrm{wave}}(f) = (1 - 2\rho_f)^2 \sum_{k \in \mathcal{P}_d} |\widehat{f}(k)|^2$:** verified to $< 10^{-12}$ on `C7^1_opt_3`, `C7^2_opt_10`, `C7^5_linear_343`, and `C5^2_linear_5` (**PASS**).
- **Note:** routeB3_out.json C7^3_opt_33 has E/M^3 = 0.289534 (vs 0.228430 in expA1_out.json), reflecting two distinct non-isomorphic maximum 33-sets of C_7^3.

---

## 3. Strict Workspace & Read-Only Hygiene Audit

**Section Verdict:** **PASS**
- Stray executables / `.pyc` / `.bin` / `.o` / `.so` / `__pycache__` in `boolean_3wave_attack/`: `0`
- Files in scratch dir: `0`
- Modified tracked files across `26` read-only paths: `0`
