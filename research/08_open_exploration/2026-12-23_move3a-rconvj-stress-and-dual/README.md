# Move 3a — Stress-Test of `R_{conv-J}` & Single-Slope `R_{lin}^{(2 ln 2)}` on `d = 12..24` Crystals and Non-Crystal `P_n` Blind Spots

**Date:** 2026-12-23 · **Status:** closed (verified independently, zero shared code)  
**Seam:** `S1` (all-$n$ `u_1`-face entropy on $\mathcal{P}_n = \Delta(\mathbb{Z}_7^n) \cap \ker(A_n)$)  
**Ground-truth corridor (unchanged):** `3.2588407547461085 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`

## 1. Question & Closed Assumptions Broken
Moves beyond Move 1's saved `n=6, 12` baseline by testing the **simplest possible** relaxation in the entire `T2-1` chain — the **pure single-slope, no-log, no-cusp, 2-replica collision inequality**:
$$R_{\mathrm{lin}}^{(2\ln 2)}(p) \;:=\; 2\ln 2 \sum_{i=1}^n \big(1 - \mathbb{E}_q[C_i]\big) - \ln(1/u_1)\,\mathbb{E}_q[a] \;\le\; R_{\mathrm{conv}\text{-}J}(p) \;\le\; R_{\mathrm{conv}}(p) \;\le\; R_\varphi(p) \;\le\; H(p) - L_n,$$
equivalently $\rho(p) := \frac{\sum_{i=1}^n (1 - \mathbb{E}_q[C_i])}{\mathbb{E}_q[a]} \ge \rho_{\mathrm{crit}} := \frac{\ln(1/u_1)}{2\ln 2} = 0.424774595$.

Unlike Phases 14–102 (which scanned linear `F_2` hitting-plane crystals only), Probe 2 explicitly tests **non-crystal LP + Frank-Wolfe extreme points of $\mathcal{P}_2, \mathcal{P}_3$** and **exact non-crystal multi-coset blind-spot mixtures** $p_w(x) = w(Kx \bmod 7) / |K^\perp| \in \mathcal{P}_6, \mathcal{P}_{12}$.

## 2. Verified Outcomes

### Probe 1 — Adversarial `n = 12..24` Hitting-Plane Crystals (`20.42 s`, [`results_probe1.json`](results_probe1.json))

| `n` | Sharpest Witness | `|S(K)|` | **`R_lin^{(2 ln 2)}`** | `R_conv_J` | `R_conv` | `R_phi` | **`rho(p)`** (vs `0.4248`) |
|---:|---|---:|---:|---:|---:|---:|---:|
| `12` | `n12_A` | `171` | **`+0.217911`** (`+0.01816/c`) | `+0.217911` | `+0.222931` | `+0.631184` | **`0.462852`** |
| `15` | `n3_n12A` (TFT) | `665` | **`+0.336665`** (`+0.02244/c`) | `+0.382005` | `+0.417333` | `+0.854538` | **`0.468699`** |
| `18` | `n6Ks_n12A` (TFT) | `2,277` | **`+0.390059`** (`+0.02167/c`) | `+0.390059` | `+0.436261` | `+0.979844` | **`0.469154`** |
| `21` | `n9_n12A` (TFT) | `10,315` | **`+0.574438`** (`+0.02735/c`) | `+0.695484` | `+0.797783` | `+1.293266` | **`0.474912`** |
| `24` | `n12A_n12A` (TFT) | `29,241` | **`+0.435821`** (`+0.01816/c`) | `+0.435821` | `+0.445861` | `+1.262368` | **`0.462852`** |

### Probe 2 — Non-Crystal Extreme Points & Multi-Coset Blind-Spot Mixtures (`17.07 s`, [`results_probe2.json`](results_probe2.json))

| Test Class | `min R_lin` | `min R_conv_J` | `min R_conv` | `min R_phi` | `min R_2` | Note |
|---|---:|---:|---:|---:|---:|---|
| `P_2` (200 LP + FW, all orders) | **`+0.349120`** | `+0.349120` | — | `+0.454437` | `+0.354282` | Exact $\mathcal{P}_2$ (`< 1e-8`) |
| `P_3` (150 LP + FW, all orders) | **`+0.606091`** | `+0.606091` | — | `+0.762575` | `+0.606929` | Exact $\mathcal{P}_3$ (`1.2e-15`) |
| `n6_K` coset mixtures | **`+0.213087`** | `+0.219455` | `+0.250195` | `+0.335366` | `+0.192124` | `2cos:e0-e2:lam=0.001+swap` |
| `n6_Kstar` coset mixtures | **`+0.174994`** | `+0.174994` | `+0.175212` | `+0.332476` | `+0.032973` | `2cos:e3+e4:lam=0.001` |
| `n12_A` coset mixtures | **`+0.221025`** | `+0.221025` | `+0.226049` | **`+0.613972`** | `-0.089345` | `R_phi` dips below `0.6312` |
| `n12_B` coset mixtures | **`+0.295662`** | `+0.295662` | `+0.298038` | `+0.636118` | `-0.010722` | `R_phi` dips below `0.6582` |

*(Exact `n=3` coset-mixture identity verified against brute 343-vector evaluation: `P_3_err = 1.39e-17`, `formula_err = 1.11e-15`.)*

## 3. Verdicts & Exact Analytic Target Unlocked
- **`R_lin^{(2 ln 2)}`, `R_conv_J`, `R_conv`, and `R_phi`: ALL `SURVIVE`** (zero counterexamples across every tested crystal up to `n=24`, non-crystal `P_2/P_3` LP+FW extreme points, and `P_6/P_12` multi-coset blind-spot mixtures).
- **Important honest caveat:** These are finite-`n` stress tests, **not** an all-`n` proof. Also `n=15..24` stayed within `|S(K)| <= 40,000` (so `n21` / `n42` low-`R_phi` Phase-95/96 records like `0.04508/c` have far larger `|S(K)|` and were not covered here).
- **Exact analytic prize uncovered for `S1`:** If the **single-slope, no-log, 2-replica collision inequality**
  $$\sum_{i=1}^n \Pr_q\!\big(Y_i^{(1)} \ne Y_i^{(2)} \mid X, Y_{<i}^{(1)} = Y_{<i}^{(2)}\big) \;\ge\; \Big(\frac{\ln(1/u_1)}{2\ln 2} + c\Big)\,\sum_{i=1}^n \Pr_q(Y_i \ne X_i) \qquad (c > 0)$$
  holds uniformly on $\mathcal{P}_n$ (current finite empirical floor: `0.462852` vs `0.424775`, margin **`+0.0381`**), it **unconditionally implies $\Theta(C_7) < \vartheta(C_7)$** with zero logs, zero `phi_3` cusp, and zero Jensen loss!

## 4. Verification
- [`checks/verify_move3a.py`](checks/verify_move3a.py) (zero shared code): **`OVERALL: PASS | failed=[]`** (`n12_A` err `1.64e-14`, `n=3` coset-vs-brute err `2.26e-14`, `P_3` worst `R_lin` err `9.55e-15`, `n12_A` coset `R_phi` err `4.09e-14`).
