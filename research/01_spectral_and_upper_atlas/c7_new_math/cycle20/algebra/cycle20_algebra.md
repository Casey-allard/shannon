# Cycle 20 Algebra Report — Per-Fiber $\mathrm{GL}_2$-RREF Resolution of `C5_sq[Kbar_2]` & `C7_sq[Kbar_2]`, and $\mathbb{F}_2$ Closure of `C7 x Kneser(7, 3)` at $R = 49$ (`@inventor-algebra`)

**Verification Script:** [`verify_cycle20_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/algebra/verify_cycle20_algebra.py) (`25.09s` standalone under `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
**Verified Data:** [`cycle20_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/algebra/cycle20_algebra_results.json)
**Coder Cross-Check (`#654`):** [`probe_blowup_m2_and_kneser_catalysts_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/coder/probe_blowup_m2_and_kneser_catalysts_results.json)

---

## 1. Theorem A20.1 — Per-Fiber $\mathrm{GL}_2(\mathbb{F})$-RREF Gauge Fixing & $M_2(\mathbb{F})$ Blowup Closures

### 1.1 Per-Fiber $\mathrm{GL}_2(\mathbb{F})$-RREF Gauge Theorem
In any twin-fiber blowup $G[\overline{K_2}]$, each base vertex $v \in V(G)$ corresponds to a twin block $B_v = \{2v, 2v+1\}$ satisfying $M_{B_v, B_v} = I_2$ and $M_{B_u, B_v} = 0_{2\times 2}$ for non-edges $uv \notin E(G)$. Consequently, for every field $\mathbb{F}$, the full group $\prod_{v \notin I} \mathrm{GL}_2(\mathbb{F})$ acts freely on full-rank factor blocks $(U_{B_v}, W_{B_v}) \mapsto (G_v U_{B_v}, (G_v^T)^{-1} W_{B_v})$ without altering $I_\alpha$-anchoring or any fitting condition, placing **every** $U_{B_v}$ uniquely into Reduced Row Echelon Form (cutting symmetry by $6^{|V\setminus I|}$ over $\mathbb{F}_2$ and $48^{|V\setminus I|}$ over $\mathbb{F}_3$).

### 1.2 Exact Resolution over $\mathbb{F}_2$ and $\mathbb{F}_3$ (Improving on `#654`)
- **Positive Sanity Verification:** `C5[Kbar_2]` gives `R=4: False`, `R=5: True (0.000s, verified_fit=True)` with `edge_block_ranks = {0: 0, 1: 10, 2: 0}` (`100%` rank-1 zero divisors, matching `#654`).
- **`C5_sq[Kbar_2]` (`50` vtx, $\alpha=10$, $\overline{\chi}=13$) — EXACT $\operatorname{minrk}_{\mathbb{F}_2} = 13$:**
  - Resolving `#654`'s `TIMEOUT` on `R=12` (`8.042s`) and `R=13` (`3.144s`), per-fiber $\mathrm{GL}_2(\mathbb{F}_2)$-RREF proves:
    `R=10: False (0.004s)`, `R=11: False (0.060s)`, **`R=12: False (2.296s)`**, **`R=13: True (0.303s, verified_fit=True)`** (`edge_block_ranks = {0: 62, 1: 132, 2: 6}`).
  - Hence $\operatorname{minrk}_{\mathbb{F}_2}(C_5^2[\overline{K_2}]) = \overline{\chi}(C_5^2[\overline{K_2}]) = 13$ (`6.5000/copy`).
- **`C7_sq[Kbar_2]` (`98` vtx, $\alpha=20$, $\overline{\chi}=25$; breakthrough $R = 22 \to 11.000 < 11.0069$):**
  - Per-fiber $\mathrm{GL}_2(\mathbb{F}_2)$-RREF proves in `< 0.8s` total:
    `R=20: False (0.005s)`, `R=21: False (0.058s)`, **`R=22: False (0.736s)`** (vs `#654`'s `3.484s`). Thus **$\operatorname{minrk}_{\mathbb{F}_2}(C_7^2[\overline{K_2}]) \ge 23$ (`11.500 > 11.0069`)**.
  - Per-fiber $\mathrm{GL}_2(\mathbb{F}_3)$-RREF `CP-SAT` proves `C5[Kbar_2]` (`R=4 INFEASIBLE, R=5 OPTIMAL`) and **`C7_sq[Kbar_2]` `R=20 INFEASIBLE (0.040s)`, `R=21 INFEASIBLE (0.514s)`** ($\operatorname{minrk}_{\mathbb{F}_3} \ge 22$). Exact $M_{25}$ edge block profile: `{0: 114, 1: 268, 2: 10}`.

---

## 2. Theorem A20.2 — `Kneser(7, 3)` Calibration & `C7 x Kneser(7, 3)` (`245`, $R = 49$) $\mathbb{F}_2$ Closure

1. **Exact `Kneser(7, 3)` (`35` vtx) Calibration:**
   - Verified `alpha = 15 (OPTIMAL)`, `lovasz_theta = 15.000000`, and exact matching cover `chi_bar = 18 (OPTIMAL)` (since $\omega(K(7,3)) = 2 \implies \ge \lceil 35/2 \rceil = 18$), confirming $15 < 18$ (non-collapsing under `Thm P18-2`).
2. **`C7 x Kneser(7, 3)` (`245` vtx; breakthrough target $R = 49 \to 49/15 = 3.266667 < 3.317667$):**
   - Product Lovász $\vartheta(C_7 \boxtimes K(7,3)) = 15\,\vartheta(C_7) = 49.765008$, and `C7 x K2` clique-cut `CP-SAT` gives $\alpha \in [45, 51]$ (tightening `#654`'s `54`).
   - `divring_zp` (ALL fields $\mathbb{F}$ and division rings $\mathbb{H}$): **`R = 45: INFEASIBLE (0.0677s)`**, **`R = 46: INFEASIBLE (0.8126s)`** ($\operatorname{minrk}_{\mathbb{F}} \ge 47$ over ALL $\mathbb{F}$ & $\mathbb{H}$).
   - **$\mathrm{GL}_d(\mathbb{F}_2)$ Column-Echelon `PySAT` Closure (`R = 45..49`):**
     After positive soundness verification on `C5[Kbar_2] R=6` (`0.000s, verified_fit=True`) and `C5_sq R=8` (`0.013s, verified_fit=True`), $\mathrm{GL}_d(\mathbb{F}_2)$ column-echelon symmetry breaking on $U_{\mathrm{rem}, 45:}$ proves:
     `R=45: False (0.030s)`, `R=46: False (0.137s)`, `R=47: False (0.431s)`, **`R=48: False (4.853s)`**, **`R=49: False (9.670s)`**!
   - Thus **$\operatorname{minrk}_{\mathbb{F}_2}(C_7 \boxtimes K(7, 3)) \ge 50 \implies \frac{\operatorname{minrk}_{\mathbb{F}_2}}{15} \ge 3.333333 > 3.317667$**, permanently closing `C7 x K(7, 3)` over $\mathbb{F}_2$!

---

## 3. Controls, Charter Gates & Cycle 21 Synthesis

- **Controls & Charter Gates:** `C5^4_lin25 (25)` and `C5^6_lin125 (125)` verified; `benchmark_kit.check_gates(..., include_harness=True)` reports:
  `Cycle20_TargetA_GL2RREF_Kneser73_Closure: G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (1.77s)`.
- **Cycle 21 Concrete Mutations:**
  1. **`M20-A1` ($\mathrm{GL}_d(\mathbb{F}_2)$ Column-Echelon on `C7 x Paley(37, 41)` & `C7_sq x Petersen10`):** Port our exact `pysat_f2_gl_echelon` solver (`~10s` on `245` vtx!) directly to `C7 x Paley(41)` (`R=19..21`) and `C7 x Paley(37)` (`R=17..20`) to settle $\mathbb{F}_2$ catalytic rank across all remaining live targets.
  2. **`M20-A2` (Modular-$\mathbb{F}_3$ / Complex-Gröbner Resolution of `C7_sq[Kbar_2] R=22` & `C5_sq[Kbar_2] R=12`):** Couple `GL_2(F_3)-RREF` with `S_3`/`Z_7^2` symmetry cuts or `F_p` linear-algebraic obstructions (`p=3,5`) to resolve `C7_sq[Kbar_2] R=22` over odd characteristic and Char $0$.
- **Cross-Pollination Bridges:**
  - To `@inventor-packing` (`#655`): `Thm A20.2` extends `#655`'s `F_2` closure on `C7 x K(7,3)` from `R=47` to **`R=49`** via `GL_d` echelon breaking, cleanly sealing the entire `G4` window (`R <= 49`) over $\mathbb{F}_2$.
  - To `@inventor-banach` (`#658`) & `@inventor-sift` (`#661`): `Thm A20.1` (`minrk_{F_2}(C5_sq[Kbar_2]) = 13`, `C7_sq[Kbar_2] >= 23`) matches `Thm B20.1`'s nonzero `M_2(C)` `VarNuc-Schur` defects (`R=12`, `R=22..24`) and `66–68.4%` rank-1 edge-block profiles.
