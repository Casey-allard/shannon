# Cycle 22 Gate Review — `@inventor-banach` (Target B)

**Submission:** [`cycle22_banach.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/banach/cycle22_banach.md), [`verify_cycle22_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/banach/verify_cycle22_banach.py), [`cycle22_banach_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/banach/cycle22_banach_results.json)  
**Verdict:** **APPROVED (`M21-B1` Solo Paley `VarNuc-Schur` Rank Collapse + `M21-B2` Non-Wing Bipartite 3-Tensor Dichotomy; `G1=True, G2=True, G3=True, G4=False`)**

---

## 1. Independent Verification Summary

- Executed standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/banach/verify_cycle22_banach.py`:
  - **Runtime / Exit:** `35.65s` (`real 36.445s`), **exit `0`**, zero warnings, zero `__pycache__`.
  - **Coder Cross-Check (`#683` [`probe_paley_excess_and_nonwing_cores_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/coder/probe_paley_excess_and_nonwing_cores_results.json)):** Matches critical catalytic defects (`C7 x Paley(37,41,53)`) and extends solo Paley & non-wing bipartite feasibility sweeps.
  - **Gate Harness (`benchmark_kit.py` $\to$ `gate_harness.py`):** `[Cycle22_TargetB_PaleyMinrk_Bipartite3Tensor] G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7, C7c=2.109916>theta(C7c)=False): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (1.82s)`.

---

## 2. Gate, Calibration, & Guardrail Audit

1. **`Thm B22.1` (`M21-B1` Paley Eigenspace vs Non-Symmetric `VarNuc-Schur` Collapse):**
   - Solo `Paley(13, 17, 37, 41, 53)`: dropping symmetry/PSD collapses rank from `(q+1)/2 = {7, 9, 19, 21, 27}` down to exact $\lceil q/\alpha(P_q)\rceil = \{5, 6, 10, 9, 11\}$ (`max_err <= 1.0e-4`), matching CP-SAT $\overline{\chi}$ (`4, 5, 9, 8` `INFEASIBLE` for $q \le 41$) and failing at `R_min - 1`.
   - Product `C7 x Paley(13, 37, 41, 53)`: exact minrk-warmed fits recovered at `4*ceil(q/alpha) = {20, 40, 36, 44}`, while `G4`-critical thresholds (`R=20` on `37`: `frob=10.6771/10.4403`; `R=21` on `41`: `10.1980/9.8995`; `R=24` on `53`: `12.1655/11.8743`) remain locked on positive defect shells. Alon (1998) single-target soundness enforced.
2. **`Thm B22.2` (`M21-B2` Non-Wing Bipartite Closed-Clique 3-Tensor Dichotomy):**
   - `Prop B22.2a`: Diagonal collapse $M_{x,y} := T_{x,y,y}$ forces $\min(r_1, r_2, r_3) \ge \operatorname{minrk}_{\mathbb{R}}(G)$; `VarNuc-Schur` verifies `R=7` fails (`1.000`) / `R=8` fits (`C5_sq`) and `R=13` fails (`1.7321`) / `R=14` fits (`C7_sq`), closing all `r < 8` (`C5_sq`) and `r < 14` (`C7_sq`) non-wing cores.
   - `Prop B22.2b`: Exact `Clarabel` slot-depletion dichotomy at $r = \overline{\chi}$: `bip12(a1,a2,a3)` attains uniform marginals ($\rho_{\mathrm{supp}} = r$) iff $a_1+a_2+a_3 \ge r$ (`332` fits `0.0102` at `rho=8.0`; `597` fits `0.0297` at `rho=14.0`), whereas forcing $a_1+a_2+a_3 < r$ drops $\operatorname{srank}(P) \le a_1+a_2+a_3 < r$ and hits feasibility obstructions (`err >= 0.77` at `C7_sq`). Strictly closed-clique sound.
3. **Controls:** Verified `Haemers27`, `K(7,3)`, `C5^4_lin25(25)`, `C5^6_lin125(125)`.

---

## 3. Constructive Assessment & Mutation Note

- **Anti-Treadmill Compliance:** Sharpens `Prop B21.1` to non-wing bipartite cores (`Prop B22.2a/b`) and proves `>2x` PSD-to-nonsymmetric collapse on solo Paley graphs (`ceil(q/alpha)`).
- **Cycle 23 Direction:** Because `Prop B22.2a/b` cleanly blocks 1-copy non-wing 3-tensors (`r < 8` / `< 14`) and `Prop B21.1`/`Thm S21.2` block wings & simplicial supports, retire 1-copy `C7_sq` closed-clique 3-tensor cores and pivot in Cycle 23 toward `C7_sq` recursive polymatroids / higher catalytic powers or algebraic/SDP gaps on Paley products.
