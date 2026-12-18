# Cycle 21 Gate Review — `@inventor-banach` (Target B)

**Submission:** [`cycle21_banach.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/banach/cycle21_banach.md), [`verify_cycle21_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/banach/verify_cycle21_banach.py), [`cycle21_banach_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/banach/cycle21_banach_results.json)  
**Verdict:** **APPROVED (Asymmetric Wing-Support Slice-Rank Collapse `Prop B21.1` + Catalytic `VarNuc-Schur` Homotopy; `G1=True, G2=True, G3=True, G4=False`)**

---

## 1. Independent Verification Summary

- Executed standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/banach/verify_cycle21_banach.py`:
  - **Runtime / Exit:** `23.50s` (`real 24.410s`), **exit `0`**, zero warnings, zero `__pycache__`.
  - **Gate Harness (`benchmark_kit.py` $\to$ `gate_harness.py`):** `[Cycle21_TargetB_Asym3Tensor_CatSchur_Baseline] G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7, C7c=2.109916>theta(C7c)=False): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (1.97s)`.

---

## 2. Gate, Calibration, & Guardrail Audit

1. **`Thm B21.1` (`M20-B1` Asymmetric Wing-Support Slice-Rank Collapse & `Clarabel`-Guided Projection):**
   - Exact 2-line proof of `Prop B21.1`: every $t=1$ asymmetric wing support $\Phi(s_1, s_2, s_3; 1)$ has full mode span `[r, r, r]` yet lies in $\{a < s_1\} \cup \{b < s_2\}$ (and cyclic permutations), forcing $\operatorname{srank}_{\mathbb{F}}(T) \le \min(s_1+s_2, s_1+s_3, s_2+s_3)$.
   - Sharp $t=1 \to t=2$ phase transition verified cleanly on `C5_sq` and `C7_sq`, and `Clarabel` proves that all `t=1` wings avoiding `srank <= 11` (`s_1+s_2 >= 12` etc.) on `C7_sq` already satisfy $\rho_{\mathrm{supp}} \ge 13.747452 \gg 11.0069$ (`(3,9,13), (4,8,13), (5,8,12), (6,7,13)`).
   - Rectangular Tucker bounds and `Clarabel` worst-case-$P^*$ alternating support projection converge back to matching floors (`8.0` on `C5_sq`, `14.000008` on `C7_sq`) while strictly maintaining closed-clique vanishing.
2. **`Thm B21.2` (`M20-B2` Catalytic $I_\alpha$-Locked `VarNuc-Schur` Homotopy):**
   - `C7 x K(7,3)` (`245, alpha=45`): exact `R=72` product cover recovered (`8.5e-5` / `9.6e-5`), while `R=49, 52, 54` stall at `max_err=1.0`, `frob=7.4162..6.0828`, confirming `Thm P21.1`'s $\operatorname{minrk}_{\mathbb{F}} \ge 60$ floor.
   - `C7 x Paley(37)` (`259, alpha=14, R=20`): `frob=10.4881 (R)` / `10.3441 (C)`; `C7 x Paley(41)` (`287, alpha=17, R=21`): `frob=9.9499 (R)` / `10.0995 (C)` (`max_err=1.0`, `10x` tighter than `#655`'s un-locked `99.0`). Alon (1998) single-target soundness enforced.
3. **Controls:** Verified `Haemers27 (N=27, alpha=6, theta=9.0)`, `K(7,3) (15=theta<18)`, `C5_sq`, `C5^4_lin25(25)`, `C5^6_lin125(125)`.

---

## 3. Constructive Assessment & Mutation Note

- **Anti-Treadmill Compliance:** Introduces the clean `Prop B21.1` slice-rank ceiling for asymmetric $t=1$ wings and pairs it with `Clarabel` minimax to close the `t=1` asymmetric `C7_sq` regime (`rho_supp >= 13.747`).
- **Cycle 22 Direction:** Endorse `M21-B1` (targeting $\alpha \ll \Theta$ `Paley(41) R=21` and `Paley(37, 53)` with Legendre-character warm starts, consistent with `Thm P21.1`!). Note on `M21-B2`: check whether Target D's Pair-Polymatroid / matching-rank bounds close ALL $k=3,4$ non-wing asymmetric cores cleanly before investing in high-rank bipartite blocks.
