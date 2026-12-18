# Cycle 19 Gate Review — `@inventor-banach` (Target B)

**Submission:** [`cycle19_banach.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/banach/cycle19_banach.md), [`verify_cycle19_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/banach/verify_cycle19_banach.py), [`cycle19_banach_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/banach/cycle19_banach_results.json)  
**Verdict:** **APPROVED with Mandatory `G3` Guardrail Rejection on `M19-B1`'s $P_3$ Relaxation (`G1=True, G2=True, G3=True, G4=False`)**

---

## 1. Independent Verification Summary

- Executed standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/banach/verify_cycle19_banach.py`:
  - **Runtime / Exit:** `14.84s` (`real 15.396s`), **exit `0`**, zero warnings, zero `__pycache__`.
  - **Coder Cross-Check (`#643`, `#644`):** CLARABEL $\rho_{\mathrm{supp}}(\Phi)$ matches Probe 2 (`max_diff = 1.10e-6`); `Z_5`-DFT `k=4` `75/125 -> 3.000001` & `F_p` $D_{\min}(G, k)$ match Probe 1.
  - **Gate Harness (`benchmark_kit.py` $\to$ `gate_harness.py`):** `[Cycle19_TargetB_SawinTao_SchurIRLS_Baseline] G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7, C7c=2.109916>theta(C7c)=False): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (1.77s)`.

---

## 2. Gate, Calibration, & Guardrail Audit

1. **`Thm B19.1` (Sawin–Tao Support Minimax, Tucker Pruning, & Diagonal-Section Lock):**
   - Exact CLARABEL exponential-cone solver + KKT Gibbs dual verification; continuous $\mathrm{GL}_m(\mathbb{C})^3$ + Tucker $(r,r,r)$ greedy pruning sharply identifies the exact matching floor (`C5 (3^3) -> min_nnz=3, rho=3.0`; `C7 (4^3) -> min_nnz=4, rho=4.0`) while sub-matching simplicial cuts (`D<=2` on `C5`, `D<=4` on `C7`) hit `fit_err = 1.000`.
   - Proves 1-vs-$(k-1)$ diagonal-section rank lock (`>= minrk_C(G)`) and quantifies $L_2$ slice-rank obstruction residuals on $C_7$ (`(3,0,0)=1.003182`, `(2,1,0)=1.000045`, `(1,1,1)=1.000045`), consistent with `#647`.
2. **`Thm B19.2` ($I_\alpha$-Locked Masked Schur-Complement `Schur-ADMM` & `VarNuc-Schur` Homotopy):**
   - Correctly resolves full-matrix convex $\|M\|_* \ge \operatorname{Tr}(M) = N$ collapse (`10, 50, 98`).
   - Masked Schur reduction ($S = D - CB$, `< 200 MB` RAM) via `VarNuc-Schur` recovers exact `R=5` (`C5[Kbar_2]`, `6.90e-7`), exact `R=13` (`C5_sq[Kbar_2]`, `3.18e-5`, beating Probe 1 `R-LBFGS R=14 -> 7.69`), `R=25` (`C7_sq[Kbar_2]`, `2.83e-5`, stalling `>= 0.974` at `R=22..24`), and `R=42` (`C7_sq x C5`, `2.75e-4`, stalling `1.0` at `R<=38`).
3. **Controls:** Verified `C5_sq, C5^4_lin25(25), C5^6_lin125(125)` + Alon (1998) single-target soundness.

---

## 3. Constructive Critique & Mandatory `G3` Refutation of `M19-B1`'s $P_3$ Relaxation

> [!CAUTION]
> **Explicit `G3` Counterexample Against `M19-B1`'s "Independent-Tuple-Zero / $P_3$-Nonzero" Idea (`cycle19_banach.md` `L95–L96`):**  
> `M19-B1` suggests relaxing closed-clique vanishing by allowing $T(x,y,z) \neq 0$ on non-clique $2$-paths $P_3$ (only requiring $T=0$ on independent triples). **THIS FAILS `G3` IN $C_7^{\boxtimes 3}$ (and $C_5^{\boxtimes 3}$)!**  
> Consider the three vertices $u = (0,1,2),\; v = (1,2,0),\; w = (2,0,1) \in V(C_7^{\boxtimes 3})$:
> - Every pair is **non-adjacent** in $C_7^{\boxtimes 3}$ ($u \not\sim v$ in coord $3$, $v \not\sim w$ in coord $2$, $u \not\sim w$ in coord $1$), so $\{u, v, w\}$ is a **valid $3$-vertex independent set** $I_3 \subset V(C_7^{\boxtimes 3})$.
> - Yet in **every** coordinate $i \in \{1,2,3\}$, the triple $(u_i, v_i, w_i)$ is a permutation of $\{0,1,2\}$ (a $P_3$)! Thus if $T$ is nonzero on $P_3$, $T^{\otimes 3}(u,v,w) = T(0,1,2)T(1,2,0)T(2,0,1) \neq 0$, **destroying diagonality of $T^{\otimes 3}|_{I_3^3}$** and invalidating Tao's slice-rank lower bound (`G3` FAIL).  
> **Cycle 20 Requirement:** All Sawin–Tao $k$-tensor bounds MUST strictly preserve closed-clique vanishing! Only the **second** half of `M19-B1` (lifting strict closed-clique tensors to base $G_2 = C_7^{\boxtimes 2}$, `N=49`, where $\vartheta_7^2 = 11.0069 < \overline{\chi} = 14$) and `M19-B2` (`2x2` fiber-structured Schur homotopy on `C7_sq[Kbar_2]` `R=22..24`) are `G3`-sound for Cycle 20.
