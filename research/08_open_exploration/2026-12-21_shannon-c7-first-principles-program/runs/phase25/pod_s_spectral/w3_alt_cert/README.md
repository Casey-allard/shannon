# Pod S / W3 Phase 25 — independent verification of corrected P2 SOS arrays + alternative concavity path

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-143, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase25/pod_s_spectral/w3_alt_cert/` only |
| status | phase-25 complete; **corrected w1/w4 arrays independently verified; no SOS certificate exists (w1 numeric infeasible, no Gram/Farkas); new Hessian concavity evidence (negative definite at 100 random P2 vertices) but no proof/global certificate** |

## 0. Independent array/polynomial verification

Loaded read-only Phase24 w1/w4 corrected true-P2 arrays:
* `Lcoeff_trueP2.npy` and `Lcoeff_corrected.npy`: both length2925; max coefficient difference **2.06e-11**; constants **.95918106532324** vs **.95918106532345** (true uniform value); coefficient range [−59.69106562,65.94872601].
* `A_sos_trueP2.npz` vs `A_sos_corrected.npz`: both shape **(2925,16250)**, nnz **391,950**, arrays **identical** (diff max0, nnz diff0).
* Polynomial evaluation at 10 random true-P2 points (convex combos of uniform,p2,p1²,w4 vertex mapped z=Bᵀ(p−u)): max abs error vs direct L **1.79e-13**; constant true **.9591810653234492**.

## 1. Certificate status

* w1 corrected SDP (read from its summary): CLARABEL and SCS both **infeasible**, no Gram/PSD, no Farkas dual. w2 independent corrected arrays match (above) but no solver output. **No candidate SOS/Handelman certificate or dual exists to verify.**
* Phase23 w1 Handelman d3/d4 infeasible (reported), not independently re-solved; degree5 Handelman not attempted here; rational interval reconstruction not possible without a feasible Gram.
* No rigorous positive lower bound on P2 L and no exact/P2 proof obtained in this window.

## 2. New alternative observation: sampled strict concavity on P2 tangent

For the corrected cubic \(L\), tangent Hessian \(B^T H_L(p)B\) (B=null W, dim24) was computed numerically at uniform,p2,p1²,w4 vertex and **100 random true-P2 LP vertices** (Wp=M1,p≥0):
* known: uniform eig∈[−36.73,−22.11]; p2 [−59.91,−5.94]; p1² [−66.51,−4.17]; w4 [−63.23,−4.22] — all strictly negative.
* 100 random vertices: min eig **−66.2800**, max eig **−3.7650**, **0/100** with positive eigenvalue.
* Hessian of a cubic is affine in p. If \(B^TH_L(p)B\preceq0\) held at **all** vertices of P2, concavity on P2 would follow and the global minimum would be at a vertex. Sampled evidence supports concavity on the sampled convex hull, but **no exhaustive vertex list / no Hessian PSD certificate for all P2** was obtained, so this is not a rigorous proof. It is a concrete alternative route: certify −B^TH(p)B PSD for all p∈P2 (or enumerate vertices and use linearity).

## 3. Files

* `scripts/01_alt_check.py` → `outputs/01_alt_check.json` — array/polynomial verification, Hessian eigenvalues, w1 solver summary reference.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 4. Verdict / gaps

**Verified independently:** corrected w1/w4 L/A arrays agree; polynomial identity error1.8e-13; corrected constant .9591810653. **No certificate:** w1 numeric infeasible with no Gram/Farkas; w2 no solver output; no Handelman d5; no rational/interval proof. **Alternative evidence:** negative-definite tangent Hessian at all 104 sampled points/vertices → strong concavity evidence; proof would require all-vertex Hessian verification or exhaustive vertex enumeration, then sampled minimum .159996678354 at w4 support23 vertex (p2 .161684456312, uniform .959181065323). No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
