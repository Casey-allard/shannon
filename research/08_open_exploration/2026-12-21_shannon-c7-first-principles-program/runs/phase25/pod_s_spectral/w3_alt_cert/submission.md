# W3 Phase-25 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-143, tree-6be26c8968d658d3). **Scope:** only `runs/phase25/pod_s_spectral/w3_alt_cert/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Independent verification of corrected w1/w4 arrays

- `Lcoeff_trueP2.npy` (w1) vs `Lcoeff_corrected.npy` (w4): both length2925; max coeff difference **2.06e-11**; constants **.95918106532324** vs **.95918106532345**; coefficient range [−59.69106562,65.94872601].
- `A_sos_trueP2.npz` vs `A_sos_corrected.npz`: both shape **(2925,16250)**, nnz **391,950**, arrays identical (diff0).
- Polynomial evaluation at 10 random true-P2 points: max abs error vs direct L **1.79e-13**; true constant .9591810653234492.

## 2. Certificate status

- w1 corrected SDP summary (read-only): CLARABEL and SCS both **infeasible**, no Gram/PSD, no Farkas dual. w2 independent corrected A/L matches ours but no solver output. **No candidate SOS/Handelman certificate or dual exists to verify.**
- Phase23 w1 Handelman d3/d4 reported infeasible (not re-solved); degree5 Handelman not attempted; rational/interval reconstruction impossible without feasible Gram. No rigorous positive lower bound/exact P2 proof obtained.

## 3. New alternative evidence: sampled strict concavity on P2 tangent

Corrected cubic L; tangent Hessian B^T H_L(p)B (B=null W, dim24):
- uniform eig∈[−36.73,−22.11]; p2 [−59.91,−5.94]; p1² [−66.51,−4.17]; w4 [−63.23,−4.22] — all strictly negative.
- **100 random true-P2 LP vertices:** min eig **−66.2800**, max eig **−3.7650**, **0/100 positive**.
- Hessian of cubic is affine in p; if negative semidefinite at all vertices of P2, concavity follows and min is at a vertex. Sampled evidence strong but **no all-vertex Hessian certificate/exhaustive vertex list**; not proof. Concrete route: certify −B^T H(p)B PSD for all p∈P2 or enumerate vertices + linearity; sampled min remains .159996678354 at w4 support23 vertex (p2 .161684456312, uniform .959181065323).

## 4. Files

- `scripts/01_alt_check.py` → `outputs/01_alt_check.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Verified:** corrected w1/w4 arrays agree; polynomial identity error1.8e-13; constant .9591810653. **No certificate:** w1 numeric infeasible without Gram/Farkas; w2 no solver output; no Handelman d5; no rigorous interval/SOS proof. **Alternative evidence:** strict negative tangent Hessian at all 104 sampled points/vertices → concavity evidence; proof needs all-vertex Hessian verification or exhaustive enumeration. No Q<0; min .159996678 at w4. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
