# Pod S / W3 Phase 10 — n=2 certification attempt and entropy-gap bound

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-97, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase10/pod_s_spectral/w3_n2_cert/` only |
| status | phase-10 complete; **collision/Rényi-2 bound for n=2 still open** (no counterexample); **new rigorous-up-to-LP entropy bound H(p)≥2.40164894 > L_n=2lnθ=2.39852378 for all p∈P_2**; (17/16)L_n=2.54843151 not reached by this crude bound |

## 0. One-screen answer

**Setup.** \(P_2=\{p\ge0,\sum p=1,\hat p(\xi)=0\ \forall\xi\in B^2\setminus\{0\}\}\), \(B=\{0,\pm1,\pm2\}\). Target collision \(\|p\|^2\le7^{-4/3}=0.0746797084\) (Rényi-2; implies H≥2.594546865). Task also names weaker entropy-gap target with value 2.3985238 = \(L_n=2\ln\vartheta\).

**1. New positive result: entropy floor from max atom (rigorous up to LP tolerance).**
HiGHS LP for \(M_1=\max_{p\in P_2}\max_i p_i\) gives
\[
M_1=0.0908519722822264\qquad(\text{optimal}).
\]
For any probability distribution on any number of atoms with all weights ≤m, entropy is minimized by filling \(k=\lfloor1/m\rfloor\) atoms at m and putting the remainder \(r=1-km\) on one further atom. With m=M1: k=11, r=0.0006283049, hence
\[
\boxed{H(p)\ \ge\ -11M_1\ln M_1-r\ln r=2.4016489393521017
\ >\ L_n=2\ln\vartheta=2.398523775160116}
\]
for every p∈P2. Margin +0.00312516. This proves the **weaker entropy-gap target \(H\ge2\ln\vartheta\)** for n=2 (up to the numerical LP optimal value; no rational dual certificate extracted).
**Important arithmetic:** \(2\ln\vartheta=2.3985237752\), while \((17/16)\cdot2\ln\vartheta=2.5484315111\). The task text writes both as 2.3985238; our crude max-atom bound reaches \(2.40165>L_n\) but **not** \((17/16)L_n=2.54843151\). Current sampled min H=2.846534 exceeds both.

**2. Collision/Rényi-2 bound: no proof, no counterexample.**
* Sampled 1500 vertices (Phase8/9): min H=**2.8465342631**, max \(\|p\|^2=\mathbf{0.06317315631}\), support sizes21–25 observed, best-H vertex support21, residual1.7e-15; best value is 15.4% below target .0746797084. No vertex above target.
* Phase9 relaxations remain too weak (all ≈.0908): level-1 moment SDP .0908520328; positive-definite autocorrelation LP .0908519722822265; top1/top2 majorization .0907952843.
* No rigorous global collision/min-entropy certificate for n2; no exact algebraic value of best vertex computed (cyclotomic-field reconstruction not attempted); best vertex is numerical only.

**3. Vertex/support enumeration status.**
* Exact criterion: p vertex iff support S has |S|≤25, B² characters restricted to S linearly independent (rank|S|), p_S>0 solves A_S p_S=b uniquely.
* Random LP finds ≥1500 distinct exact supports in1500 solves; a 300-vertex sample had 300 distinct orbits under the392-element symmetry group (translations + signed coordinate permutations), so **≥300 symmetry orbits** of vertices exist. Exhaustive support enumeration not feasible via Qhull in available window; Qhull24D/49-facet run did not complete. Support patterns observed21–25; no exact support count/classification.
* Whether support21 vertex is the global entropy minimizer is **not proved**; whether support size<21 occurs is **open** (none sampled).

**4. Structural insights.**
* n=3 hyperplane has H=2ln7=3.89182 and ‖p‖²=1/49 exactly (both conjectured general bounds sharp at hyperplane; Phase8). At n=2 no hyperplane code exists; sampled max norm .06317<.07468.
* Max-atom entropy bound is general: for any P_n it gives H≥fill(M1(n)); it is tight only at the artificial 11-atoms-at-M1 distribution, not achieved in P2 samples.
* Rényi-2 remains strictly stronger; no counterexample found.

## 1. Files

* `scripts/01_entropy_floor_from_maxatom.py` → `outputs/01_entropy_floor.json` — max-atom LP, fill-entropy lower bound, L_n and (17/16)L_n comparison, sampled/relaxation records.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 2. Verdict / gaps

**Proved (LP-numerical):** \(H(p)\ge2.401648939>L_n=2.398523775\) for all p∈P2; weaker entropy-gap target \(H\ge2\ln\vartheta\) holds for n=2.
**Open:** collision/Rényi-2 bound \(\|p\|^2\le7^{-4/3}\); (17/16)L_n entropy target2.548431511; certified global n2 max/min; exact algebraic best vertex; exhaustive support classification/count; support21 global minimality.
**No counterexample.** No finite-only C7 claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
