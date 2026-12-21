# W3 Phase-10 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-97, tree-6be26c8968d658d3). **Scope:** only `runs/phase10/pod_s_spectral/w3_n2_cert/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Proved entropy floor for P2 from max atom (up to LP numeric)

For \(P_2=\{p\ge0,\sum p=1,\hat p(\xi)=0\ \forall\xi\in B^2\setminus\{0\}\}\): HiGHS LP for \(M_1=\max_{p\in P_2}\max_i p_i\) gives
\[
M_1=0.0908519722822264\quad(\text{status optimal}).
\]
For any probability with all atoms ≤m, entropy is minimized by filling k=floor(1/m) atoms at m plus remainder r=1−km. With m=M1: k=11, r=0.0006283049, so
\[
H(p)\ge -11M_1\ln M_1-r\ln r = \mathbf{2.4016489393521017}
\ >\ L_n=2\ln\vartheta=\mathbf{2.398523775160116}
\]
for all p∈P2 (margin +0.00312516). This proves the weaker entropy-gap target \(H\ge2\ln\vartheta\) for n=2 (LP-numerical; no rational dual extracted).

**Arithmetic note:** \(2\ln\vartheta=2.3985237752\), whereas \((17/16)\cdot2\ln\vartheta=2.5484315111\). Task text equates both to2.3985238. Our crude bound reaches \(2.40165>L_n\) but **not** \((17/16)L_n=2.54843151\); sampled minH2.846534 exceeds both.

## 2. Collision/Rényi-2: no proof, no counterexample

- Sampled 1500 vertices: min H=2.8465342631, max ‖p‖²=0.06317315631, supports21–25, best-H vertex support21, residual1.7e-15; 15.4% below target7^{-4/3}=0.0746797084. No vertex above target.
- Relaxations all ~0.0908: level-1 moment SDP0.0908520328; PD-autocorrelation LP0.0908519722822265; top1/top2 majorization0.0907952843. Still too weak.
- No certified global collision/min-entropy; no exact cyclotomic/algebraic value for best vertex; best vertex numerical only.

## 3. Vertex/support classification status

- Exact: p vertex iff |supp S|≤25, B² characters restricted to S linearly independent (rank|S|), p_S>0 uniquely solves A_S p_S=b.
- ≥1500 distinct exact supports in1500 random LP solves; 300-vertex sample had 300 distinct orbits under the392-element group (translations + signed coordinate permutations), so ≥300 symmetry orbits. Exhaustive enumeration not completed (Qhull24D/49-facet did not finish). Support sizes21–25 observed; exact support count open; support21 global minimality not proved.

## 4. Structural

- n=3 hyperplane: H=2ln7=3.89182 and ‖p‖²=1/49=7^{-2} exactly (both conjectured general bounds sharp at n3). n2 sampled max norm .06317<.07468.
- Max-atom entropy bound is general filler bound: H≥−kM1lnM1−rlnr; tight at artificial 11-atoms-at-M1, not achieved by samples. Rényi-2 strictly stronger; no counterexample.

## 5. Files

- `scripts/01_entropy_floor_from_maxatom.py` → `outputs/01_entropy_floor.json`
- `README.md`, `submission.md`

## 6. Verdict / gaps

**Proved (LP-numerical):** H(p)≥2.401648939>L_n=2.398523775 for all p∈P2; weaker entropy-gap target H≥2lnϑ holds for n2.
**Open:** collision ‖p‖²≤7^{-4/3}; (17/16)L_n=2.548431511 entropy target; certified n2 global extrema; exact algebraic best vertex; exhaustive support count/classification. **No counterexample.** No finite-only C7 claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
