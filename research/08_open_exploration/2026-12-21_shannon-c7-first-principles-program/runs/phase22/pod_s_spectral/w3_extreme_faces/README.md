# Pod S / W3 Phase 22 — targeted extreme points/faces of P3/P6 for Q_C0*

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-135, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase22/pod_s_spectral/w3_extreme_faces/` only |
| status | phase-22 complete; **no Q_C0*<0 and no value below H/p_outer .002224761133 found**; low-Q hyperplane family has 56 distinct supports (all tied H value); random LP vertices support125, Q≥.4057 |

## 0. Target

\(Q_{C0^*}(p)=1-\ln C_0^*-C_{\rm full}(p)/C_0^*-\)target, \(C_0^*=.4048817698891116\). Current min known: H and n6 p_outer **.002224761133** tie; H×H .1505917187.

## 1. Lowest-Q P3 family: all allowed hyperplane cosets

All 8 allowed hyperplane directions (w2 list: (1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)) have identical C_full=.587847182779, target=.450037047006, R_full=.081251211089, Q_C0*=**.002224761133** (float variations ≤2e-16). All 7 coset translates per direction give **56 distinct supports** (support49 each), all with Q in [.0022247611334105,.0022247611336326] — same low value; H is one. No lower hyperplane/coset point found.

**n6 products:** all 8×8 hyperplane pairs have C_full=.345564310301, target=.900074094011, Q_C0*=**.150591718695** (all identical; no lower than H×H); p_outer remains tie .002224761133 at C0*. No other outer kernels evaluated.

## 2. LP vertex/support search on P3

* 40 random LP vertices with varied objectives (Gaussian, exponential, uniform, sparse positive/negative): **all support125**; min Q=**.405652633**, corresponding R_full=.407263385. No support<125 vertex found.
* Reweighted-L1 sparsification (5 starts × eps=1e-2..1e-5): all final supports **125**; min Q=**.380595123**. No smaller support.
* Known special points: H support49 (Q=.002224761), p1⊗p2 support105 (Q=.463269211), p1³ support125 (Q=.607570691). **Smallest observed support remains49 (H/hyperplane coset family)**; no vertex with support<49 found. No LP/MILP proof of min support; random objectives not exhaustive.
* 200 random Dirichlet convex mixtures among the 56 low-Q hyperplane coset vectors: min **Q=.05629744**, max .78762, all strictly above H .002224761 (14.2 s). No mixture below H; no negative.

## 3. Local geometry / SLSQP

From Phase20/21 (same C0*, Q): analytic-gradient feasible tangent LP at H gives \(\min \nabla Q(H)\cdot d=+2.51462666>0\); H is first-order local min, along H+t d Q increases. Phase21 SLSQP: H stays .002224761 (5 iter); uniform stationary .856718 (1 iter); random vertex1 descends .492947→.270833 (20 iter) but remains far above H. No Q<0; remaining multistart starts not completed. No new SLSQP run in Phase22.

## 4. n6 / candidate status

* H×H .1505917187; all hyperplane products .1505917187; p_outer .002224761133; lead p_t ray positive (.001 .150687, .01 .151492, .1 .154239, .5 .088448, 1 .002224808). No n6 negative/lower found; C_full for general nonproduct n6/p_t not stored (gap).
* **No Q_{C0*}<0 candidate found; no value below H/p_outer .002224761133; no separating direction; no explicit candidate to save/verify for w5.** All values numeric; no proof Q≥0 on P3.

## 5. Files

* `scripts/01_scan.py` → `outputs/01_phase22_scan.json` — hyperplanes/cosets, n6 products, 40 LP vertices, reweighted L1, 200 low-point mixtures, known special supports/Q.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Evidence:** no Q<0; no Q below .002224761133; tie H/p_outer; hyperplane coset family 56 supports all tied; LP/reweighted vertices support125 with Q≥.381–.406; low-point mixtures ≥.0563; H first-order local min (+2.5146); SLSQP partial confirms local barriers. **Open:** exhaustive min-support vertex enumeration/MILP, SLSQP from more low faces, n6 C_full for general nonproduct mixtures, any explicit Q<0/separating direction. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
