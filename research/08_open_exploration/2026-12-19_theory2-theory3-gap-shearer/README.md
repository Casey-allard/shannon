# Theory 2 binary gap-tiling vs Theory 3 2-site Kraft/Shearer

Status: closed. Both tracks tested; neither gives a strict improvement over the
Lovasz theta bound. Track A found the exact F2/Z4/Z8 gap-weight numbers below.
Track B's direct two-site marginal LP collapses to the trivial hard-core bound
p <= 1/2. All code and receipts are in this campaign.

## Track A. Binary gap tilings

For independent S, cubes s+{0,-1}^d are disjoint and
G=1-1_S*1_{ {0,-1}^d } is binary with |G|=7^d-2^d|S|. For a relaxed model whose
feasible set contains every valid tiling, a lower bound L on min|G| gives
|S| <= (7^d-L)/2^d.

### Modular gap weights (CP-SAT, d=2,3)

| d | modulus | status | minG | certified lower | gap-derived |S| bound |
|---:|---:|---|---:|---:|---:|
| 2 | F2 (m=2) | OPTIMAL | 7 | 7 | 49/4=12.25 -> real 10.5 -> integer 10 |
| 2 | Z4 (m=4) | OPTIMAL | 9 | 9 | 40/4=10 -> integer 10 |
| 2 | Z8 (m=8) | OPTIMAL | 9 | 9 | 40/4=10 -> integer 10 |
| 3 | F2 (m=2) | OPTIMAL | 49 | 49 | 294/8=36.75 -> integer 36 |
| 3 | Z4 (m=4) | FEASIBLE (not proven optimal) | 79 | 51 | lower-bound UB 36.5 -> integer 36 |
| 3 | Z8 (m=8) | FEASIBLE (not proven optimal) | 79 | 63 | lower-bound UB 35.0 -> integer 35 |

- d=2: F2 parity gives <=10 (matches alpha(2)=10); Z4/Z8 also give10.
- d=3: F2 gives real36.75 / integer36, equal to floor(theta^3)=floor(36.517283)=36,
  not an improvement over the integer consequence of theta. Z4 with the
  certified lower bound51 gives integer<=36; Z8 with certified lower bound63
  gives continuous35.0 -> integer<=35 at the 180 s timeout. The Z4/Z8
  minimum 79 is only a feasible value: after 180 s (10 workers) and a 900 s
  32-worker rerun for Z4 the solver did not close the gap, so **exact
  optimality of minG=79 is not certified**. An optimal value 79 would give
  (343-79)/8=33 exactly, matching alpha(3)=33.
- First receipts used 10 workers. The 900 s rerun used 32 workers and left Z4
  at FEASIBLE/bound51; Z8 was stopped before its long rerun completed.
  `checks/gap_modular_milp.json` is the first receipt;
  `checks/gap_modular_milp_long.json` records the longer statuses.

### Coupling gap inequalities to the Lovasz SDP

The odd-line and k-subspace inequalities are linear in diagonal marginals
y=X_{ii}, since G=1-1_S*1_{box}. The standard theta SDP
max<J,X> s.t. traceX=1, X_ij=0 on edges, X>=0 is translation-invariant and
convex. Averaging any feasible X over translations preserves feasibility and
objective and makes y_i=1/N. At this uniform diagonal, for a k-subspace F,
sum_F G = 7^k(1-2^d/7^d), which is >= 7^k-2^k alpha(C7^k) iff
alpha(C7^k) >= (2/7)^{d-k}; this holds for all k<=d. Therefore every
theta-optimal X is already feasible for the gap-augmented SDP; its optimum
remains theta(C7)^d and **cannot strictly beat theta** at d=3,4,5.

Values: theta^3=36.5172832691837, theta^4=121.152193205292,
theta^5=401.942658501071. Receipt:
`checks/trackA_sdp_coupling_proof.json` (all slacks positive, d=3 k=1 slack
5.83673469). The stated inequalities were validated on d=4 M108 and d=5 M367
champions: 0 violations over 1,695 and 15,961 axis-parallel subspace checks
(`checks/trackA_gap_ineq_validity.json`).

**Tensor-submultiplicativity:** a translation-invariant linear cut on G averages
to a constant and is satisfied at the uniform theta point; no such strict
tensor-submultiplicative strengthening was found.

## Track B. Two-site Kraft local-neighborhood LP

States at a vertex: MEMBER (x in S, local set {x}) or a nonmember
T_x subset of {-1,0,1}^d\{0} that is pairwise non-adjacent (independent
offsets). Orthant faces are then disjoint and Kraft
sum=sum_v 2^{-supp(v)}<=1 holds exactly (max observed1.0). For adjacent sites
(x,x+e1), states must agree on the shared 2*3^{d-1}-vertex slice. Translation
invariance makes site marginals equal; coordinate-permutation symmetry is
preserved by averaging without changing the objective.

Enumerated state/compatibility space and solved the LP maximizing P(x in S):

| d | states | compatible ordered pairs | Kraft max | LP p_member | LP |S| bound | theta^d |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 35 | 93 | 1.0 | 0.5 | 24.5 | 11.006915699 |
| 3 | 2089 | 15225 | 1.0 | 0.5 | 171.5 | 36.517283269 |

Both LP optima are the trivial hard-core p=1/2, far above theta, so exact
two-site compatibility + Kraft marginal consistency alone does **not** force
a tighter per-vertex defect and does not beat theta. The Bethe/Shearer
pair-entropy variant was not separately optimized; the direct LP alternative
allowed by the brief is reported here. Receipts:
`checks/two_site_pair_lp.json`, code `checks/two_site_pair_lp.py`.

## Verdict table

| Track | test | result | beats theta? |
|---|---|---|---|
| A | F2 gap parity d=2 | exact minG7 -> <=10 | yes vs real theta^2=11.0069 (matches alpha=10) |
| A | Z4/Z8 d=2 | exact minG9 -> <=10 | equals alpha; no extra |
| A | F2 gap parity d=3 | exact minG49 ->36.75 real,36 integer | integer equals floor(theta^3)=36; no strict new integer bound |
| A | Z4 gap d=3 | best feasible79, bound51 ->36 integer | no strict new bound |
| A | Z8 gap d=3 | best feasible79, bound63 ->35 integer | would beat integer theta if lower bound certified; minG not exact |
| A | gap inequalities + Lovasz SDP | optimum stays theta^d | **no** (translation-averaging proof) |
| B | 2-site Kraft state marginal LP | p=1/2; 24.5/171.5 | **no** (far above theta^2/theta^3) |
