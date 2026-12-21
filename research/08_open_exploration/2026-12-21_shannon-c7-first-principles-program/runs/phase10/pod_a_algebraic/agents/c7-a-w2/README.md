# c7-a-w2 — Phase 10: entropy-gap / weak-TRMI independent attack (s > u1)

**Agent:** c7-a-w2 (Pod A, lead c7-pod-a), Phase 10 / task-98, tree tree-6be26c8968d658d3.
**Scope:** s in [u1, 3/5], u1=0.5549581320873712; n=1 exact, n=2 KKT candidates + DNN lower bounds, n=3 structured prior rows.
**Status:** no proof and no counterexample to H >= (17/16)L_n or H >= L_n + c n (c>0); all sampled global/local candidates have c>0 (min ~0.098 at u1 H n=3). n=2 global optimality not fully certified (DNN gap remains).

## 1. n=1: exact global minimizer

For rational s in [u1,3/5], all 127 nonempty supports are enumerated; the KKT equality system
(2 W_s p = lambda 1 on support, sum p=1) is solved exactly over Q, and off-support dual slacks
`(W_s p)_i >= lambda` are checked exactly. The unique global support (up to cycle symmetries) is
S={0,1,2,3,5}, with

  m_1(s) = (1+s-s^2)/(5-s-s^2),   D=1+s-s^2,
  p = [m/D, m(1-s)/D, m(1-s)/D, m/D, m] on S  (p5=m=always included), i.e. p0=p3=m/D,
  p1=p2=m(1-s)/D, p5=m.

Exact rational examples (all formula_check=0): s=14/25 (0.56): m=779/2579=0.3020550601;
s=29/50: 3109/10209=0.3045352140; s=3/5: 31/101=0.3069306931; s=57/100: 12451/41051.
At u1: m1=0.3014166091678203. Entropy H(p1)=1.527638 at u1, 1.525958 at s=.56, 1.519033 at
s=.58, 1.511664 at s=.60. c=(H-L_1)=0.328376 (u1), 0.328812 (.56), 0.330064 (.58), 0.330531 (.60);
gap17=H-(17/16)L_1 = 0.253422 (u1), 0.252.. positive. So n=1 satisfies both floors with large margin.

## 2. n=2: candidates, non-product minimizers, exact rational KKT, DNN lower bounds

Exact rational KKT candidates from Phase-9 `n2_minimizers.json` are re-evaluated here (independent
computation of H, L, c, ratio; exact rational solves for rational s; global optimality is NOT
certified by KKT alone). `I_q=L_n-n Lambda ln(1/s)`, ratio = (H-L_n)/I_q.

| s | support | m2 candidate | product m1^2 | H | c=(H-L2)/2 | gap17 | ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| u1 | 21 | 0.090851972 | 0.090851972 | 2.846534 | 0.224005 | 0.298103 | 0.206456 |
| 0.56 | 21 | 0.091162998 | 0.09123726 | 2.826457 | 0.215676 | 0.281657 | 0.197646 |
| 0.58 | 20 | 0.092265388 | 0.09274170 | 2.777767 | 0.197340 | 0.245738 | 0.179102 |
| 0.60 | 20 | 0.093257070 | 0.09420645 | 2.735466 | 0.181535 | 0.214796 | 0.163601 |

- **Non-product minimizers win for s>u1:** at s=.56,.58,.60 the candidate m2 is strictly below the
  product value m1(s)^2; at u1 the product p1⊗p1 and non-product p2 tie at m=theta^-2
  =0.090851972. Thus m_2(s) < m_1(s)^2 for s>u1 in the window, and m_n(s)=m_1(s)^n fails at n=2
  for s>u1 (numerically/exact-KKT candidates).
- c decreases with s from .224 (u1) to .1815 (.60), but stays far positive; gap17 and ratio positive
  everywhere. No c->0 or negative in-window sample.
- **Copositive/DNN lower bound:** solving max m s.t. A-mJ=P+N, P PSD, N>=0 for A=W_s⊗W_s (49×49,
  SCS via cvxpy) gives m_DNN = 0.09085207 (.56), 0.09085221 (.58), 0.09085115 (.60) — slightly
  below the candidate values, so a certified numerical bracket
  `[m_DNN, m_candidate]` is obtained but global optimality is not closed (DNN relaxation gap
  ~3.1e-4 at .56; solvers floating point). This is a nonconvex/StQP global method beyond linear relaxations.

## 3. n=3 structured (prior Phase-9 rows re-listed)

u1 H (hyperplane) n=3 c=0.0980115451 (tightest known window candidate), gap17=+0.069173;
u1 p1⊗p1⊗p1 c=0.328376; u1 p1⊗p2 c=0.258795; s=.60 p* n3 c=0.162790; refined s=.56.. .60 n3
c=0.253388,0.210961,0.182363,0.172873,0.162790. All c>0, all gap17>0.

## 4. Verdict / missing lemma

Empirically and at exact rational KKT points, the entropy gap holds with a strictly positive
uniform-looking margin (min sampled c ~0.098 at u1 H n=3; n=1 c~0.33; n=2 c in .18-.22) and no
counterexample (H<(17/16)L_n or c<=0) was found. Not proved for all global minimizers: missing
(i) a rigorous global-minimizer certificate for n>=2 StQP (DNN gap; higher copositive hierarchy /
interval branch-and-bound would be needed), and (ii) an all-n/global-minimizer entropy proof.
No finite sample is claimed as an all-n or Θ bound. Theta corridor unchanged
3.2588407547461085..3.3176672073940954.

## 5. Artifacts

- `scripts/entropy_gap_analysis.py`: exact n=1 support enumeration over Q + dual feasibility;
  n=2 re-evaluation from Phase-9 exact KKT data; product comparisons; SCS DNN lower bounds;
  n=3 structured table.
- `outputs/entropy_gap_analysis.json` (+ `.log`): all captured values.
- `submission.json`: machine-readable ledger.
