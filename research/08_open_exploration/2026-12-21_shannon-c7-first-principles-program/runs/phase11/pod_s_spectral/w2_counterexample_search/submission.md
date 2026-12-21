# Phase 11 submission — Gibbs/t-space counterexample search on P_n at u1

**Worker:** c7-s-w2 (task-101, tree-6be26c8968d658d3).

## No counterexample
No feasible `p in P_n` at u1 with collision >`7^{-2n/3}`, `H<(2/3)nln7`, or
`H<(17/16)L_n` was found.  t-space search and CE tests are consistent with the floors.

## t parametrization and search
`t=theta^n p`, `Q_n={t>=0: W_n t=1}` (W sparse: nnz `9^n`); then `t_x<=1`,
`sum t=theta^n`.  `collision(p)=theta^{-2n}||t||^2`,
`H(p)=theta^{-n} sum(-t ln t)+n ln theta`.
Random Gaussian LP vertices:
- n=3: 80 vertices, all support125; **min H=4.467653065**, **max collision=.01371947**
  vs floor3.8918203 and target .02040816 — all pass.  (Phase8-10 vertices: H>=4.43,
  collision<=.0156; p_H equality 1/49.)
- n=4: sparse-W LP one solve ~18 s; first random vertex **H=6.1359**, collision
  **.002577**, support625, tmax .7723, vs floor5.1890937 and target .00557706 — passes.
  Only one n=4 vertex completed before the Phase-11 wrap-up.

## Gibbs/CE bound test
`M(p)=sum p h_bin(t_x) - n Lambda ln(1/u1)`; `H-L_n >= M(p)` (binary entropy).
Computed:
- n=3 p_H: H=3.8918203, collision=1/49, tmax=.745251, Lambda=.254749, **M=+.1174559**.
- n=3 max-atom vertex (support125): H=4.5090215, collision=.0128224, tmax~1.0,
  Lambda=.335029, **M=-.0111313**.
- n=3 random LP vertex: H=4.5289082, tmax=.830260, Lambda=.360170, **M=-.0421154**.
- n=1 p1: H=1.5276378, collision=.2308510, tmax=1.0, Lambda=.234113, **M=+.2429404**.

Thus the Gibbs/CE lower bound **can be negative at feasible t vertices**, although
their true H/collision satisfy the bounds.  CE positivity cannot prove the entropy floor
(negative CE RHS is not a counterexample to H or collision).  At p_H it is positive as
recorded in the brief.

## Threshold note
At n=3: floor ln49=3.8918203, `(17/16)L_3=3.8226473`.  Any point with H between them
would refute the entropy/Renyi-2 floor but still pass the sufficient TRMI(1/16) entropy
gap; none found.  No finite-only Theta(C7) claim.  Missing result remains a proof of the
collision/entropy bound on nonuniform extreme points of P_n beyond the proved
linear-subspace Alon-Furedi case.

## Files
- `scripts/01_ce_bound_test.py`, `scripts/02_tspace_random.py`
- `outputs/01_ce_bound_test.json`, `outputs/02_tspace_random.json`
