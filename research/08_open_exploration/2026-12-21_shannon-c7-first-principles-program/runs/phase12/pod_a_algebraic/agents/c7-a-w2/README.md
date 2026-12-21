# c7-a-w2 — Phase 12: rational interval B&B attempt for n=2 `m_2(s)` certification

**Agent:** c7-a-w2 (Pod A, lead c7-pod-a), Phase 12 / task-107, tree tree-6be26c8968d658d3.
**Scope:** proof-carrying rational branch-and-bound for `m_2(s)=min_{p in Delta_49} p^T (W_s⊗W_s) p`
at `s=14/25,29/50,3/5`. **Status:** no finite B&B certificate attained; exact rational KKT upper
certificates + rigorous rational box-LB method implemented; measured tree/practicality shows the
naive monotone box bound is far too weak to close the ~1e-4 gap; gap closure requires a much
tighter relaxation (K1/SOS/αBB with interval Hessian) or face/symmetry reduction.

## 1. Exact rational upper certificates (from Phase 11, independently reproduced here)

Solving `2 W_2[S,S] p = lambda 1, sum p=1` exactly over Q on the candidate supports gives:

| s | support | m exact | m float |
|---|---:|---|---:|
| 14/25 (.56) | 21 | 13190812676266797 / 144694809804295625 | 0.0911629981345412 |
| 29/50 (.58) | 20 | 60526034141811 / 655999347571844 | 0.092265387710896 |
| 3/5 (.60) | 20 | 143104 / 1534511 | 0.09325707016763 |

All weights strictly positive rationals, exact zero on-support residual, strictly positive
rational off-support slacks (Phase-11 `n2_certificates.json`). These are upper bounds (feasible p)
and strict-local KKT certificates, not global lower bounds.

## 2. Rigorous rational box lower bound (method)

For a rational box `[l,u]` with `0<=l<=u`, `sum l <=1<= sum u`, write `p=l+d`,
`d∈[0,w]`, `w=u-l`, `sum d=R=1-sum l`. For `A=W_s⊗W_s` (**entrywise nonnegative** for all
s>0):

`q(p)=l^T A l + 2 d^T A l + d^T A d >= l^T A l + 2 min_{0<=d<=w, sum d=R} (A l)^T d`.

The linear minimum is an exact rational **fractional knapsack** (sort the rational costs
`(Al)_i`, fill capacities `w_i` in increasing order). This is a 100% rational lower bound,
proof-carrying with exact `Fraction` arithmetic (`scripts/bnb_n2.py`).

## 3. B&B measurements / practicality

Best-first B&B over rational boxes, initial box `[0,1]^49` (LB=0), splitting the widest
coordinate at its rational midpoint, budget 60 nodes per s
(`outputs/bnb_n2.json`):

| s | nodes | open boxes | certified LB | candidate upper | gap | time |
|---:|---:|---:|---:|---:|---:|---:|
| .56 | 60 | 61 | 1/16=0.0625 | 0.0911629981 | 0.028663 | ~1.1s |
| .58 | 60 | 61 | 1/16=0.0625 | 0.0922653877 | 0.029765 | ~1.1s |
| .60 | 60 | 61 | 1/16=0.0625 | 0.0932570702 | 0.030757 | ~1.1s |

The affine+monotone box bound needs boxes shrunk in all 49 coordinates before it approaches the
optimum (~value requires mass on ~20-coordinate support); first useful lower bounds appear only
after many splits. With ~3.5 s for 180 node evaluations (pure Python Fraction, O(49²) per node),
reaching the candidate gap (~1e-4) would need an impractically large tree (exponential in active
dimension, worst-case ~2^49; even with orbit symmetry D7 wr S2 order392 the quotient remains
high-dimensional). **Conclusion: naive rational monotone box B&B is not a practical finite
certificate for n=2 global optimality within this budget.**

## 4. Available rigorous/numerical brackets (context from pod)

Parallel K1/weak bounds reported to us (not recomputed here):
- K1 lower bounds: 0.09108036 (.56), 0.09195460 (.58), 0.092765173 (.60).
- Weak exact rational lower bound: 0.0908519569864053 (.56); DNN ~0.090852.

Combining with exact KKT candidates gives brackets:
`.09108036 <= m_2(.56) <= .0911629981345412` (gap 8.26e-5);
`.09195460 <= m_2(.58) <= .092265387710896` (gap 3.11e-4);
`.092765173 <= m_2(.60) <= .09325707016763` (gap 4.92e-4).

## 5. Missing piece / next step

A proof-carrying αBB/interval-Hessian branch (or rational SOS/K1 certificate) with:
(i) a much tighter node relaxation than the elementary `d^T A d>=0` bound (e.g. sparse
αBB using minimum Hessian eigenvalue on the box, or the K1 SOS bound), and
(ii) symmetry/face reduction using the known support/KKT/symmetry of minimizers. The finite
certificate is logically possible (interval arithmetic converges), but not obtained here.

## 6. Artifacts

- `scripts/bnb_n2.py` → `outputs/bnb_n2.json` (+ `.log`): exact rational KKT upper recomputation,
  rational fractional-knapsack box LB, budgeted B&B node counts and certified LB.
- `submission.json`: machine-readable ledger.
