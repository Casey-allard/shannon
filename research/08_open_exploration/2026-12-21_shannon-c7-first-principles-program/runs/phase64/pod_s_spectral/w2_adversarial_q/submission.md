# Phase 64 submission — adversarial Iq/Rphi ratio over n9 coset simplices

**Worker:** c7-s-w2 (task-252, tree-6be26c8968d658d3).

## Max observed ratio: vertex, finite
n12 vertices: **D153_new ratio21.496772365 (Iq12.0185934931,Rphi.559088280287)**;
D141 21.337131464; D171negativeR2 18.948910302; D149 18.320404360.
n9 vertices: **C1 21.143264863 (Iq9.08489705994,Rphi.429682791139)**; C3
19.349049553; C4 19.224563655; C2 19.027956383; C0 17.705751584.

## Search
C1: all342 rays×6 t [1e-5,1e-3,.05,.2,.5,.9] (2052 evals) +random sparse
Dirichlet k2-50,uniform,SLSQP k3/5/10 =>2156 evals12.2s; **best remains C1
vertex q={0:1},ratio21.143264863**; best ray12.011375 at t.9,c168. C0 all342
rays×6 (2052 evals6.1s): best ray11.852984 t.9,c257; C0 extra search cut.
C2-C4 only vertices. No q with Rphi≤0; no ratio>vertex. w4 pair support
[33,297] ~.99947/.00053 ratio20.925566 at Rphi≈.43410, below base.

## Threshold / Rphi→0
Min Rphi observed .429682791139; w4 .43410; no Rphi→0. Small-t rays ratio
falls below vertex (Hq=t log1/t term insufficient), no unbounded growth
detected. **Iq≤C Rphi uncontradicted for C≥21.496772365 overall (n9
C≥21.143264863)**; best empirical lower threshold21.496772365 from vertices.

## Coverage/caveats
C1 full saved; C0 rays only; C2-C4 vertices; sparse SLSQP k≤10, no dense343; no
n12 coset mixtures; all numeric double; no exact certificate; no global max
proof; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_adversarial_q.py`
- `outputs/01_adversarial.json`, `02_summary.json`, `run.log`
