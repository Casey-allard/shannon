# Phase 64 / Pod S / c7-s-w2 — adversarial Iq/Rphi over coset simplex q

**Write scope:** this directory only (`runs/phase64/pod_s_spectral/w2_adversarial_q/`).
No git/installs/pycache/other-pod writes.

## Headline: max observed ratio = vertex; no unbounded growth near Rphi→0

Definitions used: for n9 plane K (dim3,F7^9), M=7^6, p_q(y)=q_{Ky}/M,
H(p)=logM+H(q), row_a(d)∝q_{a+Kd}u1^{wt} over d∈{0,±1}^9,
H(Y|X)=Σ_a q_a H(row_a),
**Iq=logM+H(q)−Σ q_a H(row_a)**, Rphi from exact row prefix DP.
At vertex q=δ0 Iq=logM−logZ−target (validated).

### Vertex ratios (`01_adversarial.json`)

n12 planes (M=7^8,D size):
| plane | D | Iq | Rphi | Iq/Rphi |
|---|---:|---:|---:|---:|
|**D153_new**|153|12.0185934931|.559088280287|**21.496772365**|
|D141_ordered|141|12.1462326733|.569253308197|21.337131464|
|D171_negativeR2|171|11.9602521604|.631184166766|18.948910302|
|D149|149|12.1280890073|.661998980411|18.320404360|

n9 planes (M=7^6):
| plane | Iq | Rphi | Iq/Rphi |
|---|---:|---:|---:|
|**C1_n9bestRphi**|9.08489705994|.429682791139|**21.143264863**|
|C3_orbit5|9.30080255538|.480685241416|19.349049553|
|C4_bestgap|9.30080255538|.483797849572|19.224563655|
|C2_orbit6|9.15835926357|.481310713521|19.027956383|
|C0_n9bestR2|9.14380917318|.516431574791|17.705751584|

**Maximum observed ratio overall 21.496772365 at n12 D153 vertex**; max n9
21.143264863 at C1 vertex.  Hq=0 at all vertices.

## Searches performed
- **C1 full saved search** (2156 evals,12.2s):
  * all342 ray cosets ×6 t values [1e-5,1e-3,.05,.2,.5,.9] =2052 evals;
    **best ray ratio12.011375** at t=.9,c168,Rphi .75135,Iq9.02475 — all rays
    much below vertex; ratio decreases away from vertex (H(q) t log1/t does
    not overcome larger Rphi/higher row entropy).
  * 20+20+30+20+10+3 random sparse Dirichlet starts k=2,3,5,10,20,50; uniform q;
    SLSQP ratio max on supports k=3,5,10 (softmax logits, random/near-vertex
    starts), total104 extra evals: **best ratio stays C1 vertex
    .429682791139/21.143264863, q={0:1}**.
- **C0 rays** all342×6 t completed (2052 evals,6.1s): best ray ratio
  **11.852984** at t=.9,c257,Rphi .753662,Iq8.93314; C0 random/SLSQP search
  was cut at wrap before save.  C2/C3/C4 searches not run.
- No n12 coset mixtures beyond vertices; no dense full343 SLSQP beyond sparse
  supports; no q with Rphi≤0 found.

## Rphi→0 / threshold assessment
- Min Rphi observed .429682791139 (C1 vertex); w4 pair support[33,297] ~
  .99947/.00053 had max coset ratio20.925566 <21.1433 at Rphi≈.43410.  No q
  with Rphi→0 found; small-t pair ratios tend to vertex values/lower, so
  **no evidence ratio grows unbounded** as Rphi→0; observed max finite.
- **Iq≤C Rphi was not contradicted** by any tested q for C≥21.496772365
  (overall max) or C≥21.143264863 (n9 max).  Best lower bound on C from these
  evaluations is 21.496772365 (attained vertex).  Pair/w4 and sparse searches
  do not raise it.

## Coverage gaps/caveats
- Saved searches: C1 complete set above; C0 only rays; C2-C4 only vertices.
- SLSQP only k≤10 sparse supports; random Dirichlet sparse; no full343 dense
  optimization; n12 only vertex ratios; no n15/n18 coset mixtures.
- All numeric double; no exact certificate; no global maximum proof; no
  finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_adversarial_q.py`
- `outputs/01_adversarial.json`, `02_summary.json`, `run.log`
