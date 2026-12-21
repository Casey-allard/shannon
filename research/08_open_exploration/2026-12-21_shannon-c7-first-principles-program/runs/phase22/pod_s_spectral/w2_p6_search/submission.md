# Phase 22 submission — broader P6 search: hyperplane orbits, ray, products

**Worker:** c7-s-w2 (task-135, tree-6be26c8968d658d3).

## Result: no Q_{C0*}<0, no R_full<=0

- Best L_C0* remains p_outer(K=(1,2,3,1,2,3) orbit) **.002224811229** >0;
  best R_full remains HxH **.162502422177** >0 (p_outer R_full=2.184750498).
- No candidate in hyperplane/ray/product search gives negative Q or R_full.

## 1. Uniform hyperplane minimizers K^perp in F7^6
Condition every nonzero tK hits coordinate ±3. 19,608 projective lines ->29 signed-perm
orbits ->**8 allowed**. Coset enumerator formulas for C_full,target (H=16807,m=theta^-6)
give:

| canon | orbit size | R_full | L_C0* |
|---|---:|---:|---:|
|[1,1,2,2,3,3] (=H6)|960|2.18475050|**.002224811**|
|[1,1,1,2,3,3]|1920|2.17633124|.017458537|
Actual full table in `outputs/01_hyperplane_K_orbits.json`; min L=.002224811 (H6),
min R_full=2.11038681, max R_full=2.19204944, max L=.45537006.
H6 validation matches C_full=.017538288828,target=1.858618357316,R_full=2.184750497754,
L=.002224811229.

## 2. Ray / second-K mixture
Ray HxH→p_outer L: t=.001 .15068741; .01 .15149154; .1 .15423935; .5 .08844823;
1 .002224811 — all positive, min at p_outer.  HxH L=.150591726,R_full=.162502422.
K=(1,1,1,2,3,3): pK L=.01745854,R_full=2.17633124; mixtures t=.1 L=.174166,R_full=.256053;
t=.5 L=.131528,R_full=1.136133 — all positive; no violation.

## 3. Products p x q (p,q in P3)
780 pairs from Phase19 candidates: all R_full>0,L>0; lowest L=.03989162 at
uniform×uniform; HxH L=.15059173.  No zero/negative.

## Files
- `scripts/01_hyperplane_orbits.py`, `scripts/02_ray_products.py`
- `outputs/01_hyperplane_K_orbits.json`, `02_ray_products.json`, `03_K_second_mixtures.json`

All floating-point numerical; no exact certificate; no finite-only Theta(C7) claim; no
all-n proof.  Missing: any genuinely negative P6 point (none found) or a higher-degree
certificate route.
