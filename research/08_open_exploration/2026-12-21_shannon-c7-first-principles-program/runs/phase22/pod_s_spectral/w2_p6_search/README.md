# Phase 22 / Pod S / c7-s-w2 — broader P6 search: uniform hyperplane K^perp orbits, ray, products

**Write scope:** this directory only (`runs/phase22/pod_s_spectral/w2_p6_search/`).
No git/installs/pycache/other-pod writes.

## Verdict

**No Q_{C0*}<0 and no R_full<=0 found.**  Best tangent value remains the
nonproduct hyperplane uniform `p_outer` (K=(1,2,3,1,2,3) orbit) with
`L_C0*=0.002224811229` >0; best R_full remains HxH `0.162502422177` >0 (p_outer
R_full=2.184750498).  All 8 allowed hyperplane-minimizer orbits have L>=.002224811,
R_full>=2.110387>0; ray and product families positive.

## 1. Uniform hyperplane minimizers p_K=uniform on K^perp, K a line in F7^6

Condition (zero-mode/hit): every tK (t=1..6) has a coordinate in {3,4} mod7 -> p_K in P6.
Enumerated all projective lines in F7^6 (19,608), grouped under signed coordinate
permutations and scaling -> 29 orbits; **8 allowed orbits**.  For a representative
v, the coset enumerator `N_a=#{d in D6: v.d=0, a(d)=a}`, D6={0,±1}^6, gives exact
`C_full=Σ_a N_a u1^{2a}/(H^2 m^2)` and `target=(ln(1/u1)/m) Σ_a a N_a u1^a/H`,
`H=7^5=16807`, `m=theta^-6`, `R_full=-ln C_full-target`,
`L_C0*=1-ln C0-C_full/C0-target`, C0*=.40488174868787347.

| canon (abs sorted) | orbit size | C_full | target | R_full | L_C0* |
|---|---:|---:|---:|---:|---:|
| [1,1,2,2,3,3] (=H6) |960|.01753829|1.85861836|2.18475050|**.002224811**|
| [1,1,1,2,3,3] |1920|.01797756|1.84229969|2.17633124|.017458537|
| [1,1,1,2,2,3] |1920|.01817305|1.82195065|2.18586463|.037324736|
| [0,1,1,2,2,3] |2880|.01940387|1.81289448|2.12938844|.043340982|
| [1,1,1,1,2,3] |960|.01924709|1.76896428|2.18143098|.08765839|
| [0,1,1,1,2,3] |1920|.02042962|1.73552869|2.15524071|.1181733|
| [0,0,1,1,2,3] |1440|.02273447|1.67348614|2.11038681|.1745232|
| [0,0,0,1,2,3] |160|.02811658|1.37934623|2.19204944|.45537006|

H6 validation: C_full=.017538288828, target=1.858618357316, R_full=2.184750497754,
L_C0*=.002224811229 — matches Phase17/18 p_outer and w1 to all shown digits.
Min L over all 8 classes = .002224811229 (H6) >0; min R_full=2.11038681>0; max R_full=2.19204944.
No class gives L<.002224811 or L<0.

## 2. Ray and second-K mixtures

Phase18 HxH→p_outer ray L_C0* values: t=.001 `0.15068741`, .01 `0.15149154`,
.1 `0.15423935`, .5 `0.08844823`, 1 `0.002224811` — all positive; minimum at p_outer.
HxH baseline L=.150591726, R_full=.162502422.

Second-lowest hyperplane orbit K=(1,1,1,2,3,3), evaluated direct with fast sparse6
evaluator:
- pK: C_full=.01797756, target=1.84229969, R_full=2.17633124, L=.01745854.
- (1-t)HxH+t pK: t=.1 C_full=.262347,target=1.082034,R_full=.256053,L=.174166;
  t=.5 C_full=.063862,target=1.614903,R_full=1.136133,L=.131528.  All positive;
  t=.5 L below HxH but still far above p_outer; no violation.

## 3. Products p x q with p,q in P3

For product: C_full=C_p C_q, target=T_p+T_q (R_full additive).  All 780 pairs from
Phase19 points (H, uniform, p1^3, 30 random LP vertices, etc): all R_full>0 and
L_C0*>0; lowest product L=.03989162 at uniform x uniform (C=.00228769,target=1.858618);
HxH L=.15059173.  No product below/zero.

## Files

- `scripts/01_hyperplane_orbits.py` -> `outputs/01_hyperplane_K_orbits.json`
- `scripts/02_ray_products.py` -> `outputs/02_ray_products.json`
- `outputs/03_K_second_mixtures.json` (fast_ec evaluations for second-K mixtures)

All floating-point numerical (no exact rational certificate); no finite-only Theta(C7)
claim.  No Q_C0*<0 or R_full<=0 found.
