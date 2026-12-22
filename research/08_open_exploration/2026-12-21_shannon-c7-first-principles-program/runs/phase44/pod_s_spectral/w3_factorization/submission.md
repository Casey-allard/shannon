# W3 Phase-44 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-201, tree-6be26c8968d658d3). **Scope:** only `runs/phase44/pod_s_spectral/w3_factorization/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Semigroup and tensor additivity

Atoms a=.021955432225 (n6 K* R2-min order), b=.006290758767 (n9 baseline), h=.081251211089 (n3 H). For p=p_A⊗p_B, sequential conditional collisions factor; R2,Rphi,RJ,Rfull additive; D=D_A×D_B, support product, block MI I(A;B)=0.

| n | construction | prediction | known direct-min R2 |
|---:|---|---:|---:|
|12|(K*)⊗2 R2-min order|2a=**.043910864451**|.043910864451|
|15|n6best⊗n9best|a+b=**.028246190993**|.028246190993|
|18|n9best⊗n9best|2b=**.012581517534**|.012581517534|
|21|n12best⊗n9best|2a+b=**.050201623218**|.050201623218|

All known direct minima are tensor products, match semigroup exactly.

## 2. Factorization / block MI

For uniform H=K⊥, total H=(n−k)ln7. On A|B: d_A=h−(|B|−rankK_B), d_B=h−(|A|−rankK_A), I=(rankK_A+rankK_B−k)ln7≥0; product iff K=K_A⊕K_B.

Exhaustive decomposability over all nontrivial coordinate bipartitions:
- n3 H (span(1,2,3)): **indecomposable**; natural1|2 MI=**ln7**, dA1,dB2.
- n6 K* rows [[4,2,1,4,3,0],[4,3,1,1,0,2]]: **indecomposable**; 3|3 MI=**2ln7**, dA=dB=3.
- n9 baseline rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]: **indecomposable**; 6|3 MI=**2ln7**,dA6,dB2; 1|8 MI=ln7.

Thus atoms themselves are entangled across every bipartition. Products:
- n12 K*⊗K*: 6|6 MI=**0**,dA=dB=4; D=D_K*×D_K* (11²=121).
- n15 K*⊗n9: 6|9 MI=0,dA4,dB6; D=11·39=429.
- n18 n9⊗n9: 9|9 MI=0,dA=dB6; D=39²=1521.
- n21 n12⊗n9: 12|9 MI=0,dA8,dB6; D=121·39=4719.

Products are separable for any order/interleaving; induced per-block orders determine R2. **n12 K*² canonical order R2=2×.030747108=.061494216**, while order-optimized K* per block gives 2a=.043910864451. So n12 best remains exact tensor product with internal-block order optimization (K* canonical single .030747 is not a; a is its order-min). n21 best n12best⊗n9best is product too.

## 3. Non-product/shear lesson

n9 baseline b is not product of n6/n3 minima: K6base order R2=.044034953; H R2=.081251211; split=.125286164; product of component minima a+h=.103206643; sheared K9 R2=**.006290759**, far below both. Shear entangles blocks (MI=2ln7) and creates stronger atom b; once treated as atom, products match semigroup. n18 shear .109497→.040017 still >2b=.0125815; n21 shears/block-triangular untested may beat2a+b. No general subadditivity/lower bound for R2 under coupling; product predictions are not lower bounds for coupled states.

## 4. Prefix/order/obstructions

For product states conditionals factor, MI0; R2/Rphi/RJ order-dependent, target/Rfull/D invariant. Within products order only permutes blocks; optimize independently. Entangled n9 collapses early collisions (R2 tiny,Rphi rises). No all-n proof; finite-state/KKT barriers; R2/Rphi positivity finite-n. Any improvement over semigroup must come from genuinely entangled/coupled states. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.

## Files

- `scripts/01_factorization.py` → `outputs/01_factorization.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Proved/computed:** tensor additivity; atoms H,K*,n9baseline indecomposable all bipartitions MI ln7/2ln7; products n12/n15/n18/n21 MI0,dA/dB match; semigroup predictions exact; n12 K*² order-min vs canonical clarified. **Open:** non-product/shear n12/n15/n18/n21 could beat semigroup (n9 precedent; n18 shear not; n21 untested); no subadditivity/all-n proof. No finite-only Θ claim.
