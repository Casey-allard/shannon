# Pod S / W3 Phase 44 — tensor factorization of direct minima, block mutual information, semigroup prediction

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-201, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase44/pod_s_spectral/w3_factorization/` only |
| status | phase-44 complete; direct n12/n15/n18/n21 minimizers are tensor products with block MI0 and additive R2/Rphi/RJ matching semigroup; atoms H, K*, n9baseline indecomposable/entangled; order-min clarifies n12 K*²; shear b lesson |

## 0. Semigroup and tensor additivity

Atoms \(a=.021955432225\) (n6 K* R2-min order), \(b=.006290758767\) (n9 baseline R2-min), \(h=.081251211089\) (n3 hitting line H). For p=p_A⊗p_B with block coordinates ordered (or any interleaving), sequential conditional collisions factor: conditionals for a coordinate in a block depend only on that block's prefix; target and EL/φ sums add; therefore
\[
R_2(p)=R_2(p_A)+R_2(p_B),\quad R_\phi=R_\phi(p_A)+R_\phi(p_B),\quad R_J=R_J(p_A)+R_J(p_B),\quad R_{\rm full}=R_{\rm full}(p_A)+R_{\rm full}(p_B).
\]
D=D_A×D_B (weight counts convolve), support=|H_A||H_B|, mutual information I(A;B)=0. Semigroup predictions:
| n | construction | predicted | known direct-min R2 |
|---:|---|---:|---:|
|12| (K*)⊗2 R2-min order | 2a=**.043910864451** | .043910864451 |
|15| n6best⊗n9best | a+b=**.028246190993** | .028246190993 |
|18| n9best⊗n9best | 2b=**.012581517534** | .012581517534 |
|21| n12best⊗n9best=(K*)²⊗n9best | 2a+b=**.050201623218** | .050201623218 |

All known direct minima are **tensor products** with zero cross-block mutual information and match semigroup predictions exactly.

## 1. Factorization tests / block mutual information

For uniform p on H=K⊥ (coset), H_total=(n−k)ln7. On coordinate partition A|B:
\[
d_A=h-(|B|-\mathrm{rank}K_B),\quad d_B=h-(|A|-\mathrm{rank}K_A),\quad
I(A;B)=(\mathrm{rank}K_A+\mathrm{rank}K_B-\dim K)\ln7\ge0.
\]
Product iff I=0 iff K=K_A⊕K_B (block diagonal under partition). Exact decomposability over **all** nontrivial coordinate bipartitions (2^n−1 checked):
* n3 H (K=span(1,2,3)): **indecomposable**; natural1|2 MI=**ln7**, dA=1,dB=2.
* n6 K* (orbit5 rows [[4,2,1,4,3,0],[4,3,1,1,0,2]]): **indecomposable**; natural3|3 MI=**2ln7**, dA=dB=3.
* n9 baseline (rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]): **indecomposable**; 6|3 MI=**2ln7**, dA=6,dB=2; 1|8 MI=ln7.
Thus even elementary atoms are entangled across every coordinate bipartition; they are not products of lower-n crystals.

Products:
* n12 K*⊗K*: natural6|6 partition MI=**0**, dA=dB=4; D=D_K*×D_K* (canonical K* D11 ⇒D121); R2 additive.
* n15 K*⊗n9: natural6|9 MI=0, dA=4,dB=6; D=D6×D9 (11·39=429); R2 additive.
* n18 n9⊗n9: natural9|9 MI=0,dA=dB=6; D=D9×D9 (39²=1521).
* n21 n12⊗n9: natural12|9 MI=0,dA=8,dB=6; D=D12×D9 (121·39=4719).

Any block coordinate order/interleaving leaves p product across blocks (I=0) and R2 additive; it only induces per-block coordinate orders. **n12 K*⊕K* canonical order R2=2×.030747107975=.061494215950**, while **order-optimized each K* block to its R2-min order gives 2a=.043910864451**. K* single canonical R2 .030747 is not a; a is its order-min over coordinate permutations. So n12 best is still exact tensor product, with order optimization inside each block, not cross-block entanglement. n21 best n12best⊗n9best is product of two n12 blocks in min-orders and n9 best.

## 2. Why non-product states can beat semigroup; shear lesson

n9 baseline b is itself **not** a product of n6 and n3 minima: K6base order R2=.044034953, H R2=.081251211; split product R2=.125286164; product of component minima a+h=.103206643; the sheared K9 has R2=**.006290759**, far below both. Shear couples first6 and last3 differences; distribution is entangled (MI=2ln7 for 6|3) and creates a much stronger R2 atom b. Once b is an atom, tensor products match semigroup. Therefore:
* direct sums match semigroup predictions because they are products; n12/n15/n18/n21 direct minima are product states (no cross-block entanglement).
* non-product/shear states can have lower R2 than product-of-components (n9 proof of principle); at n18 Phase34 shear of n15best+line reduced .109497→.040017 but still >2b=.0125815; n21 shear/general block-triangular untested may potentially beat2a+b. No subadditivity/lower bound theorem for R2 under coupling; nonconvex; no proof direct minima global.

## 3. Sequential prefix/block correlations; R2/Rphi order effects

For product p_A⊗p_B, conditional for a coordinate in A depends only on A-prefix; B couples only within B; block MI0 for every prefix refinement. For entangled n9, MI=2ln7 means last3 carry 2ln7 correlated bits with first6; the shear collapses early conditional collisions (R2 tiny) while Rphi rises (Phase37/27). R2/Rphi/RJ depend on coordinate order (prefix), target/Rfull/D invariant. In products, order can only permute within each block; optimizing each block independently attains sum of per-block minima (n12 2a). Interleaving cannot create cross-block correlation for product states.

## 4. Obstructions / open

* No general subadditivity/semigroup lower bound for R2 or Rphi under arbitrary coupling; n9 shear lowers far below component sums, so product predictions are not lower bounds for general n12/n15/n18/n21.
* Non-product candidates: shears (n18 .040017>2b; n21 shears effective s∈F7^6), block-triangular maps, general covers; no all-n proof; finite-state/KKT barriers; R2/Rphi positivity finite-n only.
* Known direct minima matches semigroup; any improvement must come from genuinely entangled/coupled states not tensor products. No finite-only Θ claim.

## 5. Files

* `scripts/01_factorization.py` → `outputs/01_factorization.json` — decomposability all bipartitions, block MI/dA/dB, semigroup values, shear lesson.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Proved/computed:** tensor additivity of R2/Rphi/RJ/Rfull and D product; atoms H,K*,n9baseline indecomposable over all coordinate bipartitions with MI ln7/2ln7; n12,n15,n18,n21 natural products MI0,dA/dB match support product; semigroup predictions exact; n12 K*² order-min2a vs canonical .061494. **Open:** non-product/shear n12/n15/n18/n21 could in principle beat semigroup (n9 precedent), n18 shear not, n21 untested; no all-n/subadditivity proof. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
