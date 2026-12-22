# W3 Phase-36 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-177, tree-6be26c8968d658d3). **Scope:** only `runs/phase36/pod_s_spectral/w3_n21_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. n21 structure / H−L

n21 dim7=n/3 tight (Alon–Füredi); hitting⇒K⊂A21⇒uniform K⊥ exact P21 u1 minimizer via Fourier. **H−L21=14ln7−21lnθ=2.058242447593**.

## 2. 18+3 shear theorem and effective dimension 7^6

K18 hitting dim6, L=⟨ℓ⟩ hitting line in F7³, φ:K18→F7³ arbitrary:
\[
K_{21}=\{(k,\phi(k)+t\ell):k∈K_{18},t∈F_7\}
\]
dim7 hitting for all φ (k≠0 hits first18; k=0,t≠0 gives tℓ hitting last3). Verified K18=six direct-sum lines, 3 random φ: **823,542 nonzero elements checked, 0 violations each**.

Distinct K21 shears modulo L-valued φ: Hom dim18−6=12 ⇒ **7^12=13,841,287,201**.

**Effective reduction:** D3∩L⊥={0,±v} exactly, **v=(1,1,6)**, v·L=0 mod7. Orthogonality to K21:
- d3=0: d18∈D18∩K18⊥;
- d3=+v: d18·k=−s(k) for all k, where **s(k)=v·φ(k)∈K18*** (dim6);
- d3=−v: d18·k=+s(k).

Thus D21 and all weights/Z/C/E,target,R2,Rphi depend on φ only through **s∈Hom(K18,F7), 7^6=117,649 values**; each s has7^6 φ-fibers with identical metrics. s=0 is split product; nonzero s couples via affine conditions. **Scan7^6 not7^12.**

**General block triangular:** diagonal hitting blocks + arbitrary off-diagonal maps earlier→later preserve hitting (first nonzero diagonal component supplies coord3/4); direct sums are zero-map special cases.

## 3. Direct sums / D

| construction | R2 | Rphi | D |
|---|---:|---:|---:|
| n9bestR2²⊕L3 | **.093832728623** | **1.185353812532** | 39·39·3=**4563** |
| n12bestR2⊕n9bestR2 | **.050201623218** | — | — |
| n15bestR2⊕n6bestR2 | **.050201623225** | — | — |
| seven lines | .568758477621 | 1.067434640676 | 2187 |
| n18bestR2⊕L3 | **.093832728623** | — | same as n9best²⊕L3 |

n21 best direct tested: n12bestR2⊕n9bestR2≈n15bestR2⊕n6bestR2 **.050201623218**; seven lines .568758478.

## 4. Shear lessons / likelihood n21

- **n9:** split K6⊕L3 R2=.125286164→optimal shear **.006290759** (95.0% drop;85.7% below base .044034953); Rphi .483797850→**.516431575** (+6.75%). Shear lowers R2, raises Rphi.
- **n18 (w2 Phase34):** n15bestR2⊕L split **.109497402**→shear **.040017** (63.5% drop), but **still above n18 direct best .012581517534** (n9best²) by3.18×.
- **n21:** split n9bestR2²⊕L3 R2=.093832729 (n18best⊕L3 same). Shear of n18best or n12best⊕n9best could lower R2; **no n21 shear evaluated here**. n18-like63.5% reduction on .09383 would give≈.0342 (speculative; below .05020 direct but above .01258 n18 direct). No R2≤0; R2≤Rphi (R2≤0 would force Rphi≤0).

## 5. Prefix/collision/order/support/barriers

C_i∈[1/3,1], Y_i∈[0,ln3]; support types s1,s2_d1 adjacent,s2_d2 distance2,s3 (Phase35). R2=ΣE[−lnC_i]−target=RJ+Σgaps. Shear changes D18 conditional on d3=±v via s, altering early trie probabilities/junction; Elog can drop vs target while Rphi can rise. Coordinate order changes R2/Rphi; target/Rfull invariant. Support types fixed4 but probability patterns/moments crystal-specific; finite state only per n exponential; KKT strata exponential and do not fix probabilities; no universal moment/mass bound; barG/G3 crystal-specific; all-n proof open.

## 6. Candidate families for w2/w4

1. **Scan all7^6 effective s∈Hom(K18,F7)** per K18,L (117,649 evals; equivalent to7^12 shears) for K18 in {n9best²,n15best⊕line,n15best⊕line-shifted,n12best⊕n6best,n12best⊕n9best,six lines,...}. Metrics depend only s.
2. Structured s: s=0 split; coordinate projections/extend n9/n18 optimal shear pattern; rank1; random/hillclimb from best n18 shear.
3. General block-triangular shears: n9best²⊕L3 with maps first blocks→last; n12best⊕n9best; n15best⊕n6best; arbitrary hitting diagonal blocks.
4. Coordinate interleavings/permutations; monitor R2/Rphi.
5. Search R2≤0/lower bound; no all-n proof.

## Files

- `scripts/01_n21_theory.py` → `outputs/01_n21_theory.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Proved/verified:** 18+3 arbitrary-shear hitting (3 random φ,0/823542 violations); dim7 tight exact P21 minimizer; distinct shears7^12 but R2/Rphi depend only on effective s=v·φ∈F7^6 (117,649); D3∩L⊥={0,±(1,1,6)}; general block triangular; direct sums. **Numeric lessons:** n9 shear R2 .125286→.006291, Rphi .483798→.516432; n18 shear .109497→.040017 still above n18 direct .0125815. **Open:** actual n21 shear minima, R2≤0/lower bound, all-n proof. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
