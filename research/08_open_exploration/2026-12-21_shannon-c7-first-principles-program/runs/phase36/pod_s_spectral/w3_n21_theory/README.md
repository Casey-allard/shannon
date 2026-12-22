# Pod S / W3 Phase 36 — n21 7D hitting subspaces, 18+3 shear theorem and effective dimension F7^6

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-177, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase36/pod_s_spectral/w3_n21_theory/` only |
| status | phase-36 complete; 18+3 shear theorem verified (3 random φ,0/823542 violations); effective-shear reduction 7^12→7^6 proved; direct sums and shear lessons recorded; candidates for w2/w4; no all-n proof |

## 0. Structure / H−L

n=21, dim K=7=n/3 tight (Alon–Füredi). Hitting K∩B21={0} (B={0,±1,±2}) ⇒ K⊂A21 ⇒ uniform p on K⊥ exact P21 u1 minimizer by Fourier (nonzero k∈K hits±3 ⇒ n21 W eigen0; only zero mode survives ⇒ W^⊗21p=θ^{-21}1). **H−L21=14ln7−21lnθ=2.058242447593**.

## 1. 18+3 shear theorem / effective dimension

K18≤F7^18 hitting dim6; L=⟨ℓ⟩ hitting line in F7^3; any linear φ:K18→F7^3:
\[
K_{21}=\{(k,\phi(k)+t\ell):k∈K_{18},t∈\mathbb F_7\}
\]
has dim7 and is hitting: if k≠0 it hits first18 (K18 hitting); if k=0,t≠0 then tℓ hits last3. Verified: K18=six direct-sum lines (1,2,3), 3 random φ (3×6): **823,542 nonzero elements checked, 0 violations each**.

**Naive distinction:** Hom(K18,F7^3) dim18; adding an L-valued functional is absorbed into t; quotient dim18−6=**12** ⇒ **7^12=13,841,287,201** distinct K21 shears.

**Effective reduction to 7^6:** for L=(1,2,3), D3∩L⊥={d∈{0,±1}³:d·L=0 mod7} has exactly
\[
\{0,\ +v,\ -v\},\qquad v=(1,1,6),\quad v\cdot L=1+2+18=0\pmod7.
\]
Orthogonality of (d18,d3) to K21: d3·L=0; and for all k∈K18, \(d18·k+d3·φ(k)=0\). Hence
* d3=0: d18∈D18∩K18⊥;
* d3=+v: d18·k=−s(k) for all k, where s(k)=v·φ(k)∈K18* (dim6);
* d3=−v: d18·k=+s(k).
Thus \(D21(s)\) and all weights/Z,Cfull,E,target,R2,Rphi depend on φ only through the linear functional \(s=v·φ∈\mathrm{Hom}(K18,F7)\) (7^6 values). Each s has7^6 φ-fibers with identical metrics. **Effective number for R2/Rphi evaluation is only 7^6=117,649**, not7^12. s=0 gives the split product D18∩K18⊥×(D3∩L⊥); nonzero s couples via the two affine conditions.

**General block triangular:** any diagonal blocks hitting plus arbitrary off-diagonal maps from earlier into later blocks preserve hitting: take first nonzero diagonal component, it lies in a hitting block and supplies coord3/4. Direct sums are zero-map special cases; n21 can also be built from 9+9+3, 12+6+3, 15+3+3, 18+3 etc.

## 2. Direct sums / D size

| construction | R2 | Rphi | D size |
|---|---:|---:|---:|
| n9bestR2²⊕L3 | **.093832728623** | **1.185353812532** | 39·39·3=**4563** |
| n12bestR2⊕n9bestR2 | **.050201623218** | — | — |
| n15bestR2⊕n6bestR2 | **.050201623225** | — | — |
| seven lines | .568758477621 | 1.067434640676 | 3^7=2187 |
| n18bestR2⊕L3 | **.093832728623** | — | same as n9best²⊕L3 |

R2 additivity under direct sums; D counts multiply. n21 best direct tested is n12bestR2⊕n9bestR2 ≈n15bestR2⊕n6bestR2 .050201623218; seven lines .568758478.

## 3. Shear lessons and likelihood n21

* **n9:** K6 base R2=.044034953; split product K6⊕L3 R2=.125286164; optimal shear R2=.006290759 (**95.0% drop** vs split,85.7% below base). Rphi split .483797850→shear .516431575 (**+6.75%**); shear lowers R2 while raising Rphi.
* **n18 (w2 Phase34):** n15bestR2⊕L split R2=.109497402; shear R2=.040017 (**63.5% drop**) but still **above the n18 direct best .012581517534** (n9best²), by factor3.18. So shear helps but does not automatically beat best product.
* **n21:** split n9bestR2²⊕L3 R2=.093832729; n18bestR2⊕L3 same. A shear of n18bestR2 or n12bestR2⊕n9bestR2 could lower R2; no n21 shear evaluated here. If n18-like ~63.5% reduction applied to .09383 gives .0342, still above best direct .05020? Actually .0342 below .05020, speculative only; if n9-like95% gives .0047. Cannot predict; 7D tight may restrict. No R2≤0 found; R2≤Rphi (so R2≤0 forces Rphi≤0). Only candidate, not claim.

## 4. Prefix/collision/junction, order, support types, barriers

C_i∈[1/3,1], Y_i∈[0,ln3]; four centered support types: s1, s2_d1 adjacent, s2_d2 distance2, s3 (Phase35). R2=Σ E[−lnC_i]−target=RJ+Σgaps. Shear changes D18 conditional on d3=±v via s, hence early prefix conditional probabilities and junction levels; Elog can fall relative to target while Rphi (minimum entropy at collision) can rise. Coordinate order changes prefix groups/R2/Rphi; target/D/Rfull invariant under permutations. Support types fixed4 but probability patterns/moments crystal-dependent; finite state only per n with exponential growth; KKT active-set strata exponential and do not fix probabilities (Phase35). No universal mass/moment bound; barG/G3 crystal-specific; all-n proof open.

## 5. Candidate families for w2/w4

1. **Scan all 7^6 effective s∈Hom(K18,F7)** per K18,L (117,649 evaluations; equivalent to 7^12 shears); for each K18 in {n9best²,n15best⊕line, n15best⊕line-shifted, n12best⊕n6best, n12best⊕n9best, six lines, ...}. Metrics depend only s; feasibility cheap vs7^12.
2. Structured s: s=0 split; coordinate projections/extensions of n9/n18 optimal shear patterns; rank1; random/hillclimb starting from best n18 shear (s pattern).
3. General block-triangular shears: n9best²⊕L3 with maps from first blocks into last; n12best⊕n9best with off-diagonal map; n15best⊕n6best; arbitrary hitting diagonal blocks.
4. Coordinate interleavings/permutations; monitor R2/Rphi; R2≤Rphi.
5. Search R2≤0/lower bound; no all-n proof.

## 6. Files

* `scripts/01_n21_theory.py` → `outputs/01_n21_theory.json` — H−L21, D3∩L⊥ verification/effective proof, direct-sum arithmetic, shear lessons, hitting checks, structure/candidates.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Proved/verified:** 18+3 arbitrary shear hitting (0/823542 violations in3 random φ); dim7 tight exact P21 minimizer; distinct shears7^12 but R2/Rphi depend only on effective s=v·φ∈F7^6 (7^6=117649); D3∩L⊥={0,±(1,1,6)}; general block triangular; direct sums. **Numeric:** n9 shear R2 .125286→.006291 (−95%), Rphi .483798→.516432 (+6.75%); n18 shear .109497→.040017 (−63.5%) still above n18 direct .0125815. **Open:** actual n21 shear minima, R2≤0/lower bound, all-n proof. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
