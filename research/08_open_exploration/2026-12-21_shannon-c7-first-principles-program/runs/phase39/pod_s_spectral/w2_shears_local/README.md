# Phase 39 / Pod S / c7-s-w2 — broaden n21 shears + local coordinate permutations

**Write scope:** this directory only (`runs/phase39/pod_s_spectral/w2_shears_local/`).
No git/installs/pycache/other-pod writes.  Phase36 numpy D-trie+evaluator reused
read-only; n12bestR2 rows reconstructed from Phase29 K*⊕K* + order and validated.

## Validated baselines

- **n12bestR2** (K* ordered basis [[0,2,3,1,1,0],[1,5,3,2,0,2]] two copies, order
  new[j]=old[order[j]] with order [6,9,7,0,8,3,4,5,2,11,10,1]): D121,
  R2=**.04391086445084058**, Rphi=.6548441003709513, R_J=.00535476391235834.
- **Direct n21 K = n12bestR2⊕n9bestR2** (D21=121×39=4719): R2=**.050201623218155245**,
  Rphi=1.1712756751625135, R_J=−.015467806187353439, Rfull=.09951800702588764,
  Ea=6.342027070757481, C_full=.021620775589205273, target=3.734582586697362.
  Matches known Phase36 direct best R2 .050201623218.  (n15bestR2 here =
  n6bestR2⊕n9bestR2 .028246190993; F/G baselines below.)

## Local move: coordinate permutations of direct n21 K

All210 single transpositions + baseline (211 evals, 15.6s).  **No swap lowers R2**:
best R2 stays baseline .050201623218. Best Rphi seen **1.1237147002563828** at
swapping coordinates 4↔17 (perm [0,1,2,3,17,5,6,7,8,9,10,11,12,13,14,15,16,4,18,19,20]);
there R2=.267160045654 (Rphi improves but R2 worsens; tradeoff, no free drop).
No R2/Rphi≤0; no drop below n9 .006290758767.

## Broader n21 shears: two new K18 keys

K18 basis blocks + last line L=(1,2,3); n21 rows (v_i|φ_i) i1..6 plus (0_18|L);
s_i=φ_i·v, v=(1,1,6), s∈F7^6; all shears hitting.
- **F = n12bestR2⊕n6bestR2** (blocks12,6): baseline D3993, R2=.1471175077650706,
  Rphi=1.1347568135092052, R_J=.07503705965767082, Rfull=.22576454432429394,
  Ea=6.075422635928836.
- **G = n6bestR2³** (three 6-blocks): same baseline D3993, R2=.1471175077650706,
  Rphi=1.1347568135092052, Rfull=.22576454432429394, Ea=6.075422635928836
  (R_J differs by order: .04654446505857379), as expected direct-sum R2/Rphi additive.

Per key: 37 sparse support≤1 +35 random s +R2/Rphi hillclimb = **131 evals**
(F6.7s,G8.8s).  Results:
- **F best R2=.07763706859602282 at s=[0,0,0,0,6,2]**, D4719, Rphi=1.143765981936,
  R_J=−.014846196658872657, Rfull=.07923754435935271, Ea=6.38655079609191.
- **G best R2=.07763706859602504 at s=[0,0,1,5,0,0]**, D4719, Rphi=1.143765981936,
  R_J=−.04333879125797235, Rfull=.0792375443593536, Ea=6.3865507960919095.
- Best Rphi per F/G remains baseline1.134756813509; no shear lowered it in sampled
  search.  Both best R2 .077637 > direct .0502016, far above n9 .006290758767;
  no R2≤0/Rphi≤0. (A new shear R_J negative but R_J already dead.)

## Witnesses (`outputs/03_witnesses.json`)

Full7×21 rows for direct baseline, best-Rphi permutation, F best R2, G best R2;
each verified **rank7** and **hitting True over all7^7−1=823,542 nonzero coeffs**
(0 bad).  s/Φ/perm/D/values included.  Rows use n12best validated above.

## Coverage/caveats
473 new evals total: 211 direct permutation swaps +131+131 F/G.  **Not exhaustive**:
only single swaps of direct K (not multi-swap/GL7 general moves); only two new K18
keys; sparse support≤1+35 random+short hillclimb only (no full support≤2 or all
117,649 s).  w1/w4 general hitting K not available at wrap; not mutated.  No global
minimum claim.  All double precision; no exact certificate; no finite-only Theta(C7)
claim; no all-n proof.

## Files
- `scripts/01_newkeys_and_perms.py`, `02_witnesses.py`
- `outputs/01_perm_direct.json`, `02_newkeys.json` (same combined object),
  `03_witnesses.json`, `04_summary.json`, `run.log`, `witnesses.log`
