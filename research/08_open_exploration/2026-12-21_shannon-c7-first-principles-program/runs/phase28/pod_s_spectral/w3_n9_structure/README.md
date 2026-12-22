# Pod S / W3 Phase 28 — projection-rank structure of n9 hitting 3-spaces and r1 shear probes

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-153, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase28/pod_s_spectral/w3_n9_structure/` only |
| status | phase-28 complete; structural projection-rank classification; r1 shears from orbit5/6 sampled: R_full more negative, **no smaller R2/Rphi than splitting** in 24 shears; r2/r3 conditions/open obstructions |

## 0. Setup / Fourier fact

K≤F7^9 dim3. Split coords (first6 | last3), π:K→F7^3 last3 projection, r=rankπ, K0=K∩(F7^6×0), dim K0=3−r. Hitting = K∩B9={0}, B={0,±1,±2} (every nonzero has a coordinate3/4). Hitting implies K⊂A9 (zero-mode union), so uniform p on K⊥ is exact P9 u1 minimizer: W1 zero eigen at±3, λ0=1+2u1=7/θ; nonzero k∈K has some±3 coordinate ⇒ n9 eigen0; only zero mode survives giving W^9p=θ^{-9}1; m=θ^{-9}, R9p=0. This is order-independent and independent of projection rank.

## 1. Projection-rank classification

K0 itself must be hitting in F7^6; Alon–Füredi rate bound gives dimK0≤2, so r∈{1,2,3}.

* **r=1 (dim K0=2):** K0 is one of the 7 GL2/sign n6 hitting-plane orbits. Image π(K)=line L=<w> in F7^3. If L is a hitting line (every nonzero multiple of w has a coord3/4; 8 such lines, e.g. <1,2,3>), then every a w automatically hits last3 for a≠0, so **any shear u∈F7^6 gives a hitting K=K0+⟨(u,w)⟩**. Adding K0 to u gives same K: **7^6/|K0|=7^4=2401 distinct shears per K0 per hitting line**. Splitting iff u∈K0 (mod); then K=K0⊕L. If L is non-hitting, for each bad a (aw∈B3) the affine line au+K0 must avoid B6 (equiv u+K0 avoids a^{-1}B6); not impossible a priori, open search.
* **r=2 (dim K0=1):** K0 is a 1D hitting line in F7^6 (every nonzero multiple of its generator hits3/4 in first6). W=π(K) is a 2D subspace of F7^3. No 2D subspace of F7^3 can be hitting (rate≤1/3 ⇒dim≤1), so W contains nonzero w∈B3. All lifts of w form an affine line v_w+K0; since last3 are all inB, **the whole affine line must avoid B6**. Existence needs B6-avoiding affine cosets of a hitting line for every bad w∈W; not constructed here; candidate search, no impossibility proved.
* **r=3 (dim K0=0):** K is graph of A:F7^3→F7^6. For all nonzero t∈B3 (215 bad t), last3 all inB so At must not lie in B6 (must have some coord3/4). No kernel to help; no obvious n6 plane. w4 found 0/3000 random general matrices hitting; no example constructed and no impossibility proved (Alon–Füredi rate n/3 is tight, so graph case is the hard unstructured frontier).

## 2. Weight enumerator / R2 / R_phi formulas

For any dim3 hitting K: \(N_a=|\{d∈D9∩K^\perp:a(d)=a\}|\), \(Z=\sum_a N_a u_1^a=7^6\theta^{-9}\); \(E[a]=\sum aN_a u_1^a/Z\); \(C_{\rm full}=\theta^{18}\sum N_a u_1^{2a}/7^{12}\); target=E[a]ln(1/u1); R_full=−lnCfull−target. R2/Rphi come from the prefix DP on the weighted difference distribution \(D9∩K^\perp\) (weights∝u1^a, probabilities w/Z); hence depend on prefix/coordinate ordering.

* **Splitting/product (u=0 mod K0):** K=K0⊕L, K⊥=K0⊥×L⊥ and D9∩K⊥=(D6∩K0⊥)×(D3∩L⊥); weight counts convolve. Z,Cfull multiply; R_full,R_J,R2,Rphi add. Verified split values below.
* **r1 shear (u nonzero):** \(K^\perp=\{(y_6,y_3):y_6∈K_0^\perp,\ y_3\cdot w=-y_6\cdot u\}\); thus \(D9∩K^\perp=\{(d_6,d_3)∈D6×D3:d_6∈K_0^\perp,d_3\cdot w=-d_6\cdot u\}\). The shear dot-product couples the two factors; weight counts need not factor. R2/Rphi are prefix-DP values of this coupled difference distribution; R_J is order-dependent (Phase27 w2).

## 3. Probes: r1 shears from n6 orbit5/orbit6 with hitting line w=(1,2,3)

12 random shears u∈F7^6 (not in K0) per orbit; fixed coordinate order first6 then last3; splitting u=0modK0 baseline.

| K6 | split R_full | shear R_full range | split R_J | shear R_J range | split R2 | shear R2 range | split R_phi | shear R_phi range |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| orbit6 (lead) | +.015904210 | **[−.204708069,−.094499835]** | .186899978 | [.175028750,.211225508] | .271504684 | **[.301045446,.349537333]** | .481310714 | **[.505382487,.543977581]** |
| orbit5 | +.129422322 | **[−.077177145,+.003175785]** | .185122557 | [.173678141,.209448087] | .296514519 | **[.326263014,.374547169]** | .540143931 | **[.564170723,.602810799]** |

* **R_full:** sampled shears are more negative than splitting (orbit6 down to −.2047; orbit5 down to −.0772, some negative where split positive). This expands failure of R_full among exact P9 crystals.
* **R2/R_phi:** in these 24 sampled shears, both are strictly **larger** than their splitting values; no sheared extension found with smaller R2 or R_phi. Not exhaustive: 2401 shears/orbit/line ×8 hitting lines × coordinate orders remain; candidate for w2/w4.
* R_J can be smaller than split (e.g. orbit5 .17368<.18512) but remains positive in samples; known n6 order-dependence warning applies.

## 4. Candidate families for w2/w4

1. Exhaustive r1 for orbit5/6: 8 hitting lines L ×2401 distinct shears u modK0; scan R2/Rphi/R_J minima and orders; test whether R2/Rphi can beat split .2715/.4813 (orbit6) or .2965/.5401 (orbit5).
2. r1 with non-hitting line L: find shears making au+K0 avoid B6 for bad a; possible new branch.
3. r2: search 1D hitting lines K0 in F7^6 and lifts with B6-avoiding affine cosets over all bad w in a 2-plane W⊂F7^3.
4. r3 graph: SAT/CP/constraint search for A:F7^3→F7^6 with At∉B6 for all215 bad t∈B3; w4 random failed.
5. n9 shear planes could have much more negative R_full; test product/lift/order effects for R2/Rphi.

## 5. Files

* `scripts/01_structure.py` → `outputs/01_structure.json` — projection-rank theory summary, formulas, orbit5/6 split+shear probe values/rows.
(Prior-phase w4 n9 analyzer is imported read-only; no prior files modified.)

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Exact structure:** rank decomposition r=1,2,3; r1 any shear works over a hitting line; 2401 distinct shears per K6/line; r2 requires B6-avoiding affine cosets (projection plane cannot hit); r3 graph constraint over215 bad t. Weight enumerator/skew formulas and product additivity given. **Numeric probes:** orbit6/orbit5 r1 shears make R_full more negative; R2/Rphi larger than splitting in 24 samples; no smaller R2/Rphi found. **Open:** exhaustive shear/line/order scan; existence r2/r3 examples; R2/Rphi≤0 search. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
