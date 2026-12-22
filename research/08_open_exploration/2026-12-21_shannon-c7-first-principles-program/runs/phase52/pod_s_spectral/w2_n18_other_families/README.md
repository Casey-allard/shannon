# Phase 52 / Pod S / c7-s-w2 — broad n18 families + exhaustive D141→n15 shears

**Write scope:** this directory only (`runs/phase52/pod_s_spectral/w2_n18_other_families/`).
No git/installs/pycache/other-pod writes.

## Result: no Rphi below .569253308208 or ≤0; D141-based n18 Rphi stays ≥.8661

### (a) D141→n15 shears: ALL2401 s scanned (23.9s)

K15(s)=[D141 K12 rows | φ_i]+[0_12|L], effective s=v·φ∈F7^4; D=141+lenS[-s]+lenS[s].
- Split s=0: D423, **Rphi=.7217439711493414, R2=.4228404467698206,
  R_J=.34959444160179576, Rfull=.03394936174938046, Ea=4.576529394707505,
  target=2.6949470247123837, Cfull=.06529130629110999.**
- **Best Rphi = split .7217439711493414 at s=[0,0,0,0]** (no shear lowered
  Rphi; exhaustive2401).
- Best R2=.37859739383186586 at s=[2,2,0,0], D429, Rphi=.771842871385239,
  R_J=.30385081421846305, Rfull=−.033136447858571394, Ea=4.740511061497098
  (R2 improvement but Rphi higher).  No n15 Rphi<.569253 and no negative.

### (b) n18 other families: D141⊕K6 variants & twists

Direct/additive + random twist search (40 general/rank1 Φ each, 120 evals):

| K6 | D6 | direct Rphi | direct R2 | best twist Rphi |
|---|---:|---:|---:|---:|
|K6min (Phase51)|11|**.866100712543**|.513544025631|.866100712543 (234 evals)|
|K6star|11|.897447886660|.372336343656|.897447886660 (40 rand)|
|K6bestR2|11|.896675358382|.363544667907|.896675358382 (40 rand)|
|two_lines L3⊕L3|9|**.874234634102**|—|.874234634102 (40 rand)|

All direct/twist Rphi ≥ .8661, far above target .569253 and above n18 best known
n9phi² .859365582278 (Phase47).  No twist lowered baseline in any K6 family;
no Rphi≤0.  Full direct/twist parameters in `01_broad_families.json`.

### (c) Orders / local moves

Not newly run here beyond Phase47/51 searches (Phase47 n9phi²153 single swaps no
Rphi lower; Phase51 K6min twists hill no lower); no new n18 order scan.

### (d) Other product baselines (known/validated)

D141⊕K6min .866100712543; D141⊕K6star .897447886660; D141⊕K6bestR2 .896675358382;
D141⊕two-lines .874234634102; n6min³ .890542213039; n9phi² .859365582278 (best
known n18 Rphi); n9best² 1.032863149583.  All >.569253 target.

## Coverage gaps/caveats
- n18 random twist search only40 per K6 (12 K6min 234 total Phase51); no exhaustive
  Φ; no D141 underlying n9-base other family; no general n9-based n18 shears; no
  new local coordinate-order optimization; no mixtures.
- Exhaustive D141→n15 all2401 shears is the only exhaustive new scan.
- **No Rphi<.569253308208 and no Rphi≤0 found.**  No global minimum/counterexample
  claim; all numeric double; no exact certificate; no finite-only Theta(C7) claim;
  no all-n proof.

## Files
- `scripts/01_broad_families.py`
- `outputs/01_broad_families.json`, `02_summary.json`, `run.log`
