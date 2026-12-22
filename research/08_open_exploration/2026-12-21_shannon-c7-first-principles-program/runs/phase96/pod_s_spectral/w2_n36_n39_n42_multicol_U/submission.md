# Phase 96 submission — POSITIVE strict lower n36/n39/n42 confirmed (single-column U=t*)

**Worker:** c7-s-w2 (timeline solve-phase96).

## Result: three genuine strict lowers (triangular F2 coset mixing)
K=[[U,K21],[Kpartner,0]], single-column U[:,j]=t*=(0,0,3,0,0,6,0):
- **n36** (partner n15,j=8): **Rphi1.6340958666409497** vs1.6343827662191052,
  **Δ−.0002868995781555**.
- **n39** (partner n18,j=16): **Rphi1.7667507189301117** vs1.7670465138281481,
  **Δ−.0002957948980364**.
- **n42** (partner n21,j=10): **Rphi1.8934998254351576** vs1.8937956203362383,
  **Δ−.0002957949010807**.
Decimal80 audit confirms all strict deltas (spectrum float O1e−15 << delta).
Single-column exhaustive found30/36/42 below current; general random+SA evals
7805/4805/3005 found no multi-column better than single-column t*.

## Exact validation
Rank12/13/14 exact; hitting by triangular theorem (factors full K21 bad0/823542,
K15 bad0/16806,K18 bad0/117648; codeword (a,b): a≠0→aK21 hits, a=0,b≠0→bKpartner
hits; all7^rank−1 nonzero hit). D sizes via coset breakdown and direct coset-row
rebuild t=0(size7721),±t*(7517) matching Phase94 spectrum ≤2.3e−12:
- **n36:** D=4,262,875,Z34.06994524180484,Rphi1.6340958666409497,
  R2=1.04175460757886,RJ=.7346399736576712,Rfull−.8575533580852017,
  Ea12.975374019304637,target7.6407125557401265,Cfull.0011326908456718995,
  EC len36.
- **n39:** D=15,665,893,Z45.71608749047431,Rphi1.7667507189301117,
  R2=1.13813492690874,RJ=.798552136271622,Rfull−.9499149020741324,
  Ea14.11437329001483,target8.311426634251184,Cfull.0006352374244530851,
  EC len39.
- **n42:** D=58,460,833,Z61.343234942222864,Rphi1.8934998254351576,
  R2=1.2207055776007465,RJ=.8431707774919972,Rfull−1.0553020214802276,
  Ea15.249780372671426,target8.980025407544613,Cfull.00036168988445651416,
  EC len42.
Full K rows saved in validate_n*.json. Stats from exact weighted coset-additive
formula (Rphi/R2/RJ/Ea/target), q-weighted Cfull, per-level geometric EC; coset
direct ev verified.

## Propagation (03_propagation.json)
89 lengths improved (exact additive DP≤300): n36,39,42,45=[42,3],48=[39,9],
51=[42,9],54=[42,12],57=[42,15],60=[42,18],63=[42,21],66=[21,3,42],
69=[39,30],72=[42,30],...,300. n21 itself unchanged; n30 unchanged
1.365633219567450054; n27/n18/n9 unchanged. n48/n51 further lower than Phase94
via new n39/n42+n9.

## Caveats
Finite candidates, no global proof; D arrays up to58M not materialized whole
(exact coset decomposition/rows rebuilt for t=0,±t*; formula validated); hitting
by triangular theorem+full factor checks; Decimal80 uses float spectrum O1e−15;
no exact rational certificate; corridor unchanged.

## Files
- `scripts/01_multiU.py`, `02_validate.py`, `03_propagate.py`
- `outputs/01_multiU.json`, `validate_n36.json`, `validate_n39.json`,
  `validate_n42.json`, `03_propagation.json`, `04_summary.json`, logs;
  `submission.json`
