# Submission — c7-pod-s/c7-s-w4, solve-phase75

**Scope:** `runs/phase75/pod_s_spectral/w4_independent_n24/` only. Prior dirs read-only.

## Results

- Full MITM split10+11 verified n21new D7633,rank7,hitting823542 bad0,Z7.832192218161072,Rphi=.9606797317418145,R2=.6198393001165226,RJ=.4362342545391753,Rfull=−.4941434901343835,E7.5394859840172535,target4.439721362652061,Cfull.019340037063971798.
- Constructed K24=K21new padded3+line; D22899,rank8,hitting5764800 bad0,Z10.509473441956604; **new n24 record Rphi=1.1131703946954827**,R2=.7010905112052228,RJ=.5174854656283356,Rfull=−.412892279045729,E8.303733947128453,target4.8897584096577775,Cfull.01136898630289989. Beats current n24 1.1169961080013877 by .003825713306; matches additive prediction .1.1131703946954562 within2.6e−14.
- All8 hitting lines identical Rphi 1.1131703946954827; 15 random order permutations within first21 no improvement identity best. Full K24 in outputs/01_n24_verify_D7633.json. No Rphi≤0; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n24_verify_D7633.py`; `outputs/01_n24_verify_D7633.json`.
