# Submission — c7-pod-s/c7-s-w4, Phase 63 (task-249)

**Scope:** `runs/phase63/pod_s_spectral/w4_independent_products/` only. Prior dirs read-only.

## Results

- Verified new D153 K12 `.5590882802896164`; constructed block-diagonal products and independently evaluated all metrics, rank/hitting all nonzero:
  - **n15=K12new⊕L3** D459,rank5,0bad/16806,**Rphi=.7115789432432673** (old .7217439711627707),R2=.41531757806761815,RJ=.33304577854127304,Rfull=−.0631534692015503,E=4.793284846562089,target=2.8225862049045243,Cfull=.06332768170534316.
  - **n18=K12new⊕K6min** D1683,rank6,0bad/117648,**Rphi=.8559356846309822** (old .8593655822778619),R2=.5060211569285333,RJ=.39768558690263056,Rfull=−.09623356921165627,E=5.799428441056767,target=3.415066543729083,Cfull=.03619504765869751.
  - **n21=K12new⊕n9bestRphi** D6273,rank7,0bad/823542,**Rphi=.9887710714387765** (old .9989360993582488),R2=.5955178546304545,RJ=.4544241405896292,Rfull=−.19154912281076086,E=6.930324741704595,target=4.081009086174807,Cfull=.0204563902557056.
- Additivity machine precision (e.g. n15 diff4.4e−16). No better factor variants: all8 L3 lines identical .152490662954; n6 min K6min .296847404341; n9 min n9bestRphi .429682791149. No Rphi≤0; new products above n12/n9; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_products.py`; `outputs/01_products.json`.
