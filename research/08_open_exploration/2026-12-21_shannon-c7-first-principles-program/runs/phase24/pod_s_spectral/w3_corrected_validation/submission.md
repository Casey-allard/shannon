# W3 Phase-24 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-140, tree-6be26c8968d658d3). **Scope:** only `runs/phase24/pod_s_spectral/w3_corrected_validation/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. True P2 face verified

\(W=W_{u1}^{\otimes2}\) (49×49 rank25), \(M=\vartheta^{-2}=.09085197228222658\), u=1/49. **Wu=M1** residual2.78e-17; B=nullspace(W) 49×24 orthonormal, max|WB|=6.1e-16; p=u+Bz reconstructs all tested points residual≤1e-15. Face B=null(W),p0=u is valid.

## 2. Corrected values at C0*=.40488174868787347

| point | C_full | target | R_full | L | support |
|---|---:|---:|---:|---:|---:|
| uniform2 | .131764601021 | .619539452439 | 1.407198821570 | **.959181065323** |49|
| p2 | .612973524595 | .228518858260 | .260914675613 | **.161684456312** |21|
| p1² | .503727011270 | .275720995159 | .409999806800 | **.384305579362** |25|
| w4 support23 vertex | .570917272561 | .334079562499 | .226431399003 | **.159996678354** |23|

Expected p2 .16168445631165, p1² .38430557936234, uniform .95918106532345, w4 .15999667835387; matched ≤5e-13. All Wp=M1 residual≤7.5e-16,sum1,minp≥0.

## 3. w2 old values independently reproduced/diagnosed

Using weighted adjacency \(M_7-I\) (u1 entries) instead of raw 0/1 adjacency in target gives T_old and L_old:
uniform T_old .3438184573→L_old **1.23490206048** (w2 reported1.23490206048); p2 .1268183987→**.26338491584** (matches w2); p1² .1530136085→**.50701296607** (matches w2). Ratio T_old/T_true=u1 here. Thus w2 old L values wrong due to target scaling (extra u1 per adjacent coordinate); their A_sos/Lcoeff invalid and must be rebuilt with raw adjacency. **Independent nuance:** face B=null(W),p0=u is actually valid; lead discrepancy's Wu=θ²/49=.2246 statement is not what we compute (Wu=M1=.0908519723 residual2.8e-17). Error is target matrix, not face.

## 4. Random true P2 L evaluation

- 300 LP vertices Wp=M1,p≥0: **300 unique**, supports **{23:14,24:47,25:239}**; L range **[.159996678354,.482186946468]**; min w4 support23; no negative, no below .159996678354.
- 300 convex mixtures of uniform,p2,p1²,w4 +20 vertices: L range **[.250209484099,.959054781811]**; no negative/no below min.
- Sampled P2 minimum **.159996678354** (w4 support23) slightly below p2 .161684456312. No L<0; no new candidate. No SLSQP rerun.

## 5. SDP / files

No corrected SOS Gram provided; w2 stored A_sos/Lcoeff invalid; no SDP certificate independently verified.

- `scripts/01_true_p2_validate.py` → `outputs/01_true_p2_validation.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Verified:** true P2 face; corrected values match w4; w2 old values reproduced and traced to weighted-adjacency target scaling (face valid); no Q<0 on 300 vertices+300 mixtures, min .159996678354. **Open:** exact P2 minimum proof, corrected SDP Gram verification, exhaustive faces. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
