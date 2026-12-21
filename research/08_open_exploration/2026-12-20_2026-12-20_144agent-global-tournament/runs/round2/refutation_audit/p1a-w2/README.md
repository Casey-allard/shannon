# p1a-w2 — independent refutation audit of PO-2 candidate `P2-W22-MS-QUAD-47`

**Status:** refuted (exact rational proof + shared gate v7 failure).
**Date:** 2026-12-20 (Round 2, after lead stop order).
**Object audited (Round-1, read-only):** for every finite graph \(G\),
\[
  M_t(G)=I+tA_G,\qquad q_t(G)=\min_{x\in\Delta(V)} x^\top M_t(G)x,\qquad \phi(G)=\frac1{q_t(G)},\qquad t=\frac47.
\]
Round-1 manifest: `runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/manifest.json` (not modified).

## 1. Refutation

Vrana's spectral-point axiom (S3): if there is a homomorphism \(\bar H\to\bar G\), then \(\phi(H)\le\phi(G)\) (co-homomorphism monotonicity).

**(a) Verified co-homomorphism \(P_6\le\bar K_3\).**
Equivalently a homomorphism \(\bar P_6\to\overline{\bar K_3}=K_3\). Take the 3-colouring map
\[
  c=(0,0,1,1,2,2),\qquad \text{colour classes } \{0,1\},\{2,3\},\{4,5\}.
\]
Each class is independent in \(\bar P_6\) (its pairs are edges of \(P_6\)), and all 20 directed edges of \(\bar P_6\) map to edges of \(K_3\). The script checks both conditions exactly: `hom_exists: true`.

**(b) Exact values.**
\(\bar K_3\) is the edgeless 3-vertex graph, so \(q_t(\bar K_3)=\min_{x\in\Delta_3}\|x\|_2^2=1/3\) at uniform \(x\), hence
\[
  \phi(\bar K_3)=3\quad\text{exactly.}
\]
For \(P_6\), the explicit rational distribution supported on \(\{0,1,2,3,5\}\) (an induced \(P_4\sqcup K_1\))
\[
  x=\frac1{201}(49,21,21,49,0,61)
\]
satisfies \(\sum x_i=1,x_i\ge0\) and
\[
  x^\top\!\left(I+\tfrac47 A_{P_6}\right)x=\frac{61}{201}<\frac13\qquad(3\cdot61=183<201).
\]
Therefore \(q_t(P_6)\le 61/201\), so
\[
  \boxed{\phi(P_6)=\frac1{q_t(P_6)}\ge\frac{201}{61}=3.295081967213115\ldots\;>\;3=\phi(\bar K_3).}
\]
Exact rational KKT support enumeration over all \(2^6-1\) supports of \(P_6\) confirms equality \(q_t(P_6)=61/201\), \(\phi(P_6)=201/61\) (gap \(18/61=0.2950819672\ldots\)).

**Conclusion.** \(\phi(P_6)>\phi(\bar K_3)\) although \(P_6\le\bar K_3\); axiom S3 is violated exactly. `P2-W22-MS-QUAD-47` is **not** a Vrana spectral point and is withdrawn. This refutation concerns spectrality/monotonicity; it does not by itself decide the separate submultiplicativity inequality — but per the lead's stop order, the PO-2 search is cancelled and no further work on it was done.

## 2. Shared-gate v7 rerun (read-only Round-1 manifest)

Command (from campaign root; output written only into this directory):
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py \
  --manifest runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/manifest.json \
  --json-out runs/round2/refutation_audit/p1a-w2/gate_result_v7_P2-W22-MS-QUAD-47.json
```
Result: `gate_version = "2026-12-20-v7"`, `passed = false`, exit code 2,
failing check:
```
gate0.monotonicity.P6_le_Kbar_3
observed: {"Kbar_3": 3.0, "P6": 3.295081967213115}
required: P6 <= Kbar_3 (verified co-homomorphism)
```
All other 34 checks passed in this v7 run; the single S3 monotonicity failure is decisive.
Full record: `gate_result_v7_P2-W22-MS-QUAD-47.json`; raw stdout: `gate_stdout_v7.txt`.

## 3. Files and reproduction

| File | Contents |
|---|---|
| `script.py` | exact rational verification: homomorphism witness, witness distribution, exact KKT support enumeration for \(P_6\) and \(\bar K_3\) |
| `output.json` | captured stdout of `script.py` |
| `gate_result_v7_P2-W22-MS-QUAD-47.json` | fresh shared-gate v7 result on the Round-1 manifest |
| `gate_stdout_v7.txt` | raw shared-gate stdout |
| `README.md`, `submission.json` | report and metadata |

Reproduce:
```
cd runs/round2/refutation_audit/p1a-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```
No Round-1 files, protected paths, or git state were touched. Partial PO-2 structural notes (cancelled) are in `runs/round2/po2_msquad/contrib/p1a-w2/STANDDOWN.md`.

**Status vocabulary:** refuted (exact rational proof); gate v7 failure reproduced.
