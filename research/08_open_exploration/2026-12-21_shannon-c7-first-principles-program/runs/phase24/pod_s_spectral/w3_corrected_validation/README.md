# Pod S / W3 Phase 24 — independent validation of corrected P2 face and Q/SOS polynomial

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-140, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase24/pod_s_spectral/w3_corrected_validation/` only |
| status | phase-24 complete; **true P2 parametrization verified; corrected values match w4; w2 old values reproduced and diagnosed as weighted-adjacency target scaling; no Q<0, min w4 support23 .159996678** |

## 0. True P2 affine parametrization and face check

Let \(W=W_{u_1}^{\otimes2}=\begin{pmatrix}1&u_1\\u_1&1\end{pmatrix}^{\otimes2}\) (49×49 rank25, null dim24), \(M=\vartheta^{-2}=0.09085197228222658\), \(u=\mathbf1/49\). Verified:
\[
W u = M\mathbf1\quad(\max|\text{res}|=2.78\times10^{-17}),\qquad u\ge0,\ \sum u=1.
\]
\(B=\mathrm{nullspace}(W)\) (49×24 orthonormal; \(\max|WB|=6.1\times10^{-16}\)); every P2 point is \(p=u+Bz\) with \(p\ge0\). Reconstruction `u+B B^T(p-u)` residual ≤~1e-15 for all tested points. The w2 affine face \(B=\mathrm{null}(W),p_0=u\) is in fact correct (see §2 nuance).

## 1. Corrected values (C0*=0.40488174868787347)

\(C_{\rm full}=\sum_x p_x^2(W^{\circ2}p)_x/M^2\), target \(T=(\ln(1/u_1)/M)\,p^T(W\!\circ\!A_{\rm raw})p\), \(A_{\rm raw}(x,y)=\#\{j:x_j\sim y_j\}\), \(R_{\rm full}=-\ln C_{\rm full}-T\), \(L=1-\ln C_0^*-C_{\rm full}/C_0^*-T\).

| point | C_full | target | R_full | **L_C0*** | support |
|---|---:|---:|---:|---:|---:|
| uniform2 | .131764601021 | .619539452439 | 1.407198821570 | **.959181065323** |49|
| p2 | .612973524595 | .228518858260 | .260914675613 | **.161684456312** |21|
| p1² | .503727011270 | .275720995159 | .409999806800 | **.384305579362** |25|
| **w4 support23 vertex** | .570917272561 | .334079562499 | .226431399003 | **.159996678354** |23|

Expected values from assignment/w4: p2 .16168445631165, p1² .38430557936234, uniform .95918106532345, w4 .15999667835387 — all matched to ≤5e-13. All satisfy \(Wp=M1\) residual ≤7.5e-16, sum1, min p≥0 (numeric).

## 2. Independent diagnosis of w2 old values (target scaling; face itself valid)

Using the **weighted** matrix \(M_7-I\) (entries \(u_1\) on neighbors) instead of raw 0/1 adjacency in \(A\), the target becomes \(T_{\rm old}=(\ln(1/u_1)/M)p^T(W\circ A_{\rm old})p\):
| point | T_true | T_old(wrong) | L_true | L_old(wrong) | w2 reported old L |
|---|---:|---:|---:|---:|---:|
| uniform2 | .6195394524 | .3438184573 | .9591810653 | **1.23490206048** | 1.23490206048 |
| p2 | .2285188583 | .1268183987 | .1616844563 | **.26338491584** | .26338491584 |
| p1² | .2757209952 | .1530136085 | .3843055794 | **.50701296607** | .50701296607 |

Ratio \(T_{\rm old}/T_{\rm true}=u_1=.5549581321\) here (one extra \(u_1\) per adjacent coordinate). Thus **w2 old L values are reproduced** and are wrong because their target matrix used \(M_7-I\) (weighted adjacency) instead of raw adjacency counts; their `A_sos`/`Lcoeff` (constant1.234902) target that wrong polynomial. **Independent nuance:** the affine face \(B=\mathrm{null}(W),p_0=u\) is valid (\(Wu=M1\) exactly); the error is target scaling, not the face. The lead discrepancy's statement \(Wu=(\vartheta^2/49)1=0.2246\) is not what we compute: \(Wu=M1=\vartheta^{-2}1=.0908519723\) (residual2.8e-17). Correct fix: keep B=null(W), rebuild polynomial/target with raw adjacency A_raw (no \(u_1\) weights).

## 3. Random true P2 face evaluation of corrected L

* 300 random LP vertices for \(Wp=M1,p\ge0\) (seed20261221): **300 unique**, support distribution **{23:14,24:47,25:239}**; corrected L range **[.159996678354, .482186946468]**; min is the w4 support23 vertex; no L<0; no value below .159996678354.
* 300 random convex mixtures of uniform,p2,p1²,w4 vertex +20 random vertices: L range **[.250209484099, .959054781811]**; no negative and none below w4 min.
* So true-P2 sampled minimum is **.159996678354** (support23 w4 vertex), slightly below p2 .161684456; no Q<0 in sampled vertices/mixtures. No SLSQP rerun in this validation.

## 4. Candidate / SDP status

* No L<0 candidate; minimum .159996678354; no w5 flag new (w4 vertex already known). All numeric, not exact.
* No corrected SOS SDP Gram was provided to us; w2's stored A_sos/Lcoeff are invalid (wrong target) and must be rebuilt. No SDP certificate independently verified.

## 5. Files

* `scripts/01_true_p2_validate.py` → `outputs/01_true_p2_validation.json` — face/matrix checks, known points, old-vs-new target/L, 300 true P2 vertices, 300 mixtures.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Verified:** true P2 face p=u+Bz (B=null W, Wu=M1); corrected C0 values match w4 exactly; w2 old values reproduced and traced to weighted-adjacency target scaling (face itself valid); corrected L positive on all 300 vertices+300 mixtures, min .159996678354 at w4 support23 vertex, p2 .161684456312, no Q<0. **Open:** exact/algebraic proof of P2 minimum; corrected SDP Gram verification; exhaustive faces. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
