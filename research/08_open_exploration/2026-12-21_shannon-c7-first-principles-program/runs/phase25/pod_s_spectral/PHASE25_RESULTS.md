# Pod S — PHASE 25 RESULTS (task-143, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase25/pod_s_spectral/`. **Status:** Phase-25 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** try higher-level/module-degree SOS, degree≥5 Handelman,
denominator/multiplier, or other rigorous P2 certificate for Q_{C0*}≥0; report
solver status/certificate or exact obstruction.

**Verdict:** **NO certificate obtained.** Level2/multiplier SOS extension was
assembled (17,426 vars, 2,925 constraints, SCS) but **timed out after ~120 s
with no status/Gram/dual**; degree5 Handelman orbit data generated (7,639
orbits,2,869,685 members) but **LP assembly/solver did not produce a result
before finalization** (heavy 80+20 sample assembly; no matrix/status/dual/
certificate saved). No higher-degree certificate, no exact/rational/interval
certificate, no Farkas dual for Phase25 extensions. **New alternative evidence
(w3): corrected cubic L has strictly negative tangent Hessian at all 104
sampled true-P2 points (4 known +100 random vertices): random min eig
−66.280,max −3.765, 0/100 positive; known uniform [−36.73,−22.11], p2
[−59.91,−5.94], p1² [−66.51,−4.17], w4 vertex [−63.23,−4.22]. Since Hessian
of cubic is affine in p, if NSD at all vertices then L concave on P2 and
global min at a vertex.** This is strong concavity evidence, NOT proof: no
all-vertex Hessian certificate/exhaustive vertex list. w5 re-audit pass true,
audit_complete true (early false superseded), no certificate/timeouts flagged.
Base corrected P2 values verified: p2 .161684456312,p1² .384305579362,
uniform .959181065323,w4 support23 vertex .159996678354 (sampled min);
all positive, no Q<0. No finite-only Θ claim.

---

## 1. Corrected P2 base (w3,w4,w5)

C0*=.404881748688; W=W_{u1}^{⊗2}, uniform u=1/49 satisfies Wu=θ^-2 1; face
residual≤3.9e−16; target uses raw adjacency indicator. Values: p2
.161684456312 (C.612973525,T.228518858,Rfull.260914676); p1² .384305579362
(C.503727011,T.275720995,Rfull.409999807); uniform .959181065323
(C.131764601,T.619539452,Rfull1.407198822); w4 support23 vertex
.159996678354 (C.570917272561,T.334079562499,Rfull.226431399>0). w4 vertex
< p2; all positive. w3 verified A_w1=A_w4 exactly, L coeff maxdiff2.06e−11,
random polynomial error1.79e−13.

## 2. Higher-degree/SOS attempts

- **w4 orbit/degree estimates:** G2 order392; exact-degree orbit counts
  d0..6 = [1,1,10,73,808,**7639**,**67224**]; cumulative Handelman columns
  =8532 at d5, **75,756 at d6**; raw deg5=2,869,685, deg6=25,827,165.
  d5/d6 ranks uncomputed. u1 minpoly u³−2u²−u+1=0, discr49; ln terms need
  interval enclosures. Margin .16 vs coefficient range[−59.691,65.949] →
  rational rounding may need fine denominator/PSD margin.
- **w1 degree5 Handelman:** generated all **7,639 orbits**, 2,869,685 raw
  members, sizes sum verified; saved `deg5_orbits_members.npz` (codes/
  lengths) and meta. `02_assemble_d5_lp.py` builds 80 train+20 test true-P2
  sample orbit-sum matrix (all degrees≤5) then SVD/linprog/Farkas. **At
  finalization no assembled matrix/LP status/objective/dual/certificate was
  saved** (assembly/solver still pending/timeout; memory-heavy 100×2.87M
  evaluations). No degree5 Handelman feasibility claim.
- **w2 higher-level/module SOS:** level2-truncated extension
  `L=σ0+Σ_i p_iσ_i+Σ_{i<j}c_ij p_ip_j`, G_i≽0 25×25 (50 blocks),
  c_ij≥0 1,176 pairs; **17,426 vars**, **2,925 constraints**, A_aug
  2925×17426, nnz764,070. cvxpy built; **SCS eps1e−7 max_iters100000 timed
  out ~120 s killed; no status, primal/dual objective, gap, Gram, min eig,
  residual, rational cert, or Farkas dual.** Feasibility/infeasibility of
  level2 extension NOT claimed. Denominator Q*D SOS, G2 symmetry blocks,
  higher degree not attempted.
- No Phase25 certificate (SOS/Handelman/denominator/exact/interval); no
  exact Farkas/obstruction for Phase25 extensions; no Q<0 candidate.

## 3. Concavity evidence (w3) — alternative route, not proof

Tangent Hessian `BᵀH_L(p)B` (B=null W, dim24), corrected cubic L:
- uniform eig∈[−36.731,−22.109]; p2 [−59.906,−5.940]; p1² [−66.514,−4.173];
  w4 support23 vertex [−63.226,−4.219]; all strictly negative.
- 100 random true-P2 LP vertices: min eig **−66.280**, max eig **−3.765**,
  0/100 positive.
Hessian of cubic is affine in p; if `BᵀH_L(p)B≼0` at all vertices of P2,
L concave on P2 and global minimum at a vertex. Sampled evidence strong but
**no all-vertex Hessian certificate/exhaustive vertex list**; not a proof.
Concrete alternative: certify −BᵀH(p)B≽0 for all p∈P2 (SOS/SDP in p or
bounds), or enumerate vertices and use affineness; or exact lower bound at
vertices. Sampled min remains w4 support23 vertex .159996678354.

## 4. w5 audit

Re-audit **pass:true, audit_complete:true** (early false superseded),
discrepancies empty with no-cert/timeout/concavity-evidence caveats. Verified
corrected P2 base, w1 d5 orbit data (7639 orbits,2,869,685 members) but no
matrix/solver status; w2 level2 sizes/timeout/no result; w3 A/L consistent
and negative Hessian at104 sampled points (concavity evidence only); w4
degree counts/minpoly; **no Phase25 certificate, no solved identity, no exact
Farkas/obstruction, no Q<0 candidate**. No finite-only Θ claim.

## 5. Status / gaps

**Established:** no certificate at Phase25; level2 SOS timed out; d5
Handelman assembly not completed/no solver status; strict negative tangent
Hessian at104 sampled points → concavity evidence; corrected P2 all positive
min .159996678. **Open:** solve d5/d6 Handelman or symmetry-reduced/SDP
higher-level; extract dual/obstruction; prove concavity via all-vertex
Hessian/NSD certificate or enumerate vertices and bound; denominator/multiplier
variants; exact field/interval rational reconstruction; lift still only
products P2⊗P1 not nonproduct P3/P6; no finite-only Θ claim; corridor
unchanged.

## 6. Files

`PHASE25_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_handelman_d5/`,
`w2_higher_sos/`, `w3_alt_cert/`, `w4_degree_theory/`, `w5_phase25_audit/`.
