# W4_SOS3 — CH-01 F-branch: exact rational SOS-3 leaves on `seed_active` and the 10 positive W2-failing faces; the k=15 negative face after SOS-3+CP, Handelman-3 and SOS-3+DNN

**Timeline:** tree-bba8c42c2ad1a828 · task w4-sos3  
**Shared task:** task-36 (owner w4-sos3)  
**Date:** 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE4/W4_SOS3.md` only. No commit. No other workspace file written.  
**Truth anchor (unchanged):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`; both `Theta<vartheta` and `Theta=vartheta` remain open. **This memo makes no corridor claim.**

**Inputs read.** WAVE3_INTEGRATION.md (full; W4-02 at §6, O-CH01-F-SOS3 at §5.2, §2.2/§3.3 status ledger); WAVE3/W3_G2F.md (full, §1–§8); WAVE3_VERIFY.md (SOS lines only; it states the SOS-3/DNN/Handelman/counterexample claims were not audited); W2-CH01.md (targeted: S20 stabilizer maps, §3); W3 scratch `/tmp/w3-g2f/{sos.py,sd.py,vd.py,sosf.py,diag.py,proto.py,hbuild.py,hsolve.py}`. Prior-art query on wick: `archive_search.py "SOS degree 3 rational Gram certificate face"` returned only CH-01 / W3-G2F / W3_INTEGRATION sources (no other prior certificate). All computation on ssh wick, CPU only, `/home/callard/shannon/.venv/bin/python` (Python 3.12.16, numpy, scipy, cvxpy, clarabel, sympy); no repo script was added; all scratch is in `/tmp/w4-sos3/`.

## 0. Bottom line

1. **SOS-3 rationalised on all 11 numerically-positive faces.** For `seed_active` `[4,7,9,17,22,31,35,36,40,45]` and the ten positive W2-failing faces of W3-G2F §3.5 (`p1`–`p10` below; labels are the §3.5 rows top-to-bottom) we constructed **exact rational SOS-3 certificates**: rational symmetric Gram blocks `X0` (30×30) and `X_a` (`m=29+|J|` blocks, 30×30), rational `lambda` (465 coefficients) and rational `nu>0` such that the polynomial identity
   `Q_I(x) = v(x)^T X0 v(x) + sum_{a=1..m} l_a(x) v(x)^T X_a v(x) + (1-tau(x)) lambda(x) + nu`
   holds **coefficient-exactly** (0 mismatches among all 4,960 monomials of degree <=3), all `m+1` Gram blocks are **PSD by exact rational LDL with every pivot strictly positive**. Here `v=(1,x_1,...,x_29)`, `tau(x)=sum_j x_j`, and `l_a` are the rows of `L_I=[I_29; -C_I]`. On `tau=1` inside `R_I`, `Q_I = v^T X0 v + sum_a l_a v^T X_a v + nu >= nu > 0`, so this is an **exact rational F leaf for (F_I)**. Status **author-exact, independent grader pending**.
2. **Coverage gain: +11 face orbits = +44 faces.** The 11 rationalised faces are 11 distinct, stabiliser-trivial (size-4) S20-stabilizer orbits at k=8,10,12,15. Adding them to W3's 1,565 exact orbits (all faces of sizes 1–4) gives **1,576 / 262,415 orbits = 6,239 faces closed (0.601%)**; `260,850 - 11 = 260,839` orbits remain OPEN (k=5–20). This is a finite F-leaf statement only: **L-CONIC-1 and G2 remain OPEN**; no corridor move.
3. **The negative k=15 face survives.** For `[0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]` a tighter CLARABEL re-solve reproduces the W3 SOS-3 value **-7.887106163134011e-5** (same digits as W3) and no certificate exists. Alternative classes tried: SOS-3 + conic-product (595 quadratic moment cuts) = **-7.969850394814147e-5** (no gain; the ~8e-7 change is solver noise); SOS-3 + entrywise-nonnegative quadratic part (DNN), solved in the dual, optimum **-7.59560072670587e-5** (status `optimal`; a small gain, still negative); Handelman degree 3 **infeasible** (HiGHS-IPM status 2, 4,495×7,140 LP, 414,120 nnz, 0.3 s). Full SOS-4 was not run — its moment SDP has 40,920 moments and 35 blocks of size 465×465 (see §4.3). **No counterexample** was found; W3's SLSQP minimum 7.49e-4 on this face stands. A negative relaxation is a failure of the certificate class, not a G2 kill.
4. **Method.** Each face was re-solved from scratch at CLARABEL `tol_gap_abs=tol_gap_rel=tol_feas=1e-9, max_iter=3000` (status `optimal_inaccurate`; primal values reproduce W3 to all printed digits). The returned dual satisfies the identity only to residual norm 1.06e-6–1.10e-5 (max coefficient 3.97e-7), larger than the smallest PSD eigenvalue; a **weighted minimum-norm affine projection** (weight 10 on X0 entries) drove the identity residual to 4.3e-15–1.0e-14 while all blocks stayed positive definite. Then exact rationalisation: round `lambda` and non-pivot localiser entries to denominator `D=10^9`, solve exactly for the 465 X0 entries and a 4,495-entry triangular pivot set of localiser entries, and verify the identity and exact rational LDL in `fractions.Fraction` arithmetic. An independent verifier rebuilt `Q_I,C_I` via sympy and re-expanded the identity in a fresh dict-based polynomial ring: **all 11 pass** (identity residual exactly 0, symmetric blocks, all LDL pivots positive). This is still an author-level check, not an independent grader.
5. **Corridor / admission.** No admission, no crossref node, no ledger row, no commit, no corridor claim. `G2`, `L-CONIC-1` remain OPEN.

## 1. Setup and exact certificate form

At `s=3/5`: `W=I_7+(3/5)A(C_7)`, `W2=W⊗W`, `m=143104/1534511`, `A=W2-m J_49`, `S=S20={0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45}`, `T=[49]\S` (29 indices, the coordinates `x_1,...,x_29`). For nonempty `I⊆S`, `J=S\I`:

`Q_I = (A_{I∪T,I∪T} - A_{I∪T,J} A_JJ^{-1} A_{J,I∪T})_{T,T}`,  `C_I = A_JJ^{-1}A_{JT}`,  `R_I = {x_T∈R_+^{29}: C_I x_T <=0}`,  `L_I=[I_29; -C_I]` (rows `l_a`, `a=1..m`, `m=29+|J|`).

Write `v(x)=(1,x_1,...,x_29)∈R^30` and `tau(x)=Σ_j x_j`. W3's SOS-3 certificate form on the affine slice `tau=1` is a degree-3 polynomial identity in the 4,960 monomials `|α|<=3` (1 + 29 + 435 + 4,495). **An exact SOS-3 leaf is the following rational data** `(X0, (X_a)_{a=1}^m, λ, ν)`:

```
X0 = X0^T ∈ Q^{30×30},   X_a = X_a^T ∈ Q^{30×30}  (a=1..m),   λ(x)=Σ_{|β|<=2} λ_β x^β ∈ Q[x],   ν∈Q,
Q_I(x) = v(x)^T X0 v(x) + Σ_{a=1}^{m} l_a(x) v(x)^T X_a v(x) + (1 - tau(x)) λ(x) + ν     (exact polynomial identity),
X0 ⪰ 0,  X_a ⪰ 0  (exact rational LDL, all pivots >0),    ν > 0.
```

Then for `x∈R_I` with `tau(x)=1`: `l_a(x)>=0`, hence `Q_I(x) = v^T X0 v + Σ_a l_a v^T X_a v + ν >= ν > 0`. Since `R_I` is a cone and `Q_I` is homogeneous of degree 2, this proves `(F_I): x_T^T Q_I x_T > 0` for every nonzero `x_T∈R_I`. The sign convention was checked against W3's saved `seed_active` dual: `qobj - Pmat + Aeq^T λ = c e_∅ + r` with `c=2.4356459499851914e-4` and `max|r|=3.9698633097e-7` (W3 §3.4's numbers, reproduced).

## 2. Rationalisation method

### 2.1 Fresh numerical duals

W3-G2F stored dual Gram matrices only for `seed_active`; the other 10 faces had only primal SOS-3 values. All 12 faces (11 positive + the negative k=15 face) were re-solved with the same moment SDP as W3 `sos.py`/`sosf.py`: variables `y_α` (`|α|<=3`, 4,960), the 30×30 moment block `M_1(y)`, the `m` 30×30 localising blocks `M_1(l_a y)`, the 465 `tau=1` moment equalities, `y_∅=1`. CLARABEL was called with `tol_gap_abs=tol_gap_rel=tol_feas=1e-9, max_iter=3000`; wall time 373–815 s per face on a shared 32-core wick box. All solves ended `optimal_inaccurate`; **their primal values equal W3's reported values to all printed digits** (see §3 table). The saves are `dual_<tag>.npz` (`X0`, `Xa` stack, `lam`, cvxpy `nu`, `val`, `status`).

With the correct sign convention the CLARABEL dual satisfies `qobj = P^T X - Aeq^T λ + c e_∅ + r`, `c = qobj[0] - (P^T X + Aeq^Tλ)[0]`, with non-constant residual norm between 1.06e-6 (p9) and 1.10e-5 (p7); for seed_active `max|r|=3.9698633097e-7`; `c` equals the moment optimum minus ~1.6e-7. (The cvxpy dual `nu` of `y[0]=1` is `-c`, not `c`; our rational `ν` below is the constant in the identity.)

### 2.2 Weighted affine projection

The small residual (1e-6–1e-5) is larger than the smallest Gram eigenvalue (down to ~1e-8), so directly rounding the returned dual breaks PSD. We therefore project the dual onto the exact affine identity. Write `z` for the packed dual vector over the `nvar=465(m+1)+465+1` rational parameters (symmetric X0, Xa, λ, ν). With `A` the 4,960×(nvar) coefficient matrix of `qobj - (P^T X - Aeq^T λ + ν e_∅)`, solve the weighted minimum-norm problem `min Σ_i w_i Δ_i²` s.t. `A(z+Δ)=qobj`, i.e. `Δ = W^{-1} A^T (A W^{-1} A^T)^{-1} (qobj - A z)`, with `w=10` on the 465 packed X0 entries and `w=1` elsewhere. The dense 4,960×4,960 solve takes ~13 s. For all 11 positive faces at `c=10` the identity residual after projection is 4.3e-15–1.0e-14 and **all blocks remain positive definite**: min eigenvalue of X0 is 5.61e-9–4.58e-8 and min eigenvalue over the localiser blocks is 4.10e-8–5.41e-7 (seed_active: 1.725e-8 and 2.422e-7). For seed_active, c=1 alone gave X0 eigenvalue -4.97e-8 (failed), c=10 gave +1.725e-8; the same c=10 worked for every one of the 11 faces. The projection is only a numerical preprocessing step; the certificate is the exact rational object below, not the projection.

### 2.3 Exact rationalisation: triangular basis and exact LDL

With `D=10^9` for every face:

1. Round `λ_β` (465) and all localiser entries to rationals with denominator `D`.
2. **Free the 465 entries of X0.** The maps `(a,b) -> x^{m_a} x^{m_b}` for `m_a∈{1,x_1,...,x_29}` give a bijection between the 465 upper-triangular entries of X0 and the 465 monomials of degree <=2; solve each entry directly from the degree-<=2 coefficient equation (divide by 2 for a<b, since an off-diagonal symmetric pair contributes twice).
3. **Free a triangular set of 4,495 localiser entries.** For every degree-3 monomial `x_i x_j x_k` (`i<=j<=k`, 4,495 of them) use the localiser block `a=\min` (the `x_i>=0` generator) and entry `(j+1,k+1)` (index 0 is the empty monomial). These 4,495 entries are distinct and each contributes to exactly one degree-3 coefficient; solve them from the degree-<=3 coefficient equations after freezing every other localiser entry (divide by 2 when `j<k`).
4. **Verify exactly** with `fractions.Fraction`: rebuild all 4,960 coefficients from the constructed rational blocks (0 mismatches for all 11 faces) and run rational symmetric LDL without pivoting on X0 and every X_a (all pivots strictly positive).
5. Store each certificate as `cert_<tag>.json`: every Gram entry as an exact `[numerator, denominator]` pair (denominators also acquire factors from the rational `C_I`), `lam_int/D`, `nu_int/D`, min pivots, and a sha256 (first 16 hex in the table). The 11 files are ~1.1–1.2 MB each (11 MB total) at `/tmp/w4-sos3/cert_<tag>.json` on wick (transient).

**Independent verifier.** `verify_cert.py` rebuilds `Q_I`,`C_I` with sympy exact rationals (a different path from the Fraction code), re-expands the SOS identity in a fresh dict-based exponent ring (all monomials degree <=3), checks symmetry, and reruns an exact rational LDL. For all 11 certificates it reports: identity bad=0, max deviation 0.0, X0 PSD min pivot, all blocks PSD, RESULT True.

## 3. Results: 11 exact rational SOS-3 leaves

All rows: `D=10^9`, exact identity residual 0, all blocks PSD with positive exact LDL pivots, `ν>0`. `m=29+|J|`. SOS-3 val is the reproduced CLARABEL primal value. `sha256` is the first 16 hex of the stored certificate's hash.

| tag | face I | k | m | SOS-3 val | ν | min LDL pivot X0 | min LDL pivot X_a | sha256[:16] |
|---|---|---:|---:|---:|---:|---:|---:|---|
| seed_active | [4,7,9,17,22,31,35,36,40,45] | 10 | 39 | 2.4372746568e-4 | 0.000243465 | 5.869e-6 | 6.853e-5 | fa699eba2a5afc84 |
| p2 | [0,5,16,18,22,24,31,44] | 8 | 41 | 6.9008753170e-4 | 0.000689585 | 1.247e-5 | 1.301e-4 | b855c39af8095f0a |
| p8 | [0,17,18,20,22,27,31,45] | 8 | 41 | 2.8583375915e-4 | 0.000285487 | 8.434e-6 | 8.426e-5 | 9f26750367b2c557 |
| p7 | [0,4,5,9,18,20,22,23,24,31] | 10 | 39 | 3.0718129831e-4 | 0.000306491 | 9.941e-6 | 1.110e-4 | 4d1d28b0fd7bb625 |
| p10 | [0,5,7,16,17,20,22,24,31,40] | 10 | 39 | 4.6502749474e-5 | 4.644e-5 | 1.594e-6 | 1.145e-5 | 4c92053d8605f1db |
| p1 | [0,4,5,7,16,17,27,31,33,36,44,45] | 12 | 37 | 7.4699790698e-4 | 0.000746528 | 9.206e-6 | 8.794e-5 | ff52e385ad20f594 |
| p3 | [0,4,16,17,18,20,23,27,31,33,40,44] | 12 | 37 | 6.7051019286e-4 | 0.00067046 | 1.876e-6 | 1.933e-5 | 7526e051335dd27b |
| p4 | [0,4,9,16,17,20,22,27,31,33,35,44] | 12 | 37 | 5.4315526594e-4 | 0.000543069 | 4.361e-6 | 4.109e-5 | 8d4461662dd498d2 |
| p5 | [0,4,9,16,17,18,22,23,31,35,36,44] | 12 | 37 | 4.6861971727e-4 | 0.000468311 | 8.259e-6 | 7.702e-5 | 4e6fdb4a40383014 |
| p9 | [0,4,7,16,17,18,20,22,27,31,33,36] | 12 | 37 | 2.0679586204e-4 | 0.000206742 | 2.386e-6 | 2.335e-5 | c96bfb3403e37a0a |
| p6 | [0,4,5,7,9,17,18,20,22,24,27,33,35,36,44] | 15 | 34 | 3.6175001916e-4 | 0.000361628 | 4.936e-6 | 6.444e-5 | 3490f7065f6d4f1f |

`p1`–`p10` are the ten positive rows of W3-G2F §3.5 in table order. The eleventh (negative) row is treated in §4. The exact LDL min pivots (rational fractions) are stored in the cert JSONs and printed in float here; they are all strictly positive (for example seed_active X0 min pivot is a rational with 222-digit numerator / 227-digit denominator; the smallest X0 pivot over the 11 is 1.594e-6, the smallest localiser pivot 1.145e-5, both at p10).

**Coverage arithmetic.** All 12 faces of W3-G2F §3.1/§3.5 have stabiliser order 1 under the order-4 S20-stabiliser group (S20 maps g2=(−i+5,−j+5), g3=(j,−i+5), g4=(−j+5,i)), so each is a size-4 orbit and all 12 orbits are distinct. The 11 rationalised orbits add 44 faces: **1,565+11 = 1,576 / 262,415 orbits** (0.601%), **6,195+44 = 6,239 faces**; **260,839 orbits remain open** (k=5–20). This is the only coverage change claimed. The remaining 1 W2-failing face (k=15 negative) is not an exact leaf. No float solver value is used as a proof.

## 4. The negative k=15 face `I_neg=[0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]`

### 4.1 Status

The tight CLARABEL re-solve gives the same value as W3, **-7.887106163134011e-5** (`optimal_inaccurate`); the returned dual objective is ~-7.888e-5 with a non-zero identity residual (not a certificate). No SOS-3 rational leaf exists for this face (a rational identity with PSD blocks and ν>0 would prove Q_I>0 on `R_I`, contradicting the negative moment relaxation unless the relaxation is wrong; our numerical value is unchanged). **A negative relaxation value is a failure of the class, not a counterexample to (F_I): no point with `x_T^TQ_Ix_T<0` has been found** (W3 SLSQP minimum 7.49e-4 on this face; its 24-face counterexample tests include this face as w2fail_10).

### 4.2 Alternative classes tried (all NUMERICAL except the Handelman infeasibility)

| class | what was solved | result |
|---|---|---|
| SOS-3 (tight re-solve) | same moment SDP as W3, tol 1e-9 | **-7.887106163134011e-5** (identical to W3) |
| SOS-3 + conic-product | add 595 scalar moment cuts `<l_a l_b, y> >= 0` for all a<=b (all quadratic products of the 34 generators) to the moment SDP | **-7.969850394814147e-5** (status optimal_inaccurate, 330 s); no gain; the 8.3e-7 change is solver noise and adding constraints cannot improve the minimum in exact arithmetic |
| SOS-3 + DNN | dual SDP `max ν` s.t. `qobj = P^T X - Aeq^Tλ + ν e_∅ + N`, `X_a⪰0`, `N_{ij}>=0` entrywise (435 extra nonnegative variables) | **ν = -7.59560072670587e-5** (status optimal, 313 s); a small gain over -7.887e-5, still negative; not a certificate |
| Handelman degree 3 | LP `tau(x) Q_I(x) = Σ_{a<=b<=c} c_{abc} l_a l_b l_c`, `c>=0`: 4,495 rows × 7,140 columns, 414,120 nnz | **infeasible** (HiGHS-IPM status 2 / HiGHS status 8, 0.3 s) — class obstruction |
| SOS-3 + DNN + CP | not run | — |
| SOS-4 | not run — dimension-obstructed, see below | — |
| counterexample search | W3 §3.6/§4: 30 SLSQP starts, 120 LP vertices, 2000 convex combinations | min 7.49e-4 > 0; nothing negative |

The SOS-3+CP formulation is the primal moment SDP with the 595 extra `<l_a l_b, y> >= 0` inequalities; the SOS-3+DNN is the dual `max ν` with an entrywise-nonnegative symmetric matrix `N` added to the quadratic coefficient map (the coefficient convention is `2Q_{ij}` for `i<j`). Neither meets the W4-02 PASS criterion; neither triggers a G2 kill.

### 4.3 Why full SOS-4 was not run

For n=29 the degree-4 SOS-4 moment relaxation has `|α|<=4` moments: `C(33,4)=40,920` primal variables; blocks: 1 moment block `M_2(y)` plus `m=34` localising blocks `M_2(l_a y)`, each of size `C(31,2)=465` (degree<=2 monomial basis); 35 dense 465×465 PSD blocks (symmetric entries `35·465·466/2 = 3,792,075`), 4,960 equalities `|β|<=3`. The SOS-3 SDP that we did solve has 4,960 moments and 35 blocks of size 30×30 (16,275 symmetric entries). The SOS-4 dual has `35·108,345 + 4,960 + 1 ≈ 3.79M` symmetric unknowns and each localiser column is dense over the degree-4 monomial set (10^{7}–10^{8} nonzeros); this is outside the CVXPY canonicalisation + CLARABEL interior-point runs used here (SOS-3 solves already took 373–815 s each with a shared 32-core host). This is a size report, not a theorem against SOS-4: **SOS-4 on this face remains open and is the natural next falsifier**. A restricted SOS-4 (subset of degree-2 monomials, e.g. including squares) was not attempted.

## 5. Status, calibration, caveats

- **Status:** the 11 rational SOS-3 leaves are author-exact (exact rational identity, exact rational LDL pivots >0; an in-session independent sympy/Fraction verifier agrees). Independent grading is still pending; no status promotion, no admission, no ledger row, no crossref node, no commit. All SOS-3/CP/DNN values and all eigen/residual diagnostics are NUMERICAL. **L-CONIC-1 and G2 remain OPEN.**
- **Calibration:** C5 N/A (C7-specific finite n=2 copositivity gate, not multiplicative); G27 N/A; vacuity unaffected (the exact 5 vacuous reps stay Farkas); W32.3/G0/A38-3 N/A. Prior-art PASS: only CH-01/W3-G2F/W3_INTEGRATION hit the rational SOS-3 query. These are finite F leaves only, so they do not touch the corridor or any all-n claim.
- **Caveats.** (i) The rational certificate prove `Q_I>0` on `R_I`, hence (F_I); they do not prove that this face is a leaf of the full G2 decomposition nor an all-n statement. (ii) The exact rational identity includes the affine multiplier `(1-tau)λ`; it is an identity of polynomials on the slice `tau=1`, not a global copositivity certificate on R^29. (iii) The projection step is numerical and its only role is to supply a dual within the PSD interior; the certificate itself is checked in exact arithmetic. (iv) We did not enumerate all orbit reps beyond the W3 sampled ones; coverage counts are only those actually certified. (v) No counterexample is claimed anywhere.
- **Corridor:** unchanged. **No corridor claim.**

## 6. Reproduction (wick, CPU only)

All scratch in `/tmp/w4-sos3/`; `CUDA_VISIBLE_DEVICES=`; `/home/callard/shannon/.venv/bin/python` (numpy, scipy 1.18.1, cvxpy, clarabel, sympy). No repo script added.

- `resolve.py <tag> 1e-9 3000` → `dual_<tag>.npz`, `resolve_<tag>.log` (fresh SOS-3 moment SDP, CLARABEL, tol 1e-9; tags: seed_active,p1..p10,neg15).
- `finish.py <tag>` → weighted affine projection (c=10) + rationalisation; `finish_<tag>.log`, `dual_<tag>_proj10.npz`, `cert_<tag>.json`. `finish.py` builds `A` with the packed symmetric map and calls `ratify2.ratify`.
- `ratify2.py <tag> dual_<tag>_proj10.npz 1000000000 min 1.0` → exact rationalisation, exact identity check, exact LDL, certificate JSON. (For seed_active the projected dual was `dual_seed_proj10.npz` from the same projection.)
- `verify_cert.py cert_*.json` → independent sympy rebuild + dict-ring identity + exact LDL (all 11 RESULT True).
- `aug.py neg15` → SOS-3+CP (595 cuts) result; `hneg.py neg15` → Handelman-3 LP (4,495×7,140, 414,120 nnz, infeasible); `dual_aug.py neg15 dnn` → dual SOS-3+DNN (`ν=-7.5956007e-5`); `summ2.py` → certificate summary table.
- Exact certificate JSONs: `/tmp/w4-sos3/cert_<tag>.json` (11 files, ~11 MB total; fraction-pair entries; D=10^9; sha256 inside).

## 7. Kill tests for next round

1. For any of the 11 rationalised leaves: a single bad rational LDL pivot or identity mismatch kills that leaf (none found); independent re-grading of the JSONs is the remaining check.
2. The k=15 negative face remains the sole unclosed W2-failing face: try restricted SOS-4 (e.g. a degree-2 monomial subset / sparse SOS-4) or SOS-4 proper, or an exact rational point with `x_T^TQ_Ix_T< -1e-9` (would kill G2; none found yet).
3. Extend the exact cover beyond the sampled 11: rationalise SOS-3 for other CP failures among k>=5 (W4-03 direction) and/or the remaining W2-failing census; each certified orbit adds 4 faces. Do not claim any coverage without an exact identity + exact PSD check.
4. `SOS-4 on negative face` is the cleanest new class: report value; if positive, rationalise with the same triangular-by-monomial scheme (degree-2 X0 basis of 465 entries; degree-4 pivots need a different, larger triangular assignment).

## 8. Backlinks (locators)

| source | locator | content |
|---|---|---|
| Wave-4 brief | `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3_INTEGRATION.md:296` | W4-02: rationalise SOS-3 on seed_active + the 10 positive W2-failing faces; attack the k=15 negative face |
| obligation | `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3_INTEGRATION.md:272` | O-CH01-F-SOS3: Rationalise the degree-3 SOS dual Gram certificates ... |
| W3 values | `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3/W3_G2F.md:90-92,98-112` | seed_active 2.4372746568e-4; the 10 positive values; k=15 -7.8871e-5; residual 3.97e-7 |
| W3 status | `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3/W3_G2F.md:157,166-167` | SOS-3 not rationalised; kill tests (rationalise / SOS-4 or other class) |
| W3 verify | `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3_VERIFY.md:158` | scope limitation: SOS-3, DNN, Handelman, counterexample claims not audited |
| S20 stabilizer | `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2/W2-CH01.md:59-65` | S20 stabilizer order 4; g2,g3,g4 maps; orbits of faces |
| W3 exact cover | `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3_INTEGRATION.md:102` | 1,565 orbits = all 6,195 faces of sizes 1–4; 260,850 orbits k=5–20 OPEN |

*End of W4_SOS3.md — task w4-sos3, tree-bba8c42c2ad1a828, shared task task-36. No commit.*
